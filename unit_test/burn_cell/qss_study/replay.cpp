// Offline double-precision replay of 06737ae6 composition trials.
// The saved controller increment is a regression target, not a physical reference.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <vector>

using Vec = std::vector<double>;
struct Row {
    double speed;
    std::vector<int> id;
    Vec nu, weight;
    double dot(const Vec& x) const {
        double total = 0;
        for (size_t j=0; j<id.size(); ++j) total += weight[j]*x[id[j]];
        return total;
    }
    Vec direction(int n) const {
        Vec u(n);
        for (size_t j=0; j<id.size(); ++j) u[id[j]]=nu[j];
        return u;
    }
};

struct Trial {
    int n;
    double h, temperature;
    Vec mass, start, raw, target;
    std::vector<Row> rows;
    explicit Trial(const std::string& line) {
        std::istringstream in(line);
        int count;
        if (!(in >> n >> count >> h >> temperature) || n<=0 || count<=0 || h<=0)
            throw std::runtime_error("invalid header");
        mass.resize(n); start.resize(n); raw.resize(n); target.resize(n);
        for (int i=0; i<n; ++i) {
            in >> mass[i] >> start[i] >> raw[i] >> target[i];
            raw[i] *= h;
        }
        for (int i=0; i<count; ++i) {
            Row r;
            int m;
            if (!(in >> m >> r.speed) || m<=0 || m>n) throw std::runtime_error("bad row");
            r.id.resize(m); r.nu.resize(m); r.weight.resize(m);
            for (int j=0; j<m; ++j) {
                if (!(in >> r.id[j] >> r.nu[j] >> r.weight[j]) || r.id[j]<0 || r.id[j]>=n)
                    throw std::runtime_error("bad species");
            }
            if (r.speed*h >= 0.05) rows.push_back(r);
        }
        std::string extra;
        if (rows.empty() || in >> extra) throw std::runtime_error("invalid trace");
    }
};

double damping(double z) {
    double r=1/z;
    double r2=r*r, r3=r2*r;
    double a=(180*r3+60*r2+11*r+1)/(360*r3+60*r2+12*r+1);
    return 1/(1+a*z);
}

enum class Mode { full, sparse, block, window, narrow };
struct Candidate {
    std::string name;
    Mode mode;
    int width=1, passes=1, order=0;
    bool coupling=false;
};

// Sparse sweeps spread the scalar attenuation across visits. For one
// isolated mode their product is the full QSS damping factor.
Vec apply(const Trial& t, Candidate c) {
    Vec x=t.raw;
    const auto& rows=t.rows;
    std::vector<int> ids;
    for (int i=0; i<int(rows.size()); ++i) ids.push_back(i);
    if (c.order) std::stable_sort(ids.begin(),ids.end(),[&](int i,int j) {
        return c.order>0 ? rows[i].speed>rows[j].speed : rows[i].speed<rows[j].speed;
    });
    if (c.mode==Mode::sparse) {
        for (int k=0; k<c.passes; ++k) {
            for (int i:ids) {
                const auto& r=rows[i];
                double amp=r.dot(x)/r.speed;
                double f=std::pow(damping(r.speed*t.h),1.0/c.passes);
                for (size_t j=0; j<r.id.size(); ++j) x[r.id[j]]-=amp*(1-f)*r.nu[j];
            }
            std::reverse(ids.begin(),ids.end());
        }
        return x;
    }

    // A block restarts after each group. A window keeps the unselected
    // directions in their projected form and admits one new row per pivot.
    const int capacity=(c.mode==Mode::block || c.mode==Mode::window)
                       ? c.width : int(ids.size());
    int next=0;
    std::vector<int> active;
    std::vector<Vec> vec(rows.size());
    auto admit = [&]() {
        int i=ids[next++];
        active.push_back(i);
        vec[i]=rows[i].direction(t.n);
        if (c.mode==Mode::narrow) {
            for (double& v:vec[i]) v=float(v);
        }
    };
    int rank=0;
    while (!active.empty() || next<int(ids.size())) {
        if (active.empty()) {
            while (int(active.size())<capacity && next<int(ids.size())) admit();
            rank=0;
        }
        int pivot=-1;
        double rate=0;
        for (int k=0; k<int(active.size()); ++k) {
            int i=active[k];
            double s=rows[i].dot(vec[i]);
            if (s>rate && s>1.e-10*rows[i].speed) { pivot=k; rate=s; }
        }
        if (rank++>=t.n || pivot<0 || t.h*rate<0.05) {
            active.clear();
            continue;
        }
        int r=active[pivot];
        active[pivot]=active.back();
        active.pop_back();
        const auto& g=rows[r];
        const auto& u=vec[r];
        double amp=g.dot(x)/rate, combined=rate;
        if (c.mode==Mode::window && next<int(ids.size())) {
            if (c.coupling) {
                int best=next;
                double overlap=0;
                for (int i=next; i<int(ids.size()); ++i) {
                    const auto& v=rows[ids[i]];
                    const auto score=std::abs((g.dot(v.direction(t.n))/rate)*(v.dot(u)/v.speed));
                    if (score>overlap) { best=i; overlap=score; }
                }
                std::rotate(ids.begin()+next,ids.begin()+best,ids.begin()+best+1);
            }
            admit();
        }
        for (int other:active) {
            auto& v=vec[other];
            const double share=g.dot(v)/rate;
            if (share==0) continue;
            combined+=std::max(0.0,share*rows[other].dot(u));
            for (int j=0; j<t.n; ++j) {
                v[j]-=share*u[j];
                if (c.mode==Mode::narrow) v[j]=float(v[j]);
            }
        }
        const double f=damping(combined*t.h);
        for (int j=0; j<t.n; ++j) x[j]-=amp*(1-f)*u[j];
    }
    return x;
}

struct Score {
    int count=0, invalid=0, close=0;
    Vec errors;
    double error=0, movement=0;
    void add(const Trial& t, const Vec& x) {
        double dist=0, ref=0, change=0, mass=-1;
        bool ok=true;
        for (int j=0; j<t.n; ++j) {
            double dx=t.mass[j]*x[j], y=t.start[j]+dx;
            ok &= std::isfinite(y) && y>=-1.e-10 && std::abs(dx)<=0.1*(t.start[j]+1.e-4);
            mass+=y;
            change+=std::abs(dx);
            ref+=std::abs(t.mass[j]*t.target[j]);
            dist+=std::abs(t.mass[j]*(x[j]-t.target[j]));
        }
        ok &= std::abs(mass)<1.e-7 && change<=0.006;
        if (!std::isfinite(dist)) dist=INFINITY;
        ++count;
        invalid+=!ok;
        double rel=dist/std::max(ref,1.e-14);
        close+=ok && rel<=0.01;
        errors.push_back(rel);
        error+=dist;
        movement+=ref;
    }
    void print(const std::string& name) {
        std::sort(errors.begin(),errors.end());
        std::cout << name << ',' << count << ',' << invalid << ',' << close << ','
                  << errors[count/2] << ',' << errors[(count*95-1)/100] << ','
                  << errors.back() << ',' << error/movement << '\n';
    }
};

int main(int argc, char** argv) {
    std::vector<Candidate> methods={{"control",Mode::full},{"float",Mode::narrow}};
    for (int order:{0,1,-1}) {
        std::string suffix=order==0 ? "_input" : order>0 ? "_fast" : "_slow";
        for (int k:{1,2,4,8,16}) methods.push_back({"sweep"+std::to_string(k)+suffix,Mode::sparse,1,k,order});
        for (int k:{2,4,6,8,10,12,16}) {
            methods.push_back({"block"+std::to_string(k)+suffix,Mode::block,k,1,order});
            methods.push_back({"window"+std::to_string(k)+suffix,Mode::window,k,1,order});
        }
    }
    for (int k:{2,4,6,8,10,12,16}) {
        methods.push_back({"coupled"+std::to_string(k),Mode::window,k,1,1,true});
    }
    std::vector<Score> scores(methods.size());
    for (int f=1; f<argc; ++f) {
        std::ifstream file(argv[f]);
        std::string line;
        int count=0;
        while (std::getline(file,line)) {
            Trial t(line);
            ++count;
            for (size_t i=0; i<methods.size(); ++i) scores[i].add(t,apply(t,methods[i]));
        }
        if (!count || !file.eof()) throw std::runtime_error(argv[f]);
    }
    if (argc<2 || scores[0].invalid || scores[0].error>1.e-11*scores[0].movement)
        throw std::runtime_error("replay differs from controller");
    std::cout << "method,trials,invalid,within_one_percent,median,p95,max,total_relative\n";
    for (size_t i=0; i<methods.size(); ++i) scores[i].print(methods[i].name);
}
