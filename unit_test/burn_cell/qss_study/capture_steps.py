"""Instrument a disposable serial 06737ae6 header on stdin. No accelerator builds."""
import sys

s = sys.stdin.read()
anchor = "        return std::abs(mass) < 1.e-7_rt;"
assert s.count(anchor) == 1
print("#include <cstdlib>\n#include <cstdio>\n" + s.replace(anchor, r'''
        // Keep active, locally admissible composition updates only. The EOS
        // or a later corrector can still reject a trial.
        if (std::abs(mass) < 1.e-7_rt && change <= qss_composition_limit() &&
            fastest * h >= qss_relaxation_threshold) {
            static std::FILE* fp = std::fopen("steps.txt", "w");
            if (!fp) { std::abort(); }
            std::fprintf(fp, "%d %d %.17g %.17g", NumSpec, count, h, start.T);
            for (int j = 0; j < NumSpec; ++j) {
                std::fprintf(fp, " %.17g %.17g %.17g %.17g",
                             double(aion[j]), start.xn[j], rhs[j], x[j]);
            }
            for (int i = 0; i < count; ++i) {
                auto const& g = rx[i];
                std::fprintf(fp, " %d %.17g", g.count, g.speed);
                for (int j = 0; j < g.count; ++j) {
                    std::fprintf(fp, " %d %.17g %.17g", g.species_index[j], g.nu[j], g.weight[j]);
                }
            }
            std::fprintf(fp, "\n");
        }
''' + anchor), end="")
