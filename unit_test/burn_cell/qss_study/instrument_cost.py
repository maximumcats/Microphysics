"""Instrument a disposable serial QSS build. Read the header on stdin."""
import sys

source = sys.stdin.read()
source = '''#include <chrono>
#include <cstdio>
struct qss_timer {
    using clock = std::chrono::steady_clock;
    inline static long long ns[3]{}, calls[3]{};
    int i;
    clock::time_point start = clock::now();
    ~qss_timer() {
        ns[i] += std::chrono::duration_cast<std::chrono::nanoseconds>(clock::now()-start).count();
        ++calls[i];
    }
};
''' + source
for i, anchor in enumerate(["            eos(eos_input_re, state);",
                            "        count = 0;\n        fastest = 0;",
                            "            x[j] = rhs[j] * h;"]):
    if i == 2:
        anchor = "        for (int j = 0; j < NumSpec; ++j) {\n" + anchor
    assert source.count(anchor) == 1
    source = source.replace(anchor, f"        qss_timer timer{{{i}}};\n" + anchor)
anchor = "    int num_timesteps = 0;"
assert source.count(anchor) == 1
source = source.replace(anchor, """    for (int i=0; i<3; ++i) {
        qss_timer::ns[i] = qss_timer::calls[i] = 0;
    }
""" + anchor)
anchor = "        history.save(state_0, state, dt_sub);"
assert source.count(anchor) == 1
source = source.replace(anchor, anchor + '''
        if (t + dt_sub >= (1.0_rt - timestep_safety_factor) * dt) {
            for (int i=0; i<3; ++i) {
                std::printf("section %d %lld %lld\\n", i, qss_timer::calls[i], qss_timer::ns[i]);
            }
        }''')
sys.stdout.write(source)
