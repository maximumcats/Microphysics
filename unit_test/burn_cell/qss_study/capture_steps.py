"""Instrument a disposable serial QSS header on stdin. No accelerator builds."""
import sys

s = sys.stdin.read()
anchor = "        return std::abs(mass) < 1.e-7_rt;"
assert s.count(anchor) == 1
capture = r'''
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
                    std::fprintf(fp, " %d %.17g %.17g", int(g.species_index[j]), double(g.nu[j]), g.weight[j]);
                }
            }
            std::fprintf(fp, "\n");
        }
'''

if "qss_direction_table ()" in s:
    capture = capture.replace("auto const& g = rx[i];", """auto const& g = rx[i];
                const auto& direction = qss_directions[g.rate];""")
    capture = capture.replace("g.count", "direction.count")
    capture = capture.replace("int(g.species_index[j]), double(g.nu[j])",
                              "direction.slots[j].species - 1, direction.slots[j].nu")
print("#include <cstdlib>\n#include <cstdio>\n" + s.replace(anchor, capture + anchor), end="")
