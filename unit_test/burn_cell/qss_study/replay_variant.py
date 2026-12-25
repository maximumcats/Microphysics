"""Generate a disposable CPU trial header from 06737ae6 on stdin."""
import sys

source = sys.stdin.read()
name = sys.argv[1]
assert source.count("amrex::Real vec[capacity][NumSpec];") == 1
if name == "float":
    # Deliberately use binary32 for this one storage array in the experiment.
    source = source.replace("amrex::Real vec[capacity]", "float vec[capacity]")
    source = source.replace("    AMREX_GPU_HOST_DEVICE AMREX_INLINE\n    amrex::Real project (const amrex::Real* x)",
                            "    template <typename T>\n    AMREX_GPU_HOST_DEVICE AMREX_INLINE\n    amrex::Real project (const T* x)")
    source = source.replace("v[j] -= share * u[j];", "v[j] = static_cast<float>(v[j] - share * u[j]);")
    source = source.replace("= rx[i].nu[j];", "= static_cast<float>(rx[i].nu[j]);")
elif name.startswith("window"):
    width = int(name.removeprefix("window"))
    assert width > 0
    source = source.replace("amrex::Real vec[capacity][NumSpec];",
                            f"static constexpr int width = amrex::min(capacity, {width});\n    amrex::Real vec[width][NumSpec];")
    start = source.index("        // Keep only the modes")
    end = source.index("            int pivot = -1;", start)
    source = source[:start] + """
        int pending = 0;
        for (int i = 0; i < count; ++i) {
            if (rx[i].speed * h < qss_relaxation_threshold) {
                continue;
            }
            int k = pending++;
            while (k > 0 && rx[active[k-1]].speed < rx[i].speed) {
                active[k] = active[k-1];
                --k;
            }
            active[k] = i;
        }
        int slot[width];
        int size = 0;
        int next = 0;
        auto admit = [&](int s) {
            const auto& g = rx[active[next++]];
            for (int j = 0; j < NumSpec; ++j) {
                vec[s][j] = 0;
            }
            for (int j = 0; j < g.count; ++j) {
                vec[s][g.species_index[j]] = g.nu[j];
            }
            slot[size] = s;
            active[size++] = active[next-1];
        };
        // A pending row sees the current pivot and all subsequent ones.
        int rank = 0;
        while (size > 0 || next < pending) {
            if (size == 0) {
                while (size < width && next < pending) {
                    admit(size);
                }
                rank = 0;
            }
""" + source[end:]
    source = source.replace("rx[r].project(vec[r])", "rx[r].project(vec[slot[i]])")
    source = source.replace("if (pivot < 0 || h * rate < qss_relaxation_threshold) {\n                break;",
                            "if (rank++ >= NumSpec || pivot < 0 || h * rate < qss_relaxation_threshold) {\n                size = 0;\n                continue;")
    source = source.replace("active[pivot] = active[--size];", """const int freed = slot[pivot];
            active[pivot] = active[--size];
            slot[pivot] = slot[size];""")
    source = source.replace("const auto* u = vec[r];", """amrex::Real u[NumSpec];
            for (int j = 0; j < NumSpec; ++j) {
                u[j] = vec[freed][j];
            }
            if (next < pending) {
                admit(freed);
            }""")
    source = source.replace("auto* v = vec[other];", "auto* v = vec[slot[i]];")
else:
    raise ValueError(name)
sys.stdout.write(source)
