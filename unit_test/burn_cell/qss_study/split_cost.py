"""Separate flux calculation from sparse assembly in a disposable serial build."""
import sys
s = sys.stdin.read()
a = s.index('        qss_timer timer{1};')
b = s.index('        constexpr int nr', a)
c = s.index('                if (f == 0', b)
s = s[:a] + s[a:b].replace('        qss_timer timer{1};','') + '''
        amrex::Real forward[Rates::NumRates], reverse[Rates::NumRates];
        {
        qss_timer timer{1};
''' + s[b:c] + '''
                forward[n-1] = f;
                reverse[n-1] = b;
            }
        });
        }
        qss_timer timer{2};
        amrex::constexpr_for<1, Rates::NumRates + 1>([&](auto n) {
            constexpr auto r = rhs_data(n);
            if constexpr (qss_has_direction<n>()) {
                const auto f = forward[n-1], b = reverse[n-1];
''' + s[c:]
s = s.replace('        qss_timer timer{0};','').replace('        qss_timer timer{2};\n        for (int j', '        for (int j')
s = s.replace('        fill_energy_state(burn_state, rhs_state);','''        {
            qss_timer timer{0};
            fill_energy_state(burn_state, rhs_state);
        }''')
assert s.count('qss_timer timer{') == 3
sys.stdout.write(s)
