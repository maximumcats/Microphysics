// Single-cell burn_cell study. All stages are forward QSS steps.
using Real = amrex::Real;
constexpr int stages = 18;
int timestep_iter = 0;
using Vector = std::array<Real, NumSpec>;
auto dot = [](const Vector &basis, const Vector &images) {
    Real s = 0;
    for (int j = 0; j < NumSpec; j++)
        s += basis[j] * images[j];
    return s;
};
// The QSS split gives a turnover frequency sum(k_i X_i) in 1/s.
// Summing destruction before cancellation keeps the scale finite in QSE.
// Evaluate once for the starting composition, including on a restart.
amrex::Array1D<Real, 1, NumSpec> loss0, gain0;
Real heat0;
if (feedback && num_timesteps == 0) {
    loss0 = f_minus_init;
    gain0 = f_plus_init;
    heat0 = dedt_init;
    ++saved_rhs;
} else {
    evaluate_rhs(state_0, loss0, gain0, heat0);
}
Real turnover = 0;
for (int n = 1; n <= NumSpec; ++n) {
    turnover += loss0(n);
}
if (!std::isfinite(turnover) || turnover < 0) {
    timestep_iter = integrator_rp::num_timestep_iters;
}
const Real spacing = budget / std::max(turnover, 1.e-40_rt);
// A failed *stage* first shortens the inner step. A failed extrapolation
// shortens the outer interval. Neither change survives an accepted step.
int parts = subdivisions;
// Try the entire interval for small initial turnover. Newly formed
// species can ignite even when the initial source is tiny.
const Real startup_dt = dt_sub;
bool trial = feedback && quick && num_timesteps == 0 &&
             dt <= integrator_rp::ode_max_dt && turnover * dt <= 1.e-3_rt;
if (trial) {
    dt_sub = dt;
    parts = 1;
}
int stride = 1;
constexpr int wide_stride = 32;
// Strong reactions conserve charge. Allow physical changes from weak
// reactions by subtracting the explicit source over the same interval.
auto charge_defect = [](const BurnT& before, const BurnT& after,
                        const auto& gain, const auto& loss, Real interval) {
    Real defect = 0;
    for (int j = 0; j < NumSpec; ++j) {
        const Real dx = after.xn[j] - before.xn[j];
        defect += (zion[j] / aion[j]) * (dx - interval * (gain(j+1) - loss(j+1)));
    }
    return std::abs(defect);
};
// A shorter extrapolation can reuse the same forward trajectory. The
// starting state and time are fixed throughout this outer retry loop.
Vector increments[stages], samples[stages];
auto sampled_state = state_0;
int cached_stride = 0, cached_split = 0;
for (; timestep_iter < integrator_rp::num_timestep_iters; ++timestep_iter) {
    if (trial && timestep_iter > 0) {
        trial = false;
        dt_sub = startup_dt;
        parts = subdivisions;
    }
    ++attempts;
    state = state_0;
    // Cover short intervals directly, without skipping any part of the burn.
    const Real sample = spacing * stride;
    const bool project = dt_sub > stages * sample;
    const int count = project ? stages :
        std::clamp(static_cast<int>(std::ceil(dt_sub / sample)), 1, stages);
    const Real h = project ? sample : dt_sub / count;
    const Real ratio = dt_sub / h;
    bool ok = true;
    Real err = 0;
    Vector projections[stages];
    // Pairing halves the QSS step without shortening the interval
    // sampled by the explicit filter. Both halves use the stock stages.
    const int split = std::max(parts, stride);
    const Real step = h / split;
    const Real tolerance = (project ? pc_limit : direct_limit) * (feedback ? 0.05_rt : 1._rt);
    const Real error_floor = feedback ? 1.e-5_rt : 1.e-30_rt;
    const bool reuse = feedback && project && stride == cached_stride && split == cached_split;
    if (reuse) {
        state = sampled_state;
        reused_steps += count * split;
    } else {
        cached_stride = 0;
    }
    for (int i = 0; i < count && ok && !reuse; ++i) {
        const auto start = state;
        for (int part = 0; part < split && ok; ++part) {
            ++micro_steps;
            auto old = state;
            amrex::Array1D<Real, 1, NumSpec> loss, gain;
            Real de;
            const Real now = t + i * h + part * step;
            const bool cached = feedback && i == 0 && part == 0;
            if (cached) {
                loss = loss0;
                gain = gain0;
                de = heat0;
                ++saved_rhs;
            }
            if (!predictor(old, loss, gain, de, now, step, state, cached)) {
                ok = false;
                break;
            }
            if (feedback) {
                // Relax the predictor supplied to the QSS corrector. The
                // weight vanishes with dt and approaches 1/2 for stiff sinks.
                for (int j = 0; j < NumSpec; ++j) {
                    const Real z = step * loss(j+1) / std::max(old.xn[j], 1.e-30_rt);
                    state.xn[j] += 0.5_rt * z / (1 + z) * (old.xn[j] - state.xn[j]);
                }
                normalize_abundances_burn(state);
                if (integrator_rp::call_eos_in_rhs) {
                    eos(eos_input_re, state);
                }
            }
            const auto pred = state;
            if (!corrector(old, loss, gain, de, now, step, state)) {
                ok = false;
                break;
            }
            if (feedback && charge_defect(old, state, gain, loss, step) > 2.e-6_rt) {
                ok = false;
                break;
            }
            for (int j = 0; j < NumSpec; ++j) {
                if (!std::isfinite(state.xn[j]) || !std::isfinite(pred.xn[j]) || state.xn[j] < 0) {
                    ok = false;
                    break;
                }
                if (trial && old.xn[j] < integrator_rp::atol_spec &&
                    std::abs(pred.xn[j] - state.xn[j]) > integrator_rp::atol_spec) {
                    ok = false;
                    break;
                }
                if (old.xn[j] >= integrator_rp::atol_spec) {
                    err = std::max(err, std::abs(pred.xn[j] - state.xn[j]) /
                                       std::max(state.xn[j], error_floor));
                }
            }
            // The running maximum cannot recover within this sample.
            if (feedback && err > tolerance) {
                ok = false;
            }
        }
        if (ok) {
            for (int j = 0; j < NumSpec; ++j) {
                increments[i][j] = state.xn[j] - start.xn[j];
                samples[i][j] = state.xn[j];
            }
        }
    }
    if (!ok || err > tolerance) {
        if (feedback && split < 96 && turnover * h > 1.e-3_rt) {
            parts = 2 * split;
            continue;
        }
        if (stride > 1) {
            stride = 1;
            parts = subdivisions;
        }
        dt_sub *= 0.5;
        continue;
    }
    // A short probe can be dominated by small differences between large
    // fluxes. Resample from the same state over a wider window only when
    // the last increment is small and the window fits in the interval.
    if (feedback && stride == 1 && project && dt_sub > stages * wide_stride * spacing) {
        Real change = 0;
        for (Real dx : increments[stages-1]) {
            change += std::abs(dx);
        }
        if (change < 3.e-7_rt) {
            stride = wide_stride;
            continue;
        }
    }
    if (project) {
        if (!reuse && feedback) {
            sampled_state = state;
            cached_stride = stride;
            cached_split = split;
        }
        for (int i = 0; i < stages; ++i) {
            for (int j = 0; j < NumSpec; ++j) {
                projections[i][j] = samples[i][j] + (ratio - i - 1) * increments[i][j];
            }
        }
        // Extrapolate each recorded forward increment to the same endpoint.
        // Filter curvature in the recorded trajectory, using the newest
        // projected value as anchor. No RHS at the unknown endpoint.

        Vector basis[stages], images[stages], curvature{}, endpoint = projections[stages - 1];
        for (int j = 0; j < NumSpec; j++)
            curvature[j] = increments[stages - 1][j] - increments[stages - 2][j];
        int k = 0;
        for (int i = stages - 2; i >= 1; i--) {
            for (int j = 0; j < NumSpec; j++) {
                basis[k][j] = increments[i][j] - increments[i - 1][j] - increments[stages - 1][j] +
                              increments[stages - 2][j];
                images[k][j] = projections[i][j] - projections[stages - 1][j];
            }
            for (int l = 0; l < k; l++) {
                Real w = dot(basis[k], basis[l]);
                for (int j = 0; j < NumSpec; j++) {
                    basis[k][j] -= w * basis[l][j];
                    images[k][j] -= w * images[l][j];
                }
            }
            Real len = std::sqrt(dot(basis[k], basis[k]));
            if (len < cutoff)
                continue;
            for (int j = 0; j < NumSpec; j++) {
                basis[k][j] /= len;
                images[k][j] /= len;
            }
            Real w = dot(curvature, basis[k]);
            for (int j = 0; j < NumSpec; j++)
                endpoint[j] -= w * images[k][j];
            k++;
        }
        for (int j = 0; j < NumSpec; j++) {
            if (!std::isfinite(endpoint[j]) || endpoint[j] < (feedback ? -1.e-10_rt : 0.0_rt) ||
                std::abs(endpoint[j] - state.xn[j]) > change_limit * (state.xn[j] + 1.e-4))
                ok = false;
            state.xn[j] = feedback ? std::max(endpoint[j], 1.e-30_rt) : endpoint[j];
        }
        if (!ok) {
            if (stride > 1 && dt_sub <= 2 * stages * stride * spacing) {
                stride = 1;
                parts = subdivisions;
            }
            dt_sub *= 0.5;
            continue;
        }
        Real sum = -1;
        for (auto v : state.xn)
            sum += v;
        normalize_abundances_burn(state);
        if (feedback && (!std::isfinite(sum) || std::abs(sum) > 1.e-4_rt ||
                         charge_defect(state_0, state, gain0, loss0, dt_sub) > 2.e-5_rt)) {
            dt_sub *= 0.5_rt;
            continue;
        }
        peak_drift = std::max(peak_drift, std::abs(sum));
    }
    // Use the actual composition change for nuclear energy. Include the
    // thermal neutrino losses using the same prescription as the RHS.
    Real nu = 0;
#ifdef NEUTRINOS
    Real dT = 0, drho = 0, dA = 0, dZ = 0;
    neutrino_cooling<0>(state.T, state.rho, state.abar, state.zbar, nu, dT, drho, dA, dZ);
#endif
    state.e = state_0.e - dt_sub * nu;
    for (int j = 0; j < NumSpec; j++)
        state.e +=
            C::Legacy::enuc_conv2 * network::mion(j + 1) / aion[j] * (state.xn[j] - state_0.xn[j]);
    if (integrator_rp::call_eos_in_rhs) {
        if (!std::isfinite(state.e) || std::abs(state.e - state_0.e) > 0.1_rt * std::abs(state_0.e)) {
            dt_sub *= 0.5_rt;
            continue;
        }
        eos(eos_input_re, state);
        if (!std::isfinite(state.T) || std::abs(state.T - state_0.T) > 0.02_rt * state_0.T) {
            dt_sub *= 0.5_rt;
            continue;
        }
    }
    if (project) {
        ++projected;
        (stride == 1 ? ordinary_steps : wide_steps) += count * split;
        min_spacing = std::min(min_spacing, h);
        max_spacing = std::max(max_spacing, h);
    } else {
        direct_steps += count * split;
    }
    break;
}
