#ifndef actual_integrator_H
#define actual_integrator_H

#include <network.H>
#include <actual_network.H>
#ifdef NEW_NETWORK_IMPLEMENTATION
#include <rhs.H>
#else
#include <actual_rhs.H>
#endif
#include <burn_type.H>
#include <eos_type.H>
#include <eos.H>
#include <extern_parameters.H>
#include <integrator_data.H>

// Freeze one fast reaction A + m B <=> D during an outer step. A zero
// index selects ordinary QSS, including on networks with only net rates.
struct pe_capture_t {
    int index = 0;
#ifdef NEW_NETWORK_IMPLEMENTATION
    int a = 0, b = 0, d = 0, m = 1;
    amrex::Real kf = 0, kr = 0, q = 0, min_dt = 0;

    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    amrex::Real forward (amrex::Real ya, amrex::Real yb) const
    {
        return kf * ya * yb * (m == 2 ? yb : 1.0_rt);
    }

    // Minus the derivative of the net flux with respect to progress.
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    amrex::Real frequency (amrex::Real ya, amrex::Real yb) const
    {
        return kr + kf * (m == 2 ? yb * (yb + 4 * ya) : ya + yb);
    }
#endif

    template <typename BurnT>
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    bool restore ([[maybe_unused]] BurnT& state) const
    {
#ifdef NEW_NETWORK_IMPLEMENTATION
        if (index == 0) {
            return true;
        }
        const auto ya = state.xn[a] * aion_inv[a];
        const auto yb = state.xn[b] * aion_inv[b];
        const auto yd = state.xn[d] * aion_inv[d];
        const auto net = forward(ya, yb) - kr * yd;
        const auto slope = frequency(ya, yb);

        // kf (ya-x) (yb-m x)^m = kr (yd+x). For m=1 rationalize
        // the smaller quadratic root. For m=2 use the tangent at x=0
        // and check the residual explicitly instead of solving a cubic.
        amrex::Real x;
        if (m == 1) {
            const auto diff = kf * (ya - yb);
            const auto disc = diff * diff + kr * (kr + 2 * kf * (ya + yb + 2 * yd));
            x = 2 * net / (slope + std::sqrt(disc));
        } else {
            x = net / slope;
        }
        if (!amrex::Math::isfinite(x) || x > ya || m * x > yb || x < -yd) {
            return false;
        }
        const auto f = forward(ya - x, yb - m * x);
        const auto r = kr * (yd + x);
        if (std::abs(f - r) > 0.01_rt * amrex::max(f, r)) {
            return false;
        }

        // A single extent conserves both mass and charge.
        state.xn[a] -= aion[a] * x;
        state.xn[b] -= m * aion[b] * x;
        state.xn[d] += aion[d] * x;
        state.e += q * x;
#endif
        return true;
    }
};

// Rates at one composition and temperature. Species rates are dX/dt.
struct qss_rates_t {
    amrex::Array1D<amrex::Real, 1, NumSpec> gain, loss;
    amrex::Real dedt;
    pe_capture_t pe;
};

// A startup trial covers the entire burn in one pair. Direct steps
// integrate to the target. Projected steps sample only the beginning.
enum class qss_step_type { startup, direct, projected };

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void clean_state (BurnT& state)
{
    // Renormalize the abundances.

    normalize_abundances_burn(state);

    // Evaluate the EOS to get T from e.

    if (integrator_rp::call_eos_in_rhs) {
        eos(eos_input_re, state);
    }

    // Ensure that the temperature always stays within reasonable limits.

    state.T = amrex::min(integrator_rp::MAX_TEMP, amrex::max(state.T, EOSData::mintemp));
}

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void initialize_state (BurnT& state)
{
    // We assume that (rho, T) coming in are valid, do an EOS call
    // to fill the rest of the thermodynamic variables.

    eos(eos_input_rt, state);

    state.success = true;
    state.error_code = IERR_SUCCESS;

    state.time = 0.0;
    state.n_rhs = 0;
    state.n_step = 0;

    // Initialize ydot to zero for Strang burn.

    for (int n = 0; n < SVAR; ++n) {
        state.ydot_a[n] = 0;
    }
}

#ifdef NEW_NETWORK_IMPLEMENTATION
// Match the initial state in RHS::rhs so energy conversion can depend
// on the starting thermodynamic state as well as composition.
template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void fill_energy_state (const BurnT& burn_state, RHS::rhs_state_t<amrex::Real>& rhs_state)
{
    using namespace RHS;

    rhs_state.rho = burn_state.rho;
    rhs_state.eta = burn_state.eta;
    rhs_state.y_e = burn_state.y_e;

    // Convert X to Y.
    for (int n = 1; n <= NumSpec; ++n) {
        rhs_state.y(n) = burn_state.xn[n-1] * aion_inv[n-1];
    }

#ifdef SCREENING
    // Set up the state data, which is the same for all screening factors.
    fill_plasma_state(rhs_state.pstate, burn_state.T, burn_state.rho, rhs_state.y);
#endif

    // Initialize the rate temperature term.
    rhs_state.tf = get_tfactors(burn_state.T);
    if (use_tables) {
        rhs_state.tab.initialize(burn_state.T);
    }
}

// Do not infer stoichiometry from rate names. Exclude intermediates,
// weak reactions and effective rates with non-mass-action exponents.
AMREX_GPU_HOST_DEVICE AMREX_INLINE
constexpr bool is_pe_capture (const RHS::rhs_t& r)
{
    return r.species_A > 0 && r.species_A <= NumSpec &&
           r.species_B > 0 && r.species_B <= NumSpec &&
           r.species_D > 0 && r.species_D <= NumSpec &&
           r.species_A != r.species_B && r.species_A != r.species_D && r.species_B != r.species_D &&
           r.species_C < 0 && r.species_E < 0 && r.species_F < 0 &&
           r.number_A == 1 && r.number_D == 1 && (r.number_B == 1 || r.number_B == 2) &&
           r.exponent_A == 1 && r.exponent_D == 1 && r.exponent_B == r.number_B;
}

template <int n>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
RHS::rate_t<amrex::Real> capture_rate (const RHS::rhs_state_t<amrex::Real>& state)
{
    RHS::rate_t<amrex::Real> rate{};
    if constexpr (n > 0) {
        RHS::construct_rate<n>(state, rate);
    }
    return rate;
}

// On entry to a step, select at most one capture accounting for most
// of the gross destruction. On subsequent evaluations recompute just
// that reaction at the new state. Keep the full network RHS unchanged.
template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void filter_capture (const BurnT& state, qss_rates_t& rates, int selected,
                     amrex::Real dt = 0, amrex::Real turnover = 0)
{
    constexpr amrex::Real dominance = 0.9_rt;
    constexpr amrex::Real balance = 0.001_rt;
    constexpr amrex::Real min_relaxations = 10;
    amrex::constexpr_for<1, Rates::NumRates+1>([&] (auto n) {
        constexpr auto r = RHS::rhs_data(n);
        if constexpr (is_pe_capture(r)) {
            constexpr int a = r.species_A - 1;
            constexpr int b = r.species_B - 1;
            constexpr int d = r.species_D - 1;
            constexpr int m = r.exponent_B;
            if (rates.pe.index || (selected && selected != n) ||
                aion[a] + m * aion[b] != aion[d] || zion[a] + m * zion[b] != zion[d]) {
                return;
            }
            // Reject most candidates using only the species totals.
            if (!selected && rates.gain(d+1) + rates.loss(d+1) < dominance * turnover) {
                return;
            }
            RHS::rhs_state_t<amrex::Real> rs;
            fill_energy_state(state, rs);
            auto k = capture_rate<n>(rs);
            auto k1 = capture_rate<r.additional_reaction_1>(rs);
            auto k2 = capture_rate<r.additional_reaction_2>(rs);
            auto k3 = capture_rate<r.additional_reaction_3>(rs);
            RHS::postprocess_rate<n>(rs, k, k1, k2, k3);
            if constexpr (m == 2 && r.apply_identical_particle_factor) {
                k.fr *= 0.5_rt;
            }
            pe_capture_t g{n, a, b, d, m, k.fr, k.rr};
            const auto f = g.forward(rs.y(a+1), rs.y(b+1));
            const auto rev = k.rr * rs.y(d+1);
            if (!(f > 0 && rev > 0)) {
                return;
            }
            if (!selected && (aion[d] * (f + rev) < dominance * turnover ||
                              std::abs(f - rev) > balance * amrex::max(f, rev) ||
                              dt * g.frequency(rs.y(a+1), rs.y(b+1)) < min_relaxations)) {
                return;
            }
            g.q = RHS::ener_gener_rate<d+1>(rs, 1.0_rt) -
                  RHS::ener_gener_rate<a+1>(rs, 1.0_rt) -
                  m * RHS::ener_gener_rate<b+1>(rs, 1.0_rt);
            if (!selected) {
                g.min_dt = amrex::max(1 / turnover, min_relaxations / g.frequency(rs.y(a+1), rs.y(b+1)));
            }
            rates.pe = g;
            // Remove only the fast flux. Roundoff in a nearly complete
            // cancellation can otherwise produce a negative rate.
            rates.loss(a+1) = amrex::max(0.0_rt, rates.loss(a+1) - aion[a] * f);
            rates.loss(b+1) = amrex::max(0.0_rt, rates.loss(b+1) - m * aion[b] * f);
            rates.loss(d+1) = amrex::max(0.0_rt, rates.loss(d+1) - aion[d] * rev);
            rates.gain(a+1) = amrex::max(0.0_rt, rates.gain(a+1) - aion[a] * rev);
            rates.gain(b+1) = amrex::max(0.0_rt, rates.gain(b+1) - m * aion[b] * rev);
            rates.gain(d+1) = amrex::max(0.0_rt, rates.gain(d+1) - aion[d] * f);
            rates.dedt -= g.q * (f - rev);
        }
    });
}
#endif

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
qss_rates_t evaluate_rhs (BurnT& state, int& calls, [[maybe_unused]] int selected = 0)
{
    // Include rejected trials in the reported cost.
    ++calls;
    qss_rates_t rates;
#ifdef NEW_NETWORK_IMPLEMENTATION
    // Call the RHS with a special array that will record both the positive and negative
    // contributions to each integration quantity.

    constexpr int int_neqs = integrator_neqs<BurnT>();

    amrex::Array1D<amrex::Real, 1, 2 * int_neqs> ydot;
    RHS::rhs(state, ydot);

    // Now unpack the positive and negative contributions.

    for (int n = 1; n <= NumSpec; ++n) {
        rates.gain(n) = ydot(2 * n - 1) * aion[n-1];
        rates.loss(n) = ydot(2 * n) * aion[n-1];
    }

    rates.dedt = ydot(2 * net_ienuc - 1) - ydot(2 * net_ienuc);
    if (selected) {
        filter_capture(state, rates, selected);
    }
#else
    // A net rate admits a minimal nonnegative split. It preserves the
    // instantaneous derivative but loses simultaneous production and loss.
    amrex::Array1D<amrex::Real, 1, neqs> ydot{};
    actual_rhs(state, ydot);
    for (int n = 1; n <= NumSpec; ++n) {
        const amrex::Real dxdt = aion[n-1] * ydot(n);
        rates.gain(n) = amrex::max(dxdt, 0.0_rt);
        rates.loss(n) = amrex::max(-dxdt, 0.0_rt);
    }
    rates.dedt = ydot(net_ienuc);
#endif
    return rates;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real alpha (const amrex::Real& r)
{
    // Evaluate alpha (Guidry et al. paper II, Equation 4)
    // Note the first term in the numerator has a typo,
    // compare to Equation 39 of Mott et al. 2000.

    if (std::abs(r) <= 1.e-30_rt) { // Protect against underflow
        return 1.0_rt; // Limit for r -> 0
    }
    else if (std::abs(r) >= 1.e30_rt) { // Protect against overflow
        return 0.5_rt; // Limit for r -> infinity
    }
    else {
        amrex::Real r2 = r * r;
        amrex::Real r3 = r2 * r;
        amrex::Real a = (180.0_rt * r3 + 60.0_rt * r2 + 11.0_rt * r + 1.0_rt);
        a /= (360.0_rt * r3 + 60.0_rt * r2 + 12.0_rt * r + 1.0_rt);
        return a;
    }
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool valid_abundance (amrex::Real initial, amrex::Real x)
{
    const auto tol = integrator_rp::species_tolerance;
    return amrex::Math::isfinite(x) &&
           (initial < integrator_rp::atol_spec || (x >= -tol && x <= 1.0_rt + tol));
}

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool predictor (const BurnT& state_0, const qss_rates_t& rates,
                amrex::Real dt, BurnT& state)
{
    // Guidry et al. II, Eq. 5. Write dX/dt = f_plus - k X, where
    // k = f_minus / X is held fixed during the predictor. The corrector
    // reevaluates both rates at the damped predicted composition.

    for (int n = 1; n <= NumSpec; ++n)
    {
        amrex::Real X_0 = state_0.xn[n-1];
        amrex::Real k_0 = rates.loss(n) / amrex::max(X_0, integrator_rp::SMALL_X_SAFE);
        amrex::Real r_0 = 1.0_rt / amrex::max(k_0 * dt, 1.0e-50_rt);
        amrex::Real alpha_0 = alpha(r_0);

        // Weight the QSS increment by 1 for a slow sink and 1/2 for
        // a stiff sink. Apply the damping before normalization so the
        // corrector only needs one EOS evaluation of the predictor.
        const auto z = dt * k_0;
        const auto damping = 1.0_rt - 0.5_rt * z / (1.0_rt + z);
        const auto dXdt = (rates.gain(n) - k_0 * X_0) / (1.0_rt + alpha_0 * k_0 * dt);
        state.xn[n-1] = X_0 + dt * dXdt * damping;
        if (!valid_abundance(X_0, state.xn[n-1])) {
            return false;
        }
    }
    state.e = state_0.e + dt * rates.dedt;
    if (!rates.pe.restore(state)) { return false; }
    clean_state(state);
    return true;
}

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool corrector (const BurnT& state_0, const qss_rates_t& rates,
                amrex::Real dt, BurnT& state, int& calls)
{
    // Re-evaluate temperature-sensitive rates at the predicted state
    // (Mott et al., section 4).
    const auto predicted = evaluate_rhs(state, calls, rates.pe.index);
    if (predicted.pe.index != rates.pe.index) {
        return false;
    }

    // Compute the corrector state as an in-place update on the predictor.

    for (int n = 1; n <= NumSpec; ++n)
    {
        amrex::Real X_0 = state_0.xn[n-1];
        amrex::Real X_p = state.xn[n-1];
        amrex::Real k_0 = rates.loss(n) / amrex::max(X_0, integrator_rp::SMALL_X_SAFE);
        amrex::Real k_p = predicted.loss(n) / amrex::max(X_p, integrator_rp::SMALL_X_SAFE);
        amrex::Real k_bar = 0.5_rt * (k_p + k_0);
        amrex::Real r_bar = 1.0_rt / amrex::max(k_bar * dt, 1.0e-50_rt);
        amrex::Real alpha_bar = alpha(r_bar);
        amrex::Real f_plus_tilde = alpha_bar * predicted.gain(n) + (1.0_rt - alpha_bar) * rates.gain(n);

        amrex::Real dXdt = (f_plus_tilde - k_bar * X_0) / (1.0_rt + alpha_bar * k_bar * dt);
        state.xn[n-1] = X_0 + dt * dXdt;

        if (!valid_abundance(X_0, state.xn[n-1])) {
            return false;
        }
    }

    // Normalization can shift mass between species with different Z/A.
    // Use the squared variance of Z/A as an empirical weight. This
    // tightens the check for heterogeneous mixtures while suppressing
    // sensitivity to trace species in nearly uniform Z/A material.
    amrex::Real drift = -1.0_rt;
    amrex::Real mean = 0.0_rt;
    amrex::Real second = 0.0_rt;
    for (int j = 0; j < NumSpec; ++j) {
        drift += state.xn[j];
        const amrex::Real za = zion[j] / aion[j];
        mean += state_0.xn[j] * za;
        second += state_0.xn[j] * za * za;
    }
    const amrex::Real variance = second - mean * mean;
    constexpr amrex::Real max_weighted_drift = 2.5e-11_rt;
    if (std::abs(drift) * variance * variance > max_weighted_drift) {
        return false;
    }
    state.e = state_0.e + dt * (0.5_rt * (rates.dedt + predicted.dedt));

    if (!predicted.pe.restore(state)) { return false; }
    clean_state(state);

    return true;
}

// Only a split RHS gives a turnover frequency before cancellation.
#ifdef NEW_NETWORK_IMPLEMENTATION
constexpr bool qss_has_split_rates = true;
#else
constexpr bool qss_has_split_rates = false;
#endif
constexpr int qss_components = NumSpec + (qss_has_split_rates ? 0 : 1);
// For a net-only RHS the energy increment includes any weak losses.
// Carry it through the same linear combinations as X, but keep dot
// products in composition space so the units of energy do not matter.
using qss_vector_t = amrex::GpuArray<amrex::Real, qss_components>;
constexpr int qss_stages = 18;
constexpr int qss_wide_stride = 32;

AMREX_GPU_HOST_DEVICE AMREX_INLINE
amrex::Real composition_dot (const qss_vector_t& x, const qss_vector_t& y)
{
    amrex::Real sum = 0;
    for (int j = 0; j < NumSpec; ++j) {
        sum += x[j] * y[j];
    }
    return sum;
}

// One predictor-corrector pair. Projected samples can use a looser
// discrepancy limit because the endpoint is checked independently.
template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool forward_pair (BurnT& state, const qss_rates_t& rates, amrex::Real dt,
                   qss_step_type type, int& calls)
{
    const auto old = state;
    if (!predictor(old, rates, dt, state)) {
        return false;
    }
    const auto predicted = state;
    if (!corrector(old, rates, dt, state, calls)) {
        return false;
    }

    constexpr amrex::Real direct_factor = 0.15_rt;
    constexpr amrex::Real projected_factor = 0.75_rt;
    const auto factor = type == qss_step_type::projected ? projected_factor : direct_factor;
    const auto tolerance = factor * integrator_rp::predictor_corrector_tolerance;
    constexpr amrex::Real abundance_floor = 1.e-5_rt;
    constexpr amrex::Real net_trace_tolerance = 1.e-9_rt;
    for (int j = 0; j < NumSpec; ++j) {
        amrex::Real x = state.xn[j];
        amrex::Real diff = std::abs(predicted.xn[j] - x);
        if (!amrex::Math::isfinite(diff) || x < 0) {
            return false;
        }
        if (old.xn[j] >= integrator_rp::atol_spec) {
            if (diff / amrex::max(x, abundance_floor) > tolerance) {
                return false;
            }
        } else if ((type == qss_step_type::startup && diff > integrator_rp::atol_spec) ||
                   (!qss_has_split_rates && diff > net_trace_tolerance)) {
            // Newly produced species can ignite during startup. For net
            // rates the missing turnover also warrants an absolute check
            // on trace species throughout each forward trajectory.
            return false;
        }
    }
    return true;
}

// Store the initial composition and one endpoint per sampling interval.
// Only net-rate networks need a separate energy component.
struct qss_history_t {
    qss_vector_t y[qss_stages+1];

    template <typename BurnT>
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    void save (int i, const BurnT& state)
    {
        for (int j = 0; j < NumSpec; ++j) {
            y[i][j] = state.xn[j];
        }
        if constexpr (!qss_has_split_rates) {
            y[i][NumSpec] = state.e;
        }
    }

    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    amrex::Real delta (int i, int j) const
    {
        return y[i][j] - y[i-1][j];
    }

    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    amrex::Real last_change () const
    {
        amrex::Real change = 0;
        for (int j = 0; j < NumSpec; ++j) {
            change += std::abs(delta(qss_stages, j));
        }
        return change;
    }
};

// Let y_i be the state at i*h, d_i = y_i - y_(i-1), and r = dt/h.
// Each sample predicts p_i = y_i + (r-i)*d_i at the requested time.
// A constant slope gives zero curvature c_i = d_i - d_(i-1).
//
// Starting at the last prediction p_N, choose a combination of earlier
// predictions that minimizes the residual curvature in composition space.
// Modified Gram-Schmidt turns c_i - c_N into orthonormal directions q_k.
// Apply the same operations to p_i - p_N to get the images v_k. Then
//
//     endpoint = p_N - sum_k dot(c_N, q_k) * v_k.
//
// Energy follows the same linear combination but never enters the dot
// products. Discard nearly dependent directions to avoid amplifying noise.
template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool extrapolate (BurnT& state, const qss_history_t& history, amrex::Real ratio)
{
    constexpr amrex::Real min_direction_norm = 1.e-11_rt;
    constexpr int last = qss_stages;
    qss_vector_t basis[last-2], images[last-2], curvature, anchor, endpoint;
    for (int j = 0; j < qss_components; ++j) {
        curvature[j] = history.delta(last, j) - history.delta(last-1, j);
        anchor[j] = history.y[last][j] + (ratio - last) * history.delta(last, j);
    }
    endpoint = anchor;
    int k = 0;
    for (int i = last - 1; i >= 2; --i) {
        for (int j = 0; j < qss_components; ++j) {
            const auto change = history.delta(i, j);
            basis[k][j] = change - history.delta(i-1, j) -
                          history.delta(last, j) + history.delta(last-1, j);
            images[k][j] = history.y[i][j] + (ratio - i) * change - anchor[j];
        }
        for (int l = 0; l < k; ++l) {
            amrex::Real w = composition_dot(basis[k], basis[l]);
            for (int j = 0; j < qss_components; ++j) {
                basis[k][j] -= w * basis[l][j];
                images[k][j] -= w * images[l][j];
            }
        }
        amrex::Real len = std::sqrt(composition_dot(basis[k], basis[k]));
        if (len < min_direction_norm) {
            continue;
        }
        for (int j = 0; j < qss_components; ++j) {
            basis[k][j] /= len;
            images[k][j] /= len;
        }
        amrex::Real w = composition_dot(curvature, basis[k]);
        for (int j = 0; j < qss_components; ++j) {
            endpoint[j] -= w * images[k][j];
        }
        ++k;
    }

    if constexpr (!qss_has_split_rates) {
        state.e = endpoint[NumSpec];
    }
    // Bound the displacement relative to the last observed composition.
    constexpr amrex::Real negative_tolerance = 1.e-10_rt;
    constexpr amrex::Real max_relative_change = 0.2_rt;
    constexpr amrex::Real trace_scale = 1.e-4_rt;
    amrex::Real drift = -1;
    for (int j = 0; j < NumSpec; ++j) {
        if (!amrex::Math::isfinite(endpoint[j]) || endpoint[j] < -negative_tolerance ||
            std::abs(endpoint[j] - state.xn[j]) > max_relative_change * (state.xn[j] + trace_scale)) {
            return false;
        }
        state.xn[j] = amrex::max(endpoint[j], 1.e-30_rt);
        drift += state.xn[j];
    }
    normalize_abundances_burn(state);
    constexpr amrex::Real max_mass_error = 1.e-4_rt;
    return std::abs(drift) <= max_mass_error;
}

// Recompute the nuclear energy from the accepted composition increment.
// Integrating the sampled energy rate over the projected interval can
// otherwise leave temperature inconsistent with the composition.
template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool update_energy (const BurnT& start, BurnT& state, [[maybe_unused]] amrex::Real interval,
                    qss_step_type type, [[maybe_unused]] amrex::Real turnover)
{
    // Net rates include network-specific losses. Use their integrated
    // energy directly. A projected endpoint still needs a fresh EOS call.
    bool needs_eos = type == qss_step_type::projected;
#ifdef NEW_NETWORK_IMPLEMENTATION
    // Avoid subtracting almost identical abundances for very short burns.
    constexpr amrex::Real cancellation_limit = 1.e-10_rt;
    if (type != qss_step_type::startup || turnover * interval >= cancellation_limit) {
        needs_eos = true;
        amrex::Real nu = 0;
#ifdef NEUTRINOS
        amrex::Real dT = 0, drho = 0, dA = 0, dZ = 0;
        neutrino_cooling<0>(state.T, state.rho, state.abar, state.zbar, nu, dT, drho, dA, dZ);
#endif
        state.e = start.e - interval * nu;
        // Ask the network for energy per unit molar abundance change.
        // Some networks prescribe a density-dependent Q value.
        RHS::rhs_state_t<amrex::Real> rhs_state;
        fill_energy_state(start, rhs_state);
        amrex::constexpr_for<1, NumSpec+1>([&] (auto n) {
            constexpr int species = n;
            amrex::Real q = RHS::ener_gener_rate<species>(rhs_state, 1.0_rt);
            state.e += q / aion[species-1] * (state.xn[species-1] - start.xn[species-1]);
        });
    }
#endif
    if (!amrex::Math::isfinite(state.e)) {
        return false;
    }
    if (integrator_rp::call_eos_in_rhs) {
        constexpr amrex::Real max_energy_change = 0.1_rt;
        constexpr amrex::Real max_temperature_change = 0.02_rt;
        if (std::abs(state.e - start.e) > max_energy_change * std::abs(start.e)) {
            return false;
        }
        if (needs_eos) {
            eos(eos_input_re, state);
        }
        if (!amrex::Math::isfinite(state.T) || state.T > integrator_rp::MAX_TEMP ||
            std::abs(state.T - start.T) > max_temperature_change * start.T) {
            return false;
        }
    }
    return true;
}

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool sample_interval (BurnT& state, const qss_rates_t& initial, amrex::Real h,
                      int count, int substeps, qss_step_type type,
                      qss_history_t& history, int& calls)
{
    const amrex::Real dt = h / substeps;
    auto rates = initial;
    for (int i = 0; i < count; ++i) {
        if (type == qss_step_type::projected) {
            history.save(i, state);
        }
        for (int part = 0; part < substeps; ++part) {
            if (i != 0 || part != 0) {
                rates = evaluate_rhs(state, calls, initial.pe.index);
                if (rates.pe.index != initial.pe.index) {
                    return false;
                }
            }
            if (!forward_pair(state, rates, dt, type, calls)) {
                return false;
            }
        }
    }
    if (type == qss_step_type::projected) {
        history.save(count, state);
    }
    return true;
}

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool qss_step (BurnT& state, const BurnT& start, const qss_rates_t& rates,
               amrex::Real time, amrex::Real duration, amrex::Real& dt, int& calls)
{
    // A split RHS retains turnover information near equilibrium.
    // A net-only RHS gives a lower bound. For either interface we
    // refine the sampling interval if a forward pair fails.
    amrex::Real turnover = 0;
    for (int n = 1; n <= NumSpec; ++n) {
        turnover += rates.loss(n);
    }
    if (!amrex::Math::isfinite(turnover) || turnover < 0) {
        return false;
    }

    // Turnover times dt estimates the mass fraction processed by the burn.
    constexpr amrex::Real startup_limit = 1.e-3_rt;
    constexpr amrex::Real sample_turnover = 1.4_rt;
    constexpr amrex::Real min_sample_change = 3.e-7_rt;

    auto initial = rates;
#ifdef NEW_NETWORK_IMPLEMENTATION
    const auto full_turnover = turnover;
    if (dt * turnover > 1) {
        filter_capture(start, initial, 0, dt, turnover);
        if (initial.pe.index) {
            turnover = 0;
            for (int n = 1; n <= NumSpec; ++n) {
                turnover += initial.loss(n);
            }
            // Shared reactants still couple the slower reactions. Limit
            // the increase in sample spacing when removing a fast pair.
            turnover = amrex::max(turnover, full_turnover / 4);
        }
    }
#endif
    amrex::Real spacing = sample_turnover / amrex::max(turnover, 1.e-40_rt);
    int stride = 1;
    qss_history_t history;
    auto sampled = start;
    bool reuse_samples = false;
    for (int attempt = 0; attempt < integrator_rp::num_timestep_iters; ++attempt) {
#ifdef NEW_NETWORK_IMPLEMENTATION
        if (initial.pe.index && dt < initial.pe.min_dt) {
            initial = rates;
            turnover = full_turnover;
            spacing = sample_turnover / turnover;
            reuse_samples = false;
            stride = 1;
        }
#endif
        // First try the entire burn in one pair. On failure the next
        // attempt uses the initial timestep chosen by actual_integrator.
        if (!initial.pe.index && attempt == 0 && time == 0 && duration > 0 &&
            duration <= integrator_rp::ode_max_dt && turnover * duration <= startup_limit) {
            constexpr auto type = qss_step_type::startup;
            if (forward_pair(state, rates, duration, type, calls) &&
                update_energy(start, state, duration, type, turnover)) {
                dt = duration;
                return true;
            }
            continue;
        }
        if (time + dt <= time || spacing <= 0) {
            return false;
        }

        // Direct steps cover dt. For longer intervals we only sample
        // the beginning, keeping the individual forward steps small.
        const auto sample = spacing * stride;
        const bool project = dt > qss_stages * sample;
        const auto type = project ? qss_step_type::projected : qss_step_type::direct;
        const int count = project ? qss_stages : amrex::max(1, static_cast<int>(std::ceil(dt / sample)));
        const auto h = project ? sample : dt / count;
        const int substeps = amrex::max(2, stride);
        if (!reuse_samples) {
            state = start;
            if (!sample_interval(state, initial, h, count, substeps, type, history, calls)) {
                // Refine the forward steps without shrinking the target dt.
                spacing = 0.5_rt * h / stride;
                continue;
            }
            if (project) {
                // Near equilibrium large opposing fluxes can leave tiny
                // increments. Observe a longer window before extrapolating.
                if (qss_has_split_rates && stride == 1 &&
                    dt > count * qss_wide_stride * spacing &&
                    history.last_change() < min_sample_change) {
                    stride = qss_wide_stride;
                    continue;
                }
                sampled = state;
            }
        } else {
            state = sampled;
        }

        // A direct step is already at the target time.
        const bool valid = !project || (extrapolate(state, history, dt / h) && initial.pe.restore(state));
        if (valid && update_energy(start, state, dt, type, turnover)) {
            return true;
        }

        // Shorten the target interval. Reuse the trajectory only while
        // the target is still beyond the last sample.
        dt *= integrator_rp::dt_cut_factor;
        reuse_samples = project && dt > count * h;
        if (!reuse_samples) {
            stride = 1;
        }
    }
    return false;
}

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void actual_integrator (BurnT& state, amrex::Real dt, const bool is_retry=false)
{
    initialize_state(state);

    amrex::Real T_in = state.T;
    amrex::Real e_in = state.e;
    amrex::Real xn_in[NumSpec];
    for (int n = 0; n < NumSpec; ++n) {
        xn_in[n] = state.xn[n];
    }

    amrex::Real t = 0.0;

    // Start the guess for the timestepping by evaluating the RHS and
    // choose a dt that is some fraction of (X / dX/dt). The exception
    // will be cases where F_plus >> F_minus (see Mott 1999, Equation 3.40).

    int calls = 0;
    auto rates = evaluate_rhs(state, calls);
    amrex::Real dt_sub = dt;

    for (int n = 1; n <= NumSpec; ++n) {
        if (xn_in[n-1] >= integrator_rp::atol_spec) {
            dt_sub = amrex::min(dt_sub, xn_in[n - 1] / amrex::max(std::abs(rates.gain(n) - rates.loss(n)), 1.e-50_rt));
        }
    }

    dt_sub *= integrator_rp::dt_init_fraction;

    dt_sub = amrex::min(dt_sub, integrator_rp::ode_max_dt);

    // When checking the integration time to see if we're done,
    // be careful with roundoff issues.

    const amrex::Real timestep_safety_factor = 1.0e-12_rt;

    int num_timesteps = 0;

    while (t < (1.0_rt - timestep_safety_factor) * dt && num_timesteps < integrator_rp::ode_max_steps)
    {
        // Start the step with a guess that is a small factor above the previous timestep.

        dt_sub *= integrator_rp::dt_max_change_factor;

        dt_sub = amrex::min(dt_sub, integrator_rp::ode_max_dt);

        // Prevent the timestep from overshooting the final time.

        if (t + dt_sub > dt) {
            dt_sub = dt - t;
        }

        // Make a copy of the old-time state, which does not change in the iterations.

        BurnT state_0 = state;

        // Reuse the initial RHS on the first step. Keep work
        // counters independent of the transient predictor states.
        if (num_timesteps > 0) {
            rates = evaluate_rhs(state_0, calls);
        }
        if (!qss_step(state, state_0, rates, t, dt, dt_sub, calls)) {
            state = state_0;
            state.success = false;
            state.error_code = IERR_CORRECTOR_CONVERGENCE;
            break;
        }
        t += dt_sub;
        state.time = t;
        state.n_step = ++num_timesteps;
    }

    if (num_timesteps >= integrator_rp::ode_max_steps && t < (1.0_rt - timestep_safety_factor) * dt) {
        state.success = false;
        state.error_code = IERR_TOO_MANY_STEPS;
    }

    state.time = t;
    state.n_step = num_timesteps;
    state.n_rhs = calls;

    // Subtract off the initial energy (the application codes expect
    // to get back only the generated energy during the burn).

    if (integrator_rp::subtract_internal_energy) {
        state.e -= e_in;
    }

#ifndef AMREX_USE_GPU
    if (integrator_rp::burner_verbose) {
        // Print out some integration statistics, if desired.
        std::cout <<  "integration summary: " << std::endl;
        std::cout <<  "dens: " << state.rho << " temp: " << state.T << std::endl;
        if (integrator_rp::subtract_internal_energy) {
            std::cout <<  "energy released: " << state.e << std::endl;
        } else {
            std::cout <<  "energy released: " << state.e - e_in << std::endl;
        }
        std::cout <<  "number of steps taken: " << num_timesteps << std::endl;
        std::cout <<  "number of f evaluations: " << state.n_rhs << std::endl;
    }
#endif

    // If we failed, print out the current state of the integration.

    if (!state.success) {
#ifndef AMREX_USE_GPU
        std::cout << "ERROR: integration failed in net" << std::endl;
        std::cout << "time = " << t << std::endl;
        std::cout << "dens = " << state.rho << std::endl;
        std::cout << "temp start = " << T_in << std::endl;
        std::cout << "xn start = ";
        for (int n = 0; n < NumSpec; ++n) {
            std::cout << xn_in[n] << " ";
        }
        std::cout << std::endl;
        std::cout << "temp current = " << state.T << std::endl;
        std::cout << "xn current = ";
        for (int n = 0; n < NumSpec; ++n) {
            std::cout << state.xn[n] << " ";
        }
        std::cout << std::endl;
        if (integrator_rp::subtract_internal_energy) {
            std::cout << "energy generated = " << state.e << std::endl;
        } else {
            std::cout << "energy generated = " << state.e - e_in << std::endl;
        }
#endif
    }
}

#endif
