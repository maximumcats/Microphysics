#ifndef actual_integrator_H
#define actual_integrator_H

#include <cstdint>
#include <type_traits>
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

// Rates at one composition and temperature. Species rates are dX/dt.
struct qss_rates_t {
    amrex::Array1D<amrex::Real, 1, NumSpec> gain, loss;
    amrex::Real dedt;
};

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

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
qss_rates_t evaluate_rhs (BurnT& state, int& calls)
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

#ifdef NEW_NETWORK_IMPLEMENTATION
constexpr amrex::Real qss_temperature_limit = 0.002_rt;

// Without temperature feedback we can allow larger composition changes.
// Use the same limits when checking trials and predicting the next step.
AMREX_GPU_HOST_DEVICE AMREX_INLINE
amrex::Real qss_composition_limit ()
{
    return integrator_rp::call_eos_in_rhs ? 0.006_rt : 0.012_rt;
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
amrex::Real qss_species_limit (amrex::Real x)
{
    return (integrator_rp::call_eos_in_rhs ? 0.1_rt : 0.2_rt) * (x + 1.e-4_rt);
}
#else
constexpr amrex::Real qss_temperature_limit = 0.02_rt;
#endif

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool check_thermodynamics (const BurnT& start, BurnT& state, bool needs_eos)
{
    if (!amrex::Math::isfinite(state.e)) {
        return false;
    }
    if (integrator_rp::call_eos_in_rhs) {
        constexpr amrex::Real max_energy_change = 0.1_rt;
        if (std::abs(state.e - start.e) > max_energy_change * std::abs(start.e)) {
            return false;
        }
        if (needs_eos) {
            eos(eos_input_re, state);
        }
        if (!amrex::Math::isfinite(state.T) || state.T > integrator_rp::MAX_TEMP ||
            std::abs(state.T - start.T) > qss_temperature_limit * start.T) {
            return false;
        }
    }
    return true;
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

// Recompute the nuclear energy from the accepted composition increment.
// Integrating the sampled energy rate over the projected interval can
// otherwise leave temperature inconsistent with the composition.
template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool update_energy (const BurnT& start, BurnT& state, amrex::Real interval)
{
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
    return check_thermodynamics(start, state, true);
}

// Ignore relaxation when the step spans less than 5% of its timescale.
constexpr amrex::Real qss_relaxation_threshold = 0.05_rt;

// Intermediate rates feed postprocessing but never need a direction of their own.
template <int n>
constexpr bool qss_has_direction()
{
    constexpr auto r = RHS::rhs_data(n);
    if constexpr (r.species_A > 0 && r.species_A <= NumSpec && r.number_A > 0) {
        return RHS::is_rate_used<r.species_A, n>();
    }
    return false;
}

// Pack the participating species at compile time. Like rhs_term, use
// only the first matching slot when a species occurs more than once.
struct qss_direction_t {
    struct slot_t {
        int species;
        amrex::Real nu;
        int exponent;
        bool reactant;
    };

    slot_t slots[6]{};
    int count = 0;

    constexpr explicit qss_direction_t (const RHS::rhs_t& r)
    {
        add(r.species_A, -r.number_A, r.exponent_A, true);
        add(r.species_B, -r.number_B, r.exponent_B, true);
        add(r.species_C, -r.number_C, r.exponent_C, true);
        add(r.species_D,  r.number_D, r.exponent_D, false);
        add(r.species_E,  r.number_E, r.exponent_E, false);
        add(r.species_F,  r.number_F, r.exponent_F, false);
    }

    constexpr void add (int j, amrex::Real nu, int exponent, bool reactant)
    {
        if (j < 1 || j > NumSpec) {
            return;
        }
        for (int i = 0; i < count; ++i) {
            if (slots[i].species == j) {
                return;
            }
        }
        slots[count++] = {j, nu, exponent, reactant};
    }
};

constexpr int qss_reaction_width()
{
    int width = 1;
    amrex::constexpr_for<1, Rates::NumRates + 1>([&](auto n) {
        if constexpr (qss_has_direction<n>()) {
            constexpr qss_direction_t direction(RHS::rhs_data(n));
            width = amrex::max(width, direction.count);
        }
    });
    return width;
}

// Narrow only static metadata. Some effective reactions use fractional
// coefficients, so prove representability for the whole network first.
constexpr bool qss_integral_directions ()
{
    bool fits = true;
    amrex::constexpr_for<1, Rates::NumRates + 1>([&](auto n) {
        if constexpr (qss_has_direction<n>()) {
            constexpr qss_direction_t direction(RHS::rhs_data(n));
            for (int i = 0; i < direction.count; ++i) {
                const auto nu = direction.slots[i].nu;
                if (!(nu >= -128 && nu <= 127 && nu == static_cast<int>(nu))) {
                    fits = false;
                }
            }
        }
    });
    return fits;
}

// Each reaction has a signed molar direction nu and a sparse row of
// relaxation weights. Projecting nu onto that row gives a rate in 1/s.
// Include the stoichiometric magnitude for effective reactions whose
// kinetic exponents understate how much of a species they consume.
// A pair touches at most six species. Store only its participating slots
// until projecting the active directions, which can become dense.
struct qss_reaction_t {
    static constexpr int width = qss_reaction_width();
    using coefficient_t = std::conditional_t<qss_integral_directions(), std::int8_t, amrex::Real>;
    using index_t = std::conditional_t<(NumSpec <= 256), std::uint8_t, int>;

    coefficient_t nu[width];
    index_t species_index[width];
    std::uint8_t count = 0;
    amrex::Real weight[width];
    amrex::Real speed = 0;

    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    amrex::Real project (const amrex::Real* x) const
    {
        amrex::Real sum = 0;
        for (int i = 0; i < count; ++i) {
            sum += weight[i] * x[species_index[i]];
        }
        return sum;
    }
};

constexpr int qss_direction_count()
{
    int count = 0;
    amrex::constexpr_for<1, Rates::NumRates + 1>([&](auto n) {
        if constexpr (qss_has_direction<n>()) {
            ++count;
        }
    });
    return count;
}

struct qss_reaction_set_t {
    static constexpr int capacity = amrex::max(1, qss_direction_count());
    qss_reaction_t rx[capacity];

    // All trials in a burn share the same projection workspace.
    amrex::Real vec[capacity][NumSpec];
    int active[capacity];

    int count = 0;
    amrex::Real rhs[NumSpec];
    amrex::Real fastest;

    template <typename BurnT>
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    void evaluate (const BurnT& burn_state)
    {
        count = 0;
        fastest = 0;
        for (int j = 0; j < NumSpec; ++j) {
            rhs[j] = 0;
        }
        using namespace RHS;
        rhs_state_t<amrex::Real> rhs_state;
        fill_energy_state(burn_state, rhs_state);
        constexpr int nr = num_intermediate_reactions();
        amrex::Array1D<rate_t<amrex::Real>, 1, (nr > 0 ? nr : 1)> cache;
        amrex::constexpr_for<1, Rates::NumRates + 1>([&](auto n) {
            constexpr int k = locate_intermediate_rate_index(n);
            if constexpr (k >= 1) {
                construct_rate<n>(rhs_state, cache(k));
            }
        });
        amrex::constexpr_for<1, Rates::NumRates + 1>([&](auto n) {
            constexpr auto r = rhs_data(n);
            if constexpr (qss_has_direction<n>()) {
                rate_t<amrex::Real> k{}, one{}, two{}, three{};
                constexpr int i = locate_intermediate_rate_index(n);
                if constexpr (i < 0) {
                    construct_rate<n>(rhs_state, k);
                } else {
                    k = cache(i);
                }
                fill_additional_rates<n>(cache, one, two, three);
                postprocess_rate<n>(rhs_state, k, one, two, three);
                // rhs_term includes the stoichiometric factor for A.
                // Recover the two molar fluxes once for the whole pair.
                const auto flux = rhs_term<r.species_A, n, amrex::Real>(burn_state, k);
                const auto f = -flux.first / r.number_A, b = flux.second / r.number_A;
                if (f == 0 && b == 0) {
                    return;
                }
                auto& g = rx[count++];
                constexpr qss_direction_t direction(r);
                g.count = static_cast<std::uint8_t>(direction.count);
                g.speed = 0;
                amrex::constexpr_for<0, direction.count>([&](auto i) {
                    constexpr auto slot = direction.slots[i];
                    constexpr int j = slot.species;
                    const auto rate = slot.reactant ? -f : b;
                    const auto scale = amrex::max(amrex::Real(slot.exponent), std::abs(slot.nu));
                    g.nu[i] = static_cast<qss_reaction_t::coefficient_t>(slot.nu);
                    g.species_index[i] = static_cast<qss_reaction_t::index_t>(j - 1);
                    g.weight[i] = rate * scale / amrex::max(rhs_state.y(j), 1.e-40_rt);
                    g.speed += slot.nu * g.weight[i];
                    rhs[j-1] += slot.nu * (f - b);
                });
                fastest = amrex::max(fastest, g.speed);
            }
        });
    }

    // Start with the explicit molar increment. Damping each reaction
    // independently would let later captures undo earlier changes to
    // shared species. Project those components out as we proceed.
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    void damp (amrex::Real h, amrex::Real* x)
    {
        for (int j = 0; j < NumSpec; ++j) {
            x[j] = rhs[j] * h;
        }
        // Keep only the modes with non-negligible relaxation over h.
        int size = 0;
        for (int i = 0; i < count; ++i) {
            if (rx[i].speed * h < qss_relaxation_threshold) {
                continue;
            }
            for (int j = 0; j < NumSpec; ++j) {
                vec[i][j] = 0;
            }
            for (int j = 0; j < rx[i].count; ++j) {
                vec[i][rx[i].species_index[j]] = rx[i].nu[j];
            }
            active[size++] = i;
        }

        // Process independent relaxation directions from fastest to slowest.
        for (int rank = 0; rank < NumSpec && size > 0; ++rank) {
            int pivot = -1;
            amrex::Real rate = 0;
            for (int i = 0; i < size; ++i) {
                const int r = active[i];
                const auto speed = rx[r].project(vec[r]);
                if (speed > rate && speed > 1.e-10_rt * rx[r].speed) {
                    pivot = i;
                    rate = speed;
                }
            }
            if (pivot < 0 || h * rate < qss_relaxation_threshold) {
                break;
            }
            int r = active[pivot];
            active[pivot] = active[--size];
            const auto& g = rx[r];
            const auto* u = vec[r];
            // With u the remaining direction and g the relaxation row,
            // removing amp * u from x would make g dot x vanish.
            const auto amp = g.project(x) / rate;
            auto combined = rate;
            // Remove the selected fast component from all remaining directions.
            // Later steps can then move shared species without undoing this relaxation.
            for (int i = 0; i < size; ++i) {
                const int other = active[i];
                auto* v = vec[other];
                const auto share = g.project(v) / rate;
                if (share == 0) {
                    continue;
                }
                // Include reinforcing contributions from overlapping channels.
                combined += amrex::max(0.0_rt, share * rx[other].project(u));
                for (int j = 0; j < NumSpec; ++j) {
                    v[j] -= share * u[j];
                }
            }
            // Apply Guidry damping only to the increment along this direction.
            const auto z = combined * h;
            const auto factor = 1 / (1 + alpha(1 / z) * z);
            for (int j = 0; j < NumSpec; ++j) {
                x[j] -= amp * (1 - factor) * u[j];
            }
        }
    }

    template <typename BurnT>
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    bool advance (const BurnT& start, BurnT& state, amrex::Real h, amrex::Real& change)
    {
        amrex::Real x[NumSpec];
        damp(h, x);
        change = 0;
        amrex::Real mass = -1;
        for (int j = 0; j < NumSpec; ++j) {
            const auto dx = aion[j] * x[j];
            change += std::abs(dx);
            if (std::abs(dx) > qss_species_limit(start.xn[j])) {
                return false;
            }
            state.xn[j] = start.xn[j] + dx;
            if (!(state.xn[j] >= -1.e-10_rt)) {
                return false;
            }
            mass += state.xn[j];
        }
        return std::abs(mass) < 1.e-7_rt;
    }
};

// Each trial starts from a saved state, including after a rejected step.
template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool qss_trial (qss_reaction_set_t& rates, const BurnT& start, BurnT& state,
                amrex::Real dt, amrex::Real& change)
{
    state = start;
    if (!rates.advance(start, state, dt, change) || change > qss_composition_limit()) {
        return false;
    }
    normalize_abundances_burn(state);
    return update_energy(start, state, dt);
}

struct qss_history_t {
    amrex::Real dt = 0;
    amrex::Real next_dt = 0;
    amrex::Real dx[NumSpec]{};

    template <typename BurnT>
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    void save (const BurnT& start, const BurnT& state, amrex::Real h)
    {
        // Estimate how much of each trial limit the last step used.
        // Use the new abundances for the next step's species limits.
        dt = h;
        amrex::Real total = 0;
        auto fraction = std::abs(state.T - start.T) / (qss_temperature_limit * start.T);
        for (int j = 0; j < NumSpec; ++j) {
            dx[j] = state.xn[j] - start.xn[j];
            total += std::abs(dx[j]);
            fraction = amrex::max(fraction, std::abs(dx[j]) / qss_species_limit(state.xn[j]));
        }
        fraction = amrex::max(fraction, total / qss_composition_limit());

        // Leave room for acceleration. The usual growth cap still applies.
        next_dt = fraction > 0 ? 0.75_rt * h / fraction : integrator_rp::ode_max_dt;
    }

    // Small displacements can hide rapid changes in trace species.
    // Compare the projected rate with the last accepted average rate.
    template <typename BurnT>
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    bool needs_correction (const BurnT& start, const BurnT& state,
                           amrex::Real h, amrex::Real change) const
    {
        if (dt == 0 || change > 1.e-4_rt) {
            return false;
        }
        const auto ratio = h / dt;
        amrex::Real difference = 0;
        for (int j = 0; j < NumSpec; ++j) {
            difference += std::abs((state.xn[j] - start.xn[j]) - ratio * dx[j]);
        }
        return difference > 0.01_rt * change;
    }
};

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool qss_attempt (qss_reaction_set_t& rates, const qss_history_t& history,
                  const BurnT& start, BurnT& state, amrex::Real dt, int& calls)
{
    amrex::Real change;
    // With no active damping the update is forward Euler. For self-heating
    // use the midpoint rates to capture the temperature feedback instead.
    const bool midpoint = integrator_rp::call_eos_in_rhs &&
                          rates.fastest * dt < qss_relaxation_threshold;
    if (!midpoint) {
        if (!qss_trial(rates, start, state, dt, change)) {
            return false;
        }
        if (!integrator_rp::call_eos_in_rhs || !history.needs_correction(start, state, dt, change)) {
            rates.count = 0;
            return true;
        }
    }

    // The explicit midpoint and step doubling share the first half step.
    const auto full = state;
    const auto half_dt = 0.5_rt * dt;
    if (!qss_trial(rates, start, state, half_dt, change)) {
        return false;
    }
    // Reuse one rate set throughout the burn. After a midpoint trial
    // only checked endpoint rates can be carried into the next step.
    rates.evaluate(state);
    ++calls;
    if (midpoint) {
        if (qss_trial(rates, start, state, dt, change)) {
            // A fast reaction may have turned on after the midpoint.
            rates.evaluate(state);
            ++calls;
            if (rates.fastest * dt <= 1.0_rt) {
                return true;
            }
        }
        rates.count = 0;
        return false;
    }

    // Cancel the leading error of the full step with two half steps.
    // Keep the valid full step if extrapolation violates positivity.
    const auto half = state;
    const bool valid = qss_trial(rates, half, state, half_dt, change);
    rates.count = 0;
    if (!valid) {
        return false;
    }
    for (int j = 0; j < NumSpec; ++j) {
        state.xn[j] += state.xn[j] - full.xn[j];
        if (state.xn[j] < -1.e-10_rt) {
            state = full;
            return true;
        }
    }
    normalize_abundances_burn(state);
    return update_energy(start, state, dt);
}

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool qss_step (BurnT& state, const BurnT& start, const qss_history_t& history,
               qss_reaction_set_t& rates, amrex::Real t, amrex::Real& dt, int& calls)
{
    for (int i = 0; i < integrator_rp::num_timestep_iters; ++i) {
        // Early rejections preserve the starting rates. A failed
        // correction clears the set because it overwrote those rates.
        if (rates.count == 0) {
            rates.evaluate(start);
            ++calls;
        }
        if (qss_attempt(rates, history, start, state, dt, calls)) {
            return true;
        }
        dt *= integrator_rp::dt_cut_factor;
        if (t + dt <= t) {
            return false;
        }
    }
    return false;
}

#else

// With only net derivatives we cannot reconstruct reaction directions.
// Sample explicit predictor-corrector pairs and extrapolate their trajectory.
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
    const auto predicted = evaluate_rhs(state, calls);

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

    clean_state(state);

    return true;
}

constexpr int qss_components = NumSpec + 1;
// For a net-only RHS the energy increment includes any weak losses.
// Carry it through the same linear combinations as X, but keep dot
// products in composition space so the units of energy do not matter.
using qss_vector_t = amrex::GpuArray<amrex::Real, qss_components>;
constexpr int qss_stages = 18;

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
                   diff > net_trace_tolerance) {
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
        y[i][NumSpec] = state.e;
    }

    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    amrex::Real delta (int i, int j) const
    {
        return y[i][j] - y[i-1][j];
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

    state.e = endpoint[NumSpec];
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

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool sample_interval (BurnT& state, const qss_rates_t& initial, amrex::Real h,
                      int count, qss_step_type type,
                      qss_history_t& history, int& calls)
{
    constexpr int substeps = 2;
    const amrex::Real dt = h / substeps;
    auto rates = initial;
    for (int i = 0; i < count; ++i) {
        if (type == qss_step_type::projected) {
            history.save(i, state);
        }
        for (int part = 0; part < substeps; ++part) {
            if (i != 0 || part != 0) {
                rates = evaluate_rhs(state, calls);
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
    // Net destruction gives a lower bound on total turnover.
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

    amrex::Real spacing = sample_turnover / amrex::max(turnover, 1.e-40_rt);
    qss_history_t history;
    auto sampled = start;
    bool reuse_samples = false;
    for (int attempt = 0; attempt < integrator_rp::num_timestep_iters; ++attempt) {
        // First try the entire burn in one pair. On failure the next
        // attempt uses the initial timestep chosen by actual_integrator.
        if (attempt == 0 && time == 0 && duration > 0 &&
            duration <= integrator_rp::ode_max_dt && turnover * duration <= startup_limit) {
            constexpr auto type = qss_step_type::startup;
            if (forward_pair(state, rates, duration, type, calls) &&
                check_thermodynamics(start, state, false)) {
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
        const bool project = dt > qss_stages * spacing;
        const auto type = project ? qss_step_type::projected : qss_step_type::direct;
        const int count = project ? qss_stages : amrex::max(1, static_cast<int>(std::ceil(dt / spacing)));
        const auto h = project ? spacing : dt / count;
        if (!reuse_samples) {
            state = start;
            if (!sample_interval(state, rates, h, count, type, history, calls)) {
                // Refine the forward steps without shrinking the target dt.
                spacing = 0.5_rt * h;
                continue;
            }
            if (project) {
                sampled = state;
            }
        } else {
            state = sampled;
        }

        // A direct step is already at the target time.
        const bool valid = !project || extrapolate(state, history, dt / h);
        if (valid && check_thermodynamics(start, state, project)) {
            return true;
        }

        // Shorten the target interval. Reuse the trajectory only while
        // the target is still beyond the last sample.
        dt *= integrator_rp::dt_cut_factor;
        reuse_samples = project && dt > count * h;
    }
    return false;
}

#endif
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

    // Estimate the initial step from resolved species timescales.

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
#ifdef NEW_NETWORK_IMPLEMENTATION
    qss_history_t history;
    qss_reaction_set_t reactions;
#endif

    while (t < (1.0_rt - timestep_safety_factor) * dt && num_timesteps < integrator_rp::ode_max_steps)
    {
        // Start the step with a guess that is a small factor above the previous timestep.

        dt_sub *= integrator_rp::dt_max_change_factor;

#ifdef NEW_NETWORK_IMPLEMENTATION
        if (history.dt > 0) {
            dt_sub = amrex::min(dt_sub, history.next_dt);
        }
#endif
        dt_sub = amrex::min(dt_sub, integrator_rp::ode_max_dt);

        // Prevent the timestep from overshooting the final time.

        if (t + dt_sub > dt) {
            dt_sub = dt - t;
        }

        // Restore this state if the step fails.

        BurnT state_0 = state;

#ifdef NEW_NETWORK_IMPLEMENTATION
        if (!qss_step(state, state_0, history, reactions, t, dt_sub, calls)) {
#else
        // Reuse the initial RHS on the first step. Keep work
        // counters independent of the transient predictor states.
        if (num_timesteps > 0) {
            rates = evaluate_rhs(state_0, calls);
        }
        if (!qss_step(state, state_0, rates, t, dt, dt_sub, calls)) {
#endif
            state = state_0;
            state.success = false;
            state.error_code = IERR_CORRECTOR_CONVERGENCE;
            break;
        }
#ifdef NEW_NETWORK_IMPLEMENTATION
        history.save(state_0, state, dt_sub);
#endif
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
