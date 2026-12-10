"""
check_patch.jl

Verifies the patched SA4NPP_phase_diagram.jl (Metropolis / cooling-window extension) against the
legacy version, BEFORE launching any experiment:

  1. Backward compatibility: legacy calls (no theta_hot / theta_cold / checkpoints) give identical
     results (best energy, final energy, success, sweeps used, T0) on 375 replicas.
  2. Windows: the cooling window ends exactly at theta_cold after exactly the budget, for the
     three stabilization regimes (linear / quadratic / cubic) and both shapes (geometric /
     logarithmic).
  3. Constant temperature: cooling_strategy = "constant" is a prefix-consistent chain: a run with
     a smaller cap reproduces the first part of a run with a larger cap (same seed).

Usage (from the folder that contains both files):
    julia check_patch.jl SA4NPP_phase_diagram_legacy.jl SA4NPP_phase_diagram.jl
The legacy file is the original, saved before applying the patch (e.g. `git show HEAD:...`).
Both files are loaded inside separate modules (they define functions with the same names).
The script exits with an error if any check fails.
"""

legacy_path = length(ARGS) >= 1 ? abspath(ARGS[1]) : joinpath(@__DIR__, "SA4NPP_phase_diagram_legacy.jl")
new_path = length(ARGS) >= 2 ? abspath(ARGS[2]) : joinpath(@__DIR__, "SA4NPP_phase_diagram.jl")

module Legacy end
module Patched end
Base.include(Legacy, legacy_path)
Base.include(Patched, new_path)
using Random

failures = 0

# ---------------------------------------------------------------- 1. backward compatibility
n_total = 0; n_diff = 0
configs = (
    ("linear",    :simulated_annealing_geometric,   (cooling_factor=0.999, min_T=1e-12, n_MCS_limit=200)),
    ("quadratic", :simulated_annealing_geometric,   (cooling_factor=0.99,  min_T=1e-12, n_MCS_limit=300)),
    ("cubic",     :simulated_annealing_geometric,   (cooling_factor=0.95,  min_T=1e-12, n_MCS_limit=400)),
    ("linear",    :simulated_annealing_logarithmic, (cooling_factor=0.05,  min_T=1e-12, n_MCS_limit=200)),
    ("quadratic", :simulated_annealing_logarithmic, (cooling_factor=0.02,  min_T=1e-12, n_MCS_limit=300)),
)
for (N, b) in ((14, 12), (16, 14), (18, 17)), s in 1:25, (regime, fname, kw) in configs
    run_seed = 16 + hash((N, b, s)) % 1_000_000_000
    r1 = MersenneTwister(run_seed); numbers1 = Legacy.generate_instance(N, b, r1)
    old = getfield(Legacy, fname)(numbers1, N, regime, 1.0, r1; kw...)
    r2 = MersenneTwister(run_seed); numbers2 = Patched.generate_instance(N, b, r2)
    new = getfield(Patched, fname)(numbers2, N, regime, 1.0, r2; kw...)
    global n_total += 1
    same = old.best_energy == new.best_energy && old.final_energy == new.final_energy &&
           old.success == new.success && old.n_MCS_used == new.n_MCS_used && old.T0_used == new.T0_used
    if !same
        global n_diff += 1
        println("  DIFFERENCE: $fname $regime N=$N b=$b s=$s")
    end
end
println("1. backward compatibility: compared = $n_total, different = $n_diff")
global failures += n_diff

# ---------------------------------------------------------------- 2. window endpoints
N = 20; S = 1000
numbers = Patched.generate_instance(N, 40, MersenneTwister(1))   # b = 40 > N: never solved -> full budget
n_bad = 0
for (shape, regime) in (("geometric", "linear"), ("geometric", "quadratic"), ("geometric", "cubic"),
                        ("logarithmic", "linear"), ("logarithmic", "quadratic"), ("logarithmic", "cubic"))
    f = shape == "geometric" ? Patched.simulated_annealing_geometric : Patched.simulated_annealing_logarithmic
    r = f(numbers, N, regime, 1.0, MersenneTwister(2); theta_hot=2.0, theta_cold=0.25, n_MCS_limit=S,
          checkpoint_exponents=[1, 2, 3])
    mcs_per_T = regime == "linear" ? 1 : regime == "quadratic" ? N : N^2
    n_stages = cld(S * N, mcs_per_T)
    param = r.cooling_factor_used
    theta_last = shape == "geometric" ? 2.0 * param^(n_stages - 1) : 2.0 / (1 + param * log(n_stages))
    ok = isapprox(theta_last, 0.25; rtol=1e-9) && r.n_MCS_used == n_stages * mcs_per_T
    println("   $shape/$regime: stages=$n_stages  sweeps used=$(r.n_MCS_used)  theta_last=$(round(theta_last, digits=6))  $(ok ? "OK" : "FAIL")")
    ok || (global n_bad += 1)
end
println("2. window endpoints: failures = $n_bad")
global failures += n_bad

# ---------------------------------------------------------------- 3. prefix property of the constant chain
n_bad = 0
for (N, b) in ((14, 12), (16, 14)), s in 1:25
    run_seed = 16 + hash((N, b, s)) % 1_000_000_000
    r1 = MersenneTwister(run_seed); n1 = Patched.generate_instance(N, b, r1)
    small = Patched.simulated_annealing_geometric(n1, N, "linear", 1.0, r1; cooling_factor=1.0, theta_hot=1.0, n_MCS_limit=50)
    r2 = MersenneTwister(run_seed); n2 = Patched.generate_instance(N, b, r2)
    large = Patched.simulated_annealing_geometric(n2, N, "linear", 1.0, r2; cooling_factor=1.0, theta_hot=1.0, n_MCS_limit=500)
    # if the short run solved the instance, the long run must solve it at exactly the same sweep
    if small.success && !(large.success && large.n_MCS_used == small.n_MCS_used)
        global n_bad += 1; println("  PREFIX VIOLATION N=$N b=$b s=$s")
    end
    # if the long run solved within the short cap, the short run must have solved it too
    if large.success && large.n_MCS_used <= 50 * N && !small.success
        global n_bad += 1; println("  PREFIX VIOLATION (reverse) N=$N b=$b s=$s")
    end
end
println("3. prefix property of the constant chain: violations = $n_bad")
global failures += n_bad

failures == 0 || error("check_patch.jl: $failures check(s) failed")
println("OK: the patched simulator is backward compatible and the new schedules behave as documented.")
