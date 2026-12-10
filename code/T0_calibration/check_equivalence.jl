"""
check_equivalence.jl

Verifies that the scheme `ref` of T0_calibration_SA4NPP.jl reproduces, bit by bit, the
geometric-cooling SA of the main campaign (simulated_annealing_geometric in
SA4NPP_phase_diagram.jl): same instance, same best energy, same success flag, same
number of sweeps and same T0 on every replica.

Usage (from this folder):
    julia check_equivalence.jl [path/to/SA4NPP_phase_diagram.jl] [replicas_per_point]

The default path is ../SA4NPP_phase_diagram.jl and the default is 40 replicas per point.
The main-campaign file needs the JSON package (as it does for its own runs).
Both files are loaded inside separate modules, so their identical function names do not
clash. The script exits with an error if any replica differs.

Note: the per-run seed uses `hash`, which is only guaranteed to be stable within a Julia
version; the check itself is independent of that, because both implementations receive
the very same seed.
"""

original_path = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "..", "SA4NPP_phase_diagram.jl")
replicas = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 40

module Original end
module Calibration end

Base.include(Original, original_path)
Base.include(Calibration, joinpath(@__DIR__, "T0_calibration_SA4NPP.jl"))

using Random

# (N, b) points around the transition, where successes and failures are both frequent
points = ((14, 12), (14, 13), (16, 14), (16, 15), (18, 16), (18, 17), (20, 17), (20, 18), (20, 19))
n_MCS_limit_per_N = 300
n_total = 0
n_success = 0
n_different = 0

for (N, b) in points, s in 1:replicas
    run_seed = Calibration.run_seed_for(16, N, b, s)

    rng_orig = MersenneTwister(run_seed)
    numbers_orig = Original.generate_instance(N, b, rng_orig)
    orig = Original.simulated_annealing_geometric(numbers_orig, N, "linear", 1.0, rng_orig;
               cooling_factor=0.9999999999999999, min_T=1e-12, n_MCS_limit=n_MCS_limit_per_N)

    rng_cal = MersenneTwister(run_seed)
    numbers_cal = Calibration.generate_instance(N, b, rng_cal)
    cal = Calibration.run_sa(numbers_cal, N, rng_cal, Calibration.make_schedule("ref"),
                             n_MCS_limit_per_N * N)

    global n_total += 1
    global n_success += orig.success
    same = numbers_orig == numbers_cal && orig.best_energy == cal.best_energy &&
           orig.success == cal.success && orig.n_MCS_used == cal.n_MCS_used &&
           orig.T0_used == cal.T0_used
    if !same
        global n_different += 1
        println("DIFFERENCE at N=$N b=$b s=$s: original=($(orig.best_energy), $(orig.success), ",
                "$(orig.n_MCS_used), $(orig.T0_used)) calibration=($(cal.best_energy), ",
                "$(cal.success), $(cal.n_MCS_used), $(cal.T0_used))")
    end
end

println("replicas compared = $n_total, with success = $n_success, differences = $n_different")
n_different == 0 || error("the scheme `ref` is NOT equivalent to the main campaign")
println("OK: scheme `ref` is bit-by-bit equivalent to simulated_annealing_geometric.")
