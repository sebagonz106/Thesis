"""
benchmark_speed.jl

Measures, on the machine that runs the experiments, the single-thread speed of
  (1) CKK (ckk_search of Exhaustive_NPP.jl)         -> nodes per second,
  (2) Metropolis / SA (simulated_annealing_geometric of SA4NPP_phase_diagram.jl) -> sweeps per second,
for several sizes N, and converts the cost of CKK into the number of Metropolis sweeps that take
the same wall-clock time ("time-matched budget"):

    S_eq(N, b) = median_over_instances( nodes_visited * seconds_per_node(N) ) / seconds_per_sweep(N)

so that budgets of the two algorithms can be compared on the same axis (seconds).

Both simulators define functions with the same names, so each file is loaded inside its own module
(same technique as check_equivalence.jl). Run from the folder that contains both files:

    julia benchmark_speed.jl                       # defaults
    julia benchmark_speed.jl 28,30,32 3 20000000   # N list, b = N - offset, CKK node cap

Output: Experiments/speed_<timestamp>.json (read by plot_convergence_time.py).
Single thread on purpose: it measures per-thread speed; wall-clock budgets of a threaded campaign
are obtained by dividing by the number of threads used.
"""

using Random
using Dates
using Printf
using Statistics

module CKKMod end
module SAMod end
Base.include(CKKMod, joinpath(@__DIR__, "Exhaustive_NPP.jl"))
Base.include(SAMod, joinpath(@__DIR__, "SA4NPP_phase_diagram.jl"))

N_values = length(ARGS) >= 1 ? [parse(Int, x) for x in split(ARGS[1], ",")] : [24, 28, 32]
b_offset = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 3
node_cap = length(ARGS) >= 3 ? parse(Int, replace(ARGS[3], "_" => "")) : 20_000_000
n_instances = 12
seed = 16

results = Dict{String,Any}[]
for N in N_values
    b = N - b_offset

    # ---- CKK: nodes/s and time per instance (single thread) ----------------------------
    CKKMod.ckk_search(CKKMod.generate_instance(14, 12, MersenneTwister(1)))        # JIT warm-up
    nodes = Int[]; secs = Float64[]
    for s in 1:n_instances
        rng = MersenneTwister(seed + hash((N, b, s)) % 1_000_000_000)
        numbers = CKKMod.generate_instance(N, b, rng)
        t = @elapsed r = CKKMod.ckk_search(numbers; max_nodes=node_cap)
        push!(nodes, r.nodes_visited); push!(secs, t)
    end
    sec_per_node = sum(secs) / sum(nodes)

    # ---- Metropolis: sweeps/s (theta = 1, never solves b = N + 5 -> runs the whole cap) ----
    rng = MersenneTwister(1)
    numbers = SAMod.generate_instance(N, N + 5, rng)
    SAMod.simulated_annealing_geometric(numbers, N, "linear", 1.0, MersenneTwister(2);
        cooling_factor=1.0, theta_hot=1.0, n_MCS_limit=200)                  # JIT warm-up
    sweeps = 200_000
    t_sa = @elapsed SAMod.simulated_annealing_geometric(numbers, N, "linear", 1.0, MersenneTwister(3);
        cooling_factor=1.0, theta_hot=1.0, n_MCS_limit=sweeps)
    sec_per_sweep = t_sa / (sweeps * N)         # n_MCS_limit is per element: total sweeps = sweeps * N

    t_ckk_median = median(secs)
    S_eq = t_ckk_median / sec_per_sweep
    @printf("N=%d b=%d | CKK: median %.3g s, %.3g nodes/s (median nodes %.3g) | Metropolis: %.3g sweeps/s | S_eq = %.3g sweeps = %.3g * N\n",
            N, b, t_ckk_median, 1 / sec_per_node, median(nodes), 1 / sec_per_sweep, S_eq, S_eq / N)
    push!(results, Dict("N" => N, "b" => b, "ckk_median_seconds" => t_ckk_median,
                        "ckk_nodes_per_second" => 1 / sec_per_node, "ckk_median_nodes" => median(nodes),
                        "metropolis_sweeps_per_second" => 1 / sec_per_sweep,
                        "S_eq_sweeps" => S_eq, "S_eq_over_N" => S_eq / N))
end

mkpath(joinpath(@__DIR__, "Experiments"))
out = joinpath(@__DIR__, "Experiments", "speed_$(Dates.format(now(), "yyyymmdd_HHMMSS")).json")
open(out, "w") do io
    entries = join(["{" * join(["\"$k\": " * (v isa AbstractString ? "\"$v\"" : string(v)) for (k, v) in r], ", ") * "}" for r in results], ", ")
    println(io, "{\"julia\": \"$(VERSION)\", \"threads\": 1, \"instances_per_size\": $n_instances, \"results\": [$entries]}")
end
println("written: $out")
