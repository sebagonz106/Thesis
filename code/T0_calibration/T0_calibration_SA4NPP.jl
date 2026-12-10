"""
T0_calibration_SA4NPP.jl

Independent study of the initial temperature T0 of Simulated Annealing (SA) for the
Number Partitioning Problem (NPP): (1) calibration of T0 through the equilibrium
acceptance rate, and (2) measurement of its influence on the success probability
under slow cooling schedules whose cost is comparable to the main campaign
(SA4NPP_phase_diagram.jl). See README.md in this folder for the physical and
statistical background and for the interpretation of the results.

- Self-contained: it does NOT require SA4NPP_phase_diagram.jl nor any external package
  (standard library only). It replicates the conventions of the main campaign, so the
  instances coincide with those of that campaign point by point (for the same Julia
  version, since the per-run seed uses `hash`):
    * instance: N independent integers uniform in {0, ..., 2^b - 1} (Int128 for
      b <= 100, BigInt above);
    * per-run seed: seed + hash((N, b, s)) % 10^9, MersenneTwister; the instance is
      generated first and the random initial state next;
    * energy E = |sum_i s_i a_i|; neighborhood = flip of one uniformly chosen sign;
      Metropolis acceptance; success when the best energy visited is <= 1.1
      (SUCCESS_THRESHOLD); one sweep = N flip attempts; success is checked at the end
      of every sweep.
  The scheme "ref" reproduces the main campaign (theta = 1/4, alpha = 1 - 2^-53, one
  sweep per temperature, cap of 10^7 * N sweeps); check_equivalence.jl verifies it
  bit by bit against simulated_annealing_geometric.

- Dimensionless temperature: theta = T / <a>, with <a> = (1/N) sum_i a_i and
  T0 = theta * <a>. The main campaign uses theta = 1/4 (T0 = sum(numbers) / (4N)).

- Stages (first command-line argument):

    pilot       Measures the speed of the machine (flip attempts per second per thread)
                and projects the worst-case run time of the other stages.

    acceptance  Equilibrium acceptance rate and <E>/<a> as a function of theta
                (first 20 % of the sweeps discarded as relaxation). Interpolates, in
                log(theta), the temperatures where the acceptance equals 0.5 (hot
                temperature, INITPROB = 0.5 of Johnson et al., 1991, measured at
                equilibrium) and 0.02 / 0.01 (freezing criterion), and prints a ready-to-use
                `--schemes` suggestion for the `compare` stage.

    scan        Constant-temperature scan: P_sat and sweeps to solution for several theta
                with a reduced budget (10^6 * N sweeps by default), for points (N, b) near
                the transition of SA. Choose points where the main campaign shows SA below
                the exact algorithm: where both coincide there is nothing to improve. It tells whether theta = 1/4 sits on a maximum, on a
                plateau, or at the edge of a cliff.

    compare     Compares temperature schemes with the SAME budget as the main campaign
                (10^7 * N sweeps by default; successful runs stop early, so the cost is
                similar or lower). Schemes (--schemes, comma separated):
                    ref                              main campaign
                    const:<theta>                    constant temperature
                    anneal:<theta_hot>:<theta_cold>:<cycles>
                        geometric cooling from theta_hot to theta_cold in `cycles`
                        consecutive cycles of S / cycles sweeps each (one sweep per
                        temperature; reheating to theta_hot at the start of each cycle;
                        the state is kept), with per-stage factor
                        rho = (theta_cold / theta_hot)^(1 / (L - 1)), L = S / cycles.
                Instances and initial states coincide across schemes, so the comparison
                with `ref` is PAIRED: n_scheme_only (solved by the scheme and not by ref),
                n_ref_only (the opposite) and the exact two-sided sign-test p-value.

    selftest    Quick end-to-end check with tiny budgets.

- Decision criterion (fixed before seeing any result): the calibration is considered
  promising if some calibrated scheme exceeds `ref` in P_sat by at least 0.10 in half or
  more of the points (N, b) with p < 0.05 in the paired sign test, or if it shifts the
  P_sat = 1/2 crossing by at least 1/N. Otherwise the main campaign is kept as is.

- Usage:
      julia -t auto T0_calibration_SA4NPP.jl pilot       [options]
      julia -t auto T0_calibration_SA4NPP.jl acceptance  [options]
      julia -t auto T0_calibration_SA4NPP.jl scan        [options]
      julia -t auto T0_calibration_SA4NPP.jl compare     [options]
      julia T0_calibration_SA4NPP.jl selftest

  Options (--key=value; lists are comma separated; fractions such as 1/16 are accepted):
      --N=30,35                 sizes (acceptance: 20,25,30)
      --b-offsets=6,4,2         b = N - offset (acceptance: 3,2,1)
      --samples=100             replicas per point (scan, compare)
      --seed=16
      --theta-grid=1/16,1/8,1/4,1/2,1,2     (scan)   [acceptance: 1/64 ... 4]
      --budget-per-N=1000000    cap per element (scan); 10000000 (compare)
      --ninst=20 --sweeps=20000                      (acceptance)
      --schemes=ref,const:0.5,anneal:1.3:0.04:1,anneal:1.3:0.04:10   (compare)
      --pilot-sweeps=200000     sweeps per speed measurement (pilot)

- Output (Experiments/ folder next to this script):
      T0cal_<stage>_<timestamp>_data.csv         one row per run (written block by block)
      T0cal_<stage>_<timestamp>_aggregated.csv   aggregate per (N, b, scheme)
      T0cal_<stage>_<timestamp>_params.json

- Multithreading: replicas are embarrassingly parallel (Threads.@threads) with one
  MersenneTwister per replica, so results do not depend on the number of threads.
"""

using Random
using Statistics
using Printf
using Dates
using Base.Threads

EXPERIMENTS_FOLDER = joinpath(@__DIR__, "Experiments")
SUCCESS_THRESHOLD = 1.1              # E <= 1.1 counts as a "perfect" partition
BIGINT_THRESHOLD_BITS = 100          # switch Int128 -> BigInt above this many bits
MAIN_COOLING_FACTOR = 0.9999999999999999   # alpha of the main campaign (1 - 2^-53)
MAIN_THETA = 0.25                    # T0 = mean / 4 in the main campaign

# Default points of the stages `scan`, `compare` and `pilot`. They are the sizes where SA of the main
# campaign starts to fall short of the exact algorithm, so that there is room to improve: for smaller
# N every scheme saturates at the probability that a perfect partition exists (ceiling effect).
DEFAULT_N_VALUES = [30, 35]
DEFAULT_B_OFFSETS = [6, 4, 2]        # b = N - offset, i.e. kappa between 0.80 and 0.94

# ==============================================================================
# 1. INSTANCES AND UTILITIES (identical to SA4NPP_phase_diagram.jl)
# ==============================================================================

"""
    generate_instance(N::Int, b::Int, rng::AbstractRNG)

Draw N independent integers uniform in {0, ..., 2^b - 1}. Int128 for b <= 100, BigInt
above.
"""
function generate_instance(N::Int, b::Int, rng::AbstractRNG)
    if b <= BIGINT_THRESHOLD_BITS
        M = Int128(2)^b
        return rand(rng, Int128(0):(M - 1), N)
    else
        M = BigInt(2)^b
        return [rand(rng, big(0):(M - 1)) for _ in 1:N]
    end
end

"""
    signed_sum(state::Vector{Int8}, numbers::Vector{T}) where {T<:Integer}

Signed sum X = sum_i state[i] * numbers[i], computed in the integer type of `numbers`.
"""
function signed_sum(state::Vector{Int8}, numbers::Vector{T}) where {T<:Integer}
    s = zero(T)
    for i in eachindex(numbers)
        s += T(state[i]) * numbers[i]
    end
    return s
end

"Per-run seed, identical to the one used by the main campaign."
run_seed_for(seed::Int, N::Int, b::Int, s::Int) = seed + hash((N, b, s)) % 1_000_000_000

# ==============================================================================
# 2. TEMPERATURE SCHEMES
# ==============================================================================

"""
    Schedule

Temperature scheme. Fields:
    name       - specification string, used as scheme label in the outputs
    kind       - :ref, :const, :anneal or :log
    theta0     - initial theta (of each cycle)
    theta_end  - final theta of each cycle (:anneal only)
    rho        - per-stage multiplicative factor (:ref and :const)
    cycles     - number of consecutive cooling cycles (:anneal only)
    beta       - logarithmic cooling parameter (:log only)
"""
struct Schedule
    name::String
    kind::Symbol
    theta0::Float64
    theta_end::Float64
    rho::Float64
    cycles::Int
    beta::Float64
end

"Parse a number or a fraction such as \"1/16\"."
function parse_number(s::AbstractString)
    s = strip(s)
    if occursin("/", s)
        p = split(s, "/")
        return parse(Float64, p[1]) / parse(Float64, p[2])
    end
    return parse(Float64, s)
end

"""
    make_schedule(spec::AbstractString)

Build a `Schedule` from its specification string:
- "ref"
- "const:<theta>"
- "anneal:<theta_hot>:<theta_cold>[:<cycles>]"
- "log:<theta0>:<beta>"  (logarithmic cooling: θ(k) = θ0 / (1 + β k))
"""
function make_schedule(spec::AbstractString)
    parts = split(strip(spec), ":")
    kind = parts[1]
    if kind == "ref"
        return Schedule("ref", :ref, MAIN_THETA, MAIN_THETA, MAIN_COOLING_FACTOR, 1, 0.0)
    elseif kind == "const"
        th = parse_number(parts[2])
        return Schedule(spec, :const, th, th, 1.0, 1, 0.0)
    elseif kind == "anneal"
        theta_hot = parse_number(parts[2])
        theta_cold = parse_number(parts[3])
        cycles = length(parts) >= 4 ? parse(Int, parts[4]) : 1
        theta_hot > theta_cold > 0 || error("anneal requires theta_hot > theta_cold > 0: $spec")
        return Schedule(spec, :anneal, theta_hot, theta_cold, NaN, cycles, 0.0)
    elseif kind == "log"
        theta0 = parse_number(parts[2])
        beta = parse_number(parts[3])
        theta0 > 0 && beta > 0 || error("log requires theta0 > 0, beta > 0: $spec")
        return Schedule(spec, :log, theta0, 0.0, 0.0, 1, beta)
    else
        error("unknown scheme: $spec")
    end
end

# ==============================================================================
# 3. SIMULATED ANNEALING CORE
# ==============================================================================

"""
    run_sa(numbers, N, rng, schedule, n_MCS_limit)

Run SA with the temperature scheme `schedule` and a cap of `n_MCS_limit` sweeps (one
sweep per temperature). With schedule = ref the semantics and the consumption of the
random number generator are identical to those of `simulated_annealing_geometric`
in SA4NPP_phase_diagram.jl (verified by check_equivalence.jl).

Returns:
    NamedTuple (best_energy, success, n_MCS_used, T0_used, T_final)
"""
function run_sa(numbers::Vector{Tn}, N::Int, rng::AbstractRNG, schedule::Schedule,
                n_MCS_limit::Int) where {Tn<:Integer}
    T0_used = max(schedule.theta0 * Float64(sum(numbers)) / N, eps(Float64))
    state = rand(rng, Int8[-1, 1], N)
    s_sum = signed_sum(state, numbers)
    current_energy = abs(s_sum)
    best_energy = current_energy
    success = current_energy <= SUCCESS_THRESHOLD

    # stages per cycle (one sweep per stage) and per-stage cooling factor
    L = schedule.kind == :anneal ? max(2, n_MCS_limit ÷ schedule.cycles) : n_MCS_limit
    rho = schedule.kind == :anneal ?
          (schedule.theta_end / schedule.theta0)^(1.0 / (L - 1)) : schedule.rho

    total_MCS_done = 0
    Temp = T0_used
    mean_a = Float64(sum(numbers)) / N
    while !success && total_MCS_done < n_MCS_limit
        for _ in 1:N
            i = rand(rng, 1:N)
            # Flipping spin i changes the signed sum by -2*state[i]*numbers[i]
            proposed_s_sum = s_sum - 2 * Tn(state[i]) * numbers[i]
            proposed_energy = abs(proposed_s_sum)
            delta_E = proposed_energy - current_energy
            if delta_E <= 0 || rand(rng) < exp(-Float64(delta_E) / Temp)
                state[i] *= Int8(-1)
                s_sum = proposed_s_sum
                current_energy = proposed_energy
                if current_energy < best_energy
                    best_energy = current_energy
                end
            end
        end
        total_MCS_done += 1
        if best_energy <= SUCCESS_THRESHOLD
            success = true
            break
        end
        if schedule.kind == :anneal && schedule.cycles > 1 && total_MCS_done % L == 0
            Temp = T0_used                  # reheat at the start of the next cycle
        elseif schedule.kind == :log
            # Logarithmic cooling: θ(k) = θ0 / (1 + β k)
            # Temp = θ(k) * mean_a
            Temp = schedule.theta0 * mean_a / (1.0 + schedule.beta * total_MCS_done)
        else
            Temp *= rho
        end
    end
    return (best_energy=Float64(best_energy), success=success, n_MCS_used=total_MCS_done,
            T0_used=T0_used, T_final=Temp)
end

"""
    equilibrium_stats(numbers, N, rng, theta, n_sweeps)

Constant-temperature dynamics (T = theta * <a>) for `n_sweeps` sweeps from a random
state. The first 20 % of the sweeps is discarded as relaxation.

Returns:
    NamedTuple (acceptance, E_over_mean_a): acceptance rate and mean energy in units
    of <a>, both measured after the relaxation period.
"""
function equilibrium_stats(numbers::Vector{Tn}, N::Int, rng::AbstractRNG, theta::Float64,
                           n_sweeps::Int) where {Tn<:Integer}
    mean_a = Float64(sum(numbers)) / N
    Temp = max(theta * mean_a, eps(Float64))
    state = rand(rng, Int8[-1, 1], N)
    s_sum = signed_sum(state, numbers)
    current_energy = abs(s_sum)
    burn_in = n_sweeps ÷ 5
    n_accepted = 0
    n_attempts = 0
    energy_sum = 0.0
    for sweep in 1:n_sweeps
        for _ in 1:N
            i = rand(rng, 1:N)
            proposed_s_sum = s_sum - 2 * Tn(state[i]) * numbers[i]
            proposed_energy = abs(proposed_s_sum)
            delta_E = proposed_energy - current_energy
            if sweep > burn_in
                n_attempts += 1
            end
            if delta_E <= 0 || rand(rng) < exp(-Float64(delta_E) / Temp)
                state[i] *= Int8(-1)
                s_sum = proposed_s_sum
                current_energy = proposed_energy
                if sweep > burn_in
                    n_accepted += 1
                end
            end
        end
        if sweep > burn_in
            energy_sum += Float64(current_energy)
        end
    end
    return (acceptance=n_accepted / max(n_attempts, 1),
            E_over_mean_a=(energy_sum / max(n_sweeps - burn_in, 1)) / mean_a)
end

# ==============================================================================
# 4. COMMAND LINE, I/O AND STATISTICS HELPERS
# ==============================================================================

"Split ARGS into the stage name and a Dict of --key=value options."
function parse_args(args)
    stage = isempty(args) ? "help" : args[1]
    opts = Dict{String,String}()
    for a in args[2:end]
        m = match(r"^--([^=]+)=(.*)$", a)
        m === nothing && error("malformed option: $a (use --key=value)")
        opts[m.captures[1]] = m.captures[2]
    end
    return stage, opts
end

opt_int(o, key, default) = haskey(o, key) ? parse(Int, replace(o[key], "_" => "")) : default
opt_ints(o, key, default) = haskey(o, key) ? [parse(Int, strip(x)) for x in split(o[key], ",")] : default
opt_floats(o, key, default) = haskey(o, key) ? [parse_number(x) for x in split(o[key], ",")] : default
opt_strings(o, key, default) = haskey(o, key) ? [String(strip(x)) for x in split(o[key], ",")] : default

"Minimal JSON serializer (avoids an external dependency)."
function json_value(x)
    if x === nothing
        return "null"
    elseif x isa AbstractString
        return "\"" * replace(String(x), "\"" => "\\\"") * "\""
    elseif x isa Bool
        return x ? "true" : "false"
    elseif x isa Real
        return isfinite(x) ? string(x) : "null"
    elseif x isa AbstractVector
        return "[" * join((json_value(v) for v in x), ", ") * "]"
    elseif x isa AbstractDict
        return "{" * join((json_value(String(k)) * ": " * json_value(v) for (k, v) in x), ", ") * "}"
    else
        return json_value(string(x))
    end
end

timestamp_now() = Dates.format(now(), "yyyymmdd_HHMMSS")

"""
    sign_test_p_value(n_scheme_only, n_ref_only)

Exact two-sided sign test (binomial with p = 1/2) on the discordant pairs of a paired
comparison of two success indicators.
"""
function sign_test_p_value(n_scheme_only::Int, n_ref_only::Int)
    n = n_scheme_only + n_ref_only
    n == 0 && return 1.0
    k = min(n_scheme_only, n_ref_only)
    tail = sum(binomial(big(n), j) for j in 0:k) / big(2)^n
    return min(1.0, Float64(2 * tail))
end

"Interpolate, in log(theta), the theta at which the increasing curve `acc` crosses `target`."
function interpolate_theta(thetas::Vector{Float64}, acc::Vector{Float64}, target::Float64)
    for i in 1:(length(thetas) - 1)
        if (acc[i] - target) * (acc[i + 1] - target) <= 0 && acc[i] != acc[i + 1]
            frac = (target - acc[i]) / (acc[i + 1] - acc[i])
            return exp(log(thetas[i]) + frac * (log(thetas[i + 1]) - log(thetas[i])))
        end
    end
    return NaN
end

"List of (N, b) points with b = N - offset."
function scan_points(N_values, offsets)
    points = Tuple{Int,Int}[]
    for N in N_values, off in offsets
        b = N - off
        b >= 1 || continue
        push!(points, (N, b))
    end
    return points
end

# ==============================================================================
# 5. STAGE `acceptance`: CALIBRATION BY EQUILIBRIUM ACCEPTANCE
# ==============================================================================

function stage_acceptance(opts)
    N_values = opt_ints(opts, "N", [20, 25, 30])
    offsets = opt_ints(opts, "b-offsets", [3, 2, 1])
    n_instances = opt_int(opts, "ninst", 20)
    n_sweeps = opt_int(opts, "sweeps", 20_000)
    seed = opt_int(opts, "seed", 16)
    theta_grid = opt_floats(opts, "theta-grid", [1/64, 1/32, 1/16, 1/8, 1/4, 1/2, 1.0, 2.0, 4.0])
    points = scan_points(N_values, offsets)

    ts = timestamp_now()
    mkpath(EXPERIMENTS_FOLDER)
    base = joinpath(EXPERIMENTS_FOLDER, "T0cal_acceptance_$(ts)")
    start_time = now()
    println("STAGE acceptance: N=$N_values, b-offsets=$offsets, ninst=$n_instances, sweeps=$n_sweeps, threads=$(nthreads())")

    rows = NamedTuple[]
    open(base * "_data.csv", "w") do io
        println(io, "N,b,theta,instance,acceptance,E_over_mean_a")
        for (N, b) in points
            for theta in theta_grid
                acc = zeros(n_instances)
                eoa = zeros(n_instances)
                @threads for s in 1:n_instances
                    rng = MersenneTwister(run_seed_for(seed, N, b, s))
                    numbers = generate_instance(N, b, rng)
                    r = equilibrium_stats(numbers, N, rng, theta, n_sweeps)
                    acc[s] = r.acceptance
                    eoa[s] = r.E_over_mean_a
                end
                for s in 1:n_instances
                    println(io, "$N,$b,$theta,$s,$(acc[s]),$(eoa[s])")
                end
                flush(io)
                push!(rows, (N=N, b=b, theta=theta, acc=mean(acc), acc_std=std(acc), eoa=mean(eoa)))
            end
            println("  done (N=$N, b=$b)")
        end
    end

    println("\nEquilibrium acceptance (mean over b and instances) and <E>/<a>:")
    @printf("  %-6s %-10s %-12s %-10s\n", "N", "theta", "acceptance", "<E>/<a>")
    theta_hot = Float64[]
    theta_cold_2 = Float64[]
    theta_cold_1 = Float64[]
    summary = Dict{String,Any}()
    for N in N_values
        acc_N = Float64[]
        eoa_N = Float64[]
        for theta in theta_grid
            sel = [r for r in rows if r.N == N && r.theta == theta]
            push!(acc_N, mean(r.acc for r in sel))
            push!(eoa_N, mean(r.eoa for r in sel))
            @printf("  %-6d %-10.5f %-12.4f %-10.3f\n", N, theta, acc_N[end], eoa_N[end])
        end
        t50 = interpolate_theta(theta_grid, acc_N, 0.5)
        t02 = interpolate_theta(theta_grid, acc_N, 0.02)
        t01 = interpolate_theta(theta_grid, acc_N, 0.01)
        push!(theta_hot, t50)
        push!(theta_cold_2, t02)
        push!(theta_cold_1, t01)
        summary["N=$N"] = Dict("theta_acc_0.5" => t50, "theta_acc_0.02" => t02, "theta_acc_0.01" => t01)
    end
    finite_median(v) = (f = filter(isfinite, v); isempty(f) ? NaN : median(f))
    th_hot = finite_median(theta_hot)
    th_cold_2 = finite_median(theta_cold_2)
    th_cold_1 = finite_median(theta_cold_1)
    println("\nInterpolated theta (median over N):")
    @printf("  acceptance 0.50 -> theta_hot    = %.4f\n", th_hot)
    @printf("  acceptance 0.02 -> theta_cold   = %.4f\n", th_cold_2)
    @printf("  acceptance 0.01 -> theta_cold   = %.4f\n", th_cold_1)
    if isfinite(th_hot) && isfinite(th_cold_2)
        n_folds = log(th_hot / th_cold_2)
        @printf("  cooling e-folds (acceptance 0.50 -> 0.02) = %.2f; for a cap of S sweeps, 1 - alpha ~ %.2f / S\n",
                n_folds, n_folds)
    end
    println("  (main campaign for comparison: theta = $(MAIN_THETA))")
    println("\nSuggested: --schemes=ref,const:0.5,anneal:$(round(th_hot, digits=3)):$(round(th_cold_2, digits=3)):1,anneal:$(round(th_hot, digits=3)):$(round(th_cold_2, digits=3)):10")

    summary["theta_hot_median"] = th_hot
    summary["theta_cold_0.02_median"] = th_cold_2
    summary["theta_cold_0.01_median"] = th_cold_1
    params = Dict("stage" => "acceptance", "N" => N_values, "b_offsets" => offsets, "ninst" => n_instances,
                  "sweeps" => n_sweeps, "seed" => seed, "theta_grid" => theta_grid, "summary" => summary,
                  "elapsed_seconds" => Dates.value(now() - start_time) / 1000, "threads" => nthreads(),
                  "julia" => string(VERSION))
    open(base * "_params.json", "w") do f
        println(f, json_value(params))
    end
    open(base * "_aggregated.csv", "w") do f
        println(f, "N,b,theta,mean_acceptance,std_acceptance,mean_E_over_mean_a")
        for r in rows
            println(f, "$(r.N),$(r.b),$(r.theta),$(r.acc),$(r.acc_std),$(r.eoa)")
        end
    end
    println("\nFiles: $(base)_{data,aggregated}.csv, $(base)_params.json")
end

# ==============================================================================
# 6. STAGES `scan` AND `compare`: SCHEMES OVER POINTS (N, b)
# ==============================================================================

struct RunRow
    N::Int
    b::Int
    scheme::String
    sample::Int
    seed::Int
    success::Bool
    best_energy::Float64
    n_MCS_used::Int
    T0_used::Float64
    T_final::Float64
    n_MCS_limit::Int
end

"""
    execute_schemes(stage, points, schemes, samples, budget_per_N, seed, extra)

For every point (N, b) and every scheme, run `samples` replicas with a cap of
budget_per_N * N sweeps. Raw rows are appended to the data CSV block by block (one block
per point and scheme), then the aggregated CSV, the JSON parameters and a summary
(P_sat, paired comparison against `ref` when present) are written.
"""
function execute_schemes(stage::String, points, schemes::Vector{Schedule}, samples::Int,
                         budget_per_N::Int, seed::Int, extra::Dict)
    ts = timestamp_now()
    mkpath(EXPERIMENTS_FOLDER)
    base = joinpath(EXPERIMENTS_FOLDER, "T0cal_$(stage)_$(ts)")
    start_time = now()
    println("STAGE $(stage): points=$(length(points)), schemes=$(length(schemes)), samples=$samples, ",
            "cap=$(budget_per_N)*N sweeps, threads=$(nthreads())")

    all_rows = RunRow[]
    open(base * "_data.csv", "w") do io
        println(io, "N,b,kappa,scheme,sample,seed,success,best_energy,n_MCS_used,T0,T_final,n_MCS_limit")
        for (N, b) in points
            n_MCS_limit = budget_per_N * N
            for schedule in schemes
                chunk = Vector{RunRow}(undef, samples)
                t_block = time()
                # Thread-local buffers to avoid I/O contention
                # Use a large array indexed by threadid() to handle any threadid() value
                max_threads = max(1000, nthreads() * 10)
                local_chunks = [Vector{RunRow}() for _ in 1:max_threads]
                @threads for s in 1:samples
                    run_seed = run_seed_for(seed, N, b, s)
                    rng = MersenneTwister(run_seed)
                    numbers = generate_instance(N, b, rng)
                    r = run_sa(numbers, N, rng, schedule, n_MCS_limit)
                    row = RunRow(N, b, schedule.name, s, run_seed, r.success, r.best_energy,
                                  r.n_MCS_used, r.T0_used, r.T_final, n_MCS_limit)
                    tid = threadid()
                    if tid > max_threads
                        # Resize if needed (should not happen in practice)
                        resize!(local_chunks, tid)
                    end
                    push!(local_chunks[tid], row)
                end
                # Merge thread-local chunks in sample order
                idx = 1
                for tid in 1:max_threads
                    for row in local_chunks[tid]
                        chunk[idx] = row
                        idx += 1
                    end
                end
                for r in chunk
                    println(io, "$(r.N),$(r.b),$(r.b / r.N),$(r.scheme),$(r.sample),$(r.seed),$(r.success),$(r.best_energy),$(r.n_MCS_used),$(r.T0_used),$(r.T_final),$(r.n_MCS_limit)")
                end
                flush(io)
                append!(all_rows, chunk)
                @printf("  N=%d b=%d %-28s P_sat=%.2f  mean MCS=%.3g  (%.0f s)\n", N, b, schedule.name,
                        mean(r.success for r in chunk), mean(r.n_MCS_used for r in chunk), time() - t_block)
            end
        end
    end

    scheme_names = [s.name for s in schemes]
    has_ref = "ref" in scheme_names

    # paired comparison of a scheme against `ref` at one point
    function paired_counts(N, b, name)
        sel = Dict(r.sample => r.success for r in all_rows if r.N == N && r.b == b && r.scheme == name)
        ref = Dict(r.sample => r.success for r in all_rows if r.N == N && r.b == b && r.scheme == "ref")
        n_scheme_only = count(s -> sel[s] && !ref[s], keys(sel))
        n_ref_only = count(s -> !sel[s] && ref[s], keys(sel))
        return n_scheme_only, n_ref_only
    end

    open(base * "_aggregated.csv", "w") do f
        println(f, "N,b,kappa,scheme,count,P_sat,stderr_P_sat,mean_MCS_used,mean_best_energy,n_scheme_only,n_ref_only,p_sign_test")
        for (N, b) in points, name in scheme_names
            sel = [r for r in all_rows if r.N == N && r.b == b && r.scheme == name]
            isempty(sel) && continue
            p = mean(r.success for r in sel)
            se = sqrt(p * (1 - p) / length(sel))
            n1 = ""
            n2 = ""
            pv = ""
            if has_ref && name != "ref"
                a, c = paired_counts(N, b, name)
                n1 = string(a)
                n2 = string(c)
                pv = @sprintf("%.4g", sign_test_p_value(a, c))
            end
            println(f, "$N,$b,$(b / N),$name,$(length(sel)),$p,$se,$(mean(r.n_MCS_used for r in sel)),$(mean(r.best_energy for r in sel)),$n1,$n2,$pv")
        end
    end

    println("\nSummary (P_sat +- binomial standard error; paired comparison with ref: n_scheme_only/n_ref_only, sign-test p)")
    for (N, b) in points
        println("  N=$N b=$b (kappa=$(round(b / N, digits=3)))")
        for name in scheme_names
            sel = [r for r in all_rows if r.N == N && r.b == b && r.scheme == name]
            isempty(sel) && continue
            p = mean(r.success for r in sel)
            se = sqrt(p * (1 - p) / length(sel))
            paired_txt = ""
            if has_ref && name != "ref"
                a, c = paired_counts(N, b, name)
                paired_txt = @sprintf("  only_scheme/only_ref=%d/%d  p=%.3g", a, c, sign_test_p_value(a, c))
            end
            @printf("    %-30s P=%.2f+-%.2f  MCS=%.3g%s\n", name, p, se, mean(r.n_MCS_used for r in sel), paired_txt)
        end
    end

    params = merge(Dict("stage" => stage, "points" => [[N, b] for (N, b) in points],
                        "schemes" => scheme_names, "samples" => samples, "budget_per_N" => budget_per_N,
                        "seed" => seed, "elapsed_seconds" => Dates.value(now() - start_time) / 1000,
                        "threads" => nthreads(), "julia" => string(VERSION),
                        "T0_definition" => "theta * mean(numbers); theta = 0.25 reproduces sum/(4N)"), extra)
    open(base * "_params.json", "w") do f
        println(f, json_value(params))
    end
    println("\nFiles: $(base)_{data,aggregated}.csv, $(base)_params.json")
    return all_rows
end

function stage_scan(opts)
    N_values = opt_ints(opts, "N", DEFAULT_N_VALUES)
    offsets = opt_ints(opts, "b-offsets", DEFAULT_B_OFFSETS)
    theta_grid = opt_floats(opts, "theta-grid", [1/16, 1/8, 1/4, 1/2, 1.0, 2.0])
    schemes = [make_schedule("const:$theta") for theta in theta_grid]
    execute_schemes("scan", scan_points(N_values, offsets), schemes, opt_int(opts, "samples", 100),
                    opt_int(opts, "budget-per-N", 1_000_000), opt_int(opts, "seed", 16),
                    Dict("theta_grid" => theta_grid))
end

function stage_compare(opts)
    N_values = opt_ints(opts, "N", DEFAULT_N_VALUES)
    offsets = opt_ints(opts, "b-offsets", DEFAULT_B_OFFSETS)
    specs = opt_strings(opts, "schemes", ["ref", "const:0.5", "anneal:1.3:0.04:1", "anneal:1.3:0.04:10"])
    schemes = [make_schedule(spec) for spec in specs]
    execute_schemes("compare", scan_points(N_values, offsets), schemes, opt_int(opts, "samples", 100),
                    opt_int(opts, "budget-per-N", 10_000_000), opt_int(opts, "seed", 16),
                    Dict("schemes_spec" => specs))
end

# ==============================================================================
# 7. SPEED PILOT AND SELF-TEST
# ==============================================================================

"""
    stage_pilot(opts)

Measure the single-thread speed (flip attempts per second) with a temperature at which
no run succeeds (worst case) and project the worst-case wall-clock time of the other
stages for the sizes and replicas requested.
"""
function stage_pilot(opts)
    N_values = opt_ints(opts, "N", DEFAULT_N_VALUES)
    offsets = opt_ints(opts, "b-offsets", DEFAULT_B_OFFSETS)
    pilot_sweeps = opt_int(opts, "pilot-sweeps", 200_000)
    seed = opt_int(opts, "seed", 16)
    samples = opt_int(opts, "samples", 100)
    n_threads = nthreads()
    println("Pilot: $pilot_sweeps sweeps per size with theta = 0.01 (never succeeds; worst case), 1 thread; available threads = $n_threads")
    rate = Dict{Int,Float64}()
    for N in N_values
        b = N - offsets[1]
        rng = MersenneTwister(run_seed_for(seed, N, b, 1))
        numbers = generate_instance(N, b, rng)
        schedule = make_schedule("const:0.01")
        run_sa(numbers, N, MersenneTwister(1), schedule, 2000)               # JIT warm-up
        elapsed = @elapsed run_sa(numbers, N, MersenneTwister(2), schedule, pilot_sweeps)
        rate[N] = pilot_sweeps * N / elapsed
        @printf("  N=%d: %.3g attempts/s per thread\n", N, rate[N])
    end
    function projection(label, n_schemes, budget_per_N)
        total_seconds = sum(length(offsets) * samples * n_schemes * budget_per_N * N * N / rate[N]
                            for N in N_values)
        @printf("  %-36s worst case (all runs fail): %.1f h wall-clock with %d threads (%.1f core-hours)\n",
                label, total_seconds / n_threads / 3600, n_threads, total_seconds / 3600)
    end
    println("\nProjections (upper bound: successful runs stop early):")
    projection("scan (6 theta, cap 10^6*N)", 6, 1_000_000)
    projection("compare (4 schemes, cap 10^7*N)", 4, 10_000_000)
    projection("compare, 1 scheme", 1, 10_000_000)
end

function stage_selftest(opts)
    println("Self-test (N=10, 12; minimal budgets)...")
    base = Dict("N" => "10,12", "b-offsets" => "2,1", "samples" => "8", "ninst" => "4", "sweeps" => "500",
                "budget-per-N" => "2000", "theta-grid" => "1/8,1/2,2")
    stage_acceptance(base)
    stage_scan(base)
    stage_compare(merge(base, Dict("schemes" => "ref,const:0.5,anneal:1.3:0.04:1,anneal:1.3:0.04:4")))
    println("\nSelf-test finished.")
end

# ==============================================================================
# 8. MAIN
# ==============================================================================

function main()
    stage, opts = parse_args(ARGS)
    if stage == "acceptance"
        stage_acceptance(opts)
    elseif stage == "scan"
        stage_scan(opts)
    elseif stage == "compare"
        stage_compare(opts)
    elseif stage == "pilot"
        stage_pilot(opts)
    elseif stage == "selftest"
        stage_selftest(opts)
    else
        println("Usage: julia -t auto T0_calibration_SA4NPP.jl {pilot|acceptance|scan|compare|selftest} [--key=value ...]")
        println("See the header of this file and README.md for the description of each stage and option.")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
