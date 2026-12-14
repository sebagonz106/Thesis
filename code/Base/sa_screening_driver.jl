"""
sa_screening_driver.jl

Screening of SA cooling windows x stabilization schemes x cooling shapes at LOW budget
(see GUIDE.md, experiment C5). One call of run_phase_diagram_sweep per configuration; every call
is appended to Experiments/sa_screening_manifest.csv (window name, shape, stabilization, thetas and
data file) so that plot_sa_windows.py can name the configurations without parsing labels.

Usage (from the folder with SA4NPP_phase_diagram.jl):
    julia -t auto sa_screening_driver.jl
Before launching, replace the THETA_* constants with the values selected in C1 (acceptance
calibration) and C3 (Metropolis screening), and the points with the output of
select_points_from_ckk.py. The CKK reference of these points must be run with the same SEED
(experiment C2b of GUIDE.md), because ceilings are joined to the runs through the seed.
"""

include("SA4NPP_phase_diagram.jl")

# ---- temperature landmarks (dimensionless theta = T / <a>); REPLACE with C1/C3 results ----
THETA_TOP  = 8.0      # two octaves above the plateau (must lie inside the grid explored in C3)
THETA_HI   = 2.0      # upper edge of the Metropolis plateau
THETA_M    = 1.0      # selected Metropolis temperature (centre of the plateau)
THETA_LO   = 0.5      # lower edge of the plateau
THETA_CL   = 0.25     # first grid value below the plateau (edge of the cliff)
THETA_F    = 0.036    # freezing temperature: equilibrium acceptance 0.02 (C1)

# ---- screening design ----------------------------------------------------------------------
N_VALUES  = [30, 35]
B_VALUES  = [[27, 28], [32, 33]]        # CKK P ~ 0.7 and 0.5 at each N (select_points_from_ckk.py)
SAMPLES   = 100
BUDGET_PER_N = 1_000_000                 # S_s = 10^6 * N sweeps (low budget)
CHECKPOINTS = [1, 2, 3, 4, 5, 6]
SEED = 7                                 # screening seed: DIFFERENT from the final campaign (16) so the
                                         # selected configuration is not evaluated on the instances that selected it

WINDOWS = [   # (name, theta_hot, theta_cold): inside / across / outside the plateau
    ("W1_plateau_full",  THETA_HI,  THETA_LO),
    ("W2_plateau_upper", THETA_HI,  THETA_M),
    ("W3_plateau_lower", THETA_M,   THETA_LO),
    ("W4_to_cliff_edge", THETA_HI,  THETA_CL),
    ("W5_to_freeze",     THETA_HI,  THETA_F),
    ("W6_above",         THETA_TOP, THETA_HI),
    ("W7_below",         THETA_CL,  THETA_F),
]
STABILIZATIONS = [("L1", "linear"), ("LN", "quadratic"), ("LN2", "cubic")]   # 1, N, N^2 sweeps per temperature
SHAPES = ["geometric", "logarithmic"]

mkpath("Experiments")
manifest = joinpath("Experiments", "sa_screening_manifest.csv")
isfile(manifest) || open(manifest, "w") do io
    println(io, "window,shape,stabilization,theta_hot,theta_cold,data_file")
end

for shape in SHAPES, (wname, th_hot, th_cold) in WINDOWS, (sname, regime) in STABILIZATIONS
    println("\n>>> $shape | $wname | $sname | theta $th_hot -> $th_cold")
    _, _, data_file, _, _ = run_phase_diagram_sweep(N_VALUES, nothing, regime;
        b_values=B_VALUES, A=1.0, samples=SAMPLES, seed=SEED,
        cooling_strategy=shape, theta_hot=th_hot, theta_cold=th_cold,
        n_MCS_limit=BUDGET_PER_N, min_T=1e-12, checkpoint_exponents=CHECKPOINTS)
    open(manifest, "a") do io
        println(io, "$wname,$shape,$sname,$th_hot,$th_cold,$(basename(data_file))")
    end
    sleep(1.1)       # timestamps have 1-second resolution: never reuse a file name
end
println("\nManifest written: $manifest")
