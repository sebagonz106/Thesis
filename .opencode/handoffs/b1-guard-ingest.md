# B1 guard task contract (developer direct mode)

objective: Insert the B1 guard (constant+regime!="linear" must error) in run_phase_diagram_sweep, re-verify with check_patch.jl, run a 4-sweep integrity test, then clean up all test artifacts.

success_criteria:
- Guard inserted after the constant/theta_cold error block and before the fixed block (all constant checks grouped, before scheme = scheme_label).
- check_patch.jl exits 0 with compared=375/different=0, window failures=0, prefix violations=0, final OK line.
- integrity_test.jl runs 4 tiny sweeps with correct scheme labels, theta values, P_sat, and "CORRECTLY REJECTED".
- code/Base/Experiments/ emptied of test artifacts; integrity_test.jl deleted.

non_goals:
- Do not modify Exhaustive_NPP.jl, trajectory_SA4NPP.jl, T0_calibration/, plotters, LaTeX.
- Do not run C1-C7 experiments.

assumptions:
- julia is on PATH and the repo compiles the phase diagram module.

open_questions: none

accepted_tradeoffs: none

validation:
- julia code/Base/check_patch.jl code/Base/SA4NPP_phase_diagram_legacy.jl code/Base/SA4NPP_phase_diagram.jl
- julia code/Base/integrity_test.jl
- ls code/Base/Experiments/

ask_abort_triggers:
- check_patch.jl exits non-zero or reports differences/failures.
- integrity test assertions fail or rejection does not throw.
