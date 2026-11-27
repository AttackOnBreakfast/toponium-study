# extended/ — beyond the LO toponium K-factors (local work)

| stage | file | what |
|---|---|---|
| 0 | `0_solver_checks.py` | new solver against toponium.LSSolver, exact Coulomb, NPRR A.22/A.23/A.32, Born terms, hydrogen S and P |
| 1 | `1_width_estimate.py` | width scenarios on the run-6 SM window events, offline: K vs m_t (estimate) |
| 2 | `2_samples.py` | SM window samples per m_t and energy with every momentum (HPCC: `hpcc/submit.sh`) |
| 3 | `3_colour_split.py` | f1 = singlet share of each g g event, patched MadGraph standalone (`hpcc/slurm_split.sh`) |
| 4 | `4_width_kfactors.py` | width-scenario K-factors offline, validated against runs 7/8 (`hpcc/slurm_tables.sh`, `hpcc/slurm_kfactors.sh`) |
| 5 | `5_matching.py` | T1, T2 from the Born series; K' matched to NLO / NNLO baselines; checks vs [BCFMS] A.1 and lambda^3 (`hpcc/submit_stage5.sh`) |
| 6-9 | (to come) | potential beyond one loop, P wave, eps_H, budget |

Library: `topo_ext.py` (Widths, Potential/LogCoulomb, LSSolver, BornSeries, CoulombAnalytic, Hydrogen).
