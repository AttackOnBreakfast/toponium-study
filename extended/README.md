# extended/ — beyond the LO toponium K-factors (local work)

| stage | file | what |
|---|---|---|
| 0 | `0_solver_checks.py` | new solver against toponium.LSSolver, exact Coulomb, NPRR A.22/A.23/A.32, Born terms, hydrogen S and P |
| 1 | `1_width_estimate.py` | width scenarios on the run-6 SM window events, offline: K vs m_t (estimate) |
| 2-9 | (to come) | per-mass SM window samples with full momenta, colour split, width K-factors, matching, potential, P wave, eps_H, budget |

Library: `topo_ext.py` (Widths, Potential/LogCoulomb, LSSolver, BornSeries, CoulombAnalytic, Hydrogen).
