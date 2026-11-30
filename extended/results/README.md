# extended/results

One folder per stage, each with a `summary.txt` (or `summary_<E>TeV.txt`) to start from. Per-run folders are
`ext_mt<m_t>_<E>TeV/`, holding `summary.txt` and one CSV per p* cut. `check_results.txt` is the consistency check of all
of them (`../check_results.py`).

| Folder | Start with |
|---|---|
| `0_solver_checks/` | `summary.txt`: 27 solver checks |
| `1_width_estimate/` | `summary.txt`, `K_vs_mt.png`: width scenarios, semi-analytic estimate |
| `3_colour_split/` | `test.txt`: per-event singlet share against the analytic 2/(7 + 9β²cos²θ*) |
| `4_width_kfactors/` | `summary_13TeV.txt`, `K_vs_mt_13TeV.png` (and 8 TeV): K per width scenario against m_t |
| `5_matching/` | `ext_mt172p50_13TeV/summary.txt`, `checks.txt`: K′ matched to NLO / NNLO |
| `6_potential/` | `summary_13TeV.txt`, `ext_mt172p50_13TeV/summary.txt`, `checks.txt`: potential beyond one loop |

The `tables/` subfolders (factor tables, about 60 MB) are not in the repository: the `tables` commands of each stage
regenerate them. See `../README.md` for the questions these files answer.
