# extended/ — beyond the LO toponium K-factors

This folder extends the study one level up (`../README.md`, `../writeup.pdf`). It has its own solver library
(`topo_ext.py`) and numbered stages, and it never modifies the study's files: those are imported read only.

It does two things:

1. **Width study.** It answers how the top-width convention affects the K-factors and their m_t dependence. Options are:
   - fixed Γ;
   - NLO Γ;
   - energy-dependent Γ;
   - Γ in the Green's function only, or everywhere.
2. **Beyond LO.** It reproduces independently the corrections of M. Yanez Reyes' internal note (v2):
   - the matching to the fixed-order NNLO baseline (subtraction of the α_s and α_s² terms);
   - the potential beyond one loop and its uncertainties;
   - still to come: the P wave and the NLO hard × soft factor ε_H.

   `COMPARISON.md` says, entry by entry, where to find our number for each item of that note.

**Status.** Stages 0–6 are done and checked (`results/check_results.txt`: all checks pass). Stages 7 (P wave), 8 (ε_H) and
9 (uncertainty budget) are to come.

---

## The answers so far

### 1. Does the m_t dependence of K come from the top width?

**No.** The table shows K = 1 + Δ/SM in the first CMS m_tt bin (250–400 GeV, 13 TeV, p* < 100 GeV), as LO matrix-element
reweighting (as runs 7/8: singlet full JKT, octet Coulomb at α_s(25 GeV)):

| Width | m_t = 170 | 171.25 | 172.5 | 173.75 | 175 | K(175) − K(170) |
|---|---|---|---|---|---|---|
| LO Γ(m_t) in G and events (runs 7/8) | 1.03838 | 1.04052 | 1.04271 | 1.04527 | 1.04802 | +0.00964 |
| **Γ fixed at Γ(170) = 1.4011 GeV, G and events** | 1.03838 | 1.04065 | 1.04298 | 1.04570 | 1.04863 | **+0.01024** |
| NLO Γ(m_t) (Chen et al.), G and events | 1.03877 | 1.04093 | 1.04317 | 1.04574 | 1.04853 | +0.00976 |
| energy-dependent Γ(E, p), G and events | 1.04190 | 1.04425 | 1.04666 | 1.04948 | 1.05250 | +0.01060 |
| Γ(170) in G only (events keep LO Γ(m_t)) | 1.03838 | 1.04143 | 1.04464 | 1.04836 | 1.05239 | +0.01400 |
| NLO Γ in G only, LO Γ in the generator | 1.04134 | 1.04363 | 1.04599 | 1.04874 | 1.05168 | +0.01035 |
| energy-dependent Γ(E, p) in G only | 1.04143 | 1.04375 | 1.04612 | 1.04890 | 1.05188 | +0.01045 |

- **Fixing the width everywhere hardly changes the slope** (+0.0102 against +0.0096). The m_t dependence comes from the
  threshold moving against fixed bin edges, not from Γ(m_t).
- **With one consistent width, the choice matters at the level of 1% of K − 1** (NLO against LO), and about 9% for the
  energy-dependent model, Γ(E, p) = Γ g(m*)/g(m_t) · m*/E_t at the top virtuality m*.
- **A different Γ in the Green's function and in the generator matters more.** NLO in G with LO in the generator adds
  7.7% to K − 1. Fixing Γ only in G produces the steep, unphysical slope of row 5.

The other key bins show the same pattern, at 8 TeV too: fixing the width everywhere changes K(175) − K(170) by at most
0.0013. The data and plots are in:
- `results/4_width_kfactors/summary_13TeV.txt` and `summary_8TeV.txt`;
- `K_vs_mt_13TeV.png` and `K_vs_mt_8TeV.png`;
- per-bin CSVs in `results/4_width_kfactors/ext_mt*/`.

The quick semi-analytic estimate (`results/1_width_estimate/`) agrees with the full calculation to within 6%.

### 2. The excess matched to NNLO, with the two-loop potential

K′ = 1 + Δ_matched/SM: the toponium excess minus the α_s and α_s² terms that a fixed-order NNLO calculation already
contains. Same bin, 13 TeV, μ = m_t unless stated:

| | m_t = 170 | 171.25 | 172.5 | 173.75 | 175 |
|---|---|---|---|---|---|
| LO excess K (no subtraction) | 1.03838 | 1.04052 | 1.04271 | 1.04527 | 1.04802 |
| K′, NNLO-matched, one-loop potential (stage 5) | 1.02134 | 1.02258 | 1.02381 | 1.02532 | 1.02683 |
| **K′, + two-loop a₂, octet frozen below 25 GeV (stage 6 central)** | **1.02320** | **1.02456** | **1.02589** | **1.02755** | **1.02920** |
| central, μ = m_t/2 | 1.02077 | 1.02200 | 1.02320 | 1.02471 | 1.02619 |
| central, μ = 2 m_t | 1.02511 | 1.02656 | 1.02800 | 1.02978 | 1.03156 |

The subtraction removes about 45% of the LO excess. The m_t slope shrinks in proportion, so the relative sensitivity stays
at about 23% of K′ − 1 per 5 GeV.

Not included yet:
- P wave (stage 7);
- ε_H (stage 8);
- the window-truncation piece 4 < E < 20 GeV (see "Known limitations").

The variations of the potential at m_t = 172.5 are in `results/6_potential/ext_mt172p50_13TeV/summary.txt`:
- κ = ½ and 2;
- IR switch at 2.5 and 10 GeV;
- IR form;
- octet freezing at 10 and 50 GeV;
- the non-Coulomb estimate;
- the collaborator's exact set-up.

---

## Where to find what

| Question | File (under `results/`) | What to read |
|---|---|---|
| Is everything consistent? | `check_results.txt` | one PASS/FAIL line per check (`check_results.py`) |
| Solver correct? | `0_solver_checks/summary.txt` | 27 checks: against the study's solver, exact Coulomb, NPRR A.22/A.23/A.32, Born terms, hydrogen S and P |
| Width question, quick estimate | `1_width_estimate/summary.txt`, `K_vs_mt.png` | ΔK per width scenario and mass |
| Colour split per event correct? | `3_colour_split/test.txt` | f1 against 2/(7 + 9β²cos²θ*) |
| Width question, full | `4_width_kfactors/summary_{13,8}TeV.txt`, `K_vs_mt_*.png` | K per scenario against m_t, key bins |
| Our offline K = runs 7/8? | `4_width_kfactors/ext_mt*/summary.txt` | `validation` lines (pulls per bin) |
| K per bin, every distribution | `4_width_kfactors/ext_mt*/kfactors_*_pstar{100,50}_widths.csv` | columns `K[scenario]`, `K_err[...]`, `dK_vs_LO(m_t)_err[...]` |
| NNLO / NLO-matched K′ | `5_matching/ext_mt*/summary.txt`, `kprime_*.csv` | `NNLO baseline mu=1m_t` (also μ = m_t/2, 2m_t; NLO width in G) |
| Subtraction correct? | `5_matching/checks.txt` | (a) remainder scales as λ³; (b) one-loop term against BCFMS A.1 |
| K′ with the two-loop potential | `6_potential/summary_{13,8}TeV.txt` | `central: a2, octet frozen25` against m_t |
| Potential variations, non-Coulomb | `6_potential/ext_mt172p50_13TeV/summary.txt` | δΔ/Δ per variation; `a2 effects` line |
| Two-loop potential correct? Bound states | `6_potential/checks.txt` | (a) c₂ = 3a₂; (b) V ratios; (c) E₁, \|ψ₁(0)\|² per model |
| Comparison with the collaborator's note | `../COMPARISON.md` | entry → our file and row |

**Column conventions.**
- Every CSV has one row per bin: `distribution, bin, x1_lo, x1_hi, x2_lo, x2_hi`, then three columns per scenario.
- `dK_vs_<ref>_err` is the MC error of the difference to the reference scenario on the same events. It is much smaller
  than `K_err`.
- `pstar100` is the main selection and `pstar50` the tighter one, as in runs 7/8.

---

## Stages

| Stage | Script | Computes | Where it runs |
|---|---|---|---|
| — | `topo_ext.py` | the library: `Widths`, `Potential`/`LogCoulomb` (JKT, a₂, κ, frozen), `LSSolver` (ℓ = 0, 1, any width model), `BornSeries`, `CoulombAnalytic`, `Hydrogen` | — |
| 0 | `0_solver_checks.py` | 27 solver checks | local, 1.5 min |
| 1 | `1_width_estimate.py` | width scenarios, semi-analytic, on the study's run-6 events | local, minutes |
| 2 | `2_samples.py` | SM window samples (1M gg + 1M qq̄ per m_t and energy) with every momentum, MadGraph | HPCC (`hpcc/submit.sh`) |
| 3 | `3_colour_split.py` | singlet share f1 of each gg event (patched MadGraph standalone) | HPCC (`hpcc/submit_analysis.sh`) |
| 4 | `4_width_kfactors.py` | width tables, K per scenario, validation against runs 7/8 | HPCC (`submit_analysis.sh`, tables: `slurm_tables.sh`) |
| 5 | `5_matching.py` | T₁, T₂ (Born series), K′ matched to NLO and NNLO, checks | HPCC (`hpcc/submit_stage5.sh`) |
| 6 | `6_potential.py` | potential beyond one loop: tables, K′ per model, checks | checks local; rest HPCC (`hpcc/submit_stage6.sh`) |
| — | `check_results.py` | consistency of everything in `results/` | local, seconds |

Every stage file opens with an EQUATION MAP (paper equation → code). Every function's docstring starts with the equation
it implements.

### How to run

- **Locally,** from `extended/` (the study's uv environment): `uv run python <stage>.py <cmd>`. Each docstring lists its
  commands.
- **On the MSU HPCC,** from `extended/` on a dev node: `CONSTRAINT=amd24 bash hpcc/submit_<…>.sh`. The scripts find their
  own folder. SLURM logs go to the `#SBATCH --output` path at the top of each `slurm_*.sh`; change it for another user.
- **Where things live:**
  - event samples in `../../output/ext_<run>/` (outside the repo; on the HPCC only);
  - factor tables in `results/**/tables/` (gitignored, regenerable: `tables` commands);
  - C (the SM normalisation) is the study's own run 7/8 `SM_full` samples.
- **To regenerate everything:** stage 2 (samples) → 3 (`split`) → 4 → 5 → 6 → `check_results.py`.

### Provenance

| Results | Produced by the code of commit |
|---|---|
| stage 4 | e566b43 |
| stages 5 and 6 | 0c956a7 |
| stages 0 and 1 | 0c956a7, rerun locally; identical to their first runs |

---|---|
| stage 4 | e566b43 |
| stages 5 and 6 | 37ea782 |
| stage-6 text files | 37ea782, with the collaborator's quoted numbers removed afterwards; the K values are unchanged |

Stages 0 and 1 were rerun at the commit that adds this README.

---

## Conventions

- **Masses and widths.** m_t = 170, 171.25, 172.5, 173.75, 175 GeV. Γ_LO(m_t) = 1.49 GeV · g(m_t)/g(173), as runs 7/8.
- **Couplings.**
  - Singlet: JKT potential with two-loop α_s at α_s(M_Z) = 0.120 (runs 7/8).
  - Octet: Coulomb at CT25NNLO's α_s(25 GeV) (stages 4–5), or frozen below 25 GeV (stage 6).
  - Subtraction: CT25NNLO's α_s(μ).
- **Reweighting region.** 2m_t − 20 ≤ W ≤ 2m_t + 4 and p* < 80 GeV (R = 1 outside, as the MATRIX1 patch of runs 7/8),
  E ≥ −20 GeV.
- **Scale variation μ = m_t/2, 2 m_t.** Here it varies only the scale of the subtracted terms T₁ and T₂. The events keep
  MadGraph's own scales.
- **Sign of G.** As the study: G → G0 = 1/(E + iΓ − p²/m_t) at zero coupling.

## Known limitations

- **Window edge.** Events are generated only up to W = 2m_t + 4. Bins that start at or above that edge (8 TeV m_tt
  345–400 at m_t ≤ 171.25) miss the threshold effect between E = 4 and 20 GeV. Their K is not usable until that piece is
  estimated.
- **Still missing.** P wave, ε_H and the recoil of the pair (radiation) are not yet included.
