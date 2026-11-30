# Comparison with the collaborator's note (M. Yanez Reyes, internal note v2)

This file says where our number for each item of the note is, and how our definitions differ. It quotes none of the
note's numbers, which are unpublished: put them next to ours from the note itself.

All paths are under `results/`. "Row" means the label in the `summary.txt` or the CSV column `K[<label>]`. Commas in labels
appear as `;` in CSV column names.

## Rows that reproduce the note's own set-up

At m_t = 172.5, 13 and 8 TeV: `6_potential/ext_mt172p50_<E>TeV/summary.txt` and `kprime_<E>_pstar{100,50}.csv`.

| Row | Set-up |
|---|---|
| `collaborator's potentials (JKT-CT25)` | singlet JKT with CT25NNLO's α_s + two-loop a₂; octet with α_s frozen below 25 GeV + a₂; LO width in G and events; NNLO subtraction at μ = m_t |
| `  + NLO width in G (his set-up)` | the same, with Γ_NLO (Chen et al.) in G and in the subtracted terms, and Γ_LO in the events |

The second row is the note's configuration minus the P wave, ε_H and the window truncation, which are not in ours yet
(see below). At 13 TeV, compare it with the note's K′ without ε_H in the same bin.

## Entry by entry

| Note entry | Ours: file → row | Status |
|---|---|---|
| NNLO baseline subtraction (T₁, T₂) | `5_matching/ext_mt*/summary.txt` → `NNLO baseline mu=1m_t` | done, all masses |
| NLO baseline | same file → `NLO baseline mu=1m_t` | done |
| subtraction against the threshold expansion | `5_matching/checks.txt` (b): one-loop term against BCFMS A.1, Lorentzian-smeared; (a): remainder ∝ λ³ | done |
| width in the subtracted terms | `5_matching` → `NNLO baseline mu=1m_t, NLO width in G` (Γ_NLO in G and T's) | done, all masses |
| two-loop Coulomb constant a₂ | `6_potential/ext_mt*/summary.txt` → line `a2 effects` (singlet, octet, octet model separately) | done, all masses |
| a₂ check (BKS: c₂ = 3a₂) | `6_potential/checks.txt` (a) | done |
| Coulomb scale κ = ½, 2 | `6_potential/ext_mt172p50_*/summary.txt` → `kappa = 1/2`, `kappa = 2` (both colours) | done, 172.5 |
| IR model of the singlet (form) | same → `IR form: frozen below 2.5 GeV`, `… 5 GeV`; bound states in `checks.txt` (c) | done, 172.5 |
| switch scale of the IR model | same → `IR switch at 2.5 GeV`, `… 10 GeV` | done, 172.5 |
| octet model (freezing 10, 50 GeV) | same → `octet frozen below 10 GeV`, `… 50 GeV` | done, 172.5 |
| octet freezing (remainder of the subtraction) | — | not done (subtraction of the frozen-potential expansion) |
| non-Coulomb potentials (estimate) | same → `non-Coulomb {constant,log}, s(…)`: 2 models × 3 scales | done, 172.5 |
| scale μ = m_t/2, 2 m_t | `6_potential` → `central, mu = m_t/2`, `… 2 m_t` (also `5_matching`) | done; **different definition**, see below |
| top-mass dependence | every stage at m_t = 170 … 175: `6_potential/summary_{13,8}TeV.txt` | done |
| width convention (NLO in G, LO in generator) | `4_width_kfactors` → `NLO(m_t)` against `NLO all`; `5_matching` NLO-width rows | done |
| P wave (and P wave with ε_H,S) | — | stage 7, to come |
| NLO hard × soft ε_H; strict against product; recoil rule | — | stage 8, to come |
| α_s(M_Z) variation | — | not done (parametric) |
| window truncation (4 < E < 20 GeV) | — | not done |
| MC statistics | `K_err[…]` and `dK_vs_…_err[…]` columns | done |

## Known differences in definitions

- **α_s(M_Z).** Our central singlet potential is runs 7/8's: JKT two-loop α_s at α_s(M_Z) = 0.120. The note uses CT25NNLO's
  α_s (0.118). The row `collaborator's potentials (JKT-CT25)` has the note's choice. The two differ by several percent of
  the excess; see that row's δΔ/Δ.
- **Octet.** Stages 4–5 use a Coulomb octet at α_s(25 GeV) (runs 7/8). Stage 6 uses the note's octet, frozen below 25 GeV
  with the one-loop bracket. The switch is the `octet model Coulomb(25) -> frozen25` part of the `a2 effects` line.
- **Scale variation.** Ours varies μ only in the subtracted T₁, T₂; the events keep MadGraph's dynamical scales. The note
  also moves the whole LO excess to μ (α_s(μ)²/α_s(event)² and the PDF ratio). The two μ bands are therefore not
  comparable; the central values (μ = m_t) are.
- **Width.** Ours uses Γ_LO(m_t) in G and in the events unless a row says otherwise.
- **Reweighting region.** E ≥ −20 GeV, W ≤ 2m_t + 4 (the generation window) and p* < 80 GeV. This is the same p* cut as
  the note, but our factor is not applied for 4 < E < 20 GeV (the window). Bins that start above 2m_t + 4 (8 TeV m_tt
  345–400 at low m_t) are affected.
- **Normalisation C.** The study's runs 7/8 `SM_full` samples (10 × 1M per mass), with their own MadGraph scales.
- **Colour split.** Per event, from the exact singlet projection of the MadGraph amplitudes (stage 3), for gg; qq̄ is pure
  octet.
