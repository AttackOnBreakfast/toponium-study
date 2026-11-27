#!/usr/bin/env python3
"""STAGE 5 (extended) -- the excess matched to a fixed-order baseline: subtract what an NLO / NNLO calculation contains.

EQUATION MAP (collaborator's note v2, Sec. "The subtraction"; Beneke et al. [BCFMS] arXiv:0911.5166 App. A)
  Born series        R = 1 + r1 + r2 + ...,  r1 = O1[1],  r2 = O1[r1] + O2[1]          (topo_ext.BornSeries)
                     V = V1 + V2 at one scale mu:  V1 = -4 pi C a(mu)/q^2,  V2 = -C a(mu)^2 [b0 ln(mu^2/q^2) + a1]/q^2
  squared factor     |R|^2 = 1 + T1 + T2 + O(a^3),  T1 = 2 Re r1,  T2 = 2 Re r2 + |r1|^2
  matched excess     Delta_n = sum_c |M_c|^2 ( |R_c|^2 - 1 - sum_{k<=n} T_{k,c} ),  n = 1 (NLO), 2 (NNLO baseline)
  per event          g g: f1 (|R1|^2 - 1 - T_1) + (1 - f1)(|R8|^2 - 1 - T_8);  q q~: |R8|^2 - 1 - T_8
The width enters the T's as in R (finite-width terms = zero-width ones smeared by a Lorentzian, stage 0 (f)); the
JKT confining tail and energy shift have no fixed-order counterpart (G0 of the T's is unshifted).

Couplings of the subtracted terms (two variants, both at mu = m_t/2, m_t, 2 m_t):
  baseline  a(mu) = CT25NNLO's alpha_s(mu), with V2: what an NNLO calculation with CT25NNLO contains (primary,
            as the collaborator)
  own       the expansion of OUR resummed potentials: singlet a(mu) of JKT (14) at alpha_s(mZ) = 0.12 with V2; octet
            tree Coulomb at CT25(25 GeV) without V2. The remainder is then strictly O(a^3) relative to our R; the
            difference to 'baseline' is the lower-order mismatch of the couplings (reported, not hidden).

Checks (`checks`):
  (a) order: for the resummed potential V1 + V2 (LogCoulomb), |R|^2 - 1 - T1 - T2 scales like lambda^3 when a -> lambda a
  (b) one-loop term against [BCFMS] A.1: the V2 part of the first Coulomb exchange, integrated over p* at zero width,
      is (pi C a/(2 beta)) (a/4pi) [a1 + b0 ln(mu^2/(4 m^2 beta^2))] x (m p/4 pi); at finite width the same smeared
      with a Lorentzian of half-width Gamma (both sides analytic in E + i Gamma)

  uv run python 5_matching.py checks
  uv run python 5_matching.py tables MT            T1, T2 tables (singlet, octet; 3 scales; 2 variants) of one mass
  uv run python 5_matching.py kfactors RUN         K'_NLO, K'_NNLO per bin -> results/5_matching/RUN/
"""

import os
import sys
import time

import numpy as np
from scipy import integrate

from topo_ext import (A1, BETA0, COLOUR, HERE, TWO_PI2, BornSeries, JKTPotential, LSSolver, LogCoulomb, Widths)

import importlib.util
_spec = importlib.util.spec_from_file_location("s4", os.path.join(HERE, "4_width_kfactors.py"))
S4 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(S4)
tf6 = S4.tf6
OUT = os.path.join(HERE, "results", "5_matching")
TAB = os.path.join(OUT, "tables")
MU_F = (0.5, 1.0, 2.0)
VARIANTS = ("baseline", "own")


def alpha_mu(variant, colour, mu):
    """(alpha at mu, include V2) of the subtracted terms."""

    if variant == "baseline":
        return float(tf6.ct25_alphas(mu * mu)), True
    if colour == "singlet":
        lam = JKTPotential.lambda_msbar_2loop(0.12)
        return float(JKTPotential.alpha_2loop(np.array(mu * mu), lam)), True
    return float(tf6.ct25_alphas(tf6.OCTET_Q ** 2)), False


def t_path(colour, m, variant, xf, width="LO"):
    w = "" if width == "LO" else f"_{width}"
    return os.path.join(TAB, f"T_{colour}_mt{m:.2f}_{variant}_mu{xf:g}{w}.npy")


def tables(m):
    """T1, T2 on stage 4's grid (E -20..4 by 0.025, p 0..100 by 0.125), Gamma_LO(m), n = 120 -> (2, NE, NP) arrays;
    and the baseline at mu = m_t with Gamma_NLO(m) [Chen] (the collaborator's width in G)."""

    os.makedirs(TAB, exist_ok=True)
    Eg, Pg = S4.E0 + S4.DE * np.arange(S4.NE), np.maximum(S4.P0 + S4.DP * np.arange(S4.NP), 1e-3)
    todo = [(v, c, xf, "LO") for v in VARIANTS for c in ("singlet", "octet") for xf in MU_F]
    todo += [("baseline", c, 1.0, "NLO") for c in ("singlet", "octet")]
    for variant, colour, xf, width in todo:
        G = S4.gamma_G(width, m)
        path = t_path(colour, m, variant, xf, width)
        if os.path.exists(path):
            continue
        if variant == "own" and colour == "octet" and xf != 1.0:
            continue                              # fixed coupling: no scale
        t0 = time.time()
        a, v2 = alpha_mu(variant, colour, xf * m)
        b = BornSeries(a, xf * m, colour, 0, S4.N_NODES, m, G, one_loop=v2)
        T = np.array([b.T(E, Pg) for E in Eg]).transpose(1, 0, 2)
        np.save(path + ".tmp.npy", T)
        os.replace(path + ".tmp.npy", path)
        print(f"{os.path.basename(path)}: alpha = {a:.5f}, V2 {v2}, Gamma = {G:.4f}, {time.time() - t0:.0f} s",
              flush=True)


def checks():
    out = os.path.join(OUT, "checks.txt")
    os.makedirs(OUT, exist_ok=True)
    lines = []
    log = lambda s="": (print(s, flush=True), lines.append(s))
    m, G, mu = 173.0, 1.49, 173.0
    a0 = float(tf6.ct25_alphas(mu * mu))
    p = np.array([2.0, 10.0, 30.0, 60.0])

    log("(a) order of the remainder |R|^2 - 1 - T1 - T2 for V = V1 + V2 (LogCoulomb), a -> lambda a, singlet and octet")
    for colour in ("singlet", "octet"):
        for E in (-5.0, 0.0, 3.0):
            rem = []
            lams = (0.05, 0.1, 0.2)
            for lam in lams:
                a = lam * a0
                V1, V2 = LogCoulomb.fixed_order(a, mu, colour)
                Vfull = LogCoulomb(V1.B0 + V2.B0, V2.B1)
                R2 = np.abs(LSSolver(Vfull, 0, 48, m, G).R(E, p)) ** 2
                T1, T2 = BornSeries(a, mu, colour, 0, 48, m, G).T(E, p)
                rem.append(R2 - 1 - T1 - T2)
            rem = np.array(rem)
            power = np.log(rem[2] / rem[1]) / np.log(2.0), np.log(rem[1] / rem[0]) / np.log(2.0)
            log(f"  {colour:7s} E = {E:+.0f}: local power over lambda 0.1->0.2: "
                + " ".join(f"{x:.3f}" for x in power[0]) + "   0.05->0.1: " + " ".join(f"{x:.3f}" for x in power[1])
                + "  (p* = " + ", ".join(f"{x:g}" for x in p) + ")")

    log("(b) one-loop part of the first exchange against [BCFMS] A.1, singlet, alpha = CT25(m_t), mu = m_t")
    C, a = COLOUR["singlet"], a0
    V1, V2 = LogCoulomb.fixed_order(a, mu, "singlet")
    s2 = LSSolver(V2, 0, 96, m, G)
    one = np.ones(len(s2.q), dtype=complex)

    def zero_width(Ep):              # -Im G^(1)[V2](E' + i0) = (m p/4pi) (pi C a m/(2p)) (a/4pi) [a1 + b0 ln(mu^2/(4p^2))]
        pp = np.sqrt(m * Ep)
        return (m * pp / (4 * np.pi)) * (np.pi * C * a * m / (2 * pp)) * (a / (4 * np.pi)) * \
            (A1 + BETA0 * np.log(mu ** 2 / (4 * pp * pp)))

    for E in (-10.0, -3.0, -1.0, 0.0, 1.0, 3.0, 8.0):
        r = s2.apply(E, one)
        lhs = np.sum(s2.w * s2.q ** 2 * G * np.abs(s2.G0(E, s2.q)) ** 2 * 2 * r.real) / TWO_PI2
        L = lambda Ep: zero_width(Ep) * (G / np.pi) / ((E - Ep) ** 2 + G * G)
        rhs = integrate.quad(L, 0, max(E, 0) + 1, limit=400)[0] + integrate.quad(L, max(E, 0) + 1, np.inf, limit=400)[0]
        log(f"  E = {E:+5.1f}: Gamma Int|G0|^2 2Re r_V2 = {lhs:.6e},  Lorentz-smeared A.1 = {rhs:.6e},  ratio {lhs / rhs:.6f}")
    open(out, "w").write("\n".join(lines) + "\n")


def kfactors(run):
    out = os.path.join(OUT, run)
    os.makedirs(out, exist_ok=True)
    lines = []
    log = lambda s="": (print(s, flush=True), lines.append(s))
    t0 = time.time()
    R = S4.load_run(run, log)
    ev, C, m = R["ev"], R["C"], R["m"]
    r2w = {}
    for width in ("LO", "NLO"):                 # |R|^2 with Gamma_LO (as the events) or Gamma_NLO in G (stage 4 tables)
        R2 = {c: np.load(S4.table_path(c, m, width)) for c in ("singlet", "octet")}
        r2w[width] = {ch: {c: S4.interp(R2[c], g["E"], g["ps"]) for c in R2} for ch, g in ev.items()}

    def T(colour, variant, xf, ch, width="LO"):
        path = t_path(colour, m, variant, xf if not (variant == "own" and colour == "octet") else 1.0, width)
        tab = np.load(path)
        g = ev[ch]
        return [np.where(g["E"] >= S4.E0, _interp0(tab[k], g["E"], g["ps"]), 0.0) for k in (0, 1)]

    def factor(ch, n, variant, xf, width="LO"):
        g, r2 = ev[ch], r2w[width]
        if n == 0:
            Ts = {c: (0.0, 0.0) for c in ("singlet", "octet")}
        else:
            Ts = {c: T(c, variant, xf, ch, width) for c in (("singlet", "octet") if ch == "gg" else ("octet",))}
        sub = {c: (r2[ch][c] - 1 - Ts[c][0] - (Ts[c][1] if n == 2 else 0.0)) for c in Ts}
        f = g["f1"] * sub["singlet"] + (1 - g["f1"]) * sub["octet"] if ch == "gg" else sub["octet"]
        return f * g["rw"]

    factors = {"LO excess": ({ch: (factor(ch, 0, None, None), g["w"]) for ch, g in ev.items()}, C["w"])}
    for n, tag in ((2, "NNLO"), (1, "NLO")):
        for variant in VARIANTS:
            for xf in (MU_F if variant == "baseline" else (1.0,)):
                key = f"{tag} {variant} mu={xf:g}m_t"
                factors[key] = ({ch: (factor(ch, n, variant, xf), g["w"]) for ch, g in ev.items()}, C["w"])
    # the collaborator's width set-up: Gamma_NLO in G and in the subtracted T's, Gamma_LO in the events
    factors["LO excess, NLO width in G"] = ({ch: (factor(ch, 0, None, None, "NLO"), g["w"]) for ch, g in ev.items()}, C["w"])
    for n, tag in ((2, "NNLO"), (1, "NLO")):
        factors[f"{tag} baseline mu=1m_t, NLO width in G"] = (
            {ch: (factor(ch, n, "baseline", 1.0, "NLO"), g["w"]) for ch, g in ev.items()}, C["w"])
    head = (f"# extended stage 5, {run}: K' = 1 + Delta_matched/C (LO excess, matched to NLO / NNLO baselines), "
            f"m_t = {m:g}, Gamma = {Widths.lo_scaled(m)}, p* < PCUT\n")
    res = S4.K_tables(R, factors, "NNLO baseline mu=1m_t", out, f"kprime_{tf6.ENERGY}TeV", head, log)
    for dname, k in S4.KEY_BINS["8TeV" if run.endswith("8TeV") else "13TeV"]:
        K, Ke, dK = res[(100.0, dname)]
        e = tf6.ALL_DISTRIBUTIONS[dname][0][1]
        log(f"  {dname} bin {e[k]:g}-{e[k + 1]:g} (p* < 100):")
        for s in factors:
            log(f"    {s:38s} K' = {K[s][k]:.5f} +- {Ke[s][k]:.5f}")
    log(f"({time.time() - t0:.0f} s)")
    open(os.path.join(out, "summary.txt"), "w").write("\n".join(lines) + "\n")


def _interp0(tab, E, p):
    """Bilinear on the grid, clamped (the T's are smooth); callers zero it below E0."""

    a, b = (E - S4.E0) / S4.DE, (p - S4.P0) / S4.DP
    i = np.clip(np.floor(a).astype(int), 0, S4.NE - 2)
    j = np.clip(np.floor(b).astype(int), 0, S4.NP - 2)
    a, b = a - i, b - j
    return (1 - a) * (1 - b) * tab[i, j] + a * (1 - b) * tab[i + 1, j] + (1 - a) * b * tab[i, j + 1] + a * b * tab[i + 1, j + 1]


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "checks":
        checks()
    elif cmd == "tables":
        tables(float(sys.argv[2]))
    elif cmd == "kfactors":
        kfactors(sys.argv[2])
    else:
        sys.exit(__doc__)
