#!/usr/bin/env python3
"""STAGE 1 (extended) -- how much the top-width choice moves the K-factors: an estimate before any new event sample.

For each m_t of the scan (runs 7-8) and each width scenario, the factor tables are made with topo_ext.LSSolver and
applied OFFLINE to the run-6 SM window samples (unmodified matrix element, m_t = 173, Gamma = 1.49), which are local:
    Delta_bin = sum_{gg events} w [f1 (|R1|^2 - 1) + f8 (|R8|^2 - 1)] + sum_{qq events} w (|R8|^2 - 1),
    K_bin = 1 + Delta_bin / C_bin,   C = SM_full (run 6, 10 x 1M),
in the run-7 window: 2 m_t - 20 <= W <= 2 m_t + 4, p* < 100 GeV (pstar100 files of runs 7-8).

Approximations (an estimate, not the result; stage 4 does it on per-mass samples with the exact colour split):
  - colour split of gg at threshold, f1 = 2/7, f8 = 5/7 (the event's own |M1|^2/|M|^2 is not stored in the npz);
  - the m_t = 173 events stand in for every mass: (E, p*) are taken relative to each mass's threshold.
Both are common to all scenarios at one mass, so the DIFFERENCES between scenarios are much better determined than
the K's themselves; their MC error is computed on the same events (correlated).

Scenarios (singlet: full JKT, alpha_s(mZ) = 0.12, two loop; octet: Coulomb at alpha_s = CT25(25 GeV): run 7's set-up)
  LO(m_t)        Gamma = Widths.lo_scaled(m_t) in G (the reference: runs 7-8)
  fixed G        Gamma = Gamma_LO(170) = 1.4011 GeV in G only; the events keep Gamma_LO(m_t)
  fixed all      as fixed G, and the events' top Breit-Wigners moved to 1.4011 GeV too:
                 w -> w prod_{t, tbar} [(p^2 - m^2)^2 + m^2 Gamma_LO^2] / [(p^2 - m^2)^2 + m^2 Gamma_fix^2]
                 (MadGraph's fixed-width propagators; applied to C as well; the normalisation (BR != 1) cancels in K)
  NLO(m_t)       Gamma = Widths.nlo(m_t, alpha_s(m_t) of CT25NNLO) in G only (as the collaborator's set-up)
  NLO all        as NLO(m_t), and the events' Breit-Wigners moved to the NLO width too (consistent NLO width)
  running        Gamma(E, p) = Widths.running(m_t, Gamma_LO(m_t)) in G only
  running all    as running, and the events' Breit-Wigners with the width at the top's virtuality, the analogue of the
                 ResBos2/CDF energy-dependent width: m^2 Gamma^2 -> s Gamma_LO(sqrt s)^2, s = p^2 (bw_ratio_running)

  uv run python 1_width_estimate.py          -> results/1_width_estimate/{summary.txt, K_vs_mt.png, tables/}
"""

import os
import time

import numpy as np

from topo_ext import HERE, STUDY, LSSolver, LogCoulomb, Potential, Widths, load_stage

tf6 = load_stage("6_tfactors")          # read only: events, observables, binnings, CT25 alpha_s
OUT = os.path.join(HERE, "results", "1_width_estimate")
TAB = os.path.join(OUT, "tables")
EV = os.path.join(os.path.dirname(STUDY), "output", "run6_final_kfactors_13TeV", "events")
MT_SCAN = (170.0, 171.25, 172.5, 173.75, 175.0)
M_EV, G_EV = 173.0, 1.49                # the run-6 events
F1, F8 = 2.0 / 7.0, 5.0 / 7.0           # gg colour split at threshold
E0, DE, NE = -20.0, 0.05, 481           # table grid: E in [-20, 4]
P0, DP, NP = 0.0, 0.25, 401             # p in [0, 100]
N_NODES = 64
SCEN = ("LO(m_t)", "fixed G", "fixed all", "NLO(m_t)", "NLO all", "running", "running all")
BINS = (("m_ttbar_250-3500", 0), ("m_ttbar_325-2000", 0), ("m_ttbar_345-1600", 0), ("m_ttbar_345-1600", 1),
        ("HT_ttbar_0-2000", 0), ("pT_top_0-500", 0))
lines = []


def log(s=""):
    print(s, flush=True)
    lines.append(s)


def gamma_G(scen, m):
    """The width in the Green's function: a number, or Gamma(E, p) for 'running'."""

    if scen == "LO(m_t)":
        return Widths.lo_scaled(m)
    if scen in ("fixed G", "fixed all"):
        return Widths.lo_scaled(170.0)
    if scen in ("NLO(m_t)", "NLO all"):
        return float(Widths.nlo(m, float(tf6.ct25_alphas(m * m)))[0])
    if scen in ("running", "running all"):
        return Widths.running(m, Widths.lo_scaled(m))
    raise ValueError(scen)


def table(colour, m, scen):
    """|R|^2 on the grid for one colour, mass and width scenario (cached in tables/)."""

    key = {"fixed all": "fixed G", "running all": "running", "NLO all": "NLO(m_t)"}.get(scen, scen).replace("(m_t)", "").replace(" ", "")
    path = os.path.join(TAB, f"{colour}_mt{m:.2f}_{key}.npy")
    if os.path.exists(path):
        return np.load(path)
    t0 = time.time()
    pot = Potential.jkt(alpha_mz=0.12) if colour == "singlet" else \
        LogCoulomb.coulomb(float(tf6.ct25_alphas(tf6.OCTET_Q ** 2)), "octet")
    s = LSSolver(pot, 0, N_NODES, m, gamma_G(scen, m))
    Eg, Pg = E0 + DE * np.arange(NE), np.maximum(P0 + DP * np.arange(NP), 1e-3)
    R2 = np.abs(s.table(Eg, Pg)) ** 2
    np.save(path, R2)
    log(f"  table {os.path.basename(path)}: {time.time() - t0:.0f} s")
    return R2


def interp(tab, E, p):
    """Bilinear on the grid (as CALCGREEN); 1 outside (E < -20: no reweighting in MATRIX1)."""

    a, b = (E - E0) / DE, (p - P0) / DP
    i = np.clip(np.floor(a).astype(int), 0, NE - 2)
    j = np.clip(np.floor(b).astype(int), 0, NP - 2)
    a, b = a - i, b - j
    v = (1 - a) * (1 - b) * tab[i, j] + a * (1 - b) * tab[i + 1, j] + (1 - a) * b * tab[i, j + 1] + a * b * tab[i + 1, j + 1]
    return np.where(E >= E0, v, 1.0)


def bw_ratio(g, m, G_old, G_new):
    """prod over t, tbar of [(p^2 - m^2)^2 + m^2 G_old^2] / [(p^2 - m^2)^2 + m^2 G_new^2], virtualities taken
    relative to the events' mass (p^2 - M_EV^2 stands for p^2 - m^2)."""

    r = 1.0
    for k in ("t", "tb"):
        d = tf6.Events.minv2(g[k]) - M_EV ** 2
        r = r * (d * d + m * m * G_old ** 2) / (d * d + m * m * G_new ** 2)
    return r


def bw_ratio_running(g, m, G_ref):
    """prod over t, tbar of [(s - m^2)^2 + m^2 G_ref^2] / [(s - m^2)^2 + s Gamma(sqrt s)^2],  s = p^2 - M_EV^2 + m^2,
    Gamma(sqrt s) = G_ref g(sqrt s)/g(m) (LO width at the top's virtuality; equal to G_ref on shell)."""

    r = 1.0
    for k in ("t", "tb"):
        d = tf6.Events.minv2(g[k]) - M_EV ** 2
        s = d + m * m
        Gs = G_ref * Widths.g(np.sqrt(s)) / Widths.g(m)
        r = r * (d * d + m * m * G_ref ** 2) / (d * d + s * Gs ** 2)
    return r


def reweight(scen, g, m):
    """The events' Breit-Wigner change of the scenario (1 when only G changes)."""

    if scen == "fixed all":
        return bw_ratio(g, m, Widths.lo_scaled(m), Widths.lo_scaled(170.0))
    if scen == "NLO all":
        return bw_ratio(g, m, Widths.lo_scaled(m), gamma_G("NLO(m_t)", m))
    if scen == "running all":
        return bw_ratio_running(g, m, Widths.lo_scaled(m))
    return 1.0


def main():
    os.makedirs(TAB, exist_ok=True)
    t0 = time.time()
    C = tf6.load_group("SM_full_ll_13TeV_s71*1.npz", base=EV)
    win = {ch: tf6.load_group(f"SM_win_{ch}_s*.npz", base=EV) for ch in ("gg", "qq")}
    oC = tf6.observables(C["t"], C["tb"])
    ow = {ch: tf6.observables(g["t"], g["tb"]) for ch, g in win.items()}
    kin = {ch: tf6.E_pstar(g["t"], g["tb"]) for ch, g in win.items()}       # E = W - 2*173, p*
    log(f"run-6 events: SM_full {len(C['w'])} (sigma {C['w'].sum():.4f} pb), SM_win gg {len(win['gg']['w'])}, "
        f"qq {len(win['qq']['w'])}  ({os.path.relpath(EV, STUDY)})")
    log(f"widths [GeV]: " + ", ".join(f"m_t {m:g}: LO {Widths.lo_scaled(m):.4f}, NLO {gamma_G('NLO(m_t)', m):.4f}"
                                     for m in MT_SCAN))
    log(f"fixed: Gamma_LO(170) = {Widths.lo_scaled(170.0):.4f}; alpha_s(m_t) of CT25NNLO for NLO")
    log("")

    res = {}          # (m, scen) -> {binning: (K, dK_stat_vs_ref, Delta)}
    for m in MT_SCAN:
        log(f"m_t = {m:g} GeV")
        F = {}
        for scen in SCEN:
            R1, R8 = table("singlet", m, scen), table("octet", m, scen)
            fac, wts = {}, {}
            for ch in ("gg", "qq"):
                E, ps = kin[ch]
                W = E + 2 * M_EV
                sel = (E >= -20.0) & (E <= 4.0) & (ps < 100.0)           # 2 m_t - 20 <= W <= 2 m_t + 4, p* < 100
                r1, r8 = interp(R1, E, ps), interp(R8, E, ps)
                f = (F1 * (r1 - 1) + F8 * (r8 - 1)) if ch == "gg" else (r8 - 1)
                wch = win[ch]["w"] * reweight(scen, win[ch], m)
                fac[ch], wts[ch] = f * sel, wch
            wC = C["w"] * reweight(scen, C, m)
            F[scen] = (fac, wts, wC)
        for scen in SCEN:
            fac, wts, wC = F[scen]
            out = {}
            for dname, k in BINS:
                spec = tf6.ALL_DISTRIBUTIONS[dname]
                c = tf6.binned(oC, wC, spec)[0]
                d = sum(tf6.binned(ow[ch], wts[ch] * fac[ch], spec)[0] for ch in ("gg", "qq"))
                # MC error of K - K_ref on the same events (window part; C is common up to the BW reweighting)
                f0, w0, wC0 = F["LO(m_t)"]
                c0 = tf6.binned(oC, wC0, spec)[0][k]
                dd = np.sqrt(sum(tf6.binned(ow[ch], wts[ch] * fac[ch] / c[k] - w0[ch] * f0[ch] / c0, spec)[1][k] ** 2
                                 for ch in ("gg", "qq")))
                out[(dname, k)] = (1 + d[k] / c[k], dd, d[k])
            res[(m, scen)] = out
        ref = res[(m, "LO(m_t)")]
        for dname, k in BINS:
            e = tf6.ALL_DISTRIBUTIONS[dname][0][1]
            Kr = ref[(dname, k)][0]
            log(f"  {dname} bin {e[k]:g}-{e[k + 1]:g}: K(LO) = {Kr:.5f};  " + ";  ".join(
                f"{s}: {res[(m, s)][(dname, k)][0] - Kr:+.5f}({1e5 * res[(m, s)][(dname, k)][1]:.0f}) "
                f"({100 * (res[(m, s)][(dname, k)][0] - Kr) / (Kr - 1):+.1f}% of K-1)"
                for s in SCEN[1:]))
        log("")

    log("K - 1 in m_tt 250-400 against m_t (slope over 170 -> 175 GeV):")
    for s in SCEN:
        k = [res[(m, s)][("m_ttbar_250-3500", 0)][0] - 1 for m in MT_SCAN]
        log(f"  {s:10s} " + "  ".join(f"{x:.5f}" for x in k) + f"   slope {k[-1] - k[0]:+.5f}")
    log("")
    log("reference: run 7 K(m_tt 250-400) = 1.0384, 1.0404, 1.0427, 1.0452, 1.0480 (per-mass samples, exact colour split)")
    log(f"({time.time() - t0:.0f} s)")
    open(os.path.join(OUT, "summary.txt"), "w").write("\n".join(lines) + "\n")
    plot(res)


def plot(res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.2))
    for ax, (dname, k) in zip(axs, BINS[:3]):
        e = tf6.ALL_DISTRIBUTIONS[dname][0][1]
        for s in SCEN:
            ax.plot(MT_SCAN, [res[(m, s)][(dname, k)][0] for m in MT_SCAN],
                    "o-" if s == "LO(m_t)" else ("s-" if "all" in s else ".--"), label=s)
        ax.set_title(f"$m_{{t\\bar t}}$ {e[k]:g}–{e[k + 1]:g} GeV (13 TeV, estimate)")
        ax.set_xlabel("$m_t$ [GeV]")
        ax.set_ylabel("$K = 1 + \\Delta/\\mathrm{SM_{full}}$")
        ax.grid(alpha=0.3)
    axs[0].legend(title="width: dashed G only, solid G and events", fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "K_vs_mt.png"), dpi=150)


if __name__ == "__main__":
    main()
