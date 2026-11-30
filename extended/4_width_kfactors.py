#!/usr/bin/env python3
"""STAGE 4 (extended) -- K-factors for the width scenarios, offline on the stage-2 samples with the exact colour split.

Per run ext_mt<m>_<E>TeV (runs 7/8's design at that mass and energy):
    Delta_bin = sum_{gg} w [f1 (|R1|^2 - 1) + (1 - f1)(|R8|^2 - 1)] + sum_{qq} w (|R8|^2 - 1)      (Fuks (16), offline)
    K_bin = 1 + Delta_bin / C_bin,    C = runs 7/8's own SM_full (10 x 1M, read only),
f1 per g g event from stage 3; window and selection as runs 7/8: reweighting for W <= 2 m_t + 4, p* < p_rw = 80 (R = 1 above,
as runs 7/8's MATRIX1), E >= -20,
selection 2 m_t - 20 <= W <= 2 m_t + 4 and p* < pcut (100 and 50: the two K files of runs 7/8).
The events carry Gamma_LO(m_t) in their Breit-Wigners (MadGraph's fixed width).

Scenarios (singlet: full JKT, alpha_s(mZ) = 0.12; octet: Coulomb at CT25(25 GeV); run 7's physics):
  run7 tables    run 7's own table files (green1_jkt_p80.dat, green8_coulomb_as25_p80.dat) and its interpolation
                 (6_tfactors.interp_table): the VALIDATION, to compare with run 7/8's K per bin
  LO(m_t)        our tables (topo_ext.LSSolver, n = 120, grid E -20..4 by 0.025, p 0..100 by 0.125), Gamma_LO(m_t)
  fixed G        Gamma_LO(170) = 1.4011 GeV in G only
  fixed all      and the events' Breit-Wigners moved to 1.4011 GeV (w x prod_{t,tbar} BW ratio; C as well)
  NLO(m_t)       Gamma_NLO(m_t) [Chen] in G only (the collaborator's set-up: NLO in G, LO in the generator)
  NLO all        and the events' Breit-Wigners at Gamma_NLO(m_t)
  running        Gamma(E, p) of Widths.running in G only
  running all    and the events' Breit-Wigners with the width at each top's virtuality

  uv run python 4_width_kfactors.py tables MT        factor tables of one mass (all scenarios; ~1 h, one job per mass)
  uv run python 4_width_kfactors.py kfactors RUN     K per bin and scenario -> results/4_width_kfactors/RUN/
  uv run python 4_width_kfactors.py summary [13TeV|8TeV]   K vs m_t per scenario (key bins), plot
"""

import glob
import os
import sys
import time

import numpy as np

from topo_ext import HERE, LSSolver, LogCoulomb, Potential, Widths, study_file


def load_stage_from_here(name):
    import importlib.util
    spec = importlib.util.spec_from_file_location(name.replace("-", "_"), os.path.join(HERE, f"{name}.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


S2 = load_stage_from_here("2_samples")   # the ext_* runs (registered in its copy of 6_tfactors)
tf6 = S2.tf6
OUT = os.path.join(HERE, "results", "4_width_kfactors")
TAB = os.path.join(OUT, "tables")
E0, DE, NE = -20.0, 0.025, 961
P0, DP, NP = 0.0, 0.125, 801
N_NODES = 120
SCEN = ("run7 tables", "LO(m_t)", "fixed G", "fixed all", "NLO(m_t)", "NLO all", "running", "running all")
G_SCEN = ("LO", "fixedG", "NLO", "running")                     # distinct Green's-function tables
TABLE_OF = {"LO(m_t)": "LO", "fixed G": "fixedG", "fixed all": "fixedG", "NLO(m_t)": "NLO", "NLO all": "NLO",
            "running": "running", "running all": "running"}
PCUTS = (100.0, 50.0)
KEY_BINS = {"13TeV": (("m_ttbar_250-3500", 0), ("m_ttbar_325-2000", 0), ("abs_y_ttbar_0-2.5", 0), ("HT_ttbar_0-2000", 0)),
            "8TeV": (("m_ttbar_345-1600", 0), ("pT_top_0-500", 0), ("abs_y_top_0-2.5", 0))}


def samples_module():
    return S2


def gamma_G(key, m):
    if key == "LO":
        return Widths.lo_scaled(m)
    if key == "fixedG":
        return Widths.lo_scaled(170.0)
    if key == "NLO":
        return float(Widths.nlo(m, float(tf6.ct25_alphas(m * m)))[0])
    if key == "running":
        return Widths.running(m, Widths.lo_scaled(m))
    raise ValueError(key)


def table_path(colour, m, key):
    return os.path.join(TAB, f"{colour}_mt{m:.2f}_{key}.npy")


def tables(m):
    """|R1|^2, |R8|^2 on the grid for every Green's-function width at mass m."""

    os.makedirs(TAB, exist_ok=True)
    Eg, Pg = E0 + DE * np.arange(NE), np.maximum(P0 + DP * np.arange(NP), 1e-3)
    a8 = float(tf6.ct25_alphas(tf6.OCTET_Q ** 2))
    for key in G_SCEN:
        for colour in ("singlet", "octet"):
            path = table_path(colour, m, key)
            if os.path.exists(path):
                print(f"{os.path.basename(path)}: exists")
                continue
            t0 = time.time()
            pot = Potential.jkt(alpha_mz=0.12) if colour == "singlet" else LogCoulomb.coulomb(a8, "octet")
            s = LSSolver(pot, 0, N_NODES, m, gamma_G(key, m))
            R2 = np.abs(s.table(Eg, Pg)) ** 2
            np.save(path + ".tmp.npy", R2)
            os.replace(path + ".tmp.npy", path)
            print(f"{os.path.basename(path)}: {time.time() - t0:.0f} s", flush=True)


def interp(tab, E, p):
    """Bilinear on the grid (as CALCGREEN), clamped at the edges; 1 below E0 (MATRIX1: no reweighting)."""

    a, b = (E - E0) / DE, (p - P0) / DP
    i = np.clip(np.floor(a).astype(int), 0, NE - 2)
    j = np.clip(np.floor(b).astype(int), 0, NP - 2)
    a, b = a - i, b - j
    v = (1 - a) * (1 - b) * tab[i, j] + a * (1 - b) * tab[i + 1, j] + (1 - a) * b * tab[i, j + 1] + a * b * tab[i + 1, j + 1]
    return np.where(E >= E0, v, 1.0)


def bw_weight(scen, t, tb, m):
    """The events' Breit-Wigner change of an 'all' scenario: prod_{t,tbar} [(s-m^2)^2 + m^2 G0^2]/[(s-m^2)^2 + D(s)],
    s = p^2 of each top system; D = m^2 G^2 (fixed, NLO) or s Gamma_LO(sqrt s)^2 (running); 1 otherwise."""

    G0 = Widths.lo_scaled(m)
    if scen not in ("fixed all", "NLO all", "running all"):
        return 1.0
    r = 1.0
    for p in (t, tb):
        s = tf6.Events.minv2(p)
        d = s - m * m
        if scen == "running all":
            D = s * (G0 * Widths.g(np.sqrt(np.maximum(s, 81.0 ** 2))) / Widths.g(m)) ** 2
        else:
            G = Widths.lo_scaled(170.0) if scen == "fixed all" else gamma_G("NLO", m)
            D = m * m * G * G
        r = r * (d * d + m * m * G0 * G0) / (d * d + D)
    return r


def run7_csv(run, pcut):
    """Run 7/8's K-factor CSV of this mass and energy (study results), as {(distribution, bin): row}."""

    src = run.replace("ext_", samples_module().tf6.RUNS[run]["src"] + "_")
    path = study_file("results", "6_tfactors", src, f"{tf6.kstem(pcut, 'coulomb_as25')}.csv")
    if path is None:
        return None, None
    rows = {}
    for line in open(path):
        if line.startswith("#") or line.startswith("distribution"):
            continue
        c = line.rstrip("\n").split(",")
        rows[(c[0], int(c[1]))] = dict(C=float(c[6]), T=float(c[10]), d=float(c[12]), de=float(c[13]))
    return path, rows


def load_run(run, log=print):
    """Events of a stage-2 run (w per event in pb, t, tb, observables, E, p*; f1 for g g) and C = runs 7/8's SM_full."""

    tf6.select(run)
    cfg = S2.tf6.RUNS[run]
    m = float(cfg["mt"])
    ev = {}
    for name, ch, seed in S2.samples():
        path = os.path.join(tf6.EV_DIR, f"{name}.npz")
        d = np.load(path)
        ev[ch] = dict(w=d["w"] / len(d["w"]), t=d["t"], tb=d["tb"], aqcdup=d["aqcdup"], scalup=d["scalup"],
                      path=path)
        if ch == "gg":
            ev[ch]["f1"] = np.load(path.replace(".npz", "_f1.npy"))
        log(f"{name}: {len(d['w'])} events, sigma {d['w'].mean():.5g} pb")
    src = run.replace("ext_", cfg["src"] + "_")
    C = tf6.load_group("SM_full_*.npz", base=os.path.join(tf6.OUTPUT, src, "events"))
    log(f"C = {src} SM_full: {len(C['w'])} events in {len(C['files'])} files, sigma {C['w'].sum():.5g} pb")
    oC = tf6.observables(C["t"], C["tb"])
    for ch, g in ev.items():
        g["o"] = tf6.observables(g["t"], g["tb"])
        g["E"], g["ps"] = tf6.E_pstar(g["t"], g["tb"])          # E = W - 2 m_t of this run
        g["rw"] = (g["E"] + 2 * m <= tf6.whi()) & (g["ps"] < cfg["p_rw"]) & (g["E"] >= E0)  # MATRIX1's region
    return dict(run=run, cfg=cfg, m=m, src=src, ev=ev, C=C, oC=oC)


def col(label):
    """A scenario label as a CSV column name (labels may contain commas)."""

    return label.replace(",", ";")


def K_tables(R, factors, ref, out, stem, head, log=print, suffix=""):
    """factors: {scenario: ({ch: (Delta factor per event, event weight)}, C weights)} -> per p* cut a CSV
    out/<stem>_pstar<cut><suffix>.csv with K, its MC error and the MC error of K - K[ref] (same events) per bin.
    Returns {(pcut, distribution): (K, K_err, dK_err)}."""

    ev, oC, m = R["ev"], R["oC"], R["m"]
    res = {}
    for pcut in PCUTS:
        sel = {ch: (g["E"] + 2 * m >= tf6.wlo()) & (g["E"] + 2 * m <= tf6.whi()) & (g["ps"] < pcut) for ch, g in ev.items()}
        rows = []
        F0, wC0 = factors[ref]
        for dname, spec in tf6.DISTRIBUTIONS.items():
            K, Ke, dK = {}, {}, {}
            c0 = tf6.binned(oC, wC0, spec)[0]
            for scen, (F, wC) in factors.items():
                c, ce = tf6.binned(oC, wC, spec)
                parts = [tf6.binned(ev[ch]["o"], F[ch][1] * F[ch][0] * sel[ch], spec) for ch in ev]
                d = sum(p[0] for p in parts)
                de = np.sqrt(sum(p[1] ** 2 for p in parts))
                K[scen], Ke[scen] = 1 + d / c, np.sqrt((de / c) ** 2 + (d * ce / c ** 2) ** 2)
                err = np.zeros(len(c))           # K - K[ref] on the same events: per-bin weights w F/c - w0 F0/c0
                for k in range(len(c)):
                    if c[k] > 0:
                        err[k] = np.sqrt(sum(tf6.binned(ev[ch]["o"], (F[ch][1] * F[ch][0] / c[k]
                                                                        - F0[ch][1] * F0[ch][0] / c0[k]) * sel[ch],
                                                        spec)[1][k] ** 2 for ch in ev))
                dK[scen] = err
            for k, (b1, b2) in enumerate(tf6.cells(spec)):
                rows.append([dname, k, *b1, *(b2 if b2 else ("", "")),
                             *[x for s in factors for x in (K[s][k], Ke[s][k], dK[s][k])]])
            res[(pcut, dname)] = (K, Ke, dK)
        path = os.path.join(out, f"{stem}_pstar{pcut:.0f}{suffix}.csv")
        with open(path, "w") as f:
            f.write(head.replace("PCUT", f"{pcut:.0f}"))
            f.write("distribution,bin,x1_lo,x1_hi,x2_lo,x2_hi," +
                    ",".join(f"K[{col(s)}],K_err[{col(s)}],dK_vs_{col(ref).replace(' ', '_')}_err[{col(s)}]"
                             for s in factors) + "\n")
            for r_ in rows:
                f.write(",".join(f"{x:.8g}" if isinstance(x, float) else str(x) for x in r_) + "\n")
        log(f"{os.path.relpath(path, HERE)}")
    return res


def kfactors(run):
    out = os.path.join(OUT, run)
    os.makedirs(out, exist_ok=True)
    lines = []
    log = lambda s="": (print(s, flush=True), lines.append(s))
    t0 = time.time()
    R = load_run(run, log)
    ev, C, oC, m, src, cfg = R["ev"], R["C"], R["oC"], R["m"], R["src"], R["cfg"]
    # factor tables
    t7 = {"singlet": study_file("results", "6_tfactors", src, "green1_jkt_p80.dat"),
          "octet": study_file("results", "6_tfactors", src, "green8_coulomb_as25_p80.dat")}
    if run.endswith("8TeV"):
        r7 = src.replace("run8", "run7").replace("8TeV", "13TeV")
        t7 = {k: v or study_file("results", "6_tfactors", r7, os.path.basename(f)) for (k, v), f in
              zip(t7.items(), ("green1_jkt_p80.dat", "green8_coulomb_as25_p80.dat"))}
    have7 = all(t7.values())
    factors = {}
    for scen in SCEN:
        if scen == "run7 tables":
            if not have7:
                log("run 7 tables not found: no validation")
                continue
            r = {ch: {c: np.abs(tf6.interp_table(tf6.load_table(t7[c]), g["E"], g["ps"])) ** 2 for c in t7}
                 for ch, g in ev.items()}
        else:
            key = TABLE_OF[scen]
            tab = {c: np.load(table_path(c, m, key)) for c in ("singlet", "octet")}
            r = {ch: {c: interp(tab[c], g["E"], g["ps"]) for c in tab} for ch, g in ev.items()}
        F = {}
        for ch, g in ev.items():
            if ch == "gg":
                f = g["f1"] * (r[ch]["singlet"] - 1) + (1 - g["f1"]) * (r[ch]["octet"] - 1)
            else:
                f = r[ch]["octet"] - 1
            F[ch] = (f * g["rw"], g["w"] * bw_weight(scen, g["t"], g["tb"], m))
        factors[scen] = (F, C["w"] * bw_weight(scen, C["t"], C["tb"], m))

    head = (f"# extended stage 4, {run}: K = 1 + Delta/C per width scenario (offline on {cfg['src']}'s design; "
            f"exact colour split), m_t = {m:g}, Gamma_LO = {Widths.lo_scaled(m)}, p* < PCUT\n")
    res = K_tables(R, factors, "LO(m_t)", out, f"kfactors_{tf6.ENERGY}TeV", head, log, suffix="_widths")
    for pcut in PCUTS:
        p7, rows7 = run7_csv(run, pcut)
        if p7 and "run7 tables" in factors:
            pulls, cdev = [], []
            for dname, spec in tf6.DISTRIBUTIONS.items():
                K, Ke, _ = res[(pcut, dname)]
                c = tf6.binned(oC, C["w"], spec)[0]
                for k in range(len(c)):
                    r7 = rows7.get((dname, k))
                    if r7 is None or r7["d"] == 0:
                        continue
                    cdev.append(abs(c[k] / r7["C"] - 1))
                    pulls.append((K["run7 tables"][k] - r7["T"]) / np.hypot(Ke["run7 tables"][k], r7["de"] / r7["C"]))
            pulls = np.array(pulls)
            log(f"  validation p* < {pcut:.0f} against {os.path.relpath(p7, os.path.dirname(HERE))}: C identical to "
                f"{max(cdev):.1e}; K(offline, run 7 tables) - K(run 7) over {len(pulls)} bins: mean pull "
                f"{pulls.mean():+.2f}, rms {pulls.std():.2f}, max |pull| {np.abs(pulls).max():.2f}")
    for dname, k in KEY_BINS["8TeV" if run.endswith("8TeV") else "13TeV"]:
        K, Ke, dK = res[(100.0, dname)]
        e = tf6.ALL_DISTRIBUTIONS[dname][0][1]
        log(f"  {dname} bin {e[k]:g}-{e[k + 1]:g} (p* < 100): " + ";  ".join(
            f"{s} {K[s][k]:.5f}" + (f" ({K[s][k] - K['LO(m_t)'][k]:+.5f} +- {dK[s][k]:.5f})" if s not in ("LO(m_t)",) else "")
            for s in factors))
    log(f"({time.time() - t0:.0f} s)")
    open(os.path.join(out, "summary.txt"), "w").write("\n".join(lines) + "\n")


def summary(scan):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    s2 = samples_module()
    runs = s2.names(scan)
    data = {}
    for run in runs:
        path = os.path.join(OUT, run, f"kfactors_{scan[:-3]}TeV_pstar100_widths.csv")
        if not os.path.exists(path):
            print(f"{run}: no K file yet")
            continue
        lines = [l for l in open(path) if not l.startswith("#")]
        head = lines[0].strip().split(",")
        for l in lines[1:]:
            c = l.strip().split(",")
            data[(run, c[0], int(c[1]))] = {h: c[i] for i, h in enumerate(head)}
    out = []
    fig, axs = plt.subplots(1, len(KEY_BINS[scan]), figsize=(4.8 * len(KEY_BINS[scan]), 4.2))
    mts = [float(s2.tf6.RUNS[r]["mt"]) for r in runs]
    for ax, (dname, k) in zip(axs, KEY_BINS[scan]):
        e = tf6.ALL_DISTRIBUTIONS[dname][0][1]
        out.append(f"{dname} bin {e[k]:g}-{e[k + 1]:g}, p* < 100: K per m_t = {', '.join(f'{x:g}' for x in mts)}")
        for s in SCEN:
            v = [float(data[(r, dname, k)][f"K[{s}]"]) if (r, dname, k) in data and f"K[{s}]" in data[(r, dname, k)]
                 else np.nan for r in runs]
            out.append(f"  {s:12s} " + "  ".join(f"{x:.5f}" for x in v) + f"   slope 170->175 {v[-1] - v[0]:+.5f}")
            ax.plot(mts, v, "o-" if s in ("LO(m_t)", "run7 tables") else ("s-" if "all" in s else ".--"), label=s)
        ax.set_title(f"{dname.split('_')[0]} {e[k]:g}–{e[k + 1]:g} ({scan})", fontsize=10)
        ax.set_xlabel("$m_t$ [GeV]")
        ax.grid(alpha=0.3)
    axs[0].set_ylabel("$K = 1 + \\Delta/\\mathrm{SM_{full}}$")
    axs[0].legend(fontsize=7, title="width: dashed G only, solid G + events", title_fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"K_vs_mt_{scan}.png"), dpi=150)
    open(os.path.join(OUT, f"summary_{scan}.txt"), "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "tables":
        tables(float(sys.argv[2]))
    elif cmd == "kfactors":
        kfactors(sys.argv[2])
    elif cmd == "summary":
        summary(sys.argv[2] if len(sys.argv) > 2 else "13TeV")
    else:
        sys.exit(__doc__)
