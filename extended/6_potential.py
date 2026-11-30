#!/usr/bin/env python3
"""STAGE 6 (extended) -- the potential beyond one loop: two-loop constant, Coulomb scale, infrared model, octet model,
and an estimate of the non-Coulomb potentials; their effect on the NNLO-matched K' (stage 5's subtraction).

EQUATION MAP (collaborator's note v2, Sec. "The potential beyond one loop"; [BKS] Beneke-Kiyo-Schuller hep-ph/0501289)
  two-loop Coulomb   V_R(q) = -4 pi D_R alpha(q)/q^2 [1 + a1 x + a2^R x^2],  x = alpha/4pi              Potential.V_pert
                     a2^1 = 155.84 [BCY 2.4],  a2^8 = a2^1 + (pi^4 - 12 pi^2) C_A^2 = -33.39 [KPSSS]
  Coulomb scale      alpha at kappa q: bracket 1 + (a1 + b0 L) x + [a2 + (2 a1 b0 + b1) L + b0^2 L^2] x^2,
                     L = ln kappa^2 ([BKS] Eq. 4): V unchanged through x^2; kappa = 1/2, 2           Potential.V_pert
  [BKS] check        fixed coupling: |psi_n(0)|^2 changes by 3 a2 x^2 + O(x^3) when a2 is switched on        checks (a)
  IR model           JKT (15) Richardson below p_match = 5 GeV  ->  p_match = 2.5, 10 GeV (switch scale), or
                     the perturbative bracket with the coupling frozen below 2.5 or 5 GeV, no IR piece (form)
  octet model        bracket with CT25NNLO's coupling frozen below Q0 = 25 GeV (the collaborator's), Q0 = 10, 50
  non-Coulomb (est.) Delta_nC = delta(E) f1 (|R1|^2 - 1) per g g event (colour-singlet S wave = spin singlet at LO):
                     delta constant = s, or delta(E) = s ln beta(E)/ln beta(E_1), beta = |(E + i Gamma)/m_t|^(1/2)
                     ([BCFMS] c_X ln beta, c_X = -7.56 for 1S0[1]); s = 5.3, 10.8, 11.2 % = the non-Coulomb share of
                     |R_1(0)|^2 at mu_B/2, mu_B, 2 mu_B (mu_B = 52.7 GeV; [BKS] in the MSbar scheme, as used by Klein
                     et al.); E_1 = ground state of the central singlet potential (Gamma = 0)
The subtraction is stage 5's baseline (CT25NNLO alpha_s(mu), V1 + V2): none of the above changes T1, T2 (a2 enters
the Born series at alpha^3; kappa only reshuffles orders beyond x^1 in T2's potential).

Potentials (singlet: JKT (14) at alpha_s(mZ) = 0.12 as runs 7/8; 'jktct25' = JKT with CT25NNLO's alpha_s, the
collaborator's singlet). Central of this stage: singlet jkt_a2, octet frozen25_a2, Gamma_LO(m_t) in G and events.

  uv run python 6_potential.py checks              (a) [BKS] 3 a2, (b) potential ratios, (c) bound states per model
  uv run python 6_potential.py jobs                the table jobs "MT COLOUR MODEL WIDTH" (for hpcc/submit_stage6.sh)
  uv run python 6_potential.py table MT COLOUR MODEL WIDTH     one |R|^2 table on stage 4's grid (~30 s)
  uv run python 6_potential.py tables MT           all tables of one mass
  uv run python 6_potential.py kfactors RUN        K' per potential model -> results/6_potential/RUN/
  uv run python 6_potential.py summary [13TeV|8TeV]   central K' vs m_t, budget table at 172.5
"""

import importlib.util
import os
import sys
import time

import numpy as np
from scipy.optimize import brentq

from topo_ext import A1, A2, COLOUR, HERE, Hydrogen, JKTPotential, LSSolver, LogCoulomb, Potential, Widths

_spec = importlib.util.spec_from_file_location("s5", os.path.join(HERE, "5_matching.py"))
S5 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(S5)
S4 = S5.S4
tf6 = S4.tf6
OUT = os.path.join(HERE, "results", "6_potential")
TAB = os.path.join(OUT, "tables")
MT_VAR = 172.5                                   # the mass of the variations (central at every mass)
SHARES = {"mu_B/2": 0.053, "mu_B": 0.108, "2mu_B": 0.112}

LAM12 = JKTPotential.lambda_msbar_2loop(0.12)
ALPHA_JKT = lambda Q2: JKTPotential.alpha_2loop(Q2, LAM12, 5)       # JKT (14), alpha_s(mZ) = 0.12 (runs 7/8)
ALPHA_CT25 = lambda Q2: tf6.ct25_alphas(Q2)                          # CT25NNLO (clipped to 5 GeV .. 1e8 GeV)

SINGLET = {   # model -> potential (built on demand)
    "jkt":          lambda: Potential.jkt(0.12),
    "jkt_a2":       lambda: Potential.jkt(0.12, a2=True),
    "jkt_a2_k0.5":  lambda: Potential.jkt(0.12, a2=True, kappa=0.5),
    "jkt_a2_k2":    lambda: Potential.jkt(0.12, a2=True, kappa=2.0),
    "jkt_a2_sw2.5": lambda: Potential.jkt(0.12, a2=True, p_match=2.5),
    "jkt_a2_sw10":  lambda: Potential.jkt(0.12, a2=True, p_match=10.0),
    "frozen2.5_a2": lambda: Potential.frozen(ALPHA_JKT, 2.5, "singlet", a2=True),
    "frozen5_a2":   lambda: Potential.frozen(ALPHA_JKT, 5.0, "singlet", a2=True),
    "jktct25_a2":   lambda: Potential.jkt(alpha_fn=ALPHA_CT25, a2=True),
}
OCTET = {
    "coulomb_as25":     lambda: LogCoulomb.coulomb(float(tf6.ct25_alphas(tf6.OCTET_Q ** 2)), "octet"),
    "frozen25":         lambda: Potential.frozen(ALPHA_CT25, 25.0, "octet"),
    "frozen25_a2":      lambda: Potential.frozen(ALPHA_CT25, 25.0, "octet", a2=True),
    "frozen10_a2":      lambda: Potential.frozen(ALPHA_CT25, 10.0, "octet", a2=True),
    "frozen50_a2":      lambda: Potential.frozen(ALPHA_CT25, 50.0, "octet", a2=True),
    "frozen25_a2_k0.5": lambda: Potential.frozen(ALPHA_CT25, 25.0, "octet", a2=True, kappa=0.5),
    "frozen25_a2_k2":   lambda: Potential.frozen(ALPHA_CT25, 25.0, "octet", a2=True, kappa=2.0),
}
MODELS = {"singlet": SINGLET, "octet": OCTET}
STAGE4 = {("singlet", "jkt"), ("octet", "coulomb_as25")}             # these tables are stage 4's

# K' rows: label -> (singlet model, octet model, width, mu/m_t); the first group at every mass, the rest at MT_VAR
CENTRAL = "central: a2, octet frozen25"
ROWS_ALL = {
    "stage 5 (no a2, octet Coulomb(25))": ("jkt", "coulomb_as25", "LO", 1.0),
    "a2 in the singlet":                  ("jkt_a2", "coulomb_as25", "LO", 1.0),
    "+ octet frozen25 (one loop)":        ("jkt_a2", "frozen25", "LO", 1.0),
    CENTRAL:                              ("jkt_a2", "frozen25_a2", "LO", 1.0),
    "central, mu = m_t/2":                ("jkt_a2", "frozen25_a2", "LO", 0.5),
    "central, mu = 2 m_t":                ("jkt_a2", "frozen25_a2", "LO", 2.0),
}
ROWS_VAR = {
    "kappa = 1/2":                        ("jkt_a2_k0.5", "frozen25_a2_k0.5", "LO", 1.0),
    "kappa = 2":                          ("jkt_a2_k2", "frozen25_a2_k2", "LO", 1.0),
    "IR switch at 2.5 GeV":               ("jkt_a2_sw2.5", "frozen25_a2", "LO", 1.0),
    "IR switch at 10 GeV":                ("jkt_a2_sw10", "frozen25_a2", "LO", 1.0),
    "IR form: frozen below 2.5 GeV":      ("frozen2.5_a2", "frozen25_a2", "LO", 1.0),
    "IR form: frozen below 5 GeV":        ("frozen5_a2", "frozen25_a2", "LO", 1.0),
    "octet frozen below 10 GeV":          ("jkt_a2", "frozen10_a2", "LO", 1.0),
    "octet frozen below 50 GeV":          ("jkt_a2", "frozen50_a2", "LO", 1.0),
    "collaborator's potentials (JKT-CT25)": ("jktct25_a2", "frozen25_a2", "LO", 1.0),
    "  + NLO width in G (his set-up)":    ("jktct25_a2", "frozen25_a2", "NLO", 1.0),
}


def potential(colour, model):
    return MODELS[colour][model]()


def gamma_of(width, m):
    return S4.gamma_G(width, m)


def table_path(colour, m, model, width):
    if (colour, model) in STAGE4:
        return S4.table_path(colour, m, width)
    return os.path.join(TAB, f"{colour}_mt{m:.2f}_{model}" + ("" if width == "LO" else f"_{width}") + ".npy")


def jobs():
    """Every table not in stage 4: the central models at the five masses, the variations at MT_VAR."""

    out = []
    for m in S2_MT():
        rows = dict(ROWS_ALL, **(ROWS_VAR if m == MT_VAR else {}))
        need = sorted({(c, mod, w) for s, o, w, _ in rows.values() for c, mod in (("singlet", s), ("octet", o))})
        out += [(m, c, mod, w) for c, mod, w in need if (c, mod) not in STAGE4]
    return out


def S2_MT():
    return S4.S2.MT_SCAN


def table(m, colour, model, width):
    """|R|^2 on stage 4's grid (E -20..4 by 0.025, p 0..100 by 0.125), n = 120, as 4_width_kfactors.tables."""

    os.makedirs(TAB, exist_ok=True)
    path = table_path(colour, m, model, width)
    if os.path.exists(path):
        print(f"{os.path.basename(path)}: exists")
        return
    t0 = time.time()
    Eg, Pg = S4.E0 + S4.DE * np.arange(S4.NE), np.maximum(S4.P0 + S4.DP * np.arange(S4.NP), 1e-3)
    pot = potential(colour, model)
    s = LSSolver(pot, 0, S4.N_NODES, m, gamma_of(width, m))
    R2 = np.abs(s.table(Eg, Pg)) ** 2
    np.save(path + ".tmp.npy", R2)
    os.replace(path + ".tmp.npy", path)
    print(f"{os.path.basename(path)}: {pot.label}, shift {pot.shift:+.4f} GeV, Gamma {gamma_of(width, m)}, "
          f"{time.time() - t0:.0f} s", flush=True)


# ------------------------------------------------------------------ bound states (Gamma = 0)
def bound_states(pot, m, n_states=2, n=120, E_lo=-15.0):
    """Poles of the zero-width S-wave Green's function below threshold: zeros of det M(E) of JKT (21) on a scan
    (M real for E < shift at Gamma = 0), refined by Brent; residues |psi_n(0)|^2 by the contour (Hydrogen.residue).
    Returns [(E_n, |psi_n(0)|^2)] (E_n includes the energy shift: E = W - 2 m_t)."""

    s = LSSolver(pot, 0, n, m, 0.0)

    def M(E):
        g = s.G0(E, s.q)
        Wg = s.W * g[None, :]
        return (np.diag(1 - s.script_A(E) + Wg.sum(1)) - Wg).real

    def f(E):
        sign, la = np.linalg.slogdet(M(E))
        return sign * np.exp((la - f.ref) / len(s.q))

    E_hi = pot.shift - 0.02
    f.ref = np.linalg.slogdet(M(E_lo))[1]
    Es = np.linspace(E_lo, E_hi, 600)
    v = np.array([f(E) for E in Es])
    roots = [brentq(f, Es[i], Es[i + 1], xtol=1e-9) for i in range(len(Es) - 1) if v[i] * v[i + 1] < 0]
    out = []
    for i, E in enumerate(roots[:n_states]):       # contour radius: a quarter of the distance to the nearest pole
        gap = min([abs(E - x) for j, x in enumerate(roots) if j != i] + [abs(E_hi - E)])
        out.append((E, Hydrogen.residue(s, E, 0.25 * gap)[0].real))
    return out


def checks():
    os.makedirs(OUT, exist_ok=True)
    lines = []
    log = lambda s="": (print(s, flush=True), lines.append(s))
    m = MT_VAR

    log("(a) [BKS]: at fixed coupling, switching a2 on changes |psi_n(0)|^2 by 3 a2 x^2 + O(x^3), x = alpha/4pi;")
    log(f"    3 a2 = {3 * A2['singlet']:.2f}. Fit of |psi_n(0)|^2[a2]/|psi_n(0)|^2 - 1 = c2 x^2 + c3 x^3 + c4 x^4 (solver residues)")
    alphas = (0.04, 0.08, 0.1287)
    for nlev in (1, 2):
        X, Y = [], []
        for a in alphas:
            x = a / (4 * np.pi)
            res = []
            for with_a2 in (False, True):
                a_eff = a * (1 + A1 * x + (A2["singlet"] * x * x if with_a2 else 0.0))
                g, En = Hydrogen.levels(a_eff, m)
                st = bound_states(LogCoulomb.coulomb(a_eff), m, nlev, n=96, E_lo=1.3 * En(1))
                res.append(st[nlev - 1][1])
                if not with_a2:
                    exact = g ** 3 / (np.pi * nlev ** 3)
                    log(f"    alpha {a:<6g} n = {nlev}: E_n {st[nlev - 1][0]:.6f} (exact {En(nlev):.6f}), "
                        f"|psi(0)|^2 {res[0]:.6e} (exact {exact:.6e}, rel {res[0] / exact - 1:+.1e})")
            X.append(x)
            Y.append(res[1] / res[0] - 1)
        X, Y = np.array(X), np.array(Y)
        c = np.linalg.solve(np.column_stack([X ** 2, X ** 3, X ** 4]), Y)
        log(f"  n = {nlev}: c2 = {c[0]:.2f} (3 a2 = {3 * A2['singlet']:.2f}, {c[0] / (3 * A2['singlet']) - 1:+.2%}), "
            f"c3 = {c[1]:.0f}, c4 = {c[2]:.0f}")

    log("\n(b) the potentials: relative change V/V_ref - 1 at q [GeV]")
    q = np.array([1.0, 2.5, 5.0, 10.0, 30.0, 100.0, 300.0])
    pots = {k: SINGLET[k]() for k in ("jkt", "jkt_a2", "jkt_a2_k0.5", "jkt_a2_k2", "jkt_a2_sw2.5", "jkt_a2_sw10",
                                      "frozen2.5_a2", "frozen5_a2", "jktct25_a2")}
    pots8 = {k: OCTET[k]() for k in OCTET}
    log("    q:                         " + "".join(f"{x:>9g}" for x in q))
    row = lambda lab, V, V0: log(f"    {lab:28s}" + "".join(f"{x:+9.4f}" for x in V.V(q * q) / V0.V(q * q) - 1))
    row("singlet a2 (JKT)", pots["jkt_a2"], pots["jkt"])
    row("singlet a2 (JKT-CT25)", pots["jktct25_a2"], Potential.jkt(alpha_fn=ALPHA_CT25))
    for k in ("jkt_a2_k0.5", "jkt_a2_k2", "jkt_a2_sw2.5", "jkt_a2_sw10", "frozen2.5_a2", "frozen5_a2", "jktct25_a2"):
        row(f"singlet {k} vs jkt_a2", pots[k], pots["jkt_a2"])
    row("octet a2 (frozen25)", pots8["frozen25_a2"], pots8["frozen25"])
    for k in ("coulomb_as25", "frozen25", "frozen10_a2", "frozen50_a2", "frozen25_a2_k0.5", "frozen25_a2_k2"):
        row(f"octet {k} vs frozen25_a2", pots8[k], pots8["frozen25_a2"])
    log("    (JKT and JKT-CT25 below p_match are the Richardson form (15): there a2 and kappa act through the continuity")
    log("     constant only; the shift (20) is not in V(q))")

    log(f"\n(c) bound states of the singlet models, m_t = {m:g}, Gamma = 0 (E = W - 2 m_t, shift included)")
    bs = {}
    for k, pot in pots.items():
        st = bound_states(pot, m, 2)
        (E1, r1), (E2, r2) = st[0], st[1] if len(st) > 1 else (np.nan, np.nan)
        bs[k] = (E1, r1)
        log(f"    {k:14s} shift {pot.shift:+8.4f}  E_1 {E1:+8.4f}  |psi_1(0)|^2 {r1:9.2f} GeV^3   E_2 {E2:+8.4f}  "
            f"|psi_2(0)|^2 {r2:8.2f}")
    ref = bs["jkt_a2"]
    log(f"    differences to jkt_a2 (E_1 = {ref[0]:+.4f}, |psi_1(0)|^2 = {ref[1]:.2f}):")
    for k, (E1, r1) in bs.items():
        if k == "jkt_a2":
            continue
        log(f"    {k:14s} dE_1 {E1 - ref[0]:+.4f} GeV   d|psi_1(0)|^2/|psi_1(0)|^2 {r1 / ref[1] - 1:+.2%}")
    open(os.path.join(OUT, "checks.txt"), "w").write("\n".join(lines) + "\n")


# ------------------------------------------------------------------ K'
def kfactors(run):
    out = os.path.join(OUT, run)
    os.makedirs(out, exist_ok=True)
    lines = []
    log = lambda s="": (print(s, flush=True), lines.append(s))
    t0 = time.time()
    R = S4.load_run(run, log)
    ev, C, m = R["ev"], R["C"], R["m"]
    rows = dict(ROWS_ALL, **(ROWS_VAR if m == MT_VAR else {}))
    r2c, Tc = {}, {}

    def r2(colour, model, width):
        if (colour, model, width) not in r2c:
            tab = np.load(table_path(colour, m, model, width))
            r2c[(colour, model, width)] = {ch: S4.interp(tab, g["E"], g["ps"]) for ch, g in ev.items()}
        return r2c[(colour, model, width)]

    def T12(colour, xf, width, ch):
        key = (colour, xf, width)
        if key not in Tc:
            Tc[key] = np.load(S5.t_path(colour, m, "baseline", xf, width))
        g, tab = ev[ch], Tc[key]
        return sum(np.where(g["E"] >= S4.E0, S5._interp0(tab[k], g["E"], g["ps"]), 0.0) for k in (0, 1))

    def factor(ch, s_model, o_model, width, xf):
        g = ev[ch]
        sub8 = r2("octet", o_model, width)[ch] - 1 - T12("octet", xf, width, ch)
        if ch == "qq":
            return sub8 * g["rw"]
        sub1 = r2("singlet", s_model, width)[ch] - 1 - T12("singlet", xf, width, ch)
        return (g["f1"] * sub1 + (1 - g["f1"]) * sub8) * g["rw"]

    factors = {lab: ({ch: (factor(ch, *spec), g["w"]) for ch, g in ev.items()}, C["w"]) for lab, spec in rows.items()}

    # non-Coulomb estimate on top of the central: delta(E) f1 (|R1|^2 - 1), g g only
    E1 = bound_states(potential("singlet", "jkt_a2"), m, 1)[0][0]
    G = Widths.lo_scaled(m)
    lnb = lambda E: 0.5 * np.log(np.abs(E + 1j * G) / m)
    log(f"non-Coulomb log model: E_1 = {E1:+.4f} GeV (jkt_a2, Gamma = 0), ln beta(E_1) = {lnb(E1):.4f}")
    F0 = factors[CENTRAL][0]
    for sc, sh in SHARES.items():
        for form in ("constant", "log"):
            F = dict(F0)
            g = ev["gg"]
            d = sh if form == "constant" else sh * lnb(g["E"]) / lnb(E1)
            F["gg"] = (F0["gg"][0] + d * g["f1"] * (r2("singlet", "jkt_a2", "LO")["gg"] - 1) * g["rw"], g["w"])
            factors[f"non-Coulomb {form}, s({sc}) = {sh:.1%}"] = (F, C["w"])

    head = (f"# extended stage 6, {run}: K' = 1 + Delta_NNLO-matched/C per potential model (stage 5 baseline "
            f"subtraction at mu = m_t unless stated), m_t = {m:g}, Gamma_LO = {G}, p* < PCUT\n")
    res = S4.K_tables(R, factors, CENTRAL, out, f"kprime_{tf6.ENERGY}TeV", head, log)
    for dname, k in S4.KEY_BINS["8TeV" if run.endswith("8TeV") else "13TeV"]:
        K, Ke, dK = res[(100.0, dname)]
        e = tf6.ALL_DISTRIBUTIONS[dname][0][1]
        Kc = K[CENTRAL][k]
        log(f"  {dname} bin {e[k]:g}-{e[k + 1]:g} (p* < 100): K'(central) = {Kc:.5f} +- {Ke[CENTRAL][k]:.5f}")
        s5, a1, o1 = K["stage 5 (no a2, octet Coulomb(25))"][k], K["a2 in the singlet"][k], K["+ octet frozen25 (one loop)"][k]
        log(f"    a2 effects: singlet (a2 in the singlet vs stage 5) {(a1 - s5) / (s5 - 1):+.2%};  octet (central vs "
            f"+ octet frozen25) {(Kc - o1) / (o1 - 1):+.2%};  octet model Coulomb(25) -> frozen25 {(o1 - a1) / (a1 - 1):+.2%}")
        for s in factors:
            if s == CENTRAL:
                continue
            rel = (K[s][k] - Kc) / (Kc - 1) if Kc != 1 else np.nan
            log(f"    {s:42s} K' = {K[s][k]:.5f}  dK' {K[s][k] - Kc:+.5f} +- {dK[s][k]:.5f}  dDelta/Delta {rel:+7.2%}")
    log(f"({time.time() - t0:.0f} s)")
    open(os.path.join(OUT, run, "summary.txt"), "w").write("\n".join(lines) + "\n")


def summary(scan):
    runs = S4.S2.names(scan)
    out = []
    data = {}
    for run in runs:
        path = os.path.join(OUT, run, f"kprime_{scan[:-3]}TeV_pstar100.csv")
        if not os.path.exists(path):
            out.append(f"{run}: no K' file yet")
            continue
        L = [l for l in open(path) if not l.startswith("#")]
        head = L[0].strip().split(",")
        for l in L[1:]:
            c = l.strip().split(",")
            data[(run, c[0], int(c[1]))] = {h: c[i] for i, h in enumerate(head)}
    mts = [float(tf6.RUNS[r]["mt"]) for r in runs]
    for dname, k in S4.KEY_BINS[scan]:
        e = tf6.ALL_DISTRIBUTIONS[dname][0][1]
        out.append(f"{dname} bin {e[k]:g}-{e[k + 1]:g}, p* < 100: K' per m_t = {', '.join(f'{x:g}' for x in mts)}")
        for s in ROWS_ALL:
            v = [float(data[(r, dname, k)][f"K[{S4.col(s)}]"]) if (r, dname, k) in data else np.nan for r in runs]
            out.append(f"  {s:36s} " + "  ".join(f"{x:.5f}" for x in v) + f"   slope 170->175 {v[-1] - v[0]:+.5f}")
    open(os.path.join(OUT, f"summary_{scan}.txt"), "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "checks":
        checks()
    elif cmd == "jobs":
        print("\n".join(f"{m:.2f} {c} {mod} {w}" for m, c, mod, w in jobs()))
    elif cmd == "table":
        table(float(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5])
    elif cmd == "tables":
        for m, c, mod, w in jobs():
            if m == float(sys.argv[2]):
                table(m, c, mod, w)
    elif cmd == "kfactors":
        kfactors(sys.argv[2])
    elif cmd == "summary":
        summary(sys.argv[2] if len(sys.argv) > 2 else "13TeV")
    else:
        sys.exit(__doc__)
