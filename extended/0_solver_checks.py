#!/usr/bin/env python3
"""STAGE 0 (extended) -- checks of the new solver (topo_ext.LSSolver, l = 0, 1, any width) before it is used.

  (a) l = 0, constant width: identical to the study's solver toponium.LSSolver (full JKT potential, run 7 set-up)
  (b) octet Coulomb against the exact solution toponium.CoulombExact (run 7's octet: alpha = CT25(25 GeV))
  (c) free spectral density, [NPRR] A.23:  -Im G0(0;E) = -(m/4pi) Im sqrt(-m(E + i Gamma))
  (d) width identity, [NPRR] A.22:  -Im G(0;E) = Int d^3p/(2pi)^3 Gamma(E,p) |G~(E,p)|^2
      (Coulomb singlet and octet, full JKT; constant and running width)
  (e) spectral density with the width, [NPRR] A.32: Coulomb G(0;E) in closed form (CoulombAnalytic)
  (f) Born series: Int d^3p/(2pi)^3 G0 r_k against the order-alpha^k terms of the closed form, k = 1, 2
      (the finite-width terms are the zero-width ones smeared by a Lorentzian: both sides analytic in E + i Gamma)
  (g) hydrogen: residues of G_l(0;E) at the Bohr levels, S (n = 1..3) and P (n = 2, 3), Podolsky-Pauling shapes and
      the norm of the residue

  uv run python 0_solver_checks.py         -> results/0_solver_checks/summary.txt
"""

import os
import time

import numpy as np

from topo_ext import (HERE, BornSeries, CoulombAnalytic, CoulombExact, Constants, Hydrogen, LSSolver, LogCoulomb,
                      Potential, TWO_PI2, Widths)
from toponium import JKTPotential, LSSolver as LSSolverRef

OUT = os.path.join(HERE, "results", "0_solver_checks")
lines = []


def log(s=""):
    print(s, flush=True)
    lines.append(s)


def check(name, dev, target):
    log(f"  {name:62s} {dev:9.2e}  (target {target:.0e}) {'ok' if dev <= target else '** FAIL **'}")
    return dev <= target


def main():
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    ok = []
    m, G = 172.5, Widths.lo_scaled(172.5)
    p = np.array([0.3, 2.0, 5.0, 12.0, 30.0, 50.0, 80.0, 100.0])
    Es = (-20.0, -8.0, -2.0, 0.0, 2.0, 4.0)

    log("(a) l = 0 against toponium.LSSolver: full JKT (alpha_s(mZ) = 0.12), m_t = 172.5, Gamma_t = 1.475, n = 48")
    ref = LSSolverRef(JKTPotential(), n=48, m_t=m, Gamma_t=G)
    new = LSSolver(Potential.jkt(), 0, 48, m, G)
    dev = max(np.max(np.abs(new.R(E, p) / (ref.G(E, p) / Constants.G0(E, p, m, G)) - 1)) for E in Es)
    ok.append(check("max |R_new / (G/G0)_toponium - 1|", dev, 1e-12))
    log(f"  energy shift {new.pot.shift:.6f} GeV (toponium: {ref.pot.shift:.6f})")

    log("(b) octet Coulomb against the exact solution, alpha = 0.14688, n = 48 and 96")
    a8 = 0.146880
    ex = {E: np.array([CoulombExact.G(E, x, -a8 / 8, m, G) for x in p]) / Constants.G0(E, p, m, G) for E in Es}
    for n in (48, 96):
        s8 = LSSolver(LogCoulomb.coulomb(a8, "octet"), 0, n, m, G)
        ok.append(check(f"n = {n}: max |R / R_exact - 1|", max(np.max(np.abs(s8.R(E, p) / ex[E] - 1)) for E in Es),
                        1e-5 if n == 48 else 1e-6))

    log("(c) free spectral density [NPRR A.23], m_t = 173, Gamma = 1.49")
    s0 = LSSolver(LogCoulomb(0.0), 0, 48, 173.0, 1.49)
    dev = max(abs(s0.at_origin(E)[0].imag / CoulombAnalytic.G_free(E, 173.0, 1.49).imag - 1) for E in (-30, -5, 0, 5))
    ok.append(check("max |Im G0(0)_nodes / closed form - 1|", dev, 1e-9))

    log("(d) width identity [NPRR A.22] and (e) closed form [NPRR A.32], E in [-30, +5] GeV, n = 96")
    log("    A.22 compares the direct Int Im G~ (UV tail ~ ln p/p^2: a systematic ~2.6e-5 that does not fall with n,")
    log("    n = 96 and 192 alike) with Gamma Int |G~|^2 (UV ~ 1/p^4); A.32 compares the latter with the closed form")
    a, m0, G0 = 0.15, 173.0, 1.49
    E_grid = np.array([-30, -10, -5, -3, -1.7, -1, -0.5, 0, 0.5, 1, 2, 3, 5.0])
    for colour in ("singlet", "octet"):
        s = LSSolver(LogCoulomb.coulomb(a, colour), 0, 96, m0, G0)
        d22, d32 = [], []
        for E in E_grid:
            g, ws = s.at_origin(E)
            an = CoulombAnalytic.G(E, a, m0, G0, colour)
            d22.append(abs(-g.imag / ws - 1))
            d32.append(abs(-ws / an.imag - 1))
        ok.append(check(f"Coulomb {colour}, alpha = 0.15: A.22  max |-Im G(0) / Gamma Int|G~|^2 - 1|", max(d22), 5e-5))
        ok.append(check(f"Coulomb {colour}, alpha = 0.15: A.32  max |Gamma Int|G~|^2 / closed form - 1|", max(d32), 1e-5))
    sj = LSSolver(Potential.jkt(), 0, 96, m, G)
    d = max(abs(-g.imag / ws - 1) for g, ws in (sj.at_origin(E) for E in E_grid))
    ok.append(check("full JKT singlet: A.22", d, 5e-5))
    sr = LSSolver(Potential.jkt(), 0, 96, m, Widths.running(m, G))
    d = max(abs(-g.imag / ws - 1) for g, ws in (sr.at_origin(E) for E in E_grid))
    ok.append(check("full JKT singlet, running width Gamma(E,p): A.22 with Int Gamma(E,p)|G~|^2", d, 5e-5))

    log("(f) Born series against the expansion of the closed form (tree Coulomb, alpha = 0.15, Gamma = 1.49, n = 96)")
    b = BornSeries(a, 1.0, "singlet", 0, 96, m0, G0, one_loop=False)
    for k in (1, 2):
        dev = 0.0
        for E in E_grid:
            r = b.r(E)[k - 1]
            num = np.sum(b.s1.w * b.s1.q ** 2 * b.s1.G0(E, b.s1.q) * r) / TWO_PI2
            dev = max(dev, abs(num.imag / CoulombAnalytic.G_order(k, E, a, m0, G0).imag - 1))
        ok.append(check(f"order alpha^{k}: max |Im Int G0 r_{k} / Im G^({k}) - 1|", dev, 1e-4 if k == 1 else 1e-6))

    log("(g) hydrogen (Coulomb singlet, alpha = 0.15, width 0): residues at E_n, contour of radius 0.3 (E_n - E_n+1)")
    gam, En = Hydrogen.levels(a, m0)
    log(f"  gamma = C_F alpha m/2 = {gam:.4f} GeV, E_1 = {En(1):.5f} GeV")
    for l, ns in ((0, (1, 2, 3)), (1, (2, 3))):
        s = LSSolver(LogCoulomb.coulomb(a), l, 48, m0, 0.0)
        for n in ns:
            rG, rF = Hydrogen.residue(s, En(n), 0.3 * abs(En(n) - En(n + 1)))
            exact = gam ** 3 / (np.pi * n ** 3) if l == 0 else gam ** 5 * (n * n - 1) / (np.pi * n ** 5)
            sh = Hydrogen.pp_shape(n, l, s.q, gam)
            c = np.sum(rF.real * sh * s.w * s.q ** 2) / np.sum(sh * sh * s.w * s.q ** 2)
            norm = np.sum(s.w * s.q ** 2 * np.abs(rF) ** 2) / TWO_PI2
            wave = "S" if l == 0 else "P"
            ok.append(check(f"{n}{wave}: residue of G_l(0;E) / exact - 1", abs(rG.real / exact - 1), 5e-4))
            ok.append(check(f"{n}{wave}: residue shape against Podolsky-Pauling (max dev / max)",
                            np.max(np.abs(rF - c * sh)) / np.max(np.abs(c * sh)), 1e-4))
            ok.append(check(f"{n}{wave}: norm Int|Res F|^2 / Res G(0) - 1", abs(norm / exact - 1), 5e-4))

    log("")
    log(f"{sum(ok)}/{len(ok)} checks passed ({time.time() - t0:.0f} s)")
    open(os.path.join(OUT, "summary.txt"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
