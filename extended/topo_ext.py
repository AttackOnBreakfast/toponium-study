"""The extended toponium solver: everything the stages in extended/ compute, in one file.

Local work on the branch `extended` (never pushed). The study's own library, ../toponium.py, is imported and
never modified: its JKT potential pieces are reused, and its LSSolver is the reference the new solver is checked
against (0_solver_checks.py).

  [JKT]    M. Jezabek, J.H. Kuhn, T. Teubner, Z. Phys. C 56 (1992) 653
  [Fuks]   B. Fuks, K. Hagiwara, K. Ma, Y.-J. Zheng, arXiv:2411.18962
  [NPRR]   P. Nason, G. Pelliccioli, E. Re, L. Rottoli, arXiv:2607.09539, App. A
  [Chen]   L.-B. Chen, H.T. Li, J. Wang, Y. Wang, arXiv:2212.06341 (NLO top width; the classic NLO QCD result)
  [BCFMS]  M. Beneke, M. Czakon, P. Falgari, A. Mitov, C. Schwinn, arXiv:0911.5166 (threshold expansion, App. A)
  [BCY]    Bai, Chen, Yang, arXiv:2506.14552 Eq. 2.4 (two-loop singlet constant a2); [KPSSS] Kniehl et al. (octet a2)
  [PP]     Podolsky-Pauling momentum-space hydrogen functions, as in Kirchbach-Vallejo arXiv:2208.13989 Eq. 14

=====================================================================================
CONTENTS
=====================================================================================
  Widths          Gamma_t models: LO scaled (runs 7-8), fixed, NLO [Chen], running Gamma(E, p)
  Potential       V(k^2) with the integrals the kernel needs, for any partial wave:
                    LogCoulomb   V = -(B0 + B1 ln k^2)/k^2 in closed form (Coulomb; fixed-order pieces V1, V2)
                    Potential.jkt(...)           JKT (13)-(15), (19)-(20), optional two-loop constant a2
                    Potential.frozen(...)        either colour, alpha frozen below Q0 (octet model; singlet IR)
  LSSolver        JKT (16)-(18), (21)-(23) for partial wave l = 0, 1, any width model; the operator of (21)
                  is exposed, so the Born series uses the same matrices
  BornSeries      R = 1 + r1 + r2 + ..., |R|^2 = 1 + T1 + T2 + ...      (fixed-order content of the factor)
  CoulombAnalytic G_C(0; E) in closed form (digamma) and its expansion in alpha  [NPRR A.32, BCFMS]
  Hydrogen        bound-state residues by contour integration; Podolsky-Pauling shapes  [PP]

SIGN CONVENTION (as toponium.py): G -> G0 = 1/(E + i Gamma - p^2/m_t) at zero coupling, so
    G(0; E) = sum_n |psi_n(0)|^2 / (E - E_n + i Gamma) + continuum,   -Im G(0; E) >= 0.

PARTIAL WAVES. The LS equation in momentum space, projected on partial wave l (source p^l):
    F_l(p) = G0(p) [ p^l + Int_0^inf dq Vhat_l(p,q) F_l(q) ],
    Vhat_l(p,q) = (q^2/4pi^2) Int_{-1}^{1} dx P_l(x) V(p^2 + q^2 - 2pqx) = (q/(8 pi^2 p)) Int_lo^hi dk^2 P_l(x(k^2)) V(k^2),
    lo, hi = (p -+ q)^2,  x = (p^2 + q^2 - k^2)/(2pq).
l = 0 is JKT (17)-(18). Writing F_l = p^l G0 K_l:
    K_l(p) = 1 + Int dq Vhat_l(p,q) (q/p)^l G0(q) K_l(q),
which has the form of JKT (17) with the kernel Vhat_l (q/p)^l, and is solved with JKT's subtraction (21)-(22).
For l = 1 the kernel has the same logarithmic singularity at q = p (Coulomb: Q_1(z) = z Q_0(z) - 1).
R_l = K_l = G~_l/(p^l G0) is the factor that multiplies the free amplitude (S wave: G/G0 of Fuks (16)).
"""

import importlib.util
import os
import sys

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import psi as digamma

HERE = os.path.dirname(os.path.abspath(__file__))
STUDY = os.path.dirname(HERE)                      # the worktree's toponium_study (branch extended)
sys.path.insert(0, STUDY)
from toponium import Constants, JKTPotential, LSSolver as LSSolverRef, CoulombExact   # noqa: E402

C_F, C_A, T_F, N_F = 4.0 / 3.0, 3.0, 0.5, 5
EIGHT_PI2 = 8.0 * np.pi ** 2
TWO_PI2 = 2.0 * np.pi ** 2
COLOUR = {"singlet": C_F, "octet": C_F - C_A / 2}  # -D_R of [BCFMS] Eq. 2: +4/3 attractive, -1/6 repulsive
A1 = 31.0 / 9.0 * C_A - 20.0 / 9.0 * T_F * N_F    # one-loop constant, JKT (13) = 31/3 - 10 nF/9
A2 = {"singlet": 155.84, "octet": 155.84 + (np.pi ** 4 - 12 * np.pi ** 2) * C_A ** 2}   # [BCY] 2.4; [KPSSS]
BETA0 = 11.0 - 2.0 * N_F / 3.0
BETA1 = 102.0 - 38.0 * N_F / 3.0


def study_file(*rel):
    """A file of the study's results, from this worktree or, on the cluster (where only the code was copied to
    toponium_study_ext), from the sibling checkout ../toponium_study. None if neither has it."""

    for base in (STUDY, os.path.join(os.path.dirname(STUDY), "toponium_study")):
        path = os.path.join(base, *rel)
        if os.path.exists(path):
            return path
    return None


def load_stage(name):
    """Import a stage script of the study (e.g. '6_tfactors') as a module, read only."""

    spec = importlib.util.spec_from_file_location(name.replace("-", "_"), os.path.join(STUDY, f"{name}.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    if hasattr(mod, "ALPHAS_FILE") and not os.path.exists(mod.ALPHAS_FILE):     # cluster copy without results/
        mod.ALPHAS_FILE = study_file("results", "6_tfactors", "alphas_ct25nnlo.dat") or mod.ALPHAS_FILE
    return mod


# =====================================================================================
class Widths:
    """Top-width models for the Green's function (and, for 'everywhere', the Breit-Wigner of the events).

    EQUATION MAP
      runs 7-8   Gamma(m) = 1.49 GeV g(m)/g(173), g = m^3 (1-w)^2 (1+2w), w = mW^2/m^2, mW = 80.4   lo_scaled
      [Chen] 3-4 Gamma = G_F m^3/(8 sqrt2 pi) [X0 + (alpha_s/pi) X1]  (= JKT (8)-(9) form)             nlo
      running    Gamma(E, p) = Gamma(m_t) [g(m*)/g(m_t)] m*/E_t,  E_t = m_t + E/2,  m*^2 = E_t^2 - p^2      running
    """

    @staticmethod
    def g(m, mW=80.4):
        w = mW ** 2 / np.asarray(m, dtype=float) ** 2
        return np.asarray(m, dtype=float) ** 3 * (1 - w) ** 2 * (1 + 2 * w)

    @staticmethod
    def lo_scaled(m):
        """6_tfactors.top_width: the LO width scaled to 1.49 GeV at 173 GeV, rounded to 0.1 MeV as in runs 7-8."""

        return round(1.49 * float(Widths.g(m) / Widths.g(173.0)), 4)

    @staticmethod
    def nlo(m, alpha_s_mt, mW=80.377, GF=1.16638e-5):
        """[Chen] Eqs. 3-4 / JKT (8)-(9) (Jezabek-Kuhn 1989): massless b, on-shell W, |V_tb| = 1,
            Gamma = G_F m^3/(8 sqrt2 pi) (1-y)^2 (1+2y) [1 - (2 alpha_s/(3 pi)) f(y)],  y = mW^2/m^2,
            f(y) = pi^2 + 2 Li2(y) - 2 Li2(1-y) + [4y(1-y-2y^2) ln y + 2(1-y)^2(5+4y) ln(1-y)
                   - (1-y)(5+9y-6y^2)] / [2(1-y)^2(1+2y)].
        Inputs of [Chen] Eq. 7 (mW = 80.377, G_F = 1.16638e-5); alpha_s(m_t) supplied by the caller."""

        from scipy.special import spence
        Li2 = lambda z: spence(1 - z)
        y = mW ** 2 / m ** 2
        f = (np.pi ** 2 + 2 * Li2(y) - 2 * Li2(1 - y)
             + (4 * y * (1 - y - 2 * y ** 2) * np.log(y) + 2 * (1 - y) ** 2 * (5 + 4 * y) * np.log(1 - y)
                - (1 - y) * (5 + 9 * y - 6 * y ** 2)) / (2 * (1 - y) ** 2 * (1 + 2 * y)))
        lo = GF * m ** 3 / (8 * np.sqrt(2) * np.pi) * (1 - y) ** 2 * (1 + 2 * y)
        return lo * (1 - 2 * alpha_s_mt / (3 * np.pi) * f), lo

    @staticmethod
    def running(m_t, Gamma_ref):
        """Gamma(E, p) of a top in the pair rest frame: energy E_t = m_t + E/2, momentum p, virtuality
        m*^2 = E_t^2 - p^2. The LO width at mass m* (phase space and m^3), slowed by the Lorentz factor m*/E_t,
        normalised to Gamma_ref on shell at rest (E = 0, p = 0). The Green's-function analogue of the
        energy-dependent Breit-Wigner width (ResBos2/CDF, arXiv:2205.02788); a model, constant width elsewhere."""

        g0 = float(Widths.g(m_t))

        def Gam(E, p):
            Et = m_t + 0.5 * np.asarray(E, dtype=float)
            ms = np.sqrt(np.maximum(Et ** 2 - np.asarray(p, dtype=float) ** 2, 81.0 ** 2))
            return Gamma_ref * Widths.g(ms) / g0 * ms / Et

        return Gam


# =====================================================================================
class Potential:
    """V(k^2) and the k^2-integrals of the partial-wave kernel:
        dF(lo, hi) = Int_lo^hi dk^2 V(k^2),   dH(lo, hi) = Int_lo^hi dk^2 k^2 V(k^2)
    (l = 0 needs dF; l = 1 needs (p^2+q^2) dF - dH). Generic potentials tabulate the cumulative integrals
    F(s), H(s) once (10-point Gauss-Legendre per cell, 6000 cells in ln s, kinks as cell edges) and spline them
    in ln s, as toponium.LSSolver._build_F; below s_lo, F continues as c ln s if k^2 V -> c (Coulomb-like at
    small k: the octet) and linearly otherwise (JKT after its cut (19)).

    Attributes: V(k2), shift (energy shift of JKT (19)-(20), GeV), kinks, label."""

    closed = False

    def __init__(self, V, shift=0.0, kinks=(), label="", ir_coulomb=False, s_lo=1e-8, s_hi=1e16, n_cells=6000):
        self.V, self.shift, self.kinks, self.label, self.ir_coulomb = V, shift, tuple(kinks), label, ir_coulomb
        s = np.unique(np.concatenate([np.geomspace(s_lo, s_hi, n_cells), np.square(self.kinks)]))
        a, b = s[:-1], s[1:]
        x, w = np.polynomial.legendre.leggauss(10)
        nodes = 0.5 * (b - a)[:, None] * (x + 1) + a[:, None]
        Vn = V(nodes)
        cF = (Vn * w).sum(1) * 0.5 * (b - a)
        cH = (nodes * Vn * w).sum(1) * 0.5 * (b - a)
        self._s = s
        self._c = s_lo * V(np.array([s_lo]))[0]          # k^2 V at s_lo
        F0 = 0.0 if ir_coulomb else V(np.array([0.5 * s_lo]))[0] * s_lo
        self._F = CubicSpline(np.log(s), np.concatenate([[F0], F0 + np.cumsum(cF)]))
        self._H = CubicSpline(np.log(s), np.concatenate([[0.0], np.cumsum(cH)]))

    def Fcum(self, s):
        s = np.asarray(s, dtype=float)
        s0 = self._s[0]
        F0 = float(self._F(np.log(s0)))
        with np.errstate(divide="ignore"):
            below = F0 + self._c * np.log(np.maximum(s, 1e-300) / s0) if self.ir_coulomb else F0 * s / s0
        return np.where(s < s0, below, self._F(np.log(np.maximum(s, s0))))

    def Hcum(self, s):
        s = np.asarray(s, dtype=float)
        s0 = self._s[0]
        return np.where(s < s0, self._c * s, self._H(np.log(np.maximum(s, s0))))

    def dF(self, lo, hi):
        return self.Fcum(hi) - self.Fcum(lo)

    def dH(self, lo, hi):
        return self.Hcum(hi) - self.Hcum(lo)

    # ------------------------------------------------------------------ the potentials used
    @staticmethod
    def V_pert(Q2, alpha, colour="singlet", a2=False, nF=N_F, kappa=1.0, Q2_alpha=None):
        """JKT (13) with the two-loop constant optional, x = alpha(Q^2)/4pi:
            V(Q^2) = -4 pi C alpha/Q^2 [1 + a1 x + a2 x^2],  a1 = 31/3 - 10 nF/9,  a2 = 155.84 (singlet [BCY]),
            a2^8 = a2 + (pi^4 - 12 pi^2) C_A^2 = -33.39 (octet [KPSSS]);  C = 4/3 (singlet), -1/6 (octet).
        Scale kappa [BKS hep-ph/0501289 Eq. 4]: x = alpha(kappa^2 Q_a^2)/4pi, L = ln kappa^2, bracket
            1 + (a1 + b0 L) x + [a2 + (2 a1 b0 + b1) L + b0^2 L^2] x^2      (the x^2 terms only with a2),
        which leaves V unchanged through the order kept. Q2_alpha: the scale of the coupling at kappa = 1 if it is not
        Q^2 (frozen coupling: max(Q^2, Q0^2)). alpha: a function of Q^2 or a number (then kappa must be 1)."""

        Qa = Q2 if Q2_alpha is None else Q2_alpha
        if callable(alpha):
            a = alpha(kappa * kappa * Qa)
        else:
            assert kappa == 1.0, "a fixed coupling has no scale"
            a = alpha
        x = a / (4 * np.pi)
        L = np.log(kappa * kappa)
        br = 1 + (A1 + BETA0 * L) * x
        if a2:
            br = br + (A2[colour] + (2 * A1 * BETA0 + BETA1) * L + BETA0 ** 2 * L * L) * x * x
        return -4 * np.pi * COLOUR[colour] * a / Q2 * br

    @classmethod
    def jkt(cls, alpha_mz=0.12, alpha_fn=None, a2=False, q_cut=0.05, Lambda_R=0.4, p_match=5.0, nF=N_F, kappa=1.0):
        """The JKT singlet potential (13)-(15), cut at q_cut (19), d3 term as energy shift (20), as
        toponium.JKTPotential; a2=True adds the two-loop constant inside the bracket of (13), which also moves the
        continuity constant C of (15) and the shift of (20). alpha(Q^2): JKT (14) at alpha_mz, or alpha_fn.
        p_match: where (13) gives way to the Richardson form (15) (JKT: 5 GeV); kappa: scale of the coupling in (13)
        (V_pert)."""

        Lam = JKTPotential.lambda_msbar_2loop(alpha_mz, nF=nF)
        alpha = alpha_fn or (lambda Q2: JKTPotential.alpha_2loop(Q2, Lam, nF))
        Vp = lambda Q2: cls.V_pert(Q2, alpha, "singlet", a2, kappa=kappa)
        Q2m = p_match ** 2
        C = Vp(np.array(Q2m)) * Q2m / (-JKTPotential.KAPPA) - 1 / np.log1p(Q2m / Lambda_R ** 2)
        Vj = lambda p2: np.where(np.asarray(p2) >= Q2m, Vp(np.maximum(p2, Q2m)),
                                 JKTPotential.V_ir(np.minimum(p2, Q2m), Lambda_R, C))
        Vc = lambda p2: JKTPotential.V_cut(Vj, p2, q_cut)
        shift = JKTPotential.energy_shift(Vc, q_cut, (q_cut, p_match))
        pot = cls(Vc, shift, (q_cut, p_match), f"JKT alpha_mZ={alpha_mz}" + (" +a2" if a2 else "")
                  + (f" p_match={p_match:g}" if p_match != 5.0 else "") + (f" kappa={kappa:g}" if kappa != 1.0 else ""))
        pot.C, pot.Lam = C, Lam
        return pot

    @classmethod
    def frozen(cls, alpha_fn, Q0, colour="octet", a2=False, kappa=1.0):
        """JKT (13) for either colour with the coupling frozen below Q0, alpha = alpha_fn(kappa^2 max(k^2, Q0^2)):
        exactly Coulomb below Q0 (the bracket then constant), no confining piece, no cut, no shift. The octet model
        (Q0 = 10, 25, 50 GeV), and for the singlet the infrared alternative to the Richardson completion."""

        V = lambda k2: cls.V_pert(np.asarray(k2, dtype=float), alpha_fn, colour, a2, kappa=kappa,
                                  Q2_alpha=np.maximum(k2, Q0 ** 2))
        return cls(V, 0.0, (Q0,), f"{colour} frozen below {Q0:g} GeV" + (" +a2" if a2 else "")
                   + (f" kappa={kappa:g}" if kappa != 1.0 else ""), ir_coulomb=True)

    @classmethod
    def octet_frozen(cls, alpha_fn, Q0, a2=False):
        """Colour octet, alpha = alpha_fn(max(k^2, Q0^2)) in JKT (13) with C = -1/6 (toponium.JKTPotential.octet_frozen)."""

        return cls.frozen(alpha_fn, Q0, "octet", a2)


class LogCoulomb(Potential):
    """V(k^2) = -(B0 + B1 ln k^2)/k^2, all integrals in closed form:
        dF = -ln(hi/lo) [B0 + B1 (ln hi + ln lo)/2],     dH = -[B0 k^2 + B1 k^2 (ln k^2 - 1)]_lo^hi.
    B1 = 0: Coulomb V = -4 pi C alpha/k^2 (B0 = 4 pi C alpha). The fixed-order pieces of the potential at scale mu
    (BornSeries): V1 = -4 pi C alpha(mu)/k^2;  V2 = -C alpha(mu)^2 [beta0 ln(mu^2/k^2) + a1]/k^2."""

    closed = True

    def __init__(self, B0, B1=0.0, label="", shift=0.0):
        self.B0, self.B1, self.shift, self.kinks, self.label = B0, B1, shift, (), label
        self.V = lambda k2: -(B0 + B1 * np.log(np.asarray(k2, dtype=float))) / np.asarray(k2, dtype=float)

    @classmethod
    def coulomb(cls, alpha, colour="singlet"):
        return cls(4 * np.pi * COLOUR[colour] * alpha, 0.0, f"Coulomb {colour} alpha={alpha:g}")

    @classmethod
    def fixed_order(cls, alpha_mu, mu, colour="singlet"):
        """(V1, V2): the O(alpha) and O(alpha^2) parts of JKT (13) with alpha(Q) expanded about alpha(mu)."""

        C = COLOUR[colour]
        V1 = cls(4 * np.pi * C * alpha_mu, 0.0, f"V1 {colour}")
        V2 = cls(C * alpha_mu ** 2 * (BETA0 * np.log(mu ** 2) + A1), -C * alpha_mu ** 2 * BETA0, f"V2 {colour}")
        return V1, V2

    def dF(self, lo, hi):
        with np.errstate(divide="ignore", invalid="ignore"):
            lh, ll = np.log(hi), np.log(lo)
            return -(lh - ll) * (self.B0 + 0.5 * self.B1 * (lh + ll))

    def dH(self, lo, hi):
        prim = lambda s: -(self.B0 * s + self.B1 * s * (np.log(np.maximum(s, 1e-300)) - 1))
        return prim(hi) - prim(lo)


# =====================================================================================
class LSSolver:
    """JKT Sec. 3 for partial wave l, any width model:  LSSolver(pot, l=0 or 1, width=...).R(E, p).

    EQUATION MAP
      JKT (16)  G~_l(p) = p^l G0(p) K_l(p)                                                     R
      JKT (17)  K_l(p) = 1 + Int dq ker_l(p,q) G0(q) K_l(q),  ker_l = Vhat_l (q/p)^l           (module doc)
      JKT (18)  Vhat_l(p,q) = (q/(8 pi^2 p)) Int_lo^hi dk^2 P_l(x) V(k^2)                         kernel
      JKT (21)  [1 - A(p)] K(p) + Int dq ker G0 [K(p) - K(q)] = 1                                solve_K
      JKT (22)  A(p) = Int dq ker(p,q) G0(q)          (fine auxiliary rule, toponium.LSSolver.aux_rule)
      JKT (23)  Gauss-Legendre grid, breaks 0, 4, 16, 60, m_t + a t = 1/q tail (toponium.LSSolver.jkt_grid)
      JKT (6)   G0(E, q) = 1/(E - shift + i Gamma(E, q) - q^2/m_t)                               G0
    The operator O[f](p) = Int dq ker G0 f, in the subtracted form A(p) f(p) - Int dq ker G0 [f(p) - f(q)],
    is `apply`; (21) is K = 1 + O[K], and the Born series iterates O on the same matrices (BornSeries).
    Identical to toponium.LSSolver for l = 0, constant width (0_solver_checks.py (a)).

    width: a number (constant Gamma_t) or a function Gamma(E, q) (Widths.running)."""

    def __init__(self, pot, l=0, n=48, m_t=173.0, width=1.49, breaks=None):
        assert l in (0, 1)
        self.pot, self.l, self.m = pot, l, m_t
        self.width = width if callable(width) else (lambda E, q, G=float(width): np.full(np.shape(q), G))
        self.Gam = None if callable(width) else float(width)
        self.q, self.w = LSSolverRef.jkt_grid(n, m_t, breaks)
        with np.errstate(divide="ignore", invalid="ignore"):
            self.W = self.w * self.kernel(self.q[:, None], self.q[None, :])
        np.fill_diagonal(self.W, 0.0)        # multiplies f(q_i) - f(q_i) = 0 in the subtracted form
        self.aux = []
        for p in self.q:
            Q, Wq = LSSolverRef.aux_rule(p)
            with np.errstate(divide="ignore", invalid="ignore"):
                kv = self.kernel(np.full_like(Q, p), Q)
            self.aux.append((Q, Wq * np.nan_to_num(kv)))

    def G0(self, E, q):
        """JKT (6) with the shift of JKT (19)-(20) and the width model: 1/(E - shift + i Gamma(E,q) - q^2/m_t)."""

        q = np.asarray(q, dtype=float)
        return 1.0 / (E - self.pot.shift + 1j * self.width(E, q) - q ** 2 / self.m)

    def kernel(self, p, q):
        """ker_l(p,q) = Vhat_l(p,q) (q/p)^l, JKT (18) generalised (module doc). Short k^2 intervals
        (hi - lo < lo/2, i.e. q << p or q >> p) by 16-point Gauss-Legendre in k^2, which also avoids the
        cancellation in (p^2+q^2) dF - dH for l = 1."""

        p, q = np.broadcast_arrays(np.asarray(p, dtype=float), np.asarray(q, dtype=float))
        lo, hi = (p - q) ** 2, (p + q) ** 2
        dF = self.pot.dF(lo, hi)
        I = dF if self.l == 0 else ((p * p + q * q) * dF - self.pot.dH(lo, hi)) / (2 * p * q)
        short = (hi - lo) < 0.5 * lo
        if np.any(short):
            x, w = np.polynomial.legendre.leggauss(16)
            l_, h_, ps, qs = lo[short], hi[short], p[short], q[short]
            k2 = 0.5 * (h_ - l_)[:, None] * (x + 1) + l_[:, None]
            f = self.pot.V(k2)
            if self.l == 1:
                f = f * (ps[:, None] ** 2 + qs[:, None] ** 2 - k2) / (2 * ps * qs)[:, None]
            I = np.array(I, dtype=float)
            I[short] = (f * w).sum(1) * 0.5 * (h_ - l_)
        return q / (EIGHT_PI2 * p) * I * (q / p) ** self.l

    def script_A(self, E):
        """JKT (22): A(q_i) = Int dq ker(q_i, q) G0(q) on the auxiliary rule."""

        return np.array([np.dot(WV, self.G0(E, Q)) for Q, WV in self.aux])

    def apply(self, E, f, A=None):
        """O[f](q_i) = A_i f_i - sum_j W_ij g_j (f_i - f_j),  g_j = G0(q_j): the integral of (17) in the form of (21)."""

        A = self.script_A(E) if A is None else A
        Wg = self.W * self.G0(E, self.q)[None, :]
        return A * f - (Wg.sum(1) * f - Wg @ f)

    def solve_K(self, E):
        """JKT (21) at the nodes: [1 - A_i + sum_j W_ij g_j] K_i - sum_j W_ij g_j K_j = 1."""

        g = self.G0(E, self.q)
        Wg = self.W * g[None, :]
        M = np.diag(1 - self.script_A(E) + Wg.sum(1)) - Wg
        return np.linalg.solve(M, np.ones(len(self.q), dtype=complex))

    def spline(self, f, p_out):
        """Node values -> p_out: cubic spline in ln q (real and imaginary parts), as toponium.LSSolver.G."""

        x, lp = np.log(self.q), np.log(np.maximum(np.asarray(p_out, dtype=float), 1e-6))
        return CubicSpline(x, f.real)(lp) + 1j * CubicSpline(x, f.imag)(lp)

    def G0_free(self, E, q):
        """The free Green's function without the shift: 1/(E + i Gamma(E,q) - q^2/m_t)."""

        q = np.asarray(q, dtype=float)
        return 1.0 / (E + 1j * self.width(E, q) - q ** 2 / self.m)

    def R(self, E, p_out):
        """R_l(E, p) = G~_l/(p^l G0_free) = K_l(p) G0(E - shift)/G0(E): the factor on the free amplitude
        (S wave: Fuks (16) G/G0, as the run 7 tables, 6_tfactors.table_mt). The shift of JKT (19)-(20) belongs to
        the interaction, so the free function it is divided by is unshifted."""

        return self.spline(self.solve_K(E), p_out) * self.G0(E, p_out) / self.G0_free(E, p_out)

    def table(self, E_vals, p_vals):
        return np.array([self.R(E, p_vals) for E in E_vals])

    # ------------------------------------------------------------------ inclusive quantities
    def p_rule(self, E, n=16, dq=0.5, q_hi=300.0):
        """A fine rule on (0, inf) for p-integrals of G~: panels of dq up to q_hi (resolving the on-shell peak of G0,
        width m_t Gamma/2p0), and a t = 1/q tail."""

        edges = np.arange(0.0, q_hi + 1e-9, dq)
        q, w = zip(*[LSSolverRef.gauss_legendre(a, b, n) for a, b in zip(edges[:-1], edges[1:])],
                   LSSolverRef.gauss_legendre_tail(q_hi, 2 * n))
        return np.concatenate(q), np.concatenate(w)

    def at_origin(self, E, K=None):
        """(G_l(0; E), Int p^2 dp/(2 pi^2) Gamma(E,p) |G~_l|^2) on the nodes of (23), as 1_validate_jkt.r_ratio:
            G(0;E) = Int p^2 dp/(2 pi^2) p^l G~_l,   G~_l = p^l G0 K_l   (Im part UV finite for l = 0)   [NPRR A.22].
        The node rule, not a spline: K splined in ln q is unreliable far out in the t = 1/q tail."""

        K = self.solve_K(E) if K is None else K
        q, w = self.q, self.w
        Gt = self.G0(E, q) * K * q ** self.l
        return (np.sum(w * q ** 2 * q ** self.l * Gt) / TWO_PI2,
                np.sum(w * q ** 2 * self.width(E, q) * np.abs(Gt) ** 2) / TWO_PI2)


# =====================================================================================
class BornSeries:
    """The fixed-order content of the factor, R = 1 + r1 + r2 + O(alpha^3) and
        |R|^2 = 1 + T1 + T2 + ...,   T1 = 2 Re r1,   T2 = 2 Re r2 + |r1|^2,
    with the potential expanded at one scale mu, V = V1 + V2 + O(alpha^3) (LogCoulomb.fixed_order):
        r1 = O1[1],   r2 = O1[r1] + O2[1],      O_k = LSSolver(V_k).apply (the operator of (21), same nodes).
    The JKT confining tail and the energy shift have no fixed-order counterpart (G0 here has no shift)."""

    def __init__(self, alpha_mu, mu, colour="singlet", l=0, n=48, m_t=173.0, width=1.49, one_loop=True):
        V1, V2 = LogCoulomb.fixed_order(alpha_mu, mu, colour)
        self.s1 = LSSolver(V1, l, n, m_t, width)
        self.s2 = LSSolver(V2, l, n, m_t, width) if one_loop else None

    def r(self, E):
        """(r1, r2) at the nodes."""

        one = np.ones(len(self.s1.q), dtype=complex)
        r1 = self.s1.apply(E, one)
        r2 = self.s1.apply(E, r1) + (self.s2.apply(E, one) if self.s2 is not None else 0.0)
        return r1, r2

    def T(self, E, p_out):
        r1, r2 = (self.s1.spline(x, p_out) for x in self.r(E))
        return 2 * r1.real, 2 * r2.real + np.abs(r1) ** 2


# =====================================================================================
class CoulombAnalytic:
    """G_C(0; E) for V = -C alpha/r in closed form, the free and the expanded pieces.

    EQUATION MAP
      k = sqrt(-m (E + i Gamma)) (Re k > 0),  B = C alpha m,  lam = B/(2k)
      G_C(0;E) = (m/4pi) [ k + B ln(k/mu) + B psi(1 - lam) ] + real constant          [NPRR A.32; Kiyo et al.]
      free:      G0(0;E) = (m/4pi) k  (+ real UV constant),  -Im G0 -> m p/4pi at Gamma -> 0      [NPRR A.23]
      order a:   G^(1) = (m/4pi) B (ln(k/mu) - gamma_E)
      order a^2: G^(2) = -(m/4pi) B^2 zeta_2/(2k)          (psi(1-lam) = -gamma_E - sum_j zeta_{j+1} lam^j)
    Poles at lam = n: E_n = -(C alpha)^2 m/(4 n^2) (Bohr levels, reduced mass m/2)."""

    @staticmethod
    def k(E, m, Gam):
        return np.sqrt(-m * (np.asarray(E) + 1j * Gam) + 0j)

    @classmethod
    def G(cls, E, alpha, m=173.0, Gam=1.49, colour="singlet", mu=1.0):
        k = cls.k(E, m, Gam)
        B = COLOUR[colour] * alpha * m
        return m / (4 * np.pi) * (k + B * np.log(k / mu) + B * digamma(1 - B / (2 * k)))

    @classmethod
    def G_free(cls, E, m=173.0, Gam=1.49):
        return m / (4 * np.pi) * cls.k(E, m, Gam)

    @classmethod
    def G_order(cls, order, E, alpha, m=173.0, Gam=1.49, colour="singlet", mu=1.0):
        k = cls.k(E, m, Gam)
        B = COLOUR[colour] * alpha * m
        if order == 1:
            return m / (4 * np.pi) * B * (np.log(k / mu) - np.euler_gamma)
        if order == 2:
            return -m / (4 * np.pi) * B ** 2 * (np.pi ** 2 / 6) / (2 * k)
        raise ValueError(order)


# =====================================================================================
class Hydrogen:
    """Bound states of the Coulomb potential (gamma = C alpha m/2, E_n = -gamma^2/(m n^2)).

    EQUATION MAP
      residues (contour around E_n, Gamma = 0):  Res G(0;E) = |psi_n00(0)|^2 = gamma^3/(pi n^3)          (S)
                                                  Res G_P(0;E) = sum_{m,i}|d_i psi_n1m(0)|^2 = gamma^5 (n^2-1)/(pi n^5)   (P)
        G_P(0;E) = Int d^3p/(2pi)^3 p F_1(p),  F_1 = p G0 K_1 (radial, source p); polynomial UV terms have no residue
      shapes [PP]: F_nl(p) ~ y^l/(y^2+1)^(l+2) C^{l+1}_{n-l-1}((y^2-1)/(y^2+1)),  y = n p/gamma
      norm:  Int p^2 dp/(2pi^2) |Res F_l(p)|^2 = Res G_l(0;E)   (orthonormal states)"""

    @staticmethod
    def levels(alpha, m=173.0, colour="singlet"):
        g = COLOUR[colour] * alpha * m / 2
        return g, (lambda n: -g * g / (m * n * n))

    @staticmethod
    def pp_shape(n, l, p, gamma):
        from scipy.special import eval_gegenbauer
        y = n * np.asarray(p) / gamma
        x = (y * y - 1) / (y * y + 1)
        return y ** l / (y * y + 1) ** (l + 2) * eval_gegenbauer(n - l - 1, l + 1, x)

    @staticmethod
    def residue(solver, E_n, rho, n_theta=32):
        """(Res G_l(0;E), Res K-node function F_l(q_i) = q_i^l G0 K) at E_n by the trapezoid rule on the circle
        E = E_n + rho e^{i theta} (exponentially convergent for a simple pole; rho below the level spacing).
        Requires a solver with width 0 (G0 analytic in E off the positive real axis)."""

        th = 2 * np.pi * (np.arange(n_theta) + 0.5) / n_theta
        resF, resG = 0.0, 0.0
        for t in th:
            dE = rho * np.exp(1j * t)
            K = solver.solve_K(E_n + dE)
            G_origin, _ = solver.at_origin(E_n + dE, K)
            resF = resF + solver.G0(E_n + dE, solver.q) * K * solver.q ** solver.l * dE / n_theta
            resG = resG + G_origin * dE / n_theta
        return resG, resF
