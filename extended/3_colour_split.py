#!/usr/bin/env python3
"""STAGE 3 (extended) -- the colour split of every g g event: f1 = |M_1|^2 / |M|^2 from MadGraph's own amplitudes.

The offline reweighting of the unmodified SM window samples (stage 2) needs, per g g event, the colour-singlet share of
the full 2 -> 6 squared matrix element (Fuks (16): |M|^2 -> |M_8|^2 + |R_1|^2 |M_1|^2 = |M|^2 [1 + f1 (|R_1|^2 - 1)
+ (1 - f1)(|R_8|^2 - 1)]). q q~ -> t t~ is pure colour octet at this order (f1 = 0), so only g g needs it.

  - MadGraph standalone output of  g g > t t~ > w+ b w- b~, w+ > e+ ve, w- > mu- vm~  (massless leptons: e and mu
    give the same matrix element, so this one process serves every lepton combination of the samples), in
    ../output/ext_standalone_gg/ (outside the repo).
  - matrix.f patched BY SCRIPT (patch_matrix; idempotent, original kept as matrix.f.orig), the same projection as the
    study's MATRIX1 patch (6_tfactors.F_CF1, Fuks (19)-(20)): inside MATRIX, per helicity,
        MSING = sum_ij CF1(j,i) JAMP(j) JAMP(i)*,   CF1 = (2/3) [[1, 1], [1, 1]],
    accumulated with MATRIX itself in COMMON /TOPOCOL/ MSUM, MTOT, so f1 = MSUM/MTOT (averaging factors cancel).
  - driver colour_driver.f (stream I/O): reads N and the momenta P(0:3, 8) in the order g g e+ ve b mu- vm~ b~,
    writes (|M|^2, MSUM, MTOT) per event. param_card with the sample's m_t, Gamma_t (the ratio does not depend on
    Gamma_t: every diagram has the same t and t~ propagators; m_t enters the kinematics).

Check (`test`): on-shell t t~ with random decays, the decay-averaged f1 against the production result
    f1 = 2/(7 + 9 beta^2 cos^2 theta*)       (g g -> t t~: singlet 1/(48 tau1 tau2) of 1/(6 tau1 tau2) - 3/8),
and the threshold limit 2/7 (Hagiwara-Sumino-Yokoya 0804.1014: singlet : octet = 2 : 5).

  uv run --with six python 3_colour_split.py setup            standalone output, patch, driver, build
  uv run --with six python 3_colour_split.py test             the check above
  uv run --with six python 3_colour_split.py split NPZ...     f1 for stage-2 g g samples -> <sample>_f1.npy beside them
"""

import os
import re
import shutil
import subprocess
import sys
import time

import numpy as np

from topo_ext import HERE, STUDY, load_stage

tf6 = load_stage("6_tfactors")
MG_ROOT = os.path.dirname(STUDY)
SA = os.path.join(MG_ROOT, "output", "ext_standalone_gg")
PROCESS = "generate g g > t t~ > w+ b w- b~, w+ > e+ ve, w- > mu- vm~"
TO_MG = [1, 2, 0, 4, 5, 3]      # stage-2 pout order (b, l+, nu, b~, l-, nu~) -> MadGraph's (e+ ve b mu- vm~ b~)

F_DECL = ("C BEGIN toponium addition (extended stage 3): colour-singlet share, accumulated over helicities\n"
          "      REAL*8 CF1(NCOLOR,NCOLOR), MSING, MSUM, MTOT\n"
          "      COMMON /TOPOCOL/ MSUM, MTOT\n"
          "C END toponium addition\n")
F_SUM = ("C BEGIN toponium addition (extended stage 3): MSING with CF1, Fuks (19)-(20)\n"
         "      MSING = 0.D0\n"
         "      DO I = 1, NCOLOR\n"
         "        ZTEMP = (0.D0,0.D0)\n"
         "        DO J = 1, NCOLOR\n"
         "          ZTEMP = ZTEMP + CF1(J,I)*JAMP(J)\n"
         "        ENDDO\n"
         "        MSING = MSING + DBLE(ZTEMP*DCONJG(JAMP(I)))\n"
         "      ENDDO\n"
         "      MSUM = MSUM + MSING\n"
         "      MTOT = MTOT + MATRIX\n"
         "C END toponium addition\n")
F_DRIVER = """      PROGRAM COLOUR_DRIVER
C     extended stage 3: |M|^2 and the colour-singlet share for N phase-space points (stream I/O)
C     usage: colour_driver PARAM_CARD IN OUT;  IN = N (int32), then N x P(0:3,NEXTERNAL) (real*8)
C            OUT = N x (ANS, MSUM, MTOT) (real*8)
      IMPLICIT NONE
      INCLUDE 'nexternal.inc'
      REAL*8 P(0:3,NEXTERNAL), ANS, MSUM, MTOT
      COMMON /TOPOCOL/ MSUM, MTOT
      INTEGER*4 N, K
      CHARACTER*512 CARD, FIN, FOUT
      CALL GET_COMMAND_ARGUMENT(1, CARD)
      CALL GET_COMMAND_ARGUMENT(2, FIN)
      CALL GET_COMMAND_ARGUMENT(3, FOUT)
      CALL SETPARA(TRIM(CARD))
      OPEN(10, FILE=TRIM(FIN), ACCESS='STREAM', FORM='UNFORMATTED', STATUS='OLD')
      OPEN(11, FILE=TRIM(FOUT), ACCESS='STREAM', FORM='UNFORMATTED', STATUS='REPLACE')
      READ(10) N
      DO K = 1, N
        READ(10) P
        MSUM = 0.D0
        MTOT = 0.D0
        CALL SMATRIX(P, ANS)
        WRITE(11) ANS, MSUM, MTOT
      ENDDO
      CLOSE(10)
      CLOSE(11)
      END
"""


def pdir():
    d = [x for x in os.listdir(os.path.join(SA, "SubProcesses")) if x.startswith("P1_")]
    assert len(d) == 1, d
    return os.path.join(SA, "SubProcesses", d[0])


def patch_matrix(path):
    """Insert F_DECL after the CF declaration, CF1 (6_tfactors.F_CF1) after the last colour-flow comment, F_SUM after the
    colour sum of MATRIX. Idempotent; the original is kept as matrix.f.orig."""

    src = open(path).read()
    if "toponium addition" in src:
        return "already patched"
    shutil.copy(path, path + ".orig")
    head, sep, body = src.partition("      REAL*8 FUNCTION MATRIX(P,NHEL,IC)\n")
    assert sep, "MATRIX not found"

    def once(text, old, new):
        assert text.count(old) == 1, f"anchor not unique: {old!r}"
        return text.replace(old, new)

    body = once(body, "      REAL*8 CF(NCOLOR,NCOLOR)\n", "      REAL*8 CF(NCOLOR,NCOLOR)\n" + F_DECL)
    body, n = re.subn(r"(C     1 T\(2,1,5,8\)\n)", lambda m: m.group(1) + tf6.F_CF1, body, count=1)
    assert n == 1, "colour-flow comment T(2,1,5,8) not found"
    loop = ("        MATRIX = MATRIX+ZTEMP*DCONJG(JAMP(I))\n      ENDDO\n")
    body = once(body, loop, loop + F_SUM)
    assert "5.333333333333333D+00" in body, "unexpected colour matrix"
    open(path, "w").write(head + sep + body)
    return "patched"


def param_card(mt, wt):
    """The standalone param_card with m_t, Gamma_t of a sample (6_tfactors.set_cards' substitutions) -> its path."""

    src = open(os.path.join(SA, "Cards", "param_card.dat")).read()
    src, n = re.subn(r"^DECAY\s+6\s+\S+\s+# WT", f"DECAY   6 {wt:.6e} # WT", src, flags=re.M)
    src, m = re.subn(r"^(\s+6 )\S+( # MT)", lambda g: f"{g.group(1)}{mt:.6e}{g.group(2)}", src, flags=re.M)
    assert n == 1 and m == 1
    path = os.path.join(SA, "Cards", f"param_card_mt{mt:.2f}_wt{wt:.4f}.dat")
    open(path, "w").write(src)
    return path


def setup():
    if not os.path.isdir(SA):
        script = os.path.join(MG_ROOT, "output", "_ext_standalone_gg.mg5")
        open(script, "w").write(f"set automatic_html_opening False\nimport model sm\n{PROCESS}\noutput standalone {SA}\n")
        subprocess.run([sys.executable, "-W", "ignore", os.path.join(MG_ROOT, "bin", "mg5_aMC"), script],
                       cwd=MG_ROOT, check=True, env=tf6.mg_env())
        os.remove(script)
    d = pdir()
    print("matrix.f:", patch_matrix(os.path.join(d, "matrix.f")))
    open(os.path.join(d, "colour_driver.f"), "w").write(F_DRIVER)
    subprocess.run(["make", "-C", os.path.join(SA, "Source")], check=True, capture_output=True)
    fc = os.environ.get("FC", "gfortran")
    subprocess.run([fc, "-O2", "-ffixed-line-length-132", "-o", "colour_driver", "matrix.f", "colour_driver.f",
                    "-L../../lib/", "-ldhelas", "-lmodel"], cwd=d, check=True)
    print(f"built {os.path.join(d, 'colour_driver')}")


def run_driver(P, mt, wt, tag="tmp"):
    """(|M|^2, MSUM, MTOT) for momenta P of shape (N, 8, 4) (E, px, py, pz; MadGraph's particle order)."""

    d = pdir()
    fin, fout = os.path.join(d, f"_in_{tag}.bin"), os.path.join(d, f"_out_{tag}.bin")
    with open(fin, "wb") as f:
        np.array([len(P)], np.int32).tofile(f)
        np.ascontiguousarray(P, dtype=np.float64).tofile(f)
    subprocess.run([os.path.join(d, "colour_driver"), param_card(mt, wt), fin, fout], cwd=d, check=True)
    out = np.fromfile(fout, dtype=np.float64).reshape(-1, 3)
    os.remove(fin)
    os.remove(fout)
    return out


def mg_momenta(ev):
    """Stage-2 npz -> (N, 8, 4) in MadGraph's order g g e+ ve b mu- vm~ b~."""

    return np.concatenate([ev["pin"], ev["pout"][:, TO_MG]], axis=1)


# ------------------------------------------------------------------ check on on-shell configurations
def boost(p, b):
    """Boost 4-vectors p (..., 4) by velocity b (3,)."""

    b2 = b @ b
    g = 1 / np.sqrt(1 - b2)
    bp = p[..., 1:] @ b
    e = g * (p[..., 0] + bp)
    x = p[..., 1:] + ((g - 1) * bp / b2 + g * p[..., 0])[..., None] * b
    return np.concatenate([e[..., None], x], axis=-1)


def two_body(M, m1, m2, rng):
    """Isotropic two-body decay at rest: (p1, p2)."""

    q = np.sqrt((M ** 2 - (m1 + m2) ** 2) * (M ** 2 - (m1 - m2) ** 2)) / (2 * M)
    c, phi = rng.uniform(-1, 1), rng.uniform(0, 2 * np.pi)
    s = np.sqrt(1 - c * c)
    n = np.array([s * np.cos(phi), s * np.sin(phi), c])
    return np.r_[np.hypot(q, m1), q * n], np.r_[np.hypot(q, m2), -q * n]


def test(n_dec=400, seed=1):
    """f1 averaged over random decays at fixed (beta, cos theta*) against 2/(7 + 9 beta^2 cos^2): on-shell t, t~, W."""

    rng = np.random.default_rng(seed)
    mt, wt, mw, mb = 173.0, 1.49, 80.419002, 4.7
    lines = []
    for beta in (0.02, 0.2, 0.5):
        for c in (0.0, 0.5, 0.9):
            E = mt / np.sqrt(1 - beta ** 2)
            s_ = np.sqrt(1 - c * c)
            pt = np.r_[E, beta * E * s_, 0.0, beta * E * c]
            ptb = np.r_[E, -pt[1:]]
            g1, g2 = np.r_[E, 0, 0, E], np.r_[E, 0, 0, -E]
            P = []
            for _ in range(n_dec):
                ev = [g1, g2]
                for top, anti in ((pt, False), (ptb, True)):
                    pw, pb = two_body(mt, mw, mb, rng)
                    pl, pn = two_body(mw, 0.0, 0.0, rng)
                    pl, pn = boost(pl, pw[1:] / pw[0]), boost(pn, pw[1:] / pw[0])
                    v = top[1:] / top[0]
                    pl, pn, pb = (boost(x, v) for x in (pl, pn, pb))
                    ev += [pl, pn, pb] if not anti else [pl, pn, pb]   # e+ ve b  /  mu- vm~ b~
                P.append(ev)
            out = run_driver(np.array(P), mt, wt, "test")
            f1 = out[:, 1].sum() / out[:, 2].sum()
            ref = 2 / (7 + 9 * beta ** 2 * c ** 2)
            lines.append(f"beta {beta:4.2f} cos {c:3.1f}: decay-averaged f1 = {f1:.5f}, 2/(7 + 9 b^2 c^2) = {ref:.5f}, "
                         f"ratio {f1 / ref:.5f};  max |ANS*IDEN - MTOT|/ANS "
                         f"{np.max(np.abs(out[:, 0] * 256 - out[:, 2]) / out[:, 0] / 256):.1e}")
    out_dir = os.path.join(HERE, "results", "3_colour_split")
    os.makedirs(out_dir, exist_ok=True)
    open(os.path.join(out_dir, "test.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


def split(paths):
    for path in paths:
        ev = np.load(path)
        if str(ev["channel"]) != "gg":
            print(f"{path}: channel {ev['channel']} (pure octet): nothing to do")
            continue
        t0 = time.time()
        out = run_driver(mg_momenta(ev), float(ev["mt"]), float(ev["wt"]), os.path.basename(path))
        f1 = out[:, 1] / out[:, 2]
        np.save(path.replace(".npz", "_f1.npy"), f1)
        print(f"{path}: {len(f1)} events, f1 in [{f1.min():.4f}, {f1.max():.4f}], mean {f1.mean():.4f} "
              f"({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "setup":
        setup()
    elif cmd == "test":
        test()
    elif cmd == "split":
        split(sys.argv[2:])
    else:
        sys.exit(__doc__)
