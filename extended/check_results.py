#!/usr/bin/env python3
"""Consistency of the committed results of extended/ (read only: no event, no table, no solver needed).

  (a) completeness       every stage's files for the 10 runs (5 m_t x 13, 8 TeV); no stray files
  (b) well-formed CSVs   header and rows of equal length, finite K, no comma inside a column name
  (c) identities         the same events and tables in two stages give the same K per bin (both p* cuts):
                           stage 4 K[LO(m_t)]  = stage 5 K[LO excess]
                           stage 4 K[NLO(m_t)] = stage 5 K[LO excess, NLO width in G]
                           stage 5 K[NNLO baseline mu=1m_t] = stage 6 K[stage 5 (no a2, octet Coulomb(25))]
  (d) validation         stage 4 K[run7 tables] against the study's run 7/8 K per bin: pulls (mean, rms)
  (e) summaries          the numbers of stage 4/6 summary_<E>TeV.txt equal their CSVs
  (f) estimate           stage 1 (semi-analytic, run 6 events) against stage 4: Delta K per width scenario at 172.5
  (g, h) checks          stage 0 all passed; stage 6 [BKS] c2 = 3 a2 within 0.1%

  uv run python check_results.py          -> results/check_results.txt
"""

import glob
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
MTS = ("170p00", "171p25", "172p50", "173p75", "175p00")
SCANS = ("13TeV", "8TeV")
RUNS = [f"ext_mt{m}_{e}" for e in SCANS for m in MTS]
STEM = {"4_width_kfactors": "kfactors_{E}_pstar{p}_widths.csv", "5_matching": "kprime_{E}_pstar{p}.csv",
        "6_potential": "kprime_{E}_pstar{p}.csv"}
lines, fails = [], []


def log(s=""):
    print(s, flush=True)
    lines.append(s)


def check(ok, what):
    log(f"  {'PASS' if ok else 'FAIL'}  {what}")
    if not ok:
        fails.append(what)


def csv(stage, run, p):
    """{(distribution, bin): {column: value}} and the header, from one K CSV."""

    path = os.path.join(RES, stage, run, STEM[stage].format(E=run.split("_")[-1], p=p))
    L = [l.rstrip("\n") for l in open(path) if not l.startswith("#")]
    head = L[0].split(",")
    rows = {}
    for l in L[1:]:
        c = l.split(",")
        rows[(c[0], int(c[1]))] = dict(zip(head, c))
    return head, rows, L


def kval(row, col):
    return float(row[f"K[{col}]"])


# ---------------------------------------------------------------------------------------------- (a)
log("(a) completeness")
expect = {"0_solver_checks/summary.txt", "1_width_estimate/summary.txt", "1_width_estimate/K_vs_mt.png",
          "3_colour_split/test.txt", "5_matching/checks.txt", "6_potential/checks.txt", "check_results.txt",
          "README.md"}
for scan in SCANS:
    expect |= {f"4_width_kfactors/summary_{scan}.txt", f"4_width_kfactors/K_vs_mt_{scan}.png",
               f"6_potential/summary_{scan}.txt"}
for stage, stem in STEM.items():
    for run in RUNS:
        expect.add(f"{stage}/{run}/summary.txt")
        for p in (100, 50):
            expect.add(f"{stage}/{run}/" + stem.format(E=run.split("_")[-1], p=p))
have = {os.path.relpath(f, RES) for f in glob.glob(os.path.join(RES, "**", "*"), recursive=True)
        if os.path.isfile(f) and "/tables/" not in f and not f.endswith(".DS_Store")}
optional = {"check_results.txt", "README.md"}
missing = sorted(expect - have - optional)
stray = sorted(have - expect)
check(not missing, f"all {len(expect - optional)} expected files present" + (f"; missing {missing}" if missing else ""))
check(not stray, "no stray files" + (f": {stray}" if stray else ""))

# ---------------------------------------------------------------------------------------------- (b)
log("(b) CSVs well formed")
bad = []
for stage in STEM:
    for run in RUNS:
        for p in (100, 50):
            head, rows, L = csv(stage, run, p)
            if any(len(l.split(",")) != len(head) for l in L[1:]):
                bad.append(f"{stage}/{run}/p{p}: row length")
            ks = [float(r[c]) for r in rows.values() for c in head if c.startswith("K[")]
            if not np.all(np.isfinite(ks)):
                bad.append(f"{stage}/{run}/p{p}: non-finite K")
            if any(c.count("[") != c.count("]") for c in head):
                bad.append(f"{stage}/{run}/p{p}: split column name")
check(not bad, f"{3 * len(RUNS) * 2} CSVs: equal row lengths, finite K, whole column names" + (f"; {bad}" if bad else ""))

# ---------------------------------------------------------------------------------------------- (c)
log("(c) identities between stages (same events, same tables): max |dK| over all bins, runs, p* cuts")
pairs = [("4_width_kfactors", "LO(m_t)", "5_matching", "LO excess"),
         ("4_width_kfactors", "NLO(m_t)", "5_matching", "LO excess; NLO width in G"),
         ("5_matching", "NNLO baseline mu=1m_t", "6_potential", "stage 5 (no a2; octet Coulomb(25))")]
for s1, c1, s2, c2 in pairs:
    d, n = 0.0, 0
    for run in RUNS:
        for p in (100, 50):
            r1, r2 = csv(s1, run, p)[1], csv(s2, run, p)[1]
            for key in r1:
                d = max(d, abs(kval(r1[key], c1) - kval(r2[key], c2)))
                n += 1
    check(d < 2e-7, f"{s1} K[{c1}] = {s2} K[{c2}]: max |dK| = {d:.1e} over {n} bins")

# ---------------------------------------------------------------------------------------------- (d)
log("(d) validation: stage 4 K[run7 tables] against the study's run 7/8 CSVs (pull = dK / combined MC error)")
sys.path.insert(0, HERE)
from topo_ext import study_file  # noqa: E402

for run in RUNS:
    E = run.split("_")[-1]
    src = ("run7_" if E == "13TeV" else "run8_") + run[4:]
    for p in (100, 50):
        hits = glob.glob(study_file("results", "6_tfactors", src) + f"/kfactors_{E}_W*_pstar{p}_octet-coulomb_as25.csv")
        rows7 = {}
        for l in open(hits[0]):
            if l.startswith("#") or l.startswith("distribution"):
                continue
            c = l.rstrip("\n").split(",")
            rows7[(c[0], int(c[1]))] = dict(C=float(c[6]), T=float(c[10]), d=float(c[12]), de=float(c[13]))
        rows = csv("4_width_kfactors", run, p)[1]
        pulls = [(kval(r, "run7 tables") - rows7[k]["T"]) / np.hypot(float(r["K_err[run7 tables]"]), rows7[k]["de"] / rows7[k]["C"])
                 for k, r in rows.items() if k in rows7 and rows7[k]["d"] != 0]
        pulls = np.array(pulls)
        check(abs(pulls.mean()) < 1 and pulls.std() < 1.5,
              f"{run} p* < {p}: {len(pulls)} bins, mean pull {pulls.mean():+.2f}, rms {pulls.std():.2f}, "
              f"max |pull| {np.abs(pulls).max():.2f}")

# ---------------------------------------------------------------------------------------------- (e)
log("(e) summary_<E>TeV.txt against the CSVs (p* < 100, printed to 5 decimals)")
for stage in ("4_width_kfactors", "6_potential"):
    for scan in SCANS:
        txt = open(os.path.join(RES, stage, f"summary_{scan}.txt")).read().splitlines()
        tabs = {run: csv(stage, run, 100)[1] for run in RUNS if run.endswith(scan)}
        runs = [r for r in RUNS if r.endswith(scan)]
        worst, n, dname, edges = 0.0, 0, None, None
        for l in txt:
            m = re.match(r"(\S+) bin ([\d.]+)-([\d.]+), p\* < 100", l)
            if m:
                dname, edges = m.group(1), (float(m.group(2)), float(m.group(3)))
                continue
            t = l.split()
            if "slope" not in t:
                continue
            i = t.index("slope")
            label, vals = " ".join(t[:i - 5]).replace(",", ";"), [float(x) for x in t[i - 5:i]]
            for run, v in zip(runs, vals):
                row = next(r for (d, k), r in tabs[run].items()
                           if d == dname and float(r["x1_lo"]) == edges[0] and float(r["x1_hi"]) == edges[1])
                worst = max(worst, abs(kval(row, label) - v))
                n += 1
        check(n > 0 and worst <= 5.1e-6, f"{stage}/summary_{scan}.txt: {n} numbers, max |summary - CSV| = {worst:.1e}")

# ---------------------------------------------------------------------------------------------- (f)
log("(f) stage 1 estimate (run 6 events at 173, f1 = 2/7) against stage 4 (exact colour split), m_t = 172.5, "
    "m_tt 250-400, p* < 100: Delta K = K[scenario] - K[LO]")
est, block = {}, None
for l in open(os.path.join(RES, "1_width_estimate", "summary.txt")):
    m = re.match(r"m_t = ([\d.]+) GeV", l)
    if m:
        block = float(m.group(1))
    if block == 172.5 and "m_ttbar_250-3500 bin 250-400" in l and not est:
        est = {k.strip(): float(v) for k, v in re.findall(r";\s+([^:;]+): ([+-][\d.]+)\(", l)}
row = next(r for (d, k), r in csv("4_width_kfactors", "ext_mt172p50_13TeV", 100)[1].items()
           if d == "m_ttbar_250-3500" and k == 0)
for scen, de in est.items():
    dk = kval(row, scen) - kval(row, "LO(m_t)")
    ok = abs(dk - de) < 0.15 * abs(dk) + 1e-4
    check(ok, f"{scen:12s} estimate {de:+.5f}, stage 4 {dk:+.5f}")

# ---------------------------------------------------------------------------------------------- (g, h)
log("(g) stage 0 solver checks")
s0 = open(os.path.join(RES, "0_solver_checks", "summary.txt")).read()
m = re.search(r"(\d+)/(\d+) checks passed", s0)
check(m is not None and m.group(1) == m.group(2), f"stage 0: {m.group(0) if m else 'no result line'}")
log("(h) stage 6 checks: [BKS] c2 = 3 a2")
for m in re.finditer(r"n = (\d): c2 = ([\d.]+) \(3 a2 = ([\d.]+)", open(os.path.join(RES, "6_potential", "checks.txt")).read()):
    c2, ref = float(m.group(2)), float(m.group(3))
    check(abs(c2 / ref - 1) < 1e-3, f"n = {m.group(1)}: c2 = {c2:.2f}, 3 a2 = {ref:.2f} ({c2 / ref - 1:+.2%})")

log()
log(f"{'ALL PASSED' if not fails else f'{len(fails)} FAILED'}")
open(os.path.join(RES, "check_results.txt"), "w").write("\n".join(lines) + "\n")
sys.exit(1 if fails else 0)
