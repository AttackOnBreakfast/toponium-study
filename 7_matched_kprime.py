"""Stage 7, matched variant: M. Yanez Reyes' corrected K-factors K' (internal note v2, 22 Nov 2026, Sec. 15) as K-factor CSVs
for 7_pineappl_kfactors.sh (KSET=matched).

K' = 1 + Delta_matched / C per bin: the toponium excess matched to the NNLO baseline (alpha_s and alpha_s^2 terms of the
Green's function removed, P wave, NLO correction for distributions of the pair as a whole), on his own LO MadGraph 3.6.6 samples
at each m_t, central scale mu = m_t and alpha_s(M_Z) = 0.118. Source: his analysis/grid/kfactors_mt<m_t*100>[_8tev].json,
copied unchanged to talk/partIV_data/ (repository toponium_cteq_nlo, commit in talk/partIV_data/SOURCE_COMMIT).

For every m_t and dataset: the bin edges and their column names are taken from our K-factor CSV of stage 6
(results/6_tfactors/toponium_kfactors_mtscan_<TeV>/mt_<m_t>/<dataset>.csv); his bin edges must agree row by row (checked);
column K is replaced by his central K'. Output: results/7_pineappl/kprime_matched/<TeV>/mt_<m_t>/<dataset>.csv.
Run from toponium_study/:   python3 7_matched_kprime.py
"""
import csv
import json
from pathlib import Path

SRC = Path("talk/partIV_data")
OURS = Path("results/6_tfactors")
OUT = Path("results/7_pineappl/kprime_matched")
MASSES = ["170", "171.25", "172.5", "173.75", "175"]

commit = (SRC / "SOURCE_COMMIT").read_text().strip()
for tev, suffix in (("13TeV", ""), ("8TeV", "_8tev")):
    for m in MASSES:
        js = SRC / f"kfactors_mt{round(float(m) * 100)}{suffix}.json"
        bins = json.loads(js.read_text())["variants"]["central"]["bins"]
        mdir = f"mt_{float(m):.2f}"
        for ours in sorted((OURS / f"toponium_kfactors_mtscan_{tev}" / mdir).glob("*.csv")):
            ds = ours.stem
            rows = [r for r in ours.read_text().splitlines() if r and not r.startswith("#")]
            head, body = rows[0].split(","), [r.split(",") for r in rows[1:]]
            edges = [i for i, h in enumerate(head) if h.endswith(("_lo", "_hi"))]
            theirs = bins[ds]
            assert len(theirs["K"]) == len(body), (m, ds, len(theirs["K"]), len(body))
            for r, b in zip(body, theirs["bins"]):
                e = [float(r[i]) for i in edges]
                t = [x for x in b if x is not None][:len(e)]
                assert all(abs(x - y) < 1e-9 for x, y in zip(e, t)), (m, ds, e, b)
            out = OUT / tev / mdir / f"{ds}.csv"
            out.parent.mkdir(parents=True, exist_ok=True)
            with out.open("w", newline="") as fh:
                fh.write(f"# {ds}, m_t = {m} GeV: K' matched to the NNLO baseline (M. Yanez Reyes, note v2, Sec. 15), central\n"
                         f"# mu = m_t, alpha_s(M_Z) = 0.118; from {js.name} (toponium_cteq_nlo {commit}); edges from {ours}\n")
                w = csv.writer(fh, lineterminator="\n")
                w.writerow([head[i] for i in edges] + ["K"])
                for r, k in zip(body, theirs["K"]):
                    w.writerow([r[i] for i in edges] + [f"{k:.6f}"])
            print(f"{tev} {m:>6} {ds:36s} {len(body):2d} bins  first K' {theirs['K'][0]:.5f}")
print(f"-> {OUT}/<TeV>/mt_<m_t>/<dataset>.csv")
