#!/usr/bin/env python3
"""STAGE 2 (extended) -- the SM window samples with every momentum kept, one per (m_t, sqrt(s), channel).

Every later factor (width scenarios, NNLO subtraction, P-wave spin split, eps_H) is applied OFFLINE to these
UNMODIFIED samples (topo_win samples with a patched MATRIX1 are not needed any more):
    ext_mt<m>_13TeV, ext_mt<m>_8TeV   m = 170, 171.25, 172.5, 173.75, 175 GeV (runs 7 and 8's masses, widths,
                                      cards, processes and generation window W <= 2 m_t + 4, p* <= 100 GeV)
    samples  SM_win_gg_s<seed>, SM_win_qq_s<seed>  (1M events each; seeds 12000/14000 + 200 i + 104 / 124:
             no overlap with runs 7 (8000..) and 8 (10000..))
The MadGraph set-up is run 7/8's (6_tfactors.py, imported read only: mg_output, patch_window, set_cards), with its
outputs in ../output/ext_<run>/ (never another run's directory). Each event keeps (npz, ../output/ext_<run>/events/):
    w [pb] (event_norm = average), scalup (mu_F), aqcdup (alpha_s(mu_R) of the event),
    pin (2, 4) incoming partons, idin (2), pout (6, 4) in the order b, l+, nu, b~, l-, nu~, idout (6),
    t = b + l+ + nu, tb = b~ + l- + nu~ (as Events.read_lhe of the study)
The full-phase-space SM_full samples for C are run 7/8's own (../output/run{7,8}_mt*/events/SM_full_*), read only.

  uv run --with six python 2_samples.py names [13TeV|8TeV]   the run names (for hpcc/submit.sh)
  uv run --with six python 2_samples.py setup RUN            MadGraph outputs, window patch, cards
  uv run --with six python 2_samples.py list RUN             the two sample names
  uv run --with six python 2_samples.py one RUN SAMPLE       one sample (cluster job); skipped if its npz exists
  uv run --with six python 2_samples.py check [13TeV|8TeV]   which samples exist (and run 7/8's SM_full)
  EXT_SMOKE=1 ... one RUN SAMPLE                            5000 events into events/smoke/ (test of the chain)
"""

import glob
import gzip
import os
import shutil
import subprocess
import sys
import time

import numpy as np

from topo_ext import HERE, load_stage

tf6 = load_stage("6_tfactors")
tf6.RES = os.path.join(HERE, "results", "2_samples")          # never the study's results/6_tfactors
MT_SCAN = (170.0, 171.25, 172.5, 173.75, 175.0)
SCANS = {"13TeV": ("run7", 12000), "8TeV": ("run8", 14000)}
SMOKE = bool(os.environ.get("EXT_SMOKE"))   # EXT_SMOKE=1: 5000 events into events/smoke/ (test of the chain)
NEV = 5000 if SMOKE else 1000000
ORDER = ((5,), (-11, -13), (12, 14), (-5,), (11, 13), (-12, -14))   # b, l+, nu, b~, l-, nu~


def tag(m):
    return f"mt{m:.2f}".replace(".", "p")


for scan, (src, base) in SCANS.items():
    for i, m in enumerate(MT_SCAN):
        b = base + 200 * i
        cfg = dict(tf6.RUNS[f"{src}_{tag(m)}_{scan}"])
        cfg.update(desc=f"extended stage 2: SM window samples with all momenta, {src}'s set-up at m_t = {m:g}, {scan}",
                   window_runs=[("gg", None, b + 104), ("qq", None, b + 124)], src=src)
        tf6.RUNS[f"ext_{tag(m)}_{scan}"] = cfg


def names(scan):
    return [n for n in tf6.RUNS if n.startswith("ext_") and n.endswith(scan)]


def samples():
    return [(tf6.window_name(ch, None, s), ch, s) for ch, _, s in tf6.CFG["window_runs"]]


def mg_output(d, process):
    """6_tfactors.mg_output with a script name unique to this run and process: two set-up jobs running at once (the
    13 and 8 TeV chains) used the same output/_TT7_S_gg.mg5 and removed it under each other (2026-11-27)."""

    os.makedirs(os.path.dirname(d), exist_ok=True)
    script = os.path.join(tf6.OUTPUT, f"_{tf6.RUN}_{os.path.basename(d)}_{os.getpid()}.mg5")
    open(script, "w").write(f"set automatic_html_opening False\nimport model sm\n{process}\n"
                            f"output {d} --hel_recycling=False\n")
    try:
        subprocess.run([sys.executable, "-W", "ignore", os.path.join(tf6.MG_ROOT, "bin", "mg5_aMC"), script],
                       cwd=tf6.MG_ROOT, check=True, env=tf6.mg_env())
    finally:
        if os.path.exists(script):
            os.remove(script)
    assert os.path.exists(os.path.join(d, "Cards", "run_card.dat")), f"{d}: MadGraph output incomplete"


def setup():
    """The two SM window outputs (TT7_S_gg, TT7_S_qq) of 6_tfactors.setup_window, without the topo (T) ones."""

    wrapper = os.path.join(tf6.LHAPDF_DIR, "lhapdf-config")
    if not os.path.exists(wrapper):
        sys.exit(f"{wrapper} missing: set up LHAPDF with 6_tfactors.py setup <a run 7 run> first")
    for ch in ("gg", "qq"):
        d = tf6.window_dir("S", ch)
        if not os.path.isdir(d):
            mg_output(d, tf6.CFG[f"process_{ch}"])
        sub = os.path.join(d, "SubProcesses")
        print(f"S_{ch}: {tf6.patch_window(sub)}")
        if ch == "qq":
            assert "add process q~ q" in tf6.CFG["process_qq"], "q q~ without the mirror q~ q"
        tf6.set_cards(d, wrapper)
        rc = os.path.join(d, "Cards", "run_card.dat")
        if ch == "gg" and "mc_grouped_subproc" not in open(rc).read():
            open(rc, "a").write(" False = mc_grouped_subproc ! as the student's gg runs\n")
    print(f"{tf6.RUN}: {tf6.ENERGY} TeV, m_t = {tf6.MT}, Gamma_t = {tf6.WT}, window W <= {tf6.whi():g}, p* <= 100")


def read_lhe(path):
    """Per event: header (w, SCALUP, AQCDUP) and the particle lines; momenta (E, px, py, pz)."""

    W, SC, AQ, PIN, IDIN, POUT, IDOUT = [], [], [], [], [], [], []
    with gzip.open(path, "rt") as f:
        for line in f:
            if not line.startswith("<event"):
                continue
            h = f.readline().split()
            nup = int(h[0])
            W.append(float(h[2]))
            SC.append(float(h[3]))
            AQ.append(float(h[5]))
            pin, idin, out = [], [], {}
            for _ in range(nup):
                c = f.readline().split()
                pid, st = int(c[0]), int(c[1])
                mom = [float(c[9]), float(c[6]), float(c[7]), float(c[8])]
                if st == -1:
                    pin.append(mom)
                    idin.append(pid)
                elif st == 1:
                    out[pid] = mom
            slot = [next(p for p in out if p in ids) for ids in ORDER]
            PIN.append(pin)
            IDIN.append(idin)
            POUT.append([out[p] for p in slot])
            IDOUT.append(slot)
    pout = np.array(POUT)
    return dict(w=np.array(W), scalup=np.array(SC), aqcdup=np.array(AQ), pin=np.array(PIN), idin=np.array(IDIN, np.int16),
                pout=pout, idout=np.array(IDOUT, np.int16), t=pout[:, 0:3].sum(1), tb=pout[:, 3:6].sum(1))


def one(name):
    """One MadGraph sample, as 6_tfactors.generate (private copy per SLURM job), keeping every momentum."""

    match = [s for s in samples() if s[0] == name]
    if not match:
        sys.exit(f"no sample {name}; samples: {[s[0] for s in samples()]}")
    _, ch, seed = match[0]
    ev_dir = os.path.join(tf6.EV_DIR, "smoke") if SMOKE else tf6.EV_DIR
    out = os.path.join(ev_dir, f"{name}.npz")
    if os.path.exists(out):
        print(f"{name}: done")
        return
    os.makedirs(os.path.join(ev_dir, "logs"), exist_ok=True)
    d = tf6.window_dir("S", ch)
    jid = os.environ.get("SLURM_JOB_ID", "")
    if jid:
        jd = f"{d}__{name}__{jid}"
        if os.path.isdir(jd):
            shutil.rmtree(jd)
        shutil.copytree(d, jd, symlinks=True)
        d = jd
    try:
        tf6.set_card(os.path.join(d, "Cards", "run_card.dat"), {"iseed": seed, "nevents": NEV})
        if jid:
            tf6.set_config(os.path.join(d, "Cards", "me5_configuration.txt"),
                           {"nb_core": int(os.environ.get("SLURM_CPUS_PER_TASK", 1))})
        if os.path.isdir(os.path.join(d, "Events", name)):
            shutil.rmtree(os.path.join(d, "Events", name))
        t0 = time.time()
        log = os.path.join(ev_dir, "logs", f"{name}{'_' + jid if jid else ''}.log")
        print(f"{name}: generating {NEV} events (seed {seed}) in {d} ...", flush=True)
        with open(log, "w") as f:
            r = subprocess.run([sys.executable, "-W", "ignore", "bin/generate_events", name, "-f"],
                               cwd=d, stdout=f, stderr=subprocess.STDOUT, env=tf6.mg_env())
        lhe = os.path.join(d, "Events", name, "unweighted_events.lhe.gz")
        if r.returncode != 0 or not os.path.exists(lhe):
            sys.exit(f"{name}: MadGraph failed, see {log}")
        ev = read_lhe(lhe)
        tmp = f"{out}.{jid or 'local'}.tmp.npz"
        np.savez(tmp, **ev, seed=seed, run=tf6.RUN, mt=tf6.MT, wt=tf6.WT, energy=tf6.ENERGY, channel=ch)
        os.replace(tmp, out)
        for f in glob.glob(os.path.join(d, "Events", name, "*.lhe*")):
            os.remove(f)
        print(f"{name}: {len(ev['w'])} events, sigma = {ev['w'].mean():.5g} pb, {(time.time() - t0) / 60:.1f} min",
              flush=True)
    finally:
        if jid:
            shutil.rmtree(d, ignore_errors=True)


def check(scan):
    for run in names(scan):
        tf6.select(run)
        src = run.replace("ext_", tf6.CFG["src"] + "_")
        full = sorted(glob.glob(os.path.join(tf6.OUTPUT, src, "events", "SM_full_*.npz")))
        have = [n for n, _, _ in samples() if os.path.exists(os.path.join(tf6.EV_DIR, f"{n}.npz"))]
        print(f"{run}: window {len(have)}/2 {have}; {src} SM_full: {len(full)} files")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd in ("names", "check"):
        scan = sys.argv[2] if len(sys.argv) > 2 else "13TeV"
        print("\n".join(names(scan))) if cmd == "names" else check(scan)
    elif cmd in ("setup", "list", "one"):
        tf6.select(sys.argv[2])
        if cmd == "setup":
            setup()
        elif cmd == "list":
            print("\n".join(s[0] for s in samples()))
        else:
            one(sys.argv[3])
    else:
        sys.exit(__doc__)
