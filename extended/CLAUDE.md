# extended/ (local branch `extended`, worktree ../toponium_study_ext)

Local only: the branch `extended` is never merged into master and never pushed (a local pre-push hook in the main
checkout's .git/hooks refuses it; branch.extended.pushRemote = no_push). Nothing in the public repo changes: tracked
files outside extended/ (toponium.py, 6_tfactors.py, .gitignore, ...) are not edited, not even on this branch; they
are imported read only (topo_ext.load_stage).

Goal (user, 2026-11-27): reproduce independently what M. Yanez Reyes built on the open items of the Baer-Barger review
(his note v2): NNLO fixed-order subtraction, P wave, potential beyond one loop + uncertainty budget, his NLO hard x soft
factor eps_H; and the width study asked by the professor (fixed Gamma(170) in G only and everywhere, NLO width of Chen
et al., running Gamma(E,p)). Plan: ~/.claude/plans/shimmying-tumbling-phoenix-of-c924e06c-076c-4969-8afa-c13a953c2672.md.

One library topo_ext.py (new solver: l = 0, 1, any width model, Born series on the same matrices) + numbered stages,
equation-mapped style as the parent study. Run from this folder: `uv run python <stage>.py` (uv project of the parent).
Results in extended/results/<stage>/; event npz outside the repo (../output/ext_<run>/). HPCC: rsync this folder to
/mnt/home/filippo3/MG5_aMC_v2_9_27/toponium_study_ext/; the user runs every cluster command.
