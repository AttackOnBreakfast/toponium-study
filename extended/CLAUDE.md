# extended/

Part of the public repo `AttackOnBreakfast/toponium-study` since 2026-11-30 (merged into master from the branch
`extended`). The study's files outside extended/ (toponium.py, 6_tfactors.py, ...) are imported read only
(topo_ext.load_stage, study_file): extended/ never changes their behaviour.

Goal: reproduce independently the work beyond LO in M. Yanez Reyes' internal note v2. This covers the NNLO fixed-order
subtraction, the P wave, the potential beyond one loop with its uncertainty budget, and the NLO hard × soft factor
eps_H. It also holds the width study the professor asked for: fixed Gamma(170) in G only and everywhere, the NLO width
of Chen et al., and a running Gamma(E,p). README.md has the answers and the map of results; COMPARISON.md maps the
note's entries to our files.

**The repo is public: never commit the note's numbers.** That means its K′ values, budget percentages and JSON data.
COMPARISON.md names the entries only.

One library, topo_ext.py: a new solver for l = 0, 1 with any width model and the Born series on the same matrices.
Around it are numbered stages, in the equation-mapped style of the parent study, and check_results.py.
- Run from this folder: `uv run python <stage>.py` (the uv project of the parent).
- Results go to extended/results/<stage>/. Factor tables (results/**/tables/) are gitignored.
- Event npz live outside the repo, in ../../output/ext_<run>/.
- After new results, run check_results.py: everything must PASS before a commit.

HPCC: the user copies this folder to the cluster by rsync and runs every cluster command. Only /mnt/home/filippo3 and
/mnt/scratch/filippo3 may be touched there. The hpcc/ scripts find their own folder (submit: `dirname $0`; slurm:
$SLURM_SUBMIT_DIR).
