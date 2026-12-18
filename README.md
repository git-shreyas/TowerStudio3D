# TowerStudio3D: code and results for the wind-collapse study of a bolted lattice tower

This archive holds the code, input and results behind the paper

> Shreyas A V, M B Ananthayya, P K Umesha. *Nonlinear characterization of bolted-joint slip in the wind collapse of a steel lattice transmission tower.* Manuscript, 2026.

Every number, table and figure of the paper comes from the files here. Version 1.1.0 adds, in `paper1/v2`, the numbers, tables and figures of the revised paper prepared for *Results in Engineering*, all computed from the same saved collapse analyses.

Archived on Zenodo: version 1.1.0, [doi:10.5281/zenodo.25379653](https://doi.org/10.5281/zenodo.25379653); version 1.0.0, [doi:10.5281/zenodo.25371716](https://doi.org/10.5281/zenodo.25371716); all versions, [doi:10.5281/zenodo.25371715](https://doi.org/10.5281/zenodo.25371715).

## Contents

| Folder | What it holds |
|---|---|
| `TowerStudio3D/` | The 62 files of the TowerStudio3D package that the study uses (version 1.1.0 adds `ts_design_forces.m`, `ts_code_check.m` and `ts_autosize.m`, for the IS 802 check of the study tower). They build the 33 m tower and its loads, run the bar model and the advanced finite-element model: co-rotational fibre beams with eccentric ends, bolt-group connectors with friction, hole clearance and bearing, and the collapse analysis with a dynamic check at every peak of the static path. The input of the study tower is `ts_default_spec.m`. |
| `octave_shims/` | Four MATLAB functions that Octave lacks or treats differently (`round(x, n)`, `table`, `cell2table`, `sortrows` for those tables). The scripts add this folder only when they run in Octave. |
| `paper1/p1_case.m` | One collapse analysis, `CASE` = 1 to 29 (the cases of the paper's case table). |
| `paper1/run_all.sh` | Runs all 29 cases with Octave. |
| `paper1/p1_extra.m` | Model sizes, the verification benchmarks of the finite-element model and the design check quoted in the paper. |
| `paper1/p1_matlab_check.m` | The repeat of cases 1, 12, 13, 14 and 15 in MATLAB, with the values it printed. |
| `paper1/tab_p1.py`, `paper1/fig_p1.py` | Write the paper's tables (`tables/`) and figures (`figures/`) from the saved results. `fig_summary.pdf` is an overview that is not in the paper. |
| `paper1/fig_flow_p1.tex` | The flowchart of the solution procedure (LaTeX, TikZ). |
| `paper1/out/` | The saved results: `caseNN.mat` (push-over path, dynamic checks, member table, deformed shape and connector slip at the peak) and a one-line summary `caseNN.txt`. |
| `paper1/out_extra/` | The results and printout of `p1_extra.m`. |
| `paper1/v2/` | Version 1.1.0, the revised paper: `p1v2_post.m` (bracing forces by face, bolt-group forces, connector statistics and other numbers taken from the saved runs), `p1v2_grav.m` (gravity-only state of a case, to split the leg force), `p1v2_bar_fine.m` (the two bar-model push-overs in 2 mm steps), `p1v2_is802.m` (IS 802 check and sizing of the study tower), `p1v2_tables.py` and `fig_p1v2.py` (the new tables and the redrawn figures), `run_v2.sh` (all of them in order), and their results in `out/`, `tables/` and `figures/`. |

The graphical application and the other modules of TowerStudio3D are not part of this release.

## Requirements

- GNU Octave 10.3 (used for all results) or MATLAB (R2026b was used for the repeat).
- Python 3 with NumPy, SciPy and Matplotlib for the tables and figures.
- A LaTeX installation with TikZ for the flowchart.

## Reproducing the results

All commands run from the `paper1` folder.

One case, for example case 13 (slip at both ends of each bolted member):

```sh
CASE=13 OUTDIR=out octave-cli -q p1_case.m
```

All 29 cases, four at a time (set `JOBS` and, if needed, `OCTAVE` to the Octave command):

```sh
JOBS=4 sh run_all.sh
```

The cases took from 1 s (bar model) to 54 min (finite-element model with a buckling-mode imperfection of both signs) each on one core of an Apple laptop, about 10 h in all. `QUICK=1` runs a short version of a case (2 elements per member, 15 steps, no dynamic check) to test the set-up; its numbers are not those of the paper.

Model sizes, verification benchmarks and the design check:

```sh
octave-cli -q p1_extra.m
```

Tables and figures from the saved results:

```sh
python3 tab_p1.py
python3 fig_p1.py
```

Revised paper (version 1.1.0), from the `paper1/v2` folder, after the 29 cases (it reads `../out`):

```sh
sh run_v2.sh
```

It took about 3 min with four Octave processes. Set `OCTAVE` and `PYTHON` if the commands are not `octave-cli` and `python3`. The case table of the revised paper is the table of `tab_p1.py` with three changes: the bar-model rows give the collapse factors of the 2 mm steps (`out/barfine.txt`), the slip effect of cases 17 and 18 is taken against the rigid model with the same mesh (`out/p1v2_post.txt`, part I), and the clearance cases are labelled by their free travel per connector (half the clearance of the input).

Repeat in MATLAB: run `p1_matlab_check.m` from the `paper1` folder.

The scripts run with one thread per process in the study (`OMP_NUM_THREADS=1`), as `run_all.sh` sets.

## Checks of this archive

From a fresh copy of this archive, on 18 December 2026:

- `tab_p1.py` wrote both tables byte for byte as in the paper, and `fig_p1.py` wrote the four figures as in the paper apart from the creation date stored in each PDF.
- Case 16 (bar model) gave the saved summary line apart from the run time.
- Cases 2 and 17 (finite-element model with 4 elements per member, rigid joints and slip at both ends) were run again in full. Their summary lines were the same apart from run times, and the push-over path of case 2 agreed with the saved one to 2e-12 in the load factor. One printed value differed: in the dynamic check after collapse had been confirmed, the tower of case 2 ran away by 9129 mm in 1.43 s instead of the saved 9166 mm. That is motion after the collapse, where round-off grows quickly; the paper does not use it.
- `p1_extra.m` printed the same values apart from run times and one benchmark error at round-off level (3.87121e-11 against 3.87116e-11).

For version 1.1.0, from a fresh copy on 18 December 2026, `run_v2.sh` took 2 min 53 s. Every text result in `paper1/v2/out` (17 gravity states, the bar-model events, the post-processing printout and the IS 802 check) and the three tables were written byte for byte as saved, the saved arrays agreed exactly, and the three figures were the same apart from the creation date stored in each PDF.

## Licence and citation

MIT licence (see `LICENSE`). If you use this code, please cite the paper above; `CITATION.cff` gives the details.
