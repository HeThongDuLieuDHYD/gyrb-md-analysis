# gyrb-md-analysis

Analysis code and derived tables for the molecular-dynamics part of the *Helicobacter
pylori* GyrB ATPase virtual-screening study.

The trajectories themselves are not here. They are deposited on Zenodo; this repository
holds only the code that reads them and the tables that code produces, so that every
number in the contact analysis can be traced from a trajectory to a figure.

| Zenodo record | Contents |
|---|---|
| [10.5281/zenodo.21817183](https://doi.org/10.5281/zenodo.21817183) | screening dataset |
| [10.5281/zenodo.21817193](https://doi.org/10.5281/zenodo.21817193) | simulation dataset (trajectories, topologies, mdp files) |

Both links are concept DOIs and resolve to the latest version of the record.

## What is in here

```
scripts/   the analysis, in the order it runs
tables/    its output, one CSV per table
logs/      the 64 launch logs the run log is built from
```

### scripts

| Script | Reads | Writes |
|---|---|---|
| `recompute_contacts.py` | the deposited trajectories, one at a time out of the tar archives | one `.npz` per production run: per-frame minimum distance from the ligand to each of the seven ATP-pocket residues, under two atom selections |
| `build_tables.py` | those matrices | the seven contact tables |
| `build_runlog.py` | the deposit archives and `logs/prod_seeds/` | `run_log.csv` |
| `convergence_and_variance.py` | those matrices | `convergence_per_run.csv`, `replicate_variance.csv` |
| `verify_tables.py` | `tables/` | nothing; prints one line per consistency check |
| `ramachandran.py` | a PDB file and the six Top8000 contour tables beside it | nothing; prints the favoured / allowed / outlier counts for the residue range given |

`ramachandran.py` stands apart from the pipeline above: it takes no environment
variables and reads no deposit. It classifies backbone geometry against the Top8000
reference contours under the MolProbity criteria (favoured at a reference density of at
least 0.02; allowed at 0.0005 general, 0.0010 glycine/proline/Ile-Val/pre-proline, 0.0020
cis-proline), using the six `rama8000-*.data` tables that sit beside it. It is the script
behind the receptor-geometry figures quoted in the Methods. Run it as
`python3 scripts/ramachandran.py <file.pdb> <chain> <first> <last>`; on the AlphaFold
model AF-P55992-F1 version 6, chain A, residues 1 to 232, it scores 231 residues and
reports 97.84 % favoured, 2.16 % allowed and no outliers. The MolProbity web service
itself is not used.

`recompute_contacts.py` is the only script that touches a trajectory. It streams each
`.xtc` out of the archive, writes the distance matrix and deletes the extracted copy, so
it needs no unpacked copy of the 17 GB dataset and can be interrupted and resumed. The
matrices are 58 MB in total and every cutoff used downstream is derived from them, so
the trajectories are read exactly once.

### tables

| Table | Rows | What it is |
|---|---|---|
| `per_residue_contacts.csv` | 4,473 | contact fraction of each of the seven residues, per run, at three cutoffs, all-atom selection |
| `per_residue_contacts_heavy_atom.csv` | 4,473 | the same under the heavy-atom selection |
| `contact_scores_per_run.csv` | 213 | contact score of every run at 0.40 nm, both selections side by side |
| `sensitivity_cutoff_occupancy.csv` | 71 | contact score at all nine combinations of cutoff and occupancy threshold, over the seven residues and over the five left after dropping the Gly99/Lys101 lid |
| `ranking_50ns.csv` | 64 | the 50 ns ranking, with published values and 95 % intervals alongside |
| `ranking_100ns.csv` | 7 | the 100 ns ranking |
| `published_vs_recomputed.csv` | 14 | published against recomputed contact score for the seven leads, both stages |
| `run_log.csv` | 213 | one row per production run: start, end, wall time, length, completion, restart status, random seed |
| `convergence_per_run.csv` | 213 | equilibration point, autocorrelation time, effective sample size, block-averaged standard errors |
| `replicate_variance.csv` | 71 | between- against within-replicate variance, per compound and stage |

### Where these tables appear in the paper

| Table | What it is used for |
|---|---|
| `per_residue_contacts.csv` | Figure 4b, filtered to 50 ns and 0.40 nm with the three replicates pooled, and Figure 5f, filtered to 100 ns and kept per replicate |
| `per_residue_contacts_heavy_atom.csv` | the atom-selection sensitivity check described in Methods |
| `contact_scores_per_run.csv` | the per-run contact scores behind Figure 4 and Table 4 |
| `sensitivity_cutoff_occupancy.csv` | the cutoff and occupancy grid, Supplementary Table S6 |
| `ranking_50ns.csv` | the 50 ns ranking in Figure 4 and the confidence intervals quoted in the Discussion |
| `ranking_100ns.csv` | Table 4 |
| `published_vs_recomputed.csv` | the recomputation statement in Methods and the matching point of the response to reviewers |
| `run_log.csv` | the per-run supplementary table: start, end, wall time, completed length, restarts and seeds |
| `convergence_per_run.csv`, `replicate_variance.csv` | the convergence and replicate-variance statements in Methods |

## Definitions

Set in `build_tables.py` and nowhere else.

- **Distance.** For each frame, the minimum over all ligand-atom/residue-atom pairs,
  with the minimum-image convention taken from that frame's own box. Not a
  centre-of-mass distance.
- **Residues.** 48, 71, 74, 79, 99, 101 and 166 of the 1–232 truncated ATPase
  construct: Glu48, Asp71, Arg74, Asp79, Gly99, Lys101, Thr166.
- **Ligand.** `resname MOL LIG`. The residue name is `MOL` under GAFF2 and `LIG` under
  OpenFF, so both are matched.
- **Frames.** Every frame of the deposited trajectory, 5,001 at 50 ns and 10,001 at
  100 ns on the 10 ps deposition stride. None skipped, no equilibration window removed.
- **contact_fraction** = frames at or within the cutoff / all frames.
- **Contact score** = how many of the seven residues have a contact_fraction above the
  occupancy threshold. Exactly 0.50 does not count as retained.
- **Reported setting** = 0.40 nm cutoff, 50 % occupancy. The other eight combinations
  form the sensitivity grid.

## Reproducing the tables

Requires Python 3 with NumPy, MDAnalysis and, for the ANOVA p-values, SciPy. The
reference structures are read with MDAnalysis; the deposited `.tpr` files are GROMACS
2026 (tpx 138), which MDAnalysis cannot parse, so `solute_ref.gro` is used as the
topology instead. Atom counts were checked against the deposited `.itp` files and agree.

```sh
# 1. unpack the simulation record from Zenodo next to this repository
export GYRB_DEPOSIT=/path/to/gyrB_ATPase_MD_dataset
export GYRB_MATRICES=./matrices
export GYRB_TABLES=./tables

# 2. read the trajectories once (hours; resumable)
python3 scripts/recompute_contacts.py

# 3. everything else runs from the matrices (minutes)
python3 scripts/build_tables.py
python3 scripts/convergence_and_variance.py
GYRB_SEEDLOGS=logs/prod_seeds python3 scripts/build_runlog.py

# 4. check the result
python3 scripts/verify_tables.py
```

Every script takes its paths from those four environment variables and defaults to
`./deposit`, `./matrices`, `./tables` and `./logs/prod_seeds`. Step 3 reproduces the
committed tables byte for byte.

## Things to know before using these numbers

**These are recomputed values, not the published ones.** The script that produced the
contact scores in the original analysis was not kept. Recomputation reproduces 106 of
the 192 runs at 50 ns and 14 of the 21 at 100 ns exactly. The disagreements are small —
65 runs differ by one contact on a 0–7 scale, 19 by two and 2 by three, in both
directions — and no compound's mean moves by as much as 2, but the two sets of numbers
are not identical. `published_vs_recomputed.csv` puts them side by side. The
recomputation itself is deterministic: a second pass reproduces the first on all 213
runs.

**The atom selection of the original analysis could not be confirmed.** The recomputed
numbers that reproduce the published analysis use all atoms, hydrogens included. The
original `gmx mindist` command is recoverable from the headers of the deposited `.xvg`
files, but the index file holding its atom selection is not in the deposit. Recomputing
the whole-pocket distance over the seven residues under all four ligand/protein
all-atom and heavy-atom combinations reproduces none of the deposited series, so that
index group was a different and evidently broader residue set. This affects only the
legacy pocket-distance column carried over into `ranking_100ns.csv`; it does not touch
the per-residue tables, which are defined by the seven residues directly. Both atom
selections are supplied, and the choice is not cosmetic: across the 213 runs the contact
score is unchanged in 107 and lower under the heavy-atom selection in the other 106.

**At three replicates the contact score does not support a strict ordering.** With 95 %
intervals on 2 degrees of freedom, only two of the top seven separate from rank 8, and
33 compounds fall in a band indistinguishable from it. `ranking_50ns.csv` carries the
interval for every compound.

**The threshold sensitivity is not flat.** Across the nine combinations of cutoff and
occupancy threshold, the top seven at 50 ns overlaps the published lead set by four to
six of seven on the seven-residue score, and by one to five once Gly99 and Lys101 are
dropped. Scores are means over three replicates and tie heavily at rank 7, so each
overlap is a range over the selections the ties allow, not a single number. The leading
group's membership moves with the threshold.

## Licence

MIT, see [LICENSE](LICENSE).
