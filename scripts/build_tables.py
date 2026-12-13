#!/usr/bin/env python3
"""Build the derived tables from the per-residue minimum-distance matrices.

Input   one .npz per production run, written by recompute_contacts.py, holding the
        per-frame minimum distance from the ligand to each of the seven ATP-pocket
        residues under two atom selections (all atoms, heavy atoms only); plus the
        two deposited ranking tables, which supply the published values and the
        columns that are carried over rather than recomputed.

Output  seven CSV tables in $GYRB_TABLES.

Definitions used throughout, and set only here:
  contact_fraction(residue, cutoff) = frames whose minimum distance is at or below
      the cutoff, divided by all production frames. No frames are discarded.
  contact score = how many of the seven residues have a contact_fraction above the
      occupancy threshold. Exactly 0.50 does not count as retained.
  Reported setting is 0.40 nm and 50 % occupancy; the other eight combinations of
  cutoff and threshold form the sensitivity grid.

Inputs  $GYRB_MATRICES  matrices from recompute_contacts.py (default ./matrices)
        $GYRB_DEPOSIT   unpacked deposit (default ./deposit)
Outputs $GYRB_TABLES    CSV tables (default ./tables)
"""
import csv, glob, os, sys, statistics as st
import numpy as np

MAT  = os.environ.get("GYRB_MATRICES", "matrices")
DEP  = os.environ.get("GYRB_DEPOSIT", "deposit")
REFS = f"{DEP}/08_simulation/trajectories_50ns/refs"
OUT  = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("GYRB_TABLES", "tables")

KEY      = [48, 71, 74, 79, 99, 101, 166]
KEY_NAME = ["Glu48", "Asp71", "Arg74", "Asp79", "Gly99", "Lys101", "Thr166"]
LID      = {"Gly99", "Lys101"}
CUTS     = [0.35, 0.40, 0.45]        # nm
OCCS     = [0.40, 0.50, 0.60]
REPORTED_CUT, REPORTED_OCC = 0.40, 0.50


def load_matrices():
    """{(stage, compound, replicate): (times, allatom_nm, heavy_nm)}"""
    d = {}
    for f in sorted(glob.glob(f"{MAT}/*.npz")):
        stage, cid, rep = os.path.basename(f)[:-4].split("_")
        z = np.load(f)
        assert list(z["residues"]) == KEY, f"{f}: residue order differs"
        d[(int(stage.replace('ns', '')), int(cid), int(rep[1:]))] = (
            z["times_ps"], z["mindist_allatom_A"] / 10.0, z["mindist_heavy_A"] / 10.0)
    return d


def fractions(m, cut):
    """per-residue contact fraction at one cutoff, and the frame counts behind it"""
    within = (m <= cut + 1e-12).sum(axis=0)
    return within, m.shape[0]


def score(m, cut, occ, residues=None):
    keep = range(7) if residues is None else [i for i, n in enumerate(KEY_NAME) if n in residues]
    w, n = fractions(m, cut)
    return sum(1 for i in keep if w[i] / n > occ)


def lig_atom_counts():
    """heavy and all-atom ligand atom counts, read from the reference structures"""
    import MDAnalysis as mda
    out = {}
    for cid in range(1, 65):
        g = f"{REFS}/{cid:02d}/solute_ref.gro"
        if not os.path.exists(g):
            out[cid] = ("", ""); continue
        u = mda.Universe(g)
        out[cid] = (len(u.select_atoms("resname LIG MOL")),
                    len(u.select_atoms("(resname LIG MOL) and not name H*")))
    return out


def read_csv(p, enc="utf-8-sig"):
    with open(p, encoding=enc) as fh:
        return list(csv.DictReader(fh))


def main():
    os.makedirs(OUT, exist_ok=True)
    M = load_matrices()
    runs = sorted(M)
    stages = sorted({k[0] for k in runs})
    print(f"{len(runs)} runs, stages {stages}")

    # ---------- per-residue contact fractions, both selections ----------
    for sel, fname in ((1, "per_residue_contacts.csv"),
                       (2, "per_residue_contacts_heavy_atom.csv")):
        with open(f"{OUT}/{fname}", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["stage", "compound_no", "replicate", "residue", "cutoff_nm",
                        "frames_total", "frames_within_cutoff", "contact_fraction"])
            for stage, cid, rep in runs:
                m = M[(stage, cid, rep)][sel]
                for i, rname in enumerate(KEY_NAME):
                    for c in CUTS:
                        within = int((m[:, i] <= c + 1e-12).sum()); n = m.shape[0]
                        w.writerow([stage, cid, rep, rname, f"{c:.2f}", n, within,
                                    f"{within / n:.5f}"])

    # ---------- contact score of every run at the reported setting ----------
    cnt = lig_atom_counts()
    with open(f"{OUT}/contact_scores_per_run.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["stage", "compound_no", "replicate", "score_allatom", "score_heavy",
                    "n_lig_atoms_allatom", "n_lig_atoms_heavy", "frames_total"])
        for stage, cid, rep in runs:
            _, a, h = M[(stage, cid, rep)]
            w.writerow([stage, cid, rep,
                        score(a, REPORTED_CUT, REPORTED_OCC),
                        score(h, REPORTED_CUT, REPORTED_OCC),
                        cnt[cid][0], cnt[cid][1], a.shape[0]])

    # ---------- cutoff x occupancy grid, and the 5-residue variant ----------
    combos = [(c, o) for c in CUTS for o in OCCS]
    hdr = ["stage", "compound_no"]
    for c, o in combos:
        hdr += [f"score_7res_cut{c:.2f}_occ{int(o*100)}",
                f"score_5res_no_lid_cut{c:.2f}_occ{int(o*100)}"]
    comps = sorted({(s, c) for s, c, _ in runs})
    with open(f"{OUT}/sensitivity_cutoff_occupancy.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(hdr)
        for stage, cid in sorted(comps, key=lambda x: (-x[0], x[1])):
            reps = [r for s, c, r in runs if s == stage and c == cid]
            row = [stage, cid]
            for c, o in combos:
                for res in (None, set(KEY_NAME) - LID):
                    v = [score(M[(stage, cid, r)][1], c, o, res) for r in reps]
                    row.append(f"{st.mean(v):.2f}")
            w.writerow(row)

    # ---------- deposited tables, for the published columns ----------
    r50 = {int(x["No"]): x for x in read_csv(f"{DEP}/09_analysis/ranking_50ns_all64.csv")}
    # Force field is taken from compounds.csv, not from the ranking table: the ranking
    # table labels compounds 1, 11 and 40 GAFF2, while the deposited topologies for
    # those three carry the OpenFF residue name LIG. Checked for all 64 structures;
    # compounds.csv agrees with the topologies in every case.
    ffmap = {int(x["No"]): ("OpenFF" if "OpenFF" in x["ff_plan"] else "GAFF2")
             for x in read_csv(f"{DEP}/compounds.csv")}
    r100 = {int(x["No"]): x for x in read_csv(f"{DEP}/09_analysis/ranking_100ns_top7.csv")}
    NAMES = {5: "Princepin", 6: "Epicatechin gallate", 21: "Ellagic acid",
             25: "Isodemethylwedelolactone", 30: "Digalloyl-HHDP-glucoside",
             39: "Hesperetin 7-O-glucoside", 43: "1,2,6-Tri-O-galloyl-beta-D-glucose"}

    def mean_sd_reps(stage, cid):
        reps = sorted(r for s, c, r in runs if s == stage and c == cid)
        v = [score(M[(stage, cid, r)][1], REPORTED_CUT, REPORTED_OCC) for r in reps]
        return round(st.mean(v), 2), round(st.pstdev(v), 2), ";".join(map(str, v)), v

    def resfrac(stage, cid):
        """mean over replicates of the mean contact fraction over the seven residues
        at the reported cutoff -- the paper's secondary ranking criterion, recomputed"""
        reps = sorted(r for s, c, r in runs if s == stage and c == cid)
        out = []
        for r in reps:
            a = M[(stage, cid, r)][1]
            w, n = fractions(a, REPORTED_CUT)
            out.append(float(np.mean(w / n)))
        return round(st.mean(out), 4)

    def frac_pocket(stage, cid):
        """fraction of frames with the ligand within 0.45 nm of any of the seven residues,
        averaged over replicates -- the residency cutoff of the protocol"""
        reps = sorted(r for s, c, r in runs if s == stage and c == cid)
        out = []
        for r in reps:
            a = M[(stage, cid, r)][1]
            out.append(float((a.min(axis=1) <= 0.45 + 1e-12).mean()))
        return round(st.mean(out), 4)

    # ---------- 100 ns ranking (Table 4 of the paper) ----------
    t4 = []
    for cid in sorted({c for s, c, _ in runs if s == 100}):
        m, s, pr, _ = mean_sd_reps(100, cid)
        p = r100.get(cid, {})
        t4.append(dict(compound_no=cid, name=NAMES.get(cid, ""), contact_score_mean=f"{m:.2f}",
                       contact_score_sd=f"{s:.2f}", contact_score_per_rep=pr,
                       frac_in_pocket=f"{frac_pocket(100, cid):.4f}",
                       pocket_dist_mean_nm=p.get("pocket_dist_mean", ""),
                       prot_bb_rmsd_mean_nm=p.get("prot_bb_rmsd_mean", ""),
                       resfrac_recomputed=f"{resfrac(100, cid):.4f}",
                       rank_published=p.get("rank100", ""),
                       contact_score_published=p.get("native_contacts_mean", "")))
    t4.sort(key=lambda x: (-float(x["contact_score_mean"]), -float(x["resfrac_recomputed"])))
    with open(f"{OUT}/ranking_100ns.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["rank_recomputed"] + list(t4[0].keys()))
        w.writeheader()
        for i, x in enumerate(t4, 1):
            w.writerow({"rank_recomputed": i, **x})

    # ---------- 50 ns ranking, all 64 compounds (Figure 4 of the paper) ----------
    f4 = []
    for cid in sorted({c for s, c, _ in runs if s == 50}):
        m, s, pr, v = mean_sd_reps(50, cid)
        mu = st.mean(v)                      # unrounded, for the interval
        sd1 = st.stdev(v) if len(v) > 1 else 0.0
        hw = 4.303 * sd1 / len(v) ** 0.5
        p = r50.get(cid, {})
        pub = float(p["contacts_mean"]) if p.get("contacts_mean") else None
        f4.append(dict(compound_no=cid, ff=ffmap.get(cid, ""), HAC=p.get("HAC", ""),
                       vina=p.get("vina", ""), contact_score_mean=f"{m:.2f}",
                       contact_score_sd=f"{s:.2f}", contact_score_per_rep=pr,
                       ci95_low=f"{mu-hw:.2f}", ci95_high=f"{mu+hw:.2f}",
                       frac_in_pocket=f"{frac_pocket(50, cid):.4f}",
                       contact_score_published=f"{pub:.2f}" if pub is not None else "",
                       delta=f"{m-pub:+.2f}" if pub is not None else "",
                       resfrac_recomputed=f"{resfrac(50, cid):.4f}",
                       resfrac_published=p.get("resfrac_mean", "")))
    f4.sort(key=lambda x: (-float(x["contact_score_mean"]),
                           -float(x["resfrac_recomputed"])))
    with open(f"{OUT}/ranking_50ns.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["rank_recomputed"] + list(f4[0].keys()))
        w.writeheader()
        for i, x in enumerate(f4, 1):
            w.writerow({"rank_recomputed": i, **x})

    # ---------- published against recomputed, for the seven leads ----------
    with open(f"{OUT}/published_vs_recomputed.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["stage", "compound_no", "name", "published_mean", "published_sd",
                    "recomputed_mean", "recomputed_sd", "recomputed_per_rep",
                    "mean_unchanged", "frac_in_pocket_recomputed"])
        for stage in (50, 100):
            for cid in sorted(NAMES):
                m, s, pr, _ = mean_sd_reps(stage, cid)
                if stage == 50:
                    p = r50.get(cid, {}); pm = float(p["contacts_mean"])
                    ps = float(p["contacts_sem"]) * 3 ** 0.5       # SEM -> SD, n = 3
                else:
                    p = r100.get(cid, {}); pm = float(p["native_contacts_mean"])
                    ps = float(p["native_contacts_sd"])
                w.writerow([stage, cid, NAMES[cid], f"{pm:.2f}", f"{ps:.2f}", f"{m:.2f}",
                            f"{s:.2f}", pr, "yes" if abs(pm - m) < 0.005 else "no",
                            f"{frac_pocket(stage, cid):.4f}"])
    print(f"7 tables written to {OUT}")


if __name__ == "__main__":
    main()
