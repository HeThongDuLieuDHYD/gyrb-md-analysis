#!/usr/bin/env python3
"""Minimum distance from each ligand to each of the seven ATP-pocket residues,
per frame, for every deposited production run.

Reads one trajectory at a time out of the deposit archives and writes a compressed
matrix per run, so later work can change cutoffs without touching the trajectories
again. Both atom selections are stored: all atoms, and heavy atoms only.

Inputs  $GYRB_DEPOSIT   unpacked deposit (default ./deposit)
Outputs $GYRB_MATRICES  one .npz per run (default ./matrices)

Resumable: finished runs are recorded in _progress.json and skipped.
"""
import json, os, re, tarfile, tempfile, time, warnings
import numpy as np
warnings.filterwarnings("ignore")
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array

DEP  = os.environ.get("GYRB_DEPOSIT", "deposit") + "/08_simulation"
REFS = f"{DEP}/trajectories_50ns/refs"
MAT  = os.environ.get("GYRB_MATRICES", "matrices")
TMP = os.environ.get("XTC_TMP") or tempfile.mkdtemp(prefix="gyrb_xtc_")
os.makedirs(MAT, exist_ok=True)
os.makedirs(TMP, exist_ok=True)

KEY = [48, 71, 74, 79, 99, 101, 166]
LBL = {48: "Glu48", 71: "Asp71", 74: "Arg74", 79: "Asp79",
       99: "Gly99", 101: "Lys101", 166: "Thr166"}
LIG_ALL, LIG_HVY = "resname MOL LIG", "(resname MOL LIG) and not name H*"
RES_ALL, RES_HVY = "protein and resid {r}", "(protein and resid {r}) and not name H*"
SELS = {"allatom": (LIG_ALL, RES_ALL), "heavy": (LIG_HVY, RES_HVY)}

TARS = [("50ns", f"{DEP}/trajectories_50ns/traj2x.tar"),
        ("50ns", f"{DEP}/trajectories_50ns/traj4x.tar"),
        ("100ns", f"{DEP}/trajectories_100ns/deposit_p1.tar"),
        ("100ns", f"{DEP}/trajectories_100ns/deposit_p2.tar"),
        ("100ns", f"{DEP}/trajectories_100ns/deposit_p3.tar")]

pat_xtc = re.compile(r"built/(\d+)/prod_r(\d)\.xtc$")
state_path = f"{MAT}/_progress.json"
done = json.load(open(state_path)) if os.path.exists(state_path) else {}


def analyse(cid, xtc):
    """Return {sel: mind matrix} plus frame times, from a single trajectory pass."""
    u = mda.Universe(f"{REFS}/{cid}/solute_ref.gro", xtc)
    packs = {}
    for sel, (ligsel, protsel) in SELS.items():
        lig = u.select_atoms(ligsel)
        groups = [u.select_atoms(protsel.format(r=r)) for r in KEY]
        if len(lig) == 0 or min(len(g) for g in groups) == 0:
            raise RuntimeError(f"empty selection for {sel}: lig={len(lig)} "
                               f"groups={[len(g) for g in groups]}")
        pocket = sum(groups[1:], groups[0])
        bounds = np.cumsum([0] + [len(g) for g in groups])
        packs[sel] = [lig, pocket, bounds, None, len(lig), len(pocket)]
    n = len(u.trajectory)
    for sel in packs:
        packs[sel][3] = np.empty((n, len(KEY)), dtype=np.float32)
    times = np.empty(n, dtype=np.float64)
    for i, ts in enumerate(u.trajectory):
        times[i] = ts.time
        for sel, p in packs.items():
            d = distance_array(p[0].positions, p[1].positions, box=ts.dimensions)
            p[3][i] = np.minimum.reduceat(d.min(axis=0), p[2][:-1])
    return packs, times, n


t_start = time.time()
nrun = 0
for stage, tar_path in TARS:
    with tarfile.open(tar_path, "r|") as tf:
        for m in tf:
            mx = pat_xtc.search(m.name) if m.isfile() else None
            if not mx:
                continue
            cid, rep = f"{int(mx.group(1)):02d}", int(mx.group(2))
            key = f"{stage}/{cid}/r{rep}"
            npz = f"{MAT}/{stage}_{cid}_r{rep}.npz"
            if key in done and os.path.exists(npz):
                continue
            xtc = os.path.join(TMP, f"{stage}_{cid}_r{rep}.xtc")
            with tf.extractfile(m) as src, open(xtc, "wb") as f:
                while chunk := src.read(1 << 24):
                    f.write(chunk)
            t0 = time.time()
            try:
                packs, times, n = analyse(cid, xtc)
            except Exception as e:
                print(f"FAIL {key}: {e!r}", flush=True)
                os.remove(xtc)
                done[key] = {"error": repr(e)}
                json.dump(done, open(state_path, "w"), indent=1)
                continue
            np.savez_compressed(npz, times_ps=times, residues=np.array(KEY),
                                **{f"mindist_{s}_A": packs[s][3] for s in packs})
            rec = {"n_frames": int(n), "t0_ps": float(times[0]),
                   "t_end_ps": float(times[-1])}
            for sel, p in packs.items():
                mind = p[3]
                rec[f"{sel}_n_lig_atoms"], rec[f"{sel}_n_pocket_atoms"] = p[4], p[5]
                # occupancy at the reported cutoff only, as a progress check;
                # the full cutoff sweep is done from the matrices downstream.
                frac = (mind <= 4.0).sum(axis=0) / n
                rec[f"{sel}_score_040"] = int((frac > 0.5).sum())
                rec[f"{sel}_frac_040"] = {LBL[r]: round(float(frac[j]), 4)
                                          for j, r in enumerate(KEY)}
            done[key] = rec
            json.dump(done, open(state_path, "w"), indent=1)
            for p in (xtc, xtc + ".offsets.npz",
                      os.path.join(TMP, "." + os.path.basename(xtc) + "_offsets.npz"),
                      os.path.join(TMP, "." + os.path.basename(xtc) + "_offsets.lock")):
                if os.path.exists(p):
                    os.remove(p)
            nrun += 1
            print(f"[{stage}] {cid} r{rep} frames={n} score_all={rec['allatom_score_040']} "
                  f"score_heavy={rec['heavy_score_040']} {time.time()-t0:.0f}s "
                  f"(run {nrun}, elapsed {(time.time()-t_start)/60:.1f}m)", flush=True)

print(f"{nrun} run(s) written to {MAT}")
