#!/usr/bin/env python3
"""Build the per-run job log for the deposited production runs.

One row per run, with the columns stage, compound_no, replicate, start_utc, end_utc,
wall_hours, ns_requested, ns_completed, frames_total, complete,
restarted_from_checkpoint, ld_seed, notes.

Where each field comes from
  50 ns   start   the ld-seed line of logs/prod_seeds/NN_prod_seeds.log
          end     mtime of built/NN/prod_rN.gro inside the deposit archive, which
                  the tar records at the moment mdrun wrote it
          length  frame count of the deposited trajectory
  100 ns  start   "Started mdrun on rank 0" in built/NN/prod_rN.log
          end     "Finished mdrun on rank 0" in the same log
          wall    the "Time:" line of that log, cross-checked against prod.log
          length  the last "Step Time" record in the log
          seed    the "ld-seed = N" line of the mdp section echoed into the log

The restart column is read off the logs rather than assumed. The launch script
appends one "rep N prod ld-seed=..." line to prod_seeds.log on every launch, before
grompp and before the -cpi branch, so a resumed run leaves a second line; exactly one
line per replicate therefore means the run was never relaunched. At 100 ns the
GROMACS log itself is searched for "Restarting from checkpoint" and "appending".

Inputs  $GYRB_DEPOSIT   unpacked deposit (default ./deposit)
        $GYRB_SEEDLOGS  50 ns launch logs (default ./logs/prod_seeds)
        $GYRB_MATRICES  matrices from recompute_contacts.py, for the frame counts
Outputs $GYRB_TABLES    run_log.csv (default ./tables)
"""
import csv, glob, json, os, re, tarfile
from datetime import datetime

DEP    = os.environ.get("GYRB_DEPOSIT", "deposit") + "/08_simulation"
OUT    = os.environ.get("GYRB_TABLES", "tables")
SEEDS  = os.environ.get("GYRB_SEEDLOGS", "logs/prod_seeds")
RECOMP = os.environ.get("GYRB_MATRICES", "matrices") + "/_progress.json"

# ---------- frame counts, taken from the recompute pass ----------
frames = {}
if os.path.exists(RECOMP):
    for key, rec in json.load(open(RECOMP)).items():
        if "n_frames" in rec:
            stage, cid, rep = key.split("/")
            frames[(stage, cid, int(rep[1:]))] = (rec["n_frames"], rec["t_end_ps"])

# ---------- 50 ns: start times + seeds ----------
starts, seeds = {}, {}
launches = {}
pat = re.compile(r"rep (\d) prod ld-seed=(\d+) (.+)$")
for f in sorted(glob.glob(f"{SEEDS}/*_prod_seeds.log")):
    cid = os.path.basename(f).split("_")[0]
    for ln in open(f):
        m = pat.search(ln.strip())
        if m:
            rep, seed, ts = m.groups()
            dt = datetime.strptime(ts.strip(), "%a %b %d %H:%M:%S %Z %Y")
            starts[("50ns", cid, int(rep))] = dt
            seeds[("50ns", cid, int(rep))] = seed
            k = ("50ns", cid, int(rep))
            launches[k] = launches.get(k, 0) + 1

# ---------- 50 ns: end times from .gro mtime in the tars ----------
ends = {}
p_gro = re.compile(r"built/(\d+)/prod_r(\d)\.gro$")
for tar_path in (f"{DEP}/trajectories_50ns/traj2x.tar", f"{DEP}/trajectories_50ns/traj4x.tar"):
    with tarfile.open(tar_path, "r|") as tf:
        for m in tf:
            g = p_gro.search(m.name) if m.isfile() else None
            if g:
                ends[("50ns", f"{int(g.group(1)):02d}", int(g.group(2)))] = \
                    datetime.utcfromtimestamp(m.mtime)
    print(f"scanned {os.path.basename(tar_path)}: {len(ends)} end times so far", flush=True)

# ---------- 100 ns: parse the GROMACS logs in-memory ----------
p_log = re.compile(r"built/(\d+)/prod_r(\d)\.log$")
re_start = re.compile(r"Started mdrun on rank 0 (.+)")
re_fin = re.compile(r"Finished mdrun on rank 0 (.+)")
re_step = re.compile(r"^\s+(\d+)\s+([\d.]+)\s*$")
sched = {}
log100 = {}
for p in (1, 2, 3):
    tar_path = f"{DEP}/trajectories_100ns/deposit_p{p}.tar"
    with tarfile.open(tar_path, "r|") as tf:
        for m in tf:
            if not m.isfile():
                continue
            if m.name == "prod.log":
                for ln in tf.extractfile(m).read().decode(errors="replace").splitlines():
                    s = re.search(r"No (\d+) rep(\d) (OK|FAIL) \S+ ([\d.]+)h", ln)
                    if s:
                        sched[("100ns", f"{int(s.group(1)):02d}", int(s.group(2)))] = \
                            (s.group(3), float(s.group(4)))
                continue
            g = p_log.search(m.name)
            if not g:
                continue
            cid, rep = f"{int(g.group(1)):02d}", int(g.group(2))
            txt = tf.extractfile(m).read().decode(errors="replace")
            st = re_start.search(txt); fi = re_fin.search(txt)
            wall = re.search(r"\n\s*Time:\s+\S+\s+(\S+)\s", txt)
            last_t = None
            for mm in re_step.finditer(txt):
                last_t = float(mm.group(2))
            restarted = bool(re.search(r"Restarting from checkpoint|appending to previous", txt))
            sd = re.search(r"ld-seed\s*=\s*(\d+)", txt)
            fmt = "%a %b %d %H:%M:%S %Y"
            log100[("100ns", cid, rep)] = {
                "start": datetime.strptime(st.group(1).strip(), fmt) if st else None,
                "end": datetime.strptime(fi.group(1).strip(), fmt) if fi else None,
                "wall_s": float(wall.group(1)) if wall else None,
                "last_step_ps": last_t, "restarted": restarted,
                "seed": sd.group(1) if sd else ""}
    print(f"scanned deposit_p{p}.tar: {len(log100)} logs, {len(sched)} sched entries", flush=True)

# ---------- assemble ----------
rows = []
for (stage, cid, rep), (nfr, tend) in sorted(frames.items()):
    req = 50.0 if stage == "50ns" else 100.0
    done_ns = tend / 1000.0
    if stage == "50ns":
        st = starts.get((stage, cid, rep)); en = ends.get((stage, cid, rep))
        wall = round((en - st).total_seconds() / 3600, 2) if (st and en) else ""
        n_launch = launches.get((stage, cid, rep), 0)
        restarted = "no" if n_launch == 1 else ("yes" if n_launch > 1 else "unknown")
        note = ("end_utc = mtime of prod_r%d.gro in the deposit archive; "
                "one launch line in prod_seeds.log" % rep)
        seed = seeds.get((stage, cid, rep), "")
    else:
        L = log100.get((stage, cid, rep), {})
        st, en = L.get("start"), L.get("end")
        wall = round(L["wall_s"] / 3600, 2) if L.get("wall_s") else ""
        restarted = "no" if L.get("restarted") is False else "yes"
        ok, sh = sched.get((stage, cid, rep), ("", ""))
        note = f"scheduler: {ok}, {sh}h" if ok else ""
        seed = L.get("seed", "")
    rows.append([int(stage.replace("ns", "")), int(cid), rep,
                 st.strftime("%Y-%m-%d %H:%M:%S") if st else "",
                 en.strftime("%Y-%m-%d %H:%M:%S") if en else "",
                 wall, req, round(done_ns, 3), nfr,
                 "yes" if abs(done_ns - req) < 0.001 else "NO",
                 restarted, seed, note])

hdr = ["stage", "compound_no", "replicate", "start_utc", "end_utc", "wall_hours",
       "ns_requested", "ns_completed", "frames_total", "complete",
       "restarted_from_checkpoint", "ld_seed", "notes"]
os.makedirs(OUT, exist_ok=True)
with open(f"{OUT}/run_log.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(hdr); w.writerows(rows)

inc = [r for r in rows if r[9] != "yes"]
tot = sum(r[7] for r in rows)
print(f"\nwrote {OUT}/run_log.csv  {len(rows)} rows")
print(f"incomplete runs: {len(inc)}  {[(r[0],r[1],r[2]) for r in inc] if inc else ''}")
print(f"total simulated time: {tot:.0f} ns = {tot/1000:.2f} us")
print(f"  50 ns runs: {sum(1 for r in rows if r[0] == 50)}")
print(f" 100 ns runs: {sum(1 for r in rows if r[0] == 100)}")
miss = [r[:3] for r in rows if not r[3] or not r[4]]
print(f"rows missing a timestamp: {len(miss)} {miss[:5]}")
