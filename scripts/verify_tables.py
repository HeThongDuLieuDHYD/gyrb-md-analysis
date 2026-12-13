#!/usr/bin/env python3
"""Self-consistency checks on the tables in $GYRB_TABLES.

Everything here is checked against the files themselves: the column format of the
per-residue table, its internal arithmetic, monotonicity in the cutoff, heavy-atom
against all-atom ordering, agreement between the per-residue table and every table
derived from it, the run log against its own timestamps, and the key format shared
by all files.

No network, no GPU, no trajectory reading. Prints one line per check and exits
non-zero if any of them fails.

Inputs  $GYRB_TABLES  CSV tables (default ./tables)
"""
import collections
import csv
import datetime
import math
import os
import statistics
import sys

D = os.environ.get("GYRB_TABLES", "tables")
KEY = ["Glu48", "Asp71", "Arg74", "Asp79", "Gly99", "Lys101", "Thr166"]
HEADER_25 = ("stage,compound_no,replicate,residue,cutoff_nm,"
             "frames_total,frames_within_cutoff,contact_fraction")
FAILED = []


def rd(f):
    with open(os.path.join(D, f), encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def ok(cond, msg):
    print(("  OK   " if cond else "  FAIL ") + msg)
    if not cond:
        FAILED.append(msg)


def section(n, title):
    print("\n" + "=" * 72)
    print(f"{n}) {title}")


# ---------------------------------------------------------------- per-residue tables
section(1, "per_residue_contacts.csv, per_residue_contacts_heavy_atom.csv")
hdr = open(os.path.join(D, "per_residue_contacts.csv"),
           encoding="utf-8-sig").readline().strip()
ok(hdr == HEADER_25, "header is the requested column order")

for f in ("per_residue_contacts.csv", "per_residue_contacts_heavy_atom.csv"):
    r = rd(f)
    print(f"\n-- {f}: {len(r)} rows")
    ok(len(r) == 4473, "4473 rows")
    ok(sorted({x["stage"] for x in r}) == ["100", "50"], "stage is 50 or 100, no unit")
    cn = {x["compound_no"] for x in r}
    ok(all(c.isdigit() and not c.startswith("0") for c in cn),
       "compound_no is a plain integer, not zero-padded")
    ok(sorted(int(c) for c in cn) == list(range(1, 65)), "compounds 1 to 64 all present")
    ok(sorted({x["replicate"] for x in r}) == ["1", "2", "3"], "replicates 1, 2, 3")
    ok(sorted({x["residue"] for x in r}) == sorted(KEY), "the seven pocket residues")
    ok(sorted({x["cutoff_nm"] for x in r}) == ["0.35", "0.40", "0.45"], "three cutoffs")
    ok(sorted({x["frames_total"] for x in r}) == ["10001", "5001"],
       "frame counts are 5001 or 10001")
    bad = [x for x in r if int(x["frames_within_cutoff"]) > int(x["frames_total"])]
    ok(not bad, "frames_within_cutoff never exceeds frames_total")
    bad = [x for x in r if len(x["contact_fraction"].split(".")[1]) != 5]
    ok(not bad, "contact_fraction carries five decimals")
    bad = [x for x in r
           if abs(float(x["contact_fraction"])
                  - int(x["frames_within_cutoff"]) / int(x["frames_total"])) > 6e-6]
    ok(not bad, f"contact_fraction equals within / total ({len(bad)} off)")
    bad = [x for x in r if (x["stage"] == "50") != (x["frames_total"] == "5001")]
    ok(not bad, "stage and frame count agree")

    g = collections.defaultdict(dict)
    for x in r:
        g[(x["stage"], x["compound_no"], x["replicate"],
           x["residue"])][x["cutoff_nm"]] = float(x["contact_fraction"])
    nm = [k for k, v in g.items() if not v["0.35"] <= v["0.40"] <= v["0.45"] + 1e-9]
    ok(not nm, f"contact_fraction rises with the cutoff ({len(nm)} violations)")
    ok(len(g) == 4473 // 3, "1491 run-residue combinations")
    c50 = len({k[1] for k in g if k[0] == "50"})
    c100 = len({k[1] for k in g if k[0] == "100"})
    ok(c50 == 64 and c100 == 7, f"64 compounds at 50 ns, {c100} at 100 ns")

# ------------------------------------------------------------- heavy against all-atom
section(2, "heavy-atom fractions never exceed all-atom, row by row")
a = rd("per_residue_contacts.csv")
h = rd("per_residue_contacts_heavy_atom.csv")


def ka(x):
    return (x["stage"], x["compound_no"], x["replicate"], x["residue"], x["cutoff_nm"])


ha = {ka(x): float(x["contact_fraction"]) for x in h}
ok(set(ha) == {ka(x) for x in a}, "the two tables share one key set")
pairs = [(ka(x), float(x["contact_fraction"])) for x in a]
viol = [k for k, v in pairs if ha[k] > v + 1e-9]
ok(not viol, f"heavy <= all-atom ({len(viol)} violations)")
diff = sum(1 for k, v in pairs if abs(ha[k] - v) > 1e-9)
print(f"       rows where the two selections differ: {diff}/{len(a)}")

# ------------------------------------------------------- scores derived from the table
section(3, "contact scores recomputed from the per-residue table (0.40 nm, above 50 %)")
sc = collections.Counter()
for x in a:
    if x["cutoff_nm"] == "0.40" and float(x["contact_fraction"]) > 0.5:
        sc[(x["stage"], int(x["compound_no"]), int(x["replicate"]))] += 1

A = rd("contact_scores_per_run.csv")
mm = [(x["stage"], x["compound_no"], x["replicate"]) for x in A
      if sc[(x["stage"].replace("ns", ""), int(x["compound_no"]),
             int(x["replicate"]))] != int(x["score_allatom"])]
ok(not mm, f"contact_scores_per_run.csv agrees with the per-residue table ({len(mm)} off)")


def mean_sd(v):
    return round(statistics.mean(v), 2), round(statistics.pstdev(v), 2)


T4 = rd("ranking_100ns.csv")
mm = []
for x in T4:
    c = int(x["compound_no"])
    v = [sc[("100", c, r)] for r in (1, 2, 3)]
    m, s = mean_sd(v)
    if (abs(m - float(x["contact_score_mean"])) > 0.005
            or abs(s - float(x["contact_score_sd"])) > 0.005):
        mm.append((c, m, s))
    if ";".join(str(y) for y in v) != x["contact_score_per_rep"]:
        mm.append((c, "per_rep"))
ok(not mm, f"ranking_100ns.csv mean, sd and per-replicate column agree ({len(mm)} off)")

F4 = rd("ranking_50ns.csv")
mm = [x["compound_no"] for x in F4
      if abs(mean_sd([sc[("50", int(x["compound_no"]), r)] for r in (1, 2, 3)])[0]
             - float(x["contact_score_mean"])) > 0.005]
ok(not mm, f"ranking_50ns.csv means agree ({len(mm)} off)")
ok(len(F4) == 64, "ranking_50ns.csv holds all 64 compounds")

# the file reports a population sd; the interval uses the sample sd, hence sqrt(3/2)
mm = []
for x in F4:
    sd1 = float(x["contact_score_sd"]) * math.sqrt(3 / 2)
    hw = 4.303 * sd1 / math.sqrt(3)
    for col, want in (("ci95_low", float(x["contact_score_mean"]) - hw),
                      ("ci95_high", float(x["contact_score_mean"]) + hw)):
        if abs(float(x[col]) - want) > 0.02:
            mm.append((x["compound_no"], col, x[col], round(want, 2)))
ok(not mm, f"ci95 columns match t(2) = 4.303 on the sample sd ({len(mm)} off) {mm[:3]}")

# ------------------------------------------------------------------ sensitivity grid
section(4, "sensitivity_cutoff_occupancy.csv")
S = rd("sensitivity_cutoff_occupancy.csv")
ok(len(S) == 71, "71 rows: 64 at 50 ns plus 7 at 100 ns")
ok(len(S[0]) == 20, f"20 columns (found {len(S[0])})")
col = "score_7res_cut0.40_occ50"
mm = [(x["stage"], x["compound_no"]) for x in S
      if abs(statistics.mean([sc[(x["stage"], int(x["compound_no"]), r)]
                              for r in (1, 2, 3)]) - float(x[col])) > 0.006]
ok(not mm, f"{col} matches the reported setting ({len(mm)} off)")
mm = [(x["stage"], x["compound_no"], k) for x in S for k in x
      if k.startswith("score_5res")
      and float(x[k]) > float(x[k.replace("5res_no_lid", "7res")]) + 1e-9]
ok(not mm, f"dropping the two lid residues never raises the score ({len(mm)} violations)")

# --------------------------------------------------------------------------- run log
section(5, "run_log.csv")
C = rd("run_log.csv")
ok(len(C) == 213, "213 rows")
ok(not [x for x in C if not x["start_utc"] or not x["end_utc"]], "no missing timestamp")
for x in C:
    datetime.datetime.strptime(x["start_utc"], "%Y-%m-%d %H:%M:%S")
    datetime.datetime.strptime(x["end_utc"], "%Y-%m-%d %H:%M:%S")
print("  OK   every timestamp parses")
bad = [x for x in C
       if datetime.datetime.strptime(x["end_utc"], "%Y-%m-%d %H:%M:%S")
       <= datetime.datetime.strptime(x["start_utc"], "%Y-%m-%d %H:%M:%S")]
ok(not bad, f"end after start ({len(bad)} off)")
tot = sum(float(x["ns_completed"]) for x in C)
ok(abs(tot - 11700) < 1e-6, f"production time sums to {tot:.1f} ns")
ok(all(x["complete"] == "yes" for x in C), "every run reached its requested length")
ok(all(x["restarted_from_checkpoint"] == "no" for x in C),
   "no run was resumed from a checkpoint")
seeds = [x["ld_seed"] for x in C]
ok(all(seeds), f"every row carries a seed ({sum(1 for s in seeds if not s)} missing)")
ok(len(set(seeds)) == len(seeds),
   f"all seeds distinct ({len(seeds) - len(set(seeds))} repeats)")
s50 = {x["ld_seed"] for x in C if x["stage"] == "50"}
s100 = {x["ld_seed"] for x in C if x["stage"] == "100"}
ok(not (s50 & s100), f"the two stages share no seed ({len(s50 & s100)} shared)")
bad = [x for x in C
       if abs(float(x["ns_requested"]) - float(x["ns_completed"])) > 1e-9]
ok(not bad, f"ns_completed equals ns_requested ({len(bad)} off)")
bad = []
for x in C:
    d = (datetime.datetime.strptime(x["end_utc"], "%Y-%m-%d %H:%M:%S")
         - datetime.datetime.strptime(x["start_utc"], "%Y-%m-%d %H:%M:%S")).total_seconds()
    if abs(d / 3600 - float(x["wall_hours"])) > 0.02:
        bad.append((x["stage"], x["compound_no"], x["replicate"]))
ok(not bad, f"wall_hours matches the two timestamps ({len(bad)} off) {bad[:3]}")
w = [float(x["wall_hours"]) for x in C]
print(f"       wall_hours: min {min(w):.2f}, median {statistics.median(w):.2f}, "
      f"max {max(w):.2f}")

# --------------------------------------------------- convergence and replicate spread
section(6, "convergence_per_run.csv, replicate_variance.csv")
E = rd("convergence_per_run.csv")
ok(len(E) == 213, "213 rows")
blank = {k: sum(1 for x in E if not x[k]) for k in E[0]}
ok(not any(blank.values()), f"no blank cell ({ {k: v for k, v in blank.items() if v} })")
print(f"       N_eff below 20: {sum(1 for x in E if x['N_eff_ge_20'] == 'no')}/213 runs")
print("       converged_protocol: "
      f"{dict(collections.Counter(x['converged_protocol'] for x in E))}")
V = rd("replicate_variance.csv")
ok(len(V) == 71, "71 rows")
skip = ("divergent_replicate", "flag")
blank = {k: sum(1 for x in V if not x[k]) for k in V[0] if k not in skip}
ok(not any(blank.values()), "no blank cell outside the flag columns "
                            f"({ {k: v for k, v in blank.items() if v} })")
fl = [(x["stage"], x["compound_no"]) for x in V if x["flag"]]
print(f"       replicate_disagreement: {len(fl)} compound-stage rows -> {fl[:12]}")

# ------------------------------------------------------------------ key format shared
section(7, "key format across the tables")
for f in sorted(os.listdir(D)):
    if not f.endswith(".csv"):
        continue
    r = rd(f)
    k0 = r[0]
    print(f"       {f:40s} stage={k0.get('stage', '-')!r:8s} "
          f"compound_no={k0.get('compound_no', '-')!r}")

print("\n" + "=" * 72)
print(f"{len(FAILED)} failed")
sys.exit(1 if FAILED else 0)
