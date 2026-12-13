#!/usr/bin/env python3
"""Convergence diagnostics per run, and the between- against within-replicate
variance decomposition per compound.

Both are asked for by the simulation protocol (discard of the equilibration segment,
acceptance rule, variance decomposition) and by reviewer comment M9.

The observable q(t) is the fraction of the seven ATP-pocket residues within 0.40 nm
of the ligand at frame t, all-atom selection. It is the continuous quantity that the
integer contact score thresholds, so its variance statistics mean something.

Two choices are written down here because the verdicts depend on them.

  * "the SEM has stopped growing" is tested against a tolerance equal to the sampling
    uncertainty of the SEM estimate itself, roughly 1/sqrt(2(nb-1)) in relative terms
    for nb blocks. A fixed 2 % tolerance is markedly stricter and is reported in its
    own column, so a statement about convergence can say which one it rests on.

  * "replicate disagreement" is flagged when the spread of replicate means is above
    0.10 and one replicate sits more than three times further from the median than
    the rest. Both numbers are this script's, not the protocol's, and the set of
    flagged compounds moves with them.

N_eff is unreliable wherever q(t) barely moves: a pinned observable has almost no
autocorrelation, so it reports a very large N_eff while carrying no information. The
q_sd_analysed column is there to make that case visible.

Inputs  $GYRB_MATRICES  matrices from recompute_contacts.py (default ./matrices)
Outputs $GYRB_TABLES    convergence_per_run.csv, replicate_variance.csv
                        (default ./tables)
"""
import csv, glob, os, sys, collections
import numpy as np
from math import isfinite

MAT = os.environ.get("GYRB_MATRICES", "matrices")
OUT = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("GYRB_TABLES", "tables")
CUT, DT_NS = 0.40, 0.010
GRID = [0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0]      # block lengths, ns
PROTOCOL_BLOCK = 5.0                                        # protocol: no growth from here up
NEFF_MIN = 20


def tau_int(x):
    """integrated autocorrelation time, initial-positive-sequence estimator, in frames"""
    x = np.asarray(x, float) - np.mean(x)
    n = len(x)
    if np.allclose(x, 0):
        return 0.5
    f = np.fft.rfft(x, 2 * n)
    ac = np.fft.irfft(f * np.conjugate(f))[:n].real
    if ac[0] <= 0:
        return 0.5
    ac /= ac[0]
    s = 0.0
    for k in range(1, n):
        if ac[k] <= 0:
            break
        s += ac[k]
    return 0.5 + s


def t_eq_frame(x):
    """earliest frame after which the reverse cumulative average stays within one SEM
    of the second-half mean"""
    x = np.asarray(x, float)
    n = len(x)
    final = x[n // 2:].mean()
    sem = x[n // 2:].std(ddof=1) / max(1, (n - n // 2)) ** 0.5
    rca = np.cumsum(x[::-1])[::-1] / np.arange(n, 0, -1)
    good = np.abs(rca - final) <= max(sem, 1e-12)
    return int(np.argmax(good)) if good.any() else n - 1


def sem_curve(x, dt):
    """[(block_ns, sem, n_blocks)], stopping when fewer than five blocks remain"""
    pts = []
    for b in GRID:
        bl = max(1, int(round(b / dt)))
        nb = len(x) // bl
        if nb < 5:
            break
        m = x[:nb * bl].reshape(nb, bl).mean(axis=1)
        pts.append((b, float(m.std(ddof=1) / nb ** 0.5), nb))
    return pts


def no_growth(pts, from_ns, fixed_rel=None):
    idx = [i for i, (b, _, _) in enumerate(pts) if b >= from_ns]
    if not idx:
        return "undetermined"
    for i in range(max(1, idx[0]), len(pts)):
        rel = fixed_rel if fixed_rel is not None else 1 / np.sqrt(2 * max(1, pts[i][2] - 1))
        if pts[i][1] > pts[i - 1][1] * (1 + rel):
            return "no"
    return "yes"


def main():
    os.makedirs(OUT, exist_ok=True)
    rows, by_comp = [], {}
    for f in sorted(glob.glob(f"{MAT}/*.npz")):
        stage, cid, rep = os.path.basename(f)[:-4].split("_")
        stage, cid, rep = int(stage.replace("ns", "")), int(cid), int(rep[1:])
        z = np.load(f)
        q = (z["mindist_allatom_A"] / 10.0 <= CUT + 1e-12).mean(axis=1)
        ieq = t_eq_frame(q)
        qa = q[ieq:]
        ti = tau_int(qa)
        neff = len(qa) / (2 * ti) if ti > 0 else len(qa)
        pts = sem_curve(qa, DT_NS)
        d = {b: s for b, s, _ in pts}
        noise = no_growth(pts, PROTOCOL_BLOCK)
        strict = no_growth(pts, PROTOCOL_BLOCK, 0.02)
        conv = ("undetermined" if noise == "undetermined"
                else "yes" if (noise == "yes" and neff >= NEFF_MIN) else "no")
        rows.append([stage, cid, rep, len(q), ieq, round(ieq * DT_NS, 2),
                     round(len(qa) * DT_NS, 2), round(float(qa.mean()), 4),
                     round(float(qa.std(ddof=1)), 4), round(float(ti * DT_NS), 3),
                     round(float(neff), 1), "yes" if neff >= NEFF_MIN else "no",
                     round(d.get(1.0, float("nan")), 5), round(d.get(2.0, float("nan")), 5),
                     round(d.get(5.0, float("nan")), 5), pts[-1][0] if pts else 0.0,
                     noise, strict, conv])
        by_comp.setdefault((stage, cid), []).append((rep, qa, float(qa.mean()), neff))
    rows.sort(key=lambda r: (r[0], r[1], r[2]))

    with open(f"{OUT}/convergence_per_run.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["stage", "compound_no", "replicate", "frames_total", "t_eq_frame",
                    "t_eq_ns", "analysed_ns", "q_mean_analysed", "q_sd_analysed",
                    "tau_int_ns", "N_eff", "N_eff_ge_20", "sem_block_1ns", "sem_block_2ns",
                    "sem_block_5ns", "max_block_tested_ns", "sem_no_growth_from_5ns",
                    "sem_no_growth_strict2pct", "converged_protocol"])
        w.writerows(rows)

    try:
        from scipy import stats
        have_scipy = True
    except Exception:
        have_scipy = False

    an = []
    for (stage, cid), reps in sorted(by_comp.items()):
        reps.sort()
        means = np.array([m for _, _, m, _ in reps])
        k = len(reps)
        wvar = np.array([qa.var(ddof=1) / max(neff, 1.0) for _, qa, _, neff in reps])
        s2_between = means.var(ddof=1) if k > 1 else 0.0
        s2_within = float(wvar.mean())
        F = s2_between / s2_within if s2_within > 0 else float("inf")
        p = ""
        if have_scipy and isfinite(F):
            groups = []
            for _, qa, _, neff in reps:
                step = max(1, int(round(len(qa) / max(neff, 1.0))))
                groups.append(qa[::step])
            try:
                p = round(float(stats.f_oneway(*groups).pvalue), 6)
            except Exception:
                p = ""
        rng = float(means.max() - means.min())
        med = float(np.median(means))
        dev = np.abs(means - med)
        worst = int(reps[int(np.argmax(dev))][0])
        others = np.sort(dev)[:-1]
        single = bool(dev.max() > 0 and dev.max() > 3 * (others.max() if others.size else 0))
        flag = "replicate_disagreement" if (rng > 0.10 and single) else ""
        an.append([stage, cid, k, *[f"{m:.4f}" for m in means], f"{med:.4f}", f"{rng:.4f}",
                   f"{s2_between:.6f}", f"{s2_within:.6f}",
                   "inf" if not isfinite(F) else f"{F:.1f}", p, worst if flag else "", flag])

    with open(f"{OUT}/replicate_variance.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["stage", "compound_no", "n_reps", "q_rep1", "q_rep2", "q_rep3",
                    "q_median", "q_range", "var_between", "var_within_of_mean",
                    "F_ratio", "anova_p", "divergent_replicate", "flag"])
        w.writerows(an)

    c = collections.Counter(r[18] for r in rows)
    print(f"convergence_per_run.csv   {len(rows)} runs; converged_protocol {dict(c)}")
    print(f"  N_eff < {NEFF_MIN}: {sum(1 for r in rows if r[11] == 'no')}")
    print(f"  SEM no-growth from {PROTOCOL_BLOCK} ns: "
          f"{dict(collections.Counter(r[16] for r in rows))} (noise-aware), "
          f"{dict(collections.Counter(r[17] for r in rows))} (strict 2 %)")
    teq = [r[5] for r in rows]
    print(f"  t_eq median {np.median(teq):.2f} ns, max {max(teq):.2f} ns")
    print(f"replicate_variance.csv    {len(an)} compound-stage rows; "
          f"flagged {sum(1 for a in an if a[-1])}")


if __name__ == "__main__":
    main()
