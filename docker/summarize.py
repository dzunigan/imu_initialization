#!/usr/bin/env python3
"""Python port of scripts/matlab/experiment0{1,1c,2}.m: per-sequence means of the CSVs written by the
experiment binaries, printed next to (a) the authors' reference CSVs from data/experiments.zip run through
the same code and (b) the averages printed in the paper (Tables I and II)."""
import os, sys
import numpy as np

SEQ = ["V1_01_easy", "V1_02_medium", "V1_03_difficult", "V2_01_easy", "V2_02_medium", "V2_03_difficult",
       "MH_01_easy", "MH_02_easy", "MH_03_medium", "MH_04_difficult", "MH_05_difficult"]
METH = ["iterative_noprior", "iterative", "mqh", "ours_noprior", "ours"]
LBL = ["Iter w/o prior", "Iter(ORB3 inertial-only)", "MQH", "Ours w/o prior", "Ours(prior 1e5)"]
QTY = ["Scale %", "Gyro bias %", "Gyro bias deg", "Acc bias %", "Acc bias deg", "Gravity deg"]

# Paper (RA-L 2021, arXiv 2103.03389v?) averages over the 11 sequences.
# Table I (groundtruth poses): Inertial-only [2] vs Proposed; columns Scale, Gyro, Acc, G.Dir
PAPER_T1 = {5: ((6.23, 1.16, 99.9, 1.11), (4.61, 1.16, 721, 7.6)),
            10: ((3.18, 0.98, 99.9, 1.06), (2.57, 0.94, 299, 3.24)),
            20: ((2.64, 0.83, 99.7, 1.02), (1.60, 0.76, 90.3, 1.18)),
            50: ((2.30, 0.72, 99.1, 0.94), (1.21, 0.52, 21.6, 0.42)),
            75: ((2.05, 0.47, 98.5, 0.88), (1.11, 0.35, 12.7, 0.29))}
# Table II (ORB-SLAM2 keyframes, 20 KFs) Avg: solve ms, scale, gyro, acc, gdir
PAPER_T2 = {"iterative": (1.29, 14.6, 0.97, 99.7, 2.17),
            "iterative_noprior": (1.40, 15.2, 1.02, 330, 4.70),
            "ours_noprior": (0.19, 10.4, 0.92, 230, 3.44)}


def load(path):
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        return None
    a = np.loadtxt(path, delimiter=",", ndmin=2)
    return a if a.size else None


def table(d, seqs, fname, ncol_off):
    """returns array [len(seqs), 5 methods, 6 quantities] (+ time if ncol_off==1)"""
    out = np.full((len(seqs), len(METH), 6 + ncol_off), np.nan)
    for i, s in enumerate(seqs):
        for j, m in enumerate(METH):
            a = load(os.path.join(d, fname(s, m)))
            if a is not None:
                out[i, j, :] = a.mean(axis=0)[:6 + ncol_off]
    return out


def fmt(v):
    return "%9.3f" % v if np.isfinite(v) else "      nan"


def main(out_dir, ref_dir, seqs, exps):
    ok = True
    if "exp02" in exps:
        print("=" * 100)
        print("EXPERIMENT 02 (paper Table II): ORB-SLAM2 keyframe poses, 20 KFs @4Hz, %d sequences" % len(seqs))
        f = lambda s, m: "%s_%s.csv" % (s, m)
        ours = table(os.path.join(out_dir, "exp02"), seqs, f, 1)
        ref = table(os.path.join(ref_dir, "experiment02"), seqs, f, 1)
        ours[:, :, 0] *= 1e-6; ref[:, :, 0] *= 1e-6
        names = ["Time ms (preint+solve)"] + QTY
        for q in range(7):
            print("\n%s  -- per sequence (ours run) / mean ours | mean authors' zip" % names[q])
            print("%-16s" % "sequence" + "".join("%26s" % l for l in LBL))
            for i, s in enumerate(seqs):
                print("%-16s" % s + "".join("%26s" % fmt(ours[i, j, q]) for j in range(5)))
            print("%-16s" % "MEAN (this run)" + "".join("%26s" % fmt(np.nanmean(ours[:, j, q])) for j in range(5)))
            print("%-16s" % "MEAN (authors)" + "".join("%26s" % fmt(np.nanmean(ref[:, j, q])) for j in range(5)))
        print("\nPaper Table II averages (Solve ms excl. preintegration, Scale %, Gyro %, Acc %, G.Dir deg):")
        for m, v in PAPER_T2.items():
            j = METH.index(m)
            mine = [np.nanmean(ours[:, j, q]) for q in (0, 1, 2, 4, 6)]
            print("  %-18s paper: %s | this run: %s" % (m, " ".join("%7.2f" % x for x in v),
                                                         " ".join("%7.2f" % x for x in mine)))
        acc = np.nanmean(ours[:, :, 1:], axis=0); acc_ref = np.nanmean(ref[:, :, 1:], axis=0)
        if np.isnan(ours[:, :, 1:]).any():
            print("[exp02] missing results"); ok = False
        rel = np.abs(acc - acc_ref) / np.maximum(np.abs(acc_ref), 1e-9)
        print("[exp02] max relative deviation of mean accuracy metrics vs authors' zip: %.3g%%" % (100 * np.nanmax(rel)))
        sc = np.nanmean(ours[:, :, 1], axis=0)
        print("[exp02] ours w/o prior scale err %.2f%% < inertial-only %.2f%%: %s" % (
            sc[3], sc[1], sc[3] < sc[1]))
        ok &= bool(np.nanmax(rel) < 0.05) and sc[3] < sc[1]

    if "exp01" in exps:
        print("=" * 100)
        print("EXPERIMENT 01 (paper Table I): groundtruth poses @4Hz, mean over %d sequences" % len(seqs))
        maxrel = 0.0
        print("%-6s %-24s" % ("k", "method") + "".join("%15s" % q for q in QTY))
        for k in (5, 10, 20, 50, 75):
            f = lambda s, m: "%s_%d_%s.csv" % (s, k, m)
            ours = table(os.path.join(out_dir, "exp01"), seqs, f, 0)
            ref = table(os.path.join(ref_dir, "experiment01"), seqs, f, 0)
            mo = np.nanmean(ours, axis=0); mr = np.nanmean(ref, axis=0)
            for j in range(5):
                print("%-6d %-24s" % (k, LBL[j] + " run") + "".join("%15s" % fmt(x) for x in mo[j]))
                print("%-6s %-24s" % ("", "  authors' zip") + "".join("%15s" % fmt(x) for x in mr[j]))
            p_io, p_ours = PAPER_T1[k]
            print("%-6s %-24s scale %.2f gyro %.2f acc %.1f gdir %.2f" % ("", "  PAPER inertial-only", *p_io))
            print("%-6s %-24s scale %.2f gyro %.2f acc %.1f gdir %.2f" % ("", "  PAPER proposed", *p_ours))
            if np.isnan(ours).any():
                print("[exp01] missing results for k=%d" % k); ok = False
            maxrel = max(maxrel, np.nanmax(np.abs(mo - mr) / np.maximum(np.abs(mr), 1e-9)))
        print("[exp01] max relative deviation of mean metrics vs authors' zip: %.3g%%" % (100 * maxrel))
        ok &= maxrel < 0.05

    if "exp01c" in exps:
        print("=" * 100)
        print("EXPERIMENT 01c (paper Fig. 1): median solving time [ms] vs init time, mean over sequences")
        print("%8s %8s %14s %14s %14s %14s | authors: %10s %10s %10s" % (
            "KFs", "init s", "iterative", "mqh", "ours", "preint", "iterative", "mqh", "ours"))
        for k in (20, 40, 60, 80, 100, 120, 140, 160, 180, 200, 220, 240):
            row, rref = [], []
            for d, acc in ((os.path.join(out_dir, "exp01c"), row), (os.path.join(ref_dir, "experiment01c"), rref)):
                it, mq, ou, pi = [], [], [], []
                for s in seqs:
                    a = load(os.path.join(d, "%s_%d_iterative.csv" % (s, k)))
                    b = load(os.path.join(d, "%s_%d_mqh.csv" % (s, k)))
                    c = load(os.path.join(d, "%s_%d_ours.csv" % (s, k)))
                    if a is None or b is None or c is None:
                        continue
                    it.append(1e-6 * np.median(a[:, 0]))
                    mq.append(1e-6 * (np.median(b[:, 0]) + np.median(b[:, 1])))
                    ou.append(1e-6 * (np.median(c[:, 0]) + np.median(c[:, 1])))
                    pi.append(1e-6 * np.median(c[:, 2]))
                acc += [np.mean(x) if x else np.nan for x in (it, mq, ou, pi)]
            print("%8d %8.1f %14s %14s %14s %14s | %19s %10s %10s" % (k, k / 4., *[fmt(x) for x in row],
                  *[fmt(x) for x in rref[:3]]))
    return ok


if __name__ == "__main__":
    out_dir, ref_dir = sys.argv[1], sys.argv[2]
    seqs = os.environ.get("SEQUENCES", " ".join(SEQ)).split()
    exps = os.environ.get("EXPERIMENTS", "exp02 exp01 exp01c").split()
    sys.exit(0 if main(out_dir, ref_dir, seqs, exps) else 1)
