"""Run the full analysis for the 18 runs (two coupling settings x nine kinematic variants).

Usage: python scripts/run_analysis.py DATA_DIR OUT_DIR
DATA_DIR contains the myRIO .xlsx run files (subfolders u20240925 and u20240927).
"""
import glob, json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from harrow_clods.io import read_run
from harrow_clods.kinematics import process_run, disc_motion
from harrow_clods.coupling import characteristic
from harrow_clods.clods import tine_mask, clod_areas, summary

RUNS = {  # variant: (file prefix N1, file prefix N2)
    "W1": ("u2024092505", "u2024092704"), "W2": ("u2024092504", "u2024092703"), "W3": ("u2024092510", "u2024092709"),
    "W4": ("u2024092506", "u2024092705"), "W5": ("u2024092511", "u2024092701"), "W6": ("u2024092509", "u2024092708"),
    "W7": ("u2024092507", "u2024092706"), "W8": ("u2024092503", "u2024092702"), "W9": ("u2024092508", "u2024092707")}


def find(data, prefix):
    return sorted(glob.glob(os.path.join(data, "**", prefix + "*.xlsx"), recursive=True))[0]


def main(data, out):
    os.makedirs(out, exist_ok=True)
    res, runs = {}, {"N1": [], "N2": []}
    for v, pair in RUNS.items():
        for s, prefix in zip(("N1", "N2"), pair):
            r = process_run(read_run(find(data, prefix)))
            runs[s].append(r)
            dm = disc_motion(r)
            sl = r["sl"]
            tt = r["t"][sl.start:] - r["t"][sl.start]
            lag = np.deg2rad(r["alpha"][sl.start:])
            rig = summary(clod_areas(tine_mask(r["w"], r["u"])))
            lagd = summary(clod_areas(tine_mask(r["w"], r["u"], tt, lag)))
            res[v + s] = dict(w=r["w"], u=r["u"], **{k: float(x) for k, x in dm.items() if np.ndim(x) == 0},
                              clods_rigid=rig, clods_lag=lagd,
                              diff_percent=100 * (lagd["mean"] / rig["mean"] - 1))
            print(v, s, "w=%.2f u=%.3f alpha=%.1f sk_cv=%.2f%% clod diff=%.2f%%" %
                  (r["w"], r["u"], dm["alpha_mean"], dm["sk_cv"], res[v + s]["diff_percent"]))
    for s in ("N1", "N2"):
        c = characteristic(runs[s])
        res["characteristic_" + s] = dict(k=c["k"], M0=c["M0"])
        print(s, "k = %.1f N mm/deg, M0 = %.2f N m" % (c["k"], c["M0"]))
    json.dump(res, open(os.path.join(out, "results.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
