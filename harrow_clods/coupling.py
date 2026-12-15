"""Torque-lag characteristic of the coupling identified under operation in the soil."""
import numpy as np
from .kinematics import moving_average


def characteristic(runs, bin_deg=5, fit_range=(10, 80), min_samples=50):
    """Bin the smoothed (0.2 s) torque by lag angle and fit Mg = M0 + 1e-3 k alpha to the bin medians.

    runs: list of dicts returned by process_run. Returns k (N mm/deg), M0 (N m) and the bin statistics.
    """
    A, M = [], []
    for r in runs:
        dt = np.median(np.diff(r["t"]))
        n = int(0.2 / dt)
        A.append(moving_average(r["alpha"], n)[r["sl"]])
        M.append(moving_average(r["Mg"], n)[r["sl"]])
    A, M = np.concatenate(A), np.concatenate(M)
    c, med, q1, q3 = [], [], [], []
    for b0 in np.arange(0, 90, bin_deg):
        s = (A >= b0) & (A < b0 + bin_deg)
        if s.sum() > min_samples:
            c.append(b0 + bin_deg / 2)
            med.append(np.median(M[s]))
            q1.append(np.percentile(M[s], 25))
            q3.append(np.percentile(M[s], 75))
    c, med = np.array(c), np.array(med)
    sel = (c >= fit_range[0]) & (c <= fit_range[1])
    slope, M0 = np.polyfit(c[sel], med[sel], 1)
    return dict(k=slope * 1000, M0=M0, centres=c, median=med, q1=np.array(q1), q3=np.array(q3))
