"""Soil phase, soil resistance torque, disc lag angle, effective bite length."""
import numpy as np

COUNTS_PER_REV = 4096          # quadrature counts per revolution (shaft and disc)
TRAVEL_M_PER_COUNT = 1.9266e-5  # carriage travel encoder scale (m per count)
V_MOVE = 0.058                 # carriage speed threshold for motion (m/s)


def loss_torque(w):
    """No-load torque of the drive (N m) as a function of angular velocity (rad/s) [thesis]."""
    return -1.060e-2 * w ** 2 + 0.6325 * w + 10.72


def process_run(a):
    """Process the raw array of one run.

    Returns a dict with time t (s), disc lag angle alpha (deg, positive = disc lags),
    soil resistance torque Mg (N m), shaft angle phi_s (rad), mean angular velocity w (rad/s),
    forward speed u (m/s) and the analysis slice sl (middle 60% of the carriage motion).
    """
    t = (a[:, 0] - a[0, 0]) * 1e-6
    B, D, Fc, Md = a[:, 1], a[:, 3], a[:, 5], -a[:, 7] / 10
    dt = np.median(np.diff(t))
    k = int(0.5 / dt)
    pos = -Fc * TRAVEL_M_PER_COUNT
    v = np.gradient(np.convolve(pos, np.ones(k) / k, "same"), t)
    v[:k] = 0
    v[-k:] = 0
    mov = np.where(v > V_MOVE)[0]
    segs = np.split(mov, np.where(np.diff(mov) > 1)[0] + 1)
    seg = max(segs, key=len)
    i0, i1 = seg[0], seg[-1]
    n = i1 - i0
    sl = slice(i0 + int(0.2 * n), i0 + int(0.8 * n))
    alpha_raw = (B + D) / COUNTS_PER_REV * 360
    # zero: disc at rest against the initial stop (3 s before the start, or the end of the record)
    if t[i0] > 3.5:
        base = np.median(alpha_raw[max(0, i0 - int(3 / dt)):i0])
    else:
        base = np.median(alpha_raw[-int(3 / dt):])
    alpha = -(alpha_raw - base)
    phi_s = -B / COUNTS_PER_REV * 2 * np.pi
    w = np.polyfit(t[sl], phi_s[sl], 1)[0]
    u = np.polyfit(t[sl], pos[sl], 1)[0]
    Mg = Md - loss_torque(w)
    return dict(t=t, alpha=alpha, Mg=Mg, phi_s=phi_s, w=w, u=u, sl=sl, i0=i0, i1=i1)


def moving_average(x, n):
    return np.convolve(x, np.ones(n) / n, "same")


def disc_motion(r, n_tines=2):
    """Effective bite length and lag change between successive tine passes.

    The instants t_i at which the disc turns through successive multiples of 2*pi/n_tines
    are the tine passages; s_k,i = u (t_{i+1} - t_i), d_alpha_i = alpha(t_{i+1}) - alpha(t_i).
    """
    t, sl = r["t"], r["sl"]
    dt = np.median(np.diff(t))
    idx = np.arange(sl.start, sl.stop)
    phi_d = r["phi_s"] - np.deg2rad(r["alpha"])
    pd = np.maximum.accumulate(phi_d[idx])
    step = 2 * np.pi / n_tines
    levels = np.arange(np.ceil(pd[0] / step), np.floor(pd[-1] / step) + 1) * step
    tc = np.interp(levels, pd, t[idx])
    sk_i = r["u"] * np.diff(tc) * 1000                     # mm
    d_alpha = np.diff(np.interp(tc, t[idx], r["alpha"][idx]))  # deg
    k = max(1, int(0.05 / dt))
    ws = moving_average(np.gradient(r["phi_s"], t), k)[idx]
    wd = moving_average(np.gradient(phi_d, t), k)[idx]
    k2 = int(0.2 / dt)
    a_sm = r["alpha"][idx]
    return dict(sk_nominal=2 * np.pi * r["u"] / (n_tines * r["w"]) * 1000, sk_i=sk_i, d_alpha=d_alpha,
                sk_cv=100 * sk_i.std() / sk_i.mean(), d_alpha_sd=d_alpha.std(),
                alpha_mean=a_sm.mean(), alpha_sd=a_sm.std(), end_stop=100 * (a_sm > 88).mean(),
                w_shaft_sd=ws.std(), w_disc_sd=wd.std(),
                Mg_mean=r["Mg"][idx].mean(), Mg_sd=moving_average(r["Mg"], k2)[idx].std())
