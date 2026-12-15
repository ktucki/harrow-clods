"""Primary clods bounded by the trajectories of the tines of two adjacent counter-rotating rotors."""
import numpy as np
from scipy import ndimage

R = 0.11  # tine position radius (m)


def tine_mask(w, u, lag_t=None, lag=None, lag2_shift=0.0, phase_deg=90.0,
              length=1.0, width=0.4, res=0.001, n_tines=2):
    """Boolean grid (width x length, cell size res) of cells crossed by any tine.

    The rotor axes lie at y = -R and y = +R; the rotors rotate in opposite directions and the
    second one is shifted in phase by phase_deg. lag (rad) is the measured disc lag as a function
    of time lag_t (s); the second rotor uses the same record shifted by lag2_shift (s).
    """
    nx, ny = int(round(length / res)), int(round(width / res))
    m = np.zeros((ny, nx), bool)
    x0 = -(R + 0.01)
    T = (length - x0 + R + 0.01) / u
    t = np.arange(0, T, res / 3 / (R * w + u))

    def A(tt):
        return np.zeros_like(tt) if lag is None else np.interp(tt, lag_t, lag)

    for y0, sgn, a, ph in ((-R, 1, A(t), 0.0), (R, -1, A(t + lag2_shift), np.deg2rad(phase_deg))):
        for j in range(n_tines):
            psi = w * t - a + 2 * np.pi * j / n_tines + ph
            x = x0 + u * t + R * np.sin(psi) * sgn
            y = y0 + R * np.cos(psi)
            ix = np.floor(x / res).astype(int)
            iy = np.floor((y + width / 2) / res).astype(int)
            ok = (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny)
            m[iy[ok], ix[ok]] = True
    return m


def clod_areas(mask, res=0.001, drop_boundary=True):
    """Areas (cm2) of the connected regions not crossed by any tine."""
    lab, n = ndimage.label(~mask)
    areas = np.bincount(lab.ravel(), minlength=n + 1)[1:] * res * res * 1e4
    keep = np.ones(n, bool)
    if drop_boundary:
        b = np.unique(np.r_[lab[0, :], lab[-1, :], lab[:, 0], lab[:, -1]])
        keep[b[b > 0] - 1] = False
    return areas[keep]


def summary(a):
    a = np.asarray(a)
    return dict(n=len(a), mean=a.mean(), median=np.median(a), area_weighted=(a ** 2).sum() / a.sum(), max=a.max())
