"""Line-energy analysis (Python version of line_energy.m).

Reads LAMMPS dump files written by minimize.in (write_dump ... mass type xs ys zs c_Eatom),
computes E(r) = sum_{r_i < r} (E_i - E_bulk(type_i)) / L, i.e. the energy of the
dislocation-containing cylinder of radius r normalised by the periodic repeat
length L, and compares it with the anisotropic prelogarithmic factor K*b^2/4pi
reported by Atomsk when the dislocation was built.

Usage:
    python line_energy.py relaxed0.lmp [relaxed00.lmp ...]
"""
import sys
import numpy as np

# --- system parameters (same as line_energy.m) -------------------------------
DISLOCATION_XY = (176.4070, 176.3744)   # core position in Angstrom (x, y)
E_BULK = {1: -4.012982306460000, 2: 0.98832, 3: -4.012982306460000}  # eV/atom, by atom type
LENGTH = 2.8553                          # periodic repeat length along the line, Angstrom
RMAX = 160
FIT_RANGE = (10, 130)                    # elastic (log) regime used for the fit


def read_dump(path):
    """Return (box, types, x, y, z, eatom) from a LAMMPS custom dump."""
    with open(path, "r", errors="ignore") as fh:
        lines = fh.read().splitlines()

    i = 0
    while i < len(lines) and not lines[i].startswith("ITEM: BOX BOUNDS"):
        i += 1
    box = np.array([[float(v) for v in lines[i + k].split()[:2]] for k in (1, 2, 3)])
    i += 1
    while not lines[i].startswith("ITEM: ATOMS"):
        i += 1
    cols = lines[i].split()[2:]
    data = np.array([[float(v) for v in ln.split()] for ln in lines[i + 1:] if ln.strip()])

    idx = {name: j for j, name in enumerate(cols)}
    lo, hi = box[:, 0], box[:, 1]
    xs = data[:, idx["xs"]] * (hi[0] - lo[0]) + lo[0]
    ys = data[:, idx["ys"]] * (hi[1] - lo[1]) + lo[1]
    zs = data[:, idx["zs"]] * (hi[2] - lo[2]) + lo[2]
    return box, data[:, idx["type"]].astype(int), xs, ys, zs, data[:, idx["c_Eatom"]]


def line_energy(path):
    box, types, x, y, z, eatom = read_dump(path)
    radius = np.hypot(x - DISLOCATION_XY[0], y - DISLOCATION_XY[1])

    e_excess = np.array([eatom[j] - E_BULK[t] for j, t in enumerate(types)])
    order = np.argsort(radius)
    radius, e_excess = radius[order], e_excess[order]

    # E[k] = excess energy of all atoms with radius < k
    csum = np.cumsum(e_excess)
    r = np.arange(1, RMAX + 1)
    pos = np.searchsorted(radius, r, side="right") - 1
    E = np.where(pos >= 0, csum[np.clip(pos, 0, len(csum) - 1)], 0.0) / LENGTH
    return r, E, len(types)


def fit_slope(r, E, rng=FIT_RANGE):
    m = (r >= rng[0]) & (r <= rng[1])
    slope, intercept = np.polyfit(np.log(r[m]), E[m], 1)
    return slope, intercept


if __name__ == "__main__":
    files = sys.argv[1:] or ["relaxed0.lmp"]
    for f in files:
        r, E, n = line_energy(f)
        slope, intercept = fit_slope(r, E)
        print(f"{f}: {n} atoms")
        for k in (10, 20, 40, 60, 80, 100, 120, 140):
            print(f"   r = {k:3d} A : E(r) = {E[k-1]:9.4f} eV/A")
        print(f"   fit E = {slope:.4f} * ln(r) + {intercept:.4f}   (r = {FIT_RANGE[0]}-{FIT_RANGE[1]} A)")
        print(f"   slope = K*b^2/(4*pi) = {slope:.3f} eV/A")
