
"""Plot a 2D field written by the Zig model as raw float32.

Run from the project root, e.g.:
    python scripts/plot2d.py output/b_final.bin
    python scripts/plot2d.py output/w_final.bin --save docs/w_600s.png

Cell-centre fields (b, pi, u) have nx*nz values.
w has nx*(nz+1) values (faces, including floor and lid); the script detects this.
"""

import argparse

import matplotlib.pyplot as plt
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("path")
parser.add_argument("--nx", type=int, default=100)
parser.add_argument("--nz", type=int, default=50)
parser.add_argument("--L", type=float, default=20000.0, help="domain width (m)")
parser.add_argument("--H", type=float, default=10000.0, help="domain height (m)")
parser.add_argument("--save", default=None, help="save to this file instead of showing")
args = parser.parse_args()

data = np.fromfile(args.path, dtype=np.float32)
nx, nz = args.nx, args.nz

if data.size == nx * nz:
    rows = nz
    kind = "cell centres"
elif data.size == nx * (nz + 1):
    rows = nz + 1
    kind = "w faces (incl. floor and lid)"
else:
    raise SystemExit(f"{data.size} values does not match nx*nz={nx*nz} or nx*(nz+1)={nx*(nz+1)}")

f = data.reshape(rows, nx)  # row k, column i  (matches index k*nx + i)

# symmetry about the domain centre line (columns i and nx-1-i)
asym = np.abs(f - f[:, ::-1]).max()
k_max, i_max = np.unravel_index(np.argmax(f), f.shape)
print(f"{args.path}: {kind}, shape {f.shape}")
print(f"min = {f.min():.4g}, max = {f.max():.4g} at (i = {i_max}, k = {k_max})")
print(f"max |f - mirror(f)| = {asym:.3g}")

# diverging colours for signed fields, sequential otherwise
signed = f.min() < 0 < f.max()
if signed:
    lim = np.abs(f).max()
    cmap, vmin, vmax = "RdBu_r", -lim, lim
else:
    cmap, vmin, vmax = "viridis", f.min(), f.max()

fig, ax = plt.subplots(figsize=(9, 4.8))
im = ax.imshow(
    f,
    origin="lower",  # k = 0 (ground) at the bottom
    extent=[0, args.L / 1000, 0, args.H / 1000],
    cmap=cmap,
    vmin=vmin,
    vmax=vmax,
    aspect="equal",
    interpolation="nearest",
)
fig.colorbar(im, ax=ax, shrink=0.85)
ax.set_xlabel("x (km)")
ax.set_ylabel("z (km)")
ax.set_title(args.path)
fig.tight_layout()

if args.save:
    fig.savefig(args.save, dpi=150)
    print(f"saved {args.save}")
else:
    plt.show()