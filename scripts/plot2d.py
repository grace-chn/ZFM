import argparse
import matplotlib.pyplot as plt
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("path")
parser.add_argument("--nx", type=int, default=100)
parser.add_argument("--nz", type=int, default=50)
parser.add_argument("--L", type=float, default=20000.0, help="domain width (m)")
parser.add_argument("--H", type=float, default=10000.0, help="domain height (m)")
parser.add_argument("--zface", default=None, help="file with nz+1 face heights (m) for stretched grids")
parser.add_argument("--save", default=None, help="save to this file instead of showing")
args = parser.parse_args()

data = np.fromfile(args.path, dtype=np.float64)
nx, nz = args.nx, args.nz
if data.size == nx * nz:
    rows = nz
    kind = "cell centres"
elif data.size == nx * (nz + 1):
    rows = nz + 1
    kind = "w faces (incl. floor and lid)"
else:
    raise SystemExit(f"{data.size} values does not match nx*nz={nx*nz} or nx*(nz+1)={nx*(nz+1)}")
f = data.reshape(rows, nx)

asym = np.abs(f - f[:, ::-1]).max()
k_max, i_max = np.unravel_index(np.argmax(f), f.shape)
print(f"{args.path}: {kind}, shape {f.shape}")
print(f"min = {f.min():.4g}, max = {f.max():.4g} at (i = {i_max}, k = {k_max})")
print(f"max |f - mirror(f)| = {asym:.3g}")

signed = f.min() < 0 < f.max()
if signed:
    lim = np.abs(f).max()
    cmap, vmin, vmax = "RdBu_r", -lim, lim
else:
    cmap, vmin, vmax = "viridis", f.min(), f.max()

# vertical cell edges (km)
if args.zface:
    zf = np.fromfile(args.zface, dtype=np.float64)
    if zf.size != nz + 1:
        raise SystemExit(f"z_face has {zf.size} values, expected nz+1 = {nz + 1}")
    if rows == nz:
        z_edges = zf                                   # centre rows: edges are the faces
    else:
        zc = 0.5 * (zf[:-1] + zf[1:])                  # face rows: edges are the centres
        z_edges = np.concatenate(([zf[0]], zc, [zf[-1]]))
else:
    z_edges = np.linspace(0.0, args.H, rows + 1)
x_edges = np.linspace(0.0, args.L, nx + 1)

fig, ax = plt.subplots(figsize=(9, 4.8))
im = ax.pcolormesh(x_edges / 1000, z_edges / 1000, f, cmap=cmap, vmin=vmin, vmax=vmax, shading="flat")
ax.set_aspect("equal")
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