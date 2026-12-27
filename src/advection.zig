const grid = @import("grid.zig");
pub fn upwindStep(g: grid.Grid, T: []const f64, T_new: []f64, c: f64) void {
    for (0..g.nx) |i| {
        const west = if (i == 0) g.nx - 1 else i - 1;
        T_new[i] = T[i] - c * (T[i] - T[west]);
    }
}
pub fn upwindStep2D(g: grid.Grid, T: []const f64, T_new: []f64, u: []const f64, w: []const f64, dt: f64) void {
    const dx = g.dx();
    const dz = g.dz();
    for (0..g.nx) |i| {
        for (0..g.nz) |k| {
            const idx = k * g.nx + i;
            if (u[idx] >= 0) {
                const west = if (i == 0) g.nx - 1 else i - 1;
                if (w[idx] >= 0) {
                    const down = if (k == 0) g.nz - 1 else k - 1;
                    T_new[idx] = T[idx] - dt * (u[idx] * (T[idx] - T[k * g.nx + west]) / dx + w[idx] * (T[idx] - T[down * g.nx + i]) / dz);
                } else {
                    const up = if (k == g.nz - 1) 0 else k + 1;
                    T_new[idx] = T[idx] - dt * (u[idx] * (T[idx] - T[k * g.nx + west]) / dx + w[idx] * (T[up * g.nx + i] - T[idx]) / dz);
                }
            } else {
                const east = if (i == g.nx - 1) 0 else i + 1;
                if (w[idx] >= 0) {
                    const down = if (k == 0) g.nz - 1 else k - 1;
                    T_new[idx] = T[idx] - dt * (u[idx] * (T[k * g.nx + east] - T[idx]) / dx + w[idx] * (T[idx] - T[down * g.nx + i]) / dz);
                } else {
                    const up = if (k == g.nz - 1) 0 else k + 1;
                    T_new[idx] = T[idx] - dt * (u[idx] * (T[k * g.nx + east] - T[idx]) / dx + w[idx] * (T[up * g.nx + i] - T[idx]) / dz);
                }
            }
        }
    }
}
pub fn scalarTendency(g: grid.Grid, s: []const f64, ds: []f64, u: []const f64, w: []const f64, nu: f64) void {
    const dx = g.dx();
    const dz = g.dz();
    for (0..g.nz) |k| {
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            const west = if (i == 0) g.nx - 1 else i - 1;
            const east = if (i == g.nx - 1) 0 else i + 1;
            const down = if (k == 0) k else k - 1;
            const up = if (k == g.nz - 1) k else k + 1;
            const u_r = u[idx];
            const u_l = u[k * g.nx + west];
            const w_t = w[(k + 1) * g.nx + i];
            const w_b = w[idx];
            const f_r = u_r * faceX(g, s, k, i, u_r);
            const f_l = u_l * faceX(g, s, k, west, u_l);
            const g_t = w_t * faceZ(g, s, i, k + 1, w_t, g.nz);
            const g_b = w_b * faceZ(g, s, i, k, w_b, g.nz);
            const lap = (s[k * g.nx + east] - 2 * s[idx] + s[k * g.nx + west]) / (dx * dx) +
                (s[up * g.nx + i] - 2 * s[idx] + s[down * g.nx + i]) / (dz * dz);
            ds[idx] = -(f_r - f_l) / dx - (g_t - g_b) / dz + nu * lap;
        }
    }
}
pub fn face5(v: f64, pm2: f64, pm1: f64, p0: f64, p1: f64, p2: f64, p3: f64) f64 {
    return if (v >= 0) (2 * pm2 - 13 * pm1 + 47 * p0 + 27 * p1 - 3 * p2) / 60.0 else (2 * p3 - 13 * p2 + 47 * p1 + 27 * p0 - 3 * pm1) / 60.0;
}
pub fn face3(v: f64, pm1: f64, p0: f64, p1: f64, p2: f64) f64 {
    return if (v >= 0) (-pm1 + 5 * p0 + 2 * p1) / 6.0 else (-p2 + 5 * p1 + 2 * p0) / 6.0;
}
pub fn faceX(g: grid.Grid, s: []const f64, k: usize, i: usize, v: f64) f64 {
    const row = k * g.nx;
    return face5(
        v,
        s[row + g.wrapX(i, -2)],
        s[row + g.wrapX(i, -1)],
        s[row + i],
        s[row + g.wrapX(i, 1)],
        s[row + g.wrapX(i, 2)],
        s[row + g.wrapX(i, 3)],
    );
}
pub const near_wall_centered = true;
pub fn faceZ(g: grid.Grid, s: []const f64, i: usize, m: usize, v: f64, nrows: usize) f64 {
    const nz = nrows;
    const nx = g.nx;
    if (m == 0 or m == nz) return 0.0;
    if (m == 1 or m == nz - 1) {
        if (near_wall_centered) return 0.5 * (s[(m - 1) * nx + i] + s[m * nx + i]);
        return if (v >= 0) s[(m - 1) * nx + i] else s[m * nx + i];
    }
    if (m == 2 or m == nz - 2) {
        return face3(v, s[(m - 2) * nx + i], s[(m - 1) * nx + i], s[m * nx + i], s[(m + 1) * nx + i]);
    }
    return face5(
        v,
        s[(m - 3) * nx + i],
        s[(m - 2) * nx + i],
        s[(m - 1) * nx + i],
        s[m * nx + i],
        s[(m + 1) * nx + i],
        s[(m + 2) * nx + i],
    );
}
