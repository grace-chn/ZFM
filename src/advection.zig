const grid = @import("grid.zig");
pub fn upwindStep(g: grid.Grid, T: []const f32, T_new: []f32, c: f32) void {
    for (0..g.nx) |i| {
        const west = if (i == 0) g.nx - 1 else i - 1;
        T_new[i] = T[i] - c * (T[i] - T[west]);
    }
}
pub fn upwindStep2D(g: grid.Grid, T: []const f32, T_new: []f32, u: []const f32, w: []const f32, dt: f32) void {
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
pub fn advectScalar(g: grid.Grid, s: []const f32, s_new: []f32, u: []const f32, w: []const f32, dt: f32, nu: f32) void {
    const dx = g.dx();
    const dz = g.dz();
    for (0..g.nz) |k| {
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            const west = if (i == 0) g.nx - 1 else i - 1;
            const east = if (i == g.nx - 1) 0 else i + 1;
            const down = if (k == 0) k else k - 1;
            const up = if (k == g.nz - 1) k else k + 1;
            const u_c = 0.5 * (u[idx] + u[k * g.nx + west]);
            const w_c = 0.5 * (w[idx] + w[(k + 1) * g.nx + i]);
            const dsdx = if (u_c >= 0)
                (s[idx] - s[k * g.nx + west]) / dx
            else
                (s[k * g.nx + east] - s[idx]) / dx;
            const dsdz = if (w_c >= 0)
                (s[idx] - s[down * g.nx + i]) / dz
            else
                (s[up * g.nx + i] - s[idx]) / dz;
            const lap = (s[k * g.nx + east] - 2 * s[idx] + s[k * g.nx + west]) / (dx * dx) +
                (s[up * g.nx + i] - 2 * s[idx] + s[down * g.nx + i]) / (dz * dz);
            s_new[idx] = s[idx] - dt * (u_c * dsdx + w_c * dsdz) + dt * nu * lap;
        }
    }
}
