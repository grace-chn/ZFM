const grid = @import("grid.zig");
pub fn pressureStep(g: grid.Grid, pi: []const f32, u_new: []const f32, w_new: []const f32, pi_new: []f32, cs2: f32, dt: f32) void {
    for (0..g.nz) |k| {
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            const west = if (i == 0) g.nx - 1 else i - 1;
            const top = (k + 1) * g.nx + i;
            pi_new[idx] = pi[idx] - dt * cs2 * ((u_new[idx] - u_new[k * g.nx + west]) / g.dx() + (w_new[top] - w_new[idx]) / g.dz());
        }
    }
}
pub fn momentumSlowTendency(g: grid.Grid, u: []const f32, w: []const f32, du: []f32, dw: []f32, nu: f32) void {
    const dx = g.dx();
    const dz = g.dz();
    for (0..g.nz) |k| {
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            const west = if (i == 0) g.nx - 1 else i - 1;
            const east = if (i == g.nx - 1) 0 else i + 1;
            const down = if (k == 0) k else k - 1;
            const up = if (k == g.nz - 1) k else k + 1;
            const u_lc = 0.5 * (u[k * g.nx + west] + u[idx]);
            const u_rc = 0.5 * (u[idx] + u[k * g.nx + east]);
            const w_bc = 0.5 * (w[k * g.nx + i] + w[k * g.nx + east]);
            const w_tc = 0.5 * (w[(k + 1) * g.nx + i] + w[(k + 1) * g.nx + east]);
            const f_l = u_lc * (if (u_lc >= 0) u[k * g.nx + west] else u[idx]);
            const f_r = u_rc * (if (u_rc >= 0) u[idx] else u[k * g.nx + east]);
            const g_b = w_bc * (if (w_bc >= 0) u[down * g.nx + i] else u[idx]);
            const g_t = w_tc * (if (w_tc >= 0) u[idx] else u[up * g.nx + i]);
            const lap = (u[k * g.nx + east] - 2 * u[idx] + u[k * g.nx + west]) / (dx * dx) +
                (u[up * g.nx + i] - 2 * u[idx] + u[down * g.nx + i]) / (dz * dz);
            du[idx] = -(f_r - f_l) / dx - (g_t - g_b) / dz + nu * lap;
        }
    }
    for (1..g.nz) |k| {
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            const below = (k - 1) * g.nx + i;
            const above = (k + 1) * g.nx + i;
            const west = if (i == 0) g.nx - 1 else i - 1;
            const east = if (i == g.nx - 1) 0 else i + 1;
            const w_bc = 0.5 * (w[below] + w[idx]);
            const w_tc = 0.5 * (w[idx] + w[above]);
            const u_lc = 0.5 * (u[(k - 1) * g.nx + west] + u[k * g.nx + west]);
            const u_rc = 0.5 * (u[(k - 1) * g.nx + i] + u[k * g.nx + i]);
            const g_b = w_bc * (if (w_bc >= 0) w[below] else w[idx]);
            const g_t = w_tc * (if (w_tc >= 0) w[idx] else w[above]);
            const f_l = u_lc * (if (u_lc >= 0) w[k * g.nx + west] else w[idx]);
            const f_r = u_rc * (if (u_rc >= 0) w[idx] else w[k * g.nx + east]);
            const lap = (w[k * g.nx + east] - 2 * w[idx] + w[k * g.nx + west]) / (dx * dx) +
                (w[above] - 2 * w[idx] + w[below]) / (dz * dz);
            dw[idx] = -(f_r - f_l) / dx - (g_t - g_b) / dz + nu * lap;
        }
    }
}
pub fn momentumFastStep(g: grid.Grid, u: []const f32, w: []const f32, pi: []const f32, b: []const f32, du: []const f32, dw: []const f32, u_new: []f32, w_new: []f32, dt: f32) void {
    const dx = g.dx();
    const dz = g.dz();
    for (0..g.nz) |k| {
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            const east = if (i == g.nx - 1) 0 else i + 1;
            const pgf = (pi[k * g.nx + east] - pi[idx]) / dx;
            u_new[idx] = u[idx] + dt * (du[idx] - pgf);
        }
    }
    for (1..g.nz) |k| {
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            const below = (k - 1) * g.nx + i;
            const pgf = (pi[idx] - pi[below]) / dz;
            const b_face = 0.5 * (b[idx] + b[below]);
            w_new[idx] = w[idx] + dt * (dw[idx] - pgf + b_face);
        }
    }
}
pub fn applyTendency(old: []const f32, tend: []const f32, new: []f32, dt: f32) void {
    for (old, tend, new) |o, t, *n| {
        n.* = o + dt * t;
    }
}
