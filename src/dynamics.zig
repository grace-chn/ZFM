const grid = @import("grid.zig");
pub fn momentumStep(g: grid.Grid, u: []const f32, w: []const f32, pi: []const f32, b: []const f32, u_new: []f32, w_new: []f32, dt: f32) void {
    const dx = g.dx();
    const dz = g.dz();
    for (0..g.nz) |k| {
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            const east = if (i == g.nx - 1) 0 else i + 1;
            u_new[idx] = u[idx] - dt * (pi[k * g.nx + east] - pi[idx]) / dx;
        }
    }
    for (1..g.nz) |k| {
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            const below = (k - 1) * g.nx + i;
            const b_face = 0.5 * (b[idx] + b[below]);
            w_new[idx] = w[idx] + dt * (-(pi[idx] - pi[below]) / dz + b_face);
        }
    }
}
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
