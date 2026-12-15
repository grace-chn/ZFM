const grid = @import("grid.zig");
pub fn upwindStep(g: grid.Grid, T: []const f32, T_new: []f32, c: f32) void {
    for (0..g.nx) |i| {
        const left = if (i == 0) g.nx - 1 else i - 1;
        T_new[i] = T[i] - c * (T[i] - T[left]);
    }
}
pub fn upwindStep2D(g: grid.Grid, T: []const f32, T_new: []f32, u: []const f32, w: []const f32, dt: f32) void {
    const dx = g.dx();
    const dz = g.dz();
    for (0..g.nx) |i| {
        for (0..g.nz) |k| {
            const idx = k * g.nx + i;
            const west = if (i == 0) g.nx - 1 else i - 1;
            const down = if (k == 0) g.nz - 1 else k - 1;
            T_new[idx] = T[idx] - dt * (u[idx] * (T[idx] - T[k * g.nx + west]) / dx + w[idx] * (T[idx] - T[down * g.nx + i]) / dz);
        }
    }
}
