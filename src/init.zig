const grid = @import("grid.zig");
const std = @import("std");
pub fn gaussian(g: grid.Grid, T: []f32, x0: f32, z0: f32, sigma: f32, A: f32) void {
    for (0..g.nx) |i| {
        const x = g.x(i);
        const gx = A * @exp((-(x - x0) * (x - x0)) / (2 * (sigma * sigma)));
        for (0..g.nz) |k| {
            const z = g.z(k);
            T[k * g.nx + i] = gx * @exp((-(z - z0) * (z - z0)) / (2 * (sigma * sigma)));
        }
    }
}
pub fn rotatingWind(g: grid.Grid, u: []f32, w: []f32, omega: f32) void {
    for (0..g.nx) |i| {
        for (0..g.nz) |k| {
            const x = g.x(i);
            const z = g.z(k);
            const zDist = z - g.H / 2;
            const xDist = x - g.L / 2;
            const idx = k * g.nx + i;
            u[idx] = -omega * zDist;
            w[idx] = omega * xDist;
        }
    }
}
pub fn cosineBubble(g: grid.Grid, b: []f32, xc: f32, zc: f32, xr: f32, zr: f32, amp: f32) void {
    for (0..g.nz) |k| {
        for (0..g.nx) |i| {
            const x = g.x(i);
            const z = g.z(k);
            const dx_s = (x - xc) / xr;
            const dz_s = (z - zc) / zr;
            const L = @sqrt(dx_s * dx_s + dz_s * dz_s);
            if (L <= 1.0) {
                const c = @cos(std.math.pi * L / 2);
                b[k * g.nx + i] = amp * c * c;
            } else {
                b[k * g.nx + i] = 0.0;
            }
        }
    }
}
