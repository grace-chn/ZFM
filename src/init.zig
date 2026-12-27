const grid = @import("grid.zig");
const std = @import("std");
const base_state = @import("base_state.zig");
pub fn gaussian(g: grid.Grid, T: []f64, x0: f64, z0: f64, sigma: f64, A: f64) void {
    for (0..g.nx) |i| {
        const x = g.x(i);
        const gx = A * @exp((-(x - x0) * (x - x0)) / (2 * (sigma * sigma)));
        for (0..g.nz) |k| {
            const z = g.z(k);
            T[k * g.nx + i] = gx * @exp((-(z - z0) * (z - z0)) / (2 * (sigma * sigma)));
        }
    }
}
pub fn rotatingWind(g: grid.Grid, u: []f64, w: []f64, omega: f64) void {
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
pub fn cosineBubble(g: grid.Grid, b: []f64, xc: f64, zc: f64, xr: f64, zr: f64, amp: f64) void {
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
pub fn strakaCompressible(g: grid.Grid, base: base_state.BaseState, t_prime: []const f64, rho: []f64, rho_theta: []f64) void {
    for (0..g.nz) |k| {
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            const theta = base.theta[k] + t_prime[idx] / base.exner[k];
            rho_theta[idx] = base.rho_theta[k];
            rho[idx] = rho_theta[idx] / theta;
        }
    }
}
