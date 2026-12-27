const std = @import("std");
const grid = @import("grid.zig");
const base_state = @import("base_state.zig");
const init_cond = @import("init.zig");
const output = @import("output.zig");
pub fn run(g: grid.Grid, alloc: std.mem.Allocator, io: std.Io) !void {
    const n = g.nx * g.nz;
    const base = try base_state.BaseState.init(g, alloc, 300.0);
    const rho = try alloc.alloc(f64, n);
    const rho_theta = try alloc.alloc(f64, n);
    const U = try alloc.alloc(f64, n);
    const W = try alloc.alloc(f64, g.nx * (g.nz + 1));
    @memset(U, 0.0);
    @memset(W, 0.0);
    const t_prime = try alloc.alloc(f64, n);
    init_cond.cosineBubble(g, t_prime, 25600.0, 3000.0, 4000.0, 2000.0, -15.0);
    init_cond.strakaCompressible(g, base, t_prime, rho, rho_theta);
    var max_dTheta: f64 = 0.0;
    var max_pprime: f64 = 0.0;
    var min_thp: f64 = 0.0;
    var min_thp_idx: usize = 0;
    var max_rhop: f64 = 0.0;
    var max_ground: f64 = 0.0;
    for (0..g.nz) |k| {
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            const th_prime = rho_theta[idx] / rho[idx] - base.theta[k];
            const p_prime = base_state.pressure(rho_theta[idx]) - base.p[k];
            const rho_prime = rho[idx] - base.rho[k];

            max_dTheta = @max(max_dTheta, @abs(rho_theta[idx] - base.rho_theta[k]));
            max_pprime = @max(max_pprime, @abs(p_prime));
            max_rhop = @max(max_rhop, rho_prime);
            if (th_prime < min_thp) {
                min_thp = th_prime;
                min_thp_idx = idx;
            }
            if (k == 0) max_ground = @max(max_ground, @abs(th_prime));
        }
    }
    std.debug.print("max |Theta - Theta_bar| = {e}\n", .{max_dTheta});
    std.debug.print("max |p'| = {e} Pa\n", .{max_pprime});
    std.debug.print("coldest theta' = {d:.3} K at (i = {d}, k = {d})\n", .{ min_thp, min_thp_idx % g.nx, min_thp_idx / g.nx });
    std.debug.print("largest rho' = {d:.4} kg/m3\n", .{max_rhop});
    std.debug.print("largest |theta'| at ground = {e}\n", .{max_ground});
    try output.writeField(io, "output/rho_initial.bin", rho);
}
