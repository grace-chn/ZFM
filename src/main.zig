const std = @import("std");
const Io = std.Io;
const ZFM = @import("ZFM");
const grid = @import("grid.zig");
const init_cond = @import("init.zig");
const output = @import("output.zig");
const advection = @import("advection.zig");
const diffusion = @import("diffusion.zig");
const dynamics = @import("dynamics.zig");
pub fn main(init: std.process.Init) !void {
    const io = init.io;
    const g = grid.Grid{ .nx = 512, .L = 51200.0, .nz = 64, .H = 6400.0 };
    const alloc = init.arena.allocator();
    var u = try alloc.alloc(f32, g.nx * g.nz);
    var u_new = try alloc.alloc(f32, g.nx * g.nz);
    var w = try alloc.alloc(f32, g.nx * (g.nz + 1));
    var w_new = try alloc.alloc(f32, g.nx * (g.nz + 1));
    var b = try alloc.alloc(f32, g.nx * g.nz);
    var b_new = try alloc.alloc(f32, g.nx * g.nz);
    var pi = try alloc.alloc(f32, g.nx * g.nz);
    var pi_new = try alloc.alloc(f32, g.nx * g.nz);
    @memset(u, 0.0);
    @memset(u_new, 0.0);
    @memset(w, 0.0);
    @memset(w_new, 0.0);
    @memset(pi, 0.0);
    @memset(pi_new, 0.0);
    const du = try alloc.alloc(f32, g.nx * g.nz);
    const dw = try alloc.alloc(f32, g.nx * (g.nz + 1));
    const db = try alloc.alloc(f32, g.nx * g.nz);
    @memset(dw, 0.0);
    init_cond.cosineBubble(g, b, 25600.0, 3000.0, 4000.0, 2000.0, -0.5426);
    const b_peak = std.mem.min(f32, b);
    const b_idx = std.mem.indexOfMin(f32, b);
    const b_i = b_idx % g.nx;
    const b_k = b_idx / g.nx;
    std.debug.print("b peak = {d:.4} at (i = {d}, k = {d}), w.len = {d}\n", .{ b_peak, b_i, b_k, w.len });
    var b_sum_start: f32 = 0.0;
    for (b) |val| b_sum_start += val;
    const dt: f32 = 0.25;
    const cs2: f32 = 150 * 150;
    const nu: f32 = 75.0;
    const n_steps: usize = 3600;
    const alphas = [_]f32{ 1.0 / 3.0, 0.5, 1.0 };
    for (0..n_steps) |_| {
        @memcpy(u_new, u);
        @memcpy(w_new, w);
        @memcpy(pi_new, pi);
        @memcpy(b_new, b);
        for (alphas) |a| {
            const dts = a * dt;
            dynamics.momentumSlowTendency(g, u_new, w_new, du, dw, nu);
            advection.scalarTendency(g, b_new, db, u_new, w_new, nu);
            dynamics.momentumFastStep(g, u, w, pi, b_new, du, dw, u_new, w_new, dts);
            dynamics.pressureStep(g, pi, u_new, w_new, pi_new, cs2, dts);
            dynamics.applyTendency(b, db, b_new, dts);
        }
        std.mem.swap([]f32, &u, &u_new);
        std.mem.swap([]f32, &w, &w_new);
        std.mem.swap([]f32, &pi, &pi_new);
        std.mem.swap([]f32, &b, &b_new);
    }
    const b_peak_end = std.mem.min(f32, b);
    const b_idx_end = std.mem.indexOfMin(f32, b);
    var b_sum_end: f32 = 0.0;
    for (b) |val| b_sum_end += val;
    std.debug.print("warmest b = {e}\n", .{std.mem.max(f32, b)});
    std.debug.print("b peak = {d:.4} at (i = {d}, k = {d})\n", .{ b_peak_end, b_idx_end % g.nx, b_idx_end / g.nx });
    std.debug.print("sum of b: start = {d:.4}, end = {d:.4}\n", .{ b_sum_start, b_sum_end });
    const w_max = std.mem.max(f32, w);
    const w_max_idx = std.mem.indexOfMax(f32, w);
    const w_min = std.mem.min(f32, w);
    std.debug.print("w max = {d:.4} at (i = {d}, k = {d}), w min = {d:.4}\n", .{ w_max, w_max_idx % g.nx, w_max_idx / g.nx, w_min });
    var boundary_max: f32 = 0.0;
    for (0..g.nx) |i| {
        boundary_max = @max(boundary_max, @abs(w[i]));
        boundary_max = @max(boundary_max, @abs(w[g.nz * g.nx + i]));
    }
    std.debug.print("largest |w| on floor and lid = {e}\n", .{boundary_max});
    var pi_sum: f32 = 0.0;
    var pi_absmax: f32 = 0.0;
    for (pi) |val| {
        pi_sum += val;
        pi_absmax = @max(pi_absmax, @abs(val));
    }
    std.debug.print("sum of pi = {e}, largest |pi| = {e}\n", .{ pi_sum, pi_absmax });
    std.debug.print("b[128] = {d:.4}\n", .{b[128]});
    // front position: rightmost ground cell colder than -1 K
    const threshold: f32 = -9.81 / 300.0;
    var front_i: usize = g.nx / 2;
    for (g.nx / 2..g.nx) |i| {
        if (b[i] <= threshold) front_i = i;
    }
    // interpolate between the last cold cell and the next one
    var front_x = g.x(front_i);
    if (front_i + 1 < g.nx) {
        const b0 = b[front_i]; // last cell at or below the threshold
        const b1 = b[front_i + 1]; // first cell above it
        if (b0 <= threshold and b1 > threshold) {
            front_x += g.dx() * (b0 - threshold) / (b0 - b1);
        }
    }
    const front_dist = front_x - g.L / 2;
    std.debug.print("front position = {d:.3} km from centre\n", .{front_dist / 1000.0});
    try output.writeField(io, "output/b_final.bin", b);
    try output.writeField(io, "output/w_final.bin", w);
}
