const std = @import("std");
const Io = std.Io;
const ZFM = @import("ZFM");
const grid = @import("grid.zig");
const init_cond = @import("init.zig");
const output = @import("output.zig");
const advection = @import("advection.zig");
const diffusion = @import("diffusion.zig");
pub fn main(init: std.process.Init) !void {
    const io = init.io;
    const g = grid.Grid{ .nx = 100, .L = 100.0, .nz = 100, .H = 100.0 };
    const alloc = init.arena.allocator();
    var T = try alloc.alloc(f32, g.nx * g.nz);
    var T_new = try alloc.alloc(f32, g.nx * g.nz);
    const x0: f32 = g.L / 2;
    // const z0: f32 = g.H / 2;
    const z0: f32 = 75;
    const sigma: f32 = 5.0;
    const A: f32 = 1.0;
    init_cond.gaussian(g, T, x0, z0, sigma, A);
    const omega: f32 = 2 * std.math.pi / 200.0;
    try output.writeField(io, "output/T_initial.bin", T);
    const u = try alloc.alloc(f32, g.nx * g.nz);
    const w = try alloc.alloc(f32, g.nx * g.nz);
    init_cond.rotatingWind(g, u, w, omega);
    // const kappa: f32 = 0.5;
    const dt: f32 = 0.125;
    // const r: f32 = kappa * dt / (g.dx() * g.dx());
    const t_end: f32 = 200.0;
    const n_steps: usize = @round(t_end / dt);
    for (0..n_steps) |_| {
        advection.upwindStep2D(g, T, T_new, u, w, dt);
        //     diffusion.diffusionStep(g, T, T_new, r);
        std.mem.swap([]f32, &T, &T_new);
    }
    try output.writeField(io, "output/T_final.bin", T);

    const peak = std.mem.max(f32, T);
    const peak_i = std.mem.indexOfMax(f32, T);
    var total: f32 = 0.0;
    for (T) |val| total += val;
    total *= g.dx() * g.dz();
    // std.debug.print("r = {d}, steps = {d}\n", .{ r, n_steps });
    std.debug.print("peak = {d:.4} at cell {d}, total = {d:.4}\n", .{ peak, peak_i, total });
}
