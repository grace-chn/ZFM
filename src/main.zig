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
    const g = grid.Grid{ .nx = 100, .L = 100.0 };
    const alloc = init.arena.allocator();
    var T = try alloc.alloc(f32, g.nx);
    var T_new = try alloc.alloc(f32, g.nx);
    const x0: f32 = g.L / 2;
    const sigma: f32 = 5.0;
    const A: f32 = 1.0;
    init_cond.gaussian(g, T, x0, sigma, A);
    try output.writeField(io, "output/T_initial.bin", T);
    const kappa: f32 = 0.5;
    const dt: f32 = 0.5;
    const r: f32 = kappa * dt / (g.dx() * g.dx());
    const t_end: f32 = 100.0;
    const n_steps: usize = @round(t_end / dt);
    for (0..n_steps) |_| {
        diffusion.diffusionStep(g, T, T_new, r);
        std.mem.swap([]f32, &T, &T_new);
    }
    try output.writeField(io, "output/T_final.bin", T);

    const peak = std.mem.max(f32, T);
    const peak_i = std.mem.indexOfMax(f32, T);
    var total: f32 = 0.0;
    for (T) |val| total += val;
    total *= g.dx();
    std.debug.print("r = {d}, steps = {d}\n", .{ r, n_steps });
    std.debug.print("peak = {d:.4} at cell {d}, total = {d:.4}\n", .{ peak, peak_i, total });
}
