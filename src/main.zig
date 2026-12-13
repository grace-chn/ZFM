const std = @import("std");
const Io = std.Io;
const ZFM = @import("ZFM");
const grid = @import("grid.zig");
const init_cond = @import("init.zig");
const output = @import("output.zig");
pub fn main(init: std.process.Init) !void {
    const io = init.io;
    const g = grid.Grid{ .nx = 100, .L = 100.0 };
    const alloc = init.arena.allocator();
    const T = try alloc.alloc(f32, g.nx);
    const x0: f32 = g.L / 2;
    const sigma: f32 = 5.0;
    const A: f32 = 1.0;
    init_cond.gaussian(g, T, x0, sigma, A);
    try output.writeField(io, "output/T_initial.bin", T);
}
