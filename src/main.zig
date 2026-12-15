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
    _ = io;
    const g = grid.Grid{ .nx = 100, .L = 20000.0, .nz = 50, .H = 10000.0 };
    const alloc = init.arena.allocator();
    const u = try alloc.alloc(f32, g.nx * g.nz);
    const u_new = try alloc.alloc(f32, g.nx * g.nz);
    const w = try alloc.alloc(f32, g.nx * (g.nz + 1));
    const w_new = try alloc.alloc(f32, g.nx * (g.nz + 1));
    const b = try alloc.alloc(f32, g.nx * g.nz);
    const b_new = try alloc.alloc(f32, g.nx * g.nz);
    const pi = try alloc.alloc(f32, g.nx * g.nz);
    const pi_new = try alloc.alloc(f32, g.nx * g.nz);
    @memset(u, 0.0);
    @memset(u_new, 0.0);
    @memset(w, 0.0);
    @memset(w_new, 0.0);
    @memset(pi, 0.0);
    @memset(pi_new, 0.0);
    const x0: f32 = 10000;
    const z0: f32 = 2000;
    const sigma: f32 = 1000;
    const A: f32 = 0.065; // m*s^-2
    init_cond.gaussian(g, b, x0, z0, sigma, A);
    _ = b_new;
    const b_peak = std.mem.max(f32, b);
    const b_idx = std.mem.indexOfMax(f32, b);
    const b_i = b_idx % g.nx;
    const b_k = b_idx / g.nx;
    std.debug.print("b peak = {d:.4} at (i = {d}, k = {d}), w.len = {d}\n", .{ b_peak, b_i, b_k, w.len });
}
