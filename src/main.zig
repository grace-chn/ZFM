const std = @import("std");
const grid = @import("grid.zig");
const base_state = @import("base_state.zig");
const compressible = @import("compressible.zig");
pub fn main(init: std.process.Init) !void {
    const io = init.io;
    const alloc = init.arena.allocator();
    const g = grid.Grid{ .nx = 1024, .L = 51200.0, .nz = 128, .H = 6400.0 };
    try compressible.run(g, alloc, io);
}
