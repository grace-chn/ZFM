const std = @import("std");
const grid = @import("grid.zig");
const base_state = @import("base_state.zig");
const compressible = @import("compressible.zig");
pub fn main(init: std.process.Init) !void {
    const io = init.io;
    const alloc = init.arena.allocator();
    const g = try grid.Grid.initStretched(alloc, 1024, 41, 51200.0, 6400.0, 50.0);
    defer g.deinit(alloc);
    try compressible.run(g, alloc, io);
}
