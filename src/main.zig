const std = @import("std");
const Io = std.Io;
const ZFM = @import("ZFM");
const grid = @import("grid.zig");
pub fn main(init: std.process.Init) !void {
    const io = init.io;
    const g = grid.Grid{ .nx = 100, .L = 100.0 };
    const alloc = init.arena.allocator();
    const T = try alloc.alloc(f32, g.nx);
    @memset(T, 0.0);
    std.debug.print("T.len = {}", .{T.len});
    const x0: f32 = g.L / 2;
    const sigma: f32 = 5.0;
    const A: f32 = 1.0;
    for (0..T.len) |i| {
        const x = g.x(i);
        T[i] = A * @exp((-(x - x0) * (x - x0)) / (2 * (sigma * sigma)));
    }
    const file = try std.Io.Dir.cwd().createFile(io, "output/T_initial.bin", .{});
    defer file.close(io);
    try file.writeStreamingAll(io, std.mem.sliceAsBytes(T));
}
