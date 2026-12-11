const std = @import("std");
const Io = std.Io;
const ZFM = @import("ZFM");
const nx: usize = 100;
pub fn main(init: std.process.Init) !void {
    const alloc = init.arena.allocator();
    const io = init.io;
    const T = try alloc.alloc(f32, nx);
    @memset(T, 0.0);
    std.debug.print("T.len = {}", .{T.len});
    const L: f32 = 100;
    const dx: f32 = L / @as(f32, @floatFromInt(nx));
    const x0: f32 = L / 2;
    const sigma: f32 = 5.0;
    const A: f32 = 1.0;
    for (0..T.len) |i| {
        const i_f: f32 = @floatFromInt(i);
        const x: f32 = (i_f + 0.5) * dx;
        T[i] = A * @exp((-(x - x0) * (x - x0)) / (2 * (sigma * sigma)));
    }
    const file = try std.Io.Dir.cwd().createFile(io, "output/T_initial.bin", .{});
    defer file.close(io);
    try file.writeStreamingAll(io, std.mem.sliceAsBytes(T));
}
