const std = @import("std");
pub fn writeField(io: std.Io, path: []const u8, T: []const f32) !void {
    const file = try std.Io.Dir.cwd().createFile(io, path, .{});
    defer file.close(io);
    try file.writeStreamingAll(io, std.mem.sliceAsBytes(T));
}
