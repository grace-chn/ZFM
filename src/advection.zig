const grid = @import("grid.zig");
pub fn upwindStep(g: grid.Grid, T: []const f32, T_new: []f32, c: f32) void {
    for (0..g.nx) |i| {
        const left = if (i == 0) g.nx - 1 else i - 1;
        T_new[i] = T[i] - c * (T[i] - T[left]);
    }
}
