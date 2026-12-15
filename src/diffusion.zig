const grid = @import("grid.zig");
pub fn diffusionStep(g: grid.Grid, T: []const f32, T_new: []f32, r: f32) void {
    for (0..g.nx) |i| {
        const left = if (i == 0) g.nx - 1 else i - 1;
        const right: usize = if (i == g.nx - 1) 0 else i + 1;
        T_new[i] = T[i] + r * (T[right] - 2 * T[i] + T[left]);
    }
}
