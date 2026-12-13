const grid = @import("grid.zig");
pub fn gaussian(g: grid.Grid, T: []f32, x0: f32, sigma: f32, A: f32) void {
    for (0..T.len) |i| {
        const x = g.x(i);
        T[i] = A * @exp((-(x - x0) * (x - x0)) / (2 * (sigma * sigma)));
    }
}
