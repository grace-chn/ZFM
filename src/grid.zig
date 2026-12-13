pub const Grid = struct {
    nx: usize,
    L: f32,
    pub fn dx(self: Grid) f32 {
        return self.L / @as(f32, @floatFromInt(self.nx));
    }
    pub fn x(self: Grid, i: usize) f32 {
        const i_f: f32 = @floatFromInt(i);
        return (i_f + 0.5) * self.dx();
    }
};
