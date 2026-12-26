pub const Grid = struct {
    nx: usize,
    nz: usize,
    L: f32,
    H: f32,
    pub fn dx(self: Grid) f32 {
        return self.L / @as(f32, @floatFromInt(self.nx));
    }
    pub fn dz(self: Grid) f32 {
        return self.H / @as(f32, @floatFromInt(self.nz));
    }
    pub fn x(self: Grid, i: usize) f32 {
        const i_f: f32 = @floatFromInt(i);
        return (i_f + 0.5) * self.dx();
    }
    pub fn z(self: Grid, k: usize) f32 {
        const k_f: f32 = @floatFromInt(k);
        return (k_f + 0.5) * self.dz();
    }
    pub fn xu(self: Grid, i: usize) f32 {
        const i_f: f32 = @floatFromInt(i);
        return (i_f + 1) * self.dx();
    }
    pub fn zw(self: Grid, k: usize) f32 {
        const k_f: f32 = @floatFromInt(k);
        return k_f * self.dz();
    }
    pub fn wrapX(self: Grid, i: usize, offset: isize) usize {
        const shifted: isize = @as(isize, @intCast(i)) + offset;
        const n: isize = @intCast(self.nx);
        return @intCast(@mod(shifted, n));
    }
};
