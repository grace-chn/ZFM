pub const Grid = struct {
    nx: usize,
    nz: usize,
    L: f64,
    H: f64,
    pub fn dx(self: Grid) f64 {
        return self.L / @as(f64, @floatFromInt(self.nx));
    }
    pub fn dz(self: Grid) f64 {
        return self.H / @as(f64, @floatFromInt(self.nz));
    }
    pub fn x(self: Grid, i: usize) f64 {
        const i_f: f64 = @floatFromInt(i);
        return (i_f + 0.5) * self.dx();
    }
    pub fn z(self: Grid, k: usize) f64 {
        const k_f: f64 = @floatFromInt(k);
        return (k_f + 0.5) * self.dz();
    }
    pub fn xu(self: Grid, i: usize) f64 {
        const i_f: f64 = @floatFromInt(i);
        return (i_f + 1) * self.dx();
    }
    pub fn zw(self: Grid, k: usize) f64 {
        const k_f: f64 = @floatFromInt(k);
        return k_f * self.dz();
    }
    pub fn wrapX(self: Grid, i: usize, offset: isize) usize {
        const shifted: isize = @as(isize, @intCast(i)) + offset;
        const n: isize = @intCast(self.nx);
        return @intCast(@mod(shifted, n));
    }
};
