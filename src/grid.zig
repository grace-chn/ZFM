const std = @import("std");
pub const Grid = struct {
    nx: usize,
    nz: usize,
    L: f64,
    H: f64,
    z_face: []f64,
    z_center: []f64,
    dz_c: []f64,
    dz_w: []f64,
    pub fn initUniform(alloc: std.mem.Allocator, nx: usize, nz: usize, L: f64, H: f64) !Grid {
        const d = H / @as(f64, @floatFromInt(nz));
        const z_face = try alloc.alloc(f64, nz + 1);
        errdefer alloc.free(z_face);
        const z_center = try alloc.alloc(f64, nz);
        errdefer alloc.free(z_center);
        const dz_c = try alloc.alloc(f64, nz);
        errdefer alloc.free(dz_c);
        const dz_w = try alloc.alloc(f64, nz + 1);
        errdefer alloc.free(dz_w);
        for (0..nz + 1) |k| {
            const k_f: f64 = @floatFromInt(k);
            z_face[k] = k_f * d;
            dz_w[k] = d;
        }
        dz_w[0] = 0.5 * d;
        dz_w[nz] = 0.5 * d;
        for (0..nz) |k| {
            const k_f: f64 = @floatFromInt(k);
            z_center[k] = (k_f + 0.5) * d;
            dz_c[k] = d;
        }
        return Grid{
            .nx = nx,
            .nz = nz,
            .L = L,
            .H = H,
            .z_face = z_face,
            .z_center = z_center,
            .dz_c = dz_c,
            .dz_w = dz_w,
        };
    }
    fn stretchedDepth(dz0: f64, r: f64, nz: usize) f64 {
        var total: f64 = 0.0;
        var t = dz0;
        for (0..nz) |_| {
            total += t;
            t *= r;
        }
        return total;
    }
    pub fn initStretched(alloc: std.mem.Allocator, nx: usize, nz: usize, L: f64, H: f64, dz0: f64) !Grid {
        if (dz0 * @as(f64, @floatFromInt(nz)) >= H) return error.BottomLayerTooThick;
        var lo: f64 = 1.0;
        var hi: f64 = 2.0;
        while (stretchedDepth(dz0, hi, nz) < H) hi *= 2.0;
        for (0..100) |_| {
            const mid = 0.5 * (lo + hi);
            if (stretchedDepth(dz0, mid, nz) < H) lo = mid else hi = mid;
        }
        const r = 0.5 * (lo + hi);
        const z_face = try alloc.alloc(f64, nz + 1);
        errdefer alloc.free(z_face);
        const z_center = try alloc.alloc(f64, nz);
        errdefer alloc.free(z_center);
        const dz_c = try alloc.alloc(f64, nz);
        errdefer alloc.free(dz_c);
        const dz_w = try alloc.alloc(f64, nz + 1);
        errdefer alloc.free(dz_w);
        z_face[0] = 0.0;
        var t = dz0;
        for (0..nz) |k| {
            z_face[k + 1] = z_face[k] + t;
            t *= r;
        }
        z_face[nz] = H;
        for (0..nz) |k| {
            dz_c[k] = z_face[k + 1] - z_face[k];
            z_center[k] = 0.5 * (z_face[k] + z_face[k + 1]);
        }
        dz_w[0] = z_center[0] - z_face[0];
        for (1..nz) |k| dz_w[k] = z_center[k] - z_center[k - 1];
        dz_w[nz] = z_face[nz] - z_center[nz - 1];
        return Grid{
            .nx = nx,
            .nz = nz,
            .L = L,
            .H = H,
            .z_face = z_face,
            .z_center = z_center,
            .dz_c = dz_c,
            .dz_w = dz_w,
        };
    }
    pub fn deinit(self: Grid, alloc: std.mem.Allocator) void {
        alloc.free(self.z_face);
        alloc.free(self.z_center);
        alloc.free(self.dz_c);
        alloc.free(self.dz_w);
    }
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
        return self.z_center[k];
    }
    pub fn xu(self: Grid, i: usize) f64 {
        const i_f: f64 = @floatFromInt(i);
        return (i_f + 1) * self.dx();
    }
    pub fn zw(self: Grid, k: usize) f64 {
        return self.z_face[k];
    }
    pub fn wAbove(self: Grid, m: usize) f64 {
        return 0.5 * self.dz_c[m - 1] / self.dz_w[m];
    }
    pub fn wBelow(self: Grid, m: usize) f64 {
        return 0.5 * self.dz_c[m] / self.dz_w[m];
    }
    pub fn wrapX(self: Grid, i: usize, offset: isize) usize {
        const shifted: isize = @as(isize, @intCast(i)) + offset;
        const n: isize = @intCast(self.nx);
        return @intCast(@mod(shifted, n));
    }
};
