const std = @import("std");
const grid = @import("grid.zig");
pub const g_acc: f64 = 9.81;
pub const cp: f64 = 1004.0;
pub const rd: f64 = 287.0;
pub const cv: f64 = cp - rd;
pub const gamma: f64 = cp / cv;
pub const p00: f64 = 100000.0;
pub const BaseState = struct {
    theta: []f64,
    exner: []f64,
    p: []f64,
    rho: []f64,
    rho_theta: []f64,
    rho_w: []f64,
    pub fn init(gr: grid.Grid, alloc: std.mem.Allocator, theta0: f64) !BaseState {
        const nz = gr.nz;
        const bs = BaseState{
            .theta = try alloc.alloc(f64, nz),
            .exner = try alloc.alloc(f64, nz),
            .p = try alloc.alloc(f64, nz),
            .rho = try alloc.alloc(f64, nz),
            .rho_theta = try alloc.alloc(f64, nz),
            .rho_w = try alloc.alloc(f64, nz + 1),
        };
        for (0..nz) |k| {
            const z = gr.z(k);
            const ex = 1.0 - g_acc * z / (cp * theta0);
            const p = p00 * std.math.pow(f64, ex, cp / rd);
            const rho = p / (rd * theta0 * ex);
            bs.theta[k] = theta0;
            bs.exner[k] = ex;
            bs.p[k] = p;
            bs.rho[k] = rho;
            bs.rho_theta[k] = rho * theta0;
        }
        for (0..nz + 1) |k| {
            const z = gr.zw(k);
            const ex = 1.0 - g_acc * z / (cp * theta0);
            const p = p00 * std.math.pow(f64, ex, cp / rd);
            bs.rho_w[k] = p / (rd * theta0 * ex);
        }
        return bs;
    }
};
pub fn pressure(rho_theta: f64) f64 {
    return p00 * std.math.pow(f64, rd * rho_theta / p00, gamma);
}
