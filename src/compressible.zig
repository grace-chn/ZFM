const std = @import("std");
const grid = @import("grid.zig");
const base_state = @import("base_state.zig");
const init_cond = @import("init.zig");
const output = @import("output.zig");
const compressible_dynamics = @import("compressible_dynamics.zig");
const dynamics = @import("dynamics.zig");
pub fn run(g: grid.Grid, alloc: std.mem.Allocator, io: std.Io) !void {
    const n = g.nx * g.nz;
    const nw = g.nx * (g.nz + 1);
    // ---------------- settings ----------------
    const bubble_amp: f64 = -15.0;
    const dt: f64 = 0.075;
    const t_end: f64 = 900.0;
    const n_steps: usize = @round(t_end / dt);
    const nu: f64 = 75.0;
    const alphas = [_]f64{ 1.0 / 3.0, 0.5, 1.0 };
    // ---------------- base state ----------------
    const base = try base_state.BaseState.init(g, alloc, 300.0);
    // ---------------- prognostic arrays (time n and RK3 stage) ----------------
    var rho = try alloc.alloc(f64, n);
    var rho_theta = try alloc.alloc(f64, n);
    var U = try alloc.alloc(f64, n);
    var W = try alloc.alloc(f64, nw);
    var rho_s = try alloc.alloc(f64, n);
    var rho_theta_s = try alloc.alloc(f64, n);
    var U_s = try alloc.alloc(f64, n);
    var W_s = try alloc.alloc(f64, nw);
    @memset(U, 0.0);
    @memset(W, 0.0);
    // ---------------- diagnostics and tendencies ----------------
    const u = try alloc.alloc(f64, n);
    const w = try alloc.alloc(f64, nw);
    const theta = try alloc.alloc(f64, n);
    const p_prime = try alloc.alloc(f64, n);
    const drho = try alloc.alloc(f64, n);
    const drho_theta = try alloc.alloc(f64, n);
    const dU = try alloc.alloc(f64, n);
    const dW = try alloc.alloc(f64, nw);
    @memset(w, 0.0);
    @memset(dW, 0.0); // floor and lid rows are never written, so they stay 0
    // ---------------- initial state (Straka) ----------------
    const t_prime = try alloc.alloc(f64, n);
    init_cond.cosineBubble(g, t_prime, 25600.0, 3000.0, 4000.0, 2000.0, bubble_amp);
    init_cond.strakaCompressible(g, base, t_prime, rho, rho_theta);

    var mass_start: f64 = 0.0;
    var heat_start: f64 = 0.0;
    for (0..g.nz) |k| {
        const dzk = g.dz_c[k];
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            mass_start += rho[idx] * dzk;
            heat_start += rho_theta[idx] * dzk;
        }
    }
    std.debug.print("bubble = {d} K, dt = {d} s, steps = {d}\n", .{ bubble_amp, dt, n_steps });
    // ---------------- RK3 time loop ----------------
    for (0..n_steps) |_| {
        // stages start from the state at time n
        @memcpy(rho_s, rho);
        @memcpy(rho_theta_s, rho_theta);
        @memcpy(U_s, U);
        @memcpy(W_s, W);
        for (alphas) |a| {
            const dts = a * dt;
            // diagnostics and tendencies from the current stage estimate
            compressible_dynamics.diagnose(g, base, rho_s, U_s, W_s, rho_theta_s, u, w, theta, p_prime);
            compressible_dynamics.massTendency(g, U_s, W_s, drho);
            compressible_dynamics.thetaTendency(g, U_s, W_s, theta, rho_s, nu, drho_theta);
            compressible_dynamics.uTendency(g, U_s, W_s, u, p_prime, rho_s, nu, dU);
            compressible_dynamics.wTendency(g, U_s, W_s, w, p_prime, rho_s, base, nu, dW);
            // stage = time-n value + alpha * dt * tendency
            dynamics.applyTendency(rho, drho, rho_s, dts);
            dynamics.applyTendency(rho_theta, drho_theta, rho_theta_s, dts);
            dynamics.applyTendency(U, dU, U_s, dts);
            dynamics.applyTendency(W, dW, W_s, dts);
        }
        std.mem.swap([]f64, &rho, &rho_s);
        std.mem.swap([]f64, &rho_theta, &rho_theta_s);
        std.mem.swap([]f64, &U, &U_s);
        std.mem.swap([]f64, &W, &W_s);
    }
    // ---------------- checks ----------------
    compressible_dynamics.diagnose(g, base, rho, U, W, rho_theta, u, w, theta, p_prime);
    var mass_end: f64 = 0.0;
    var heat_end: f64 = 0.0;
    for (0..g.nz) |k| {
        const dzk = g.dz_c[k];
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            mass_end += rho[idx] * dzk;
            heat_end += rho_theta[idx] * dzk;
        }
    }
    var max_U: f64 = 0.0;
    for (U) |val| max_U = @max(max_U, @abs(val));
    var max_W: f64 = 0.0;
    for (W) |val| max_W = @max(max_W, @abs(val));
    var min_thp: f64 = 0.0;
    var min_idx: usize = 0;
    var max_thp: f64 = 0.0;
    var max_idx: usize = 0;
    for (0..g.nz) |k| {
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            const thp = theta[idx] - base.theta[k];
            if (thp < min_thp) {
                min_thp = thp;
                min_idx = idx;
            }
            if (thp > max_thp) {
                max_thp = thp;
                max_idx = idx;
            }
        }
    }
    std.debug.print("mass:  start = {d:.6}, end = {d:.6}, rel change = {e}\n", .{ mass_start, mass_end, (mass_end - mass_start) / mass_start });
    std.debug.print("rho*theta: start = {d:.6}, end = {d:.6}, rel change = {e}\n", .{ heat_start, heat_end, (heat_end - heat_start) / heat_start });
    std.debug.print("max |U| = {e}, max |W| = {e}\n", .{ max_U, max_W });
    std.debug.print("w max = {d:.4}, w min = {d:.4} m/s\n", .{ std.mem.max(f64, w), std.mem.min(f64, w) });
    std.debug.print("coldest theta' = {d:.4} K at (i = {d}, k = {d})\n", .{ min_thp, min_idx % g.nx, min_idx / g.nx });
    std.debug.print("warmest theta' = {d:.4} K at (i = {d}, k = {d})\n", .{ max_thp, max_idx % g.nx, max_idx / g.nx });
    // front position: rightmost ground cell with theta' <= -1 K, interpolated
    const threshold: f64 = -1.0;
    var front_i: usize = g.nx / 2;
    for (g.nx / 2..g.nx) |i| {
        if (theta[i] - base.theta[0] <= threshold) front_i = i;
    }
    var front_x = g.x(front_i);
    if (front_i + 1 < g.nx) {
        const t0 = theta[front_i] - base.theta[0];
        const t1 = theta[front_i + 1] - base.theta[0];
        if (t0 <= threshold and t1 > threshold) {
            front_x += g.dx() * (t0 - threshold) / (t0 - t1);
        }
    }
    std.debug.print("front position = {d:.3} km from centre\n", .{(front_x - g.L / 2) / 1000.0});
    // ---------------- output ----------------
    for (0..g.nz) |k| {
        for (0..g.nx) |i| theta[k * g.nx + i] -= base.theta[k]; // store theta' for plotting
    }
    try output.writeField(io, "output/theta_prime_final.bin", theta);
    try output.writeField(io, "output/w_final.bin", w);
    try output.writeField(io, "output/z_face.bin", g.z_face);
}
