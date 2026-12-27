const grid = @import("grid.zig");
const base_state = @import("base_state.zig");
const advection = @import("advection.zig");
pub fn diagnose(g: grid.Grid, base: base_state.BaseState, rho: []const f64, U: []const f64, W: []const f64, rho_theta: []const f64, u: []f64, w: []f64, theta: []f64, p_prime: []f64) void {
    for (0..g.nz) |k| {
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            theta[idx] = rho_theta[idx] / rho[idx];
            p_prime[idx] = base_state.pressure(rho_theta[idx]) - base.p[k];
        }
    }
    for (0..g.nz) |k| {
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            const east = if (i == g.nx - 1) 0 else i + 1;
            const rho_face = 0.5 * (rho[idx] + rho[k * g.nx + east]);
            u[idx] = U[idx] / rho_face;
        }
    }
    for (1..g.nz) |k| {
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            const below = (k - 1) * g.nx + i;
            const rho_face = 0.5 * (rho[below] + rho[idx]);
            w[idx] = W[idx] / rho_face;
        }
    }
}
pub fn massTendency(g: grid.Grid, U: []const f64, W: []const f64, drho: []f64) void {
    const dx = g.dx();
    const dz = g.dz();
    for (0..g.nz) |k| {
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            const west = if (i == 0) g.nx - 1 else i - 1;
            const flux_x = U[idx] - U[k * g.nx + west];
            const flux_z = W[(k + 1) * g.nx + i] - W[idx];
            drho[idx] = -flux_x / dx - flux_z / dz;
        }
    }
}
pub fn thetaTendency(g: grid.Grid, U: []const f64, W: []const f64, theta: []const f64, rho: []const f64, nu: f64, drho_theta: []f64) void {
    const dx = g.dx();
    const dz = g.dz();
    for (0..g.nz) |k| {
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            const west = if (i == 0) g.nx - 1 else i - 1;
            const east = if (i == g.nx - 1) 0 else i + 1;
            const down = if (k == 0) k else k - 1;
            const up = if (k == g.nz - 1) k else k + 1;
            const U_r = U[idx];
            const U_l = U[k * g.nx + west];
            const W_t = W[(k + 1) * g.nx + i];
            const W_b = W[idx];
            const f_r = U_r * advection.faceX(g, theta, k, i, U_r);
            const f_l = U_l * advection.faceX(g, theta, k, west, U_l);
            const g_t = W_t * advection.faceZ(g, theta, i, k + 1, W_t, g.nz);
            const g_b = W_b * advection.faceZ(g, theta, i, k, W_b, g.nz);
            const rho_e = 0.5 * (rho[idx] + rho[k * g.nx + east]);
            const rho_wf = 0.5 * (rho[idx] + rho[k * g.nx + west]);
            const rho_t = 0.5 * (rho[idx] + rho[up * g.nx + i]);
            const rho_b = 0.5 * (rho[idx] + rho[down * g.nx + i]);
            const diff =
                (rho_e * (theta[k * g.nx + east] - theta[idx]) - rho_wf * (theta[idx] - theta[k * g.nx + west])) / (dx * dx) +
                (rho_t * (theta[up * g.nx + i] - theta[idx]) - rho_b * (theta[idx] - theta[down * g.nx + i])) / (dz * dz);
            drho_theta[idx] = -(f_r - f_l) / dx - (g_t - g_b) / dz + nu * diff;
        }
    }
}
pub fn uTendency(g: grid.Grid, U: []const f64, W: []const f64, u: []const f64, p_prime: []const f64, rho: []const f64, nu: f64, dU: []f64) void {
    const dx = g.dx();
    const dz = g.dz();
    for (0..g.nz) |k| {
        for (0..g.nx) |i| {
            const idx = k * g.nx + i;
            const west = if (i == 0) g.nx - 1 else i - 1;
            const east = if (i == g.nx - 1) 0 else i + 1;
            const down = if (k == 0) k else k - 1;
            const up = if (k == g.nz - 1) k else k + 1;
            const U_lc = 0.5 * (U[k * g.nx + west] + U[idx]);
            const U_rc = 0.5 * (U[idx] + U[k * g.nx + east]);
            const W_bc = 0.5 * (W[k * g.nx + i] + W[k * g.nx + east]);
            const W_tc = 0.5 * (W[(k + 1) * g.nx + i] + W[(k + 1) * g.nx + east]);
            const f_l = U_lc * advection.faceX(g, u, k, west, U_lc);
            const f_r = U_rc * advection.faceX(g, u, k, i, U_rc);
            const g_b = W_bc * advection.faceZ(g, u, i, k, W_bc, g.nz);
            const g_t = W_tc * advection.faceZ(g, u, i, k + 1, W_tc, g.nz);
            const rho_r = rho[k * g.nx + east];
            const rho_l = rho[idx];
            const rho_t = 0.25 * (rho[idx] + rho[k * g.nx + east] + rho[up * g.nx + i] + rho[up * g.nx + east]);
            const rho_b = 0.25 * (rho[idx] + rho[k * g.nx + east] + rho[down * g.nx + i] + rho[down * g.nx + east]);
            const diff =
                (rho_r * (u[k * g.nx + east] - u[idx]) - rho_l * (u[idx] - u[k * g.nx + west])) / (dx * dx) +
                (rho_t * (u[up * g.nx + i] - u[idx]) - rho_b * (u[idx] - u[down * g.nx + i])) / (dz * dz);
            const pgf = (p_prime[k * g.nx + east] - p_prime[idx]) / dx;
            dU[idx] = -(f_r - f_l) / dx - (g_t - g_b) / dz - pgf + nu * diff;
        }
    }
}
pub fn wTendency(g: grid.Grid, U: []const f64, W: []const f64, w: []const f64, p_prime: []const f64, rho: []const f64, base: base_state.BaseState, nu: f64, dW: []f64) void {
    const dx = g.dx();
    const dz = g.dz();
    const nx = g.nx;
    for (1..g.nz) |k| {
        for (0..nx) |i| {
            const idx = k * nx + i;
            const below = (k - 1) * nx + i;
            const above = (k + 1) * nx + i;
            const west = if (i == 0) nx - 1 else i - 1;
            const east = if (i == nx - 1) 0 else i + 1;
            const W_bc = 0.5 * (W[below] + W[idx]);
            const W_tc = 0.5 * (W[idx] + W[above]);
            const U_lc = 0.5 * (U[(k - 1) * nx + west] + U[k * nx + west]);
            const U_rc = 0.5 * (U[(k - 1) * nx + i] + U[k * nx + i]);
            const g_b = W_bc * advection.faceZ(g, w, i, k, W_bc, g.nz + 1);
            const g_t = W_tc * advection.faceZ(g, w, i, k + 1, W_tc, g.nz + 1);
            const f_l = U_lc * advection.faceX(g, w, k, west, U_lc);
            const f_r = U_rc * advection.faceX(g, w, k, i, U_rc);
            const pgf = (p_prime[idx] - p_prime[below]) / dz;
            const rp_above = rho[idx] - base.rho[k];
            const rp_below = rho[below] - base.rho[k - 1];
            const buoy = -base_state.g_acc * 0.5 * (rp_above + rp_below);
            const rho_t = rho[idx];
            const rho_b = rho[below];
            const rho_l = 0.25 * (rho[k * nx + west] + rho[idx] + rho[(k - 1) * nx + west] + rho[below]);
            const rho_r = 0.25 * (rho[idx] + rho[k * nx + east] + rho[below] + rho[(k - 1) * nx + east]);
            const diff =
                (rho_r * (w[k * nx + east] - w[idx]) - rho_l * (w[idx] - w[k * nx + west])) / (dx * dx) +
                (rho_t * (w[above] - w[idx]) - rho_b * (w[idx] - w[below])) / (dz * dz);
            dW[idx] = -(f_r - f_l) / dx - (g_t - g_b) / dz - pgf + buoy + nu * diff;
        }
    }
}
