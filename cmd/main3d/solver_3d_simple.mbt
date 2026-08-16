// ── 3D Pseudo-Transient SIMPLE Solver ─────────────────────────────────────────
//
// Algorithm (pressure-correction form, pseudo-transient):
//   1. Predictor: u* = u + dt·[−(u·∇)u + ν∇²u − (1/ρ)∇p]   (includes current p)
//   2. Pressure correction: ∇²p' = (ρ/dt)·∇·u*   (solved with Jacobi-PCG)
//   3. Velocity correction: u = u* − (dt/ρ)·∇p'
//   4. Pressure update:     p = p + α_p · p'        (α_p = 0.3, under-relaxation)
//   5. Apply BCs
//
// Differences from Chorin-GS:
//   • Predictor includes current pressure gradient → u* is a better guess.
//   • Pressure is accumulated incrementally (not reset each step).
//   • Under-relaxation on pressure update damps oscillations.
//
// Global state: g_u3s / g_v3s / g_w3s / g_p3s (independent from Chorin/PCG state).

let alpha_p_3d : Double = 0.3  // pressure under-relaxation

// ── SIMPLE step ───────────────────────────────────────────────────────────────
fn simple_step_3d(
  u      : Array[Array[Array[Double]]],
  v      : Array[Array[Array[Double]]],
  w      : Array[Array[Array[Double]]],
  p      : Array[Array[Array[Double]]],
  un     : Array[Array[Array[Double]]],
  vn     : Array[Array[Array[Double]]],
  wn     : Array[Array[Array[Double]]],
  b      : Array[Array[Array[Double]]],
  p_corr : Array[Array[Array[Double]]],
  last_iters : Array[Int],
) -> Unit {
  copy3d(u, un, ny3, nx3, nz3)
  copy3d(v, vn, ny3, nx3, nz3)
  copy3d(w, wn, ny3, nx3, nz3)

  // ── Momentum predictor (convection + diffusion + current pressure gradient) ──
  let inv_2dx = 1.0 / (2.0 * dx3)
  let inv_2dy = 1.0 / (2.0 * dy3)
  let inv_2dz = 1.0 / (2.0 * dz3)
  let nu_dx2  = nu3 / (dx3 * dx3)
  let nu_dy2  = nu3 / (dy3 * dy3)
  let nu_dz2  = nu3 / (dz3 * dz3)
  let inv_rho = 1.0 / rho3

  for i = 1; i < ny3 - 1; i = i + 1 {
    for j = 1; j < nx3 - 1; j = j + 1 {
      for k = 1; k < nz3 - 1; k = k + 1 {
        let uijk = un[i][j][k]
        let vijk = vn[i][j][k]
        let wijk = wn[i][j][k]

        // Convection (upwind-biased, same scheme as Chorin)
        let cu = uijk * (uijk - un[i][j - 1][k]) * inv_2dx * 2.0 +
                 vijk * (uijk - un[i - 1][j][k]) * inv_2dy * 2.0 +
                 wijk * (uijk - un[i][j][k - 1]) * inv_2dz * 2.0
        let lu = nu_dx2 * (un[i][j + 1][k] - 2.0 * uijk + un[i][j - 1][k]) +
                 nu_dy2 * (un[i + 1][j][k] - 2.0 * uijk + un[i - 1][j][k]) +
                 nu_dz2 * (un[i][j][k + 1] - 2.0 * uijk + un[i][j][k - 1])
        let dp_dx = (p[i][j + 1][k] - p[i][j - 1][k]) * inv_2dx * inv_rho

        let cv = uijk * (vijk - vn[i][j - 1][k]) * inv_2dx * 2.0 +
                 vijk * (vijk - vn[i - 1][j][k]) * inv_2dy * 2.0 +
                 wijk * (vijk - vn[i][j][k - 1]) * inv_2dz * 2.0
        let lv = nu_dx2 * (vn[i][j + 1][k] - 2.0 * vijk + vn[i][j - 1][k]) +
                 nu_dy2 * (vn[i + 1][j][k] - 2.0 * vijk + vn[i - 1][j][k]) +
                 nu_dz2 * (vn[i][j][k + 1] - 2.0 * vijk + vn[i][j][k - 1])
        let dp_dy = (p[i + 1][j][k] - p[i - 1][j][k]) * inv_2dy * inv_rho

        let cw = uijk * (wijk - wn[i][j - 1][k]) * inv_2dx * 2.0 +
                 vijk * (wijk - wn[i - 1][j][k]) * inv_2dy * 2.0 +
                 wijk * (wijk - wn[i][j][k - 1]) * inv_2dz * 2.0
        let lw = nu_dx2 * (wn[i][j + 1][k] - 2.0 * wijk + wn[i][j - 1][k]) +
                 nu_dy2 * (wn[i + 1][j][k] - 2.0 * wijk + wn[i - 1][j][k]) +
                 nu_dz2 * (wn[i][j][k + 1] - 2.0 * wijk + wn[i][j][k - 1])
        let dp_dz = (p[i][j][k + 1] - p[i][j][k - 1]) * inv_2dz * inv_rho

        u[i][j][k] = uijk + dt3 * (lu - cu - dp_dx)
        v[i][j][k] = vijk + dt3 * (lv - cv - dp_dy)
        w[i][j][k] = wijk + dt3 * (lw - cw - dp_dz)
      }
    }
  }
  apply_bc_3d(u, v, w)

  // ── Pressure correction (PCG solve from zero initial guess) ──────────────
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        p_corr[i][j][k] = 0.0
      }
    }
  }
  build_b3d(b, u, v, w)
  last_iters[0] = pressure_poisson_3d_pcg_solver(p_corr, b, 100)

  // ── Velocity correction (use p_corr, not full p) ──────────────────────────
  let c_dx = dt3 / (2.0 * rho3 * dx3)
  let c_dy = dt3 / (2.0 * rho3 * dy3)
  let c_dz = dt3 / (2.0 * rho3 * dz3)
  for i = 1; i < ny3 - 1; i = i + 1 {
    for j = 1; j < nx3 - 1; j = j + 1 {
      for k = 1; k < nz3 - 1; k = k + 1 {
        u[i][j][k] = u[i][j][k] - c_dx * (p_corr[i][j + 1][k] - p_corr[i][j - 1][k])
        v[i][j][k] = v[i][j][k] - c_dy * (p_corr[i + 1][j][k] - p_corr[i - 1][j][k])
        w[i][j][k] = w[i][j][k] - c_dz * (p_corr[i][j][k + 1] - p_corr[i][j][k - 1])
      }
    }
  }
  apply_bc_3d(u, v, w)

  // ── Pressure update with under-relaxation ─────────────────────────────────
  for i = 1; i < ny3 - 1; i = i + 1 {
    for j = 1; j < nx3 - 1; j = j + 1 {
      for k = 1; k < nz3 - 1; k = k + 1 {
        p[i][j][k] = p[i][j][k] + alpha_p_3d * p_corr[i][j][k]
      }
    }
  }
  apply_3d_p_bc_arr(p)
}

// ── Global state (holder pattern) ─────────────────────────────────────────────
let g_u3s : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_v3s : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_w3s : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_p3s : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_un3s   : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_vn3s   : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_wn3s   : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_b3s    : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_pcorr3 : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_steps3s      : Array[Int] = [0]
let g_simple3_iters : Array[Int] = [0]

// ── WASM API ───────────────────────────────────────────────────────────────────
pub fn init_3d_simple() -> Unit {
  g_steps3s[0] = 0
  g_simple3_iters[0] = 0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        g_u3s[0][i][j][k] = 0.0;  g_v3s[0][i][j][k] = 0.0
        g_w3s[0][i][j][k] = 0.0;  g_p3s[0][i][j][k] = 0.0
        g_un3s[0][i][j][k] = 0.0; g_vn3s[0][i][j][k] = 0.0
        g_wn3s[0][i][j][k] = 0.0; g_b3s[0][i][j][k]  = 0.0
        g_pcorr3[0][i][j][k] = 0.0
      }
    }
  }
}

pub fn run_3d_simple_n_iter(n : Int) -> Unit {
  for _k = 0; _k < n; _k = _k + 1 {
    simple_step_3d(
      g_u3s[0], g_v3s[0], g_w3s[0], g_p3s[0],
      g_un3s[0], g_vn3s[0], g_wn3s[0], g_b3s[0],
      g_pcorr3[0], g_simple3_iters,
    )
  }
  g_steps3s[0] = g_steps3s[0] + n
}

pub fn get_3d_simple_step_count() -> Int { g_steps3s[0] }
pub fn get_3d_simple_last_iters() -> Int { g_simple3_iters[0] }

pub fn get_u3d_simple_at(i : Int, j : Int, k : Int) -> Double {
  if i >= 0 && i < ny3 && j >= 0 && j < nx3 && k >= 0 && k < nz3 {
    g_u3s[0][i][j][k]
  } else { 0.0 }
}
pub fn get_v3d_simple_at(i : Int, j : Int, k : Int) -> Double {
  if i >= 0 && i < ny3 && j >= 0 && j < nx3 && k >= 0 && k < nz3 {
    g_v3s[0][i][j][k]
  } else { 0.0 }
}
pub fn get_w3d_simple_at(i : Int, j : Int, k : Int) -> Double {
  if i >= 0 && i < ny3 && j >= 0 && j < nx3 && k >= 0 && k < nz3 {
    g_w3s[0][i][j][k]
  } else { 0.0 }
}
pub fn get_p3d_simple_at(i : Int, j : Int, k : Int) -> Double {
  if i >= 0 && i < ny3 && j >= 0 && j < nx3 && k >= 0 && k < nz3 {
    g_p3s[0][i][j][k]
  } else { 0.0 }
}

pub fn get_3d_simple_max_speed() -> Double {
  let mut m = 0.0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        let u = g_u3s[0][i][j][k]
        let v = g_v3s[0][i][j][k]
        let w = g_w3s[0][i][j][k]
        let s = (u * u + v * v + w * w).sqrt()
        if s > m { m = s }
      }
    }
  }
  m
}

pub fn get_3d_simple_center_speed() -> Double {
  speed_at_3d(g_u3s[0], g_v3s[0], g_w3s[0], ny3 / 2, nx3 / 2, nz3 / 2)
}

pub fn get_3d_simple_lid_mean_u() -> Double {
  lid_mean_u_3d(g_u3s[0])
}

pub fn get_3d_simple_kinetic_energy() -> Double {
  kinetic_energy_3d(g_u3s[0], g_v3s[0], g_w3s[0])
}

pub fn get_3d_simple_mean_kinetic_energy() -> Double {
  mean_kinetic_energy_3d(g_u3s[0], g_v3s[0], g_w3s[0])
}

pub fn get_3d_simple_midplane_speed_mean() -> Double {
  midplane_speed_mean_3d(g_u3s[0], g_v3s[0], g_w3s[0])
}

pub fn get_3d_simple_pressure_range() -> Double {
  pressure_range_3d(g_p3s[0])
}

pub fn get_3d_simple_center_vorticity_proxy() -> Double {
  center_vorticity_proxy_3d(g_u3s[0], g_v3s[0], g_w3s[0])
}

pub fn get_3d_simple_lid_shear_proxy() -> Double {
  lid_shear_proxy_3d(g_u3s[0])
}

pub fn get_3d_simple_divergence_norm() -> Double {
  let mut sum = 0.0
  let count = (ny3 - 2) * (nx3 - 2) * (nz3 - 2)
  for i = 1; i < ny3 - 1; i = i + 1 {
    for j = 1; j < nx3 - 1; j = j + 1 {
      for k = 1; k < nz3 - 1; k = k + 1 {
        let du = (g_u3s[0][i][j + 1][k] - g_u3s[0][i][j - 1][k]) / (2.0 * dx3)
        let dv = (g_v3s[0][i + 1][j][k] - g_v3s[0][i - 1][j][k]) / (2.0 * dy3)
        let dw = (g_w3s[0][i][j][k + 1] - g_w3s[0][i][j][k - 1]) / (2.0 * dz3)
        sum = sum + (du + dv + dw).abs()
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}
