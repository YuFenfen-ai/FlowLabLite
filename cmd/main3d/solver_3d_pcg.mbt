// ── 3D Pressure Poisson — Jacobi-PCG + Chorin-PCG Solver ─────────────────────
//
// Shared utilities (also used by solver_3d_simple.mbt):
//   apply_3d_p_bc_arr  — Neumann on walls, Dirichlet p=0 on lid
//   neg_laplacian_3d   — applies B = −∇² to interior nodes
//   dot3d_inner        — dot product over interior nodes
//   pressure_poisson_3d_pcg_solver — Jacobi-PCG for ∇²p = rhs
//
// Chorin-PCG 3D state: g_u3p / g_v3p / g_w3p / g_p3p
//   Same transient Chorin projection as the GS solver, but pressure
//   Poisson is solved with PCG (up to 150 CG iterations, tol = 1e-8·‖r₀‖²).

// ── Pressure BC (Neumann walls + Dirichlet lid) — generic ─────────────────────
fn apply_3d_p_bc_arr(p : Array[Array[Array[Double]]]) -> Unit {
  // Left / right walls (j = 0, nx-1): dp/dx = 0
  for i = 0; i < ny3; i = i + 1 {
    for k = 0; k < nz3; k = k + 1 {
      p[i][0][k]       = p[i][1][k]
      p[i][nx3 - 1][k] = p[i][nx3 - 2][k]
    }
  }
  // Front / back walls (i = 0, ny-1): dp/dy = 0
  for j = 0; j < nx3; j = j + 1 {
    for k = 0; k < nz3; k = k + 1 {
      p[0][j][k]       = p[1][j][k]
      p[ny3 - 1][j][k] = p[ny3 - 2][j][k]
    }
  }
  // Bottom wall (k = 0): dp/dz = 0  +  lid (k = nz-1): p = 0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      p[i][j][0]       = p[i][j][1]
      p[i][j][nz3 - 1] = 0.0
    }
  }
}

// ── B = −∇² applied to interior nodes ────────────────────────────────────────
//   B is symmetric positive (semi-)definite; we solve  B·p = −b.
fn neg_laplacian_3d(
  p  : Array[Array[Array[Double]]],
  bp : Array[Array[Array[Double]]],
) -> Unit {
  let idx2 = 1.0 / (dx3 * dx3)
  let idy2 = 1.0 / (dy3 * dy3)
  let idz2 = 1.0 / (dz3 * dz3)
  for i = 1; i < ny3 - 1; i = i + 1 {
    for j = 1; j < nx3 - 1; j = j + 1 {
      for k = 1; k < nz3 - 1; k = k + 1 {
        let lx = (p[i][j + 1][k] - 2.0 * p[i][j][k] + p[i][j - 1][k]) * idx2
        let ly = (p[i + 1][j][k] - 2.0 * p[i][j][k] + p[i - 1][j][k]) * idy2
        let lz = (p[i][j][k + 1] - 2.0 * p[i][j][k] + p[i][j][k - 1]) * idz2
        bp[i][j][k] = -(lx + ly + lz)
      }
    }
  }
}

// ── Dot product over interior nodes ──────────────────────────────────────────
fn dot3d_inner(
  a : Array[Array[Array[Double]]],
  b : Array[Array[Array[Double]]],
) -> Double {
  let mut s = 0.0
  for i = 1; i < ny3 - 1; i = i + 1 {
    for j = 1; j < nx3 - 1; j = j + 1 {
      for k = 1; k < nz3 - 1; k = k + 1 {
        s = s + a[i][j][k] * b[i][j][k]
      }
    }
  }
  s
}

// ── Jacobi-PCG: solve ∇²p = rhs ───────────────────────────────────────────────
//   Preconditioner: M = diag(B) = 2(1/dx²+1/dy²+1/dz²).
//   Stopping: ‖r‖²_M ≤ tol_rel · ‖r₀‖²_M + tol_abs.
//   Returns number of CG iterations used.
fn pressure_poisson_3d_pcg_solver(
  p        : Array[Array[Array[Double]]],
  rhs      : Array[Array[Array[Double]]],
  max_iter : Int,
) -> Int {
  let diag_b   = 2.0 * (1.0 / (dx3 * dx3) + 1.0 / (dy3 * dy3) + 1.0 / (dz3 * dz3))
  let inv_diag = 1.0 / diag_b

  // Working arrays (allocated fresh each call; 4 × 21³ × 8 B ≈ 296 KB)
  let r  = zeros3d(ny3, nx3, nz3)
  let z  = zeros3d(ny3, nx3, nz3)
  let d  = zeros3d(ny3, nx3, nz3)
  let bd = zeros3d(ny3, nx3, nz3)

  // r₀ = −rhs − B·p₀
  apply_3d_p_bc_arr(p)
  neg_laplacian_3d(p, bd)
  for i = 1; i < ny3 - 1; i = i + 1 {
    for j = 1; j < nx3 - 1; j = j + 1 {
      for k = 1; k < nz3 - 1; k = k + 1 {
        r[i][j][k] = -rhs[i][j][k] - bd[i][j][k]
        z[i][j][k] = r[i][j][k] * inv_diag
        d[i][j][k] = z[i][j][k]
      }
    }
  }

  let mut rz = dot3d_inner(r, z)
  let tol = rz * 1.0e-8 + 1.0e-28
  let mut iters = 0

  for _it = 0; _it < max_iter; _it = _it + 1 {
    // bd = B·d  (need ghost cells of d consistent with BCs)
    apply_3d_p_bc_arr(d)
    neg_laplacian_3d(d, bd)
    let dbd = dot3d_inner(d, bd)
    if dbd < 1.0e-30 { iters = _it; break }
    let alpha = rz / dbd

    let mut rz_new = 0.0
    for i = 1; i < ny3 - 1; i = i + 1 {
      for j = 1; j < nx3 - 1; j = j + 1 {
        for k = 1; k < nz3 - 1; k = k + 1 {
          p[i][j][k] = p[i][j][k] + alpha * d[i][j][k]
          r[i][j][k] = r[i][j][k] - alpha * bd[i][j][k]
          z[i][j][k] = r[i][j][k] * inv_diag
          rz_new     = rz_new + r[i][j][k] * z[i][j][k]
        }
      }
    }
    iters = _it + 1
    if rz_new < tol { break }
    let beta = rz_new / rz
    for i = 1; i < ny3 - 1; i = i + 1 {
      for j = 1; j < nx3 - 1; j = j + 1 {
        for k = 1; k < nz3 - 1; k = k + 1 {
          d[i][j][k] = z[i][j][k] + beta * d[i][j][k]
        }
      }
    }
    rz = rz_new
  }
  apply_3d_p_bc_arr(p)
  iters
}

// ── Chorin-PCG 3D step ─────────────────────────────────────────────────────────
fn chorin_step_3d_pcg(
  u  : Array[Array[Array[Double]]],
  v  : Array[Array[Array[Double]]],
  w  : Array[Array[Array[Double]]],
  p  : Array[Array[Array[Double]]],
  un : Array[Array[Array[Double]]],
  vn : Array[Array[Array[Double]]],
  wn : Array[Array[Array[Double]]],
  b  : Array[Array[Array[Double]]],
  last_iters : Array[Int],
) -> Unit {
  copy3d(u, un, ny3, nx3, nz3)
  copy3d(v, vn, ny3, nx3, nz3)
  copy3d(w, wn, ny3, nx3, nz3)

  // ── Predictor (same as GS Chorin, no pressure gradient) ──────────────────
  let inv_2dx = 1.0 / (2.0 * dx3)
  let inv_2dy = 1.0 / (2.0 * dy3)
  let inv_2dz = 1.0 / (2.0 * dz3)
  let nu_dx2  = nu3 / (dx3 * dx3)
  let nu_dy2  = nu3 / (dy3 * dy3)
  let nu_dz2  = nu3 / (dz3 * dz3)

  for i = 1; i < ny3 - 1; i = i + 1 {
    for j = 1; j < nx3 - 1; j = j + 1 {
      for k = 1; k < nz3 - 1; k = k + 1 {
        let uijk = un[i][j][k]
        let vijk = vn[i][j][k]
        let wijk = wn[i][j][k]

        let cu = uijk * (uijk - un[i][j - 1][k]) * inv_2dx * 2.0 +
                 vijk * (uijk - un[i - 1][j][k]) * inv_2dy * 2.0 +
                 wijk * (uijk - un[i][j][k - 1]) * inv_2dz * 2.0
        let lu = nu_dx2 * (un[i][j + 1][k] - 2.0 * uijk + un[i][j - 1][k]) +
                 nu_dy2 * (un[i + 1][j][k] - 2.0 * uijk + un[i - 1][j][k]) +
                 nu_dz2 * (un[i][j][k + 1] - 2.0 * uijk + un[i][j][k - 1])

        let cv = uijk * (vijk - vn[i][j - 1][k]) * inv_2dx * 2.0 +
                 vijk * (vijk - vn[i - 1][j][k]) * inv_2dy * 2.0 +
                 wijk * (vijk - vn[i][j][k - 1]) * inv_2dz * 2.0
        let lv = nu_dx2 * (vn[i][j + 1][k] - 2.0 * vijk + vn[i][j - 1][k]) +
                 nu_dy2 * (vn[i + 1][j][k] - 2.0 * vijk + vn[i - 1][j][k]) +
                 nu_dz2 * (vn[i][j][k + 1] - 2.0 * vijk + vn[i][j][k - 1])

        let cw = uijk * (wijk - wn[i][j - 1][k]) * inv_2dx * 2.0 +
                 vijk * (wijk - wn[i - 1][j][k]) * inv_2dy * 2.0 +
                 wijk * (wijk - wn[i][j][k - 1]) * inv_2dz * 2.0
        let lw = nu_dx2 * (wn[i][j + 1][k] - 2.0 * wijk + wn[i][j - 1][k]) +
                 nu_dy2 * (wn[i + 1][j][k] - 2.0 * wijk + wn[i - 1][j][k]) +
                 nu_dz2 * (wn[i][j][k + 1] - 2.0 * wijk + wn[i][j][k - 1])

        u[i][j][k] = uijk + dt3 * (lu - cu)
        v[i][j][k] = vijk + dt3 * (lv - cv)
        w[i][j][k] = wijk + dt3 * (lw - cw)
      }
    }
  }
  apply_bc_3d(u, v, w)

  // ── PCG pressure solve ────────────────────────────────────────────────────
  build_b3d(b, u, v, w)
  last_iters[0] = pressure_poisson_3d_pcg_solver(p, b, 150)

  // ── Projection ────────────────────────────────────────────────────────────
  let c_dx = dt3 / (2.0 * rho3 * dx3)
  let c_dy = dt3 / (2.0 * rho3 * dy3)
  let c_dz = dt3 / (2.0 * rho3 * dz3)
  for i = 1; i < ny3 - 1; i = i + 1 {
    for j = 1; j < nx3 - 1; j = j + 1 {
      for k = 1; k < nz3 - 1; k = k + 1 {
        u[i][j][k] = u[i][j][k] - c_dx * (p[i][j + 1][k] - p[i][j - 1][k])
        v[i][j][k] = v[i][j][k] - c_dy * (p[i + 1][j][k] - p[i - 1][j][k])
        w[i][j][k] = w[i][j][k] - c_dz * (p[i][j][k + 1] - p[i][j][k - 1])
      }
    }
  }
  apply_bc_3d(u, v, w)
}

// ── Global state (holder pattern) ─────────────────────────────────────────────
let g_u3p : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_v3p : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_w3p : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_p3p : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_un3p : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_vn3p : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_wn3p : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_b3p  : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_steps3p     : Array[Int] = [0]
let g_pcg3_iters  : Array[Int] = [0]

// ── WASM API ───────────────────────────────────────────────────────────────────
pub fn init_3d_pcg() -> Unit {
  g_steps3p[0] = 0
  g_pcg3_iters[0] = 0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        g_u3p[0][i][j][k] = 0.0;  g_v3p[0][i][j][k] = 0.0
        g_w3p[0][i][j][k] = 0.0;  g_p3p[0][i][j][k] = 0.0
        g_un3p[0][i][j][k] = 0.0; g_vn3p[0][i][j][k] = 0.0
        g_wn3p[0][i][j][k] = 0.0; g_b3p[0][i][j][k]  = 0.0
      }
    }
  }
}

pub fn run_3d_pcg_n_steps(n : Int) -> Unit {
  for _k = 0; _k < n; _k = _k + 1 {
    chorin_step_3d_pcg(
      g_u3p[0], g_v3p[0], g_w3p[0], g_p3p[0],
      g_un3p[0], g_vn3p[0], g_wn3p[0], g_b3p[0],
      g_pcg3_iters,
    )
  }
  g_steps3p[0] = g_steps3p[0] + n
}

pub fn get_3d_pcg_step_count() -> Int { g_steps3p[0] }
pub fn get_3d_pcg_last_iters() -> Int { g_pcg3_iters[0] }

pub fn get_u3d_pcg_at(i : Int, j : Int, k : Int) -> Double {
  if i >= 0 && i < ny3 && j >= 0 && j < nx3 && k >= 0 && k < nz3 {
    g_u3p[0][i][j][k]
  } else { 0.0 }
}
pub fn get_v3d_pcg_at(i : Int, j : Int, k : Int) -> Double {
  if i >= 0 && i < ny3 && j >= 0 && j < nx3 && k >= 0 && k < nz3 {
    g_v3p[0][i][j][k]
  } else { 0.0 }
}
pub fn get_w3d_pcg_at(i : Int, j : Int, k : Int) -> Double {
  if i >= 0 && i < ny3 && j >= 0 && j < nx3 && k >= 0 && k < nz3 {
    g_w3p[0][i][j][k]
  } else { 0.0 }
}
pub fn get_p3d_pcg_at(i : Int, j : Int, k : Int) -> Double {
  if i >= 0 && i < ny3 && j >= 0 && j < nx3 && k >= 0 && k < nz3 {
    g_p3p[0][i][j][k]
  } else { 0.0 }
}

pub fn get_3d_pcg_max_speed() -> Double {
  let mut m = 0.0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        let u = g_u3p[0][i][j][k]
        let v = g_v3p[0][i][j][k]
        let w = g_w3p[0][i][j][k]
        let s = (u * u + v * v + w * w).sqrt()
        if s > m { m = s }
      }
    }
  }
  m
}

pub fn get_3d_pcg_center_speed() -> Double {
  speed_at_3d(g_u3p[0], g_v3p[0], g_w3p[0], ny3 / 2, nx3 / 2, nz3 / 2)
}

pub fn get_3d_pcg_lid_mean_u() -> Double {
  lid_mean_u_3d(g_u3p[0])
}

pub fn get_3d_pcg_kinetic_energy() -> Double {
  kinetic_energy_3d(g_u3p[0], g_v3p[0], g_w3p[0])
}

pub fn get_3d_pcg_mean_kinetic_energy() -> Double {
  mean_kinetic_energy_3d(g_u3p[0], g_v3p[0], g_w3p[0])
}

pub fn get_3d_pcg_midplane_speed_mean() -> Double {
  midplane_speed_mean_3d(g_u3p[0], g_v3p[0], g_w3p[0])
}

pub fn get_3d_pcg_pressure_range() -> Double {
  pressure_range_3d(g_p3p[0])
}

pub fn get_3d_pcg_center_vorticity_proxy() -> Double {
  center_vorticity_proxy_3d(g_u3p[0], g_v3p[0], g_w3p[0])
}

pub fn get_3d_pcg_lid_shear_proxy() -> Double {
  lid_shear_proxy_3d(g_u3p[0])
}

pub fn get_3d_pcg_divergence_norm() -> Double {
  let mut sum = 0.0
  let count = (ny3 - 2) * (nx3 - 2) * (nz3 - 2)
  for i = 1; i < ny3 - 1; i = i + 1 {
    for j = 1; j < nx3 - 1; j = j + 1 {
      for k = 1; k < nz3 - 1; k = k + 1 {
        let du = (g_u3p[0][i][j + 1][k] - g_u3p[0][i][j - 1][k]) / (2.0 * dx3)
        let dv = (g_v3p[0][i + 1][j][k] - g_v3p[0][i - 1][j][k]) / (2.0 * dy3)
        let dw = (g_w3p[0][i][j][k + 1] - g_w3p[0][i][j][k - 1]) / (2.0 * dz3)
        sum = sum + (du + dv + dw).abs()
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}
