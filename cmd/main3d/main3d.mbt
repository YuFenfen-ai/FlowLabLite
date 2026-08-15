// ── 3D Lid-Driven Cavity — WASM API + Local Runner (Step 5) ──────────────────

// ── Global state (holder pattern for future runtime resize) ───────────────────
let g_u3 : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_v3 : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_w3 : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_p3 : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]

// Scratch arrays allocated once; reused every step to avoid GC pressure.
let g_un3 : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_vn3 : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_wn3 : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_b3  : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]

let g_steps3 : Array[Int] = [0]

// ── Grid accessors ────────────────────────────────────────────────────────────
pub fn get_3d_nx() -> Int    { nx3 }
pub fn get_3d_ny() -> Int    { ny3 }
pub fn get_3d_nz() -> Int    { nz3 }
pub fn get_3d_dx() -> Double { dx3 }
pub fn get_3d_dy() -> Double { dy3 }
pub fn get_3d_dz() -> Double { dz3 }
pub fn get_3d_step_count() -> Int { g_steps3[0] }

// ── Init ──────────────────────────────────────────────────────────────────────
pub fn init_3d() -> Unit {
  g_steps3[0] = 0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        g_u3[0][i][j][k] = 0.0
        g_v3[0][i][j][k] = 0.0
        g_w3[0][i][j][k] = 0.0
        g_p3[0][i][j][k] = 0.0
        g_un3[0][i][j][k] = 0.0
        g_vn3[0][i][j][k] = 0.0
        g_wn3[0][i][j][k] = 0.0
        g_b3[0][i][j][k]  = 0.0
      }
    }
  }
}

// ── Run ───────────────────────────────────────────────────────────────────────
pub fn run_3d_n_steps(n : Int) -> Unit {
  for _k = 0; _k < n; _k = _k + 1 {
    chorin_step_3d(
      g_u3[0], g_v3[0], g_w3[0], g_p3[0],
      g_un3[0], g_vn3[0], g_wn3[0], g_b3[0],
    )
  }
  g_steps3[0] = g_steps3[0] + n
}

// ── Field accessors ───────────────────────────────────────────────────────────
pub fn get_u3d_at(i : Int, j : Int, k : Int) -> Double {
  if i >= 0 && i < ny3 && j >= 0 && j < nx3 && k >= 0 && k < nz3 {
    g_u3[0][i][j][k]
  } else { 0.0 }
}
pub fn get_v3d_at(i : Int, j : Int, k : Int) -> Double {
  if i >= 0 && i < ny3 && j >= 0 && j < nx3 && k >= 0 && k < nz3 {
    g_v3[0][i][j][k]
  } else { 0.0 }
}
pub fn get_w3d_at(i : Int, j : Int, k : Int) -> Double {
  if i >= 0 && i < ny3 && j >= 0 && j < nx3 && k >= 0 && k < nz3 {
    g_w3[0][i][j][k]
  } else { 0.0 }
}
pub fn get_p3d_at(i : Int, j : Int, k : Int) -> Double {
  if i >= 0 && i < ny3 && j >= 0 && j < nx3 && k >= 0 && k < nz3 {
    g_p3[0][i][j][k]
  } else { 0.0 }
}

pub fn get_3d_max_u() -> Double {
  let mut m = 0.0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        let v = g_u3[0][i][j][k].abs()
        if v > m { m = v }
      }
    }
  }
  m
}
pub fn get_3d_max_v() -> Double {
  let mut m = 0.0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        let v = g_v3[0][i][j][k].abs()
        if v > m { m = v }
      }
    }
  }
  m
}
pub fn get_3d_max_w() -> Double {
  let mut m = 0.0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        let v = g_w3[0][i][j][k].abs()
        if v > m { m = v }
      }
    }
  }
  m
}
pub fn get_3d_max_speed() -> Double {
  let mut m = 0.0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        let u = g_u3[0][i][j][k]
        let v = g_v3[0][i][j][k]
        let w = g_w3[0][i][j][k]
        let s = (u * u + v * v + w * w).sqrt()
        if s > m { m = s }
      }
    }
  }
  m
}

fn speed_at_3d(
  u : Array[Array[Array[Double]]],
  v : Array[Array[Array[Double]]],
  w : Array[Array[Array[Double]]],
  i : Int, j : Int, k : Int,
) -> Double {
  if i >= 0 && i < ny3 && j >= 0 && j < nx3 && k >= 0 && k < nz3 {
    let uu = u[i][j][k]
    let vv = v[i][j][k]
    let ww = w[i][j][k]
    (uu * uu + vv * vv + ww * ww).sqrt()
  } else { 0.0 }
}

fn lid_mean_u_3d(u : Array[Array[Array[Double]]]) -> Double {
  let mut sum = 0.0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      sum = sum + u[i][j][nz3 - 1]
    }
  }
  sum / (ny3 * nx3).to_double()
}

fn kinetic_energy_3d(
  u : Array[Array[Array[Double]]],
  v : Array[Array[Array[Double]]],
  w : Array[Array[Array[Double]]],
) -> Double {
  let mut sum = 0.0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        let uu = u[i][j][k]
        let vv = v[i][j][k]
        let ww = w[i][j][k]
        sum = sum + 0.5 * (uu * uu + vv * vv + ww * ww)
      }
    }
  }
  sum * dx3 * dy3 * dz3
}

fn mean_kinetic_energy_3d(
  u : Array[Array[Array[Double]]],
  v : Array[Array[Array[Double]]],
  w : Array[Array[Array[Double]]],
) -> Double {
  let volume = len3 * len3 * len3
  if volume > 0.0 {
    kinetic_energy_3d(u, v, w) / volume
  } else {
    0.0
  }
}

fn midplane_speed_mean_3d(
  u : Array[Array[Array[Double]]],
  v : Array[Array[Array[Double]]],
  w : Array[Array[Array[Double]]],
) -> Double {
  let mut sum = 0.0
  let k = nz3 / 2
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      sum = sum + speed_at_3d(u, v, w, i, j, k)
    }
  }
  sum / (ny3 * nx3).to_double()
}

fn pressure_range_3d(p : Array[Array[Array[Double]]]) -> Double {
  let mut p_min = p[0][0][0]
  let mut p_max = p[0][0][0]
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        let value = p[i][j][k]
        if value < p_min { p_min = value }
        if value > p_max { p_max = value }
      }
    }
  }
  p_max - p_min
}

fn center_vorticity_proxy_3d(
  u : Array[Array[Array[Double]]],
  v : Array[Array[Array[Double]]],
  w : Array[Array[Array[Double]]],
) -> Double {
  let i = ny3 / 2
  let j = nx3 / 2
  let k = nz3 / 2
  let dw_dy = (w[i + 1][j][k] - w[i - 1][j][k]) / (2.0 * dy3)
  let dv_dz = (v[i][j][k + 1] - v[i][j][k - 1]) / (2.0 * dz3)
  let du_dz = (u[i][j][k + 1] - u[i][j][k - 1]) / (2.0 * dz3)
  let dw_dx = (w[i][j + 1][k] - w[i][j - 1][k]) / (2.0 * dx3)
  let dv_dx = (v[i][j + 1][k] - v[i][j - 1][k]) / (2.0 * dx3)
  let du_dy = (u[i + 1][j][k] - u[i - 1][j][k]) / (2.0 * dy3)
  let omega_x = dw_dy - dv_dz
  let omega_y = du_dz - dw_dx
  let omega_z = dv_dx - du_dy
  (omega_x * omega_x + omega_y * omega_y + omega_z * omega_z).sqrt()
}

fn lid_shear_proxy_3d(u : Array[Array[Array[Double]]]) -> Double {
  let mut sum = 0.0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      sum = sum + ((u[i][j][nz3 - 1] - u[i][j][nz3 - 2]) / dz3).abs()
    }
  }
  sum / (ny3 * nx3).to_double()
}

pub fn get_3d_center_speed() -> Double {
  speed_at_3d(g_u3[0], g_v3[0], g_w3[0], ny3 / 2, nx3 / 2, nz3 / 2)
}

pub fn get_3d_lid_mean_u() -> Double {
  lid_mean_u_3d(g_u3[0])
}

pub fn get_3d_kinetic_energy() -> Double {
  kinetic_energy_3d(g_u3[0], g_v3[0], g_w3[0])
}

pub fn get_3d_mean_kinetic_energy() -> Double {
  mean_kinetic_energy_3d(g_u3[0], g_v3[0], g_w3[0])
}

pub fn get_3d_midplane_speed_mean() -> Double {
  midplane_speed_mean_3d(g_u3[0], g_v3[0], g_w3[0])
}

pub fn get_3d_pressure_range() -> Double {
  pressure_range_3d(g_p3[0])
}

pub fn get_3d_center_vorticity_proxy() -> Double {
  center_vorticity_proxy_3d(g_u3[0], g_v3[0], g_w3[0])
}

pub fn get_3d_lid_shear_proxy() -> Double {
  lid_shear_proxy_3d(g_u3[0])
}

pub fn get_3d_divergence_norm() -> Double {
  let mut sum = 0.0
  let count = (ny3 - 2) * (nx3 - 2) * (nz3 - 2)
  for i = 1; i < ny3 - 1; i = i + 1 {
    for j = 1; j < nx3 - 1; j = j + 1 {
      for k = 1; k < nz3 - 1; k = k + 1 {
        let du = (g_u3[0][i][j + 1][k] - g_u3[0][i][j - 1][k]) / (2.0 * dx3)
        let dv = (g_v3[0][i + 1][j][k] - g_v3[0][i - 1][j][k]) / (2.0 * dy3)
        let dw = (g_w3[0][i][j][k + 1] - g_w3[0][i][j][k - 1]) / (2.0 * dz3)
        sum = sum + (du + dv + dw).abs()
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

// ── Note ─────────────────────────────────────────────────────────────────────
// cmd/main3d is a WASM-API-only package; it has no fn main (only cmd/main
// may be the single entry-point package in this module).
// Use `moon test --target wasm` to exercise the 3D solver via white-box tests,
// or load cmd/main3d/main3d.wasm in the browser via main3d.html.
