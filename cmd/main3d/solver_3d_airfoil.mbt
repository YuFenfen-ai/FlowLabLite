// 3D extruded NACA 0012 airfoil geometry.
//
// The profile is placed in x-y and extruded through the middle half of the
// z-domain. It is a geometry foundation for future 3D airfoil disturbance cases.

let airfoil3d_x_le : Double = 0.5
let airfoil3d_y_mid : Double = 1.0
let airfoil3d_z_min : Double = 0.5
let airfoil3d_z_max : Double = 1.5
let airfoil3d_chord_len : Double = 1.0
let airfoil3d_thickness_ratio : Double = 0.12

fn clamp01_airfoil3d(x : Double) -> Double {
  if x < 0.0 {
    0.0
  } else if x > 1.0 {
    1.0
  } else {
    x
  }
}

pub fn airfoil3d_half_thickness(x_over_c : Double) -> Double {
  let x = clamp01_airfoil3d(x_over_c)
  let x2 = x * x
  let x3 = x2 * x
  let x4 = x2 * x2
  let poly = 0.2969 * x.sqrt() - 0.1260 * x - 0.3516 * x2 + 0.2843 * x3 - 0.1015 * x4
  5.0 * airfoil3d_thickness_ratio * airfoil3d_chord_len * poly
}

pub fn get_airfoil3d_solid_at(x : Double, y : Double, z : Double) -> Int {
  let xi = (x - airfoil3d_x_le) / airfoil3d_chord_len
  if xi < 0.0 || xi > 1.0 || z < airfoil3d_z_min || z > airfoil3d_z_max {
    0
  } else {
    let yt = airfoil3d_half_thickness(xi)
    if (y - airfoil3d_y_mid).abs() <= yt { 1 } else { 0 }
  }
}

pub fn get_airfoil3d_mask_at(i : Int, j : Int, k : Int) -> Int {
  if i < 0 || i >= ny3 || j < 0 || j >= nx3 || k < 0 || k >= nz3 {
    0
  } else {
    let x = j.to_double() * dx3
    let y = i.to_double() * dy3
    let z = k.to_double() * dz3
    get_airfoil3d_solid_at(x, y, z)
  }
}

pub fn get_airfoil3d_solid_cell_count() -> Int {
  let mut count = 0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        count = count + get_airfoil3d_mask_at(i, j, k)
      }
    }
  }
  count
}

pub fn get_airfoil3d_blockage_ratio() -> Double {
  let total = nx3 * ny3 * nz3
  if total > 0 {
    get_airfoil3d_solid_cell_count().to_double() / total.to_double()
  } else {
    0.0
  }
}

let airfoil3d_u_in : Double = 1.0
let g_u_airfoil3d : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_v_airfoil3d : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_w_airfoil3d : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_u_airfoil3d_tmp : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_v_airfoil3d_tmp : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_w_airfoil3d_tmp : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_airfoil3d_steps : Array[Int] = [0]

fn apply_airfoil3d_case_mask() -> Unit {
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        if get_airfoil3d_mask_at(i, j, k) == 1 {
          g_u_airfoil3d[0][i][j][k] = 0.0
          g_v_airfoil3d[0][i][j][k] = 0.0
          g_w_airfoil3d[0][i][j][k] = 0.0
        }
      }
    }
  }
}

pub fn init_airfoil3d_case() -> Unit {
  g_airfoil3d_steps[0] = 0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        g_u_airfoil3d[0][i][j][k] = airfoil3d_u_in
        let y = i.to_double() * dy3
        let z = k.to_double() * dz3
        let y_shape = (y * (len3 - y)) / (len3 * len3)
        let z_shape = (z * (len3 - z)) / (len3 * len3)
        g_v_airfoil3d[0][i][j][k] = 0.02 * y_shape * z_shape
        g_w_airfoil3d[0][i][j][k] = 0.01 * z_shape * (1.0 - y / len3)
        g_u_airfoil3d_tmp[0][i][j][k] = 0.0
        g_v_airfoil3d_tmp[0][i][j][k] = 0.0
        g_w_airfoil3d_tmp[0][i][j][k] = 0.0
      }
    }
  }
  apply_airfoil3d_case_mask()
}

fn airfoil3d_case_step() -> Unit {
  copy3d(g_u_airfoil3d[0], g_u_airfoil3d_tmp[0], ny3, nx3, nz3)
  copy3d(g_v_airfoil3d[0], g_v_airfoil3d_tmp[0], ny3, nx3, nz3)
  copy3d(g_w_airfoil3d[0], g_w_airfoil3d_tmp[0], ny3, nx3, nz3)
  let relax = 0.06
  for i = 1; i < ny3 - 1; i = i + 1 {
    for j = 1; j < nx3 - 1; j = j + 1 {
      for k = 1; k < nz3 - 1; k = k + 1 {
        if get_airfoil3d_mask_at(i, j, k) == 0 {
          let u_avg = (
            g_u_airfoil3d_tmp[0][i - 1][j][k] +
            g_u_airfoil3d_tmp[0][i + 1][j][k] +
            g_u_airfoil3d_tmp[0][i][j - 1][k] +
            g_u_airfoil3d_tmp[0][i][j + 1][k] +
            g_u_airfoil3d_tmp[0][i][j][k - 1] +
            g_u_airfoil3d_tmp[0][i][j][k + 1]
          ) / 6.0
          let v_avg = (
            g_v_airfoil3d_tmp[0][i - 1][j][k] +
            g_v_airfoil3d_tmp[0][i + 1][j][k] +
            g_v_airfoil3d_tmp[0][i][j - 1][k] +
            g_v_airfoil3d_tmp[0][i][j + 1][k] +
            g_v_airfoil3d_tmp[0][i][j][k - 1] +
            g_v_airfoil3d_tmp[0][i][j][k + 1]
          ) / 6.0
          let w_avg = (
            g_w_airfoil3d_tmp[0][i - 1][j][k] +
            g_w_airfoil3d_tmp[0][i + 1][j][k] +
            g_w_airfoil3d_tmp[0][i][j - 1][k] +
            g_w_airfoil3d_tmp[0][i][j + 1][k] +
            g_w_airfoil3d_tmp[0][i][j][k - 1] +
            g_w_airfoil3d_tmp[0][i][j][k + 1]
          ) / 6.0
          let u_old = g_u_airfoil3d_tmp[0][i][j][k]
          let v_old = g_v_airfoil3d_tmp[0][i][j][k]
          let w_old = g_w_airfoil3d_tmp[0][i][j][k]
          g_u_airfoil3d[0][i][j][k] = u_old + relax * (u_avg - u_old)
          g_v_airfoil3d[0][i][j][k] = v_old + relax * (v_avg - v_old)
          g_w_airfoil3d[0][i][j][k] = w_old + relax * (w_avg - w_old)
        }
      }
    }
  }
  apply_airfoil3d_case_mask()
}

pub fn run_airfoil3d_n_steps(n : Int) -> Unit {
  for _s = 0; _s < n; _s = _s + 1 {
    airfoil3d_case_step()
  }
  g_airfoil3d_steps[0] = g_airfoil3d_steps[0] + n
}

pub fn get_airfoil3d_step_count() -> Int { g_airfoil3d_steps[0] }

pub fn get_u_airfoil3d_at(i : Int, j : Int, k : Int) -> Double {
  if i >= 0 && i < ny3 && j >= 0 && j < nx3 && k >= 0 && k < nz3 {
    g_u_airfoil3d[0][i][j][k]
  } else { 0.0 }
}

pub fn get_v_airfoil3d_at(i : Int, j : Int, k : Int) -> Double {
  if i >= 0 && i < ny3 && j >= 0 && j < nx3 && k >= 0 && k < nz3 {
    g_v_airfoil3d[0][i][j][k]
  } else { 0.0 }
}

pub fn get_w_airfoil3d_at(i : Int, j : Int, k : Int) -> Double {
  if i >= 0 && i < ny3 && j >= 0 && j < nx3 && k >= 0 && k < nz3 {
    g_w_airfoil3d[0][i][j][k]
  } else { 0.0 }
}

pub fn get_airfoil3d_disturbance_norm() -> Double {
  let mut sum = 0.0
  let total = nx3 * ny3 * nz3
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        let du = g_u_airfoil3d[0][i][j][k] - airfoil3d_u_in
        let v = g_v_airfoil3d[0][i][j][k]
        let w = g_w_airfoil3d[0][i][j][k]
        sum = sum + (du * du + v * v + w * w).sqrt()
      }
    }
  }
  if total > 0 { sum / total.to_double() } else { 0.0 }
}

fn is_airfoil3d_interface_cell(i : Int, j : Int, k : Int) -> Bool {
  if i <= 0 || i >= ny3 - 1 || j <= 0 || j >= nx3 - 1 || k <= 0 || k >= nz3 - 1 {
    false
  } else if get_airfoil3d_mask_at(i, j, k) == 1 {
    false
  } else {
    get_airfoil3d_mask_at(i - 1, j, k) == 1 ||
    get_airfoil3d_mask_at(i + 1, j, k) == 1 ||
    get_airfoil3d_mask_at(i, j - 1, k) == 1 ||
    get_airfoil3d_mask_at(i, j + 1, k) == 1 ||
    get_airfoil3d_mask_at(i, j, k - 1) == 1 ||
    get_airfoil3d_mask_at(i, j, k + 1) == 1
  }
}

pub fn get_airfoil3d_interface_cell_count() -> Int {
  let mut count = 0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        if is_airfoil3d_interface_cell(i, j, k) {
          count = count + 1
        }
      }
    }
  }
  count
}

pub fn get_airfoil3d_drag_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        if is_airfoil3d_interface_cell(i, j, k) {
          sum = sum + (airfoil3d_u_in - g_u_airfoil3d[0][i][j][k]).abs()
          count = count + 1
        }
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_airfoil3d_lift_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        if is_airfoil3d_interface_cell(i, j, k) {
          sum = sum + g_v_airfoil3d[0][i][j][k]
          count = count + 1
        }
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_airfoil3d_spanwise_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        if is_airfoil3d_interface_cell(i, j, k) {
          sum = sum + g_w_airfoil3d[0][i][j][k]
          count = count + 1
        }
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_airfoil3d_wake_deficit_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  let wake_j = (nx3 * 3) / 4
  for i = 1; i < ny3 - 1; i = i + 1 {
    for k = 1; k < nz3 - 1; k = k + 1 {
      if get_airfoil3d_mask_at(i, wake_j, k) == 0 {
        sum = sum + (airfoil3d_u_in - g_u_airfoil3d[0][i][wake_j][k]).abs()
        count = count + 1
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_airfoil3d_wake_crossflow_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  let wake_j = (nx3 * 3) / 4
  for i = 1; i < ny3 - 1; i = i + 1 {
    for k = 1; k < nz3 - 1; k = k + 1 {
      if get_airfoil3d_mask_at(i, wake_j, k) == 0 {
        let v = g_v_airfoil3d[0][i][wake_j][k]
        let w = g_w_airfoil3d[0][i][wake_j][k]
        sum = sum + (v * v + w * w).sqrt()
        count = count + 1
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_airfoil3d_wake_energy_loss_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  let wake_j = (nx3 * 3) / 4
  let inflow_energy = airfoil3d_u_in * airfoil3d_u_in
  for i = 1; i < ny3 - 1; i = i + 1 {
    for k = 1; k < nz3 - 1; k = k + 1 {
      if get_airfoil3d_mask_at(i, wake_j, k) == 0 {
        let u = g_u_airfoil3d[0][i][wake_j][k]
        let v = g_v_airfoil3d[0][i][wake_j][k]
        let w = g_w_airfoil3d[0][i][wake_j][k]
        let local_energy = u * u + v * v + w * w
        let loss = inflow_energy - local_energy
        if loss > 0.0 { sum = sum + loss }
        count = count + 1
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}
