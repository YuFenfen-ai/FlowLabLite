// 3D water-turbine passage geometry foundation.
//
// The x-y passage follows smooth hub/shroud walls and is extruded through the
// middle half of the z-domain. It provides a tested mask for later 3D passage
// flow algorithms.

let turbine3d_z_min : Double = 0.5
let turbine3d_z_max : Double = 1.5

fn turbine3d_xi(x : Double) -> Double {
  if x < 0.0 {
    0.0
  } else if x > 2.0 {
    1.0
  } else {
    x / 2.0
  }
}

pub fn get_turbine3d_lower_wall_at(x : Double) -> Double {
  let s = turbine3d_xi(x)
  0.35 + 0.08 * s * (1.0 - s)
}

pub fn get_turbine3d_upper_wall_at(x : Double) -> Double {
  let s = turbine3d_xi(x)
  1.65 - 0.12 * s * (1.0 - s)
}

pub fn get_turbine3d_fluid_at(x : Double, y : Double, z : Double) -> Int {
  if z < turbine3d_z_min || z > turbine3d_z_max {
    0
  } else {
    let yl = get_turbine3d_lower_wall_at(x)
    let yu = get_turbine3d_upper_wall_at(x)
    if y >= yl && y <= yu { 1 } else { 0 }
  }
}

pub fn get_turbine3d_mask_at(i : Int, j : Int, k : Int) -> Int {
  if i < 0 || i >= ny3 || j < 0 || j >= nx3 || k < 0 || k >= nz3 {
    0
  } else {
    let x = j.to_double() * dx3
    let y = i.to_double() * dy3
    let z = k.to_double() * dz3
    get_turbine3d_fluid_at(x, y, z)
  }
}

pub fn get_turbine3d_fluid_cell_count() -> Int {
  let mut count = 0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        count = count + get_turbine3d_mask_at(i, j, k)
      }
    }
  }
  count
}

pub fn get_turbine3d_blockage_ratio() -> Double {
  let total = nx3 * ny3 * nz3
  if total > 0 {
    get_turbine3d_fluid_cell_count().to_double() / total.to_double()
  } else {
    0.0
  }
}

let turbine3d_u_in : Double = 1.0
let g_u_turbine3d : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_v_turbine3d : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_w_turbine3d : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_u_turbine3d_tmp : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_v_turbine3d_tmp : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_w_turbine3d_tmp : Array[Array[Array[Array[Double]]]] = [zeros3d(ny3, nx3, nz3)]
let g_turbine3d_steps : Array[Int] = [0]

fn apply_turbine3d_case_mask() -> Unit {
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        if get_turbine3d_mask_at(i, j, k) == 0 {
          g_u_turbine3d[0][i][j][k] = 0.0
          g_v_turbine3d[0][i][j][k] = 0.0
          g_w_turbine3d[0][i][j][k] = 0.0
        }
      }
    }
  }
}

pub fn init_turbine3d_case() -> Unit {
  g_turbine3d_steps[0] = 0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        if get_turbine3d_mask_at(i, j, k) == 1 {
          let y = i.to_double() * dy3
          let z = k.to_double() * dz3
          let y_shape = (y * (len3 - y)) / (len3 * len3)
          let z_shape = (z * (len3 - z)) / (len3 * len3)
          g_u_turbine3d[0][i][j][k] = turbine3d_u_in
          g_v_turbine3d[0][i][j][k] = 0.01 * y_shape
          g_w_turbine3d[0][i][j][k] = 0.01 * z_shape
        } else {
          g_u_turbine3d[0][i][j][k] = 0.0
          g_v_turbine3d[0][i][j][k] = 0.0
          g_w_turbine3d[0][i][j][k] = 0.0
        }
        g_u_turbine3d_tmp[0][i][j][k] = 0.0
        g_v_turbine3d_tmp[0][i][j][k] = 0.0
        g_w_turbine3d_tmp[0][i][j][k] = 0.0
      }
    }
  }
  apply_turbine3d_case_mask()
}

fn turbine3d_case_step() -> Unit {
  copy3d(g_u_turbine3d[0], g_u_turbine3d_tmp[0], ny3, nx3, nz3)
  copy3d(g_v_turbine3d[0], g_v_turbine3d_tmp[0], ny3, nx3, nz3)
  copy3d(g_w_turbine3d[0], g_w_turbine3d_tmp[0], ny3, nx3, nz3)
  let relax = 0.05
  for i = 1; i < ny3 - 1; i = i + 1 {
    for j = 1; j < nx3 - 1; j = j + 1 {
      for k = 1; k < nz3 - 1; k = k + 1 {
        if get_turbine3d_mask_at(i, j, k) == 1 {
          let u_avg = (
            g_u_turbine3d_tmp[0][i - 1][j][k] +
            g_u_turbine3d_tmp[0][i + 1][j][k] +
            g_u_turbine3d_tmp[0][i][j - 1][k] +
            g_u_turbine3d_tmp[0][i][j + 1][k] +
            g_u_turbine3d_tmp[0][i][j][k - 1] +
            g_u_turbine3d_tmp[0][i][j][k + 1]
          ) / 6.0
          let v_avg = (
            g_v_turbine3d_tmp[0][i - 1][j][k] +
            g_v_turbine3d_tmp[0][i + 1][j][k] +
            g_v_turbine3d_tmp[0][i][j - 1][k] +
            g_v_turbine3d_tmp[0][i][j + 1][k] +
            g_v_turbine3d_tmp[0][i][j][k - 1] +
            g_v_turbine3d_tmp[0][i][j][k + 1]
          ) / 6.0
          let w_avg = (
            g_w_turbine3d_tmp[0][i - 1][j][k] +
            g_w_turbine3d_tmp[0][i + 1][j][k] +
            g_w_turbine3d_tmp[0][i][j - 1][k] +
            g_w_turbine3d_tmp[0][i][j + 1][k] +
            g_w_turbine3d_tmp[0][i][j][k - 1] +
            g_w_turbine3d_tmp[0][i][j][k + 1]
          ) / 6.0
          let u_old = g_u_turbine3d_tmp[0][i][j][k]
          let v_old = g_v_turbine3d_tmp[0][i][j][k]
          let w_old = g_w_turbine3d_tmp[0][i][j][k]
          g_u_turbine3d[0][i][j][k] = u_old + relax * (u_avg - u_old)
          g_v_turbine3d[0][i][j][k] = v_old + relax * (v_avg - v_old)
          g_w_turbine3d[0][i][j][k] = w_old + relax * (w_avg - w_old)
        }
      }
    }
  }
  apply_turbine3d_case_mask()
}

pub fn run_turbine3d_n_steps(n : Int) -> Unit {
  for _s = 0; _s < n; _s = _s + 1 {
    turbine3d_case_step()
  }
  g_turbine3d_steps[0] = g_turbine3d_steps[0] + n
}

pub fn get_turbine3d_step_count() -> Int { g_turbine3d_steps[0] }

pub fn get_u_turbine3d_at(i : Int, j : Int, k : Int) -> Double {
  if i >= 0 && i < ny3 && j >= 0 && j < nx3 && k >= 0 && k < nz3 {
    g_u_turbine3d[0][i][j][k]
  } else { 0.0 }
}

pub fn get_v_turbine3d_at(i : Int, j : Int, k : Int) -> Double {
  if i >= 0 && i < ny3 && j >= 0 && j < nx3 && k >= 0 && k < nz3 {
    g_v_turbine3d[0][i][j][k]
  } else { 0.0 }
}

pub fn get_w_turbine3d_at(i : Int, j : Int, k : Int) -> Double {
  if i >= 0 && i < ny3 && j >= 0 && j < nx3 && k >= 0 && k < nz3 {
    g_w_turbine3d[0][i][j][k]
  } else { 0.0 }
}

pub fn get_turbine3d_speed_norm() -> Double {
  let mut sum = 0.0
  let total = nx3 * ny3 * nz3
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        let u = g_u_turbine3d[0][i][j][k]
        let v = g_v_turbine3d[0][i][j][k]
        let w = g_w_turbine3d[0][i][j][k]
        sum = sum + (u * u + v * v + w * w).sqrt()
      }
    }
  }
  if total > 0 { sum / total.to_double() } else { 0.0 }
}

pub fn get_turbine3d_flow_rate_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        if get_turbine3d_mask_at(i, j, k) == 1 {
          sum = sum + g_u_turbine3d[0][i][j][k]
          count = count + 1
        }
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_turbine3d_crossflow_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        if get_turbine3d_mask_at(i, j, k) == 1 {
          sum = sum + g_v_turbine3d[0][i][j][k]
          count = count + 1
        }
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_turbine3d_spanwise_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        if get_turbine3d_mask_at(i, j, k) == 1 {
          sum = sum + g_w_turbine3d[0][i][j][k]
          count = count + 1
        }
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_turbine3d_velocity_deficit_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        if get_turbine3d_mask_at(i, j, k) == 1 {
          sum = sum + (turbine3d_u_in - g_u_turbine3d[0][i][j][k]).abs()
          count = count + 1
        }
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_turbine3d_outlet_recovery_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  let outlet_j = nx3 - 2
  for i = 1; i < ny3 - 1; i = i + 1 {
    for k = 1; k < nz3 - 1; k = k + 1 {
      if get_turbine3d_mask_at(i, outlet_j, k) == 1 {
        sum = sum + g_u_turbine3d[0][i][outlet_j][k] / turbine3d_u_in
        count = count + 1
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_turbine3d_outlet_swirl_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  let outlet_j = nx3 - 2
  for i = 1; i < ny3 - 1; i = i + 1 {
    for k = 1; k < nz3 - 1; k = k + 1 {
      if get_turbine3d_mask_at(i, outlet_j, k) == 1 {
        let v = g_v_turbine3d[0][i][outlet_j][k]
        let w = g_w_turbine3d[0][i][outlet_j][k]
        sum = sum + (v * v + w * w).sqrt() / turbine3d_u_in
        count = count + 1
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_turbine3d_outlet_energy_loss_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  let outlet_j = nx3 - 2
  let inlet_energy = turbine3d_u_in * turbine3d_u_in
  for i = 1; i < ny3 - 1; i = i + 1 {
    for k = 1; k < nz3 - 1; k = k + 1 {
      if get_turbine3d_mask_at(i, outlet_j, k) == 1 {
        let u = g_u_turbine3d[0][i][outlet_j][k]
        let v = g_v_turbine3d[0][i][outlet_j][k]
        let w = g_w_turbine3d[0][i][outlet_j][k]
        let local_energy = u * u + v * v + w * w
        let loss = inlet_energy - local_energy
        if loss > 0.0 { sum = sum + loss / inlet_energy }
        count = count + 1
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}
