// 2D airfoil geometry helpers for immersed-boundary style disturbance cases.
//
// The first supported profile is a symmetric NACA 0012 placed in the 2 x 2
// domain from x = 0.5 to x = 1.5 with centerline y = 1.0.

let airfoil_x_le : Double = 0.5
let airfoil_y_mid : Double = 1.0
let airfoil_chord_len : Double = 1.0
let airfoil_thickness_ratio : Double = 0.12
let airfoil_u_inf : Double = 1.0

fn clamp01_airfoil(x : Double) -> Double {
  if x < 0.0 {
    0.0
  } else if x > 1.0 {
    1.0
  } else {
    x
  }
}

pub fn airfoil_half_thickness(x_over_c : Double) -> Double {
  let x = clamp01_airfoil(x_over_c)
  let x2 = x * x
  let x3 = x2 * x
  let x4 = x2 * x2
  let poly = 0.2969 * x.sqrt() - 0.1260 * x - 0.3516 * x2 + 0.2843 * x3 - 0.1015 * x4
  5.0 * airfoil_thickness_ratio * airfoil_chord_len * poly
}

pub fn get_airfoil_solid_at(x : Double, y : Double) -> Int {
  let xi = (x - airfoil_x_le) / airfoil_chord_len
  if xi < 0.0 || xi > 1.0 {
    0
  } else {
    let yt = airfoil_half_thickness(xi)
    if (y - airfoil_y_mid).abs() <= yt { 1 } else { 0 }
  }
}

pub fn get_airfoil_mask_at(i : Int, j : Int) -> Int {
  if i < 0 || i >= get_ny() || j < 0 || j >= get_nx() {
    0
  } else {
    let x = j.to_double() * get_dx()
    let y = i.to_double() * get_dy()
    get_airfoil_solid_at(x, y)
  }
}

pub fn get_airfoil_solid_cell_count() -> Int {
  let mut count = 0
  for i = 0; i < get_ny(); i = i + 1 {
    for j = 0; j < get_nx(); j = j + 1 {
      count = count + get_airfoil_mask_at(i, j)
    }
  }
  count
}

pub fn get_airfoil_u0_at(i : Int, j : Int) -> Double {
  if i < 0 || i >= get_ny() || j < 0 || j >= get_nx() {
    0.0
  } else if get_airfoil_mask_at(i, j) == 1 {
    0.0
  } else {
    airfoil_u_inf
  }
}

pub fn get_airfoil_v0_at(i : Int, j : Int) -> Double {
  if i < 0 || i >= get_ny() || j < 0 || j >= get_nx() {
    0.0
  } else {
    0.0
  }
}

pub fn get_airfoil_blockage_ratio() -> Double {
  let total = get_nx() * get_ny()
  if total > 0 {
    get_airfoil_solid_cell_count().to_double() / total.to_double()
  } else {
    0.0
  }
}

pub fn get_airfoil_disturbance_at(i : Int, j : Int) -> Double {
  if i < 0 || i >= get_ny() || j < 0 || j >= get_nx() {
    0.0
  } else {
    (airfoil_u_inf - get_airfoil_u0_at(i, j)).abs()
  }
}

let g_u_airfoil : Array[Array[Array[Double]]] = [create_zeros_2d(41, 41)]
let g_v_airfoil : Array[Array[Array[Double]]] = [create_zeros_2d(41, 41)]
let g_u_airfoil_tmp : Array[Array[Array[Double]]] = [create_zeros_2d(41, 41)]
let g_v_airfoil_tmp : Array[Array[Array[Double]]] = [create_zeros_2d(41, 41)]
let g_airfoil_steps : Array[Int] = [0]

fn copy_airfoil_field(
  src : Array[Array[Double]],
  dst : Array[Array[Double]],
) -> Unit {
  for i = 0; i < get_ny(); i = i + 1 {
    for j = 0; j < get_nx(); j = j + 1 {
      dst[i][j] = src[i][j]
    }
  }
}

fn apply_airfoil_case_mask() -> Unit {
  for i = 0; i < get_ny(); i = i + 1 {
    for j = 0; j < get_nx(); j = j + 1 {
      if get_airfoil_mask_at(i, j) == 1 {
        g_u_airfoil[0][i][j] = 0.0
        g_v_airfoil[0][i][j] = 0.0
      }
    }
  }
}

pub fn init_airfoil_case() -> Unit {
  let nr = get_ny()
  let nc = get_nx()
  g_airfoil_steps[0] = 0
  g_u_airfoil[0] = create_zeros_2d(nr, nc)
  g_v_airfoil[0] = create_zeros_2d(nr, nc)
  g_u_airfoil_tmp[0] = create_zeros_2d(nr, nc)
  g_v_airfoil_tmp[0] = create_zeros_2d(nr, nc)
  for i = 0; i < nr; i = i + 1 {
    for j = 0; j < nc; j = j + 1 {
      g_u_airfoil[0][i][j] = get_airfoil_u0_at(i, j)
      g_v_airfoil[0][i][j] = get_airfoil_v0_at(i, j)
    }
  }
  apply_airfoil_case_mask()
}

fn airfoil_case_step() -> Unit {
  copy_airfoil_field(g_u_airfoil[0], g_u_airfoil_tmp[0])
  copy_airfoil_field(g_v_airfoil[0], g_v_airfoil_tmp[0])
  let smooth = 0.1
  for i = 1; i < get_ny() - 1; i = i + 1 {
    for j = 1; j < get_nx() - 1; j = j + 1 {
      if get_airfoil_mask_at(i, j) == 0 {
        let u_avg = 0.25 * (
          g_u_airfoil_tmp[0][i - 1][j] + g_u_airfoil_tmp[0][i + 1][j] +
          g_u_airfoil_tmp[0][i][j - 1] + g_u_airfoil_tmp[0][i][j + 1]
        )
        let v_avg = 0.25 * (
          g_v_airfoil_tmp[0][i - 1][j] + g_v_airfoil_tmp[0][i + 1][j] +
          g_v_airfoil_tmp[0][i][j - 1] + g_v_airfoil_tmp[0][i][j + 1]
        )
        g_u_airfoil[0][i][j] = g_u_airfoil_tmp[0][i][j] + smooth * (u_avg - g_u_airfoil_tmp[0][i][j])
        g_v_airfoil[0][i][j] = g_v_airfoil_tmp[0][i][j] + smooth * (v_avg - g_v_airfoil_tmp[0][i][j])
      }
    }
  }
  apply_airfoil_case_mask()
}

pub fn run_airfoil_n_steps(n : Int) -> Unit {
  for _k = 0; _k < n; _k = _k + 1 {
    airfoil_case_step()
  }
  g_airfoil_steps[0] = g_airfoil_steps[0] + n
}

pub fn get_airfoil_step_count() -> Int { g_airfoil_steps[0] }

pub fn get_u_airfoil_at(i : Int, j : Int) -> Double {
  if i >= 0 && i < get_ny() && j >= 0 && j < get_nx() {
    g_u_airfoil[0][i][j]
  } else { 0.0 }
}

pub fn get_v_airfoil_at(i : Int, j : Int) -> Double {
  if i >= 0 && i < get_ny() && j >= 0 && j < get_nx() {
    g_v_airfoil[0][i][j]
  } else { 0.0 }
}

pub fn get_airfoil_disturbance_norm() -> Double {
  let mut sum = 0.0
  let total = get_nx() * get_ny()
  for i = 0; i < get_ny(); i = i + 1 {
    for j = 0; j < get_nx(); j = j + 1 {
      let du = airfoil_u_inf - g_u_airfoil[0][i][j]
      let dv = g_v_airfoil[0][i][j]
      sum = sum + (du * du + dv * dv).sqrt()
    }
  }
  if total > 0 { sum / total.to_double() } else { 0.0 }
}

fn is_airfoil_interface_cell(i : Int, j : Int) -> Bool {
  if i <= 0 || i >= get_ny() - 1 || j <= 0 || j >= get_nx() - 1 {
    false
  } else if get_airfoil_mask_at(i, j) == 1 {
    false
  } else {
    get_airfoil_mask_at(i - 1, j) == 1 ||
    get_airfoil_mask_at(i + 1, j) == 1 ||
    get_airfoil_mask_at(i, j - 1) == 1 ||
    get_airfoil_mask_at(i, j + 1) == 1
  }
}

pub fn get_airfoil_interface_cell_count() -> Int {
  let mut count = 0
  for i = 0; i < get_ny(); i = i + 1 {
    for j = 0; j < get_nx(); j = j + 1 {
      if is_airfoil_interface_cell(i, j) {
        count = count + 1
      }
    }
  }
  count
}

pub fn get_airfoil_drag_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  for i = 0; i < get_ny(); i = i + 1 {
    for j = 0; j < get_nx(); j = j + 1 {
      if is_airfoil_interface_cell(i, j) {
        sum = sum + (airfoil_u_inf - g_u_airfoil[0][i][j]).abs()
        count = count + 1
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_airfoil_lift_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  for i = 0; i < get_ny(); i = i + 1 {
    for j = 0; j < get_nx(); j = j + 1 {
      if is_airfoil_interface_cell(i, j) {
        sum = sum + g_v_airfoil[0][i][j]
        count = count + 1
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_airfoil_wake_deficit_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  let wake_j = (get_nx() * 3) / 4
  for i = 1; i < get_ny() - 1; i = i + 1 {
    if get_airfoil_mask_at(i, wake_j) == 0 {
      sum = sum + (airfoil_u_inf - g_u_airfoil[0][i][wake_j]).abs()
      count = count + 1
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_airfoil_wake_crossflow_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  let wake_j = (get_nx() * 3) / 4
  for i = 1; i < get_ny() - 1; i = i + 1 {
    if get_airfoil_mask_at(i, wake_j) == 0 {
      sum = sum + g_v_airfoil[0][i][wake_j].abs()
      count = count + 1
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_airfoil_wake_energy_loss_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  let wake_j = (get_nx() * 3) / 4
  let inflow_energy = airfoil_u_inf * airfoil_u_inf
  for i = 1; i < get_ny() - 1; i = i + 1 {
    if get_airfoil_mask_at(i, wake_j) == 0 {
      let u = g_u_airfoil[0][i][wake_j]
      let v = g_v_airfoil[0][i][wake_j]
      let local_energy = u * u + v * v
      let loss = inflow_energy - local_energy
      if loss > 0.0 { sum = sum + loss }
      count = count + 1
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}
