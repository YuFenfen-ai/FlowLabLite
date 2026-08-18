// 2D water-turbine passage geometry foundation.
//
// The passage uses smooth polynomial hub/shroud walls in the 2 x 2 domain.
// This is a geometry mask for later FVM/immersed-boundary flow cases.

fn turbine_xi(x : Double) -> Double {
  if x < 0.0 {
    0.0
  } else if x > 2.0 {
    1.0
  } else {
    x / 2.0
  }
}

pub fn get_turbine_lower_wall_at(x : Double) -> Double {
  let s = turbine_xi(x)
  0.35 + 0.08 * s * (1.0 - s)
}

pub fn get_turbine_upper_wall_at(x : Double) -> Double {
  let s = turbine_xi(x)
  1.65 - 0.12 * s * (1.0 - s)
}

pub fn get_turbine_fluid_at(x : Double, y : Double) -> Int {
  let yl = get_turbine_lower_wall_at(x)
  let yu = get_turbine_upper_wall_at(x)
  if y >= yl && y <= yu { 1 } else { 0 }
}

pub fn get_turbine_mask_at(i : Int, j : Int) -> Int {
  if i < 0 || i >= get_ny() || j < 0 || j >= get_nx() {
    0
  } else {
    let x = j.to_double() * get_dx()
    let y = i.to_double() * get_dy()
    get_turbine_fluid_at(x, y)
  }
}

pub fn get_turbine_fluid_cell_count() -> Int {
  let mut count = 0
  for i = 0; i < get_ny(); i = i + 1 {
    for j = 0; j < get_nx(); j = j + 1 {
      count = count + get_turbine_mask_at(i, j)
    }
  }
  count
}

let turbine_u_in : Double = 1.0
let g_u_turbine : Array[Array[Array[Double]]] = [create_zeros_2d(41, 41)]
let g_v_turbine : Array[Array[Array[Double]]] = [create_zeros_2d(41, 41)]
let g_u_turbine_tmp : Array[Array[Array[Double]]] = [create_zeros_2d(41, 41)]
let g_v_turbine_tmp : Array[Array[Array[Double]]] = [create_zeros_2d(41, 41)]
let g_turbine_steps : Array[Int] = [0]

fn copy_turbine_field(
  src : Array[Array[Double]],
  dst : Array[Array[Double]],
) -> Unit {
  for i = 0; i < get_ny(); i = i + 1 {
    for j = 0; j < get_nx(); j = j + 1 {
      dst[i][j] = src[i][j]
    }
  }
}

fn apply_turbine_case_mask() -> Unit {
  for i = 0; i < get_ny(); i = i + 1 {
    for j = 0; j < get_nx(); j = j + 1 {
      if get_turbine_mask_at(i, j) == 0 {
        g_u_turbine[0][i][j] = 0.0
        g_v_turbine[0][i][j] = 0.0
      }
    }
  }
}

pub fn init_turbine_case() -> Unit {
  let nr = get_ny()
  let nc = get_nx()
  g_turbine_steps[0] = 0
  g_u_turbine[0] = create_zeros_2d(nr, nc)
  g_v_turbine[0] = create_zeros_2d(nr, nc)
  g_u_turbine_tmp[0] = create_zeros_2d(nr, nc)
  g_v_turbine_tmp[0] = create_zeros_2d(nr, nc)
  for i = 0; i < nr; i = i + 1 {
    for j = 0; j < nc; j = j + 1 {
      if get_turbine_mask_at(i, j) == 1 {
        g_u_turbine[0][i][j] = turbine_u_in
        g_v_turbine[0][i][j] = 0.0
      }
    }
  }
  apply_turbine_case_mask()
}

fn turbine_case_step() -> Unit {
  copy_turbine_field(g_u_turbine[0], g_u_turbine_tmp[0])
  copy_turbine_field(g_v_turbine[0], g_v_turbine_tmp[0])
  let relax = 0.08
  for i = 1; i < get_ny() - 1; i = i + 1 {
    for j = 1; j < get_nx() - 1; j = j + 1 {
      if get_turbine_mask_at(i, j) == 1 {
        let u_avg = 0.25 * (
          g_u_turbine_tmp[0][i - 1][j] + g_u_turbine_tmp[0][i + 1][j] +
          g_u_turbine_tmp[0][i][j - 1] + g_u_turbine_tmp[0][i][j + 1]
        )
        g_u_turbine[0][i][j] = g_u_turbine_tmp[0][i][j] + relax * (u_avg - g_u_turbine_tmp[0][i][j])
        g_v_turbine[0][i][j] = 0.0
      }
    }
  }
  apply_turbine_case_mask()
}

pub fn run_turbine_n_steps(n : Int) -> Unit {
  for _k = 0; _k < n; _k = _k + 1 {
    turbine_case_step()
  }
  g_turbine_steps[0] = g_turbine_steps[0] + n
}

pub fn get_turbine_step_count() -> Int { g_turbine_steps[0] }

pub fn get_u_turbine_at(i : Int, j : Int) -> Double {
  if i >= 0 && i < get_ny() && j >= 0 && j < get_nx() {
    g_u_turbine[0][i][j]
  } else { 0.0 }
}

pub fn get_v_turbine_at(i : Int, j : Int) -> Double {
  if i >= 0 && i < get_ny() && j >= 0 && j < get_nx() {
    g_v_turbine[0][i][j]
  } else { 0.0 }
}

pub fn get_turbine_speed_norm() -> Double {
  let mut sum = 0.0
  let total = get_nx() * get_ny()
  for i = 0; i < get_ny(); i = i + 1 {
    for j = 0; j < get_nx(); j = j + 1 {
      let u = g_u_turbine[0][i][j]
      let v = g_v_turbine[0][i][j]
      sum = sum + (u * u + v * v).sqrt()
    }
  }
  if total > 0 { sum / total.to_double() } else { 0.0 }
}

pub fn get_turbine_flow_rate_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  for i = 0; i < get_ny(); i = i + 1 {
    for j = 0; j < get_nx(); j = j + 1 {
      if get_turbine_mask_at(i, j) == 1 {
        sum = sum + g_u_turbine[0][i][j]
        count = count + 1
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_turbine_crossflow_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  for i = 0; i < get_ny(); i = i + 1 {
    for j = 0; j < get_nx(); j = j + 1 {
      if get_turbine_mask_at(i, j) == 1 {
        sum = sum + g_v_turbine[0][i][j]
        count = count + 1
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_turbine_velocity_deficit_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  for i = 0; i < get_ny(); i = i + 1 {
    for j = 0; j < get_nx(); j = j + 1 {
      if get_turbine_mask_at(i, j) == 1 {
        sum = sum + (turbine_u_in - g_u_turbine[0][i][j]).abs()
        count = count + 1
      }
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_turbine_outlet_recovery_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  let outlet_j = get_nx() - 2
  for i = 1; i < get_ny() - 1; i = i + 1 {
    if get_turbine_mask_at(i, outlet_j) == 1 {
      sum = sum + g_u_turbine[0][i][outlet_j] / turbine_u_in
      count = count + 1
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_turbine_outlet_crossflow_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  let outlet_j = get_nx() - 2
  for i = 1; i < get_ny() - 1; i = i + 1 {
    if get_turbine_mask_at(i, outlet_j) == 1 {
      sum = sum + g_v_turbine[0][i][outlet_j].abs() / turbine_u_in
      count = count + 1
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}

pub fn get_turbine_outlet_energy_loss_proxy() -> Double {
  let mut sum = 0.0
  let mut count = 0
  let outlet_j = get_nx() - 2
  let inlet_energy = turbine_u_in * turbine_u_in
  for i = 1; i < get_ny() - 1; i = i + 1 {
    if get_turbine_mask_at(i, outlet_j) == 1 {
      let u = g_u_turbine[0][i][outlet_j]
      let v = g_v_turbine[0][i][outlet_j]
      let local_energy = u * u + v * v
      let loss = inlet_energy - local_energy
      if loss > 0.0 { sum = sum + loss / inlet_energy }
      count = count + 1
    }
  }
  if count > 0 { sum / count.to_double() } else { 0.0 }
}
