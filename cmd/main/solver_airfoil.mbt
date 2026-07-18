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
