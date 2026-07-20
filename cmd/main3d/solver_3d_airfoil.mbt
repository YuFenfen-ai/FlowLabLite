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
