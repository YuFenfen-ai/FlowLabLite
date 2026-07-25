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
