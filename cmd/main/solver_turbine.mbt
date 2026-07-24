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
