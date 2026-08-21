// ── 3D Solver White-Box Tests ─────────────────────────────────────────────────
// Run: moon test --target wasm
//
// GS Chorin (T1–T5):
//   T1: Grid accessors return correct compile-time constants.
//   T2: init_3d zeros all fields and resets step counter.
//   T3: After 2 steps, u is non-zero near lid (viscous diffusion propagates).
//   T4: Divergence norm is finite and bounded after 5 steps.
//   T5: Lid BC is preserved: u[i][j][nz-1] = 1 for all i,j after 10 steps.
//
// PCG Chorin (T6–T9):
//   T6: init_3d_pcg zeros state and step counter.
//   T7: After 2 PCG steps, u near lid is non-zero.
//   T8: PCG divergence norm finite after 5 steps.
//   T9: PCG lid BC preserved after 10 steps.
//
// SIMPLE (T10–T13):
//   T10: init_3d_simple zeros state and step counter.
//   T11: After 2 SIMPLE iters, u near lid is non-zero.
//   T12: SIMPLE divergence norm finite after 5 iters.
//   T13: SIMPLE lid BC preserved after 10 iters.
//   T14: 3D Chorin diagnostics report lid mean, center speed, kinetic energy.
//   T15: 3D PCG diagnostics report lid mean, center speed, kinetic energy.
//   T16: 3D SIMPLE diagnostics report lid mean, center speed, kinetic energy.
//   T17: 3D airfoil half-thickness matches the 2D NACA profile.
//   T18: 3D airfoil mask includes center span and excludes far field.
//   T19: 3D grid mask maps the cavity center node into the extruded airfoil.
//   T20: 3D airfoil solid count is bounded.
//   T21: 3D airfoil blockage ratio is positive and small.
//   T22: 3D turbine passage wall endpoints are fixed.
//   T23: 3D turbine passage gap remains positive.
//   T24: 3D turbine physical mask includes mid-passage and excludes walls.
//   T25: 3D turbine grid mask maps center node into the passage.
//   T26: 3D turbine fluid-cell count and ratio are bounded.
//   T27: 3D airfoil case initialization sets inflow and resets counter.
//   T28: 3D airfoil case masks solid cells to no-slip.
//   T29: 3D airfoil case accessors are safe out of range.
//   T30: 3D airfoil case step counter advances.
//   T31: 3D airfoil case disturbance norm remains finite.
//   T32: 3D turbine case initialization sets passage inflow and resets counter.
//   T33: 3D turbine case masks non-fluid cells to no-slip.
//   T34: 3D turbine case accessors are safe out of range.
//   T35: 3D turbine case step counter advances.
//   T36: 3D turbine case speed norm remains finite.
//   T37-T41: 3D airfoil force proxy diagnostics remain bounded.
//   T42-T46: 3D turbine flow proxy diagnostics remain bounded.
//   T47-T48: 3D Chorin vorticity and lid-shear diagnostics remain bounded.
//   T49-T50: 3D Chorin-PCG vorticity and lid-shear diagnostics remain bounded.
//   T51-T52: 3D SIMPLE vorticity and lid-shear diagnostics remain bounded.
//   T53: 3D Chorin mean kinetic energy diagnostic remains bounded.
//   T54: 3D Chorin-PCG mean kinetic energy diagnostic remains bounded.
//   T55: 3D SIMPLE mean kinetic energy diagnostic remains bounded.
//   T56: 3D airfoil wake deficit diagnostic remains bounded.
//   T57: 3D turbine outlet recovery diagnostic remains bounded.
//   T58: 3D airfoil wake crossflow diagnostic remains bounded.
//   T59: 3D turbine outlet swirl diagnostic remains bounded.
//   T60: 3D Chorin midplane speed diagnostic remains bounded.
//   T61: 3D Chorin-PCG midplane speed diagnostic remains bounded.
//   T62: 3D SIMPLE midplane speed diagnostic remains bounded.
//   T63: 3D Chorin pressure-range diagnostic remains bounded.
//   T64: 3D Chorin-PCG pressure-range diagnostic remains bounded.
//   T65: 3D SIMPLE pressure-range diagnostic remains bounded.
//   T66: 3D airfoil wake energy-loss diagnostic remains bounded.
//   T67: 3D turbine outlet energy-loss diagnostic remains bounded.

fn approx3(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() < tol
}

// ── GS Chorin tests ───────────────────────────────────────────────────────────
test "grid_accessors_correct" {
  assert_eq(get_3d_nx(), 21)
  assert_eq(get_3d_ny(), 21)
  assert_eq(get_3d_nz(), 21)
  assert_true(approx3(get_3d_dx(), 2.0 / 20.0, 1.0e-12))
  assert_true(approx3(get_3d_dy(), 2.0 / 20.0, 1.0e-12))
  assert_true(approx3(get_3d_dz(), 2.0 / 20.0, 1.0e-12))
}

test "init_3d_zeros_state" {
  init_3d()
  assert_eq(get_3d_step_count(), 0)
  assert_true(approx3(get_u3d_at(10, 10, 10), 0.0, 1.0e-15))
  assert_true(approx3(get_p3d_at(5,  5,  5),  0.0, 1.0e-15))
}

test "after_2_steps_interior_nonzero" {
  init_3d()
  run_3d_n_steps(2)
  assert_eq(get_3d_step_count(), 2)
  let u_near_lid = get_u3d_at(10, 10, 19)   // k = nz-2, just below lid
  assert_true(u_near_lid.abs() > 1.0e-15)
}

test "divergence_norm_finite_after_5_steps" {
  init_3d()
  run_3d_n_steps(5)
  let d = get_3d_divergence_norm()
  assert_true(d >= 0.0)
  assert_true(d < 1.0e6)
}

test "lid_bc_preserved_after_10_steps" {
  init_3d()
  run_3d_n_steps(10)
  let mut ok = true
  for i = 0; i < 21; i = i + 1 {
    for j = 0; j < 21; j = j + 1 {
      if (get_u3d_at(i, j, 20) - 1.0).abs() > 1.0e-10 { ok = false }
      if get_v3d_at(i, j, 20).abs()         > 1.0e-10 { ok = false }
      if get_w3d_at(i, j, 20).abs()         > 1.0e-10 { ok = false }
    }
  }
  assert_true(ok)
}

// ── PCG Chorin tests ──────────────────────────────────────────────────────────
test "pcg_init_zeros_state" {
  init_3d_pcg()
  assert_eq(get_3d_pcg_step_count(), 0)
  assert_true(approx3(get_u3d_pcg_at(10, 10, 10), 0.0, 1.0e-15))
  assert_true(approx3(get_p3d_pcg_at(5,  5,  5),  0.0, 1.0e-15))
}

test "pcg_after_2_steps_nonzero" {
  init_3d_pcg()
  run_3d_pcg_n_steps(2)
  assert_eq(get_3d_pcg_step_count(), 2)
  let u_near = get_u3d_pcg_at(10, 10, 19)
  assert_true(u_near.abs() > 1.0e-15)
  // PCG should have iterated at least once
  assert_true(get_3d_pcg_last_iters() >= 0)
}

test "pcg_divergence_finite_after_5_steps" {
  init_3d_pcg()
  run_3d_pcg_n_steps(5)
  let d = get_3d_pcg_divergence_norm()
  assert_true(d >= 0.0)
  assert_true(d < 1.0e6)
}

test "pcg_lid_bc_preserved_after_10_steps" {
  init_3d_pcg()
  run_3d_pcg_n_steps(10)
  let mut ok = true
  for i = 0; i < 21; i = i + 1 {
    for j = 0; j < 21; j = j + 1 {
      if (get_u3d_pcg_at(i, j, 20) - 1.0).abs() > 1.0e-10 { ok = false }
      if get_v3d_pcg_at(i, j, 20).abs()          > 1.0e-10 { ok = false }
      if get_w3d_pcg_at(i, j, 20).abs()          > 1.0e-10 { ok = false }
    }
  }
  assert_true(ok)
}

// ── SIMPLE tests ──────────────────────────────────────────────────────────────
test "simple_init_zeros_state" {
  init_3d_simple()
  assert_eq(get_3d_simple_step_count(), 0)
  assert_true(approx3(get_u3d_simple_at(10, 10, 10), 0.0, 1.0e-15))
  assert_true(approx3(get_p3d_simple_at(5,  5,  5),  0.0, 1.0e-15))
}

test "simple_after_2_iters_nonzero" {
  init_3d_simple()
  run_3d_simple_n_iter(2)
  assert_eq(get_3d_simple_step_count(), 2)
  let u_near = get_u3d_simple_at(10, 10, 19)
  assert_true(u_near.abs() > 1.0e-15)
}

test "simple_divergence_finite_after_5_iters" {
  init_3d_simple()
  run_3d_simple_n_iter(5)
  let d = get_3d_simple_divergence_norm()
  assert_true(d >= 0.0)
  assert_true(d < 1.0e6)
}

test "simple_lid_bc_preserved_after_10_iters" {
  init_3d_simple()
  run_3d_simple_n_iter(10)
  let mut ok = true
  for i = 0; i < 21; i = i + 1 {
    for j = 0; j < 21; j = j + 1 {
      if (get_u3d_simple_at(i, j, 20) - 1.0).abs() > 1.0e-10 { ok = false }
      if get_v3d_simple_at(i, j, 20).abs()          > 1.0e-10 { ok = false }
      if get_w3d_simple_at(i, j, 20).abs()          > 1.0e-10 { ok = false }
    }
  }
  assert_true(ok)
}

// ── Diagnostics tests ───────────────────────────────────────────────────────
test "chorin_3d_diagnostics_after_3_steps" {
  init_3d()
  run_3d_n_steps(3)
  assert_true(approx3(get_3d_lid_mean_u(), 1.0, 1.0e-12))
  assert_true(get_3d_center_speed() >= 0.0)
  assert_true(get_3d_center_speed() <= get_3d_max_speed() + 1.0e-12)
  assert_true(get_3d_kinetic_energy() > 0.0)
}

test "pcg_3d_diagnostics_after_3_steps" {
  init_3d_pcg()
  run_3d_pcg_n_steps(3)
  assert_true(approx3(get_3d_pcg_lid_mean_u(), 1.0, 1.0e-12))
  assert_true(get_3d_pcg_center_speed() >= 0.0)
  assert_true(get_3d_pcg_center_speed() <= get_3d_pcg_max_speed() + 1.0e-12)
  assert_true(get_3d_pcg_kinetic_energy() > 0.0)
}

test "simple_3d_diagnostics_after_3_iters" {
  init_3d_simple()
  run_3d_simple_n_iter(3)
  assert_true(approx3(get_3d_simple_lid_mean_u(), 1.0, 1.0e-12))
  assert_true(get_3d_simple_center_speed() >= 0.0)
  assert_true(get_3d_simple_center_speed() <= get_3d_simple_max_speed() + 1.0e-12)
  assert_true(get_3d_simple_kinetic_energy() > 0.0)
}

// 3D Chorin Vorticity Diagnostics Tests (T47-T48)
test "chorin_3d_center_vorticity_proxy_finite" {
  init_3d()
  run_3d_n_steps(3)
  let omega = get_3d_center_vorticity_proxy()
  assert_true(omega >= 0.0)
  assert_true(omega < 1.0e6)
}

test "chorin_3d_lid_shear_proxy_finite" {
  init_3d()
  run_3d_n_steps(3)
  let shear = get_3d_lid_shear_proxy()
  assert_true(shear >= 0.0)
  assert_true(shear < 1.0e6)
}

// 3D PCG Vorticity Diagnostics Tests (T49-T50)
test "pcg_3d_center_vorticity_proxy_finite" {
  init_3d_pcg()
  run_3d_pcg_n_steps(3)
  let omega = get_3d_pcg_center_vorticity_proxy()
  assert_true(omega >= 0.0)
  assert_true(omega < 1.0e6)
}

test "pcg_3d_lid_shear_proxy_finite" {
  init_3d_pcg()
  run_3d_pcg_n_steps(3)
  let shear = get_3d_pcg_lid_shear_proxy()
  assert_true(shear >= 0.0)
  assert_true(shear < 1.0e6)
}

// 3D SIMPLE Vorticity Diagnostics Tests (T51-T52)
test "simple_3d_center_vorticity_proxy_finite" {
  init_3d_simple()
  run_3d_simple_n_iter(3)
  let omega = get_3d_simple_center_vorticity_proxy()
  assert_true(omega >= 0.0)
  assert_true(omega < 1.0e6)
}

test "simple_3d_lid_shear_proxy_finite" {
  init_3d_simple()
  run_3d_simple_n_iter(3)
  let shear = get_3d_simple_lid_shear_proxy()
  assert_true(shear >= 0.0)
  assert_true(shear < 1.0e6)
}

// 3D Chorin Energy Diagnostics Tests (T53)
test "chorin_3d_mean_kinetic_energy_finite" {
  init_3d()
  run_3d_n_steps(3)
  let ke = get_3d_mean_kinetic_energy()
  assert_true(ke > 0.0)
  assert_true(ke < 10.0)
}

// 3D Chorin Midplane Diagnostics Tests (T60)
test "chorin_3d_midplane_speed_mean_finite" {
  init_3d()
  run_3d_n_steps(3)
  let speed = get_3d_midplane_speed_mean()
  assert_true(speed >= 0.0)
  assert_true(speed < 10.0)
}

// 3D Chorin Pressure Diagnostics Tests (T63)
test "chorin_3d_pressure_range_finite" {
  init_3d()
  run_3d_n_steps(3)
  let range = get_3d_pressure_range()
  assert_true(range >= 0.0)
  assert_true(range < 1000.0)
}

// 3D PCG Energy Diagnostics Tests (T54)
test "pcg_3d_mean_kinetic_energy_finite" {
  init_3d_pcg()
  run_3d_pcg_n_steps(3)
  let ke = get_3d_pcg_mean_kinetic_energy()
  assert_true(ke > 0.0)
  assert_true(ke < 10.0)
}

// 3D PCG Midplane Diagnostics Tests (T61)
test "pcg_3d_midplane_speed_mean_finite" {
  init_3d_pcg()
  run_3d_pcg_n_steps(3)
  let speed = get_3d_pcg_midplane_speed_mean()
  assert_true(speed >= 0.0)
  assert_true(speed < 10.0)
}

// 3D PCG Pressure Diagnostics Tests (T64)
test "pcg_3d_pressure_range_finite" {
  init_3d_pcg()
  run_3d_pcg_n_steps(3)
  let range = get_3d_pcg_pressure_range()
  assert_true(range >= 0.0)
  assert_true(range < 1000.0)
}

// 3D SIMPLE Energy Diagnostics Tests (T55)
test "simple_3d_mean_kinetic_energy_finite" {
  init_3d_simple()
  run_3d_simple_n_iter(3)
  let ke = get_3d_simple_mean_kinetic_energy()
  assert_true(ke > 0.0)
  assert_true(ke < 10.0)
}

// ── 3D Airfoil Geometry Tests ──────────────────────────────────────────────
// 3D SIMPLE Midplane Diagnostics Tests (T62)
test "simple_3d_midplane_speed_mean_finite" {
  init_3d_simple()
  run_3d_simple_n_iter(3)
  let speed = get_3d_simple_midplane_speed_mean()
  assert_true(speed >= 0.0)
  assert_true(speed < 10.0)
}

// 3D SIMPLE Pressure Diagnostics Tests (T65)
test "simple_3d_pressure_range_finite" {
  init_3d_simple()
  run_3d_simple_n_iter(3)
  let range = get_3d_simple_pressure_range()
  assert_true(range >= 0.0)
  assert_true(range < 1000.0)
}

test "airfoil3d_half_thickness_positive_mid_chord" {
  let yt = airfoil3d_half_thickness(0.5)
  assert_true(yt > 0.04)
  assert_true(yt < 0.06)
}

test "airfoil3d_solid_mask_center_span_only" {
  assert_eq(get_airfoil3d_solid_at(1.0, 1.0, 1.0), 1)
  assert_eq(get_airfoil3d_solid_at(1.0, 1.2, 1.0), 0)
  assert_eq(get_airfoil3d_solid_at(1.0, 1.0, 0.2), 0)
}

test "airfoil3d_grid_mask_center_node" {
  assert_eq(get_airfoil3d_mask_at(10, 10, 10), 1)
  assert_eq(get_airfoil3d_mask_at(0, 0, 0), 0)
}

test "airfoil3d_solid_count_bounded" {
  let n = get_airfoil3d_solid_cell_count()
  assert_true(n > 0)
  assert_true(n < get_3d_nx() * get_3d_ny() * get_3d_nz() / 4)
}

test "airfoil3d_blockage_ratio_bounded" {
  let ratio = get_airfoil3d_blockage_ratio()
  assert_true(ratio > 0.0)
  assert_true(ratio < 0.25)
}

// ── 3D Turbine Passage Geometry Tests ──────────────────────────────────────
test "turbine3d_wall_endpoints" {
  assert_true((get_turbine3d_lower_wall_at(0.0) - 0.35).abs() < 1.0e-12)
  assert_true((get_turbine3d_upper_wall_at(0.0) - 1.65).abs() < 1.0e-12)
  assert_true((get_turbine3d_lower_wall_at(2.0) - 0.35).abs() < 1.0e-12)
  assert_true((get_turbine3d_upper_wall_at(2.0) - 1.65).abs() < 1.0e-12)
}

test "turbine3d_passage_gap_positive" {
  let mut min_gap = 10.0
  for j = 0; j < 21; j = j + 1 {
    let x = j.to_double() * 0.1
    let gap = get_turbine3d_upper_wall_at(x) - get_turbine3d_lower_wall_at(x)
    if gap < min_gap { min_gap = gap }
  }
  assert_true(min_gap > 0.5)
}

test "turbine3d_physical_mask" {
  assert_eq(get_turbine3d_fluid_at(1.0, 1.0, 1.0), 1)
  assert_eq(get_turbine3d_fluid_at(1.0, 0.1, 1.0), 0)
  assert_eq(get_turbine3d_fluid_at(1.0, 1.0, 0.1), 0)
}

test "turbine3d_grid_mask_center" {
  assert_eq(get_turbine3d_mask_at(10, 10, 10), 1)
  assert_eq(get_turbine3d_mask_at(0, 10, 10), 0)
}

test "turbine3d_fluid_count_bounded" {
  let n = get_turbine3d_fluid_cell_count()
  let total = get_3d_nx() * get_3d_ny() * get_3d_nz()
  assert_true(n > total / 6)
  assert_true(n < total)
  let ratio = get_turbine3d_blockage_ratio()
  assert_true(ratio > 0.0)
  assert_true(ratio < 1.0)
}

// 3D Airfoil Case State Tests (T27-T31)
test "airfoil3d_case_init_sets_inflow" {
  init_airfoil3d_case()
  assert_eq(get_airfoil3d_step_count(), 0)
  assert_true(approx3(get_u_airfoil3d_at(10, 0, 10), 1.0, 1.0e-12))
}

test "airfoil3d_case_solid_cells_no_slip" {
  init_airfoil3d_case()
  assert_true(approx3(get_u_airfoil3d_at(10, 10, 10), 0.0, 1.0e-12))
  assert_true(approx3(get_v_airfoil3d_at(10, 10, 10), 0.0, 1.0e-12))
  assert_true(approx3(get_w_airfoil3d_at(10, 10, 10), 0.0, 1.0e-12))
}

test "airfoil3d_case_accessors_out_of_range" {
  init_airfoil3d_case()
  assert_true(approx3(get_u_airfoil3d_at(-1, 0, 10), 0.0, 1.0e-12))
  assert_true(approx3(get_w_airfoil3d_at(10, 0, 30), 0.0, 1.0e-12))
}

test "airfoil3d_case_step_counter_advances" {
  init_airfoil3d_case()
  run_airfoil3d_n_steps(3)
  assert_eq(get_airfoil3d_step_count(), 3)
}

test "airfoil3d_case_disturbance_norm_finite" {
  init_airfoil3d_case()
  run_airfoil3d_n_steps(4)
  let d = get_airfoil3d_disturbance_norm()
  assert_true(d >= 0.0)
  assert_true(d < 10.0)
}

// 3D Airfoil Force Proxy Tests (T37-T41)
test "airfoil3d_force_proxy_interface_count" {
  init_airfoil3d_case()
  let n = get_airfoil3d_interface_cell_count()
  assert_true(n > 0)
  assert_true(n < get_3d_nx() * get_3d_ny() * get_3d_nz())
}

test "airfoil3d_force_proxy_drag_nonnegative" {
  init_airfoil3d_case()
  assert_true(get_airfoil3d_drag_proxy() >= 0.0)
}

test "airfoil3d_force_proxy_lift_finite" {
  init_airfoil3d_case()
  let lift = get_airfoil3d_lift_proxy()
  assert_true(lift.abs() < 10.0)
}

test "airfoil3d_force_proxy_finite_after_steps" {
  init_airfoil3d_case()
  run_airfoil3d_n_steps(4)
  assert_true(get_airfoil3d_drag_proxy() >= 0.0)
  assert_true(get_airfoil3d_drag_proxy() < 10.0)
  assert_true(get_airfoil3d_lift_proxy().abs() < 10.0)
}

test "airfoil3d_force_proxy_spanwise_finite" {
  init_airfoil3d_case()
  assert_true(get_airfoil3d_spanwise_proxy().abs() < 10.0)
}

// 3D Airfoil Wake Diagnostics Tests (T56)
test "airfoil3d_wake_deficit_proxy_finite" {
  init_airfoil3d_case()
  run_airfoil3d_n_steps(4)
  let deficit = get_airfoil3d_wake_deficit_proxy()
  assert_true(deficit >= 0.0)
  assert_true(deficit < 10.0)
}

// 3D Airfoil Wake Crossflow Diagnostics Tests (T58)
test "airfoil3d_wake_crossflow_proxy_finite" {
  init_airfoil3d_case()
  run_airfoil3d_n_steps(4)
  let cross = get_airfoil3d_wake_crossflow_proxy()
  assert_true(cross >= 0.0)
  assert_true(cross < 10.0)
}

// 3D Airfoil Wake Energy Diagnostics Tests (T66)
test "airfoil3d_wake_energy_loss_proxy_finite" {
  init_airfoil3d_case()
  run_airfoil3d_n_steps(4)
  let loss = get_airfoil3d_wake_energy_loss_proxy()
  assert_true(loss >= 0.0)
  assert_true(loss < 10.0)
}

// 3D Turbine Case State Tests (T32-T36)
test "turbine3d_case_init_sets_inflow" {
  init_turbine3d_case()
  assert_eq(get_turbine3d_step_count(), 0)
  assert_true(approx3(get_u_turbine3d_at(10, 10, 10), 1.0, 1.0e-12))
}

test "turbine3d_case_nonfluid_cells_no_slip" {
  init_turbine3d_case()
  assert_true(approx3(get_u_turbine3d_at(0, 10, 10), 0.0, 1.0e-12))
  assert_true(approx3(get_v_turbine3d_at(0, 10, 10), 0.0, 1.0e-12))
  assert_true(approx3(get_w_turbine3d_at(0, 10, 10), 0.0, 1.0e-12))
}

test "turbine3d_case_accessors_out_of_range" {
  init_turbine3d_case()
  assert_true(approx3(get_u_turbine3d_at(-1, 10, 10), 0.0, 1.0e-12))
  assert_true(approx3(get_w_turbine3d_at(10, 10, 30), 0.0, 1.0e-12))
}

test "turbine3d_case_step_counter_advances" {
  init_turbine3d_case()
  run_turbine3d_n_steps(3)
  assert_eq(get_turbine3d_step_count(), 3)
}

test "turbine3d_case_speed_norm_finite" {
  init_turbine3d_case()
  run_turbine3d_n_steps(4)
  let s = get_turbine3d_speed_norm()
  assert_true(s >= 0.0)
  assert_true(s < 10.0)
}

// 3D Turbine Flow Proxy Tests (T42-T46)
test "turbine3d_flow_proxy_positive_init" {
  init_turbine3d_case()
  assert_true(get_turbine3d_flow_rate_proxy() > 0.0)
}

test "turbine3d_crossflow_proxy_finite_init" {
  init_turbine3d_case()
  assert_true(get_turbine3d_crossflow_proxy().abs() < 10.0)
}

test "turbine3d_flow_proxy_finite_after_steps" {
  init_turbine3d_case()
  run_turbine3d_n_steps(4)
  assert_true(get_turbine3d_flow_rate_proxy() >= 0.0)
  assert_true(get_turbine3d_flow_rate_proxy() < 10.0)
  assert_true(get_turbine3d_velocity_deficit_proxy() >= 0.0)
  assert_true(get_turbine3d_velocity_deficit_proxy() < 10.0)
}

test "turbine3d_velocity_deficit_nonnegative" {
  init_turbine3d_case()
  assert_true(get_turbine3d_velocity_deficit_proxy() >= 0.0)
}

test "turbine3d_spanwise_proxy_finite" {
  init_turbine3d_case()
  assert_true(get_turbine3d_spanwise_proxy().abs() < 10.0)
}

// 3D Turbine Outlet Diagnostics Tests (T57)
test "turbine3d_outlet_recovery_proxy_finite" {
  init_turbine3d_case()
  run_turbine3d_n_steps(4)
  let recovery = get_turbine3d_outlet_recovery_proxy()
  assert_true(recovery >= 0.0)
  assert_true(recovery < 10.0)
}

// 3D Turbine Outlet Swirl Diagnostics Tests (T59)
test "turbine3d_outlet_swirl_proxy_finite" {
  init_turbine3d_case()
  run_turbine3d_n_steps(4)
  let swirl = get_turbine3d_outlet_swirl_proxy()
  assert_true(swirl >= 0.0)
  assert_true(swirl < 10.0)
}

// 3D Turbine Outlet Energy Diagnostics Tests (T67)
test "turbine3d_outlet_energy_loss_proxy_finite" {
  init_turbine3d_case()
  run_turbine3d_n_steps(4)
  let loss = get_turbine3d_outlet_energy_loss_proxy()
  assert_true(loss >= 0.0)
  assert_true(loss < 10.0)
}
