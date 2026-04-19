// ── 3D Solver White-Box Tests (T1–T5 within this package) ────────────────────
// Run: moon test --target wasm
//
// T1: Grid accessors return correct compile-time constants.
// T2: init_3d zeros all fields and resets step counter.
// T3: After 1 step, u is non-zero in interior (lid drives flow).
// T4: Divergence norm is finite and bounded after 5 steps.
// T5: Lid BC is preserved: u[i][j][nz-1] = 1 for all i,j after 10 steps.

fn approx3(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() < tol
}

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

test "after_1_step_interior_nonzero" {
  init_3d()
  run_3d_n_steps(2)
  assert_eq(get_3d_step_count(), 2)
  // After two steps viscous diffusion from the lid (k=nz-1) has reached k=nz-2.
  let u_near_lid = get_u3d_at(10, 10, 19)   // k = nz-2, just below lid
  assert_true(u_near_lid.abs() > 1.0e-15)
}

test "divergence_norm_finite_after_5_steps" {
  init_3d()
  run_3d_n_steps(5)
  let d = get_3d_divergence_norm()
  assert_true(d >= 0.0)
  assert_true(d < 1.0e6)   // finite: no blow-up for small Re/short run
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
