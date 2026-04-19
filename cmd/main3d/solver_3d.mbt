// ── 3D Lid-Driven Cavity Flow — Chorin Projection Method (Step 5) ────────────
//
// Extends the 2D Chorin solver to three spatial dimensions.
// Physical setup:
//   Domain:    [0,L]³,  L = 2.0
//   Lid:       top face (k = nz−1),  u = U_lid = 1, v = 0, w = 0
//   All other faces: no-slip  (u = v = w = 0)
//   Pressure:  Neumann dp/dn = 0 on walls;  p = 0 on lid face (Dirichlet)
//
// Algorithm (fractional-step / projection):
//   1. Predictor: u* = u + dt·[−(u·∇)u + ν∇²u]  (no pressure)
//   2. Source:    b  = (ρ/dt)·∇·u*
//   3. Poisson:   ∇²p = b  (3D Gauss-Seidel, nit sweeps)
//   4. Project:   u  = u* − (dt/ρ)·∇p
//   5. BCs:       apply lid and no-slip conditions
//
// Index convention: field[i][j][k]
//   i ∈ [0, ny−1]  →  y-direction (vertical, row index)
//   j ∈ [0, nx−1]  →  x-direction (column)
//   k ∈ [0, nz−1]  →  z-direction (depth)
//
// Lid is at k = nz−1  (front face in z).
//
// Reference:
//   Shu, C., & Wissink, A.M. (2002). Extension of the 2D Chorin projection
//   method to 3D. Comput. Fluids 31(4-7), 457-467.

// ── Grid parameters ───────────────────────────────────────────────────────────
let nx3 = 21
let ny3 = 21
let nz3 = 21
let len3 : Double = 2.0
let dx3 : Double = len3 / (nx3 - 1).to_double()
let dy3 : Double = len3 / (ny3 - 1).to_double()
let dz3 : Double = len3 / (nz3 - 1).to_double()
let rho3 : Double = 1.0
let nu3  : Double = 0.02   // Re ≈ 100  (U=1, L=2, nu=0.02)
let dt3  : Double = 0.001
let nit3 : Int    = 20     // GS inner iterations (fewer than 2D: 3D is more costly)

// ── Helpers ───────────────────────────────────────────────────────────────────

fn zeros3d(ny : Int, nx : Int, nz : Int) -> Array[Array[Array[Double]]] {
  let a = Array::make(ny, Array::make(nx, Array::make(nz, 0.0)))
  for i = 0; i < ny; i = i + 1 {
    a[i] = Array::make(nx, Array::make(nz, 0.0))
    for j = 0; j < nx; j = j + 1 {
      a[i][j] = Array::make(nz, 0.0)
    }
  }
  a
}

fn copy3d(
  src : Array[Array[Array[Double]]],
  dst : Array[Array[Array[Double]]],
  ny : Int, nx : Int, nz : Int,
) -> Unit {
  for i = 0; i < ny; i = i + 1 {
    for j = 0; j < nx; j = j + 1 {
      for k = 0; k < nz; k = k + 1 {
        dst[i][j][k] = src[i][j][k]
      }
    }
  }
}

// ── Boundary conditions ────────────────────────────────────────────────────────
//
// Lid face: k = nz−1  →  u = 1, v = 0, w = 0.
// All other boundary faces: no-slip (u = v = w = 0).
// Applied after each predictor and each projection step.

// Apply velocity boundary conditions.
// Wall BCs are set before lid so that the lid face (k=nz-1) is set LAST,
// overwriting any zero written by the wall loops at corner/edge nodes.
// This follows the same corner-priority rule as the 2D Chorin solver.
fn apply_bc_3d(
  u : Array[Array[Array[Double]]],
  v : Array[Array[Array[Double]]],
  w : Array[Array[Array[Double]]],
) -> Unit {
  // ── bottom face (k = 0): no-slip ─────────────────────────────────────────
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      u[i][j][0] = 0.0;  v[i][j][0] = 0.0;  w[i][j][0] = 0.0
    }
  }
  // ── left/right faces (j = 0 and j = nx−1): no-slip ───────────────────────
  for i = 0; i < ny3; i = i + 1 {
    for k = 0; k < nz3; k = k + 1 {
      u[i][0][k] = 0.0;  v[i][0][k] = 0.0;  w[i][0][k] = 0.0
      u[i][nx3 - 1][k] = 0.0;  v[i][nx3 - 1][k] = 0.0;  w[i][nx3 - 1][k] = 0.0
    }
  }
  // ── front/back faces (i = 0 and i = ny−1): no-slip ───────────────────────
  for j = 0; j < nx3; j = j + 1 {
    for k = 0; k < nz3; k = k + 1 {
      u[0][j][k] = 0.0;  v[0][j][k] = 0.0;  w[0][j][k] = 0.0
      u[ny3 - 1][j][k] = 0.0;  v[ny3 - 1][j][k] = 0.0;  w[ny3 - 1][j][k] = 0.0
    }
  }
  // ── lid face (k = nz−1): driven wall — LAST, overrides corner nodes ───────
  for i = 0; i < ny3; i = i + 1 {
    for j = 0; j < nx3; j = j + 1 {
      u[i][j][nz3 - 1] = 1.0;  v[i][j][nz3 - 1] = 0.0;  w[i][j][nz3 - 1] = 0.0
    }
  }
}

// ── 3D divergence source term ─────────────────────────────────────────────────
//   b[i][j][k] = ρ/dt · (∂u/∂x + ∂v/∂y + ∂w/∂z) evaluated at interior nodes.
//   Central differences; boundary rows excluded (already zero from BCs).

fn build_b3d(
  b : Array[Array[Array[Double]]],
  u : Array[Array[Array[Double]]],
  v : Array[Array[Array[Double]]],
  w : Array[Array[Array[Double]]],
) -> Unit {
  let c = rho3 / dt3
  for i = 1; i < ny3 - 1; i = i + 1 {
    for j = 1; j < nx3 - 1; j = j + 1 {
      for k = 1; k < nz3 - 1; k = k + 1 {
        let du_dx = (u[i][j + 1][k] - u[i][j - 1][k]) / (2.0 * dx3)
        let dv_dy = (v[i + 1][j][k] - v[i - 1][j][k]) / (2.0 * dy3)
        let dw_dz = (w[i][j][k + 1] - w[i][j][k - 1]) / (2.0 * dz3)
        b[i][j][k] = c * (du_dx + dv_dy + dw_dz)
      }
    }
  }
}

// ── 3D Gauss-Seidel pressure Poisson solver ───────────────────────────────────
//   ∇²p = b  with Neumann BCs on walls and p = 0 on lid.
//   Stencil coefficient: a_P = 2(1/dx²+1/dy²+1/dz²)

fn pressure_poisson_3d(
  p : Array[Array[Array[Double]]],
  b : Array[Array[Array[Double]]],
) -> Unit {
  let dx2 = dx3 * dx3
  let dy2 = dy3 * dy3
  let dz2 = dz3 * dz3
  let inv_ap = 1.0 / (2.0 * (1.0 / dx2 + 1.0 / dy2 + 1.0 / dz2))
  let pn = zeros3d(ny3, nx3, nz3)

  for _q = 0; _q < nit3; _q = _q + 1 {
    copy3d(p, pn, ny3, nx3, nz3)
    for i = 1; i < ny3 - 1; i = i + 1 {
      for j = 1; j < nx3 - 1; j = j + 1 {
        for k = 1; k < nz3 - 1; k = k + 1 {
          let nb_x = (pn[i][j + 1][k] + pn[i][j - 1][k]) / dx2
          let nb_y = (pn[i + 1][j][k] + pn[i - 1][j][k]) / dy2
          let nb_z = (pn[i][j][k + 1] + pn[i][j][k - 1]) / dz2
          p[i][j][k] = (nb_x + nb_y + nb_z - b[i][j][k]) * inv_ap
        }
      }
    }
    // Neumann BCs: dp/dn = 0 on all faces except lid
    // Left/right walls (j = 0, nx-1)
    for i = 0; i < ny3; i = i + 1 {
      for k = 0; k < nz3; k = k + 1 {
        p[i][0][k]       = p[i][1][k]
        p[i][nx3 - 1][k] = p[i][nx3 - 2][k]
      }
    }
    // Front/back walls (i = 0, ny-1)
    for j = 0; j < nx3; j = j + 1 {
      for k = 0; k < nz3; k = k + 1 {
        p[0][j][k]       = p[1][j][k]
        p[ny3 - 1][j][k] = p[ny3 - 2][j][k]
      }
    }
    // Bottom wall (k = 0): dp/dz = 0
    for i = 0; i < ny3; i = i + 1 {
      for j = 0; j < nx3; j = j + 1 {
        p[i][j][0] = p[i][j][1]
      }
    }
    // Lid (k = nz-1): p = 0 (Dirichlet)
    for i = 0; i < ny3; i = i + 1 {
      for j = 0; j < nx3; j = j + 1 {
        p[i][j][nz3 - 1] = 0.0
      }
    }
  }
}

// ── Single time step ──────────────────────────────────────────────────────────

fn chorin_step_3d(
  u  : Array[Array[Array[Double]]],
  v  : Array[Array[Array[Double]]],
  w  : Array[Array[Array[Double]]],
  p  : Array[Array[Array[Double]]],
  un : Array[Array[Array[Double]]],
  vn : Array[Array[Array[Double]]],
  wn : Array[Array[Array[Double]]],
  b  : Array[Array[Array[Double]]],
) -> Unit {
  copy3d(u, un, ny3, nx3, nz3)
  copy3d(v, vn, ny3, nx3, nz3)
  copy3d(w, wn, ny3, nx3, nz3)

  // ── Predictor: explicit convection + diffusion ────────────────────────────
  let inv_2dx = 1.0 / (2.0 * dx3)
  let inv_2dy = 1.0 / (2.0 * dy3)
  let inv_2dz = 1.0 / (2.0 * dz3)
  let nu_dx2  = nu3 / (dx3 * dx3)
  let nu_dy2  = nu3 / (dy3 * dy3)
  let nu_dz2  = nu3 / (dz3 * dz3)

  for i = 1; i < ny3 - 1; i = i + 1 {
    for j = 1; j < nx3 - 1; j = j + 1 {
      for k = 1; k < nz3 - 1; k = k + 1 {
        let uijk = un[i][j][k]
        let vijk = vn[i][j][k]
        let wijk = wn[i][j][k]

        // convection of u
        let cu = uijk * (uijk - un[i][j - 1][k]) * inv_2dx * 2.0 +
                 vijk * (uijk - un[i - 1][j][k]) * inv_2dy * 2.0 +
                 wijk * (uijk - un[i][j][k - 1]) * inv_2dz * 2.0
        let lu = nu_dx2 * (un[i][j + 1][k] - 2.0 * uijk + un[i][j - 1][k]) +
                 nu_dy2 * (un[i + 1][j][k] - 2.0 * uijk + un[i - 1][j][k]) +
                 nu_dz2 * (un[i][j][k + 1] - 2.0 * uijk + un[i][j][k - 1])

        // convection of v
        let cv = uijk * (vijk - vn[i][j - 1][k]) * inv_2dx * 2.0 +
                 vijk * (vijk - vn[i - 1][j][k]) * inv_2dy * 2.0 +
                 wijk * (vijk - vn[i][j][k - 1]) * inv_2dz * 2.0
        let lv = nu_dx2 * (vn[i][j + 1][k] - 2.0 * vijk + vn[i][j - 1][k]) +
                 nu_dy2 * (vn[i + 1][j][k] - 2.0 * vijk + vn[i - 1][j][k]) +
                 nu_dz2 * (vn[i][j][k + 1] - 2.0 * vijk + vn[i][j][k - 1])

        // convection of w
        let cw = uijk * (wijk - wn[i][j - 1][k]) * inv_2dx * 2.0 +
                 vijk * (wijk - wn[i - 1][j][k]) * inv_2dy * 2.0 +
                 wijk * (wijk - wn[i][j][k - 1]) * inv_2dz * 2.0
        let lw = nu_dx2 * (wn[i][j + 1][k] - 2.0 * wijk + wn[i][j - 1][k]) +
                 nu_dy2 * (wn[i + 1][j][k] - 2.0 * wijk + wn[i - 1][j][k]) +
                 nu_dz2 * (wn[i][j][k + 1] - 2.0 * wijk + wn[i][j][k - 1])

        u[i][j][k] = uijk + dt3 * (lu - cu)
        v[i][j][k] = vijk + dt3 * (lv - cv)
        w[i][j][k] = wijk + dt3 * (lw - cw)
      }
    }
  }
  apply_bc_3d(u, v, w)

  // ── Pressure solve ────────────────────────────────────────────────────────
  build_b3d(b, u, v, w)
  pressure_poisson_3d(p, b)

  // ── Projection ────────────────────────────────────────────────────────────
  let c_dx = dt3 / (2.0 * rho3 * dx3)
  let c_dy = dt3 / (2.0 * rho3 * dy3)
  let c_dz = dt3 / (2.0 * rho3 * dz3)
  for i = 1; i < ny3 - 1; i = i + 1 {
    for j = 1; j < nx3 - 1; j = j + 1 {
      for k = 1; k < nz3 - 1; k = k + 1 {
        u[i][j][k] = u[i][j][k] - c_dx * (p[i][j + 1][k] - p[i][j - 1][k])
        v[i][j][k] = v[i][j][k] - c_dy * (p[i + 1][j][k] - p[i - 1][j][k])
        w[i][j][k] = w[i][j][k] - c_dz * (p[i][j][k + 1] - p[i][j][k - 1])
      }
    }
  }
  apply_bc_3d(u, v, w)
}
