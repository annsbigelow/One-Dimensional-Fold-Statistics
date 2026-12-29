# CLAUDE.md

Notes for Claude / future agents working in this repo. Findings below are from a review
on 2026-12-16 at commit `458200e` (branch `claude`). Line numbers may drift; search by
function name.

## Workflow

- Work on the `claude` branch (main branch is `master`). Commit only when asked.
- Active development is in `argyris/`. Planned direction: extend the Argyris plate model
  from a scalar out-of-plane displacement to a full 3D sheet simulation. The user will
  supply notes on the weak form and the FE discretization — follow those rather than
  inventing the formulation.
- The user is fixing bugs incrementally; don't fix things beyond what was asked without
  checking first.

## Repo layout

| Path | What it is |
|---|---|
| `1dfolds.cpp`, `declarations.h`, `definitions.cpp` | 1D random folding statistics (`folds_stats`): fold a segment, bin layer density, crease-count growth. Output → `.txt data/`, plotted by `Matlab Plotting Code/`. |
| `2d_folds/` | 2D flat folding of polygonal facets (Voro++ cells + orthogonal transforms). Drivers `flatfold_gen`, `flatfold_scale`. |
| `crumple/` | Older mass–spring crumpled-sheet code, adaptive RK4 (`rk4.cc`), mesh generators (`sheet_gen`, `sph_gen`), POV-Ray output. Several files are compiled into `argyris/libcrump.a`. |
| `argyris/` | **Current work.** C¹ Argyris-triangle FEM for a plate (biharmonic) with drag. |
| `chr_examples/` | Small examples from a collaborator. |

## Building and running argyris

```sh
cd argyris
make argyris_trap_test sheet_gen      # Makefile includes ../config/config.mk.mac
./argyris_trap_test                    # ~0.7 s; writes trap_test.odr/ (topo + pts.N frames)
```

- Toolchain: `g++-mp-15` (MacPorts), GSL, Voro++ (`/usr/local/include/voro++`), Eigen
  (`/usr/local/include/eigen`). Flags in `config/config.mk.mac` (has uncommitted local edits).
- Drivers shell out to `./sheet_gen rec48 <s> <nx> <ny>` to generate `sh48_<nx>x<ny>.bin`,
  so run them from `argyris/`.
- `argyris_test` = explicit RK4 (`mesh_rk4`, `mesh_ff`); `argyris_trap_test` = implicit
  trapezoid (`mesh_trap`, `mesh_mat_assemble` + `mesh_FF`).

## argyris data model (key facts)

- DOFs: `Adof2 = 6*n + ns`. Per vertex `i`: `pts[6i+0..5] = w, w_x, w_y, w_xx, w_xy, w_yy`;
  per edge `l`: `pts[6n+l]` = normal derivative along the global normal `normals[2l..2l+1]`.
  State vector `pts` has length `Adof = 2*Adof2`; velocities are `vel = pts + Adof2`.
- **The reference sheet is flat** (confirmed with the user): the model maps 2D reference
  coordinates into 3D. The FEM uses only (x,y) of `xyz`; `pts` holds the Argyris DOFs of
  the displacement w (`pts[6i]` = w). `xyz[3i+2]` is read only by `centralize` and is
  *not* consistently defined (see `argyris/NOTES_3D.md`).
- `read_positions`, normal read (`r_all_dofs=0`): zeroes all of `pts` (incl. velocities),
  then sets `pts[6i]` = the file's z. For a `sheet_gen` mesh z=0, so the sheet starts flat;
  for an output frame `pts.N` (x,y,w), read by `unpack`, this recovers w. **`unpack`
  depends on this** — don't drop it. Initial displacements add onto `pts` with `+=`.
  They all go through the template `mesh::add_displacement(f)` (mesh.hh), where `f(x,y)`
  returns a `wderivs` {w, w_x, w_y, w_xx, w_xy, w_yy}; edge DOFs are ∇w·(global normal) at
  the midpoints. Shapes are in `argyris/displacement.hh` (`shape::constant`, `linear`,
  `quadratic`, `gaussian`, `clamped_bump`). `Gauss_displacement`, `clamped_bump(amp)`,
  `linear_gradient`, `const_displacement`, `parabola` remain as one-line wrappers that
  take the same parameters as the matching shape (old hardcoded values: Gauss amp=−2,
  k=2/(s(nx−1)); the others 0.001). `clamped_bump(amp)` gets Lx, Ly from `half_widths`.
  A rigid translation of the reference (`centralize`) never changes `pts`.
  Restart files (`pts_Argyris.N`, 8 doubles per node: x, y, 6 DOFs; then ns edge DOFs)
  are written with `wr_all_dofs` and read with `r_all_dofs`; on restart the saved w is
  also copied into `xyz[3i+2]` (user's choice, 2026-12-29).
- Triangles: iterate `for Ti<n: while(top<to[Ti+1]) {...; top+=5;}`. Each entry is
  `{v1, v2, e01, e12, e20}`; code uses `v={Ti,top[0],top[1]}`, `ed={top[2],top[4],top[3]}`.
- `C_glob[441*tri + ...]`: per-triangle 21×21 change of basis (`buildC`). `signs[18+i]`
  flips edge DOFs when the local normal opposes the global one.
- Boundary nodes have `ncn[i] & bflag` set. Clamped BC: on an edge parallel to the y-axis
  clamp all vertex DOFs except `w_xx` (k=3); parallel to the x-axis clamp all except
  `w_yy` (k=5); always clamp the edge normal DOF. The clamped DOFs are computed once in
  `setup_boundary()` → `bnd_mask` (per-DOF flag) and `bnd_dofs` (index list); use those
  rather than re-deriving the boundary. Only active when `fix_boundary` is true.
- Trapezoid scheme (linear): `A = (2/dt)M + drag·I + (dt/2)K`,
  `A·dv = −2Kq − dt·K·v − 2·drag·v`, `dq = dt·v + (dt/2)·dv`.
  Damping is `drag·I` (not `drag·M`) in both explicit and implicit solvers.

## Verification approach

The movies "look right" even when the physics is off, so check quantitatively.
`E = ½ vᵀMv + ½ qᵀKq` (unmodified M, K) must be non-increasing every step with drag > 0
under a correct trapezoid step. A harness that subclasses `mesh_trap` and overrides the
virtual `mat_assemble` / `FF` lets you compare variants without editing the library
(link against `argyris/libcrump.a`, `-I argyris`). Results with the setup of
`argyris_trap_test` (s=0.8, nx=7, t=50, 150 steps), using the old Gaussian initial
condition:

| Variant | boundary DOFs clamped | steps where E rose | center w at t=50 |
|---|---|---|---|
| as shipped | 24 / 148 | 5 | −0.969 |
| fix bug 1 | 148 / 148 | 5 | −0.970 |
| fix bugs 1+2 | 148 / 148 | 0 | −1.052 |

With `clamped_bump(-2)` (current drivers): E0 = 0.0185767, E(t=50) = 0.00426404,
no energy increases, center w = −0.7765 at t=50.

## Known bugs

Update this list as items are fixed.

### A. Physics / numerics (affect argyris_trap_test results)
1. **FIXED (2026-12-17)** `mesh::set_zero_DOF`: `int tol=1e-12` truncated to 0, so only
   edge-normal DOFs were clamped. Now `double tol`. All 148 boundary DOFs are clamped.
2. **FIXED (2026-12-17)** `mesh::mesh_FF`: RHS was `−(dt+2)Kq − 2·drag·v`; now
   `−2Kq − dt·K·v − 2·drag·v`. Energy check after fixes 1+2: E decreases every step,
   center w = −1.05166 at t=50 (matches the reference variant in the table above).
3. **FIXED (2026-12-17)** `mesh::Gauss_displacement` is ≈0.36 at the boundary, so it is
   inconsistent with clamped BCs. Added `mesh::clamped_bump(amp)`:
   `w = amp(1−x²/Lx²)²(1−y²/Ly²)²` (Lx, Ly from mesh extent; call after `centralize()`
   and `setup_fem()`). Both drivers now use `clamped_bump(-2)`; `Gauss_displacement` kept
   with a corrected comment. Verified: clamped DOFs ≈1e-15; ½qᵀKq converges to the exact
   ½κ∫(Δw)² (rel. err 4e-5, 1e-7, 5e-9 at nx=7, 13, 25), which also validates the
   edge-normal DOFs and signs.
4. **FIXED (2026-12-17)** Boundary detection was duplicated in `set_zero_DOF`, `mesh_ff`,
   `mesh_FF` (×2). Now computed once by `mesh::setup_boundary()` (called at the end of
   `setup_fem()`) into `bnd_mask` / `bnd_dofs`; the four users read those. Changes:
   boundary edges are now edges in exactly one triangle (was: both endpoints flagged with
   `bflag`); `fix_boundary=false` now clamps nothing (the flag was previously ignored);
   `set_zero_DOF` exits if called before `setup_fem()`. Non-axis-aligned boundary edges
   are documented (comment only) as clamping just the edge DOF. Verified: masks identical
   to the old rule at nx=7/13/25 (148/292/580); all 151 `argyris_trap_test` frames
   byte-identical to the pre-change run; `argyris_test` (explicit, ~87 s) runs.
5. **FIXED (2026-12-17)** `mesh::centralize` zeroed `pts` (wiping restart input), set
   every w to −sz, and subtracted `sz` from the edge DOFs. Now it translates only `xyz`.
   `read_positions` now zeroes all of `pts` for a normal read (previously only `pts[6i]`
   was set, the rest uninitialized). Verified: trap and explicit frames byte-identical;
   restart round trip (save with `wr_all_dofs`, reload with `r_all_dofs`, `centralize`)
   gives exact DOFs, whereas the old code lost the state (center w −1.909 → 0.397).
   **Regression, fixed 2026-12-29:** the 2026-12-17 commit (`04005b2`) also dropped
   `pts[6i]=z` from the normal read, so `unpack` loaded every saved frame as flat and the
   movies showed nothing moving. The frame check had only compared the `pts.N` files and
   never ran `unpack`. Restored `pts[6i]=z` (after zeroing the rest of `pts`); also, at
   the user's request, restart copies the saved w into `xyz[3i+2]` again. Verified:
   trap frames byte-identical; `unpack` gives min z −2 (frame 0) and −0.7765 (frame 150);
   restart round trip still restores every DOF exactly. When changing I/O, check rendering
   too: run `./unpack gnu trap_test.odr 150 out.gnu 1 0` and look at the z column.
6. **FIXED (2026-12-17)** `mesh::mesh_ff` wrote into its input `in` (zeroed boundary
   velocities, including in RK4's state `q`). Now `in` is `const double*` (as is
   `Kq_multiply`'s input) and the constraint is applied to the output: `out[k]=0` for
   clamped k, boundary acceleration zero via `f_sum`. It was a no-op in practice (boundary
   velocities start and stay 0). Verified: explicit and implicit frames byte-identical;
   with nonzero boundary velocities, old code altered 148 input entries, new code 0.

### B. Quadrature path (`quadrature=true` only)
7. `mesh::laplace` (quadrature.cc) uses columns of `The_inv` instead of rows (transpose).
8. `assembleM_quad` / `assembleK_quad` don't apply `signs[]` (marked TODO).
9. `setup_quad_matrices`: `xi`, `w` point to stack arrays (dangle after return).
10. `assembleK_quad`: dense Adof2² symmetry check + LLT of K before BCs (K is singular →
    likely `exit(1)`); unqualified `abs(double)`.

### C. Memory / crashes / utilities
11. **FIXED (2026-12-29)** `~mesh` deleted `eo`, `eom`, `normals`, `C_glob` (and `to`,
    `tom`) uninitialized when `setup_springs()` never ran, as in most `unpack` modes.
    This is undefined behaviour; it did not actually crash on this machine. Both `mesh`
    constructors now set these pointers to NULL.
12. **FIXED (2026-12-29)** `~mesh` freed `to`/`tom` only if `bsheet_model` (always false
    in argyris), so they leaked. Now always freed.
13. **FIXED (2026-12-29)** by removal. The shrink/random-spring leftovers from crumple
    were unused in argyris: `kappas`, `kss` (freed but never allocated), `rng` (allocated
    by one constructor only, never used), `rand_sh`, `rand_b`, `rand_st`, `R`,
    `set_scale`, and declared-but-undefined `init_shrink`, `shrink_force`. Also removed
    from `argyris/mesh_param.hh`: `shrink`, `ks`, and the 8-argument constructor that
    set them. crumple's own `mesh.hh`/`mesh_param.hh` still have them. The user may
    bring the shrink capability back later.
14. **FIXED (2026-12-29)** `trapezoid`: the default constructor now sets `q`, `dq` to
    NULL; `trapezoid(int,bool)` now allocates `q` (it set `i_alloc=true` without doing
    so). Neither constructor path is used by the drivers (`mesh_trap` uses the default
    one plus `allocate(Adof,pts)`).
    Verification for 11–14: trap frames byte-identical; all `unpack` modes and
    `argyris_test` run; `leaks` shows no `to`/`tom` leak (remaining trap-test leaks are
    all `mp_deluxe`, bug 15); a test of all three `trapezoid` construction paths shows
    no leaks.
15. **FIXED (2026-12-29)** `mesh::output_topology` (refined): `mesh_param(K,drag,false,false,false)`
    resolved to the `(K,drag,B,kappa,fix_boundary)` bendable-sheet constructor (checked by
    compiling it; not the repulsion one as first noted), and `mp_deluxe` leaked. Now uses
    the 6-argument constructor with `sed/np`, and deletes `mp_deluxe`. Verified: `topo`
    and all trap frames byte-identical; `leaks` on `argyris_trap_test` is clean apart from
    a 32-byte libstdc++ internal allocation. Still depends on cwd `./sheet_gen` (not changed).
16. `draw_48mesh_gnuplot_curvy` / `_deluxe` call `setup_springs()`, which leaks if it
    has already run. **Latent:** nothing currently calls it twice. `unpack` calls each draw
    routine on a fresh mesh, and the drivers never call them. (`_deluxe` does free
    `mp_deluxe` and `dvals`.)
    **Wasted work (not a bug):** `get_dvals` calls `setup_fem()` (global normals, all of
    `C_glob`, boundary mask) at its start, and `mesh_print_dense_del` calls `get_dvals`
    for every output frame. So drivers with `output_refined` redo that setup at every frame.
    The result is identical each time.
17. **FIXED (2026-12-29)** `unpack.cc`: missing `break` after `case 6`, so `edg` mode fell
    through into the curvy plot (811 lines instead of 49 on the 7×7 mesh).
18. **FIXED (2026-12-29)** `eval_spread_check.cc`: called `assemble_K()` on a 0×0 `K_sp`.
    Now resizes `K_sp` to Adof2×Adof2 first (user's choice). Note: BCs are never applied
    to `K_sp` itself (they go into `M_sp` for the explicit solver and into A for the
    trapezoid), so `checkK` sees the unconstrained K either way.
19. **FIXED (2026-12-29)** `mesh.hh` `edge_diagnostic(const char*)` called
    `output_positions` instead of `edge_diagnostic(fp)`. (A no-argument
    `edge_diagnostic()` is also declared, never defined or called.)
20. **FIXED (2026-12-29)** `draw_cylinders_pov` / `cyl_print` drew cylinders at
    (w, w_x, w_y). `cyl_print` now takes vertex indices and draws at (x, y, w), like the
    spheres. Verified on frame 150: all 3960 cylinder ends coincide with a sphere.
21. **FIXED (2026-12-29)** `print_triangle_table`: `top+=2` → `top+=5`. Verified: 7×7 mesh
    prints 72 distinct, real triangles (= `ntri`).
22. **FIXED (2026-12-29)** `linear_gradient`: added the missing `delete[] seen` (`seen` is
    used, so each edge DOF is set once). Its edge DOFs use the first triangle's local normal, which
    matches `global_normals()` (same traversal), so the sign convention is consistent.
    Verified for 17, 19, 21, 22: `leaks` clean, trap frames byte-identical.
    (2026-12-29, later) All displacement functions now use `add_displacement` and global
    normals directly; there is no `seen` array any more. Verified against the old code at
    nx=7, 13: `clamped_bump` identical, others agree to ≤2e-16, except `const_displacement`
    (5e-11, its old `eps` was a `float`). Trap frames byte-identical.
23. **FIXED (2026-12-29)** `mesh_print_dense_del` / `get_dvals` / `calculate_q` ignored
    `in` and read `pts`, so refined RK4 dense-output frames showed the state at the start
    of the step containing the frame time, not the interpolated state (`rk4` passes `k3`
    and overwrites `q`=`pts` only after printing). `get_dvals` and `calculate_q` now take
    `const double *in`; `mesh_print_dense_del` passes its `in`, while
    `draw_48mesh_gnuplot_deluxe` / `fill_ed_vals` pass `pts`. The effect was tiny in the
    `argyris_test` setup: steps are ~2e-4 against a frame spacing of 1, so the old frames
    were off by at most 5.2e-6 in w. Verified: trap frames and `unpack cur`/`del` output
    byte-identical; all 151 explicit frames equal the frames from the old code with `pts`
    replaced by the interpolated state.
24. Large stack VLAs: `bigL[ntri][21][21]` (check_dofs; overflows ~2400 triangles),
    `out[8n+ns]` (check_kernel_K). (`boundary_DOF[Adof2]` removed with the bug 4 fix.)
25. `mesh_print_dense_del`, `output_topology` assume a square mesh (`nx = sqrt(n)`).

### D. Minor
26. `trapezoid::fixed_Newton_step` is a stub (only prints).
27. `mesh_mat_assemble` prints pre-BC density as the post-BC value.
28. `signs[]` stored as `float`; `s=.8` passed as `float` for `sed`.
29. Shadowed locals (`ed`, `B`, `k`, `l`), unused params.
30. `stability_diagnostic` writes `Mass matrix.csv` / `Stiffness matrix.csv` to cwd.
31. `prune(0.0)` in BC application could drop structural zeros (latent).

### Build
- `libcrump.a` mixes two different classes named `mesh`: `mesh_en.o` and `deformation.o`
  are built from `crumple/*.cc`, whose `#include "mesh.hh"` resolves to
  `crumple/mesh.hh`, while the argyris objects use `argyris/mesh.hh`. Likewise the
  `mesh_conv` and `convergence` targets compile crumple sources against crumple's
  `mesh.hh` and link argyris's `mesh.o` (an ODR violation). Since commit `04005b2` (bug 6,
  `mesh_ff` takes `const double*`) these two targets no longer link: crumple's
  `mesh.hh` still declares `mesh_ff(double,double*,double*)`. The drivers, `unpack` and
  `eval_spread_check` build fine.

### Outside argyris
- `crumple/Makefile` (uncommitted edit) includes `../config.mk.mac`, which doesn't exist.
- `1dfolds_mt.cpp` calls `segdens(n)` with the wrong signature; `declarations.h` uses
  `string`/`vector` without `std::`.
- `definitions.cpp`: `altFold()` leaks `dirvec` (delete after return); `logavg()` resets
  `cavg[i]=0` on zero creases, discarding the accumulated sum; `log_fixedn()` writes
  `logc[n-1]` where `logc[i]` was likely intended.
- `crumple/rk4.cc` reviewed: no bugs found.

## Suggested fix order
1, 2, 4 together (single boundary-mask helper + corrected RHS), verified with the energy
check above; then 3 and 5 (they matter for the 3D extension); then C (11–22).
