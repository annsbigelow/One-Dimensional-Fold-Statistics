# CLAUDE.md

Notes for Claude / future agents working in this repo. Findings below are from a review
on 2026-12-16 at commit `458200e` (branch `claude`). Line numbers may drift; search by
function name. Fixed bugs (with what changed and how each was verified) are in
`argyris/FIXED_BUGS.md`; open bugs stay below.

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
| `argyris/` | **Current work.** C¹ Argyris-triangle FEM for a plate (biharmonic) with drag. `NOTES_3D.md`: open questions for the 3D extension. `FIXED_BUGS.md`: record of fixed bugs. |
| `chr_examples/` | Small examples from a collaborator. |

## Building and running argyris

```sh
cd argyris
make argyris_trap_test sheet_gen      # Makefile includes ../config/config.mk.mac
./argyris_trap_test                    # ~0.7 s; writes trap_test.odr/ (topo, pts.N and
                                       #   pts_Argyris.N frames)
./unpack gnu trap_test.odr 150 out.gnu 6 1   # bendy frame 150, np=6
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
- `setup_springs()` builds `eo`, `to` and allocates `normals`/`C_glob`; it returns at once
  if it has already run. `setup_fem()` sets `fem_built`.
- Triangles: iterate `for Ti<n: while(top<to[Ti+1]) {...; top+=5;}`. Each entry is
  `{v1, v2, e01, e12, e20}`; code uses `v={Ti,top[0],top[1]}`, `ed={top[2],top[4],top[3]}`.
- `C_glob[441*tri + ...]`: per-triangle 21×21 change of basis (`buildC`). `signs[18+i]`
  flips edge DOFs when the local normal opposes the global one.
- Boundary nodes have `ncn[i] & bflag` set. Clamped BC: on an edge parallel to the y-axis
  clamp all vertex DOFs except `w_xx` (k=3); parallel to the x-axis clamp all except
  `w_yy` (k=5); always clamp the edge normal DOF. The clamped DOFs are computed once in
  `setup_boundary()` → `bnd_mask` (per-DOF flag) and `bnd_dofs` (index list); use those
  rather than re-deriving the boundary. Only active when `fix_boundary` is true.
  Boundary edges are edges in exactly one triangle. A boundary edge that is not
  axis-aligned clamps only its edge DOF (documented in a comment, not handled).
- BCs are never applied to `K_sp` itself: they go into `M_sp` (`set_zero_DOF`, explicit
  solver) and into the trapezoid matrix A. `checkK` / `eval_spread_check` see the
  unconstrained K, which has a large kernel (harmonic functions in the space).
- Trapezoid scheme (linear): `A = (2/dt)M + drag·I + (dt/2)K`,
  `A·dv = −2Kq − dt·K·v − 2·drag·v`, `dq = dt·v + (dt/2)·dv`.
  Damping is `drag·I` (not `drag·M`) in both explicit and implicit solvers.
- **Bendy triangles are drawn only at visualization time** (user's choice, 2026-12-31: one
  path, np chosen when rendering). The solver saves no refined output: an output directory
  holds `topo`, `pts.N` (x, y, w per node) and, with `wr_all_dofs`, `pts_Argyris.N` (all
  DOFs) for every frame. Both drivers set `wr_all_dofs=true`. `mesh_print_last_step` still
  writes `pts_Argyris.1` (fixed-step rk4 debugging only; it would collide with frame 1 if
  both were used). The solver-side `output_refined` / `mesh_print_dense_del` /
  `topo_coarse` path was removed the same day.
- The refinement works for any consistently oriented triangulation
  (all `sheet_gen` meshes except the broken `rand`, see below). `setup_refinement()`
  (curvy_triangle.cc) splits each triangle into np² sub-triangles, building the refined
  topology from the triangle table (no `sheet_gen` call) in the coarse format (`n`, `nc`,
  `ncn` with `bflag`, anticlockwise `edm`). Node numbering is documented at
  `struct refinement` (mesh.hh). `eval_refinement(in, dvals)` gives (x, y, w) per refined
  node from the Argyris interpolant; `refined_mesh(in)` returns a new `mesh` for drawing.
- `unpack <mode> <dir> <frame> <out> <np> <read mode>`: if np>1, the mesh is refined before
  any mode is drawn (`del` = `gnu`); `cur` instead uses np for points along each edge.
  Bending needs the derivative DOFs, so use read mode 1 (`pts_Argyris.N`). Read mode 0
  with np>1 warns unless w is all zero. `read_positions` stops with an error if the
  position data doesn't match the topology's size.
- `pov-movie.pl -p <np> …` renders bendy frames (`./unpack msh <dir> <N> - <np> 1`, looping
  over `pts_Argyris.N`); without `-p` it draws the plain mesh from `pts.N` as before.
  `pov-movie.pl` is untracked. (Its `-c` cylinder option uses an undefined `$cyl`.)
- The shrink/random-spring capability from crumple (`kappas`, `kss`, `rng`, `shrink`,
  `ks`, …) was removed from argyris on 2026-12-29; crumple's own `mesh.hh` /
  `mesh_param.hh` still have it. The user may bring it back later.

## Verification approach

The movies "look right" even when the physics is off, so check quantitatively.
`E = ½ vᵀMv + ½ qᵀKq` (unmodified M, K) must be non-increasing every step with drag > 0
under a correct trapezoid step. A harness that subclasses `mesh_trap` and overrides the
virtual `mat_assemble` / `FF` lets you compare variants without editing the library
(link against `argyris/libcrump.a`, `-I argyris`).

Current baselines with `clamped_bump(-2)`, s=0.8, t=50, 150 steps. Since 2026-12-31
`argyris_trap_test` uses the hexagonal mesh (`hex=true`; set it false for rec48):

| Mesh | E0 | E(t=50) | energy rises | w at t=50 |
|---|---|---|---|---|
| hex `rec` 7×7 (default) | 0.0221447 | 0.00447643 | 0 | −0.6840 at node (−0.4, 0); bendy (np=6) min −0.7145 |
| rec48 7×7 | 0.0185767 | 0.00426404 | 0 | −0.7765 at the center node |

The hex 7×7 mesh has no node at the origin, so the coarse frame's min (−0.6840) is below
the true center value; 148 DOFs are clamped on both meshes. (The table of results from
the bug 1–2 fixes is in `argyris/FIXED_BUGS.md`.)

Output directories from before 2026-12-31 hold solver-refined `topo` / `pts.N` (np=6 in
the drivers) and no per-frame `pts_Argyris.N`. They still render with read mode 0 and
np=1; refining them again (np>1) is not physical. Directories written on 2026-12-31
before the removal of `output_refined` also hold `topo_coarse`, which `unpack` now ignores,
so read mode 1 fails on them with the size-mismatch error: rerun the driver.

For the refinement on a new kind of mesh: put a quintic w on it with `add_displacement`
(Argyris reproduces quintics exactly), refine, and check the refined w against the
polynomial (≤ ~1e-10 relative); also check that `setup_springs` succeeds on the refined
mesh, with ntri = np²·ntri and ns = np·ns + 3·ntri·np(np−1)/2. Details in
`argyris/FIXED_BUGS.md` (bug 25).

Byte-identical `pts.N` frames are not enough when I/O changes: also check that the frames
render. Run `./unpack gnu trap_test.odr 150 out.gnu 1 0` and look at the z column (min
should be −0.6840 for hex, −0.7765 for rec48). A 2026-12-17 change passed the frame comparison but made every movie
flat (bug 5 in `FIXED_BUGS.md`). For memory changes, macOS `leaks --atExit -- <prog>` works;
`argyris_trap_test` currently shows only a 32-byte libstdc++ internal allocation.

## Known bugs

Open bugs only. When one is fixed, move its entry (with what changed and how it was
verified) to `argyris/FIXED_BUGS.md`. Numbers are kept, so the gaps are fixed bugs.

### B. Quadrature path (`quadrature=true` only)
7. `mesh::laplace` (quadrature.cc) uses columns of `The_inv` instead of rows (transpose).
8. `assembleM_quad` / `assembleK_quad` don't apply `signs[]` (marked TODO).
9. `setup_quad_matrices`: `xi`, `w` point to stack arrays (dangle after return).
10. `assembleK_quad`: dense Adof2² symmetry check + LLT of K before BCs (K is singular →
    likely `exit(1)`); unqualified `abs(double)`.

### C. Memory / crashes / utilities
24. Large stack VLAs: `bigL[ntri][21][21]` (check_dofs; overflows ~2400 triangles),
    `out[8n+ns]` (check_kernel_K). (`boundary_DOF[Adof2]` removed with the bug 4 fix.)

### D. Minor
26. `trapezoid::fixed_Newton_step` is a stub (only prints).
27. `mesh_mat_assemble` prints pre-BC density as the post-BC value.
28. `signs[]` stored as `float`; `s=.8` passed as `float` for `sed`.
29. Shadowed locals (`ed`, `B`, `k`, `l`), unused params.
30. `stability_diagnostic` writes `Mass matrix.csv` / `Stiffness matrix.csv` to cwd.
31. `prune(0.0)` in BC application could drop structural zeros (latent).
32. `mesh.hh` declares a no-argument `edge_diagnostic()` that is never defined or called.

### E. Mesh types other than rec48 / hex `rec`
35. `disloc` meshes have clockwise neighbor lists, so every triangle has `detF < 0`.
    `setup_fem_matrices` uses `mass = detF*rho` (negative element masses) and
    `assemble_K` stops with "Error: detF=… < 0". Simulating on `disloc` needs |detF|
    (or reoriented triangles). Visualization is fine (bug 34 fixed). `tri` and hex `rec`
    are anticlockwise. Clamped BCs on non-axis-aligned boundary edges (`tri`, `disloc`)
    are deliberately left for later, together with natural BCs (user, 2026-12-31).

### Build
- `libcrump.a` mixes two different classes named `mesh`: `mesh_en.o` and `deformation.o`
  are built from `crumple/*.cc`, whose `#include "mesh.hh"` resolves to
  `crumple/mesh.hh`, while the argyris objects use `argyris/mesh.hh`. Likewise the
  `mesh_conv` and `convergence` targets compile crumple sources against crumple's
  `mesh.hh` and link argyris's `mesh.o` (an ODR violation). Since commit `04005b2` (bug 6,
  `mesh_ff` takes `const double*`) these two targets no longer link: crumple's
  `mesh.hh` still declares `mesh_ff(double,double*,double*)`. On 2026-12-31 they were
  dropped from `execs` (their rules remain), so plain `make` builds the rest; `make
  mesh_conv` / `make convergence` still fail. `make clean` no longer removes their
  binaries.

### Outside argyris
- `sheet_gen rand` meshes are broken: about half the edges have no reverse edge
  (230 of 60-node `rsheet_60_3`), so even `unpack gnu` fails ("Couldn't find reverse edge").
  Probably `output_rand_mesh` writes nodes in Voro++ container-loop order while the
  neighbor lists use particle IDs. Not investigated further.
- `crumple/Makefile` (uncommitted edit) includes `../config.mk.mac`, which doesn't exist.
- `1dfolds_mt.cpp` calls `segdens(n)` with the wrong signature; `declarations.h` uses
  `string`/`vector` without `std::`.
- `definitions.cpp`: `altFold()` leaks `dirvec` (delete after return); `logavg()` resets
  `cavg[i]=0` on zero creases, discarding the accumulated sum; `log_fixedn()` writes
  `logc[n-1]` where `logc[i]` was likely intended.
- `crumple/rk4.cc` reviewed: no bugs found.

## Remaining work
Sections A and C (except 24) are fixed, as are 33–34. Still open: the quadrature path
(B, 7–10; only matters with `quadrature=true`), 24 (stack VLAs), the minor items in D,
35 (simulating on `disloc`), the Build issue, and the items outside argyris (including
the broken `rand` meshes).
