# Fixed bugs in argyris

Bugs from the review on 2026-12-16 (commit `458200e`) that have since been fixed, moved
here from `CLAUDE.md` for reference. Numbers match the original list; bugs still open
stay in `CLAUDE.md`. Line numbers may drift; search by function name. Each entry says
what was wrong, what changed, and how the fix was verified.

## Energy check during the bug 1–2 fixes

Energy `E = ½ vᵀMv + ½ qᵀKq` checked step by step with the setup of `argyris_trap_test`
(s=0.8, nx=7, t=50, 150 steps), using the old Gaussian initial condition:

| Variant | boundary DOFs clamped | steps where E rose | center w at t=50 |
|---|---|---|---|
| as shipped | 24 / 148 | 5 | −0.969 |
| fix bug 1 | 148 / 148 | 5 | −0.970 |
| fix bugs 1+2 | 148 / 148 | 0 | −1.052 |

## A. Physics / numerics (affect argyris_trap_test results)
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

## C. Memory / crashes / utilities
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
16. **FIXED (2026-12-31)** `draw_48mesh_gnuplot_curvy` / `_deluxe` called
    `setup_springs()`, which leaked if it had already run (latent), and `get_dvals` re-ran
    `setup_fem()` at every refined output frame (wasted work). `setup_springs()` now returns
    at once if the triangle table exists, so calling it again is safe; `setup_fem()` sets
    `fem_built`, and the refined evaluation (`eval_refinement`) calls it only if that is
    unset. `_deluxe` and `get_dvals` were replaced (see 25). Verified with 25.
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
25. **FIXED (2026-12-31)** `mesh_print_dense_del`, `output_topology` (refined) and
    `draw_48mesh_gnuplot_deluxe` assumed a square rec48 mesh (`nx = sqrt(n)`, refined points
    numbered on a grid by `get_fine_global_idx`) and built the refined connectivity by
    running `./sheet_gen rec48`. Replaced by `setup_refinement()` (curvy_triangle.cc), which
    builds the refined mesh from the triangle table for any consistently oriented
    triangulation, and `eval_refinement()` / `refined_mesh()`. The refined topology is stored
    in the coarse format; numbering is documented at `struct refinement` (mesh.hh). Removed
    `get_dvals`, `get_fine_global_idx`, `draw_48mesh_gnuplot_deluxe`;
    `draw_48mesh_gnuplot_curvy` renamed `draw_mesh_gnuplot_curvy`. `unpack` now refines
    before any mode when np>1 (`del` = `gnu`), so POV-Ray output can bend too. Runs with
    refined output also write `topo_coarse`, and with `wr_all_dofs` a `pts_Argyris.N` per
    frame; `unpack` with read mode 1 uses `topo_coarse` if present. `read_positions` checks
    that the position data has exactly the size the topology needs.
    One visible change on rec48: the old refined mesh was a fine rec48 grid whose
    alternating diagonals cut across the coarse triangles; the new one splits each coarse
    triangle into np² copies of itself (648 of 3960 edges differ at nx=7, np=6; same points).
    Verified: trap refined frames have the same points and w as before (max |Δw| = 0 at
    frames 0, 75, 150; min w −0.7765 at 150). `unpack` refining `pts_Argyris.150` gives
    output byte-identical to the simulation's frame 150 (trap and adaptive rk4). `cur`
    output identical to the old binary. All modes run on the refined mesh. A harness
    (quintic w via `add_displacement`, which Argyris reproduces exactly) on rec48 7×7 and
    9×5, hex `rec` 7×6, 8×6, 7×7, `tri` 6 and `disloc` 3, np = 1, 2, 3, 6: refined w matches
    to ≤ 5e-11 (relative ~3e-12); `setup_springs` succeeds on the refined mesh with
    ntri = np²·ntri and ns = np·ns + 3·ntri·np(np−1)/2; Euler characteristic unchanged;
    all refined triangles have the coarse orientation; the gnuplot tracer draws each edge
    once. `leaks`: only the 32-byte libstdc++ allocation.
    **Later the same day (user's choice):** the solver-side refined output was removed
    (`output_refined`, `mesh_print_dense_del`, the refined branch of `output_topology`,
    `topo_coarse`). Refinement now happens only in `unpack` (np>1, read mode 1), and
    `pov-movie.pl -p <np>` renders bendy frames from `pts_Argyris.N`. Verified: the trap
    test writes coarse `topo` (n=49), `pts.N` and `pts_Argyris.N`; `unpack txt … 6 1` on
    frames 0, 75, 150 matches the earlier solver-refined frames exactly (sorted text);
    `pov-movie.pl -p 6` writes a 1369-vertex POV mesh, and the frame renders smooth.

## E. Found during the generalization of the refined output (2026-12-31)
33. **FIXED (2026-12-31)** `setup_springs`: for a boundary node, `ntri += ncn[i]-1` did not
    mask out `bflag`, adding 2³¹ per boundary node. With an even number of boundary nodes
    these cancelled by overflow; with an odd number (hex `rec` 7×6 or 8×6, `disloc`,
    `rand`) it stopped with "Triangle count should be divisible by 3", in simulations as well
    as `unpack`. Now `(ncn[i]&~bflag)-1`. Verified with the harness in 25.
34. **FIXED (2026-12-31)** `calculate_q` (refined/curvy evaluation) took the local edge
    normals from `nhat2n` (B⁻ᵀn̂, normalized), while `buildC` and the matrix assembly use
    `tri_geo`'s (the left normal of each edge vector). They agree on anticlockwise
    triangles but are opposite on clockwise ones (all `disloc` triangles), which flipped the
    edge-DOF signs: interior refined points were off by up to 0.07 for a quintic w on
    `disloc` 3. Now uses `tri_geo`. Verified: harness in 25 passes on `disloc`; rec48 output
    unchanged (max |Δw| = 0). `nhat2n` is now unused.
