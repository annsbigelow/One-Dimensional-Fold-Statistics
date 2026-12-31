# Notes for the 3D sheet extension

These are open issues in the current scalar-w Argyris code that will matter when it is
extended to a full 3D sheet. The weak form and FE discretization will come from the
user's own notes, not from these. This file only records things in the existing code
to sort out along the way. Started 2026-12-29.

## 1. The z component of `xyz` has no single meaning

Today the FEM uses only the (x, y) of `xyz` (`tri_geo`, `buildC`, quadrature), and the
height comes from `pts[6i]` = w. What `xyz[3i+2]` holds depends on how the mesh was
loaded:

| How the mesh was loaded | `xyz[3i+2]` |
|---|---|
| `sheet_gen` mesh (`.bin`), normal read | 0 |
| Output frame `pts.N`, normal read (e.g. `unpack`) | the frame's w (w is also put in `pts[6i]`) |
| Restart file `pts_Argyris.N` (`r_all_dofs`) | the saved w (also in `pts[6i]`) |
| Any of the above, after `centralize()` | the value above minus its mean over the nodes |

So after a restart plus `centralize()`, `xyz[3i+2]` = w − mean(w), not w. In a
7×7 test the offset was 0.377.

Nothing reads `xyz[3i+2]` except `centralize()`, which shifts it and reports its
variance as `wz`. No driver uses `wz`. This is harmless now. It stops being harmless
once the 3D model treats `xyz` as a real reference configuration (x, y, z) and the
unknowns as a 3D displacement or position. Then mixing "reference z = 0" with
"reference z = current w" would double-count the out-of-plane displacement.

Before the 3D work, decide on:
- whether the reference configuration is always flat (z = 0) or may be curved;
- if it is always flat, whether to store it as 2D, or keep `xyz` but always write z = 0
  and hold the displacement in a separate variable;
- how restart and frame files encode the reference and the displacement, so that
  `read_positions` doesn't have to infer from the file which one it is reading.

## 2. `read_positions` reads two different kinds of file in the same branch

The normal-read branch reads both reference meshes from `sheet_gen` (z = 0) and saved
output frames (x, y, w), and sets `pts[6i]` = z for both. `unpack` depends on this to
render frames. Bug 5's 2026-12-17 fix dropped it, and every movie came out flat. With a
3D displacement field this overloading won't work: a frame will need all three
displacement components, and probably more than the node values. Separate readers, or
a file header saying which kind of file it is, would remove the guesswork.

## 3. Output frames keep only the values, not the derivative DOFs

`pts.N` frames (from `mesh_print_dense`) store (x, y, w) per node, so the derivative and
edge DOFs are lost. (Until 2026-12-31 they could also be on a refined grid.) That's enough for movies, but
a frame can't be used to restart. Only `pts_Argyris.N` (`wr_all_dofs`, now written for
every frame) restarts exactly, and the bendy-triangle visualization reads it.
A 3D version will need to decide which of these formats to extend.
