# cantileverPlateMindlin verification study

This opt-in study adds the mesh-convergence sweep that the tutorial README
describes. The reference is the exact solution of the Mindlin-Reissner plate
equations defined in `writeExactSolution.py` in the case directory, which
the driver imports, so the plate data and the solution are kept in one place.
The study refines the mesh for each mesh type, reads the written finite area
fields `w`, `theta`, `Q` and `M`, measures their errors against the exact
solution and checks the observed orders of accuracy.

It is deliberately separate from `regressionTest.sh`: the regression test
checks that the tutorial remains numerically stable, whereas this study
measures convergence. Nothing here is run by `tutorials/Alltest` or
`tutorials/Alltest-regression`.

## Running

Source an OpenFOAM.com environment (v2412 or newer) with solids4foam built,
and run:

```bash
cd tutorials/solids/beamsPlatesShells/cantileverPlateMindlin/verification
./Allverify
```

Useful options:

```bash
./Allverify --quick                 # two coarsest levels, smoke test only
./Allverify --variants hex,skewHex  # skip the triangles (no gmsh needed)
./Allverify --levels 1,2,3          # skip the finest level
./Allverify --reuse                 # resume a sweep without re-running cases
./Allverify --coupled               # block-coupled solver
./Allverify --coupled --thickness 0.1  # another plate thickness (m)
```

Each level is a complete copy of the tutorial under the ignored
`verification/work/` directory, so the tutorial itself and its regression
test are never modified. Results are written to the ignored
`verification/postProcessing/` directory as `mesh_convergence.csv`,
`verification_summary.md`, the error norms under `profiles/`, and, when
`gnuplot` is available, one `cantileverPlateMindlin_convergence_<variant>.pdf`
per mesh type. The `--coupled` and `--thickness` runs use subdirectories of
`work/` and `postProcessing/` named after them.

The `tri` variant needs `gmsh`. The `--coupled` sweep takes a few seconds per
variant. The segregated sweep takes about 20 minutes for the three variants,
most of it on the finest level (3 to 9 minutes per case); the number of
correctors does not grow with the mesh.

## Mesh levels and variants

Level $$n$$ uses $$25 \cdot 2^{n-1}$$ cells per side for the quadrilateral
meshes and the same target spacing for the triangles; the tutorial ships
level 2. The three variants are the mesh types of the tutorial `Allrun`:

| Variant | Mesh | Orders checked |
|:---|:---|:---:|
| `hex` | uniform quadrilaterals from `blockMesh` | yes |
| `skewHex` | fixed smooth skewing, about 18 degrees non-orthogonality | yes |
| `tri` | unstructured triangles from Gmsh | yes |

The skewing is a fixed mapping of the plate onto itself, so the meshes of
the `skewHex` variant form a consistent family: the non-orthogonality is the
same on every level, also in the cells along the edges.

## Metrics

All errors are relative. The $$L_2$$ norms are area weighted over the cells
and normalised by the norm of the exact field; the $$L_\infty$$ norms are
normalised by the largest exact magnitude. Vector and tensor errors use the
magnitude of the difference:

- `w_l2_error`, `w_linf_error`: deflection at the cell centres;
- `theta_l2_error`, `theta_linf_error`: rotation at the cell centres;
- `Q_l2_error`, `Q_linf_error`: shear force, which the solver reconstructs
  in each cell from the shear forces on its edges;
- `M_l2_error`, `M_linf_error`: moment tensor, which the solver evaluates
  from the least-squares gradient of the rotation at the cell centres;
- `free_edge_w_linf_error`: boundary values of `w` on the free edge.

The finite area boundary values are compared with the exact solution at the
foot of the normal from the adjacent cell centre, which is where OpenFOAM.com
places them (`faPatch::delta()` is the normal projection of the vector from
the cell centre to the edge centre). The patch edge values are read in the
order of the polyMesh patch faces, which is the order the finite area mesh
builds its patch edges in; the script checks that each edge value is close to
the value of its adjacent cell before using them.

## Acceptance criteria

For the plate thickness of the tutorial and each variant with `check_orders`
in the reference file:

- the $$L_2$$ error of `w` must decrease monotonically with refinement and be
  at most 0.02% on the finest level;
- its net order must be at least 1.3, and that of the $$L_2$$ error of `M`
  at least 0.8.

Quick runs (`--quick`) and runs with another thickness (`--thickness`) check
completion and finite errors only.

## Reference results

Recorded with OpenFOAM.com v2606 on an Apple M1 Ultra with `--coupled`, which
needs one solve per case. The segregated solver gives the same errors to the
digits shown on all four levels of every variant, with 1600 to 1800
correctors on the `hex` and `tri` meshes and about 2250 on `skewHex`.

### hex

| Level | Cells | L2 w | Linf w | L2 theta | L2 Q | L2 M | Linf M | Free w |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 625 | 0.107% | 0.184% | 0.279% | 1.555% | 2.41% | 8.74% | 0.015% |
| 2 | 2500 | 0.041% | 0.071% | 0.105% | 0.401% | 1.48% | 7.30% | 0.059% |
| 3 | 10000 | 0.015% | 0.028% | 0.035% | 0.103% | 0.68% | 4.66% | 0.025% |
| 4 | 40000 | 0.005% | 0.009% | 0.010% | 0.026% | 0.27% | 2.62% | 0.008% |

Successive orders of the $$L_2$$ error of `w`: 1.39, 1.45, 1.73; net orders
1.52 (`w`), 1.60 (`theta`), 1.97 (`Q`), 1.05 (`M`).

### skewHex

| Level | Cells | L2 w | Linf w | L2 theta | L2 Q | L2 M | Linf M | Free w |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 625 | 0.164% | 0.207% | 0.363% | 1.757% | 2.54% | 9.22% | 0.168% |
| 2 | 2500 | 0.062% | 0.117% | 0.131% | 0.488% | 1.53% | 7.62% | 0.107% |
| 3 | 10000 | 0.021% | 0.042% | 0.042% | 0.154% | 0.70% | 4.86% | 0.039% |
| 4 | 40000 | 0.006% | 0.012% | 0.012% | 0.055% | 0.28% | 2.73% | 0.012% |

Successive orders of the $$L_2$$ error of `w`: 1.41, 1.56, 1.78; net orders
1.58 (`w`), 1.64 (`theta`), 1.67 (`Q`), 1.06 (`M`).

### tri

| Level | Cells | L2 w | Linf w | L2 theta | L2 Q | L2 M | Linf M | Free w |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1472 | 0.078% | 0.115% | 0.131% | 6.31% | 2.76% | 7.58% | 0.147% |
| 2 | 5828 | 0.012% | 0.017% | 0.030% | 3.29% | 1.45% | 5.64% | 0.021% |
| 3 | 23266 | 0.002% | 0.004% | 0.009% | 1.56% | 0.76% | 3.28% | 0.002% |
| 4 | 92578 | 0.001% | 0.002% | 0.003% | 0.82% | 0.37% | 1.89% | 0.001% |

Successive orders of the $$L_2$$ error of `w`: 2.76, 2.27, 1.73; net orders
2.25 (`w`), 1.86 (`theta`), 0.98 (`Q`), 0.97 (`M`).

## What the free edge needs

The treatment of the edges was arrived at by measuring these errors and, for
the coupled system, by inserting the exact solution into the assembled
equations (the matrix and the right-hand side can be written with the PETSc
options `-mindlin_mat_view` and `-mindlin_rhs_view`) and looking at which
rows are left with a residual that does not decrease with the mesh spacing.

- **Zero fluxes instead of edge values.** The free edge conditions are the
  natural conditions of the two balances, so the solver leaves a free edge
  out of the sums over the edges of its face. The shear force, the bending
  moment and the twisting moment on the edge are then exactly zero, on any
  mesh, and nothing depends on how well a one-sided difference represents
  them.
- **Edge values for the gradients only.** The boundary values of `w` and of
  the normal rotation follow from the vanishing shear strain and bending
  moment. The tangential rotation is extrapolated from the cell with the
  normal gradient of the cell itself, and not set from the vanishing twisting
  moment: that condition holds across the edge layer only, and imposing it
  over a boundary cell that is wider than the layer removes about half of the
  twisting moment of the cell.
- **Twisting moment on symmetry edges.** The `slip` condition of the rotation
  makes the tangential rotation of the edge equal to that of the cell, which
  on its own leaves a twisting moment of the order of the mesh spacing on a
  symmetry edge. With a free edge next to it this was the leading error:
  the deflection converged at first order only (0.77% to 0.07% on the four
  `hex` levels). The solver therefore keeps only the bending part of the
  moment on `slip` edges, which gives the results above.
- **Shear strain on internal edges.** With `linkedInterpolation yes;` (the
  default) the rotation interpolated to an internal edge is corrected with
  the jump of its gradient across the edge, which makes the edge shear strain
  consistent with the compact difference of `w`. For the plate of the
  tutorial this lowers the error of `w` by a factor of 1.3 to 1.8; it makes
  no difference for thin plates.

The first-order convergence of `M` comes from the row of cells along the
free edge, where the largest error is that of the twisting moment (the
$$L_\infty$$ column): the gradient of the rotation in a boundary cell is
one sided, and the twisting moment falls to zero across the edge layer of
width $$h/\sqrt{12 \kappa} = h/\sqrt{10}$$, here 0.32 m, which the coarse
levels do not resolve. On the `hex` mesh the largest error of `M` away from
the free edge is 7 times smaller on level 2 and 16 times smaller on level 4.
On the triangles the least-squares gradient is itself first-order accurate,
and the error of `M` in the interior is of the same size as along the free
edge.

## Thin plates

The same sweeps with `--coupled --thickness 0.1` and `--thickness 0.01`
(span-to-thickness ratios of 100 and 1000), $$L_2$$ errors on the four
levels:

### Thickness 0.1 m

| Variant | Field | Level 1 | Level 2 | Level 3 | Level 4 |
|:---|:---|---:|---:|---:|---:|
| `hex` | `w` | 0.48% | 0.15% | 0.031% | 0.004% |
| `hex` | `M` | 0.78% | 0.29% | 0.63% | 0.80% |
| `hex` | `Q` | 40% | 40% | 19% | 5.0% |
| `skewHex` | `w` | 0.46% | 0.14% | 0.029% | 0.012% |
| `skewHex` | `M` | 0.96% | 0.42% | 0.71% | 0.83% |
| `skewHex` | `Q` | 40% | 40% | 20% | 5.6% |
| `tri` | `w` | 0.47% | 0.17% | 0.048% | 0.009% |
| `tri` | `M` | 3.2% | 1.6% | 0.71% | 0.51% |
| `tri` | `Q` | 43% | 38% | 25% | 15% |

### Thickness 0.01 m

| Variant | Field | Level 1 | Level 2 | Level 3 | Level 4 |
|:---|:---|---:|---:|---:|---:|
| `hex` | `w` | 0.61% | 0.27% | 0.12% | 0.055% |
| `hex` | `M` | 1.02% | 0.49% | 0.23% | 0.10% |
| `hex` | `Q` | 41% | 57% | 79% | 111% |
| `skewHex` | `w` | 0.58% | 0.25% | 0.11% | 0.050% |
| `skewHex` | `M` | 1.18% | 0.55% | 0.26% | 0.12% |
| `skewHex` | `Q` | 42% | 58% | 81% | 113% |
| `tri` | `w` | 0.60% | 0.29% | 0.13% | 0.060% |
| `tri` | `M` | 3.3% | 2.0% | 1.2% | 0.87% |
| `tri` | `Q` | 51% | 69% | 93% | 123% |

### Discussion

The deflection converges for every thickness and the solution does not lock.
The edge layer is 0.03 m wide for a thickness of 0.1 m and 0.003 m for
0.01 m, narrower than the cells of every level. In the cells along the free
edge the shear force then holds the resultant of the unresolved layer, which
grows relative to the smooth shear force as the cells become narrower and,
in the thin plate limit, is the concentrated edge shear force of the
Kirchhoff-Love theory. For the same reason the order of the deflection falls
from two to one for the thinnest plate, and the error of `M` for the
thickness of 0.1 m is not monotonic where the mesh spacing approaches the
layer width.

On the quadrilateral meshes the error of `Q` is confined to the cells along
the free edge. On the finest level the cells further than 0.2 m from the
free edge contribute 0.1% (`hex`) and 0.3% (`skewHex`) to the relative
$$L_2$$ error for a thickness of 0.1 m, and 1.3% and 1.5% for 0.01 m, nearly
all of it next to the clamped edge.

On the triangles the shear force of a thin plate is also inaccurate away
from the free edge. For a thickness of 0.1 m the cells further than 0.2 m
from the free edge contribute about 4% on the finest level, and for 0.01 m
about 36%, most of it next to the clamped edge and 4% to 8% from each part of
the interior, and these contributions do not decrease steadily with
refinement. The
shear strain of a thin plate is a small difference between the gradient of
`w` and the rotation, of the order of $$(h/L)^2$$ relative to either, and on
an irregular mesh the error of the rotation interpolated to the edges is not
small compared with it. The deflection, the rotation and the moment are not
affected. The shear force of thin plates should therefore be taken from
quadrilateral meshes, or from the Kirchhoff plate solver.

A thicker plate (`--thickness 3`) resolves the layer on all levels and gives
net orders of 1.8 for `w` and 1.3 for `M` on the quadrilateral meshes.

The segregated solver is not practical for thin plates: the number of
correctors grows quickly as the thickness decreases, so these sweeps use the
coupled solver.
