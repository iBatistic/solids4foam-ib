---
sort: 4
---

# Cantilever Mindlin-Reissner plate with three free edges: `cantileverPlateMindlinFreeEdges`

---

Prepared by Ivan Batistić

---

## Tutorial Aims

- Demonstrate the free edge conditions of the Mindlin-Reissner plate model
  `mindlinPlate` on a plate with three free edges and two free corners;
- Show that the model approaches the Kirchhoff-Love solution of the same
  problem as the plate becomes thin;
- Show a thin plate with free edges, which needs the block-coupled solution
  algorithm.

---

## Case Overview

The plate is the cantilever plate of the Kirchhoff plate model: $$L \times L
\times h = 10$$ m $$\times~10$$ m $$\times~0.1$$ m, loaded by a uniform
transverse pressure $$p = 1000$$ Pa, with Young's modulus $$E = 200$$ GPa and
Poisson's ratio $$\nu = 0.3$$. The `left` edge ($$x = 0$$) is clamped and the
`right`, `top` and `bottom` edges are free. The density is zero, so the single
time step gives the static solution. The mesh has $$50 \times 50$$ faces.

The edge conditions are set in `0/finite-area/w` and `0/finite-area/theta`:

| Edge | `w` | `theta` |
|:---|:---|:---|
| clamped (`left`) | `fixedValue` | `fixedValue` |
| free (others) | `mindlinFreeEdgeDisplacement` | `mindlinFreeEdgeRotation` |

A free edge of a Mindlin-Reissner plate carries no shear force, no bending
moment and no twisting moment. These are the fluxes of the force and moment
balances of a face, so the solver leaves a free edge out of the balances of
its face, which imposes the three conditions exactly; see the
[`cantileverPlateMindlin`](../cantileverPlateMindlin/README.md) tutorial for
the details and for a convergence study against an exact solution. A corner
face with two free edges needs no special treatment: both edges are left out
of its balances. This differs from the Kirchhoff-Love plate, where the shear
force and the twisting moment combine into one effective shear force and
leave a concentrated force at a free corner.

The case is solved with the block-coupled algorithm, selected with `coupled
yes;` in `constant/solidProperties`, which requires solids4foam to be compiled
with PETSc and runs in serial.

```note
The segregated algorithm (`coupled no;`) is not practical for this plate:
with a thickness of 0.1 m it does not reach the solution tolerance within
50000 correctors, even on a mesh of $$25 \times 25$$ faces. With a thickness
of 1 m it converges in about 2700 correctors on the tutorial mesh and gives
the same solution as the coupled algorithm.
```

---

## Running the Case

The tutorial case is located at
`solids4foam/tutorials/solids/beamsPlatesShells/cantileverPlateMindlinFreeEdges`.
The case can be run using the included `Allrun` script, i.e. `> ./Allrun`.
The script creates the mesh using `blockMesh`, creates the finite area mesh
using `makeFaMesh` and runs the case with the `solids4Foam` solver. The case
runs with OpenFOAM.com v2412 or newer and takes about a second; it is skipped
if PETSc is not available.

---

## Expected Results

There is no closed-form solution for a plate with three free edges. The
comparison is with a converged Kirchhoff-Love plate finite element solution
of the same problem (12-DOF ACM rectangular element [1],
Richardson-extrapolated from $$64 \times 64$$ and $$128 \times 128$$
elements), which gives a deflection of $$0.070475$$ m at the midpoint of the
free tip edge. A Mindlin-Reissner plate deflects more than this, because of
its shear deformation, by an amount that vanishes as the plate becomes thin.

The tutorial mesh gives a deflection of $$0.070536$$ m at the midpoint of the
tip edge, 0.09% above the Kirchhoff-Love value. Figure 1 shows the deflection
field.

![Figure 1: Deflection of the cantilever
plate](./images/cantileverPlateMindlinFreeEdges-deflection.png)

Figure 1: Deflection of the cantilever plate (the deformation is scaled).

The table below gives the deflection at the midpoint of the tip edge for
three thicknesses (set `plateThickness` in `constant/solidProperties`) and
four meshes (set the number of cells in `system/blockMeshDict`), computed
with the coupled algorithm. The deflections are in metres. The last row is
the Kirchhoff-Love reference, which scales with $$1/h^3$$, and the
percentages are the differences from it.

| Faces | $$h = 1$$ m | $$h = 0.1$$ m | $$h = 0.01$$ m |
|:---:|:---:|:---:|:---:|
| $$25 \times 25$$ | 7.1793e-5 | 0.070598 (0.17%) | 70.577 (0.15%) |
| $$50 \times 50$$ | 7.1748e-5 | 0.070536 (0.09%) | 70.514 (0.06%) |
| $$100 \times 100$$ | 7.1739e-5 | 0.070515 (0.06%) | 70.491 (0.02%) |
| $$200 \times 200$$ | 7.1738e-5 | 0.070510 (0.05%) | 70.482 (0.01%) |
| Kirchhoff-Love | 7.0475e-5 | 0.070475 | 70.475 |

For the thinnest plate the deflection converges to the Kirchhoff-Love value
with mesh refinement. For $$h = 0.1$$ m it converges to a value 0.05% above
it, and for $$h = 1$$ m to a value 1.8% above it, as expected from the shear
deformation; there is no independent Mindlin-Reissner reference for these two
thicknesses. The deflections of the two free corners agree to six figures, as
the symmetry of the problem requires.

---

## References

[1] A. Adini, R. W. Clough, Analysis of plate bending by the finite element
method, NSF Report G7337, 1960.
