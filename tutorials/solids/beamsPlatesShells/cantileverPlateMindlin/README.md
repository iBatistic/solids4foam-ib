---
sort: 3
---

# Thick cantilever plate with a free edge: `cantileverPlateMindlin`

---

Prepared by Ivan Batistić

---

## Tutorial Aims

- Demonstrate the free edge conditions of the finite area Mindlin-Reissner
  plate model `mindlinPlate`, together with its clamped and symmetry edge
  conditions;
- Verify the model against an exact solution of the Mindlin-Reissner plate
  equations and measure the order of accuracy of the deflection, the
  rotation, the shear force and the moment;
- Show how the discretisation behaves on a uniform quadrilateral mesh, on a
  skewed quadrilateral mesh and on an unstructured triangular mesh, with the
  segregated and the block-coupled algorithm.

---

## Case Overview

The plate is the $$L \times W \times h = 10$$ m $$\times~10$$ m $$\times~1$$ m
plate of the [`squarePlateMindlin`](../squarePlateMindlin/README.md)
tutorial, where the plate formulation is described, with Young's modulus
$$E = 200$$ GPa, Poisson's ratio $$\nu = 0.3$$ and shear correction factor
$$\kappa = 5/6$$. The `left` edge ($$x = 0$$) is clamped, the `right` edge
($$x = L$$) is free and the `top` and `bottom` edges ($$y = W$$ and
$$y = 0$$) are symmetry lines. The load varies across the plate,

$$
p = p_0 \cos\left(\frac{\pi y}{W}\right), \qquad p_0 = 1000~\text{Pa},
$$

so that the plate bends and twists and the three free edge conditions are all
active. The density is zero, so the single time step gives the static
solution.

### Edge conditions

A free edge of a Mindlin-Reissner plate carries no shear force, no bending
moment and no twisting moment,

$$
Q_n = 0, \qquad M_{nn} = 0, \qquad M_{nt} = 0,
$$

which are three natural conditions for the three unknowns, unlike the
Kirchhoff-Love plate, where the shear force and the twisting moment combine
into one effective shear force. The edge conditions are set in
`0/finite-area/w` and `0/finite-area/theta`:

| Edge | `w` | `theta` |
|:---|:---|:---|
| clamped (`left`) | `fixedValue` | `fixedValue` |
| free (`right`) | `mindlinFreeEdgeDisplacement` | `mindlinFreeEdgeRotation` |
| symmetry (`top`, `bottom`) | `zeroGradient` | `slip` |

The solver leaves a free edge out of the force and moment balances of its
face, which imposes the three zero fluxes exactly. The two free edge
conditions only supply the edge values that the gradients need: the edge
displacement follows from the vanishing shear strain, $$\partial w/\partial
n = -\boldsymbol{n} \cdot \boldsymbol{\theta}$$, the normal rotation from the
vanishing bending moment, $$\partial \theta_n/\partial n = -\nu\, \partial
\theta_t/\partial s$$, and the tangential rotation is extrapolated from the
face. On a symmetry edge the shear force and the twisting moment vanish, and
the solver keeps only the bending part of the edge moment.

### Exact solution

With this load the solution has the form

$$
w = W_f(x) \cos(k y), \qquad
\theta_x = X(x) \cos(k y), \qquad
\theta_y = Y(x) \sin(k y), \qquad k = \frac{\pi}{W},
$$

which satisfies the symmetry conditions, and $$W_f$$, $$X$$ and $$Y$$ follow
from a linear two-point boundary value problem in $$x$$ with the clamped
conditions at $$x = 0$$ and the three free edge conditions at $$x = L$$.
`writeExactSolution.py` solves this problem to about nine significant
figures, writes the load into `0/finite-area/p` and writes the exact
deflection and rotation as the fields `wExact` and `thetaExact` for
comparison in ParaView. The script holds the plate data, and the
verification study imports it, so the exact solution is defined in one place.
The largest exact deflection is $$5.161 \times 10^{-6}$$ m at the corner
$$(L, 0)$$ of the free edge.

### Meshes

Three meshes with the same nominal spacing are available:

- `hex`: a uniform $$50 \times 50$$ quadrilateral mesh from `blockMesh`
  (default);
- `skewHex`: the same mesh skewed by a fixed smooth mapping
  (`skewPlateMesh.py`), which keeps the plate edges straight and gives a
  non-orthogonality of about 18 degrees, also in the cells along the edges;
- `tri`: an unstructured triangular mesh from Gmsh with the same target
  spacing, extruded to one layer of prisms (`gmsh/tri-unstructured.geo`).

---

## Running the Case

The tutorial case is located at
`solids4foam/tutorials/solids/beamsPlatesShells/cantileverPlateMindlin`. It
is run with the included `Allrun` script, which takes the mesh type as an
optional argument:

```bash
./Allrun            # uniform quadrilaterals (hex)
./Allrun skewHex    # skewed quadrilaterals
./Allrun tri        # unstructured triangles, requires gmsh
```

The script creates the mesh, creates the finite area mesh with `makeFaMesh`,
writes the load and the exact fields with `writeExactSolution.py` (python3)
and runs `solids4Foam`. The case runs with OpenFOAM.com v2412 or newer. With
the segregated algorithm it needs about 1700 correctors on the `hex` and
`tri` meshes and 2300 on the `skewHex` mesh, and takes between 5 s and 15 s.

Setting `coupled yes;` in `constant/solidProperties` assembles the `w` and
`theta` equations with their edge conditions into one linear system that is
solved with PETSc (a direct solve with MUMPS by default). The non-orthogonal
correction is part of the matrix, so one solve gives the solution on any
mesh, in a fraction of a second; this requires solids4foam to be compiled
with PETSc and runs in serial.

```note
The segregated algorithm needs more correctors as the plate becomes thinner:
with a thickness of 0.1 m it does not reach the solution tolerance within the
50000 correctors of this case. Thin plates are better solved with
`coupled yes;`.
```

---

## Expected Results

Figure 1 shows the deflection on the `hex` mesh. The largest cell value is
$$5.092 \times 10^{-6}$$ m in the cell at the corner of the free edge, where
the exact value at the cell centre is $$5.095 \times 10^{-6}$$ m.

![Figure 1: Deflection of the cantilever
plate](./images/cantileverPlateMindlin-deflection.png)

Figure 1: Deflection of the cantilever plate on the `hex` mesh (the
deformation is scaled); the clamped edge is on the left and the free edge on
the right.

The errors are measured against the exact solution at the cell centres. On
the three meshes of the tutorial the relative $$L_2$$ errors are:

| Mesh | Cells | `w` | `theta` | `Q` | `M` |
|:---|---:|---:|---:|---:|---:|
| `hex` | 2500 | 0.041% | 0.105% | 0.40% | 1.48% |
| `skewHex` | 2500 | 0.062% | 0.131% | 0.49% | 1.53% |
| `tri` | 5828 | 0.012% | 0.030% | 3.29% | 1.45% |

The segregated and the coupled algorithm give the same errors to the digits
shown.

---

## Verification and Convergence Study

The opt-in [`verification/`](verification/) directory refines each mesh type
from 25 to 200 cells per side and reports the errors of `w`, `theta`, `Q`
and `M` in the $$L_2$$ and $$L_\infty$$ norms, the error of the boundary
values of `w` on the free edge, and the observed orders:

```bash
cd verification
./Allverify              # segregated solver
./Allverify --coupled    # block-coupled solver, seconds per sweep
```

Figures 2 to 4 show the convergence of the errors on the three mesh types,
and the table gives the net observed orders of the $$L_2$$ errors between
the coarsest and the finest level.

![Figure 2: Convergence of the relative L2 errors on the hex
mesh](./images/cantileverPlateMindlin-convergence-hex.png)

Figure 2: Relative $$L_2$$ errors against the mesh spacing on the `hex`
mesh.

![Figure 3: Convergence of the relative L2 errors on the skewHex
mesh](./images/cantileverPlateMindlin-convergence-skewHex.png)

Figure 3: Relative $$L_2$$ errors against the mesh spacing on the `skewHex`
mesh.

![Figure 4: Convergence of the relative L2 errors on the tri
mesh](./images/cantileverPlateMindlin-convergence-tri.png)

Figure 4: Relative $$L_2$$ errors against the mesh spacing on the `tri`
mesh.

| Mesh | `w` | `theta` | `Q` | `M` | Finest error of `w` |
|:---|:---:|:---:|:---:|:---:|---:|
| `hex` | 1.52 | 1.60 | 1.97 | 1.05 | 0.005% |
| `skewHex` | 1.58 | 1.64 | 1.67 | 1.06 | 0.006% |
| `tri` | 2.25 | 1.86 | 0.98 | 0.97 | 0.001% |

The deflection and the rotation converge on all three mesh types, with
successive orders that rise towards two on the quadrilateral meshes (1.39,
1.45 and 1.73 for `w` on the `hex` mesh). The moment field `M` is evaluated
from the gradient of the rotation at the cell centres and converges at first
order. Its largest error is the twisting moment in the row of cells along the
free edge: the twisting moment drops to zero at a free edge across a layer
whose width is of the order of the plate thickness (about $$h/\sqrt{10}$$),
and the one-sided gradient of the boundary cells resolves this layer only on
the finer meshes. The shear force `Q` is reconstructed from the edge shear
forces of each cell and converges at second order on the quadrilateral
meshes and at first order on the triangles.

As the plate becomes thinner the edge layer becomes narrower than the cells.
The deflection and the rotation still converge: at second order for $$h =
0.1$$ m and at first order for $$h = 0.01$$ m, with errors of `w` of 0.004%
and 0.06% on the finest `hex` mesh. The error of `M` stays at about 1% or
below on the quadrilateral meshes. The cell values of `Q` along the free edge
do not converge until the mesh resolves the layer: they hold the shear force
of the layer, which in the thin plate limit becomes the concentrated edge
shear force of the Kirchhoff-Love theory. On triangular meshes the shear
force of a thin plate is also inaccurate away from the free edge (by a few
percent for $$h = 0.1$$ m). The details are in the
[verification README](verification/README.md).

---

## References

I. Demirdžić, S. Muzaferija, M. Perić, Benchmark solutions of some structural
analysis problems using finite-volume method and multigrid acceleration,
International Journal for Numerical Methods in Engineering 40 (1997)
1893-1908.

B. Häggblad, K.-J. Bathe, Specifications of boundary conditions for
Reissner/Mindlin plate bending finite elements, International Journal for
Numerical Methods in Engineering 30 (1990) 981-1011 (the edge layer of the
Mindlin-Reissner plate).
