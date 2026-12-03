---
sort: 17
---

# mindlinPlateSolid

This page documents the Mindlin-Reissner (thick) plate solid model. The
runtime type is:

```text
mindlinPlate
```

Like [`kirchhoffPlateSolid`](../kirchhoffPlateSolid/README.md), this model
does not discretise a three-dimensional continuum. It solves the
Mindlin-Reissner plate equations on a **finite area** mesh for the transverse
deflection `w` and the rotation of the plate normal `theta`, a vector in the
plane of the plate, and so accounts for the transverse shear deformation of
moderately thick plates. The discretisation follows Demirdžić, Muzaferija and
Perić (1997).

```warning
This model requires a **finite area** mesh and OpenFOAM.com **v2412 or newer**;
it is not available with OpenFOAM.org and foam-extend. The block-coupled
solution algorithm also requires solids4foam to be compiled with PETSc and
runs in serial.
```

---

## User Guide

### What this model solves

The shear strain is `grad(w) + theta`, so that `theta = -grad(w)` in the thin
plate limit, the convention of the Kirchhoff plate model. The shear force and
the moment per unit length are

```text
Q = Gamma*(grad(w) + theta)
M = D*((1 - nu)*symm(grad(theta)) + nu*div(theta)*I)
```

with the bending stiffness and the shear stiffness

```text
D     = E*h^3/(12*(1 - nu^2))
Gamma = k*G*h
```

where `h` is the plate thickness, `G` the shear modulus and `k` the shear
correction factor. The transverse force balance and the moment balance of
each finite area face are

```text
sum_e Le*Q_n + p*S = rho*h*S*d2dt2(w)
sum_e Le*(M & n) - sum_e Le*(r_e - r_P)*Q_n = rho*h^3/12*S*d2dt2(theta)
```

where the sums run over the edges of the face, `Le` is the edge length, `S`
the face area and `Q_n = Gamma*(snGrad(w) + n & theta_e)` the shear force on
the edge. The moment balance is taken about the face centre, so the shear
force enters through its lever arm on the edges; `w` and `theta` are then
coupled through compact differences across the edges and the discretisation
does not lock for thin plates.

### Restrictions

The constructor enforces:

- exactly **one** material;
- the mechanical law must be `linearElastic`, from which `rho`, `E` and `nu`
  are read once at construction.

Beyond that:

- `tractionBoundarySnGrad()` is `notImplemented`, so ordinary solid traction
  boundary conditions cannot be used;
- the stress field `sigma` is never calculated and is not written;
- the volume mesh must be exactly one cell thick, with two opposite patches of
  equal face count. The constructor locates the finite-area patch and its
  shadow patch automatically, and aborts if the mesh does not satisfy this.

### Supported solution algorithms

Two algorithms solve the same discrete equations and give the same solution:

- **Segregated** (`coupled no;`, the default): the `w` and `theta` equations
  are solved one after the other inside an outer corrector loop. The number
  of correctors grows as the plate becomes thinner, and thin plates with free
  edges may not converge within a practical number of correctors.
- **Block-coupled** (`coupled yes;`): `w` and the two in-plane components of
  `theta`, in every face and on every boundary edge, are assembled with the
  edge conditions into one sparse linear system, which is solved with PETSc
  (a direct solve with MUMPS by default). The non-orthogonal corrections are
  part of the matrix, so a static solution takes one solve on any mesh.

The coupled algorithm assembles the discretisation that the shipped tutorials
select in `faSchemes`: least-squares gradients, linear interpolation,
corrected normal gradients and the Euler scheme for the second time
derivative. Its matrix does not depend on `faSchemes`, so the two algorithms
agree only with these schemes.

### Model options

| Entry | Default | Description |
| --- | --- | --- |
| `plateThickness` | required | Plate thickness `h`, `[0 1 0 0 0 0 0]` |
| `shearCorrectionFactor` | `5/6` | Shear correction factor `k` |
| `coupled` | `no` | Block-coupled solve with PETSc |
| `linkedInterpolation` | `yes` | Consistent edge shear strain, see below |
| `optionsFile` | `petscOptions` | PETSc options file, read if it exists |

With `linkedInterpolation yes;` the rotation interpolated to an internal edge
is corrected with the jump of the rotation gradient across the edge, which
makes the shear strain on the edge consistent with the compact difference of
`w`. This lowers the error for thick plates and makes no difference in the
thin plate limit.

The relevant inherited `solidModel` entries, used by the segregated
algorithm, are:

| Entry | Default | Relevance |
| --- | --- | --- |
| `nCorrectors` | `10000` | Maximum number of outer correctors |
| `solutionTolerance` | `1e-06` | Primary tolerance, `w` and `theta` |
| `alternativeTolerance` | `1e-07` | Secondary convergence tolerance |
| `infoFrequency` | `100` | Frequency for solver progress output |

Tight tolerances are usual here; the shipped tutorials use `1e-8` and `1e-10`.

With the coupled algorithm, the assembled matrix and right-hand side can be
written with the PETSc options `-mindlin_mat_view` and `-mindlin_rhs_view`
in the options file.

### Required input files

- `0/finite-area/w`, `0/finite-area/theta` and `0/finite-area/p`, all
  `MUST_READ`;
- `0/finite-area/D`, normally `calculated`, since it is mapped from `w`;
- `system/finite-area/faMeshDefinition`, `faSchemes` and `faSolution`;
- `constant/solidProperties`;
- `constant/mechanicalProperties`, selecting a single `linearElastic` law;
- `constant/g` and `constant/dynamicMeshDict`.

The finite-area mesh is generated with `makeFaMesh` before running
`solids4Foam`.

### Recommended dictionary setup

Minimal example for `constant/solidProperties`:

```text
solidModel     mindlinPlate;

mindlinPlateCoeffs
{
    plateThickness       plateThickness [0 1 0 0 0 0 0] 1;
    shearCorrectionFactor 0.8333333333;
    coupled              no;

    nCorrectors          50000;
    solutionTolerance    1e-8;
    alternativeTolerance 1e-10;
}
```

A zero density in `constant/mechanicalProperties` gives the static solution
in one time step.

### Boundary conditions

The boundary conditions are finite-area patch fields on `w` and `theta`. Two
are provided by this model:

| Patch type | Field | Purpose |
| --- | --- | --- |
| `mindlinFreeEdgeDisplacement` | `w` | Edge without shear force |
| `mindlinFreeEdgeRotation` | `theta` | Edge without moment |

The edge types are combinations of these and the standard conditions:

| Edge | `w` | `theta` |
| --- | --- | --- |
| Clamped | `fixedValue` | `fixedValue` |
| Free | `mindlinFreeEdgeDisplacement` | `mindlinFreeEdgeRotation` |
| Symmetry | `zeroGradient` | `slip` |
| Simply supported (soft) | `fixedValue` | `mindlinFreeEdgeRotation` |

A free edge of a Mindlin-Reissner plate carries no shear force, no bending
moment and no twisting moment. The solver leaves an edge with a free edge
condition out of the corresponding balance of its face, which imposes the
zero fluxes exactly; the two conditions only supply the edge values that the
gradients need. On `slip` edges the solver keeps only the bending part of the
edge moment, because the twisting moment vanishes on a symmetry line. The
soft simple support fixes `w` and leaves both moments free; a hard simple
support, which also fixes the tangential rotation, is not provided.

The transverse pressure `p` is normally `zeroGradient` on all edges, with its
internal field setting the load.

### Field glossary

Finite-area fields, on the surface mesh:

- `w`: transverse deflection; primary unknown.
- `theta`: rotation of the plate normal; primary unknown.
- `p`: net transverse pressure load.
- `Q`: shear force per unit length, reconstructed in each face from the edge
  shear forces.
- `M`: bending and twisting moments per unit length (symmetric tensor), from
  the gradient of `theta` at the face centres.

Volume fields, mapped from the above onto the single-layer volume mesh so that
ordinary post-processing tools can read them:

- `wVf`, `thetaVf`, `pVf`: the mapped counterparts.
- `D`: displacement, mapped from `w*faceAreaNormals`, i.e. the deflection
  applied along the plate normal.
- `pointD`, `pointDD`, `DD`, `U`: derived from `D` as usual.

### Accuracy

Measured against an exact solution with a clamped, a free and two symmetry
edges (`cantileverPlateMindlin`), `w` and `theta` converge at an order of 1.5
to 2 on uniform, skewed and triangular meshes, and `M` at first order. For
plates much thinner than the mesh spacing, the cells along a free edge hold
the shear force of the unresolved edge layer, so the cell values of `Q`
there do not converge until the mesh resolves the layer, and on triangular
meshes the shear force of thin plates is inaccurate elsewhere too. See the
verification study of that tutorial.

---

## Developer Notes

### Class role

`mindlinPlateSolid` inherits from `solidModel` and holds a `faMesh` (`aMesh_`)
built from the volume mesh. It satisfies the `solidModel` interface by
mapping its finite-area solution onto the volume fields the rest of
solids4foam expects.

- `nonLinGeom()` returns `LINEAR_GEOMETRY`;
- the primary unknowns are `w_` and `theta_`, not `D`;
- `D` is an output, reconstructed from `w`.

### Edge quantities

Both algorithms use the same edge relations, which the segregated algorithm
evaluates through these private functions:

- `edgeRotation()`: the normal component of the rotation interpolated to the
  edges, with the linked-interpolation correction on internal edges;
- `edgeShearForce()`: `Gamma*(lnGrad(w) + edgeRotation)`;
- `edgeMoment()`: the moment vector `M & n` on the edges. The normal
  derivative of `theta` is the compact difference across the edge and the
  tangential derivatives come from the interpolated least-squares gradients.
  It is zero on `mindlinFreeEdgeRotation` patches and reduced to its bending
  part on `slip` patches;
- `edgeSum()` and `edgeLeverSum()`: the sums of an edge flux over the edges of
  each face, without and with the lever arm `r_e - r_P`.

### `solveSegregated()`

Each corrector solves `fam::laplacian(Gamma, w)` with the rotation part of the
shear force as an explicit source, then
`fam::laplacian(D, theta) - fam::Sp(Gamma, theta)` with the remainder of the
edge moments and the lever-arm sum of the shear forces as explicit sources.
The implicit terms are surpluses that are removed explicitly, so the converged
solution satisfies the two balances given above.

### `solveCoupled()`

The unknowns are `w` and the components of `theta` along two in-plane basis
vectors, in every face and on every boundary edge. The edge relations are
assembled as stencils: the least-squares gradient stencils come from
`leastSquaresFaVectors`, and the non-orthogonal correction of the normal
gradients uses `correctionVectors()` and the interpolation weights, so the
matrix contains the complete discretisation. Each boundary edge has one row
per unknown that states its edge condition. The solution is written back to
the fields, including the gradients of `fixedGradient` patch fields, so that
later evaluations of the patch fields return the coupled solution.

The true residual of the linear solve is checked after the solve; a relative
residual above `1e-4` is a fatal error, because an LU factorisation without
pivoting can be inaccurate for this system.

### Extension points

- a hard simple support (tangential rotation fixed, bending moment free)
  needs a new patch field for `theta` and its row in `solveCoupled()`;
- new edge conditions need a branch in the boundary rows of `solveCoupled()`,
  which aborts for patch field types it does not know;
- the coupled algorithm is serial; a parallel version needs a distributed
  matrix and the processor edges in the stencils;
- `tractionBoundarySnGrad()`, currently `notImplemented`.

---

## Tutorials

Cases that select `mindlinPlate`:

- `solids/beamsPlatesShells/squarePlateMindlin`: a clamped thick square plate
  under uniform pressure, compared with reference values for thick and thin
  plates.
- `solids/beamsPlatesShells/cantileverPlateMindlin`: a plate with a clamped,
  a free and two symmetry edges, with an exact solution and a convergence
  study on uniform, skewed and triangular meshes.
- `solids/beamsPlatesShells/cantileverPlateMindlinFreeEdges`: a thin
  cantilever plate with three free edges, solved with the coupled algorithm
  and compared with a Kirchhoff-Love reference solution.

## Reference

I. Demirdžić, S. Muzaferija, M. Perić, Benchmark solutions of some structural
analysis problems using finite-volume method and multigrid acceleration,
International Journal for Numerical Methods in Engineering 40 (1997)
1893-1908.
