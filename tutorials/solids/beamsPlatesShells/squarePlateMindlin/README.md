---
sort: 2
---

# Thick square plate with transverse pressure: `squarePlateMindlin`

---

Prepared by Ivan Batistić, Seevani Bali and Philip Cardiff

---

## Tutorial Aims

- Demonstrate the finite area Mindlin-Reissner plate model `mindlinPlate`,
  which accounts for the transverse shear deformation of moderately thick
  plates;
- Show the two solution algorithms of the model, segregated and
  block-coupled, which give the same solution;
- Show that the model reproduces the Kirchhoff-Love solution as the plate
  becomes thin (no shear locking).

---

## Mindlin-Reissner Plate Formulation

In the Mindlin-Reissner theory the plate normal stays straight but not
necessarily normal to the deformed mid-surface. The unknowns are the
transverse displacement $$w$$ and the rotation of the normal
$$\boldsymbol{\theta}$$, a vector in the plane of the plate. The sign of the
rotation follows the Kirchhoff plate solver (see the
[`squarePlate`](../squarePlate/README.md) tutorial), so that
$$\boldsymbol{\theta} = -\nabla w$$ in the thin plate limit. The shear force
and the moment per unit length are

$$
\boldsymbol{Q} = \Gamma \left( \nabla w + \boldsymbol{\theta} \right),
\qquad
\boldsymbol{M} = D \left[ \frac{1 - \nu}{2} \left( \nabla \boldsymbol{\theta}
+ \nabla \boldsymbol{\theta}^T \right)
+ \nu \left( \nabla \cdot \boldsymbol{\theta} \right) \boldsymbol{I} \right],
$$

with the bending stiffness $$D = E h^3/[12 (1 - \nu^2)]$$ and the shear
stiffness $$\Gamma = \kappa G h$$, where $$\kappa$$ is the shear correction
factor (5/6 by default) and $$G$$ the shear modulus. The transverse force
balance and the moment balance are

$$
\rho h \frac{\partial^2 w}{\partial t^2} = \nabla \cdot \boldsymbol{Q} + p,
\qquad
\frac{\rho h^3}{12} \frac{\partial^2 \boldsymbol{\theta}}{\partial t^2}
= \nabla \cdot \boldsymbol{M} - \boldsymbol{Q}.
$$

The two balances are discretised over each finite area face following
Demirdžić et al. [1]. The force balance sums the shear forces on the edges
of the face, and the moment balance is taken about the face centre, so that
the shear force enters through its lever arm on the edges instead of as a
face centre value:

$$
\sum_e L_e Q_n + p S = \rho h S \frac{\partial^2 w}{\partial t^2},
\qquad
\sum_e L_e\, \boldsymbol{M} \cdot \boldsymbol{n}
- \sum_e L_e \left( \boldsymbol{r}_e - \boldsymbol{r}_P \right) Q_n
= \frac{\rho h^3}{12} S \frac{\partial^2 \boldsymbol{\theta}}{\partial t^2},
$$

where $$L_e$$ is the edge length, $$S$$ the face area and $$Q_n = \Gamma
(\partial w/\partial n + \boldsymbol{n} \cdot \boldsymbol{\theta}_e)$$ the
shear force on the edge. Both $$w$$ and $$\boldsymbol{\theta}$$ are then
coupled through compact differences across the edges, and the discretisation
does not lock as the plate becomes thin.

---

## Case Overview

The plate is the $$a \times a \times h = 10$$ m $$\times~10$$ m $$\times~1$$ m
plate of the `squarePlate` tutorial with ten times its thickness (a
thickness-to-span ratio of 0.1), loaded by a uniform pressure $$p = 1000$$
Pa. The Young's modulus is $$E = 200$$ GPa and the Poisson's ratio $$\nu =
0.3$$. All four edges are clamped: `fixedValue` (zero) for both `w` and
`theta` in `0/finite-area`. The density is zero, so the single time step
gives the static solution. The mesh has $$50 \times 50$$ faces.

The model is selected in `constant/solidProperties`:

```c++
solidModel     mindlinPlate;

mindlinPlateCoeffs
{
    plateThickness    plateThickness [ 0 1 0 0 0 0 0 ] 1;
    shearCorrectionFactor 0.8333333333;
    coupled           no;
    nCorrectors       50000;
    solutionTolerance 1e-8;
}
```

With `coupled no;` the `w` and `theta` equations are solved one after the
other inside a corrector loop. With `coupled yes;` the two equations and
their edge conditions are assembled into one linear system, with $$w$$ and
the two components of $$\boldsymbol{\theta}$$ as unknowns in every face and on
every boundary edge, which is solved with PETSc (a direct solve with MUMPS by
default). The coupled approach requires solids4foam to be compiled with PETSc
and runs in serial.

---

## Running the Case

The tutorial case is located at
`solids4foam/tutorials/solids/beamsPlatesShells/squarePlateMindlin`. The case
can be run using the included `Allrun` script, i.e. `> ./Allrun`. The script
creates the mesh using `blockMesh`, creates the finite area mesh using
`makeFaMesh` and runs the case with the `solids4Foam` solver. The case runs
with OpenFOAM.com v2412 or newer and takes about a second.

---

## Expected Results

The largest deflection is $$8.216 \times 10^{-7}$$ m at the centre of the
plate (Figure 1), which is $$\bar{w} = 100\, w D/(p a^4) = 0.1505$$ in the
usual non-dimensional form. The segregated algorithm converges in 155
correctors; the coupled algorithm gives the same value to nine figures in one
solve.

![Figure 1: Deflection of the clamped thick
plate](./images/squarePlateMindlin-deflection.png)

Figure 1: Deflection of the clamped thick plate (the deformation is scaled).

The table below gives the non-dimensional central deflection for three
thicknesses (set `plateThickness` in `constant/solidProperties`), computed
with the coupled algorithm:

| $$h/a$$ | $$50 \times 50$$ faces | $$200 \times 200$$ faces |
|:---:|:---:|:---:|
| 0.1 | 0.15048 | 0.15046 |
| 0.01 | 0.12684 | 0.12679 |
| 0.001 | 0.12659 | 0.12654 |

For the thinnest plate the deflection agrees with the Kirchhoff-Love value
of 0.1265 [2], so the discretisation does not suffer from shear locking. For
$$h/a = 0.1$$ the reference value tabulated in [3] is 0.1499, whereas the
finest meshes of the plate element of [3] give 0.1504 to 0.1505, in agreement
with the mesh-converged value of 0.1505 of the present model.

```note
The segregated algorithm needs more correctors as the plate becomes thinner:
155 for $$h/a = 0.1$$ and about 11000 for $$h/a = 0.01$$ on this mesh. Thin
plates are better solved with `coupled yes;`.
```

---

## References

[1] I. Demirdžić, S. Muzaferija, M. Perić, Benchmark solutions of some
structural analysis problems using finite-volume method and multigrid
acceleration, International Journal for Numerical Methods in Engineering 40
(1997) 1893-1908.

[2] S. Timoshenko, S. Woinowsky-Krieger, Theory of plates and shells,
McGraw-Hill, 1959.

[3] J. Videla, S. Natarajan, S. P. A. Bordas, A new locking-free polygonal
plate element for thin and thick plates based on Reissner-Mindlin plate
theory and assumed shear strain fields, arXiv:1810.08900, 2018.
