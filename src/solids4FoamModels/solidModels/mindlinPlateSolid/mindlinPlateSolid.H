/*---------------------------------------------------------------------------*\
License
    This file is part of solids4foam.

    solids4foam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    solids4foam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with solids4foam.  If not, see <http://www.gnu.org/licenses/>.

Class
    mindlinPlateSolid

Description
    Mindlin-Reissner (thick) plate solver on a finite area mesh.

    The unknowns are the transverse displacement w and the rotation vector
    theta of the plate normal, which lies in the plane of the plate. The shear
    strain is grad(w) + theta, so that theta = -grad(w) in the thin plate
    limit, as in the Kirchhoff plate solver, and

        shear force     Q = Gamma*(grad(w) + theta)
        bending moment  M = D*((1 - nu)*symm(grad(theta)) + nu*div(theta)*I)

    with the bending stiffness D = E*h^3/(12*(1 - nu^2)) and the shear
    stiffness Gamma = k*G*h, where k is the shear correction factor.

    The force and moment balances of each finite area face are discretised
    following Demirdzic and co-workers: the transverse force balance sums
    the shear forces on the edges of the face,

        sum_e Le*Q_n + p*S = rho*h*S*d2dt2(w)

    and the moment balance is taken about the face centre, so that the shear
    force enters through its lever arm on the edges rather than as a face
    centre value, which keeps w and theta coupled through compact edge
    differences,

        sum_e Le*(M & n) - sum_e Le*(r_e - r_P)*Q_n
      = rho*h^3/12*S*d2dt2(theta)

    The equations are solved either in a segregated manner, with outer
    corrector iterations, or, with "coupled yes;" in the solver dictionary,
    as one block-coupled sparse linear system that holds w and the two
    in-plane components of theta in every face and on every boundary edge,
    and is solved with PETSc (OpenFOAM.com builds with PETSc only, serial
    runs). Both approaches use the same discrete relations and converge to
    the same solution. Thin plates with free edges need many outer correctors
    and are better solved with the coupled approach.

    The rotation on an internal edge is interpolated linearly and, with
    "linkedInterpolation yes;" (the default), corrected with the jump of the
    rotation gradient across the edge, so that the shear strain on the edge
    is consistent with the compact difference of w. This reduces the error of
    thick plates and makes no difference in the thin plate limit.

    Edge conditions
    - Clamped edge: fixedValue for w and theta.
    - Symmetry edge: zeroGradient for w and slip for theta. The shear force
      and the twisting moment vanish on the edge, so only the bending part
      of the edge moment, n*(n & (M & n)), enters the moment balance.
    - Free edge: mindlinFreeEdgeDisplacement for w and
      mindlinFreeEdgeRotation for theta. The shear force and the moment
      vanish on the edge, so the edge is left out of the balances of its
      face; the two conditions only supply the edge values that the
      gradients need.

    The shear force field Q is reconstructed in each face from the edge
    shear forces, Q = sum_e Le*(r_e - r_P)*Q_n/S, and the moment field M
    from the gradient of theta at the face centres.

    With the coupled approach, PETSc options are read from the file given by
    the optional "optionsFile" entry (petscOptions by default) when it
    exists. The assembled matrix and right-hand side can be written with the
    options -mindlin_mat_view and -mindlin_rhs_view.

    Reference
    I. Demirdzic, S. Muzaferija, M. Peric, Benchmark solutions of some
    structural analysis problems using finite-volume method and multigrid
    acceleration, International Journal for Numerical Methods in
    Engineering 40 (1997) 1893-1908.

Author
    Philip Cardiff, UCD.
    Seevani Bali, UCD.
    Ivan Batistic, FSB.

SourceFiles
    mindlinPlateSolid.C
    mindlinPlateSolidTemplates.C

\*---------------------------------------------------------------------------*/

#ifndef mindlinPlateSolid_H
#define mindlinPlateSolid_H

#include "solidModel.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "pointFields.H"
#include "uniformDimensionedFields.H"
#include "areaFields.H"
#include "edgeFields.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace solidModels
{

/*---------------------------------------------------------------------------*\
                        Class mindlinPlateSolid Declaration
\*---------------------------------------------------------------------------*/

class mindlinPlateSolid
:
    public solidModel
{
    // Private data

        //- Finite Area mesh
        faMesh aMesh_;

        //- Transverse displacement
        //  displacement prependicular to the plane of the plate
        areaScalarField w_;

        //- Transverse displacement volume field for visualisation
        volScalarField wVf_;

        //- Rotation of the plate normal, a vector in the plane of the plate
        areaVectorField theta_;

        //- Rotation volume field for visualisation
        volVectorField thetaVf_;

        //- Net pressure field on the plate (perpendicular to the plate normal)
        areaScalarField p_;

        //- Net pressure field on the plate volume field
        volScalarField pVf_;

        //- Gradient of the transverse displacement
        areaVectorField gradW_;

        //- Gradient of the rotation
        areaTensorField gradTheta_;

        //- Shear force per unit length
        areaVectorField Q_;

        //- Bending and twisting moments per unit length
        areaSymmTensorField M_;

        //- Plate density
        dimensionedScalar rho_;

        //- Plate Young's modulus
        dimensionedScalar E_;

        //- Plate Poisson's ratio
        dimensionedScalar nu_;

        //- Plate thickness
        const dimensionedScalar h_;

        //- Shear correction factor
        const scalar shearCorrectionFactor_;

        //- Plate bending stiffness
        dimensionedScalar bendingStiffness_;

        //- Plate shear stiffness
        dimensionedScalar shearStiffness_;

        //- Solve the w and theta equations as one block-coupled linear system
        //  with PETSc instead of the segregated corrector loop
        const Switch coupled_;

        //- Correct the rotation interpolated to the edges in the shear
        //  force with the change of its gradient across the edge, so that
        //  it is consistent with the compact difference of w
        const Switch linkedInterpolation_;

        //- areaPatch index
        //  This is the patch on the fvMesh mesh that corresponds to the
        //  areaMesh
        //  Note: it is assumed that this is one patch
        mutable label areaPatchID_;

        //- areaShadowPatch index
        //  This is the patch on the fvMesh mesh that is directly opposite from
        //  the areaPatch
        //  Note: it is assumed that the fvMesh is one cell thick from the
        //  areaPatch to the areaShadowPatch
        mutable label areaShadowPatchID_;


    // Private Member Functions

        //- Check if the w and theta equations are converged
        bool converged
        (
            const int iCorr,
            const SolverPerformance<scalar>& solverPerfw,
            const SolverPerformance<vector>& solverPerfTheta,
            const areaScalarField& w,
            const areaVectorField& theta
        );

        //- Unit edge normal in the plane of the plate, from the owner to
        //  the neighbour face and outwards on the boundary
        tmp<edgeVectorField> edgeNormal() const;

        //- Normal component of the rotation on the edges, as it enters
        //  the shear force
        tmp<edgeScalarField> edgeRotation
        (
            const edgeVectorField& nf
        ) const;

        //- Normal component of the shear force on the edges
        tmp<edgeScalarField> edgeShearForce
        (
            const edgeVectorField& nf
        ) const;

        //- Moment vector M & n on the edges, with the normal derivative of
        //  theta taken from the compact difference across the edge and its
        //  derivatives along the edge from the interpolated face gradients
        tmp<edgeVectorField> edgeMoment
        (
            const edgeVectorField& nf
        ) const;

        //- Sum over the edges of each face of an edge flux, counted outwards
        template<class Type>
        tmp<Field<Type>> edgeSum
        (
            const GeometricField<Type, faePatchField, edgeMesh>& flux
        ) const;

        //- Sum over the edges of each face of the lever arm from the face
        //  centre to the edge centre times a scalar edge flux, counted
        //  outwards
        tmp<vectorField> edgeLeverSum
        (
            const edgeScalarField& flux
        ) const;

        //- Update the gradients, the shear force and the moments from w and
        //  theta
        void updateForcesAndMoments();

        //- Solve the w and theta equations in a segregated manner
        void solveSegregated();

        //- Solve the w and theta equations, with their edge conditions, as
        //  one block-coupled linear system using PETSc
        void solveCoupled();

        //- Return a reference to the areaPatch
        const fvPatch& areaPatch() const;

        //- Return a reference to the areaShadowPatch
        const fvPatch& areaShadowPatch() const;

        //- Calculate and set areaPatchID and shadowPatchID
        void calcAreaPatches() const;

        //- Map an area geometric field to a volume geometric field, where we
        //  assume the volume mesh to be one layer thick i.e. there is a
        //  one-to-one relationship between the number of area faces to the
        //  number of volume cells
        template<class Type>
        void mapAreaFieldToSingleLayerVolumeField
        (
            const GeometricField<Type, faPatchField, areaMesh>& af,
            GeometricField<Type, fvPatchField, volMesh>& vf
        ) const;

        //- Disallow default bitwise copy construct
        mindlinPlateSolid(const mindlinPlateSolid&);

        //- Disallow default bitwise assignment
        void operator=(const mindlinPlateSolid&);


protected:

    // Protected member functions

        //- Return nonlinear geometry enumerator
        virtual nonLinearGeometry::nonLinearType nonLinGeom() const
        {
            return nonLinearGeometry::LINEAR_GEOMETRY;
        }


public:

    //- Runtime type information
    TypeName("mindlinPlate");

    // Constructors

        //- Construct from components
        mindlinPlateSolid
        (
            Time& runTime,
            const word& region = dynamicFvMesh::defaultRegion
        );

    // Destructor

        virtual ~mindlinPlateSolid()
        {}


    // Member Functions

        // Access

            //- Each solidModel must indicate whether D or DD is the primary
            //  solution variable
            virtual volVectorField& solutionD()
            {
                notImplemented(type());

                // Keep compiler happy
                return D();
            }

            //- Plate bending stiffness
            const dimensionedScalar& bendingStiffness() const
            {
                return bendingStiffness_;
            }

            //- Plate shear stiffness
            const dimensionedScalar& shearStiffness() const
            {
                return shearStiffness_;
            }

            //- Plate Poisson's ratio
            const dimensionedScalar& nu() const
            {
                return nu_;
            }


        // Edit

            //- Evolve the solid solver and solve the mathematical model
            virtual bool evolve();

            //- Traction boundary surface normal gradient
            virtual tmp<vectorField> tractionBoundarySnGrad
            (
                const vectorField& traction,
                const scalarField& pressure,
                const fvPatch& patch
            ) const;

            //- Set traction at specified patch
            virtual void setTraction
            (
                const label interfaceI,
                const label patchID,
                const vectorField& faceZoneTraction
            );

            //- Write fields
            virtual void writeFields(const Time& runTime);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solidModel

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
#   include "mindlinPlateSolidTemplates.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
