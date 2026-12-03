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
    Foam::mindlinFreeEdgeRotationFaPatchVectorField

Description
    Free edge condition for the rotation of the Mindlin plate.

    The bending moment and the twisting moment vanish on a free edge. The
    plate solver imposes this exactly, by leaving the moments on the edge out
    of the moment balance of the adjacent face; this condition supplies the
    edge value of theta, which enters the gradients. With the gradient of
    theta in the adjacent face, G, its normal gradient is

        dtheta/dn = -nu*(tr(G) - n & G & n)*n + (n & G - n*(n & G & n))

    The normal component follows from the zero bending moment,
    d(theta_n)/dn = -nu*d(theta_t)/ds. The tangential component is
    extrapolated from the face with its own normal gradient, and not set
    from the zero twisting moment: the twisting moment drops to zero in an
    edge layer about a third of the plate thickness wide, which the mesh
    does not resolve in general, and an edge value that follows it would
    halve the twisting moment in the faces along the edge.

    It is used together with mindlinFreeEdgeDisplacement for w on a free
    edge, or with a fixed value of w on a soft simply supported edge.

    An optional relaxationFactor (default 1) under-relaxes the gradient in
    the segregated solver; the block-coupled solver imposes the condition as
    rows of its linear system.

Author
    Ivan Batistic, FSB.

SourceFiles
    mindlinFreeEdgeRotationFaPatchVectorField.C

\*---------------------------------------------------------------------------*/

#ifndef mindlinFreeEdgeRotationFaPatchVectorField_H
#define mindlinFreeEdgeRotationFaPatchVectorField_H

#include "fixedGradientFaPatchField.H"
#include "areaFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
           Class mindlinFreeEdgeRotationFaPatchVectorField Declaration
\*---------------------------------------------------------------------------*/

class mindlinFreeEdgeRotationFaPatchVectorField
:
    public fixedGradientFaPatchField<vector>
{
    // Private data

        //- Relaxation factor
        const scalar relaxFac_;


public:

    //- Runtime type information
    TypeName("mindlinFreeEdgeRotation");


    // Constructors

        //- Construct from patch and internal field
        mindlinFreeEdgeRotationFaPatchVectorField
        (
            const faPatch&,
            const DimensionedField<vector, areaMesh>&
        );

        //- Construct from patch, internal field and dictionary
        mindlinFreeEdgeRotationFaPatchVectorField
        (
            const faPatch&,
            const DimensionedField<vector, areaMesh>&,
            const dictionary&
        );

        //- Construct by mapping given patch field onto a new patch
        mindlinFreeEdgeRotationFaPatchVectorField
        (
            const mindlinFreeEdgeRotationFaPatchVectorField&,
            const faPatch&,
            const DimensionedField<vector, areaMesh>&,
            const faPatchFieldMapper&
        );

#if (OPENFOAM >= 2606)
        //- No copy construct without an internal field
        mindlinFreeEdgeRotationFaPatchVectorField
        (
            const mindlinFreeEdgeRotationFaPatchVectorField&
        ) = delete;
#else
        //- Construct as copy
        mindlinFreeEdgeRotationFaPatchVectorField
        (
            const mindlinFreeEdgeRotationFaPatchVectorField&
        );

        //- Construct and return a clone
        virtual tmp<faPatchField<vector> > clone() const
        {
            return tmp<faPatchField<vector> >
            (
                new mindlinFreeEdgeRotationFaPatchVectorField(*this)
            );
        }
#endif

        //- Construct as copy setting internal field reference
        mindlinFreeEdgeRotationFaPatchVectorField
        (
            const mindlinFreeEdgeRotationFaPatchVectorField&,
            const DimensionedField<vector, areaMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<faPatchField<vector> > clone
        (
            const DimensionedField<vector, areaMesh>& iF
        ) const
        {
            return tmp<faPatchField<vector> >
            (
                new mindlinFreeEdgeRotationFaPatchVectorField(*this, iF)
            );
        }


    // Member functions

        // Evaluation functions

            //- Update the coefficients associated with the patch field
            virtual void updateCoeffs();


        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
