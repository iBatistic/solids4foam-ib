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
    Foam::mindlinFreeEdgeDisplacementFaPatchScalarField

Description
    Free edge condition for the transverse displacement of the Mindlin plate.

    The shear force vanishes on a free edge, Q_n = Gamma*(dw/dn + n & theta)
    = 0, so the normal gradient of w is set to -n & theta, with theta on the
    edge, and the plate solver leaves the edge out of the balances of the
    adjacent face. It is used together with mindlinFreeEdgeRotation for
    theta.

    An optional relaxationFactor (default 1) under-relaxes the gradient in
    the segregated solver; the block-coupled solver imposes the condition as
    a row of its linear system.

Author
    Ivan Batistic, FSB.

SourceFiles
    mindlinFreeEdgeDisplacementFaPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef mindlinFreeEdgeDisplacementFaPatchScalarField_H
#define mindlinFreeEdgeDisplacementFaPatchScalarField_H

#include "fixedGradientFaPatchField.H"
#include "areaFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
           Class mindlinFreeEdgeDisplacementFaPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class mindlinFreeEdgeDisplacementFaPatchScalarField
:
    public fixedGradientFaPatchField<scalar>
{
    // Private data

        //- Relaxation factor
        const scalar relaxFac_;


public:

    //- Runtime type information
    TypeName("mindlinFreeEdgeDisplacement");


    // Constructors

        //- Construct from patch and internal field
        mindlinFreeEdgeDisplacementFaPatchScalarField
        (
            const faPatch&,
            const DimensionedField<scalar, areaMesh>&
        );

        //- Construct from patch, internal field and dictionary
        mindlinFreeEdgeDisplacementFaPatchScalarField
        (
            const faPatch&,
            const DimensionedField<scalar, areaMesh>&,
            const dictionary&
        );

        //- Construct by mapping given patch field onto a new patch
        mindlinFreeEdgeDisplacementFaPatchScalarField
        (
            const mindlinFreeEdgeDisplacementFaPatchScalarField&,
            const faPatch&,
            const DimensionedField<scalar, areaMesh>&,
            const faPatchFieldMapper&
        );

#if (OPENFOAM >= 2606)
        //- No copy construct without an internal field
        mindlinFreeEdgeDisplacementFaPatchScalarField
        (
            const mindlinFreeEdgeDisplacementFaPatchScalarField&
        ) = delete;
#else
        //- Construct as copy
        mindlinFreeEdgeDisplacementFaPatchScalarField
        (
            const mindlinFreeEdgeDisplacementFaPatchScalarField&
        );

        //- Construct and return a clone
        virtual tmp<faPatchField<scalar> > clone() const
        {
            return tmp<faPatchField<scalar> >
            (
                new mindlinFreeEdgeDisplacementFaPatchScalarField(*this)
            );
        }
#endif

        //- Construct as copy setting internal field reference
        mindlinFreeEdgeDisplacementFaPatchScalarField
        (
            const mindlinFreeEdgeDisplacementFaPatchScalarField&,
            const DimensionedField<scalar, areaMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<faPatchField<scalar> > clone
        (
            const DimensionedField<scalar, areaMesh>& iF
        ) const
        {
            return tmp<faPatchField<scalar> >
            (
                new mindlinFreeEdgeDisplacementFaPatchScalarField(*this, iF)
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
