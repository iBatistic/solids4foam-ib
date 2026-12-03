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

\*---------------------------------------------------------------------------*/

#ifdef OPENFOAM_COM

#include "mindlinFreeEdgeDisplacementFaPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::mindlinFreeEdgeDisplacementFaPatchScalarField::
mindlinFreeEdgeDisplacementFaPatchScalarField
(
    const faPatch& p,
    const DimensionedField<scalar, areaMesh>& iF
)
:
    fixedGradientFaPatchField<scalar>(p, iF),
    relaxFac_(1.0)
{}


Foam::mindlinFreeEdgeDisplacementFaPatchScalarField::
mindlinFreeEdgeDisplacementFaPatchScalarField
(
    const faPatch& p,
    const DimensionedField<scalar, areaMesh>& iF,
    const dictionary& dict
)
:
    fixedGradientFaPatchField<scalar>(p, iF),
    relaxFac_(dict.lookupOrDefault<scalar>("relaxationFactor", 1.0))

{
   if (dict.found("value"))
   {
       faPatchField<scalar>::operator==(Field<scalar>("value", dict, p.size()));
   }
   else
   {
       faPatchField<scalar>::operator==(0.0);
   }

   gradient() = 0.0;
}


Foam::mindlinFreeEdgeDisplacementFaPatchScalarField::
mindlinFreeEdgeDisplacementFaPatchScalarField
(
    const mindlinFreeEdgeDisplacementFaPatchScalarField& ptf,
    const faPatch& p,
    const DimensionedField<scalar, areaMesh>& iF,
    const faPatchFieldMapper& mapper
)
:
    fixedGradientFaPatchField<scalar>(ptf, p, iF, mapper),
    relaxFac_(ptf.relaxFac_)
{}


#if (OPENFOAM < 2606)
Foam::mindlinFreeEdgeDisplacementFaPatchScalarField::
mindlinFreeEdgeDisplacementFaPatchScalarField
(
    const mindlinFreeEdgeDisplacementFaPatchScalarField& ptf
)
:
    fixedGradientFaPatchField<scalar>(ptf),
    relaxFac_(ptf.relaxFac_)
{}
#endif


Foam::mindlinFreeEdgeDisplacementFaPatchScalarField::
mindlinFreeEdgeDisplacementFaPatchScalarField
(
    const mindlinFreeEdgeDisplacementFaPatchScalarField& ptf,
    const DimensionedField<scalar, areaMesh>& iF
)
:
    fixedGradientFaPatchField<scalar>(ptf, iF),
    relaxFac_(ptf.relaxFac_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::mindlinFreeEdgeDisplacementFaPatchScalarField::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    // Lookup the rotation on the edge
    const faPatchField<vector>& theta =
        patch().lookupPatchField<areaVectorField, vector>("theta");

    const vectorField n(patch().edgeNormals());

    // Zero shear force: dw/dn = -n & theta
    gradient() = relaxFac_*(-(n & theta)) + (1.0 - relaxFac_)*gradient();

    fixedGradientFaPatchField<scalar>::updateCoeffs();
}


void Foam::mindlinFreeEdgeDisplacementFaPatchScalarField::write
(
    Ostream& os
) const
{
    faPatchField<scalar>::write(os);

    os.writeKeyword("relaxationFactor")
        << relaxFac_ << token::END_STATEMENT << endl;

    writeEntry("value", os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makeFaPatchTypeField
    (
        faPatchScalarField,
        mindlinFreeEdgeDisplacementFaPatchScalarField
    );
}

#endif // OPENFOAM_COM

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
