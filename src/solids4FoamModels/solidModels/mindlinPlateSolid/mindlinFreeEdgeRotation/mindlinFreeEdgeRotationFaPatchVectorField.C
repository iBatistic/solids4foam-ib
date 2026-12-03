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

#include "mindlinFreeEdgeRotationFaPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "mindlinPlateSolid.H"
#include "lookupSolidModel.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::mindlinFreeEdgeRotationFaPatchVectorField::
mindlinFreeEdgeRotationFaPatchVectorField
(
    const faPatch& p,
    const DimensionedField<vector, areaMesh>& iF
)
:
    fixedGradientFaPatchField<vector>(p, iF),
    relaxFac_(1.0)
{}


Foam::mindlinFreeEdgeRotationFaPatchVectorField::
mindlinFreeEdgeRotationFaPatchVectorField
(
    const faPatch& p,
    const DimensionedField<vector, areaMesh>& iF,
    const dictionary& dict
)
:
    fixedGradientFaPatchField<vector>(p, iF),
    relaxFac_(dict.lookupOrDefault<scalar>("relaxationFactor", 1.0))

{
   if (dict.found("value"))
   {
       faPatchField<vector>::operator==(Field<vector>("value", dict, p.size()));
   }
   else
   {
       faPatchField<vector>::operator==(vector::zero);
   }

   gradient() = vector::zero;
}


Foam::mindlinFreeEdgeRotationFaPatchVectorField::
mindlinFreeEdgeRotationFaPatchVectorField
(
    const mindlinFreeEdgeRotationFaPatchVectorField& ptf,
    const faPatch& p,
    const DimensionedField<vector, areaMesh>& iF,
    const faPatchFieldMapper& mapper
)
:
    fixedGradientFaPatchField<vector>(ptf, p, iF, mapper),
    relaxFac_(ptf.relaxFac_)
{}


#if (OPENFOAM < 2606)
Foam::mindlinFreeEdgeRotationFaPatchVectorField::
mindlinFreeEdgeRotationFaPatchVectorField
(
    const mindlinFreeEdgeRotationFaPatchVectorField& ptf
)
:
    fixedGradientFaPatchField<vector>(ptf),
    relaxFac_(ptf.relaxFac_)
{}
#endif


Foam::mindlinFreeEdgeRotationFaPatchVectorField::
mindlinFreeEdgeRotationFaPatchVectorField
(
    const mindlinFreeEdgeRotationFaPatchVectorField& ptf,
    const DimensionedField<vector, areaMesh>& iF
)
:
    fixedGradientFaPatchField<vector>(ptf, iF),
    relaxFac_(ptf.relaxFac_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::mindlinFreeEdgeRotationFaPatchVectorField::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    // Lookup the gradient of rotation in the adjacent faces
    const tensorField G
    (
        patch().lookupPatchField<areaTensorField, tensor>("grad(theta)")
       .patchInternalField()
    );

    // Lookup the Poisson's ratio from the plate solver
    const fvMesh& vmesh =
        refCast<const fvMesh>(patch().boundaryMesh().mesh().mesh());
    const scalar nu =
        refCast<const solidModels::mindlinPlateSolid>
        (
            lookupSolidModel(vmesh)
        ).nu().value();

    const vectorField n(patch().edgeNormals());
    const scalarField nGn(n & (G & n));

    // Normal component from the zero bending moment and tangential
    // component extrapolated from the adjacent face
    const vectorField newGradient
    (
       -nu*(tr(G) - nGn)*n + ((n & G) - nGn*n)
    );

    gradient() = relaxFac_*newGradient + (1.0 - relaxFac_)*gradient();

    fixedGradientFaPatchField<vector>::updateCoeffs();
}


void Foam::mindlinFreeEdgeRotationFaPatchVectorField::write
(
    Ostream& os
) const
{
    faPatchField<vector>::write(os);

    os.writeKeyword("relaxationFactor")
        << relaxFac_ << token::END_STATEMENT << endl;

    writeEntry("value", os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makeFaPatchTypeField
    (
        faPatchVectorField,
        mindlinFreeEdgeRotationFaPatchVectorField
    );
}

#endif // OPENFOAM_COM

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
