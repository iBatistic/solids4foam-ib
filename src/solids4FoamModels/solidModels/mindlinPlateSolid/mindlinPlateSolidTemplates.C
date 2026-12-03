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

#include "mindlinPlateSolid.H"
#include "GeometricFields.H"
#include "compatibilityFunctions.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::Field<Type>>
Foam::solidModels::mindlinPlateSolid::edgeSum
(
    const GeometricField<Type, faePatchField, edgeMesh>& flux
) const
{
    tmp<Field<Type>> tsum
    (
        new Field<Type>(aMesh_.nFaces(), pTraits<Type>::zero)
    );
    Field<Type>& sum = tsum.ref();

    const labelUList& own = aMesh_.owner();
    const labelUList& nei = aMesh_.neighbour();
    const Field<Type>& fluxI = flux.primitiveField();

    forAll(own, edgeI)
    {
        sum[own[edgeI]] += fluxI[edgeI];
        sum[nei[edgeI]] -= fluxI[edgeI];
    }

    forAll(flux.boundaryField(), patchI)
    {
        const labelUList& edgeFaces = aMesh_.boundary()[patchI].edgeFaces();
        const Field<Type>& pFlux = flux.boundaryField()[patchI];

        forAll(pFlux, edgeI)
        {
            sum[edgeFaces[edgeI]] += pFlux[edgeI];
        }
    }

    return tsum;
}


template<class Type>
void Foam::solidModels::mindlinPlateSolid::
mapAreaFieldToSingleLayerVolumeField
(
    const GeometricField<Type, faPatchField, areaMesh>& af,
    GeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    // Take a references
    const polyMesh& pMesh = mesh();
    const polyBoundaryMesh& bm = pMesh.boundaryMesh();
    const labelList& faceLabels = aMesh_.faceLabels();
    const label areaPatchID = areaPatch().index();
    const label pMeshNFaces = pMesh.nFaces();
    const Field<Type> afI = af.internalField();
    FieldField<fvPatchField, Type>& bf = boundaryFieldRef(vf);

    // Check that bf area patch is not of type empty
    if (bf[areaPatchID].type() == "empty")
    {
        FatalErrorIn("mapAreaFieldToSingleLayerVolumeField(...)")
            << "Patch " << bf[areaPatchID].patch().name()
            << " must not be of type 'empty'"
            << abort(FatalError);
    }

    // 1. Map af to vf areaPatch
    Field<Type>& bfAreaPatch = bf[areaPatchID];
    forAll(faceLabels, aFaceI)
    {
        const label faceID = faceLabels[aFaceI];

        // Escape if face is beyond active faces, eg belongs to a face zone
        if (faceID < pMeshNFaces)
        {
            const label localFaceID = bm[areaPatchID].whichFace(faceID);
            bfAreaPatch[localFaceID] = afI[aFaceI];
        }
    }


    // 2. Next, we map to the vf internal field

    {
        const labelUList& faceCells = areaPatch().faceCells();
        const Field<Type>& patchField = vf.boundaryField()[areaPatchID];

        forAll(faceCells, faceI)
        {
            vf[faceCells[faceI]] = patchField[faceI];
        }
    }


    // 3. Finally, we map to the areaShadowPatch

    {
        const labelUList& faceCells = areaShadowPatch().faceCells();
        Field<Type>& patchField =
            boundaryFieldRef(vf)[areaShadowPatch().index()];

        forAll(faceCells, faceI)
        {
            patchField[faceI] = vf[faceCells[faceI]];
        }
    }
}

#endif // OPENFOAM_COM

// ************************************************************************* //
