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

// PETSc must be included before faCFD.H, which brings the Foam namespace
// into scope
#ifdef USE_PETSC
#include <petscksp.h>
#include <vector>
#endif

#include "fvm.H"
#include "fvc.H"
#include "fvMatrices.H"
#include "addToRunTimeSelectionTable.H"
#include "faCFD.H"
#include "linearElasticMechanicalConstitutiveLaw.H"
#include "mechanicalConstitutiveLawManager.H"
#include "sigFpe.H"
#include "leastSquaresFaVectors.H"
#include "fixedGradientFaPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace solidModels
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(mindlinPlateSolid, 0);
addToRunTimeSelectionTable(solidModel, mindlinPlateSolid, dictionary);


// * * * * * * * * * * *  Private Member Functions * * * * * * * * * * * * * //

bool mindlinPlateSolid::converged
(
    const int iCorr,
    const SolverPerformance<scalar>& solverPerfw,
    const SolverPerformance<vector>& solverPerfTheta,
    const areaScalarField& w,
    const areaVectorField& theta
)
{
    // We will check a number of different residuals for convergence
    bool converged = false;

    // Calculate relative residuals
    const scalar residualw =
        gMax
        (
            (
                mag(w - w.prevIter())
               /max
                (
                    gMax(mag(w - w.oldTime())()), SMALL
                )
            )()
        );

    const scalar residualTheta =
        gMax
        (
            (
                mag(theta - theta.prevIter())
               /max
                (
                    gMax(mag(theta - theta.oldTime())()), SMALL
                )
            )()
        );

    const scalar initialResidualTheta =
        cmptMax(solverPerfTheta.initialResidual());

    // This model admits only a linearElastic material, whose material
    // residual is zero, so it is not asked for and not tested
    if (iCorr > 1)
    {
        bool convergedw = false;
        bool convergedTheta = false;

        if
        (
            (
                solverPerfw.initialResidual() < solutionTol()
             && residualw < solutionTol()
            )
         || solverPerfw.initialResidual() < alternativeTol()
         || residualw < alternativeTol()
        )
        {
            convergedw = true;
        }

        if
        (
            (
                initialResidualTheta < solutionTol()
             && residualTheta < solutionTol()
            )
         || initialResidualTheta < alternativeTol()
         || residualTheta < alternativeTol()
        )
        {
            convergedTheta = true;
        }

        if (convergedw && convergedTheta)
        {
            Info<< "    The residuals have converged" << endl;
            converged = true;
        }
    }

    // Print residual information
    if (iCorr == 0)
    {
        Info<< "    Corr, res (w & theta), relRes (w & theta), "
            << "iters (w & theta)" << endl;
    }
    else if (iCorr % infoFrequency() == 0 || converged)
    {
        Info<< "    " << iCorr
            << ", " << solverPerfw.initialResidual()
            << ", " << initialResidualTheta
            << ", " << residualw
            << ", " << residualTheta
            << ", " << solverPerfw.nIterations()
            << ", " << cmptMax(solverPerfTheta.nIterations()) << endl;

        if (converged)
        {
            Info<< endl;
        }
    }
    else if (iCorr == nCorr() - 1)
    {
        maxIterReached()++;
        Warning
            << "Max iterations reached within the w-theta loop" << endl;
    }

    return converged;
}


tmp<edgeVectorField> mindlinPlateSolid::edgeNormal() const
{
    // Note: aMesh_.Le() is used rather than aMesh_.unitLe(), whose boundary
    // values are not set
    return tmp<edgeVectorField>
    (
        new edgeVectorField("edgeNormal", aMesh_.Le()/aMesh_.magLe())
    );
}


tmp<edgeScalarField> mindlinPlateSolid::edgeRotation
(
    const edgeVectorField& nf
) const
{
    tmp<edgeScalarField> tthetan
    (
        new edgeScalarField("edgeRotation", nf & fac::interpolate(theta_))
    );

    if (linkedInterpolation_)
    {
        // Linked interpolation: the compact difference of w across the edge
        // and the average of theta have different truncation errors, which
        // leaves an error of the shear strain that grows as the plate gets
        // thinner. The average of theta is corrected with the change of its
        // gradient across the edge,
        //     - d & (G_N - G_P) & d/(12*|d|)
        // so that the shear strain is consistent to the order of the scheme
        scalarField& thetan = tthetan.ref().primitiveFieldRef();
        const labelUList& own = aMesh_.owner();
        const labelUList& nei = aMesh_.neighbour();
        const vectorField& C = aMesh_.areaCentres().primitiveField();
        const tensorField& G = gradTheta_.primitiveField();

        forAll(own, edgeI)
        {
            const vector d = C[nei[edgeI]] - C[own[edgeI]];

            thetan[edgeI] -=
                (d & ((G[nei[edgeI]] - G[own[edgeI]]) & d))/(12.0*mag(d));
        }
    }

    return tthetan;
}


tmp<edgeScalarField> mindlinPlateSolid::edgeShearForce
(
    const edgeVectorField& nf
) const
{
    // Q_n = Gamma*(dw/dn + n & theta), with the compact normal derivative
    // of w and theta interpolated to the edge
    return tmp<edgeScalarField>
    (
        new edgeScalarField
        (
            "edgeShearForce",
            shearStiffness_*(fac::lnGrad(w_) + edgeRotation(nf))
        )
    );
}


tmp<edgeVectorField> mindlinPlateSolid::edgeMoment
(
    const edgeVectorField& nf
) const
{
    const dimensionedScalar& D = bendingStiffness_;
    const dimensionedScalar& nu = nu_;

    // Gradient of theta on the edges: the interpolated face gradients, with
    // their normal part replaced by the compact difference across the edge,
    //     G_e = Gbar + n*(dtheta/dn - n & Gbar)
    const edgeTensorField gradThetaf(fac::interpolate(gradTheta_));
    const edgeVectorField lnGradTheta(fac::lnGrad(theta_));
    const edgeScalarField an
    (
        (lnGradTheta & nf) - (nf & (nf & gradThetaf))
    );

    // M & n = D*((1 - nu)/2*(n & G_e + G_e & n) + nu*tr(G_e)*n)
    tmp<edgeVectorField> tmoment
    (
        new edgeVectorField
        (
            "edgeMoment",
            D
           *(
                0.5*(1.0 - nu)*lnGradTheta
              + 0.5*(1.0 - nu)*(gradThetaf & nf)
              + 0.5*(1.0 + nu)*an*nf
              + nu*tr(gradThetaf)*nf
            )
        )
    );

    // The moments vanish on a free edge and the twisting moment vanishes
    // on a symmetry line
    forAll(theta_.boundaryField(), patchI)
    {
        const word& patchType = theta_.boundaryField()[patchI].type();
        vectorField& pMoment = tmoment.ref().boundaryFieldRef()[patchI];

        if (patchType == "mindlinFreeEdgeRotation")
        {
            pMoment = vector::zero;
        }
        else if (patchType == "slip")
        {
            const vectorField& pn = nf.boundaryField()[patchI];
            pMoment = pn*(pn & pMoment);
        }
    }

    return tmoment;
}


tmp<vectorField> mindlinPlateSolid::edgeLeverSum
(
    const edgeScalarField& flux
) const
{
    tmp<vectorField> tsum(new vectorField(aMesh_.nFaces(), vector::zero));
    vectorField& sum = tsum.ref();

    const labelUList& own = aMesh_.owner();
    const labelUList& nei = aMesh_.neighbour();
    const vectorField& C = aMesh_.areaCentres().primitiveField();
    const vectorField& Ce = aMesh_.edgeCentres().primitiveField();
    const scalarField& fluxI = flux.primitiveField();

    forAll(own, edgeI)
    {
        sum[own[edgeI]] += (Ce[edgeI] - C[own[edgeI]])*fluxI[edgeI];
        sum[nei[edgeI]] -= (Ce[edgeI] - C[nei[edgeI]])*fluxI[edgeI];
    }

    forAll(flux.boundaryField(), patchI)
    {
        const faPatch& fap = aMesh_.boundary()[patchI];
        const labelUList& edgeFaces = fap.edgeFaces();
        const vectorField& pCe = fap.edgeCentres();
        const scalarField& pFlux = flux.boundaryField()[patchI];

        forAll(pFlux, edgeI)
        {
            sum[edgeFaces[edgeI]] +=
                (pCe[edgeI] - C[edgeFaces[edgeI]])*pFlux[edgeI];
        }
    }

    return tsum;
}


void mindlinPlateSolid::updateForcesAndMoments()
{
    gradW_ = fac::grad(w_);
    gradTheta_ = fac::grad(theta_);

    // Shear force in the faces from the shear forces on their edges and
    // their lever arms, sum_e Le*(r_e - r_P)*Q_n/S, as it enters the moment
    // balance. The difference Gamma*(grad(w) + theta) of the face values
    // loses its accuracy as the plate gets thinner
    {
        const edgeVectorField nf(edgeNormal());
        const edgeScalarField shearFlux(aMesh_.magLe()*edgeShearForce(nf));

        Q_.primitiveFieldRef() = edgeLeverSum(shearFlux)/aMesh_.S();
        Q_.correctBoundaryConditions();
    }

    // Unit tensor in the plane of the plate
    const areaSymmTensorField Ip
    (
        dimensionedSymmTensor("I", dimless, symmTensor::I)
      - sqr(aMesh_.faceAreaNormals())
    );

    M_ =
        bendingStiffness_
       *(
            (1.0 - nu_)*symm(gradTheta_)
          + nu_*tr(gradTheta_)*Ip
        );
}


void mindlinPlateSolid::solveSegregated()
{
    int iCorr = 0;
    SolverPerformance<scalar> solverPerfw;
    SolverPerformance<vector> solverPerfTheta;
    SolverPerformance<scalar>::debug = 0;
    SolverPerformance<vector>::debug = 0;

    const dimensionedScalar& D = bendingStiffness_;
    const dimensionedScalar& Gamma = shearStiffness_;
    const scalarField& S = aMesh_.S();
    const edgeScalarField& magLe = aMesh_.magLe();
    const edgeVectorField nf(edgeNormal());
    const bool dynamic = rho_.value() > SMALL;

    do
    {
        // Store fields for under-relaxation and residual calculation
        w_.storePrevIter();
        theta_.storePrevIter();

        // Transverse force balance
        //     sum_e Le*Gamma*(dw/dn + n & theta) + p*S = rho*h*S*d2dt2(w)
        // where the theta part of the shear force is explicit
        faScalarMatrix wEqn(fam::laplacian(Gamma, w_));

        {
            const edgeScalarField thetaFlux
            (
                Gamma*magLe*edgeRotation(nf)
            );

            wEqn.source() -= edgeSum(thetaFlux)() + S*p_.primitiveField();
        }

        if (dynamic)
        {
            wEqn -= rho_*h_*fam::d2dt2(w_);
        }

        // Relax the linear system
        wEqn.relax();

        // Solve the linear system
        solverPerfw = wEqn.solve();

        // Relax the field
        w_.relax();

        // Moment balance about the face centre
        //     sum_e Le*(M & n) - sum_e Le*(r_e - r_P)*Q_n
        //   = rho*h^3/12*S*d2dt2(theta)
        // The part D*dtheta/dn of M & n is implicit and the rest of the
        // moment and the shear force lever term are explicit. The lever term
        // is close to Gamma*S*(grad(w) + theta), so Gamma*theta is added
        // implicitly and removed explicitly for diagonal dominance
        faVectorMatrix thetaEqn
        (
            fam::laplacian(D, theta_) - fam::Sp(Gamma, theta_)
        );

        {
            const edgeVectorField momentRemainder
            (
                magLe*(edgeMoment(nf) - D*fac::lnGrad(theta_))
            );

            const edgeScalarField shearFlux(magLe*edgeShearForce(nf));

            thetaEqn.source() +=
                edgeLeverSum(shearFlux)()
              - edgeSum(momentRemainder)()
              - Gamma.value()*S*theta_.primitiveField();
        }

        if (dynamic)
        {
            thetaEqn -= rho_*pow(h_, 3)/12.0*fam::d2dt2(theta_);
        }

        // Relax the linear system
        thetaEqn.relax();

        // Solve the linear system
        solverPerfTheta = thetaEqn.solve();

        // Relax the field
        theta_.relax();

        // Update the gradient of rotation, used in the moments on the edges
        gradTheta_ = fac::grad(theta_);
    }
    while
    (
        !converged(iCorr, solverPerfw, solverPerfTheta, w_, theta_)
     && ++iCorr < nCorr()
    );
}


void mindlinPlateSolid::solveCoupled()
{
#ifdef USE_PETSC

    if (Pstream::parRun())
    {
        FatalErrorInFunction
            << "The coupled Mindlin plate solver does not run in parallel"
            << abort(FatalError);
    }

    const faMesh& mesh = aMesh_;
    const label nCells = w_.size();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const scalarField& S = mesh.S();
    const vectorField& C = mesh.areaCentres().primitiveField();
    const vectorField& Ce = mesh.edgeCentres().primitiveField();
    const scalarField& magLe = mesh.magLe().primitiveField();
    const edgeVectorField nfField(edgeNormal());
    const vectorField& nf = nfField.primitiveField();
    const scalarField& weights = mesh.weights().primitiveField();
    const vectorField& corrVecs = mesh.correctionVectors().primitiveField();
    const faBoundaryMesh& bm = mesh.boundary();
    const scalar D = bendingStiffness_.value();
    const scalar Gamma = shearStiffness_.value();
    const scalar nu = nu_.value();

    // Basis in the plane of the plate for the two components of theta
    vector e1;
    vector e2;
    {
        const vector nPlane =
            normalised(gSum(mesh.faceAreaNormals().primitiveField()));

        e1 = vector(1, 0, 0);
        if (mag(e1 & nPlane) > 0.9)
        {
            e1 = vector(0, 1, 0);
        }
        e1 = normalised(e1 - nPlane*(nPlane & e1));
        e2 = nPlane ^ e1;
    }
    const FixedList<vector, 3> basis({vector::zero, e1, e2});

    // Unknown numbering: w and the two components of theta of face i at 3i,
    // 3i + 1 and 3i + 2, followed by those of each boundary edge. A node is
    // a face or a boundary edge, identified by the index of its w
    labelList bStart(bm.size(), -1);
    label nBoundaryEdges = 0;
    forAll(bm, patchI)
    {
        if (w_.boundaryField()[patchI].size())
        {
            bStart[patchI] = 3*nCells + 3*nBoundaryEdges;
            nBoundaryEdges += bm[patchI].size();
        }
    }
    const label nUnknowns = 3*nCells + 3*nBoundaryEdges;

    auto cellNode = [](const label i) { return 3*i; };
    auto edgeNode = [&bStart](const label patchI, const label e)
    {
        return bStart[patchI] + 3*e;
    };

    // Sparse matrix in triplet form
    DynamicList<label> rows(60*nUnknowns);
    DynamicList<label> cols(60*nUnknowns);
    DynamicList<scalar> vals(60*nUnknowns);
    auto add = [&](const label r, const label c, const scalar v)
    {
        rows.append(r);
        cols.append(c);
        vals.append(v);
    };

    scalarField rhs(nUnknowns, 0.0);

    // Least-squares gradient stencil of each face, as used by fac::grad:
    // the gradient of an unknown is the sum of gradVec times its value at
    // the nodes gradNode
    const leastSquaresFaVectors& lsv = leastSquaresFaVectors::New(mesh);
    const edgeVectorField& pV = lsv.pVectors();
    const edgeVectorField& nV = lsv.nVectors();

    List<DynamicList<label>> gradNode(nCells);
    List<DynamicList<vector>> gradVec(nCells);

    forAll(own, e)
    {
        const label o = own[e];
        const label n = nei[e];

        gradNode[o].append(cellNode(n));
        gradVec[o].append(pV[e]);
        gradNode[o].append(cellNode(o));
        gradVec[o].append(-pV[e]);

        gradNode[n].append(cellNode(n));
        gradVec[n].append(-nV[e]);
        gradNode[n].append(cellNode(o));
        gradVec[n].append(nV[e]);
    }

    forAll(bm, patchI)
    {
        if (bStart[patchI] < 0)
        {
            continue;
        }

        const labelUList& ef = bm[patchI].edgeFaces();
        const vectorField& pVb = pV.boundaryField()[patchI];

        forAll(ef, e)
        {
            gradNode[ef[e]].append(edgeNode(patchI, e));
            gradVec[ef[e]].append(pVb[e]);
            gradNode[ef[e]].append(cellNode(ef[e]));
            gradVec[ef[e]].append(-pVb[e]);
        }
    }

    // Add coeff*(a & grad(phi))_cellI to the row, where phi is the unknown
    // with offset cmpt (0 for w, 1 and 2 for the components of theta)
    auto addGrad = [&]
    (
        const label row,
        const label cellI,
        const label cmpt,
        const vector& a,
        const scalar coeff
    )
    {
        forAll(gradNode[cellI], k)
        {
            add(row, gradNode[cellI][k] + cmpt, coeff*(a & gradVec[cellI][k]));
        }
    };

    // Compact difference coefficients across the internal edges, taken from
    // the finite-area discretisation so that the schemes of faSchemes are
    // used
    const faScalarMatrix lapW(fam::laplacian(w_));
    const scalarField& upper = lapW.upper();

    // An edge is described by the two nodes on its sides (P and N, where N
    // is the boundary edge itself on the boundary), the faces whose
    // gradients are interpolated to it, with their weights, the compact
    // difference coefficient, the non-orthogonal correction vector and the
    // unit normal from P to N
    struct edgeStencil
    {
        label nodeP;
        label nodeN;
        label gradP;
        label gradN;
        scalar wP;
        scalar wN;
        scalar delta;
        vector corr;
        vector n;
        vector d;
    };

    auto internalStencil = [&](const label e)
    {
        edgeStencil s;
        s.nodeP = cellNode(own[e]);
        s.nodeN = cellNode(nei[e]);
        s.gradP = own[e];
        s.gradN = nei[e];
        s.wP = weights[e];
        s.wN = 1.0 - weights[e];
        s.delta = upper[e]/magLe[e];
        s.corr = corrVecs[e];
        s.n = nf[e];
        s.d = C[nei[e]] - C[own[e]];
        return s;
    };

    // On a boundary edge the value is that of the edge, the gradient is
    // that of the adjacent face and there is no non-orthogonal correction
    auto boundaryStencil = [&](const label patchI, const label e)
    {
        const faPatch& fap = bm[patchI];
        edgeStencil s;
        s.nodeP = cellNode(fap.edgeFaces()[e]);
        s.nodeN = edgeNode(patchI, e);
        s.gradP = fap.edgeFaces()[e];
        s.gradN = -1;
        s.wP = 0.0;
        s.wN = 1.0;
        s.delta = fap.deltaCoeffs()[e];
        s.corr = vector::zero;
        s.n = nfField.boundaryField()[patchI][e];
        s.d = vector::zero;
        return s;
    };

    // Add coeff*(a & Gbar) to the row, where Gbar is the gradient of the
    // unknown cmpt interpolated to the edge
    auto addInterpGrad = [&]
    (
        const label row,
        const edgeStencil& s,
        const label cmpt,
        const vector& a,
        const scalar coeff
    )
    {
        if (s.gradN < 0)
        {
            addGrad(row, s.gradP, cmpt, a, coeff);
        }
        else
        {
            addGrad(row, s.gradP, cmpt, a, coeff*s.wP);
            addGrad(row, s.gradN, cmpt, a, coeff*s.wN);
        }
    };

    // Add coeff times the normal derivative of the unknown cmpt on the edge
    auto addLnGrad = [&]
    (
        const label row,
        const edgeStencil& s,
        const label cmpt,
        const scalar coeff
    )
    {
        add(row, s.nodeN + cmpt, coeff*s.delta);
        add(row, s.nodeP + cmpt, -coeff*s.delta);

        if (magSqr(s.corr) > SMALL)
        {
            addInterpGrad(row, s, cmpt, s.corr, coeff);
        }
    };

    // Add coeff times the unknown cmpt interpolated to the edge
    auto addInterp = [&]
    (
        const label row,
        const edgeStencil& s,
        const label cmpt,
        const scalar coeff
    )
    {
        if (s.gradN < 0)
        {
            add(row, s.nodeN + cmpt, coeff);
        }
        else
        {
            add(row, s.nodeP + cmpt, coeff*s.wP);
            add(row, s.nodeN + cmpt, coeff*s.wN);
        }
    };

    // Add coeff*Q_n to the row, Q_n = Gamma*(dw/dn + n & theta)
    auto addShearForce = [&]
    (
        const label row,
        const edgeStencil& s,
        const scalar coeff
    )
    {
        addLnGrad(row, s, 0, coeff*Gamma);

        for (label c = 1; c < 3; ++c)
        {
            addInterp(row, s, c, coeff*Gamma*(s.n & basis[c]));

            if (linkedInterpolation_ && s.gradN >= 0)
            {
                // Linked interpolation of theta, see edgeRotation()
                const scalar f =
                    coeff*Gamma*(s.d & basis[c])/(12.0*mag(s.d));

                addGrad(row, s.gradN, c, s.d, -f);
                addGrad(row, s.gradP, c, s.d, f);
            }
        }
    };

    // Add coeff*(v & (M & n)) to the row, where
    //     M & n = D*((1 - nu)/2*(dtheta/dn + Gbar & n)
    //           + (1 + nu)/2*n*(n & dtheta/dn - n & Gbar & n)
    //           + nu*tr(Gbar)*n)
    auto addMoment = [&]
    (
        const label row,
        const edgeStencil& s,
        const vector& v,
        const scalar coeff
    )
    {
        const scalar nv = s.n & v;

        for (label c = 1; c < 3; ++c)
        {
            const vector& ec = basis[c];
            const scalar nc = s.n & ec;

            addLnGrad
            (
                row,
                s,
                c,
                coeff*D*(0.5*(1.0 - nu)*(v & ec) + 0.5*(1.0 + nu)*nv*nc)
            );

            addInterpGrad
            (
                row,
                s,
                c,
                0.5*(1.0 - nu)*nc*v - 0.5*(1.0 + nu)*nv*nc*s.n + nu*nv*ec,
                coeff*D
            );
        }
    };

    // Balances of the faces. The w row of face P holds
    //     sum_e Le*Q_n - inertia = -p*S
    // and the two theta rows hold the components of
    //     sum_e Le*(M & n) - sum_e Le*(r_e - r_P)*Q_n - inertia = 0
    auto addEdgeToFace = [&]
    (
        const label cellI,
        const edgeStencil& s,
        const scalar Le,
        const vector& lever,
        const scalar sign,
        const bool withShearForce,
        const bool withMoment,
        const bool normalMomentOnly
    )
    {
        const label node = cellNode(cellI);

        if (withShearForce)
        {
            addShearForce(node, s, sign*Le);
        }

        for (label c = 1; c < 3; ++c)
        {
            if (withMoment && normalMomentOnly)
            {
                // Bending moment only: n*(n & (M & n))
                addMoment(node + c, s, s.n, sign*Le*(s.n & basis[c]));
            }
            else if (withMoment)
            {
                addMoment(node + c, s, basis[c], sign*Le);
            }

            if (withShearForce)
            {
                addShearForce(node + c, s, -sign*Le*(lever & basis[c]));
            }
        }
    };

    forAll(own, e)
    {
        const edgeStencil s(internalStencil(e));

        addEdgeToFace
        (
            own[e], s, magLe[e], Ce[e] - C[own[e]], 1.0, true, true, false
        );
        addEdgeToFace
        (
            nei[e], s, magLe[e], Ce[e] - C[nei[e]], -1.0, true, true, false
        );
    }

    forAll(bm, patchI)
    {
        if (bStart[patchI] < 0)
        {
            continue;
        }

        const faPatch& fap = bm[patchI];
        const labelUList& ef = fap.edgeFaces();
        const scalarField& pMagLe = mesh.magLe().boundaryField()[patchI];
        const vectorField& pCe = fap.edgeCentres();

        // The shear force and the moments vanish on a free edge, so the
        // edge does not enter the balances of its face
        const bool withShearForce =
            w_.boundaryField()[patchI].type()
         != "mindlinFreeEdgeDisplacement";
        const bool withMoment =
            theta_.boundaryField()[patchI].type()
         != "mindlinFreeEdgeRotation";

        // The twisting moment vanishes on a symmetry line
        const bool normalMomentOnly =
            theta_.boundaryField()[patchI].type() == "slip";

        forAll(ef, e)
        {
            addEdgeToFace
            (
                ef[e],
                boundaryStencil(patchI, e),
                pMagLe[e],
                pCe[e] - C[ef[e]],
                1.0,
                withShearForce,
                withMoment,
                normalMomentOnly
            );
        }
    }

    // Inertia with the Euler scheme and the load
    const scalar dtSqr = sqr(runTime().deltaTValue());
    const scalar inertiaW = rho_.value()*h_.value()/dtSqr;
    const scalar inertiaTheta = rho_.value()*pow3(h_.value())/(12.0*dtSqr);
    const bool dynamic = rho_.value() > SMALL;
    const areaScalarField& w0 = w_.oldTime();
    const areaScalarField& w00 = w0.oldTime();
    const areaVectorField& theta0 = theta_.oldTime();
    const areaVectorField& theta00 = theta0.oldTime();

    forAll(S, i)
    {
        const label node = cellNode(i);

        rhs[node] = -S[i]*p_[i];

        if (dynamic)
        {
            add(node, node, -S[i]*inertiaW);
            rhs[node] -= S[i]*inertiaW*(2.0*w0[i] - w00[i]);

            for (label c = 1; c < 3; ++c)
            {
                add(node + c, node + c, -S[i]*inertiaTheta);
                rhs[node + c] -=
                    S[i]*inertiaTheta
                   *((2.0*theta0[i] - theta00[i]) & basis[c]);
            }
        }
    }

    // Edge conditions: one row for each unknown of each boundary edge
    forAll(bm, patchI)
    {
        if (bStart[patchI] < 0)
        {
            continue;
        }

        const faPatch& fap = bm[patchI];
        const labelUList& ef = fap.edgeFaces();
        const faPatchField<scalar>& wp = w_.boundaryField()[patchI];
        const faPatchField<vector>& thetap = theta_.boundaryField()[patchI];
        const vectorField& pn = nfField.boundaryField()[patchI];

        forAll(ef, e)
        {
            const label node = edgeNode(patchI, e);
            const label cNode = cellNode(ef[e]);

            if (wp.type() == "mindlinFreeEdgeDisplacement")
            {
                // The edge value of w follows from the zero shear force,
                // dw/dn = -n & theta
                addShearForce(node, boundaryStencil(patchI, e), 1.0);
            }
            else if (wp.fixesValue())
            {
                add(node, node, 1.0);
                rhs[node] = wp[e];
            }
            else if (wp.type() == "zeroGradient")
            {
                add(node, node, 1.0);
                add(node, cNode, -1.0);
            }
            else
            {
                FatalErrorInFunction
                    << "The coupled solver does not support the " << wp.type()
                    << " condition for w on patch " << fap.name()
                    << abort(FatalError);
            }

            if (thetap.type() == "slip")
            {
                // Symmetry line: zero normal rotation and zero normal
                // gradient of the tangential rotation
                const vector nPlane = e1 ^ e2;
                const vector t = nPlane ^ pn[e];

                add(node + 1, node + 1, pn[e] & e1);
                add(node + 1, node + 2, pn[e] & e2);

                for (label c = 1; c < 3; ++c)
                {
                    add(node + 2, node + c, t & basis[c]);
                    add(node + 2, cNode + c, -(t & basis[c]));
                }

                continue;
            }

            if (thetap.type() == "mindlinFreeEdgeRotation")
            {
                // Edge value of theta, see mindlinFreeEdgeRotation: the
                // normal component follows from the zero bending moment and
                // the tangential component is extrapolated from the face
                const edgeStencil s(boundaryStencil(patchI, e));
                const vector nPlane = e1 ^ e2;
                const vector t = nPlane ^ pn[e];

                addMoment(node + 1, s, pn[e], 1.0);

                for (label c = 1; c < 3; ++c)
                {
                    const scalar tc = t & basis[c];

                    add(node + 2, node + c, tc*s.delta);
                    add(node + 2, cNode + c, -tc*s.delta);
                    addGrad(node + 2, ef[e], c, pn[e], -tc);
                }

                continue;
            }

            for (label c = 1; c < 3; ++c)
            {
                if (thetap.fixesValue())
                {
                    add(node + c, node + c, 1.0);
                    rhs[node + c] = thetap[e] & basis[c];
                }
                else if (thetap.type() == "zeroGradient")
                {
                    add(node + c, node + c, 1.0);
                    add(node + c, cNode + c, -1.0);
                }
                else
                {
                    FatalErrorInFunction
                        << "The coupled solver does not support the "
                        << thetap.type() << " condition for theta on patch "
                        << fap.name() << abort(FatalError);
                }
            }
        }
    }

    // PETSc matrix
    PetscBool petscInitialised;
    PetscInitialized(&petscInitialised);
    if (!petscInitialised)
    {
        PetscInitialize(NULL, NULL, NULL, NULL);
    }

    // Optional options file in the case directory
    {
        fileName optionsFile
        (
            solidModelDict().lookupOrDefault<fileName>
            (
                "optionsFile", "petscOptions"
            )
        );
        optionsFile.expand();

        if (isFile(optionsFile))
        {
            Info<< "    Reading PETSc options from " << optionsFile << endl;
            PetscOptionsInsertFile
            (
                PETSC_COMM_SELF, NULL, optionsFile.c_str(), PETSC_TRUE
            );
        }
    }

    std::vector<PetscInt> nnz(nUnknowns, 0);
    forAll(rows, k)
    {
        ++nnz[rows[k]];
    }

    Mat A;
    MatCreate(PETSC_COMM_SELF, &A);
    MatSetSizes(A, nUnknowns, nUnknowns, nUnknowns, nUnknowns);
    MatSetType(A, MATSEQAIJ);
    MatSeqAIJSetPreallocation(A, 0, nnz.data());

    forAll(rows, k)
    {
        MatSetValue(A, rows[k], cols[k], vals[k], ADD_VALUES);
    }

    MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY);
    MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY);

    Vec b;
    Vec x;
    Vec r;
    VecCreateSeq(PETSC_COMM_SELF, nUnknowns, &b);
    VecDuplicate(b, &x);
    VecDuplicate(b, &r);

    {
        PetscScalar* bArray;
        VecGetArray(b, &bArray);
        forAll(rhs, k)
        {
            bArray[k] = rhs[k];
        }
        VecRestoreArray(b, &bArray);
    }

    // The matrix and the right-hand side can be written for inspection
    // with the options -mindlin_mat_view and -mindlin_rhs_view
    MatViewFromOptions(A, NULL, "-mindlin_mat_view");
    VecViewFromOptions(b, NULL, "-mindlin_rhs_view");

    // Direct solver by default, with MUMPS when PETSc has it: the PETSc LU
    // factorisation does not pivot and can be inaccurate for this system.
    // The options file can select another solver or package
    KSP ksp;
    KSPCreate(PETSC_COMM_SELF, &ksp);
    KSPSetOperators(ksp, A, A);
    KSPSetType(ksp, KSPPREONLY);
    {
        PC pc;
        KSPGetPC(ksp, &pc);
        PCSetType(pc, PCLU);

        PetscBool hasMumps;
        PetscHasExternalPackage("mumps", &hasMumps);
        if (hasMumps)
        {
            PCFactorSetMatSolverType(pc, MATSOLVERMUMPS);
        }
        else
        {
            WarningInFunction
                << "PETSc was built without MUMPS: the PETSc LU "
                << "factorisation does not pivot and may be inaccurate; "
                << "check the reported true residual" << endl;
        }
    }
    KSPSetFromOptions(ksp);

    // The factorisation packages can raise harmless floating point
    // exceptions, so the OpenFOAM trap is suspended during the solve
    {
        sigFpe::ignore ignoreFpe;
        KSPSolve(ksp, b, x);
    }

    KSPConvergedReason reason;
    KSPGetConvergedReason(ksp, &reason);

    if (reason < 0)
    {
        FatalErrorInFunction
            << "PETSc KSP diverged, reason " << label(reason)
            << abort(FatalError);
    }

    // True residual of the linear solve
    PetscReal normR;
    PetscReal normB;
    MatMult(A, x, r);
    VecAXPY(r, -1.0, b);
    VecNorm(r, NORM_2, &normR);
    VecNorm(b, NORM_2, &normB);
    const scalar relResidual = normR/(normB + VSMALL);

    Info<< "    Coupled system: " << nUnknowns << " unknowns, "
        << rows.size() << " coefficients, true residual: " << relResidual
        << endl;

    if (relResidual > 1e-4)
    {
        FatalErrorInFunction
            << "The linear solve is inaccurate: true relative residual "
            << relResidual << ". Select another factorisation package or "
            << "solver in the PETSc options file" << abort(FatalError);
    }

    // Retrieve the solution
    const PetscScalar* xArray;
    VecGetArrayRead(x, &xArray);

    // Take the references before writing to the fields: this stores the
    // old-time fields, which the inertia terms need, while w and theta still
    // hold the values of the previous time step
    scalarField& wI = w_.primitiveFieldRef();
    vectorField& thetaI = theta_.primitiveFieldRef();

    forAll(S, i)
    {
        const label node = cellNode(i);
        wI[i] = xArray[node];
        thetaI[i] = xArray[node + 1]*e1 + xArray[node + 2]*e2;
    }

    forAll(bm, patchI)
    {
        if (bStart[patchI] < 0)
        {
            continue;
        }

        scalarField wb(bm[patchI].size());
        vectorField thetab(bm[patchI].size());

        forAll(wb, e)
        {
            const label node = edgeNode(patchI, e);
            wb[e] = xArray[node];
            thetab[e] = xArray[node + 1]*e1 + xArray[node + 2]*e2;
        }

        faPatchField<scalar>& wp = w_.boundaryFieldRef()[patchI];
        faPatchField<vector>& thetap = theta_.boundaryFieldRef()[patchI];

        wp == wb;
        thetap == thetab;

        // Store the slopes so that fixedGradient patches evaluate to the
        // coupled solution
        const scalarField& dc = bm[patchI].deltaCoeffs();

        if (isA<fixedGradientFaPatchField<scalar>>(wp))
        {
            refCast<fixedGradientFaPatchField<scalar>>(wp).gradient() =
                (wb - wp.patchInternalField())*dc;
        }
        if (isA<fixedGradientFaPatchField<vector>>(thetap))
        {
            refCast<fixedGradientFaPatchField<vector>>(thetap).gradient() =
                (thetab - thetap.patchInternalField())*dc;
        }
    }

    VecRestoreArrayRead(x, &xArray);

    KSPDestroy(&ksp);
    VecDestroy(&r);
    VecDestroy(&x);
    VecDestroy(&b);
    MatDestroy(&A);

#else

    FatalErrorInFunction
        << "The coupled Mindlin plate solver requires solids4foam compiled "
        << "with PETSc (PETSC_DIR set)" << abort(FatalError);

#endif
}


const fvPatch& mindlinPlateSolid::areaPatch() const
{
    if (areaPatchID_ == -1)
    {
        calcAreaPatches();
    }

    return mesh().boundary()[areaPatchID_];
}


const fvPatch& mindlinPlateSolid::areaShadowPatch() const
{
    if (areaShadowPatchID_ == -1)
    {
        calcAreaPatches();
    }

    return mesh().boundary()[areaShadowPatchID_];
}


void mindlinPlateSolid::calcAreaPatches() const
{
    // Note: face0PatchID may be -1 if this processor has no faces on the
    // finiteArea patch

    // Check that all areaMesh faces map to the same patch

    const polyMesh& pMesh = mesh();
    const polyBoundaryMesh& bm = pMesh.boundaryMesh();
    const labelList& faceLabels = aMesh_.faceLabels();
    const label pMeshNFaces = pMesh.nFaces();

    if (faceLabels.size() > 0)
    {
        const label face0ID = faceLabels[0];

        if (face0ID < pMeshNFaces)
        {
            areaPatchID_ = bm.whichPatch(face0ID);

            // Check all faces map to the same fvMesh patch

            forAll(faceLabels, aFaceI)
            {
                const label faceID = faceLabels[aFaceI];

                // Escape if face is beyond active faces, eg belongs to a face
                // zone
                if (faceID < pMeshNFaces)
                {
                    const label curPatchID = bm.whichPatch(face0ID);

                    if (curPatchID != areaPatchID_)
                    {
                        FatalErrorIn
                        (
                            "void mindlinPlateSolid::calcAreaPatches() const"
                        )   << "The finiteArea patch should correspond to a "
                            << "patch on the boundary of the polyMesh!"
                            << abort(FatalError);
                    }
                }
            }
        }
    }


    // We will now check if the polyMesh has the same number of cells as the
    // number of faces on the areaPatch, as we are assuming the polyMesh to be
    // one cell thick
    if (pMesh.nCells() != pMesh.boundaryMesh()[areaPatchID_].size())
    {
        FatalErrorIn
        (
            "void mindlinPlateSolid::calcAreaPatches() const"
        )   << "The solid polyMesh should be one cell thick, where there is "
            << "the same number of cells as the number of faces on the "
            << "areaPatch" << endl
            << "areaPatchID: " << areaPatchID_
            << abort(FatalError);
    }


    // To find the areaShadowPatch, we will ...
    const labelUList& faceCells =
        pMesh.boundaryMesh()[areaPatchID_].faceCells();

    if (faceCells.size())
    {
        const cellList& cells = pMesh.cells();

        const label face0ID = bm[areaPatchID_].start();
        const label cell0ID = faceCells[0];
        const vector& face0N = bm[areaPatchID_].faceNormals()[0];
        const labelList& curCellFaces = cells[cell0ID];

        scalar mostNegativeDotProduct = GREAT;

        forAll(curCellFaces, fI)
        {
            const label curFaceID = curCellFaces[fI];

            if (curFaceID != face0ID)
            {
                if (!pMesh.isInternalFace(curFaceID))
                {
                    const label otherPatchID = bm.whichPatch(curFaceID);
                    const label curLocalFaceID =
                        curFaceID - bm[otherPatchID].start();

                    const vector& curFaceN =
                        bm[otherPatchID].faceNormals()[curLocalFaceID];

                    const scalar dotProduct = face0N & curFaceN;

                    if (dotProduct < mostNegativeDotProduct)
                    {
                        mostNegativeDotProduct = dotProduct;
                        areaShadowPatchID_ = otherPatchID;
                    }
                }
            }
        }
    }


    // Check if the areaPatch and areaShadowPatch have the same number of faces
    if
    (
        pMesh.boundaryMesh()[areaShadowPatchID_].size()
     != pMesh.boundaryMesh()[areaPatchID_].size()
    )
    {
        FatalErrorIn
        (
            "void mindlinPlateSolid::calcAreaPatches() const"
        )   << "The polyMesh should be one cell thick, where there should be "
            << "two patches opposite each other that have the same number of "
            << "faces" << abort(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

mindlinPlateSolid::mindlinPlateSolid
(
    Time& runTime,
    const word& region
)
:
    solidModel(typeName, runTime, region),
    aMesh_(mesh()),
    w_
    (
        IOobject
        (
            "w",
            runTime.timeName(),
#if (OPENFOAM > 2312)
            aMesh_,
#else
            mesh(),
#endif
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        aMesh_
    ),
    wVf_
    (
        IOobject
        (
            "wVf",
            runTime.timeName(),
            mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh(),
        dimensionedScalar("zero", dimLength, 0.0)
    ),
    theta_
    (
        IOobject
        (
            "theta",
            runTime.timeName(),
#if (OPENFOAM > 2312)
            aMesh_,
#else
            mesh(),
#endif
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        aMesh_
    ),
    thetaVf_
    (
        IOobject
        (
            "thetaVf",
            runTime.timeName(),
            mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh(),
        dimensionedVector("zero", dimless, vector::zero)
    ),
    p_
    (
        IOobject
        (
            "p",
            runTime.timeName(),
#if (OPENFOAM > 2312)
            aMesh_,
#else
            mesh(),
#endif
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        aMesh_
    ),
    pVf_
    (
        IOobject
        (
            "pVf",
            runTime.timeName(),
            mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh(),
        dimensionedScalar("zero", p_.dimensions(), 0.0)
    ),
    gradW_(fac::grad(w_)),
    gradTheta_(fac::grad(theta_)),
    Q_
    (
        IOobject
        (
            "Q",
            runTime.timeName(),
#if (OPENFOAM > 2312)
            aMesh_,
#else
            mesh(),
#endif
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        aMesh_,
        dimensionedVector("zero", dimForce/dimLength, vector::zero)
    ),
    M_
    (
        IOobject
        (
            "M",
            runTime.timeName(),
#if (OPENFOAM > 2312)
            aMesh_,
#else
            mesh(),
#endif
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        aMesh_,
        dimensionedSymmTensor("zero", dimForce, symmTensor::zero)
    ),
    rho_("zero", dimDensity, 0.0),
    E_("zero", dimPressure, 0.0),
    nu_("zero", dimless, 0.0),
    h_(solidModelDict().lookup("plateThickness")),
    shearCorrectionFactor_
    (
        solidModelDict().lookupOrDefault<scalar>
        (
            "shearCorrectionFactor", 5.0/6.0
        )
    ),
    bendingStiffness_("zero", dimPressure*dimVolume, 0.0),
    shearStiffness_("zero", dimForce/dimLength, 0.0),
    coupled_(solidModelDict().lookupOrDefault<Switch>("coupled", false)),
    linkedInterpolation_
    (
        solidModelDict().lookupOrDefault<Switch>("linkedInterpolation", true)
    ),
    areaPatchID_(-1),
    areaShadowPatchID_(-1)
{
    // A Mindlin plate has one thickness and one pair of stiffnesses, so one
    // isotropic linear elastic material is what its formulation is written
    // for
    const mechanicalConstitutiveLaw& law = mechanicalManager().singleLaw();

    if (!isA<linearElasticMechanicalConstitutiveLaw>(law))
    {
        FatalErrorInFunction
            << type() << " can only be used with the linearElastic "
            << "mechanical constitutive law" << abort(FatalError);
    }

    const linearElasticMechanicalConstitutiveLaw& mech =
        refCast<const linearElasticMechanicalConstitutiveLaw>(law);

    rho_ = mech.rho();
    E_ = mech.E();
    nu_ = mech.nu();
    bendingStiffness_ = E_*pow(h_, 3)/(12*(1 - pow(nu_, 2)));
    shearStiffness_ = shearCorrectionFactor_*0.5*E_*h_/(1 + nu_);

    Info<< "Mindlin plate properties" << nl
        << "    bending stiffness: " << bendingStiffness_.value() << nl
        << "    shear stiffness: " << shearStiffness_.value() << nl
        << "    shear correction factor: " << shearCorrectionFactor_ << nl
        << endl;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool mindlinPlateSolid::evolve()
{
    Info<< "Evolving solid solver" << endl;

    // Mesh update loop
    do
    {
        Info<< "Solving the Mindlin plate equations for w and theta" << endl;

        if (coupled_)
        {
            // Solve the w and theta equations as one linear system
            solveCoupled();
        }
        else
        {
            // Segregated w and theta equation loop
            solveSegregated();
        }

        // Update the gradients, shear force and moments
        updateForcesAndMoments();

        // Map area fields to vol fields
        mapAreaFieldToSingleLayerVolumeField(w_, wVf_);
        mapAreaFieldToSingleLayerVolumeField(theta_, thetaVf_);
        mapAreaFieldToSingleLayerVolumeField(p_, pVf_);
        {
            const areaVectorField Ds(w_*aMesh_.faceAreaNormals());
            mapAreaFieldToSingleLayerVolumeField(Ds, D());
        }

        // Interpolate cell displacements to vertices
        volToPoint().interpolate(D(), pointD());
        correctPointDisplacement(pointD());

        // Increment of displacement
        DD() = D() - D().oldTime();

        // Increment of point displacement
        pointDD() = pointD() - pointD().oldTime();

        // Velocity
        U() = fvc::ddt(D());
    }
    while (mesh().update());

    // Disable writing of the stress fields, as it is not calculated
    sigma().writeOpt() = IOobject::NO_WRITE;

    return true;
}


tmp<vectorField> mindlinPlateSolid::tractionBoundarySnGrad
(
    const vectorField& traction,
    const scalarField& pressure,
    const fvPatch& patch
) const
{
    notImplemented(type() + "::tractionBoundarySnGrad(...)");

    // Keep compiler happy
    return tmp<vectorField>();
}


void mindlinPlateSolid::setTraction
(
    const label interfaceI,
    const label patchID,
    const vectorField& faceZoneTraction
)
{
    // Map global field to patch field
    const vectorField patchTraction
    (
        globalPatches()[interfaceI].globalFaceToPatch(faceZoneTraction)
    );

    // Take normal component of the traction field
    // Note: p is the net pressure on the plate (from both sides)
    p_.primitiveFieldRef() =
        aMesh_.faceAreaNormals().primitiveField() & patchTraction;
}


void mindlinPlateSolid::writeFields(const Time& runTime)
{
    // Do not call solidModel::writeFields() as we do not want to write the
    // stress and strain fields

    physicsModel::writeFields(runTime);
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solidModels

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

#endif // OPENFOAM_COM

// ************************************************************************* //
