///////////////////////////////////////////////////////////////////////////////
//
// File: VelocityCorrectionSchemeWeakPressure.cpp
//
// For more information, please see: http://www.nektar.info
//
// The MIT License
//
// Copyright (c) 2006 Division of Applied Mathematics, Brown University (USA),
// Department of Aeronautics, Imperial College London (UK), and Scientific
// Computing and Imaging Institute, University of Utah (USA).
//
// Permission is hereby granted, free of charge, to any person obtaining a
// copy of this software and associated documentation files (the "Software"),
// to deal in the Software without restriction, including without limitation
// the rights to use, copy, modify, merge, publish, distribute, sublicense,
// and/or sell copies of the Software, and to permit persons to whom the
// Software is furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included
// in all copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
// OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL
// THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
// FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
// DEALINGS IN THE SOFTWARE.
//
// Description: Velocity Correction Scheme for the Incompressible
// Navier Stokes equations using Weak Pressure formulation
///////////////////////////////////////////////////////////////////////////////

#include <ILSNSSolver/EquationSystems/VelocityCorrectionSchemeWeakPressure.h>
#include <LibUtilities/BasicUtils/Timer.h>
#include <SolverUtils/Core/Misc.h>

#include <boost/algorithm/string.hpp>

namespace Nektar
{

std::string VCSWeakPressure::className =
    SolverUtils::GetEquationSystemFactory().RegisterCreatorFunction(
        "VCSWeakPressure", VCSWeakPressure::create);

std::string VCSWeakPressure::solverTypeLookupId =
    LibUtilities::SessionReader::RegisterEnumValue(
        "SolverType", "VCSWeakPressure", eVCSWeakPressure);

/**
 * Constructor. Creates ...
 *
 * \param
 * \param
 */
VCSWeakPressure::VCSWeakPressure(
    const LibUtilities::SessionReaderSharedPtr &pSession,
    const SpatialDomains::MeshGraphSharedPtr &pGraph)
    : UnsteadySystem(pSession, pGraph),
      VelocityCorrectionScheme(pSession, pGraph)
{
}

/**
 *
 */
void VCSWeakPressure::v_GenerateSummary(SolverUtils::SummaryList &s)
{
    UnsteadySystem::v_GenerateSummary(s);

    SolverUtils::AddSummaryItem(s, "Splitting Scheme",
                                "Velocity correction (weak press. form)");

    if (m_extrapolation->GetSubStepName().size())
    {
        SolverUtils::AddSummaryItem(s, "Substepping",
                                    m_extrapolation->GetSubStepName());
    }

    std::string dealias = m_homogen_dealiasing ? "Homogeneous1D" : "";
    if (m_specHP_dealiasing)
    {
        dealias += (dealias == "" ? "" : " + ") + std::string("spectral/hp");
    }
    if (dealias != "")
    {
        SolverUtils::AddSummaryItem(s, "Dealiasing", dealias);
    }

    std::string smoothing = m_useSpecVanVisc ? "spectral/hp" : "";
    if (m_useHomo1DSpecVanVisc && (m_HomogeneousType == eHomogeneous1D))
    {
        smoothing +=
            (smoothing == "" ? "" : " + ") + std::string("Homogeneous1D");
    }
    if (smoothing != "")
    {
        SolverUtils::AddSummaryItem(
            s, "Smoothing",
            "SVV (" + smoothing + " SVV (cut-off = " +
                boost::lexical_cast<std::string>(m_sVVCutoffRatio) +
                ", diff coeff = " +
                boost::lexical_cast<std::string>(m_sVVDiffCoeff) + ")");
    }

    if (m_useGJPStabilisation)
    {
        SolverUtils::AddSummaryItem(
            s, "GJP Stab. Impl.    ",
            m_session->GetSolverInfo("GJPStabilisation"));
        SolverUtils::AddSummaryItem(s, "GJP Stab. JumpScale", m_GJPJumpScale);

        if (boost::iequals(m_session->GetSolverInfo("GJPStabilisation"),
                           "Explicit"))
        {
            SolverUtils::AddSummaryItem(
                s, "GJP Normal Velocity",
                m_session->GetSolverInfo("GJPNormalVelocity"));
        }
    }
}

/**
 * Weak Forcing term for Poisson solver solver
 */
void VCSWeakPressure::v_SetUpPressureForcing(
    const Array<OneD, const Array<OneD, NekDouble>> &fields,
    Array<OneD, Array<OneD, NekDouble>> &Forcing, const NekDouble aii_Dt)
{

    int ncoeffs = m_pressure->GetNcoeffs();

    int phystot = m_pressure->GetTotPoints();
    int nvel    = m_velocity.size();
    Array<OneD, Array<OneD, NekDouble>> gradPhi(nvel);
    Array<OneD, Array<OneD, NekDouble>> IntNorm(nvel);
    Array<OneD, Array<OneD, NekDouble>> SurfTen(nvel);
    m_SurfTen = Array<OneD, Array<OneD, NekDouble>>(nvel);
    for (int i = 0; i < nvel; ++i)
    {
        gradPhi[i]   = Array<OneD, NekDouble>(phystot, 0.0);
        IntNorm[i]   = Array<OneD, NekDouble>(phystot, 0.0);
        SurfTen[i]   = Array<OneD, NekDouble>(phystot, 0.0);
        m_SurfTen[i] = Array<OneD, NekDouble>(phystot, 0.0);
    }
    for (int i = 0; i < nvel; ++i)
    {
        m_fields[nvel]->PhysDeriv(Nektar::MultiRegions::DirCartesianMap[i],
                                  m_fields[nvel]->GetPhys(), gradPhi[i]);
    }
    Array<OneD, NekDouble> gradPhiMag(phystot, 0.0);
    Array<OneD, NekDouble> tmp(phystot, 0.0);
    for (int i = 0; i < nvel; ++i)
    {
        Vmath::Vpow(phystot, gradPhi[i], 1, 2.0, tmp, 1);
        Vmath::Vadd(phystot, gradPhiMag, 1, tmp, 1, gradPhiMag, 1);
    }
    Vmath::Vsqrt(phystot, gradPhiMag, 1, gradPhiMag, 1);
    Vmath::Vabs(phystot, gradPhiMag, 1, gradPhiMag, 1);
    for (int i = 0; i < nvel; ++i)
    {
        Vmath::Vdiv(phystot, gradPhi[i], 1, gradPhiMag, 1, IntNorm[i], 1);
    }
    Array<OneD, NekDouble> divIntNorm(phystot, 0.0);
    Vmath::Zero(phystot, tmp, 1);
    for (int i = 0; i < nvel; ++i)
    {
        m_fields[nvel]->PhysDeriv(Nektar::MultiRegions::DirCartesianMap[i],
                                  IntNorm[i], tmp);
        Vmath::Vadd(phystot, divIntNorm, 1, tmp, 1, divIntNorm, 1);
    }
    m_fields[nvel + 1]->BwdTrans(m_fields[nvel + 1]->GetCoeffs(),
                                 m_fields[nvel + 1]->UpdatePhys());
    // Calculate Surface tension components
    for (int i = 0; i < nvel; ++i)
    {
        Vmath::Vmul(phystot, gradPhi[i], 1, divIntNorm, 1, SurfTen[i], 1);
        Vmath::Smul(phystot, m_sigma, SurfTen[i], 1, SurfTen[i], 1);
        Vmath::Vdiv(phystot, SurfTen[i], 1, m_fields[nvel + 1]->GetPhys(), 1,
                    SurfTen[i], 1);
        Vmath::Vcopy(phystot, SurfTen[i], 1, m_SurfTen[i], 1);
    }

    m_pressure->IProductWRTDerivBase(fields, Forcing[0]);
    // aii required since time integration scheme normalises against aii
    Vmath::Smul(ncoeffs, -1.0 / aii_Dt, Forcing[0], 1, Forcing[0], 1);
    // Divergence(weak) of Surface tension
    m_pressure->IProductWRTDerivBase(SurfTen, Forcing[1]);
    Vmath::Vadd(ncoeffs, Forcing[0], 1, Forcing[1], 1, Forcing[0], 1);

    /*
    Array<OneD, Array<OneD, NekDouble>> ubydt(nvel);
    for (int i = 0; i < nvel; ++i)
    {
      ubydt[i] = Array<OneD, NekDouble>(phystot,0.0);
      Vmath::Smul(phystot, -1.0/aii_Dt, fields[i], 1, ubydt[i], 1);
      Vmath::Vadd(phystot, ubydt[i], 1, SurfTen[i], 1, ubydt[i], 1);
    }
    m_pressure->IProductWRTDerivBase(ubydt, Forcing[0]);
    */
}

/**
 * Solve pressure system
 */
void VCSWeakPressure::v_SolvePressure(const Array<OneD, NekDouble> &Forcing)
{
    StdRegions::ConstFactorMap factors;
    StdRegions::VarCoeffMap varCoeffMap       = StdRegions::NullVarCoeffMap;
    MultiRegions::VarFactorsMap varFactorsMap = MultiRegions::NullVarFactorsMap;

    // Setup coefficient for equation
    factors[StdRegions::eFactorLambda] = 0.0;

    int nvel    = m_velocity.size();
    int phystot = m_fields[nvel + 1]->GetTotPoints();
    Array<OneD, NekDouble> InvRho(phystot, 0.0);
    m_fields[nvel + 1]->BwdTrans(m_fields[nvel + 1]->GetCoeffs(),
                                 m_fields[nvel + 1]->UpdatePhys());
    Vmath::Sdiv(phystot, 1.0, m_fields[nvel + 1]->GetPhys(), 1, InvRho, 1);
    varCoeffMap[StdRegions::eVarCoeffD00] = InvRho;
    varCoeffMap[StdRegions::eVarCoeffD11] = InvRho;

    /*
    // Solver Pressure Poisson Equation
    m_pressure->HelmSolve(Forcing, m_pressure->UpdateCoeffs(), factors,
                          StdRegions::NullVarCoeffMap,
                          MultiRegions::NullVarFactorsMap, NullNekDouble1DArray,
                          false);
    */

    auto gkey = m_pressure->HelmSolve(Forcing, m_pressure->UpdateCoeffs(),
                                      factors, varCoeffMap, varFactorsMap,
                                      NullNekDouble1DArray, false);
    m_pressure->UnsetGlobalLinSys(gkey, true);
    // Add presure to outflow bc if using convective like BCs
    m_extrapolation->AddPressureToOutflowBCs(m_kinvis);
}

} // namespace Nektar
