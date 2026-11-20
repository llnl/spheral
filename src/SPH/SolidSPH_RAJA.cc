//---------------------------------Spheral++----------------------------------//
// SolidSPHHydroBase -- The SPH/ASPH solid material hydrodynamic package for Spheral++.
//
// Created by JMO, Fri Jul 30 11:07:33 PDT 2010
//----------------------------------------------------------------------------//
#include "SPH/SolidSPH_RAJA.hh"
#include "FileIO/FileIO.hh"
#include "Utilities/NodeCoupling.hh"
#include "SPH/SPH.hh"
#include "Hydro/HydroFieldNames.hh"
#include "Strength/SolidFieldNames.hh"
#include "NodeList/SolidNodeList.hh"
#include "Strength/DeviatoricStressPolicy.hh"
#include "Strength/BulkModulusPolicy.hh"
#include "Strength/PlasticStrainPolicy.hh"
#include "Strength/ShearModulusPolicy.hh"
#include "Strength/YieldStrengthPolicy.hh"
#include "DataBase/State.hh"
#include "DataBase/StateDerivatives.hh"
#include "DataBase/IncrementState.hh"
#include "DataBase/ReplaceState.hh"
#include "DataBase/ReplaceBoundedState.hh"
#include "DataBase/updateStateFields.hh"
#include "ArtificialViscosity/ArtificialViscosity.hh"
#include "DataBase/DataBase.hh"
#include "Field/FieldList.hh"
#include "Field/NodeIterators.hh"
#include "Boundary/Boundary.hh"
#include "Neighbor/ConnectivityMap.hh"
#include "Neighbor/PairwiseField.hh"
#include "Utilities/timingUtilities.hh"
#include "Utilities/safeInv.hh"
#include "Utilities/range.hh"
#include "SolidMaterial/SolidEquationOfState.hh"
#include "Utilities/Timer.hh"
#include "Threading/ViewManager.hh"

#include <algorithm>
#include <fstream>
#include <map>
#include <vector>
#include <optional>
using std::vector;
using std::string;
using std::pair;
using std::make_pair;

namespace Spheral {

namespace {

//------------------------------------------------------------------------------
// Compute the artificial tensile stress correction tensor for the given 
// stress tensor
//------------------------------------------------------------------------------
SPHERAL_HOST_DEVICE
inline
Dim<1>::SymTensor
tensileStressCorrection(const Dim<1>::SymTensor& sigma) {
  if (sigma.xx() > 0.0) {
    return -sigma;
  } else {
    return Dim<1>::SymTensor::zero();
  }
}

SPHERAL_HOST_DEVICE
inline
Dim<2>::SymTensor
tensileStressCorrection(const Dim<2>::SymTensor& sigma) {
  const EigenStruct<2> eigen = sigma.eigenVectors();
  const double lambdax = eigen.eigenValues.x();
  const double lambday = eigen.eigenValues.y();
  Dim<2>::SymTensor result((lambdax > 0.0 ? -lambdax : 0.0), 0.0,
                           0.0,                              (lambday > 0.0 ? -lambday : 0.0));
  result.rotationalTransform(eigen.eigenVectors);
  return result;
}

SPHERAL_HOST_DEVICE
inline
Dim<3>::SymTensor
tensileStressCorrection(const Dim<3>::SymTensor& sigma) {
  const EigenStruct<3> eigen = sigma.eigenVectors();
  const double lambdax = eigen.eigenValues.x();
  const double lambday = eigen.eigenValues.y();
  const double lambdaz = eigen.eigenValues.z();
  Dim<3>::SymTensor result((lambdax > 0.0 ? -lambdax : 0.0), 0.0,                              0.0,
                           0.0,                              (lambday > 0.0 ? -lambday : 0.0), 0.0,
                           0.0,                              0.0,                              (lambdaz > 0.0 ? -lambdaz : 0.0));
  result.rotationalTransform(eigen.eigenVectors);
  return result;
}

}

//------------------------------------------------------------------------------
// Construct with the given artificial viscosity and kernels.
//------------------------------------------------------------------------------
template<typename Dimension>
SolidSPH_RAJA<Dimension>::
SolidSPH_RAJA(DataBase<Dimension>& dataBase,
              ArtificialViscosity<Dimension>& Q,
              const TableKernel<Dimension>& W,
              const TableKernel<Dimension>& WPi,
              const TableKernel<Dimension>& WGrad,
              const double cfl,
              const bool useVelocityMagnitudeForDt,
              const bool useNewAccelerationMagnitudeForDt,
              const bool compatibleEnergyEvolution,
              const bool evolveTotalEnergy,
              const bool gradhCorrection,
              const bool XSPH,
              const bool correctVelocityGradient,
              const bool sumMassDensityOverAllNodeLists,
              const MassDensityType densityUpdate,
              const double epsTensile,
              const double nTensile,
              const bool damageRelieveRubble,
              const bool strengthInDamage,
              const Vector& xmin,
              const Vector& xmax):
  SolidSPH<Dimension>(dataBase,
                      Q,
                      W,
                      WPi,
                      WGrad,
                      cfl,
                      useVelocityMagnitudeForDt,
                      useNewAccelerationMagnitudeForDt,
                      compatibleEnergyEvolution,
                      evolveTotalEnergy,
                      gradhCorrection,
                      XSPH,
                      correctVelocityGradient,
                      sumMassDensityOverAllNodeLists,
                      densityUpdate,
                      epsTensile,
                      nTensile,
                      damageRelieveRubble,
                      strengthInDamage,
                      xmin,
                      xmax) {
}

//------------------------------------------------------------------------------
// Determine the principle derivatives.
//------------------------------------------------------------------------------
template<typename Dimension>
void
SolidSPH_RAJA<Dimension>::
evaluateDerivatives(const typename Dimension::Scalar time,
                    const typename Dimension::Scalar dt,
                    const DataBase<Dimension>& dataBase,
                    const State<Dimension>& state,
                    StateDerivatives<Dimension>& derivatives) const {

  visitArtificialViscosity(this->artificialViscosity().variantView(),
                           [&](const auto& Qview) {
                             this->evaluateDerivativesImpl(time, dt, dataBase, state,
                                                           derivatives, Qview);
                           });
}
  
//------------------------------------------------------------------------------
// Determine the principle derivatives.
//------------------------------------------------------------------------------
template<typename Dimension>
template<typename QType>
void
SolidSPH_RAJA<Dimension>::
evaluateDerivativesImpl(const typename Dimension::Scalar /*time*/,
                        const typename Dimension::Scalar dt,
                        const DataBase<Dimension>& dataBase,
                        const State<Dimension>& state,
                        StateDerivatives<Dimension>& derivs,
                        QType Q) const {

  TIME_BEGIN("SolidSPHevalDerivs_RAJA");
  TIME_BEGIN("SolidSPHevalDerivs_initial_RAJA");

  using QPiType = typename QType::ReturnType;

  // Prepare the ViewManagers
  ViewManager<Dimension> stateMgr(state);
  ViewManager<Dimension> derivsMgr(derivs);

  // The kernels and such.
  const auto& W = this->kernel();
  const auto& WQ = this->PiKernel();
  const auto& WG = this->GradKernel();
  auto W_view = W.view();
  auto WQ_view = WQ.view();
  auto WG_view = WG.view();
  const auto  oneKernelQ = (W == WQ);
  const auto  oneKernelG = (W == WG);
  stateMgr.enroll(W_view);
  stateMgr.enroll(WQ_view);
  stateMgr.enroll(WG_view);

  // A few useful constants we'll use in the following loop.
  const auto tiny = 1.0e-30;
  const auto W0 = W(0.0, 1.0);
  const auto WQ0 = WQ(0.0, 1.0);
  const auto epsTensile = this->epsilonTensile();
  const auto compatibleEnergy = this->compatibleEnergyEvolution();
  const auto evolveTotalEnergy = this->evolveTotalEnergy();
  const auto XSPH = this->XSPH();

  // The connectivity.
  const auto& connectivityMap = dataBase.connectivityMap();
  const auto& nodeLists = connectivityMap.nodeLists();
  const auto numNodeLists = nodeLists.size();
  const auto& pairs_v = connectivityMap.nodePairList();
  auto pairs = pairs_v.view();
  const auto npairs = pairs.size();
  // const auto& coupling = connectivityMap.coupling();
  stateMgr.enroll(pairs);

  // Get the state and derivative FieldLists.
  // State FieldLists.
  auto mass = stateMgr.fields(HydroFieldNames::mass, 0.0);
  auto position = stateMgr.fields(HydroFieldNames::position, Vector::zero());
  auto velocity = stateMgr.fields(HydroFieldNames::velocity, Vector::zero());
  auto massDensity = stateMgr.fields(HydroFieldNames::massDensity, 0.0);
  auto specificThermalEnergy = stateMgr.fields(HydroFieldNames::specificThermalEnergy, 0.0);
  auto H = stateMgr.fields(HydroFieldNames::H, SymTensor::zero());
  auto pressure = stateMgr.fields(HydroFieldNames::pressure, 0.0);
  auto soundSpeed = stateMgr.fields(HydroFieldNames::soundSpeed, 0.0);
  auto S = stateMgr.fields(SolidFieldNames::deviatoricStress, SymTensor::zero());
  auto mu = stateMgr.fields(SolidFieldNames::shearModulus, 0.0);
  auto damage = stateMgr.fields(SolidFieldNames::tensorDamage, SymTensor::zero());
  auto pTypes = stateMgr.fields(SolidFieldNames::particleTypes, int(0));
  auto fragID = stateMgr.fields(SolidFieldNames::fragmentIDs, int(0));
  auto omega = stateMgr.fields(HydroFieldNames::omegaGradh, 0.0);
  auto fClQ = stateMgr.fields(HydroFieldNames::ArtificialViscousClMultiplier, 0.0, true);
  auto fCqQ = stateMgr.fields(HydroFieldNames::ArtificialViscousCqMultiplier, 0.0, true);
  auto DvDxQ = stateMgr.fields(HydroFieldNames::ArtificialViscosityVelocityGradient, Tensor::zero(), true);
  CHECK(mass.size() == numNodeLists);
  CHECK(position.size() == numNodeLists);
  CHECK(velocity.size() == numNodeLists);
  CHECK(massDensity.size() == numNodeLists);
  CHECK(specificThermalEnergy.size() == numNodeLists);
  CHECK(H.size() == numNodeLists);
  CHECK(pressure.size() == numNodeLists);
  CHECK(soundSpeed.size() == numNodeLists);
  CHECK(omega.size() == numNodeLists);
  CHECK(S.size() == numNodeLists);
  CHECK(mu.size() == numNodeLists);
  CHECK(damage.size() == numNodeLists);
  CHECK(pTypes.size() == numNodeLists);
  CHECK(fragID.size() == numNodeLists);
  CHECK(fClQ.size() == 0 or fClQ.size() == numNodeLists);
  CHECK(fCqQ.size() == 0 or fCqQ.size() == numNodeLists);
  CHECK(DvDxQ.size() == 0 or DvDxQ.size() == numNodeLists);

  // Derivative FieldLists.
  auto rhoSum = derivsMgr.fields(ReplaceState<Dimension, Scalar>::prefix() + HydroFieldNames::massDensity, 0.0);
  auto DxDt = derivsMgr.fields(IncrementState<Dimension, Vector>::prefix() + HydroFieldNames::position, Vector::zero());
  auto DrhoDt = derivsMgr.fields(IncrementState<Dimension, Scalar>::prefix() + HydroFieldNames::massDensity, 0.0);
  auto DvDt = derivsMgr.fields(HydroFieldNames::hydroAcceleration, Vector::zero());
  auto DepsDt = derivsMgr.fields(IncrementState<Dimension, Scalar>::prefix() + HydroFieldNames::specificThermalEnergy, 0.0);
  auto DvDx = derivsMgr.fields(HydroFieldNames::velocityGradient, Tensor::zero());
  auto localDvDx = derivsMgr.fields(HydroFieldNames::internalVelocityGradient, Tensor::zero());
  auto M = derivsMgr.fields(HydroFieldNames::M_SPHCorrection, Tensor::zero());
  auto localM = derivsMgr.fields("local " + HydroFieldNames::M_SPHCorrection, Tensor::zero());
  auto effViscousPressure = derivsMgr.fields(HydroFieldNames::effectiveViscousPressure, 0.0);
  auto viscousLinearCoefficient = derivsMgr.fields(HydroFieldNames::viscousLinearCoefficient, 0.0);
  auto viscousQuadraticPressure = derivsMgr.fields(HydroFieldNames::viscousQuadraticPressure, 0.0);
  auto maxViscousPressure = derivsMgr.fields(HydroFieldNames::maxViscousPressure, 0.0);
  auto rhoSumCorrection = derivsMgr.fields(HydroFieldNames::massDensityCorrection, 0.0);
  auto XSPHWeightSum = derivsMgr.fields(HydroFieldNames::XSPHWeightSum, 0.0);
  auto XSPHDeltaV = derivsMgr.fields(HydroFieldNames::XSPHDeltaV, Vector::zero());
  auto DSDt = derivsMgr.fields(IncrementState<Dimension, SymTensor>::prefix() + SolidFieldNames::deviatoricStress, SymTensor::zero());
  auto pairAccelerations = derivsMgr.template get<PairAccelerationsType>(HydroFieldNames::pairAccelerations);
  CHECK(rhoSum.size() == numNodeLists);
  CHECK(DxDt.size() == numNodeLists);
  CHECK(DrhoDt.size() == numNodeLists);
  CHECK(DvDt.size() == numNodeLists);
  CHECK(DepsDt.size() == numNodeLists);
  CHECK(DvDx.size() == numNodeLists);
  CHECK(localDvDx.size() == numNodeLists);
  CHECK(M.size() == numNodeLists);
  CHECK(localM.size() == numNodeLists);
  CHECK(maxViscousPressure.size() == numNodeLists);
  CHECK(effViscousPressure.size() == numNodeLists);
  CHECK(viscousLinearCoefficient.size() == numNodeLists);
  CHECK(viscousQuadraticPressure.size() == numNodeLists);
  CHECK(XSPHWeightSum.size() == numNodeLists);
  CHECK(XSPHDeltaV.size() == numNodeLists);
  CHECK((compatibleEnergy and pairAccelerations.size() == npairs) or not compatibleEnergy);

  // The scale for the tensile correction.
  const auto  nPerh = nodeLists[0]->nodesPerSmoothingScale();
  const auto  WnPerh = W(1.0/nPerh, 1.0);
  bool CorrectVelocityGradient = this->mCorrectVelocityGradient;
  TIME_END("SolidSPHevalDerivs_initial_RAJA");

  // Walk all the interacting pairs.
  TIME_BEGIN("SolidSPHevalDerivs_pairs_RAJA");
  {
    RAJA::forall<EXEC_POLICY>(TRS_UINT(0u, npairs),
    [=] SPHERAL_HOST_DEVICE (size_t kk) {
      const size_t i = pairs[kk].i_node;
      const size_t j = pairs[kk].j_node;
      const size_t nodeListi = pairs[kk].i_list;
      const size_t nodeListj = pairs[kk].j_list;

      // Get the state for node i.
      const auto& ri = position(nodeListi, i);
      const auto  mi = mass(nodeListi, i);
      const auto& vi = velocity(nodeListi, i);
      const auto  rhoi = massDensity(nodeListi, i);
      const auto  Pi = pressure(nodeListi, i);
      const auto& Hi = H(nodeListi, i);
      const auto  ci = soundSpeed(nodeListi, i);
      const auto  omegai = omega(nodeListi, i);
      const auto& Si = S(nodeListi, i);
      const auto  Hdeti = Hi.Determinant();
      const auto  safeOmegai = safeInv(omegai, tiny);
      const auto  pTypei = pTypes(nodeListi, i);
      const auto  fragIDi = fragID(nodeListi, i);
      CHECK(mi > 0.0);
      CHECK(rhoi > 0.0);
      CHECK(Hdeti > 0.0);

      auto& rhoSumi = rhoSum(nodeListi, i);
      auto& DvDti = DvDt(nodeListi, i);
      auto& DepsDti = DepsDt(nodeListi, i);
      auto& DvDxi = DvDx(nodeListi, i);
      auto& localDvDxi = localDvDx(nodeListi, i);
      auto& Mi = M(nodeListi, i);
      auto& localMi = localM(nodeListi, i);
      auto& maxViscousPressurei = maxViscousPressure(nodeListi, i);
      auto& effViscousPressurei = effViscousPressure(nodeListi, i);
      auto& viscousLinearCoefficienti = viscousLinearCoefficient(nodeListi, i);
      auto& viscousQuadraticPressurei = viscousQuadraticPressure(nodeListi, i);
      auto& rhoSumCorrectioni = rhoSumCorrection(nodeListi, i);
      auto& XSPHWeightSumi = XSPHWeightSum(nodeListi, i);
      auto& XSPHDeltaVi = XSPHDeltaV(nodeListi, i);

      // Get the state for node j
      const auto& rj = position(nodeListj, j);
      const auto  mj = mass(nodeListj, j);
      const auto& vj = velocity(nodeListj, j);
      const auto  rhoj = massDensity(nodeListj, j);
      const auto  Pj = pressure(nodeListj, j);
      const auto& Hj = H(nodeListj, j);
      const auto  cj = soundSpeed(nodeListj, j);
      const auto  omegaj = omega(nodeListj, j);
      const auto& Sj = S(nodeListj, j);
      const auto  Hdetj = Hj.Determinant();
      const auto  safeOmegaj = safeInv(omegaj, tiny);
      const auto  pTypej = pTypes(nodeListj, j);
      const auto  fragIDj = fragID(nodeListj, j);
      CHECK(mj > 0.0);
      CHECK(rhoj > 0.0);
      CHECK(Hdetj > 0.0);

      auto& rhoSumj = rhoSum(nodeListj, j);
      auto& DvDtj = DvDt(nodeListj, j);
      auto& DepsDtj = DepsDt(nodeListj, j);
      auto& DvDxj = DvDx(nodeListj, j);
      auto& localDvDxj = localDvDx(nodeListj, j);
      auto& Mj = M(nodeListj, j);
      auto& localMj = localM(nodeListj, j);
      auto& maxViscousPressurej = maxViscousPressure(nodeListj, j);
      auto& effViscousPressurej = effViscousPressure(nodeListj, j);
      auto& viscousLinearCoefficientj = viscousLinearCoefficient(nodeListj, j);
      auto& viscousQuadraticPressurej = viscousQuadraticPressure(nodeListj, j);
      auto& rhoSumCorrectionj = rhoSumCorrection(nodeListj, j);
      auto& XSPHWeightSumj = XSPHWeightSum(nodeListj, j);
      auto& XSPHDeltaVj = XSPHDeltaV(nodeListj, j);

      // Flag if this is a contiguous material pair or not.
      const auto sameMatij = true; // (nodeListi == nodeListj and fragIDi == fragIDj);

      // Flag if at least one particle is free (0).
      const auto freeParticle = (pTypei == 0 or pTypej == 0);

      // Flag to turn off forces between different fragments,
      // only if the two particles are moving away from each other.
      auto fragdir = true;
      if (fragIDi != fragIDj) {
        const auto rdiff = ri-rj;
        const auto vdiff = vi-vj;
        const auto vdot = vdiff.dot(rdiff);
        if (vdot > 0.0) {
          fragdir = false;
        }
      }

      // Determine how we're applying damage.
      const auto fDij = pairs[kk].f_couple;

      // Node displacement.
      const auto rij = ri - rj;
      const auto etai = Hi*rij;
      const auto etaj = Hj*rij;
      const auto etaMagi = etai.magnitude();
      const auto etaMagj = etaj.magnitude();
      const auto etaiUnit = etai*safeInvVar(etaMagi);
      const auto etajUnit = etaj*safeInvVar(etaMagj);
      CHECK(etaMagi >= 0.0);
      CHECK(etaMagj >= 0.0);

      // Symmetrized kernel weight and gradient.
      Scalar Wi, Wj, gWi, gWj;
      W_view.kernelAndGradValue(etaMagi, Hdeti, Wi, gWi);
      W_view.kernelAndGradValue(etaMagj, Hdetj, Wj, gWj);
      Vector gradWi = gWi*Hi*etaiUnit;
      Vector gradWj = gWj*Hj*etajUnit;
      Scalar WQi, WQj;
      Vector gradWQi, gradWQj;
      if (oneKernelQ) {
        WQi = Wi;
        WQj = Wj;
        gradWQi = gradWi;
        gradWQj = gradWj;
      } else {
        Scalar gWQi, gWQj;
        WQ_view.kernelAndGradValue(etaMagi, Hdeti, WQi, gWQi);
        WQ_view.kernelAndGradValue(etaMagj, Hdetj, WQj, gWQj);
        gradWQi = gWQi*Hi*etaiUnit;
        gradWQj = gWQj*Hj*etajUnit;
      }
      Vector gradWGi, gradWGj;
      if (oneKernelG) {
        gradWGi = gradWi;
        gradWGj = gradWj;
      } else {
        gradWGi = Hi*etaiUnit * WG_view.gradValue(etaMagi, Hdeti);
        gradWGj = Hj*etajUnit * WG_view.gradValue(etaMagj, Hdetj);
      }
      // Compute the pair-wise artificial viscosity.
      const auto vij = vi - vj;
      QPiType QPiij(0.0);
      QPiType QPiji(0.0);
      Scalar Qi = 0.0;
      Scalar Qj = 0.0;
      Scalar Qli, Qlj, Qqi, Qqj;
      QPiijWithScalarSplit<Dimension>(Q, Qli, Qlj, Qqi, Qqj, QPiij, QPiji, Qi, Qj,
              nodeListi, i, nodeListj, j,
              ri, Hi, etai, vi, rhoi, ci,  
              rj, Hj, etaj, vj, rhoj, cj,
              fClQ, fCqQ, DvDxQ);
      // Contribution to the sum density (only if the same material).
      if (nodeListi == nodeListj) {
        GPUUtils::AtomicAddOp::apply(&rhoSumi, mj*Wi);
        GPUUtils::AtomicAddOp::apply(&rhoSumj, mi*Wj);
      }

      // Contribution to the sum density correction
      GPUUtils::AtomicAddOp::apply(&rhoSumCorrectioni, mj*WQi / rhoj);
      GPUUtils::AtomicAddOp::apply(&rhoSumCorrectionj, mi*WQj / rhoi);

      const auto Qacci = 0.5*(QPiij*gradWQi);
      const auto Qaccj = 0.5*(QPiji*gradWQj);
      const auto workQi = vij.dot(Qacci);
      const auto workQj = vij.dot(Qaccj);
      GPUUtils::AtomicMaxOp::apply(&maxViscousPressurei, Qi);
      GPUUtils::AtomicMaxOp::apply(&maxViscousPressurej, Qj);
      GPUUtils::AtomicAddOp::apply(&effViscousPressurei, mj*Qi*WQi/rhoj);
      GPUUtils::AtomicAddOp::apply(&viscousLinearCoefficienti, mj*Qli*WQi/rhoj);
      GPUUtils::AtomicAddOp::apply(&viscousQuadraticPressurei, mj*Qqi*WQi/rhoj);
      GPUUtils::AtomicAddOp::apply(&effViscousPressurej, mi*Qj*WQj/rhoi);
      GPUUtils::AtomicAddOp::apply(&viscousLinearCoefficientj, mi*Qlj*WQj/rhoi);
      GPUUtils::AtomicAddOp::apply(&viscousQuadraticPressurej, mi*Qqj*WQj/rhoi);
      // Compute the stress tensors.
      SymTensor sigmai, sigmaj;
      if (sameMatij) {
        sigmai = fDij*Si - Pi * SymTensor::one();
        sigmaj = fDij*Sj - Pj * SymTensor::one();
      } else {
        sigmai = -Pi * SymTensor::one();
        sigmaj = -Pj * SymTensor::one();
      }

      // Compute the tensile correction to add to the stress as described in 
      // Gray, Monaghan, & Swift (Comput. Methods Appl. Mech. Eng., 190, 2001)
      const auto Ri = epsTensile*FastMath::pow4(Wi/(Hdeti*WnPerh))*tensileStressCorrection(sigmai);
      const auto Rj = epsTensile*FastMath::pow4(Wj/(Hdetj*WnPerh))*tensileStressCorrection(sigmaj);
      sigmai += Ri;
      sigmaj += Rj;

      // Acceleration.
      CHECK(rhoi > 0.0);
      CHECK(rhoj > 0.0);
      SymTensor sigmarhoi = safeOmegai*sigmai/(rhoi*rhoi);
      SymTensor sigmarhoj = safeOmegaj*sigmaj/(rhoj*rhoj);
      const auto deltaDvDt = sigmarhoi*gradWi + sigmarhoj*gradWj - Qacci - Qaccj;
      if (freeParticle && fragdir) {
        DvDti.atomicAdd(mj*deltaDvDt);
        DvDtj.atomicSub(mi*deltaDvDt);
      }
      if (compatibleEnergy) pairAccelerations[kk] = mj*deltaDvDt;  // Acceleration for i (j anti-symmetric)

      // Pair-wise portion of grad velocity.
      const auto deltaDvDxi = fDij * vij.dyad(gradWGi);
      const auto deltaDvDxj = fDij * vij.dyad(gradWGj);

      // Specific thermal energy evolution.
      GPUUtils::AtomicSubOp::apply(&DepsDti,
                                         mj*(sigmarhoi.doubledot(deltaDvDxi.Symmetric()) - workQi));
      GPUUtils::AtomicSubOp::apply(&DepsDtj,
                                         mi*(sigmarhoj.doubledot(deltaDvDxj.Symmetric()) - workQj));

      // Velocity gradient.
      DvDxi.atomicSub(mj*deltaDvDxi);
      DvDxj.atomicSub(mi*deltaDvDxj);
      if (sameMatij) {
        localDvDxi.atomicSub(mj*deltaDvDxi);
        localDvDxj.atomicSub(mi*deltaDvDxj);
      }

      // Estimate of delta v (for XSPH).
      if (XSPH and sameMatij) {
        const auto wXSPHij = 0.5*(mi/rhoi*Wi + mj/rhoj*Wj);
        GPUUtils::AtomicAddOp::apply(&XSPHWeightSumi, wXSPHij);
        GPUUtils::AtomicAddOp::apply(&XSPHWeightSumj, wXSPHij);
        XSPHDeltaVi.atomicSub(wXSPHij*vij);
        XSPHDeltaVj.atomicAdd(wXSPHij*vij);
      }

      // Linear gradient correction term.
      Mi.atomicSub(mj*rij.dyad(gradWGi));
      Mj.atomicSub(mi*rij.dyad(gradWGj));
      if (sameMatij) {
        localMi.atomicSub(mj*rij.dyad(gradWGi));
        localMj.atomicSub(mi*rij.dyad(gradWGj));
      }

    }); // loop over pairs
  }
  TIME_END("SolidSPHevalDerivs_pairs_RAJA");

  // Finish up the derivatives for each point.
  TIME_BEGIN("SolidSPHevalDerivs_final_RAJA");
  for (auto nodeListi = 0u; nodeListi < numNodeLists; ++nodeListi) {
    const auto ni = nodeLists[nodeListi]->numInternalNodes();

    // // Check if we can identify a reference density.
    // auto rho0 = 0.0;
    // try {
    //   rho0 = dynamic_cast<const SolidEquationOfState<Dimension>&>(dynamic_cast<const FluidNodeList<Dimension>&>(nodeList).equationOfState()).referenceDensity();
    //   // cerr << "Setting reference density to " << rho0 << endl;
    // } catch(...) {
    //   // cerr << "BLAGO!" << endl;
    // }

    RAJA::forall<EXEC_POLICY>(TRS_UINT(0u, ni),
    [=] SPHERAL_HOST_DEVICE (size_t i) {

      // Get the state for node i.
      const auto& mi = mass(nodeListi, i);
      const auto& vi = velocity(nodeListi, i);
      const auto& rhoi = massDensity(nodeListi, i);
      const auto& Hi = H(nodeListi, i);
      const auto& Si = S(nodeListi, i);
      const auto& mui = mu(nodeListi, i);
      const auto  Hdeti = Hi.Determinant();
      //const auto  numNeighborsi = connectivityMap.numNeighborsForNode(nodeListi, i);
      CHECK(mi > 0.0);
      CHECK(rhoi > 0.0);
      CHECK(Hdeti > 0.0);

      auto& rhoSumi = rhoSum(nodeListi, i);
      auto& DxDti = DxDt(nodeListi, i);
      auto& DrhoDti = DrhoDt(nodeListi, i);
      auto& DvDti = DvDt(nodeListi, i);
      auto& DepsDti = DepsDt(nodeListi, i);
      auto& DvDxi = DvDx(nodeListi, i);
      auto& localDvDxi = localDvDx(nodeListi, i);
      auto& Mi = M(nodeListi, i);
      auto& localMi = localM(nodeListi, i);
      auto& effViscousPressurei = effViscousPressure(nodeListi, i);
      auto& viscousLinearCoefficienti = viscousLinearCoefficient(nodeListi, i);
      auto& viscousQuadraticPressurei = viscousQuadraticPressure(nodeListi, i);
      auto& rhoSumCorrectioni = rhoSumCorrection(nodeListi, i);
      auto& XSPHWeightSumi = XSPHWeightSum(nodeListi, i);
      auto& XSPHDeltaVi = XSPHDeltaV(nodeListi, i);
      auto& DSDti = DSDt(nodeListi, i);

      // Add the self-contribution to density sum.
      rhoSumi += mi*W0*Hdeti;

      // Add the self-contribution to density sum correction.
      rhoSumCorrectioni += mi*WQ0*Hdeti/rhoi ;

      // Correct the effective viscous pressure.
      effViscousPressurei /= rhoSumCorrectioni ;
      viscousLinearCoefficienti /= rhoSumCorrectioni ;
      viscousQuadraticPressurei /= rhoSumCorrectioni ;

      // Finish the gradient of the velocity.
      CHECK(rhoi > 0.0);
      if (CorrectVelocityGradient and
          std::abs(Mi.Determinant()) > 1.0e-10) { // and
          //numNeighborsi > Dimension::pownu(2)) {
        Mi = Mi.Inverse();
        DvDxi = DvDxi*Mi;
      } else {
        DvDxi /= rhoi;
      }
      if (CorrectVelocityGradient and
          std::abs(localMi.Determinant()) > 1.0e-10) {// and
        //numNeighborsi > Dimension::pownu(2)) {
        localMi = localMi.Inverse();
        localDvDxi = localDvDxi*localMi;
      } else {
        localDvDxi /= rhoi;
      }

      // Evaluate the continuity equation.
      DrhoDti = -rhoi*DvDxi.Trace();

      // If needed finish the total energy derivative.
      if (evolveTotalEnergy) DepsDti = mi*(vi.dot(DvDti) + DepsDti);

      // Determine the position evolution, based on whether we're doing XSPH or not.
      DxDti = vi;
      if (XSPH) {
        CHECK(XSPHWeightSumi >= 0.0);
        XSPHWeightSumi += Hdeti*mi/rhoi*W0 + 1.0e-30;
        DxDti += XSPHDeltaVi/XSPHWeightSumi;
      }

      // Determine the deviatoric stress evolution.
      const auto deformation = localDvDxi.Symmetric();
      const auto spin = localDvDxi.SkewSymmetric();
      const auto deviatoricDeformation = deformation - deformation.Trace()/3.0*SymTensor::one();
      const auto spinCorrection = (spin*Si - Si*spin).Symmetric();
      DSDti = spinCorrection + 2.0*mui*deviatoricDeformation;

      // Optionally use damage to ramp down stress on damaged material.
      // const auto Di = max(0.0, min(1.0, damage(nodeListi, i).Trace() - 1.0));
      // Hideali = (1.0 - Di)*Hideali + Di*mHfield0(nodeListi, i);
      // DHDti = (1.0 - Di)*DHDti + Di*(mHfield0(nodeListi, i) - Hi)*0.25/dt;

      // // We also adjust the density evolution in the presence of damage.
      // if (rho0 > 0.0) DrhoDti = (1.0 - Di)*DrhoDti - Di * 0.05*(rhoi - rho0)*ci*Hi.Trace()/Dimension::nDim;

      // // In the presence of damage, add a term to reduce the stress on this point.
      // DSDti = (1.0 - Di)*DSDti - 0.25/dt*Di*Si;
    });
  }
  derivsMgr.move(chai::CPU);
  TIME_END("SolidSPHevalDerivs_final_RAJA");
  TIME_END("SolidSPHevalDerivs_RAJA");
}

}
