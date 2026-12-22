// Debug log printing can be quickly enabled for this unit test by uncommenting the
// definition below even if Spheral was not configured w/ SPHERAL_ENABLE_LOGGER=On.
// #define SPHERAL_ENABLE_LOGGER

#include "chai/ExecutionSpaces.hpp"
#include "chai/Types.hpp"
#include "test-basic-exec-policies.hh"
#include "test-utilities.hh"

#include "NodeList/NodeList.hh"
#include "ArtificialViscosity/LimitedMonaghanGingoldViscosity.hh"
#include "ArtificialViscosity/ArtificialViscosityVariant.hh"
#include "Kernel/TableKernel.hh"
#include "Kernel/WendlandC4Kernel.hh"
#include <Utilities/Logger.hh>

using Scalar = Spheral::Dim<3>::Scalar;
using TableKernel3D = Spheral::TableKernel<Spheral::Dim<3>>;
using WC4Kernel3D = Spheral::WendlandC4Kernel<Spheral::Dim<3>>;
using NodeList_t = Spheral::NodeList<Spheral::Dim<3>>;
using LimMonGArtVisc = Spheral::LimitedMonaghanGingoldViscosity<Spheral::Dim<3>>;
using LimMonGArtView = Spheral::LimitedMonaghanGingoldViscosityView<Spheral::Dim<3>>;

class ArtViscTest : public ::testing::Test {
public:
  ArtViscTest() {
    Spheral::GPUUtils::initGPUs();
  }
};

// Setting up G Test for ArtificialViscosity
TYPED_TEST_SUITE_P(ArtViscTypedTest);
template <typename T> class ArtViscTypedTest : public ArtViscTest {};

// Test copy and assignment constructors
GPU_TYPED_TEST_P(ArtViscTypedTest, InitTests) {
  WC4Kernel3D w_kernel;
  TableKernel3D t_kernel(w_kernel, 200);
  Scalar kernelExtent = t_kernel.kernelExtent();
  Scalar Cl = kernelExtent;
  Scalar Cq = 2.0*std::pow(0.5*kernelExtent, 2);
  Scalar etaCF = 0.5;
  Scalar etaFF = 0.3;
  bool linear = true;
  bool quad = false;
  // Initialize with certain variables
  LimMonGArtVisc Q(Cl, Cq, t_kernel, linear, quad, etaCF, etaFF);
  {
    // NOTE: Views cannot persist when value class is modified
    auto Qview = Q.view();

    // Test if initialized variables are set properly
    SPHERAL_ASSERT_FLOAT_EQ(Q.etaCritFrac(), etaCF);
    SPHERAL_ASSERT_FLOAT_EQ(Qview.etaCritFrac(), etaCF);
    SPHERAL_ASSERT_FLOAT_EQ(Qview.Cl(), Cl);
    SPHERAL_ASSERT_EQ(Qview.linearInExpansion(), linear);
    EXEC_IN_SPACE_BEGIN(TypeParam)
      SPHERAL_ASSERT_FLOAT_EQ(Qview.Cl(), Cl);
      SPHERAL_ASSERT_FLOAT_EQ(Qview.etaCritFrac(), etaCF);
      SPHERAL_ASSERT_EQ(Qview.linearInExpansion(), linear);
    EXEC_IN_SPACE_END()
  }
  // Modify variables in the value class
  Cl = 11.5; Cq = 12.5; linear = false; etaCF = 1.3;
  Q.Cl(Cl);
  Q.Cq(Cq);
  Q.linearInExpansion(linear);
  Q.etaCritFrac(etaCF);

  // Test that the value and view classes are properly updated
  {
    // Get new views since the value class was modified
    auto Qview = Q.view();

    SPHERAL_ASSERT_FLOAT_EQ(Q.etaCritFrac(), etaCF);
    SPHERAL_ASSERT_FLOAT_EQ(Qview.etaCritFrac(), etaCF);
    SPHERAL_ASSERT_FLOAT_EQ(Qview.Cl(), Cl);
    SPHERAL_ASSERT_EQ(Qview.linearInExpansion(), linear);
    EXEC_IN_SPACE_BEGIN(TypeParam)
      SPHERAL_ASSERT_FLOAT_EQ(Qview.Cl(), Cl);
      SPHERAL_ASSERT_FLOAT_EQ(Qview.etaCritFrac(), etaCF);
      SPHERAL_ASSERT_EQ(Qview.linearInExpansion(), linear);
    EXEC_IN_SPACE_END()
   }
}

/// @brief Check the split against separate alpha-only and beta-only evaluations.
template<typename QView>
SPHERAL_HOST_DEVICE
void checkScalarViscositySplit(const QView& Q,
                              const Spheral::FieldListView<Spheral::Dim<3>, Scalar>& fCl,
                              const Spheral::FieldListView<Spheral::Dim<3>, Scalar>& fCq,
                              const Spheral::FieldListView<Spheral::Dim<3>, Spheral::Dim<3>::Tensor>& gradient,
                              const Scalar ci, const Scalar cj, const Scalar velocity) {
  using Dimension = Spheral::Dim<3>;
  const auto xi = Dimension::Vector(0.0, 0.0, 0.0);
  const auto xj = Dimension::Vector(1.0, 0.0, 0.0);
  const auto vi = Dimension::Vector(velocity, 0.0, 0.0);
  const auto vj = Dimension::Vector::zero();
  const auto H = Dimension::SymTensor::one();
  const auto eta = xi - xj;
  const Scalar rhoi = 2.0, rhoj = 3.0;
  Scalar Pi, Pj, Qi, Qj, Qli, Qlj, Qqi, Qqj;
  Spheral::QPiijWithScalarSplit<Dimension>(Q, Qli, Qlj, Qqi, Qqj, Pi, Pj, Qi, Qj,
                                          0u, 0u, 0u, 1u,
                                          xi, H, eta, vi, rhoi, ci,
                                          xj, H, eta, vj, rhoj, cj,
                                          fCl, fCq, gradient);
  SPHERAL_ASSERT_FLOAT_EQ(ci*Qli + Qqi, Qi);
  SPHERAL_ASSERT_FLOAT_EQ(cj*Qlj + Qqj, Qj);
  SPHERAL_ASSERT_FLOAT_EQ(Pi*rhoi*rhoi, Qi);
  SPHERAL_ASSERT_FLOAT_EQ(Pj*rhoj*rhoj, Qj);

  auto linearOnly = Q;
  linearOnly.Cq(0.0);
  Scalar Plini, Plinj, Qlini, Qlinj;
  linearOnly.QPiij(Plini, Plinj, Qlini, Qlinj, 0u, 0u, 0u, 1u,
                   xi, H, eta, vi, rhoi, ci, xj, H, eta, vj, rhoj, cj,
                   fCl, fCq, gradient);
  SPHERAL_ASSERT_FLOAT_EQ(ci*Qli, Qlini);
  SPHERAL_ASSERT_FLOAT_EQ(cj*Qlj, Qlinj);

  auto quadraticOnly = Q;
  quadraticOnly.Cl(0.0);
  Scalar Pquadi, Pquadj, Qquadi, Qquadj;
  quadraticOnly.QPiij(Pquadi, Pquadj, Qquadi, Qquadj, 0u, 0u, 0u, 1u,
                      xi, H, eta, vi, rhoi, ci, xj, H, eta, vj, rhoj, cj,
                      fCl, fCq, gradient);
  SPHERAL_ASSERT_FLOAT_EQ(Qqi, Qquadi);
  SPHERAL_ASSERT_FLOAT_EQ(Qqj, Qquadj);
}

GPU_TYPED_TEST_P(ArtViscTypedTest, ScalarSplit) {
  using Dimension = Spheral::Dim<3>;
  using Tensor = Dimension::Tensor;
  NodeList_t nodes("viscosity split", 2, 0);
  Spheral::FieldList<Dimension, Scalar> fCl(Spheral::FieldStorageType::CopyFields);
  Spheral::FieldList<Dimension, Scalar> fCq(Spheral::FieldStorageType::CopyFields);
  Spheral::FieldList<Dimension, Tensor> gradient(Spheral::FieldStorageType::CopyFields);
  fCl.appendNewField("linear multiplier", nodes, 0.5);
  fCq.appendNewField("quadratic multiplier", nodes, 0.75);
  gradient.appendNewField("gradient", nodes, -0.25*Tensor::one());
  fCl(0, 1) = 1.5;
  fCq(0, 1) = 1.25;
  const auto fClView = fCl.view();
  const auto fCqView = fCq.view();
  const auto gradientView = gradient.view();
  EXEC_IN_SPACE_BEGIN(TypeParam)
    Spheral::MonaghanGingoldViscosityView<Dimension> Q(1.0, 2.0, false, false);
    LimMonGArtView limitedQ(1.0, 2.0, false, false, 1.0, 0.2);
    checkScalarViscositySplit(Q, fClView, fCqView, gradientView, 4.0, 7.0, 2.0);
    checkScalarViscositySplit(limitedQ, fClView, fCqView, gradientView, 4.0, 7.0, 2.0);
    checkScalarViscositySplit(Q, fClView, fCqView, gradientView, 0.0, 7.0, 2.0);
    checkScalarViscositySplit(limitedQ, fClView, fCqView, gradientView, 0.0, 7.0, 2.0);
    checkScalarViscositySplit(Q, fClView, fCqView, gradientView, 4.0, 7.0, -2.0);
    checkScalarViscositySplit(limitedQ, fClView, fCqView, gradientView, 4.0, 7.0, -2.0);
    Q.linearInExpansion(true);
    Q.quadraticInExpansion(true);
    limitedQ.linearInExpansion(true);
    limitedQ.quadraticInExpansion(true);
    Q.balsaraShearCorrection(true);
    limitedQ.balsaraShearCorrection(true);
    checkScalarViscositySplit(Q, fClView, fCqView, gradientView, 4.0, 7.0, -2.0);
    checkScalarViscositySplit(limitedQ, fClView, fCqView, gradientView, 4.0, 7.0, -2.0);

    // An analytic compression with zero sound speed still has a finite linear coefficient.
    Q.balsaraShearCorrection(false);
    const Spheral::FieldListView<Dimension, Scalar> noMultipliers;
    const auto eta = Dimension::Vector(-1.0, 0.0, 0.0);
    const auto zero = Dimension::Vector::zero();
    const auto H = Dimension::SymTensor::one();
    Scalar Pi, Pj, Qi, Qj, Qli, Qlj, Qqi, Qqj;
    Spheral::QPiijWithScalarSplit<Dimension>(Q, Qli, Qlj, Qqi, Qqj, Pi, Pj, Qi, Qj,
                                            0u, 0u, 0u, 1u,
                                            zero, H, eta, -2.0*eta, 2.0, 0.0,
                                            -eta, H, eta, zero, 3.0, 7.0,
                                            noMultipliers, noMultipliers, gradientView);
    SPHERAL_ASSERT_FLOAT_EQ(Qli, 4.0/1.01);
    SPHERAL_ASSERT_FLOAT_EQ(Qqi, 16.0/(1.01*1.01));

    // Tensor models preserve their diagnostic pressure entirely in the explicit output.
    Spheral::TensorMonaghanGingoldViscosityView<Dimension> tensorQ(1.0, 2.0);
    Tensor tensorPi, tensorPj;
    Spheral::QPiijWithScalarSplit<Dimension>(tensorQ, Qli, Qlj, Qqi, Qqj, tensorPi, tensorPj, Qi, Qj,
                                            0u, 0u, 0u, 1u,
                                            zero, H, eta, -2.0*eta, 2.0, 4.0,
                                            -eta, H, eta, zero, 3.0, 7.0,
                                            fClView, fCqView, gradientView);
    SPHERAL_ASSERT_FLOAT_EQ(Qli, 0.0);
    SPHERAL_ASSERT_FLOAT_EQ(Qlj, 0.0);
    SPHERAL_ASSERT_FLOAT_EQ(Qqi, Qi);
    SPHERAL_ASSERT_FLOAT_EQ(Qqj, Qj);
    SPHERAL_ASSERT_TRUE(Qi > 0.0);
    SPHERAL_ASSERT_TRUE(Qj > 0.0);

    // FSISPH uses the pair sound speed; preserve pressure after conversion to the local one.
    Scalar linear = 2.0, quadratic = 3.0;
    Spheral::rescaleViscousLinearCoefficient(linear, quadratic, 5.0, 2.0);
    SPHERAL_ASSERT_FLOAT_EQ(linear, 5.0);
    SPHERAL_ASSERT_FLOAT_EQ(2.0*linear + quadratic, 13.0);
    linear = 2.0;
    quadratic = 3.0;
    Spheral::rescaleViscousLinearCoefficient(linear, quadratic, 5.0, 0.0);
    SPHERAL_ASSERT_FLOAT_EQ(linear, 0.0);
    SPHERAL_ASSERT_FLOAT_EQ(quadratic, 13.0);
  EXEC_IN_SPACE_END()
}

REGISTER_TYPED_TEST_SUITE_P(ArtViscTypedTest, InitTests, ScalarSplit);

INSTANTIATE_TYPED_TEST_SUITE_P(ArtificialViscosity, ArtViscTypedTest,
                               typename Spheral::Test<EXEC_TYPES>::Types, );
