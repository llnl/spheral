//---------------------------------Spheral++----------------------------------//
// ArtificialViscosityVariant -- The closed set of artificial-viscosity views.
//
// This variant is visited on the host before launching a device kernel.  GPU
// builds contain only device-callable value views.  CPU-only builds additionally
// contain the Python callback adapters.
//----------------------------------------------------------------------------//
#ifndef __Spheral_ArtificialViscosityVariant__
#define __Spheral_ArtificialViscosityVariant__

#include "MonaghanGingoldViscosityView.hh"
#include "LimitedMonaghanGingoldViscosityView.hh"
#include "FiniteVolumeViscosityView.hh"
#include "TensorMonaghanGingoldViscosityView.hh"
#include "Utilities/DBC.hh"

#include <type_traits>
#include <utility>
#include <variant>

#ifndef SPHERAL_ENABLE_GPU
#include "PythonArtificialViscosityCallView.hh"
#endif

namespace Spheral {

template<typename Dimension>
using DeviceArtificialViscosityVariant = std::variant<
  std::monostate,
  MonaghanGingoldViscosityView<Dimension>,
  LimitedMonaghanGingoldViscosityView<Dimension>,
  FiniteVolumeViscosityView<Dimension>,
  TensorMonaghanGingoldViscosityView<Dimension>>;

#ifdef SPHERAL_ENABLE_GPU
template<typename Dimension>
using ArtificialViscosityVariant = DeviceArtificialViscosityVariant<Dimension>;
#else
template<typename Dimension>
using ArtificialViscosityVariant = std::variant<
  std::monostate,
  MonaghanGingoldViscosityView<Dimension>,
  LimitedMonaghanGingoldViscosityView<Dimension>,
  FiniteVolumeViscosityView<Dimension>,
  TensorMonaghanGingoldViscosityView<Dimension>,
  PythonArtificialViscosityCallView<Dimension, typename Dimension::Scalar>,
  PythonArtificialViscosityCallView<Dimension, typename Dimension::Tensor>>;
#endif

/// @brief Evaluate pair viscosity with an optional scalar Monaghan-Gingold decomposition.
/// @param Qlinearij,Qlinearji Output linear coefficients (pressure/speed).
/// @param Qquadraticij,Qquadraticji Output explicit pressures.
/// @param args The usual QPiij arguments, including the total pressure outputs.
/// @details Tensor and custom models retain their total diagnostic pressure as explicit pressure.
/// @return All results are written through the supplied output references.
template<typename Dimension, typename QView, typename... Args>
SPHERAL_HOST_DEVICE
void
QPiijWithScalarSplit(const QView& Q,
                    typename Dimension::Scalar& Qlinearij,
                    typename Dimension::Scalar& Qlinearji,
                    typename Dimension::Scalar& Qquadraticij,
                    typename Dimension::Scalar& Qquadraticji,
                    typename QView::ReturnType& QPiij,
                    typename QView::ReturnType& QPiji,
                    typename Dimension::Scalar& Qij,
                    typename Dimension::Scalar& Qji,
                    const Args&... args) {
  if constexpr (std::is_same_v<QView, MonaghanGingoldViscosityView<Dimension>> or
                std::is_same_v<QView, LimitedMonaghanGingoldViscosityView<Dimension>>) {
    Q.QPiij(QPiij, QPiji, Qij, Qji, args...,
            &Qlinearij, &Qlinearji, &Qquadraticij, &Qquadraticji);
  } else {
    Q.QPiij(QPiij, QPiji, Qij, Qji, args...);
    Qlinearij = Qlinearji = 0.0;
    Qquadraticij = Qij;
    Qquadraticji = Qji;
  }
}

/// @brief Express a pair-sound-speed linear pressure using the particle sound speed.
/// @param Qlinear Linear coefficient evaluated with the pair sound speed.
/// @param Qquadratic Explicit pressure, augmented if the particle sound speed is zero.
/// @param pairSoundSpeed Sound speed used in the pair viscosity.
/// @param soundSpeed Particle sound speed used to reconstruct pressure in the material model.
/// @return The coefficients are updated in place, preserving their total pressure.
/// @details With zero particle sound speed, the pair linear pressure must remain explicit.
template<typename Scalar>
SPHERAL_HOST_DEVICE
void
rescaleViscousLinearCoefficient(Scalar& Qlinear, Scalar& Qquadratic,
                               const Scalar pairSoundSpeed, const Scalar soundSpeed) {
  if (soundSpeed > 0.0) {
    Qlinear *= pairSoundSpeed/soundSpeed;
  } else {
    Qquadratic += pairSoundSpeed*Qlinear;
    Qlinear = 0.0;
  }
}

template<typename Variant, typename Visitor>
decltype(auto)
visitArtificialViscosity(Variant&& Qvariant,
                         Visitor&& visitor) {
  return std::visit(
    [&](const auto& Qview) -> decltype(auto) {
      using ViewType = std::decay_t<decltype(Qview)>;

      if constexpr (std::is_same_v<ViewType, std::monostate>) {
        VERIFY2(false,
                "A TensorSVPHViscosity cannot be used as a pairwise "
                "artificial viscosity.");
      } else {
        return std::forward<Visitor>(visitor)(Qview);
      }
    },
    std::forward<Variant>(Qvariant));
}

}

#endif
