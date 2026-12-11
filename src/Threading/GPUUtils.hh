//------------------------------------------------------------------------------
// General functions related to CHAI, RAJA, or GPU devices
//------------------------------------------------------------------------------
#ifndef __Spheral_GPUUtils__
#define __Spheral_GPUUtils__

#include "config.hh"
#include "Utilities/DBC.hh"
#include "Utilities/span.hh"

#include "chai/ManagedArray.hpp"
#include "chai/ExecutionSpaces.hpp"
#include "chai/managed_ptr.hpp"
#include "chai/config.hpp"
#include "RAJA/RAJA.hpp"

//----------------------------------------------------------------------------
//                               GPU checks
// Checks specific to GPUs
//----------------------------------------------------------------------------

#ifdef SPHERAL_ENABLE_HIP
#define GPU_CHECK(expression)                  \
{                                              \
    const hipError_t status = expression;      \
    if(status != hipSuccess){                  \
        std::cerr << "HIP error "              \
                  << status << ": "            \
                  << hipGetErrorString(status) \
                  << " at " << __FILE__ << ":" \
                  << __LINE__ << std::endl;    \
    }                                          \
}
#define GPU_ERROR_CHECK GPU_CHECK(hipGetLastError())
#else
#define GPU_CHECK(expression)
#define GPU_ERROR_CHECK
#endif

namespace Spheral {
namespace GPUUtils {

// Centralize the container selected for device-capable, non-owning views.
// Code outside GPUUtils should not need to know whether Spheral was built
// with unified memory.
template<typename T>
struct ViewTraits {
#ifdef SPHERAL_UNIFIED_MEMORY
  using SpanType = SPHERAL_SPAN_TYPE<T>;
  using iterator = typename SpanType::iterator;

  SPHERAL_HOST_DEVICE static iterator begin(const SpanType& view) { return view.begin(); }
  SPHERAL_HOST_DEVICE static iterator end(const SpanType& view)   { return view.end(); }
#else
  using SpanType = chai::ManagedArray<T>;
  using iterator = T*;

  SPHERAL_HOST_DEVICE static iterator begin(const SpanType& view) { return view.data(); }
  SPHERAL_HOST_DEVICE static iterator end(const SpanType& view) {
    auto* const data = view.data();
    return view.size() == 0u ? data : data + view.size();
  }
#endif
  using const_iterator = iterator;

  SPHERAL_HOST_DEVICE static bool empty(const SpanType& view) { return view.size() == 0u; }
};

template<typename T>
using SpanType = typename ViewTraits<T>::SpanType;

template<typename T>
using ContainerView = SpanType<T>;

//------------------------------------------------------------------------------
// Wrappers for essential GPU device calls
//------------------------------------------------------------------------------

int deviceCount();

// This defaults to a no-op
void initGPUs(const int stack_mult = -1);

void deviceSync();

//------------------------------------------------------------------------------
// Return a view's data in the requested execution space.  ManagedArray moves
// its data as needed; unified-memory span types ignore the execution space.
//------------------------------------------------------------------------------
template<typename ViewType>
auto
data(ViewType& view, chai::ExecutionSpace space) {
  if constexpr (requires { view.data(space); }) {
    return view.data(space);
  } else {
    return view.data();
  }
}

//------------------------------------------------------------------------------
// Wrapper for chai::ManagedArray that protects against making
// one from empty data
//------------------------------------------------------------------------------
#ifndef SPHERAL_UNIFIED_MEMORY

template<typename SpanType, typename ContainerType>
void
initMAView(SpanType& a_ma, ContainerType& a_dc) {
  if (a_dc.size() == 0u) {
    a_ma.free();
  } else if ((a_dc.data() != a_ma.data(chai::CPU, false) ||
              a_dc.size() != a_ma.size())) {
    a_ma.free();
    a_ma = chai::makeManagedArray(a_dc.data(), a_dc.size(), chai::CPU, false);
  }
}

template<typename SpanType>
void
freeMAView(SpanType& a_ma) { a_ma.free(); }

template<typename SpanType>
void move(SpanType& a_ma, chai::ExecutionSpace space) { a_ma.move(space); }

template<typename SpanType>
void touch(SpanType& a_ma, chai::ExecutionSpace space) { a_ma.registerTouch(space); }

template<typename SpanType>
void discard(SpanType& a_ma) { a_ma.reset(); }

#else // SPHERAL_UNIFIED_MEMORY enabled

template<typename SpanType, typename ContainerType>
void initMAView(SpanType& a_ma, ContainerType& a_dc) { a_ma = a_dc; }

template<typename SpanType>
void freeMAView(SpanType& /*a_ma*/) { }

template<typename SpanType>
void move(SpanType& a_ma, chai::ExecutionSpace /*space*/) { }

template<typename SpanType>
void touch(SpanType& a_ma, chai::ExecutionSpace /*space*/) { }

template<typename SpanType>
void discard(SpanType& /*a_ma*/) { }

#endif

//------------------------------------------------------------------------------
// Wrappers for RAJA atomics
//------------------------------------------------------------------------------
struct AtomicAddOp {
  static SPHERAL_HOST_DEVICE inline void apply(double* dst, double value) {
    RAJA::atomicAdd<RAJA::auto_atomic>(dst, value);
  }
};

struct AtomicSubOp {
  static SPHERAL_HOST_DEVICE inline void apply(double* dst, double value) {
    RAJA::atomicSub<RAJA::auto_atomic>(dst, value);
  }
};

struct AtomicMaxOp {
  static SPHERAL_HOST_DEVICE inline void apply(double* dst, double value) {
    RAJA::atomicMax<RAJA::auto_atomic>(dst, value);
  }
};

struct AtomicMinOp {
  static SPHERAL_HOST_DEVICE inline void apply(double* dst, double value) {
    RAJA::atomicMin<RAJA::auto_atomic>(dst, value);
  }
};
} // namespace GPUUtils
} // namespace Spheral
#endif
