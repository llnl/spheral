//---------------------------------Spheral++----------------------------------//
// PairwiseField
//
// Stores a value per node pair in a NodePairList. Because connectivity is
// allowed to change step to step in our meshfree methods, PairwiseField is
// ephemeral and will be invalidated when topology is updated.
//
// Created by J. Michael Owen, Wed Nov 20 14:44:44 PST 2024
//----------------------------------------------------------------------------//

#include "Neighbor/ConnectivityMap.hh"

namespace Spheral {

//------------------------------------------------------------------------------
// Constructor (connectivity)
//------------------------------------------------------------------------------
template<typename Dimension, typename Value, size_t numElements>
PairwiseField<Dimension, Value, numElements>::PairwiseField(const ConnectivityMap<Dimension>& connectivity):
  PairwiseField<Dimension, Value, numElements>(connectivity.nodePairListPtr()) {
}

//------------------------------------------------------------------------------
// Constructor (pairs)
//------------------------------------------------------------------------------
template<typename Dimension, typename Value, size_t numElements>
PairwiseField<Dimension, Value, numElements>::PairwiseField(std::shared_ptr<NodePairList> pairsPtr):
  PairwiseFieldView<Value, numElements>(),
  mPairsPtr(pairsPtr),
  mPairGeneration(pairsPtr ? pairsPtr->generation() : 0u),
  mArray() {
  if (auto p = mPairsPtr.lock()) {
    mArray.resize(numElements * p->size());
  } else {
    VERIFY2(false, "PairwiseField constructed with invalid NodePairList");
  }
  assignDataSpan();
}

//------------------------------------------------------------------------------
// Copy Constructor.
// Note we deliberately do not use the View copy constructor here, but
// instead reassign its span view in our own assignDataSpan call.
//------------------------------------------------------------------------------
template<typename Dimension, typename Value, size_t numElements>
inline
PairwiseField<Dimension, Value, numElements>::PairwiseField(const PairwiseField& rhs):
  PairwiseFieldView<Value, numElements>(),
  mPairsPtr(rhs.mPairsPtr),
  mPairGeneration(rhs.mPairGeneration),
  mArray(rhs.mArray) {
  REQUIRE(rhs.valid());
  assignDataSpan();
  DEBUG_LOG << "PairwiseField::copy : " << rhs.mArray.data() << " -> " << mArray.data() << " : " << rhs.mSpan.data() << " -> " << mSpan.data();
}

//------------------------------------------------------------------------------
// Destructor
//------------------------------------------------------------------------------
template<typename Dimension, typename Value, size_t numElements>
inline
PairwiseField<Dimension, Value, numElements>::
~PairwiseField() {
  DEBUG_LOG << " --> PairwiseField::~PairwiseField() " << this;
  releaseDataSpan();
}

//------------------------------------------------------------------------------
// Assignment operator
//------------------------------------------------------------------------------
template<typename Dimension, typename Value, size_t numElements>
inline
PairwiseField<Dimension, Value, numElements>&
PairwiseField<Dimension, Value, numElements>::operator=(const PairwiseField& rhs) {
  if (this != &rhs) {
    // mSpan aliases mArray, so release it before vector assignment can
    // invalidate the backing allocation.
    releaseDataSpan();
    REQUIRE(rhs.valid());
    mPairsPtr = rhs.mPairsPtr;
    mPairGeneration = rhs.mPairGeneration;
    mArray = rhs.mArray;
    assignDataSpan();
  }
  DEBUG_LOG << "PairwiseField::assign : " << rhs.mArray.data() << " -> " << mArray.data() << " : " << rhs.mSpan.data() << " -> " <<  mSpan.data();
  return *this;
}

//------------------------------------------------------------------------------
// Index by pair
//------------------------------------------------------------------------------
template<typename Dimension, typename Value, size_t numElements>
inline
typename PairwiseField<Dimension, Value, numElements>::const_reference
PairwiseField<Dimension, Value, numElements>::operator()(const NodePairIdxType& x) const {
  auto p = mPairsPtr.lock();
  if (!p or p->generation() != mPairGeneration) {
    VERIFY2(false, "PairwiseField ERROR: attempt to index with invalid pair " << x);
  }
  return Accessor::at(mArray, p->index(x));
}

template<typename Dimension, typename Value, size_t numElements>
inline
typename PairwiseField<Dimension, Value, numElements>::reference
PairwiseField<Dimension, Value, numElements>::operator()(const NodePairIdxType& x) {
  auto p = mPairsPtr.lock();
  if (!p or p->generation() != mPairGeneration) {
    VERIFY2(false, "PairwiseField ERROR: attempt to index with invalid pair " << x);
  }
  return Accessor::at(mArray, p->index(x));
}

//------------------------------------------------------------------------------
// NodePairList
//------------------------------------------------------------------------------
template<typename Dimension, typename Value, size_t numElements>
inline
const NodePairList&
PairwiseField<Dimension, Value, numElements>::pairs() const {
  auto p = mPairsPtr.lock();
  if (!p or p->generation() != mPairGeneration) {
    VERIFY2(false, "Orphaned PairwiseField without NodePairList");
  }
  return *p;
}

//------------------------------------------------------------------------------
// Is this field still associated with the topology for which it was created?
//------------------------------------------------------------------------------
template<typename Dimension, typename Value, size_t numElements>
inline
bool
PairwiseField<Dimension, Value, numElements>::valid() const {
  const auto p = mPairsPtr.lock();
  return p and p->generation() == mPairGeneration;
}

//------------------------------------------------------------------------------
// Equality
//------------------------------------------------------------------------------
template<typename Dimension, typename Value, size_t numElements>
inline
bool
PairwiseField<Dimension, Value, numElements>::operator==(const PairwiseField& rhs) const {
  REQUIRE(valid());
  REQUIRE(rhs.valid());
  return mPairsPtr.lock() == rhs.mPairsPtr.lock() and mArray == rhs.mArray;
}

//------------------------------------------------------------------------------
// Release the view of the owned vector storage.
//------------------------------------------------------------------------------
template<typename Dimension, typename Value, size_t numElements>
inline
void
PairwiseField<Dimension, Value, numElements>::releaseDataSpan() {
#ifdef SPHERAL_UNIFIED_MEMORY
  mSpan = {};
#else
  GPUUtils::freeMAView(mSpan);
#endif
}

//------------------------------------------------------------------------------
// Assign the view span
//------------------------------------------------------------------------------
template<typename Dimension, typename Value, size_t numElements>
inline
void
PairwiseField<Dimension, Value, numElements>::assignDataSpan() {
  releaseDataSpan();
  GPUUtils::initMAView(mSpan, mArray);
  GPUUtils::touch(mSpan, chai::CPU);
  ENSURE(mSpan.size() == mArray.size() and (mArray.empty() or mSpan.data() == &mArray[0]));
}

}
