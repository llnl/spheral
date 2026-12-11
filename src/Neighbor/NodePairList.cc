#include "NodePairList.hh"
#include "NodePairListView.hh"
#include "Utilities/DBC.hh"

namespace Spheral {

//------------------------------------------------------------------------------
// index
//------------------------------------------------------------------------------
size_t
NodePairList::index(const NodePairIdxType& x) const {
  if (mPair2Index.size() != mSize) computeLookup();  // Lazy evaluation
  auto itr = mPair2Index.find(x);
  CHECK(itr != mPair2Index.end());
  return itr->second;
}

//------------------------------------------------------------------------------
// Recompute the lookup table for NodePair->index
//------------------------------------------------------------------------------
void
NodePairList::computeLookup() const {
  prepareHostRead();
  mPair2Index.clear();
  const auto n = this->size();
  for (size_t k = 0u; k < n; ++k) {
    mPair2Index[mNodePairList[k]] = k;
  }
}

//------------------------------------------------------------------------------
// Data operations
//------------------------------------------------------------------------------
void
NodePairList::invalidate() {
  ++mGeneration;
  mSize = 0u;
  mPair2Index.clear();
}

void
NodePairList::discard() {
  GPUUtils::discard(mData);
  mSize = 0u;
  mPair2Index.clear();
}

void
NodePairList::clear() {
  invalidate();
  releaseView();
  mNodePairList.clear();
}

//------------------------------------------------------------------------------
// Data copy constructor
//------------------------------------------------------------------------------
NodePairList::NodePairList(const std::vector<NodePairIdxType>& vals):
  mNodePairList(vals) {
  mSize = mNodePairList.size();
  initView();
}

//------------------------------------------------------------------------------
// Data move constructor
//------------------------------------------------------------------------------
NodePairList::NodePairList(std::vector<NodePairIdxType>&& vals) noexcept :
  mNodePairList(std::move(vals)) {
  mSize = mNodePairList.size();
  initView();
}

//------------------------------------------------------------------------------
// Fill function
//------------------------------------------------------------------------------
void NodePairList::fill(const std::vector<NodePairIdxType>& vals) {
  invalidate();
  releaseView();
  mNodePairList = vals;
  mSize = mNodePairList.size();
  mPair2Index.clear();
  initView();
}

//------------------------------------------------------------------------------
// Copy constructor
//------------------------------------------------------------------------------
NodePairList::NodePairList(const NodePairList& rhs) :
  NodePairListView() {
  rhs.prepareHostRead();
  mNodePairList.assign(rhs.mNodePairList.begin(), rhs.mNodePairList.begin() + rhs.mSize);
  mSize = mNodePairList.size();
  initView();
}

//------------------------------------------------------------------------------
// Assignment constructor
//------------------------------------------------------------------------------
NodePairList& NodePairList::operator=(const NodePairList& rhs) {
  if (this != &rhs) {
    invalidate();
    releaseView();
    rhs.prepareHostRead();
    mNodePairList.assign(rhs.mNodePairList.begin(), rhs.mNodePairList.begin() + rhs.mSize);
    mSize = mNodePairList.size();
    mPair2Index.clear();
    initView();
  }
  return *this;
}

//------------------------------------------------------------------------------
// Resize the backing storage for device generation.  Existing values are not
// preserved: callers regenerate the complete logical list after this call.
//------------------------------------------------------------------------------
void
NodePairList::resizeCapacity(const size_t capacity) {
  releaseView();
  mNodePairList.resize(capacity);
  mSize = 0u;
  mPair2Index.clear();
  initView();
}

//------------------------------------------------------------------------------
// Set the number of valid entries in the capacity allocation.
//------------------------------------------------------------------------------
void
NodePairList::setSize(const size_t size) {
  REQUIRE(size <= capacity());
  mSize = size;
  mPair2Index.clear();
}

//------------------------------------------------------------------------------
// Synchronize host access to the vector which backs the managed view.
//------------------------------------------------------------------------------
void
NodePairList::prepareHostRead() const {
  GPUUtils::move(const_cast<decltype(mData)&>(mData), chai::CPU);
}

void
NodePairList::prepareHostWrite() {
  GPUUtils::move(mData, chai::CPU);
  GPUUtils::touch(mData, chai::CPU);
  mPair2Index.clear();
}

//------------------------------------------------------------------------------
// Release view memory
//------------------------------------------------------------------------------
void NodePairList::releaseView() {
#ifdef SPHERAL_UNIFIED_MEMORY
    mData = {};
#else
    GPUUtils::freeMAView(mData);
#endif
}

}
