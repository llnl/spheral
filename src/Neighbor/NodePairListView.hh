#ifndef Spheral_NodePairListView_hh
#define Spheral_NodePairListView_hh

#include "Neighbor/NodePairIdxType.hh"
#include "Threading/GPUUtils.hh"

#include <vector>
#include <unordered_map>

namespace Spheral {

class NodePairListView : public chai::CHAICopyable {
#ifdef SPHERAL_UNIFIED_MEMORY
  using SpanType = SPHERAL_SPAN_TYPE<NodePairIdxType>;
#else
  using SpanType = typename chai::ManagedArray<NodePairIdxType>;
#endif

public:
  SPHERAL_HOST_DEVICE NodePairListView() = default;
  SPHERAL_HOST_DEVICE ~NodePairListView() = default;
  SPHERAL_HOST NodePairListView(SpanType const& data, const size_t size):
    mData(data),
    mSize(size) {
    REQUIRE(size <= data.size());
  }

  SPHERAL_HOST_DEVICE
  NodePairIdxType& operator[](const size_t i) { return mData[i]; }

  SPHERAL_HOST_DEVICE
  NodePairIdxType& operator[](const size_t i) const { return mData[i]; }

  SPHERAL_HOST_DEVICE
  size_t size() const { return mSize; }
  SPHERAL_HOST_DEVICE
  NodePairIdxType* data() { return mData.data(); }
  SPHERAL_HOST_DEVICE
  const NodePairIdxType* data() const { return mData.data(); }

  SPHERAL_HOST
  NodePairIdxType* data(chai::ExecutionSpace space) { return GPUUtils::data(mData, space); }

  SPHERAL_HOST
  void move(chai::ExecutionSpace space) { GPUUtils::move(mData, space); }

  SPHERAL_HOST
  void touch(chai::ExecutionSpace space) { GPUUtils::touch(mData, space); }

protected:
  SpanType mData;
  size_t mSize{0u};
};

}

#endif // Spheral_NodePairListView_hh
