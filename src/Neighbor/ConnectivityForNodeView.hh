//---------------------------------Spheral++----------------------------------//
// ConnectivityForNodeView -- a non-owning view of the per-NodeList neighbor
// spans for one point in CSR connectivity storage.
// This class is used in ConnectivityMap::connectivityForNode to return
// a surrogate for the old vector<vector<size_t>> for neighbor node info.
// So to the the kth neighbor in NodeList m you would use
//    neighbors[m][k]
// where neighbors is an instance of ConnectivityForNodeView
//----------------------------------------------------------------------------//
#ifndef Spheral_ConnectivityForNodeView_hh
#define Spheral_ConnectivityForNodeView_hh

#include <cstddef>
#include <iterator>
#include <span>
#include <stdexcept>
#include <vector>

namespace Spheral {

class ConnectivityForNodeView {
public:
  using NeighborView = std::span<const size_t>;

  class const_iterator {
  public:
    using iterator_category = std::forward_iterator_tag;
    using value_type = NeighborView;
    using difference_type = std::ptrdiff_t;
    using reference = value_type;
    using pointer = void;

    const_iterator() = default;
    const_iterator(const ConnectivityForNodeView* view, const size_t index):
      mView(view),
      mIndex(index) {
    }

    value_type operator*() const { return (*mView)[mIndex]; }
    const_iterator& operator++() { ++mIndex; return *this; }
    const_iterator operator++(int) { auto result = *this; ++(*this); return result; }
    bool operator==(const const_iterator& rhs) const { return mView == rhs.mView and mIndex == rhs.mIndex; }
    bool operator!=(const const_iterator& rhs) const { return not (*this == rhs); }

  private:
    const ConnectivityForNodeView* mView = nullptr;
    size_t mIndex = 0u;
  };

  ConnectivityForNodeView() = default;
  ConnectivityForNodeView(const size_t* bucketOffsets,
                          const size_t* neighbors,
                          const size_t firstBucket,
                          const size_t numNodeLists):
    mBucketOffsets(bucketOffsets),
    mNeighbors(neighbors),
    mFirstBucket(firstBucket),
    mNumNodeLists(numNodeLists) {
  }

  NeighborView operator[](const size_t nodeListID) const {
    const auto beginOffset = mBucketOffsets[mFirstBucket + nodeListID];
    const auto endOffset = mBucketOffsets[mFirstBucket + nodeListID + 1u];
    const auto* beginPtr = mNeighbors == nullptr ? nullptr : mNeighbors + beginOffset;
    return NeighborView(beginPtr, endOffset - beginOffset);
  }

  NeighborView at(const size_t nodeListID) const {
    if (nodeListID >= mNumNodeLists) throw std::out_of_range("ConnectivityForNodeView::at");
    return (*this)[nodeListID];
  }

  size_t size() const { return mNumNodeLists; }
  bool empty() const { return mNumNodeLists == 0u; }
  const_iterator begin() const { return const_iterator(this, 0u); }
  const_iterator end() const { return const_iterator(this, mNumNodeLists); }

  std::vector<std::vector<size_t>> asVectors() const {
    std::vector<std::vector<size_t>> result(mNumNodeLists);
    for (auto nodeListID = 0u; nodeListID < mNumNodeLists; ++nodeListID) {
      const auto neighbors = (*this)[nodeListID];
      result[nodeListID].assign(neighbors.begin(), neighbors.end());
    }
    return result;
  }

  operator std::vector<std::vector<size_t>>() const { return asVectors(); }

private:
  const size_t* mBucketOffsets = nullptr;
  const size_t* mNeighbors = nullptr;
  size_t mFirstBucket = 0u;
  size_t mNumNodeLists = 0u;
};

} // namespace Spheral

#endif
