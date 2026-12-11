#ifndef Spheral_NodePairList_hh
#define Spheral_NodePairList_hh

#include "Neighbor/NodePairIdxType.hh"
#include "NodePairListView.hh"

#include <vector>
#include <unordered_map>

namespace Spheral {

//------------------------------------------------------------------------------
class NodePairList : public NodePairListView {

public:
  //--------------------------- Public Interface ---------------------------//
  using ContainerType = std::vector<NodePairIdxType>;
  using value_type = typename ContainerType::value_type;
  using reference = typename ContainerType::reference;
  using const_reference = typename ContainerType::const_reference;
  using iterator = typename ContainerType::iterator;
  using const_iterator = typename ContainerType::const_iterator;
  using reverse_iterator = typename ContainerType::reverse_iterator;
  using const_reverse_iterator = typename ContainerType::const_reverse_iterator;
  using NodePairListView::data;

  NodePairList()                                             = default;

  // Constructor: copies underlying data
  NodePairList(const ContainerType& vals);

  // Constructor: moves underlying data
  NodePairList(ContainerType&& vals) noexcept;

  NodePairList(const NodePairList& rhs);
  NodePairList& operator=(const NodePairList& rhs);

  ~NodePairList()                                            { releaseView(); }

  void fill(const ContainerType& vals);
  void clear();

  // The storage capacity can exceed the number of valid pairs while pairs are
  // generated on device.  Resizing capacity discards the current contents.
  size_t capacity() const                                   { return mNodePairList.size(); }
  size_t generation() const                                 { return mGeneration; }
  void invalidate();
  void discard();
  void resizeCapacity(size_t capacity);
  void setSize(size_t size);
  NodePairListView capacityView()                           { return NodePairListView(mData, capacity()); }

  // Iterators
  iterator begin()                                           { prepareHostWrite(); return mNodePairList.begin(); }
  iterator end()                                             { prepareHostWrite(); return mNodePairList.begin() + mSize; }
  const_iterator begin() const                               { prepareHostRead(); return mNodePairList.begin(); }
  const_iterator end() const                                 { prepareHostRead(); return mNodePairList.begin() + mSize; }

  // Reverse iterators
  reverse_iterator rbegin()                                  { return reverse_iterator(end()); }
  reverse_iterator rend()                                    { return reverse_iterator(begin()); }
  const_reverse_iterator rbegin() const                      { return const_reverse_iterator(end()); }
  const_reverse_iterator rend() const                        { return const_reverse_iterator(begin()); }

  // Host indexing.  Device code should use view() instead.
  reference operator[](const size_t i)                       { REQUIRE(i < mSize); prepareHostWrite(); return mNodePairList[i]; }
  const_reference operator[](const size_t i) const           { REQUIRE(i < mSize); prepareHostRead(); return mNodePairList[i]; }
  NodePairIdxType* data()                                    { prepareHostWrite(); return mNodePairList.data(); }
  const NodePairIdxType* data() const                        { prepareHostRead(); return mNodePairList.data(); }

  // Indexing
  reference operator()(const NodePairIdxType& x)             { return (*this)[index(x)]; }
  reference operator()(const size_t i_node,
                       const size_t i_list,
                       const size_t j_node,
                       const size_t j_list)                  { return (*this)[index(NodePairIdxType(i_node, i_list, j_node, j_list))]; }

  const_reference operator()(const NodePairIdxType& x) const { return (*this)[index(x)]; }
  const_reference operator()(const size_t i_node,
                             const size_t i_list,
                             const size_t j_node,
                             const size_t j_list) const      { return (*this)[index(NodePairIdxType(i_node, i_list, j_node, j_list))]; }

  // Inserting (not performant, avoid if possible)
  template<typename InputIterator>
  iterator insert(const_iterator pos, InputIterator first, InputIterator last) {
    prepareHostWrite();
    ++mGeneration;
    const auto offset = std::distance(mNodePairList.cbegin(), pos);
    releaseView();
    mNodePairList.resize(mSize);
    iterator n = mNodePairList.insert(mNodePairList.begin() + offset, first, last);
    mSize = mNodePairList.size();
    mPair2Index.clear();
    initView();
    return n;
  }

  // Find the index corresponding to the given pair
  size_t index(const NodePairIdxType& x) const;

  // Compute the lookup table for Pair->index
  void computeLookup() const;

  inline NodePairListView view() {
    return static_cast<NodePairListView>(*this);
  }

  NodePairListView view() const {
    return static_cast<NodePairListView>(*this);
  }

  void initView() {
    releaseView();
    GPUUtils::initMAView(mData, mNodePairList);
  }

  template<typename F> inline
  void setUserCallback(F&& extension) {
#if !defined(SPHERAL_UNIFIED_MEMORY) && !defined(CHAI_DISABLE_RM)
    mData.setUserCallback(getNPLCallback(std::forward<F>(extension)));
#endif
  }

protected:
  //--------------------------- Protected Interface ---------------------------//
  template<typename F>
  auto getNPLCallback(F callback) {
    return [callback](
      const chai::PointerRecord * record,
      chai::Action action,
      chai::ExecutionSpace space) {
             callback(record, action, space);
           };
  }

private:
  //--------------------------- Private Interface ---------------------------//
  void prepareHostRead() const;
  void prepareHostWrite();
  void releaseView();
  ContainerType mNodePairList;
  mutable std::unordered_map<NodePairIdxType, size_t> mPair2Index;  // mutable for lazy evaluation in index
  size_t mGeneration{0u};
};

}

#endif // Spheral_NodePairList_hh
