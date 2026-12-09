//---------------------------------Spheral++----------------------------------//
// PythonNeighborCallView -- A small CPU-only adapter for PythonNeighbor.
//
// The PythonNeighbor is owned elsewhere.  This type is copyable, so it can be
// stored directly in NeighborVariant and NeighborViewVariant without putting
// ownership or a polymorphic object in either variant.
//----------------------------------------------------------------------------//
#ifndef __Spheral_PythonNeighborCallView__
#define __Spheral_PythonNeighborCallView__

#include "Neighbor/NeighborSearchType.hh"
#include "Field/FieldListView.hh"
#include "Utilities/DBC.hh"

#include <cstddef>
#include <vector>
#include <span>
#include <tuple>
#include <utility>

namespace Spheral {

template<typename Dimension> class DataBaseView;
template<typename Dimension> class DataBase;
template<typename Dimension> class GeomPlane;
template<typename Dimension> class PythonNeighbor;
template<typename Dimension, typename DataType> class FieldList;

template<typename Dimension>
class PythonNeighborCallView {
public:
  using Scalar = typename Dimension::Scalar;
  using Vector = typename Dimension::Vector;
  using SymTensor = typename Dimension::SymTensor;
  using NodeID = std::pair<size_t, size_t>;
  template<typename T> using Container = std::vector<T>;
  static constexpr bool parallelMasterNeighborIteration = false;
#ifdef SPHERAL_UNIFIED_MEMORY
  template<typename T> using ContainerView = std::span<T>;
#else
  template<typename T> using ContainerView = chai::ManagedArray<T>;
#endif

  explicit PythonNeighborCallView(PythonNeighbor<Dimension>* parent);

  // Host-side Neighbor value operations.
  void resizeNodeExtents();
  void clear();
  void updateNodes();
  void updateNodes(const std::span<NodeID>& nodeIDs);
  void reinitialize();
  void reinitialize(const Vector& xmin,
                    const Vector& xmax,
                    const Scalar htarget);
  const DataBase<Dimension>& dataBase() const;
  const FieldList<Dimension, Vector>& nodeExtent() const;

  // Common Neighbor view state and operations.
  const FieldListView<Dimension, Vector>& nodeExtentView() const;
  NeighborSearchType neighborSearchType() const;
  Scalar kernelExtent() const;
  void kernelExtent(const Scalar value);
  void setNodeExtents(const DataBaseView<Dimension>& dataBase);
  void setInternalNodeExtents(const DataBaseView<Dimension>& dataBase);
  void setGhostNodeExtents(const DataBaseView<Dimension>& dataBase);
  void setNodeExtents(const DataBaseView<Dimension>& dataBase,
                      const Container<NodeID>& nodeIDs);

  // Default master grouping: each point is its own group.  Coarse candidates
  // are obtained from the virtual setMasterList implementation.
  size_t numMasterGroups() const { return nodeExtentView().numElements(); }
  size_t numMasters(const size_t groupIndex) const {
    REQUIRE(groupIndex < numMasterGroups());
    return 1u;
  }
  NodeID master(size_t groupIndex, const size_t masterIndex) const {
    REQUIRE(masterIndex == 0u);
    const auto& extents = nodeExtentView();
    for (auto nodeListIndex = 0u; nodeListIndex < extents.numFields(); ++nodeListIndex) {
      const auto numNodes = extents[nodeListIndex].numElements();
      if (groupIndex < numNodes) return NodeID(nodeListIndex, groupIndex);
      groupIndex -= numNodes;
    }
    VERIFY2(false, "Master group index out of range: " << groupIndex);
    return NodeID();
  }
  size_t firstGhostNode(const size_t nodeListIndex) const {
    const auto& extents = nodeExtentView();
    REQUIRE(nodeListIndex < extents.numFields());
    return extents[nodeListIndex].numInternalElements();
  }
  template<typename PositionView, typename HView, typename Visitor>
  void forEachMasterNeighbor(const size_t groupIndex,
                             const PositionView& position,
                             const HView& H,
                             const bool ghostConnectivity,
                             Visitor&& visitor) const {
    REQUIRE(groupIndex < numMasterGroups());
    const auto inode = master(groupIndex, 0u);
    if (not ghostConnectivity and inode.second >= firstGhostNode(inode.first)) return;

    Container<NodeID> masterList, coarseNeighbors;
    bool ok = false;
    size_t numMaster = 0u, numCoarse = 0u;
    while (not ok) {
      std::tie(ok, numMaster, numCoarse) =
        setMasterList(position(inode.first, inode.second),
                      H(inode.first, inode.second),
                      masterList,
                      coarseNeighbors,
                      ghostConnectivity);
      if (not ok) {
        const auto oldMasterCapacity = masterList.size();
        const auto oldCoarseCapacity = coarseNeighbors.size();
        if (masterList.size() < numMaster) masterList.resize(numMaster);
        if (coarseNeighbors.size() < numCoarse) coarseNeighbors.resize(numCoarse);
        VERIFY2(masterList.size() > oldMasterCapacity or
                coarseNeighbors.size() > oldCoarseCapacity,
                "setMasterList reported insufficient capacity without requesting larger buffers.");
      }
    }
    VERIFY2(numMaster <= masterList.size() and numCoarse <= coarseNeighbors.size(),
            "setMasterList returned counts larger than the supplied buffers.");
    for (auto i = 0u; i < numCoarse; ++i) visitor(coarseNeighbors[i]);
  }

  size_t precullList(const FieldListView<Dimension, Vector>& positions,
                     const Vector& minMasterPosition,
                     const Vector& maxMasterPosition,
                     const Vector& minMasterExtent,
                     const Vector& maxMasterExtent,
                     const size_t numCoarse,
                     Container<NodeID>& coarseList) const;
  static Vector Hextent(const Scalar& H, const Scalar& kernelExtent);
  static Vector Hextent(const SymTensor& H, const Scalar& kernelExtent);

  std::tuple<bool, size_t, size_t> setMasterList(const Vector& position,
                                                 const SymTensor& H,
                                                 Container<NodeID>& masterList,
                                                 Container<NodeID>& coarseNeighbors,
                                                 const bool ghostConnectivity = false) const;
  size_t setRefineNeighborList(const Vector& position,
                               const SymTensor& H,
                               const size_t numCoarse,
                               const Container<NodeID>& coarseNeighbors,
                               Container<NodeID>& refineNeighbors) const;
  std::tuple<bool, size_t, size_t> setMasterList(const Vector& position,
                                                 Container<NodeID>& masterList,
                                                 Container<NodeID>& coarseNeighbors,
                                                 const bool ghostConnectivity = false) const;
  size_t setRefineNeighborList(const Vector& position,
                               const size_t numCoarse,
                               const Container<NodeID>& coarseNeighbors,
                               Container<NodeID>& refineNeighbors) const;
  std::tuple<bool, size_t, size_t> setMasterList(const GeomPlane<Dimension>& enterPlane,
                                                 const GeomPlane<Dimension>& exitPlane,
                                                 Container<NodeID>& masterList,
                                                 Container<NodeID>& coarseNeighbors) const;

  PythonNeighborCallView view() const { return *this; }

  // Access the CPU Value object represented by this adapter.
  PythonNeighbor<Dimension>* parent() const { return mParent; }

private:
  PythonNeighbor<Dimension>* mParent;
};

}

#endif
