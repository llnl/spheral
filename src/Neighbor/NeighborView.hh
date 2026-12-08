//---------------------------------Spheral++----------------------------------//
// NeighborView -- The View class for Neighbor
//
// Created by J. Michael Owen, Sun Nov 12 10:33:55 2000
// Split into Value/View pattern Tue Sep 22 13:55:08 PDT 2026
//----------------------------------------------------------------------------//
#ifndef __Spheral_NeighborView__
#define __Spheral_NeighborView__

#include "Neighbor/NeighborSearchType.hh"
#include "DataBase/DataBaseView.hh"
#include "Field/FieldListView.hh"
#include "Geometry/GeomPlane.hh"
#include "Utilities/DBC.hh"

#include "chai/ManagedArray.hpp"
#include "chai/ExecutionSpaces.hpp"

#include <cstddef>
#include <span>
#include <tuple>
#include <utility>    // std::pair

namespace Spheral {

template<typename Dimension> class NodeListView;
template<typename Dimension, typename DataType> class FieldView;

template<typename Dimension, typename Descendant>
class NeighborView {
public:
  //--------------------------- Public Interface ---------------------------//
  using Scalar = typename Dimension::Scalar;
  using Vector = typename Dimension::Vector;
  using Tensor = typename Dimension::Tensor;
  using SymTensor = typename Dimension::SymTensor;
  using NodeID = std::pair<size_t, size_t>;  // (NodeList ID, node ID)

  // Descendants which provide immutable, independently walkable master groups
  // can opt into the generic parallel connectivity algorithm.
  static constexpr bool supportsMasterNeighborIteration = false;

#ifdef SPHERAL_UNIFIED_MEMORY
  template<typename T> using ContainerView = std::span<T>;
#else
  template<typename T> using ContainerView = chai::ManagedArray<T>;
#endif

  // Constructors and destructors
  SPHERAL_HOST_DEVICE NeighborView(const NeighborSearchType searchType,
                                   const Scalar kernelExtent);
  SPHERAL_HOST_DEVICE NeighborView(const NeighborView& rhs) = default;
  SPHERAL_HOST_DEVICE NeighborView(NeighborView&& rhs) = default;
  SPHERAL_HOST_DEVICE ~NeighborView() = default;

  // Access our data
  SPHERAL_HOST_DEVICE const FieldListView<Dimension, Vector>& nodeExtentView()   const { return mNodeExtentView; }
  SPHERAL_HOST_DEVICE NeighborSearchType neighborSearchType()                    const { return mSearchType; }
  SPHERAL_HOST_DEVICE Scalar kernelExtent()                                      const { return mKernelExtent; }

  // Enumerate independent master groups and visit their coarse neighbors.
  // Device-capable descendants override supportsMasterNeighborIteration and
  // provide these methods without materializing a coarse-neighbor list.
  SPHERAL_HOST_DEVICE size_t numMasterGroups() const {
    return asDescendant()->numMasterGroups();
  }
  SPHERAL_HOST_DEVICE size_t numMasters(const size_t groupIndex) const {
    return asDescendant()->numMasters(groupIndex);
  }
  SPHERAL_HOST_DEVICE NodeID master(const size_t groupIndex, const size_t masterIndex) const {
    return asDescendant()->master(groupIndex, masterIndex);
  }
  SPHERAL_HOST_DEVICE size_t firstGhostNode(const size_t nodeListIndex) const {
    return asDescendant()->firstGhostNode(nodeListIndex);
  }
  template<typename Visitor>
  SPHERAL_HOST_DEVICE void forEachMasterNeighbor(const size_t groupIndex, Visitor&& visitor) const {
    asDescendant()->forEachMasterNeighbor(groupIndex, std::forward<Visitor>(visitor));
  }

  // Force the node extent field to be computed.
  SPHERAL_HOST_DEVICE void setNodeExtents(const DataBaseView<Dimension>& dataBase);
  SPHERAL_HOST_DEVICE void setInternalNodeExtents(const DataBaseView<Dimension>& dataBase);
  SPHERAL_HOST_DEVICE void setGhostNodeExtents(const DataBaseView<Dimension>& dataBase);
  template<typename Container>
  SPHERAL_HOST_DEVICE void setNodeExtents(const DataBaseView<Dimension>& dataBase,
                                          const Container& nodeIDs);

  // Helper method to cull lists of neighbors based on min/max positions and min/max extents.
  // Note: this method modifies the passed coarseList in-place, and returns the resulting size
  template<typename Container>
  SPHERAL_HOST_DEVICE size_t precullList(const FieldListView<Dimension, Vector>& positions,
                                         const Vector& minMasterPosition, const Vector& maxMasterPostion,
                                         const Vector& minMasterExtent, const Vector& maxMasterExtent,
                                         const size_t numCoarse,
                                         Container& coarseList) const;

  // Determine the maximum extent of a given H smoothing scale along the
  // Cartesian axes.
  SPHERAL_HOST_DEVICE static Vector Hextent(const Scalar& H, const Scalar& kernelExtent);
  SPHERAL_HOST_DEVICE static Vector Hextent(const SymTensor& H, const Scalar& kernelExtent);

  // Cast to the descendant type
  SPHERAL_HOST_DEVICE Descendant* asDescendant()                                       { return static_cast<Descendant*>(this); }
  SPHERAL_HOST_DEVICE const Descendant* asDescendant()                           const { return static_cast<const Descendant*>(this); }

  //.............................................................................
  // Set or refine the neighbor lists
  // The final sizes are returned as the size_type results. Resizable containers
  // are grown as needed. If a fixed-capacity container has insufficient space,
  // the required size is returned and the status (first bool) is false.
  // In the refine nodes nodes we assume the refineNeighborViews is at least as large as coarseNeighborViews, so there
  // should always be enough room and the bool status flag is not needed.

  // Set neighbors given (position, H)
  template<typename Container>
  SPHERAL_HOST_DEVICE std::tuple<bool, size_t, size_t> setMasterList(const Vector& position,
                                                                     const SymTensor& H,
                                                                     Container& masterList,
                                                                     Container& coarseNeighbors,
                                                                     const bool ghostConnectivity = false) const {
    return asDescendant()->setMasterList(position, H, masterList, coarseNeighbors, ghostConnectivity);
  }

  template<typename Container>
  SPHERAL_HOST_DEVICE size_t setRefineNeighborList(const Vector& position,
                                                   const SymTensor& H,
                                                   const size_t numCoarse,
                                                   const Container& coarseNeighbors,
                                                   Container& refineNeighbors) const {
    return asDescendant()->setRefineNeighborList(position, H, numCoarse, coarseNeighbors, refineNeighbors);
  }

  // Set Neighbors for the given position
  template<typename Container>
  SPHERAL_HOST_DEVICE std::tuple<bool, size_t, size_t> setMasterList(const Vector& position,
                                                                     Container& masterList,
                                                                     Container& coarseNeighbors,
                                                                     const bool ghostConnectivity = false) const {
    return asDescendant()->setMasterList(position, masterList, coarseNeighbors, ghostConnectivity);
  }

  template<typename Container>
  SPHERAL_HOST_DEVICE size_t setRefineNeighborList(const Vector& position,
                                                   const size_t numCoarse,
                                                   const Container& coarseNeighbors,
                                                   Container& refineNeighbors) const {
    return asDescendant()->setRefineNeighborList(position, numCoarse, coarseNeighbors, refineNeighbors);
  }

  // Set the neighbor lists based on proximity to planes.
  template<typename Container>
  SPHERAL_HOST_DEVICE std::tuple<bool, size_t, size_t> setMasterList(const GeomPlane<Dimension>& enterPlane,
                                                                     const GeomPlane<Dimension>& exitPlane,
                                                                     Container& masterList,
                                                                     Container& coarseNeighbors) const {
    return asDescendant()->setMasterList(enterPlane, exitPlane, masterList, coarseNeighbors);
  }

protected:
  //-------------------------- Protected Interface --------------------------//
  SPHERAL_HOST_DEVICE void setKernelExtent(const Scalar value) {
    REQUIRE(value > 0.0);
    mKernelExtent = value;
  }

  FieldListView<Dimension, Vector> mNodeExtentView;
  NeighborSearchType mSearchType;
  Scalar mKernelExtent;
};

}

#include "Neighbor/NeighborViewInline.hh"

#endif
