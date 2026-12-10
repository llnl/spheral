//---------------------------------Spheral++----------------------------------//
// ConnectivityMap
//
// Stores the full set of significant neighbors for a set of NodeLists.
//
// Created by J. Michael Owen, Sun Oct 30 15:36:33 PST 2005
//----------------------------------------------------------------------------//
#include "config.hh"
#include "ConnectivityMap.hh"
#include "NodeList/NodeList.hh"
#include "DataBase/DataBase.hh"
#include "Field/FieldList.hh"
#include "Boundary/Boundary.hh"
#include "Utilities/globalNodeIDs.hh"
#include "Utilities/timingUtilities.hh"
#include "Utilities/mortonOrderIndices.hh"
#include "Utilities/PairComparisons.hh"
#include "Utilities/pointDistances.hh"
#include "Utilities/Timer.hh"
#include "Utilities/SpheralMessage.hh"
#include "Threading/ViewManager.hh"
#include "Threading/GPUUtils.hh"

#include <ctime>
#include <limits>
#include <type_traits>

namespace Spheral {

namespace {

//------------------------------------------------------------------------------
// Append v2 to the end of v1
//------------------------------------------------------------------------------
template<typename T>
inline
void
appendSTLvectors(std::vector<T>& v1, std::vector<T>& v2) {
  if (not v2.empty()) {
    v1.reserve(v1.size() + v2.size());
    v1.insert(v1.end(), v2.begin(), v2.end());
  }
}

//------------------------------------------------------------------------------
// How should we compare pairs for sorting?
//------------------------------------------------------------------------------
SPHERAL_HOST_DEVICE
inline
KeyTraits::Key
hashKeys(const KeyTraits::Key& a, const KeyTraits::Key& b) {
  // Szudzik's function
  // return (a >= b ?
  //         a * a + a + b :
  //         a + b * b);          // where a, b >= 0
  // return a + b;
  return ((KeyTraits::Key(a) << 16) | KeyTraits::Key(b));
}

//------------------------------------------------------------------------------
// Helper to insert into a sorted list of IDs.
//------------------------------------------------------------------------------
template<typename KeyContainer>
inline
bool
insertUnique(const std::vector<size_t>& offsets,
             std::vector<std::vector<std::vector<size_t>>>& indices,
             const KeyContainer& keys,
             const bool useKeys,
             const size_t jN1, const size_t j1,
             const size_t jN2, const size_t j2) {
  if (jN1 != jN2 or j1 != j2) {
    auto& overlap = indices[offsets[jN1] + j1][jN2];
    std::vector<size_t>::iterator itr;
    if (useKeys) {
      itr = std::lower_bound(overlap.begin(), overlap.end(), j2,
                             [&](const auto a, const auto b) { return keys(jN2, a) < keys(jN2, b); });
    } else {
      itr = std::lower_bound(overlap.begin(), overlap.end(), j2);
    }
    if (itr == overlap.end() or *itr != j2) {
      overlap.insert(itr, j2);
      return true;
    } else {
      return false;
    }
  }
  return false;
}

//------------------------------------------------------------------------------
// Sort node pairs for domain independent ordering.
//------------------------------------------------------------------------------
template<typename KeyContainer>
inline
void
sortPairs(NodePairList& pairs,
          const KeyContainer& keys) {
  // Start by making sure the pairs themselves are deterministically arranged.
  for (auto& p: pairs) {
    if (keys(p.i_list, p.i_node) > keys(p.j_list, p.j_node)) {
      std::swap(p.i_list, p.j_list);
      std::swap(p.i_node, p.j_node);
    }
  }

  // Now sort the list as a whole.
  std::sort(pairs.begin(), pairs.end(),
            [&](const NodePairIdxType& a, const NodePairIdxType& b) {
              return hashKeys(keys(a.i_list, a.i_node), keys(a.j_list, a.j_node)) <
                hashKeys(keys(b.i_list, b.i_node), keys(b.j_list, b.j_node));
            });
}

}

//------------------------------------------------------------------------------
// Constructor.
// The input iterators must dereference to const NodeList*, and must be 
// const FluidNodeLists underneath.
//------------------------------------------------------------------------------
template<typename Dimension>
ConnectivityMap<Dimension>::
ConnectivityMap(const DataBase<Dimension>& dataBase,
                const bool buildGhostConnectivity,
                const bool buildOverlapConnectivity,
                const bool buildIntersectionConnectivity):
  mDataBase(dataBase),
  mBuildGhostConnectivity(buildGhostConnectivity or buildIntersectionConnectivity),
  mBuildOverlapConnectivity(buildOverlapConnectivity),
  mBuildIntersectionConnectivity(buildIntersectionConnectivity),
  mOffsets(),
  mConnectivityBucketOffsets(),
  mConnectivityNeighbors(),
  mNodeTraversalIndices(),
  mKeys(FieldStorageType::CopyFields),
  mCouplingPtr(std::make_shared<NodeCoupling>()) {

  // The private method does the grunt work of filling in the connectivity once we have
  // established the set of NodeLists.
  rebuild(mBuildGhostConnectivity, mBuildOverlapConnectivity, mBuildIntersectionConnectivity);
}

//------------------------------------------------------------------------------
// Rebuild for a given set of NodeLists.
//------------------------------------------------------------------------------
template<typename Dimension>
void
ConnectivityMap<Dimension>::
rebuild(const bool buildGhostConnectivity,
        const bool buildOverlapConnectivity,
        const bool buildIntersectionConnectivity) {
  mBuildGhostConnectivity = buildGhostConnectivity or buildIntersectionConnectivity;
  mBuildOverlapConnectivity = buildOverlapConnectivity;
  mBuildIntersectionConnectivity = buildIntersectionConnectivity;
  mOffsets.clear();

  computeConnectivity<EXEC_POLICY>();
  ENSURE(valid());
}

//------------------------------------------------------------------------------
// Rebuild using an explicitly selected RAJA execution policy.
//------------------------------------------------------------------------------
template<typename Dimension>
template<typename ExecutionPolicy>
void
ConnectivityMap<Dimension>::
rebuildForExecutionPolicy(const bool buildGhostConnectivity,
                          const bool buildOverlapConnectivity,
                          const bool buildIntersectionConnectivity) {
  mBuildGhostConnectivity = buildGhostConnectivity or buildIntersectionConnectivity;
  mBuildOverlapConnectivity = buildOverlapConnectivity;
  mBuildIntersectionConnectivity = buildIntersectionConnectivity;
  mOffsets.clear();

  computeConnectivity<ExecutionPolicy>();
  ENSURE(valid());
}

//------------------------------------------------------------------------------
// Internal method to build the connectivity for the requested set of NodeLists.
//------------------------------------------------------------------------------
template<typename Dimension>
void
ConnectivityMap<Dimension>::
patchConnectivity(const FieldList<Dimension, size_t>& flags,
                  const FieldList<Dimension, size_t>& old2new) {
  TIME_BEGIN("ConnectivityMap_patch");

  const auto domainDecompIndependent = NodeListRegistrar<Dimension>::instance().domainDecompositionIndependent();

  // We have to recompute the keys to sort nodes by excluding the 
  // nodes that are being removed.
  const auto numNodeLists = mDataBase.numNodeLists();
  const auto& nodeLists = mDataBase.nodeListPtrs();
  if (domainDecompIndependent) {
    for (auto iNodeList = 0u; iNodeList < numNodeLists; ++iNodeList) {
      for (auto i = 0u; i < nodeLists[iNodeList]->numNodes(); ++i) {
        if (flags(iNodeList, i) == 0) mKeys(iNodeList, i) = KeyTraits::maxKey;
      }
    }
  }

  // Iterate over the traversal ordering and fix it
  for (auto iNodeList = 0u; iNodeList < numNodeLists; ++iNodeList) {
    const auto numNodes = ((domainDecompIndependent or mBuildGhostConnectivity or mBuildOverlapConnectivity) ? 
                           nodeLists[iNodeList]->numNodes() :
                           nodeLists[iNodeList]->numInternalNodes());

    std::vector<size_t> iNodesToKill;
    std::vector<std::pair<int, Key>> keys;
#pragma omp parallel
    {
      std::vector<size_t> iNodesToKill_thread;
      std::vector<std::pair<int, Key>> keys_thread;

      // Patch the traversal ordering for this NodeList.
#pragma omp for schedule(dynamic)
      for (auto i = 0u; i < numNodes; ++i) {
        if (flags(iNodeList, i) == 0) {
          iNodesToKill_thread.push_back(i);
        } else {
          if (domainDecompIndependent) keys_thread.push_back(std::make_pair(old2new(iNodeList, i), mKeys(iNodeList, i)));
          mNodeTraversalIndices[iNodeList][i] = old2new(iNodeList, i);
        }
      }

#pragma omp critical
      appendSTLvectors(iNodesToKill, iNodesToKill_thread);
      appendSTLvectors(keys, keys_thread);
    }
    removeElements(mNodeTraversalIndices[iNodeList], iNodesToKill);

    // Recompute the ordering for traversing the nodes.
    {
      const auto numNodes = mNodeTraversalIndices[iNodeList].size();
      if (domainDecompIndependent) {
        std::sort(keys.begin(), keys.end(), ComparePairsBySecondElement<pair<int, Key> >());
#pragma omp parallel for
        for (auto k = 0u; k < numNodes; ++k) {
          mNodeTraversalIndices[iNodeList][k] = keys[k].first;
        }
      } else {
#pragma omp parallel for
        for (auto i = 0u; i < numNodes; ++i) {
          mNodeTraversalIndices[iNodeList][i] = i;
        }
      }
    }
  }

  // Patch the node pair structure.
  // Note here we deliberately reallocate the NodePairList, which will invalidate any
  // PairFields pointing at the original pairs.
  REQUIRE(mNodePairListPtr);
  NodePairList& currentPairs = *mNodePairListPtr;
  std::vector<NodePairIdxType> culledPairs;
  culledPairs.reserve(currentPairs.size());
#pragma omp parallel
  {
    std::vector<NodePairIdxType> culledPairs_thread;
    const auto npairs = currentPairs.size();
    culledPairs_thread.reserve(npairs);
#pragma omp for
    for (auto k = 0u; k < npairs; ++k) {
      const auto iNodeList = currentPairs[k].i_list;
      const auto jNodeList = currentPairs[k].j_list;
      const auto i = currentPairs[k].i_node;
      const auto j = currentPairs[k].j_node;
      if (flags(iNodeList, i) != 0 and flags(jNodeList, j) != 0) {
        culledPairs_thread.push_back(NodePairIdxType(old2new(iNodeList, i), iNodeList,
                                                     old2new(jNodeList, j), jNodeList));
      }
    }
#pragma omp critical
    {
      culledPairs.insert(culledPairs.end(), culledPairs_thread.begin(), culledPairs_thread.end());
    }
  }
  mNodePairListPtr = std::make_shared<NodePairList>(std::move(culledPairs));

  // Sort the NodePairList in order to enforce domain decomposition independence.
  auto& pairs = *mNodePairListPtr;
  if (domainDecompIndependent) {
    sortPairs(pairs, mKeys);
  } else {
    std::sort(pairs.begin(), pairs.end());
  }

  // Rebuild the number of neighbors per point
  mNumNeighbors = 0u;
  for (const auto& p: pairs) {
    ++mNumNeighbors(p.i_list, p.i_node);
    ++mNumNeighbors(p.j_list, p.j_node);
  }

  // If needed, rebuild the per-point connectivity
  if (connectivityBuilt()) buildPerPointConnectivity();

  // Patch the intersection lists if we're maintaining them
  if (mBuildIntersectionConnectivity) {
    IntersectionConnectivityContainer intersection;
    for (const auto& element: mIntersectionConnectivity) {
      auto pair = element.first;
      const auto& oldintersect = element.second;
      if (flags(pair.i_list, pair.i_node) != 0 and flags(pair.j_list, pair.j_node) != 0) {
        pair.i_node = old2new(pair.i_list, pair.i_node);
        pair.j_node = old2new(pair.j_list, pair.j_node);
        vector<vector<size_t>> newintersect(numNodeLists);
        for (auto klist = 0u; klist < numNodeLists; ++klist) {
          for (const auto k: oldintersect[klist]) {
            if (flags(klist, k) != 0) newintersect[klist].push_back(old2new(klist, k));
          }
        }
        intersection[pair] = newintersect;
      }
    }
    mIntersectionConnectivity = std::move(intersection);
  }

  // You can't check valid yet 'cause the NodeLists have not been resized
  // when we call patch!  The valid method should be checked by whoever called
  // this method after that point.
  //ENSURE(valid());
  TIME_END("ConnectivityMap_patch");
}

//------------------------------------------------------------------------------
// Compute the common neighbors for a pair of nodes.  Note this method 
// returns by value since this information is not stored by ConnectivityMap.
//------------------------------------------------------------------------------
template<typename Dimension>
std::vector<std::vector<size_t>>
ConnectivityMap<Dimension>::
connectivityIntersectionForNodes(const size_t nodeListi, const size_t i,
                                 const size_t nodeListj, const size_t j) const {

  // Pre-conditions.
  TIME_BEGIN("ConnectivityMap_computeIntersectionConnectivity");
  const auto& nodeLists = mDataBase.nodeListPtrs();
  const auto numNodeLists = nodeLists.size();
  const auto domainDecompIndependent = NodeListRegistrar<Dimension>::instance().domainDecompositionIndependent();
  const auto ghostConnectivity = (mBuildGhostConnectivity or
                                  mBuildOverlapConnectivity or
                                  domainDecompIndependent);
  const auto firstGhostNodei = nodeLists[nodeListi]->firstGhostNode();
  const auto firstGhostNodej = nodeLists[nodeListj]->firstGhostNode();
  REQUIRE(nodeListi < numNodeLists and
          nodeListj < numNodeLists);
  REQUIRE(ghostConnectivity or i < firstGhostNodei or j < firstGhostNodej);

  // Prepare the result.
  std::vector<std::vector<size_t>> result(numNodeLists);

  // If both nodes are internal, we simply intersect their neighbor lists.
  if (ghostConnectivity or (i < firstGhostNodei and j < firstGhostNodej)) {
    const auto& neighborsi = this->connectivityForNode(nodeListi, i);
    const auto& neighborsj = this->connectivityForNode(nodeListj, j);
    CHECK(neighborsi.size() == numNodeLists);
    CHECK(neighborsj.size() == numNodeLists);
    std::vector<size_t> neighborsijk;
    for (auto klist = 0u; klist < numNodeLists; ++klist) {
      neighborsijk.clear();
      if (domainDecompIndependent) {
        std::set_intersection(neighborsi[klist].begin(), neighborsi[klist].end(),
                              neighborsj[klist].begin(), neighborsj[klist].end(),
                              std::back_inserter(neighborsijk),
                              [&](const auto a, const auto b) { return mKeys(klist, a) < mKeys(klist, b); });
      } else {
        std::set_intersection(neighborsi[klist].begin(), neighborsi[klist].end(),
                              neighborsj[klist].begin(), neighborsj[klist].end(),
                              std::back_inserter(neighborsijk));
      }
      result[klist] = neighborsijk;
    }
  } else if (i < firstGhostNodei) {
    result = this->connectivityForNode(nodeListi, i);
  } else {
    result = this->connectivityForNode(nodeListj, j);
  }
  result[nodeListi].push_back(i);
  result[nodeListj].push_back(j);

  // That's it.
  TIME_END("ConnectivityMap_computeIntersectionConnectivity");
  return result;
}

//------------------------------------------------------------------------------
// Compute the union of neighbors for a pair of nodes.  Note this method 
// returns by value since this information is not stored by ConnectivityMap.
//------------------------------------------------------------------------------
template<typename Dimension>
std::vector<std::vector<size_t>>
ConnectivityMap<Dimension>::
connectivityUnionForNodes(const size_t nodeListi, const size_t i,
                          const size_t nodeListj, const size_t j) const {

  // Pre-conditions.
  const auto& nodeLists = mDataBase.nodeListPtrs();
  const auto numNodeLists = nodeLists.size();
  const auto domainDecompIndependent = NodeListRegistrar<Dimension>::instance().domainDecompositionIndependent();
  const auto ghostConnectivity = (mBuildGhostConnectivity or
                                  mBuildOverlapConnectivity or
                                  domainDecompIndependent);
  const auto firstGhostNodei = nodeLists[nodeListi]->firstGhostNode();
  const auto firstGhostNodej = nodeLists[nodeListj]->firstGhostNode();
  CONTRACT_VAR(ghostConnectivity);
  CONTRACT_VAR(firstGhostNodei);
  CONTRACT_VAR(firstGhostNodej);
  REQUIRE(nodeListi < numNodeLists and
          nodeListj < numNodeLists);
  REQUIRE(ghostConnectivity or i < firstGhostNodei or j < firstGhostNodej);

  // Do the deed.
  std::vector<std::vector<size_t>> result(numNodeLists);
  std::vector<std::vector<size_t>> neighborsi = this->connectivityForNode(nodeListi, i);
  std::vector<std::vector<size_t>> neighborsj = this->connectivityForNode(nodeListj, j);
  CHECK(neighborsi.size() == numNodeLists);
  CHECK(neighborsj.size() == numNodeLists);
  for (auto k = 0u; k < numNodeLists; ++k) {
    std::sort(neighborsi[k].begin(), neighborsi[k].end());
    std::sort(neighborsj[k].begin(), neighborsj[k].end());
    std::set_union(neighborsi[k].begin(), neighborsi[k].end(),
                   neighborsj[k].begin(), neighborsj[k].end(),
                   back_inserter(result[k]));
  }

  // That's it.
  return result;
}

//------------------------------------------------------------------------------
// Return the connectivity in terms of global node IDs.
//------------------------------------------------------------------------------
template<typename Dimension>
map<size_t, vector<size_t>> 
ConnectivityMap<Dimension>::
globalConnectivity(std::vector<Boundary<Dimension>*>& boundaries) const {

  // Get the set of global node IDs.
  auto globalIDs = globalNodeIDs(mDataBase);

  // Make sure all ghost nodes have the appropriate global IDs.
  for (auto* bc: boundaries) bc->applyFieldListGhostBoundary(globalIDs);
  for (auto* bc: boundaries) bc->finalizeGhostBoundary();

  // Now convert our connectivity to global IDs.
  std::map<size_t, std::vector<size_t>> result;
  const auto& nodeLists = mDataBase.nodeListPtrs();
  const auto  numNodeLists = nodeLists.size();
  CONTRACT_VAR(numNodeLists);
  for (auto [nodeListi, nodeListPtr]: enumerate(nodeLists)) {
    for (auto i = 0u; i < nodeListPtr->numInternalNodes(); ++i) {
      const auto gid = globalIDs(nodeListi, i);
      result[gid].clear();
      const auto& fullConnectivity = connectivityForNode(nodeListPtr, i);
      CHECK(fullConnectivity.size() == numNodeLists);
      for (auto nodeListj = 0u; nodeListj < numNodeLists; ++nodeListj) {
        const auto& connectivity = fullConnectivity[nodeListj];
        for (const auto j: connectivity) result[gid].push_back(globalIDs(nodeListj, j));
      }
      ENSURE(result[gid].size() == numNeighborsForNode(nodeListPtr, i));
    }
  }

  // That's it.
  return result;
}

//------------------------------------------------------------------------------
// Valid test.
//------------------------------------------------------------------------------
template<typename Dimension>
bool
ConnectivityMap<Dimension>::
valid() const {
  TIME_BEGIN("ConnectivityMap_valid");

  const auto domainDecompIndependent = NodeListRegistrar<Dimension>::instance().domainDecompositionIndependent();
  const auto ghostConnectivity = (mBuildGhostConnectivity or
                                  mBuildOverlapConnectivity or
                                  domainDecompIndependent);
  const auto& nodeLists = mDataBase.nodeListPtrs();
  const auto numNodeLists = nodeLists.size();

  // We have to have the pairs
  if (not mNodePairListPtr) {
    SpheralWarning << "ConnectivityMap::valid: failed pairs existence check\n";
    return false;
  }

  // Make sure that the NodeLists are listed in the correct sequence, and are
  // FluidNodeLists.
  {
    const auto& registrar = NodeListRegistrar<Dimension>::instance();
    const auto  names = registrar.registeredNames();
    if (not std::ranges::is_sorted(names)) {
      SpheralWarning << "ConnectivityMap::valid: Failed ordering of NodeLists\n";
      return false;
    }
  }

  // The following checks only apply to the per-point connectivity if available
  if (connectivityBuilt()) {

    // Check the offsets.
    if (mOffsets.size() != numNodeLists) {
      SpheralWarning << "ConnectivityMap::valid: Failed mOffsets.size() == numNodeLists\n";
      return false;
    }
    {
      const auto numNodes = (ghostConnectivity ? 
                             nodeLists.back()->numNodes() : 
                             nodeLists.back()->numInternalNodes());
      if (numConnectivityPoints() != mOffsets.back() + numNodes) {
        SpheralWarning << "ConnectivityMap::valid: Failed offset bounding: " << numConnectivityPoints() << " != " << mOffsets.back() << " + " << numNodes << "\n";
        return false;
      }
    }

    // Iterate over each NodeList entered.
    for (auto [nodeListIDi, nodeListPtri]: enumerate(nodeLists)) {

      // Are all internal nodes represented?
      const auto numNodes = (ghostConnectivity ?
                             nodeListPtri->numNodes() : 
                             nodeListPtri->numInternalNodes());
      //const int firstGhostNodei = nodeListPtri->firstGhostNode();
      if (((nodeListIDi < numNodeLists - 1u) and ((mOffsets[nodeListIDi + 1] - mOffsets[nodeListIDi]) != numNodes)) or
          ((nodeListIDi == numNodeLists - 1u) and ((numConnectivityPoints() - (size_t)mOffsets[nodeListIDi]) != numNodes))) {
        SpheralWarning << "ConnectivityMap::valid: Failed test that all nodes set for NodeList " << nodeListPtri->name() << "\n";
        return false;
      }

      // Iterate over the nodes for this NodeList.
      const auto ioff = mOffsets[nodeListIDi];
      for (auto i = 0u; i < numNodes; ++i) {

        // The set of neighbors for this node.  This has to be sized as the number of
        // NodeLists.
        const auto allNeighborsForNode = connectivityForPoint(ioff + i);
        if (allNeighborsForNode.size() != numNodeLists) {
          SpheralWarning << "ConnectivityMap::valid: Failed allNeighborsForNode.size() == numNodeLists\n";
          return false;
        }

        // Iterate over the sets of NodeList neighbors for this node.
        for (auto [nodeListIDj, nodeListPtrj]: enumerate(nodeLists)) {
          //const int firstGhostNodej = nodeListPtrj->firstGhostNode();
          const auto& neighbors = allNeighborsForNode[nodeListIDj];

          // We require that the node IDs be sorted, unique, and of course in a valid range.
          if (neighbors.size() > 0) {
            const auto maxNeighbor = *std::max_element(neighbors.begin(), neighbors.end());

            if (maxNeighbor >= nodeListPtrj->numNodes()) {
              SpheralWarning << "ConnectivityMap::valid: Failed test that neighbors must be valid IDs: " << maxNeighbor << " " << nodeListPtrj->numNodes() << "\n";
              return false;
            }

            // // When enforcing domain independence the ith node may be a ghost, but all of it's neighbors should
            // // be internal.
            // if (domainDecompIndependent and (i >= firstGhostNodei) and (maxNeighbor > firstGhostNodej)) {
            //   SpheralWarning << "ConnectivityMap::valid: Failed test that all neighbors of a ghost node should be internal." << "\n";
            //   return false;
            // }

            for (auto k = 1u; k < neighbors.size(); ++k) {
              if (domainDecompIndependent) {
                // In the case of domain decomposition reproducibility, neighbors are sorted
                // by hashed IDs.
                if (mKeys(nodeListIDj, neighbors[k]) < mKeys(nodeListIDj, neighbors[k - 1])) {
                  SpheralWarning << "ConnectivityMap::valid: Failed test that neighbors must be sorted for node " << i << "\n";
                  for (const auto n: neighbors) SpheralWarning << "(" << n << " " << mKeys(nodeListIDj, n) << ") ";
                  SpheralWarning << "\n";
                  return false;
                }

              } else {
                // Otherwise they should be sorted by local ID.
                if (neighbors[k] <= neighbors[k - 1]) {
                  SpheralWarning << "ConnectivityMap::valid: Failed test that neighbors must be sorted" << "\n";
                  for (const auto n: neighbors) SpheralWarning << " " << n;
                  SpheralWarning << "\n";
                  return false;
                }
              }
            }
          }

          // Check that the connectivity is symmetric.
          for (auto j: neighbors) {
            if (ghostConnectivity or (j < nodeListPtrj->numInternalNodes())) {
              const auto& otherNeighbors = connectivityForNode(nodeListPtrj, j);
              if (std::find(otherNeighbors[nodeListIDi].begin(),
                            otherNeighbors[nodeListIDi].end(),
                            i) == otherNeighbors[nodeListIDi].end()) {
                SpheralWarning << "ConnectivityMap::valid: Failed test that neighbors must be symmetric: " 
                               << i << " <> " << j 
                               << "  numneigbors(i)=" << neighbors.size() 
                               << "  numneigbors(j)=" << otherNeighbors[nodeListIDi].size() 
                               << "\n";
                SpheralWarning << "   " << i << " : ";
                for (const auto n: neighbors) SpheralWarning << " " << n;
                SpheralWarning << "\n"
                               << "   " << j << " : ";
                for (const auto n: otherNeighbors[nodeListIDi]) SpheralWarning << " " << n;
                SpheralWarning << "\n";
                return false;
              }
            }
          }

        }
      }
    }
  }

  // Check that if we are using domain decompostion independence then the keys 
  // have been calculated.
  if (domainDecompIndependent) {
    for (auto* nptr: nodeLists) {
      if (not mKeys.haveNodeList(*nptr)) {
        SpheralWarning << "ConnectivityMap::valid: missing information from Keys for " <<  nptr->name() << "\n";
        return false;
      }
    }
  }

  // Make sure all nodes are listed in the node index traversal stuff.
  if (mNodeTraversalIndices.size() != numNodeLists) {
    SpheralWarning << "ConnectivityMap::valid: mNodeTraversalIndices wrong size!" << "\n";
    return false;
  }
  for (auto nodeList = 0u; nodeList < numNodeLists; ++nodeList) {
    const auto numExpected = domainDecompIndependent ? nodeLists[nodeList]->numNodes() : nodeLists[nodeList]->numInternalNodes();
    bool ok = mNodeTraversalIndices[nodeList].size() == numExpected;
    for (auto i = 0u; i < numExpected; ++i) {
      ok = ok and (std::count(mNodeTraversalIndices[nodeList].begin(),
                              mNodeTraversalIndices[nodeList].end(),
                              i) == 1);
    }
    if (not ok) {
      SpheralWarning << "ConnectivityMap::valid: mNodeTraversalIndices elements messed up!" << "\n";
      return false;
    }
  }

  // // Check that the number of neighbors is set correctly
  // FieldList<Dimension, size_t> numNeighborsCheck(FieldStorageType::CopyFields);
  // for (const auto* nptr: mNodeLists) numNeighborsCheck.appendNewField("Number of neighbors", *nptr, 0u);
  // for (const auto& p: *mNodePairListPtr) {
  //   ++numNeighborsCheck(p.i_list, p.i_node);
  //   ++numNeighborsCheck(p.j_list, p.j_node);
  // }
  // if (mNumNeighbors != numNeighborsCheck) {
  //   cerr << "ConnectivityMap::valid: numNeighbors not tallied correctly:" << endl;
  //   for (auto k = 0u; k < numNodeLists; ++k) {
  //     const auto n = mNodeLists[k]->numNodes();
  //     for (auto i = 0u; i < n; ++i) {
  //       if (mNumNeighbors(k,i) != numNeighborsCheck(k,i)) cerr << "  @(" << k << "," << i << ") : " << mNumNeighbors(k,i) << " != " << numNeighborsCheck(k,i) << endl;
  //     }
  //   }
  //   return false;
  // }

  // Everything must be OK.
  TIME_END("ConnectivityMap_valid");
  return true;
}

//------------------------------------------------------------------------------
// computeConnectivity dispatch method necessary since Neighbor is a std::variant
//------------------------------------------------------------------------------
template<typename Dimension>
template<typename ExecutionPolicy>
void
ConnectivityMap<Dimension>::
computeConnectivity() {
  if (mDataBase.numNodeLists() == 0u) {
    mOffsets.clear();
    mConnectivityBucketOffsets.clear();
    mConnectivityNeighbors.clear();
    mOverlapConnectivity.clear();
    mNodeTraversalIndices.clear();
    mIntersectionConnectivity.clear();
    mNumNeighbors = mDataBase.newGlobalFieldList(size_t(0u), "Number of neighbors");
    mNodePairListPtr = std::make_shared<NodePairList>();
    return;
  }
  const auto& neighborVariant = mDataBase.neighbor();
  visitNeighbor(neighborVariant,
                [this](const auto& neighbor) {
                  this->template computeConnectivityImpl<ExecutionPolicy>(neighbor);
                });
}

//------------------------------------------------------------------------------
// Internal method to build the connectivity for the requested set of NodeLists.
//------------------------------------------------------------------------------
template<typename Dimension>
template<typename ExecutionPolicy, typename NeighborType>
void
ConnectivityMap<Dimension>::
computeConnectivityImpl(const NeighborType& neighbor) {
  TIME_BEGIN("ConnectivityMap_computeConnectivity");

  using Key = typename KeyTraits::Key;

  // Do we need to build the ghost connectivity as well?
  const auto domainDecompIndependent = NodeListRegistrar<Dimension>::instance().domainDecompositionIndependent();
  const auto ghostConnectivity = (mBuildGhostConnectivity or
                                  mBuildOverlapConnectivity or
                                  domainDecompIndependent);
  const auto nodeLists = mDataBase.nodeListPtrs();
  const auto numNodeLists = nodeLists.size();
  const auto etaMax = neighbor.kernelExtent();
  const auto etaMax2 = etaMax*etaMax;

  // Erase any prior information.
  mOffsets.clear();               // computed in buildPointConnectivity
  mConnectivityBucketOffsets.clear(); // computed in buildPointConnectivity
  mConnectivityNeighbors.clear();     // computed in buildPointConnectivity
  mOverlapConnectivity.clear();   // computed from point connectivity
  mNodeTraversalIndices = std::vector<std::vector<size_t>>(numNodeLists);
  mIntersectionConnectivity.clear();
  mNumNeighbors = mDataBase.newGlobalFieldList(size_t(0u), "Number of neighbors");

  // Fill in the ordering for walking the nodes.
  if (domainDecompIndependent) {
    // If we're trying to be domain decomposition independent, we need a key to sort
    // by that will give us a unique ordering regardless of position.  The Morton ordered
    // hash fills the bill.
    mKeys = mortonOrderIndices(mDataBase);
    for (auto [k, nptr]: enumerate(nodeLists)) {
      const auto n = nptr->numNodes();
      mNodeTraversalIndices[k].resize(n);
      std::vector<std::pair<size_t, Key>> keys;
      keys.reserve(n);
      for (size_t i = 0u; i < n; ++i) keys.push_back(make_pair(i, mKeys(k, i)));
      std::sort(keys.begin(), keys.end(), ComparePairsBySecondElement<std::pair<int, Key> >());
      for (size_t i = 0u; i < n; ++i) mNodeTraversalIndices[k][i] = keys[i].first;
      CHECK(mNodeTraversalIndices[k].size() == n);
    }
  } else {
    for (auto [k, nptr]: enumerate(nodeLists)) {
      const auto n = nptr->numInternalNodes();
      mNodeTraversalIndices[k].resize(n);
      for (size_t i = 0u; i < n; ++i) mNodeTraversalIndices[k][i] = i;
    }
  }

  // Get the position and H fields.
  ViewManager<Dimension> geometryViews;
  const auto position = geometryViews.fields(mDataBase.globalPosition());
  const auto H = geometryViews.fields(mDataBase.globalHfield());

  // Prepare memory for our results.  Each Neighbor view exposes independent
  // master groups and visits their neighbors without requiring ConnectivityMap
  // to materialize coarse-neighbor lists.
  std::vector<NodePairIdxType> nodePairs;
  const auto neighborView = neighbor.view();
  using NeighborViewType = std::remove_cvref_t<decltype(neighborView)>;
  using MasterNeighborExecutionPolicy = std::conditional_t<NeighborViewType::parallelMasterNeighborIteration,
                                                           ExecutionPolicy,
                                                           RAJA::seq_exec>;
  ViewManager<Dimension> workViews;
  const auto work = workViews.fields(mDataBase.globalWork());
  auto pairCapacity = std::max(size_t(1u),
                               mNodePairListPtr ?
                               mNodePairListPtr->size() :
                               size_t(mDataBase.numNodes() * mDataBase.maxNodesPerSmoothingScale() / 2.0));
  bool outputFits = false;
  bool recordWork = true;

  while (not outputFits) {
    nodePairs.resize(pairCapacity);
    std::vector<size_t> pairCountStorage(1u, 0u);
    typename NeighborViewType::template ContainerView<NodePairIdxType> pairView;
    typename NeighborViewType::template ContainerView<size_t> pairCountView;
    GPUUtils::initMAView(pairView, nodePairs);
    GPUUtils::initMAView(pairCountView, pairCountStorage);

    {
      ViewManager<Dimension> outputViews;
      outputViews.enroll(pairView);
      outputViews.enroll(pairCountView);
      outputViews.touch(chai::CPU);

      const auto numMasterGroups = neighborView.numMasterGroups();
      RAJA::forall<MasterNeighborExecutionPolicy>(TRS_UINT(0u, numMasterGroups),
      [=] SPHERAL_HOST_DEVICE (const size_t groupIndex) {
        const auto numMembers = neighborView.numMasters(groupIndex);
        if (numMembers == 0u) return;

#ifndef SPHERAL_ENABLE_GPU
        const auto start = Timing::currentTime();
#endif

        neighborView.forEachMasterNeighbor(groupIndex, position, H, ghostConnectivity,
        [=] SPHERAL_HOST_DEVICE (const NodeID jnode) {
          const auto jNodeList = jnode.first;
          const auto j = jnode.second;
          const auto& rj = position(jNodeList, j);
          const auto& Hj = H(jNodeList, j);
          const auto firstGhostNodej = neighborView.firstGhostNode(jNodeList);

          for (auto imaster = 0u; imaster < numMembers; ++imaster) {
            const auto inode = neighborView.master(groupIndex, imaster);
            const auto iNodeList = inode.first;
            const auto i = inode.second;
            if (ghostConnectivity or i < neighborView.firstGhostNode(iNodeList)) {
              const auto rij = position(iNodeList, i) - rj;
              const auto eta2i = (H(iNodeList, i)*rij).magnitude2();
              const auto eta2j = (Hj*rij).magnitude2();
              const auto calculatePair = ((jNodeList > iNodeList) or
                                          (jNodeList == iNodeList and j > i) or
                                          (jNodeList < iNodeList and j >= firstGhostNodej));
              if ((eta2i <= etaMax2 or eta2j <= etaMax2) and
                  (iNodeList != jNodeList or i != j) and
                  calculatePair) {
                const auto pairIndex = RAJA::atomicAdd<RAJA::auto_atomic>(&pairCountView[0], size_t(1u));
                if (pairIndex < pairView.size()) {
                  pairView[pairIndex] = NodePairIdxType(i, iNodeList, j, jNodeList);
                }
              }
            }
          }
        });

#ifndef SPHERAL_ENABLE_GPU
        if (recordWork) {
          size_t numInternalMasters = 0u;
          for (auto imaster = 0u; imaster < numMembers; ++imaster) {
            const auto inode = neighborView.master(groupIndex, imaster);
            if (ghostConnectivity or inode.second < neighborView.firstGhostNode(inode.first)) ++numInternalMasters;
          }
          if (numInternalMasters > 0u) {
            const auto workPerMaster = Timing::difference(start, Timing::currentTime())/numInternalMasters;
            for (auto imaster = 0u; imaster < numMembers; ++imaster) {
              const auto inode = neighborView.master(groupIndex, imaster);
              if (ghostConnectivity or inode.second < neighborView.firstGhostNode(inode.first)) {
                work(inode.first, inode.second) += workPerMaster;
              }
            }
          }
        }
#endif
      });
      GPU_ERROR_CHECK
      outputViews.move(chai::CPU);
      outputViews.free();
    }

    const auto numNodePairs = pairCountStorage[0];
    outputFits = numNodePairs <= pairCapacity;
    if (outputFits) {
      nodePairs.resize(numNodePairs);
    } else {
      pairCapacity = std::max(numNodePairs, size_t(1.1*pairCapacity));
    }
    recordWork = false;
  }

  // Verify that the master groups cover each requested node exactly once.
  BEGIN_CONTRACT_SCOPE
  auto flagNodeDone = mDataBase.newGlobalFieldList(0);
  for (auto groupIndex = 0u; groupIndex < neighborView.numMasterGroups(); ++groupIndex) {
    const auto numMembers = neighborView.numMasters(groupIndex);
    for (auto imaster = 0u; imaster < numMembers; ++imaster) {
      const auto inode = neighborView.master(groupIndex, imaster);
      if (ghostConnectivity or inode.second < neighborView.firstGhostNode(inode.first)) {
        CHECK2(flagNodeDone(inode.first, inode.second) == 0,
               "Duplicate master (" << inode.first << " " << inode.second << ")");
        flagNodeDone(inode.first, inode.second) = 1;
      }
    }
  }
  for (auto [iNodeList, nptr]: enumerate(nodeLists)) {
    const auto n = ghostConnectivity ? nptr->numNodes() : nptr->numInternalNodes();
    for (auto i = 0u; i < n; ++i) {
      ENSURE2(flagNodeDone(iNodeList, i) == 1,
              "Missed connnectivity for (" << iNodeList << " " << i << ")");
    }
  }
  END_CONTRACT_SCOPE

  // mNodePairListPtr = std::make_shared<NodePairList>(std::move(nodePairs));

  // // Sort the NodePairList in order to enforce domain decomposition independence.
  // if (domainDecompIndependent) {
  //   sortPairs(*mNodePairListPtr, mKeys);
  // } else {
  //   std::sort(mNodePairListPtr->begin(), mNodePairListPtr->end());
  // }

  // Sort the NodePairList in order to enforce domain decomposition independence.
  // RAJA::sort_pairs sorts arithmetic keys efficiently on both host and device
  // while carrying the complete NodePairIdxType values along with them.
  ViewManager<Dimension> decompositionKeyViews;
  if (not nodePairs.empty()) {
    using SortKey = NodePairIdxType::HashType;
    using ExecutionResource = typename RAJA::resources::get_resource<ExecutionPolicy>::type;
    constexpr auto executionSpace = std::is_same_v<ExecutionResource, camp::resources::Host> ?
                                    chai::CPU : chai::GPU;
    std::vector<SortKey> pairSortKeys(nodePairs.size());
    typename NeighborViewType::template ContainerView<SortKey> pairSortKeyView;
    typename NeighborViewType::template ContainerView<NodePairIdxType> sortPairView;
    GPUUtils::initMAView(pairSortKeyView, pairSortKeys);
    GPUUtils::initMAView(sortPairView, nodePairs);
    ViewManager<Dimension> sortViews;
    sortViews.enroll(pairSortKeyView);
    sortViews.enroll(sortPairView);
    sortViews.touch(chai::CPU);

    const auto decompositionKeys = decompositionKeyViews.fields(mKeys);
    RAJA::forall<ExecutionPolicy>(TRS_UINT(0u, nodePairs.size()),
    [=] SPHERAL_HOST_DEVICE (const size_t pairIndex) {
      auto& pair = sortPairView[pairIndex];
      if (domainDecompIndependent) {
        auto ikey = decompositionKeys(pair.i_list, pair.i_node);
        auto jkey = decompositionKeys(pair.j_list, pair.j_node);
        if (ikey > jkey) {
          const auto oldIList = pair.i_list;
          const auto oldINode = pair.i_node;
          pair.i_list = pair.j_list;
          pair.i_node = pair.j_node;
          pair.j_list = oldIList;
          pair.j_node = oldINode;
          const auto oldIKey = ikey;
          ikey = jkey;
          jkey = oldIKey;
        }
        pairSortKeyView[pairIndex] = hashKeys(ikey, jkey);
      } else {
        pairSortKeyView[pairIndex] = pair.hash();
      }
    });
    GPU_ERROR_CHECK

    sortViews.move(executionSpace);
#ifdef SPHERAL_UNIFIED_MEMORY
    auto* pairSortKeyData = pairSortKeyView.data();
    auto* sortPairData = sortPairView.data();
#else
    auto* pairSortKeyData = pairSortKeyView.data(executionSpace);
    auto* sortPairData = sortPairView.data(executionSpace);
#endif
    RAJA::sort_pairs<ExecutionPolicy>(RAJA::make_span(pairSortKeyData, pairSortKeys.size()),
                                      RAJA::make_span(sortPairData, nodePairs.size()));
    GPU_ERROR_CHECK
    GPUUtils::move(sortPairView, chai::CPU);
    sortViews.free();
  }
  mNodePairListPtr = std::make_shared<NodePairList>(std::move(nodePairs));

  // Build the number of neighbors per point.  Multiple pairs can share either
  // endpoint, so these increments must be atomic for parallel policies.
  ViewManager<Dimension> numNeighborViews;
  auto numNeighbors = numNeighborViews.refFields(mNumNeighbors);
  const auto pairs = mNodePairListPtr->view();
  RAJA::forall<ExecutionPolicy>(TRS_UINT(0u, pairs.size()),
  [=] SPHERAL_HOST_DEVICE (const size_t pairIndex) {
    const auto& pair = pairs[pairIndex];
    RAJA::atomicAdd<RAJA::auto_atomic>(&numNeighbors(pair.i_list, pair.i_node), size_t(1u));
    RAJA::atomicAdd<RAJA::auto_atomic>(&numNeighbors(pair.j_list, pair.j_node), size_t(1u));
  });
  GPU_ERROR_CHECK
  numNeighborViews.move(chai::CPU);

  // The CPU overlap-connectivity path reads the geometry and decomposition
  // keys.  Leave these inputs resident on device when that path is not needed.
  if (mBuildOverlapConnectivity) {
    geometryViews.move(chai::CPU);
    if (domainDecompIndependent) decompositionKeyViews.move(chai::CPU);
  }

  // Overlap and intersection connectivity are based on the per-point neighbors, so build that if necessary
  if (mBuildOverlapConnectivity or mBuildIntersectionConnectivity) {
    this->template buildPerPointConnectivity<ExecutionPolicy>();
  }

  // Do we need overlap connectivity?
  if (mBuildOverlapConnectivity) {
    TIME_BEGIN("ConnectivityMap_computeOverlapConnectivity");

    // To start out, *all* neighbors of a node (gather and scatter) are overlap neighbors.  Therefore we
    // first just copy the neighbor connectivity.
    mOverlapConnectivity.assign(numConnectivityPoints(),
                                std::vector<std::vector<size_t>>(numNodeLists));
    for (auto pointIndex = 0u; pointIndex < numConnectivityPoints(); ++pointIndex) {
      const auto connectivity = connectivityForPoint(pointIndex);
      for (auto nodeListID = 0u; nodeListID < numNodeLists; ++nodeListID) {
        const auto neighbors = connectivity[nodeListID];
        mOverlapConnectivity[pointIndex][nodeListID].assign(neighbors.begin(), neighbors.end());
      }
    }

    for (auto [iNodeList, nodeListPtr]: enumerate(nodeLists)) {
      const auto n = nodeListPtr->numNodes();
      for (auto i = 0u; i < n; ++i) {
        const auto neighborsi = connectivityForPoint(mOffsets[iNodeList] + i);
        CHECK(neighborsi.size() == numNodeLists);
        const auto& ri = position(iNodeList, i);
        const auto& Hi = H(iNodeList, i);

        // The points that have i in common are overlap neighbors with one another
        // for (auto jN1 = 0; jN1 < numNodeLists; ++jN1) {
        //   for (const auto j1 : neighborsi[jN1]) {
        //     for (auto jN2 = 0; jN2 < numNodeLists; ++jN2) {
        //       for (const auto j2 : neighborsi[jN2]) {
        //         if (!(jN1 == jN2  && j1 == j2)) {
        //           insertUnique(mOffsets, mOverlapConnectivity, mKeys, domainDecompIndependent,
        //                        jN1, j1, jN2, j2);
        //         }
        //       }
        //     }
        //   }
        // }
        
        // Find all the gather neighbors of i.
        for (auto jN1 = 0u; jN1 < numNodeLists; ++jN1) {
          for (const auto j1: neighborsi[jN1]) {
            const auto& rj1 = position(jN1, j1);
            const auto& Hj1 = H(jN1, j1);
            if ((Hi*(rj1 - ri)).magnitude2() <= etaMax2) {                           // Is j1 a gather neighbor of i?

              // Check if i and j1 have overlap directly.
              if ((Hj1*(rj1 - ri)).magnitude2() <= etaMax2) {
                insertUnique(mOffsets, mOverlapConnectivity, mKeys, domainDecompIndependent,
                             iNodeList, i, jN1, j1);
                insertUnique(mOffsets, mOverlapConnectivity, mKeys, domainDecompIndependent,
                             jN1, j1, iNodeList, i);
              }

              // Find the gather neighbors of j1, all of which share overlap with i.
              const auto neighborsj1 = connectivityForPoint(mOffsets[jN1] + j1);
              for (auto jN2 = 0u; jN2 < numNodeLists; ++jN2) {
                for (const auto j2: neighborsj1[jN2]) {
                  const auto& rj2 = position(jN2, j2);
                  const auto& Hj2 = H(jN2, j2);
                  if ((Hj2*(rj2 - rj1)).magnitude2() <= etaMax2) {                   // Is j2 a scatter neighbor of j1?
                    insertUnique(mOffsets, mOverlapConnectivity, mKeys, domainDecompIndependent,
                                 iNodeList, i, jN2, j2);
                    insertUnique(mOffsets, mOverlapConnectivity, mKeys, domainDecompIndependent,
                                 jN2, j2, iNodeList, i);
                  }
                }
              }
            }
          }
        }
      }
    }
    TIME_END("ConnectivityMap_computeOverlapConnectivity");
  }

  // Are we building intersection connectivity?
  if (mBuildIntersectionConnectivity) {
    TIME_BEGIN("ConnectivityMap_precomputeIntersectionConnectivity");
    auto& pairs = *mNodePairListPtr;
    const auto npairs = pairs.size();
#pragma omp parallel
    {
      IntersectionConnectivityContainer intersection_private;
#pragma omp for
      for (auto k = 0u; k < npairs; ++k) {
        const auto& pair = pairs[k];
        intersection_private[pair] = this->connectivityIntersectionForNodes(pair.i_list, pair.i_node,
                                                                            pair.j_list, pair.j_node);
      }
#pragma omp critical
      {
        for (const auto& element: intersection_private) {
          mIntersectionConnectivity[element.first] = element.second;
        }
      } // omp critical
    }   // omp parallel
    TIME_END("ConnectivityMap_precomputeIntersectionConnectivity");
  }

  // {
  //   tpre = allReduce(unsigned(tpre), SPHERAL_OP_SUM) / Process::getTotalNumberOfProcesses() / CLOCKS_PER_SEC;
  //   tmaster = allReduce(unsigned(tmaster), SPHERAL_OP_SUM) / Process::getTotalNumberOfProcesses() / CLOCKS_PER_SEC;
  //   trefine = allReduce(unsigned(trefine), SPHERAL_OP_SUM) / Process::getTotalNumberOfProcesses() / CLOCKS_PER_SEC;
  //   twalk = allReduce(unsigned(twalk), SPHERAL_OP_SUM) / Process::getTotalNumberOfProcesses() / CLOCKS_PER_SEC;
  //   if (Process::getRank() == 0) {
  //     std::cerr << "ConnectivityMap timings (pre, master, refine, walk) = " << tpre << " " << tmaster << " " << trefine << " " << twalk << std::endl;
  //   }
  // }

  // Post conditions.
  BEGIN_CONTRACT_SCOPE
  // Make sure we're ready to be used.
  ENSURE(valid());
  END_CONTRACT_SCOPE

  TIME_END("ConnectivityMap_computeConnectivity");
}

//------------------------------------------------------------------------------
// Build the per-point connectivity as deterministic directed edges sorted into
// CSR buckets.  The original pair ordinal is part of each sort key, preserving
// the ordering produced by the sorted NodePairList under parallel execution.
//------------------------------------------------------------------------------
template<typename Dimension>
template<typename ExecutionPolicy>
void
ConnectivityMap<Dimension>::
buildPerPointConnectivity() {
  TIME_BEGIN("ConnectivityMap_buildPerPointConnectivity");

  // Double check we're starting fresh
  mOffsets.clear();
  mConnectivityBucketOffsets.clear();
  mConnectivityNeighbors.clear();

  // Count how many nodes we need to use per NodeList
  const bool domainDecompIndependent = NodeListRegistrar<Dimension>::instance().domainDecompositionIndependent();
  const bool includeGhosts = domainDecompIndependent or mBuildGhostConnectivity or mBuildOverlapConnectivity;
  const auto& nodeLists = mDataBase.nodeListPtrs();
  const auto numNodesInNodeList = [&](const size_t k) { return (includeGhosts ?
                                                                nodeLists[k]->numNodes() :
                                                                nodeLists[k]->numInternalNodes()); };
  const auto numNodeLists = nodeLists.size();
  if (numNodeLists == 0u) {
    mOverlapConnectivity.clear();
    TIME_END("ConnectivityMap_buildPerPointConnectivity");
    return;
  }
  std::vector<size_t> numNodes(numNodeLists);
  for (auto k = 0u; k < numNodeLists; ++k) numNodes[k] = numNodesInNodeList(k);

  // Build the offsets
  mOffsets.resize(numNodeLists);
  mOffsets[0u] = 0u;
  for (auto k = 1u; k < numNodeLists; ++k) {
    mOffsets[k] = mOffsets[k - 1u] + numNodes[k - 1u];
  }

  const auto numPoints = mOffsets.back() + numNodes.back();
  const auto numBuckets = numPoints*numNodeLists;
  mConnectivityBucketOffsets.assign(numBuckets + 1u, 0u);

  const auto pairs = mNodePairListPtr->view();
  const auto numPairs = pairs.size();
  if (numPairs > 0u) {
    const auto invalidKey = std::numeric_limits<size_t>::max();
    REQUIRE2(numBuckets <= invalidKey/numPairs,
             "ConnectivityMap directed-edge sort key overflow: "
             << numBuckets << " buckets and " << numPairs << " pairs");

    // Emit at most two directed edges per pair.  Invalid reverse edges sort to
    // the end and are excluded by the final CSR offset.
    std::vector<size_t> edgeKeys(2u*numPairs, invalidKey);
    std::vector<size_t> edgeNeighbors(2u*numPairs, 0u);
    std::vector<size_t> firstGhostNodes(numNodeLists);
    for (auto nodeListID = 0u; nodeListID < numNodeLists; ++nodeListID) {
      firstGhostNodes[nodeListID] = nodeLists[nodeListID]->firstGhostNode();
    }

#ifdef SPHERAL_UNIFIED_MEMORY
    using StorageView = std::span<size_t>;
#else
    using StorageView = chai::ManagedArray<size_t>;
#endif
    StorageView edgeKeyView, edgeNeighborView, bucketOffsetView;
    StorageView pointOffsetView, firstGhostNodeView;
    GPUUtils::initMAView(edgeKeyView, edgeKeys);
    GPUUtils::initMAView(edgeNeighborView, edgeNeighbors);
    GPUUtils::initMAView(bucketOffsetView, mConnectivityBucketOffsets);
    GPUUtils::initMAView(pointOffsetView, mOffsets);
    GPUUtils::initMAView(firstGhostNodeView, firstGhostNodes);

    ViewManager<Dimension> buildViews;
    buildViews.enroll(edgeKeyView);
    buildViews.enroll(edgeNeighborView);
    buildViews.enroll(bucketOffsetView);
    buildViews.enroll(pointOffsetView);
    buildViews.enroll(firstGhostNodeView);
    buildViews.touch(chai::CPU);

    RAJA::forall<ExecutionPolicy>(TRS_UINT(0u, numPairs),
    [=] SPHERAL_HOST_DEVICE (const size_t pairIndex) {
      const auto& pair = pairs[pairIndex];
      const auto iPoint = pointOffsetView[pair.i_list] + pair.i_node;
      const auto iBucket = iPoint*numNodeLists + pair.j_list;
      const auto iEdge = 2u*pairIndex;
      edgeKeyView[iEdge] = iBucket*numPairs + pairIndex;
      edgeNeighborView[iEdge] = pair.j_node;
      RAJA::atomicAdd<RAJA::auto_atomic>(&bucketOffsetView[iBucket + 1u], size_t(1u));

      if (includeGhosts or pair.j_node < firstGhostNodeView[pair.j_list]) {
        const auto jPoint = pointOffsetView[pair.j_list] + pair.j_node;
        const auto jBucket = jPoint*numNodeLists + pair.i_list;
        const auto jEdge = iEdge + 1u;
        edgeKeyView[jEdge] = jBucket*numPairs + pairIndex;
        edgeNeighborView[jEdge] = pair.i_node;
        RAJA::atomicAdd<RAJA::auto_atomic>(&bucketOffsetView[jBucket + 1u], size_t(1u));
      }
    });
    GPU_ERROR_CHECK

    using ExecutionResource = typename RAJA::resources::get_resource<ExecutionPolicy>::type;
    constexpr auto executionSpace = std::is_same_v<ExecutionResource, camp::resources::Host> ?
                                    chai::CPU : chai::GPU;
    buildViews.move(executionSpace);
#ifdef SPHERAL_UNIFIED_MEMORY
    auto* edgeKeyData = edgeKeyView.data();
    auto* edgeNeighborData = edgeNeighborView.data();
    auto* bucketOffsetData = bucketOffsetView.data();
#else
    auto* edgeKeyData = edgeKeyView.data(executionSpace);
    auto* edgeNeighborData = edgeNeighborView.data(executionSpace);
    auto* bucketOffsetData = bucketOffsetView.data(executionSpace);
#endif
    RAJA::sort_pairs<ExecutionPolicy>(RAJA::make_span(edgeKeyData, edgeKeys.size()),
                                      RAJA::make_span(edgeNeighborData, edgeNeighbors.size()));
    RAJA::inclusive_scan_inplace<ExecutionPolicy>(
      RAJA::make_span(bucketOffsetData, mConnectivityBucketOffsets.size()));
    GPU_ERROR_CHECK

    // Only the sorted neighbor values and CSR offsets are outputs.  Avoid
    // copying the temporary keys and small input tables back from device.
    GPUUtils::move(edgeNeighborView, chai::CPU);
    GPUUtils::move(bucketOffsetView, chai::CPU);
    buildViews.free();

    const auto numDirectedEdges = mConnectivityBucketOffsets.back();
    edgeNeighbors.resize(numDirectedEdges);
    mConnectivityNeighbors = std::move(edgeNeighbors);
  }

  TIME_END("ConnectivityMap_buildPerPointConnectivity");
}

//------------------------------------------------------------------------------
// Default-policy entry point used by lazy host API access and patching.
//------------------------------------------------------------------------------
template<typename Dimension>
void
ConnectivityMap<Dimension>::
buildPerPointConnectivity() {
  this->template buildPerPointConnectivity<EXEC_POLICY>();
}

}
