text = """
//------------------------------------------------------------------------------
// Explicit instantiation.
//------------------------------------------------------------------------------
#include "Neighbor/ConnectivityMap.cc"
#include "Geometry/Dimension.hh"

template class Spheral::ConnectivityMap<Spheral::Dim< %(ndim)s > >;

template void Spheral::ConnectivityMap<Spheral::Dim< %(ndim)s >>::rebuildForExecutionPolicy<RAJA::seq_exec>(bool, bool, bool);
#ifdef SPHERAL_ENABLE_OPENMP
template void Spheral::ConnectivityMap<Spheral::Dim< %(ndim)s >>::rebuildForExecutionPolicy<RAJA::omp_parallel_for_exec>(bool, bool, bool);
#endif
#ifdef SPHERAL_ENABLE_CUDA
template void Spheral::ConnectivityMap<Spheral::Dim< %(ndim)s >>::rebuildForExecutionPolicy<RAJA::cuda_exec<GPU_BLOCK_SIZE>>(bool, bool, bool);
#endif
#ifdef SPHERAL_ENABLE_HIP
template void Spheral::ConnectivityMap<Spheral::Dim< %(ndim)s >>::rebuildForExecutionPolicy<RAJA::hip_exec<GPU_BLOCK_SIZE>>(bool, bool, bool);
#endif
"""
