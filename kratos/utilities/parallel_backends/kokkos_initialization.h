//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

#pragma once

namespace Kratos::Internals
{

/** Initializes Kokkos if it was not done before by someone else. In this case it is also finalized at the end of the execution.
 * It is shared by the Kokkos backend and the device utilities.
 */
void InitializeKokkos();

/** Number of threads to initialize Kokkos, the largest requested value is used. It has no effect if it is already initialized.
 * By default Kokkos uses as many threads as OpenMP.
 */
void RequestKokkosThreads(int NumThreads);

} // namespace Kratos::Internals
