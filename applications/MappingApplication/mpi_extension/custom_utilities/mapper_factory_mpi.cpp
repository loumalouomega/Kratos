//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Philipp Bucher, Jordi Cotela
//
// See Master-Thesis P.Bucher
// "Development and Implementation of a Parallel
//  Framework for Non-Matching Grid Mapping"

// System includes

// External includes

// Project includes
#include "factories/mapper_factory.h"
#include "mapper_mpi_define.h"
#include "mapper_mpi_define_experimental.h"


namespace Kratos {

///////////////////////////////////////////////////////////////////////////////////////////////////
// Class template instantiation
#ifdef HAVE_EPETRA
template class MapperFactory< MPIMapperDefinitions::SparseSpaceType, MPIMapperDefinitions::DenseSpaceType >;
#endif
#ifdef HAVE_TPETRA
template class MapperFactory< MPIMapperDefinitionsExperimental::SparseSpaceType, MPIMapperDefinitionsExperimental::DenseSpaceType >;
#endif

}  // namespace Kratos.
