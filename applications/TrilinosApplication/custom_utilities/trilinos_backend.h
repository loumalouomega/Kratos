//  KRATOS  _____     _ _ _
//         |_   _| __(_) (_)_ __   ___  ___
//           | || '__| | | | '_ \ / _ \/ __|
//           | || |  | | | | | | | (_) \__
//           |_||_|  |_|_|_|_| |_|\___/|___/ APPLICATION
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

#pragma once

// System includes
#include <string>
#include <utility>

// External includes

// Project includes
#include "trilinos_application.h"
#ifdef HAVE_EPETRA
#include "trilinos_space.h"
#endif
#ifdef HAVE_TPETRA
#include "trilinos_space_experimental.h"
#endif

namespace Kratos::TrilinosBackend
{

#ifdef HAVE_EPETRA
/// The sparse space based on Epetra
using EpetraSparseSpaceType = TrilinosSpace<Epetra_FECrsMatrix, Epetra_FEVector>;
#endif

#ifdef HAVE_TPETRA
/// The sparse space based on Tpetra
using TpetraSparseSpaceType = TrilinosSpaceExperimental<Tpetra::FECrsMatrix<>, Tpetra::FEMultiVector<>>;
#endif

/**
 * @brief The linear algebra library that the Python interface uses in the current process
 * @details It is Tpetra if it was compiled, and Epetra otherwise. The environment variable KRATOS_TRILINOS_BACKEND
 * ("tpetra" or "epetra") selects it explicitly. An error is thrown if the requested library was not compiled.
 * The value is read only once, hence it cannot change once the TrilinosApplication has been imported.
 * @return The active linear algebra library
 */
TrilinosLinearAlgebraLibrary KRATOS_API(TRILINOS_APPLICATION) GetActive();

/**
 * @brief The name of the active linear algebra library
 * @return Either "tpetra" or "epetra"
 */
std::string KRATOS_API(TRILINOS_APPLICATION) GetActiveName();

/**
 * @brief Calls a templated functor with the sparse space of the active linear algebra library
 * @details Example: TrilinosBackend::CallWithActiveSpace([&m]<class TSparseSpace>() { Register<TSparseSpace>(m); });
 * @param rFunctor The functor, which takes the sparse space as its only template argument
 */
template<class TFunctor>
void CallWithActiveSpace(TFunctor&& rFunctor)
{
#ifdef HAVE_EPETRA
    if (GetActive() == TrilinosLinearAlgebraLibrary::EPETRA) {
        rFunctor.template operator()<EpetraSparseSpaceType>();
    }
#endif
#ifdef HAVE_TPETRA
    if (GetActive() == TrilinosLinearAlgebraLibrary::TPETRA) {
        rFunctor.template operator()<TpetraSparseSpaceType>();
    }
#endif
}

} // namespace Kratos::TrilinosBackend
