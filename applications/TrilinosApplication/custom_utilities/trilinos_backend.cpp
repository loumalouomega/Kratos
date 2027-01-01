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

// System includes
#include <cstdlib>

// External includes

// Project includes
#include "custom_utilities/trilinos_backend.h"

namespace Kratos::TrilinosBackend
{

namespace
{

TrilinosLinearAlgebraLibrary ReadActiveFromEnvironment()
{
    const char* p_requested = std::getenv("KRATOS_TRILINOS_BACKEND");
    const std::string requested = p_requested ? p_requested : "";

    KRATOS_ERROR_IF_NOT(requested.empty() || requested == "tpetra" || requested == "epetra")
        << "Unknown value of the environment variable KRATOS_TRILINOS_BACKEND: \"" << requested
        << "\". The options are: \"tpetra\", \"epetra\"" << std::endl;

#ifdef HAVE_TPETRA
    if (requested != "epetra") return TrilinosLinearAlgebraLibrary::TPETRA;
#else
    KRATOS_ERROR_IF(requested == "tpetra") << "KRATOS_TRILINOS_BACKEND is \"tpetra\", but the TrilinosApplication was compiled without Tpetra" << std::endl;
#endif
#ifndef HAVE_EPETRA
    KRATOS_ERROR << "KRATOS_TRILINOS_BACKEND is \"epetra\", but the TrilinosApplication was compiled without Epetra" << std::endl;
#endif
    return TrilinosLinearAlgebraLibrary::EPETRA;
}

} // anonymous namespace

TrilinosLinearAlgebraLibrary GetActive()
{
    static const TrilinosLinearAlgebraLibrary active = ReadActiveFromEnvironment();
    return active;
}

std::string GetActiveName()
{
    return GetActive() == TrilinosLinearAlgebraLibrary::TPETRA ? "tpetra" : "epetra";
}

} // namespace Kratos::TrilinosBackend
