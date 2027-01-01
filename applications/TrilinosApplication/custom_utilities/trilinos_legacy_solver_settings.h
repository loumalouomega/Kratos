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

// Project includes
#include "includes/define.h"
#include "includes/kratos_parameters.h"

namespace Kratos::TrilinosLegacySolverSettings
{

/**
 * @brief Translates the settings of the solvers that only work with Epetra (Aztec, Amesos and ML) into the ones of their Tpetra replacements (Belos, Amesos2 and MueLu)
 * @details A deprecation warning is printed if any deprecated name or setting is used. The warning names the settings that are ignored because they have no equivalent.
 * @param Settings The settings of the linear solver. They are not modified
 * @return The translated settings, or the given ones if there is nothing to translate
 */
Parameters KRATOS_API(TRILINOS_APPLICATION) Translate(Parameters Settings);

} // namespace Kratos::TrilinosLegacySolverSettings
