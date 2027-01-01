// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_ \| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_| |\ V /  __/ /__| (_| |\ V  V /\__ \/  _  \ |_) | |_) |
//     \____/\___/|_| |_|___/\__|_|\__|\__,_|\__|_| \_/ \___\____/\__,_| \_/\_/ |___/\_/ \_/ .__/| .__/
//                                                                                         |_|   |_|
//
//  License:         BSD License
//                   license: ConstitutiveLawsApplication/license.txt
//

#pragma once

// System includes
#include <string>
#include <vector>

// Project includes
#include "includes/define.h"

namespace Kratos
{

/// Tools for the libraries with compiled constitutive laws
namespace CompiledLibraryUtilities
{
    /**
     * @brief Name of a library that the system can load
     * @details If there is a file with the name, or with the name and the prefix and suffix of the platform (e.g. libname.so), its
     * absolute path is returned. If not, the name does not change and the system searches the library in its own paths.
     */
    std::string KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) FindLibrary(const std::string& rName);

    /**
     * @brief Address of a function of a library, which is loaded if it was not. The library is never unloaded
     * @param rLibrary Name of the library, see FindLibrary
     * @param rFunctionNames Names of the function, in order of preference. The Fortran compilers change the names
     */
    void* KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) GetFunction(
        const std::string& rLibrary,
        const std::vector<std::string>& rFunctionNames);

} // namespace CompiledLibraryUtilities

} // namespace Kratos
