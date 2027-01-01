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

// System includes
#include <filesystem>

#ifdef KRATOS_COMPILED_IN_WINDOWS
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <dlfcn.h>
#endif

// Application includes
#include "custom_utilities/compiled_library_utilities.h"

namespace Kratos::CompiledLibraryUtilities
{

std::string FindLibrary(const std::string& rName)
{
    namespace fs = std::filesystem;
#if defined(KRATOS_COMPILED_IN_WINDOWS)
    const std::string prefix = "", suffix = ".dll";
#elif defined(__APPLE__)
    const std::string prefix = "lib", suffix = ".dylib";
#else
    const std::string prefix = "lib", suffix = ".so";
#endif
    const fs::path path(rName);
    const fs::path directory = path.parent_path();
    const std::string name = path.filename().string();
    for (const auto& r_candidate : {name, name + suffix, prefix + name + suffix}) {
        std::error_code error;
        if (fs::is_regular_file(directory / r_candidate, error)) return fs::absolute(directory / r_candidate).string();
    }
    return rName;
}

/***********************************************************************************/
/***********************************************************************************/

void* GetFunction(
    const std::string& rLibrary,
    const std::vector<std::string>& rFunctionNames)
{
    const std::string path = FindLibrary(rLibrary);
#ifdef KRATOS_COMPILED_IN_WINDOWS
    HMODULE p_library = LoadLibraryA(path.c_str());
    KRATOS_ERROR_IF_NOT(p_library) << "The library \"" << rLibrary << "\" can not be loaded. Error code: " << GetLastError() << std::endl;
#else
    void* p_library = dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);
    if (!p_library) {
        const char* p_message = dlerror();
        KRATOS_ERROR << "The library \"" << rLibrary << "\" can not be loaded: " << (p_message ? p_message : "unknown error") << std::endl;
    }
#endif
    for (const auto& r_name : rFunctionNames) {
#ifdef KRATOS_COMPILED_IN_WINDOWS
        void* p_function = reinterpret_cast<void*>(GetProcAddress(p_library, r_name.c_str()));
#else
        void* p_function = dlsym(p_library, r_name.c_str());
#endif
        if (p_function) return p_function;
    }
    KRATOS_ERROR << "The library \"" << rLibrary << "\" does not have any of the functions " << rFunctionNames << std::endl;
}

} // namespace Kratos::CompiledLibraryUtilities
