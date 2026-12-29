set(CMAKE_INCLUDE_CURRENT_DIR ON)

message("**** configuring KratosSandboxApplication ****")

################### PYBIND11
include(pybind11Tools)

include_directories( ${KRATOS_SOURCE_DIR}/kratos )

## Sandbox Core sources
file(GLOB_RECURSE KRATOS_SANDBOX_APPLICATION_CORE
    ${CMAKE_CURRENT_SOURCE_DIR}/sandbox_application.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/sandbox_application_variables.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/custom_conditions/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/custom_elements/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/custom_processes/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/custom_utilities/*.cpp
)

## Sandbox python interface sources
file(GLOB_RECURSE KRATOS_SANDBOX_APPLICATION_PYTHON_INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/custom_python/*.cpp)

add_library(KratosSandboxCore SHARED ${KRATOS_SANDBOX_APPLICATION_CORE})
target_link_libraries(KratosSandboxCore PUBLIC KratosCore)
set_target_properties(KratosSandboxCore PROPERTIES COMPILE_DEFINITIONS "SANDBOX_APPLICATION=EXPORT,API" UNITY_BUILD OFF)

## Sandbox C++ tests
if(${KRATOS_BUILD_TESTING} MATCHES ON)
    file(GLOB_RECURSE KRATOS_SANDBOX_APPLICATION_TESTING_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/tests/cpp_tests/*.cpp)
    kratos_add_gtests(TARGET KratosSandboxCore SOURCES "${KRATOS_SANDBOX_APPLICATION_TESTING_SOURCES}")
    set_target_properties(KratosSandboxCoreTest PROPERTIES UNITY_BUILD OFF)
endif(${KRATOS_BUILD_TESTING} MATCHES ON)

###############################################################
## define library Kratos which defines the basic python interface
pybind11_add_module(KratosSandboxApplication MODULE THIN_LTO ${KRATOS_SANDBOX_APPLICATION_PYTHON_INTERFACE})
target_link_libraries(KratosSandboxApplication PRIVATE KratosSandboxCore)
set_target_properties(KratosSandboxApplication PROPERTIES PREFIX "" UNITY_BUILD OFF)

# changing the .dll suffix to .pyd (Windows)
if(${CMAKE_SYSTEM_NAME} MATCHES "Windows")
    set_target_properties(KratosSandboxApplication PROPERTIES SUFFIX .pyd)
endif(${CMAKE_SYSTEM_NAME} MATCHES "Windows")

# changing the .dylib suffix to .so (OS X)
if(${CMAKE_SYSTEM_NAME} MATCHES "Darwin")
    set_target_properties(KratosSandboxApplication PROPERTIES SUFFIX .so)
endif(${CMAKE_SYSTEM_NAME} MATCHES "Darwin")

# Add to the KratosMultiphisics Python module
kratos_python_install(${INSTALL_PYTHON_USING_LINKS} ${CMAKE_CURRENT_SOURCE_DIR}/SandboxApplication.py KratosMultiphysics/SandboxApplication/__init__.py )
kratos_python_install(${INSTALL_PYTHON_USING_LINKS} ${CMAKE_CURRENT_SOURCE_DIR}/python_registry_lists.py KratosMultiphysics/SandboxApplication/python_registry_lists.py )

# Install python files
get_filename_component (CURRENT_DIR_NAME ${CMAKE_CURRENT_SOURCE_DIR} NAME)
kratos_python_install_directory(${INSTALL_PYTHON_USING_LINKS} ${CMAKE_CURRENT_SOURCE_DIR}/python_scripts KratosMultiphysics/${CURRENT_DIR_NAME} )

# Kratos Testing. Install everything except sources to ensure that reference and configuration files are copied.
if(${INSTALL_TESTING_FILES} MATCHES ON )
    get_filename_component (CURRENT_DIR_NAME ${CMAKE_CURRENT_SOURCE_DIR} NAME)
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/tests DESTINATION applications/${CURRENT_DIR_NAME}
        PATTERN "*.git" EXCLUDE
        PATTERN "*.c" EXCLUDE
        PATTERN "*.h" EXCLUDE
        PATTERN "*.cpp" EXCLUDE
        PATTERN "*.hpp" EXCLUDE
  )
endif(${INSTALL_TESTING_FILES} MATCHES ON)

# Install targets
install(TARGETS KratosSandboxCore DESTINATION libs )
install(TARGETS KratosSandboxApplication DESTINATION libs )

# Define custom targets
set(KRATOS_KERNEL "${KRATOS_KERNEL};KratosSandboxCore" PARENT_SCOPE)
set(KRATOS_PYTHON_INTERFACE "${KRATOS_PYTHON_INTERFACE};KratosSandboxApplication" PARENT_SCOPE)