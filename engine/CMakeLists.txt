cmake_minimum_required(VERSION 3.16)
project(BecEngine VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(BEC_BUILD_TESTS "Construir las pruebas de validación (V1-V8)" ON)
option(BEC_BUILD_CLI "Construir la herramienta de línea de comandos" ON)

set(BEC_SOURCES
    src/special_functions.cpp
    src/spectrum.cpp
    src/grand_canonical.cpp
    src/canonical.cpp
    src/metropolis.cpp
    src/master_equation.cpp
    src/gillespie.cpp
    src/hartree_fock.cpp
    src/bkt2d.cpp
    src/fft.cpp
    src/classical_field.cpp
    src/thermo_limit.cpp
    src/simulation.cpp
    src/bec_api.cpp
)

# Biblioteca estática (para pruebas y CLI) + biblioteca compartida (para C# vía P/Invoke)
add_library(bec_core STATIC ${BEC_SOURCES})
target_include_directories(bec_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_definitions(bec_core PUBLIC BEC_STATIC_BUILD)

add_library(becengine SHARED ${BEC_SOURCES})
target_include_directories(becengine PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_definitions(becengine PRIVATE BEC_BUILDING_DLL)
set_target_properties(becengine PROPERTIES
    CXX_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN ON)

foreach(t bec_core becengine)
    if(MSVC)
        target_compile_options(${t} PRIVATE /W4 /O2)
    else()
        target_compile_options(${t} PRIVATE -Wall -Wextra -O3)
    endif()
endforeach()

if(BEC_BUILD_TESTS)
    enable_testing()
    add_executable(bec_validation tests/validation.cpp)
    target_link_libraries(bec_validation PRIVATE bec_core)
    add_test(NAME validation COMMAND bec_validation)
endif()

if(BEC_BUILD_CLI)
    add_executable(bec_cli apps/bec_cli.cpp)
    target_link_libraries(bec_cli PRIVATE bec_core)
endif()
