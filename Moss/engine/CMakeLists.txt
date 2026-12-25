cmake_minimum_required(VERSION 3.16)
project(MossEngine VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(MOSS_BUILD_TESTS "Construir las pruebas de validación" ON)
option(MOSS_BUILD_CLI "Construir moss_cli (comunicación por JSON)" ON)

set(MOSS_SOURCES
    src/json.cpp
    src/json_path.cpp
    src/complex_matrix.cpp
    src/fft.cpp
    src/angular_momentum.cpp
    src/isotope.cpp
    src/material.cpp
    src/hyperfine.cpp
    src/transmission.cpp
    src/velocity.cpp
    src/engine.cpp
    src/fit.cpp
    src/engine_fit.cpp
    src/engine_thermal.cpp
    src/engine_session.cpp
    src/analysis_math.cpp
    src/analysis.cpp
    src/fingerprints.cpp
    src/engine_analysis.cpp
    src/moss_api.cpp
)

# Núcleo estático (pruebas y CLI) + biblioteca compartida con API C (Java FFM, C# P/Invoke, ctypes)
add_library(moss_core STATIC ${MOSS_SOURCES})
target_include_directories(moss_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_definitions(moss_core PUBLIC MOSS_STATIC_BUILD)

add_library(mossengine SHARED ${MOSS_SOURCES})
target_include_directories(mossengine PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_definitions(mossengine PRIVATE MOSS_BUILDING_DLL)
set_target_properties(mossengine PROPERTIES
    CXX_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN ON)

# El ajuste calcula el jacobiano en paralelo
find_package(Threads REQUIRED)
target_link_libraries(moss_core PUBLIC Threads::Threads)
target_link_libraries(mossengine PRIVATE Threads::Threads ${CMAKE_DL_LIBS})
target_link_libraries(moss_core PUBLIC ${CMAKE_DL_LIBS})

foreach(t moss_core mossengine)
    if(MSVC)
        target_compile_options(${t} PRIVATE /W4 /O2)
    else()
        target_compile_options(${t} PRIVATE -Wall -Wextra -O3)
    endif()
endforeach()

if(MOSS_BUILD_TESTS)
    enable_testing()
    add_executable(moss_validation tests/validation.cpp)
    target_link_libraries(moss_validation PRIVATE moss_core)
    # Datos y espectros de referencia de Nexus (Moss/data, Moss/reference/cases.json)
    target_compile_definitions(moss_validation PRIVATE MOSS_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/..")
    add_test(NAME validation COMMAND moss_validation)
    # La biblioteca compartida como la verá C#: solo la API C, con los datos buscados junto a la
    # biblioteca. Se copia Moss/data junto a la biblioteca para que la prueba pase en cualquier
    # carpeta de compilación, no solo en engine/build (donde también vale engine/build/../../data).
    add_custom_target(moss_test_data ALL
        COMMAND ${CMAKE_COMMAND} -E copy_directory ${CMAKE_CURRENT_SOURCE_DIR}/../data
                $<TARGET_FILE_DIR:mossengine>/data
        COMMENT "Copiando Moss/data junto a la biblioteca para las pruebas")
    add_dependencies(moss_test_data mossengine)
    add_executable(moss_capi_test tests/capi_test.cpp)
    target_link_libraries(moss_capi_test PRIVATE mossengine Threads::Threads)
    add_dependencies(moss_capi_test moss_test_data)
    add_test(NAME capi COMMAND moss_capi_test)
endif()

if(MOSS_BUILD_CLI)
    add_executable(moss_cli apps/moss_cli.cpp)
    target_link_libraries(moss_cli PRIVATE moss_core)
endif()
