cmake_minimum_required(VERSION 3.24)

project(TEUFEL VERSION 0.12.0 LANGUAGES C CXX)

include(FetchContent)
include(GNUInstallDirs)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(BUILD_TESTS "Build TEUFEL test executables" ON)
option(BUILD_DOCUMENTATION "Add the Doxygen documentation target when Doxygen is available" ON)
option(BUILD_MANUAL "Add the LaTeX user manual target when a PDF engine is available" ON)
option(TEUFEL_FETCH_DEPENDENCIES "Fetch pinned third-party dependencies" ON)

# Third-party dependencies that provide compiled libraries are built statically.
set(BUILD_SHARED_LIBS OFF CACHE BOOL "Build static libraries" FORCE)
set(PUGIXML_BUILD_SHARED_AND_STATIC_LIBS OFF CACHE BOOL "" FORCE)
set(PUGIXML_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(PUGIXML_INSTALL OFF CACHE BOOL "" FORCE)
set(ENABLE_SAMPLES OFF CACHE BOOL "" FORCE)
set(ENABLE_OPENMP OFF CACHE BOOL "" FORCE)
set(ENABLE_WIDE_CHAR OFF CACHE BOOL "" FORCE)
set(EIGEN_BUILD_TESTING OFF CACHE BOOL "" FORCE)

if(TEUFEL_FETCH_DEPENDENCIES)
    FetchContent_Declare(
        pugixml
        GIT_REPOSITORY https://github.com/zeux/pugixml.git
        GIT_TAG v1.15
        GIT_SHALLOW TRUE
    )
    FetchContent_Declare(
        muparser
        GIT_REPOSITORY https://github.com/beltoforion/muparser.git
        GIT_TAG v2.3.5
        GIT_SHALLOW TRUE
    )
    # The GitHub Eigen mirror is archived at 3.3.7; the canonical Eigen project
    # moved to GitLab. Eigen is header-only, so it is fetched but not linked as
    # a compiled library.
    FetchContent_Declare(
        eigen
        GIT_REPOSITORY https://github.com/eigenteam/eigen-git-mirror.git
        GIT_TAG 3.3.7
        GIT_SHALLOW TRUE
    )
    FetchContent_MakeAvailable(pugixml muparser)

    # Eigen is header-only. Populate its source without adding its CMake
    # project, which would configure optional tests and helper tools.
    FetchContent_GetProperties(eigen)
    if(NOT eigen_POPULATED)
        FetchContent_Populate(eigen)
    endif()
    add_library(teufel_eigen INTERFACE)
    add_library(Eigen3::Eigen ALIAS teufel_eigen)
    target_include_directories(teufel_eigen SYSTEM INTERFACE "${eigen_SOURCE_DIR}")
else()
    message(FATAL_ERROR
        "TEUFEL_FETCH_DEPENDENCIES=OFF is not supported yet; dependency vendoring is planned separately.")
endif()

find_package(HDF5 REQUIRED COMPONENTS C)
find_package(ZLIB REQUIRED)
find_package(MPI REQUIRED COMPONENTS CXX)
find_package(OpenMP REQUIRED COMPONENTS CXX)

# SDDS is shipped as upstream static archives in this repository. These are
# linked directly, so no SDDS shared library is needed at runtime.
set(TEUFEL_SDDS_DIR "${PROJECT_SOURCE_DIR}/lib/SDDS")
set(TEUFEL_SDDS_ARCHIVES
    "${TEUFEL_SDDS_DIR}/libSDDS1.a"
    "${TEUFEL_SDDS_DIR}/libmdblib.a"
    "${TEUFEL_SDDS_DIR}/libmdbcommon.a"
    "${TEUFEL_SDDS_DIR}/liblzma.a"
)
foreach(_archive IN LISTS TEUFEL_SDDS_ARCHIVES)
    if(NOT EXISTS "${_archive}")
        message(FATAL_ERROR "Required bundled SDDS static archive is missing: ${_archive}")
    endif()
endforeach()
if(NOT EXISTS "${TEUFEL_SDDS_DIR}/SDDS.h")
    message(FATAL_ERROR "Required SDDS header not found in ${TEUFEL_SDDS_DIR}")
endif()

add_library(teufel_sdds INTERFACE)
target_include_directories(teufel_sdds INTERFACE "${TEUFEL_SDDS_DIR}")
target_link_libraries(teufel_sdds INTERFACE ${TEUFEL_SDDS_ARCHIVES} ZLIB::ZLIB)

configure_file(
    "${PROJECT_SOURCE_DIR}/src/config.h.in"
    "${PROJECT_BINARY_DIR}/config.h"
    @ONLY
)

set(TEUFEL_LIBRARY_SOURCES
    src/beam.cpp
    src/bunch.cpp
    src/dipole.cpp
    src/fel1d.cpp
    src/fieldtrace.cpp
    src/fields.cpp
    src/global.cpp
    src/logger.cpp
    src/mesh.cpp
    src/parser.cpp
    src/particle.cpp
    src/pec_plate.cpp
    src/point_observer.cpp
    src/screen.cpp
    src/snapshot.cpp
    src/source_screen.cpp
    src/undulator.cpp
    src/vector.cpp
    src/wave.cpp
)

add_library(teufel_core STATIC ${TEUFEL_LIBRARY_SOURCES})
add_library(TEUFEL::core ALIAS teufel_core)
target_include_directories(teufel_core
    PUBLIC
        "$<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/src>"
        "$<BUILD_INTERFACE:${PROJECT_BINARY_DIR}>"
)
target_compile_options(teufel_core PRIVATE
    $<$<CXX_COMPILER_ID:GNU,Clang>:-Wall>
)
target_link_libraries(teufel_core
    PUBLIC
        pugixml::pugixml
        muparser
        teufel_sdds
        HDF5::HDF5
        ZLIB::ZLIB
        OpenMP::OpenMP_CXX
)

add_executable(teufel_mpi "${PROJECT_SOURCE_DIR}/src/teufel_mpi.cpp")
target_link_libraries(teufel_mpi PRIVATE TEUFEL::core MPI::MPI_CXX)

add_executable(teufel "${PROJECT_SOURCE_DIR}/src/teufel_omp.cpp")
target_link_libraries(teufel PRIVATE TEUFEL::core OpenMP::OpenMP_CXX)

if(BUILD_TESTS)
    enable_testing()
    set(_teufel_test_targets
        teufel.integrate_field
        teufel.bunch
        teufel.magnet
        teufel.undulator
        teufel.loop
        teufel.EcrossB
        teufel.electrostatic
        teufel.RadPush
        teufel.diffraction
    )
    set(_teufel_test_sources
        teufel.integrate_field.cpp
        teufel.bunch.cpp
        teufel.magnet.cpp
        teufel.undulator.cpp
        teufel.loop.cpp
        teufel.EcrossB.cpp
        teufel.electrostatic.cpp
        teufel.RadPush.cpp
        teufel.DiffractionScreen.cpp
    )
    list(LENGTH _teufel_test_targets _test_count)
    math(EXPR _last_test "${_test_count} - 1")
    foreach(_index RANGE ${_last_test})
        list(GET _teufel_test_targets ${_index} _target)
        list(GET _teufel_test_sources ${_index} _source)
        add_executable(${_target} "${PROJECT_SOURCE_DIR}/tests/${_source}")
        target_link_libraries(${_target} PRIVATE TEUFEL::core)
        add_test(NAME ${_target} COMMAND ${_target})
        set_tests_properties(${_target} PROPERTIES
            WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
        )
    endforeach()
endif()

install(TARGETS teufel teufel_mpi RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")

if(BUILD_DOCUMENTATION)
    find_package(Doxygen QUIET)
    if(DOXYGEN_FOUND)
        add_custom_target(doc
            COMMAND "${DOXYGEN_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/setup.dox"
            WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
            COMMENT "Generating TEUFEL API documentation with Doxygen"
            VERBATIM
        )
    else()
        message(STATUS "Doxygen not found; the 'doc' target is unavailable")
    endif()
endif()

if(BUILD_MANUAL)
    find_program(TEUFEL_LATEXMK_EXECUTABLE NAMES latexmk)
    find_program(TEUFEL_PDFLATEX_EXECUTABLE NAMES pdflatex)
    set(TEUFEL_MANUAL_OUTPUT_DIR "${PROJECT_BINARY_DIR}/doc")
    set(TEUFEL_MANUAL_SOURCE "${PROJECT_SOURCE_DIR}/doc/UserManual.tex")
    set(TEUFEL_MANUAL_PDF "${TEUFEL_MANUAL_OUTPUT_DIR}/UserManual.pdf")
    set(TEUFEL_MANUAL_SOURCE_PDF "${PROJECT_SOURCE_DIR}/doc/UserManual.pdf")

    if(TEUFEL_LATEXMK_EXECUTABLE)
        add_custom_target(manual
            COMMAND "${CMAKE_COMMAND}" -E make_directory "${TEUFEL_MANUAL_OUTPUT_DIR}"
            COMMAND "${TEUFEL_LATEXMK_EXECUTABLE}" -pdf -interaction=nonstopmode -halt-on-error
                    "-outdir=${TEUFEL_MANUAL_OUTPUT_DIR}" "${TEUFEL_MANUAL_SOURCE}"
                COMMAND "${CMAKE_COMMAND}" -E copy_if_different
                    "${TEUFEL_MANUAL_PDF}" "${TEUFEL_MANUAL_SOURCE_PDF}"
            WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}/doc"
                BYPRODUCTS "${TEUFEL_MANUAL_PDF}" "${TEUFEL_MANUAL_SOURCE_PDF}"
            COMMENT "Building TEUFEL user manual PDF"
            VERBATIM
        )
    elseif(TEUFEL_PDFLATEX_EXECUTABLE)
        add_custom_target(manual
            COMMAND "${CMAKE_COMMAND}" -E make_directory "${TEUFEL_MANUAL_OUTPUT_DIR}"
            COMMAND "${TEUFEL_PDFLATEX_EXECUTABLE}" -interaction=nonstopmode -halt-on-error
                    "-output-directory=${TEUFEL_MANUAL_OUTPUT_DIR}" "${TEUFEL_MANUAL_SOURCE}"
            COMMAND "${TEUFEL_PDFLATEX_EXECUTABLE}" -interaction=nonstopmode -halt-on-error
                    "-output-directory=${TEUFEL_MANUAL_OUTPUT_DIR}" "${TEUFEL_MANUAL_SOURCE}"
                COMMAND "${CMAKE_COMMAND}" -E copy_if_different
                    "${TEUFEL_MANUAL_PDF}" "${TEUFEL_MANUAL_SOURCE_PDF}"
            WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}/doc"
                BYPRODUCTS "${TEUFEL_MANUAL_PDF}" "${TEUFEL_MANUAL_SOURCE_PDF}"
            COMMENT "Building TEUFEL user manual PDF (two LaTeX passes)"
            VERBATIM
        )
    else()
        message(STATUS "latexmk/pdflatex not found; the 'manual' target is unavailable")
    endif()
endif()
