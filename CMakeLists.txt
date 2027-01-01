# SPDX-License-Identifier: MIT
# TerrainRadiationComponent: a HydroCouple component that works out, from a
# terrain model, the shade, the sky view and the radiation that reach a
# water surface.
#
# It builds as one loadable plug-in publishing itself through the SDK's
# componentabi.h convention, so HydroCoupleComposer, the headless runner and
# the Python loader pick it up like any other component.

cmake_minimum_required(VERSION 3.24)

project(TerrainRadiationComponent VERSION 0.5.0 LANGUAGES CXX)
# Follows the number wherever the version shows. Empty for a full release.
set(TERRAINRADIATION_VERSION_SUFFIX "-beta.1")

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include(GNUInstallDirs)

option(TERRAINRADIATION_BUILD_TESTS "Build the test suite" ON)

# ── HydroCoupleSDK (required, built with GDAL) ────────────────────────────
#
# One release of it, the one requirements.txt names: the component and its host
# share the SDK's classes, so they must come from the same release. The source
# stops the build when it finds another.
set(TERRAINRADIATION_SDK_VERSION "2.0.0-beta.2" CACHE STRING
    "HydroCoupleSDK release to build against")

# Preferred: an installed SDK found via CMAKE_PREFIX_PATH.
# Fallback:  point TERRAINRADIATION_SDK_SOURCE_DIR at a source checkout to
#            build it in-tree.
set(TERRAINRADIATION_SDK_SOURCE_DIR "" CACHE PATH
    "HydroCoupleSDK source checkout to build in-tree when no installed package is found")

find_package(HydroCoupleSDK 2.0 CONFIG)

if(NOT HydroCoupleSDK_FOUND)
    if(TERRAINRADIATION_SDK_SOURCE_DIR AND
       EXISTS "${TERRAINRADIATION_SDK_SOURCE_DIR}/CMakeLists.txt")
        message(STATUS "TerrainRadiationComponent: building HydroCoupleSDK in-tree from ${TERRAINRADIATION_SDK_SOURCE_DIR}")
        add_subdirectory("${TERRAINRADIATION_SDK_SOURCE_DIR}"
                         "${CMAKE_BINARY_DIR}/_hydrocouplesdk")
    else()
        message(FATAL_ERROR
            "HydroCoupleSDK 2.0 was not found.\n"
            "  Either run  pip install -r requirements.txt  and pass\n"
            "  -DCMAKE_PREFIX_PATH=\"$(python -m hydrocouplesdk --prefix)\",\n"
            "  or pass -DTERRAINRADIATION_SDK_SOURCE_DIR=<path-to-HydroCoupleSDK> to build it in-tree.")
    endif()
endif()

if(NOT TARGET HydroCoupleSDK::HydroCoupleSDK AND TARGET HydroCoupleSDK)
    add_library(HydroCoupleSDK::HydroCoupleSDK ALIAS HydroCoupleSDK)
endif()

# Hidden visibility: the ABI header marks the two entry points
# default-visibility itself, so nothing else needs to leak.
set(CMAKE_CXX_VISIBILITY_PRESET hidden)
set(CMAKE_VISIBILITY_INLINES_HIDDEN ON)

add_library(terrainradiation_component MODULE src/terrainradiationcomponent.cpp)
target_link_libraries(terrainradiation_component
    PRIVATE HydroCoupleSDK::HydroCoupleSDK)
target_compile_definitions(terrainradiation_component PRIVATE
    TERRAINRADIATION_VERSION="${PROJECT_VERSION}${TERRAINRADIATION_VERSION_SUFFIX}"
    TERRAINRADIATION_SDK_VERSION="${TERRAINRADIATION_SDK_VERSION}")
set_target_properties(terrainradiation_component PROPERTIES
    # A release file holds the SDK library beside the plug-in.
    INSTALL_RPATH "$<IF:$<PLATFORM_ID:Darwin>,@loader_path,$ORIGIN>"
    OUTPUT_NAME terrainradiation-component
    LIBRARY_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}/components")
install(TARGETS terrainradiation_component
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}/hydrocouple/components)

if(TERRAINRADIATION_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()
