cmake_minimum_required(VERSION 3.25...4.5)

if(NOT CMAKE_BUILD_TYPE AND NOT DEFINED ENV{CMAKE_BUILD_TYPE})
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Debug or Release")
endif()

if(CMAKE_VERSION VERSION_GREATER_EQUAL 4.3)
  # https://spdx.github.io/spdx-spec/v3.0.1/annexes/spdx-license-expressions/
  set(_spdx_license SPDX_LICENSE "LicenseRef-parmetis-proprietary-license")
endif()

project(PARMETIS LANGUAGES C VERSION 1.0.0 ${_spdx_license})

option(PARMETIS_BUILD_TESTING "Build ParMETIS tests")

# --- need METIS
include(GNUInstallDirs)
include(FetchContent)

if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT AND PARMETIS_IS_TOP_LEVEL)
  set(CMAKE_INSTALL_PREFIX "${PROJECT_BINARY_DIR}/local" CACHE PATH "install prefix" FORCE)
endif()

message(STATUS "${PROJECT_NAME} ${PROJECT_VERSION} CMake ${CMAKE_VERSION} install prefix ${CMAKE_INSTALL_PREFIX}")

file(READ ${CMAKE_CURRENT_SOURCE_DIR}/cmake/libraries.json _json)
string(JSON metis_url GET "${_json}" "metis")
FetchContent_Declare(METIS URL ${metis_url})
FetchContent_MakeAvailable(METIS)

set(CMAKE_C_STANDARD 99)

add_compile_definitions(
"REALTYPEWIDTH=$<IF:$<BOOL:${REALTYPEWIDTH}>,${REALTYPEWIDTH},32>"
"IDXTYPEWIDTH=$<IF:$<BOOL:${IDXTYPEWIDTH}>,${IDXTYPEWIDTH},32>"
)

find_package(MPI REQUIRED)

include(${metis_SOURCE_DIR}/conf/gkbuild.cmake)

install(FILES include/parmetis.h TYPE INCLUDE)

add_library(parmetis)
set_target_properties(parmetis PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON)
target_include_directories(parmetis PUBLIC
"$<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include;${PROJECT_SOURCE_DIR}/libparmetis;${metis_BINARY_DIR}>"
$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_link_libraries(parmetis PRIVATE MPI::MPI_C METIS::METIS)

if(CMAKE_VERSION VERSION_GREATER_EQUAL 4.1)
  set_target_properties(parmetis PROPERTIES SPDX_LICENSE "LicenseRef-parmetis-proprietary-license")
endif()


add_library(PARMETIS::PARMETIS ALIAS parmetis)

install(TARGETS parmetis EXPORT ${PROJECT_NAME}-targets)

add_subdirectory(libparmetis)

if(PARMETIS_BUILD_TESTING)
  enable_testing()
endif()

add_subdirectory(programs)

include(cmake/install.cmake)

file(GENERATE OUTPUT .gitignore CONTENT "*")
