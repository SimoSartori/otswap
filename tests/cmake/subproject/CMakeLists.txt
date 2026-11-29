# Includes the otswap source tree as a subproject. Configure with
# -DOTSWAP_SOURCE_DIR=<the otswap checkout>, CFITSIO_ROOT where cfitsio is
# not in a system path, and no CMAKE_BUILD_TYPE: as a subproject otswap must
# build neither its tests, the tests' Healpix nor the executable, and must
# leave the build type to the parent, so it has to stay empty here. The
# meshsearch it fetches must not build its own tests, examples or Python
# module either.

cmake_minimum_required(VERSION 3.16)

project(otswap_subproject_consumer LANGUAGES C CXX)

add_subdirectory(${OTSWAP_SOURCE_DIR} otswap)

foreach (target test_support test_distance_table test_reconstruct test_table test_mask
                test_detmath test_pixel test_rsd test_writers test_parameter_file test_periodic
                cpp_reference otswap_healpix otswap_app
                test_meshgrid example example_periodic example_batch test_api test_forms
                test_workers test_constructors test_walk_debug readme_cpp meshsearch_python)
  if (TARGET ${target})
    message(FATAL_ERROR "otswap built ${target} as a subproject")
  endif()
endforeach()

if (NOT "${CMAKE_BUILD_TYPE}" STREQUAL "")
  message(FATAL_ERROR "otswap set CMAKE_BUILD_TYPE to '${CMAKE_BUILD_TYPE}' as a subproject")
endif()

add_executable(consumer ../consumer.cpp)
target_link_libraries(consumer PRIVATE otswap::otswap)
