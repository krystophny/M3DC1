cmake_minimum_required(VERSION 3.18)
project(m3dc1_heat_source_test LANGUAGES Fortran C)
enable_testing()
add_executable(test_spatial_heat_source
    ../spatial_heat_source.f90 test_spatial_heat_source.f90)
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(test_spatial_heat_source PRIVATE
        -Wall -Wextra -fcheck=all -ffpe-trap=invalid,zero,overflow)
endif()
add_test(NAME spatial_heat_source COMMAND test_spatial_heat_source)
find_package(Python3 COMPONENTS Interpreter REQUIRED)
add_test(NAME landreman_physics
    COMMAND ${Python3_EXECUTABLE} -m unittest -v test_family1)
add_test(NAME landreman_verdict
    COMMAND ${Python3_EXECUTABLE} -m unittest -v test_analyze)
set_tests_properties(landreman_physics landreman_verdict PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/../examples/landreman")
set(LANDREMAN_CASE_DIR "" CACHE PATH "Prepared analytic family-1 case")
if(LANDREMAN_CASE_DIR)
    find_package(GSL REQUIRED)
    find_package(MPI REQUIRED COMPONENTS Fortran)
    find_library(NETCDF_LIBRARY netcdf REQUIRED)
    add_executable(test_landreman_reader test_landreman_reader.f90
        ../spatial_heat_source.f90 ../read_vmec.f90 ../math.f90
        ../spline.f90 ../read_ascii.f90 ../gsl_wrapper.c)
    target_compile_definitions(test_landreman_reader PRIVATE USEST)
    target_compile_options(test_landreman_reader PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-cpp;-fdefault-real-8;-fdefault-double-8>)
    if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        # The application's native build uses this legacy mpif.h compatibility.
        target_compile_options(test_landreman_reader PRIVATE
            $<$<COMPILE_LANGUAGE:Fortran>:-fallow-argument-mismatch>)
    endif()
    target_link_libraries(test_landreman_reader PRIVATE
        ${NETCDF_LIBRARY} GSL::gsl GSL::gslcblas MPI::MPI_Fortran)
    set_target_properties(test_landreman_reader PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/reader_modules")
    target_include_directories(test_landreman_reader PRIVATE
        "${CMAKE_CURRENT_BINARY_DIR}/reader_modules")
    add_test(NAME landreman_native_reader COMMAND test_landreman_reader
        "${LANDREMAN_CASE_DIR}")
endif()
