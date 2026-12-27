# cmake --preset float             configure, needed once
# cmake --build --preset float     build ../output/main, which computes in float
# The preset double does the same in double.
# Run from this directory: ../output/main examples/ch.code
#
# src/ without main.cpp is a library. Every program is one .cpp file that links
# with it, and gets the headers in inc/ and the number type from it. The build
# folder is also a CMake package, which the programs in the cache folders use.

cmake_minimum_required(VERSION 3.22...3.28)
project(opengenkernel LANGUAGES C CXX)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

set(REAL float CACHE STRING "number type of the host code and the kernels")
set_property(CACHE REAL PROPERTY STRINGS float double)

# ---- what it needs (README.md)

# Python with pystencils writes the kernels. An activated conda or venv environment is found.
find_package(Python3 3.12 REQUIRED COMPONENTS Interpreter)
execute_process(COMMAND ${Python3_EXECUTABLE} -c "import pystencils" RESULT_VARIABLE failed OUTPUT_QUIET ERROR_QUIET)
if(failed)
    unset(Python3_EXECUTABLE CACHE)         # so that the next try looks for Python again
    unset(_Python3_EXECUTABLE CACHE)
    message(FATAL_ERROR "${Python3_EXECUTABLE} has no pystencils. Install it with\n"
        "  ${Python3_EXECUTABLE} -m pip install -r requirements.txt\n"
        "or choose another Python with -DPython3_EXECUTABLE=FILE.")
endif()
# Remembered, so that the environment is only needed the first time.
set(Python3_EXECUTABLE ${Python3_EXECUTABLE} CACHE FILEPATH "Python with pystencils")

# That environment is also in PATH, but its libraries may not fit the system's.
set(CMAKE_FIND_USE_SYSTEM_ENVIRONMENT_PATH OFF)

find_package(OpenCL REQUIRED)
find_path(OPENCL_HPP_DIR CL/opencl.hpp HINTS ${OpenCL_INCLUDE_DIRS} REQUIRED)
find_package(ZLIB REQUIRED)
find_package(LibLZMA REQUIRED)

# lz4 is one file, which is downloaded if lz4 is not installed.
find_path(LZ4_INCLUDE_DIR lz4.h)
find_library(LZ4_LIBRARY lz4)
if(LZ4_INCLUDE_DIR AND LZ4_LIBRARY)
    set(lz4_include ${LZ4_INCLUDE_DIR})
    set(lz4 ${LZ4_LIBRARY})
else()
    include(FetchContent)
    FetchContent_Declare(lz4 URL https://github.com/lz4/lz4/releases/download/v1.10.0/lz4-1.10.0.tar.gz
        URL_HASH SHA256=537512904744b35e232912055ccf8ec66d768639ff3abe5788d90d792ec5f48b)
    FetchContent_MakeAvailable(lz4)
    set(lz4_include ${lz4_SOURCE_DIR}/lib)
    set(lz4_source ${lz4_SOURCE_DIR}/lib/lz4.c)
endif()

# ---- the library

file(GLOB sources CONFIGURE_DEPENDS src/*.cpp)
list(REMOVE_ITEM sources ${PROJECT_SOURCE_DIR}/src/main.cpp)

add_library(opengenkernel STATIC ${sources} ${lz4_source})
target_compile_features(opengenkernel PUBLIC cxx_std_20)
target_compile_definitions(opengenkernel PUBLIC REAL=${REAL})
target_include_directories(opengenkernel PUBLIC inc ${OpenCL_INCLUDE_DIRS} ${OPENCL_HPP_DIR}
                                     PRIVATE ${ZLIB_INCLUDE_DIRS} ${LIBLZMA_INCLUDE_DIRS} ${lz4_include})
target_link_libraries(opengenkernel PUBLIC ${OpenCL_LIBRARIES}
                                PRIVATE ${ZLIB_LIBRARIES} ${LIBLZMA_LIBRARIES} ${lz4})

set_property(SOURCE src/generator.cpp PROPERTY COMPILE_DEFINITIONS
    OGK_PYTHON="${Python3_EXECUTABLE}"
    OGK_FOLDER="${PROJECT_SOURCE_DIR}"
    OGK_PACKAGE="${PROJECT_BINARY_DIR}")

# find_package(opengenkernel) reads this file.
export(TARGETS opengenkernel FILE opengenkernel-config.cmake)

# ---- the program

add_executable(main src/main.cpp)
target_link_libraries(main PRIVATE opengenkernel)

set_property(TARGET opengenkernel main PROPERTY COMPILE_OPTIONS -Wall -Wextra)

# Always checked, because float and double share this file: it is the one built last.
add_custom_target(output_main ALL COMMAND ${CMAKE_COMMAND} -E copy_if_different
    $<TARGET_FILE:main> ${PROJECT_SOURCE_DIR}/../output/main)
