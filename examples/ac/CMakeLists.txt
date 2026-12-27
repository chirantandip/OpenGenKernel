# Compiles main.cpp into the program main in this folder:
#
#   cmake -B build
#   cmake --build build
#
# The library's headers, its number type and what it links with come with
# opengenkernel, which is the build folder of the library. The folder of the other
# precision can be chosen with cmake -B build -Dopengenkernel_DIR=FOLDER.

cmake_minimum_required(VERSION 3.22)
project(allen_cahn_multiphase LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

find_package(opengenkernel REQUIRED CONFIG NO_DEFAULT_PATH PATHS "${PROJECT_SOURCE_DIR}/../../../output/build/float")

add_executable(main main.cpp)        # add your own .cpp files here
target_link_libraries(main PRIVATE opengenkernel)
target_compile_options(main PRIVATE -Wall -Wextra)
set_property(TARGET main PROPERTY RUNTIME_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR})
