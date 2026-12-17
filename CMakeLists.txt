cmake_minimum_required(VERSION 3.21)
project(GasDynamics VERSION 0.4.0 LANGUAGES CXX)

if(NOT CMAKE_SYSTEM_NAME STREQUAL "Linux")
    message(FATAL_ERROR "Собирайте проект в Linux или WSL.")
endif()
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_BINARY_DIR)
    message(FATAL_ERROR "Используйте сборку вне исходников: cmake --preset release")
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/archive7/bin")
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/archive7/modules")

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    add_compile_options(-Wall -Wextra -Wpedantic)
endif()

add_library(gd_headers INTERFACE)
target_include_directories(gd_headers INTERFACE "${PROJECT_SOURCE_DIR}/src")

add_subdirectory(src/modules)
add_subdirectory(src/tasks)

include(CTest)
if(BUILD_TESTING)
    add_subdirectory(tests)
endif()
