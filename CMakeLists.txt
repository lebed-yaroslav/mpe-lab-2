cmake_minimum_required(VERSION 3.30)

project(mpe-lab-2
    LANGUAGES CXX
)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# 1. Project core
file(GLOB_RECURSE sources "src/*.cpp")
add_library(lab_2 STATIC ${sources})
target_include_directories(lab_2 PUBLIC "include")


# 2. Unit testing
enable_testing()
add_subdirectory("tests")


# 3. Research executable
add_executable(lab_2_research "research/main.cpp")
target_link_libraries(lab_2_research lab_2)
