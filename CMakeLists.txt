cmake_minimum_required(VERSION 3.20)

project(DGFEM LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_executable(DGFEM
    doing/main.cpp
    EngineModle/FemModle.cpp
    Reader/Reader.cpp
)

target_include_directories(DGFEM PRIVATE
    EngineModle
    Reader
)

set_target_properties(DGFEM PROPERTIES
    OUTPUT_NAME "DGFEM"
)
