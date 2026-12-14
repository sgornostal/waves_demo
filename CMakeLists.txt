cmake_minimum_required(VERSION 3.28)
project(demo_engine)

set(CMAKE_CXX_STANDARD 20)

add_executable(demo_engine model/Vec3.h model/Model.h model/Wave.h model/Wave.cpp main.cpp
        model/Model.cpp)

target_include_directories(demo_engine PRIVATE ${CMAKE_SOURCE_DIR}/libs/raylib-6.0_macos/include)
target_link_directories(demo_engine PRIVATE ${CMAKE_SOURCE_DIR}/libs/raylib-6.0_macos/lib)
target_link_libraries(demo_engine PRIVATE raylib)