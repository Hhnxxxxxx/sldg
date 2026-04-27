cmake_minimum_required(VERSION 3.12)

project(DGProject LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Debug)
endif()

# CPU 核心
add_library(dgcore
  src/dg/sldg1d.cpp
)

target_include_directories(dgcore
  PUBLIC
    ${CMAKE_SOURCE_DIR}/include
)

# 测试可执行文件
add_executable(test_main
  Testing/advection1D.cpp
)

target_include_directories(test_main
  PRIVATE
    ${CMAKE_SOURCE_DIR}/include
)

# 链接测试程序和核心库
target_link_libraries(test_main PRIVATE dgcore)