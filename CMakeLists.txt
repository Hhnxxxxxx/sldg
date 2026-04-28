cmake_minimum_required(VERSION 3.12)
project(DGProject LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Core 1D SLDG library
add_library(dgcore
  src/dg/sldg1d.cpp
)

target_include_directories(dgcore
  PUBLIC
    ${CMAKE_SOURCE_DIR}/include
)

# Minimal driver for the current 1D rewrite
add_executable(advection1D
  Testing/advection1D.cpp
)

target_link_libraries(advection1D
  PRIVATE
    dgcore
)

# Convergence test
add_executable(test_sldg_convergence_rate
  old_code/tests/sldg/sldg1d/test_sldg_convergence_rate.cpp
)

target_link_libraries(test_sldg_convergence_rate
  PRIVATE
    dgcore
)

add_executable(test_sldg_mass_conservation
  old_code/tests/sldg/sldg1d/test_sldg_mass_conservation.cpp
)

target_link_libraries(test_sldg_mass_conservation
  PRIVATE dgcore
)