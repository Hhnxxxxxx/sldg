cmake_minimum_required(VERSION 3.12)
project(DGProject LANGUAGES CXX CUDA)

# 选用新策略，避免警告
if(POLICY CMP0104)
  cmake_policy(SET CMP0104 NEW)
endif()

# 全局指定编译哪些 CUDA 架构
# 你可以根据实际的显卡架构改成 52 / 60 / 70 / 75 / 80 / AUTO 等
set(CMAKE_CUDA_ARCHITECTURES 60 75)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# set(CMAKE_BUILD_TYPE Debug)
# set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} -G -g -lineinfo")


find_package(CUDA REQUIRED)
include_directories(${CUDA_INCLUDE_DIRS})

# # 添加 profiling 选项（-pg 和 -no-pie）
# set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -pg")
# set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -pg")

# set(CMAKE_CXX_FLAGS_RELEASE
#     "${CMAKE_CXX_FLAGS_RELEASE} -O2 -march=native"
# )

# 启用 ASan
# option(ENABLE_ASAN "Enable Address Sanitizer" ON)

# if(ENABLE_ASAN)
#     message(STATUS "AddressSanitizer enabled")
#     add_compile_options(-fsanitize=address -fno-omit-frame-pointer -O0 -g)
#     add_link_options(-fsanitize=address)
# endif()
# if(ENABLE_ASAN)
#     message(STATUS "AddressSanitizer enabled")
#     add_compile_options(-fsanitize=address -fno-omit-frame-pointer -O0 -g)
#     add_link_options(-fsanitize=address)
# endif()

# 打开 separable compilation，否则 .cu 中 template __host__ __device__ 可能报错

# CPU 核心
add_library(dgcore
  src/SLDG1DSolver.cpp
  src/SLDG2DSolver.cpp
)
target_include_directories(dgcore
  PUBLIC
    ${CMAKE_SOURCE_DIR}/include
)

# GPU solver 库
# 如果你的 .cu 文件放在 cuda/ 目录
add_library(dggpu
  cuda/SLDG1DSolver_CUDA.cu
  cuda/SLDG2DSolver_CUDA.cu
)
# 把 include/ 和 cuda/ 都加进去
target_include_directories(dggpu
  PUBLIC
    ${CMAKE_SOURCE_DIR}/include
    ${CMAKE_SOURCE_DIR}/cuda
)
# GPU 库要依赖 CPU 核心库
target_link_libraries(dggpu
  PUBLIC dgcore
)
# set_target_properties(dggpu PROPERTIES
#     CUDA_SEPARABLE_COMPILATION ON
#     CUDA_RESOLVE_DEVICE_SYMBOLS ON
# )

# set(CUDA_NVCC_FLAGS "${CUDA_NVCC_FLAGS} -G -lineinfo")
# set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} -G -lineinfo")

# 在 top-level 添加
# set(CMAKE_BUILD_TYPE Debug)
# 给所有 CUDA 目标加上 -G（设备端调试符号）和 -lineinfo（行号信息）
# set(CMAKE_CUDA_FLAGS_DEBUG "${CMAKE_CUDA_FLAGS_DEBUG} -G -g -lineinfo")

# 3. 添加测试可执行文件
add_executable(test_sldg_solver test/test_sldg_1D/test_sldg_solver.cpp)
add_executable(test_sldg_convergence_rate test/test_sldg_1D/test_sldg_convergence_rate.cpp)
add_executable(test_sldg_mass_conservation test/test_sldg_1D/test_sldg_mass_conservation.cpp)
add_executable(test_sldg_time test/test_sldg_1D/test_sldg_time.cpp)
add_executable(test_sldg_2d_solver test/test_sldg_2D/test_sldg_2d_solver.cpp)
add_executable(test_sldg_2d_rotation test/test_sldg_2D/test_sldg_2d_rotation.cpp)
add_executable(test_sldg_2d_convergent_rate test/test_sldg_2D/test_sldg_2d_convergent_rate.cpp)
add_executable(test_sldg_2d_time test/test_sldg_2D/test_sldg_2d_time.cpp)
add_executable(test_sldg_solver_gpu test/test_sldg_1D_gpu/test_sldg_solver_gpu.cu )

# 4. 链接测试程序和核心库

target_link_libraries(test_sldg_solver PRIVATE dgcore)
target_link_libraries(test_sldg_convergence_rate PRIVATE dgcore)
target_link_libraries(test_sldg_mass_conservation PRIVATE dgcore)
target_link_libraries(test_sldg_time PRIVATE dgcore)
target_link_libraries(test_sldg_2d_solver PRIVATE dgcore)
target_link_libraries(test_sldg_2d_rotation PRIVATE dgcore)
target_link_libraries(test_sldg_2d_convergent_rate PRIVATE dgcore)
target_link_libraries(test_sldg_2d_time PRIVATE dgcore)
target_link_libraries(test_sldg_solver_gpu PRIVATE dggpu)
