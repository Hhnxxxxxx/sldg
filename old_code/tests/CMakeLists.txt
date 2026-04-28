cmake_minimum_required(VERSION 3.18)

# 在 CMake 里就是：开启 CTest 测试框架支持。调用它之后，你才能用 CMake/CTest 的机制去“登记/运行测试”。
enable_testing()

# 默认尝试使用 $(PROJECT_SOURCE_DIR)/include
set(ELEMENTS_INCLUDE_DIR "${PROJECT_SOURCE_DIR}/include" CACHE PATH
    "Directory that contains Element.h")

# 1) CPU unit tests
add_executable(test_elements_unit
    ${CMAKE_CURRENT_LIST_DIR}/unit/test_elements.cpp
)

target_include_directories(test_elements_unit PRIVATE
    ${ELEMENTS_INCLUDE_DIR}
)

# 设置 C++ 标准
target_compile_features(test_elements_unit PRIVATE cxx_std_17)

# 注册到 ctest
add_test(NAME elements.unit COMMAND test_elements_unit)

# 给 ctest 分组 
set_tests_properties(elements.unit PROPERTIES LABELS "unit")

# 2) CUDA compile-only tests
option(ENABLE_CUDA_COMPILE_TESTS "Build CUDA compile-only tests" ON)

if(ENABLE_CUDA_COMPILE_TESTS)
    include(CheckLanguage)
    check_language(CUDA)

    if(CMAKE_CUDA_COMPILER)
        enable_language(CUDA)

        # 用 OBJECT library 达到“只编译不链接不运行”的效果
        add_library(test_elements_cuda_compile OBJECT
            ${CMAKE_CURRENT_LIST_DIR}/cuda/test_elements_device_compile.cu
        )

        target_include_directories(test_elements_cuda_compile PRIVATE
            ${ELEMENTS_INCLUDE_DIR}
        )

        # 如果你项目里统一设置了 CUDA 标准，可删掉这一段
        set_target_properties(test_elements_cuda_compile PROPERTIES
            CUDA_STANDARD 17
            CUDA_STANDARD_REQUIRED ON
        )

        # 可选：如果你希望打开更严格的编译告警
        # target_compile_options(test_elements_cuda_compile PRIVATE
        #     $<$<COMPILE_LANGUAGE:CUDA>:--Werror=all-warnings>
        # )

        # 提供一个显式 target，CI 里可以构建它以验证 CUDA 侧“能编译”
        add_custom_target(cuda_compile_tests
            DEPENDS test_elements_cuda_compile
        )

        message(STATUS "CUDA compile-only tests enabled: target 'cuda_compile_tests' is available.")
    else()
        message(STATUS "CUDA compiler not found; CUDA compile-only tests are skipped.")
    endif()
endif()
