cmake_minimum_required(VERSION 3.20)
project(qec_cpp20 VERSION 0.1.0 LANGUAGES CXX)

add_library(qec
    src/pauli.cpp
)
target_include_directories(qec PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(qec PUBLIC cxx_std_20)

add_executable(qec_example examples/main.cpp)
target_link_libraries(qec_example PRIVATE qec)

enable_testing()
add_executable(test_pauli tests/test_pauli.cpp)
target_link_libraries(test_pauli PRIVATE qec)
add_test(NAME pauli_tests COMMAND test_pauli)
