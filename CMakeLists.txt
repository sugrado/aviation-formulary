cmake_minimum_required(VERSION 3.14)
project(aviation_formulary VERSION 1.47.0 LANGUAGES CXX)

include(GNUInstallDirs)

# Header-only library target
add_library(aviation_formulary INTERFACE)
add_library(avform::aviation_formulary ALIAS aviation_formulary)

target_include_directories(aviation_formulary
    INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

target_compile_features(aviation_formulary INTERFACE cxx_std_17)

# Only enable tests by default when built as the top-level project
if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
    set(AVFORM_IS_TOP_LEVEL ON)
else()
    set(AVFORM_IS_TOP_LEVEL OFF)
endif()

option(AVFORM_BUILD_TESTS "Build Aviation Formulary unit tests" ${AVFORM_IS_TOP_LEVEL})

if(AVFORM_BUILD_TESTS)
    enable_testing()
    add_executable(test_worked_examples tests/test_worked_examples.cpp)
    target_link_libraries(test_worked_examples PRIVATE avform::aviation_formulary)
    if(MSVC)
        target_compile_options(test_worked_examples PRIVATE /W4)
    else()
        target_compile_options(test_worked_examples PRIVATE -Wall -Wextra -Wpedantic)
    endif()
    add_test(NAME WorkedExamplesTest COMMAND test_worked_examples)
endif()

# Install rules
install(TARGETS aviation_formulary EXPORT aviation_formularyTargets)
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(EXPORT aviation_formularyTargets
    FILE aviation_formularyTargets.cmake
    NAMESPACE avform::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/aviation_formulary
)
