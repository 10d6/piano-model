cmake_minimum_required(VERSION 3.22)
project(piano_model LANGUAGES C CXX)   # C (and OBJC/OBJCXX on macOS) for the plugin build
if(APPLE)
  enable_language(OBJC OBJCXX)
endif()

# The browser build may use WebAssembly SIMD (API.md §11): the same sound, ~1.5x faster on this
# model, no code written for it. It needs simd128 in the page's browser and in the plugin window's
# web view (Safari/WebKit 16.4+ on macOS). Native builds and the plugin's audio don't see it.
set(SYNTHKIT_WASM_SIMD ON)
add_subdirectory(synthkit)
include(CTest)

synthkit_add_synth(piano_model SOURCES src/Synth.cpp)

# Native only: the physics tests, and the string and hammer as a library for the Python tools.
if(NOT CMAKE_SYSTEM_PROCESSOR STREQUAL "wasm32" AND NOT SYNTHKIT_PLUGIN)
  add_executable(piano_model_physics src/tests/physics_tests.cpp)
  target_compile_features(piano_model_physics PRIVATE cxx_std_20)
  add_test(NAME piano_model_physics COMMAND piano_model_physics)

  add_library(piano_model_strike SHARED tools/strike_capi.cpp)
  target_compile_features(piano_model_strike PRIVATE cxx_std_20)
endif()
