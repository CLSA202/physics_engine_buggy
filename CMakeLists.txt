cmake_minimum_required(VERSION 3.16)
project(PhysicsEngine VERSION 1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# ── Compiler flags ────────────────────────────────────────────────────────────
if(MSVC)
    add_compile_options(/W4 /O2)
else()
    add_compile_options(-Wall -Wextra -O2)
endif()

# ── Include dirs ──────────────────────────────────────────────────────────────
include_directories(include)

# ── Library sources ───────────────────────────────────────────────────────────
set(LIB_SOURCES
    src/BVH.cpp
    src/RigidBody.cpp
    src/Collision.cpp
    src/ConstraintSolver.cpp
    src/PhysicsWorld.cpp
)

add_library(physics_engine STATIC ${LIB_SOURCES})
target_include_directories(physics_engine PUBLIC include)

# ── Test harness (primary entry-point for the evaluator) ─────────────────────
add_executable(run_tests tests/test_harness.cpp)
target_link_libraries(run_tests PRIVATE physics_engine)

# Default build target also builds the test binary
add_custom_target(default_build ALL DEPENDS run_tests)
