# Custom 3D Physics Engine

A rigid body physics engine written in C++17 with:
- **Bounding Volume Hierarchy (BVH)** — SAH-partitioned, flat-array layout with self-overlap, AABB query, and raycasting
- **Rigid body integrator** — semi-implicit Euler, quaternion orientation, sleep heuristic
- **Narrow-phase collision** — Sphere/Box/Capsule dispatch, SAT for box-box
- **Sequential Impulse Constraint Solver** — iterated PGS, Baumgarte stabilisation, warm-starting, Coulomb friction
- **PhysicsWorld** — full simulation loop, fixed timestep sub-stepping, collision callbacks

## Requirements
- CMake ≥ 3.16
- C++17 compiler (GCC, Clang, or MSVC)
- No external dependencies

## Build

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

## Run Tests

```bash
./build/run_tests
```

All tests are headless — no display or renderer required.

## Project Structure

```
include/
  Math.h              – Vec3, Mat3, Quaternion
  BVH.h               – AABB + BVH interface
  RigidBody.h         – Shape, RigidBody
  Collision.h         – ContactManifold, CollisionDetector
  ConstraintSolver.h  – ContactConstraint, ConstraintSolver
  PhysicsWorld.h      – PhysicsWorld (full loop)

src/
  BVH.cpp
  RigidBody.cpp
  Collision.cpp
  ConstraintSolver.cpp
  PhysicsWorld.cpp

tests/
  test_harness.cpp    – 35+ headless tests covering all public APIs
```

## API Quick-start

```cpp
#include "PhysicsWorld.h"

PhysicsWorld world;
world.gravity = {0, -9.81f, 0};

// Add a dynamic sphere at height 5
auto& ball  = world.addBody(1.f, Shape::sphere(0.5f), {0, 5.f, 0});

// Add a static floor
world.addStatic(Shape::box(10, 0.5f, 10), {0, -0.5f, 0});

// Simulate (variable delta-time, internally sub-steps at 60 Hz)
world.update(1.f / 60.f);

// Or step directly
world.step(1.f / 60.f);

// Access BVH, solver, manifolds
auto& bvh      = world.bvh();
auto& solver   = world.solver();
auto& contacts = world.manifolds();

// Direct BVH usage
BVH myBvh;
myBvh.build(objects);
auto pairs = myBvh.queryAllPairs();
auto hits  = myBvh.queryAABB(queryBox);
float t;
int   id = myBvh.raycast(origin, dir, 100.f, t);
```
