#pragma once
#include "RigidBody.h"
#include "BVH.h"
#include "Collision.h"
#include "ConstraintSolver.h"
#include <vector>
#include <memory>
#include <functional>

// ─────────────────────────────────────────────────────────────────────────────
//  PhysicsWorld
//  Full simulation loop: integrate → BVH broadphase → narrow-phase →
//  constraint solver → integrate positions.
// ─────────────────────────────────────────────────────────────────────────────

using CollisionCallback = std::function<void(RigidBody&, RigidBody&,
                                              const ContactManifold&)>;

class PhysicsWorld {
public:
    Vec3  gravity    = {0.f, -9.81f, 0.f};
    float fixedDt    = 1.f / 60.f;
    float timeAccum  = 0.f;

    explicit PhysicsWorld(SolverSettings solverCfg = {});

    // ── Body management ─────────────────────────────────────────────────────
    RigidBody& addBody   (float mass, const Shape& s,
                           const Vec3& pos = Vec3::zero(),
                           const Quat& ori = Quat::identity());
    RigidBody& addStatic (const Shape& s,
                           const Vec3& pos = Vec3::zero(),
                           const Quat& ori = Quat::identity());
    void       removeBody(int id);

    RigidBody*       getBody(int id);
    const RigidBody* getBody(int id) const;
    std::vector<RigidBody>& bodies() { return m_bodies; }
    const std::vector<RigidBody>& bodies() const { return m_bodies; }

    // ── Simulation ───────────────────────────────────────────────────────────
    // Step by variable delta-time (internally sub-steps at fixedDt)
    void update(float dt);

    // Single fixed step (exposed for test harnesses)
    void step(float dt);

    // ── Queries ──────────────────────────────────────────────────────────────
    // Rebuild BVH and run broadphase; returns overlap pairs
    std::vector<BVHOverlapPair> broadphase();

    // Run narrow-phase on a set of pairs; fills m_manifolds
    void narrowphase(const std::vector<BVHOverlapPair>& pairs);

    // Returns the most recent contact manifolds
    const std::vector<ContactManifold>& manifolds() const { return m_manifolds; }

    // ── Accessors ────────────────────────────────────────────────────────────
    BVH&              bvh()    { return m_bvh;    }
    ConstraintSolver& solver() { return m_solver; }

    // Optional callback fired for every new contact manifold
    void setCollisionCallback(CollisionCallback cb) { m_callback = std::move(cb); }

private:
    std::vector<RigidBody>    m_bodies;
    BVH                       m_bvh;
    ConstraintSolver          m_solver;
    std::vector<ContactManifold> m_manifolds;
    CollisionCallback         m_callback;
    int                       m_nextId = 0;

    void applyGravity(float dt);
    void rebuildBVH();
};
