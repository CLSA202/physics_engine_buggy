#pragma once
#include "Collision.h"
#include <vector>

// ─────────────────────────────────────────────────────────────────────────────
//  Sequential Impulse Constraint Solver
//  Resolves contact constraints via iterated projected Gauss-Seidel.
//  Supports Baumgarte stabilisation + warm-starting.
// ─────────────────────────────────────────────────────────────────────────────

struct SolverSettings {
    int   iterations           = 10;
    float baumgarteFactor      = 0.2f;   // position correction per step
    float slop                 = 0.005f; // penetration allowed before correction
    float warmStartFactor      = 0.8f;   // fraction of last-frame impulse to pre-apply
    float maxPenetrationCorr   = 0.2f;   // clamp on Baumgarte correction
};

// Pre-computed per-contact data to avoid redundant calculations inside the loop
struct ContactConstraint {
    RigidBody* a;
    RigidBody* b;
    ContactPoint* cp;

    Vec3  rA, rB;           // lever arms (world space)
    Vec3  normal;
    Vec3  tangent0, tangent1;

    float normalMass;       // effective mass along normal
    float tangentMass0;
    float tangentMass1;

    float velocityBias;     // restitution + Baumgarte
    float friction;

    void precompute(float dt, const SolverSettings& s);
    void applyWarmStart();
    void solveVelocity();
};

class ConstraintSolver {
public:
    explicit ConstraintSolver(const SolverSettings& s = {}) : m_settings(s) {}

    // Prepare constraints from a list of manifolds
    void prepare(std::vector<ContactManifold>& manifolds, float dt);

    // Run velocity solver iterations
    void solveVelocity();

    // Apply position correction (via Baumgarte, already baked into velocityBias)
    // Call after integrate if you want an extra position-projection pass instead
    void solvePosition(float dt);

    const SolverSettings& settings() const { return m_settings; }
    SolverSettings&       settings()       { return m_settings; }

    // Number of active contact constraints (useful for debugging)
    int constraintCount() const { return (int)m_constraints.size(); }

private:
    SolverSettings               m_settings;
    std::vector<ContactConstraint> m_constraints;
};
