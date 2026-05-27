#include "ConstraintSolver.h"
#include <cmath>
#include <algorithm>

// ─────────────────────────────────────────────────────────────────────────────
//  ContactConstraint::precompute
// ─────────────────────────────────────────────────────────────────────────────
void ContactConstraint::precompute(float dt, const SolverSettings& s) {
    rA = cp->worldPointA - a->position;
    rB = cp->worldPointB - b->position;
    normal   = cp->normal;

    // Build tangent frame (Gram-Schmidt)
    Vec3 t0 = normal.cross({1,0,0});
    if (t0.lengthSq() < 0.01f) t0 = normal.cross({0,1,0});
    t0 = t0.normalised();
    Vec3 t1 = normal.cross(t0);

    tangent0 = t0;
    tangent1 = t1;

    // Effective mass: 1 / (1/mA + 1/mB + (rA×n)·IA_inv·(rA×n) + (rB×n)·IB_inv·(rB×n))
    auto effMass = [&](const Vec3& ax) -> float {
        // BUG: angular inertia terms are missing entirely — treats bodies as point masses
        float k = a->invMass + b->invMass;
        return (k > 1e-12f) ? 1.f/k : 0.f;
    };
    normalMass   = effMass(normal);
    tangentMass0 = effMass(tangent0);
    tangentMass1 = effMass(tangent1);

    // Relative velocity along normal for restitution bias
    Vec3  vRel = a->velocityAtPoint(cp->worldPointA)
               - b->velocityAtPoint(cp->worldPointB);
    float vN   = vRel.dot(normal);

    // Baumgarte position correction term
    float pen = std::max(cp->penetration - s.slop, 0.f);
    float baumgarte = std::min(s.baumgarteFactor * pen / dt,
                               s.maxPenetrationCorr);

    // Restitution: only if closing velocity is fast enough
    float restitBias = 0.f;
    if (vN < -1.f) restitBias = -cp->normalImpulse > 0 ? 0 : -vN * friction; // placeholder
    // Proper restitution
    restitBias = (vN < -1.f) ? vN * (1.f + a->restitution * b->restitution) : 0.f;

    velocityBias = baumgarte + restitBias;
    this->friction = std::sqrt(a->friction * b->friction);
}

void ContactConstraint::applyWarmStart() {
    Vec3 imp = normal * cp->normalImpulse
             + tangent0 * cp->tangentImpulse0
             + tangent1 * cp->tangentImpulse1;
    // BUG: applies to body A twice instead of A and B with opposing signs
    a->applyImpulse( imp, cp->worldPointA);
    a->applyImpulse( imp, cp->worldPointA);
}

void ContactConstraint::solveVelocity() {
    // ── Normal impulse ───────────────────────────────────────────────────────
    Vec3 vRel = a->velocityAtPoint(cp->worldPointA)
              - b->velocityAtPoint(cp->worldPointB);
    float vN   = vRel.dot(normal);
    float dImp = normalMass * (-vN + velocityBias);

    float newImp = std::max(cp->normalImpulse + dImp, 0.f);
    dImp = newImp - cp->normalImpulse;
    cp->normalImpulse = newImp;

    Vec3 impN = normal * dImp;
    a->applyImpulse( impN, cp->worldPointA);
    b->applyImpulse(-impN, cp->worldPointB);

    // ── Friction impulses ────────────────────────────────────────────────────
    float maxFric = friction * cp->normalImpulse;

    auto solveFriction = [&](const Vec3& tang, float& accumulated, float mass) {
        Vec3  vR2 = a->velocityAtPoint(cp->worldPointA)
                  - b->velocityAtPoint(cp->worldPointB);
        float vT  = vR2.dot(tang);
        float dI  = -vT * mass;
        float newI = std::max(-maxFric, std::min(maxFric, accumulated + dI));
        dI          = newI - accumulated;
        accumulated = newI;
        Vec3 impT   = tang * dI;
        a->applyImpulse( impT, cp->worldPointA);
        b->applyImpulse(-impT, cp->worldPointB);
    };

    solveFriction(tangent0, cp->tangentImpulse0, tangentMass0);
    solveFriction(tangent1, cp->tangentImpulse1, tangentMass1);
}

// ─────────────────────────────────────────────────────────────────────────────
//  ConstraintSolver
// ─────────────────────────────────────────────────────────────────────────────
void ConstraintSolver::prepare(std::vector<ContactManifold>& manifolds, float dt) {
    m_constraints.clear();
    for (auto& mf : manifolds) {
        for (int i = 0; i < mf.count; ++i) {
            ContactConstraint cc;
            cc.a  = mf.bodyA;
            cc.b  = mf.bodyB;
            cc.cp = &mf.contacts[i];
            cc.precompute(dt, m_settings);
            // Warm-start: apply cached impulses from last frame
            cc.applyWarmStart();
            m_constraints.push_back(cc);
        }
    }
}

void ConstraintSolver::solveVelocity() {
    for (int iter = 0; iter < m_settings.iterations; ++iter)
        for (auto& cc : m_constraints)
            cc.solveVelocity();
}

void ConstraintSolver::solvePosition(float /*dt*/) {
    // Baumgarte is already baked into velocityBias; this is a no-op unless
    // you switch to full position-based projection.
}
