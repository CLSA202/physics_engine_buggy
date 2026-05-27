#pragma once
#include "Math.h"
#include "RigidBody.h"
#include <vector>

// ─────────────────────────────────────────────────────────────────────────────
//  Contact point between two bodies
// ─────────────────────────────────────────────────────────────────────────────
struct ContactPoint {
    Vec3  worldPointA;   // contact point on body A in world space
    Vec3  worldPointB;   // contact point on body B in world space
    Vec3  normal;        // from A toward B (world space)
    float penetration;   // positive = overlap depth

    // Warm-starting cached impulses
    float normalImpulse   = 0.f;
    float tangentImpulse0 = 0.f;
    float tangentImpulse1 = 0.f;
};

// Manifold: up to 4 contact points for one pair of bodies
struct ContactManifold {
    RigidBody* bodyA = nullptr;
    RigidBody* bodyB = nullptr;
    ContactPoint contacts[4];
    int  count     = 0;
    float friction = 0.f;
    float restitution = 0.f;
};

// ─────────────────────────────────────────────────────────────────────────────
//  Narrow-phase collision detection
//  All functions return true when a collision exists and populate the manifold.
// ─────────────────────────────────────────────────────────────────────────────
class CollisionDetector {
public:
    // Dispatch by shape type
    static bool detect(RigidBody& a, RigidBody& b, ContactManifold& m);

private:
    static bool sphereSphere  (RigidBody& a, RigidBody& b, ContactManifold& m);
    static bool sphereBox     (RigidBody& a, RigidBody& b, ContactManifold& m);
    static bool boxBox        (RigidBody& a, RigidBody& b, ContactManifold& m);
    static bool sphereCapsule (RigidBody& a, RigidBody& b, ContactManifold& m);
    static bool capsuleCapsule(RigidBody& a, RigidBody& b, ContactManifold& m);
    static bool boxCapsule    (RigidBody& a, RigidBody& b, ContactManifold& m);

    // SAT helper: project AABB on axis
    static void projectBox(const Vec3& c, const Mat3& axes,
                           const Vec3& half, const Vec3& axis,
                           float& mn, float& mx);

    // Clamp p to AABB defined by centre + half in world axes
    static Vec3 closestPointOnBox(const Vec3& p, const Vec3& boxCentre,
                                   const Mat3& boxAxes, const Vec3& half);

    // Closest point on segment [a,b] to p
    static Vec3 closestPointOnSegment(const Vec3& a, const Vec3& b, const Vec3& p);

    // Closest points between two segments
    static void closestSegmentSegment(const Vec3& p1, const Vec3& p2,
                                      const Vec3& q1, const Vec3& q2,
                                      Vec3& cA, Vec3& cB);

    // Box-box: Separating Axis Theorem
    static bool satBoxBox(RigidBody& a, RigidBody& b, ContactManifold& m);
};
