#pragma once
#include "Math.h"
#include <cstdint>

// ─────────────────────────────────────────────────────────────────────────────
//  Collision shape types (used for narrow-phase)
// ─────────────────────────────────────────────────────────────────────────────
enum class ShapeType { Sphere, Box, Capsule };

struct Shape {
    ShapeType type;
    // Sphere: radius = halfExtents.x
    // Box:    halfExtents.xyz
    // Capsule: radius = halfExtents.x, half-height = halfExtents.y
    Vec3 halfExtents;

    static Shape sphere(float r)       { return { ShapeType::Sphere,  {r,r,r} }; }
    static Shape box(float hx,float hy,float hz) {
        return { ShapeType::Box, {hx,hy,hz} };
    }
    static Shape capsule(float r, float hh) {
        return { ShapeType::Capsule, {r,hh,0} };
    }

    // Compute local inertia tensor (3 principal moments)
    Vec3 inertiaTensor(float mass) const;
};

// ─────────────────────────────────────────────────────────────────────────────
//  RigidBody
// ─────────────────────────────────────────────────────────────────────────────
class RigidBody {
public:
    // ── Identity ────────────────────────────────────────────────────────────
    int id = -1;

    // ── Mass properties ─────────────────────────────────────────────────────
    float invMass = 1.f;            // 0 = static/infinite mass
    Mat3  invInertiaLocal;          // inverse inertia in local space
    Mat3  invInertiaWorld;          // recomputed each step from orientation

    // ── State ────────────────────────────────────────────────────────────────
    Vec3 position;
    Quat orientation;
    Vec3 linearVelocity;
    Vec3 angularVelocity;

    // ── Accumulated forces (cleared after each step) ─────────────────────────
    Vec3 forceAccum;
    Vec3 torqueAccum;

    // ── Material ─────────────────────────────────────────────────────────────
    float restitution    = 0.3f;
    float friction       = 0.5f;
    float linearDamping  = 0.01f;
    float angularDamping = 0.05f;

    // ── Shape (for broadphase AABB + narrow-phase) ──────────────────────────
    Shape shape;

    // ── Sleep ─────────────────────────────────────────────────────────────────
    bool  sleeping    = false;
    float sleepTimer  = 0.f;

    RigidBody() = default;

    // Construct a body with given mass and shape
    static RigidBody create(int id, float mass, const Shape& s,
                            const Vec3& pos = Vec3::zero(),
                            const Quat& ori = Quat::identity());
    // Static body (infinite mass)
    static RigidBody createStatic(int id, const Shape& s,
                                  const Vec3& pos = Vec3::zero(),
                                  const Quat& ori = Quat::identity());

    bool isStatic() const { return invMass == 0.f; }

    // Apply force at world-space point
    void applyForce(const Vec3& force)                         { forceAccum  += force; }
    void applyTorque(const Vec3& torque)                       { torqueAccum += torque; }
    void applyForceAtPoint(const Vec3& force, const Vec3& wpt) {
        forceAccum  += force;
        torqueAccum += (wpt - position).cross(force);
    }
    // Apply instantaneous impulse at world-space point
    void applyImpulse(const Vec3& imp, const Vec3& wpt) {
        linearVelocity  += imp * invMass;
        angularVelocity += invInertiaWorld * (wpt - position).cross(imp);
    }
    void applyLinearImpulse(const Vec3& imp) { linearVelocity += imp * invMass; }

    // Integrate linear + angular state (semi-implicit Euler)
    void integrate(float dt);

    // Update world-space inverse inertia tensor from current orientation
    void updateInertiaTensor();

    // Compute world AABB (tight fit around shape)
    void computeAABB(Vec3& outMin, Vec3& outMax) const;

    // Velocity at a world-space point
    Vec3 velocityAtPoint(const Vec3& wpt) const {
        return linearVelocity + angularVelocity.cross(wpt - position);
    }
};
