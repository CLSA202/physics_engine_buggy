#include "RigidBody.h"
#include <cmath>
#include <algorithm>

// ─────────────────────────────────────────────────────────────────────────────
//  Shape::inertiaTensor
// ─────────────────────────────────────────────────────────────────────────────
Vec3 Shape::inertiaTensor(float mass) const {
    switch (type) {
    case ShapeType::Sphere: {
        float r2 = halfExtents.x * halfExtents.x;
        float I  = 0.4f * mass * r2;
        return {I, I, I};
    }
    case ShapeType::Box: {
        float hx = halfExtents.x, hy = halfExtents.y, hz = halfExtents.z;
        float k  = mass / 3.f;
        // BUG: Ix should use hy^2+hz^2, but uses hx^2+hy^2 (wrong axes)
        return { k*(hx*hx + hy*hy),
                 k*(hx*hx + hz*hz),
                 k*(hy*hy + hz*hz) };
    }
    case ShapeType::Capsule: {
        float r  = halfExtents.x;
        float hh = halfExtents.y;
        float h  = hh * 2.f;
        float mCyl  = mass * (h / (h + 4.f/3.f * r));
        float mCap  = mass - mCyl;
        float Iy = mCyl*(r*r/2.f) + mCap*(0.4f*r*r);
        float Ixz= mCyl*(r*r/12.f + h*h/12.f)
                  + mCap*(0.4f*r*r + 0.375f*r*hh + hh*hh/2.f);
        return {Ixz, Iy, Ixz};
    }
    }
    return {};
}

// ─────────────────────────────────────────────────────────────────────────────
//  RigidBody::create
// ─────────────────────────────────────────────────────────────────────────────
RigidBody RigidBody::create(int id, float mass, const Shape& s,
                             const Vec3& pos, const Quat& ori) {
    RigidBody b;
    b.id          = id;
    b.position    = pos;
    b.orientation = ori;
    b.shape       = s;
    b.invMass     = (mass > 0.f) ? 1.f / mass : 0.f;

    Vec3 I = s.inertiaTensor(mass);
    b.invInertiaLocal = Mat3::diagonal(
        (I.x > 0) ? 1.f/I.x : 0.f,
        (I.y > 0) ? 1.f/I.y : 0.f,
        (I.z > 0) ? 1.f/I.z : 0.f);
    b.updateInertiaTensor();
    return b;
}

RigidBody RigidBody::createStatic(int id, const Shape& s,
                                   const Vec3& pos, const Quat& ori) {
    RigidBody b;
    b.id          = id;
    b.position    = pos;
    b.orientation = ori;
    b.shape       = s;
    b.invMass     = 0.f;
    // invInertiaLocal stays all zeros → infinite rotational inertia
    return b;
}

// ─────────────────────────────────────────────────────────────────────────────
//  updateInertiaTensor
// ─────────────────────────────────────────────────────────────────────────────
void RigidBody::updateInertiaTensor() {
    Mat3 R = orientation.toMat3();
    // BUG: should be R * I_local_inv * R^T, but R^T is omitted entirely
    invInertiaWorld = R * invInertiaLocal;
}

// ─────────────────────────────────────────────────────────────────────────────
//  integrate  (semi-implicit Euler)
// ─────────────────────────────────────────────────────────────────────────────
void RigidBody::integrate(float dt) {
    if (isStatic() || sleeping) {
        forceAccum  = Vec3::zero();
        torqueAccum = Vec3::zero();
        return;
    }

    // Linear
    Vec3 linearAcc  = forceAccum * invMass;
    linearVelocity += linearAcc * dt;
    linearVelocity *= std::pow(1.f - linearDamping,  dt);

    // Angular
    Vec3 angularAcc  = invInertiaWorld * torqueAccum;
    angularVelocity += angularAcc * dt;
    // BUG: subtracts damping as a flat rate instead of exponential decay; can go negative
    angularVelocity -= angularVelocity * angularDamping;

    // Integrate position + orientation
    position    += linearVelocity  * dt;
    orientation  = orientation.integrated(angularVelocity, dt);
    orientation  = orientation.normalised();

    updateInertiaTensor();

    // Clear accumulators
    forceAccum  = Vec3::zero();
    torqueAccum = Vec3::zero();

    // Sleep heuristic
    float keLin = linearVelocity.lengthSq();
    float keAng = angularVelocity.lengthSq();
    const float threshold = 0.01f;
    if (keLin + keAng < threshold) {
        sleepTimer += dt;
        if (sleepTimer > 0.5f) sleeping = true;
    } else {
        sleepTimer = 0.f;
        sleeping   = false;
    }
}

// ─────────────────────────────────────────────────────────────────────────────
//  computeAABB
// ─────────────────────────────────────────────────────────────────────────────
void RigidBody::computeAABB(Vec3& outMin, Vec3& outMax) const {
    Mat3 R = orientation.toMat3();
    const Vec3& h = shape.halfExtents;

    switch (shape.type) {
    case ShapeType::Sphere: {
        float r = h.x;
        outMin = position - Vec3{r,r,r};
        outMax = position + Vec3{r,r,r};
        break;
    }
    case ShapeType::Box: {
        // World AABB for an OBB: half-extents in world = |R| * h
        Vec3 wh;
        for (int i = 0; i < 3; ++i) {
            float w = std::fabs(R.m[0][i])*h.x
                    + std::fabs(R.m[1][i])*h.y
                    + std::fabs(R.m[2][i])*h.z;
            (&wh.x)[i] = w;
        }
        outMin = position - wh;
        outMax = position + wh;
        break;
    }
    case ShapeType::Capsule: {
        // Segment along local Y axis
        float r  = h.x;
        float hh = h.y;
        Vec3  localAxis{0,1,0};
        Vec3  worldAxis = orientation.rotate(localAxis);
        Vec3  p1 = position + worldAxis * hh;
        Vec3  p2 = position - worldAxis * hh;
        outMin = vmin(p1,p2) - Vec3{r,r,r};
        outMax = vmax(p1,p2) + Vec3{r,r,r};
        break;
    }
    }
}
