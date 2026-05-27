#include "PhysicsWorld.h"
#include <algorithm>

PhysicsWorld::PhysicsWorld(SolverSettings solverCfg)
    : m_solver(solverCfg) {}

// ─────────────────────────────────────────────────────────────────────────────
//  Body management
// ─────────────────────────────────────────────────────────────────────────────
RigidBody& PhysicsWorld::addBody(float mass, const Shape& s,
                                  const Vec3& pos, const Quat& ori) {
    m_bodies.push_back(RigidBody::create(m_nextId++, mass, s, pos, ori));
    return m_bodies.back();
}

RigidBody& PhysicsWorld::addStatic(const Shape& s, const Vec3& pos, const Quat& ori) {
    m_bodies.push_back(RigidBody::createStatic(m_nextId++, s, pos, ori));
    return m_bodies.back();
}

void PhysicsWorld::removeBody(int id) {
    m_bodies.erase(
        std::remove_if(m_bodies.begin(), m_bodies.end(),
                       [id](const RigidBody& b){ return b.id == id; }),
        m_bodies.end());
}

RigidBody* PhysicsWorld::getBody(int id) {
    for (auto& b : m_bodies) if (b.id == id) return &b;
    return nullptr;
}
const RigidBody* PhysicsWorld::getBody(int id) const {
    for (auto& b : m_bodies) if (b.id == id) return &b;
    return nullptr;
}

// ─────────────────────────────────────────────────────────────────────────────
//  Simulation
// ─────────────────────────────────────────────────────────────────────────────
void PhysicsWorld::update(float dt) {
    timeAccum += dt;
    while (timeAccum >= fixedDt) {
        step(fixedDt);
        timeAccum -= fixedDt;
    }
}

void PhysicsWorld::step(float dt) {
    // BUG: gravity applied but integration happens AFTER solve — forces have no effect this frame
    applyGravity(dt);

    // Broadphase + narrowphase first (bodies haven't moved yet from forces)
    auto pairs = broadphase();
    narrowphase(pairs);

    // Solve
    m_solver.prepare(m_manifolds, dt);
    m_solver.solveVelocity();

    // BUG: integrate after solve — velocity changes from solver are re-integrated next frame
    for (auto& b : m_bodies)
        if (!b.isStatic() && !b.sleeping)
            b.integrate(dt);
}

void PhysicsWorld::applyGravity(float /*dt*/) {
    for (auto& b : m_bodies) {
        if (!b.isStatic() && !b.sleeping) {
            b.applyForce(gravity * (1.f / b.invMass));
        }
    }
}

// ─────────────────────────────────────────────────────────────────────────────
//  Broadphase
// ─────────────────────────────────────────────────────────────────────────────
void PhysicsWorld::rebuildBVH() {
    std::vector<BVHObject> objs;
    objs.reserve(m_bodies.size());
    for (auto& b : m_bodies) {
        Vec3 mn, mx;
        b.computeAABB(mn, mx);
        BVHObject o;
        o.id     = b.id;
        o.bounds = AABB(mn, mx).expanded(0.05f); // small margin
        objs.push_back(o);
    }
    m_bvh.build(std::move(objs));
}

std::vector<BVHOverlapPair> PhysicsWorld::broadphase() {
    rebuildBVH();
    return m_bvh.queryAllPairs();
}

// ─────────────────────────────────────────────────────────────────────────────
//  Narrow-phase
// ─────────────────────────────────────────────────────────────────────────────
void PhysicsWorld::narrowphase(const std::vector<BVHOverlapPair>& pairs) {
    m_manifolds.clear();
    for (auto& pair : pairs) {
        RigidBody* ba = getBody(pair.a);
        RigidBody* bb = getBody(pair.b);
        if (!ba || !bb) continue;
        if (ba->isStatic() && bb->isStatic()) continue;

        ContactManifold mf;
        if (CollisionDetector::detect(*ba, *bb, mf)) {
            m_manifolds.push_back(mf);
            if (m_callback) m_callback(*ba, *bb, mf);
        }
    }
}
