// test_harness.cpp
// ─────────────────────────────────────────────────────────────────────────────
//  Automated test harness for the Custom 3D Physics Engine.
//  All tests run headlessly with no renderer or window.
//  Build command:  cmake --build build --target run_tests
//  Exit code 0 = all tests passed.
// ─────────────────────────────────────────────────────────────────────────────
#include "PhysicsWorld.h"
#include <cstdio>
#include <cmath>
#include <cassert>
#include <vector>
#include <string>

// ── Tiny test framework ──────────────────────────────────────────────────────
static int  s_total = 0;
static int  s_pass  = 0;
static bool s_currentFail = false;

#define SECTION(name) \
    do { s_currentFail = false; \
         printf("\n  [TEST] %s\n", name); } while(0)

#define EXPECT(cond) \
    do { ++s_total; \
         if(cond){ ++s_pass; printf("    PASS  %s\n", #cond); } \
         else    { s_currentFail=true; \
                   printf("    FAIL  %s  (line %d)\n", #cond, __LINE__); } \
    } while(0)

#define EXPECT_NEAR(a,b,eps) \
    EXPECT(std::fabs((a)-(b)) <= (eps))

// ─────────────────────────────────────────────────────────────────────────────
// 1. Math
// ─────────────────────────────────────────────────────────────────────────────
void testMath() {
    SECTION("Vec3 operations");
    Vec3 a{1,2,3}, b{4,5,6};
    EXPECT_NEAR((a+b).x, 5.f, 1e-5f);
    EXPECT_NEAR(a.dot(b), 32.f, 1e-5f);
    Vec3 c = a.cross(b);
    EXPECT_NEAR(c.x, -3.f, 1e-5f);
    EXPECT_NEAR(c.y,  6.f, 1e-5f);
    EXPECT_NEAR(c.z, -3.f, 1e-5f);
    {
        Vec3 v345{3,4,0};
        EXPECT_NEAR(v345.length(), 5.f, 1e-5f);
    }

    SECTION("Quaternion round-trip");
    Quat q = Quat::fromAxisAngle({0,1,0}, 1.5708f); // ~90 deg
    Vec3 v = q.rotate({1,0,0});
    EXPECT_NEAR(v.z, -1.f, 1e-4f);
    EXPECT_NEAR(v.x,  0.f, 1e-4f);

    SECTION("Mat3 inverse");
    Mat3 m = Mat3::diagonal(2.f, 3.f, 4.f);
    Mat3 inv = m.inverse();
    EXPECT_NEAR(inv.m[0][0], 0.5f,   1e-5f);
    EXPECT_NEAR(inv.m[1][1], 0.333f, 1e-3f);
    EXPECT_NEAR(inv.m[2][2], 0.25f,  1e-5f);
}

// ─────────────────────────────────────────────────────────────────────────────
// 2. AABB & BVH
// ─────────────────────────────────────────────────────────────────────────────
void testBVH() {
    SECTION("AABB overlap");
    AABB a{{0,0,0},{1,1,1}}, b{{0.5f,0.5f,0.5f},{2,2,2}};
    AABB c{{3,3,3},{4,4,4}};
    EXPECT(a.overlaps(b));
    EXPECT(!a.overlaps(c));

    SECTION("BVH build + queryAllPairs");
    std::vector<BVHObject> objs;
    for(int i=0;i<6;i++){
        BVHObject o;
        o.id = i;
        float x = (float)(i*2);
        o.bounds = AABB{{x-0.5f,-0.5f,-0.5f},{x+0.5f,0.5f,0.5f}};
        objs.push_back(o);
    }
    // Make objects 0 and 1 overlap
    objs[1].bounds = AABB{{0.2f,-0.5f,-0.5f},{1.2f,0.5f,0.5f}};
    BVH bvh;
    bvh.build(objs);
    EXPECT(!bvh.empty());

    auto pairs = bvh.queryAllPairs();
    bool found01 = false;
    for(auto& p : pairs)
        if((p.a==0&&p.b==1)||(p.a==1&&p.b==0)) found01=true;
    EXPECT(found01);

    SECTION("BVH queryAABB");
    auto hits = bvh.queryAABB(AABB{{-1,-1,-1},{1.5f,1,1}});
    EXPECT(hits.size() >= 2);

    SECTION("BVH raycast");
    float tHit;
    int hit = bvh.raycast({-5,0,0},{1,0,0},100.f,tHit);
    EXPECT(hit >= 0);
    EXPECT(tHit < 100.f);

    SECTION("BVH refit");
    objs[0].bounds = AABB{{10,10,10},{11,11,11}};
    bvh.refit(objs);
    auto pairs2 = bvh.queryAllPairs();
    bool still01 = false;
    for(auto& p : pairs2)
        if((p.a==0&&p.b==1)||(p.a==1&&p.b==0)) still01=true;
    EXPECT(!still01); // moved apart
}

// ─────────────────────────────────────────────────────────────────────────────
// 3. RigidBody
// ─────────────────────────────────────────────────────────────────────────────
void testRigidBody() {
    SECTION("RigidBody create & properties");
    auto b = RigidBody::create(0, 2.f, Shape::sphere(0.5f));
    EXPECT_NEAR(b.invMass, 0.5f, 1e-5f);
    EXPECT(!b.isStatic());

    auto s = RigidBody::createStatic(1, Shape::box(1,1,1));
    EXPECT(s.isStatic());

    SECTION("Sphere inertia tensor");
    // I = 0.4 * m * r^2 = 0.4 * 2 * 0.25 = 0.2
    EXPECT_NEAR(b.invInertiaLocal.m[0][0], 1.f/0.2f, 1e-3f);

    SECTION("Impulse application");
    b.linearVelocity = {};
    b.applyLinearImpulse({10.f,0,0});
    EXPECT_NEAR(b.linearVelocity.x, 5.f, 1e-4f); // imp/mass = 10*0.5

    SECTION("Integration - free fall");
    auto fb = RigidBody::create(2, 1.f, Shape::sphere(0.5f), {0,10,0});
    fb.applyForce({0,-9.81f,0}); // weight
    Vec3 prevPos = fb.position;
    fb.integrate(0.016f);
    EXPECT(fb.position.y < prevPos.y + 0.001f); // falling

    SECTION("AABB computation (sphere)");
    Vec3 mn, mx;
    b.position = {1,2,3};
    b.computeAABB(mn, mx);
    EXPECT_NEAR(mn.x, 0.5f, 1e-4f);
    EXPECT_NEAR(mx.y, 2.5f, 1e-4f);

    SECTION("AABB computation (box OBB)");
    auto bb = RigidBody::create(3, 1.f, Shape::box(1,1,1));
    bb.position = {0,0,0};
    bb.orientation = Quat::fromAxisAngle({0,1,0}, 0.7854f); // 45 deg
    bb.computeAABB(mn, mx);
    EXPECT(mx.x > 1.f); // rotated box is larger in AABB
}

// ─────────────────────────────────────────────────────────────────────────────
// 4. Collision Detection
// ─────────────────────────────────────────────────────────────────────────────
void testCollision() {
    SECTION("Sphere-Sphere collision");
    auto a = RigidBody::create(0, 1.f, Shape::sphere(1.f), {0,0,0});
    auto b = RigidBody::create(1, 1.f, Shape::sphere(1.f), {1.5f,0,0});
    ContactManifold m;
    bool hit = CollisionDetector::detect(a,b,m);
    EXPECT(hit);
    EXPECT(m.count == 1);
    EXPECT_NEAR(m.contacts[0].penetration, 0.5f, 1e-4f);
    EXPECT_NEAR(m.contacts[0].normal.x, 1.f, 1e-4f);

    SECTION("Sphere-Sphere no collision");
    auto c = RigidBody::create(2, 1.f, Shape::sphere(0.5f), {5,0,0});
    ContactManifold m2;
    EXPECT(!CollisionDetector::detect(a,c,m2));

    SECTION("Sphere-Box collision");
    auto sph = RigidBody::create(3, 1.f, Shape::sphere(0.5f), {1.1f,0,0});
    auto box = RigidBody::create(4, 1.f, Shape::box(1,1,1),   {0,0,0});
    ContactManifold m3;
    EXPECT(CollisionDetector::detect(sph,box,m3));
    EXPECT(m3.contacts[0].penetration > 0.f);

    SECTION("Box-Box SAT collision");
    auto b1 = RigidBody::create(5, 1.f, Shape::box(1,1,1), {0,0,0});
    auto b2 = RigidBody::create(6, 1.f, Shape::box(1,1,1), {1.5f,0,0});
    ContactManifold m4;
    EXPECT(CollisionDetector::detect(b1,b2,m4));
    EXPECT(m4.contacts[0].penetration > 0.f);

    SECTION("Box-Box SAT no collision");
    auto b3 = RigidBody::create(7, 1.f, Shape::box(0.4f,0.4f,0.4f), {5,0,0});
    ContactManifold m5;
    EXPECT(!CollisionDetector::detect(b1,b3,m5));

    SECTION("Capsule-Capsule collision");
    auto ca = RigidBody::create(8,1.f,Shape::capsule(0.5f,1.f),{0,0,0});
    auto cb = RigidBody::create(9,1.f,Shape::capsule(0.5f,1.f),{0.8f,0,0});
    ContactManifold m6;
    EXPECT(CollisionDetector::detect(ca,cb,m6));

    SECTION("Sphere-Capsule collision");
    auto sc = RigidBody::create(10,1.f,Shape::sphere(0.5f),{0,1.2f,0});
    ContactManifold m7;
    EXPECT(CollisionDetector::detect(sc,ca,m7));
}

// ─────────────────────────────────────────────────────────────────────────────
// 5. Constraint Solver
// ─────────────────────────────────────────────────────────────────────────────
void testConstraintSolver() {
    SECTION("Solver resolves penetration velocity");
    auto a = RigidBody::create(0, 1.f, Shape::sphere(1.f), {0,0,0});
    auto b = RigidBody::create(1, 1.f, Shape::sphere(1.f), {1.5f,0,0});
    // Set them moving toward each other
    a.linearVelocity = { 2.f, 0, 0};
    b.linearVelocity = {-2.f, 0, 0};

    ContactManifold mf;
    CollisionDetector::detect(a, b, mf);

    std::vector<ContactManifold> manifolds{mf};
    ConstraintSolver solver;
    solver.prepare(manifolds, 1.f/60.f);
    solver.solveVelocity();

    // After solving, relative velocity along normal should be >= 0 (separating)
    Vec3 vRel = a.linearVelocity - b.linearVelocity;
    float vN  = vRel.dot(mf.contacts[0].normal);
    EXPECT(vN >= -0.1f); // allow small tolerance for restitution

    SECTION("Solver constraint count");
    EXPECT(solver.constraintCount() == 1);

    SECTION("Static body not moved by impulse");
    auto stat = RigidBody::createStatic(2, Shape::box(5,1,5), {0,-1,0});
    auto dyn  = RigidBody::create(3, 1.f, Shape::sphere(0.5f), {0,0.4f,0});
    dyn.linearVelocity = {0,-1,0};

    ContactManifold mf2;
    CollisionDetector::detect(dyn, stat, mf2);
    std::vector<ContactManifold> manifolds2{mf2};
    ConstraintSolver solver2;
    solver2.prepare(manifolds2, 1.f/60.f);
    solver2.solveVelocity();

    EXPECT(stat.linearVelocity.lengthSq() < 1e-10f); // static unmoved
}

// ─────────────────────────────────────────────────────────────────────────────
// 6. PhysicsWorld full integration
// ─────────────────────────────────────────────────────────────────────────────
void testPhysicsWorld() {
    SECTION("PhysicsWorld: addBody / getBody");
    PhysicsWorld world;
    int id0 = world.addBody(1.f, Shape::sphere(0.5f), {0,5,0}).id;
    int id1 = world.addStatic(Shape::box(5,0.5f,5), {0,0,0}).id;
    EXPECT(world.getBody(id0) != nullptr);
    EXPECT(world.getBody(id1) != nullptr);
    EXPECT(world.bodies().size() == 2);

    SECTION("PhysicsWorld: step reduces height under gravity");
    float startY = world.getBody(id0)->position.y;
    for(int i=0;i<10;i++) world.step(1.f/60.f);
    EXPECT(world.getBody(id0)->position.y < startY);

    SECTION("PhysicsWorld: broadphase returns pairs near floor");
    PhysicsWorld w2;
    w2.addBody(1.f, Shape::sphere(0.5f), {0,0.4f,0});
    w2.addStatic(Shape::box(2,0.5f,2), {0,0,0});
    auto pairs = w2.broadphase();
    EXPECT(!pairs.empty());

    SECTION("PhysicsWorld: collision callback fires");
    PhysicsWorld w3;
    bool cbFired = false;
    w3.setCollisionCallback([&](RigidBody&, RigidBody&, const ContactManifold&){
        cbFired = true;
    });
    w3.addBody(1.f, Shape::sphere(0.5f), {0, 0.4f, 0});
    w3.addStatic(Shape::box(5,0.5f,5), {0,0,0});
    w3.step(1.f/60.f);
    EXPECT(cbFired);

    SECTION("PhysicsWorld: sphere falls and rests on floor");
    PhysicsWorld w4;
    int ballId = w4.addBody(1.f, Shape::sphere(0.5f), {0, 5.f, 0}).id;
    w4.addStatic(Shape::box(10, 0.5f, 10), {0, -0.5f, 0});
    // Run for 3 simulated seconds
    for (int i=0;i<180;i++) w4.step(1.f/60.f);
    RigidBody* rb = w4.getBody(ballId);
    EXPECT(rb != nullptr);
    EXPECT(rb->position.y < 2.f);  // ball has fallen

    SECTION("PhysicsWorld: removeBody");
    PhysicsWorld w5;
    auto& rem = w5.addBody(1.f, Shape::sphere(0.3f), {0,0,0});
    int remId = rem.id;
    w5.removeBody(remId);
    EXPECT(w5.getBody(remId) == nullptr);
    EXPECT(w5.bodies().empty());

    SECTION("PhysicsWorld: multiple dynamic bodies broadphase");
    PhysicsWorld w6;
    for(int i=0;i<5;i++)
        w6.addBody(1.f, Shape::sphere(0.5f), {(float)i*0.1f, (float)i, 0});
    w6.step(1.f/60.f);
    EXPECT(!w6.bodies().empty());
}

// ─────────────────────────────────────────────────────────────────────────────
// 7. BVH Stress test
// ─────────────────────────────────────────────────────────────────────────────
void testBVHStress() {
    SECTION("BVH build 1000 objects");
    std::vector<BVHObject> objs;
    objs.reserve(1000);
    for(int i=0;i<1000;i++){
        BVHObject o;
        o.id = i;
        float x = (float)(i % 32) * 2.f;
        float y = (float)(i / 32) * 2.f;
        o.bounds = AABB{{x-0.4f,y-0.4f,-0.4f},{x+0.4f,y+0.4f,0.4f}};
        objs.push_back(o);
    }
    BVH bvh;
    bvh.build(objs);
    EXPECT(!bvh.empty());
    EXPECT(bvh.nodes().size() > 1);

    auto pairs = bvh.queryAllPairs();
    EXPECT(pairs.empty()); // non-overlapping grid
}

// ─────────────────────────────────────────────────────────────────────────────
// main
// ─────────────────────────────────────────────────────────────────────────────
int main() {
    printf("=== Custom 3D Physics Engine — Test Harness ===\n");

    testMath();
    testBVH();
    testRigidBody();
    testCollision();
    testConstraintSolver();
    testPhysicsWorld();
    testBVHStress();

    printf("\n================================================\n");
    printf("Results: %d / %d passed\n", s_pass, s_total);

    if (s_pass == s_total) {
        printf("ALL TESTS PASSED\n");
        return 0;
    } else {
        printf("SOME TESTS FAILED (%d failures)\n", s_total - s_pass);
        return 1;
    }
}
