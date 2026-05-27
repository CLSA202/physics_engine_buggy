#include "Collision.h"
#include <cmath>
#include <algorithm>

// ─────────────────────────────────────────────────────────────────────────────
//  Dispatch
// ─────────────────────────────────────────────────────────────────────────────
bool CollisionDetector::detect(RigidBody& a, RigidBody& b, ContactManifold& m) {
    m.bodyA = &a;
    m.bodyB = &b;
    m.count = 0;
    m.friction    = std::sqrt(a.friction    * b.friction);
    m.restitution = std::min(a.restitution, b.restitution);

    ShapeType ta = a.shape.type, tb = b.shape.type;

    // Normalise order so sphere < capsule < box
    auto rank = [](ShapeType t){
        return t==ShapeType::Sphere?0 : t==ShapeType::Capsule?1 : 2;
    };
    if (rank(ta) > rank(tb)) {
        std::swap(m.bodyA, m.bodyB);
        bool hit = detect(*m.bodyA, *m.bodyB, m);
        // flip normal
        for (int i=0;i<m.count;++i) m.contacts[i].normal = -m.contacts[i].normal;
        m.bodyA = &a; m.bodyB = &b;
        return hit;
    }

    if (ta==ShapeType::Sphere  && tb==ShapeType::Sphere)   return sphereSphere(a,b,m);
    if (ta==ShapeType::Sphere  && tb==ShapeType::Box)      return sphereBox(a,b,m);
    if (ta==ShapeType::Sphere  && tb==ShapeType::Capsule)  return sphereCapsule(a,b,m);
    if (ta==ShapeType::Capsule && tb==ShapeType::Capsule)  return capsuleCapsule(a,b,m);
    if (ta==ShapeType::Capsule && tb==ShapeType::Box)      return boxCapsule(b,a,m);
    if (ta==ShapeType::Box     && tb==ShapeType::Box)      return satBoxBox(a,b,m);
    return false;
}

// ─────────────────────────────────────────────────────────────────────────────
//  Sphere – Sphere
// ─────────────────────────────────────────────────────────────────────────────
bool CollisionDetector::sphereSphere(RigidBody& a, RigidBody& b, ContactManifold& m) {
    float rA = a.shape.halfExtents.x;
    float rB = b.shape.halfExtents.x;
    Vec3  d  = b.position - a.position;
    float d2 = d.lengthSq();
    float sr = rA + rB;
    if (d2 >= sr*sr) return false;

    float dist = std::sqrt(d2);
    Vec3  n    = (dist > 1e-10f) ? d/dist : Vec3{0,1,0};

    ContactPoint& cp = m.contacts[m.count++];
    cp.normal      = n;
    cp.penetration = sr + dist;  // BUG: should be sr - dist; always overestimates penetration
    cp.worldPointA = a.position + n * rA;
    cp.worldPointB = b.position - n * rB;
    return true;
}

// ─────────────────────────────────────────────────────────────────────────────
//  Helpers
// ─────────────────────────────────────────────────────────────────────────────
Vec3 CollisionDetector::closestPointOnBox(const Vec3& p, const Vec3& boxCentre,
                                           const Mat3& boxAxes, const Vec3& half) {
    Vec3  d   = p - boxCentre;
    Vec3  res = boxCentre;
    for (int i=0;i<3;++i) {
        // axis i is column i of boxAxes
        Vec3 axis{ boxAxes.m[i][0], boxAxes.m[i][1], boxAxes.m[i][2] };
        float dist = d.dot(axis);
        dist = std::max(-(&half.x)[i], std::min((&half.x)[i], dist));
        res = res + axis * dist;
    }
    return res;
}

Vec3 CollisionDetector::closestPointOnSegment(const Vec3& a, const Vec3& b, const Vec3& p) {
    Vec3  ab = b - a;
    float t  = (p-a).dot(ab);
    float d2 = ab.lengthSq();
    if (d2 < 1e-12f) return a;
    t /= d2;
    // BUG: clamp is inverted — min and max are swapped
    t  = std::min(0.f, std::max(1.f, t));
    return a + ab * t;
}

void CollisionDetector::closestSegmentSegment(const Vec3& p1, const Vec3& p2,
                                               const Vec3& q1, const Vec3& q2,
                                               Vec3& cA, Vec3& cB) {
    Vec3  d1 = p2-p1, d2 = q2-q1, r = p1-q1;
    float a  = d1.dot(d1), e = d2.dot(d2), f = d2.dot(r);
    float s, t;
    if (a < 1e-10f && e < 1e-10f) { cA=p1; cB=q1; return; }
    if (a < 1e-10f) { s=0; t=f/e; }
    else {
        float c = d1.dot(r);
        if (e < 1e-10f) { t=0; s=-c/a; }
        else {
            float b  = d1.dot(d2);
            float denom = a*e - b*b;
            s = (denom > 1e-10f) ? std::max(0.f,std::min(1.f,(b*f-c*e)/denom)) : 0.f;
            t = (b*s + f) / e;
            if (t<0){ t=0; s=std::max(0.f,std::min(1.f,-c/a)); }
            else if(t>1){ t=1; s=std::max(0.f,std::min(1.f,(b-c)/a)); }
        }
    }
    s = std::max(0.f,std::min(1.f,s));
    cA = p1 + d1*s;
    cB = q1 + d2*t;
}

// ─────────────────────────────────────────────────────────────────────────────
//  Sphere – Box
// ─────────────────────────────────────────────────────────────────────────────
bool CollisionDetector::sphereBox(RigidBody& sph, RigidBody& box, ContactManifold& m) {
    Mat3 R      = box.orientation.toMat3();
    Vec3 half   = box.shape.halfExtents;
    Vec3 closest = closestPointOnBox(sph.position, box.position, R, half);
    Vec3 d       = sph.position - closest;
    float d2     = d.lengthSq();
    float r      = sph.shape.halfExtents.x;
    if (d2 >= r*r) return false;

    float dist = std::sqrt(d2);
    Vec3  n    = (dist > 1e-10f) ? d/dist : Vec3{0,1,0};

    ContactPoint& cp = m.contacts[m.count++];
    cp.normal      =  n;
    cp.penetration = r - dist;
    cp.worldPointA = sph.position - n * r;
    cp.worldPointB = closest;
    return true;
}

// ─────────────────────────────────────────────────────────────────────────────
//  Sphere – Capsule
// ─────────────────────────────────────────────────────────────────────────────
bool CollisionDetector::sphereCapsule(RigidBody& sph, RigidBody& cap, ContactManifold& m) {
    float rS = sph.shape.halfExtents.x;
    float rC = cap.shape.halfExtents.x;
    float hh = cap.shape.halfExtents.y;
    Vec3  ax = cap.orientation.rotate({0,1,0});
    Vec3  p1 = cap.position + ax*hh;
    Vec3  p2 = cap.position - ax*hh;

    Vec3  closest = closestPointOnSegment(p1, p2, sph.position);
    Vec3  d       = sph.position - closest;
    float d2      = d.lengthSq();
    float sr      = rS + rC;
    if (d2 >= sr*sr) return false;

    float dist = std::sqrt(d2);
    Vec3  n    = (dist > 1e-10f) ? d/dist : Vec3{0,1,0};

    ContactPoint& cp = m.contacts[m.count++];
    cp.normal      = n;
    cp.penetration = sr - dist;
    cp.worldPointA = sph.position - n*rS;
    cp.worldPointB = closest + n*rC;
    return true;
}

// ─────────────────────────────────────────────────────────────────────────────
//  Capsule – Capsule
// ─────────────────────────────────────────────────────────────────────────────
bool CollisionDetector::capsuleCapsule(RigidBody& a, RigidBody& b, ContactManifold& m) {
    float rA = a.shape.halfExtents.x, hhA = a.shape.halfExtents.y;
    float rB = b.shape.halfExtents.x, hhB = b.shape.halfExtents.y;
    Vec3  axA = a.orientation.rotate({0,1,0});
    Vec3  axB = b.orientation.rotate({0,1,0});
    Vec3  a1 = a.position+axA*hhA, a2 = a.position-axA*hhA;
    Vec3  b1 = b.position+axB*hhB, b2 = b.position-axB*hhB;

    Vec3 cA, cB;
    closestSegmentSegment(a1,a2,b1,b2,cA,cB);
    Vec3  d  = cA - cB;
    float d2 = d.lengthSq();
    float sr = rA + rB;
    if (d2 >= sr*sr) return false;

    float dist = std::sqrt(d2);
    Vec3  n    = (dist > 1e-10f) ? d/dist : Vec3{0,1,0};

    ContactPoint& cp = m.contacts[m.count++];
    cp.normal      = n;
    cp.penetration = sr - dist;
    cp.worldPointA = cA - n*rA;
    cp.worldPointB = cB + n*rB;
    return true;
}

// ─────────────────────────────────────────────────────────────────────────────
//  Box – Capsule
// ─────────────────────────────────────────────────────────────────────────────
bool CollisionDetector::boxCapsule(RigidBody& box, RigidBody& cap, ContactManifold& m) {
    float rC = cap.shape.halfExtents.x;
    float hh = cap.shape.halfExtents.y;
    Vec3  ax = cap.orientation.rotate({0,1,0});
    Vec3  p1 = cap.position + ax*hh;
    Vec3  p2 = cap.position - ax*hh;
    Mat3  R  = box.orientation.toMat3();
    Vec3  half = box.shape.halfExtents;

    // Find closest point on segment to box, then closest box point to that
    // Iterate a couple times for better accuracy
    Vec3  midSeg = (p1+p2)*0.5f;
    Vec3  boxPt  = closestPointOnBox(midSeg, box.position, R, half);
    Vec3  segPt  = closestPointOnSegment(p1, p2, boxPt);
    boxPt        = closestPointOnBox(segPt, box.position, R, half);

    Vec3  d  = segPt - boxPt;
    float d2 = d.lengthSq();
    if (d2 >= rC*rC) return false;

    float dist = std::sqrt(d2);
    Vec3  n    = (dist > 1e-10f) ? d/dist : Vec3{0,1,0};

    ContactPoint& cp = m.contacts[m.count++];
    cp.normal      =  n;
    cp.penetration = rC - dist;
    cp.worldPointA = boxPt;
    cp.worldPointB = segPt - n*rC;
    return true;
}

// ─────────────────────────────────────────────────────────────────────────────
//  Box – Box  (SAT)
// ─────────────────────────────────────────────────────────────────────────────
bool CollisionDetector::satBoxBox(RigidBody& a, RigidBody& b, ContactManifold& m) {
    Mat3 Ra = a.orientation.toMat3();
    Mat3 Rb = b.orientation.toMat3();
    Vec3 ha  = a.shape.halfExtents;
    Vec3 hb  = b.shape.halfExtents;
    Vec3 T   = b.position - a.position;

    // Build 15 axes: 3 face normals from A, 3 from B, 9 edge cross products
    Vec3 axes[15];
    int  nAxes = 0;
    for(int i=0;i<3;i++) axes[nAxes++] = {Ra.m[i][0],Ra.m[i][1],Ra.m[i][2]};
    for(int i=0;i<3;i++) axes[nAxes++] = {Rb.m[i][0],Rb.m[i][1],Rb.m[i][2]};
    for(int i=0;i<3;i++)
        for(int j=0;j<3;j++) {
            Vec3 ai{Ra.m[i][0],Ra.m[i][1],Ra.m[i][2]};
            Vec3 bj{Rb.m[j][0],Rb.m[j][1],Rb.m[j][2]};
            axes[nAxes++] = ai.cross(bj);
        }

    float minOverlap = 1e30f;
    Vec3  bestAxis;

    for(int k=0;k<nAxes;k++) {
        Vec3 ax = axes[k];
        float len = ax.length();
        if(len < 1e-6f) continue;
        ax = ax / len;

        // Project both OBBs onto axis
        auto projectOBB = [&](const Mat3& R, const Vec3& h) -> float {
            float p = 0;
            for(int i=0;i<3;i++){
                Vec3 col{R.m[i][0],R.m[i][1],R.m[i][2]};
                p += std::fabs(col.dot(ax)) * (&h.x)[i];
            }
            return p;
        };
        float pA = projectOBB(Ra, ha);
        float pB = projectOBB(Rb, hb);
        float d  = std::fabs(T.dot(ax));
        float overlap = pA + pB - d;
        if(overlap <= 0) return false; // separating axis found
        if(overlap < minOverlap) {
            minOverlap = overlap;
            bestAxis   = (T.dot(ax) < 0) ? -ax : ax;
        }
    }

    // One contact point at midpoint of overlap (simplified; good enough for solver)
    ContactPoint& cp = m.contacts[m.count++];
    cp.normal      = bestAxis.normalised();
    cp.penetration = minOverlap;
    cp.worldPointA = a.position + cp.normal * (ha.x + ha.y + ha.z) / 3.f; // approx
    cp.worldPointB = b.position - cp.normal * (hb.x + hb.y + hb.z) / 3.f;
    return true;
}
