#pragma once
#include "Math.h"
#include <vector>
#include <memory>
#include <functional>
#include <limits>

// ─────────────────────────────────────────────────────────────────────────────
//  Axis-Aligned Bounding Box
// ─────────────────────────────────────────────────────────────────────────────
struct AABB {
    Vec3 min, max;

    AABB() :
        min( 1e30f,  1e30f,  1e30f),
        max(-1e30f, -1e30f, -1e30f) {}

    AABB(const Vec3& mn, const Vec3& mx) : min(mn), max(mx) {}

    static AABB fromCentre(const Vec3& c, const Vec3& half) {
        return { c - half, c + half };
    }

    bool isValid()  const { return min.x<=max.x && min.y<=max.y && min.z<=max.z; }
    Vec3 centre()   const { return (min + max) * 0.5f; }
    Vec3 halfSize() const { return (max - min) * 0.5f; }
    float surfaceArea() const {
        Vec3 d = max - min;
        return 2.f * (d.x*d.y + d.y*d.z + d.z*d.x);
    }

    bool overlaps(const AABB& o) const {
        return min.x <= o.max.x && max.x >= o.min.x &&
               min.y <= o.max.y && max.y >= o.min.y &&
               min.z <= o.max.z && max.z >= o.min.z;
    }
    bool contains(const Vec3& p) const {
        return p.x>=min.x && p.x<=max.x &&
               p.y>=min.y && p.y<=max.y &&
               p.z>=min.z && p.z<=max.z;
    }
    AABB merged(const AABB& o) const {
        return { vmin(min,o.min), vmax(max,o.max) };
    }
    // Expand by margin
    AABB expanded(float margin) const {
        Vec3 m{margin,margin,margin};
        return { min-m, max+m };
    }
};

// ─────────────────────────────────────────────────────────────────────────────
//  BVH — Bounding Volume Hierarchy
//  Surface-Area Heuristic (SAH) partitioning; flat array node layout.
// ─────────────────────────────────────────────────────────────────────────────
struct BVHObject {
    AABB  bounds;
    int   id;   // caller-assigned object id
    Vec3  centroid() const { return bounds.centre(); }
};

struct BVHNode {
    AABB bounds;
    int  left   = -1;   // index into nodes array, -1 = leaf
    int  right  = -1;
    int  objIdx = -1;   // valid only for leaves
    bool isLeaf() const { return left == -1; }
};

// Pair of overlapping objects returned from broadphase query
struct BVHOverlapPair { int a, b; };

class BVH {
public:
    BVH() = default;

    // Build from a list of objects. O(n log n) with SAH.
    void build(std::vector<BVHObject> objs);

    // Query: return all pairs of overlapping objects (broadphase)
    std::vector<BVHOverlapPair> queryAllPairs() const;

    // Query: return all objects whose AABB overlaps 'query'
    std::vector<int> queryAABB(const AABB& query) const;

    // Ray cast; returns object id of first hit or -1
    int raycast(const Vec3& origin, const Vec3& dir, float maxDist,
                float& tHit) const;

    const std::vector<BVHNode>&   nodes()   const { return m_nodes;   }
    const std::vector<BVHObject>& objects() const { return m_objects; }
    bool  empty() const { return m_nodes.empty(); }

    // Refit existing tree bounds (fast update for small motion)
    void refit(const std::vector<BVHObject>& updated);

private:
    std::vector<BVHNode>   m_nodes;
    std::vector<BVHObject> m_objects;

    int buildRecursive(std::vector<int>& ids, int begin, int end);
    void queryAABBRecursive(int nodeIdx, const AABB& q,
                            std::vector<int>& out) const;
    void overlapRecursive(int a, int b,
                          std::vector<BVHOverlapPair>& out) const;
    void selfOverlap(int node,
                     std::vector<BVHOverlapPair>& out) const;
};
