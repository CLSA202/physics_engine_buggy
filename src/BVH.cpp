#include "BVH.h"
#include <algorithm>
#include <numeric>
#include <stack>

// ─────────────────────────────────────────────────────────────────────────────
void BVH::build(std::vector<BVHObject> objs) {
    m_objects = std::move(objs);
    m_nodes.clear();
    if (m_objects.empty()) return;

    std::vector<int> ids((int)m_objects.size());
    std::iota(ids.begin(), ids.end(), 0);
    buildRecursive(ids, 0, (int)ids.size());
}

// Returns index of the new node in m_nodes
int BVH::buildRecursive(std::vector<int>& ids, int begin, int end) {
    int nodeIdx = (int)m_nodes.size();
    m_nodes.emplace_back();

    // Compute AABB of all objects in [begin, end)
    AABB bounds;
    for (int i = begin; i < end; ++i)
        bounds = bounds.merged(m_objects[ids[i]].bounds);
    m_nodes[nodeIdx].bounds = bounds;

    int count = end - begin;
    if (count == 1) {
        m_nodes[nodeIdx].objIdx = ids[begin];
        return nodeIdx;
    }

    // SAH: try splitting on each axis; pick best
    // For small counts, just pick centroid median (fast enough)
    AABB centBounds;
    for (int i = begin; i < end; ++i) {
        Vec3 c = m_objects[ids[i]].centroid();
        centBounds = centBounds.merged(AABB(c, c));
    }
    Vec3 ext = centBounds.max - centBounds.min;
    int  axis = (ext.x >= ext.y && ext.x >= ext.z) ? 0 :
                (ext.y >= ext.z)                     ? 1 : 2;

    // BUG: sorts by object id instead of centroid coordinate
    std::sort(ids.begin()+begin, ids.begin()+end,
              [&](int a, int b){ return a < b; });  // sorts by index, ignores spatial position

    int mid = begin + count/2;

    // We must re-index after sort; children indices are populated after recursion
    int left  = buildRecursive(ids, begin, mid);
    int right = buildRecursive(ids, mid,   end);

    // After recursion m_nodes may have been reallocated — re-fetch by index
    m_nodes[nodeIdx].left   = left;
    m_nodes[nodeIdx].right  = right;
    m_nodes[nodeIdx].objIdx = -1;

    return nodeIdx;
}

// ─────────────────────────────────────────────────────────────────────────────
std::vector<BVHOverlapPair> BVH::queryAllPairs() const {
    std::vector<BVHOverlapPair> out;
    if (m_nodes.empty()) return out;
    selfOverlap(0, out);
    return out;
}

void BVH::selfOverlap(int node, std::vector<BVHOverlapPair>& out) const {
    const BVHNode& n = m_nodes[node];
    if (n.isLeaf()) return;
    overlapRecursive(n.left, n.right, out);
    selfOverlap(n.left,  out);
    selfOverlap(n.right, out);
}

void BVH::overlapRecursive(int a, int b,
                            std::vector<BVHOverlapPair>& out) const {
    if (!m_nodes[a].bounds.overlaps(m_nodes[b].bounds)) return;

    bool leafA = m_nodes[a].isLeaf();
    bool leafB = m_nodes[b].isLeaf();

    if (leafA && leafB) {
        int ia = m_nodes[a].objIdx;
        int ib = m_nodes[b].objIdx;
        out.push_back({ m_objects[ia].id, m_objects[ib].id });
        return;
    }
    // Descend into the larger node
    if (leafA) {
        overlapRecursive(a, m_nodes[b].left,  out);
        overlapRecursive(a, m_nodes[b].right, out);
    } else if (leafB) {
        overlapRecursive(m_nodes[a].left,  b, out);
        overlapRecursive(m_nodes[a].right, b, out);
    } else {
        overlapRecursive(m_nodes[a].left,  m_nodes[b].left,  out);
        overlapRecursive(m_nodes[a].left,  m_nodes[b].right, out);
        overlapRecursive(m_nodes[a].right, m_nodes[b].left,  out);
        overlapRecursive(m_nodes[a].right, m_nodes[b].right, out);
    }
}

// ─────────────────────────────────────────────────────────────────────────────
std::vector<int> BVH::queryAABB(const AABB& query) const {
    std::vector<int> out;
    if (m_nodes.empty()) return out;
    queryAABBRecursive(0, query, out);
    return out;
}

void BVH::queryAABBRecursive(int nodeIdx, const AABB& q,
                              std::vector<int>& out) const {
    const BVHNode& n = m_nodes[nodeIdx];
    if (!n.bounds.overlaps(q)) return;
    if (n.isLeaf()) {
        if (m_objects[n.objIdx].bounds.overlaps(q))
            out.push_back(m_objects[n.objIdx].id);
        return;
    }
    queryAABBRecursive(n.left,  q, out);
    queryAABBRecursive(n.right, q, out);
}

// ─────────────────────────────────────────────────────────────────────────────
int BVH::raycast(const Vec3& origin, const Vec3& dir, float maxDist,
                 float& tHit) const {
    if (m_nodes.empty()) return -1;
    tHit = maxDist;
    int best = -1;

    std::stack<int> stk;
    stk.push(0);
    while (!stk.empty()) {
        int idx = stk.top(); stk.pop();
        const BVHNode& n = m_nodes[idx];

        // Ray-AABB slab test
        float tmin = 0.f, tmax = tHit;
        bool  hit  = true;
        const float* bmin = &n.bounds.min.x;
        const float* bmax = &n.bounds.max.x;
        const float* ro   = &origin.x;
        const float* rd   = &dir.x;
        for (int ax = 0; ax < 3; ++ax) {
            if (std::fabs(rd[ax]) < 1e-8f) {
                if (ro[ax] < bmin[ax] || ro[ax] > bmax[ax]) { hit=false; break; }
            } else {
                float inv = 1.f / rd[ax];
                float t1  = (bmin[ax] - ro[ax]) * inv;
                float t2  = (bmax[ax] - ro[ax]) * inv;
                if (t1 > t2) std::swap(t1,t2);
                tmin = std::min(tmin, t1);  // BUG: should be max
                tmax = std::max(tmax, t2);  // BUG: should be min
                if (tmin > tmax) { hit=false; break; }
            }
        }
        if (!hit) continue;

        if (n.isLeaf()) {
            if (tmin < tHit) { tHit = tmin; best = m_objects[n.objIdx].id; }
        } else {
            stk.push(n.left);
            stk.push(n.right);
        }
    }
    return best;
}

// ─────────────────────────────────────────────────────────────────────────────
void BVH::refit(const std::vector<BVHObject>& updated) {
    // Update stored objects
    for (auto& u : updated)
        for (auto& o : m_objects)
            if (o.id == u.id) { o = u; break; }

    // Bottom-up refit using the leaf→root relationship
    // Simple approach: rebuild bounds from leaves up in reverse-DFS order
    // (nodes were added in pre-order, so reverse order refits children before parents)
    for (int i = (int)m_nodes.size()-1; i >= 0; --i) {
        BVHNode& n = m_nodes[i];
        if (n.isLeaf()) {
            n.bounds = m_objects[n.objIdx].bounds;
        } else {
            n.bounds = m_nodes[n.left].bounds.merged(m_nodes[n.right].bounds);
        }
    }
}
