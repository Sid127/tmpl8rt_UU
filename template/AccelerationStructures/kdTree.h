#pragma once

struct KDNode
{
    float3 aabbMax;
    float3 aabbMin;
    
    unique_ptr<KDNode> left;
    unique_ptr<KDNode> right;
    
    // Contains nothing if KDNode is an inner node
    vector<uint> trisIdx;
    
    
    
    bool IsLeaf() const
    {
        return !left && !right;
    }
};


// Plane sweep event types, sorted by priority in the event queue.
enum PlaneSweepEventType : uint8_t
{
    End,
    Planar,
    Start
};

struct PlaneSweepEvent
{
    uint triIdx;
    
    // The heigh at which the event takes place
    float height;
    
    PlaneSweepEventType type;
};

// Clipping a triangle against six box planes adds at most one vertex per plane.
// A fixed buffer avoids heap allocations while generating split events.
struct ClippedPolygon
{
    float3 vertices[9];
    size_t count = 0;
};

struct IndexedClippedTriangle
{
    uint triIdx;
    ClippedPolygon polygon;
};

struct KdToDo 
{
    const KDNode* node;
    float tMin, tMax;
};

// From https://doi.org/10.1109/RT.2006.280216
constexpr float KDTREE_TRAVERSAL_COST = 1.0f;
constexpr float KDTREE_INTERSECTION_COST = 1.5f;

/**
 * The building of the kd-tree is largely based on https://doi.org/10.1109/RT.2006.280216
 */
class KdTree : public AccelerationStructure
{
public:
    void Build() override;
    void Intersect(Ray& ray, TraceStats* stats) const override;
    bool IsOccluded(const Ray& ray, TraceStats* stats) const override;
    
    uint nodeCount;
    uint leafCount;
    uint maxDepth;
    
    uint emptyLeaves;
    uint triangleRefCount;
private:
    uint maxAllowedDepth;
    
    void RecBuild(KDNode& node, uint depth = 0);
    
    bool Terminate(const KDNode& node, float minSplitCost, uint depth) const;

    /** Evaluate SAH for a candidate plane, choosing which side receives planar triangles. */
    static float EvaluateSplitCost(const KDNode& node, uint8_t axis, float position,
        size_t nLeft, size_t nRight, size_t nPlanar, bool& planarLeft);
    
    // Returns the best plane and writes min_p C_V(p) to minSplitCost.
    std::pair<uint8_t, float> FindPlane(const KDNode& node, float& minSplitCost,
        bool& planarLeft, vector<IndexedClippedTriangle>& clippedTriangles) const;
    
    /** Clip a triangle such that it does not leave the aabb of box */
    static void ClipTriangleToBox(const Tri& tri, const KDNode& box, ClippedPolygon& output);
    
    /** Clip a polygon (originally triangle), such that it does not cross the plane. */
    static void ClipPolygonToPlane(const ClippedPolygon& input, ClippedPolygon& output,
        int planeAxis, float planeHeight, bool keepGreater);
    
    void UpdateNodeBoundsOfRoot(KDNode& node) const;
    void UpdateNodeBounds(KDNode& node, const KDNode& parent, std::pair<uint8_t, float> plane, bool bIsLeftOfPlane) const;

    static bool GetSplit(const KDNode& node, int& axis, float& position);
    
    unique_ptr<KDNode> root;
};
