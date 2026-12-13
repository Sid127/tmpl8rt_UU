#pragma once

/**
 * A node in the KDTree.
 * It contains the AABB, its children, and
 * the id's of the triangles it contains (null for inner nodes after building).
 */
struct KDNode
{
    float3 aabbMax;
    float3 aabbMin;
    
    unique_ptr<KDNode> left;
    unique_ptr<KDNode> right;
    
    // Save the split plane here. This is cheaper than calculating it at runtime.
    uint8_t axis;
    float height;
    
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
    
    uint8_t axis;
};

// Clipping a triangle against six box planes adds at most one vertex per plane.
// A fixed buffer avoids heap allocations while generating split events.
struct ClippedTriangle
{
    float3 vertices[9];
    uint count = 0;
};

enum EventSide : uint8_t
{
    Left,
    Right,
    Both
};

// Values from https://doi.org/10.1109/RT.2006.280216
constexpr float KDTREE_TRAVERSAL_COST = 1.0f;
constexpr float KDTREE_INTERSECTION_COST = 1.5f;

/**
 * The building of the kd-tree is largely based on https://doi.org/10.1109/RT.2006.280216
 */
class KdTree : public AccelerationStructure
{
public:
    void Build() override;
    
    /** Based on the slides and https://www.pbr-book.org/3ed-2018/Primitives_and_Intersection_Acceleration/Kd-Tree_Accelerator
     *  We adapted the algorithm description and formulas to our own implementation.
     */
    void Intersect(Ray& ray, TraceStats* stats) const override;
    bool IsOccluded(const Ray& ray, TraceStats* stats) const override;

    /** Used only for build statistics */
    uint nodeCount;
    uint leafCount;
    uint maxDepth;
private:
    /** No nodes will be generated beyond this depth, and the current node at this depth will force all triangles in it together.*/
    uint maxAllowedDepth;
    
    void RecIntersect(Ray& ray, const unique_ptr<KDNode>& node, float tMin, float tMax, TraceStats* stats) const;
    
    /** Any-hit traversal for shadow rays; stops at the first occluder. */
    bool RecOccluded(const Ray& ray, const unique_ptr<KDNode>& node, float tMin, float tMax, TraceStats* stats) const;
    
    /** Is recursively called on partitions of the root's AABB to build the tree. */
    void RecBuild(KDNode& node, const vector<ClippedTriangle>& clippedTriangles,
        const vector<PlaneSweepEvent>& events, vector<EventSide>& eventSide, uint depth = 0);
    
    /** When this is true, a leaf is generated and no further subdivision is performed. */
    bool Terminate(const KDNode& node, float minSplitCost, uint depth) const;

    /** Evaluate SAH for a candidate plane, choosing which side receives planar triangles. */
    static float SAHCost(const KDNode& node, uint8_t axis, float position,
        size_t nLeft, size_t nRight, size_t nPlanar, bool& planarLeft);
    
    // Finds the best plane in a (axis, height) tuple using a plane sweep algorithm.
    std::pair<uint8_t, float> FindPlane(const KDNode& node, const vector<ClippedTriangle>& clippedTriangles,
        const vector<PlaneSweepEvent>& events, float& minSplitCost,bool& planarLeft) const;
    
    /** Clip a triangle such that it does not leave the aabb of box */
    static void ClipTriangleToBox(const Tri& tri, const KDNode& box, ClippedTriangle& outPolygon);
    
    /** Clip a polygon (originally triangle), such that it does not cross the plane. */
    static void ClipPolygonToPlane(const ClippedTriangle& input, ClippedTriangle& output, int planeAxis, float planeHeight, bool keepGreater);
    
    /** Plane sweep event management */
    void FindEvents(const KDNode& node, const vector<uint>& trisIdx, vector<ClippedTriangle>& clippedTriangles, vector<PlaneSweepEvent>& events) const;
    static void SortEvents(vector<PlaneSweepEvent>& events);
    static void MergeEvents(const vector<PlaneSweepEvent>& eventsA, const vector<PlaneSweepEvent>& eventsB, vector<PlaneSweepEvent>& eventsMerged);
    
    /** Initialize the AABB on the root of the tree, such that it encloses all triangles */
    void InitializeAABB(KDNode& node) const;
    
    /** Clip an AABB by the partition plane */
    void UpdateNodeBounds(KDNode& node, const KDNode& parent, std::pair<uint8_t, float> plane, bool bIsLeftOfPlane) const;
    
    unique_ptr<KDNode> root;
};
