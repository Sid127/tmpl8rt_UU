#include "precomp.h"
#include "kdTree.h"

#include <unordered_map>

void KdTree::Build()
{
    // Reset statistics
    nodeCount = 0;
    leafCount = 0;
    maxDepth = 0;
    
    // From https://www.pbr-book.org/3ed-2018/Primitives_and_Intersection_Acceleration/Kd-Tree_Accelerator
    // log2(0) is -inf, which would be undefined behaviour when stored in maxAllowedDepth.
    maxAllowedDepth = tris.empty() ? 0 : static_cast<uint>(8 + 1.3 * std::log2(tris.size()));
    
    root = make_unique<KDNode>();
    
    root->trisIdx.resize(tris.size());
    for (uint i = 0; i < tris.size(); i++)
    {
        root->trisIdx[i] = i;
    }
    
    InitializeAABB(*root);
    
    vector<ClippedTriangle> clippedTriangles;
    vector<PlaneSweepEvent> events;
    events.reserve(root->trisIdx.size() * 2);
    FindEvents(*root, root->trisIdx, clippedTriangles, events);
    
    SortEvents(events);
    
    vector<EventSide> eventSide(tris.size(), Both);
    
    RecBuild(*root, clippedTriangles, events, eventSide);
}

void KdTree::Intersect(Ray& ray, TraceStats* stats) const
{
    if (!root)
        return;
    
    float tMin, tMax;
    if (IntersectAABB(ray, root->aabbMin, root->aabbMax, tMin, tMax) >= 1e30f)
    {
        if (stats)
            stats->traversalSteps++;
        return;
    }
    
    if (stats)
        stats->hitRoot = true;
    
    RecIntersect(ray, root, tMin, tMax, stats);
}

void KdTree::RecIntersect(Ray& ray, const unique_ptr<KDNode>& node, float tMin, float tMax, TraceStats* stats) const
{
    if (stats)
        stats->traversalSteps++;

    if (node->IsLeaf())
    {
        for (uint id : node->trisIdx)
        {
            if (stats)
                stats->intersectionTests++;
            
            IntersectTri(ray, tris[id], id);
        }
        
        return;
    }
    
    // Similar to how tMax and tMin is calculated - how far along the ray it hits the split plane.
    float tToSplit = (node->height - ray.O.cell[node->axis]) * ray.rD.cell[node->axis];
    
    // The ray started in front of the split plane, or starts on split plane and goes 'left'
    bool leftIsNear = ray.O.cell[node->axis] < node->height || (ray.O.cell[node->axis] == node->height && ray.D.cell[node->axis] <= 0);
    
    const unique_ptr<KDNode>& nearNode = leftIsNear ? node->left : node->right;
    const unique_ptr<KDNode>& farNode = leftIsNear ? node->right : node->left;
    
    // The ray has already exited the aabb before it hits the far node, 
    // or it started in the close node and travels away from the split plane
    if (tToSplit > tMax || tToSplit <= 0)
    {
        RecIntersect(ray, nearNode, tMin, tMax, stats);
    }
    else if (tToSplit < tMin) // The ray only intersects the right part
    {
        RecIntersect(ray, farNode, tMin, tMax, stats);
    }
    else
    {
        RecIntersect(ray, nearNode, tMin, tToSplit, stats);
        if (tToSplit < ray.t) // If something was hit, do not search in the far tree
            RecIntersect(ray, farNode, tToSplit, tMax, stats);
    }
}

bool KdTree::IsOccluded(const Ray& ray, TraceStats* stats) const
{
    if (!root)
        return false;
    
    float tMin, tMax;
    if (IntersectAABB(ray, root->aabbMin, root->aabbMax, tMin, tMax) >= 1e30f)
        return false;
    
    if (stats)
        stats->hitRoot = true;
    
    return RecOccluded(ray, root, tMin, tMax, stats);
}

bool KdTree::RecOccluded(const Ray& ray, const unique_ptr<KDNode>& node, float tMin, float tMax, TraceStats* stats) const
{
    if (stats)
        stats->traversalSteps++;
    
    if (node->IsLeaf())
    {
        for (uint id : node->trisIdx)
        {
            if (stats)
                stats->intersectionTests++;
            
            if (TriOccludes(ray, tris[id]))
                return true;
        }
        
        return false;
    }
    
    // Same near/far split logic as RecIntersect, but without closest-hit bookkeeping.
    float tToSplit = (node->height - ray.O.cell[node->axis]) * ray.rD.cell[node->axis];
    
    bool leftIsNear = ray.O.cell[node->axis] < node->height || (ray.O.cell[node->axis] == node->height && ray.D.cell[node->axis] <= 0);
    
    const unique_ptr<KDNode>& nearNode = leftIsNear ? node->left : node->right;
    const unique_ptr<KDNode>& farNode = leftIsNear ? node->right : node->left;
    
    if (tToSplit > tMax || tToSplit <= 0)
        return RecOccluded(ray, nearNode, tMin, tMax, stats);
    
    if (tToSplit < tMin)
        return RecOccluded(ray, farNode, tMin, tMax, stats);
    
    if (RecOccluded(ray, nearNode, tMin, tToSplit, stats))
        return true;
    
    // The far child can only occlude if the split plane lies before the closest hit so far.
    if (tToSplit < ray.t && RecOccluded(ray, farNode, tToSplit, tMax, stats))
        return true;
    
    return false;
}

void KdTree::RecBuild(KDNode& node, const vector<ClippedTriangle>& clippedTriangles,
                      const vector<PlaneSweepEvent>& events, vector<EventSide>& eventSide, uint depth)
{
    nodeCount++;
    maxDepth = max(maxDepth, depth);
    
    float splitCost;
    bool planarLeft;
    
    // We store the clipped triangles here such that we can reuse them to determine which triangles belong to which side later.
    const auto [axis, splitPos] = FindPlane(node, clippedTriangles, events, splitCost, planarLeft);
    
    if (Terminate(node, splitCost, depth))
    {
        leafCount++;

        return;
    }
    
    node.height = splitPos;
    node.axis = axis;
    
    node.left = make_unique<KDNode>();
    node.right = make_unique<KDNode>();

    UpdateNodeBounds(*node.left, node, { axis, splitPos }, true);
    UpdateNodeBounds(*node.right, node, { axis, splitPos }, false);
    
    vector<PlaneSweepEvent> leftEvents;
    vector<PlaneSweepEvent> rightEvents;
    
    for (uint triIdx : node.trisIdx)
        eventSide[triIdx] = Both;
    
    // All events that do not meet these conditions are discarded
    for (const PlaneSweepEvent& e : events)
    {
        if (e.type == End && e.axis == axis && e.height <= splitPos)
        {
            eventSide[e.triIdx] = Left;
        }
        else if (e.type == Start && e.axis == axis && e.height >= splitPos)
        {
            eventSide[e.triIdx] = Right;
        }
        else if (e.type == Planar && e.axis == axis)
        {
            if (e.height < splitPos || (e.height == splitPos && planarLeft))
            {
                eventSide[e.triIdx] = Left;
            }
            if (e.height > splitPos || (e.height == splitPos && !planarLeft))
            {
                eventSide[e.triIdx] = Right;
            }
        }
    }

    for (const PlaneSweepEvent& e : events)
    {
        if (eventSide[e.triIdx] == Left)
            leftEvents.push_back(e);
        else if (eventSide[e.triIdx] == Right)
            rightEvents.push_back(e);
    }
    
    vector<uint> triIdxBothSides;
    
    for (uint triIdx : node.trisIdx)
    {
        if (eventSide[triIdx] == Left || eventSide[triIdx] == Both)
            node.left->trisIdx.push_back(triIdx);
        
        if (eventSide[triIdx] == Right || eventSide[triIdx] == Both)
            node.right->trisIdx.push_back(triIdx);
        
        if (eventSide[triIdx] == Both)
            triIdxBothSides.push_back(triIdx);
    }
    
    vector<ClippedTriangle> leftClippedTriangles;
    vector<ClippedTriangle> rightClippedTriangles;
    
    vector<PlaneSweepEvent> newLeftEvents;
    vector<PlaneSweepEvent> newRightEvents;
    
    newLeftEvents.reserve(triIdxBothSides.size() * 2);
    newRightEvents.reserve(triIdxBothSides.size() * 2);
    
    FindEvents(*node.left, triIdxBothSides, leftClippedTriangles, newLeftEvents);
    FindEvents(*node.right, triIdxBothSides, rightClippedTriangles, newRightEvents);
    
    SortEvents(newLeftEvents);
    SortEvents(newRightEvents);
    
    vector<PlaneSweepEvent> mergedLeftEvents;
    vector<PlaneSweepEvent> mergedRightEvents;
    
    mergedLeftEvents.reserve(node.left->trisIdx.size() * 2);
    mergedRightEvents.reserve(node.right->trisIdx.size() * 2);
    
    MergeEvents(leftEvents, newLeftEvents, mergedLeftEvents);
    MergeEvents(rightEvents, newRightEvents, mergedRightEvents);
    
    // Clear the indices from memory, as we do not want to store all indices for every inner node.
    vector<uint>().swap(node.trisIdx);
    
    RecBuild(*node.left, leftClippedTriangles, mergedLeftEvents, eventSide, depth + 1);
    RecBuild(*node.right, rightClippedTriangles, mergedRightEvents, eventSide, depth + 1);
}

bool KdTree::Terminate(const KDNode& node, float minSplitCost, uint depth) const
{
    const float leafCost = KDTREE_INTERSECTION_COST * static_cast<float>(node.trisIdx.size());

    return minSplitCost > leafCost || depth >= maxAllowedDepth;
}

float KdTree::SAHCost(const KDNode& node, uint8_t axis, float position,
    size_t nLeft, size_t nRight, size_t nPlanar, bool& planarLeft)
{
    const float parentArea = Area(node.aabbMax, node.aabbMin);
    
    float3 leftMax = node.aabbMax;
    float3 rightMin = node.aabbMin;
    leftMax.cell[axis] = position;
    rightMin.cell[axis] = position;

    // The common factor of 2 in AABB surface area cancels in each ratio.
    const float pLeft = Area(leftMax, node.aabbMin) / parentArea;
    const float pRight = Area(node.aabbMax, rightMin) / parentArea;

    const float costPlanarLeft = KDTREE_TRAVERSAL_COST + KDTREE_INTERSECTION_COST *
        (pLeft * static_cast<float>(nLeft + nPlanar) +
         pRight * static_cast<float>(nRight));
    const float costPlanarRight = KDTREE_TRAVERSAL_COST + KDTREE_INTERSECTION_COST *
        (pLeft * static_cast<float>(nLeft) +
         pRight * static_cast<float>(nRight + nPlanar));

    planarLeft = costPlanarLeft <= costPlanarRight;
    return fminf(costPlanarLeft, costPlanarRight);
}

std::pair<uint8_t, float> KdTree::FindPlane(const KDNode& node, const vector<ClippedTriangle>& clippedTriangles,
    const vector<PlaneSweepEvent>& events, float& minSplitCost,bool& planarLeft) const
{
    // The best plane found till now.
    uint8_t bestAxis = 0;
    float bestPosition = 0.0f;
    planarLeft = true;
    float bestCost = FLT_MAX;
    
    // The amount of triangles in each category per axis:
    // n_l left of plane, n_p = planar at the plane, n_r = right of plane.
    size_t N_l[3];
    size_t N_p[3];
    size_t N_r[3];
    
    for (int8_t d = 0; d < 3; d++)
    {
        N_l[d] = 0;
        N_p[d] = 0;
        N_r[d] = node.trisIdx.size();
    }
    
    // perform the sweep
    for (size_t i = 0; i < events.size();)
    {
        const uint8_t planeAxis = events[i].axis;
        const float planeHeight = events[i].height;
        
        size_t p_start = 0, p_end = 0, p_planar = 0;
        while (i < events.size() && events[i].axis == planeAxis &&
            events[i].height == planeHeight && events[i].type == End)
        {
            p_end++;
            i++;
        }
        
        while (i < events.size() && events[i].axis == planeAxis &&
            events[i].height == planeHeight && events[i].type == Planar)
        {
            p_planar++;
            i++;
        }

        
        while (i < events.size() && events[i].axis == planeAxis &&
            events[i].height == planeHeight && events[i].type == Start)
        {
            p_start++;
            i++;
        }
        
        // End and planar events leave the right side at this plane.
        N_p[planeAxis] = p_planar;
        N_r[planeAxis] -= p_planar + p_end;
        
        bool candidatePlanarLeft;
        const float candidateCost = SAHCost(node, planeAxis, planeHeight, N_l[planeAxis],
            N_r[planeAxis], N_p[planeAxis], candidatePlanarLeft);

        if (candidateCost < bestCost)
        {
            bestCost = candidateCost;
            bestAxis = planeAxis;
            bestPosition = planeHeight;
            planarLeft = candidatePlanarLeft;
        }

        // Move the sweep past this plane for the next candidate.
        N_l[planeAxis] += p_start + p_planar;
    }

    minSplitCost = bestCost;
    return { bestAxis, bestPosition };
}

void KdTree::ClipTriangleToBox(const Tri& tri, const KDNode& box, ClippedTriangle& outPolygon)
{
    outPolygon.vertices[0] = tri.v0;
    outPolygon.vertices[1] = tri.v1;
    outPolygon.vertices[2] = tri.v2;
    outPolygon.count = 3;
    
    // We swap buffers around such that we do not have to allocate on the heap, which tanks performance.
    ClippedTriangle scratch;
    ClippedTriangle* current = &outPolygon;
    ClippedTriangle* next = &scratch;
    
    // Alternate buffers to avoid copying the fixed-size polygon after each plane.
    for (int axis = 0; axis < 3; ++axis)
    {
        ClipPolygonToPlane(*current, *next, axis, box.aabbMin.cell[axis], true);
        std::swap(current, next);
        
        if (current->count == 0)
        {
            outPolygon.count = 0;
            return;
        }

        ClipPolygonToPlane(*current, *next, axis, box.aabbMax.cell[axis], false);
        std::swap(current, next);
        
        if (current->count == 0)
        {
            outPolygon.count = 0;
            return;
        }
    }
}

void KdTree::ClipPolygonToPlane(const ClippedTriangle& input, ClippedTriangle& output,
    int planeAxis, float planeHeight, bool keepGreater)
{
    output.count = 0;
    if (input.count == 0) return;

    auto inside = [=](const float3& p)
    {
        return keepGreater ? p.cell[planeAxis] >= planeHeight
                           : p.cell[planeAxis] <= planeHeight;
    };

    auto append = [&](const float3& p)
    {
        assert(output.count < 9);
        output.vertices[output.count++] = p;
    };

    float3 prevVertex = input.vertices[input.count - 1];
    bool prevVertexInside = inside(prevVertex);

    for (size_t i = 0; i < input.count; ++i)
    {
        const float3& nextVertex = input.vertices[i];
        const bool nextVertexInside = inside(nextVertex);

        if (prevVertexInside != nextVertexInside)
        {
            const float t = (planeHeight - prevVertex.cell[planeAxis]) /
                (nextVertex.cell[planeAxis] - prevVertex.cell[planeAxis]);
            
            float3 intersection = prevVertex + (nextVertex - prevVertex) * t;
   
            intersection.cell[planeAxis] = planeHeight;
            append(intersection);
        }

        if (nextVertexInside) 
            append(nextVertex);

        prevVertex = nextVertex;
        prevVertexInside = nextVertexInside;
    }
}

void KdTree::FindEvents(const KDNode& node, const vector<uint>& trisIdx, vector<ClippedTriangle>& clippedTriangles, vector<PlaneSweepEvent>& events) const
{
    // This vector has the same indices as tris
    clippedTriangles.reserve(trisIdx.size());
    
    for (uint idx : trisIdx)
    {
        ClippedTriangle clipped;
        
        ClipTriangleToBox(tris[idx], node, clipped);
        
        clippedTriangles.push_back(clipped);
        
        // x = 0, y = 1, z = 2.
        for (uint8_t d = 0; d < 3; d++)
        {
            float max = -FLT_MAX;
            float min = FLT_MAX;
        
            // Determine if the polygon is planar to axis d
            for (size_t i = 0; i < clipped.count; ++i)
            {
                max = fmaxf(clipped.vertices[i].cell[d], max);
                min = fminf(clipped.vertices[i].cell[d], min);
            }
            
            if (clipped.count == 0)
                continue;
        
            // Planar event
            if (max - min <= 1e-6f)
            {
                events.push_back({ idx, min, Planar, d});
            }
            else
            {
                events.push_back({ idx, min, Start, d});
                events.push_back({ idx, max, End, d});
            }
        }
    }
}

void KdTree::SortEvents(vector<PlaneSweepEvent>& events)
{
    // Event priority is based on type if two events have the same height
    // If same height, by dimension
    // If same dimension, by type (defined per enum ordering)
    sort(events.begin(), events.end(),
         [](const PlaneSweepEvent& a, const PlaneSweepEvent& b)
         {
             if (a.height != b.height)
                 return a.height < b.height;

             if (a.axis != b.axis)
                 return a.axis < b.axis;
        
             return a.type < b.type;
         });
}

void KdTree::MergeEvents(const vector<PlaneSweepEvent>& eventsA, const vector<PlaneSweepEvent>& eventsB, vector<PlaneSweepEvent>& eventsMerged)
{
    merge(eventsA.begin(), eventsA.end(),
          eventsB.begin(), eventsB.end(),
          back_inserter(eventsMerged),
          [](const PlaneSweepEvent& a, const PlaneSweepEvent& b)
          {
              if (a.height != b.height)
                  return a.height < b.height;
                

              if (a.axis != b.axis)
                  return a.axis < b.axis;
        
              return a.type < b.type;
          });
}

void KdTree::InitializeAABB(KDNode& node) const
{
    node.aabbMin = float3( FLT_MAX );
    node.aabbMax = float3( -FLT_MAX );
    
    for (const uint i : node.trisIdx)
    {
        const Tri& t = tris[i];

        for (const float3& p : { t.v0, t.v1, t.v2 })
        {
            node.aabbMin = float3(
                fminf(node.aabbMin.x, p.x),
                fminf(node.aabbMin.y, p.y),
                fminf(node.aabbMin.z, p.z)
            );

            node.aabbMax = float3(
                fmaxf(node.aabbMax.x, p.x),
                fmaxf(node.aabbMax.y, p.y),
                fmaxf(node.aabbMax.z, p.z)
            );
        }
    }
}

void KdTree::UpdateNodeBounds(KDNode& node, const KDNode& parent,
    std::pair<uint8_t, float> plane, bool bIsLeftOfPlane) const
{
    const auto [axis, splitPos] = plane;
    
    node.aabbMin = parent.aabbMin;
    node.aabbMax = parent.aabbMax;

    // Clip the child to its side of the parent's split plane
    switch (axis)
    {
    case 0:
        if (bIsLeftOfPlane) 
            node.aabbMax.x = splitPos;
        else 
            node.aabbMin.x = splitPos;
        break;
    case 1:
        if (bIsLeftOfPlane) 
            node.aabbMax.y = splitPos;
        else 
            node.aabbMin.y = splitPos;
        break;
    case 2:
        if (bIsLeftOfPlane) 
            node.aabbMax.z = splitPos;
        else 
            node.aabbMin.z = splitPos;
        break;
    default:
        break;
    }
}
