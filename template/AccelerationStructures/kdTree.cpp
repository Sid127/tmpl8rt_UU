#include "precomp.h"
#include "kdTree.h"

void KdTree::Build()
{
    // Reset statistics
    nodeCount = 0;
    leafCount = 0;
    maxDepth = 0;
    
    // From https://www.pbr-book.org/3ed-2018/Primitives_and_Intersection_Acceleration/Kd-Tree_Accelerator
    maxAllowedDepth = 8 + 1.3 * std::log2(tris.size());
    
    root = make_unique<KDNode>();
    
    root->trisIdx.resize(tris.size());
    for (uint i = 0; i < tris.size(); i++)
    {
        root->trisIdx[i] = i;
    }
    
    InitializeAABB(*root);
    
    RecBuild(*root);
}

// Largely based on https://www.pbr-book.org/3ed-2018/Primitives_and_Intersection_Acceleration/Kd-Tree_Accelerator
void KdTree::Intersect(Ray& ray, TraceStats* stats) const
{
    float tMin, tMax;
    
    // No intersection
    if (IntersectAABB(ray, root->aabbMin, root->aabbMax, tMin, tMax) >= 1e30f)
        return;
    
    constexpr int maxTodo = 64;
    KdToDo todo[maxTodo];
    int todoPos = 0;
    
    const KDNode* node = root.get();
    while (node != nullptr)
    {
        if (stats)
            stats->traversalSteps++;
        
        // We hit something in front of the aabb
        if (ray.t < tMin)
            break;
        
        if (!node->IsLeaf())
        {
            int axis;
            float height;
            GetSplit(*node, axis, height);
            
            float tPlane = (height - ray.O.cell[axis]) * ray.rD.cell[axis];
            
            const KDNode *frontChild, *backChild;
            
            bool belowFirst = (ray.O.cell[axis] < height) ||
                (ray.O.cell[axis] == height && ray.D.cell[axis] <= 0);
            
            if (belowFirst)
            {
                frontChild = node->left.get();
                backChild = node->right.get();
            }
            else
            {
                frontChild = node->right.get();
                backChild = node->left.get();
            }
            
            if (tPlane > tMax || tPlane <= 0)
                node = frontChild;
            else if (tPlane < tMin)
                node = backChild;
            else
            {
                todo[todoPos].node = backChild;
                todo[todoPos].tMin = tPlane;
                todo[todoPos].tMax = tMax;
                ++todoPos;
                
                node = frontChild;
                tMax = tPlane;
            }
        }
        else
        {
            for (size_t i = 0; i < node->trisIdx.size(); i++)
            {
                if (stats)
                    stats->intersectionTests++;
                
                const uint triIdx = node->trisIdx[i];
                
                IntersectTri(ray, tris[triIdx], triIdx);
            }
            
            if (todoPos > 0)
            {
                --todoPos;
                node = todo[todoPos].node;
                tMin = todo[todoPos].tMin;
                tMax = todo[todoPos].tMax;
            }
            else
                break;
        }
     }
 }

bool KdTree::IsOccluded(const Ray& ray, TraceStats* stats) const
{
    // TODO?: Not needed unless we want shading
    return false;
}

void KdTree::RecBuild(KDNode& node, uint depth)
{
    nodeCount++;
    maxDepth = max(maxDepth, depth);
    
    float splitCost;
    bool planarLeft;
    
    // We store the clipped triangles here such that we can reuse them to determine which triangles belong to which side later.
    vector<pair<uint, ClippedPolygon>> clippedTriangles;
    const auto [axis, splitPos] = FindPlane(node, splitCost, planarLeft, clippedTriangles);
    
    if (Terminate(node, splitCost, depth))
    {
        leafCount++;

        return;
    }
    
    node.left = make_unique<KDNode>();
    node.right = make_unique<KDNode>();

    UpdateNodeBounds(*node.left, node, { axis, splitPos }, true);
    UpdateNodeBounds(*node.right, node, { axis, splitPos }, false);

    // Reuse the polygons already clipped to this node to classify the children.
    for (const pair<uint, ClippedPolygon>& clipped : clippedTriangles)
    {
        float clippedMin = FLT_MAX;
        float clippedMax = -FLT_MAX;
        for (size_t i = 0; i < clipped.second.count; ++i)
        {
            const float coordinate = clipped.second.vertices[i].cell[axis];
            clippedMin = fminf(clippedMin, coordinate);
            clippedMax = fmaxf(clippedMax, coordinate);
        }

        const bool planarOnAxis = clippedMax - clippedMin <= 1e-6f;
        if (planarOnAxis && clippedMin == splitPos)
        {
            if (planarLeft) node.left->trisIdx.push_back(clipped.first);
            else node.right->trisIdx.push_back(clipped.first);
        }
        else
        {
            // A planar triangle at another coordinate belongs to that side;
            // only triangles planar exactly at this split use planarLeft.
            if (clippedMin < splitPos) node.left->trisIdx.push_back(clipped.first);
            if (clippedMax > splitPos) node.right->trisIdx.push_back(clipped.first);
        }
    }
    
    // Clear the indices from memory, as we do not want to store all indices for every inner node.
    vector<uint>().swap(node.trisIdx);
    
    RecBuild(*node.left, depth + 1);
    RecBuild(*node.right, depth + 1);
}


bool KdTree::Terminate(const KDNode& node, float minSplitCost, uint depth) const
{
    const float leafCost = KDTREE_INTERSECTION_COST * static_cast<float>(node.trisIdx.size());

    return minSplitCost > leafCost || depth >= maxAllowedDepth;
}

float KdTree::EvaluateSplitCost(const KDNode& node, uint8_t axis, float position,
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

std::pair<uint8_t, float> KdTree::FindPlane(const KDNode& node, float& minSplitCost,
    bool& planarLeft, vector<pair<uint, ClippedPolygon>>& clippedTriangles) const
{
    float bestCost = FLT_MAX;
    
    // The best plane found till now.
    uint8_t bestAxis = 0;
    float bestPosition = 0.0f;
    
    planarLeft = true;
    clippedTriangles.clear();
    
    clippedTriangles.reserve(node.trisIdx.size());
    for (const uint idx : node.trisIdx)
    {
        pair<uint, ClippedPolygon> clipped;
        clipped.first = idx;
        
        ClipTriangleToBox(tris[idx], node, clipped.second);
        
        if (clipped.second.count > 0)
            clippedTriangles.push_back(clipped);
    }

    vector<PlaneSweepEvent> events;
    events.reserve(2 * clippedTriangles.size());
    
    // x = 0, y = 1, z = 2.
    for (int d = 0; d < 3; d++)
    {
        events.clear();
        
        // Populate and sort the event queue from the cached clipped polygons.
        for (const pair<uint, ClippedPolygon>& clipped : clippedTriangles)
        {
            float max = -FLT_MAX;
            float min = FLT_MAX;
            
            for (size_t i = 0; i < clipped.second.count; ++i)
            {
                const float3& v = clipped.second.vertices[i];
                max = fmaxf(v.cell[d], max);
                min = fminf(v.cell[d], min);
            }
            
            // Planar event
            if (max - min <= 1e-6f)
            {
                events.push_back({ clipped.first, min, Planar });
            }
            else
            {
                events.push_back({ clipped.first, min, Start });
                events.push_back({ clipped.first, max, End });
            }
        }
        
        sort(events.begin(), events.end(),
            [](const PlaneSweepEvent& a, const PlaneSweepEvent& b)
        {
            if (a.height != b.height)
                return a.height < b.height;
                
            // Event priority is based on type if two events have the same height
            return a.type < b.type;
        });
        
        // perform the sweep
        
        // The amount of triangles in each category:
        // n_l left of plane, n_p = planar at the plane, n_r = right of plane.
        size_t n_l = 0, n_p = 0;
        
        // The event list only contains triangles whose clipped polygon is
        // nonempty, so initialize the sweep from that same set.
        size_t n_r = clippedTriangles.size();

        for (size_t i = 0; i < events.size(); )
        {
            // Count all events at this exact candidate position as one group.
            const float planeHeight = events[i].height;
            size_t p_s = 0, p_e = 0, p_planar = 0;
            while (i < events.size() && events[i].height == planeHeight)
            {
                switch (events[i].type)
                {
                case Start:  
                    ++p_s;
                    break;
                case End:
                    ++p_e;
                    break;
                case Planar:
                    ++p_planar;
                    break;
                }
                ++i;
            }

            // End and planar events leave the right side at this plane.
            n_p = p_planar;
            n_r -= p_planar + p_e;

            // Ignore planes on the voxel boundary; they cannot split its volume.
            if (planeHeight > node.aabbMin.cell[d] &&
                planeHeight < node.aabbMax.cell[d])
            {
                bool candidatePlanarLeft;
                const float candidateCost = EvaluateSplitCost(node,
                    static_cast<uint8_t>(d), planeHeight, n_l, n_r, n_p,
                    candidatePlanarLeft);

                if (candidateCost < bestCost)
                {
                    bestCost = candidateCost;
                    bestAxis = static_cast<uint8_t>(d);
                    bestPosition = planeHeight;
                    planarLeft = candidatePlanarLeft;
                }
            }

            // Move the sweep past this plane for the next candidate.
            n_l += p_s + p_planar;
        }
    }

    minSplitCost = bestCost;
    return { bestAxis, bestPosition };
}

void KdTree::ClipTriangleToBox(const Tri& tri, const KDNode& box, ClippedPolygon& outPolygon)
{
    outPolygon.vertices[0] = tri.v0;
    outPolygon.vertices[1] = tri.v1;
    outPolygon.vertices[2] = tri.v2;
    outPolygon.count = 3;
    
    // We swap buffers around such that we do not have to allocate on the heap, which tanks performance.
    ClippedPolygon scratch;
    ClippedPolygon* current = &outPolygon;
    ClippedPolygon* next = &scratch;
    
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

void KdTree::ClipPolygonToPlane(const ClippedPolygon& input, ClippedPolygon& output,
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

void KdTree::InitializeAABB(KDNode& node) const
{
    node.aabbMin = float3( 1e30f );
    node.aabbMax = float3( -1e30f );
    
    for (uint i : node.trisIdx)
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

    // A child's voxel bounds start as a copy of the parent's bounds.
    node.aabbMin = parent.aabbMin;
    node.aabbMax = parent.aabbMax;

    // Clip the child to its side of the parent's split plane
    switch (axis)
    {
    case 0:
        if (bIsLeftOfPlane) node.aabbMax.x = splitPos;
        else node.aabbMin.x = splitPos;
        break;
    case 1:
        if (bIsLeftOfPlane) node.aabbMax.y = splitPos;
        else node.aabbMin.y = splitPos;
        break;
    case 2:
        if (bIsLeftOfPlane) node.aabbMax.z = splitPos;
        else node.aabbMin.z = splitPos;
        break;
    default:
        break;
    }
}

bool KdTree::GetSplit(const KDNode& node, int& axis, float& position)
{
    if (!node.left || !node.right)
        return false;

    for (int i = 0; i < 3; ++i)
    {
        const float leftMax = node.left->aabbMax.cell[i];
        const float rightMin = node.right->aabbMin.cell[i];

        if (leftMax == rightMin &&
            (node.left->aabbMax.cell[i] != node.right->aabbMax.cell[i] ||
             node.left->aabbMin.cell[i] != node.right->aabbMin.cell[i]))
        {
            axis = i;
            position = leftMax;
            return true;
        }
    }

    return false;
}