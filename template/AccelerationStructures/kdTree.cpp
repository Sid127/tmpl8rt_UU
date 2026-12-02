#include "precomp.h"
#include "kdTree.h"

void KdTree::Build()
{
    root = make_unique<KDNode>();
    
    root->trisIdx.resize(tris.size());
    for (uint i = 0; i < tris.size(); i++)
    {
        root->trisIdx[i] = i;
    }
    
    UpdateNodeBounds(*root);
    
    RecBuild(*root);
}

void KdTree::RecBuild(KDNode& node)
{
    if (Terminate(node))
        return;
    
    auto [axis, splitPos] = FindPlane(node);
    
    node.left = make_unique<KDNode>();
    node.right = make_unique<KDNode>();
    
    // Clear the indices from memory, as we do not want to store all indices for every inner node.
    vector<uint>().swap(node.trisIdx);
    
    RecBuild(*node.left);
    RecBuild(*node.right);
}

bool KdTree::Terminate(const KDNode& node)
{
}

std::pair<uint8_t, float> KdTree::FindPlane(const KDNode& node)
{
}

void KdTree::UpdateNodeBounds(KDNode& node) const
{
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
}
