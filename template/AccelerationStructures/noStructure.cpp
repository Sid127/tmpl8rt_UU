#include "precomp.h"
#include "noStructure.h"

void NoStructure::Build()
{
}

void NoStructure::Intersect(Ray& ray, TraceStats* stats) const
{
    if (stats)
        stats->hitRoot = true;
    
    for (uint i = 0; i < tris.size(); i++)
    {
        if (stats)
            stats->intersectionTests++;
        IntersectTri(ray, tris[i], i);
    }
}

bool NoStructure::IsOccluded(const Ray& ray, TraceStats* stats) const
{
    for (Tri tri : tris)
    {
        if (stats)
            stats->intersectionTests++;
        
        if (TriOccludes(ray, tri)) 
            return true;
    }
    
    return false;
}
