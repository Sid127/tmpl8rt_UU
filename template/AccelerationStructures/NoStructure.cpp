#include "precomp.h"
#include "NoStructure.h"

void NoStructure::Build()
{
}

void NoStructure::Intersect(Ray& ray, TraceStats* stats) const
{
    for (uint i = 0; i < tris.size(); i++)
    {
        if (stats) 
            stats->intersectionTests++;
        IntersectTri(ray, tris[i], i);
    }
}

bool NoStructure::IsOccluded(const Ray& ray, TraceStats* stats) const
{
    for (uint i = 0; i < tris.size(); i++)
    {
        const uint idx = trisIdx[i];
        
        if (stats) 
            stats->intersectionTests++;
        
        if (TriOccludes(ray, tris[idx])) 
            return true;
    }
    
    return false;
}
