#pragma once

class AccelerationStructure
{
public:
    virtual ~AccelerationStructure() = default;
    
    virtual void Build() = 0;
    virtual void Intersect(Ray& ray, TraceStats* stats = nullptr) const = 0;
    virtual bool IsOccluded( const Ray& ray, TraceStats* stats = nullptr ) const = 0;
    
    // flat normal of a triangle (index into the original, unsorted triangle array)
    float3 TriNormal( uint idx ) const
    {
        const Tri& t = tris[idx];
        return normalize( cross( t.v1 - t.v0, t.v2 - t.v0 ) );
    }
    
    vector<Tri> tris;
};
