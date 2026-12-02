#pragma once

// object ids below this value are the template primitives (0..10)
#define TRI_OBJ_BASE 11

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
    
    // Moller-Trumbore
    static void IntersectTri(Ray& ray, const Tri& tri, const uint idx)
    {
        const float3 edge1 = tri.v1 - tri.v0, edge2 = tri.v2 - tri.v0;
        const float3 h = cross( ray.D, edge2 );
        const float a = dot( edge1, h );
        if (a > -0.00001f && a < 0.00001f) return; // ray parallel to triangle
        const float f = 1 / a;
        const float3 s = ray.O - tri.v0;
        const float u = f * dot( s, h );
        if (u < 0 || u > 1) return;
        const float3 q = cross( s, edge1 );
        const float v = f * dot( ray.D, q );
        if (v < 0 || u + v > 1) return;
        const float t = f * dot( edge2, q );
        if (t > 0.0001f && t < ray.t) ray.t = t, ray.objIdx = TRI_OBJ_BASE + (int)idx;
    }
    
    static bool TriOccludes( const Ray& ray, const Tri& tri )
    {
        const float3 edge1 = tri.v1 - tri.v0, edge2 = tri.v2 - tri.v0;
        const float3 h = cross( ray.D, edge2 );
        const float a = dot( edge1, h );
        if (a > -0.00001f && a < 0.00001f) return false;
        const float f = 1 / a;
        const float3 s = ray.O - tri.v0;
        const float u = f * dot( s, h );
        if (u < 0 || u > 1) return false;
        const float3 q = cross( s, edge1 );
        const float v = f * dot( ray.D, q );
        if (v < 0 || u + v > 1) return false;
        const float t = f * dot( edge2, q );
        return t > 0.0001f && t < ray.t;
    }
    
    static float Area(float3 aabbMax, float3 aabbMin)
    {
        const float3 e = aabbMax - aabbMin;
        return e.x * e.y + e.y * e.z + e.z * e.x;
    }
    
    vector<Tri> tris;
};
