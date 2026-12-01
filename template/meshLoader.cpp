#include "precomp.h"
#include "meshLoader.h"

bool meshLoader::LoadMesh( const char* file, float size, float3 position, vector<Tri>& tris)
{
    ifstream f( file );
    if (!f.is_open()) 
        return false;
    
    tris.clear();
    float v[9];
    while (true)
    {
        for (float& i : v)
            f >> i;
        
        if (!f) 
            break;
        
        if (v[0] > 900) 
            break; // sentinel
        
        Tri t;
        t.v0 = float3( v[0], v[1], v[2] );
        t.v1 = float3( v[3], v[4], v[5] );
        t.v2 = float3( v[6], v[7], v[8] );
        tris.push_back( t );
    }
    if (tris.empty()) 
        return false;
    
    // bounds of the raw mesh
    float3 bmin( 1e30f ), bmax( -1e30f );
    
    for (const Tri& t : tris) for (const float3& p : { t.v0, t.v1, t.v2 })
        bmin = float3( fminf( bmin.x, p.x ), fminf( bmin.y, p.y ), fminf( bmin.z, p.z ) ),
        bmax = float3( fmaxf( bmax.x, p.x ), fmaxf( bmax.y, p.y ), fmaxf( bmax.z, p.z ) );
    
    const float3 center = (bmin + bmax) * 0.5f, ext = bmax - bmin;
    const float s = size / fmaxf( ext.x, fmaxf( ext.y, ext.z ) );
    
    for (Tri& t : tris)
    {
        t.v0 = (t.v0 - center) * s + position;
        t.v1 = (t.v1 - center) * s + position;
        t.v2 = (t.v2 - center) * s + position;
        t.centroid = (t.v0 + t.v1 + t.v2) * (1.0f / 3.0f);
    }
    
    return true;
}