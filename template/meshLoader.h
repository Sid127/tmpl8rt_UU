#pragma once

namespace Tmpl8
{
    class meshLoader
    {
    public:
        // -------------------------------------------------------
        // Mesh loading: Jacco Bikker's .tri format - 9 floats per line (3 vertices);
        // the file ends with a sentinel line containing 999 values, which we skip.
        // The mesh is recentered, uniformly scaled so that its largest extent equals
        // 'size', rotated by Euler angles (degrees) in X, Y, Z order, and then
        // placed at 'position'.
        // -------------------------------------------------------
        static bool LoadMesh( const char* file, float size, float3 position, float3 rotation, vector<Tri>& tris);
        
    private:
        static void TransformVertex(float3& vertex, float scale, const float3& rotation, const float3& center, const float3& position);
    };
}
