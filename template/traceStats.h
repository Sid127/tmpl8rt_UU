#pragma once

namespace Tmpl8
{
    // per-ray counters; pass a pointer to Intersect / IsOccluded to collect them
    struct TraceStats
    {
    public:
        uint traversalSteps = 0;
        uint intersectionTests = 0;
        
        // Whether the ray hit the root of the acceleration structure
        bool hitRoot = false;
    };
}
