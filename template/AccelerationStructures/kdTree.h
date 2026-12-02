#pragma once

struct KDNode
{
    float3 aabbMax;
    float3 aabbMin;
    
    unique_ptr<KDNode> left;
    unique_ptr<KDNode> right;
    
    // Contains nothing if KDNode is an inner node
    vector<uint> trisIdx;
    
    bool IsLeaf() const
    {
        return !left && !right;
    }
};

class KdTree : public AccelerationStructure
{
public:
    void Build() override;
    void Intersect(Ray& ray, TraceStats* stats) const override;
    bool IsOccluded(const Ray& ray, TraceStats* stats) const override;
    
private:
    void RecBuild(KDNode& node);
    
    bool Terminate(const KDNode& node);
    
    // axis + position
    std::pair<uint8_t, float> FindPlane(const KDNode& node); 
    
    void UpdateNodeBounds(KDNode& node) const;
    
    unique_ptr<KDNode> root;
};
