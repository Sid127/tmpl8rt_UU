#pragma once


/** Used as a test basis */
class NoStructure : public AccelerationStructure
{
public:
    void Build() override;
    void Intersect(Ray& ray, TraceStats* stats) const override;
    bool IsOccluded(const Ray& ray, TraceStats* stats) const override;
};
