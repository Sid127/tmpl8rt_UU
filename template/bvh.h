#pragma once

// -----------------------------------------------------------
// bvh.h
// Triangle mesh + Bounding Volume Hierarchy for Assignment 1.
//
// NOTE: this header is included from scene.h, *inside*
// namespace Tmpl8 and right after the Ray class. It therefore
// has no includes and no namespace of its own.
//
// Instrumentation (per ray, optional via TraceStats*):
//  - traversalSteps    : number of BVH nodes visited (inner or leaf)
//  - intersectionTests : number of ray/triangle tests executed
// -----------------------------------------------------------

// per-ray counters; pass a pointer to Intersect / IsOccluded to collect them
struct TraceStats
{
	uint traversalSteps = 0;
	uint intersectionTests = 0;
};

// object ids below this value are the template primitives (0..10)
#define TRI_OBJ_BASE 11

struct Tri
{
	float3 v0, v1, v2;
	float3 centroid;
};

struct BVHNode
{
	float3 aabbMin; uint leftFirst; // inner node: index of left child (right = left + 1); leaf: first triIdx entry
	float3 aabbMax; uint triCount;  // 0 for inner nodes
	bool isLeaf() const { return triCount > 0; }
};

enum class BVHSplit { Midpoint, SAH };

class BVH
{
public:
	// -------------------------------------------------------
	// Mesh loading: Jacco Bikker's .tri format - 9 floats per line (3 vertices);
	// the file ends with a sentinel line containing 999 values, which we skip.
	// The mesh is recentered, uniformly scaled so that its largest extent equals
	// 'size', and then placed at 'position'.
	// -------------------------------------------------------
	bool LoadMesh( const char* file, float size, float3 position )
	{
		ifstream f( file );
		if (!f.is_open()) return false;
		tris.clear();
		float v[9];
		while (true)
		{
			for (int i = 0; i < 9; i++) f >> v[i];
			if (!f) break;
			if (v[0] > 900) break; // sentinel
			Tri t;
			t.v0 = float3( v[0], v[1], v[2] );
			t.v1 = float3( v[3], v[4], v[5] );
			t.v2 = float3( v[6], v[7], v[8] );
			tris.push_back( t );
		}
		if (tris.empty()) return false;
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

	// -------------------------------------------------------
	// Build
	// -------------------------------------------------------
	void Build( BVHSplit mode = BVHSplit::SAH )
	{
		splitMode = mode;
		const uint N = (uint)tris.size();
		triIdx.resize( N );
		for (uint i = 0; i < N; i++) triIdx[i] = i;
		nodes.assign( 2 * N, BVHNode() );
		nodesUsed = 1, maxDepth = 0;
		BVHNode& root = nodes[0];
		root.leftFirst = 0, root.triCount = N;
		UpdateNodeBounds( 0 );
		Subdivide( 0, 0 );
	}

	// -------------------------------------------------------
	// Traversal: closest hit. Updates ray.t / ray.objIdx on hit.
	// -------------------------------------------------------
	void Intersect( Ray& ray, TraceStats* stats = nullptr ) const
	{
		if (nodesUsed == 0) return;
		const BVHNode* node = &nodes[0], * stack[64];
		uint sp = 0;
		while (1)
		{
			if (stats) stats->traversalSteps++;
			if (node->isLeaf())
			{
				for (uint i = 0; i < node->triCount; i++)
				{
					const uint idx = triIdx[node->leftFirst + i];
					if (stats) stats->intersectionTests++;
					IntersectTri( ray, tris[idx], idx );
				}
				if (sp == 0) break; else node = stack[--sp];
				continue;
			}
			const BVHNode* child1 = &nodes[node->leftFirst];
			const BVHNode* child2 = &nodes[node->leftFirst + 1];
			float dist1 = IntersectAABB( ray, child1->aabbMin, child1->aabbMax );
			float dist2 = IntersectAABB( ray, child2->aabbMin, child2->aabbMax );
			if (dist1 > dist2) { swap( dist1, dist2 ); swap( child1, child2 ); }
			if (dist1 == 1e30f)
			{
				if (sp == 0) break; else node = stack[--sp];
			}
			else
			{
				node = child1;
				if (dist2 != 1e30f) stack[sp++] = child2;
			}
		}
	}

	// -------------------------------------------------------
	// Traversal: any hit (shadow rays). Early-outs on first hit.
	// -------------------------------------------------------
	bool IsOccluded( const Ray& ray, TraceStats* stats = nullptr ) const
	{
		if (nodesUsed == 0) return false;
		const BVHNode* node = &nodes[0], * stack[64];
		uint sp = 0;
		while (1)
		{
			if (stats) stats->traversalSteps++;
			if (node->isLeaf())
			{
				for (uint i = 0; i < node->triCount; i++)
				{
					const uint idx = triIdx[node->leftFirst + i];
					if (stats) stats->intersectionTests++;
					if (TriOccludes( ray, tris[idx] )) return true;
				}
				if (sp == 0) break; else node = stack[--sp];
				continue;
			}
			const BVHNode* child1 = &nodes[node->leftFirst];
			const BVHNode* child2 = &nodes[node->leftFirst + 1];
			float dist1 = IntersectAABB( ray, child1->aabbMin, child1->aabbMax );
			float dist2 = IntersectAABB( ray, child2->aabbMin, child2->aabbMax );
			if (dist1 > dist2) { swap( dist1, dist2 ); swap( child1, child2 ); }
			if (dist1 == 1e30f)
			{
				if (sp == 0) break; else node = stack[--sp];
			}
			else
			{
				node = child1;
				if (dist2 != 1e30f) stack[sp++] = child2;
			}
		}
		return false;
	}

	// flat normal of a triangle (index into the original, unsorted triangle array)
	float3 TriNormal( uint idx ) const
	{
		const Tri& t = tris[idx];
		return normalize( cross( t.v1 - t.v0, t.v2 - t.v0 ) );
	}

	// -------------------------------------------------------
	// Statistics about the tree itself (useful for the report)
	// -------------------------------------------------------
	uint LeafCount() const { uint c = 0; for (uint i = 0; i < nodesUsed; i++) if (nodes[i].isLeaf()) c++; return c; }
	// expected traversal cost in the SAH sense (traversal cost 1 per inner node, 1 per triangle test),
	// normalized by the root area. Lower is better; handy for comparing build heuristics in the report.
	float SAHCost() const
	{
		if (!nodesUsed) return 0;
		float cost = 0;
		for (uint i = 0; i < nodesUsed; i++)
			cost += Area( nodes[i] ) * (nodes[i].isLeaf() ? (float)nodes[i].triCount : 1.0f);
		return cost / Area( nodes[0] );
	}

	vector<Tri> tris;
	vector<uint> triIdx;
	vector<BVHNode> nodes;
	uint nodesUsed = 0, maxDepth = 0;
	BVHSplit splitMode = BVHSplit::SAH;

private:
	static float Area( const BVHNode& n )
	{
		const float3 e = n.aabbMax - n.aabbMin;
		return e.x * e.y + e.y * e.z + e.z * e.x;
	}

	// ray/AABB slab test; returns entry distance, or 1e30f on a miss
	static float IntersectAABB( const Ray& ray, const float3& bmin, const float3& bmax )
	{
		const float tx1 = (bmin.x - ray.O.x) * ray.rD.x, tx2 = (bmax.x - ray.O.x) * ray.rD.x;
		float tmin = fminf( tx1, tx2 ), tmax = fmaxf( tx1, tx2 );
		const float ty1 = (bmin.y - ray.O.y) * ray.rD.y, ty2 = (bmax.y - ray.O.y) * ray.rD.y;
		tmin = fmaxf( tmin, fminf( ty1, ty2 ) ), tmax = fminf( tmax, fmaxf( ty1, ty2 ) );
		const float tz1 = (bmin.z - ray.O.z) * ray.rD.z, tz2 = (bmax.z - ray.O.z) * ray.rD.z;
		tmin = fmaxf( tmin, fminf( tz1, tz2 ) ), tmax = fminf( tmax, fmaxf( tz1, tz2 ) );
		if (tmax >= tmin && tmin < ray.t && tmax > 0) return tmin; else return 1e30f;
	}

	// Moller-Trumbore
	static void IntersectTri( Ray& ray, const Tri& tri, const uint idx )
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

	void UpdateNodeBounds( uint nodeIdx )
	{
		BVHNode& node = nodes[nodeIdx];
		node.aabbMin = float3( 1e30f ), node.aabbMax = float3( -1e30f );
		for (uint i = 0; i < node.triCount; i++)
		{
			const Tri& t = tris[triIdx[node.leftFirst + i]];
			for (const float3& p : { t.v0, t.v1, t.v2 })
				node.aabbMin = float3( fminf( node.aabbMin.x, p.x ), fminf( node.aabbMin.y, p.y ), fminf( node.aabbMin.z, p.z ) ),
				node.aabbMax = float3( fmaxf( node.aabbMax.x, p.x ), fmaxf( node.aabbMax.y, p.y ), fmaxf( node.aabbMax.z, p.z ) );
		}
	}

	// finds the best split plane using binned SAH; returns its cost
	float FindBestSplitPlane( const BVHNode& node, int& axis, float& splitPos ) const
	{
		constexpr int BINS = 16;
		float bestCost = 1e30f;
		for (int a = 0; a < 3; a++)
		{
			float bmin = 1e30f, bmax = -1e30f;
			for (uint i = 0; i < node.triCount; i++)
			{
				const float c = tris[triIdx[node.leftFirst + i]].centroid.cell[a];
				bmin = fminf( bmin, c ), bmax = fmaxf( bmax, c );
			}
			if (bmax == bmin) continue;
			struct Bin { float3 mn = float3( 1e30f ), mx = float3( -1e30f ); uint count = 0; } bin[BINS];
			const float scale = BINS / (bmax - bmin);
			for (uint i = 0; i < node.triCount; i++)
			{
				const Tri& t = tris[triIdx[node.leftFirst + i]];
				const int b = min( BINS - 1, (int)((t.centroid.cell[a] - bmin) * scale) );
				bin[b].count++;
				for (const float3& p : { t.v0, t.v1, t.v2 })
					bin[b].mn = float3( fminf( bin[b].mn.x, p.x ), fminf( bin[b].mn.y, p.y ), fminf( bin[b].mn.z, p.z ) ),
					bin[b].mx = float3( fmaxf( bin[b].mx.x, p.x ), fmaxf( bin[b].mx.y, p.y ), fmaxf( bin[b].mx.z, p.z ) );
			}
			// sweep from both sides to get area/count of every candidate split
			float areaL[BINS - 1], areaR[BINS - 1];
			uint cntL[BINS - 1], cntR[BINS - 1];
			float3 lmn( 1e30f ), lmx( -1e30f ), rmn( 1e30f ), rmx( -1e30f );
			uint lsum = 0, rsum = 0;
			for (int i = 0; i < BINS - 1; i++)
			{
				lsum += bin[i].count, cntL[i] = lsum;
				lmn = float3( fminf( lmn.x, bin[i].mn.x ), fminf( lmn.y, bin[i].mn.y ), fminf( lmn.z, bin[i].mn.z ) );
				lmx = float3( fmaxf( lmx.x, bin[i].mx.x ), fmaxf( lmx.y, bin[i].mx.y ), fmaxf( lmx.z, bin[i].mx.z ) );
				float3 e = lmx - lmn; areaL[i] = lsum ? e.x * e.y + e.y * e.z + e.z * e.x : 0;
				const int j = BINS - 1 - i;
				rsum += bin[j].count, cntR[BINS - 2 - i] = rsum;
				rmn = float3( fminf( rmn.x, bin[j].mn.x ), fminf( rmn.y, bin[j].mn.y ), fminf( rmn.z, bin[j].mn.z ) );
				rmx = float3( fmaxf( rmx.x, bin[j].mx.x ), fmaxf( rmx.y, bin[j].mx.y ), fmaxf( rmx.z, bin[j].mx.z ) );
				e = rmx - rmn; areaR[BINS - 2 - i] = rsum ? e.x * e.y + e.y * e.z + e.z * e.x : 0;
			}
			for (int i = 0; i < BINS - 1; i++)
			{
				if (cntL[i] == 0 || cntR[i] == 0) continue;
				const float cost = cntL[i] * areaL[i] + cntR[i] * areaR[i];
				if (cost < bestCost) bestCost = cost, axis = a, splitPos = bmin + (i + 1) / scale;
			}
		}
		return bestCost;
	}

	void Subdivide( uint nodeIdx, uint depth )
	{
		maxDepth = max( maxDepth, depth );
		BVHNode& node = nodes[nodeIdx];
		int axis = 0;
		float splitPos = 0;
		if (splitMode == BVHSplit::SAH)
		{
			const float splitCost = FindBestSplitPlane( node, axis, splitPos );
			const float noSplitCost = (float)node.triCount * Area( node );
			if (splitCost >= noSplitCost) return; // not worth splitting: leaf
		}
		else
		{
			if (node.triCount <= 2) return;
			const float3 e = node.aabbMax - node.aabbMin;
			axis = 0;
			if (e.y > e.x) axis = 1;
			if (e.z > e.cell[axis]) axis = 2;
			splitPos = node.aabbMin.cell[axis] + e.cell[axis] * 0.5f;
		}
		// in-place partition of the triangle indices around the split plane
		int i = node.leftFirst, j = i + node.triCount - 1;
		while (i <= j)
		{
			if (tris[triIdx[i]].centroid.cell[axis] < splitPos) i++;
			else swap( triIdx[i], triIdx[j--] );
		}
		const uint leftCount = i - node.leftFirst;
		if (leftCount == 0 || leftCount == node.triCount) return; // degenerate: leaf
		// create children
		const uint leftChildIdx = nodesUsed++, rightChildIdx = nodesUsed++;
		nodes[leftChildIdx].leftFirst = node.leftFirst, nodes[leftChildIdx].triCount = leftCount;
		nodes[rightChildIdx].leftFirst = i, nodes[rightChildIdx].triCount = node.triCount - leftCount;
		node.leftFirst = leftChildIdx, node.triCount = 0;
		UpdateNodeBounds( leftChildIdx );
		UpdateNodeBounds( rightChildIdx );
		Subdivide( leftChildIdx, depth + 1 );
		Subdivide( rightChildIdx, depth + 1 );
	}
};
