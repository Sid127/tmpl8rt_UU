#pragma once

// -----------------------------------------------------------
// uniformGrid.h
// Uniform 3D grid acceleration structure (Assignment 1).
//
// The scene is enclosed in an axis-aligned box that is divided
// into a regular grid of cubic cells. Triangles are stored in
// every cell their bounding box overlaps (so large triangles
// appear in several cells; duplicates are removed at build time).
//
// Rays are traversed with a 3D DDA (Amanatides & Woo): starting
// from the point where the ray enters the grid box, we step from
// cell to cell, always crossing one grid plane at a time, and
// test the triangles stored in each cell. Traversal stops as soon
// as the next cell would be entered beyond the current hit
// distance (ray.t), which keeps the structure exact for closest
// hit and allows early-out for shadow rays.
//
// NOTE: like bvh.h this header is included *inside* namespace
// Tmpl8 and has no includes of its own.
//
// Instrumentation (per ray, optional via TraceStats*):
//  - traversalSteps    : number of grid cells visited
//  - intersectionTests : number of ray/triangle tests executed
// -----------------------------------------------------------

class UniformGrid : public AccelerationStructure
{
public:
	// -------------------------------------------------------
	// Build: bucket all triangles into the grid cells
	// -------------------------------------------------------
	void Build() override
	{
		const uint N = (uint)tris.size();
		if (N == 0)
			return;

		// global bounding box of the mesh
		float3 gmin( 1e30f ), gmax( -1e30f );
		for (uint i = 0; i < N; i++)
		{
			const Tri& t = tris[i];
			for (const float3& p : { t.v0, t.v1, t.v2 })
				gmin = float3( fminf( gmin.x, p.x ), fminf( gmin.y, p.y ), fminf( gmin.z, p.z ) ),
				gmax = float3( fmaxf( gmax.x, p.x ), fmaxf( gmax.y, p.y ), fmaxf( gmax.z, p.z ) );
		}
		// tiny padding so boundary-touching triangles land in a valid cell
		gmin -= float3( 1e-4f ), gmax += float3( 1e-4f );

		// one cubic cell size derived from the largest extent, so the
		// grid is never "stretched" along one axis
		const float3 e = gmax - gmin;
		const float maxExtent = fmaxf( e.x, fmaxf( e.y, e.z ) );
		const float cellSize = maxExtent / (float)resolution;

		gridMin = gmin;
		cell = float3( cellSize );
		invCell = float3( 1 / cellSize );
		res = int3(
			max( 1, (int)ceilf( e.x * invCell.x ) ),
			max( 1, (int)ceilf( e.y * invCell.y ) ),
			max( 1, (int)ceilf( e.z * invCell.z ) ) );

		// pass 1: count how many triangles each cell holds. a triangle is
		// counted in every cell its bounding box overlaps; since we walk a
		// plain AABB range, each (triangle, cell) pair is hit exactly once.
		const uint numCells = (uint)(res.x * res.y * res.z);
		counts.assign( numCells, 0 );
		for (uint i = 0; i < N; i++)
		{
			int3 c0, c1;
			TriCellRange( tris[i], c0, c1 );
			for (int z = c0.z; z <= c1.z; z++)
				for (int y = c0.y; y <= c1.y; y++)
					for (int x = c0.x; x <= c1.x; x++)
						counts[CellIndex( x, y, z )]++;
		}

		// prefix sum -> CSR offsets
		offsets.assign( numCells + 1, 0 );
		for (uint c = 0; c < numCells; c++)
			offsets[c + 1] = offsets[c] + counts[c];
		data.assign( offsets[numCells], 0 );

		// pass 2: fill the data buffer (each (triangle, cell) pair occurs
		// exactly once, so no deduplication is needed)
		cursor = offsets; // write cursor per cell
		for (uint i = 0; i < N; i++)
		{
			int3 c0, c1;
			TriCellRange( tris[i], c0, c1 );
			for (int z = c0.z; z <= c1.z; z++)
				for (int y = c0.y; y <= c1.y; y++)
					for (int x = c0.x; x <= c1.x; x++)
						data[cursor[CellIndex( x, y, z )]++] = i;
		}

		maxOccupancy = 0;
		for (uint c = 0; c < numCells; c++)
			maxOccupancy = max( maxOccupancy, counts[c] );
	}

	// -------------------------------------------------------
	// Traversal: closest hit. Updates ray.t / ray.objIdx on hit.
	// -------------------------------------------------------
	void Intersect( Ray& ray, TraceStats* stats = nullptr ) const override
	{
		if (res.x == 0)
			return;

		float tEnter, tExit;
		if (!ClipRayToGrid( ray, tEnter, tExit ) || tEnter > ray.t)
			return;
		
		if (stats)
			stats->hitRoot = true;

		// snap to the entry cell and initialise the DDA state
		int3 c = GridCell( ray.O + ray.D * tEnter );
		float tMax[3];   // t at which we cross the next grid plane per axis
		float tDelta[3]; // t distance between two consecutive planes
		int step[3];
		for (int a = 0; a < 3; a++)
		{
			const float d = ray.D.cell[a];
			if (d > 0)
			{
				tMax[a] = (gridMin.cell[a] + (c.cell[a] + 1) * cell.cell[a] - ray.O.cell[a]) / d;
				step[a] = 1;
			}
			else if (d < 0)
			{
				tMax[a] = (gridMin.cell[a] + c.cell[a] * cell.cell[a] - ray.O.cell[a]) / d;
				step[a] = -1;
			}
			else
			{
				tMax[a] = 1e30f; // ray never crosses planes on this axis
				step[a] = 0;
			}
			tDelta[a] = (d != 0) ? cell.cell[a] / fabsf( d ) : 1e30f;
		}

		while (true)
		{
			// test all triangles stored in the current cell
			const uint cIdx = CellIndex( c );
			if (stats)
				stats->traversalSteps++;
			for (uint k = offsets[cIdx]; k < offsets[cIdx + 1]; k++)
			{
				const uint idx = data[k];
				if (stats)
					stats->intersectionTests++;
				IntersectTri( ray, tris[idx], idx );
			}

			// step to the adjacent cell across the nearest grid plane
			int a = (tMax[0] <= tMax[1]) ? ((tMax[0] <= tMax[2]) ? 0 : 2)
				: ((tMax[1] <= tMax[2]) ? 1 : 2);
			if (tMax[a] > ray.t)
				break; // everything beyond the current hit is irrelevant
			c.cell[a] += step[a];
			tMax[a] += tDelta[a];
			if (c.cell[a] < 0 || c.cell[a] >= res.cell[a])
				break; // left the grid box
		}
	}

	// -------------------------------------------------------
	// Traversal: any hit (shadow rays). Early-outs on first hit.
	// -------------------------------------------------------
	bool IsOccluded( const Ray& ray, TraceStats* stats = nullptr ) const override
	{
		if (res.x == 0)
			return false;

		float tEnter, tExit;
		if (!ClipRayToGrid( ray, tEnter, tExit ) || tEnter > ray.t)
			return false;

		int3 c = GridCell( ray.O + ray.D * tEnter );
		float tMax[3], tDelta[3];
		int step[3];
		for (int a = 0; a < 3; a++)
		{
			const float d = ray.D.cell[a];
			if (d > 0)
			{
				tMax[a] = (gridMin.cell[a] + (c.cell[a] + 1) * cell.cell[a] - ray.O.cell[a]) / d;
				step[a] = 1;
			}
			else if (d < 0)
			{
				tMax[a] = (gridMin.cell[a] + c.cell[a] * cell.cell[a] - ray.O.cell[a]) / d;
				step[a] = -1;
			}
			else
			{
				tMax[a] = 1e30f, step[a] = 0;
			}
			tDelta[a] = (d != 0) ? cell.cell[a] / fabsf( d ) : 1e30f;
		}

		while (true)
		{
			const uint cIdx = CellIndex( c );
			if (stats)
				stats->traversalSteps++;
			for (uint k = offsets[cIdx]; k < offsets[cIdx + 1]; k++)
			{
				const uint idx = data[k];
				if (stats)
					stats->intersectionTests++;
				if (TriOccludes( ray, tris[idx] ))
					return true;
			}

			int a = (tMax[0] <= tMax[1]) ? ((tMax[0] <= tMax[2]) ? 0 : 2)
				: ((tMax[1] <= tMax[2]) ? 1 : 2);
			if (tMax[a] > ray.t)
				break;
			c.cell[a] += step[a];
			tMax[a] += tDelta[a];
			if (c.cell[a] < 0 || c.cell[a] >= res.cell[a])
				break;
		}
		return false;
	}

	// -------------------------------------------------------
	// Statistics about the grid itself (useful for the report)
	// -------------------------------------------------------
	uint CellCount() const { return (uint)(res.x * res.y * res.z); }
	uint TotalStored() const { return offsets.empty() ? 0 : offsets.back(); } // triangle copies (dupes across cells included)

	int3 res = { 0, 0, 0 };			// cells per axis (0 = not built)
	float cellSize() const { return cell.x; }

private:
	inline uint CellIndex( int x, int y, int z ) const
	{
		return (uint)((z * res.y + y) * res.x + x);
	}
	inline uint CellIndex( const int3& c ) const
	{
		return CellIndex( c.x, c.y, c.z );
	}

	// cell range [c0..c1] that the triangle's bounding box overlaps
	void TriCellRange( const Tri& t, int3& c0, int3& c1 ) const
	{
		float3 tmin( fminf( t.v0.x, fminf( t.v1.x, t.v2.x ) ),
			fminf( t.v0.y, fminf( t.v1.y, t.v2.y ) ),
			fminf( t.v0.z, fminf( t.v1.z, t.v2.z ) ) );
		float3 tmax( fmaxf( t.v0.x, fmaxf( t.v1.x, t.v2.x ) ),
			fmaxf( t.v0.y, fmaxf( t.v1.y, t.v2.y ) ),
			fmaxf( t.v0.z, fmaxf( t.v1.z, t.v2.z ) ) );
		for (int a = 0; a < 3; a++)
		{
			c0.cell[a] = max( 0, min( res.cell[a] - 1, (int)floorf( (tmin.cell[a] - gridMin.cell[a]) * invCell.cell[a] ) ) );
			c1.cell[a] = max( 0, min( res.cell[a] - 1, (int)floorf( (tmax.cell[a] - gridMin.cell[a]) * invCell.cell[a] ) ) );
		}
	}

	// slab test against the grid box; returns false if the ray misses
	bool ClipRayToGrid( const Ray& ray, float& tEnter, float& tExit ) const
	{
		const float3 gmax = gridMin + cell * float3( (float)res.x, (float)res.y, (float)res.z );
		tEnter = 0, tExit = 1e30f;
		for (int a = 0; a < 3; a++)
		{
			const float d = ray.D.cell[a];
			if (fabsf( d ) < 1e-8f)
			{
				if (ray.O.cell[a] < gridMin.cell[a] || ray.O.cell[a] > gmax.cell[a])
					return false; // parallel and outside: miss
				continue;
			}
			float t1 = (gridMin.cell[a] - ray.O.cell[a]) / d;
			float t2 = (gmax.cell[a] - ray.O.cell[a]) / d;
			if (t1 > t2) swap( t1, t2 );
			tEnter = fmaxf( tEnter, t1 );
			tExit = fminf( tExit, t2 );
			if (tEnter > tExit)
				return false;
		}
		return tEnter <= tExit;
	}

	int3 GridCell( const float3& p ) const
	{
		return int3(
			max( 0, min( res.x - 1, (int)floorf( (p.x - gridMin.x) * invCell.x ) ) ),
			max( 0, min( res.y - 1, (int)floorf( (p.y - gridMin.y) * invCell.y ) ) ),
			max( 0, min( res.z - 1, (int)floorf( (p.z - gridMin.z) * invCell.z ) ) ) );
	}

	float3 gridMin;		// corner of the grid box
	float3 cell;		// cubic cell size
	float3 invCell;		// 1 / cellSize

	vector<uint> counts;	// build scratch: triangles per cell
	vector<uint> offsets;	// CSR offsets: cell c holds data[offsets[c]..offsets[c+1])
	vector<uint> cursor;	// build scratch: write position per cell
	vector<uint> data;		// triangle indices, grouped per cell

public:
	uint resolution = 32;	// grid resolution along the largest axis
	uint maxOccupancy = 0;	// most triangles in one cell (build stat)
};