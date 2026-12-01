#include "precomp.h"

// -----------------------------------------------------------
// Initialize the renderer
// -----------------------------------------------------------
void Renderer::Init()
{
	// create fp32 rgb pixel buffer to render to
	accumulator = (float4*)MALLOC64( SCRWIDTH * SCRHEIGHT * 16 );
	memset( accumulator, 0, SCRWIDTH * SCRHEIGHT * 16 );
	// Assignment 1: load a triangle mesh (12,582 triangles) and build the BVH.
	// The mesh is rescaled to 1.4 units and placed in the middle of the room.
	if (!scene.bvh.LoadMesh( "../assets/unity.tri", 1.4f, float3( 0, -0.3f, 0.5f ) ))
		FatalError( "Could not load ../assets/unity.tri" );
	BuildBVH();
}

// -----------------------------------------------------------
// (Re)build the BVH using the currently selected split heuristic
// -----------------------------------------------------------
void Renderer::BuildBVH()
{
	Timer t;
	scene.bvh.Build( splitMode == 0 ? BVHSplit::Midpoint : BVHSplit::SAH );
	buildTimeMs = t.elapsed() * 1000;
	printf( "BVH (%s): %i tris, %u nodes, %u leaves, depth %u, SAH cost %.1f, built in %.1fms\n",
		splitMode == 0 ? "midpoint" : "SAH", (int)scene.bvh.tris.size(), scene.bvh.nodesUsed,
		scene.bvh.LeafCount(), scene.bvh.maxDepth, scene.bvh.SAHCost(), buildTimeMs );
}

// -----------------------------------------------------------
// Evaluate light transport
// -----------------------------------------------------------
float3 Renderer::Trace( Ray& ray )
{
	TraceStats stats; // per-ray instrumentation: BVH traversal steps and triangle tests
	scene.FindNearest( ray, &stats );
	// heatmap views (green = cheap, red = expensive), as in the lectures
	if (viewMode >= 2)
	{
		const float v = (viewMode == 2 ? stats.traversalSteps : stats.intersectionTests) / heatMax;
		const float s = v < 1 ? v : 1;
		return float3( s, 1 - s, 0 );
	}
	if (ray.objIdx == -1) return 0; // or a fancy sky color
	float3 I = ray.O + ray.t * ray.D;
	float3 N = scene.GetNormal( ray.objIdx, I, ray.D );
	float3 albedo = scene.GetAlbedo( ray.objIdx, I );
	/* visualize normal */ // return (N + 1) * 0.5f;
	/* visualize distance */ // return 0.1f * float3( ray.t, ray.t, ray.t );
	if (viewMode == 1) return (N + 1) * 0.5f; // normals
	/* visualize albedo */ return albedo;
}

// -----------------------------------------------------------
// Main application tick function - Executed once per frame
// -----------------------------------------------------------
void Renderer::Tick( float deltaTime )
{
	// animation
	if (animating) scene.SetTime( anim_time += deltaTime * 0.002f );
	// pixel loop
	Timer t;
	// lines are executed as OpenMP parallel tasks (disabled in DEBUG)
#pragma omp parallel for schedule(dynamic)
	for (int y = 0; y < SCRHEIGHT; y++)
	{
		// trace a primary ray for each pixel on the line
		for (int x = 0; x < SCRWIDTH; x++)
		{
			float4 pixel = float4( Trace( camera.GetPrimaryRay( (float)x, (float)y ) ), 0 );
			// translate accumulator contents to rgb32 pixels
			screen->pixels[x + y * SCRWIDTH] = RGBF32_to_RGB8( &pixel );
			accumulator[x + y * SCRWIDTH] = pixel;
		}
	}
	
	// performance report - running average - ms, MRays/s
	AnalayzePerformance(t);
	
	// handle user input
	camera.HandleInput( deltaTime );
}
// -----------------------------------------------------------
// Update user interface (imgui)
// -----------------------------------------------------------
void Renderer::UI()
{
	// animation toggle
	ImGui::Checkbox( "Animate scene", &animating );
	
	ImGui::Combo( "View", &viewMode, "Albedo\0Normals\0Traversal steps\0Intersection tests\0" );
	
	int accelerationStructureIndex = accelerationStructure;
	if (ImGui::Combo("Acceleration Structure", &accelerationStructureIndex, "BVH\0KD-Tree\0"))
	{
		accelerationStructure = static_cast<AccelerationStructureType>(accelerationStructureIndex);
		
		if (accelerationStructure == BVH)
		{
			BuildBVH();
		}
		else if (accelerationStructure == KdTree)
		{
			// Build it
		}
	}
	
	if (accelerationStructure == BVH)
	{
		if (ImGui::Combo( "BVH split", &splitMode, "Midpoint\0Binned SAH\0" ))
			BuildBVH();
		
		ImGui::Text( "BVH: %u nodes, %u leaves, depth %u", scene.bvh.nodesUsed, scene.bvh.LeafCount(), scene.bvh.maxDepth );
		ImGui::Text( "SAH cost: %.1f, build: %.1f ms", scene.bvh.SAHCost(), buildTimeMs );
	}
	else if (accelerationStructure == KdTree)
	{
		// Stuff
	}
	
	if (viewMode >= 2) 
		ImGui::SliderFloat( "Heatmap max", &heatMax, 1, 512 );
	
	/** Performance Analysis*/
	ImGui::Text( "%5.2f ms (%.1f fps) - %.1f Mrays/s", averageMS, fps, raysPerSecond / 1000 );
	
	// ray query on mouse
	Ray r = camera.GetPrimaryRay( (float)mousePos.x, (float)mousePos.y );
	scene.FindNearest( r );
	ImGui::Text( "Object id: %i", r.objIdx );
}

void Renderer::AnalayzePerformance(Timer t)
{
	averageMS = (1 - alpha) * averageMS + alpha * t.elapsed() * 1000;
	
	if (alpha > 0.05f) 
		alpha *= 0.5f;
	
	fps = 1000.0f / averageMS;
	raysPerSecond = (SCRWIDTH * SCRHEIGHT) / averageMS;
}