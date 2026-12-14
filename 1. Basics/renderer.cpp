#include "precomp.h"
#include <omp.h>

#include "meshLoader.h"

#include "AccelerationStructures/bvh.h"
#include "AccelerationStructures/kdTree.h"
#include "AccelerationStructures/uniformGrid.h"
#include "AccelerationStructures/noStructure.h"

// -----------------------------------------------------------
// Initialize the renderer
// -----------------------------------------------------------
void Renderer::Init()
{
	// create fp32 rgb pixel buffer to render to
	accumulator = (float4*)MALLOC64( SCRWIDTH * SCRHEIGHT * 16 );
	memset( accumulator, 0, SCRWIDTH * SCRHEIGHT * 16 );
	
	InitializeAccelerationStructure();
	
	if (!meshLoader::LoadMesh( "../assets/unity.tri", 1.3f, float3( 0, -0.3f, 0.5f ), float3(0.f, 0.f, 0.f ), scene.accelerationStructure->tris))
		FatalError( "Could not load ../assets/unity.tri" );
	
	BuildAccelerationStructure();
}


void Renderer::InitializeAccelerationStructure()
{
	vector<Tri> tris;
	
	// Swap acceleration structures
	if (scene.accelerationStructure)
	{
		tris = std::move(scene.accelerationStructure->tris);
		
		delete scene.accelerationStructure;
	}
	
	if (accelerationStructureType == Bvh)
	{
		BVH* bvh = new BVH();
		bvh->tris = std::move(tris);
		bvh->splitMode = splitMode == 0 ? BVHSplit::Midpoint : BVHSplit::SAH;
		scene.accelerationStructure = bvh;
	}
	else if (accelerationStructureType == KDTree)
	{
		KdTree* kdTree = new ::KdTree();
		kdTree->tris = std::move(tris);
		scene.accelerationStructure = kdTree;
	}
	else if (accelerationStructureType == UniformGrid)
	{
		::UniformGrid* grid = new ::UniformGrid();
		grid->tris = std::move(tris);
		grid->resolution = gridResolution;
		scene.accelerationStructure = grid;
	}
	else // No acceleration structure
	{
		NoStructure* noStructure = new NoStructure();
		noStructure->tris = std::move(tris);
		scene.accelerationStructure = noStructure;
	}
}

// -----------------------------------------------------------
// (Re)build the BVH using the currently selected split heuristic
// -----------------------------------------------------------
void Renderer::ResetExtremes()
{
	minTraversals = (uint)-1, maxTraversals = 0;
	minIntersections = (uint)-1, maxIntersections = 0;
}

void Renderer::BuildAccelerationStructure()
{
	Timer t;
	
	// new structure = new statistics; start the extremes fresh
	ResetExtremes();
	
	scene.accelerationStructure->Build();
	
	buildTimeMs = t.elapsed() * 1000;
}

// -----------------------------------------------------------
// Evaluate light transport
// -----------------------------------------------------------
float3 Renderer::Trace( Ray& ray, TraceStats& stats ) const
{
	scene.FindNearest( ray, &stats );
	// heatmap views (green = cheap, red = expensive), as in the lectures
	if (viewMode >= 2)
	{
		const float v = (viewMode == 2 ? stats.traversalSteps : stats.intersectionTests) / heatMax;
		const float s = v < 1 ? v : 1;
		return float3( s, 1 - s, 0 );
	}
	
	if (ray.objIdx == -1)
		return 0; // or a fancy sky color
	
	float3 I = ray.O + ray.t * ray.D;
	float3 N = scene.GetNormal( ray.objIdx, I, ray.D );
	float3 albedo = scene.GetAlbedo( ray.objIdx, I );
	/* visualize normal */ // return (N + 1) * 0.5f;
	
	/* visualize distance */ // return 0.1f * float3( ray.t, ray.t, ray.t );
	if (viewMode == 1) 
		return (N + 1) * 0.5f;
	
	/* visualize albedo */ 
	return albedo;
}

void Renderer::InitializeRecording()
{
	printf("Starting recording for %.1f seconds ..\n", recordTime);
	recordingTimerActive = true;
	recordingTimer.reset();
	
	totalFrameTimeElapsed = 0;
	totalFrames = 0;
	totalIntersections = 0;
	totalTraversals = 0;
	totalRaysHitRoot = 0;
	// NOTE: min/max extremes are tracked continuously since startup and
	// are deliberately NOT reset here (they are shown at all times).
}

void Renderer::ReportRecording() const
{
	double averageMs = totalFrameTimeElapsed / static_cast<double>(totalFrames);
	double averageIntersectionsPerPixel = static_cast<double>(totalIntersections) / totalRaysHitRoot;
	double averageTraversalsPerPixel = static_cast<double>(totalTraversals) / totalRaysHitRoot;
	
	printf("\n--- Acceleration Structure Statistics ---\n");
	printf("Used acceleration structure enum value: %i\n", accelerationStructureType);
	printf("Average frame time: %.3f ms\n", averageMs);
	printf("Intersections per ray that hit acceleration structure: %.3f\n", averageIntersectionsPerPixel);
	printf("Traversal steps per that hit acceleration structure: %.3f\n", averageTraversalsPerPixel);
	if (totalRaysHitRoot)
	{
		printf("Min / max traversal steps per ray: %u / %u\n", minTraversals, maxTraversals);
		printf("Min / max intersection tests per ray: %u / %u\n", minIntersections, maxIntersections);
	}
	printf("-----------------------------------------\n");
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
	
	totalFrames++;
	
	// Temp variables
	uint64_t intersections = 0, traversals = 0;

	uint rayCountHitRoot = 0;
	const int threadCount = omp_get_max_threads();
	vector<uint> threadMinTrav( threadCount, (uint)-1 ), threadMaxTrav( threadCount, 0 );
	vector<uint> threadMinInt( threadCount, (uint)-1 ), threadMaxInt( threadCount, 0 );
	
	// lines are executed as OpenMP parallel tasks (disabled in DEBUG)
#pragma omp parallel for schedule(dynamic) reduction(+:intersections, traversals, rayCountHitRoot)
	for (int y = 0; y < SCRHEIGHT; y++)
	{
		const int threadIdx = omp_get_thread_num();
		// trace a primary ray for each pixel on the line
		for (int x = 0; x < SCRWIDTH; x++)
		{
			// Trace() takes a non-const reference (it mutates the ray),
			// so the primary ray needs to be an lvalue
			const Ray primaryRay = camera.GetPrimaryRay( (float)x, (float)y );
			Ray ray = primaryRay;
			
			TraceStats stats;
			float4 pixel = float4( Trace( ray, stats ), 0 );
			
			intersections += stats.intersectionTests;
			traversals += stats.traversalSteps;
			
			if (stats.hitRoot)
			{
				rayCountHitRoot++;
				if (stats.traversalSteps < threadMinTrav[threadIdx]) threadMinTrav[threadIdx] = stats.traversalSteps;
				if (stats.traversalSteps > threadMaxTrav[threadIdx]) threadMaxTrav[threadIdx] = stats.traversalSteps;
				if (stats.intersectionTests < threadMinInt[threadIdx]) threadMinInt[threadIdx] = stats.intersectionTests;
				if (stats.intersectionTests > threadMaxInt[threadIdx]) threadMaxInt[threadIdx] = stats.intersectionTests;
			}
			
			// translate accumulator contents to rgb32 pixels
			screen->pixels[x + y * SCRWIDTH] = RGBF32_to_RGB8( &pixel );
			accumulator[x + y * SCRWIDTH] = pixel;
		}
	}
	uint fMinTrav = (uint)-1, fMaxTrav = 0, fMinInt = (uint)-1, fMaxInt = 0;
	for ( int threadIdx = 0; threadIdx < threadCount; threadIdx++ )
	{
		fMinTrav = min( fMinTrav, threadMinTrav[threadIdx] );
		fMaxTrav = max( fMaxTrav, threadMaxTrav[threadIdx] );
		fMinInt = min( fMinInt, threadMinInt[threadIdx] );
		fMaxInt = max( fMaxInt, threadMaxInt[threadIdx] );
	}
	
	totalFrameTimeElapsed += t.elapsed() * 1000.f;
	totalIntersections += intersections;
	totalTraversals += traversals;
	totalRaysHitRoot += rayCountHitRoot;
	
	// keep running min/max extremes (always on, independent of recording)
	if (rayCountHitRoot)
	{
		if (fMinTrav < minTraversals) minTraversals = fMinTrav;
		if (fMaxTrav > maxTraversals) maxTraversals = fMaxTrav;
		if (fMinInt < minIntersections) minIntersections = fMinInt;
		if (fMaxInt > maxIntersections) maxIntersections = fMaxInt;
	}
	
	// performance report - running average - ms, MRays/s
	AnalyzeRealTimePerformance(t);
	
	if (recordingTimer.elapsed() > recordTime && recordingTimerActive)
	{
		recordingTimerActive = false;
		ReportRecording();
	}
	
	// handle user input
	camera.HandleInput( deltaTime );
}

// -----------------------------------------------------------
// Load the mesh for the given MeshType into the current acceleration
// structure (shared by the UI and the automated benchmark)
// -----------------------------------------------------------
void Renderer::LoadMeshFor( int type )
{
	const char* meshPath;
	float scale = 1.f;
	float3 rotation = float3(0);
	float3 position = float3( 0, -0.3f, 0.5f );
		
	if (static_cast<MeshType>(type) == Robot)
	{
		scale = 1.3f;
		meshPath = "../assets/unity.tri";
	}
	else if (static_cast<MeshType>(type) == Dinosaur)
	{
		scale = 2.f;
		rotation.z = 110.f;
		meshPath = "../assets/Triceratops.tri";
	}
	else // Kitchen
	{
		scale = 3.f;
		position.x = 0.65f;
		position.z = -0.4f;
		position.y = 0.1f;
		rotation.y = 90.f;
		meshPath = "../assets/kitchen.tri";
	}
		
	if (!meshLoader::LoadMesh( meshPath, scale, position, rotation, scene.accelerationStructure->tris))
		FatalError((std::string("Could not load ") + meshPath).c_str());
}

void Renderer::MeshUI()
{
	LoadMeshFor( meshType );
	BuildAccelerationStructure();
}

// -----------------------------------------------------------
// Camera angle presets
// -----------------------------------------------------------
void Renderer::ApplyCameraPreset( const float3& center, const float radius, const CameraPreset& preset )
{
	// Keep the camera inside the room (walls: x -3..3, y -1..2, z -4..3)
	// so preset views are never blocked by the wall planes.
	float3 dir = normalize( float3(
		cosf( preset.elevation * 0.0174532925f ) * sinf( preset.azimuth * 0.0174532925f ),
		sinf( preset.elevation * 0.0174532925f ),
		cosf( preset.elevation * 0.0174532925f ) * cosf( preset.azimuth * 0.0174532925f ) ) );
	float dist = preset.distFactor * radius;
	// clip distance to the room bounds along dir (slab test from center)
	const float3 lo( -2.85f, -0.85f, -3.85f ), hi( 2.85f, 1.85f, 2.85f );
	const float c[3] = { center.x, center.y, center.z };
	const float d[3] = { dir.x, dir.y, dir.z };
	const float bLo[3] = { lo.x, lo.y, lo.z };
	const float bHi[3] = { hi.x, hi.y, hi.z };
	for ( int i = 0; i < 3; i++ )
	{
		if ( fabsf( d[i] ) > 1e-6f )
		{
			const float bound = ( d[i] > 0 ? bHi[i] : bLo[i] );
			const float t = ( bound - c[i] ) / d[i];
			if ( t > 0.2f ) dist = fminf( dist, t - 0.1f );
		}
	}
	dist = fmaxf( dist, 0.3f );
	camera.SetFromAngles( center, dist, preset.azimuth, preset.elevation );
}

void Renderer::ApplyCameraPreset( int idx )
{
	if ( idx < 0 || idx >= CameraPresetCount ) return;
	// mesh bounding sphere
	float3 mn( 1e30f, 1e30f, 1e30f ), mx( -1e30f, -1e30f, -1e30f );
	const vector<Tri>& tris = scene.accelerationStructure->tris;
	for ( const Tri& t : tris )
		for ( const float3* v : { &t.v0, &t.v1, &t.v2 } )
		{
			mn.x = fminf( mn.x, v->x ); mn.y = fminf( mn.y, v->y ); mn.z = fminf( mn.z, v->z );
			mx.x = fmaxf( mx.x, v->x ); mx.y = fmaxf( mx.y, v->y ); mx.z = fmaxf( mx.z, v->z );
		}
	const float3 center = ( mn + mx ) * 0.5f;
	const float radius = 0.5f * length( mx - mn );
	ApplyCameraPreset( center, fmaxf( radius, 0.1f ), CameraPresets[ idx ] );
}

// -----------------------------------------------------------
// Automated benchmark: every scene x every acceleration structure x
// every camera preset. Traces primary rays over the full frame (with
// an optional pixel stride) and writes avg/min/max traversal steps and
// intersection tests per ray, plus build times, to a text file.
// Triggered from the "Run full benchmark" button in the UI.
// -----------------------------------------------------------
void Renderer::RunBenchmark( const char* path )
{
	FILE* out = fopen( path, "w" );
	if ( !out ) { printf( "Could not open %s for writing\n", path ); return; }
	
	struct BenchStructure
	{
		const char* name;
		AccelerationStructureType type;
		int splitMode; // BVH only: 0 = midpoint, 1 = SAH
	};
	static const BenchStructure benchStructures[] =
	{
		{ "BVH Midpoint", Bvh, 0 },
		{ "BVH SAH", Bvh, 1 },
		{ "KD-Tree", KDTree, 0 },
		{ "Grid", UniformGrid, 0 },
	};
	static const char* sceneNames[] = { "Robot", "Dinosaur", "Kitchen" };
	
	const int stride = benchStride < 1 ? 1 : benchStride;
	
	for ( int sceneIdx = 0; sceneIdx < 3; sceneIdx++ )
	{
		meshType = sceneIdx;
		fprintf( out, "Scene: %s\n", sceneNames[sceneIdx] );
		printf( "\n=== Scene: %s ===\n", sceneNames[sceneIdx] );
		
		for ( const BenchStructure& bs : benchStructures )
		{
			accelerationStructureType = bs.type;
			splitMode = bs.splitMode;
			InitializeAccelerationStructure();
			LoadMeshFor( sceneIdx );
			
			Timer buildTimer;
			scene.accelerationStructure->Build();
			const double buildMs = buildTimer.elapsed() * 1000.0;
			
			fprintf( out, "\nStructure: %s\nBuild: %.1fms\n", bs.name, buildMs );
			printf( "Structure: %s - build %.1f ms\n", bs.name, buildMs );
			
			// update viewport to show current benchmark state
			cameraPreset = 0; // reset to Front for visual feedback
			
			// bounding sphere of the loaded mesh, for camera presets
			float3 mn( 1e30f, 1e30f, 1e30f ), mx( -1e30f, -1e30f, -1e30f );
			const vector<Tri>& tris = scene.accelerationStructure->tris;
			for ( const Tri& t : tris )
				for ( const float3* v : { &t.v0, &t.v1, &t.v2 } )
				{
					mn.x = fminf( mn.x, v->x ); mn.y = fminf( mn.y, v->y ); mn.z = fminf( mn.z, v->z );
					mx.x = fmaxf( mx.x, v->x ); mx.y = fmaxf( mx.y, v->y ); mx.z = fmaxf( mx.z, v->z );
				}
			const float3 center = ( mn + mx ) * 0.5f;
			const float radius = fmaxf( 0.5f * length( mx - mn ), 0.1f );
			
			for ( int p = 0; p < CameraPresetCount; p++ )
			{
				ApplyCameraPreset( center, radius, CameraPresets[p] );
				cameraPreset = p; // sync UI dropdown with benchmark camera
				
				uint64_t sumTrav = 0, sumInt = 0;
				uint rays = 0;
				const int threadCount = omp_get_max_threads();
				vector<uint> threadMinTrav( threadCount, (uint)-1 ), threadMaxTrav( threadCount, 0 );
				vector<uint> threadMinInt( threadCount, (uint)-1 ), threadMaxInt( threadCount, 0 );
				
				#pragma omp parallel for schedule(dynamic) \
					reduction(+:sumTrav, sumInt, rays)
				for ( int y = 0; y < SCRHEIGHT; y += stride )
				{
					const int threadIdx = omp_get_thread_num();
					for ( int x = 0; x < SCRWIDTH; x += stride )
					{
						Ray ray = camera.GetPrimaryRay( (float)x, (float)y );
						TraceStats stats;
						scene.FindNearest( ray, &stats );
						if ( !stats.hitRoot ) continue;
						rays++;
						sumTrav += stats.traversalSteps;
						sumInt += stats.intersectionTests;
						if ( stats.traversalSteps < threadMinTrav[threadIdx] ) threadMinTrav[threadIdx] = stats.traversalSteps;
						if ( stats.traversalSteps > threadMaxTrav[threadIdx] ) threadMaxTrav[threadIdx] = stats.traversalSteps;
						if ( stats.intersectionTests < threadMinInt[threadIdx] ) threadMinInt[threadIdx] = stats.intersectionTests;
						if ( stats.intersectionTests > threadMaxInt[threadIdx] ) threadMaxInt[threadIdx] = stats.intersectionTests;
					}
				}
				uint minTrav = (uint)-1, maxTrav = 0, minInt = (uint)-1, maxInt = 0;
				for ( int t = 0; t < threadCount; t++ )
				{
					minTrav = min( minTrav, threadMinTrav[t] );
					maxTrav = max( maxTrav, threadMaxTrav[t] );
					minInt = min( minInt, threadMinInt[t] );
					maxInt = max( maxInt, threadMaxInt[t] );
				}
				
				fprintf( out, "Camera: %s (az %.0f, el %.0f)\n",
					CameraPresets[p].name, CameraPresets[p].azimuth, CameraPresets[p].elevation );
				if ( rays )
				{
					fprintf( out, "Travers: avg %.3f | min %u | max %u\n",
						(double)sumTrav / rays, minTrav, maxTrav );
					fprintf( out, "Inter: avg %.3f | min %u | max %u\n\n",
						(double)sumInt / rays, minInt, maxInt );
				}
				else
					fprintf( out, "Travers/Inter: no rays hit the structure\n\n" );
			}
			fprintf( out, "\n" );
		}
	}
	fclose( out );
	printf( "\nBenchmark results written to %s\n", path );
}

// -----------------------------------------------------------
// Update user interface (imgui)
// -----------------------------------------------------------
void Renderer::UI()
{
	ImGui::SetNextWindowPos(ImVec2(SCRWIDTH - 320.0f, 0.0f));
	ImGui::SetNextWindowSize(ImVec2(320.0f, SCRHEIGHT));
	
	ImGui::Begin("Controls");

	// animation toggle
	ImGui::Checkbox( "Animate scene", &animating );
	
	ImGui::Combo( "View", &viewMode, "Albedo\0Normals\0Traversal steps\0Intersection tests\0" );
	
	if (ImGui::Combo("Mesh", &meshType, "Robot\0Dinosaur\0Kitchen\0"))
	{
		MeshUI();
	}

	// camera angle presets (applied relative to the current mesh bounds)
	{
		char camNames[128] = "";
		char* p = camNames;
		for ( int i = 0; i < CameraPresetCount; i++ )
		{
			const int len = (int)strlen( CameraPresets[i].name );
			memcpy( p, CameraPresets[i].name, len );
			p += len;
			*p++ = '\0';
		}
		if ( ImGui::Combo( "Camera angle", &cameraPreset, camNames ) )
			ApplyCameraPreset( cameraPreset );
	}

	AccelerationStructureUI();
	
	if (viewMode >= 2) 
		ImGui::SliderFloat( "Heatmap max", &heatMax, 1, 512 );
	
	/** Performance Analysis*/
	if (ImGui::CollapsingHeader("Performance Analysis", ImGuiTreeNodeFlags_DefaultOpen))
	{
		ImGui::Text( "%.2f ms (%.1f fps) - %.1f Mrays/s", averageMS, fps, raysPerSecond / 1000);
		
		if (ImGui::Button("Record Performance"))
		{
			InitializeRecording();
		}
		
		// per-ray min/max extremes - always visible, updated every frame
		if ( minTraversals != (uint)-1 && maxTraversals > 0 )
		{
			ImGui::Text( "Traversal steps/ray: min %u | max %u", minTraversals, maxTraversals );
			ImGui::Text( "Intersections/ray:  min %u | max %u", minIntersections, maxIntersections );
		}
		else
			ImGui::TextDisabled( "Traversal/intersection min-max: waiting for rays..." );
		if ( ImGui::Button( "Reset min/max" ) )
			ResetExtremes();
		
		ImGui::InputInt( "Benchmark pixel stride", &benchStride );
		if ( benchStride < 1 ) benchStride = 1;
		if ( ImGui::Button( "Run full benchmark" ) )
			RunBenchmark( "benchmark_results.txt" );
	}
	
	// ray query on mouse
	Ray r = camera.GetPrimaryRay( (float)mousePos.x, (float)mousePos.y );
	scene.FindNearest( r );
	
	if (ImGui::CollapsingHeader("Debug"))
	{
		ImGui::Text( "Object id: %i", r.objIdx );
	}

	ImGui::End();
}

void Renderer::AccelerationStructureUI()
{
	if (ImGui::CollapsingHeader("Acceleration Structures", ImGuiTreeNodeFlags_DefaultOpen))
	{
		int accelerationStructureIndex = accelerationStructureType;
		if (ImGui::Combo("Acceleration Structure", &accelerationStructureIndex, "BVH\0KD-Tree\0Uniform Grid\0None\0"))
		{
			accelerationStructureType = static_cast<AccelerationStructureType>(accelerationStructureIndex);
		
			InitializeAccelerationStructure();
			BuildAccelerationStructure();
		}
	
		if (accelerationStructureType == Bvh)
		{
			if (BVH* bvh = dynamic_cast<BVH*>(scene.accelerationStructure))
			{
				if (ImGui::Combo( "BVH split", &splitMode, "Midpoint\0Binned SAH\0" ))
				{
					bvh->splitMode = splitMode == 0 ? BVHSplit::Midpoint : BVHSplit::SAH;
					BuildAccelerationStructure();
				}
			
				ImGui::Text( "BVH: %u nodes, %u leaves, depth %u", bvh->nodesUsed, bvh->LeafCount(), bvh->maxDepth );
				ImGui::Text( "SAH cost: %.1f, build: %.1f ms", bvh->SAHCost(), buildTimeMs );
			}
		}
		else if (accelerationStructureType == KDTree)
		{
			if (KdTree* kdTree = dynamic_cast<KdTree*>(scene.accelerationStructure))
			{
				ImGui::Text( "KD-Tree: %u nodes, %u leaves, depth %u", kdTree->nodeCount, kdTree->leafCount, kdTree->maxDepth );
				ImGui::Text( "build: %.1f ms", buildTimeMs );
			}
		}
		else if (accelerationStructureType == UniformGrid)
		{
			if (::UniformGrid* grid = dynamic_cast<::UniformGrid*>(scene.accelerationStructure))
			{
				if (ImGui::SliderInt( "Grid resolution", &gridResolution, 4, 128 ))
				{
					grid->resolution = gridResolution;
					BuildAccelerationStructure();
				}
			
				ImGui::Text( "Uniform grid: %u x %u x %u cells (%u)", grid->res.x, grid->res.y, grid->res.z, grid->CellCount() );
				ImGui::Text( "cell size: %.3f, max occupancy: %u, stored: %u", grid->cellSize(), grid->maxOccupancy, grid->TotalStored() );
				ImGui::Text( "build: %.1f ms", buildTimeMs );
			}
		}
		else // No acceleration structure
		{
			
		}
	}
}

void Renderer::AnalyzeRealTimePerformance(Timer t)
{
	averageMS = (1 - alpha) * averageMS + alpha * t.elapsed() * 1000;
	
	if (alpha > 0.05f) 
		alpha *= 0.5f;
	
	fps = 1000.0f / averageMS;
	raysPerSecond = (SCRWIDTH * SCRHEIGHT) / averageMS;
}

