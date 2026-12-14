#pragma once

#include "AccelerationStructures/accelerationStructureType.h"

namespace Tmpl8
{
	
enum MeshType : uint8_t
{
	Robot,
	Dinosaur,
	Kitchen
};

// Named camera angles, applied relative to the current mesh's bounding
// sphere (see Renderer::ApplyCameraPreset). Used both from the UI and by
// the automated benchmark (Renderer::RunBenchmark).
struct CameraPreset
{
	const char* name;
	float azimuth;     // degrees around the mesh center
	float elevation;   // degrees above the horizontal plane
	float distFactor;  // camera distance = distFactor * mesh bounding radius
};

inline const CameraPreset CameraPresets[] =
{
	{ "Front",    0.f,   10.f, 2.6f },
	{ "Side",    90.f,   10.f, 2.6f },
	{ "Rear",   180.f,   10.f, 2.6f },
	{ "Top",     35.f,   70.f, 2.8f },
	{ "Close-up", 25.f,   5.f, 1.5f },
};
inline const int CameraPresetCount = sizeof( CameraPresets ) / sizeof( CameraPresets[ 0 ] );

class Renderer : public TheApp
{
public:
	// game flow methods
	void Init() override;

	void Tick( float deltaTime );
	void MeshUI();
	void AccelerationStructureUI();
	
	/** Mesh loading shared by the UI and the benchmark */
	void LoadMeshFor( int type );
	
	/** Camera angle presets (see CameraPresets) */
	void ApplyCameraPreset( int idx );
	void ApplyCameraPreset( const float3& center, const float radius, const CameraPreset& preset );
	
	/** Headless benchmark: all scenes x structures x camera angles -> text file */
	void RunBenchmark( const char* path );

	void Shutdown() override
	{
		TheApp::Shutdown();
		
		if (accumulator)
		{
			FREE64(accumulator);
			accumulator = nullptr;
		}
	}
	
	/** Input */
	void MouseUp( int button ) { /* implement if you want to detect mouse button presses */ }
	void MouseDown( int button ) { /* implement if you want to detect mouse button presses */ }
	void MouseMove( int x, int y ) { mousePos.x = x, mousePos.y = y; }
	void MouseWheel( float y ) { /* implement if you want to handle the mouse wheel */ }
	void KeyUp( int key ) { /* implement if you want to handle keys */ }
	void KeyDown( int key ) { /* implement if you want to handle keys */ }
	
	/** Ray tracing */
	float3 Trace( Ray& ray, TraceStats& stats ) const;
	
	/** Performance */
	void InitializeRecording();
	void ReportRecording() const;
	
	void AnalyzeRealTimePerformance(Timer t);

	/** BVH */
	void InitializeAccelerationStructure();
	void BuildAccelerationStructure();
	
	/** Clears the per-ray min/max extremes (called on every rebuild) */
	void ResetExtremes();
	
	/** UI */
	void UI();
	
	int2 mousePos;
	
	/** Rendering */
	float4* accumulator;
	Scene scene;
	Camera camera;
	
	bool animating = true;
	float anim_time = 0;
	
	/** Render Settings*/
	int viewMode = 1;			// 0: albedo, 1: normals, 2: traversal steps, 3: intersection tests
	
	int meshType = 0;
	
	/** Acceleration Structure */
	AccelerationStructureType accelerationStructureType = Bvh;
	
	/** BVH Settings */
	int splitMode = 1;			// 0: midpoint split, 1: binned SAH
	
	/** Uniform Grid Settings */
	int gridResolution = 32;	// cells along the grid's largest axis
	
	/** Render Statistics */
	float heatMax = 64;			// heatmap scale: value that maps to full red
	float buildTimeMs = 0;		// last BVH build time
	
	// Statistics for display
	float averageMS = 10;
	float alpha = 1;
	float fps;
	float raysPerSecond;
	
	/** Render Report Statistics */
	
	// Number of seconds we will measure performance
	float recordTime = 10.f;
	
	Timer recordingTimer;
	bool recordingTimerActive = false;
	
	// Frame time is different from recordTime, as time is also spend on the UI and application, which we will not count.
	double totalFrameTimeElapsed;
	uint totalFrames;
	uint64_t totalIntersections;
	uint64_t totalTraversals;
	uint totalRaysHitRoot;
	
	// Per-ray extremes, tracked continuously (rays that hit the root only)
	uint minTraversals = (uint)-1, maxTraversals = 0;
	uint minIntersections = (uint)-1, maxIntersections = 0;
	
	/** Benchmark settings */
	int cameraPreset = 0;	// index into CameraPresets
	int benchStride = 1;	// trace every benchStride-th pixel (1 = full res)
};

} // namespace Tmpl8