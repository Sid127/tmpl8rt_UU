#pragma once

namespace Tmpl8
{

class Renderer : public TheApp
{
public:
	// game flow methods
	void Init();
	float3 Trace( Ray& ray );
	void Tick( float deltaTime );
	void UI();
	void Shutdown() { /* implement if you want to do things on shutdown */ }
	// input handling
	void MouseUp( int button ) { /* implement if you want to detect mouse button presses */ }
	void MouseDown( int button ) { /* implement if you want to detect mouse button presses */ }
	void MouseMove( int x, int y ) { mousePos.x = x, mousePos.y = y; }
	void MouseWheel( float y ) { /* implement if you want to handle the mouse wheel */ }
	void KeyUp( int key ) { /* implement if you want to handle keys */ }
	void KeyDown( int key ) { /* implement if you want to handle keys */ }
	// data members
	int2 mousePos;
	float4* accumulator;
	Scene scene;
	Camera camera;
	bool animating = true;
	float anim_time = 0;
	// Assignment 1: BVH experiment settings
	int viewMode = 1;			// 0: albedo, 1: normals, 2: traversal steps, 3: intersection tests
	int splitMode = 1;			// 0: midpoint split, 1: binned SAH
	float heatMax = 64;			// heatmap scale: value that maps to full red
	float buildTimeMs = 0;		// last BVH build time
	void BuildBVH();
};

} // namespace Tmpl8