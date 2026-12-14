#pragma once

// default screen resolution
#define SCRWIDTH	1024
#define SCRHEIGHT	640
// #define FULLSCREEN
// #define DOUBLESIZE

namespace Tmpl8 {

class Camera
{
public:
	Camera()
	{
		// setup a basic view frustum
		camPos = float3( 0, 0, -2 );
		camTarget = float3( 0, 0, -1 );
		topLeft = float3( -aspect, 1, 0 );
		topRight = float3( aspect, 1, 0 );
		bottomLeft = float3( -aspect, -1, 0 );
	}
	Ray GetPrimaryRay( const float x, const float y )
	{
		// calculate pixel position on virtual screen plane
		const float u = (float)x * (1.0f / SCRWIDTH);
		const float v = (float)y * (1.0f / SCRHEIGHT);
		const float3 P = topLeft + u * (topRight - topLeft) + v * (bottomLeft - topLeft);
		return Ray( camPos, normalize( P - camPos ) );
	}
	// Position the camera on a sphere around 'center' and look at it.
	// azimuth/elevation in degrees; 'distance' is measured from center.
	// Keeps the template's default field of view (frustum half-height 1
	// at distance 2, i.e. ~53 degrees vertical), so the framing is
	// consistent with the manual WASD camera.
	void SetFromAngles( const float3& center, const float distance,
		const float azimuthDegrees, const float elevationDegrees )
	{
		const float az = azimuthDegrees * 0.0174532925f;   // deg -> rad
		const float el = elevationDegrees * 0.0174532925f;
		camPos = center + distance * float3(
			cosf( el ) * sinf( az ),
			sinf( el ),
			cosf( el ) * cosf( az ) );
		camTarget = center;
		const float3 ahead = normalize( camTarget - camPos );
		// pick a reference up that isn't parallel to the view direction
		float3 tmpUp( 0, 1, 0 );
		if ( fabsf( ahead.y ) > 0.99f ) tmpUp = float3( 0, 0, 1 );
		float3 right = normalize( cross( tmpUp, ahead ) );
		float3 up = normalize( cross( ahead, right ) );
		topLeft = camPos + 2 * ahead - aspect * right + up;
		topRight = camPos + 2 * ahead + aspect * right + up;
		bottomLeft = camPos + 2 * ahead - aspect * right - up;
	}
	bool HandleInput( const float t )
	{
		if (!WindowHasFocus()) return false;
		float speed = 0.0025f * t;
		float3 ahead = normalize( camTarget - camPos );
		float3 tmpUp( 0, 1, 0 );
		float3 right = normalize( cross( tmpUp, ahead ) );
		float3 up = normalize( cross( ahead, right ) );
		bool changed = false;
		if (IsKeyDown( GLFW_KEY_A )) camPos -= speed * 2 * right, changed = true;
		if (IsKeyDown( GLFW_KEY_D )) camPos += speed * 2 * right, changed = true;
		if (IsKeyDown( GLFW_KEY_W )) camPos += speed * 2 * ahead, changed = true;
		if (IsKeyDown( GLFW_KEY_S )) camPos -= speed * 2 * ahead, changed = true;
		if (IsKeyDown( GLFW_KEY_R )) camPos += speed * 2 * up, changed = true;
		if (IsKeyDown( GLFW_KEY_F )) camPos -= speed * 2 * up, changed = true;
		camTarget = camPos + ahead;
		if (IsKeyDown( GLFW_KEY_UP )) camTarget -= speed * up, changed = true;
		if (IsKeyDown( GLFW_KEY_DOWN )) camTarget += speed * up, changed = true;
		if (IsKeyDown( GLFW_KEY_LEFT )) camTarget -= speed * right, changed = true;
		if (IsKeyDown( GLFW_KEY_RIGHT )) camTarget += speed * right, changed = true;
		if (!changed) return false;
		ahead = normalize( camTarget - camPos );
		up = normalize( cross( ahead, right ) );
		right = normalize( cross( up, ahead ) );
		topLeft = camPos + 2 * ahead - aspect * right + up;
		topRight = camPos + 2 * ahead + aspect * right + up;
		bottomLeft = camPos + 2 * ahead - aspect * right - up;
		return true;
	}
	float aspect = (float)SCRWIDTH / (float)SCRHEIGHT;
	float3 camPos, camTarget;
	float3 topLeft, topRight, bottomLeft;
};

}