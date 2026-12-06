# ---------------------------------------------------------------
# CMake build for Linux (the project originally targets Windows
# via "1. Basics/basics.vcxproj").
#
# Required system packages (Debian/Ubuntu names):
#   sudo apt install build-essential cmake libglfw3-dev \
#                    opencl-icd-loader zlib1g-dev
#
# Configure & build:
#   cmake -B build -DCMAKE_BUILD_TYPE=Release
#   cmake --build build -j
#
# The executable expects its assets in ../assets relative to the
# working directory, so run it from the "build" folder or adjust
# the path in Renderer::Init().
# ---------------------------------------------------------------
cmake_minimum_required( VERSION 3.18 ) # find_library(... REQUIRED) needs 3.18
project( tmpl8rt LANGUAGES CXX )

set( CMAKE_CXX_STANDARD 17 )
set( CMAKE_CXX_STANDARD_REQUIRED ON )

# scene.h uses _mm_dp_ps (SSE4.1); GCC defaults to SSE2 on x86-64,
# which causes "target specific option mismatch" errors.
if( CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang" )
	add_compile_options( -msse4.1 )
endif()

# default to a release build when none is specified
if( NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES )
	set( CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE )
endif()

# ---------------------------------------------------------------
# Sources: the "1. Basics" project plus the shared template code
# and the libraries it needs (mirrors basics.vcxproj)
# ---------------------------------------------------------------
set( SOURCES
	"1. Basics/renderer.cpp"
	template/template.cpp
	template/surface.cpp
	template/tmplmath.cpp
	template/meshLoader.cpp
	template/opencl.cpp
	template/opengl.cpp
	template/AccelerationStructures/kdTree.cpp
	template/AccelerationStructures/noStructure.cpp
	lib/imgui/imgui.cpp
	lib/imgui/imgui_draw.cpp
	lib/imgui/imgui_tables.cpp
	lib/imgui/imgui_widgets.cpp
	lib/imgui/imgui_impl_glfw.cpp
	lib/imgui/imgui_impl_opengl3.cpp
	# note: imgui_demo.cpp is excluded from the build, as in the vcxproj
)

add_executable( tmpl8rt ${SOURCES} )

# ---------------------------------------------------------------
# Include paths. GLFW uses the *system* headers/library (the copy
# in lib/ only contains Windows .lib files); OpenCL uses the
# headers from lib/ but the system ICD loader for linking.
# ---------------------------------------------------------------
target_include_directories( tmpl8rt PRIVATE
	template
	"1. Basics"
	lib
	lib/imgui
	lib/glad
	lib/OpenCL/inc
)

# ---------------------------------------------------------------
# Libraries
# ---------------------------------------------------------------
find_library( GLFW_LIB NAMES glfw glfw3 REQUIRED )
find_library( OPENCL_LIB NAMES OpenCL REQUIRED )
find_library( ZLIB_LIB NAMES z REQUIRED )

find_package( Threads REQUIRED )
find_package( OpenMP ) # optional; renderer.cpp uses #pragma omp

target_link_libraries( tmpl8rt PRIVATE
	${GLFW_LIB}
	${OPENCL_LIB}
	${ZLIB_LIB}
	Threads::Threads
	${CMAKE_DL_LIBS} # the embedded glad loader dlopen()s libGL
)

if( OpenMP_CXX_FOUND )
	target_link_libraries( tmpl8rt PRIVATE OpenMP::OpenMP_CXX )
else()
	message( STATUS "OpenMP not found: building without OpenMP (renderer runs single-threaded)" )
endif()