cmake_minimum_required(VERSION 2.8.12)
cmake_policy(SET CMP0115 OLD)
project(mesher_roi)

#set(CMAKE_BUILD_TYPE Release)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=c++11")

if(CMAKE_COMPILER_IS_GNUCC OR CMAKE_COMPILER_IS_GNUCXX)
  # Update if necessary
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wno-long-long -pedantic")
endif()

#set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/bin")

set(CORE_FILES
        Point3D Polyline PolyEdge  Quadrant QuadEdge EdgeInfo
	QuadTransition QuadSurfTemplate
        Mesher GridMesher MeshPoint SubgridSampler
	RefinementRegion RefinementFunctionRegion RefinementCubeRegion RefinementSurfaceRegion
	RefinementInputSurfaceRegion RefinementAllRegion RefinementBoundaryRegion RefinementDrawingRegion
        GeometricTransform Services RunStats
        Visitors/Visitor Visitors/SplitVisitor
	Visitors/IntersectionsVisitor
        Visitors/TransitionPatternVisitor
        Visitors/SurfaceTemplatesVisitor
        Visitors/RemoveSubElementsVisitor
        Visitors/EdgeVisitor
        Visitors/WindingNumberVisitor
        Visitors/WindingNumberSubdivisionVisitor
        Visitors/PinchVisitor
	Visualization/VolumeFractionVTKWriter
        PinchDetector
        Visitors/Archipielago
        Visitors/QuadAliasing
	#For debuggin
        Visitors/OneIrregularVisitor
        )

# Everything but Main goes into a static library shared by the mesher and
# the unit tests.
add_library(mesher_core STATIC ${CORE_FILES})
add_executable(mesher_roi Main)
target_link_libraries(mesher_roi mesher_core)

# Unit tests: build with the mesher, run with `ctest` from the build dir.
enable_testing()
add_executable(test_winding tests/test_winding.cpp)
target_link_libraries(test_winding mesher_core)
add_test(NAME winding COMMAND test_winding)

# obsolete 3D files to be removed

# obsolete 3D files already been removed
#TransitionPoint TransitionCube
#FaceDiagonal Prism Octant OctreeEdge
#PatternFactory TransitionTemplate
#SurfTemplate1 SurfTemplate2 SurfTemplate3 SurfTemplate4
#SurfTemplate5 SurfTemplate6 SurfTemplate7 TriMesh HexRotation
#SurfPrism SurfPyramid SurfHexahedron SurfTetrahedron SurfEdge SurfTriangle SurfEdgeContainer SurfPair
