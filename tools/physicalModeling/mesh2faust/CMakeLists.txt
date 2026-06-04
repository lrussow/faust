cmake_minimum_required(VERSION 3.20)


project(mesh2faust VERSION 1.0.0)

set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_FLAGS "-O2")

# ✅ Vega directory
set(VegaDir ${CMAKE_CURRENT_SOURCE_DIR}/vega/libraries)

# ✅ Build library
add_library(mesh2faust STATIC
  src/mesh2faust.cpp
  ${VegaDir}/objMesh/objMesh.cpp
  ${VegaDir}/objMesh/objMesh-disjointSet.cpp
  ${VegaDir}/objMesh/objMeshOctree.cpp
  ${VegaDir}/objMesh/objMeshOrientable.cpp
  ${VegaDir}/objMesh/boundingBox.cpp
  ${VegaDir}/objMesh/triangle.cpp
  ${VegaDir}/objMesh/tribox3.cpp
  ${VegaDir}/objMesh/octree.cpp
  ${VegaDir}/objMesh/simpleSphere.cpp
  ${VegaDir}/volumetricMesh/volumetricMesh.cpp
  ${VegaDir}/volumetricMesh/volumetricMeshParser.cpp
  ${VegaDir}/volumetricMesh/volumetricMeshENuMaterial.cpp
  ${VegaDir}/volumetricMesh/volumetricMeshOrthotropicMaterial.cpp
  ${VegaDir}/volumetricMesh/volumetricMeshMooneyRivlinMaterial.cpp
  ${VegaDir}/volumetricMesh/cubicMesh.cpp
  ${VegaDir}/volumetricMesh/tetMesh.cpp
  ${VegaDir}/volumetricMesh/generateMassMatrix.cpp
  ${VegaDir}/mesher/tetMesher.cpp
  ${VegaDir}/mesher/delaunayMesher.cpp
  ${VegaDir}/mesher/triangleTetIntersection.cpp
  ${VegaDir}/sparseMatrix/sparseMatrix.cpp
  ${VegaDir}/stvk/StVKElementABCD.cpp
  ${VegaDir}/stvk/StVKElementABCDLoader.cpp
  ${VegaDir}/stvk/StVKCubeABCD.cpp
  ${VegaDir}/stvk/StVKTetABCD.cpp
  ${VegaDir}/stvk/StVKTetHighMemoryABCD.cpp
  ${VegaDir}/stvk/StVKInternalForces.cpp
  ${VegaDir}/stvk/StVKStiffnessMatrix.cpp
  ${VegaDir}/wildMagic/rational/integer.cpp
  ${VegaDir}/wildMagic/rational/rational.cpp
  ${VegaDir}/windingNumber/windingNumber.cpp
  ${VegaDir}/wildMagic/geometryQuery/verticesQuery.cpp
  ${VegaDir}/wildMagic/geometryQuery/verticesQueryFiltered.cpp
  ${VegaDir}/wildMagic/geometryQuery/verticesQueryRational.cpp
  ${VegaDir}/wildMagic/meshKey/tetKey.cpp
  ${VegaDir}/wildMagic/meshKey/triKey.cpp
)

# ✅ Include dirs
target_include_directories(mesh2faust
  PUBLIC
    src
    vega/libraries/include
    spectra/include
    C:/msys2/mingw64/include/eigen3
    C:/msys2/mingw64/include
)

# ✅ OpenGL
find_package(OpenGL REQUIRED)
target_link_libraries(mesh2faust PRIVATE OpenGL::GL)

# ✅ Executable
add_executable(mesh2faust-bin src/main.cpp)

target_link_libraries(mesh2faust-bin PRIVATE mesh2faust)

set_target_properties(mesh2faust-bin PROPERTIES OUTPUT_NAME mesh2faust)