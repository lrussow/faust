cd /c/src/faust/tools/physicalModeling/mesh2faust

rm -rf build
mkdir build
cd build

cmake -G "MinGW Makefiles" -DCMAKE_PREFIX_PATH=/mingw64 ..
mingw32-make -j$(nproc)