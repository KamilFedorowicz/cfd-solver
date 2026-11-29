add_library(cfd_core
  src/Domain.cpp src/CartesianMesh.cpp src/Boundary.cpp src/Case.cpp src/NavierStokesSolver.cpp src/ProjectIO.cpp)
add_library(cfd::core ALIAS cfd_core)
target_include_directories(cfd_core PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>)
target_link_libraries(cfd_core PUBLIC Eigen3::Eigen)
target_compile_features(cfd_core PUBLIC cxx_std_20)
target_compile_options(cfd_core PRIVATE $<$<CXX_COMPILER_ID:AppleClang,Clang,GNU>:-Wall;-Wextra;-Wpedantic>)
