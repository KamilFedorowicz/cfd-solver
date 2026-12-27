#include "cfd/io/ProjectIO.hpp"
#include "cfd/mesh/CartesianMesh.hpp"
#include "test_support.hpp"
#include <filesystem>

void testMeshAndGeometryIO() {
  cfd::Domain d;
  d.addBlock({"A", 0, 0, 2, 1});
  d.addBlock({"B", 2, 0, 1, 1});
  cfd::CartesianMesh m(d, 1, 1);
  check(m.cellCount() == 3, "active cell count");
  check(m.cell(1).neighbour[0] >= 0, "interface must be internal");
  check(m.externalFaces().size() == 8, "external faces");

  cfd::Domain bad;
  bad.addBlock({"A", 0, 0, 1, 1});
  bad.addBlock({"B", .5, 0, 1, 1});
  check(!bad.validate(1, 1).empty(), "misalignment detected");

  auto file = std::filesystem::temp_directory_path() / "cfd2d_roundtrip.cfd2d";
  cfd::ProjectIO::writeGeometry(d, file);
  auto reload = cfd::ProjectIO::readGeometry(file);
  check(reload.blocks().size() == 2, "project roundtrip");
  std::filesystem::remove(file);
}
