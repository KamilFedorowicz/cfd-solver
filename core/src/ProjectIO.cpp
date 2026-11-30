#include "cfd/io/ProjectIO.hpp"
#include <fstream>
#include <regex>
#include <sstream>
#include <stdexcept>
namespace cfd {
void ProjectIO::writeGeometry(const Domain &d, const std::filesystem::path &p) {
  auto tmp = p;
  tmp += ".tmp";
  std::ofstream o(tmp);
  if (!o)
    throw std::runtime_error("Cannot write project");
  o << "{\n  \"formatVersion\": 1,\n  \"blocks\": [\n";
  for (size_t i = 0; i < d.blocks().size(); ++i) {
    auto const &b = d.blocks()[i];
    o << "    {\"id\":\"" << b.id << "\",\"x\":" << b.x << ",\"y\":" << b.y
      << ",\"width\":" << b.width << ",\"height\":" << b.height << "}"
      << (i + 1 < d.blocks().size() ? "," : "") << "\n";
  }
  o << "  ]\n}\n";
  o.close();
  std::filesystem::rename(tmp, p);
}
Domain ProjectIO::readGeometry(const std::filesystem::path &p) {
  std::ifstream in(p);
  if (!in)
    throw std::runtime_error("Cannot open project");
  std::string s((std::istreambuf_iterator<char>(in)), {});
  if (s.find("\"formatVersion\": 1") == std::string::npos)
    throw std::runtime_error("Unsupported project format");
  std::regex r(
      R"(\{\"id\":\"([^\"]+)\",\"x\":([^,]+),\"y\":([^,]+),\"width\":([^,]+),\"height\":([^}]+)\})");
  Domain d;
  for (auto it = std::sregex_iterator(s.begin(), s.end(), r);
       it != std::sregex_iterator(); ++it) {
    auto &m = *it;
    d.addBlock({m[1], std::stod(m[2]), std::stod(m[3]), std::stod(m[4]),
                std::stod(m[5])});
  }
  if (d.blocks().empty())
    throw std::runtime_error("Project contains no blocks");
  return d;
}
} // namespace cfd
