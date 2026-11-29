#pragma once
#include "cfd/geometry/Domain.hpp"
#include <filesystem>
namespace cfd { class ProjectIO { public: static void writeGeometry(const Domain&,const std::filesystem::path&); static Domain readGeometry(const std::filesystem::path&); }; }
