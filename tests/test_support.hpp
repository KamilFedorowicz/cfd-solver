#pragma once
#include <stdexcept>
inline void check(bool passed, const char *message) {
  if (!passed)
    throw std::runtime_error(message);
}

void testMeshAndGeometryIO();
void testChannelProjection();
void testChannelAxisExchange();
void testBend();
