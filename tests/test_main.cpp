#include "test_support.hpp"
#include <iostream>

int main() {
  try {
    testMeshAndGeometryIO();
    testChannelProjection();
    testChannelAxisExchange();
    testBend();
    std::cout << "All CFD core tests passed\n";
    return 0;
  } catch (std::exception const &e) {
    std::cerr << "TEST FAILED: " << e.what() << '\n';
    return 1;
  }
}
