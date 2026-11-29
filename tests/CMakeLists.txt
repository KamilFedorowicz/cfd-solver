add_executable(cfd_tests test_main.cpp)
target_link_libraries(cfd_tests PRIVATE cfd::core)
add_test(NAME cfd_tests COMMAND cfd_tests)
