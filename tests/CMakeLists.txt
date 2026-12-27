add_executable(cfd_tests
    test_main.cpp
    test_mesh.cpp
    test_channel.cpp
    test_bend.cpp
)
target_link_libraries(cfd_tests PRIVATE cfd::core)
add_test(NAME cfd_tests COMMAND cfd_tests)
