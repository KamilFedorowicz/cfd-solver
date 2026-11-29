qt_standard_project_setup()
qt_add_executable(CFD2D main.cpp MainWindow.cpp MainWindow.hpp)
target_link_libraries(CFD2D PRIVATE cfd::core Qt6::Widgets)
