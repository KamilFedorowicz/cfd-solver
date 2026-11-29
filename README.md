# CFD2D

CFD2D is a C++20/Qt 6 laminar incompressible-flow workbench. The Qt-free core builds a global, integer-indexed active-cell mesh from aligned rectangular blocks; shared block edges are always internal topology, never walls.

The initial numerical method is a backward-Euler projection scheme: Picard-linearised first-order convection, implicit central diffusion, sparse BiCGSTAB momentum solves, and a pressure-correction Poisson solve. Pressure cell zero is explicitly pinned, so all-Neumann pressure cases are not singular. The public field API is currently cell-centred for the compact first vertical slice; the next implementation increment should move `Fields::u/v` to face-indexed MAC storage before verification cases are relied on.

## Build

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

On Windows, build `Release`, then run `windeployqt CFD2D.exe` in the distribution directory to copy the Qt runtime. Eigen is header-only and linked into the build; end users need neither it nor a compiler.
