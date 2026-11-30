# aviation-formulary

A zero-dependency **C++17 header-only library** implementing [Ed Williams' Aviation Formulary V1.47](https://edwilliams.org/avform147.htm) and its companion algorithms.

## Features & Modules

Include everything via [`<avform/avform.hpp>`](include/avform/avform.hpp) or include individual headers from [`include/avform/`](include/avform/):

| Header | Namespace | Contents |
| :--- | :--- | :--- |
| [`avform/core.hpp`](include/avform/core.hpp) | `avform` | Mathematical constants, safe trig (`asin_safe`, `acos_safe`), Euclidean `mod`, `LatLon<T>` coordinate type |
| [`avform/units.hpp`](include/avform/units.hpp) | `avform::units` | Radian/Degree/DMS, Nautical Miles/Kilometers/Feet, Knots/MPH/KMH/FPS, Celsius/Kelvin/Fahrenheit, inHg/mbar conversions |
| [`avform/great_circle.hpp`](include/avform/great_circle.hpp) | `avform::great_circle` | Great circle distance (Haversine & Cosine), initial course, meridian/parallel crossings, radial/distance projection, radial & 3D-vector GC intersections, Clairaut's invariant, intermediate points, XTD/ATD, DME points on GC |
| [`avform/spherical_triangle.hpp`](include/avform/spherical_triangle.hpp) | `avform::spherical_triangle` | General spherical triangle solvers (SAS, ASA, SSS, AAA, SSA, AAS), L'Huilier spherical excess, surface area, complete 10-pair Napier's rules for right spherical triangles |
| [`avform/rhumb_line.hpp`](include/avform/rhumb_line.hpp) | `avform::rhumb_line` | Mercator $\Delta\phi$, shortest loxodrome course & distance (across 180° meridian), forward rhumb line projection |
| [`avform/flat_earth.hpp`](include/avform/flat_earth.hpp) | `avform::flat_earth` | Reference ellipsoids (`WGS84`, `GRS80`, `Clarke66`, etc.), meridional & prime vertical radii of curvature, local North/East flat-earth approximation, geodetic $\leftrightarrow$ geocentric conversion |
| [`avform/wind.hpp`](include/avform/wind.hpp) | `avform::wind` | Wind triangles (unknown wind, heading & GS, course & GS), head/cross-wind components, TAS & wind speed from 3 GPS groundspeeds, Bellamy's wind drift & WCA |
| [`avform/atmosphere.hpp`](include/avform/atmosphere.hpp) | `avform::atmosphere` | 1976 International Standard Atmosphere (ISA), pressure/density/true altitude, speed of sound, Mach/CAS/TAS (subsonic & Rayleigh supersonic pitot solver), Tetens/Lowe vapor pressure, RH, dewpoint, frostpoint, wet-bulb psychrometrics, humidity density altitude increase |
| [`avform/flight_dynamics.hpp`](include/avform/flight_dynamics.hpp) | `avform::flight_dynamics` | Turn radius, turn rate, standard-rate bank angle, pivotal altitude, distance to horizon, regional magnetic variation polynomial fits (CONUS, Alaska, Western Europe) |
| [`avform/sunrise_sunset.hpp`](include/avform/sunrise_sunset.hpp) | `avform::sunrise_sunset` | USNO Almanac for Computers (1990) sunrise, sunset, and civil/nautical/astronomical twilight calculations (including polar night / midnight sun) |
| [`avform/ellipsoid.hpp`](include/avform/ellipsoid.hpp) | `avform::ellipsoid` | Vincenty's direct & inverse geodesic formulas on oblate spheroids (`WGS84`, `GRS80`, etc.), meridional arc length, isometric latitude, and ellipsoidal rhumb lines |
| [`avform/compass.hpp`](include/avform/compass.hpp) | `avform::compass` | Magnetic variation & deviation conversions, Northerly turning error, critical bank angle, and longitudinal acceleration (ANDS) compass dip errors |

## Sign Convention

Following Ed Williams' Aviation Formulary V1.47 convention:
- **Latitude (`lat`)**: North is positive (`+`), South is negative (`-`).
- **Longitude (`lon`)**: **West is positive (`+`)**, East is negative (`-`).

For convenience when working with standard GIS/East-positive data, `LatLon` provides explicit factory methods and accessors for both conventions:
```cpp
#include <avform/avform.hpp>

// Formulary convention (North +, West +): LAX (33°57'N, 118°24'W)
auto lax = avform::LatLon<>::from_deg(33.95, 118.40);

// Standard GIS convention (North +, East +): LAX (33.95°N, -118.40°E)
auto lax_gis = avform::LatLon<>::from_deg_east_positive(33.95, -118.40);
```

## Quick Example

```cpp
#include <avform/avform.hpp>
#include <iostream>

int main() {
    using namespace avform;

    const LatLon<> lax{units::dms_to_rad(33.0, 57.0), units::dms_to_rad(118.0, 24.0)};
    const LatLon<> jfk{units::dms_to_rad(40.0, 38.0), units::dms_to_rad(73.0, 47.0)};

    double dist_nm = great_circle::distance_nm(lax, jfk);
    double course_deg = great_circle::initial_course_deg(lax, jfk);

    std::cout << "LAX -> JFK Great Circle: " << dist_nm << " nm, initial course: "
              << course_deg << " deg\n";
    return 0;
}
```

## Running Tests

With CMake:
```bash
cmake -B build
cmake --build build
ctest --test-dir build --output-on-failure -V
```

Or directly with `clang++`:
```bash
clang++ -std=c++17 -Wall -Wextra -Wpedantic -Iinclude tests/test_worked_examples.cpp -o test_worked_examples
./test_worked_examples
```
