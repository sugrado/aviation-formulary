#include <avform/avform.hpp>
#include <cmath>
#include <iostream>
#include <string>

namespace {

int g_failures = 0;
int g_assertions = 0;

void check_near(double actual, double expected, double tol, const char* expr, int line) {
    ++g_assertions;
    if (std::isnan(actual) || std::abs(actual - expected) > tol) {
        std::cerr << "[FAIL] Line " << line << ": " << expr
                  << " | actual = " << actual << ", expected = " << expected
                  << " (diff = " << std::abs(actual - expected) << ", tol = " << tol << ")\n";
        ++g_failures;
    }
}

void check_true(bool cond, const char* expr, int line) {
    ++g_assertions;
    if (!cond) {
        std::cerr << "[FAIL] Line " << line << ": " << expr << " evaluated to false\n";
        ++g_failures;
    }
}

#define CHECK_NEAR(actual, expected, tol) check_near((actual), (expected), (tol), #actual, __LINE__)
#define CHECK_TRUE(cond) check_true((cond), #cond, __LINE__)

void test_core_and_units() {
    using namespace avform;

    // Implementation notes: mod(2.3, 2.) = 0.3 and mod(-2.3, 2.) = 1.7
    CHECK_NEAR(mod(2.3, 2.0), 0.3, 1e-12);
    CHECK_NEAR(mod(-2.3, 2.0), 1.7, 1e-12);
    // Tiny negative value near 0 must stay strictly in [0, x)
    CHECK_TRUE(mod(-1e-17, constants::two_pi<double>) >= 0.0);
    CHECK_TRUE(mod(-1e-17, constants::two_pi<double>) < constants::two_pi<double>);

    // Safe trig clamping
    CHECK_NEAR(asin_safe(1.0000001), constants::half_pi<double>, 1e-12);
    CHECK_NEAR(asin_safe(-1.0000001), -constants::half_pi<double>, 1e-12);
    CHECK_NEAR(acos_safe(1.0000001), 0.0, 1e-12);
    CHECK_NEAR(acos_safe(-1.0000001), constants::pi<double>, 1e-12);

    // Fallback math
    for (double x : {-0.8, -0.2, 0.0, 0.35, 0.9}) {
        CHECK_NEAR(fallback_math::asin_via_atan2(x), std::asin(x), 1e-12);
        CHECK_NEAR(fallback_math::acos_via_atan2(x), std::acos(x), 1e-12);
        CHECK_NEAR(fallback_math::asin_via_atan(x), std::asin(x), 1e-12);
        CHECK_NEAR(fallback_math::acos_via_atan(x), std::acos(x), 1e-12);
    }
    CHECK_TRUE(!fallback_math::atan2_via_atan(0.0, 0.0).has_value());
    CHECK_NEAR(*fallback_math::atan2_via_atan(-1.0, -1.0), std::atan2(-1.0, -1.0), 1e-12);

    // Earth radius implied by 1 nm = 1.852 km
    CHECK_NEAR(constants::earth_radius_km_nm<double>, 6366.71, 0.01);

    // DMS conversions (including negative angles and -1 < deg < 0)
    const double deg = units::dms_to_deg(33.0, 57.0, 0.0);
    const auto dms = units::deg_to_dms(deg);
    CHECK_TRUE(dms.degrees == 33);
    CHECK_TRUE(dms.minutes == 57);
    CHECK_NEAR(dms.seconds, 0.0, 1e-9);
    CHECK_NEAR(units::dms_to_deg(units::deg_to_dms(-33.95)), -33.95, 1e-9);
    CHECK_NEAR(units::dms_to_deg(units::deg_to_dms(-0.5)), -0.5, 1e-9);
    CHECK_NEAR(units::dms_to_deg(0.0, -30.0, 0.0), -0.5, 1e-9);
    CHECK_NEAR(units::dms_to_deg(0.0, 0.0, -36.0), -0.01, 1e-9);

    // Speed conversions from "Unit conversions, etc."
    CHECK_NEAR(units::kt_to_kmh(1.0), 1.852000, 1e-9);
    CHECK_NEAR(units::kt_to_fps(1.0), 1.687810, 1e-6);
    CHECK_NEAR(units::kt_to_mph(1.0), 1.150779, 1e-6);
    CHECK_NEAR(units::mph_to_kt(1.0), 0.868976, 1e-6);
    CHECK_NEAR(units::mph_to_kmh(1.0), 1.609344, 1e-9);
    CHECK_NEAR(units::mph_to_fps(1.0), 1.466667, 1e-6);
    CHECK_NEAR(units::kmh_to_kt(1.0), 0.539957, 1e-5);
    CHECK_NEAR(units::kmh_to_fps(1.0), 0.911344, 1e-6);
    CHECK_NEAR(units::kmh_to_mph(1.0), 0.621371, 1e-6);
}

void test_great_circle_worked_examples() {
    using namespace avform;
    using namespace avform::great_circle;

    // Worked Examples:
    // LAX: (33deg 57min N, 118deg 24min W) -> lat1 = 0.592539, lon1 = 2.066470
    // JFK: (40deg 38min N,  73deg 47min W) -> lat2 = 0.709186, lon2 = 1.287762
    const LatLon<double> lax{units::dms_to_rad(33.0, 57.0), units::dms_to_rad(118.0, 24.0)};
    const LatLon<double> jfk{units::dms_to_rad(40.0, 38.0), units::dms_to_rad(73.0, 47.0)};

    CHECK_NEAR(lax.lat, 0.592539, 1e-6);
    CHECK_NEAR(lax.lon, 2.066470, 1e-6);
    CHECK_NEAR(jfk.lat, 0.709186, 1e-6);
    CHECK_NEAR(jfk.lon, 1.287762, 1e-6);

    // 1. Distance LAX -> JFK
    const double d_hav = distance(lax, jfk);
    const double d_cos = distance_cos(lax, jfk);
    CHECK_NEAR(d_hav, 0.623585, 1e-6);
    CHECK_NEAR(d_cos, 0.623585, 1e-6);
    CHECK_NEAR(units::rad_to_nm(d_hav), 2143.76, 0.5); // Rounded to 2144 nm in text

    // 2. Initial true course out of LAX
    const double tc1 = initial_course(lax, jfk);
    const double tc1_acos = initial_course_acos(lax, jfk, d_hav);
    CHECK_NEAR(tc1, 1.150035, 1e-5);
    CHECK_NEAR(tc1_acos, 1.150035, 1e-5);
    CHECK_NEAR(units::rad_to_deg(tc1), 65.89, 0.2); // Rounded to 66 deg in text

    // Pole special cases for initial_course
    const LatLon<double> north_pole{constants::half_pi<double>, 0.0};
    const LatLon<double> south_pole{-constants::half_pi<double>, 0.0};
    CHECK_NEAR(initial_course(north_pole, jfk), constants::pi<double>, 1e-12);
    CHECK_NEAR(initial_course(south_pole, jfk), constants::two_pi<double>, 1e-12);

    // 3. Enroute waypoint 100nm from LAX on the 66 degree radial (1.150035 rad)
    const double d_100nm = units::nm_to_rad(100.0);
    CHECK_NEAR(d_100nm, 0.0290888, 1e-7);
    const auto wp_short = point_from_radial_distance_short(lax, 1.150035, d_100nm);
    const auto wp_gen = point_from_radial_distance(lax, 1.150035, d_100nm);
    CHECK_NEAR(wp_short.lat, 0.604180, 1e-6);
    CHECK_NEAR(wp_short.lon, 2.034206, 1e-6);
    CHECK_NEAR(wp_gen.lat, 0.604180, 1e-6);
    CHECK_NEAR(wp_gen.lon, 2.034206, 1e-6);

    // 4. Crossing 111 deg W meridian (1.937315 rad)
    const double lon_111w = units::deg_to_rad(111.0);
    CHECK_NEAR(lon_111w, 1.937315, 1e-6);
    const auto lat_cross = latitude_at_longitude(lax, jfk, lon_111w);
    CHECK_TRUE(lat_cross.has_value());
    CHECK_NEAR(*lat_cross, 0.635200, 1e-5);

    // 5. Crossing 36 deg N parallel (0.628319 rad)
    const double lat_36n = units::deg_to_rad(36.0);
    const auto par_cross = crossing_parallels(lax, jfk, lat_36n);
    CHECK_TRUE(par_cross.has_value());
    CHECK_NEAR(par_cross->first, 1.96045, 1e-5);
    CHECK_NEAR(par_cross->second, 0.821452, 1e-5);

    // 6. Cross-track error (XTD) and along-track distance (ATD)
    // D = N34:30 W116:30 -> (0.6021386, 2.033309)
    const LatLon<double> pt_d{units::dms_to_rad(34.0, 30.0), units::dms_to_rad(116.0, 30.0)};
    const auto xte = cross_and_along_track(lax, jfk, pt_d);
    CHECK_NEAR(xte.dist_ad, 0.02905, 1e-5);
    CHECK_NEAR(units::rad_to_nm(xte.dist_ad), 99.8665, 0.01);
    CHECK_NEAR(xte.crs_ad, 1.22473, 1e-4);
    CHECK_NEAR(xte.xtd, 0.00216747, 1e-6);
    CHECK_NEAR(units::rad_to_nm(xte.xtd), 7.4512, 0.01);
    CHECK_NEAR(xte.atd, 0.0289691, 1e-6);
    CHECK_NEAR(units::rad_to_nm(xte.atd), 99.588, 0.01);
    CHECK_NEAR(along_track_distance_cos(xte.dist_ad, xte.xtd), xte.atd, 1e-6);

    // 7. Intermediate point 40% (f = 0.4) of the way from LAX to JFK
    const auto p_40 = intermediate_point(lax, jfk, 0.4);
    CHECK_TRUE(p_40.has_value());
    CHECK_NEAR(p_40->lat, 0.674909, 1e-5);
    CHECK_NEAR(p_40->lon, 1.77371, 1e-5);

    // 8. Intersection of two radials: REO and BKE -> BOI
    const LatLon<double> reo = LatLon<double>::from_deg(42.600, 117.866);
    const LatLon<double> bke = LatLon<double>::from_deg(44.840, 117.806);
    const double crs_reo = units::deg_to_rad(51.0);
    const double crs_bke = units::deg_to_rad(137.0);
    const auto inter = intersect_radials(reo, crs_reo, bke, crs_bke);
    CHECK_TRUE(inter.status == IntersectionStatus::Unique);
    CHECK_TRUE(inter.point.has_value());
    CHECK_NEAR(inter.dst12, 0.039103, 1e-5);
    CHECK_NEAR(inter.crs12, 0.018996, 1e-5);
    CHECK_NEAR(inter.crs21, 3.161312, 1e-5);
    CHECK_NEAR(inter.ang1, 0.871122, 1e-5);
    CHECK_NEAR(inter.ang2, 0.770211, 1e-5);
    CHECK_NEAR(inter.ang3, 1.500667, 1e-5);
    CHECK_NEAR(inter.dst13, 0.027290, 1e-5);
    CHECK_NEAR(inter.point->lat, 0.760473, 1e-5);
    CHECK_NEAR(inter.point->lon, 2.027876, 1e-5);
    CHECK_NEAR(inter.point->lat_deg(), 43.572, 1e-3);
    CHECK_NEAR(inter.point->lon_west_deg(), 116.189, 1e-3);

    // 9. Clairaut's formula
    const double c1 = clairaut_constant(lax.lat, tc1);
    const double tc_at_40 = initial_course(*p_40, jfk);
    const double c2 = clairaut_constant(p_40->lat, tc_at_40);
    CHECK_NEAR(c1, c2, 1e-12);
    const double lat_max = clairaut_max_latitude(lax.lat, tc1);
    CHECK_TRUE(lat_max >= jfk.lat);

    // 10. Points a known distance from a great circle (#POINTDME)
    const double target_dist = units::nm_to_rad(20.0); // 20 nm > XTD (7.45 nm)
    const auto dme_pts = points_at_distance_from_gc(lax, jfk, pt_d, target_dist);
    CHECK_TRUE(dme_pts.has_value());
    CHECK_NEAR(distance(pt_d, dme_pts->point1), target_dist, 1e-9);
    CHECK_NEAR(distance(pt_d, dme_pts->point2), target_dist, 1e-9);

    // Convenience _deg / _nm helpers & antipodal/pole edge cases
    const auto lat_cross_deg = latitude_at_longitude_deg(lax, jfk, 111.0);
    CHECK_TRUE(lat_cross_deg.has_value());
    CHECK_NEAR(*lat_cross_deg, units::rad_to_deg(*lat_cross), 1e-9);

    const auto par_cross_deg = crossing_parallels_deg(lax, jfk, 36.0);
    CHECK_TRUE(par_cross_deg.has_value());
    CHECK_NEAR(par_cross_deg->first, units::rad_to_deg(par_cross->first), 1e-9);

    const auto inter_deg = intersect_radials_deg(reo, 51.0, bke, 137.0);
    CHECK_TRUE(inter_deg.status == IntersectionStatus::Unique);
    CHECK_NEAR(inter_deg.point->lat_deg(), 43.572, 1e-3);

    const auto dme_pts_nm = points_at_distance_from_gc_nm(lax, jfk, pt_d, 20.0);
    CHECK_TRUE(dme_pts_nm.has_value());
    CHECK_NEAR(distance_nm(pt_d, dme_pts_nm->point1), 20.0, 1e-6);
    CHECK_NEAR(xte.xtd_nm(), 7.4512, 0.01);
    CHECK_NEAR(xte.atd_nm(), 99.588, 0.01);

    // Antipodal points in intersect_radials and intermediate_point must not produce NaN
    const LatLon<double> anti_p1 = LatLon<double>::from_deg(30.0, 60.0);
    const LatLon<double> anti_p2 = LatLon<double>::from_deg(-30.0, -120.0);
    CHECK_TRUE(!intermediate_point(anti_p1, anti_p2, 0.5).has_value());
    const auto anti_inter = intersect_radials(anti_p1, 0.5, anti_p2, 1.0);
    CHECK_TRUE(anti_inter.status == IntersectionStatus::Ambiguous);
}

void test_spherical_triangles() {
    using namespace avform;
    using namespace avform::spherical_triangle;

    // Construct a known spherical triangle with sides a=0.4, b=0.5, c=0.6
    const auto tri_sss = solve_sss(0.4, 0.5, 0.6);
    CHECK_TRUE(tri_sss.has_value());

    const auto tri_sas = solve_sas(tri_sss->A, tri_sss->b, tri_sss->c);
    CHECK_TRUE(tri_sas.has_value());
    CHECK_NEAR(tri_sas->a, tri_sss->a, 1e-12);
    CHECK_NEAR(tri_sas->B, tri_sss->B, 1e-12);
    CHECK_NEAR(tri_sas->C, tri_sss->C, 1e-12);

    const auto tri_asa = solve_asa(tri_sss->a, tri_sss->B, tri_sss->C);
    CHECK_TRUE(tri_asa.has_value());
    CHECK_NEAR(tri_asa->A, tri_sss->A, 1e-12);
    CHECK_NEAR(tri_asa->b, tri_sss->b, 1e-12);
    CHECK_NEAR(tri_asa->c, tri_sss->c, 1e-12);

    const auto tri_aaa = solve_aaa(tri_sss->A, tri_sss->B, tri_sss->C);
    CHECK_TRUE(tri_aaa.has_value());
    CHECK_NEAR(tri_aaa->a, tri_sss->a, 1e-12);
    CHECK_NEAR(tri_aaa->b, tri_sss->b, 1e-12);
    CHECK_NEAR(tri_aaa->c, tri_sss->c, 1e-12);

    const auto ssa_sols = solve_ssa(tri_sss->A, tri_sss->a, tri_sss->b);
    CHECK_TRUE(ssa_sols.count >= 1);
    CHECK_NEAR(ssa_sols.triangles[0].c, tri_sss->c, 1e-12);
    CHECK_NEAR(ssa_sols.triangles[0].C, tri_sss->C, 1e-12);

    const auto aas_sols = solve_aas(tri_sss->a, tri_sss->A, tri_sss->B);
    CHECK_TRUE(aas_sols.count >= 1);
    CHECK_NEAR(aas_sols.triangles[0].c, tri_sss->c, 1e-12);

    // Spherical excess: angles vs L'Huilier's formula
    const double e_ang = spherical_excess_angles(tri_sss->A, tri_sss->B, tri_sss->C);
    const double e_sides = spherical_excess_sides(tri_sss->a, tri_sss->b, tri_sss->c);
    CHECK_NEAR(e_ang, e_sides, 1e-12);

    // Right spherical triangle (Napier's rules — acute and obtuse legs/angles, all 10 pairs)
    const auto rtri = right_triangle::solve_from_a_c(0.3, 0.4);
    const auto rtri_ab = right_triangle::solve_from_a_b(rtri.a, rtri.b);
    const auto rtri_bc = right_triangle::solve_from_b_c(rtri.b, rtri.c);
    const auto rtri_bA = right_triangle::solve_from_b_A(rtri.b, rtri.A);
    const auto rtri_bC = right_triangle::solve_from_b_C(rtri.b, rtri.C);
    const auto rtri_aC = right_triangle::solve_from_a_C(rtri.a, rtri.C);
    const auto rtri_cA = right_triangle::solve_from_c_A(rtri.c, rtri.A);
    const auto rtri_AC = right_triangle::solve_from_A_C(rtri.A, rtri.C);
    const auto rtri_aA = right_triangle::solve_from_a_A(rtri.a, rtri.A);
    const auto rtri_cC = right_triangle::solve_from_c_C(rtri.c, rtri.C);

    CHECK_TRUE(rtri_ab.has_value());
    CHECK_TRUE(rtri_bc.has_value());
    CHECK_TRUE(rtri_AC.has_value());
    CHECK_TRUE(rtri_aA.count == 2);
    CHECK_TRUE(rtri_cC.count == 2);
    CHECK_NEAR(rtri_ab->c, rtri.c, 1e-12);
    CHECK_NEAR(rtri_bc->a, rtri.a, 1e-12);
    CHECK_NEAR(rtri_bA.c, rtri.c, 1e-12);
    CHECK_NEAR(rtri_bC.a, rtri.a, 1e-12);
    CHECK_NEAR(rtri_aC.b, rtri.b, 1e-12);
    CHECK_NEAR(rtri_cA.b, rtri.b, 1e-12);
    CHECK_NEAR(rtri_AC->b, rtri.b, 1e-12);
    CHECK_NEAR(rtri_aA.triangles[0].b, rtri.b, 1e-12);
    CHECK_NEAR(rtri_cC.triangles[0].b, rtri.b, 1e-12);

    // Obtuse leg (a > pi/2): Rule of species must place A in (pi/2, pi)
    const auto rtri_obt = right_triangle::solve_from_a_c(2.1, 0.7);
    CHECK_TRUE(rtri_obt.A > constants::half_pi<double>);
    const auto rtri_obt_ab = right_triangle::solve_from_a_b(rtri_obt.a, rtri_obt.b);
    CHECK_TRUE(rtri_obt_ab.has_value());
    CHECK_NEAR(rtri_obt_ab->A, rtri_obt.A, 1e-12);
    CHECK_NEAR(rtri_obt_ab->c, rtri_obt.c, 1e-12);
    const auto rtri_obt_bA = right_triangle::solve_from_b_A(rtri_obt.b, rtri_obt.A);
    CHECK_NEAR(rtri_obt_bA.a, rtri_obt.a, 1e-12);
    CHECK_NEAR(rtri_obt_bA.c, rtri_obt.c, 1e-12);
    CHECK_NEAR(rtri_obt_bA.C, rtri_obt.C, 1e-12);
}

void test_rhumb_line_worked_examples() {
    using namespace avform;
    using namespace avform::rhumb_line;

    // Worked example: LAX (0.592539, 2.066470) to JFK (0.709185, 1.287762)
    const LatLon<double> lax{0.592539, 2.066470};
    const LatLon<double> jfk{0.709185, 1.287762};

    const auto route = shortest_route(lax, jfk);
    CHECK_NEAR(route.dlon_w, 5.504478, 1e-5);
    CHECK_NEAR(route.dlon_e, 0.778708, 1e-5);
    CHECK_NEAR(route.dphi, 0.146801, 1e-5);
    CHECK_NEAR(route.q, 0.794586, 1e-5);
    CHECK_NEAR(route.tc, 1.384464, 1e-5);
    CHECK_NEAR(units::rad_to_deg(route.tc), 79.32, 0.01);
    CHECK_NEAR(route.d, 0.629650, 1e-5);
    CHECK_NEAR(units::rad_to_nm(route.d), 2164.6, 0.1);

    // Inverse: starting at LAX, proceed 0.629650 rad on course 1.384464 rad
    const auto dest = point_from_course_distance(lax, 1.384464, 0.629650);
    CHECK_TRUE(dest.has_value());
    CHECK_NEAR(dest->lat, 0.709185, 1e-5);
    CHECK_NEAR(dest->lon, 1.287762, 1e-5);
}

void test_flat_earth_and_ellipsoid() {
    using namespace avform;
    using namespace avform::flat_earth;

    const LatLon<double> p0 = LatLon<double>::from_deg(34.0, 118.0);
    const LatLon<double> p1 = LatLon<double>::from_deg(34.05, 117.95);

    const auto fe_sph = flat_earth_spherical(p0, p1, 1.0);
    const double gc_d = great_circle::distance(p0, p1);
    const double gc_tc = great_circle::initial_course(p0, p1);
    CHECK_NEAR(fe_sph.distance, gc_d, 1e-6);
    CHECK_NEAR(fe_sph.bearing, gc_tc, 1e-3);

    const auto fe_ell = flat_earth_ellipsoid(p0, p1, Ellipsoid<double>::wgs84());
    CHECK_NEAR(fe_ell.distance, units::rad_to_km(gc_d), 0.1);

    // Geodetic to Geocentric at equator (v = 0) and poles (v = ±pi/2) with h = 0
    const auto ell = Ellipsoid<double>::wgs84();
    const auto eq_gc = geodetic_to_geocentric(0.0, 0.0, ell);
    CHECK_NEAR(eq_gc.u, 0.0, 1e-12);
    CHECK_NEAR(eq_gc.r, ell.a, 1e-9);

    const auto pole_gc = geodetic_to_geocentric(constants::half_pi<double>, 0.0, ell);
    CHECK_NEAR(pole_gc.u, constants::half_pi<double>, 1e-12);
    CHECK_NEAR(pole_gc.r, ell.b(), 1e-9);

    const auto spole_gc = geodetic_to_geocentric(-constants::half_pi<double>, 10.0, ell);
    CHECK_NEAR(spole_gc.u, -constants::half_pi<double>, 1e-12);
    CHECK_NEAR(spole_gc.r, ell.b() + 10.0, 1e-9);

    // Antimeridian crossing in flat_earth (179.9 W to 179.9 E = 0.2 deg West -> bearing ~270 deg)
    const LatLon<double> am0 = LatLon<double>::from_deg(0.0, 179.9);
    const LatLon<double> am1 = LatLon<double>::from_deg(0.0, -179.9);
    const auto fe_am = flat_earth_spherical(am0, am1, 1.0);
    CHECK_NEAR(fe_am.distance, units::deg_to_rad(0.2), 1e-9);
    CHECK_NEAR(fe_am.bearing_deg(), 270.0, 1e-6);
}

void test_wind_worked_examples() {
    using namespace avform;
    using namespace avform::wind;

    // 1. Wind Triangle round-trip consistency across (1), (2), and (3)
    const double crs_deg = 90.0;
    const double tas = 150.0;
    const double ws = 30.0;
    const double wd_deg = 140.0;

    const auto hd_gs = heading_and_groundspeed_deg(crs_deg, tas, ws, wd_deg);
    CHECK_TRUE(hd_gs.has_value());

    const auto crs_gs = course_and_groundspeed(hd_gs->hd, tas, ws, units::deg_to_rad(wd_deg));
    CHECK_NEAR(crs_gs.crs_deg(), crs_deg, 1e-9);
    CHECK_NEAR(crs_gs.gs, hd_gs->gs, 1e-9);

    const auto w_vec = unknown_wind(units::deg_to_rad(crs_deg), hd_gs->hd, tas, hd_gs->gs);
    CHECK_NEAR(w_vec.ws, ws, 1e-9);
    CHECK_NEAR(w_vec.wd_deg(), wd_deg, 1e-9);

    // Wind too strong -> std::nullopt
    CHECK_TRUE(!heading_and_groundspeed_deg(90.0, 100.0, 150.0, 180.0).has_value());
    CHECK_TRUE(!heading_and_groundspeed_deg(90.0, 100.0, 120.0, 90.0).has_value());

    // 2. Head- and cross-wind example:
    // Wind 060 @ 20 departing Runway 3 (30 deg) -> Headwind = 17.32 kt, Crosswind = 10 kt (from right)
    const auto xw = head_and_cross_wind_deg(20.0, 60.0, 30.0);
    CHECK_NEAR(xw.headwind, 17.3205, 1e-3);
    CHECK_NEAR(xw.crosswind, 10.0, 1e-9);

    // 3. TAS and windspeed from three groundspeeds on headings differing by 120 deg (40, 160, 280 deg)
    const double true_tas = 120.0;
    const double true_ws = 25.0;
    const double true_wd = units::deg_to_rad(70.0);
    const double gs1 = course_and_groundspeed(units::deg_to_rad(40.0), true_tas, true_ws, true_wd).gs;
    const double gs2 = course_and_groundspeed(units::deg_to_rad(160.0), true_tas, true_ws, true_wd).gs;
    const double gs3 = course_and_groundspeed(units::deg_to_rad(280.0), true_tas, true_ws, true_wd).gs;
    const auto three_gs = tas_and_wind_from_three_gs(gs1, gs2, gs3);
    CHECK_TRUE(three_gs.has_value());
    CHECK_NEAR(three_gs->tas, true_tas, 1e-9);
    CHECK_NEAR(three_gs->ws, true_ws, 1e-9);

    // 4. Bellamy's formula worked example:
    // SFO -> LAX 300nm at 100 knots, latitude 36 degrees, p2 - p1 = +0.2 inHg
    // Drift = 21500 * 0.2 / (sin(36) * 100) = 73 nm left
    // WCA = 1230000 * 0.2 / (sin(36) * 100 * 300) = 14 degrees right
    const auto bellamy = bellamy_inhg_deg(29.92, 30.12, 36.0, 100.0, 300.0);
    CHECK_NEAR(bellamy.drift_nm, 73.156, 0.5);
    CHECK_NEAR(bellamy.wca_deg, 13.95, 0.5);
}

void test_atmosphere_worked_examples() {
    using namespace avform;
    using namespace avform::atmosphere;

    // 1. Density altitude example:
    // Pressure altitude = 8000 ft, temperature = 18 C
    // T_s = 15 - 0.0019812 * 8000 = -0.8496 C = 272.30 K
    // D_Alt = 10145 ft, Approx D_Alt = 10236 ft
    CHECK_NEAR(isa_temperature_c(8000.0), -0.8496, 1e-3);
    CHECK_NEAR(isa_temperature_k(8000.0), 272.3004, 1e-3);
    CHECK_NEAR(density_altitude_ft(8000.0, 18.0), 10145.0, 1.0);
    CHECK_NEAR(density_altitude_approx_ft(8000.0, 18.0), 10235.6, 1.0);

    // 2. Compressible Mach / OAT / TAS worked example:
    // CAS = 250 knots, PA = 10000 ft, IAT = 2 C, recovery factor K = 0.8
    // DP = 3.1001", P = 20.577", M = 0.4523, OAT = -6.72 C, CS = 636.08 kt, TAS = 287.7 kt
    const auto comp = tas_and_mach_from_cas(250.0, 10000.0, 2.0, 0.8);
    CHECK_NEAR(comp.dp_inhg, 3.1001, 1e-3);
    CHECK_NEAR(comp.p_inhg, 20.577, 1e-3);
    CHECK_NEAR(comp.mach, 0.4523, 1e-4);
    CHECK_NEAR(comp.oat_c, -6.72, 0.02);
    CHECK_NEAR(comp.cs_kt, 636.08, 0.1);
    CHECK_NEAR(comp.tas_kt, 287.7, 0.1);

    // Reverse direction: IAS from Mach and PA
    const double ias_back = ias_from_mach(comp.mach, 10000.0);
    CHECK_NEAR(ias_back, 250.0, 0.01);

    // Supersonic Rayleigh pitot check (M > 1)
    const auto super_comp = tas_and_mach_from_cas(750.0, 35000.0, -10.0, 0.9);
    CHECK_TRUE(super_comp.mach > 1.5);

    // 3. Relative humidity & Dewpoint round-trip
    const double rh = relative_humidity_from_dewpoint(25.0, 15.0);
    const auto td = dewpoint_from_rh(25.0, rh);
    CHECK_TRUE(td.has_value());
    CHECK_NEAR(*td, 15.0, 1e-9);
    CHECK_TRUE(!dewpoint_from_rh(25.0, 0.0).has_value());

    const double rh_ice = relative_humidity_from_frostpoint(-5.0, -10.0);
    const auto tf = frostpoint_from_rh(-5.0, rh_ice);
    CHECK_TRUE(tf.has_value());
    CHECK_NEAR(*tf, -10.0, 1e-9);
    CHECK_TRUE(!frostpoint_from_rh(-5.0, -0.1).has_value());

    // Psychrometric wet-bulb test (dry=25C, wet=18C, p=1013.25 mb)
    const auto psych = psychrometric_wet_bulb(25.0, 18.0, 1013.25);
    CHECK_TRUE(psych.has_value());
    CHECK_TRUE(psych->f > 0.45 && psych->f < 0.60);
    CHECK_TRUE(psych->td > 12.0 && psych->td < 16.0);
    // Extreme non-physical dry-wet spread returns nullopt instead of NaN
    CHECK_TRUE(!psychrometric_wet_bulb(50.0, -20.0, 1013.25).has_value());

    // Tetens vs Lowe saturation vapor pressure at 20 C
    CHECK_NEAR(saturation_vapor_pressure_tetens(20.0, false),
               saturation_vapor_pressure_lowe(20.0), 0.05);

    // 4. Increase in effective density altitude due to humidity examples:
    // SL / 30C / 100% -> 565' increase in DA
    // 10000 / 5C / 80% -> 124' increase in DA
    // 5000 / 40C / 80% -> 977' increase in DA
    CHECK_NEAR(density_altitude_increase_from_rh(1.00, 30.0, 0.0), 565.0, 1.0);
    CHECK_NEAR(density_altitude_increase_from_rh(0.80, 5.0, 10000.0), 124.0, 1.0);
    CHECK_NEAR(density_altitude_increase_from_rh(0.80, 40.0, 5000.0), 977.0, 1.0);
    CHECK_NEAR(density_altitude_increase_from_dewpoint(30.0, 30.0, 0.0),
               density_altitude_increase_from_rh(1.00, 30.0, 0.0), 1e-9);
}

void test_flight_dynamics_worked_examples() {
    using namespace avform::flight_dynamics;

    // 1. Turn radius at 100 knots, 45 deg bank -> 891 feet
    const double r_ft = turn_radius_ft(100.0, 45.0);
    CHECK_NEAR(r_ft, 891.0, 0.5);

    // 2. Rate of turn at 100 knots, R = 891 ft -> 10.9 deg/sec
    const double w = turn_rate_deg_per_sec(100.0, 891.0);
    CHECK_NEAR(w, 10.85, 0.1);

    // 3. Bank angle for standard rate turn at 100 knots -> 15.4 degrees
    const double bs = standard_rate_bank_angle_deg(100.0);
    CHECK_NEAR(bs, 15.4, 0.1);

    // 4. Pivotal altitude at 100 knots -> 890 feet
    const double hp = pivotal_altitude_ft(100.0);
    CHECK_NEAR(hp, 890.47, 0.5);

    // 5. Distance to horizon from 10000 feet -> 117 nm
    const double d_hor = distance_to_horizon_nm(10000.0);
    CHECK_NEAR(d_hor, 117.0, 1e-9);
}

void test_float_and_long_double_instantiation() {
    using namespace avform;

    // Verify float precision (including pole check with float default_eps!)
    const LatLon<float> np_f{constants::half_pi<float>, 0.0f};
    const LatLon<float> jfk_f = LatLon<float>::from_deg(40.6333f, 73.7833f);
    CHECK_NEAR(great_circle::initial_course(np_f, jfk_f), constants::pi<float>, 1e-5);
    CHECK_TRUE(!rhumb_line::point_from_course_distance(np_f, 1.0f, 0.1f).has_value());

    // Verify long double precision
    const LatLon<long double> lax_ld{units::dms_to_rad(33.0L, 57.0L), units::dms_to_rad(118.0L, 24.0L)};
    const LatLon<long double> jfk_ld{units::dms_to_rad(40.0L, 38.0L), units::dms_to_rad(73.0L, 47.0L)};
    CHECK_NEAR(static_cast<double>(great_circle::distance(lax_ld, jfk_ld)), 0.623585, 1e-6);
    CHECK_NEAR(static_cast<double>(rhumb_line::distance(lax_ld, jfk_ld)), 0.629650, 1e-5);
}

void test_companion_pages() {
    using namespace avform;

    // 1. Intersections of two great circles (edwilliams.org/intersect.htm)
    const LatLon<double> reo = LatLon<double>::from_deg(42.600, 117.866);
    const LatLon<double> bke = LatLon<double>::from_deg(44.840, 117.806);
    const LatLon<double> boi = LatLon<double>::from_deg(43.572, 116.189);
    const auto v_boi = great_circle::latlon_to_vec3(boi);
    const auto boi_back = great_circle::vec3_to_latlon(v_boi);
    CHECK_NEAR(boi_back.lat, boi.lat, 1e-12);
    CHECK_NEAR(boi_back.lon, boi.lon, 1e-12);

    const auto gc_inter = great_circle::intersect_great_circles(reo, boi, bke, boi);
    CHECK_TRUE(gc_inter.has_value());
    const double d_first = great_circle::distance(gc_inter->first, boi);
    const double d_second = great_circle::distance(gc_inter->second, boi);
    CHECK_TRUE(std::min(d_first, d_second) < 1e-9);
    // The two intersections must be antipodal (distance == pi)
    CHECK_NEAR(great_circle::distance(gc_inter->first, gc_inter->second), constants::pi<double>, 1e-9);
    // Coincident great circles return nullopt
    CHECK_TRUE(!great_circle::intersect_great_circles(reo, boi, boi, reo).has_value());

    // 2. Sunrise/Sunset worked example (edwilliams.org/sunrise_sunset_example.htm)
    // June 25, 1990, Wayne, NJ: 40.9N, 74.3W (-74.3E), official zenith 90 deg 50 min
    const LatLon<double> wayne_nj = LatLon<double>::from_deg_east_positive(40.9, -74.3);
    const auto sr = sunrise_sunset::sunrise(1990, 6, 25, wayne_nj,
                                            sunrise_sunset::zenith_deg::official<double>, -4.0);
    CHECK_TRUE(sr.status == sunrise_sunset::SolarEventStatus::Normal);
    CHECK_TRUE(sr.utc_hours.has_value());
    CHECK_TRUE(sr.day_of_year == 176);
    CHECK_NEAR(sr.mean_anomaly_deg, 170.626, 0.01);
    CHECK_NEAR(sr.true_longitude_deg, 93.566, 0.01);
    CHECK_NEAR(sr.right_ascension_hours, 6.2590, 0.005); // 93.885 deg / 15
    CHECK_NEAR(sr.cos_local_hour_angle, -0.39565, 0.001);
    CHECK_NEAR(*sr.utc_hours, 9.4414, 0.01);   // 09:26 UTC
    CHECK_NEAR(*sr.local_hours, 5.4414, 0.01); // 05:26 EDT (exact match to Ed Williams' example)

    // Polar night & midnight sun checks (80 deg N)
    const LatLon<double> arctic = LatLon<double>::from_deg(80.0, 0.0);
    const auto winter_sr = sunrise_sunset::sunrise(2026, 12, 21, arctic);
    const auto summer_sr = sunrise_sunset::sunrise(2026, 6, 21, arctic);
    CHECK_TRUE(winter_sr.status == sunrise_sunset::SolarEventStatus::NeverRises);
    CHECK_TRUE(summer_sr.status == sunrise_sunset::SolarEventStatus::NeverSets);

    // 3. Ellipsoidal Navigation: Vincenty Direct/Inverse & Ellipsoidal Rhumb (edwilliams.org/ellipsoid/)
    const LatLon<double> lax{units::dms_to_rad(33.0, 57.0), units::dms_to_rad(118.0, 24.0)};
    const LatLon<double> jfk{units::dms_to_rad(40.0, 38.0), units::dms_to_rad(73.0, 47.0)};
    const auto v_inv = ellipsoid::vincenty_inverse(lax, jfk);
    CHECK_TRUE(v_inv.has_value());
    CHECK_NEAR(v_inv->distance_nm(), 2149.89, 0.1);
    CHECK_NEAR(v_inv->initial_bearing_deg(), 65.8, 0.2);

    const auto v_dir = ellipsoid::vincenty_direct(lax, v_inv->initial_bearing, v_inv->distance_km);
    CHECK_NEAR(v_dir.destination.lat, jfk.lat, 1e-9);
    CHECK_NEAR(v_dir.destination.lon, jfk.lon, 1e-9);
    CHECK_NEAR(v_dir.final_bearing, v_inv->final_bearing, 1e-9);

    const auto e_rhumb = ellipsoid::rhumb_inverse(lax, jfk);
    CHECK_NEAR(e_rhumb.distance_nm(), 2171.0, 2.0);
    CHECK_NEAR(e_rhumb.course_deg(), 79.3, 0.2);

    // 4. Compass Errors (edwilliams.org/compass/compass.html)
    // Variation & deviation round-trip ("East is least, West is best")
    CHECK_NEAR(compass::true_to_magnetic_deg(10.0, -15.0), 355.0, 1e-9);
    CHECK_NEAR(compass::magnetic_to_true_deg(355.0, -15.0), 10.0, 1e-9);
    CHECK_NEAR(compass::magnetic_to_compass_deg(358.0, 4.0), 2.0, 1e-9);
    CHECK_NEAR(compass::compass_to_magnetic_deg(2.0, 4.0), 358.0, 1e-9);

    // Northerly turning error (Northern Hemisphere dip = +60 deg, right bank = +20 deg)
    const auto turn_n = compass::turning_error_deg(0.0, 20.0, 60.0);
    CHECK_TRUE(turn_n.error_deg() < -15.0); // Lags (swings West/left) on North
    const auto turn_s = compass::turning_error_deg(180.0, 20.0, 60.0);
    CHECK_TRUE(turn_s.error_deg() > 15.0);  // Leads (swings West/right) on South
    const auto turn_e = compass::turning_error_deg(90.0, 20.0, 60.0);
    CHECK_NEAR(turn_e.error_deg(), 0.0, 1e-9); // Zero error on East below critical bank (30 deg)
    const auto turn_e_crit = compass::turning_error_deg(90.0, 45.0, 60.0);
    CHECK_NEAR(turn_e_crit.compass_heading_deg(), 270.0, 1e-6); // 180 deg flip past critical bank

    // Acceleration error (ANDS: Accelerate North, Decelerate South on E/W)
    const auto acc_e = compass::acceleration_error_deg(90.0, 0.2, 60.0);
    CHECK_TRUE(acc_e.compass_heading_deg() < 90.0);  // Accelerating East -> turns toward North
    const auto dec_e = compass::acceleration_error_deg(90.0, -0.2, 60.0);
    CHECK_TRUE(dec_e.compass_heading_deg() > 90.0);  // Decelerating East -> turns toward South
    const auto acc_w = compass::acceleration_error_deg(270.0, 0.2, 60.0);
    CHECK_TRUE(acc_w.compass_heading_deg() > 270.0); // Accelerating West -> turns toward North
    const auto acc_n = compass::acceleration_error_deg(0.0, 0.2, 60.0);
    CHECK_NEAR(acc_n.error_deg(), 0.0, 1e-9);        // Zero acceleration error on North
}

} // namespace

int main() {
    test_core_and_units();
    test_great_circle_worked_examples();
    test_spherical_triangles();
    test_rhumb_line_worked_examples();
    test_flat_earth_and_ellipsoid();
    test_wind_worked_examples();
    test_atmosphere_worked_examples();
    test_flight_dynamics_worked_examples();
    test_float_and_long_double_instantiation();
    test_companion_pages();

    if (g_failures == 0) {
        std::cout << "[PASS] All " << g_assertions
                  << " assertions in Aviation Formulary V1.47 tests succeeded!\n";
        return 0;
    }
    std::cerr << "[FAIL] " << g_failures << " out of " << g_assertions << " assertions failed.\n";
    return 1;
}

