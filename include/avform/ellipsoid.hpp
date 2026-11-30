#ifndef AVFORM_ELLIPSOID_HPP
#define AVFORM_ELLIPSOID_HPP

#include "core.hpp"
#include "flat_earth.hpp"
#include "units.hpp"

namespace avform::ellipsoid {

using flat_earth::Ellipsoid;

template <typename T = double>
struct GeodesicInverseResult {
    static_assert(std::is_floating_point_v<T>, "avform::ellipsoid::GeodesicInverseResult requires a floating-point type");

    T distance_km{};     ///< Ellipsoidal geodesic distance in km (same unit as ell.a)
    T initial_bearing{}; ///< Initial forward azimuth at p1 in radians [0, 2*pi)
    T final_bearing{};   ///< Final forward azimuth at p2 in radians [0, 2*pi)
    int iterations{};    ///< Number of Vincenty iterations performed

    [[nodiscard]] constexpr T distance_nm() const noexcept { return units::km_to_nm(distance_km); }
    [[nodiscard]] constexpr T initial_bearing_deg() const noexcept { return units::rad_to_deg(initial_bearing); }
    [[nodiscard]] constexpr T final_bearing_deg() const noexcept { return units::rad_to_deg(final_bearing); }
};

template <typename T = double>
struct GeodesicDirectResult {
    static_assert(std::is_floating_point_v<T>, "avform::ellipsoid::GeodesicDirectResult requires a floating-point type");

    LatLon<T> destination{}; ///< Destination point (North +, West +)
    T final_bearing{};       ///< Final forward azimuth at destination in radians [0, 2*pi)
    int iterations{};        ///< Number of Vincenty iterations performed

    [[nodiscard]] constexpr T final_bearing_deg() const noexcept { return units::rad_to_deg(final_bearing); }
};

/**
 * @brief Vincenty's Inverse Formula (1975) for geodesic distance and azimuths on an oblate spheroid.
 * Reference: edwilliams.org/ellipsoid/ellipsoid.html and edwilliams.org/gccalc.htm.
 *
 * Returns std::nullopt if the iterative solver fails to converge (e.g., nearly antipodal points).
 */
template <typename T = double>
[[nodiscard]] inline std::optional<GeodesicInverseResult<T>>
vincenty_inverse(const LatLon<T>& p1, const LatLon<T>& p2,
                 const Ellipsoid<T>& ell = Ellipsoid<T>::wgs84(),
                 T tol = static_cast<T>(1e-12), int max_iter = 200) noexcept {
    static_assert(std::is_floating_point_v<T>, "avform::ellipsoid::vincenty_inverse requires a floating-point type");

    const T a = ell.a;
    const T f = ell.f;
    const T b = ell.b();

    // East-positive longitude difference: lon2_east - lon1_east = (-p2.lon) - (-p1.lon) = p1.lon - p2.lon
    const T L = normalize_lon(p1.lon - p2.lon);

    const T U1 = std::atan((static_cast<T>(1) - f) * std::tan(p1.lat));
    const T U2 = std::atan((static_cast<T>(1) - f) * std::tan(p2.lat));
    const T sin_U1 = std::sin(U1);
    const T cos_U1 = std::cos(U1);
    const T sin_U2 = std::sin(U2);
    const T cos_U2 = std::cos(U2);

    T lambda = L;
    T sin_sigma{};
    T cos_sigma{};
    T sigma{};
    T sin_alpha{};
    T cos_sq_alpha{};
    T cos_2sigma_m{};

    bool converged = false;
    int iter = 0;

    for (iter = 1; iter <= max_iter; ++iter) {
        const T sin_lambda = std::sin(lambda);
        const T cos_lambda = std::cos(lambda);

        const T t1 = cos_U2 * sin_lambda;
        const T t2 = cos_U1 * sin_U2 - sin_U1 * cos_U2 * cos_lambda;
        sin_sigma = std::hypot(t1, t2);
        if (sin_sigma == static_cast<T>(0)) {
            // Coincident points
            return GeodesicInverseResult<T>{static_cast<T>(0), static_cast<T>(0), static_cast<T>(0), iter};
        }

        cos_sigma = sin_U1 * sin_U2 + cos_U1 * cos_U2 * cos_lambda;
        sigma = std::atan2(sin_sigma, cos_sigma);

        sin_alpha = cos_U1 * cos_U2 * sin_lambda / sin_sigma;
        cos_sq_alpha = static_cast<T>(1) - sin_alpha * sin_alpha;

        if (cos_sq_alpha != static_cast<T>(0)) {
            cos_2sigma_m = cos_sigma - (static_cast<T>(2) * sin_U1 * sin_U2 / cos_sq_alpha);
        } else {
            cos_2sigma_m = static_cast<T>(0); // Equatorial line
        }

        const T C = (f / static_cast<T>(16)) * cos_sq_alpha *
                    (static_cast<T>(4) + f * (static_cast<T>(4) - static_cast<T>(3) * cos_sq_alpha));

        const T lambda_prev = lambda;
        lambda = L + (static_cast<T>(1) - C) * f * sin_alpha *
                         (sigma + C * sin_sigma *
                                      (cos_2sigma_m + C * cos_sigma *
                                                          (static_cast<T>(-1) +
                                                           static_cast<T>(2) * cos_2sigma_m * cos_2sigma_m)));

        if (std::abs(lambda - lambda_prev) < tol) {
            converged = true;
            break;
        }
    }

    if (!converged) {
        return std::nullopt;
    }

    const T u_sq = cos_sq_alpha * (a * a - b * b) / (b * b);
    const T A = static_cast<T>(1) +
                (u_sq / static_cast<T>(16384)) *
                    (static_cast<T>(4096) +
                     u_sq * (static_cast<T>(-768) +
                             u_sq * (static_cast<T>(320) - static_cast<T>(175) * u_sq)));
    const T B = (u_sq / static_cast<T>(1024)) *
                (static_cast<T>(256) +
                 u_sq * (static_cast<T>(-128) +
                         u_sq * (static_cast<T>(74) - static_cast<T>(47) * u_sq)));

    const T delta_sigma =
        B * sin_sigma *
        (cos_2sigma_m +
         (B / static_cast<T>(4)) *
             (cos_sigma * (static_cast<T>(-1) + static_cast<T>(2) * cos_2sigma_m * cos_2sigma_m) -
              (B / static_cast<T>(6)) * cos_2sigma_m *
                  (static_cast<T>(-3) + static_cast<T>(4) * sin_sigma * sin_sigma) *
                  (static_cast<T>(-3) + static_cast<T>(4) * cos_2sigma_m * cos_2sigma_m)));

    const T s = b * A * (sigma - delta_sigma);
    const T alpha1 = mod(std::atan2(cos_U2 * std::sin(lambda),
                                    cos_U1 * sin_U2 - sin_U1 * cos_U2 * std::cos(lambda)),
                         constants::two_pi<T>);
    const T alpha2 = mod(std::atan2(cos_U1 * std::sin(lambda),
                                    -sin_U1 * cos_U2 + cos_U1 * sin_U2 * std::cos(lambda)),
                         constants::two_pi<T>);

    return GeodesicInverseResult<T>{s, alpha1, alpha2, iter};
}

/**
 * @brief Vincenty's Direct Formula (1975) for computing destination point and final azimuth
 * given starting point `p1`, initial bearing `alpha1` (radians), and geodesic distance `distance_km`.
 */
template <typename T = double>
[[nodiscard]] inline GeodesicDirectResult<T>
vincenty_direct(const LatLon<T>& p1, T alpha1, T distance_km,
                const Ellipsoid<T>& ell = Ellipsoid<T>::wgs84(),
                T tol = static_cast<T>(1e-12), int max_iter = 200) noexcept {
    static_assert(std::is_floating_point_v<T>, "avform::ellipsoid::vincenty_direct requires a floating-point type");

    const T a = ell.a;
    const T f = ell.f;
    const T b = ell.b();

    const T sin_alpha1 = std::sin(alpha1);
    const T cos_alpha1 = std::cos(alpha1);

    const T tan_U1 = (static_cast<T>(1) - f) * std::tan(p1.lat);
    const T cos_U1 = static_cast<T>(1) / std::sqrt(static_cast<T>(1) + tan_U1 * tan_U1);
    const T sin_U1 = tan_U1 * cos_U1;

    const T sigma1 = std::atan2(tan_U1, cos_alpha1);
    const T sin_alpha = cos_U1 * sin_alpha1;
    const T cos_sq_alpha = static_cast<T>(1) - sin_alpha * sin_alpha;

    const T u_sq = cos_sq_alpha * (a * a - b * b) / (b * b);
    const T A = static_cast<T>(1) +
                (u_sq / static_cast<T>(16384)) *
                    (static_cast<T>(4096) +
                     u_sq * (static_cast<T>(-768) +
                             u_sq * (static_cast<T>(320) - static_cast<T>(175) * u_sq)));
    const T B = (u_sq / static_cast<T>(1024)) *
                (static_cast<T>(256) +
                 u_sq * (static_cast<T>(-128) +
                         u_sq * (static_cast<T>(74) - static_cast<T>(47) * u_sq)));

    T sigma = distance_km / (b * A);
    T sin_sigma{};
    T cos_sigma{};
    T cos_2sigma_m{};
    int iter = 0;

    for (iter = 1; iter <= max_iter; ++iter) {
        cos_2sigma_m = std::cos(static_cast<T>(2) * sigma1 + sigma);
        sin_sigma = std::sin(sigma);
        cos_sigma = std::cos(sigma);

        const T delta_sigma =
            B * sin_sigma *
            (cos_2sigma_m +
             (B / static_cast<T>(4)) *
                 (cos_sigma * (static_cast<T>(-1) + static_cast<T>(2) * cos_2sigma_m * cos_2sigma_m) -
                  (B / static_cast<T>(6)) * cos_2sigma_m *
                      (static_cast<T>(-3) + static_cast<T>(4) * sin_sigma * sin_sigma) *
                      (static_cast<T>(-3) + static_cast<T>(4) * cos_2sigma_m * cos_2sigma_m)));

        const T sigma_prev = sigma;
        sigma = distance_km / (b * A) + delta_sigma;
        if (std::abs(sigma - sigma_prev) < tol) {
            break;
        }
    }

    const T tmp = sin_U1 * sin_sigma - cos_U1 * cos_sigma * cos_alpha1;
    const T lat2 = std::atan2(sin_U1 * cos_sigma + cos_U1 * sin_sigma * cos_alpha1,
                              (static_cast<T>(1) - f) * std::hypot(sin_alpha, tmp));
    const T lambda = std::atan2(sin_sigma * sin_alpha1,
                                cos_U1 * cos_sigma - sin_U1 * sin_sigma * cos_alpha1);
    const T C = (f / static_cast<T>(16)) * cos_sq_alpha *
                (static_cast<T>(4) + f * (static_cast<T>(4) - static_cast<T>(3) * cos_sq_alpha));
    const T L = lambda - (static_cast<T>(1) - C) * f * sin_alpha *
                             (sigma + C * sin_sigma *
                                          (cos_2sigma_m + C * cos_sigma *
                                                              (static_cast<T>(-1) +
                                                               static_cast<T>(2) * cos_2sigma_m * cos_2sigma_m)));

    // Convert East-positive L back to West-positive longitude
    const T lon2 = normalize_lon(p1.lon - L);
    const T alpha2 = mod(std::atan2(sin_alpha, -tmp), constants::two_pi<T>);

    return GeodesicDirectResult<T>{LatLon<T>{lat2, lon2}, alpha2, iter};
}

/**
 * @brief Convenience overload of Vincenty's Direct Formula taking bearing in degrees and distance in nautical miles.
 */
template <typename T = double>
[[nodiscard]] inline GeodesicDirectResult<T>
vincenty_direct_nm(const LatLon<T>& p1, T alpha1_deg, T distance_nm,
                   const Ellipsoid<T>& ell = Ellipsoid<T>::wgs84(),
                   T tol = static_cast<T>(1e-12), int max_iter = 200) noexcept {
    return vincenty_direct(p1, units::deg_to_rad(alpha1_deg), units::nm_to_km(distance_nm), ell, tol, max_iter);
}

// ============================================================================
// Ellipsoidal Rhumb Line Navigation (edwilliams.org/ellipsoid/ellipsoid.html)
// ============================================================================

/**
 * @brief Meridional arc length M(phi) from the equator to geodetic latitude `lat` (radians),
 * expanded to order O(e^6) in kilometers (same unit as `ell.a`).
 */
template <typename T = double>
[[nodiscard]] inline T meridional_distance_km(T lat,
                                              const Ellipsoid<T>& ell = Ellipsoid<T>::wgs84()) noexcept {
    static_assert(std::is_floating_point_v<T>, "avform::ellipsoid::meridional_distance_km requires a floating-point type");

    const T e2 = ell.e_squared();
    const T e4 = e2 * e2;
    const T e6 = e4 * e2;

    const T c0 = static_cast<T>(1) - e2 / static_cast<T>(4) -
                 static_cast<T>(3) * e4 / static_cast<T>(64) -
                 static_cast<T>(5) * e6 / static_cast<T>(256);
    const T c2 = static_cast<T>(3) * e2 / static_cast<T>(8) +
                 static_cast<T>(3) * e4 / static_cast<T>(32) +
                 static_cast<T>(45) * e6 / static_cast<T>(1024);
    const T c4 = static_cast<T>(15) * e4 / static_cast<T>(256) +
                 static_cast<T>(45) * e6 / static_cast<T>(1024);
    const T c6 = static_cast<T>(35) * e6 / static_cast<T>(3072);

    return ell.a * (c0 * lat -
                    c2 * std::sin(static_cast<T>(2) * lat) +
                    c4 * std::sin(static_cast<T>(4) * lat) -
                    c6 * std::sin(static_cast<T>(6) * lat));
}

/**
 * @brief Isometric latitude psi(phi) on the ellipsoid:
 * psi = ln(tan(lat/2 + pi/4)) - (e/2) * ln((1 + e*sin(lat)) / (1 - e*sin(lat)))
 */
template <typename T = double>
[[nodiscard]] inline T isometric_latitude(T lat,
                                          const Ellipsoid<T>& ell = Ellipsoid<T>::wgs84()) noexcept {
    static_assert(std::is_floating_point_v<T>, "avform::ellipsoid::isometric_latitude requires a floating-point type");

    const T e = std::sqrt(ell.e_squared());
    const T e_sin = e * std::sin(lat);
    return std::log(std::tan(lat / static_cast<T>(2) + constants::quarter_pi<T>)) -
           (e / static_cast<T>(2)) * std::log((static_cast<T>(1) + e_sin) / (static_cast<T>(1) - e_sin));
}

template <typename T = double>
struct EllipsoidalRhumbResult {
    T distance_km{}; ///< Rhumb line distance in km
    T course{};      ///< Constant true course in radians [0, 2*pi)

    [[nodiscard]] constexpr T distance_nm() const noexcept { return units::km_to_nm(distance_km); }
    [[nodiscard]] constexpr T course_deg() const noexcept { return units::rad_to_deg(course); }
};

/**
 * @brief Computes shortest rhumb line course and distance on an ellipsoid (crossing 180° meridian if shorter).
 */
template <typename T = double>
[[nodiscard]] inline EllipsoidalRhumbResult<T>
rhumb_inverse(const LatLon<T>& p1, const LatLon<T>& p2,
              const Ellipsoid<T>& ell = Ellipsoid<T>::wgs84(),
              T tol = constants::default_tol<T>) noexcept {
    static_assert(std::is_floating_point_v<T>, "avform::ellipsoid::rhumb_inverse requires a floating-point type");

    const T dlon_east = normalize_lon(p1.lon - p2.lon);
    const T dpsi = isometric_latitude(p2.lat, ell) - isometric_latitude(p1.lat, ell);
    const T tc = mod(std::atan2(dlon_east, dpsi), constants::two_pi<T>);

    T dist_km{};
    if (std::abs(p2.lat - p1.lat) < std::sqrt(tol)) {
        const auto radii = flat_earth::radii_of_curvature(p1.lat, ell);
        dist_km = radii.r2 * std::cos(p1.lat) * std::abs(dlon_east);
    } else {
        const T dm = meridional_distance_km(p2.lat, ell) - meridional_distance_km(p1.lat, ell);
        dist_km = std::abs(dm / std::cos(tc));
    }

    return EllipsoidalRhumbResult<T>{dist_km, tc};
}

} // namespace avform::ellipsoid

#endif // AVFORM_ELLIPSOID_HPP
