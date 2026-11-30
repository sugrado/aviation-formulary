#ifndef AVFORM_COMPASS_HPP
#define AVFORM_COMPASS_HPP

#include "core.hpp"
#include "units.hpp"

namespace avform::compass {

// ============================================================================
// Variation and Deviation Conversions (edwilliams.org/compass/compass.html)
// Convention: West variation / deviation is positive (+), East is negative (-).
// Mnemonic: "East is least, West is best" (Magnetic = True + Variation_W)
// ============================================================================

template <typename T = double>
[[nodiscard]] inline T true_to_magnetic(T true_rad, T variation_west_rad) noexcept {
    static_assert(std::is_floating_point_v<T>, "avform::compass::true_to_magnetic requires a floating-point type");
    return normalize_course(true_rad + variation_west_rad);
}

template <typename T = double>
[[nodiscard]] inline T magnetic_to_true(T magnetic_rad, T variation_west_rad) noexcept {
    static_assert(std::is_floating_point_v<T>, "avform::compass::magnetic_to_true requires a floating-point type");
    return normalize_course(magnetic_rad - variation_west_rad);
}

template <typename T = double>
[[nodiscard]] inline T magnetic_to_compass(T magnetic_rad, T deviation_west_rad) noexcept {
    static_assert(std::is_floating_point_v<T>, "avform::compass::magnetic_to_compass requires a floating-point type");
    return normalize_course(magnetic_rad + deviation_west_rad);
}

template <typename T = double>
[[nodiscard]] inline T compass_to_magnetic(T compass_rad, T deviation_west_rad) noexcept {
    static_assert(std::is_floating_point_v<T>, "avform::compass::compass_to_magnetic requires a floating-point type");
    return normalize_course(compass_rad - deviation_west_rad);
}

template <typename T = double>
[[nodiscard]] inline T true_to_magnetic_deg(T true_deg, T variation_west_deg) noexcept {
    static_assert(std::is_floating_point_v<T>, "avform::compass::true_to_magnetic_deg requires a floating-point type");
    return mod(true_deg + variation_west_deg, static_cast<T>(360));
}

template <typename T = double>
[[nodiscard]] inline T magnetic_to_true_deg(T magnetic_deg, T variation_west_deg) noexcept {
    static_assert(std::is_floating_point_v<T>, "avform::compass::magnetic_to_true_deg requires a floating-point type");
    return mod(magnetic_deg - variation_west_deg, static_cast<T>(360));
}

template <typename T = double>
[[nodiscard]] inline T magnetic_to_compass_deg(T magnetic_deg, T deviation_west_deg) noexcept {
    static_assert(std::is_floating_point_v<T>, "avform::compass::magnetic_to_compass_deg requires a floating-point type");
    return mod(magnetic_deg + deviation_west_deg, static_cast<T>(360));
}

template <typename T = double>
[[nodiscard]] inline T compass_to_magnetic_deg(T compass_deg, T deviation_west_deg) noexcept {
    static_assert(std::is_floating_point_v<T>, "avform::compass::compass_to_magnetic_deg requires a floating-point type");
    return mod(compass_deg - deviation_west_deg, static_cast<T>(360));
}

// ============================================================================
// Magnetic Dip Errors: Turning Error & Acceleration Error
// Reference: edwilliams.org/compass/compass.html
// ============================================================================

template <typename T = double>
struct CompassErrorResult {
    static_assert(std::is_floating_point_v<T>, "avform::compass::CompassErrorResult requires a floating-point type");

    T compass_heading{}; ///< Indicated compass heading H_C in radians [0, 2*pi)
    T error{};           ///< Signed heading error (H_C - H_M) normalized to [-pi, pi)

    [[nodiscard]] constexpr T compass_heading_deg() const noexcept { return units::rad_to_deg(compass_heading); }
    [[nodiscard]] constexpr T error_deg() const noexcept { return units::rad_to_deg(error); }
};

/**
 * @brief Critical bank angle (in radians) at which the compass card hangs up / reverses on E/W headings:
 * theta_crit = pi/2 - |dip|
 */
template <typename T = double>
[[nodiscard]] inline T critical_bank_angle(T dip_rad) noexcept {
    static_assert(std::is_floating_point_v<T>, "avform::compass::critical_bank_angle requires a floating-point type");
    return constants::half_pi<T> - std::abs(dip_rad);
}

/**
 * @brief Computes indicated magnetic compass heading during a coordinated turn (Northerly Turning Error).
 *
 * @param mag_heading_rad True magnetic heading H_M in radians
 * @param bank_rad Bank angle theta in radians (positive = right bank, negative = left bank)
 * @param dip_rad Magnetic dip (inclination) angle mu in radians (positive = Northern Hemisphere downward dip)
 *
 * Formula:
 *   H_C = mod(atan2(sin(H_M)*cos(theta) - tan(mu)*sin(theta), cos(H_M)), 2*pi)
 */
template <typename T = double>
[[nodiscard]] inline CompassErrorResult<T>
turning_error(T mag_heading_rad, T bank_rad, T dip_rad) noexcept {
    static_assert(std::is_floating_point_v<T>, "avform::compass::turning_error requires a floating-point type");
    const T y = std::sin(mag_heading_rad) * std::cos(bank_rad) -
                std::tan(dip_rad) * std::sin(bank_rad);
    const T x = std::cos(mag_heading_rad);
    const T hc = mod(std::atan2(y, x), constants::two_pi<T>);
    const T err = normalize_lon(hc - mag_heading_rad);
    return CompassErrorResult<T>{hc, err};
}

/**
 * @brief Convenience overload of turning_error taking angles in degrees.
 */
template <typename T = double>
[[nodiscard]] inline CompassErrorResult<T>
turning_error_deg(T mag_heading_deg, T bank_deg, T dip_deg) noexcept {
    return turning_error(units::deg_to_rad(mag_heading_deg),
                         units::deg_to_rad(bank_deg),
                         units::deg_to_rad(dip_deg));
}

/**
 * @brief Computes indicated magnetic compass heading under longitudinal acceleration (ANDS error).
 *
 * @param mag_heading_rad True magnetic heading H_M in radians
 * @param accel_g Longitudinal acceleration in units of g (positive = accelerating, negative = decelerating)
 * @param dip_rad Magnetic dip (inclination) angle mu in radians (positive = Northern Hemisphere downward dip)
 *
 * Formulas:
 *   lambda = atan(a)
 *   H_C = mod(atan2(sin(H_M), cos(H_M)*cos(lambda) + tan(mu)*sin(lambda)), 2*pi)
 */
template <typename T = double>
[[nodiscard]] inline CompassErrorResult<T>
acceleration_error(T mag_heading_rad, T accel_g, T dip_rad) noexcept {
    static_assert(std::is_floating_point_v<T>, "avform::compass::acceleration_error requires a floating-point type");
    const T lambda = std::atan(accel_g);
    const T y = std::sin(mag_heading_rad);
    const T x = std::cos(mag_heading_rad) * std::cos(lambda) +
                std::tan(dip_rad) * std::sin(lambda);
    const T hc = mod(std::atan2(y, x), constants::two_pi<T>);
    const T err = normalize_lon(hc - mag_heading_rad);
    return CompassErrorResult<T>{hc, err};
}

/**
 * @brief Convenience overload of acceleration_error taking heading and dip angle in degrees.
 */
template <typename T = double>
[[nodiscard]] inline CompassErrorResult<T>
acceleration_error_deg(T mag_heading_deg, T accel_g, T dip_deg) noexcept {
    return acceleration_error(units::deg_to_rad(mag_heading_deg),
                              accel_g,
                              units::deg_to_rad(dip_deg));
}

} // namespace avform::compass

#endif // AVFORM_COMPASS_HPP
