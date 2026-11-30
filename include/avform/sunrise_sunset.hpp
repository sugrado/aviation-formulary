#ifndef AVFORM_SUNRISE_SUNSET_HPP
#define AVFORM_SUNRISE_SUNSET_HPP

#include "core.hpp"
#include "units.hpp"

namespace avform::sunrise_sunset {

/**
 * @brief Standard solar zenith angles (in degrees) from Almanac for Computers, 1990
 * (edwilliams.org/sunrise_sunset_algorithm.htm).
 */
namespace zenith_deg {

template <typename T = double>
inline constexpr T official = static_cast<T>(90.0L + 50.0L / 60.0L); ///< 90 deg 50 min

template <typename T = double>
inline constexpr T civil = static_cast<T>(96.0); ///< 96 deg

template <typename T = double>
inline constexpr T nautical = static_cast<T>(102.0); ///< 102 deg

template <typename T = double>
inline constexpr T astronomical = static_cast<T>(108.0); ///< 108 deg

} // namespace zenith_deg

enum class SolarEventType {
    Sunrise,
    Sunset
};

enum class SolarEventStatus {
    Normal,
    NeverRises, ///< Polar night (cos(H) > 1)
    NeverSets   ///< Midnight sun (cos(H) < -1)
};

template <typename T = double>
struct SolarEventResult {
    static_assert(std::is_floating_point_v<T>, "avform::sunrise_sunset::SolarEventResult requires a floating-point type");

    SolarEventStatus status{SolarEventStatus::Normal};
    std::optional<T> utc_hours{};   ///< Event time in UTC hours [0, 24)
    std::optional<T> local_hours{}; ///< Event time in local hours [0, 24) after applying local_offset_hours
    int day_of_year{};
    T mean_anomaly_deg{};
    T true_longitude_deg{};
    T right_ascension_hours{};
    T cos_local_hour_angle{};
};

/**
 * @brief Calculates the day of the year (1..366) using the USNO Almanac for Computers formula.
 */
[[nodiscard]] constexpr int day_of_year(int year, int month, int day) noexcept {
    const int n1 = (275 * month) / 9;
    const int n2 = (month + 9) / 12;
    const int n3 = 1 + ((year - 4 * (year / 4) + 2) / 3);
    return n1 - (n2 * n3) + day - 30;
}

/**
 * @brief Computes sunrise or sunset time using the USNO Almanac for Computers (1990) algorithm
 * hosted at edwilliams.org/sunrise_sunset_algorithm.htm.
 *
 * @param year Calendar year (e.g. 1990)
 * @param month Calendar month (1..12)
 * @param day Calendar day of month (1..31)
 * @param location Geographic position (`LatLon<T>`, North +, West + per Formulary convention;
 *                 internally converted to East-positive longitude as required by the USNO algorithm)
 * @param event Sunrise or Sunset
 * @param zenith_degrees Solar zenith angle in degrees (default: official 90 deg 50 min)
 * @param local_offset_hours Local timezone offset from UTC in hours (e.g. -4 for EDT, +3 for TRT)
 */
template <typename T = double>
[[nodiscard]] inline SolarEventResult<T>
compute_event(int year, int month, int day, const LatLon<T>& location,
              SolarEventType event,
              T zenith_degrees = zenith_deg::official<T>,
              T local_offset_hours = static_cast<T>(0)) noexcept {
    static_assert(std::is_floating_point_v<T>, "avform::sunrise_sunset::compute_event requires a floating-point type");

    SolarEventResult<T> res{};

    // 1. Day of the year
    const int n = day_of_year(year, month, day);
    res.day_of_year = n;

    // 2. Longitude to hour value (USNO algorithm uses East-positive longitude)
    const T lon_east_deg = location.lon_east_deg();
    const T lng_hour = lon_east_deg / static_cast<T>(15);
    const T base_hour = (event == SolarEventType::Sunrise) ? static_cast<T>(6) : static_cast<T>(18);
    const T t = static_cast<T>(n) + ((base_hour - lng_hour) / static_cast<T>(24));

    // 3. Sun's mean anomaly (degrees)
    const T m = (static_cast<T>(0.9856) * t) - static_cast<T>(3.289);
    res.mean_anomaly_deg = m;

    // 4. Sun's true longitude (degrees, normalized to [0, 360))
    const T m_rad = units::deg_to_rad(m);
    const T l_raw = m + (static_cast<T>(1.916) * std::sin(m_rad)) +
                    (static_cast<T>(0.020) * std::sin(static_cast<T>(2) * m_rad)) +
                    static_cast<T>(282.634);
    const T l = mod(l_raw, static_cast<T>(360));
    res.true_longitude_deg = l;

    // 5. Sun's right ascension (adjusted to same quadrant as L, then converted to hours)
    const T l_rad = units::deg_to_rad(l);
    T ra = mod(units::rad_to_deg(std::atan(static_cast<T>(0.91764) * std::tan(l_rad))),
               static_cast<T>(360));
    const T l_quadrant = std::floor(l / static_cast<T>(90)) * static_cast<T>(90);
    const T ra_quadrant = std::floor(ra / static_cast<T>(90)) * static_cast<T>(90);
    ra = (ra + (l_quadrant - ra_quadrant)) / static_cast<T>(15);
    res.right_ascension_hours = ra;

    // 6. Sun's declination
    const T sin_dec = static_cast<T>(0.39782) * std::sin(l_rad);
    const T cos_dec = std::cos(asin_safe(sin_dec));

    // 7. Sun's local hour angle
    const T cos_h = (std::cos(units::deg_to_rad(zenith_degrees)) - (sin_dec * std::sin(location.lat))) /
                    (cos_dec * std::cos(location.lat));
    res.cos_local_hour_angle = cos_h;

    if (cos_h > static_cast<T>(1)) {
        res.status = SolarEventStatus::NeverRises;
        return res;
    }
    if (cos_h < static_cast<T>(-1)) {
        res.status = SolarEventStatus::NeverSets;
        return res;
    }

    const T acos_h_deg = units::rad_to_deg(acos_safe(cos_h));
    const T h_deg = (event == SolarEventType::Sunrise)
                        ? (static_cast<T>(360) - acos_h_deg)
                        : acos_h_deg;
    const T h = h_deg / static_cast<T>(15);

    // 8. Local mean time of rising/setting
    const T local_mean_t = h + ra - (static_cast<T>(0.06571) * t) - static_cast<T>(6.622);

    // 9. Adjust back to UTC [0, 24)
    const T ut = mod(local_mean_t - lng_hour, static_cast<T>(24));
    res.status = SolarEventStatus::Normal;
    res.utc_hours = ut;

    // 10. Convert to local time zone [0, 24)
    res.local_hours = mod(ut + local_offset_hours, static_cast<T>(24));
    return res;
}

template <typename T = double>
[[nodiscard]] inline SolarEventResult<T>
sunrise(int year, int month, int day, const LatLon<T>& location,
        T zenith_degrees = zenith_deg::official<T>,
        T local_offset_hours = static_cast<T>(0)) noexcept {
    return compute_event(year, month, day, location, SolarEventType::Sunrise, zenith_degrees, local_offset_hours);
}

template <typename T = double>
[[nodiscard]] inline SolarEventResult<T>
sunset(int year, int month, int day, const LatLon<T>& location,
       T zenith_degrees = zenith_deg::official<T>,
       T local_offset_hours = static_cast<T>(0)) noexcept {
    return compute_event(year, month, day, location, SolarEventType::Sunset, zenith_degrees, local_offset_hours);
}

} // namespace avform::sunrise_sunset

#endif // AVFORM_SUNRISE_SUNSET_HPP
