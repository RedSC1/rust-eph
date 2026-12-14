// Test-only driver. For daylight cases use Taiyin's public fixed-event API;
// for below-horizon cases use the same solver before visibility clipping.
#include "taiyin/angle.h"
#include "taiyin/apparent_position.h"
#include "taiyin/body_id.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/physical_constants.h"
#include "taiyin/runtime/eclipse_search.h"
#include "taiyin/runtime/runtime.h"
#include "taiyin/runtime/solar_visibility.h"
#include "runtime/eclipse/eclipse_time.h"

#include <iomanip>
#include <iostream>
#include <limits>
#include <string>

namespace taiyin {
namespace runtime {
struct FastApparentCorrectionSeries;
Status probe_local_solar_eclipse_for_search(
    const NativeCalcContext*, SplitJulianDate, double, double, double, uint64_t,
    bool, bool*, SplitJulianDate*, EphemerisEvalDiagnostic*) noexcept;
Status eval_local_topocentric_separation_radii(
    const NativeCalcContext*, SplitJulianDate, uint64_t, double, double, double,
    bool, double*, double*, double*, EphemerisEvalDiagnostic*) noexcept;
Status refine_local_magnitude_maximum(
    const NativeCalcContext*, SplitJulianDate*, uint64_t, double, double, double,
    double, int, EphemerisEvalDiagnostic*) noexcept;
Status solve_local_solar_eclipse_at_tt_with_besselian_seed(
    const NativeCalcContext*, SplitJulianDate, double, double, double, uint64_t,
    SplitJulianDate, const SolarBesselianPolynomial*, FastApparentCorrectionSeries*,
    bool, LocalSolarEclipseResult*, EphemerisEvalDiagnostic*) noexcept;
}
}

template <typename Result>
void emit(taiyin::Status status, const Result& out, taiyin::SplitJulianDate seed,
          taiyin::SplitJulianDate maximum, const taiyin::SplitJulianDate* jd,
          bool write_contacts) {
    using namespace taiyin;
    using namespace taiyin::runtime;
    std::cout << status;
    if (status == TAIYIN_STATUS_OK) {
        std::cout << ' ' << (out.kind & TAIYIN_ECLIPSE_ALL_SOLAR)
                  << ' ' << (maximum - seed) * 86400.0;
        for (size_t i = 0; write_contacts && i < 4; ++i) {
            std::cout << ' ' << (jd[i] - seed) * 86400.0;
        }
        std::cout << ' ' << out.magnitude << ' ' << out.obscuration
                  << ' ' << out.sun_altitude_deg << ' ' << out.duration_seconds;
    }
    std::cout << '\n';
}

template <typename Result>
void emit_circumstances(const Result& result) {
    std::cout << ' ' << result.magnitude << ' ' << result.obscuration
              << ' ' << result.center_separation_deg << ' ' << result.sun_angular_radius_deg
              << ' ' << result.moon_angular_radius_deg << ' ' << result.sun_altitude_deg
              << ' ' << result.sun_azimuth_deg;
}

void emit_explicit_search(taiyin::SplitJulianDate start, taiyin::SplitJulianDate maximum,
                          taiyin::SplitJulianDate visible_maximum,
                          const taiyin::SplitJulianDate* geometric,
                          const taiyin::SplitJulianDate* visible) {
    using namespace taiyin::runtime;
    std::cout << (maximum - start) * 86400.0 << ' '
              << (visible_maximum - start) * 86400.0;
    for (const auto* times : {geometric, visible}) {
        for (size_t i = TAIYIN_LOCAL_SOLAR_CONTACT_C1; i <= TAIYIN_LOCAL_SOLAR_CONTACT_C4; ++i) {
            std::cout << ' ' << (times[i] - start) * 86400.0;
        }
    }
    std::cout << '\n';
}

template <typename Result>
int emit_search(taiyin::Status status, const Result& out, const taiyin::runtime::NativeCalcContext& context,
                taiyin::SplitJulianDate origin, taiyin::SplitJulianDate maximum,
                const taiyin::SplitJulianDate* contacts, int mode,
                double lon, double lat, double height) {
    using namespace taiyin;
    using namespace taiyin::runtime;
    std::cout << status;
    if (status == TAIYIN_STATUS_OK) {
        std::cout << ' ' << out.kind << ' ' << (maximum - origin) * 86400.0;
        for (size_t i = 0; i < TAIYIN_LOCAL_SOLAR_CONTACT_COUNT; ++i)
            std::cout << ' ' << (contacts[i] - origin) * 86400.0;
        std::cout << ' ' << out.magnitude << ' ' << out.obscuration << ' ' << out.sun_altitude_deg
                  << ' ' << out.sunrise_magnitude << ' ' << out.sunset_magnitude;
        SplitJulianDate visible_maximum = maximum;
        if ((out.kind & TAIYIN_ECLIPSE_VISIBLE_AT_OBSERVER) == 0u) {
            NativeCalcContext local = context;
            if (native_context_set_geocentric_observer(&local, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB)
                    != TAIYIN_STATUS_OK) return 6;
            SplitJulianDate tt = maximum;
            if (mode == 5 && eclipse_ut_to_tt(local, maximum, &tt, nullptr, nullptr) != TAIYIN_STATUS_OK)
                return 6;
            SolarRiseSetFastResult horizon;
            if (compute_solar_rise_set_fast_tt(&local, tt, lon, lat, height,
                    TAIYIN_SOLAR_VISIBILITY_LIMB_UPPER, 0, TAIYIN_SOLAR_VISIBILITY_FLAG_NO_REFRACTION,
                    &horizon, nullptr) != TAIYIN_STATUS_OK) return 6;
            const double rise_mag = tt < horizon.rise_jd_tt ? out.sunrise_magnitude : 0.0;
            const double set_mag = tt > horizon.set_jd_tt ? out.sunset_magnitude : 0.0;
            if (rise_mag <= 0.0 && set_mag <= 0.0) return 6;
            visible_maximum = set_mag > rise_mag ? horizon.set_jd_tt : horizon.rise_jd_tt;
            if (mode == 5 && eclipse_tt_to_ut(local, visible_maximum, &visible_maximum, nullptr, nullptr)
                    != TAIYIN_STATUS_OK) return 6;
        }
        std::cout << ' ' << (visible_maximum - origin) * 86400.0;
    }
    std::cout << '\n';
    return 0;
}

int main(int argc, char** argv) {
    using namespace taiyin;
    using namespace taiyin::runtime;
    if (argc < 2 || argc > 4) return 2;
    const std::string root(argv[1]);
    const std::string sun = root + "/sun.opm2";
    const std::string emb = root + "/emb.opm2";
    const std::string moon = root + "/moon.opm2";
    const bool corrections = argc >= 3 && std::string(argv[2]) == "--corrections";
    if (argc == 4 && !corrections) return 2;
    const char* limb = argc == 4 ? argv[3] : (argc == 3 && !corrections ? argv[2] : nullptr);
    const std::string jupiter = root + "/jupiter.opm2";
    const char* paths[] = {sun.c_str(), emb.c_str(), moon.c_str(), jupiter.c_str()};
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = corrections ? 4 : 3;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)) return 3;
    if (limb && load_global_lunar_limb_model(limb) != TAIYIN_STATUS_OK) return 3;

    std::cout << std::setprecision(17);
    int mode;
    int64_t day;
    double fraction, lon, lat, height;
    while (std::cin >> mode >> day >> fraction >> lon >> lat >> height) {
        NativeCalcContext context;
        const NativeObserverLocation site = native_observer_location_degrees(lon, lat, height);
        // Deliberately start with a heliocentric context. The public local
        // solve must choose the barycentric light-time reference itself.
        if (native_context_set_geocentric_observer(&context, TAIYIN_BODY_EARTH, TAIYIN_BODY_SUN) != TAIYIN_STATUS_OK
            || native_context_use_solar_deflector(&context) != TAIYIN_STATUS_OK
            || native_context_set_route_rule(&context, TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
            || native_context_set_delta_t_model(&context, dispatch::DELTA_T_ESTIMATED_DEFAULT,
                dispatch::EPHEMERIS_FAMILY_DE441) != TAIYIN_STATUS_OK
            || native_context_set_observer_location(&context, site)
                != TAIYIN_STATUS_OK) return 4;
        context.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
        ApparentDeflector deflectors[] = {*native_solar_deflector(), ApparentDeflector()};
        if (corrections) {
            deflectors[0].limit = TAIYIN_SOLAR_DEFLECTION_LIMIT;
            deflectors[1].body_id = 5;
            deflectors[1].schwarzschild_radius_au = 2.819e-3 / TAIYIN_AU_KM;
            deflectors[1].limit = 1e-9;
            if (native_context_set_deflectors(&context, deflectors, 2, 0) != TAIYIN_STATUS_OK) return 5;
            context.apparent_options.flags |= TAIYIN_APPARENT_SHAPIRO_DELAY;
        }
        context.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
        context.model_context.precession_model_id = dispatch::PRECESSION_VONDRAK2011;
        context.model_context.nutation_model_id = dispatch::NUTATION_IAU2000B;
        context.eclipse_moon_radius_model_id = dispatch::ECLIPSE_MOON_MEAN;

        const SplitJulianDate seed(day, fraction);
        const uint64_t contacts = TAIYIN_ECLIPSE_INCLUDE_CONTACTS;
        if (mode == 18 || mode == 19 || mode == 20) {
            if (native_context_set_atmosphere_pressure_temperature(&context, 1010.0, 10.0) != TAIYIN_STATUS_OK
                || native_context_set_refraction_model(&context, dispatch::REFRACTION_BENNETT) != TAIYIN_STATUS_OK
                || native_context_set_eclipse_moon_radius_model(&context, dispatch::ECLIPSE_MOON_ALMANAC) != TAIYIN_STATUS_OK)
                return 25;
            if (mode == 18) {
                LocalSolarEclipseResult r;
                const auto status = solve_local_solar_eclipse_at_tt(&context, seed, contacts, &r, nullptr);
                if (status != TAIYIN_STATUS_OK) return 26;
                emit(status, r, seed, r.maximum_jd_tt, r.contact_jd_tt, true);
                std::cout << r.position_angle_c1_deg << ' ' << r.vertex_angle_c1_deg << ' '
                    << r.position_angle_c4_deg << ' ' << r.vertex_angle_c4_deg << '\n';
            } else {
                LocalSolarEclipseSearchResult r;
                const auto flags = contacts | TAIYIN_ECLIPSE_LOCAL_PRECISE_VISIBILITY
                    | (mode == 19 ? TAIYIN_ECLIPSE_LOCAL_REFRACTION : 0u);
                const auto status = search_next_local_solar_eclipse_tt_with_visibility(
                    &context, seed, 0, flags, LocalEclipseVisibility::IncludeInvisible, &r, nullptr);
                if (status != TAIYIN_STATUS_OK) return 27;
                emit_explicit_search(seed, r.geometric.maximum_jd_tt, r.visible_maximum_jd_tt,
                    r.geometric.contact_jd_tt, r.visibility.contact_jd_tt);
            }
        } else if (mode == 16 || mode == 17) {
            LocalSolarEclipseBoundary boundary;
            const auto query = mode == 16 ? compute_local_solar_eclipse_boundary_tt
                                          : compute_local_solar_eclipse_boundary_ut;
            const Status status = query(&context, seed, lon, lat, &boundary, nullptr);
            if (status != TAIYIN_STATUS_OK) return 22;
            std::cout << boundary.center_kind << ' ' << boundary.umbra_width_km
                << ' ' << boundary.center_longitude_deg << ' ' << boundary.center_latitude_deg
                << ' ' << boundary.penumbra_north_longitude_deg << ' ' << boundary.penumbra_north_latitude_deg
                << ' ' << boundary.penumbra_south_longitude_deg << ' ' << boundary.penumbra_south_latitude_deg
                << ' ' << boundary.umbra_north_longitude_deg << ' ' << boundary.umbra_north_latitude_deg
                << ' ' << boundary.umbra_south_longitude_deg << ' ' << boundary.umbra_south_latitude_deg
                << '\n';
        } else if (mode == 15) {
            if (!limb || native_context_set_geocentric_observer(&context, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB)
                    != TAIYIN_STATUS_OK) return 21;
            double separation, sun_radius, moon_radius;
            if (eval_local_topocentric_separation_radii(&context, seed, TAIYIN_ECLIPSE_LUNAR_LIMB_CORRECTION,
                    lon * TAIYIN_PI / 180.0, lat * TAIYIN_PI / 180.0, height, false,
                    &separation, &sun_radius, &moon_radius, nullptr) != TAIYIN_STATUS_OK) return 22;
            std::cout << separation << ' ' << sun_radius << ' ' << moon_radius << '\n';
        } else if (mode == 14) {
            // Diagnose millisecond differences on a rough limb with shared seeds.
            SplitJulianDate rust_seed;
            int64_t rust_day;
            double rust_fraction;
            if (!limb || !(std::cin >> rust_day >> rust_fraction)
                || native_context_set_geocentric_observer(&context, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB)
                    != TAIYIN_STATUS_OK) return 18;
            rust_seed = SplitJulianDate(rust_day, rust_fraction);
            const auto flags = TAIYIN_ECLIPSE_LUNAR_LIMB_CORRECTION | TAIYIN_ECLIPSE_EXCLUDE_PENUMBRAL;
            SplitJulianDate cpp_seed;
            bool possible;
            if (probe_local_solar_eclipse_for_search(&context, seed, lon, lat, height, flags,
                    false, &possible, &cpp_seed, nullptr) != TAIYIN_STATUS_OK || !possible) return 19;
            std::cout << (cpp_seed - seed) * 86400.0;
            for (const auto& local_seed : {cpp_seed, rust_seed}) {
                auto peak = local_seed;
                if (refine_local_magnitude_maximum(&context, &peak, flags,
                    lon * TAIYIN_PI / 180.0, lat * TAIYIN_PI / 180.0, height,
                    1.0 / 96.0, 10, nullptr) != TAIYIN_STATUS_OK) return 20;
                std::cout << ' ' << (peak - seed) * 86400.0;
            }
            for (int iterations = 1; iterations <= 10; ++iterations) {
                auto peak = rust_seed;
                if (refine_local_magnitude_maximum(&context, &peak, flags,
                    lon * TAIYIN_PI / 180.0, lat * TAIYIN_PI / 180.0, height,
                    1.0 / 96.0, iterations, nullptr) != TAIYIN_STATUS_OK) return 23;
                std::cout << ' ' << (peak - seed) * 86400.0;
            }
            std::cout << '\n';
        } else if (mode == 12 || mode == 13) {
            if (!limb) return 18;
            const auto flags = contacts | TAIYIN_ECLIPSE_LUNAR_LIMB_CORRECTION;
            if (mode == 12) {
                if (native_context_set_geocentric_observer(&context, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB)
                        != TAIYIN_STATUS_OK) return 19;
                LocalSolarEclipseResult out{};
                const auto status = solve_local_solar_eclipse_at_tt_with_besselian_seed(
                    &context, seed, lon, lat, height, flags,
                    SplitJulianDate(0, std::numeric_limits<double>::quiet_NaN()),
                    nullptr, nullptr, false, &out, nullptr);
                emit(status, out, seed, out.maximum_jd_tt, out.contact_jd_tt, true);
            } else {
                LocalSolarEclipseResultUt out{};
                const auto status = solve_local_solar_eclipse_at_ut(&context, seed, flags, &out, nullptr);
                emit(status, out, seed, out.maximum_jd_ut, out.contact_jd_ut, true);
            }
        } else if (mode == 10 || mode == 11) {
            if (native_context_set_geocentric_observer(&context, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB)
                    != TAIYIN_STATUS_OK) return 14;
            SolarEclipseWhere out;
            const auto where = mode == 10 ? compute_solar_eclipse_where_tt : compute_solar_eclipse_where_ut;
            if (where(&context, seed, 0, &out, nullptr) != TAIYIN_STATUS_OK) return 15;
            std::cout << (out.jd_tt - seed) * 86400.0 << ' ' << (out.jd_ut - seed) * 86400.0;
            const SolarEclipsePathPoint points[] = {out.center_line, out.penumbral_north_limit,
                out.penumbral_south_limit, out.north_limit, out.south_limit};
            for (const auto& point : points) {
                std::cout << ' ' << point.longitude_deg << ' ' << point.latitude_deg;
            }
            const LocalSolarEclipseCircumstances center = {out.jd_tt, out.magnitude, out.obscuration,
                out.center_separation_deg, out.sun_angular_radius_deg, out.moon_angular_radius_deg,
                out.center_line.sun_altitude_deg, out.center_line.sun_azimuth_deg};
            emit_circumstances(center);
            if (native_context_set_observer_location(&context, site) != TAIYIN_STATUS_OK) return 14;
            if (mode == 10) {
                LocalSolarEclipseCircumstances how;
                if (compute_local_solar_circumstances_tt(&context, seed, &how, nullptr)
                        != TAIYIN_STATUS_OK) return 16;
                emit_circumstances(how);
            } else {
                LocalSolarEclipseCircumstancesUt how;
                if (compute_local_solar_circumstances_ut(&context, seed, &how, nullptr)
                        != TAIYIN_STATUS_OK) return 17;
                emit_circumstances(how);
            }
            std::cout << '\n';
        } else if ((mode >= 6 && mode <= 9) || (mode >= 22 && mode <= 25)) {
            const auto visibility = (mode & 3) < 2 ? LocalEclipseVisibility::IncludeInvisible
                                              : LocalEclipseVisibility::VisibleOnly;
            const auto flags = contacts | (corrections ? TAIYIN_ECLIPSE_LOCAL_PRECISE_VISIBILITY : 0u)
                | (limb ? TAIYIN_ECLIPSE_LUNAR_LIMB_CORRECTION : 0u)
                | (mode >= 22 ? TAIYIN_ECLIPSE_BACKWARD : 0u);
            if (mode & 1) {
                LocalSolarEclipseSearchResultUt out;
                const auto status = search_next_local_solar_eclipse_ut_with_visibility(
                    &context, seed, 0, flags, visibility, &out, nullptr);
                if (status != TAIYIN_STATUS_OK) return 12;
                emit_explicit_search(seed, out.geometric.maximum_jd_ut, out.visible_maximum_jd_ut,
                                     out.geometric.contact_jd_ut, out.visibility.contact_jd_ut);
            } else {
                LocalSolarEclipseSearchResult out;
                const auto status = search_next_local_solar_eclipse_tt_with_visibility(
                    &context, seed, 0, flags, visibility, &out, nullptr);
                if (status != TAIYIN_STATUS_OK) return 13;
                emit_explicit_search(seed, out.geometric.maximum_jd_tt, out.visible_maximum_jd_tt,
                                     out.geometric.contact_jd_tt, out.visibility.contact_jd_tt);
            }
        } else if (mode == 5) {
            LocalSolarEclipseResultUt out{};
            const auto status = search_next_local_solar_eclipse_ut(&context, seed, 0, contacts, &out, nullptr);
            const int failure = emit_search(status, out, context, seed, out.maximum_jd_ut, out.contact_jd_ut,
                                            mode, lon, lat, height);
            if (failure) return failure;
        } else if (mode == 4) {
            LocalSolarEclipseResult out{};
            const auto status = search_next_local_solar_eclipse_tt(&context, seed, 0, contacts, &out, nullptr);
            const int failure = emit_search(status, out, context, seed, out.maximum_jd_tt, out.contact_jd_tt,
                                            mode, lon, lat, height);
            if (failure) return failure;
        } else if (mode == 1) {
            LocalSolarEclipseResultUt out{};
            const auto status = solve_local_solar_eclipse_at_ut(&context, seed, contacts, &out, nullptr);
            emit(status, out, seed, out.maximum_jd_ut, out.contact_jd_ut, true);
        } else {
            LocalSolarEclipseResult out{};
            Status status;
            if (mode == 0) {
                // An old offset must be ignored, not accumulated with the
                // site parallax. Use an exaggerated one to catch leakage.
                CartesianState old_offset{};
                old_offset.position_au.x = 0.01;
                if (native_context_set_topocentric_observer_offset(&context, old_offset) != TAIYIN_STATUS_OK)
                    return 5;
                status = solve_local_solar_eclipse_at_tt(&context, seed, contacts, &out, nullptr);
            } else {
                // Mode 2 bypasses clipping, mode 3 skips contacts for a known
                // miss. C++ otherwise still tries to bracket exterior roots.
                const auto flags = mode == 2 ? contacts : TAIYIN_ECLIPSE_BACKWARD;
                if (native_context_set_geocentric_observer(&context, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB)
                        != TAIYIN_STATUS_OK
                    || native_context_set_observer_location(&context, site) != TAIYIN_STATUS_OK)
                    return 5;
                status = solve_local_solar_eclipse_at_tt_with_besselian_seed(
                    &context, seed, lon, lat, height, flags,
                    SplitJulianDate(0, std::numeric_limits<double>::quiet_NaN()),
                    nullptr, nullptr, false, &out, nullptr);
            }
            emit(status, out, seed, out.maximum_jd_tt, out.contact_jd_tt, mode != 3);
        }
    }
}
