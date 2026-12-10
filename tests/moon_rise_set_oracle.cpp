// OPM2 Moon horizon oracle. Link Taiyin's release static library and include
// its include/ and src/ directories. No external ephemeris is consulted.
#include "taiyin/body_id.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/runtime/runtime.h"
#include "taiyin/runtime/solar_visibility.h"
#include "runtime/eclipse/eclipse_time.h"
#include "runtime/visibility/moon_visibility_internal.h"

#include <chrono>
#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::runtime;

int main(int argc, char** argv) {
    if (argc != 2 && argc != 3) return 1;
    const bool solar = argc == 3 && std::string(argv[2]) == "sun";
    const std::string root(argv[1]);
    const std::string sun = root + "/sun.opm2", emb = root + "/emb.opm2", moon = root + "/moon.opm2";
    const char* paths[] = {sun.c_str(), emb.c_str(), moon.c_str()};
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = 3;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)) return 2;

    NativeCalcContext ctx;
    if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
        || native_context_set_delta_t_model(&ctx, dispatch::DELTA_T_ESTIMATED_DEFAULT,
            dispatch::EPHEMERIS_FAMILY_DE441) != TAIYIN_STATUS_OK) return 3;
    ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    ctx.model_context.precession_model_id = dispatch::PRECESSION_VONDRAK2011;
    ctx.model_context.nutation_model_id = dispatch::NUTATION_IAU2000B;

    using Clock = std::chrono::steady_clock;
    using Micros = std::chrono::duration<double, std::micro>;
    int64_t day;
    int dir, limb, refract;
    double frac, span, lon, lat;
    std::cout << std::setprecision(17);
    while (std::cin >> day >> frac >> span >> lon >> lat >> dir >> limb >> refract) {
        const SplitJulianDate start(day, frac), end = start + span / 86400.0;
        if (native_context_set_observer_location(&ctx, native_observer_location_degrees(lon, lat, 0)) != TAIYIN_STATUS_OK
            || native_context_set_atmosphere_pressure_temperature(&ctx, 1010., 10.) != TAIYIN_STATUS_OK) return 4;
        if (solar) {
            SplitJulianDate center_tt;
            if (eclipse_ut_to_tt(ctx, start, &center_tt, nullptr, nullptr) != TAIYIN_STATUS_OK) return 6;
            SolarRiseSetFastResult result;
            const auto t0 = Clock::now();
            const auto status = compute_solar_rise_set_fast_tt(&ctx, center_tt, lon, lat, 0., limb, 0.,
                refract ? TAIYIN_SOLAR_VISIBILITY_FLAG_REFRACTION : TAIYIN_SOLAR_VISIBILITY_FLAG_NO_REFRACTION,
                &result, nullptr);
            const auto t1 = Clock::now();
            if (status != TAIYIN_STATUS_OK) return 7;
            for (const auto& tt : {result.rise_jd_tt, result.set_jd_tt}) {
                SplitJulianDate ut;
                if (!split_julian_date_is_finite(tt)) std::cout << "nan ";
                else if (eclipse_tt_to_ut(ctx, tt, &ut, nullptr, nullptr) != TAIYIN_STATUS_OK) return 8;
                else std::cout << (ut - start) * 86400.0 << ' ';
            }
            std::cout << result.sample_count << ' ' << Micros(t1 - t0).count() << '\n';
            continue;
        }
        const auto refraction = refract ? TAIYIN_MOON_VISIBILITY_FLAG_REFRACTION : 0u;
        const auto flags = refract ? refraction : TAIYIN_MOON_VISIBILITY_FLAG_NO_REFRACTION;
        auto legacy_context = ctx;
        VisibilityAltitudeSearchResult legacy;
        MoonVisibilityEventResult current;
        const auto t0 = Clock::now();
        const auto prev = moon_visibility_search_rise_set_at_horizon_ut(
            &legacy_context, start, end, dir, limb, 0, refraction, &legacy, nullptr);
        const auto t1 = Clock::now();
        const auto next = search_moon_rise_set_ut(&ctx, start, end, dir, limb, flags, &current, nullptr);
        const auto t2 = Clock::now();
        const double old_time = legacy.altitude_state == TAIYIN_MOON_VISIBILITY_ALTITUDE_STATE_CROSSES
            ? (legacy.jd_ut - start) * 86400.0 : 0.0;
        const double new_time = current.altitude_state == TAIYIN_MOON_VISIBILITY_ALTITUDE_STATE_CROSSES
            ? (current.jd_ut - start) * 86400.0 : 0.0;
        std::cout << prev << ' ' << next << ' ' << legacy.altitude_state << ' ' << current.altitude_state
            << ' ' << old_time << ' ' << new_time << ' ' << legacy.sample_count << ' ' << current.sample_count
            << ' ' << Micros(t1 - t0).count() << ' ' << Micros(t2 - t1).count() << '\n';
    }
    return std::cin.eof() ? 0 : 5;
}
