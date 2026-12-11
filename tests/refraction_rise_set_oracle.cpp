// Test-only Taiyin reference for refraction samples and geometric horizon events.
#include "taiyin/body_id.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/observer.h"
#include "taiyin/runtime/moon_visibility.h"
#include "taiyin/runtime/observed_position.h"
#include "taiyin/runtime/runtime.h"
#include "taiyin/runtime/solar_visibility.h"
#include "runtime/core/native_context_checks.h"
#include "runtime/eclipse/eclipse_time.h"
#include "runtime/visibility/visibility_sampling_internal.h"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::runtime;

struct HorizonResult {
    Status status;
    int state;
    double seconds;
};

template <typename Event>
HorizonResult horizon_result(Status status, const Event& result, SplitJulianDate start) {
    return {status, result.altitude_state,
        split_julian_date_is_finite(result.jd_ut) ? (result.jd_ut - start) * 86400.0 : NAN};
}

int main(int argc, char** argv) {
    if (argc != 2) return 1;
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

    std::cout << std::setprecision(17);
    int kind, model;
    double pressure, temp, humidity, wavelength;
    while (std::cin >> kind >> model >> pressure >> temp >> humidity >> wavelength) {
        NativeAtmosphere atmosphere;
        atmosphere.pressure_mbar = pressure;
        atmosphere.temperature_celsius = temp;
        atmosphere.relative_humidity = humidity;
        atmosphere.wavelength_micrometer = wavelength;
        if (native_context_set_atmosphere(&ctx, atmosphere) != TAIYIN_STATUS_OK
            || native_context_set_refraction_model(&ctx, model) != TAIYIN_STATUS_OK) return 4;
        if (kind <= 1) {
            double altitude, apparent;
            if (!(std::cin >> altitude)) return 5;
            if (kind == 0) {
                RefractionModel builtin;
                if (!native_refraction_model_from_id(model, &builtin)) return 6;
                apparent = altitude + atmospheric_refraction_rad(
                    altitude, pressure, temp, humidity / 100.0, wavelength, builtin);
            } else if (visibility_apply_refraction_from_context(
                    &ctx, altitude, TAIYIN_OBSERVED_STRICT_METEOROLOGY, &apparent) != TAIYIN_STATUS_OK) {
                return 7;
            }
            std::cout << apparent << '\n';
            continue;
        }
        int target, event, limb;
        int64_t day;
        double frac, span, lon, lat, height, horizon;
        if (!(std::cin >> target >> event >> limb >> day >> frac >> span >> lon >> lat >> height >> horizon))
            return 8;
        const SplitJulianDate start(day, frac), end = start + span;
        if (native_context_set_observer_location(&ctx, native_observer_location_degrees(lon, lat, height))
                != TAIYIN_STATUS_OK) return 9;
        const uint64_t solar_flags = TAIYIN_SOLAR_VISIBILITY_FLAG_REFRACTION | TAIYIN_SOLAR_VISIBILITY_STRICT_METEOROLOGY;
        if (kind == 3) {
            SplitJulianDate tt;
            if (eclipse_ut_to_tt(ctx, start, &tt, nullptr, nullptr) != TAIYIN_STATUS_OK) return 10;
            SolarRiseSetFastResult result;
            const auto status = compute_solar_rise_set_fast_tt(
                &ctx, tt, lon, lat, height, limb, horizon, solar_flags, &result, nullptr);
            std::cout << status;
            for (auto t : {result.rise_jd_tt, result.set_jd_tt}) {
                SplitJulianDate u;
                if (!split_julian_date_is_finite(t)) std::cout << " nan";
                else if (eclipse_tt_to_ut(ctx, t, &u, nullptr, nullptr) != TAIYIN_STATUS_OK) return 11;
                else std::cout << ' ' << (u - start) * 86400.0;
            }
            std::cout << '\n';
        } else {
            HorizonResult result;
            if (target == TAIYIN_BODY_SUN) {
                SolarVisibilityEventResult event_result;
                const auto status = search_solar_rise_set_at_horizon_ut(
                    &ctx, start, end, event, limb, horizon, solar_flags, &event_result, nullptr);
                result = horizon_result(status, event_result, start);
            } else {
                MoonVisibilityEventResult event_result;
                const auto status = search_moon_rise_set_at_horizon_ut(
                    &ctx, start, end, event, limb, horizon,
                    TAIYIN_MOON_VISIBILITY_FLAG_REFRACTION | TAIYIN_MOON_VISIBILITY_STRICT_METEOROLOGY,
                    &event_result, nullptr);
                result = horizon_result(status, event_result, start);
            }
            std::cout << result.status << ' ' << result.state << ' ' << result.seconds << '\n';
        }
    }
    return std::cin.eof() ? 0 : 12;
}
