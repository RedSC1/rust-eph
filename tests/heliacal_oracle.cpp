// Test only: the native Taiyin instantaneous heliacal profiles, using
// exactly the same DE441 OPM2 shard and TSC1 catalog as the Rust test.
#include "taiyin/body_id.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/runtime/heliacal_visibility.h"
#include "taiyin/runtime/runtime.h"
#include "taiyin/runtime/star_position.h"

#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::runtime;

int main(int argc, char** argv) {
    const bool search = argc == 4 && std::string(argv[3]) == "search";
    if (argc != 3 && !search) return 1;
    const std::string root(argv[1]);
    const std::string files[] = {
        root + "/sun.opm2", root + "/emb.opm2", root + "/moon.opm2", root + "/venus.opm2"
    };
    const char* paths[] = {files[0].c_str(), files[1].c_str(), files[2].c_str(), files[3].c_str()};
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = 4;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)
        || add_global_tsc1_star_catalog(argv[2]) != TAIYIN_STATUS_OK) return 2;

    std::cout << std::setprecision(17);
    std::string name;
    int mode;
    int64_t day;
    double frac, lon, lat, height;
    while (std::cin >> name >> mode >> day >> frac >> lon >> lat >> height) {
        int kind = 0;
        double max_days = 0.0;
        if (search && !(std::cin >> kind >> max_days)) return 7;
        NativeCalcContext ctx;
        if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_EARTH) != TAIYIN_STATUS_OK
            || native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
            || native_context_set_observer_location(&ctx, native_observer_location_degrees(lon, lat, height)) != TAIYIN_STATUS_OK
            || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
            || native_context_set_delta_t_model(&ctx, dispatch::DELTA_T_ESTIMATED_DEFAULT,
                dispatch::EPHEMERIS_FAMILY_DE441) != TAIYIN_STATUS_OK
            || native_context_set_heliacal_visibility_model(&ctx, mode >= 2
                ? dispatch::HELIACAL_VISIBILITY_SCHAEFER_1993
                : dispatch::HELIACAL_VISIBILITY_BELOKRYLOV_2011) != TAIYIN_STATUS_OK) return 3;
        ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
        ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
        NativeAtmosphere weather;
        weather.pressure_mbar = 990.0;
        weather.temperature_celsius = 14.0;
        weather.relative_humidity = 55.0;
        weather.wavelength_micrometer = 0.55;
        if (native_context_set_atmosphere(&ctx, weather) != TAIYIN_STATUS_OK) return 4;
        HeliacalVisibilityConditions conditions;
        uint64_t flags = 0;
        if (mode == 1 || mode == 2 || mode == 4) conditions.extinction_mag_per_airmass = 0.21;
        if (mode == 3) {
            if (native_context_set_meteorological_range_km(&ctx, 40.0) != TAIYIN_STATUS_OK) return 5;
            conditions.night_sky_brightness_nanolambert = 240.0;
            flags = TAIYIN_HELIACAL_VISIBILITY_INCLUDE_MOONLIGHT;
        }
        if (mode == 4) {
            conditions.sky_brightness_nanolambert = 950.0;
            flags = TAIYIN_HELIACAL_VISIBILITY_INCLUDE_MOONLIGHT;
        }
        if (mode == 6) conditions.extinction_mag_per_airmass = 0.25;
        EphemerisEvalDiagnostic diag;
        const SplitJulianDate ut1(day, frac);
        if (search) {
            HeliacalVisibilitySearchResult result;
            const Status status = name == "venus"
                ? search_next_body_heliacal_visibility_ut(
                    &ctx, TAIYIN_BODY_VENUS, ut1, kind, max_days, flags, &conditions, &result, &diag)
                : search_next_star_heliacal_visibility_ut(
                    &ctx, name.c_str(), ut1, kind, max_days, flags, &conditions, &result, &diag);
            if (status != TAIYIN_STATUS_OK && status != TAIYIN_EVENT_ERROR_NOT_FOUND) {
                char buffer[512] = {};
                format_ephemeris_eval_diagnostic(diag, buffer, sizeof(buffer));
                std::cerr << name << ": " << status << ' ' << buffer << '\n';
                return 8;
            }
            std::cout << result.scanned_day_count << ' ' << result.sampled_window_count
                      << ' ' << result.visibility_evaluation_count;
            if (status == TAIYIN_STATUS_OK) {
                std::cout << ' ' << result.event_kind
                          << ' ' << (result.jd_ut - ut1) * 86400.0
                          << ' ' << (result.window_start_jd_ut - ut1) * 86400.0
                          << ' ' << (result.window_end_jd_ut - ut1) * 86400.0
                          << ' ' << result.visibility.limiting_magnitude
                          << ' ' << result.visibility.visible;
            }
            std::cout << '\n';
            continue;
        }
        HeliacalVisibilityResult result;
        const Status status = name == "venus"
            ? calc_body_heliacal_visibility_ut(&ctx, TAIYIN_BODY_VENUS, ut1, flags, &conditions, &result, &diag)
            : calc_star_heliacal_visibility_ut(&ctx, name.c_str(), ut1, flags, &conditions, &result, &diag);
        if (status != TAIYIN_STATUS_OK) {
            char buffer[512] = {};
            format_ephemeris_eval_diagnostic(diag, buffer, sizeof(buffer));
            std::cerr << name << ' ' << mode << ' ' << day << '+' << frac << ": " << status << ' ' << buffer << '\n';
            return 6;
        }
        std::cout << result.visible << ' ' << result.target_magnitude << ' ' << result.limiting_magnitude
                  << ' ' << result.visibility_margin_magnitude << ' ' << result.target_altitude_rad
                  << ' ' << result.sun_altitude_rad << ' ' << result.target_sun_separation_rad
                  << ' ' << result.airmass << ' ' << result.extinction_mag_per_airmass
                  << ' ' << result.extinction_mag << ' ' << result.required_sun_altitude_rad
                  << ' ' << result.solar_depression_margin_rad << ' ' << result.sky_brightness_nanolambert
                  << ' ' << result.moonlight_brightness_nanolambert
                  << ' ' << result.threshold_illuminance_footcandles
                  << ' ' << result.target_illuminance_footcandles << '\n';
    }
    return std::cin.eof() ? 0 : 7;
}
