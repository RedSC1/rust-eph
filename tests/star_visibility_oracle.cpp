// Test only. Use the same explicitly loaded OPM2 files and TSC1 catalog.
#include "taiyin/body_id.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/runtime/runtime.h"
#include "taiyin/runtime/star_position.h"
#include "taiyin/runtime/star_visibility.h"

#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::runtime;

int main(int argc, char** argv) {
    if (argc != 3) return 1;
    const std::string root(argv[1]);
    const std::string files[] = {root + "/sun.opm2", root + "/emb.opm2", root + "/moon.opm2"};
    const char* paths[] = {files[0].c_str(), files[1].c_str(), files[2].c_str()};
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = 3;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)
        || add_global_tsc1_star_catalog(argv[2]) != TAIYIN_STATUS_OK) return 2;

    std::cout << std::setprecision(17);
    std::string name;
    int event, refract;
    int64_t start_day, end_day;
    double start_frac, end_frac, lon, lat, height, horizon;
    while (std::cin >> name >> event >> start_day >> start_frac >> end_day >> end_frac
                    >> lon >> lat >> height >> horizon >> refract) {
        NativeCalcContext ctx;
        if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_EARTH) != TAIYIN_STATUS_OK
            || native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
            || native_context_set_observer_location(&ctx, native_observer_location_degrees(lon, lat, height)) != TAIYIN_STATUS_OK
            || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
            || native_context_set_delta_t_model(&ctx, dispatch::DELTA_T_ESTIMATED_DEFAULT,
                dispatch::EPHEMERIS_FAMILY_DE441) != TAIYIN_STATUS_OK) return 3;
        ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
        ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
        NativeAtmosphere weather;
        weather.pressure_mbar = 990.0;
        weather.temperature_celsius = 14.0;
        if (native_context_set_atmosphere(&ctx, weather) != TAIYIN_STATUS_OK) return 4;

        const SplitJulianDate start(start_day, start_frac), end(end_day, end_frac);
        const uint64_t flags = refract ? TAIYIN_STAR_VISIBILITY_FLAG_REFRACTION
                                       : TAIYIN_STAR_VISIBILITY_FLAG_NO_REFRACTION;
        StarVisibilityEventResult result;
        const Status status = event <= 2
            ? search_star_rise_set_at_horizon_ut(&ctx, name.c_str(), start, end, event, horizon, flags, &result)
            : search_star_transit_ut(&ctx, name.c_str(), start, end, event, &result);
        if (status != TAIYIN_STATUS_OK) {
            std::cerr << name << ' ' << event << " returned " << status << '\n';
            return 5;
        }
        std::cout << result.altitude_state;
        if (result.altitude_state == TAIYIN_STAR_VISIBILITY_ALTITUDE_STATE_CROSSES
            || result.altitude_state == TAIYIN_STAR_VISIBILITY_ALTITUDE_STATE_TANGENT) {
            std::cout << ' ' << (result.jd_ut - start) * 86400.0;
        }
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 6;
}
