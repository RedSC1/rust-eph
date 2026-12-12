#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/runtime/event_search.h"
#include "taiyin/runtime/runtime.h"
#include "taiyin/runtime/star_position.h"

#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::runtime;

int main(int argc, char** argv) {
    if (argc != 3) return 1;
    const char* paths[] = {argv[1]};
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = 1;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)
        || add_global_tsc1_star_catalog(argv[2]) != TAIYIN_STATUS_OK) return 2;

    NativeCalcContext ctx;
    if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
        || native_context_set_delta_t_model(&ctx, dispatch::DELTA_T_ESTIMATED_DEFAULT,
            dispatch::EPHEMERIS_FAMILY_UNKNOWN) != TAIYIN_STATUS_OK) return 3;
    ctx.model_context.precession_model_id = dispatch::PRECESSION_VONDRAK2011;
    ctx.model_context.nutation_model_id = dispatch::NUTATION_IAU2000B;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
    ctx.apparent_options.output_frame_id = TAIYIN_APPARENT_FRAME_TRUE_ECLIPTIC_OF_DATE;

    std::cout << std::setprecision(17);
    char scale;
    int body;
    std::string star;
    int64_t from_day, to_day;
    double from_fraction, to_fraction, step_days;
    while (std::cin >> scale >> body >> star >> from_day >> from_fraction
                    >> to_day >> to_fraction >> step_days) {
        if (scale != 'U' && scale != 'T') return 4;
        const SplitJulianDate start(from_day, from_fraction), end(to_day, to_fraction);
        const auto search = scale == 'U' ? search_minimum_body_star_angular_separation_ut
                                         : search_minimum_body_star_angular_separation_tt;
        BodyStarAngularSeparationSearchResult result;
        EphemerisEvalDiagnostic diagnostic;
        const Status status = search(&ctx, body, star.c_str(), start, end,
                                     step_days, 0, &result, &diagnostic);
        std::cout << status;
        if (status == TAIYIN_STATUS_OK) {
            std::cout << ' ' << (result.jd - start) * 86400.0
                      << ' ' << result.separation_rad << ' ' << result.separation_rate_rad_per_day;
        }
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 4;
}
