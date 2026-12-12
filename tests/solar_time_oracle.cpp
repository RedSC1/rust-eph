// Compare solar clocks on the same explicitly selected OPM2 data.
#include "taiyin/dispatch.h"
#include "taiyin/runtime/runtime.h"
#include "taiyin/runtime/solar_time.h"

#include <iomanip>
#include <iostream>

using namespace taiyin;
using namespace taiyin::runtime;

int main(int argc, char** argv) {
    if (argc != 2) return 1;
    const char* paths[] = {argv[1]};
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = 1;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)) return 2;

    NativeCalcContext ctx;
    if (native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
        || native_context_set_delta_t_model(&ctx, dispatch::DELTA_T_ESTIMATED_DEFAULT,
                                         dispatch::EPHEMERIS_FAMILY_UNKNOWN) != TAIYIN_STATUS_OK) {
        return 3;
    }
    ctx.model_context.frame_route_id = dispatch::FRAME_ROUTE_EQUINOX;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    constexpr int precession[] = {
        dispatch::PRECESSION_VONDRAK2011, dispatch::PRECESSION_IAU2006,
        dispatch::PRECESSION_IAU2000, dispatch::PRECESSION_IAU1976,
        dispatch::PRECESSION_NEWCOMB1895,
    };
    constexpr int nutation[] = {
        dispatch::NUTATION_IAU2000B, dispatch::NUTATION_IAU2000A,
        dispatch::NUTATION_IAU2000B, dispatch::NUTATION_IAU1980,
        dispatch::NUTATION_IAU2000B,
    };

    std::cout << std::setprecision(17);
    int model;
    char op;
    int64_t day;
    double fraction, longitude;
    while (std::cin >> model >> op >> day >> fraction >> longitude) {
        if (model < 0 || model >= 5) return 4;
        ctx.model_context.precession_model_id = precession[model];
        ctx.model_context.nutation_model_id = nutation[model];
        const SplitJulianDate t(day, fraction);
        EphemerisEvalDiagnostic diagnostic;
        if (op == 'U' || op == 'T') {
            EquationOfTimeResult result;
            const auto calc = op == 'U' ? calc_equation_of_time_ut : calc_equation_of_time_tt;
            const Status status = calc(&ctx, t, &result, &diagnostic);
            std::cout << status;
            if (status == TAIYIN_STATUS_OK) {
                std::cout << ' ' << (result.jd_ut - t) * SECONDS_PER_DAY
                    << ' ' << (result.jd_tt - t) * SECONDS_PER_DAY
                    << ' ' << result.equation_seconds
                    << ' ' << result.apparent_sun_right_ascension_rad << ' ' << result.gast_rad;
            }
        } else if (op == 'L') {
            SplitJulianDate apparent;
            const Status status = local_mean_to_apparent_solar_time(
                &ctx, t, longitude, &apparent, &diagnostic);
            std::cout << status;
            if (status == TAIYIN_STATUS_OK) {
                SplitJulianDate mean;
                const Status inverse = local_apparent_to_mean_solar_time(
                    &ctx, apparent, longitude, &mean, &diagnostic);
                std::cout << ' ' << apparent.day_number << ' ' << apparent.day_fraction
                    << ' ' << inverse << ' ' << (mean - t) * SECONDS_PER_DAY;
            }
        } else {
            return 4;
        }
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 4;
}
