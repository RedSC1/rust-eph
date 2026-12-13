// Test-only comparison against Taiyin's native apparent-position pipeline.
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/physical_constants.h"
#include "taiyin/runtime/native_position.h"
#include "taiyin/runtime/runtime.h"

#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::runtime;

int main(int argc, char** argv) {
    const bool corrections = argc == 3 && std::string(argv[2]) == "--relativity";
    if (argc != 2 && !corrections) return 1;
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
        || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
        || native_context_set_light_time_iteration(&ctx, 8, 1e-13) != TAIYIN_STATUS_OK
        || native_context_disable_shapiro_delay(&ctx) != TAIYIN_STATUS_OK) return 3;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    ctx.model_context.precession_model_id = dispatch::PRECESSION_IAU2006;
    ctx.model_context.nutation_model_id = dispatch::NUTATION_IAU2000A;
    ctx.model_context.frame_route_id = dispatch::FRAME_ROUTE_EQUINOX;
    ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
    const int frames[] = {TAIYIN_APPARENT_FRAME_ICRF, TAIYIN_APPARENT_FRAME_TRUE_EQUATOR_OF_DATE,
                         TAIYIN_APPARENT_FRAME_TRUE_ECLIPTIC_OF_DATE};
    // NativeCalcContext borrows this array for each calculation.
    ApparentDeflector deflectors[] = {*native_solar_deflector(), ApparentDeflector()};
    deflectors[1].body_id = 5;
    deflectors[1].schwarzschild_radius_au = 2.819e-3 / TAIYIN_AU_KM;
    deflectors[1].limit = 1e-9;
    if (corrections
        && native_context_set_deflectors(&ctx, deflectors, 2, 0) != TAIYIN_STATUS_OK) return 9;

    std::cout << std::setprecision(17);
    int target, observer, frame;
    int64_t day;
    double fraction;
    while (std::cin >> target >> observer >> frame >> day >> fraction) {
        if (corrections) {
            int shapiro;
            if (!(std::cin >> shapiro)) return 8;
            if ((shapiro ? native_context_enable_shapiro_delay(&ctx, 0)
                         : native_context_disable_shapiro_delay(&ctx)) != TAIYIN_STATUS_OK) return 9;
        }
        if (frame < 0 || frame >= 3
            || native_context_set_geocentric_observer(&ctx, observer, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK) return 4;
        ctx.apparent_options.output_frame_id = frames[frame];
        double xyz[6] = {};
        EphemerisEvalDiagnostic diagnostic;
        const Status status = calc_position_tt(&ctx, target, SplitJulianDate(day, fraction),
            TAIYIN_NATIVE_POSITION_XYZ, xyz, &diagnostic);
        if (status != TAIYIN_STATUS_OK) {
            char message[512] = {};
            format_ephemeris_eval_diagnostic(diagnostic, message, sizeof(message));
            std::cerr << target << " from " << observer << ' ' << day << '+' << fraction
                << ": " << status << ' ' << message << '\n';
            return 5;
        }
        std::cout << xyz[0] * TAIYIN_AU_KM << ' ' << xyz[1] * TAIYIN_AU_KM << ' '
                  << xyz[2] * TAIYIN_AU_KM;
        if (frame == 2) {
            // The native spherical speed is in radians per day. Geometric
            // substitutes, alternate sources and numeric fallbacks are not
            // comparable to the requested analytic derivative.
            double ecliptic[6] = {};
            uint32_t result_flags = 0;
            const Status speed = calc_position_tt(&ctx, target, SplitJulianDate(day, fraction),
                TAIYIN_NATIVE_POSITION_SPEED | TAIYIN_NATIVE_POSITION_RADIANS,
                ecliptic, &diagnostic, &result_flags);
            if (speed != TAIYIN_STATUS_OK || (result_flags & (kResultFlagNumericalDerivative
                | kResultFlagFallbackOccurred | kResultFlagBarycenterApprox)) != 0) {
                char message[512] = {};
                format_ephemeris_eval_diagnostic(diagnostic, message, sizeof(message));
                std::cerr << "native rate " << target << " from " << observer << ' ' << day << '+'
                    << fraction << ": " << speed << ' ' << message << '\n';
                return 6;
            }
            std::cout << ' ' << ecliptic[3];
        }
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 7;
}
