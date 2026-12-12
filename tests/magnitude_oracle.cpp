// Test-only bridge to Taiyin's apparent magnitudes on the same BSP files.
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/runtime/phenomena.h"
#include "taiyin/runtime/runtime.h"

#include <iomanip>
#include <iostream>
#include <vector>

using namespace taiyin;
using namespace taiyin::runtime;

int main(int argc, char** argv) {
    if (argc < 2) return 1;
    const std::vector<const char*> paths(argv + 1, argv + argc);
    EphemerisRuntimeConfig config;
    config.source_paths = paths.data();
    config.source_path_count = paths.size();
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)) return 2;

    NativeCalcContext context;
    if (native_context_set_geocentric_observer(&context, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&context, TAIYIN_EPHEMERIS_ROUTE_SPK) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&context) != TAIYIN_STATUS_OK
        || native_context_set_delta_t_model(&context, dispatch::DELTA_T_ESTIMATED_DEFAULT,
            dispatch::EPHEMERIS_FAMILY_UNKNOWN) != TAIYIN_STATUS_OK) return 3;
    context.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    context.apparent_options.output_frame_id = TAIYIN_APPARENT_FRAME_ICRF;
    context.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
    const int precession[] = {dispatch::PRECESSION_VONDRAK2011, dispatch::PRECESSION_IAU2006,
        dispatch::PRECESSION_IAU1976};
    const int nutation[] = {dispatch::NUTATION_IAU2000B, dispatch::NUTATION_IAU2000A,
        dispatch::NUTATION_IAU1980};
    std::cout << std::setprecision(17);
    char scale;
    int model, id;
    int64_t day;
    double fraction;
    while (std::cin >> scale >> model >> id >> day >> fraction) {
        if (model < 0 || model >= 3 || (scale != 'T' && scale != 'U')) return 4;
        context.model_context.precession_model_id = precession[model];
        context.model_context.nutation_model_id = nutation[model];
        BodyPhenomena result;
        EphemerisEvalDiagnostic diagnostic;
        const auto calc = scale == 'T' ? calc_body_phenomena_tt : calc_body_phenomena_ut;
        const Status status = calc(&context, id, SplitJulianDate(day, fraction), 0, &result, &diagnostic);
        if (status != TAIYIN_STATUS_OK) {
            char buffer[512] = {};
            format_ephemeris_eval_diagnostic(diagnostic, buffer, sizeof(buffer));
            std::cerr << scale << ' ' << model << ' ' << id << ' ' << day << '+' << fraction
                      << ": " << status << ' ' << buffer << '\n';
            return 5;
        }
        std::cout << result.apparent_magnitude << ' ' << result.phase_angle_rad << '\n';
    }
    return std::cin.eof() ? 0 : 6;
}
