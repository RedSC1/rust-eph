// Test-only Taiyin reference for native apparent accelerations.
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/physical_constants.h"
#include "taiyin/runtime/runtime.h"
#include "runtime/apparent/major_body_apparent_internal.h"
#include "runtime/apparent/observed_position_internal.h"
#include "runtime/core/runtime_state_block_adapter.h"

#include <iomanip>
#include <iostream>

using namespace taiyin;
using namespace taiyin::runtime;

int main(int argc, char** argv) {
    if (argc != 2) return 1;
    const char* paths[] = {argv[1]};
    EphemerisRuntimeConfig configuration;
    configuration.source_paths = paths;
    configuration.source_path_count = 1;
    configuration.load_packaged_data = false;
    configuration.load_builtin_eop = false;
    configuration.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(configuration)) return 2;

    NativeCalcContext ctx;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    ctx.model_context.precession_model_id = dispatch::PRECESSION_IAU2006;
    ctx.model_context.nutation_model_id = dispatch::NUTATION_IAU2000A;
    ctx.model_context.frame_route_id = dispatch::FRAME_ROUTE_EQUINOX;
    ApparentDeflector deflectors[] = {*native_solar_deflector(), ApparentDeflector()};
    deflectors[0].limit = TAIYIN_SOLAR_DEFLECTION_LIMIT;
    deflectors[1].body_id = 5;
    deflectors[1].schwarzschild_radius_au = 2.819e-3 / TAIYIN_AU_KM;
    deflectors[1].limit = 1e-9;
    std::cout << std::setprecision(17);
    int target, observer, frame, model, shapiro, topocentric;
    int64_t td, ud;
    double tf, uf, lon, lat, height;
    while (std::cin >> target >> observer >> frame >> model >> shapiro >> topocentric
            >> td >> tf >> ud >> uf >> lon >> lat >> height) {
        const SplitJulianDate tt(td, tf), ut1(ud, uf);
        ApparentOptions options;
        options.model_context = &ctx.model_context;
        options.deflection_model_id = model;
        options.deflectors = deflectors;
        options.deflector_count = 2;
        options.solar_deflector_index = 0;
        options.output_frame_id = frame;
        options.flags = TAIYIN_APPARENT_LIGHT_TIME | TAIYIN_APPARENT_ABERRATION
            | TAIYIN_APPARENT_DEFLECTION | TAIYIN_APPARENT_VELOCITY | TAIYIN_APPARENT_ACCELERATION;
        if (shapiro) options.flags |= TAIYIN_APPARENT_SHAPIRO_DELAY;
        if (topocentric) {
            const auto site = native_observer_location_degrees(lon, lat, height);
            if (compute_true_equator_model_observer_offset(ctx, site, ut1, tt, true, &options.observer_offset)
                    != TAIYIN_STATUS_OK) return 3;
            options.flags |= TAIYIN_APPARENT_TOPOCENTRIC;
        }
        MajorBodyApparentBatchRequest req;
        req.jd_tt = tt;
        if (!tt_to_tdb_split_jd(tt, FastPeriodic, &req.jd_tdb)) return 4;
        req.observer_id = observer;
        req.center_id = TAIYIN_BODY_SSB;
        req.body_ids = &target;
        req.body_count = 1;
        req.options = &options;
        uint32_t notes = 0;
        RuntimeStateEvalContext evaluator;
        evaluator.use_global = true;
        evaluator.route_rule_id = TAIYIN_EPHEMERIS_ROUTE_OPM2;
        evaluator.result_flags = &notes;
        MajorBodyApparentBatchResult out;
        EphemerisEvalDiagnostic diag;
        const auto code = eval_major_body_apparent_batch_in_context(evaluator, req, &out, &diag);
        if (code != TAIYIN_STATUS_OK || out.body_count != 1 || out.bodies[0].status != TAIYIN_STATUS_OK
            || (notes & (kResultFlagNumericalDerivative | kResultFlagFallbackOccurred | kResultFlagBarycenterApprox))) {
            char message[512] = {};
            format_ephemeris_eval_diagnostic(diag, message, sizeof(message));
            std::cerr << target << '/' << observer << ' ' << td << '+' << tf << ": "
                << code << ' ' << notes << ' ' << message << '\n';
            return 5;
        }
        const auto emit = [](const Vector3& v, double s) {
            std::cout << v.x * s << ' ' << v.y * s << ' ' << v.z * s << ' ';
        };
        const auto& state = out.bodies[0].apparent_state;
        emit(state.position_au, TAIYIN_AU_KM);
        emit(state.velocity_au_per_day, TAIYIN_AU_KM / 86400.0);
        emit(state.acceleration_au_per_day2, TAIYIN_AU_KM / (86400.0 * 86400.0));
        std::cout << out.bodies[0].light_time_days * 86400.0 << '\n';
    }
    return std::cin.eof() ? 0 : 6;
}
