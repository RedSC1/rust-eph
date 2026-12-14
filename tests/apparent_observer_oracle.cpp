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

int solar_disk_kernel() {
    std::cout << std::setprecision(17);
    int model;
    double radius, limit;
    const auto read_vector = [](Vector3& x) -> bool {
        return static_cast<bool>(std::cin >> x.x >> x.y >> x.z);
    };
    while (std::cin >> model >> radius >> limit) {
        Vector3 p, v, observer, ov, source, sv;
        if (!(read_vector(p) && read_vector(v) && read_vector(observer)
            && read_vector(ov) && read_vector(source) && read_vector(sv))) return 12;
        Vector3 out_p, out_v;
        const Vector3 zero = {0.0, 0.0, 0.0};
        const double km = 1.0 / TAIYIN_AU_KM, kms = 86400.0 * km;
        if (!apply_gravitational_deflection_from_body_with_model(
                vector3_scale(p, km), vector3_scale(v, kms),
                vector3_scale(observer, km), vector3_scale(ov, kms), zero, zero,
                vector3_scale(source, km), vector3_scale(sv, kms),
                radius * km, limit, model, &out_p, &out_v)) return 13;
        std::cout << out_p.x * TAIYIN_AU_KM << ' ' << out_p.y * TAIYIN_AU_KM << ' '
                  << out_p.z * TAIYIN_AU_KM << ' ' << out_v.x / kms << ' '
                  << out_v.y / kms << ' ' << out_v.z / kms << '\n';
    }
    return std::cin.eof() ? 0 : 14;
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--solar-disk-kernel") return solar_disk_kernel();
    const bool compare_frames = argc == 3 && std::string(argv[2]) == "--frames";
    const bool solar_disk = argc == 3 && std::string(argv[2]) == "--solar-disk";
    const bool corrected_speed = solar_disk || (argc == 3 && std::string(argv[2]) == "--relativity-speed");
    const bool corrections = corrected_speed || (argc == 3 && std::string(argv[2]) == "--relativity");
    if (argc != 2 && !corrections && !compare_frames) return 1;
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
    const int frames[] = {
        TAIYIN_APPARENT_FRAME_ICRF, TAIYIN_APPARENT_FRAME_TRUE_EQUATOR_OF_DATE,
        TAIYIN_APPARENT_FRAME_TRUE_ECLIPTIC_OF_DATE, TAIYIN_APPARENT_FRAME_J2000_MEAN_EQUATOR,
        TAIYIN_APPARENT_FRAME_J2000_ECLIPTIC, TAIYIN_APPARENT_FRAME_MEAN_EQUATOR_OF_DATE,
        TAIYIN_APPARENT_FRAME_MEAN_ECLIPTIC_OF_DATE, TAIYIN_APPARENT_FRAME_CIRS,
    };
    // NativeCalcContext borrows this array for each calculation.
    ApparentDeflector deflectors[] = {*native_solar_deflector(), ApparentDeflector()};
    deflectors[0].limit = TAIYIN_SOLAR_DEFLECTION_LIMIT;
    deflectors[1].body_id = 5;
    deflectors[1].schwarzschild_radius_au = 2.819e-3 / TAIYIN_AU_KM;
    deflectors[1].limit = 1e-9;
    if ((corrections || compare_frames)
        && native_context_set_deflectors(&ctx, deflectors, corrections ? 2 : 1, 0) != TAIYIN_STATUS_OK) return 9;

    std::cout << std::setprecision(17);
    int target, observer, frame;
    int64_t day;
    double fraction;
    while (std::cin >> target >> observer >> frame >> day >> fraction) {
        if (frame < 0 || frame >= static_cast<int>(sizeof(frames) / sizeof(frames[0]))) return 4;
        if (compare_frames) {
            if (!(std::cin >> ctx.model_context.precession_model_id >> ctx.model_context.nutation_model_id)) return 8;
            if (target == -1) {
                // Out-of-SPK epochs are useful for matrix-only verification.
                double matrix[9] = {};
                if (!calc_apparent_matrices(SplitJulianDate(day, fraction), 0, frames[frame],
                        ctx.model_context.precession_model_id, ctx.model_context.nutation_model_id,
                        0, dispatch::FRAME_ROUTE_EQUINOX, 0, 0, 0, 0, 0.001,
                        nullptr, nullptr, matrix, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr)) return 10;
                for (double x : matrix) std::cout << x << ' ';
                std::cout << '\n';
                continue;
            }
        }
        if (corrections) {
            int shapiro;
            if (!(std::cin >> shapiro)) return 8;
            if ((shapiro ? native_context_enable_shapiro_delay(&ctx, 0)
                         : native_context_disable_shapiro_delay(&ctx)) != TAIYIN_STATUS_OK) return 9;
        }
        if (solar_disk) {
            if (!(std::cin >> ctx.apparent_options.deflection_model_id)) return 8;
        }
        if (native_context_set_geocentric_observer(&ctx, observer, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK) return 4;
        ctx.apparent_options.output_frame_id = frames[frame];
        double xyz[6] = {};
        EphemerisEvalDiagnostic diagnostic;
        uint32_t result_flags = 0;
        const uint32_t forbidden = kResultFlagNumericalDerivative
            | kResultFlagFallbackOccurred | kResultFlagBarycenterApprox;
        const bool speed_requested = corrected_speed || compare_frames;
        const Status status = calc_position_tt(&ctx, target, SplitJulianDate(day, fraction),
            TAIYIN_NATIVE_POSITION_XYZ | (speed_requested ? TAIYIN_NATIVE_POSITION_SPEED : 0u),
            xyz, &diagnostic, &result_flags);
        if (status != TAIYIN_STATUS_OK || (speed_requested && (result_flags & forbidden) != 0)) {
            char message[512] = {};
            format_ephemeris_eval_diagnostic(diagnostic, message, sizeof(message));
            std::cerr << target << " from " << observer << ' ' << day << '+' << fraction
                << ": " << status << ' ' << message << '\n';
            return 5;
        }
        std::cout << xyz[0] * TAIYIN_AU_KM << ' ' << xyz[1] * TAIYIN_AU_KM << ' '
                  << xyz[2] * TAIYIN_AU_KM;
        if (speed_requested) {
            for (int i = 3; i < 6; ++i) std::cout << ' ' << xyz[i] * TAIYIN_AU_KM / 86400.0;
        }
        if (frame == 2 && !compare_frames) {
            // The native spherical speed is in radians per day. Geometric
            // substitutes, alternate sources and numeric fallbacks are not
            // comparable to the requested analytic derivative.
            double ecliptic[6] = {};
            result_flags = 0;
            const Status speed = calc_position_tt(&ctx, target, SplitJulianDate(day, fraction),
                TAIYIN_NATIVE_POSITION_SPEED | TAIYIN_NATIVE_POSITION_RADIANS,
                ecliptic, &diagnostic, &result_flags);
            if (speed != TAIYIN_STATUS_OK || (result_flags & forbidden) != 0) {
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
