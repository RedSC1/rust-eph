// Compare the Rust port with Taiyin's native bounded searches on the same OPM2.
#include "taiyin/angle.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/runtime/event_search.h"
#include "taiyin/runtime/runtime.h"

#include <iomanip>
#include <iostream>
#include <vector>

using namespace taiyin;
using namespace taiyin::runtime;

int main(int argc, char** argv) {
    if (argc < 2) return 1;
    const std::vector<const char*> files(argv + 1, argv + argc);
    EphemerisRuntimeConfig config;
    config.source_paths = files.data();
    config.source_path_count = files.size();
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)) return 2;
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
    std::cout << std::setprecision(17);

    char operation, scale;
    int a, b;
    int64_t start_day, end_day;
    double start_fraction, end_fraction, step;
    size_t target_count;
    while (std::cin >> operation >> scale >> a >> b >> start_day >> start_fraction
                   >> end_day >> end_fraction >> step >> target_count) {
        if (target_count > 16) return 4;
        std::vector<double> targets(target_count);
        for (double& target : targets) if (!(std::cin >> target)) return 4;
        const SplitJulianDate start(start_day, start_fraction), end(end_day, end_fraction);
        constexpr size_t cap = 512;
        SplitJulianDate dates[cap];
        double labels[cap] = {};
        size_t count = 0;
        EphemerisEvalDiagnostic diagnostic;
        const bool ut = scale == 'U';
        Status status;
        if (operation == 'G') {
            GreatestElongationSearchResult result;
            // OPM2 here contains the geometry barycenter, not a separate
            // Mercury/Venus physical-center file for the phenomena call.
            status = search_greatest_elongation_ut(&ctx, a, start, end,
                TAIYIN_NATIVE_POSITION_ALLOW_BARYCENTER_APPROX, &result, &diagnostic);
            if (status == TAIYIN_EVENT_ERROR_NOT_FOUND) {
                std::cout << "0 0 0 0 0 0 0 0\n";
                continue;
            }
            std::cout << status << ' ' << (status == TAIYIN_STATUS_OK) << ' '
                << (result.jd_ut - start) * 86400.0 << ' ' << result.elongation_rad
                << ' ' << result.relative_longitude_rad << ' ' << result.kind
                << ' ' << result.phenomena.phase_angle_rad
                << ' ' << result.phenomena.apparent_diameter_rad << '\n';
            continue;
        } else if (operation == 'M') {
            AngularSeparationSearchResult result;
            const auto f = ut ? search_minimum_angular_separation_ut : search_minimum_angular_separation_tt;
            status = f(&ctx, a, b, start, end, step, 0, &result, &diagnostic);
            std::cout << status << ' ' << (result.jd - start) * 86400.0
                << ' ' << result.separation_rad << ' ' << result.separation_rate_rad_per_day << '\n';
            continue;
        }
        if (operation == 'L' && targets.size() == 1) {
            if (step == 0.0) {
                const auto f = ut ? search_body_longitude_crossings_auto_step_ut : search_body_longitude_crossings_auto_step_tt;
                status = f(&ctx, a, targets[0], start, end, 0, dates, cap, &count, &diagnostic);
            } else {
                const auto f = ut ? search_body_longitude_crossings_ut : search_body_longitude_crossings_tt;
                status = f(&ctx, a, targets[0], start, end, step, 0, dates, cap, &count, &diagnostic);
            }
        } else if (operation == 'S') {
            if (step == 0.0) {
                const auto f = ut ? search_body_longitude_stations_auto_step_ut : search_body_longitude_stations_auto_step_tt;
                status = f(&ctx, a, start, end, 0, dates, labels, cap, &count, &diagnostic);
            } else {
                const auto f = ut ? search_body_longitude_stations_ut : search_body_longitude_stations_tt;
                status = f(&ctx, a, start, end, step, 0, dates, labels, cap, &count, &diagnostic);
            }
        } else if (operation == 'A' && targets.size() == 1) {
            const auto f = ut ? search_body_aspect_crossings_ut : search_body_aspect_crossings_tt;
            status = f(&ctx, a, b, targets[0], start, end, step, 0, dates, cap, &count, &diagnostic);
        } else if (operation == 'E' && !targets.empty()) {
            if (step == 0.0) {
                const auto f = ut ? search_body_exact_aspects_auto_step_ut : search_body_exact_aspects_auto_step_tt;
                status = f(&ctx, a, b, targets.data(), targets.size(), start, end, 0, dates, labels, cap, &count, &diagnostic);
            } else {
                const auto f = ut ? search_body_exact_aspects_ut : search_body_exact_aspects_tt;
                status = f(&ctx, a, b, targets.data(), targets.size(), start, end, step, 0, dates, labels, cap, &count, &diagnostic);
            }
        } else if (operation == 'V' && !ut) {
            // Trace the native rate and the same stencil as Rust at a fixed
            // TT, to separate any event solver difference from rate input.
            const auto longitude = [&](double seconds, double* angle) {
                SplitJulianDate t;
                double p[6] = {};
                if (!add_seconds_to_split_jd(start, seconds, &t)
                    || calc_position_tt(&ctx, a, t, TAIYIN_NATIVE_POSITION_RADIANS, p, &diagnostic) != TAIYIN_STATUS_OK) return false;
                *angle = p[0];
                return true;
            };
            double p[6] = {}, left = 0, right = 0, far_left = 0, far_right = 0;
            if (calc_position_tt(&ctx, a, start,
                    TAIYIN_NATIVE_POSITION_RADIANS | TAIYIN_NATIVE_POSITION_SPEED, p, &diagnostic) != TAIYIN_STATUS_OK
                || !longitude(-30.0, &left) || !longitude(30.0, &right)
                || !longitude(-60.0, &far_left) || !longitude(60.0, &far_right)) return 5;
            const double diff = (8 * angular_difference_radians(right, left)
                - angular_difference_radians(far_right, far_left)) * 240.0;
            std::cout << p[0] << ' ' << p[3] << ' ' << diff << '\n';
            continue;
        } else {
            return 4;
        }
        if (status == TAIYIN_EVENT_ERROR_NOT_FOUND && count == 0) status = TAIYIN_STATUS_OK;
        std::cout << status << ' ' << count;
        for (size_t i = 0; i < count; ++i) {
            std::cout << ' ' << (dates[i] - start) * 86400.0 << ' ' << labels[i];
        }
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 4;
}
