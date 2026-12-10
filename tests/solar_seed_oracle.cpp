// Test-only adapter: select a new-moon seed externally while executing the
// original C++ numerical helpers in their own translation unit. No Taiyin
// source or public ABI changes. Compile with the Taiyin static astronomy lib.
#include "runtime/eclipse/solar_eclipse_besselian_solver.cpp"
#include "taiyin/corrections.h"
#include "taiyin/runtime/runtime.h"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>

namespace taiyin {
namespace runtime {
static Status solve_given_seed(const NativeCalcContext* ctx,
    SplitJulianDate seed, SolarEclipseResult* out) {
    init_result(out);
    DirectSolarEvent event;
    event.center_jd_tt = seed;
    FastApparentOptions options;
    options.frame = FAST_APPARENT_TRUE_EQUATOR_OF_DATE;
    FastApparentCorrectionConfig config;
    config.initial_half_days = 0.5;
    config.sample_step_days = 3.0 / 24.0;
    constexpr uint64_t flags = TAIYIN_ECLIPSE_INCLUDE_CONTACTS;
    EphemerisEvalDiagnostic diag;
    Status st = init_fast_correction_series(ctx, TAIYIN_BODY_MOON, TAIYIN_BODY_SUN,
        options, config, seed, &event.corrections, &diag);
    if (st != TAIYIN_STATUS_OK) return st;
    SplitJulianDate peak;
    st = refine_direct_greatest(ctx, seed, flags, &event.corrections, &peak, &diag);
    if (st != TAIYIN_STATUS_OK) return st;
    SolarBesselianElements e;
    st = compute_besselian_elements_tt(ctx, peak, (peak - seed) * 24.0, flags,
        &event.corrections, &e, &diag);
    if (st != TAIYIN_STATUS_OK) return st;
    const double outer = direct_contact_scalar(ctx, &event, peak, flags, false, &diag);
    if (!std::isfinite(outer)) return TAIYIN_EPHEMERIS_ERROR_EVAL_FAILED;
    if (outer < 0.0) return TAIYIN_STATUS_OK;
    const double d = direct_contact_scalar(ctx, &event, peak, flags, true, &diag);
    if (!std::isfinite(d)) return TAIYIN_EPHEMERIS_ERROR_EVAL_FAILED;
    const bool central = d >= 0.0;
    SolarConeEarthTangency core;
    if (!maximize_solar_circular_cone_earth_discriminant(
            -e.x, e.y, e.zeta, eclipse_moon_radius_km(ctx->eclipse_moon_radius_model_id)
                / TAIYIN_WGS84_A_KM, e.l2,
            TAIYIN_PI / 2.0 + e.d_deg * TAIYIN_PI / 180.0, kEarthAxisRatio, &core)) {
        return TAIYIN_EPHEMERIS_ERROR_EVAL_FAILED;
    }
    const bool reaches = core.valid && core.normalized_discriminant >= 0.0;
    out->kind = (central ? TAIYIN_ECLIPSE_CENTRAL : TAIYIN_ECLIPSE_NONCENTRAL)
        | (reaches ? (e.l2 >= 0.0 ? TAIYIN_ECLIPSE_TOTAL : TAIYIN_ECLIPSE_ANNULAR)
                   : TAIYIN_ECLIPSE_PARTIAL);
    out->maximum_jd_tt = peak;
    out->contact_jd_tt[TAIYIN_SOLAR_ECLIPSE_CONTACT_GREATEST] = peak;
    for (const int direction : {-1, 1}) {
        st = find_direct_contact(ctx, &event, peak, flags, false, direction,
            &out->contact_jd_tt[direction < 0 ? TAIYIN_SOLAR_ECLIPSE_CONTACT_P1
                                              : TAIYIN_SOLAR_ECLIPSE_CONTACT_P4], &diag);
        if (st != TAIYIN_STATUS_OK) return st;
    }
    if (central) {
        for (const int direction : {-1, 1}) {
            st = find_direct_contact(ctx, &event, peak, flags, true, direction,
                &out->contact_jd_tt[direction < 0 ? TAIYIN_SOLAR_ECLIPSE_CONTACT_C1
                                                  : TAIYIN_SOLAR_ECLIPSE_CONTACT_C4], &diag);
            if (st != TAIYIN_STATUS_OK) return st;
        }
        if (reaches) return refine_hybrid_kind(ctx, flags, &event.corrections, out, &diag);
    }
    return TAIYIN_STATUS_OK;
}

// Diagnostic only: locate the zero of the same interpolated contact scalar
// with a tighter bracket, so a different final Illinois bracket can be
// distinguished from a geometric difference.
static double refined_offset(const NativeCalcContext& ctx, SplitJulianDate seed,
    SplitJulianDate contact, size_t index, DirectSolarEvent& event) {
    if (!split_julian_date_is_finite(contact)) return std::numeric_limits<double>::quiet_NaN();
    const bool central = index == TAIYIN_SOLAR_ECLIPSE_CONTACT_C1
                      || index == TAIYIN_SOLAR_ECLIPSE_CONTACT_C4;
    auto residual = [&](SplitJulianDate t) {
        return direct_contact_scalar(&ctx, &event, t, 0, central, nullptr);
    };
    SplitJulianDate a = contact - 0.25 / 86400.0, b = contact + 0.25 / 86400.0;
    double fa = residual(a);
    const double fb = residual(b);
    if (!std::isfinite(fa) || !std::isfinite(fb) || fa * fb > 0.0)
        return std::numeric_limits<double>::quiet_NaN();
    for (int k = 0; k < 25; ++k) {
        const SplitJulianDate mid = a + (b - a) * 0.5;
        const double f = residual(mid);
        if (fa * f <= 0.0) b = mid;
        else { a = mid; fa = f; }
    }
    return ((a + (b - a) * 0.5) - seed) * 86400.0;
}
}  // namespace runtime
}  // namespace taiyin

int main(int argc, char** argv) {
    using namespace taiyin;
    using namespace taiyin::runtime;
    if (argc != 2) return 1;
    if (std::string(argv[1]) == "--meeus") {
        int k;
        std::cout << std::setprecision(17);
        while (std::cin >> k) {
            const auto seed = solar_meeus_new_moon_jd(k);
            std::cout << solar_meeus_filter_passes(k) << ' ' << seed.day_number
                      << ' ' << seed.day_fraction << '\n';
        }
        return std::cin.eof() ? 0 : 5;
    }
    const char* paths[] = {argv[1]};
    EphemerisRuntimeConfig cfg;
    cfg.source_paths = paths;
    cfg.source_path_count = 1;
    cfg.load_packaged_data = false;
    cfg.load_builtin_eop = false;
    if (!initialize_global_ephemeris_runtime(cfg)) return 2;
    NativeCalcContext ctx;
    if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_SPK) != TAIYIN_STATUS_OK)
        return 3;
    ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    ctx.model_context.precession_model_id = dispatch::PRECESSION_VONDRAK2011;
    ctx.model_context.nutation_model_id = dispatch::NUTATION_IAU2000B;
    std::cout << std::setprecision(17);
    int64_t day;
    double fraction;
    while (std::cin >> day >> fraction) {
        const SplitJulianDate seed(day, fraction);
        SolarEclipseResult result;
        const auto a = std::chrono::steady_clock::now();
        const auto status = solve_given_seed(&ctx, seed, &result);
        const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - a;
        if (status != TAIYIN_STATUS_OK) { std::cerr << status << " at " << day << '+' << fraction; return 4; }
        std::cout << result.kind;
        for (const auto& t : result.contact_jd_tt) {
            std::cout << ' ' << (split_julian_date_is_finite(t) ? (t - seed) * 86400.0
                : std::numeric_limits<double>::quiet_NaN());
        }
        std::cout << ' ' << elapsed.count();
        if (result.kind != TAIYIN_ECLIPSE_NONE) {
            DirectSolarEvent event;
            event.center_jd_tt = seed;
            FastApparentOptions options;
            FastApparentCorrectionConfig config;
            config.initial_half_days = 0.5;
            config.sample_step_days = 3.0 / 24.0;
            if (init_fast_correction_series(&ctx, TAIYIN_BODY_MOON, TAIYIN_BODY_SUN,
                options, config, seed, &event.corrections, nullptr) != TAIYIN_STATUS_OK) return 6;
            // Extend correction nodes in the order used by the production
            // greatest search before evaluating diagnostics around contacts.
            SplitJulianDate peak;
            if (refine_direct_greatest(&ctx, seed, 0, &event.corrections, &peak, nullptr) != TAIYIN_STATUS_OK)
                return 7;
            for (size_t i = 0; i < TAIYIN_SOLAR_ECLIPSE_CONTACT_COUNT; ++i) {
                if (i == TAIYIN_SOLAR_ECLIPSE_CONTACT_GREATEST) continue;
                std::cout << ' ' << refined_offset(ctx, seed, result.contact_jd_tt[i], i, event);
            }
        }
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 5;
}
