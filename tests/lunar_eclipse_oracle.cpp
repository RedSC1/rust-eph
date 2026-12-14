// Test-only reference using the same strict DE441 SPK or OPM2 as RustEph.
#include "taiyin/corrections.h"
#include "taiyin/apparent_position.h"
#include "taiyin/dispatch.h"
#include "taiyin/runtime/eclipse_search.h"
#include "taiyin/runtime/runtime.h"
#include "taiyin/geodetic_constants.h"
#include "taiyin/lunar_limb_tll1.h"
#include "taiyin/lunar_orientation.h"
#include "taiyin/physical_constants.h"
#include "runtime/eclipse/eclipse_time.h"
#include "runtime/eclipse/eclipse_radius_model.h"
#include "runtime/eclipse/lunar_shadow_geometry.h"
#include "runtime/eclipse/solar_shadow_geometry.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

using namespace taiyin;
using namespace taiyin::runtime;

static double offset_seconds(const SplitJulianDate& jd, const SplitJulianDate& start) {
    return split_julian_date_is_finite(jd) ? (jd - start) * 86400.0
        : std::numeric_limits<double>::quiet_NaN();
}

template <typename F>
static SplitJulianDate direct_root(SplitJulianDate seed, F evaluate) {
    SplitJulianDate a = seed - 1.0 / 86400.0, b = seed + 1.0 / 86400.0;
    double fa = evaluate(a), fb = evaluate(b);
    if (!std::isfinite(fa) || !std::isfinite(fb) || fa * fb > 0.0)
        throw std::runtime_error("direct C++ contact not within one second of public result");
    for (int i = 0; i < 24; ++i) {
        const auto m = a + (b - a) * 0.5;
        const double fm = evaluate(m);
        if (!std::isfinite(fm)) throw std::runtime_error("direct C++ contact evaluation failed");
        if (fa * fm <= 0.0) b = m;
        else { a = m; fa = fm; }
    }
    return a + (b - a) * 0.5;
}

static double lunar_residual(const NativeCalcContext& ctx, SplitJulianDate tt, size_t j) {
    LunarShadowGeometry g;
    if (evaluate_lunar_shadow_geometry(&ctx, tt, 0, &g, nullptr) != TAIYIN_STATUS_OK)
        throw std::runtime_error("C++ lunar geometry failed");
    double radius;
    if (j == TAIYIN_LUNAR_ECLIPSE_CONTACT_P1 || j == TAIYIN_LUNAR_ECLIPSE_CONTACT_P4)
        radius = g.penumbra_radius_km + g.moon_radius_toward_shadow_km;
    else if (j == TAIYIN_LUNAR_ECLIPSE_CONTACT_U1 || j == TAIYIN_LUNAR_ECLIPSE_CONTACT_U4)
        radius = g.umbra_radius_km + g.moon_radius_toward_shadow_km;
    else
        radius = g.umbra_radius_km - g.moon_radius_away_from_shadow_km;
    return vector3_dot(g.transverse_offset_km, g.transverse_offset_km) - radius * radius;
}

static double solar_residual(const NativeCalcContext& ctx, SplitJulianDate tt, size_t j) {
    SolarBesselianElements e;
    if (compute_solar_besselian_elements_tt(&ctx, tt, 0, &e, nullptr) != TAIYIN_STATUS_OK)
        throw std::runtime_error("C++ solar geometry failed");
    if (j == TAIYIN_SOLAR_ECLIPSE_CONTACT_GREATEST) return e.x * e.x + e.y * e.y;
    constexpr double ratio = TAIYIN_WGS84_B_KM / TAIYIN_WGS84_A_KM;
    const double pole_angle = std::acos(-1.0) * (0.5 + e.d_deg / 180.0);
    if (j == TAIYIN_SOLAR_ECLIPSE_CONTACT_C1 || j == TAIYIN_SOLAR_ECLIPSE_CONTACT_C4) {
        SolarConeEarthPoint point;
        if (!intersect_solar_shadow_axis_with_oblate_earth(-e.x, e.y, pole_angle, 0, ratio, &point))
            throw std::runtime_error("C++ solar axis failed");
        return point.line_discriminant;
    }
    SolarConeEarthTangency point;
    if (!maximize_solar_circular_cone_earth_discriminant(
            -e.x, e.y, e.zeta,
            eclipse_moon_radius_km(ctx.eclipse_moon_radius_model_id) / TAIYIN_WGS84_A_KM,
            e.l1, pole_angle, ratio, &point) || !point.valid)
        throw std::runtime_error("C++ solar cone failed");
    return point.normalized_discriminant;
}

static double exact_offset(const NativeCalcContext& ctx,
    const SplitJulianDate& contact, const SplitJulianDate& start,
    size_t index, bool solar, bool ut1) {
    if (!split_julian_date_is_finite(contact)) return offset_seconds(contact, start);
    auto seed = contact;
    if (ut1 && eclipse_ut_to_tt(ctx, contact, &seed, nullptr, nullptr) != TAIYIN_STATUS_OK)
        throw std::runtime_error("oracle UT1-to-TT failed");
    const auto exact = direct_root(seed, [&](SplitJulianDate tt) {
        if (solar && index == TAIYIN_SOLAR_ECLIPSE_CONTACT_GREATEST) {
            const auto squared_distance = [&](double s) {
                return solar_residual(ctx, tt + s / 86400.0, index);
            };
            // Use a different stencil spacing from Rust when resolving the minimum.
            return 8.0 * (squared_distance(20.0) - squared_distance(-20.0))
                - (squared_distance(40.0) - squared_distance(-40.0));
        }
        return solar ? solar_residual(ctx, tt, index) : lunar_residual(ctx, tt, index);
    });
    auto result = exact;
    if (ut1 && eclipse_tt_to_ut(ctx, exact, &result, nullptr, nullptr) != TAIYIN_STATUS_OK)
        throw std::runtime_error("oracle TT-to-UT1 failed");
    return offset_seconds(result, start);
}

template <class Result>
static void print_row(
    const NativeCalcContext& ctx, const Result& e, const SplitJulianDate& start,
    const SplitJulianDate& maximum, const SplitJulianDate* contacts, bool direct, bool ut1,
    bool geometry = false
) {
    std::cout << e.kind << ' ' << offset_seconds(maximum, start) << ' '
              << e.penumbral_magnitude << ' ' << e.umbral_magnitude;
    for (size_t j = 0; j < TAIYIN_LUNAR_ECLIPSE_CONTACT_COUNT; ++j) {
        std::cout << ' ' << offset_seconds(contacts[j], start);
    }
    if (direct) {
        for (size_t j = 0; j < TAIYIN_LUNAR_ECLIPSE_CONTACT_COUNT; ++j)
            std::cout << ' ' << (j == TAIYIN_LUNAR_ECLIPSE_CONTACT_GREATEST
                ? offset_seconds(maximum, start) : exact_offset(ctx, contacts[j], start, j, false, ut1));
    }
    if (geometry) {
        std::cout << ' ' << e.axis_distance_rad << ' ' << e.umbra_radius_rad
            << ' ' << e.penumbra_radius_rad << ' ' << e.moon_radius_rad;
    }
    std::cout << '\n';
}

static void print_solar_row(const NativeCalcContext& ctx, std::uint32_t kind,
    const SplitJulianDate& start, const SplitJulianDate* contacts, bool ut1, bool direct) {
    std::cout << kind;
    for (size_t j = 0; j < TAIYIN_SOLAR_ECLIPSE_CONTACT_COUNT; ++j)
        std::cout << ' ' << offset_seconds(contacts[j], start);
    if (direct) {
        for (size_t j = 0; j < TAIYIN_SOLAR_ECLIPSE_CONTACT_COUNT; ++j)
            std::cout << ' ' << exact_offset(ctx, contacts[j], start, j, true, ut1);
    }
    std::cout << '\n';
}

int main(int argc, char** argv) {
    if (argc < 2 || argc > 4) return 1;
    const std::string mode = argc >= 3 ? argv[2] : "";
    const bool combined = mode == "--lunar-opm2-tll1-shapiro" || mode == "--solar-opm2-tll1-shapiro";
    const bool tll1 = mode == "--lunar-opm2-tll1" || mode == "--solar-opm2-tll1" || combined;
    const bool models = mode == "--lunar-opm2-models" || mode == "--solar-opm2-models";
    if ((argc == 4) != (tll1 || models)) return 1;
    const bool solar_direct = argc == 3 && std::string(argv[2]) == "--solar";
    const bool corrections = mode == "--solar-opm2-shapiro" || mode == "--lunar-opm2-shapiro" || combined;
    const bool solar = solar_direct || mode == "--solar-public" || mode == "--solar-opm2"
        || mode == "--solar-opm2-tll1" || mode == "--solar-opm2-shapiro" || mode == "--solar-opm2-tll1-shapiro"
        || mode == "--solar-opm2-models";
    const bool benchmark = mode == "--lunar-opm2-bench";
    const bool opm2 = corrections || tll1 || benchmark || mode == "--lunar-opm2" || mode == "--solar-opm2"
        || mode == "--lunar-opm2-public" || models;
    const bool lunar_direct = mode == "--lunar-direct" || mode == "--lunar-opm2";
    if (argc == 3 && !solar && !lunar_direct && !opm2) return 1;
    EphemerisRuntimeConfig config;
    const std::string root = argv[1];
    const std::string sun = root + "/sun.opm2", emb = root + "/emb.opm2", moon = root + "/moon.opm2";
    const std::string jupiter = root + "/jupiter.opm2";
    const char* paths[] = {opm2 ? sun.c_str() : argv[1], emb.c_str(), moon.c_str(), jupiter.c_str()};
    config.source_paths = paths;
    config.source_path_count = corrections ? 4 : opm2 ? 3 : 1;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    if (!initialize_global_ephemeris_runtime(config)) return 2;
    if (tll1 && load_global_lunar_limb_model(argv[3]) != TAIYIN_STATUS_OK) return 2;
    NativeCalcContext ctx;
    if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&ctx, opm2 ? TAIYIN_EPHEMERIS_ROUTE_OPM2
                                                    : TAIYIN_EPHEMERIS_ROUTE_SPK) != TAIYIN_STATUS_OK
        || native_context_set_delta_t_model(&ctx, dispatch::DELTA_T_ESTIMATED_DE441,
            dispatch::EPHEMERIS_FAMILY_DE441) != TAIYIN_STATUS_OK) return 3;
    ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
    ApparentDeflector deflectors[] = {*native_solar_deflector(), ApparentDeflector()};
    if (corrections) {
        deflectors[0].limit = TAIYIN_SOLAR_DEFLECTION_LIMIT;
        deflectors[1].body_id = 5;
        deflectors[1].schwarzschild_radius_au = 2.819e-3 / TAIYIN_AU_KM;
        deflectors[1].limit = 1e-9;
        if (native_context_set_deflectors(&ctx, deflectors, 2, 0) != TAIYIN_STATUS_OK) return 3;
        ctx.apparent_options.flags |= TAIYIN_APPARENT_SHAPIRO_DELAY;
    }
    ctx.eclipse_shadow_model_id = dispatch::ECLIPSE_SHADOW_NASA_DANJON;
    if (models) {
        const std::string selection(argv[3]);
        if (selection.size() != 2
            || native_context_set_eclipse_shadow_model(&ctx, selection[0] - '0') != TAIYIN_STATUS_OK
            || native_context_set_eclipse_moon_radius_model(&ctx, selection[1] - '0') != TAIYIN_STATUS_OK) return 3;
    }
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    ctx.model_context.precession_model_id = dispatch::PRECESSION_VONDRAK2011;
    ctx.model_context.nutation_model_id = dispatch::NUTATION_IAU2000B;
    std::cout << std::setprecision(17);
    if (benchmark) {
        using Clock = std::chrono::steady_clock;
        int64_t day;
        double fraction;
        size_t count, runs;
        if (!(std::cin >> day >> fraction >> count >> runs) || !count || !runs) return 6;
        double checksum = 0;
        for (size_t run = 0; run <= runs; ++run) {
            SplitJulianDate cursor(day, fraction);
            const auto begin = Clock::now();
            for (size_t i = 0; i < count; ++i) {
                LunarEclipseResult eclipse;
                const auto status = search_next_lunar_eclipse_tt(
                    &ctx, cursor, 0, TAIYIN_ECLIPSE_INCLUDE_CONTACTS, &eclipse, nullptr);
                if (status != TAIYIN_STATUS_OK || eclipse.maximum_jd_tt <= cursor) return 7;
                cursor = eclipse.maximum_jd_tt;
                checksum += eclipse.penumbral_magnitude;
            }
            const auto elapsed = Clock::now() - begin;
            if (run > 0) std::cout << std::chrono::duration<double, std::milli>(elapsed).count() << ' ';
        }
        std::cout << checksum << '\n';
        return 0;
    }
    constexpr size_t cap = 256;
    LunarEclipseResult tt_results[cap];
    LunarEclipseResultUt ut_results[cap];
    SolarEclipseResult solar_tt[cap];
    SolarEclipseResultUt solar_ut[cap];
    char scale;
    int64_t a, b;
    double af, bf;
    while (std::cin >> scale >> a >> af >> b >> bf) {
        const SplitJulianDate start(a, af), end(b, bf);
        const uint64_t flags = TAIYIN_ECLIPSE_INCLUDE_CONTACTS
            | (tll1 ? TAIYIN_ECLIPSE_LUNAR_LIMB_CORRECTION : 0);
        size_t count = 0;
        EphemerisEvalDiagnostic diagnostic;
        if (tll1 && scale == 'G') {
            Matrix3x3 matrix;
            LunarLimbViewCoordinates view;
            // `start` is TDB in this low-level query; the two rays are J2000.
            const bool valid_matrix = iau2009_moon_j2000_to_mean_earth_matrix(start, &matrix);
            const Status status = lunar_limb_view_coordinates_j2000(
                start, {1.0, 0.1, -0.08}, {0.02, -0.6, 1.0}, &view);
            double offset;
            const Status interpolation = tll1_lunar_limb_offset_m(global_lunar_limb_model(),
                -1.37, 3.51, bf, &offset);
            if (!valid_matrix || status != TAIYIN_STATUS_OK || interpolation != TAIYIN_STATUS_OK)
                return 10;
            for (const auto& row : matrix.m) for (double x : row) std::cout << x << ' ';
            std::cout << view.libration_longitude_deg << ' ' << view.libration_latitude_deg
                      << ' ' << view.position_angle_deg << ' ' << offset << '\n';
            continue;
        }
        uint32_t kind_filter = 0;
        // Lowercase queries provide one extra field: the native kind mask.
        // t/u are filtered ranges; f/g and b/c are forward and backward TT/UT1.
        if (scale == 't' || scale == 'u' || scale == 'f' || scale == 'g' || scale == 'b' || scale == 'c') {
            if (!(std::cin >> kind_filter)) return 9;
        }
        if (scale == 'f' || scale == 'g' || scale == 'b' || scale == 'c') {
            const bool ut1 = scale == 'g' || scale == 'c';
            const bool backward = scale == 'b' || scale == 'c';
            const auto anchor = backward ? end : start;
            const uint64_t search_flags = flags | (backward ? TAIYIN_ECLIPSE_BACKWARD : 0);
            const auto in_window = [&](const SplitJulianDate& peak) {
                return backward ? start <= peak && peak < end : start < peak && peak <= end;
            };
            if (solar && !ut1) {
                auto& r = solar_tt[0];
                const auto status = search_next_solar_eclipse_tt(&ctx, anchor, kind_filter, search_flags, &r, &diagnostic);
                count = status == TAIYIN_STATUS_OK && in_window(r.maximum_jd_tt);
                std::cout << status << ' ' << count << '\n';
                if (count) print_solar_row(ctx, r.kind, start, r.contact_jd_tt, false, false);
            } else if (solar) {
                auto& r = solar_ut[0];
                const auto status = search_next_solar_eclipse_ut(&ctx, anchor, kind_filter, search_flags, &r, &diagnostic);
                count = status == TAIYIN_STATUS_OK && in_window(r.maximum_jd_ut);
                std::cout << status << ' ' << count << '\n';
                if (count) print_solar_row(ctx, r.kind, start, r.contact_jd_ut, true, false);
            } else if (!ut1) {
                auto& r = tt_results[0];
                const auto status = search_next_lunar_eclipse_tt(&ctx, anchor, kind_filter, search_flags, &r, &diagnostic);
                count = status == TAIYIN_STATUS_OK && in_window(r.maximum_jd_tt);
                std::cout << status << ' ' << count << '\n';
                if (count) print_row(ctx, r, start, r.maximum_jd_tt, r.contact_jd_tt, false, false);
            } else {
                auto& r = ut_results[0];
                const auto status = search_next_lunar_eclipse_ut(&ctx, anchor, kind_filter, search_flags, &r, &diagnostic);
                count = status == TAIYIN_STATUS_OK && in_window(r.maximum_jd_ut);
                std::cout << status << ' ' << count << '\n';
                if (count) print_row(ctx, r, start, r.maximum_jd_ut, r.contact_jd_ut, false, true);
            }
            continue;
        }
        if (scale == 't') scale = 'T';
        if (scale == 'u') scale = 'U';
        // S/V solve only the Meeus lunation of `start`, in TT/UT1 respectively.
        if (scale == 'S' || scale == 'V') {
            const bool ut1 = scale == 'V';
            Status status;
            if (solar && !ut1) {
                auto& r = solar_tt[0];
                status = solve_solar_eclipse_at(&ctx, start, flags, &r, &diagnostic);
                count = status == TAIYIN_STATUS_OK && r.kind != TAIYIN_ECLIPSE_NONE;
                std::cout << status << ' ' << count << '\n';
                if (count) print_solar_row(ctx, r.kind, start, r.contact_jd_tt, false, corrections);
            } else if (solar) {
                auto& r = solar_ut[0];
                status = solve_solar_eclipse_at_ut(&ctx, start, flags, &r, &diagnostic);
                count = status == TAIYIN_STATUS_OK && r.kind != TAIYIN_ECLIPSE_NONE;
                std::cout << status << ' ' << count << '\n';
                if (count) print_solar_row(ctx, r.kind, start, r.contact_jd_ut, true, corrections);
            } else if (!ut1) {
                auto& r = tt_results[0];
                status = solve_lunar_eclipse_at(&ctx, start, flags, &r, &diagnostic);
                count = status == TAIYIN_STATUS_OK && r.kind != TAIYIN_ECLIPSE_NONE;
                std::cout << status << ' ' << count << '\n';
                if (count) print_row(ctx, r, start, r.maximum_jd_tt, r.contact_jd_tt, false, false, mode == "--lunar-opm2-public");
            } else {
                auto& r = ut_results[0];
                status = solve_lunar_eclipse_at_ut(&ctx, start, flags, &r, &diagnostic);
                count = status == TAIYIN_STATUS_OK && r.kind != TAIYIN_ECLIPSE_NONE;
                std::cout << status << ' ' << count << '\n';
                if (count) print_row(ctx, r, start, r.maximum_jd_ut, r.contact_jd_ut, false, true, mode == "--lunar-opm2-public");
            }
            continue;
        }
        if (solar && scale == 'T') {
            const auto status = search_solar_eclipses_tt(&ctx, start, end, kind_filter, flags,
                solar_tt, cap, &count, &diagnostic);
            std::cout << status << ' ' << count << '\n';
            if (status != TAIYIN_STATUS_OK) continue;
            for (size_t i = 0; i < count; ++i)
                print_solar_row(ctx, solar_tt[i].kind, start, solar_tt[i].contact_jd_tt, false, solar_direct);
        } else if (solar && scale == 'U') {
            const auto status = search_solar_eclipses_ut(&ctx, start, end, kind_filter, flags,
                solar_ut, cap, &count, &diagnostic);
            std::cout << status << ' ' << count << '\n';
            if (status != TAIYIN_STATUS_OK) continue;
            for (size_t i = 0; i < count; ++i)
                print_solar_row(ctx, solar_ut[i].kind, start, solar_ut[i].contact_jd_ut, true, solar_direct);
        } else if (scale == 'T') {
            const auto status = search_lunar_eclipses_tt(&ctx, start, end, kind_filter, flags,
                tt_results, cap, &count, &diagnostic);
            std::cout << status << ' ' << count << '\n';
            if (status != TAIYIN_STATUS_OK) continue;
            for (size_t i = 0; i < count; ++i) {
                auto& r = tt_results[i];
                print_row(ctx, r, start, r.maximum_jd_tt, r.contact_jd_tt, lunar_direct, false, mode == "--lunar-opm2-public");
            }
        } else if (scale == 'U') {
            const auto status = search_lunar_eclipses_ut(&ctx, start, end, kind_filter, flags,
                ut_results, cap, &count, &diagnostic);
            std::cout << status << ' ' << count << '\n';
            if (status != TAIYIN_STATUS_OK) continue;
            for (size_t i = 0; i < count; ++i) {
                auto& r = ut_results[i];
                print_row(ctx, r, start, r.maximum_jd_ut, r.contact_jd_ut, lunar_direct, true, mode == "--lunar-opm2-public");
            }
        } else {
            return 4;
        }
    }
    return std::cin.eof() ? 0 : 5;
}
