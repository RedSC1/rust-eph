// Test-only oracle. Swiss uses its own DE441-based compressed files.
#include "swephexp.h"
#include "taiyin/body_id.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/runtime/occultation_search.h"
#include "taiyin/runtime/observed_position.h"
#include "taiyin/runtime/runtime.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::runtime;

static bool swiss_margin(double ut1, int body, double radius, bool local, bool inner,
                         bool native_limb, double& out) {
    const int flags = SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_RADIANS | (local ? SEFLG_TOPOCTR : 0);
    const int mask = SEFLG_JPLEPH | SEFLG_SWIEPH | SEFLG_MOSEPH;
    double moon[6] = {}, target[6] = {};
    char error[256] = {};
    const int a = swe_calc_ut(ut1, SE_MOON, flags, moon, error);
    const int b = swe_calc_ut(ut1, body, flags, target, error);
    if (a < 0 || b < 0 || (a & mask) != SEFLG_SWIEPH || (b & mask) != SEFLG_SWIEPH) {
        std::cerr << "Swiss position/reference source failed: " << error << '\n';
        return false;
    }
    const double dh = std::sin((moon[1] - target[1]) * 0.5);
    const double ah = std::sin((moon[0] - target[0]) * 0.5);
    const double h = dh * dh + std::cos(moon[1]) * std::cos(target[1]) * ah * ah;
    const double separation = 2.0 * std::asin(std::sqrt(std::max(0.0, std::min(1.0, h))));
    // Swiss 3.00.01 swecl.c uses a different outer and inner lunar limb.
    const double m = std::asin((native_limb ? 1738.15 : 1737.4) / (moon[2] * 149597870.7))
        * (native_limb && inner ? 0.99916 : 1.0);
    if (native_limb && body == SE_MERCURY) radius = 2439.4;
    const double p = std::asin(radius / (target[2] * 149597870.7));
    out = (inner ? std::abs(m - p) : m + p) - separation;
    return true;
}

static bool swiss_contact(double seed, double maximum, int body, double radius, bool local,
                          bool inner, bool ingress, bool native_limb, double& out) {
    double a = seed - 120.0 / 86400.0, b = seed + 120.0 / 86400.0;
    if (ingress) b = std::min(b, maximum);
    else a = std::max(a, maximum);
    double fa, fb;
    if (!swiss_margin(a, body, radius, local, inner, native_limb, fa)
        || !swiss_margin(b, body, radius, local, inner, native_limb, fb)
        || (fa >= 0.0) == (fb >= 0.0)) return false;
    while (b - a > 1e-9) {
        const double mid = a + 0.5 * (b - a);
        double fm;
        if (!swiss_margin(mid, body, radius, local, inner, native_limb, fm)) return false;
        if ((fm >= 0.0) == (fa >= 0.0)) a = mid;
        else b = mid;
    }
    out = a + 0.5 * (b - a);
    return true;
}

static void emit_time(SplitJulianDate t, SplitJulianDate start) {
    if (split_julian_date_is_finite(t)) std::cout << ' ' << (t - start) * 86400.0;
    else std::cout << " nan";
}

// Diagnose closest-approach timing separately from contact roots. This is
// the C++ solver's dot product, not a replacement for its objective.
static bool separation_cosine(const NativeCalcContext& ctx, SplitJulianDate t,
                              int body, uint64_t flags, double& out) {
    const int ids[] = {TAIYIN_BODY_MOON, body};
    ObservedPosition xy[2];
    if (calc_observed_ut(&ctx, t, ids, 2, flags, xy, nullptr) != TAIYIN_STATUS_OK) return false;
    const auto& a = xy[0].apparent;
    const auto& b = xy[1].apparent;
    const double ca = std::cos(a.latitude_rad), cb = std::cos(b.latitude_rad);
    out = (ca * std::cos(a.longitude_rad)) * (cb * std::cos(b.longitude_rad))
        + (ca * std::sin(a.longitude_rad)) * (cb * std::sin(b.longitude_rad))
        + std::sin(a.latitude_rad) * std::sin(b.latitude_rad);
    return true;
}

int main(int argc, char** argv) {
    if (argc != 4) return 1;
    const std::string root(argv[1]), cob(argv[2]);
    const std::string files[] = {root + "/sun.opm2", root + "/emb.opm2", root + "/moon.opm2",
        root + "/mercury.opm2", root + "/venus.opm2", root + "/mars.opm2", root + "/jupiter.opm2",
        root + "/saturn.opm2", cob + "/jupiter_cob.opm2", cob + "/saturn_cob.opm2"};
    const char* paths[10];
    for (int i = 0; i != 10; ++i) paths[i] = files[i].c_str();
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = 10;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)) return 2;
    NativeCalcContext ctx;
    if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
        || native_context_set_delta_t_model(&ctx, dispatch::DELTA_T_ESTIMATED_DEFAULT,
            dispatch::EPHEMERIS_FAMILY_DE441) != TAIYIN_STATUS_OK) return 3;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
    swe_set_ephe_path(argv[3]);
    char version[256] = {};
    std::cout << swe_version(version) << '\n' << std::setprecision(17);

    int body, swiss_body, local, backward, first_only, mode, filter;
    int64_t day, peak_day;
    double frac, lon, lat, height, radius, delta_t_s, peak_frac;
    while (std::cin >> body >> swiss_body >> local >> backward >> first_only >> mode
            >> day >> frac >> lon >> lat >> height >> radius >> delta_t_s >> peak_day >> peak_frac >> filter) {
        if (local && native_context_set_observer_location(&ctx,
                native_observer_location_degrees(lon, lat, height)) != TAIYIN_STATUS_OK) return 4;
        const SplitJulianDate start(day, frac);
        uint64_t flags = 0;
        if (backward) flags |= TAIYIN_OCCULTATION_SEARCH_BACKWARD;
        if (first_only) flags |= TAIYIN_OCCULTATION_SEARCH_ONE_CANDIDATE;
        if (mode == 1) flags |= TAIYIN_NATIVE_POSITION_TRUEPOS;
        if (mode == 2) flags |= TAIYIN_NATIVE_POSITION_ASTROMETRIC;
        flags |= static_cast<uint64_t>(filter) << 40;
        LunarBodyOccultationSearchResult event;
        EphemerisEvalDiagnostic diagnostic;
        const auto status = local
            ? search_next_local_lunar_body_occultation_ut(&ctx, body, radius, start, flags, &event, &diagnostic)
            : search_next_geocentric_lunar_body_occultation_ut(&ctx, body, radius, start, flags, &event, &diagnostic);
        if (status != TAIYIN_STATUS_OK && status != TAIYIN_EVENT_ERROR_NOT_FOUND) {
            char error[512] = {};
            format_ephemeris_eval_diagnostic(diagnostic, error, sizeof(error));
            std::cerr << body << " from " << day << '+' << frac << ": " << status << ' ' << error << '\n';
            return 5;
        }
        std::cout << (status == TAIYIN_STATUS_OK) << ' ' << event.type_flags << ' ' << event.candidate_count;
        emit_time(event.candidate_jd_ut, start);
        emit_time(event.next_search_jd_ut, start);
        emit_time(event.jd_ut, start);
        const SplitJulianDate contacts[] = {event.first_contact_jd_ut, event.second_contact_jd_ut,
            event.third_contact_jd_ut, event.fourth_contact_jd_ut};
        for (auto t : contacts) emit_time(t, start);
        const double jd0 = day + frac;
        double native[10] = {}, attrs[20] = {};
        bool have_native = false;
        if (status == TAIYIN_STATUS_OK && swiss_body >= 0) {
            const double maximum = jd0 + (event.jd_ut - start);
            swe_set_delta_t_userdef(delta_t_s / 86400.0);
            if (local) swe_set_topo(lon, lat, height);
            for (int i = 0; i < 4; ++i) {
                double contact;
                if (!split_julian_date_is_finite(contacts[i])) std::cout << " nan";
                else if (swiss_contact(jd0 + (contacts[i] - start), maximum, swiss_body, radius,
                            local, i == 1 || i == 2, i < 2, false, contact)) std::cout << ' ' << (contact - jd0) * 86400.0;
                else return 6;
            }
            if (local) {
                char error[256] = {};
                double geo[] = {lon, lat, height};
                const int ret = swe_lun_occult_when_loc(maximum - 0.5, swiss_body, nullptr,
                    SEFLG_SWIEPH, geo, native, attrs, SE_ECL_ONE_TRY, error);
                if (ret < 0) {
                    std::cerr << "Swiss native occultation: " << error << '\n';
                    return 7;
                }
                have_native = ret > 0 && std::abs(native[0] - maximum) < 0.25;
            }
        } else std::cout << " nan nan nan nan";
        for (int i = 1; i <= 4; ++i) {
            if (have_native && native[i] != 0) std::cout << ' ' << (native[i] - jd0) * 86400.0;
            else std::cout << " nan";
        }
        for (int i = 1; i <= 4; ++i) {
            if (have_native && native[i] != 0) {
                double contact;
                if (!swiss_contact(native[i], native[0], swiss_body, radius, true,
                        i == 2 || i == 3, i < 3, true, contact)) return 10;
                std::cout << ' ' << (contact - native[i]) * 86400.0;
            } else std::cout << " nan";
        }
        if (status == TAIYIN_STATUS_OK && peak_day != 0) {
            uint64_t observed = local ? TAIYIN_OBSERVED_TOPOCENTRIC : 0;
            if (mode == 1) observed |= TAIYIN_OBSERVED_TRUEPOS;
            if (mode == 2) observed |= TAIYIN_OBSERVED_ASTROMETRIC;
            double a, b;
            if (!separation_cosine(ctx, event.jd_ut, body, observed, a)
                || !separation_cosine(ctx, SplitJulianDate(peak_day, peak_frac), body, observed, b)) return 9;
            std::cout << ' ' << a - b;
        } else std::cout << " nan";
        const auto& ph = event.phenomena;
        std::cout << ' ' << ph.diameter_ratio << ' ' << ph.magnitude << ' '
                  << ph.obscuration << ' ' << ph.occulted_fraction << ' ' << event.separation_rad
                  << ' ' << event.moon_radius_rad << ' ' << event.target_radius_rad;
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 8;
}
