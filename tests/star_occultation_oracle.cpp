// Test-only: independent Taiyin search and Swiss 3 contact references.
#include "swephexp.h"
#include "taiyin/angle.h"
#include "taiyin/body_id.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/runtime/occultation_search.h"
#include "taiyin/runtime/observed_position.h"
#include "taiyin/runtime/runtime.h"
#include "taiyin/runtime/star_position.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::runtime;

static const char* names[] = {"antares", "spica", "regulus", "aldebaran", "hip_87937"};
static const char* swiss_names[] = {"Antares", "Spica", "Regulus", "Aldebaran"};

static bool swiss_margin(double ut1, int star, bool local, bool swiss_radius, double* out) {
    const int flags = SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_RADIANS | (local ? SEFLG_TOPOCTR : 0);
    double moon[6] = {}, star_place[6] = {};
    char name[256] = {}, error[256] = {};
    std::string(swiss_names[star]).copy(name, sizeof(name) - 1);
    const int a = swe_calc_ut(ut1, SE_MOON, flags, moon, error);
    const int b = swe_fixstar2_ut(name, ut1, flags, star_place, error);
    const int mask = SEFLG_JPLEPH | SEFLG_SWIEPH | SEFLG_MOSEPH;
    if (a < 0 || b < 0 || (a & mask) != SEFLG_SWIEPH || (b & mask) != SEFLG_SWIEPH) {
        std::cerr << "Swiss contact reference failed: " << error << '\n';
        return false;
    }
    // Use the same spherical radius as the port, not Swiss's native
    // occultation-limb convention. This is a check of independent positions.
    const double dh = std::sin((moon[1] - star_place[1]) * 0.5);
    const double ah = std::sin((moon[0] - star_place[0]) * 0.5);
    const double h = dh * dh + std::cos(moon[1]) * std::cos(star_place[1]) * ah * ah;
    const double separation = 2.0 * std::asin(std::sqrt(std::max(0.0, std::min(1.0, h))));
    const double r = moon[2] * 149597870.7;
    const double limb = swiss_radius ? std::asin(1738.15 / r) * 0.99916 : std::asin(1737.4 / r);
    *out = limb - separation;
    return true;
}

static bool swiss_contact(double seed, int star, bool local, bool swiss_radius, double* out) {
    double low = seed - 120.0 / 86400.0, high = seed + 120.0 / 86400.0;
    double fl, fh;
    if (!swiss_margin(low, star, local, swiss_radius, &fl) || !swiss_margin(high, star, local, swiss_radius, &fh)
        || (fl > 0) == (fh > 0)) return false;
    while (high - low > 1e-9) {
        const double mid = low + 0.5 * (high - low);
        double f;
        if (!swiss_margin(mid, star, local, swiss_radius, &f)) return false;
        if ((f > 0) == (fl > 0)) low = mid;
        else high = mid;
    }
    *out = low + 0.5 * (high - low);
    return true;
}

static void emit_time(SplitJulianDate t, SplitJulianDate start) {
    if (split_julian_date_is_finite(t)) std::cout << ' ' << (t - start) * 86400.0;
    else std::cout << " nan";
}

static bool cosine_and_haversine(const NativeCalcContext& ctx, SplitJulianDate t, int id,
        uint64_t flags, double* cosine, double* haversine) {
    const int moon = TAIYIN_BODY_MOON;
    ObservedPosition m, s;
    if (calc_observed_ut(&ctx, t, &moon, 1, flags, &m, nullptr) != TAIYIN_STATUS_OK
        || calc_observed_star_ut(&ctx, names[id], t, flags, &s, nullptr) != TAIYIN_STATUS_OK) return false;
    const double lon1 = m.apparent.longitude_rad, lon2 = s.apparent.longitude_rad;
    const double lat1 = m.apparent.latitude_rad, lat2 = s.apparent.latitude_rad;
    const double c1 = std::cos(lat1), c2 = std::cos(lat2);
    *cosine = (c1 * std::cos(lon1)) * (c2 * std::cos(lon2))
        + (c1 * std::sin(lon1)) * (c2 * std::sin(lon2)) + std::sin(lat1) * std::sin(lat2);
    const double a = std::sin(0.5 * (lat1 - lat2)), b = std::sin(0.5 * (lon1 - lon2));
    *haversine = a * a + c1 * c2 * b * b;
    return true;
}

int main(int argc, char** argv) {
    if (argc != 5) return 1;
    const std::string root(argv[1]);
    const std::string sun = root + "/sun.opm2", emb = root + "/emb.opm2", moon = root + "/moon.opm2";
    const char* paths[] = {sun.c_str(), emb.c_str(), moon.c_str()};
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = 3;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)
        || add_global_tsc1_star_catalog(argv[2]) != TAIYIN_STATUS_OK
        || add_global_tsc1_star_catalog(argv[3]) != TAIYIN_STATUS_OK) return 2;
    NativeCalcContext ctx;
    if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
        || native_context_set_delta_t_model(&ctx, dispatch::DELTA_T_ESTIMATED_DEFAULT,
            dispatch::EPHEMERIS_FAMILY_DE441) != TAIYIN_STATUS_OK) return 3;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
    swe_set_ephe_path(argv[4]);
    char version[256] = {};
    std::cout << swe_version(version) << '\n' << std::setprecision(17);

    int id, local, backward, first_only, mode, with_swiss;
    int64_t day, rust_max_day;
    double frac, lon, lat, height, delta_t_s, rust_max_frac;
    while (std::cin >> id >> local >> backward >> first_only >> mode >> with_swiss
            >> day >> frac >> lon >> lat >> height >> delta_t_s >> rust_max_day >> rust_max_frac) {
        if (id < 0 || id >= 5) return 4;
        if (local && native_context_set_observer_location(&ctx,
                native_observer_location_degrees(lon, lat, height)) != TAIYIN_STATUS_OK) return 4;
        const SplitJulianDate start(day, frac);
        uint64_t flags = 0;
        if (backward) flags |= TAIYIN_OCCULTATION_SEARCH_BACKWARD;
        if (first_only) flags |= TAIYIN_OCCULTATION_SEARCH_ONE_CANDIDATE;
        if (mode == 1) flags |= TAIYIN_NATIVE_POSITION_TRUEPOS;
        if (mode == 2) flags |= TAIYIN_NATIVE_POSITION_ASTROMETRIC;
        if (mode == 3) flags |= TAIYIN_NATIVE_POSITION_NO_GDEFL;
        if (mode == 4) flags |= TAIYIN_NATIVE_POSITION_NO_ABERR;
        LunarStarOccultationSearchResult event;
        EphemerisEvalDiagnostic diagnostic;
        const auto search = local ? search_next_local_lunar_star_occultation_ut
                                  : search_next_geocentric_lunar_star_occultation_ut;
        const auto status = search(&ctx, names[id], start, flags, &event, &diagnostic);
        if (status != TAIYIN_STATUS_OK && status != TAIYIN_EVENT_ERROR_NOT_FOUND) {
            char error[512] = {};
            format_ephemeris_eval_diagnostic(diagnostic, error, sizeof(error));
            std::cerr << names[id] << " from " << day << '+' << frac << ": " << status << ' ' << error << '\n';
            return 5;
        }
        std::cout << (status == TAIYIN_STATUS_OK) << ' ' << event.type_flags
                  << ' ' << event.candidate_count << ' ' << event.iteration_count << ' ' << event.evaluation_count;
        emit_time(event.candidate_jd_ut, start);
        emit_time(event.next_search_jd_ut, start);
        emit_time(event.jd_ut, start);
        emit_time(event.first_contact_jd_ut, start);
        emit_time(event.fourth_contact_jd_ut, start);
        if (status == TAIYIN_STATUS_OK && rust_max_day != 0) {
            const uint64_t observed = (flags & 0xffffffffull) | (local ? TAIYIN_OBSERVED_TOPOCENTRIC : 0u);
            const double h = 1.0 / 86400.0;
            double cpp_cos, rust_cos, unused, y0, y1, dy0, dy1;
            if (!cosine_and_haversine(ctx, event.jd_ut, id, observed, &cpp_cos, &y0)
                || !cosine_and_haversine(ctx, SplitJulianDate(rust_max_day, rust_max_frac), id, observed, &rust_cos, &y1)
                || !cosine_and_haversine(ctx, event.jd_ut - h, id, observed, &unused, &dy0)
                || !cosine_and_haversine(ctx, event.jd_ut + h, id, observed, &unused, &dy1)) return 9;
            // Independent diagnostic: the original search still minimizes
            // acos(dot). Haversine avoids cancellation for this check.
            std::cout << ' ' << cpp_cos - rust_cos << ' ' << 2.0 * (dy0 + dy1 - 2.0 * y0)
                      << ' ' << (y1 - y0);
        } else {
            std::cout << " nan nan nan";
        }
        if (!with_swiss || status != TAIYIN_STATUS_OK) {
            std::cout << " nan nan nan nan nan nan nan\n";
            continue;
        }
        const double jd0 = day + frac, maximum = jd0 + (event.jd_ut - start);
        const double c1 = jd0 + (event.first_contact_jd_ut - start);
        const double c4 = jd0 + (event.fourth_contact_jd_ut - start);
        // Hold delta T to RustEph's value close to this one event, so the
        // comparison is not primarily a difference between ΔT tables.
        swe_set_delta_t_userdef(delta_t_s / 86400.0);
        double geo[3] = {lon, lat, height};
        if (local) swe_set_topo(lon, lat, height);
        double s1, s4;
        if (!swiss_contact(c1, id, local, false, &s1) || !swiss_contact(c4, id, local, false, &s4)) return 6;
        std::cout << ' ' << (s1 - jd0) * 86400.0 << ' ' << (s4 - jd0) * 86400.0;
        if (local) {
            if (!swiss_contact(c1, id, true, true, &s1) || !swiss_contact(c4, id, true, true, &s4)) return 6;
            std::cout << ' ' << (s1 - jd0) * 86400.0 << ' ' << (s4 - jd0) * 86400.0;
            char star[256] = {}, error[256] = {};
            std::string(swiss_names[id]).copy(star, sizeof(star) - 1);
            double times[10] = {}, attrs[20] = {};
            const int result = swe_lun_occult_when_loc(maximum - 0.5, 0, star, SEFLG_SWIEPH,
                geo, times, attrs, SE_ECL_ONE_TRY, error);
            if (result < 0) {
                std::cerr << "Swiss native occultation: " << error << '\n';
                return 7;
            }
            if (result > 0 && std::abs(times[0] - maximum) < 0.25 && times[1] != 0 && times[4] != 0) {
                std::cout << ' ' << (times[0] - jd0) * 86400.0
                          << ' ' << (times[1] - jd0) * 86400.0 << ' ' << (times[4] - jd0) * 86400.0 << '\n';
                continue;
            }
        } else {
            std::cout << " nan nan";
        }
        std::cout << " nan nan nan\n";
    }
    return std::cin.eof() ? 0 : 8;
}
