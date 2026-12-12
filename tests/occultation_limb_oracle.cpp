// Test-only: Taiyin TLL1 search with exactly the same OPM2 and star data as Rust.
#include "taiyin/body_id.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/runtime/lunar_limb.h"
#include "taiyin/runtime/occultation_search.h"
#include "taiyin/runtime/observed_position.h"
#include "taiyin/runtime/runtime.h"
#include "taiyin/runtime/star_position.h"
#include "runtime/eclipse/eclipse_time.h"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::runtime;

int main(int argc, char** argv) {
    if (argc != 4) return 1;
    const std::string root(argv[1]);
    const std::string files[] = {root + "/sun.opm2", root + "/emb.opm2", root + "/moon.opm2",
        root + "/mercury.opm2", root + "/venus.opm2", root + "/saturn.opm2"};
    const char* paths[] = {files[0].c_str(), files[1].c_str(), files[2].c_str(), files[3].c_str(),
        files[4].c_str(), files[5].c_str()};
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = 6;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)
        || add_global_tsc1_star_catalog(argv[3]) != TAIYIN_STATUS_OK
        || load_global_lunar_limb_model(argv[2]) != TAIYIN_STATUS_OK) return 2;

    NativeCalcContext ctx;
    if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
        || native_context_set_delta_t_model(&ctx, dispatch::DELTA_T_ESTIMATED_DEFAULT,
            dispatch::EPHEMERIS_FAMILY_DE441) != TAIYIN_STATUS_OK) return 3;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    ctx.model_context.precession_model_id = dispatch::PRECESSION_VONDRAK2011;
    ctx.model_context.nutation_model_id = dispatch::NUTATION_IAU2000B;
    ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;

    std::cout << std::setprecision(17);
    std::string key;
    int id, local, backward, one_candidate, mode;
    int64_t day;
    double fraction, radius, lon, lat;
    uint32_t type_filter;
    while (std::cin >> key >> id >> radius >> local >> lon >> lat >> day >> fraction
           >> backward >> one_candidate >> mode >> type_filter) {
        if (local && native_context_set_observer_location(&ctx, native_observer_location_degrees(lon, lat, 0))
                != TAIYIN_STATUS_OK) return 4;
        uint64_t flags = TAIYIN_OCCULTATION_LUNAR_LIMB_CORRECTION;
        if (backward) flags |= TAIYIN_OCCULTATION_SEARCH_BACKWARD;
        if (one_candidate) flags |= TAIYIN_OCCULTATION_SEARCH_ONE_CANDIDATE;
        if (mode == 1) flags |= TAIYIN_NATIVE_POSITION_TRUEPOS;
        if (mode == 2) flags |= TAIYIN_NATIVE_POSITION_ASTROMETRIC;
        flags |= static_cast<uint64_t>(type_filter) << 40;
        const SplitJulianDate start(day, fraction);
        if (mode == 3) {
            // Evaluate the topographic radius at a shared epoch. A near-zero
            // center separation can sweep across the PA grid in milliseconds.
            const int ids[] = {TAIYIN_BODY_MOON, id};
            ObservedPosition samples[2];
            SplitJulianDate tt;
            if (eclipse_ut_to_tt(ctx, start, &tt, nullptr, nullptr) != TAIYIN_STATUS_OK
                || calc_observed_ut(&ctx, start, ids, 2, local ? TAIYIN_OBSERVED_TOPOCENTRIC : 0,
                samples, nullptr) != TAIYIN_STATUS_OK) return 6;
            const auto moon = samples[0].apparent.apparent_state.position_au;
            const auto target = samples[1].apparent.apparent_state.position_au;
            Vector3 direction;
            LunarLimbViewCoordinates view;
            double radius_m;
            if (apparent_limb_direction_toward_target(moon, target, false, &direction) != TAIYIN_STATUS_OK
                || eval_lunar_limb_radius_from_apparent_frame_m(&ctx, tt, false,
                    TAIYIN_APPARENT_FRAME_TRUE_EQUATOR_OF_DATE, vector3_scale(moon, -1.0),
                    direction, &radius_m, &view) != TAIYIN_STATUS_OK) return 7;
            std::cout << std::asin(radius_m / (vector3_norm(moon) * 149597870.7 * 1000.0))
                      << ' ' << view.position_angle_deg << '\n';
            continue;
        }
        LunarStarOccultationSearchResult out;
        EphemerisEvalDiagnostic diagnostic;
        const auto star = local ? search_next_local_lunar_star_occultation_ut
                                : search_next_geocentric_lunar_star_occultation_ut;
        const auto status = id == 0 ? star(&ctx, key.c_str(), start, flags, &out, &diagnostic)
            : (local ? search_next_local_lunar_body_occultation_ut(&ctx, id, radius, start, flags, &out, &diagnostic)
                     : search_next_geocentric_lunar_body_occultation_ut(&ctx, id, radius, start, flags, &out, &diagnostic));
        const auto emit = [&](const SplitJulianDate& t) {
            if (split_julian_date_is_finite(t)) std::cout << ' ' << (t - start) * 86400.0;
            else std::cout << " nan";
        };
        std::cout << (status == TAIYIN_EVENT_ERROR_NOT_FOUND ? 1 : status) << ' ' << out.candidate_count;
        if (status == TAIYIN_STATUS_OK) {
            std::cout << ' ' << out.type_flags;
            emit(out.jd_ut);
            for (const auto& t : {out.first_contact_jd_ut, out.second_contact_jd_ut,
                                  out.third_contact_jd_ut, out.fourth_contact_jd_ut}) emit(t);
            std::cout << ' ' << out.separation_rad << ' ' << out.moon_radius_rad
                      << ' ' << out.target_radius_rad << ' ' << out.margin_rad;
        }
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 5;
}
