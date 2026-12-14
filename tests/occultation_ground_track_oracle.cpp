// Test-only: emit Taiyin's central ground track, limits and polygon.
#include "taiyin/apparent_position.h"
#include "taiyin/body_id.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/physical_constants.h"
#include "taiyin/runtime/occultation_search.h"
#include "taiyin/runtime/runtime.h"
#include "taiyin/runtime/star_position.h"

#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::runtime;

static void time(SplitJulianDate t, SplitJulianDate start) {
    if (split_julian_date_is_finite(t)) std::cout << ' ' << (t - start) * 86400.0;
    else std::cout << " nan";
}

static void point(const LunarOccultationWherePathPoint& p, SplitJulianDate start) {
    time(p.jd_ut, start);
    std::cout << ' ' << p.longitude_deg << ' ' << p.latitude_deg;
}

int main(int argc, char** argv) {
    const bool corrected = argc == 5 && std::string(argv[4]) == "--corrections";
    if (argc != 4 && !corrected) return 1;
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
    if (!initialize_global_ephemeris_runtime(config)
        || add_global_tsc1_star_catalog(argv[3]) != TAIYIN_STATUS_OK) return 2;
    NativeCalcContext ctx;
    if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
        || native_context_set_delta_t_model(&ctx, dispatch::DELTA_T_ESTIMATED_DEFAULT,
            dispatch::EPHEMERIS_FAMILY_DE441) != TAIYIN_STATUS_OK) return 3;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
    ApparentDeflector deflectors[] = {*native_solar_deflector(), ApparentDeflector()};
    if (corrected) {
        deflectors[0].limit = TAIYIN_SOLAR_DEFLECTION_LIMIT;
        deflectors[1].body_id = 5;
        deflectors[1].schwarzschild_radius_au = 2.819e-3 / TAIYIN_AU_KM;
        deflectors[1].limit = 1e-9;
        if (native_context_set_deflectors(&ctx, deflectors, 2, 0) != TAIYIN_STATUS_OK) return 3;
        ctx.apparent_options.flags |= TAIYIN_APPARENT_SHAPIRO_DELAY;
    }

    if (native_context_set_atmosphere_pressure_temperature(&ctx, 1010.0, 10.0) != TAIYIN_STATUS_OK) return 7;
    std::cout << std::setprecision(17);
    std::string key;
    int id, mode;
    int64_t day;
    double frac, radius;
    while (std::cin >> key >> id >> mode >> day >> frac >> radius) {
        LunarStarOccultationSearchResult event;
        event.kind = id == 0 ? TAIYIN_OCCULTATION_KIND_LUNAR_STAR : TAIYIN_OCCULTATION_KIND_LUNAR_BODY;
        event.jd_ut = SplitJulianDate(day, frac);
        // Deliberately tight, to verify that a route is not cut to C1/C4.
        event.first_contact_jd_ut = event.jd_ut - 1e-5;
        event.fourth_contact_jd_ut = event.jd_ut + 1e-5;
        uint64_t flags = 0;
        if (mode == 1) flags = TAIYIN_NATIVE_POSITION_TRUEPOS;
        if (mode == 2) flags = TAIYIN_NATIVE_POSITION_ASTROMETRIC;
        if (mode == 3) flags = TAIYIN_NATIVE_POSITION_NO_ABERR | TAIYIN_OCCULTATION_VISIBILITY_REFRACTION;
        LunarOccultationWhereResult result;
        EphemerisEvalDiagnostic diagnostic;
        const auto status = id == 0
            ? compute_lunar_star_occultation_where_ut(&ctx, key.c_str(), &event, flags, &result, &diagnostic)
            : compute_lunar_body_occultation_where_ut(&ctx, id, radius, &event, flags, &result, &diagnostic);
        if (status != TAIYIN_STATUS_OK) {
            char error[512] = {};
            format_ephemeris_eval_diagnostic(diagnostic, error, sizeof(error));
            std::cerr << key << '/' << id << ": " << status << ' ' << error << '\n';
            return 4;
        }
        const auto& ph = result.phenomena;
        const auto& vis = result.local_sample;
        std::cout << result.type_flags << ' ' << result.longitude_deg << ' ' << result.latitude_deg
                  << ' ' << result.moon_radius_rad << ' ' << result.target_radius_rad << ' ' << result.margin_rad
                  << ' ' << ph.angular_distance_rad << ' ' << ph.diameter_ratio << ' ' << ph.magnitude
                  << ' ' << ph.obscuration << ' ' << ph.occulted_fraction << ' ' << vis.visibility_flags
                  << ' ' << vis.moon_altitude_rad << ' ' << vis.moon_azimuth_rad
                  << ' ' << vis.target_altitude_rad << ' ' << vis.target_azimuth_rad
                  << ' ' << vis.sun_altitude_rad << ' ' << vis.sun_azimuth_rad << '\n';
        std::cout << result.center_line_hits_earth;
        if (!result.center_line_hits_earth) {
            if (result.center_line_path_count != 0 || result.outer_limit_path_count != 0
                || result.visible_region_polygon_count != 0) return 6;
            std::cout << " 0\n";
            continue;
        }
        std::cout << ' ' << result.longitude_deg << ' ' << result.latitude_deg;
        time(result.center_line_begin_jd_ut, event.jd_ut);
        time(result.center_line_end_jd_ut, event.jd_ut);
        std::cout << ' ' << result.center_line_path_distance_km << ' ' << result.outer_limit_mean_width_km
                  << ' ' << result.outer_limit_max_width_km << ' ' << result.center_line_path_count
                  << ' ' << result.outer_limit_path_count;
        for (int i = 0; i < result.center_line_path_count; ++i) point(result.center_line_path[i], event.jd_ut);
        for (int i = 0; i < result.outer_limit_path_count; ++i) {
            point(result.outer_north_path[i], event.jd_ut);
            point(result.outer_south_path[i], event.jd_ut);
        }
        std::cout << ' ' << result.visible_region_polygon_count;
        if (result.visible_region_polygon_count > 0) {
            std::cout << ' ' << result.visible_region_min_longitude_deg
                      << ' ' << result.visible_region_max_longitude_deg
                      << ' ' << result.visible_region_min_latitude_deg
                      << ' ' << result.visible_region_max_latitude_deg;
            for (int i = 0; i < result.visible_region_polygon_count; ++i) {
                point(result.visible_region_polygon[i], event.jd_ut);
            }
        }
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 5;
}
