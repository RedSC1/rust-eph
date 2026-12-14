// Test-only: evaluate visibility in Taiyin at the Rust search's contact dates.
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

int main(int argc, char** argv) {
    const bool corrections = argc == 4 && std::string(argv[3]) == "--corrections";
    if (argc != 3 && !corrections) return 1;
    const std::string root(argv[1]);
    const std::string files[] = {root + "/sun.opm2", root + "/emb.opm2", root + "/moon.opm2",
        root + "/mercury.opm2", root + "/venus.opm2", root + "/saturn.opm2", root + "/jupiter.opm2"};
    const char* paths[] = {files[0].c_str(), files[1].c_str(), files[2].c_str(), files[3].c_str(),
        files[4].c_str(), files[5].c_str(), files[6].c_str()};
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = corrections ? 7 : 6;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)
        || add_global_tsc1_star_catalog(argv[2]) != TAIYIN_STATUS_OK) return 2;
    NativeCalcContext ctx;
    if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
        || native_context_set_delta_t_model(&ctx, dispatch::DELTA_T_ESTIMATED_DEFAULT,
            dispatch::EPHEMERIS_FAMILY_DE441) != TAIYIN_STATUS_OK) return 3;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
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
    NativeAtmosphere atmosphere;
    atmosphere.pressure_mbar = 1008.0;
    atmosphere.temperature_celsius = 12.0;
    atmosphere.relative_humidity = 65.0;
    atmosphere.wavelength_micrometer = 0.55;
    if (native_context_set_atmosphere(&ctx, atmosphere) != TAIYIN_STATUS_OK) return 4;

    std::cout << std::setprecision(17);
    std::string key;
    int id, model;
    double lon, lat, height;
    while (std::cin >> key >> id >> model >> lon >> lat >> height) {
        if (native_context_set_observer_location(&ctx, native_observer_location_degrees(lon, lat, height))
            != TAIYIN_STATUS_OK) return 5;
        if (model >= 0 && native_context_set_refraction_model(&ctx, model) != TAIYIN_STATUS_OK) return 6;
        LunarStarOccultationSearchResult event;
        event.kind = id == 0 ? TAIYIN_OCCULTATION_KIND_LUNAR_STAR : TAIYIN_OCCULTATION_KIND_LUNAR_BODY;
        for (auto t : {&event.first_contact_jd_ut, &event.second_contact_jd_ut, &event.jd_ut,
            &event.third_contact_jd_ut, &event.fourth_contact_jd_ut}) {
            int64_t day;
            double frac;
            if (!(std::cin >> day >> frac)) return 7;
            if (day != 0) *t = SplitJulianDate(day, frac);
        }
        LunarOccultationLocalVisibility result;
        EphemerisEvalDiagnostic diagnostic;
        const uint64_t flags = model >= 0 ? TAIYIN_OCCULTATION_VISIBILITY_REFRACTION : 0;
        const auto status = id == 0
            ? compute_lunar_star_occultation_local_visibility_ut(&ctx, key.c_str(), &event, flags, &result, &diagnostic)
            : compute_lunar_body_occultation_local_visibility_ut(&ctx, id, &event, flags, &result, &diagnostic);
        if (status != TAIYIN_STATUS_OK) {
            char error[512] = {};
            format_ephemeris_eval_diagnostic(diagnostic, error, sizeof(error));
            std::cerr << key << '/' << id << ": " << status << ' ' << error << '\n';
            return 8;
        }
        std::cout << result.visibility_flags;
        for (const auto& s : {result.first_contact, result.second_contact, result.maximum,
            result.third_contact, result.fourth_contact}) {
            if (!s.valid) std::cout << " -1 nan nan nan nan nan nan";
            else std::cout << ' ' << s.visibility_flags << ' ' << s.moon_altitude_rad << ' ' << s.moon_azimuth_rad
                << ' ' << s.target_altitude_rad << ' ' << s.target_azimuth_rad
                << ' ' << s.sun_altitude_rad << ' ' << s.sun_azimuth_rad;
        }
        time(result.target_rise_jd_ut, event.first_contact_jd_ut);
        time(result.target_set_jd_ut, event.first_contact_jd_ut);
        int group = 0;
        for (auto pair : {result.visible_intervals, result.dark_visible_intervals}) {
            const int count = group++ == 0 ? result.visible_interval_count : result.dark_visible_interval_count;
            std::cout << ' ' << count;
            for (int i = 0; i < count; ++i) {
                time(pair[i].begin_jd_ut, event.first_contact_jd_ut);
                time(pair[i].end_jd_ut, event.first_contact_jd_ut);
            }
        }
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 9;
}
