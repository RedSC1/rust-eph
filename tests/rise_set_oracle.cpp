// Test-only adapter. No part of either reference is linked into the Rust crate.
#include "swephexp.h"
#include "taiyin/angle.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/runtime/moon_visibility.h"
#include "taiyin/runtime/planet_visibility.h"
#include "taiyin/runtime/runtime.h"
#include "taiyin/runtime/solar_visibility.h"

#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::runtime;

int swiss_target(int target) {
    switch (target) {
        case 10: return SE_SUN;
        case 301: return SE_MOON;
        case 199: return SE_MERCURY;
        case 299: return SE_VENUS;
        default: return -1;
    }
}

template <class Event>
bool print_taiyin(Status status, const Event& out, const SplitJulianDate& start) {
    if (status != TAIYIN_STATUS_OK) {
        std::cerr << "Taiyin failed with status " << status << '\n';
        return false;
    }
    const double seconds = out.altitude_state == 1 ? (out.jd_ut - start) * 86400.0 : 0.0;
    std::cout << out.altitude_state << ' ' << seconds;
    return true;
}

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: rise-set-oracle DE441.bsp SWISS_EPHE_PATH\n";
        return 1;
    }
    const char* paths[] = {argv[1]};
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = 1;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    if (!initialize_global_ephemeris_runtime(config)) return 2;
    NativeCalcContext ctx;
    if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_SPK) != TAIYIN_STATUS_OK
        || native_context_set_refraction_model(&ctx, dispatch::REFRACTION_BENNETT) != TAIYIN_STATUS_OK) return 2;
    ctx.model_context.precession_model_id = dispatch::PRECESSION_IAU2006;
    ctx.model_context.nutation_model_id = dispatch::NUTATION_IAU2000A;
    ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;

    swe_set_ephe_path(argv[2]);
    const auto prec = std::to_string(SEMOD_PREC_IAU_2006);
    const auto models = "0," + prec + "," + prec + "," +
        std::to_string(SEMOD_NUT_IAU_2000A) + ",0,0,0," +
        std::to_string(SEMOD_SIDT_IERS_CONV_2010);
    char samod[32] = {};
    models.copy(samod, sizeof(samod) - 1);
    swe_set_astro_models(samod, 0);
    char version[256] = {};
    std::cout << swe_version(version) << '\n' << std::setprecision(17);

    int target, event, limb;
    int64_t day;
    double fraction, days, delta_t, lon, lat, height, threshold, pressure, temp;
    while (std::cin >> target >> event >> limb >> day >> fraction >> days >> delta_t
                    >> lon >> lat >> height >> threshold >> pressure >> temp) {
        const SplitJulianDate start(day, fraction), end = start + days;
        const double horizon = threshold * TAIYIN_DEG_TO_RAD;
        const auto site = native_observer_location_degrees(lon, lat, height);
        if (native_context_set_observer_location(&ctx, site) != TAIYIN_STATUS_OK
            || native_context_set_atmosphere_pressure_temperature(&ctx, pressure > 0 ? pressure : 1010.0, temp) != TAIYIN_STATUS_OK) return 3;
        EphemerisEvalDiagnostic diagnostic;
        // Each family uses the same event and limb numbering, but different
        // public options. Keep the flags explicit for each reference call.
        const bool refract = pressure > 0;
        Status status;
        if (target == TAIYIN_BODY_SUN) {
            SolarVisibilityEventResult out;
            status = event >= 3 ? search_solar_transit_ut(&ctx, start, end, event, &out, &diagnostic)
                : search_solar_rise_set_at_horizon_ut(&ctx, start, end, event, limb, horizon,
                    refract ? TAIYIN_SOLAR_VISIBILITY_FLAG_REFRACTION | TAIYIN_SOLAR_VISIBILITY_STRICT_METEOROLOGY
                            : TAIYIN_SOLAR_VISIBILITY_FLAG_NO_REFRACTION, &out, &diagnostic);
            if (!print_taiyin(status, out, start)) return 4;
        } else if (target == TAIYIN_BODY_MOON) {
            MoonVisibilityEventResult out;
            status = event >= 3 ? search_moon_transit_ut(&ctx, start, end, event, &out, &diagnostic)
                : search_moon_rise_set_at_horizon_ut(&ctx, start, end, event, limb, horizon,
                    refract ? TAIYIN_MOON_VISIBILITY_FLAG_REFRACTION | TAIYIN_MOON_VISIBILITY_STRICT_METEOROLOGY
                            : TAIYIN_MOON_VISIBILITY_FLAG_NO_REFRACTION, &out, &diagnostic);
            if (!print_taiyin(status, out, start)) return 4;
        } else {
            PlanetVisibilityEventResult out;
            status = event >= 3 ? search_planet_transit_ut(&ctx, target, start, end, event, 0, &out, &diagnostic)
                : search_planet_rise_set_at_horizon_ut(&ctx, target, start, end, event, limb, horizon,
                    refract ? TAIYIN_PLANET_VISIBILITY_FLAG_REFRACTION | TAIYIN_PLANET_VISIBILITY_STRICT_METEOROLOGY
                            : TAIYIN_PLANET_VISIBILITY_FLAG_NO_REFRACTION, &out, &diagnostic);
            if (!print_taiyin(status, out, start)) return 4;
        }

        const int body = swiss_target(target);
        if (body < 0) return 5;
        double geo[] = {lon, lat, height};
        double jd = static_cast<double>(day) + fraction;
        swe_set_delta_t_userdef(delta_t / 86400.0);
        double event_jd = 0.0;
        char error[256] = {};
        double sample[6] = {};
        const int ephe_mask = SEFLG_JPLEPH | SEFLG_SWIEPH | SEFLG_MOSEPH;
        const int sample_flags = swe_calc(jd + delta_t / 86400.0, body, SEFLG_SWIEPH, sample, error);
        if (sample_flags < 0 || (sample_flags & ephe_mask) != SEFLG_SWIEPH) {
            std::cerr << "Swiss reference data not available for " << target << ": " << error << '\n';
            return 6;
        }
        int flags = 1 << (event - 1);
        if (event <= 2 && limb == 2) flags |= SE_BIT_DISC_CENTER;
        if (event <= 2 && !refract) flags |= SE_BIT_NO_REFRACTION;
        const int ref = swe_rise_trans_true_hor(jd, body, nullptr, SEFLG_SWIEPH,
            flags, geo, pressure, temp, threshold, &event_jd, error);
        if (ref != 0 && ref != -2) {
            std::cerr << "Swiss failed for " << target << ": " << error << '\n';
            return 6;
        }
        const double seconds = (event_jd - jd) * 86400.0;
        const bool inside = ref == 0 && seconds > 0.0 && seconds <= days * 86400.0;
        std::cout << ' ' << (inside ? 1 : 0) << ' ' << (inside ? seconds : 0.0) << '\n';
    }
    return std::cin.eof() ? 0 : 7;
}
