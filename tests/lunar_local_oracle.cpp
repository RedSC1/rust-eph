// Test-only Taiyin comparison for observer-dependent lunar eclipse visibility.
#include "taiyin/apparent_position.h"
#include "taiyin/body_id.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/physical_constants.h"
#include "taiyin/runtime/eclipse_search.h"
#include "taiyin/runtime/runtime.h"

#include <iomanip>
#include <iostream>
#include <limits>
#include <string>

using namespace taiyin;
using namespace taiyin::runtime;

template <typename Local>
void write_result(const Local& local, const SplitJulianDate& epoch, const SplitJulianDate& rise,
    const SplitJulianDate& set, const SplitJulianDate* contacts) {
    const auto offset = [&](const SplitJulianDate& t) {
        return split_julian_date_is_finite(t) ? (t - epoch) * 86400.0 : std::numeric_limits<double>::quiet_NaN();
    };
    std::cout << local.eclipse_kind << ' ' << local.visibility_flags << ' '
        << offset(rise) << ' ' << offset(set);
    for (size_t i = 0; i < TAIYIN_LUNAR_ECLIPSE_CONTACT_COUNT; ++i) {
        std::cout << ' ' << offset(contacts[i]) << ' ' << local.contact_moon_altitude_deg[i]
            << ' ' << local.contact_moon_azimuth_deg[i];
    }
    std::cout << '\n';
}

template <typename Global>
bool read_event(Global& event, SplitJulianDate* maximum, SplitJulianDate* contacts) {
    if (!(std::cin >> event.kind >> event.penumbral_magnitude >> event.umbral_magnitude)) return false;
    for (size_t i = 0; i < TAIYIN_LUNAR_ECLIPSE_CONTACT_COUNT; ++i) {
        int64_t day;
        double fraction;
        if (!(std::cin >> day >> fraction)) return false;
        contacts[i] = fraction < 0.0 ? SplitJulianDate(0, std::numeric_limits<double>::quiet_NaN())
            : SplitJulianDate(day, fraction);
    }
    *maximum = contacts[TAIYIN_LUNAR_ECLIPSE_CONTACT_GREATEST];
    return true;
}

int main(int argc, char** argv) {
    if (argc < 2 || argc > 4) return 1;
    const std::string root(argv[1]);
    const std::string sun = root + "/sun.opm2", emb = root + "/emb.opm2", moon = root + "/moon.opm2";
    const bool corrections = argc >= 3 && std::string(argv[2]) == "--corrections";
    if (argc == 4 && !corrections) return 1;
    const char* limb = argc == 4 ? argv[3] : (argc == 3 && !corrections ? argv[2] : nullptr);
    const std::string jupiter = root + "/jupiter.opm2";
    const char* paths[] = {sun.c_str(), emb.c_str(), moon.c_str(), jupiter.c_str()};
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = corrections ? 4 : 3;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)) return 2;
    if (limb && load_global_lunar_limb_model(limb) != TAIYIN_STATUS_OK) return 2;

    NativeCalcContext ctx;
    if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
        || native_context_set_delta_t_model(&ctx, dispatch::DELTA_T_ESTIMATED_DEFAULT,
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
    ctx.eclipse_moon_radius_model_id = dispatch::ECLIPSE_MOON_MEAN;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    ctx.model_context.precession_model_id = dispatch::PRECESSION_VONDRAK2011;
    ctx.model_context.nutation_model_id = dispatch::NUTATION_IAU2000B;

    int use_ut, supplied;
    int64_t day;
    double fraction, lon, lat, height, pressure, temperature;
    std::cout << std::setprecision(17);
    while (std::cin >> use_ut >> supplied >> day >> fraction >> lon >> lat >> height >> pressure >> temperature) {
        const SplitJulianDate epoch(day, fraction);
        const uint64_t flags = (pressure > 0.0 ? TAIYIN_LOCAL_LUNAR_ECLIPSE_REFRACTION : 0u)
            | (limb ? TAIYIN_ECLIPSE_LUNAR_LIMB_CORRECTION : 0u)
            | (corrections ? TAIYIN_ECLIPSE_LOCAL_PRECISE_VISIBILITY : 0u)
            | (supplied >= 4 ? TAIYIN_ECLIPSE_BACKWARD : 0u);
        if (native_context_set_observer_location(&ctx, native_observer_location_degrees(lon, lat, height)) != TAIYIN_STATUS_OK
            || (pressure > 0.0 && native_context_set_atmosphere_pressure_temperature(&ctx, pressure, temperature)
                != TAIYIN_STATUS_OK)) return 4;
        Status status;
        if (supplied >= 2 && supplied <= 5) {
            const auto filter = supplied % 2 == 0 ? LocalEclipseVisibility::IncludeInvisible
                                              : LocalEclipseVisibility::VisibleOnly;
            if (use_ut) {
                LocalLunarEclipseResultUt local;
                status = search_next_local_lunar_eclipse_ut_with_visibility(
                    &ctx, epoch, 0, flags, filter, &local, nullptr);
                if (status != TAIYIN_STATUS_OK) return 12;
                write_result(local, epoch, local.moonrise_jd_ut, local.moonset_jd_ut, local.contact_jd_ut);
            } else {
                LocalLunarEclipseResult local;
                status = search_next_local_lunar_eclipse_tt_with_visibility(
                    &ctx, epoch, 0, flags, filter, &local, nullptr);
                if (status != TAIYIN_STATUS_OK) return 13;
                write_result(local, epoch, local.moonrise_jd_tt, local.moonset_jd_tt, local.contact_jd_tt);
            }
            continue;
        }
        if (use_ut) {
            LunarEclipseResultUt global{};
            if (supplied) {
                if (!read_event(global, &global.maximum_jd_ut, global.contact_jd_ut)) return 5;
            } else if (solve_lunar_eclipse_at_ut(&ctx, epoch, TAIYIN_ECLIPSE_INCLUDE_CONTACTS,
                    &global, nullptr) != TAIYIN_STATUS_OK) return 6;
            LocalLunarEclipseResultUt local;
            status = compute_local_lunar_eclipse_visibility_ut(&ctx, &global, flags, &local, nullptr);
            if (status != TAIYIN_STATUS_OK) return 7;
            write_result(local, epoch, local.moonrise_jd_ut, local.moonset_jd_ut, local.contact_jd_ut);
        } else {
            LunarEclipseResult global{};
            if (supplied) {
                if (!read_event(global, &global.maximum_jd_tt, global.contact_jd_tt)) return 8;
            } else if (solve_lunar_eclipse_at(&ctx, epoch, TAIYIN_ECLIPSE_INCLUDE_CONTACTS,
                    &global, nullptr) != TAIYIN_STATUS_OK) return 9;
            LocalLunarEclipseResult local;
            status = compute_local_lunar_eclipse_visibility_tt(&ctx, &global, flags, &local, nullptr);
            if (status != TAIYIN_STATUS_OK) return 10;
            write_result(local, epoch, local.moonrise_jd_tt, local.moonset_jd_tt, local.contact_jd_tt);
        }
    }
    return std::cin.eof() ? 0 : 11;
}
