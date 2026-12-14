#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/runtime/event_search.h"
#include "taiyin/runtime/runtime.h"

#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::runtime;

int main(int argc, char** argv) {
    const bool local = argc == 4 && std::string(argv[3]) == "--local";
    if (argc != 3 && !local) return 1;
    const std::string mode = argv[1];
    if (mode != "spk" && mode != "opm2") return 1;
    const char* paths[] = {argv[2]};
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = 1;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)) return 2;

    NativeCalcContext ctx;
    if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&ctx, mode == "spk" ? TAIYIN_EPHEMERIS_ROUTE_SPK : TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
        || native_context_set_delta_t_model(&ctx, dispatch::DELTA_T_ESTIMATED_DEFAULT,
            dispatch::EPHEMERIS_FAMILY_UNKNOWN) != TAIYIN_STATUS_OK) return 3;
    ctx.model_context.precession_model_id = dispatch::PRECESSION_VONDRAK2011;
    ctx.model_context.nutation_model_id = dispatch::NUTATION_IAU2000B;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
    ctx.apparent_options.output_frame_id = TAIYIN_APPARENT_FRAME_TRUE_ECLIPTIC_OF_DATE;

    std::cout << std::setprecision(17);
    int body, reverse;
    int64_t day;
    double fraction;
    while (std::cin >> body >> reverse >> day >> fraction) {
        const SplitJulianDate start(day, fraction);
        uint64_t flags = reverse ? TAIYIN_EVENT_SEARCH_REVERSE : 0;
        if (mode == "opm2") flags |= TAIYIN_NATIVE_POSITION_ALLOW_BARYCENTER_APPROX;
        const auto seconds = [&](const SplitJulianDate& t) { return (t - start) * 86400.0; };
        SolarTransitSearchResult r;
        EphemerisEvalDiagnostic diagnostic;
        if (local) {
            double lon, lat, height;
            int refract;
            if (!(std::cin >> lon >> lat >> height >> refract)) return 5;
            flags |= refract ? TAIYIN_EVENT_SEARCH_REFRACTION : TAIYIN_EVENT_SEARCH_NO_REFRACTION;
            if (native_context_set_atmosphere_pressure_temperature(&ctx, 1010, 10) != TAIYIN_STATUS_OK
                || native_context_set_refraction_model(&ctx, dispatch::REFRACTION_BENNETT) != TAIYIN_STATUS_OK) return 6;
            LocalSolarTransitSearchResult l;
            const Status status = search_next_local_solar_transit_ut(&ctx, body, start,
                lon, lat, height, flags, &l, &diagnostic);
            std::cout << status;
            if (status == TAIYIN_STATUS_OK) {
                const auto& p = l.topocentric;
                const auto optional = [&](const SplitJulianDate& t) {
                    return split_julian_date_is_finite(t) ? seconds(t) : std::nan("");
                };
                std::cout << ' ' << l.visibility_flags
                    << ' ' << optional(p.t1_jd_ut) << ' ' << optional(p.t2_jd_ut)
                    << ' ' << seconds(p.greatest_jd_ut) << ' ' << optional(p.t3_jd_ut)
                    << ' ' << optional(p.t4_jd_ut)
                    << ' ' << optional(l.sunrise_jd_ut) << ' ' << optional(l.sunset_jd_ut)
                    << ' ' << p.minimum_separation_rad << ' ' << p.sun_radius_rad << ' ' << p.body_radius_rad;
                for (size_t i = 0; i < TAIYIN_SOLAR_TRANSIT_CONTACT_COUNT; ++i)
                    std::cout << ' ' << l.contact_sun_altitude_deg[i] << ' ' << l.contact_sun_azimuth_deg[i];
            }
            std::cout << '\n';
            continue;
        }
        const Status status = search_next_solar_transit_ut(&ctx, body, start, flags, &r, &diagnostic);
        std::cout << status;
        if (status == TAIYIN_STATUS_OK) {
            std::cout << ' ' << ((r.kind & TAIYIN_SOLAR_TRANSIT_FULL_DISK) != 0)
                      << ' ' << seconds(r.greatest_jd_ut)
                      << ' ' << r.minimum_separation_rad << ' ' << r.sun_radius_rad
                      << ' ' << r.body_radius_rad
                      << ' ' << seconds(r.t1_jd_ut) << ' ' << seconds(r.t2_jd_ut)
                      << ' ' << seconds(r.t3_jd_ut) << ' ' << seconds(r.t4_jd_ut);
        }
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 4;
}
