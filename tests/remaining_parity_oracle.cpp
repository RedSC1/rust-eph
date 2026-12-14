// Verification only: compile against Taiyin's astrology and ephemeris archives.
#include "taiyin/astrology/houses.h"
#include "taiyin/astrology/sidereal.h"
#include "taiyin/body_id.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/internal/star_file.h"
#include "taiyin/runtime/eclipse_search.h"
#include "taiyin/runtime/event_search.h"
#include "taiyin/runtime/runtime.h"
#include "taiyin/runtime/solar_visibility.h"
#include "taiyin/time.h"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

using namespace taiyin;
using namespace taiyin::runtime;
using namespace taiyin::astrology;

int main(int argc, char** argv) {
    if (argc != 3) return 1;
    const std::string dir(argv[1]);
    const std::string paths[] = {dir+"/sun.opm2", dir+"/emb.opm2", dir+"/moon.opm2"};
    const char* files[] = {paths[0].c_str(), paths[1].c_str(), paths[2].c_str()};
    EphemerisRuntimeConfig config;
    config.source_paths = files;
    config.source_path_count = 3;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    NativeCalcContext ctx;
    if (!initialize_global_ephemeris_runtime(config)
        || native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
        || native_context_set_delta_t_model(&ctx, dispatch::DELTA_T_ESTIMATED_DEFAULT,
                dispatch::EPHEMERIS_FAMILY_DE441) != TAIYIN_STATUS_OK) return 2;
    ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    ctx.model_context.precession_model_id = dispatch::PRECESSION_VONDRAK2011;
    ctx.model_context.nutation_model_id = dispatch::NUTATION_IAU2000B;
    const int custom = TAIYIN_SIDEREAL_AYANAMSHA_CUSTOM_START;
    const SplitJulianDate j2000(2451545, 0.0);
    if (add_reference_epoch_ayanamsha_model(custom, j2000, 0.4) != TAIYIN_STATUS_OK) return 20;
    std::vector<uint8_t> stars;
    Tsc1Catalog star_catalog;
    if (!internal::build_tsc1_catalog_bytes_from_star_file(argv[2], &stars)
        || !tsc1_catalog_load_from_memory(&star_catalog, stars.data(), stars.size())) return 3;

    std::cout << std::setprecision(17);
    char mode;
    while (std::cin >> mode) {
        if (mode == 'D') {
            CalendarDateTime d{};
            if (!(std::cin >> d.year >> d.month >> d.day >> d.hour >> d.minute >> d.second)) return 4;
            SplitJulianDate t;
            if (!julian_day_split(d, &t) || !reverse_julian_day_split(t, &d)) return 5;
            std::cout << t.day_number << ' ' << t.day_fraction << ' ' << d.year << ' ' << d.month << ' '
                      << d.day << ' ' << d.hour << ' ' << d.minute << ' ' << d.second << '\n';
            continue;
        }
        if (mode == 'S') {
            std::string key;
            if (!(std::cin >> key)) return 6;
            const auto* r = tsc1_catalog_find(&star_catalog, key);
            if (!r) return 7;
            std::cout << r->ra_deg << ' ' << r->dec_deg << ' ' << r->pm_ra_mas_yr << ' '
                      << r->pm_dec_mas_yr << ' ' << r->parallax_mas << ' ' << r->radial_velocity_km_s
                      << ' ' << r->reference_epoch << ' ' << r->magnitude << '\n';
            continue;
        }
        int64_t day;
        double f;
        if (!(std::cin >> day >> f)) return 8;
        const SplitJulianDate t(day, f);
        if (mode == 'H' || mode == 'h') {
            int system, zodiac;
            double lon, lat;
            if (!(std::cin >> system >> zodiac >> lon >> lat)) return 9;
            if (native_context_set_observer_location(&ctx, native_observer_location_degrees(lon, lat, 0.0))
                    != TAIYIN_STATUS_OK) return 10;
            HouseResult house;
            Status status;
            if (zodiac) {
                auto query = mode == 'H' ? calc_sidereal_houses_tt_ex : calc_sidereal_houses_ut_ex;
                const auto ref = zodiac == 2 ? TAIYIN_SIDEREAL_REFERENCE_ECL_T0 : 0ull;
                const int ayanamsha = zodiac == 2 ? custom : TAIYIN_SIDEREAL_AYANAMSHA_LAHIRI;
                status = query(&ctx, t, system, ayanamsha, ref,
                               zodiac == 2 ? j2000 : SplitJulianDate(0, NAN), &house);
            } else {
                auto query = mode == 'H' ? calc_houses_tt : calc_houses_ut;
                status = query(&ctx, t, system, &house);
            }
            if (status != TAIYIN_STATUS_OK) return 11;
            std::cout << house.armc_rate_rad_per_day << ' ' << house.ascendant_rate_rad_per_day << ' '
                      << house.midheaven_rate_rad_per_day << ' ' << house.vertex_rate_rad_per_day << ' '
                      << house.east_point_rate_rad_per_day;
            for (double rate : house.cusp_longitude_rate_rad_per_day) std::cout << ' ' << rate;
            std::cout << '\n';
        } else if (mode == 'P' || mode == 'p') {
            double span, phase, step;
            if (!(std::cin >> span >> phase >> step)) return 12;
            SplitJulianDate hits[32];
            size_t count = 0;
            auto query = mode == 'P' ? search_lunar_phase_crossings_tt : search_lunar_phase_crossings_ut;
            if (query(&ctx, phase, t, t+span, step, 0, hits, 32, &count, nullptr) != TAIYIN_STATUS_OK) return 13;
            std::cout << count;
            for (size_t i = 0; i < count; ++i) std::cout << ' ' << (hits[i]-t)*86400;
            std::cout << '\n';
        } else if (mode == 'T') {
            double lon, lat, height;
            if (!(std::cin >> lon >> lat >> height)) return 14;
            SolarTransitFastResult out;
            if (compute_solar_transit_fast_tt(&ctx, t, lon, lat, height, &out) != TAIYIN_STATUS_OK) return 15;
            std::cout << (out.transit_jd_tt-t)*86400 << ' ' << out.altitude_rad << ' ' << out.azimuth_rad
                      << ' ' << out.sample_count << ' ' << out.refine_count << '\n';
        } else if (mode == 'C' || mode == 'c') {
            size_t samples, count = 0;
            if (!(std::cin >> samples)) return 16;
            std::vector<SolarEclipseRouteCurvePoint> points(24*(samples+24));
            const auto query = mode == 'C' ? compute_solar_eclipse_route_curves_tt_with_options
                                          : compute_solar_eclipse_route_curves_ut_with_options;
            if (query(&ctx, t, 0, samples, points.data(), points.size(), &count, nullptr)
                    != TAIYIN_STATUS_OK) return 17;
            const auto start = TAIYIN_SOLAR_ROUTE_CURVE_PARTIAL_BEGIN_A;
            const auto end = TAIYIN_SOLAR_ROUTE_CURVE_PARTIAL_END_B;
            size_t used = 0;
            for (size_t i = 0; i < count; ++i) used += points[i].curve_kind >= start && points[i].curve_kind <= end;
            std::cout << used << '\n';
            for (size_t i = 0; i < count; ++i) {
                const auto& p = points[i];
                if (p.curve_kind >= start && p.curve_kind <= end) {
                    std::cout << p.curve_kind - start << ' ' << (p.jd_tt-t)*86400 << ' '
                              << p.latitude_deg << ' ' << p.longitude_deg << '\n';
                }
            }
        } else return 18;
        continue;
    }
    tsc1_catalog_destroy(&star_catalog);
    return std::cin.eof() ? 0 : 19;
}
