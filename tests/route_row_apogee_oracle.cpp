// Comparison only: RustEph does not link Taiyin. Link libtaiyin_astrology_extension
// and libtaiyin_ephemeris using their normal build options.
#include "taiyin/astrology/lunar_points.h"
#include "taiyin/body_id.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/lunar_limb_tll1.h"
#include "taiyin/physical_constants.h"
#include "taiyin/runtime/eclipse_search.h"
#include "taiyin/runtime/runtime.h"

#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

using namespace taiyin;
using namespace taiyin::runtime;

void print_point(const SolarEclipsePathPoint& p) {
    std::cout << ' ' << p.latitude_deg << ' ' << p.longitude_deg;
}

void print_row(const SolarEclipseRouteRow& row, SplitJulianDate origin) {
    std::cout << (row.jd_tt - origin) * 86400.0 << ' ' << (row.jd_ut - origin) * 86400.0
              << ' ' << row.path_width_km << ' ' << row.duration_seconds
              << ' ' << row.sun_altitude_deg << ' ' << row.sun_azimuth_deg;
    for (const auto* point : {&row.center_line, &row.penumbral_north_limit, &row.penumbral_south_limit,
            &row.north_limit, &row.south_limit, &row.half_magnitude_north_limit,
            &row.half_magnitude_south_limit}) {
        print_point(*point);
        std::cout << ' ' << point->sun_altitude_deg << ' ' << point->sun_azimuth_deg;
    }
    std::cout << '\n';
}

int main(int argc, char** argv) {
    if (argc != 2 && argc != 3) return 1;
    const std::string root(argv[1]);
    const std::string paths[] = {root + "/sun.opm2", root + "/emb.opm2", root + "/moon.opm2"};
    const char* names[] = {paths[0].c_str(), paths[1].c_str(), paths[2].c_str()};
    EphemerisRuntimeConfig cfg;
    cfg.source_paths = names;
    cfg.source_path_count = 3;
    cfg.load_packaged_data = false;
    cfg.load_builtin_eop = false;
    cfg.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(cfg)) return 2;
    if (argc == 3 && load_global_lunar_limb_model(argv[2]) != TAIYIN_STATUS_OK) return 3;
    NativeCalcContext ctx;
    if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
        || native_context_set_delta_t_model(&ctx, dispatch::DELTA_T_ESTIMATED_DEFAULT,
            dispatch::EPHEMERIS_FAMILY_DE441) != TAIYIN_STATUS_OK) return 4;
    ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    ctx.model_context.precession_model_id = dispatch::PRECESSION_VONDRAK2011;
    ctx.model_context.nutation_model_id = dispatch::NUTATION_IAU2000B;
    std::cout << std::setprecision(17);
    char mode;
    int opts;
    int64_t day;
    double fraction;
    while (std::cin >> mode >> opts >> day >> fraction) {
        const SplitJulianDate start(day, fraction);
        uint64_t flags = (opts & 1) ? TAIYIN_ECLIPSE_LUNAR_LIMB_CORRECTION : 0u;
        ctx.eclipse_moon_radius_model_id = (opts & 2) ? dispatch::ECLIPSE_MOON_ALMANAC : dispatch::ECLIPSE_MOON_MEAN;
        EphemerisEvalDiagnostic diagnostic;
        if (mode == 'W' || mode == 'w') {
            SolarEclipseWhere where{};
            const auto query = mode == 'W' ? compute_solar_eclipse_where_tt : compute_solar_eclipse_where_ut;
            const auto status = query(&ctx, start, flags, &where, &diagnostic);
            if (status != TAIYIN_STATUS_OK) { std::cerr << mode << ' ' << day << ' ' << fraction << ' ' << status << '\n'; return 5; }
            std::cout << (where.jd_tt - start) * 86400.0 << ' ' << (where.jd_ut - start) * 86400.0;
            for (const auto* point : {&where.center_line, &where.penumbral_north_limit,
                    &where.penumbral_south_limit, &where.north_limit, &where.south_limit}) print_point(*point);
            std::cout << ' ' << where.moon_angular_radius_deg << '\n';
        } else if (mode == 'R' || mode == 'r') {
            SolarEclipseRouteRow row{};
            const auto query = mode == 'R' ? compute_solar_eclipse_route_row_tt : compute_solar_eclipse_route_row_ut;
            const auto status = query(&ctx, start, flags, &row, &diagnostic);
            if (status != TAIYIN_STATUS_OK) { std::cerr << mode << ' ' << day << ' ' << fraction << ' ' << status << '\n'; return 6; }
            print_row(row, start);
        } else if (mode == 'B' || mode == 'b') {
            double seconds, minutes;
            if (!(std::cin >> seconds >> minutes)) return 7;
            const auto end = start + seconds / 86400.0;
            const auto query = mode == 'B' ? compute_solar_eclipse_route_tt : compute_solar_eclipse_route_ut;
            size_t count = 0;
            std::vector<SolarEclipseRouteRow> rows(128);
            const auto status = query(&ctx, start, end, minutes, flags, rows.data(), rows.size(), &count, &diagnostic);
            if (status != TAIYIN_STATUS_OK) { std::cerr << mode << ' ' << day << ' ' << fraction << ' ' << status << '\n'; return 7; }
            std::cout << count << '\n';
            for (size_t i = 0; i < count; ++i) print_row(rows[i], start);
        } else if (mode == 'A' || mode == 'a' || mode == 'F') {
            using namespace taiyin::astrology;
            uint32_t options = mode == 'A' ? TAIYIN_NATIVE_POSITION_TRUEPOS : 0u;
            if (opts == 0) {
                ctx.apparent_options.output_frame_id = TAIYIN_APPARENT_FRAME_ICRF;
            } else if (opts == 1) {
                ctx.apparent_options.output_frame_id = TAIYIN_APPARENT_FRAME_MEAN_ECLIPTIC_OF_DATE;
            } else {
                ctx.apparent_options.output_frame_id = TAIYIN_APPARENT_FRAME_TRUE_ECLIPTIC_OF_DATE;
            }
            LunarApsisPosition out{};
            const auto query = mode == 'F' ? calc_lunar_fitted_apogee_tt : calc_lunar_osculating_apogee_tt;
            const auto status = query(&ctx, start, options, &out, &diagnostic);
            if (status != TAIYIN_STATUS_OK) { std::cerr << mode << ' ' << day << ' ' << fraction << ' ' << status << '\n'; return 8; }
            std::cout << out.longitude_rad << ' ' << out.latitude_rad << ' ' << out.longitude_rate_rad_per_day << ' '
                      << out.latitude_rate_rad_per_day << ' ' << out.distance_au * TAIYIN_AU_KM << ' '
                      << out.distance_rate_au_per_day * TAIYIN_AU_KM << ' ' << out.extrapolated << '\n';
            ctx.apparent_options.output_frame_id = TAIYIN_APPARENT_FRAME_TRUE_ECLIPTIC_OF_DATE;
        } else return 9;
    }
    return std::cin.eof() ? 0 : 10;
}
