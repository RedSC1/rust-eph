// Compares the geographic curves, or the closed map polygons with --map.
#include "taiyin/apparent_position.h"
#include "taiyin/body_id.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/lunar_limb_tll1.h"
#include "taiyin/physical_constants.h"
#include "taiyin/runtime/eclipse_search.h"
#include "taiyin/runtime/runtime.h"
#include "runtime/eclipse/eclipse_time.h"

#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

int main(int argc, char** argv) {
    using namespace taiyin;
    using namespace taiyin::runtime;
    bool map_mode = false;
    bool corrections = false;
    bool almanac = false;
    const char* limb = nullptr;
    if (argc < 2) return 2;
    for (int i = 2; i < argc; ++i) {
        const std::string option(argv[i]);
        if (option == "--map" && !map_mode) map_mode = true;
        else if (option == "--corrections" && !corrections) corrections = true;
        else if (option == "--almanac" && !almanac) almanac = true;
        else if (option == "--limb" && !limb && i + 1 < argc) limb = argv[++i];
        else return 2;
    }
    const std::string root(argv[1]);
    const std::string sun = root + "/sun.opm2";
    const std::string emb = root + "/emb.opm2";
    const std::string moon = root + "/moon.opm2";
    const std::string jupiter = root + "/jupiter.opm2";
    const char* paths[] = {sun.c_str(), emb.c_str(), moon.c_str(), jupiter.c_str()};
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = corrections ? 4 : 3;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)) return 3;
    if (limb && load_global_lunar_limb_model(limb) != TAIYIN_STATUS_OK) return 3;
    const uint64_t flags = limb ? uint64_t(TAIYIN_ECLIPSE_LUNAR_LIMB_CORRECTION) : 0u;

    NativeCalcContext context;
    if (native_context_set_geocentric_observer(&context, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&context) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&context, TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
        || native_context_set_delta_t_model(&context, dispatch::DELTA_T_ESTIMATED_DEFAULT,
            dispatch::EPHEMERIS_FAMILY_DE441) != TAIYIN_STATUS_OK) return 4;
    context.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
    ApparentDeflector deflectors[] = {*native_solar_deflector(), ApparentDeflector()};
    if (corrections) {
        deflectors[0].limit = TAIYIN_SOLAR_DEFLECTION_LIMIT;
        deflectors[1].body_id = 5;
        deflectors[1].schwarzschild_radius_au = 2.819e-3 / TAIYIN_AU_KM;
        deflectors[1].limit = 1e-9;
        if (native_context_set_deflectors(&context, deflectors, 2, 0) != TAIYIN_STATUS_OK) return 4;
        context.apparent_options.flags |= TAIYIN_APPARENT_SHAPIRO_DELAY;
    }
    context.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    context.model_context.precession_model_id = dispatch::PRECESSION_VONDRAK2011;
    context.model_context.nutation_model_id = dispatch::NUTATION_IAU2000B;
    context.eclipse_moon_radius_model_id = almanac ? dispatch::ECLIPSE_MOON_ALMANAC : dispatch::ECLIPSE_MOON_MEAN;

    std::cout << std::setprecision(17);
    int ut1;
    int64_t day;
    double fraction;
    size_t samples;
    while (std::cin >> ut1 >> day >> fraction >> samples) {
        const SplitJulianDate seed(day, fraction);
        size_t count = 0;
        SplitJulianDate tt = seed;
        if (ut1) {
            if (eclipse_ut_to_tt(context, seed, &tt, nullptr, nullptr) != TAIYIN_STATUS_OK) return 7;
        }
        SolarEclipseResult event;
        auto status = solve_solar_eclipse_at(&context, tt, flags | TAIYIN_ECLIPSE_INCLUDE_CONTACTS, &event, nullptr);
        if (status != TAIYIN_STATUS_OK) return 7;
        std::cout << (event.kind & TAIYIN_ECLIPSE_ALL_SOLAR);
        const SplitJulianDate epochs[] = {event.maximum_jd_tt,
            event.contact_jd_tt[TAIYIN_SOLAR_ECLIPSE_CONTACT_P1],
            event.contact_jd_tt[TAIYIN_SOLAR_ECLIPSE_CONTACT_C1],
            event.contact_jd_tt[TAIYIN_SOLAR_ECLIPSE_CONTACT_C4],
            event.contact_jd_tt[TAIYIN_SOLAR_ECLIPSE_CONTACT_P4]};
        for (const auto& epoch : epochs) {
            std::cout << ' ' << epoch.day_number << ' ' << epoch.day_fraction;
        }
        std::cout << ' ' << event.axis_distance_km << ' ' << event.penumbra_radius_km
            << ' ' << event.core_radius_km << ' ' << event.penumbral_margin_km
            << ' ' << event.central_margin_km << ' ' << event.maximum_latitude_deg
            << ' ' << event.maximum_longitude_deg << '\n';
        if (map_mode) {
            SolarEclipseRouteProductSummary summary{};
            const auto query = ut1 ? compute_solar_eclipse_route_map_product_ut_with_options
                : compute_solar_eclipse_route_map_product_tt_with_options;
            status = query(&context, seed, flags, samples, nullptr, 0, &count, &summary, nullptr);
            if (status != TAIYIN_STATUS_OK) {
                std::cerr << status << " while measuring map at JD " << day << '\n';
                return 8;
            }
            std::vector<SolarEclipseRouteProductPoint> vertices(count);
            if (count != 0) {
                status = query(&context, seed, flags, samples, vertices.data(), vertices.size(), &count, &summary, nullptr);
                if (status != TAIYIN_STATUS_OK || count != vertices.size()) return 9;
            }
            std::cout << summary.flags << ' ' << summary.core_polygon_point_count << ' '
                << summary.penumbral_polygon_point_count << ' ' << summary.half_magnitude_polygon_point_count
                << ' ' << summary.min_latitude_deg << ' ' << summary.max_latitude_deg << ' '
                << summary.min_unwrapped_longitude_deg << ' ' << summary.max_unwrapped_longitude_deg << '\n';
            for (const auto& p : vertices) {
                std::cout << p.point_kind << ' ' << p.source_curve_kind << ' ' << (p.jd_tt - seed) * 86400.0
                    << ' ' << (p.jd_ut - seed) * 86400.0 << ' ' << p.latitude_deg << ' ' << p.longitude_deg
                    << ' ' << p.unwrapped_longitude_deg << '\n';
            }
            std::cout << "end\n";
            continue;
        }
        const auto query = ut1 ? compute_solar_eclipse_route_curves_ut_with_options
            : compute_solar_eclipse_route_curves_tt_with_options;
        status = query(&context, seed, flags, samples, nullptr, 0, &count, nullptr);
        if (status != TAIYIN_STATUS_OK) {
            std::cerr << status << " while measuring route at JD " << day << '\n';
            return 5;
        }
        std::vector<SolarEclipseRouteCurvePoint> points(count);
        status = query(&context, seed, flags, samples, points.data(), count, &count, nullptr);
        if (status != TAIYIN_STATUS_OK) return 6;
        for (const auto& point : points) {
            if (point.curve_kind == TAIYIN_SOLAR_ROUTE_CURVE_CENTER_LINE
                || point.curve_kind == TAIYIN_SOLAR_ROUTE_CURVE_CORE_NORTH
                || point.curve_kind == TAIYIN_SOLAR_ROUTE_CURVE_CORE_SOUTH
                || point.curve_kind == TAIYIN_SOLAR_ROUTE_CURVE_PENUMBRAL_NORTH
                || point.curve_kind == TAIYIN_SOLAR_ROUTE_CURVE_PENUMBRAL_SOUTH
                || point.curve_kind == TAIYIN_SOLAR_ROUTE_CURVE_SUNRISE_MAX_A
                || point.curve_kind == TAIYIN_SOLAR_ROUTE_CURVE_SUNRISE_MAX_B
                || point.curve_kind == TAIYIN_SOLAR_ROUTE_CURVE_SUNSET_MAX_A
                || point.curve_kind == TAIYIN_SOLAR_ROUTE_CURVE_SUNSET_MAX_B) {
                std::cout << point.curve_kind << ' ' << (point.jd_tt - seed) * 86400.0
                          << ' ' << (point.jd_ut - seed) * 86400.0
                          << ' ' << point.latitude_deg << ' ' << point.longitude_deg << '\n';
            }
        }
        std::cout << "end\n";
    }
}
