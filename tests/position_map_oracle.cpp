// Verification only: query Taiyin's production position, star and map APIs.
#include "taiyin/astrology/houses.h"
#include "taiyin/astrology/sidereal.h"
#include "taiyin/body_id.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/lunar_limb_tll1.h"
#include "taiyin/runtime/eclipse_search.h"
#include "taiyin/runtime/observed_position.h"
#include "taiyin/runtime/runtime.h"
#include "taiyin/runtime/star_position.h"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

using namespace taiyin;
using namespace taiyin::runtime;
using namespace taiyin::astrology;

int failed(const char* operation, Status status) {
    std::cerr << operation << ": " << status << '\n';
    return 1;
}

void values(const double (&v)[6]) {
    for (double x : v) std::cout << ' ' << x;
    std::cout << '\n';
}

int main(int argc, char** argv) {
    if (argc != 4 && argc != 5) return 2;
    const std::string dir(argv[1]);
    const std::string paths[] = {dir+"/sun.opm2", dir+"/emb.opm2", dir+"/moon.opm2", dir+"/mercury.opm2", dir+"/mars.opm2"};
    const char* files[] = {paths[0].c_str(), paths[1].c_str(), paths[2].c_str(), paths[3].c_str(), paths[4].c_str()};
    EphemerisRuntimeConfig config;
    config.source_paths = files;
    config.source_path_count = 5;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    NativeCalcContext base;
    if (!initialize_global_ephemeris_runtime(config)
        || native_context_set_geocentric_observer(&base, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&base) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&base, TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
        || native_context_set_delta_t_model(&base, dispatch::DELTA_T_ESTIMATED_DEFAULT,
                dispatch::EPHEMERIS_FAMILY_DE441) != TAIYIN_STATUS_OK
        || add_global_tsc1_star_catalog(argv[2]) != TAIYIN_STATUS_OK
        || add_global_tsf1_star_catalog(argv[3]) != TAIYIN_STATUS_OK) return 3;
    if (argc == 5 && load_global_lunar_limb_model(argv[4]) != TAIYIN_STATUS_OK) return 12;
    base.model_context.precession_model_id = dispatch::PRECESSION_VONDRAK2011;
    base.model_context.nutation_model_id = dispatch::NUTATION_IAU2000B;
    base.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    base.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
    const int custom = TAIYIN_SIDEREAL_AYANAMSHA_CUSTOM_START;
    const SplitJulianDate j2000(2451545, 0.0);
    if (add_reference_epoch_ayanamsha_model(custom, j2000, 0.4) != TAIYIN_STATUS_OK) return 4;
    std::cout << std::setprecision(17);

    char op;
    int64_t day;
    double frac;
    while (std::cin >> op >> day >> frac) {
        const SplitJulianDate t(day, frac);
        NativeCalcContext ctx = base;
        if (op == 'B' || op == 'b' || op == 'S' || op == 'X') {
            int frame, shapiro, model;
            uint32_t flags;
            std::string key;
            if (!(std::cin >> key >> frame >> flags >> shapiro >> model)) return 5;
            ctx.apparent_options.output_frame_id = frame;
            ctx.apparent_options.deflection_model_id = model;
            if (shapiro) ctx.apparent_options.flags |= TAIYIN_APPARENT_SHAPIRO_DELAY;
            double v[6]{};
            flags |= TAIYIN_NATIVE_POSITION_SPEED | TAIYIN_NATIVE_POSITION_XYZ;
            if (op == 'X') {
                SplitJulianDate tt;
                if (!ut1_to_tt_split_jd(t, native_context_delta_t_seconds(ctx, t), &tt)) return 11;
                const auto st = native_context_set_simple_topocentric_observer(&ctx,
                    native_observer_location_degrees(-96.8, 32.8, 180.0), t, tt);
                if (st != TAIYIN_STATUS_OK) return failed("topocentric setup", st);
                flags |= TAIYIN_NATIVE_POSITION_TOPOCENTRIC;
            }
            const Status st = op == 'S'
                ? calc_star_position_tt(&ctx, key.c_str(), t, flags, v, nullptr)
                : op == 'B' ? calc_position_tt(&ctx, std::stoi(key), t, flags, v, nullptr)
                : calc_position_ut(&ctx, std::stoi(key), t, flags, v, nullptr);
            if (st != TAIYIN_STATUS_OK) return failed("body or star state", st);
            values(v);
        } else if (op == 'O') {
            std::string key;
            double lon, lat, height;
            int refraction;
            uint64_t flags;
            if (!(std::cin >> key >> lon >> lat >> height >> flags >> refraction)) return 6;
            auto st = native_context_set_observer_location(&ctx, native_observer_location_degrees(lon, lat, height));
            if (st != TAIYIN_STATUS_OK) return failed("observer location", st);
            ctx.refraction_model_id = dispatch::REFRACTION_BENNETT;
            if (refraction) {
                st = native_context_set_atmosphere_pressure_temperature(&ctx, 1010.0, 12.0);
                if (st != TAIYIN_STATUS_OK) return failed("atmosphere", st);
                flags |= TAIYIN_OBSERVED_REFRACTION;
            }
            ObservedPosition out;
            st = calc_observed_star_ut(&ctx, key.c_str(), t,
                flags | TAIYIN_OBSERVED_SPEED | TAIYIN_OBSERVED_TOPOCENTRIC | TAIYIN_OBSERVED_HORIZONTAL,
                &out, nullptr);
            if (st != TAIYIN_STATUS_OK) return failed("observed star", st);
            const auto& s = out.apparent.apparent_state;
            std::cout << s.position_au.x << ' ' << s.position_au.y << ' ' << s.position_au.z << ' '
                << s.velocity_au_per_day.x << ' ' << s.velocity_au_per_day.y << ' ' << s.velocity_au_per_day.z << ' '
                << out.horizontal.azimuth_rad << ' ' << out.horizontal.altitude_rad << ' '
                << out.horizontal_rates.azimuth_rate_rad_per_day << ' ' << out.horizontal_rates.altitude_rate_rad_per_day << ' '
                << out.refracted_horizontal.altitude_rad << ' ' << out.refracted_horizontal_rates.altitude_rate_rad_per_day << '\n';
        } else if (op == 'Z' || op == 'z' || op == 'H') {
            int body, id, plane, policy, axes, epoch_ut1;
            uint32_t optical;
            if (!(std::cin >> body >> id >> plane >> policy >> axes >> epoch_ut1 >> optical)) return 7;
            const uint64_t planes[] = {0, TAIYIN_SIDEREAL_REFERENCE_J2000_ECLIPTIC,
                TAIYIN_SIDEREAL_REFERENCE_ECL_T0, TAIYIN_SIDEREAL_REFERENCE_SSY_PLANE, TAIYIN_SIDEREAL_REFERENCE_ECL_DATE};
            const uint64_t policies[] = {0, TAIYIN_SIDEREAL_RAW_REFERENCE_OFFSET, TAIYIN_SIDEREAL_USE_REFERENCE_PRECESSION};
            uint64_t flags = planes[plane] | policies[policy] | optical;
            if (epoch_ut1) flags |= TAIYIN_SIDEREAL_REFERENCE_EPOCH_UT1;
            const SplitJulianDate epoch = (plane == 2 || plane == 3)
                ? SplitJulianDate(2435553, 0.735) : SplitJulianDate(0, NAN);
            if (id < 0) id = custom;
            if (op == 'H') {
                auto st = native_context_set_observer_location(&ctx, native_observer_location_degrees(105.8, 23.6, 0.0));
                if (st != TAIYIN_STATUS_OK) return failed("house site", st);
                HouseResult h;
                st = calc_sidereal_houses_ut_ex(&ctx, t, TAIYIN_HOUSE_SYSTEM_PLACIDUS, id, flags, epoch, &h);
                if (st != TAIYIN_STATUS_OK) return failed("advanced houses", st);
                std::cout << h.ascendant_rad << ' ' << h.midheaven_rad << ' ' << h.vertex_rad << ' ' << h.east_point_rad;
                for (double cusp : h.cusp_longitude_rad) std::cout << ' ' << cusp;
                std::cout << '\n';
            } else {
                flags |= TAIYIN_NATIVE_POSITION_SPEED | TAIYIN_NATIVE_POSITION_RADIANS;
                if (axes) flags |= TAIYIN_NATIVE_POSITION_EQUATORIAL;
                if (axes == 2) flags |= TAIYIN_NATIVE_POSITION_NONUT;
                auto query = op == 'Z' ? calc_sidereal_coordinates_tt : calc_sidereal_coordinates_ut;
                for (uint64_t extra : {uint64_t(TAIYIN_NATIVE_POSITION_XYZ), uint64_t(0)}) {
                    SiderealCoordinates out;
                    const auto st = query(&ctx, id, body, t, flags | extra, &out, nullptr, epoch);
                    if (st != TAIYIN_STATUS_OK) return failed("sidereal coordinates", st);
                    std::cout << out.coordinate_frame_id;
                    values(out.values);
                }
            }
        } else if (op == 'M') {
            size_t samples, n = 0;
            if (!(std::cin >> samples)) return 8;
            const uint64_t flags = argc == 5 ? TAIYIN_ECLIPSE_LUNAR_LIMB_CORRECTION : 0u;
            const size_t capacity = 24*(samples+30);
            std::vector<SolarEclipseRouteCurvePoint> points(capacity);
            auto st = compute_solar_eclipse_route_curves_tt_with_options(&ctx, t, flags, samples,
                    points.data(), points.size(), &n, nullptr);
            if (st != TAIYIN_STATUS_OK) return failed("raw route curves", st);
            std::cout << n << '\n';
            for (size_t i = 0; i < n; ++i) {
                const auto& p = points[i];
                std::cout << p.curve_kind << ' ' << (p.jd_tt-t)*86400 << ' ' << p.latitude_deg << ' ' << p.longitude_deg << '\n';
            }
            SolarEclipseRouteProductSummary summary;
            std::vector<SolarEclipseRouteProductPoint> ring(capacity);
            st = compute_solar_eclipse_route_map_product_tt_with_options(&ctx, t, flags, samples,
                    ring.data(), ring.size(), &n, &summary, nullptr);
            if (st != TAIYIN_STATUS_OK) return failed("map rings", st);
            std::cout << summary.core_polygon_point_count << ' ' << summary.penumbral_polygon_point_count << ' '
                << summary.half_magnitude_polygon_point_count << ' ' << summary.flags << '\n';
            for (size_t i = 0; i < n; ++i) {
                const auto& p = ring[i];
                std::cout << p.source_curve_kind << ' ' << (p.jd_tt-t)*86400 << ' ' << p.latitude_deg << ' '
                    << p.longitude_deg << ' ' << p.unwrapped_longitude_deg << ' ' << p.point_kind << '\n';
            }
        } else return 9;
    }
    return std::cin.eof() ? 0 : 10;
}
