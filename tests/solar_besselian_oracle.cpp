// Test only: Taiyin elements, fit and instantaneous boundary on explicit DE441 OPM2.
#include "taiyin/body_id.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/runtime/eclipse_search.h"
#include "taiyin/runtime/runtime.h"

#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::runtime;

static void print_elements(const SolarBesselianElements& e) {
    std::cout << e.t_hours << ' ' << e.x << ' ' << e.y << ' ' << e.zeta << ' ' << e.d_deg
              << ' ' << e.mu_deg << ' ' << e.l1 << ' ' << e.l2 << ' ' << e.f1_deg << ' '
              << e.f2_deg << ' ' << e.tan_f1 << ' ' << e.tan_f2 << ' ' << e.gamma << ' ';
}

int main(int argc, char** argv) {
    if (argc != 2) return 1;
    const std::string root(argv[1]);
    const std::string files[] = {root + "/sun.opm2", root + "/emb.opm2", root + "/moon.opm2"};
    const char* paths[] = {files[0].c_str(), files[1].c_str(), files[2].c_str()};
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = 3;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)) return 2;
    NativeCalcContext ctx;
    if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
        || native_context_set_delta_t_model(&ctx, dispatch::DELTA_T_ESTIMATED_DEFAULT,
            dispatch::EPHEMERIS_FAMILY_DE441) != TAIYIN_STATUS_OK) return 3;
    ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    ctx.model_context.precession_model_id = dispatch::PRECESSION_VONDRAK2011;
    ctx.model_context.nutation_model_id = dispatch::NUTATION_IAU2000B;
    ctx.eclipse_moon_radius_model_id = dispatch::ECLIPSE_MOON_MEAN;

    std::cout << std::setprecision(17);
    char mode;
    int64_t day;
    double frac;
    while (std::cin >> mode >> day >> frac) {
        const SplitJulianDate tt(day, frac);
        ctx.eclipse_moon_radius_model_id = (mode == 'A' || mode == 'Q')
            ? dispatch::ECLIPSE_MOON_ALMANAC : dispatch::ECLIPSE_MOON_MEAN;
        if (mode == 'E' || mode == 'A') {
            SolarBesselianElements e;
            auto status = compute_solar_besselian_elements_tt(&ctx, tt, 0.0, &e, nullptr);
            if (status != TAIYIN_STATUS_OK) { std::cerr << "elements: " << status << '\n'; return 4; }
            print_elements(e);
        } else if (mode == 'P' || mode == 'Q') {
            double span, step;
            int degree;
            SolarBesselianPolynomial p;
            if (!(std::cin >> span >> step >> degree)) return 5;
            auto status = compute_solar_besselian_polynomial_tt(&ctx, tt, span, step, degree, &p, nullptr);
            if (status != TAIYIN_STATUS_OK) { std::cerr << "fit: " << status << '\n'; return 5; }
            print_elements(p.center);
            for (double x : {p.max_residual.x, p.max_residual.y, p.max_residual.zeta,
                             p.max_residual.d_deg, p.max_residual.mu_deg, p.max_residual.l1, p.max_residual.l2}) {
                std::cout << x << ' ';
            }
            for (const auto* c : {p.x, p.y, p.zeta, p.d_deg, p.mu_deg, p.l1, p.l2}) {
                for (size_t i = 0; i < TAIYIN_SOLAR_BESSELIAN_COEFF_COUNT; ++i) std::cout << c[i] << ' ';
            }
            for (double t : {-0.4 * span, 0.0, 0.36 * span}) {
                SolarBesselianElements e;
                if (evaluate_solar_besselian_polynomial(&p, t, &e) != TAIYIN_STATUS_OK) return 5;
                print_elements(e);
            }
        } else if (mode == 'B' || mode == 'U') {
            double lon, lat;
            LocalSolarEclipseBoundary b;
            if (!(std::cin >> lon >> lat)) return 6;
            auto status = mode == 'B'
                ? compute_local_solar_eclipse_boundary_tt(&ctx, tt, lon, lat, &b, nullptr)
                : compute_local_solar_eclipse_boundary_ut(&ctx, tt, lon, lat, &b, nullptr);
            if (status != TAIYIN_STATUS_OK) { std::cerr << "boundary: " << status << '\n'; return 6; }
            // This is not the route snapshot (`where`).
            std::cout << b.center_kind << ' ' << b.center_longitude_deg << ' ' << b.center_latitude_deg
                      << ' ' << b.umbra_north_longitude_deg << ' ' << b.umbra_north_latitude_deg
                      << ' ' << b.umbra_south_longitude_deg << ' ' << b.umbra_south_latitude_deg
                      << ' ' << b.umbra_width_km
                      << ' ' << b.penumbra_north_longitude_deg << ' ' << b.penumbra_north_latitude_deg
                      << ' ' << b.penumbra_south_longitude_deg << ' ' << b.penumbra_south_latitude_deg;
        } else {
            return 7;
        }
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 8;
}
