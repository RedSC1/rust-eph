// Test-only; inject known EOP values to separate the coordinate calculation
// from either implementation's finals2000A parser.
#include "taiyin/corrections.h"
#include "taiyin/coordinates.h"
#include "taiyin/dispatch.h"
#include "taiyin/earth_rotation.h"
#include "taiyin/internal/eop.h"
#include "taiyin/observer.h"
#include "taiyin/physical_constants.h"
#include "taiyin/runtime/native_position.h"
#include "taiyin/runtime/runtime.h"
#include "runtime/apparent/observed_position_internal.h"

#include <iomanip>
#include <iostream>

using namespace taiyin;
using namespace taiyin::runtime;

int main(int argc, char** argv) {
    if (argc != 2) return 1;
    const char* paths[] = {argv[1]};
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = 1;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)) return 2;
    internal::EarthOrientationSample samples[3];
    for (int i = 0; i < 3; ++i) {
        const double jd = 2460407.5 + i;
        const double a = TAIYIN_ARCSEC_TO_RAD;
        samples[i] = {jd, -0.016 - i * 0.001, (0.103 + i * 0.001) * a,
            (0.193 - i * 0.001) * a, internal::sp_rad_for_jd(jd),
            (0.8 + i * 0.1) * 1e-3, (0.20 + i * 0.10) * a / 1000.0,
            (-0.30 + i * 0.10) * a / 1000.0};
    }
    const internal::EarthOrientationTable table = {samples, 3};
    if (!set_global_earth_orientation_table(&table)) return 3;
    NativeCalcContext ctx;
    if (native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
        || native_context_set_light_time_iteration(&ctx, 8, 1e-13) != TAIYIN_STATUS_OK) return 4;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    ctx.model_context.frame_route_id = dispatch::FRAME_ROUTE_EQUINOX;
    ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
    ctx.apparent_options.matrix_derivative_step_days = 0.001;
    ApparentDeflector deflectors[] = {*native_solar_deflector(), ApparentDeflector()};
    deflectors[0].limit = TAIYIN_SOLAR_DEFLECTION_LIMIT;
    deflectors[1].body_id = 5;
    deflectors[1].schwarzschild_radius_au = 2.819e-3 / TAIYIN_AU_KM;
    deflectors[1].limit = 1e-9;
    std::cout << std::setprecision(17);
    int target, precise, shapiro, modern;
    int64_t ud, td, cd;
    double uf, tf, cf, lon, lat, height;
    while (std::cin >> target >> precise >> shapiro >> modern >> ud >> uf >> td >> tf >> cd >> cf >> lon >> lat >> height) {
        const SplitJulianDate ut1(ud, uf), tt(td, tf), utc(cd, cf);
        const auto site = native_observer_location_degrees(lon, lat, height);
        ctx.model_context.precession_model_id = modern ? dispatch::PRECESSION_IAU2006 : dispatch::PRECESSION_VONDRAK2011;
        ctx.model_context.nutation_model_id = modern ? dispatch::NUTATION_IAU2000A : dispatch::NUTATION_IAU2000B;
        if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
            || native_context_set_deflectors(&ctx, deflectors, shapiro ? 2 : 1, 0) != TAIYIN_STATUS_OK
            || (shapiro ? native_context_enable_shapiro_delay(&ctx, 0)
                : native_context_disable_shapiro_delay(&ctx)) != TAIYIN_STATUS_OK) return 5;
        CartesianState station;
        if (precise) {
            if (native_context_set_precise_topocentric_observer(&ctx, site, utc, tt) != TAIYIN_STATUS_OK) return 6;
            station = ctx.apparent_options.observer_offset;
        } else if (compute_true_equator_model_observer_offset(ctx, site, ut1, tt, true, &station) != TAIYIN_STATUS_OK
            || native_context_set_topocentric_observer_offset(&ctx, station) != TAIYIN_STATUS_OK) return 7;

        const auto emit = [](const Vector3& value, double scale) {
            std::cout << value.x * scale << ' ' << value.y * scale << ' ' << value.z * scale << ' ';
        };
        emit(station.position_au, TAIYIN_AU_KM);
        emit(station.velocity_au_per_day, TAIYIN_AU_KM / 86400.0);
        emit(station.acceleration_au_per_day2, TAIYIN_AU_KM / (86400.0 * 86400.0));
        const auto flags = TAIYIN_NATIVE_POSITION_TOPOCENTRIC | TAIYIN_NATIVE_POSITION_XYZ | TAIYIN_NATIVE_POSITION_SPEED;
        double state[6] = {};
        for (int frame : {TAIYIN_APPARENT_FRAME_ICRF, TAIYIN_APPARENT_FRAME_TRUE_EQUATOR_OF_DATE}) {
            ctx.apparent_options.output_frame_id = frame;
            EphemerisEvalDiagnostic diag;
            uint32_t notes = 0;
            const auto status = calc_position_tt(&ctx, target, tt, flags, state, &diag, &notes);
            if (status != TAIYIN_STATUS_OK || (notes & (kResultFlagNumericalDerivative | kResultFlagFallbackOccurred))) {
                std::cerr << "C++ apparent status " << status << " flags " << notes << '\n';
                return 8;
            }
            if (frame == TAIYIN_APPARENT_FRAME_ICRF) {
                emit({state[0], state[1], state[2]}, TAIYIN_AU_KM);
                emit({state[3], state[4], state[5]}, TAIYIN_AU_KM / 86400.0);
            }
        }
        double gast, gast_rate;
        if (!gast_model_rad(ctx.model_context.precession_model_id, ctx.model_context.nutation_model_id, ut1, tt, &gast)
            || !gast_rate_model_rad_per_day(ctx.model_context.precession_model_id,
                ctx.model_context.nutation_model_id, tt, 0.0, 0.0, 0.001, &gast_rate)) return 9;
        const double local = gast + site.longitude_rad;
        const Vector3 p = {state[0], state[1], state[2]}, v = {state[3], state[4], state[5]};
        const auto horizontal = topocentric_position_to_horizontal(p, local, site.latitude_rad);
        HorizontalRates rates;
        if (!topocentric_velocity_to_horizontal_rates(p, v, local, gast_rate, site.latitude_rad, &rates)) return 10;
        const auto refracted = refract_horizontal_coordinates(horizontal, 1010, 10, 0.5, 0.55, RefractionModel::Bennett);
        const auto refracted_rates = refract_horizontal_rates(horizontal, rates, 1010, 10, 0.5, 0.55, RefractionModel::Bennett);
        std::cout << horizontal.azimuth_rad << ' ' << horizontal.altitude_rad << ' '
                  << rates.azimuth_rate_rad_per_day << ' ' << rates.altitude_rate_rad_per_day << ' '
                  << rates.distance_rate_au_per_day * TAIYIN_AU_KM / 86400.0 << ' '
                  << refracted.altitude_rad << ' ' << refracted_rates.altitude_rate_rad_per_day << '\n';
    }
    return std::cin.eof() ? 0 : 11;
}
