// Test-only adapter. No Swiss code or catalog data enters the Rust crate.
#include "swephexp.h"
#include "runtime/apparent/builtin_star_position.h"
#include "taiyin/angle.h"
#include "taiyin/apparent_position.h"
#include "taiyin/body_id.h"
#include "taiyin/coordinates.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/observer.h"
#include "taiyin/physical_constants.h"
#include "taiyin/runtime/runtime.h"
#include "taiyin/runtime/star_position.h"

#include <cstring>
#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::runtime;

static bool swiss_star(int target, double jd, int flags, double out[6]) {
    char key[256] = {};
    std::strcpy(key, target == 0 ? ",alVir" : ",V2500 Oph");
    char error[256] = {};
    const int result = swe_fixstar2(key, jd, SEFLG_SWIEPH | SEFLG_EQUATORIAL | SEFLG_RADIANS
        | SEFLG_ICRS | SEFLG_J2000 | flags, out, error);
    if (result < 0 || (result & (SEFLG_JPLEPH | SEFLG_SWIEPH | SEFLG_MOSEPH)) != SEFLG_SWIEPH) {
        std::cerr << "Swiss fixed-star error: " << error << '\n';
        return false;
    }
    return true;
}

int main(int argc, char** argv) {
    if (argc != 5) {
        std::cerr << "usage: fixed-star-oracle DE441_OPM2_SHARD LITE_TSC1 FULL_TSC1 SWISS_EPHE_PATH\n";
        return 1;
    }
    const std::string root(argv[1]);
    const std::string sun = root + "/sun.opm2", emb = root + "/emb.opm2", moon = root + "/moon.opm2";
    const char* paths[] = {sun.c_str(), emb.c_str(), moon.c_str()};
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = 3;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)
        || add_global_tsc1_star_catalog(argv[2]) != TAIYIN_STATUS_OK
        || add_global_tsc1_star_catalog(argv[3]) != TAIYIN_STATUS_OK) return 2;

    NativeCalcContext ctx;
    if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_OPM2) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK) return 3;
    ctx.model_context.precession_model_id = dispatch::PRECESSION_IAU2006;
    ctx.model_context.nutation_model_id = dispatch::NUTATION_IAU2000A;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
    swe_set_ephe_path(argv[4]);
    char version[256] = {};
    std::cout << swe_version(version) << '\n' << std::setprecision(17);

    int target, use_catalog;
    int64_t tt_day, ut_day;
    double tt_fraction, ut_fraction, lon, lat, height;
    BuiltinStarAstrometry astrometry{};
    while (std::cin >> target >> use_catalog >> tt_day >> tt_fraction >> ut_day >> ut_fraction
            >> lon >> lat >> height >> astrometry.ra_icrf_rad >> astrometry.dec_icrf_rad
            >> astrometry.pm_ra_mas_per_year >> astrometry.pm_dec_mas_per_year
            >> astrometry.parallax_mas >> astrometry.radial_velocity_km_per_second
            >> astrometry.reference_jd_tdb) {
        const SplitJulianDate tt(tt_day, tt_fraction), ut1(ut_day, ut_fraction);
        const char* name = target == 0 ? "Spica" : "hip_87937";
        auto taiyin_star = [&](int frame, uint64_t flags, double out[6]) {
            ctx.apparent_options.output_frame_id = frame;
            EphemerisEvalDiagnostic d;
            const auto status = use_catalog ? calc_star_position_tt(&ctx, name, tt, flags, out, &d)
                : calc_builtin_star_position_tt(&ctx, astrometry, tt, flags, out, &d);
            if (status != TAIYIN_STATUS_OK) {
                char message[512] = {};
                format_ephemeris_eval_diagnostic(d, message, sizeof(message));
                std::cerr << "Taiyin " << name << " status " << status << ": " << message << '\n';
                return false;
            }
            return true;
        };
        for (int frame : {TAIYIN_APPARENT_FRAME_ICRF, TAIYIN_APPARENT_FRAME_TRUE_EQUATOR_OF_DATE,
                          TAIYIN_APPARENT_FRAME_TRUE_ECLIPTIC_OF_DATE}) {
            double out[6] = {};
            if (!taiyin_star(frame, TAIYIN_NATIVE_POSITION_RADIANS, out)) return 4;
            std::cout << out[0] << ' ' << out[1] << ' ' << out[2] << ' ';
        }

        // The same Taiyin CIO/ERA WGS84 geometry used by the topocentric
        // position oracle. Both engines receive exactly these UT1 and TT.
        Matrix3x3 icrf_to_cirs;
        if (!cirs_matrix_iau2006a(tt, 0.0, 0.0, &icrf_to_cirs)) return 5;
        const auto cirs_to_icrf = matrix3x3_transpose(icrf_to_cirs);
        CartesianState offset;
        if (!observer_geocentric_cirs_position_au(lon, lat, height, ut1, 0, 0, 0, &offset.position_au)
            || !observer_geocentric_cirs_velocity_au_per_day(lon, lat, height, ut1,
                0, 0, 0, 0, 0, 0, 0, 0, &offset.velocity_au_per_day)) return 5;
        offset.position_au = matrix3x3_multiply_vector(cirs_to_icrf, offset.position_au);
        offset.velocity_au_per_day = matrix3x3_multiply_vector(cirs_to_icrf, offset.velocity_au_per_day);
        if (native_context_set_topocentric_observer_offset(&ctx, offset) != TAIYIN_STATUS_OK) return 5;
        double topocentric[6] = {}, xyz[6] = {};
        if (!taiyin_star(TAIYIN_APPARENT_FRAME_TRUE_ECLIPTIC_OF_DATE,
                         TAIYIN_NATIVE_POSITION_TOPOCENTRIC | TAIYIN_NATIVE_POSITION_RADIANS, topocentric)
            || !taiyin_star(TAIYIN_APPARENT_FRAME_ICRF,
                            TAIYIN_NATIVE_POSITION_TOPOCENTRIC | TAIYIN_NATIVE_POSITION_XYZ, xyz)) return 5;
        const auto cirs = matrix3x3_multiply_vector(icrf_to_cirs, {xyz[0], xyz[1], xyz[2]});
        const auto terrestrial = matrix3x3_multiply_vector(matrix3x3_transpose(
            terrestrial_to_cirs_matrix(ut1, 0, 0, 0)), cirs);
        const auto horizontal = topocentric_position_to_horizontal(terrestrial, lon, lat);
        std::cout << topocentric[0] << ' ' << topocentric[1] << ' ' << topocentric[2] << ' '
                  << horizontal.azimuth_rad << ' ' << horizontal.altitude_rad;

        const double jd = static_cast<double>(tt_day) + tt_fraction;
        double ref[6] = {}, geometric[6] = {};
        if (!swiss_star(target, jd, 0, ref)
            || !swiss_star(target, jd, SEFLG_BARYCTR | SEFLG_TRUEPOS, geometric)) return 6;
        for (const double* a : {ref, geometric}) {
            std::cout << ' ' << a[0] << ' ' << a[1] << ' ' << a[2];
        }
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 7;
}
