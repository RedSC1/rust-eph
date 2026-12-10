// Test-only executable using external Taiyin and Swiss builds.
#include "swephexp.h"
#include "taiyin/angle.h"
#include "taiyin/coordinates.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/observer.h"
#include "taiyin/physical_constants.h"
#include "taiyin/runtime/native_position.h"
#include "taiyin/runtime/runtime.h"

#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::runtime;

int swiss_target(int id) {
    switch (id) {
        case 10: return SE_SUN;
        case 301: return SE_MOON;
        case 199: return SE_MERCURY;
        case 299: return SE_VENUS;
        case 4: return SE_MARS;
        case 5: return SE_JUPITER;
        case 6: return SE_SATURN;
        case 7: return SE_URANUS;
        case 8: return SE_NEPTUNE;
        case 9: return SE_PLUTO;
        default: return -1;
    }
}

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: topocentric-oracle DE441.bsp SWISS_EPHE_PATH\n";
        return 1;
    }
    const char* paths[] = {argv[1]};
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = 1;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    if (!initialize_global_ephemeris_runtime(config)) return 2;
    NativeCalcContext context;
    if (native_context_set_geocentric_observer(&context, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&context) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&context, TAIYIN_EPHEMERIS_ROUTE_SPK) != TAIYIN_STATUS_OK) return 2;
    context.model_context.precession_model_id = dispatch::PRECESSION_IAU2006;
    context.model_context.nutation_model_id = dispatch::NUTATION_IAU2000A;
    context.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;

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

    int target;
    int64_t ut_day, tt_day;
    double ut_fraction, tt_fraction, lon, lat, height, xp, yp, sp, lod;
    while (std::cin >> target >> ut_day >> ut_fraction >> tt_day >> tt_fraction
                    >> lon >> lat >> height >> xp >> yp >> sp >> lod) {
        const SplitJulianDate ut1(ut_day, ut_fraction), tt(tt_day, tt_fraction);
        Matrix3x3 icrf_to_cirs;
        // Use Taiyin's own CIO/ERA pipeline, with caller-supplied EOP and zero
        // observed celestial pole offsets; don't reconstruct an EOP table.
        if (!cirs_matrix_iau2006a(tt, 0, 0, &icrf_to_cirs)) return 3;
        const auto cirs_to_icrf = matrix3x3_transpose(icrf_to_cirs);
        CartesianState offset;
        if (!observer_geocentric_cirs_position_au(lon, lat, height, ut1, xp, yp, sp, &offset.position_au)
            || !observer_geocentric_cirs_velocity_au_per_day(lon, lat, height, ut1,
                xp, yp, sp, 0, 0, 0, 0, lod, &offset.velocity_au_per_day)) return 3;
        offset.position_au = matrix3x3_multiply_vector(cirs_to_icrf, offset.position_au);
        offset.velocity_au_per_day = matrix3x3_multiply_vector(cirs_to_icrf, offset.velocity_au_per_day);
        if (native_context_set_topocentric_observer_offset(&context, offset) != TAIYIN_STATUS_OK) return 3;

        EphemerisEvalDiagnostic diagnostic;
        const auto native_flags = TAIYIN_NATIVE_POSITION_TOPOCENTRIC | TAIYIN_NATIVE_POSITION_RADIANS;
        double ecliptic[6] = {}, icrf[6] = {};
        context.apparent_options.output_frame_id = TAIYIN_APPARENT_FRAME_TRUE_ECLIPTIC_OF_DATE;
        const Status ecliptic_status = calc_position_tt(&context, target, tt, native_flags, ecliptic, &diagnostic);
        context.apparent_options.output_frame_id = TAIYIN_APPARENT_FRAME_ICRF;
        const Status icrf_status = calc_position_tt(&context, target, tt, native_flags | TAIYIN_NATIVE_POSITION_XYZ, icrf, &diagnostic);
        if (ecliptic_status != TAIYIN_STATUS_OK || icrf_status != TAIYIN_STATUS_OK) {
            std::cerr << "Taiyin failed for " << target << ": " << ecliptic_status << ' ' << icrf_status << '\n';
            return 4;
        }
        const auto cirs = matrix3x3_multiply_vector(icrf_to_cirs, {icrf[0], icrf[1], icrf[2]});
        const auto terrestrial = matrix3x3_multiply_vector(matrix3x3_transpose(
            terrestrial_to_cirs_matrix(ut1, xp, yp, sp)), cirs);
        const auto horizontal = topocentric_position_to_horizontal(terrestrial, lon, lat);
        std::cout << ecliptic[0] << ' ' << ecliptic[1] << ' ' << ecliptic[2] * TAIYIN_AU_KM << ' '
                  << horizontal.azimuth_rad << ' ' << horizontal.altitude_rad;

        if (xp == 0.0 && yp == 0.0 && sp == 0.0 && lod == 0.0) {
            const int body = swiss_target(target);
            if (body < 0) return 5;
            double geo[] = {lon * TAIYIN_RAD_TO_DEG, lat * TAIYIN_RAD_TO_DEG, height};
            swe_set_topo(geo[0], geo[1], height);
            const double jd_tt = static_cast<double>(tt_day) + tt_fraction;
            const double jd_ut = static_cast<double>(ut_day) + ut_fraction;
            // Match the actual UT1 used to compute Swiss's observer, not just TT.
            swe_set_delta_t_userdef(jd_tt - jd_ut);
            double place[6] = {}, az[3] = {};
            char error[256] = {};
            const int ref = swe_calc(jd_tt, body, SEFLG_SWIEPH | SEFLG_TOPOCTR, place, error);
            const int mask = SEFLG_JPLEPH | SEFLG_SWIEPH | SEFLG_MOSEPH;
            if (ref < 0 || (ref & mask) != SEFLG_SWIEPH || (ref & SEFLG_TOPOCTR) == 0) {
                std::cerr << "Swiss failed or changed ephemeris for " << target << ": " << error << '\n';
                return 5;
            }
            swe_azalt(jd_ut, SE_ECL2HOR, geo, 1013.25, 15.0, place, az);
            // Swiss azimuth starts at south and increases through west;
            // select az[1], the unrefracted altitude.
            std::cout << ' ' << place[0] * TAIYIN_DEG_TO_RAD << ' ' << place[1] * TAIYIN_DEG_TO_RAD
                      << ' ' << place[2] * TAIYIN_AU_KM
                      << ' ' << normalize_radians((az[0] + 180.0) * TAIYIN_DEG_TO_RAD)
                      << ' ' << az[1] * TAIYIN_DEG_TO_RAD;
        }
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 6;
}
