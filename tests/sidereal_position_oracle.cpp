// Test-only adapter: the Rust crate does not link either ephemeris.
#include "swephexp.h"
#include "taiyin/apparent_position.h"
#include "taiyin/astrology/sidereal.h"
#include "taiyin/body_id.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/physical_constants.h"
#include "taiyin/runtime/runtime.h"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::astrology;
using namespace taiyin::runtime;

static int swiss_target(int id) {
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

static bool swiss_calc(double jd, int id, bool speed, double values[6]) {
    const int mask = SEFLG_JPLEPH | SEFLG_SWIEPH | SEFLG_MOSEPH;
    const int flags = SEFLG_SWIEPH | SEFLG_SIDEREAL | SEFLG_RADIANS | (speed ? SEFLG_SPEED : 0);
    char error[256] = {};
    const int status = swe_calc(jd, id, flags, values, error);
    if (status < 0 || (status & mask) != SEFLG_SWIEPH || (speed && !(status & SEFLG_SPEED))) {
        std::cerr << "Swiss position failed or changed its ephemeris: " << error << '\n';
        return false;
    }
    return true;
}

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: sidereal-position-oracle DE441.bsp SWISS_EPHE_PATH\n";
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
    // The observation is geocentric, but the light-time iteration must use
    // barycentric states so Earth is held at the reception epoch, not retarded.
    if (native_context_set_geocentric_observer(&context, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&context) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&context, TAIYIN_EPHEMERIS_ROUTE_SPK) != TAIYIN_STATUS_OK) return 2;
    context.model_context.precession_model_id = dispatch::PRECESSION_VONDRAK2011;
    context.model_context.nutation_model_id = dispatch::NUTATION_IAU2000B;
    context.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;

    swe_set_ephe_path(argv[2]);
    const auto prec = std::to_string(SEMOD_PREC_VONDRAK_2011);
    const auto models = "0," + prec + "," + prec + "," +
        std::to_string(SEMOD_NUT_IAU_2000B) + ",0,0,0," +
        std::to_string(SEMOD_SIDT_IERS_CONV_2010);
    char samod[32] = {};
    models.copy(samod, sizeof(samod) - 1);
    swe_set_astro_models(samod, 0);
    char version[256] = {};
    std::cout << swe_version(version) << '\n' << std::setprecision(17);

    int model, target;
    int64_t day, ref_day;
    double fraction, ref_fraction, ref_offset;
    while (std::cin >> model >> target >> day >> fraction >> ref_day >> ref_fraction >> ref_offset) {
        const int swiss_body = swiss_target(target);
        if (swiss_body < 0) return 3;
        const SplitJulianDate tt(day, fraction);
        int taiyin_model = model;
        if (model == SE_SIDM_USER) {
            taiyin_model = TAIYIN_SIDEREAL_AYANAMSHA_CUSTOM_START;
            if (add_reference_epoch_ayanamsha_model(
                    taiyin_model, SplitJulianDate(ref_day, ref_fraction), ref_offset) != TAIYIN_STATUS_OK) return 3;
        }
        SiderealPosition taiyin;
        EphemerisEvalDiagnostic diagnostic;
        const Status result = calc_sidereal_position_tt(
            &context, taiyin_model, target, tt, TAIYIN_NATIVE_POSITION_SPEED, &taiyin, &diagnostic);
        if (model == SE_SIDM_USER) remove_ayanamsha_model(taiyin_model);
        if (result != TAIYIN_STATUS_OK) {
            char error[512] = {};
            format_ephemeris_eval_diagnostic(diagnostic, error, sizeof(error));
            std::cerr << "Taiyin position " << target << " at " << day << '+' << fraction
                      << " failed " << result << ": " << error << '\n';
            return 4;
        }

        swe_set_sid_mode(model, static_cast<double>(ref_day) + ref_fraction, ref_offset * TAIYIN_RAD_TO_DEG);
        const double jd = static_cast<double>(day) + fraction;
        double swiss[6] = {}, before[6] = {}, after[6] = {};
        // Also differentiate Swiss's positions independently of its speed
        // flag so a different speed convention isn't mistaken for a longitude error.
        const double lo = jd - 0.001, hi = jd + 0.001;
        if (!swiss_calc(jd, swiss_body, true, swiss)
            || !swiss_calc(lo, swiss_body, false, before)
            || !swiss_calc(hi, swiss_body, false, after)) return 5;
        const double swiss_position_rate = std::remainder(after[0] - before[0], TAIYIN_TWO_PI) / (hi - lo);
        std::cout << taiyin.sidereal_longitude_rad << ' ' << taiyin.latitude_rad << ' '
                  << taiyin.distance_au * TAIYIN_AU_KM << ' ' << taiyin.sidereal_longitude_rate_rad_per_day
                  << ' ' << swiss[0] << ' ' << swiss[1] << ' ' << swiss[2] * TAIYIN_AU_KM << ' '
                  << swiss[3] << ' ' << swiss_position_rate << '\n';
    }
    return std::cin.eof() ? 0 : 6;
}
