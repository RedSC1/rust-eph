// Test-only comparison with Taiyin and Swiss; neither is linked by RustEph.
#include "swephexp.h"
#include "taiyin/angle.h"
#include "taiyin/astrology/lunar_points.h"
#include "taiyin/astrology/sidereal.h"
#include "taiyin/dispatch.h"
#include "taiyin/runtime/runtime.h"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::astrology;
using namespace taiyin::runtime;

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: lunar-points-oracle DE441.bsp SWISS_EPHE_PATH\n";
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
    if (native_context_set_route_rule(&context, TAIYIN_EPHEMERIS_ROUTE_SPK) != TAIYIN_STATUS_OK) return 2;
    context.model_context.precession_model_id = dispatch::PRECESSION_VONDRAK2011;
    context.model_context.nutation_model_id = dispatch::NUTATION_IAU2000B;

    swe_set_ephe_path(argv[2]);
    const auto prec = std::to_string(SEMOD_PREC_VONDRAK_2011);
    const auto models = "0," + prec + "," + prec + "," +
        std::to_string(SEMOD_NUT_IAU_2000B) + ",0,0,0," +
        std::to_string(SEMOD_SIDT_IERS_CONV_2010);
    char samod[32] = {};
    models.copy(samod, sizeof(samod) - 1);
    swe_set_astro_models(samod, 0);
    swe_set_sid_mode(SE_SIDM_LAHIRI, 0.0, 0.0);
    char version[256] = {};
    std::cout << swe_version(version) << '\n' << std::setprecision(17);

    char point, frame;
    int64_t day;
    double fraction;
    while (std::cin >> point >> frame >> day >> fraction) {
        const bool true_node = point == 'T' || point == 't';
        const bool descending = point == 'm' || point == 't';
        const bool apogee = point == 'A';
        if (!(true_node || apogee || point == 'M' || point == 'm')) return 3;
        if (!(frame == 'M' || frame == 'T' || frame == 'S')) return 3;
        const auto kind = descending ? TAIYIN_LUNAR_NODE_DESCENDING : TAIYIN_LUNAR_NODE_ASCENDING;
        const SplitJulianDate tt(day, fraction);
        uint32_t flags = frame != 'T' ? TAIYIN_NATIVE_POSITION_NONUT : 0;
        EphemerisEvalDiagnostic diagnostic;
        double longitude = 0.0, latitude = 0.0, rate = 0.0;
        Status status;
        if (apogee) {
            LunarApsisPosition out;
            status = calc_lunar_mean_apogee_tt(&context, tt, flags, &out, &diagnostic);
            longitude = out.longitude_rad;
            latitude = out.latitude_rad;
            rate = out.longitude_rate_rad_per_day;
        } else {
            LunarNodePosition out;
            status = true_node
                ? calc_lunar_true_node_tt(&context, tt, kind, flags | TAIYIN_NATIVE_POSITION_TRUEPOS, &out, &diagnostic)
                : calc_lunar_mean_node_tt(&context, tt, kind, flags, &out, &diagnostic);
            longitude = out.longitude_rad;
            rate = out.longitude_rate_rad_per_day;
        }
        if (status != TAIYIN_STATUS_OK) {
            std::cerr << "Taiyin lunar point " << point << " at " << day << '+' << fraction
                      << " failed with status " << status << '\n';
            return 4;
        }
        if (frame == 'S') {
            const auto aya = [&](const SplitJulianDate& epoch, double& value) {
                return calc_ayanamsha_tt(&context, TAIYIN_SIDEREAL_AYANAMSHA_LAHIRI,
                    epoch, TAIYIN_NATIVE_POSITION_NONUT, &value) == TAIYIN_STATUS_OK;
            };
            constexpr double h = 0.001;
            double center = 0.0, before = 0.0, after = 0.0;
            if (!aya(tt, center) || !aya(tt - h, before) || !aya(tt + h, after)) return 4;
            longitude = normalize_radians(longitude - center);
            rate -= std::remainder(after - before, TAIYIN_TWO_PI) / (2 * h);
        }

        const int swiss_point = apogee ? SE_MEAN_APOG : true_node ? SE_TRUE_NODE : SE_MEAN_NODE;
        int swiss_flags = SEFLG_SWIEPH | SEFLG_RADIANS | SEFLG_SPEED | SEFLG_TRUEPOS;
        if (frame == 'M') swiss_flags |= SEFLG_NONUT;
        if (frame == 'S') swiss_flags |= SEFLG_SIDEREAL;
        double values[6] = {};
        char error[256] = {};
        const int ref = swe_calc(static_cast<double>(day) + fraction, swiss_point, swiss_flags, values, error);
        const int mask = SEFLG_JPLEPH | SEFLG_SWIEPH | SEFLG_MOSEPH;
        if (ref < 0 || (true_node && (ref & mask) != SEFLG_SWIEPH)) {
            std::cerr << "Swiss lunar point " << point << " at " << day << '+' << fraction
                      << " failed or changed its ephemeris: " << error << '\n';
            return 5;
        }
        if (descending) values[0] = normalize_radians(values[0] + TAIYIN_PI);
        std::cout << longitude << ' ' << latitude << ' ' << rate << ' '
                  << values[0] << ' ' << values[1] << ' ' << values[3] << '\n';
    }
    return std::cin.eof() ? 0 : 6;
}
