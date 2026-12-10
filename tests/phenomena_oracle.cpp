// Test-only comparison with independent Taiyin and Swiss builds.
#include "swephexp.h"
#include "taiyin/angle.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/internal/body_disc_radius.h"
#include "taiyin/physical_constants.h"
#include "taiyin/runtime/native_position.h"
#include "taiyin/runtime/phenomena.h"
#include "taiyin/runtime/runtime.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::runtime;

int swiss_target(int target) {
    switch (target) {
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

struct Phenomena {
    double phase, fraction, elongation, diameter;
};

double angle(const Vector3& a, const Vector3& b) {
    const double c = vector3_dot(a, b) / (vector3_norm(a) * vector3_norm(b));
    return std::acos(std::max(-1.0, std::min(1.0, c)));
}

Phenomena from_apparent_triangle(const double body[6], const double sun[6], double radius_km, bool self) {
    const Vector3 a{body[0], body[1], body[2]}, b{sun[0], sun[1], sun[2]};
    const double diameter = 2 * std::asin(radius_km / (vector3_norm(a) * TAIYIN_AU_KM));
    if (self) return {0.0, 1.0, 0.0, diameter};
    const double phase = angle(a, vector3_subtract(a, b));
    return {phase, 0.5 * (1.0 + std::cos(phase)), angle(a, b), diameter};
}

void print(const Phenomena& p) {
    std::cout << p.phase << ' ' << p.fraction << ' ' << p.elongation << ' ' << p.diameter;
}

bool swiss_position(double jd, int target, double out[6], char* error) {
    const int flags = swe_calc(jd, target, SEFLG_SWIEPH | SEFLG_XYZ, out, error);
    const int ephe_mask = SEFLG_JPLEPH | SEFLG_SWIEPH | SEFLG_MOSEPH;
    return flags >= 0 && (flags & ephe_mask) == SEFLG_SWIEPH;
}

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: phenomena-oracle DE441.bsp SWISS_EPHE_PATH\n";
        return 1;
    }
    const char* paths[] = {argv[1]};
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = 1;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    if (!initialize_global_ephemeris_runtime(config)) return 2;
    NativeCalcContext ctx;
    if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_SPK) != TAIYIN_STATUS_OK) return 2;
    ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
    ctx.apparent_options.output_frame_id = TAIYIN_APPARENT_FRAME_ICRF;

    swe_set_ephe_path(argv[2]);
    const auto prec = std::to_string(SEMOD_PREC_VONDRAK_2011);
    const auto models = "0," + prec + "," + prec + "," + std::to_string(SEMOD_NUT_IAU_2000B);
    char samod[32] = {};
    models.copy(samod, sizeof(samod) - 1);
    swe_set_astro_models(samod, 0);
    char version[256] = {};
    std::cout << swe_version(version) << '\n' << std::setprecision(17);

    int target;
    int64_t day;
    double fraction, radius;
    while (std::cin >> target >> day >> fraction >> radius) {
        const SplitJulianDate tt(day, fraction);
        double a[6] = {}, b[6] = {};
        const auto xyz = TAIYIN_NATIVE_POSITION_XYZ;
        EphemerisEvalDiagnostic diag;
        if (calc_position_tt(&ctx, target, tt, xyz, a, &diag) != TAIYIN_STATUS_OK
            || calc_position_tt(&ctx, 10, tt, xyz, b, &diag) != TAIYIN_STATUS_OK) {
            std::cerr << "Taiyin position failed for " << target << " at " << day << '+' << fraction << '\n';
            return 3;
        }
        const auto matched = from_apparent_triangle(a, b, radius, target == 10);
        // Taiyin's public phenomena API accepts physical IDs only and fixes
        // the radius. Verify its convention directly where DE441 supplies the
        // physical state. For outer bodies, query identical explicit IDs on
        // both sides; do not ask Taiyin to approximate a physical body.
        if (target == 10 || target == 301 || target == 199 || target == 299) {
            BodyPhenomena native;
            const auto st = calc_body_phenomena_tt(&ctx, target, tt, 0, &native, &diag);
            const double native_radius = taiyin::internal::body_disc_radius_km(
                target, taiyin::internal::BodyDiscRadiusConvention::ApparentDisc);
            const auto default_radius = from_apparent_triangle(a, b, native_radius, target == 10);
            if (st != TAIYIN_STATUS_OK || std::fabs(native.phase_angle_rad - matched.phase) > 1e-12
                || std::fabs(native.illuminated_fraction - matched.fraction) > 1e-12
                || std::fabs(native.solar_elongation_rad - matched.elongation) > 1e-12
                || std::fabs(native.apparent_diameter_rad - default_radius.diameter) > 1e-13) {
                std::cerr << "Taiyin native phenomena disagree for " << target << ": " << st << '\n';
                return 4;
            }
        }
        print(matched);

        const int swiss_body = swiss_target(target);
        if (swiss_body < 0) return 5;
        const double jd = static_cast<double>(day) + fraction;
        char error[256] = {};
        double native[20] = {};
        if (!swiss_position(jd, swiss_body, a, error) || !swiss_position(jd, SE_SUN, b, error)
            || swe_pheno(jd, swiss_body, SEFLG_SWIEPH, native, error) < 0) {
            std::cerr << "Swiss phenomena or position failed for " << target << ": " << error << '\n';
            return 6;
        }
        std::cout << ' ';
        print({native[0] * TAIYIN_DEG_TO_RAD, native[1], native[2] * TAIYIN_DEG_TO_RAD, native[3] * TAIYIN_DEG_TO_RAD});
        std::cout << ' ';
        print(from_apparent_triangle(a, b, radius, target == 10));
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 7;
}
