// Test-only adapter: Swiss Ephemeris is never linked into the Rust crate.
#include "swephexp.h"
#include "taiyin/angle.h"
#include "taiyin/apparent_position.h"
#include "taiyin/astrology/houses.h"
#include "taiyin/coordinates.h"
#include "taiyin/dispatch.h"
#include "taiyin/earth_rotation.h"
#include "internal/erfa_cirs_subset.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::astrology;

// Swiss's internal frame functions, linked only in this oracle.
extern "C" int swi_precess(double* vector, double tt, int32 flags, int direction);
extern "C" double swi_epsiln(double tt, int32 flags);
extern "C" int swi_nutation(double tt, int32 flags, double* angles);

static double compare_swiss_precession(double tt, const Matrix3x3& mean) {
    double worst = 0.0;
    for (int j = 0; j < 3; ++j) {
        double vector[3] = {};
        vector[j] = 1.0;
        if (swi_precess(vector, tt, 0, -1) != 0) return -1.0;
        double chord2 = 0.0;
        for (int i = 0; i < 3; ++i) {
            const double difference = vector[i] - mean.m[i][j];
            chord2 += difference * difference;
        }
        worst = std::max(worst, 2 * std::asin(std::sqrt(chord2) / 2) * TAIYIN_RAD_TO_DEG * 3600);
    }
    return worst;
}

static int sidereal_row(char code) {
    int model;
    int64_t ut_day, tt_day;
    double uf, tf, lon, lat, reference_tt, offset_degrees;
    if (!(std::cin >> model >> ut_day >> uf >> tt_day >> tf >> lon >> lat
          >> reference_tt >> offset_degrees)) return 8;
    const char* path = std::getenv("SWISS_EPHE_PATH");
    if (!path || !*path) {
        std::cerr << "set SWISS_EPHE_PATH to Swiss's .se3 files and sefstars.txt\n";
        return 9;
    }
    // Set the data path before the models: the Swiss path setter can reset
    // already selected settings while initializing the library.
    static bool initialized = false;
    if (!initialized) {
        swe_set_ephe_path(path);
        initialized = true;
    }
    const auto prec = std::to_string(SEMOD_PREC_VONDRAK_2011);
    const auto models = "0," + prec + "," + prec + "," +
        std::to_string(SEMOD_NUT_IAU_2000B) + ",0,0,0," +
        std::to_string(SEMOD_SIDT_IERS_CONV_2010);
    char samod[32] = {};
    models.copy(samod, sizeof(samod) - 1);
    swe_set_astro_models(samod, 0);
    swe_set_sid_mode(model, reference_tt, offset_degrees);
    swe_set_delta_t_userdef(static_cast<double>(tt_day - ut_day) + (tf - uf));
    const double tt = static_cast<double>(tt_day) + tf;
    const double ut = static_cast<double>(ut_day) + uf;
    double mean = 0.0, apparent = 0.0;
    char error[256] = {};
    const int mean_flags = swe_get_ayanamsa_ex(tt, SEFLG_SWIEPH | SEFLG_NONUT, &mean, error);
    const int apparent_flags = swe_get_ayanamsa_ex(tt, SEFLG_SWIEPH, &apparent, error);
    const int ephemeris_mask = SEFLG_JPLEPH | SEFLG_SWIEPH | SEFLG_MOSEPH;
    if (mean_flags < 0 || apparent_flags < 0
        || (mean_flags & ephemeris_mask) != SEFLG_SWIEPH
        || (apparent_flags & ephemeris_mask) != SEFLG_SWIEPH) {
        std::cerr << "Swiss ayanamsha " << model << " failed or changed its ephemeris: " << error << '\n';
        return 9;
    }
    double cusps[13] = {}, angles[10] = {};
    const int status = swe_houses_ex(ut, SEFLG_SIDEREAL | SEFLG_SWIEPH, lat, lon, code, cusps, angles);
    std::cout << mean << ' ' << apparent << ' ' << status << ' ' << angles[2];
    for (int i = 1; i <= 12; ++i) std::cout << ' ' << cusps[i];
    for (int i : {0, 1, 3, 4}) std::cout << ' ' << angles[i];
    std::cout << '\n';
    return 0;
}

int main() {
    char version[256] = {};
    std::cout << swe_version(version) << '\n' << std::setprecision(17);
    char mode, code;
    std::string previous_swiss_models;
    while (std::cin >> mode >> code) {
        const auto model = std::string("WEOPKRCBTMDVSX").find(code);
        if (model == std::string::npos) return 2;
        if (mode == 'S') {
            const int status = sidereal_row(code);
            if (status != 0) return status;
            continue;
        }
        double armc, eps, lat, body_lon, body_lat, swiss_eps = 0.0, swiss_prec_arcsec = 0.0;
        Matrix3x3 npb{};
        double raw_cusps[13] = {}, raw_angles[10] = {};
        int raw_status = 99;
        if (mode == 'U' || mode == 'I' || mode == 'L') {
            int prec_id = SEMOD_PREC_IAU_2006;
            int nut_id = SEMOD_NUT_IAU_2000A;
            if (mode == 'L') {
                char prec, nut;
                if (!(std::cin >> prec >> nut)) return 3;
                if (prec == 'P') prec_id = SEMOD_PREC_IAU_1976;
                else if (prec == 'N') prec_id = SEMOD_PREC_NEWCOMB;
                else return 3;
                if (nut == 'B') nut_id = SEMOD_NUT_IAU_2000B;
                else if (nut != 'A') return 3;
            }
            int64_t ut_day, tt_day;
            double uf, tf, lon;
            if (!(std::cin >> ut_day >> uf >> tt_day >> tf >> lon >> lat >> body_lon >> body_lat)) return 3;
            const SplitJulianDate ut(ut_day, uf), tt(tt_day, tf);
            if (mode != 'U') {
                const auto prec = std::to_string(prec_id);
                const auto models = "0," + prec + "," + prec + "," +
                    std::to_string(nut_id) + ",0,0,0," +
                    std::to_string(SEMOD_SIDT_IERS_CONV_2010);
                if (models != previous_swiss_models) {
                    swe_close(); // invalidate Swiss's same-date caches before changing models
                    char samod[32] = {};
                    models.copy(samod, sizeof(samod) - 1);
                    swe_set_astro_models(samod, 0);
                    previous_swiss_models = models;
                }
                // Feed both implementations the same TT−UT1 instead of
                // conflating the frame difference with their Delta-T tables.
                swe_set_delta_t_userdef(static_cast<double>(tt_day - ut_day) + (tf - uf));
                const double tt_double = static_cast<double>(tt_day) + tf;
                double nutation[2] = {};
                if (swi_nutation(tt_double, 0, nutation) < 0) return 4;
                swiss_eps = (swi_epsiln(tt_double, 0) + nutation[1]) * TAIYIN_RAD_TO_DEG;
                if (mode == 'I') {
                    double gamma, phi, psi, dpsi, deps;
                    internal::erfa_pfw06(tt, &gamma, &phi, &psi, &eps);
                    internal::erfa_nut06a(tt, &dpsi, &deps);
                    eps += deps;
                    internal::erfa_fw2m(gamma, phi, psi + dpsi, eps, npb.m);
                } else {
                    Matrix3x3 mean;
                    double mean_eps;
                    const auto prec_fn = (prec_id == SEMOD_PREC_IAU_1976)
                        ? iau1976_precession_matrix : newcomb1895_precession_matrix;
                    if (!prec_fn(tt, &mean, &mean_eps)) return 4;
                    NutationAngles nut;
                    if (nut_id == SEMOD_NUT_IAU_2000A) {
                        internal::erfa_nut00a(tt, &nut.dpsi_rad, &nut.deps_rad);
                    } else if (!iau2000b_nutation(tt, &nut)) return 4;
                    nut.mean_obliquity_rad = mean_eps;
                    nut.true_obliquity_rad = eps = mean_eps + nut.deps_rad;
                    npb = matrix3x3_multiply(nutation_matrix(nut), mean);
                    swiss_prec_arcsec = compare_swiss_precession(tt_double, mean);
                    if (swiss_prec_arcsec < 0.0) return 4;
                }
                const int p = mode == 'I' ? dispatch::PRECESSION_IAU2006
                    : prec_id == SEMOD_PREC_IAU_1976 ? dispatch::PRECESSION_IAU1976
                    : dispatch::PRECESSION_NEWCOMB1895;
                const int n = nut_id == SEMOD_NUT_IAU_2000B
                    ? dispatch::NUTATION_IAU2000B : dispatch::NUTATION_IAU2000A;
                if (!gast_model_rad(p, n, ut, tt, &armc)) return 4;
            } else {
                double matrix[9] = {};
                if (!gast_model_rad(dispatch::PRECESSION_VONDRAK2011, dispatch::NUTATION_IAU2000B, ut, tt, &armc)
                    || !calc_apparent_matrices(tt, 0, TAIYIN_APPARENT_FRAME_TRUE_EQUATOR_OF_DATE,
                        dispatch::PRECESSION_VONDRAK2011, dispatch::NUTATION_IAU2000B, 0, dispatch::FRAME_ROUTE_EQUINOX,
                        0.0, 0.0, 0.0, 0.0, 0.0, nullptr, nullptr, matrix, nullptr, nullptr,
                        nullptr, &eps, nullptr, nullptr)) return 4;
                if (!previous_swiss_models.empty()) {
                    swe_close();
                    previous_swiss_models.clear();
                }
                swe_set_delta_t_userdef(SE_DELTAT_AUTOMATIC);
            }
            armc = normalize_radians(armc + deg_to_rad(lon)) * TAIYIN_RAD_TO_DEG;
            eps *= TAIYIN_RAD_TO_DEG;
            raw_status = swe_houses_ex(static_cast<double>(ut_day) + uf, 0, lat, lon, code, raw_cusps, raw_angles);
        } else if (mode == 'G') {
            if (!(std::cin >> armc >> lat >> eps >> body_lon >> body_lat)) return 5;
        } else { return 6; }

        HouseResult taiyin;
        const int id = static_cast<int>(model);
        const auto status = calc_houses_from_armc(deg_to_rad(armc), deg_to_rad(lat), deg_to_rad(eps), id, &taiyin);
        const bool exact = status == TAIYIN_STATUS_OK && taiyin.resolved_system_id == id;
        HousePositionResult position;
        const bool geometry = std::string("PKRCBTMX").find(code) != std::string::npos;
        bool have_position = false;
        if (geometry) {
            have_position = calc_house_position_from_ecliptic(deg_to_rad(armc), deg_to_rad(lat), deg_to_rad(eps), id,
                deg_to_rad(body_lon), deg_to_rad(body_lat), 0, &position) == TAIYIN_STATUS_OK;
        } else if (exact) {
            have_position = calc_house_position_from_longitude(&taiyin, deg_to_rad(body_lon), &position) == TAIYIN_STATUS_OK;
        }

        double swiss_cusps[13] = {}, swiss_angles[10] = {};
        const int swiss_status = swe_houses_armc(armc, lat, eps, code, swiss_cusps, swiss_angles);
        double target[2] = {body_lon, body_lat};
        char warning[256] = {};
        const double swiss_position = swe_house_pos(armc, lat, eps, code, target, warning);
        std::cout << armc << ' ' << eps << ' ' << exact << ' ' << swiss_status << ' ' << raw_status << ' '
                  << (have_position ? position.continuous_house_position : 0.0) << ' '
                  << swiss_position << ' ' << (warning[0] != '\0');
        const double tay_angles[] = {taiyin.ascendant_rad, taiyin.midheaven_rad, taiyin.vertex_rad, taiyin.east_point_rad};
        for (auto cusp : taiyin.cusp_longitude_rad) std::cout << ' ' << (exact ? cusp * TAIYIN_RAD_TO_DEG : 0.0);
        for (auto angle : tay_angles) std::cout << ' ' << (exact ? angle * TAIYIN_RAD_TO_DEG : 0.0);
        for (int i = 1; i <= 12; ++i) std::cout << ' ' << swiss_cusps[i];
        for (int i : {0, 1, 3, 4}) std::cout << ' ' << swiss_angles[i];
        for (int i = 1; i <= 12; ++i) std::cout << ' ' << raw_cusps[i];
        if (mode == 'I' || mode == 'L') std::cout << ' ' << raw_angles[2] << ' ' << swiss_eps;
        if (mode == 'L') {
            std::cout << ' ' << swiss_prec_arcsec;
            for (const auto& row : npb.m) for (const auto coeff : row) std::cout << ' ' << coeff;
        }
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 7;
}
