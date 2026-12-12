// Test-only oracle. Link against Taiyin, not against RustEph.
#include "taiyin/internal/spk.h"
#include "taiyin/apparent_position.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/physical_constants.h"

#include <algorithm>
#include <string>
#include <iomanip>
#include <iostream>
#include <memory>

using namespace taiyin;
using namespace taiyin::internal;

static bool direct(const SpkKernel& kernel, int target, int center, double et,
                   CartesianState& out) {
    const auto* segment = find_spk_segment(kernel, target, center, et);
    return segment && eval_spk_segment_type2(kernel, *segment, et, true, &out);
}

static bool to_ssb(const SpkKernel& kernel, int body, double et,
                   CartesianState& out) {
    if (body == 0) {
        out = CartesianState();
        return true;
    }
    int center = 0;
    switch (body) {
        case 199: center = 1; break;
        case 299: center = 2; break;
        case 301: case 399: center = 3; break;
    }
    if (!direct(kernel, body, center, et, out)) return false;
    if (center != 0) {
        CartesianState parent;
        if (!direct(kernel, center, 0, et, parent)) return false;
        out.position_au.x += parent.position_au.x;
        out.position_au.y += parent.position_au.y;
        out.position_au.z += parent.position_au.z;
        out.velocity_au_per_day.x += parent.velocity_au_per_day.x;
        out.velocity_au_per_day.y += parent.velocity_au_per_day.y;
        out.velocity_au_per_day.z += parent.velocity_au_per_day.z;
    }
    return true;
}

struct ObserverSource {
    const SpkKernel& kernel;
    int body;
    int center;
};

static bool spk_at_jd(const SplitJulianDate& jd, const void* data, CartesianState* out) {
    const auto& source = *static_cast<const ObserverSource*>(data);
    if (source.center == 0) {
        return eval_spk_relative_state(source.kernel, source.body, 0, jd, true, out);
    }
    CartesianState parent;
    if (!eval_spk_relative_state(source.kernel, source.body, source.center, jd, true, out)
        || !eval_spk_relative_state(source.kernel, source.center, 0, jd, true, &parent)) return false;
    *out = cartesian_state_add(*out, parent);
    return true;
}

static bool position_at_jd(const SplitJulianDate& jd, const void* data, Vector3* out) {
    CartesianState state;
    if (!spk_at_jd(jd, data, &state)) return false;
    *out = state.position_au;
    return true;
}

static bool velocity_at_jd(const SplitJulianDate& jd, const void* data, Vector3* out) {
    CartesianState state;
    if (!spk_at_jd(jd, data, &state)) return false;
    *out = state.velocity_au_per_day;
    return true;
}

static bool acceleration_at_jd(const SplitJulianDate& jd, const void* data, Vector3* out) {
    CartesianState state;
    if (!spk_at_jd(jd, data, &state)) return false;
    *out = state.acceleration_au_per_day2;
    return true;
}

static CompiledEphemerisBlock block_for(const ObserverSource& source) {
    CompiledEphemerisBlock block;
    block.data = &source;
    block.position = position_at_jd;
    block.velocity = velocity_at_jd;
    block.acceleration = acceleration_at_jd;
    block.state = spk_at_jd;
    return block;
}

static bool delta_t_at(const SplitJulianDate& jd, double& base, double& corrected) {
    CalendarDateTime calendar;
    if (!reverse_julian_day_split(jd, &calendar)) return false;
    SplitJulianDate start, next;
    if (!julian_day_split({calendar.year, 1, 1, 0, 0, 0.0}, &start)
        || !julian_day_split({calendar.year + 1, 1, 1, 0, 0, 0.0}, &next)) return false;
    const double year = calendar.year + (jd - start) / (next - start);
    base = estimated_delta_t_seconds_from_ut1_jd(jd);
    const double centuries = std::min(0.0, (year - 1955.5) / 100.0);
    corrected = base - 0.91072 * (-25.936 + 25.85) * centuries * centuries;
    return true;
}

static int compare_apparent(const SpkKernel& kernel, bool longitude_rate) {
    const auto earth = ObserverSource{kernel, 399, 3};
    const auto sun = ObserverSource{kernel, 10, 0};
    const auto earth_block = block_for(earth);
    const auto sun_block = block_for(sun);
    const CompiledEphemerisBlock* deflectors[] = {&sun_block};
    const int deflector_ids[] = {10};
    const double rs[] = {TAIYIN_SOLAR_SCHWARZSCHILD_RADIUS_AU};
    const double limit[] = {TAIYIN_SOLAR_DEFLECTION_LIMIT};
    const uint32_t flags = TAIYIN_APPARENT_LIGHT_TIME | TAIYIN_APPARENT_ABERRATION | TAIYIN_APPARENT_DEFLECTION;
    char scale;
    int target;
    int64_t day;
    double fraction;
    while (std::cin >> scale >> target >> day >> fraction) {
        const SplitJulianDate input(day, fraction);
        SplitJulianDate tt = input, tdb;
        double base = 0.0, corrected = 0.0;
        if (scale == 'U') {
            if (!delta_t_at(input, base, corrected) || !ut1_to_tt_split_jd(input, corrected, &tt)) return 5;
        } else if (scale != 'T') { return 6; }
        if (!tt_to_tdb_split_jd(tt, TdbModel::FastPeriodic, &tdb)) return 7;
        const int center = target == 301 ? 3 : target == 199 ? 1 : target == 299 ? 2 : 0;
        const auto source = ObserverSource{kernel, target, center};
        const auto target_block = block_for(source);
        if (longitude_rate) {
            // Use Taiyin's differentiated light-time, deflection and aberration
            // path. Only its output matrix derivative is a finite difference.
            const auto speed_flags = flags | TAIYIN_APPARENT_USE_MATRIX |
                TAIYIN_APPARENT_SPHERICAL | TAIYIN_APPARENT_VELOCITY;
            double matrix[9] = {}, matrix_dot[9] = {};
            double longitude = 0.0, rate = 0.0;
            if (!calc_apparent_matrices(tt, speed_flags,
                    TAIYIN_APPARENT_FRAME_TRUE_ECLIPTIC_OF_DATE,
                    dispatch::PRECESSION_VONDRAK2011, dispatch::NUTATION_IAU2000B,
                    0, dispatch::FRAME_ROUTE_EQUINOX, 0.0, 0.0, 0.0, 0.0,
                    0.001, nullptr, nullptr, matrix, matrix_dot, nullptr,
                    nullptr, nullptr, nullptr, nullptr)
                || !calc_apparent_with_matrix(
                    tdb, target, &target_block, 399, &earth_block, nullptr, nullptr, nullptr,
                    1, 0, deflector_ids, deflectors, rs, limit, speed_flags, 0, 0, 0,
                    TAIYIN_DEFLECTION_MODEL_ERFA, 8, 1e-13, matrix, matrix_dot, nullptr,
                    nullptr, nullptr, nullptr, // geometric
                    nullptr, nullptr, nullptr, // astrometric
                    nullptr, nullptr, nullptr, // deflected
                    nullptr, nullptr, nullptr, // aberrated
                    nullptr, nullptr, nullptr, // apparent
                    &longitude, nullptr, nullptr,
                    &rate, nullptr, nullptr,
                    nullptr, nullptr, nullptr,
                    nullptr, nullptr, nullptr, nullptr)) {
                std::cerr << "longitude-rate comparison failed at " << day << '+' << fraction
                          << " for " << target << '\n';
                return 8;
            }
            std::cout << longitude << ' ' << rate << '\n';
            continue;
        }
        double position[3] = {}, light_time = 0.0;
        if (!calc_apparent_with_matrix(
                tdb, target, &target_block, 399, &earth_block, nullptr, nullptr, nullptr,
                1, 0, deflector_ids, deflectors, rs, limit, flags, 0, 0, 0,
                TAIYIN_DEFLECTION_MODEL_ERFA, 8, 1e-13, nullptr, nullptr, nullptr,
                nullptr, nullptr, nullptr, // geometric
                nullptr, nullptr, nullptr, // astrometric
                nullptr, nullptr, nullptr, // deflected
                nullptr, nullptr, nullptr, // aberrated
                position, nullptr, nullptr, // apparent
                nullptr, nullptr, nullptr, // spherical
                nullptr, nullptr, nullptr, // rates
                nullptr, nullptr, nullptr, // accelerations
                &light_time, nullptr, nullptr, nullptr)) {
            std::cerr << "apparent comparison failed at " << day << '+' << fraction << " for " << target << '\n';
            return 8;
        }
        double rotated[2][3] = {};
        const int frames[] = {TAIYIN_APPARENT_FRAME_TRUE_EQUATOR_OF_DATE,
                              TAIYIN_APPARENT_FRAME_TRUE_ECLIPTIC_OF_DATE};
        for (int i = 0; i < 2; ++i) {
            double matrix[9] = {};
            if (!calc_apparent_matrices(tt, 0, frames[i], dispatch::PRECESSION_VONDRAK2011,
                    dispatch::NUTATION_IAU2000B, 0, dispatch::FRAME_ROUTE_EQUINOX,
                    0.0, 0.0, 0.0, 0.0, 0.0, nullptr, nullptr, matrix, nullptr, nullptr,
                    nullptr, nullptr, nullptr, nullptr)) return 9;
            for (int k = 0; k < 3; ++k) {
                rotated[i][k] = (matrix[k * 3] * position[0] + matrix[k * 3 + 1] * position[1]
                               + matrix[k * 3 + 2] * position[2]) * TAIYIN_AU_KM;
            }
        }
        std::cout << base << ' ' << corrected << ' '
                  << position[0] * TAIYIN_AU_KM << ' ' << position[1] * TAIYIN_AU_KM << ' '
                  << position[2] * TAIYIN_AU_KM << ' ' << light_time * SECONDS_PER_DAY;
        for (const auto& row : rotated) {
            for (double component : row) std::cout << ' ' << component;
        }
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 4;
}

int main(int argc, char** argv) {
    SpkKernel* raw = nullptr;
    const bool rate = argc == 3 && std::string(argv[2]) == "longitude-rate";
    const bool apparent = rate || (argc == 3 && std::string(argv[2]) == "apparent");
    if ((argc != 2 && !apparent) || !compile_spk_kernel_from_file(argv[1], &raw)) {
        std::cerr << "usage: taiyin-oracle DE441.bsp [apparent|longitude-rate] (could not open input)\n";
        return 1;
    }
    std::unique_ptr<SpkKernel, decltype(&spk_kernel_destroy)> kernel(raw, spk_kernel_destroy);
    std::cout << std::setprecision(17);
    if (apparent) return compare_apparent(*kernel, rate);
    int target, center;
    double et;
    while (std::cin >> target >> center >> et) {
        CartesianState state;
        if (!direct(*kernel, target, center, et, state)) {
            CartesianState origin;
            if (!to_ssb(*kernel, target, et, state) || !to_ssb(*kernel, center, et, origin)) {
                std::cerr << "Taiyin could not evaluate " << target << ' ' << center << ' ' << et << '\n';
                return 3;
            }
            state.position_au.x -= origin.position_au.x;
            state.position_au.y -= origin.position_au.y;
            state.position_au.z -= origin.position_au.z;
            state.velocity_au_per_day.x -= origin.velocity_au_per_day.x;
            state.velocity_au_per_day.y -= origin.velocity_au_per_day.y;
            state.velocity_au_per_day.z -= origin.velocity_au_per_day.z;
        }
        const double km_s = TAIYIN_AU_KM / 86400.0;
        std::cout << state.position_au.x * TAIYIN_AU_KM << ' '
                  << state.position_au.y * TAIYIN_AU_KM << ' '
                  << state.position_au.z * TAIYIN_AU_KM << ' '
                  << state.velocity_au_per_day.x * km_s << ' '
                  << state.velocity_au_per_day.y * km_s << ' '
                  << state.velocity_au_per_day.z * km_s << '\n';
    }
    return std::cin.eof() ? 0 : 4;
}
