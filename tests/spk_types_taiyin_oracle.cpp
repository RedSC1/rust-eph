// Optional cross-check: compare Taiyin to the same CSPICE rows as RustEph.
#include "taiyin/internal/spk.h"
#include "taiyin/physical_constants.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>

namespace {
using namespace taiyin;
using namespace taiyin::internal;

SplitJulianDate split_et(double seconds) {
    const double remainder = std::fmod(seconds, SECONDS_PER_DAY);
    const int64_t whole = static_cast<int64_t>(std::round((seconds - remainder) / SECONDS_PER_DAY));
    SplitJulianDate result;
    normalize_split_julian_date(SPLIT_JD_J2000.day_number + whole, remainder / SECONDS_PER_DAY, &result);
    return result;
}

bool check(const CartesianState& state, const double* reference, double* worst,
           int kind, double et, const char* path) {
    const double actual[] = {
        state.position_au.x * TAIYIN_AU_KM, state.position_au.y * TAIYIN_AU_KM,
        state.position_au.z * TAIYIN_AU_KM,
        state.velocity_au_per_day.x * (TAIYIN_AU_KM / SECONDS_PER_DAY),
        state.velocity_au_per_day.y * (TAIYIN_AU_KM / SECONDS_PER_DAY),
        state.velocity_au_per_day.z * (TAIYIN_AU_KM / SECONDS_PER_DAY),
    };
    for (int i = 0; i < 6; ++i) {
        const double diff = std::fabs(actual[i] - reference[i]);
        if (!(diff < (i < 3 ? 2e-6 : 1e-10))) {
            std::cerr << std::setprecision(17) << "Type " << kind << ' ' << path << " ET " << et
                      << " component " << i << ": " << actual[i] << " vs " << reference[i] << '\n';
            return false;
        }
        worst[i / 3] = std::max(worst[i / 3], diff);
    }
    return true;
}
}  // namespace

int main(int argc, char** argv) {
    if (argc != 4) return 1;
    using Kernel = std::unique_ptr<SpkKernel, decltype(&spk_kernel_destroy)>;
    Kernel kernels[] = {{nullptr, spk_kernel_destroy}, {nullptr, spk_kernel_destroy}, {nullptr, spk_kernel_destroy}};
    for (int i = 0; i < 3; ++i) {
        SpkKernel* loaded = nullptr;
        if (!compile_spk_kernel_from_file(argv[i + 1], &loaded)) return 2;
        kernels[i].reset(loaded);
    }
    const int kinds[] = {3, 20, 21};
    const SpkSegment* last_segments[3]{};
    using Compiled = std::unique_ptr<SpkEphemerisData, decltype(&spk_ephemeris_data_destroy)>;
    Compiled compiled[] = {{nullptr, spk_ephemeris_data_destroy}, {nullptr, spk_ephemeris_data_destroy},
                          {nullptr, spk_ephemeris_data_destroy}};
    double worst[3][2]{};
    unsigned samples[3]{}, cached_samples[3]{};
    int index, target, center;
    double et, reference[6];
    while (std::cin >> index >> target >> center >> et) {
        if (index < 0 || index >= 3) return 3;
        for (double& v : reference) if (!(std::cin >> v)) return 3;
        const auto* segment = find_spk_segment(*kernels[index], target, center, et);
        const auto epoch = split_et(et);
        CartesianState direct, split, cached;
        if (!segment || segment->spk_type != kinds[index]
            || !eval_spk_segment(*kernels[index], *segment, et, true, &direct)
            || !eval_spk_segment(*kernels[index], *segment, et, &epoch, true, &split)) {
            std::cerr << std::setprecision(17) << "could not evaluate Type " << kinds[index] << " at ET " << et << '\n';
            return 4;
        }
        if (!check(direct, reference, worst[index], kinds[index], et, "scalar")
            || !check(split, reference, worst[index], kinds[index], et, "split")) return 5;
        ++samples[index];

        if (last_segments[index] != segment) {
            // The compile API takes double JDs. Inset by one ULP so rounding
            // cannot expand the window outside the segment descriptor.
            const double start = std::nextafter(split_julian_date_to_double(split_et(segment->start_et_seconds)),
                std::numeric_limits<double>::infinity());
            const double end = std::nextafter(split_julian_date_to_double(split_et(segment->end_et_seconds)),
                -std::numeric_limits<double>::infinity());
            SpkEphemerisData* cached_data = nullptr;
            if (!compile_spk_ephemeris_data_from_kernel(*kernels[index], target, center, start, end, &cached_data)) {
                std::cerr << "could not compile Type " << kinds[index] << '\n';
                return 6;
            }
            compiled[index].reset(cached_data);
            last_segments[index] = segment;
        }
        const auto& data = compiled[index];
        if (days_between_split_jd_and_double(epoch, data->jd_tdb_start) <= 0.0
            && days_between_split_jd_and_double(epoch, data->jd_tdb_end) >= 0.0) {
            if (!calc_spk_state(epoch, data.get(), &cached)
                || !check(cached, reference, worst[index], kinds[index], et, "compiled")) return 7;
            ++cached_samples[index];
        }
    }
    if (!std::cin.eof()) return 3;
    for (int i = 0; i < 3; ++i) {
        if (samples[i] == 0 || cached_samples[i] == 0) return 8;
        std::cout << "Taiyin Type " << kinds[i] << ": " << samples[i] << " scalar/split, "
                  << cached_samples[i] << " compiled; max differences [km, km/s]: "
                  << worst[i][0] << ", " << worst[i][1] << '\n';
    }
}
