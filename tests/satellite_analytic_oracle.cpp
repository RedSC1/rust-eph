// Test only: the original Taiyin satellite or planet-relative analytic leg.
#include "taiyin/internal/semi_analytic.h"
#include "taiyin/physical_constants.h"

#include <iomanip>
#include <iostream>
#include <memory>

int main() {
    using taiyin::internal::StorageEphemerisBlock;
    using taiyin::internal::compile_builtin_semi_analytic_ephemeris_block;
    using taiyin::internal::destroy_storage_ephemeris_block;
    using taiyin::internal::get_builtin_semi_analytic_coverage;
    std::cout << std::setprecision(17);
    int target, center;
    while (std::cin >> target >> center) {
        double start, end;
        StorageEphemerisBlock block;
        const std::unique_ptr<StorageEphemerisBlock, decltype(&destroy_storage_ephemeris_block)>
            cleanup(&block, destroy_storage_ephemeris_block);
        if (!get_builtin_semi_analytic_coverage(target, center, &start, &end)
            || !compile_builtin_semi_analytic_ephemeris_block(target, center, start, end, &block)) {
            return 1;
        }
        std::cout << start << ' ' << end << '\n';
        unsigned samples;
        if (!(std::cin >> samples)) {
            return 2;
        }
        for (unsigned i = 0; i < samples; ++i) {
            int day;
            double fraction;
            if (!(std::cin >> day >> fraction)) {
                return 3;
            }
            taiyin::CartesianState s;
            if (!block.state({day, fraction}, block.data_vector.front(), &s)) {
                std::cout << "out\n";
                continue;
            }
            const double au = taiyin::TAIYIN_AU_KM;
            const double v = au / 86400.0;
            const double a = au / (86400.0 * 86400.0);
            std::cout << s.position_au.x * au << ' ' << s.position_au.y * au << ' ' << s.position_au.z * au << ' '
                      << s.velocity_au_per_day.x * v << ' ' << s.velocity_au_per_day.y * v << ' '
                      << s.velocity_au_per_day.z * v << ' '
                      << s.acceleration_au_per_day2.x * a << ' ' << s.acceleration_au_per_day2.y * a << ' '
                      << s.acceleration_au_per_day2.z * a << '\n';
        }
    }
    return std::cin.eof() ? 0 : 4;
}
