// Test only: evaluate the original frozen Taiyin series, not its AUTO router.
#include "taiyin/internal/long_range_analytic.h"
#include "taiyin/internal/semi_analytic.h"
#include "taiyin/physical_constants.h"

#include <iomanip>
#include <iostream>

int main() {
    int body;
    int day;
    double fraction;
    taiyin::internal::StorageEphemerisBlock sun, emb, pluto;
    auto sun_cleanup = std::unique_ptr<taiyin::internal::StorageEphemerisBlock,
        decltype(&taiyin::internal::destroy_storage_ephemeris_block)>(&sun, taiyin::internal::destroy_storage_ephemeris_block);
    auto emb_cleanup = std::unique_ptr<taiyin::internal::StorageEphemerisBlock,
        decltype(&taiyin::internal::destroy_storage_ephemeris_block)>(&emb, taiyin::internal::destroy_storage_ephemeris_block);
    auto pluto_cleanup = std::unique_ptr<taiyin::internal::StorageEphemerisBlock,
        decltype(&taiyin::internal::destroy_storage_ephemeris_block)>(&pluto, taiyin::internal::destroy_storage_ephemeris_block);
    if (!taiyin::internal::compile_builtin_semi_analytic_ephemeris_block(10, 0, -470455.0, 5373545.0, &sun)
        || !taiyin::internal::compile_builtin_semi_analytic_ephemeris_block(3, 10, -470455.0, 5373545.0, &emb)
        || !taiyin::internal::compile_builtin_semi_analytic_ephemeris_block(9, 10, -470455.0, 5373545.0, &pluto)) {
        return 3;
    }
    std::cout << std::setprecision(17);
    while (std::cin >> body >> day >> fraction) {
        const taiyin::SplitJulianDate t = {day, fraction};
        taiyin::CartesianState value;
        const auto* composite = body == 10 ? &sun : body == 3 ? &emb : body == 9 ? &pluto : nullptr;
        if (!(composite ? composite->state(t, composite->data_vector.front(), &value)
              : taiyin::internal::eval_builtin_long_range_analytic_state(body, body == 301 ? 399 : 10, t, &value))) {
            return 1;
        }
        const double au = taiyin::TAIYIN_AU_KM;
        const double day_seconds = 86400.0;
        std::cout
            << value.position_au.x * au << ' ' << value.position_au.y * au << ' ' << value.position_au.z * au << ' '
            << value.velocity_au_per_day.x * (au / day_seconds) << ' '
            << value.velocity_au_per_day.y * (au / day_seconds) << ' '
            << value.velocity_au_per_day.z * (au / day_seconds) << ' '
            << value.acceleration_au_per_day2.x * (au / (day_seconds * day_seconds)) << ' '
            << value.acceleration_au_per_day2.y * (au / (day_seconds * day_seconds)) << ' '
            << value.acceleration_au_per_day2.z * (au / (day_seconds * day_seconds)) << '\n';
    }
    return std::cin.eof() ? 0 : 2;
}
