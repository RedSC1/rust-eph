// Test only: compare dated UTC/TAI/TT and ordinary-day DUT1 to Taiyin.
#include "taiyin/dispatch.h"
#include "taiyin/internal/eop.h"
#include "taiyin/internal/eop_finals2000a_data.h"
#include "taiyin/internal/gzip.h"
#include "taiyin/time.h"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::internal;

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--tdb") {
        int model;
        long long day;
        double fraction;
        std::cout << std::setprecision(17);
        while (std::cin >> model >> day >> fraction) {
            const SplitJulianDate tt(day, fraction);
            const TdbModel selected = model == 1 ? SofaFull : FastPeriodic;
            SplitJulianDate tdb, inverse;
            if (!tt_to_tdb_split_jd(tt, selected, &tdb)
                || !tdb_to_tt_split_jd(tdb, selected, &inverse)) return 9;
            std::cout << tdb_minus_tt_seconds(tt, selected) << ' '
                      << tdb.day_number << ' ' << tdb.day_fraction << ' '
                      << inverse.day_number << ' ' << inverse.day_fraction << '\n';
        }
        return std::cin.eof() ? 0 : 10;
    }
    if (argc == 2 && std::string(argv[1]) == "--delta-t-ut1") {
        int family;
        long long day;
        double fraction;
        std::cout << std::setprecision(17);
        while (std::cin >> family >> day >> fraction) {
            const SplitJulianDate ut1(day, fraction);
            const double delta_t = dispatch::eval_delta_t_with_ephemeris_correction(
                dispatch::DELTA_T_ESTIMATED_DEFAULT, family, ut1, nullptr, nullptr);
            if (!std::isfinite(delta_t)) return 7;
            std::cout << delta_t << '\n';
        }
        return std::cin.eof() ? 0 : 8;
    }
    if (argc == 3 && std::string(argv[1]) == "--dump-builtin-eop") {
        std::vector<uint8_t> raw;
        if (!gzip_decompress(builtin_finals2000a_all_gz(), builtin_finals2000a_all_gz_size(), &raw)) return 1;
        std::ofstream output(argv[2], std::ios::binary);
        output.write(reinterpret_cast<const char*>(raw.data()), raw.size());
        return output ? 0 : 2;
    }
    if (argc == 2 && std::string(argv[1]) == "--estimate") {
        TimeScaleOptions options = default_time_scale_options();
        options.allow_utc_out_of_range_estimate = true;
        CalendarDateTime clock;
        std::cout << std::setprecision(17);
        while (std::cin >> options.ephemeris_family_id >> clock.year >> clock.month
                        >> clock.day >> clock.hour >> clock.minute >> clock.second) {
            options.delta_t_model_id = options.ephemeris_family_id == dispatch::EPHEMERIS_FAMILY_DE441
                ? dispatch::DELTA_T_ESTIMATED_DE441 : dispatch::DELTA_T_ESTIMATED_DEFAULT;
            PreciseTimeScales value;
            TimeScaleDiagnostic diagnostic;
            if (!make_time_scales_from_utc(clock, nullptr, &options, &value, &diagnostic)
                || diagnostic.route != TimeScaleRouteEstimatedDeltaT
                || diagnostic.fallback_reason != TimeScaleFallbackNullEopTable
                || !std::isnan(value.jd_tai.day_fraction)) return 5;
            std::cout << value.jd_ut1.day_number << ' ' << value.jd_ut1.day_fraction << ' '
                      << value.jd_tt.day_number << ' ' << value.jd_tt.day_fraction << ' '
                      << value.jd_tdb.day_number << ' ' << value.jd_tdb.day_fraction << ' '
                      << value.delta_t_seconds << '\n';
        }
        return std::cin.eof() ? 0 : 6;
    }
    EarthOrientationTable table = {};
    if (argc != 2 || !load_finals2000a_file(argv[1], &table)) return 1;
    std::cout << std::setprecision(17);
    CalendarDateTime clock;
    while (std::cin >> clock.year >> clock.month >> clock.day >> clock.hour >> clock.minute >> clock.second) {
        SplitJulianDate utc, tai, tt, ut1;
        double offset;
        EarthOrientationSample eop;
        if (!julian_day_split(clock, &utc)
            || !tai_minus_utc_seconds_from_utc(clock, &offset)
            || !utc_to_tai_split_jd(utc, offset, &tai)
            || !tai_to_tt_split_jd(tai, &tt)
            || !interpolate_earth_orientation(&table, utc, &eop)
            || !utc_to_ut1_split_jd(utc, eop.dut1_seconds, &ut1)) {
            destroy_earth_orientation_table(&table);
            return 3;
        }
        std::cout << tai.day_number << ' ' << tai.day_fraction << ' '
                  << tt.day_number << ' ' << tt.day_fraction << ' '
                  << ut1.day_number << ' ' << ut1.day_fraction << ' ' << eop.dut1_seconds << '\n';
    }
    destroy_earth_orientation_table(&table);
    return std::cin.eof() ? 0 : 4;
}
