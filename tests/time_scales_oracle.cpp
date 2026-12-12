// Test only: compare dated UTC/TAI/TT and ordinary-day DUT1 to Taiyin.
#include "taiyin/internal/eop.h"
#include "taiyin/internal/eop_finals2000a_data.h"
#include "taiyin/internal/gzip.h"
#include "taiyin/time.h"

#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

using namespace taiyin;
using namespace taiyin::internal;

int main(int argc, char** argv) {
    if (argc == 3 && std::string(argv[1]) == "--dump-builtin-eop") {
        std::vector<uint8_t> raw;
        if (!gzip_decompress(builtin_finals2000a_all_gz(), builtin_finals2000a_all_gz_size(), &raw)) return 1;
        std::ofstream output(argv[2], std::ios::binary);
        output.write(reinterpret_cast<const char*>(raw.data()), raw.size());
        return output ? 0 : 2;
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
