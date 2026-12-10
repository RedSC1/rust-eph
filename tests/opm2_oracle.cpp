// Test-only adapter for Taiyin's production OPM2 route. No SPK files are loaded.
#include "taiyin/runtime/ephemeris_route.h"
#include "taiyin/runtime/runtime.h"
#include <iomanip>
#include <iostream>

int main(int argc, char** argv) {
    using namespace taiyin;
    using namespace taiyin::runtime;
    if (argc < 2) return 1;
    std::vector<const char*> files(argv + 1, argv + argc);
    EphemerisRuntimeConfig cfg;
    cfg.source_paths = files.data();
    cfg.source_path_count = files.size();
    cfg.load_packaged_data = false;
    cfg.load_builtin_eop = false;
    cfg.strict_discovery = true;
    cfg.segment_cache_max_entries = 64;
    if (!initialize_global_ephemeris_runtime(cfg)) return 2;
    EphemerisRequest req;
    req.frame = taiyin::internal::IcrfJ2000Equatorial;
    req.components = taiyin::internal::EPHEMERIS_BLOCK_COMPONENT_STATE;
    req.route_rule_id = TAIYIN_EPHEMERIS_ROUTE_OPM2;
    int64_t day;
    double fraction;
    std::cout << std::setprecision(17);
    while (std::cin >> req.target_id >> req.center_id >> day >> fraction) {
        req.jd_tdb = SplitJulianDate(day, fraction);
        EphemerisResult result;
        EphemerisEvalDiagnostic diag;
        const auto status = eval_global_ephemeris_state(req, &result, &diag);
        if (status != TAIYIN_STATUS_OK) {
            char detail[512];
            format_ephemeris_eval_diagnostic(diag, detail, sizeof(detail));
            std::cerr << status << " " << req.target_id << " " << req.center_id
                      << " " << day << "+" << fraction << " " << detail << '\n';
            return 3;
        }
        const auto& p = result.state.position_au;
        const auto& v = result.state.velocity_au_per_day;
        for (double x : {p.x, p.y, p.z}) std::cout << x * 149597870.7 << ' ';
        for (double x : {v.x, v.y, v.z}) std::cout << x * (149597870.7 / 86400.0) << ' ';
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 4;
}
