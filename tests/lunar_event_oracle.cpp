// Test-only comparison, forced to the same original DE441 SPK as RustEph.
#include "taiyin/angle.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/runtime/event_search.h"
#include "taiyin/runtime/runtime.h"

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <limits>

using namespace taiyin;
using namespace taiyin::runtime;

static double luna_de441_tidal_correction(const SplitJulianDate& ut, int, int, const void*) {
    // The C++ default has a no-op DE441 correction; the Rust preset uses
    // the S15-to-DE441 tidal adjustment. Align it in this test subprocess
    // so the remote UT1 rows test event search, not a different time model.
    CalendarDateTime calendar;
    SplitJulianDate start, next;
    if (!reverse_julian_day_split(ut, &calendar)
        || !julian_day_split({calendar.year, 1, 1, 0, 0, 0.0}, &start)
        || !julian_day_split({calendar.year + 1, 1, 1, 0, 0, 0.0}, &next))
        return std::numeric_limits<double>::quiet_NaN();
    const double year = calendar.year + (ut - start) / (next - start);
    const double centuries = std::min(0.0, (year - 1955.5) / 100.0);
    return -0.91072 * (-25.936 + 25.85) * centuries * centuries;
}

static Status sample(const NativeCalcContext& ctx, bool ut, int body,
                     const SplitJulianDate& t, double p[6]) {
    EphemerisEvalDiagnostic diagnostic;
    const auto flags = TAIYIN_NATIVE_POSITION_RADIANS;
    return ut ? calc_position_ut(&ctx, body, t, flags, p, &diagnostic)
              : calc_position_tt(&ctx, body, t, flags, p, &diagnostic);
}

static Status node_search(const NativeCalcContext& ctx, bool ut,
                          const SplitJulianDate& start, const SplitJulianDate& end,
                          double sign, SplitJulianDate& result, size_t& count) {
    // Taiyin's orbital-plane-node search uses a geometric state. Here the
    // requested event is an APPARENT ecliptic latitude zero. Use Taiyin's
    // apparent Moon position and a separate reference scan and bisection.
    const auto eval = [&](const SplitJulianDate& t, double& y) {
        double values[6] = {};
        const auto status = sample(ctx, ut, 301, t, values);
        y = sign * values[1];
        return status;
    };
    double y = 0.0;
    auto status = eval(start, y);
    if (status != TAIYIN_STATUS_OK) return status;
    SplitJulianDate prev = start;
    while (prev < end) {
        SplitJulianDate next = prev + 0.2;
        if (end < next) next = end;
        double z = 0.0;
        if ((status = eval(next, z)) != TAIYIN_STATUS_OK) return status;
        if (y < 0.0 && z >= 0.0) {
            while ((next - prev) * 86400.0 > 5e-6 && z != 0.0) {
                const auto mid = prev + (next - prev) * 0.5;
                double m;
                if ((status = eval(mid, m)) != TAIYIN_STATUS_OK) return status;
                if (m < 0.0) prev = mid;
                else {
                    next = mid;
                    z = m;
                }
            }
            result = next;
            count = 1;
            return TAIYIN_STATUS_OK;
        }
        prev = next;
        y = z;
    }
    return TAIYIN_STATUS_OK;
}

int main(int argc, char** argv) {
    if (argc != 2) return 1;
    EphemerisRuntimeConfig config;
    const char* paths[] = {argv[1]};
    config.source_paths = paths;
    config.source_path_count = 1;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    if (!initialize_global_ephemeris_runtime(config)) return 2;
    NativeCalcContext ctx;
    if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_use_solar_deflector(&ctx) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&ctx, TAIYIN_EPHEMERIS_ROUTE_SPK) != TAIYIN_STATUS_OK
        || native_context_set_delta_t_model(&ctx, dispatch::DELTA_T_ESTIMATED_DEFAULT,
            dispatch::EPHEMERIS_FAMILY_DE441) != TAIYIN_STATUS_OK) return 3;
    constexpr int tide_id = 1701;
    dispatch::register_delta_t_ephemeris_correction(tide_id, luna_de441_tidal_correction);
    if (!dispatch::bind_delta_t_ephemeris_correction(dispatch::DELTA_T_ESTIMATED_DEFAULT,
            dispatch::EPHEMERIS_FAMILY_DE441, tide_id)) return 3;
    ctx.apparent_options.deflection_model_id = TAIYIN_DEFLECTION_MODEL_ERFA;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    std::cout << std::setprecision(17);

    char event, scale;
    int orientation;
    int64_t a, b;
    double af, bf, target;
    while (std::cin >> event >> scale >> orientation >> a >> af >> b >> bf >> target) {
        ctx.model_context.precession_model_id = orientation == 1
            ? dispatch::PRECESSION_IAU2006 : dispatch::PRECESSION_VONDRAK2011;
        ctx.model_context.nutation_model_id = orientation == 1
            ? dispatch::NUTATION_IAU2000A : dispatch::NUTATION_IAU2000B;
        const bool ut = scale == 'U';
        const SplitJulianDate start(a, af), end(b, bf);
        if (event == 'C') {
            // A raw position probe preserves coverage errors that Taiyin's
            // bounded event API may translate to its generic no-event code.
            double values[6] = {};
            auto status = sample(ctx, ut, 10, start, values);
            if (status == TAIYIN_STATUS_OK) status = sample(ctx, ut, 10, end, values);
            std::cout << status << " 0 0 0\n";
            continue;
        }
        constexpr size_t cap = 8;
        SplitJulianDate dates[cap];
        size_t count = 0;
        EphemerisEvalDiagnostic diagnostic;
        Status status;
        if (event == 'S' || event == 'M') {
            const int body = event == 'S' ? 10 : 301;
            const double step = event == 'S' ? 2.0 : 0.25;
            const auto search = ut ? search_body_longitude_crossings_ut : search_body_longitude_crossings_tt;
            status = search(&ctx, body, target, start, end, step, 0, dates, cap, &count, &diagnostic);
        } else if (event == 'P') {
            const auto search = ut ? search_lunar_phase_crossings_ut : search_lunar_phase_crossings_tt;
            status = search(&ctx, target, start, end, 0.25, 0, dates, cap, &count, &diagnostic);
        } else if (event == 'N') {
            status = node_search(ctx, ut, start, end, target, dates[0], count);
        } else {
            return 4;
        }
        // Treat only the explicit native no-event status as an empty
        // successful window. Ephemeris and time errors stay distinguishable.
        if (status == TAIYIN_EVENT_ERROR_NOT_FOUND && count == 0) status = TAIYIN_STATUS_OK;
        double error = 0.0;
        if (status == TAIYIN_STATUS_OK && count > 0) {
            double p[6] = {};
            const int body = event == 'S' ? 10 : 301;
            if (sample(ctx, ut, body, dates[0], p) != TAIYIN_STATUS_OK) return 5;
            if (event == 'N') {
                error = p[1];
            } else {
                double sun = 0.0;
                if (event == 'P') {
                    double s[6] = {};
                    if (sample(ctx, ut, 10, dates[0], s) != TAIYIN_STATUS_OK) return 5;
                    sun = s[0];
                }
                error = normalize_signed_radians(p[0] - sun - target);
            }
        }
        std::cout << status << ' ' << count << ' '
            << (status == TAIYIN_STATUS_OK && count > 0 ? (dates[0] - start) * 86400.0 : 0.0)
            << ' ' << error << '\n';
    }
    return std::cin.eof() ? 0 : 6;
}
