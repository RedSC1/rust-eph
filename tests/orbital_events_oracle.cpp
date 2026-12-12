// Compare geometric orbital elements, points, and events on the same data.
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/runtime/orbital_events.h"
#include "taiyin/runtime/runtime.h"

#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

using namespace taiyin;
using namespace taiyin::runtime;

int main(int argc, char** argv) {
    if (argc < 3) return 1;
    const std::string mode = argv[1];
    if (mode != "opm2" && mode != "spk") return 1;
    const std::vector<const char*> files(argv + 2, argv + argc);
    EphemerisRuntimeConfig config;
    config.source_paths = files.data();
    config.source_path_count = files.size();
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)) return 2;
    NativeCalcContext ctx;
    if (native_context_set_geocentric_observer(&ctx, TAIYIN_BODY_EARTH, TAIYIN_BODY_SSB) != TAIYIN_STATUS_OK
        || native_context_set_route_rule(&ctx, mode == "opm2" ? TAIYIN_EPHEMERIS_ROUTE_OPM2 : TAIYIN_EPHEMERIS_ROUTE_SPK) != TAIYIN_STATUS_OK
        || native_context_set_delta_t_model(&ctx, dispatch::DELTA_T_ESTIMATED_DEFAULT,
            dispatch::EPHEMERIS_FAMILY_UNKNOWN) != TAIYIN_STATUS_OK) return 3;
    ctx.model_context.precession_model_id = dispatch::PRECESSION_VONDRAK2011;
    ctx.model_context.nutation_model_id = dispatch::NUTATION_IAU2000B;
    ctx.model_context.frame_route_id = dispatch::FRAME_ROUTE_EQUINOX;
    ctx.model_context.tdb_model_id = dispatch::TDB_FAST_PERIODIC;
    constexpr int frames[] = {
        TAIYIN_APPARENT_FRAME_ICRF,
        TAIYIN_APPARENT_FRAME_J2000_MEAN_EQUATOR,
        TAIYIN_APPARENT_FRAME_J2000_ECLIPTIC,
        TAIYIN_APPARENT_FRAME_MEAN_EQUATOR_OF_DATE,
        TAIYIN_APPARENT_FRAME_TRUE_EQUATOR_OF_DATE,
        TAIYIN_APPARENT_FRAME_MEAN_ECLIPTIC_OF_DATE,
        TAIYIN_APPARENT_FRAME_TRUE_ECLIPTIC_OF_DATE,
        TAIYIN_APPARENT_FRAME_CIRS,
    };
    std::cout << std::setprecision(17);
    char op, scale;
    int body, arg, reverse;
    int64_t day;
    double fraction;
    while (std::cin >> op >> scale >> body >> day >> fraction >> arg >> reverse) {
        const SplitJulianDate epoch(day, fraction);
        const bool ut = scale == 'U';
        EphemerisEvalDiagnostic diag;
        if (op == 'O' && arg >= 0 && arg < 8) {
            BodyOsculatingOrbit orbit;
            const auto f = ut ? calc_body_osculating_orbit_ut : calc_body_osculating_orbit_tt;
            const Status status = f(&ctx, body, epoch, frames[arg], 0, &orbit, &diag);
            std::cout << status;
            if (status == TAIYIN_STATUS_OK) {
                std::cout << ' ' << orbit.center_id
                    << ' ' << orbit.gravitational_parameter_au3_per_day2
                    << ' ' << orbit.semi_major_axis_au << ' ' << orbit.eccentricity
                    << ' ' << orbit.inclination_rad << ' ' << orbit.longitude_of_ascending_node_rad
                    << ' ' << orbit.argument_of_periapsis_rad << ' ' << orbit.true_anomaly_rad
                    << ' ' << orbit.mean_anomaly_rad
                    << ' ' << orbit.periapsis_distance_au << ' ' << orbit.apoapsis_distance_au
                    << ' ' << orbit.osculating_period_days << ' ' << orbit.current_distance_au
                    << ' ' << orbit.radial_velocity_au_per_day;
            }
        } else if (op == 'R' && arg >= 0 && arg < 8) {
            BodyOrbitReferencePoints points;
            const auto f = ut ? calc_body_orbit_reference_points_ut : calc_body_orbit_reference_points_tt;
            const Status status = f(&ctx, body, epoch, frames[arg], 0, &points, &diag);
            std::cout << status;
            if (status == TAIYIN_STATUS_OK) {
                std::cout << ' ' << points.center_id;
                for (const auto* p : {&points.ascending_node, &points.descending_node,
                                      &points.periapsis, &points.apoapsis, &points.second_focus}) {
                    std::cout << ' ' << p->position_au.x << ' ' << p->position_au.y
                        << ' ' << p->position_au.z << ' ' << p->longitude_rad
                        << ' ' << p->latitude_rad << ' ' << p->distance_au;
                }
            }
        } else if (op == 'N' && arg >= 0 && arg < 16) {
            BodyNodeSearchResult node;
            const auto f = ut ? search_next_body_plane_node_ut : search_next_body_plane_node_tt;
            const Status status = f(&ctx, body, static_cast<BodyNodeKind>(arg % 2), epoch,
                frames[arg / 2], reverse ? TAIYIN_ORBITAL_EVENT_REVERSE : 0, &node, &diag);
            std::cout << status;
            if (status == TAIYIN_STATUS_OK) {
                std::cout << ' ' << node.center_id << ' ' << (node.jd - epoch) * 86400.0
                    << ' ' << node.reference_plane_angle_rad << ' ' << node.distance_au;
            }
        } else if (op == 'A' && arg >= 0 && arg <= 1) {
            BodyApsisSearchResult apsis;
            const auto f = ut ? search_next_body_apsis_ut : search_next_body_apsis_tt;
            const Status status = f(&ctx, body, static_cast<BodyApsisKind>(arg), epoch,
                reverse ? TAIYIN_ORBITAL_EVENT_REVERSE : 0, &apsis, &diag);
            std::cout << status;
            if (status == TAIYIN_STATUS_OK) {
                std::cout << ' ' << apsis.center_id
                    << ' ' << (apsis.jd - epoch) * 86400.0
                    << ' ' << apsis.distance_au << ' ' << apsis.radial_velocity_au_per_day;
            }
        } else {
            return 4;
        }
        std::cout << '\n';
    }
    return std::cin.eof() ? 0 : 4;
}
