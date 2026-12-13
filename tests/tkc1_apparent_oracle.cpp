// Independent Taiyin TKC1 + OPM2 apparent-place reference, test-only.
#include "taiyin/apparent_position.h"
#include "taiyin/body_id.h"
#include "taiyin/corrections.h"
#include "taiyin/dispatch.h"
#include "taiyin/internal/kepler_catalog_tkc1.h"
#include "taiyin/physical_constants.h"
#include "taiyin/runtime/runtime.h"

#include <iomanip>
#include <iostream>

using namespace taiyin;
using namespace taiyin::runtime;
using namespace taiyin::internal;

static bool major_state(const SplitJulianDate& t, int target, uint32_t components, CartesianState* state) {
    EphemerisRequest request;
    request.target_id = target;
    request.center_id = TAIYIN_BODY_SSB;
    request.frame = IcrfJ2000Equatorial;
    request.jd_tdb = t;
    request.components = components;
    request.route_rule_id = TAIYIN_EPHEMERIS_ROUTE_OPM2;
    EphemerisResult result;
    if (eval_global_ephemeris_state(request, &result, nullptr) != TAIYIN_STATUS_OK) return false;
    *state = result.state;
    return true;
}

static bool major_position(const SplitJulianDate& t, const void* body, Vector3* out) {
    CartesianState state;
    if (!major_state(t, *static_cast<const int*>(body), EPHEMERIS_BLOCK_COMPONENT_POSITION, &state)) return false;
    *out = state.position_au;
    return true;
}

static bool major_velocity(const SplitJulianDate& t, const void* body, Vector3* out) {
    CartesianState state;
    if (!major_state(t, *static_cast<const int*>(body), EPHEMERIS_BLOCK_COMPONENT_VELOCITY, &state)) return false;
    *out = state.velocity_au_per_day;
    return true;
}

struct Tkc1Target {
    CompiledEphemerisBlock relative;
    int center;
};

static bool barycentric_tkc1_position(const SplitJulianDate& t, const void* data, Vector3* out) {
    const Tkc1Target& target = *static_cast<const Tkc1Target*>(data);
    if (!eval_compiled_ephemeris_block_position(t, &target.relative, out)) return false;
    if (target.center == TAIYIN_BODY_SSB) return true;
    Vector3 center;
    if (!major_position(t, &target.center, &center)) return false;
    *out = vector3_add(*out, center);
    return true;
}

struct CatalogOwner {
    Tkc1Catalog catalog;
    ~CatalogOwner() { tkc1_catalog_destroy(&catalog); }
};

struct StorageOwner {
    StorageEphemerisBlock storage;
    ~StorageOwner() { destroy_storage_ephemeris_block(&storage); }
};

int main(int argc, char** argv) {
    if (argc != 3) return 1;
    const char* paths[] = {argv[1]};
    EphemerisRuntimeConfig config;
    config.source_paths = paths;
    config.source_path_count = 1;
    config.load_packaged_data = false;
    config.load_builtin_eop = false;
    config.strict_discovery = true;
    if (!initialize_global_ephemeris_runtime(config)) return 2;

    // Compose the two sources explicitly: the legacy AUTO route does not
    // guarantee that the catalog center comes from the supplied OPM2 files.
    CatalogOwner input;
    if (!tkc1_catalog_load_from_file(&input.catalog, argv[2])) return 3;
    const int earth = TAIYIN_BODY_EARTH, sun = TAIYIN_BODY_SUN;
    CompiledEphemerisBlock observer, deflector;
    observer.data = &earth;
    observer.position = &major_position;
    observer.velocity = &major_velocity;
    deflector.data = &sun;
    deflector.position = &major_position;
    const CompiledEphemerisBlock* deflectors[] = {&deflector};
    const int frames[] = {TAIYIN_APPARENT_FRAME_ICRF, TAIYIN_APPARENT_FRAME_TRUE_EQUATOR_OF_DATE,
                         TAIYIN_APPARENT_FRAME_TRUE_ECLIPTIC_OF_DATE};
    const uint32_t flags = TAIYIN_APPARENT_LIGHT_TIME | TAIYIN_APPARENT_ABERRATION
        | TAIYIN_APPARENT_DEFLECTION | TAIYIN_APPARENT_USE_MATRIX;

    std::cout << std::setprecision(17);
    int target, frame;
    int64_t day;
    double fraction;
    while (std::cin >> target >> frame >> day >> fraction) {
        if (frame < 0 || frame >= 3) return 4;
        uint32_t object_index = 0;
        if (!tkc1_catalog_find_object_index_by_target_id(&input.catalog, target, &object_index)) return 4;
        const auto* object = tkc1_catalog_object(&input.catalog, object_index);
        Tkc1Target barycentric;
        barycentric.center = object->center_id;
        StorageOwner storage;
        if (!tkc1_compile_object_storage_block(&input.catalog, object_index, object->jd_tdb_start,
                object->jd_tdb_end, &storage.storage)
            || !get_compiled_block_from_storage(&storage.storage, target, &barycentric.relative)) return 4;
        CompiledEphemerisBlock source;
        source.data = &barycentric;
        source.position = &barycentric_tkc1_position;

        const SplitJulianDate tt(day, fraction);
        SplitJulianDate tdb;
        double xyz[3] = {}, light_time = 0.0;
        if (!tt_to_tdb_split_jd(tt, FastPeriodic, &tdb)
            || !calc_apparent(tdb, tt, target, &source, earth, &observer, nullptr, nullptr, nullptr,
                1, 0, &sun, deflectors, &TAIYIN_SOLAR_SCHWARZSCHILD_RADIUS_AU, &TAIYIN_SOLAR_DEFLECTION_LIMIT,
                flags, frames[frame], 0, 0, 0, TAIYIN_DEFLECTION_MODEL_ERFA,
                dispatch::PRECESSION_IAU2006, dispatch::NUTATION_IAU2000A, 0, dispatch::FRAME_ROUTE_EQUINOX,
                0., 0., 0., 0., 8, 1e-13, 0.5,
                nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                xyz, nullptr, nullptr, nullptr, nullptr, nullptr,
                nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                &light_time, nullptr, nullptr, nullptr)) {
            std::cerr << "TKC1 apparent reference failed for " << target << ' ' << day << '+' << fraction << '\n';
            return 5;
        }
        std::cout << xyz[0] * TAIYIN_AU_KM << ' ' << xyz[1] * TAIYIN_AU_KM << ' ' << xyz[2] * TAIYIN_AU_KM
                  << ' ' << light_time * SECONDS_PER_DAY << '\n';
    }
    return std::cin.eof() ? 0 : 6;
}
