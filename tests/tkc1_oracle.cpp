// Independent C++ reader and compiled Kepler evaluator for RustEph's tests.
#include "taiyin/internal/kepler_catalog_tkc1.h"
#include "taiyin/physical_constants.h"

#include <algorithm>
#include <iomanip>
#include <iostream>

namespace {
using namespace taiyin;
using namespace taiyin::internal;

bool run(const char* path) {
    Tkc1Catalog catalog;
    if (!tkc1_catalog_load_from_file(&catalog, path)) return false;
    std::cout << catalog.header->object_count << '\n';
    for (uint32_t i = 0; i < catalog.header->object_count; ++i) {
        const auto* object = tkc1_catalog_object(&catalog, i);
        const double start = object->jd_tdb_start;
        const double end = object->jd_tdb_end;
        const double element_epoch = tkc1_catalog_element(&catalog, object->element_start_index)->epoch_jd_tdb;
        StorageEphemerisBlock storage;
        if (!tkc1_compile_object_storage_block(&catalog, i, start, end, &storage)) return false;
        CompiledEphemerisBlock block;
        if (!get_compiled_block_from_storage(&storage, object->target_id, &block)) return false;
        SplitJulianDate a, b, epoch;
        if (!split_julian_date_from_double(start, &a) || !split_julian_date_from_double(end, &b)
            || !split_julian_date_from_double(std::max(start, std::min(element_epoch, end)), &epoch)) return false;
        const auto mid = a + (b - a) * 0.5;
        const double us = 1e-6 / SECONDS_PER_DAY;
        for (const auto& tt : {a, a + us, epoch, mid, b - us, b}) {
            CartesianState state;
            if (!eval_compiled_ephemeris_block(tt, &block, &state)) return false;
            const auto p = state.position_au;
            const auto v = state.velocity_au_per_day;
            const auto acc = state.acceleration_au_per_day2;
            std::cout << "S " << object->target_id << ' ' << object->center_id << ' ' << tt.day_number << ' '
                << tt.day_fraction;
            for (double x : {p.x, p.y, p.z}) std::cout << ' ' << x * TAIYIN_AU_KM;
            for (double x : {v.x, v.y, v.z}) std::cout << ' ' << x * (TAIYIN_AU_KM / SECONDS_PER_DAY);
            for (double x : {acc.x, acc.y, acc.z}) {
                std::cout << ' ' << x * (TAIYIN_AU_KM / (SECONDS_PER_DAY * SECONDS_PER_DAY));
            }
            std::cout << '\n';
        }
        destroy_storage_ephemeris_block(&storage);
    }
    // Sample across the sorted alias table, including the first and last.
    const auto emit_alias = [&](uint32_t i) {
        const char* alias = tkc1_catalog_string(&catalog, catalog.aliases[i].alias_offset);
        uint32_t hit = 0;
        if (alias && tkc1_catalog_find_object_index_by_alias(&catalog, alias, &hit)) {
            std::cout << "A " << alias << ' ' << tkc1_catalog_object(&catalog, hit)->target_id << '\n';
        }
    };
    if (catalog.header->alias_count) {
        for (uint32_t i = 0; i < catalog.header->alias_count; i += 127) emit_alias(i);
        emit_alias(catalog.header->alias_count - 1);
    }
    tkc1_catalog_destroy(&catalog);
    return true;
}
}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    std::cout << std::setprecision(17);
    return run(argv[1]) ? 0 : 1;
}
