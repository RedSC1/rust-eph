# RustEph

A standalone native Rust astronomical ephemeris engine for precise
solar-system positions, observational astronomy, and astrological
calculations.

Use the built-in analytical series without external data, or explicitly
select JPL SPK/BSP or compact [Taiyin OPM2](https://github.com/RedSC1/taiyin-ephemeris/blob/v1.4.0/docs/opm2.md)
numerical ephemerides. RustEph implements the astronomical algorithms of
Taiyin Ephemeris independently in Rust, without a C++ runtime or an
automatic ephemeris fallback.

**Version 0.1.0.** See the [API and verification guide](docs/api-guide.md),
[changelog](CHANGELOG.md) and [roadmap](ROADMAP.md).

## Highlights

- **Three ephemeris choices.** Built-in semi-analytical planetary and lunar
  series covering approximately −6000 to +10000, original JPL SPK kernels,
  and compressed OPM2 files, including gzip-wrapped files.
- **Numerical precision.** Read the same compact DE442 and full DE441 OPM2
  datasets as Taiyin Ephemeris; published dataset reconstruction errors are
  below 0.4 milliarcseconds in sampled geocentric apparent directions.
- **Observational astronomy.** Geometric, apparent and topocentric
  positions and velocities; fixed stars, rise/set, twilight, heliacal
  visibility, transits, eclipses and lunar occultations.
- **Astrology.** Fourteen built-in house cusp systems, eight geometric
  fractional-house methods, nine ayanamshas, sidereal transformations,
  planetary stations, returns, lunar nodes and apsides.
- **Explicit configuration.** Select named ephemeris sources, time and
  orientation models, apparent-position corrections and observer options.
  Register custom orbits, house functions and tidal accelerations.
- **Native performance.** Shared immutable data and file mappings, with
  instance-local decoded segment and calculation caches. Separate
  calculation instances can run independently in parallel.

## Installation and quick start

For a crates.io release, add the dependency to your Rust application:

```sh
cargo add rust-eph@0.1.0
```

To use a local checkout instead, set the path in your application's
`Cargo.toml`:

```toml
[dependencies]
rust-eph = { path = "../rust-eph" }
```

No ephemeris file is needed for this example:

```rust
use rust_eph::{body_id, register_semi_analytic, Ephemeris, JulianDate};

fn main() -> Result<(), rust_eph::Error> {
    register_semi_analytic("builtin")?;
    let mut eph = Ephemeris::from_source("builtin")?;
    let tdb = JulianDate::from_parts(2_451_545, 0.0)?;
    let mars = eph.state_tdb_jd(body_id::MARS_BARYCENTER, body_id::EARTH, tdb)?;
    println!("position: {:?} km", mars.position_km);
    println!("velocity: {:?} km/s", mars.velocity_km_s);
    Ok(())
}
```

This calculates the geometric Mars-system barycentric state relative to Earth
at J2000 TDB. For numerical ephemerides, explicitly open the source that you
want to use. For example, a local original DE442 BSP:

```rust
use rust_eph::{Ephemeris, JplRelease};

let mut eph = Ephemeris::load_spk("de442.bsp", JplRelease::De442)?;
```

Or the [DE442 OPM2 major-body bundle](https://github.com/RedSC1/taiyin-ephemeris/tree/v1.4.0/data/ephemerides/opm2/major-bodies/de442-full):

```rust
use rust_eph::{Ephemeris, JplRelease};

let files = [
    "sun", "emb", "moon", "mercury", "venus", "mars",
    "jupiter", "saturn", "uranus", "neptune", "pluto",
].map(|body| format!("de442-full/{body}.opm2"));
let mut eph = Ephemeris::load_opm2_parts(files, JplRelease::De442)?;
```

To omit the optional analytical satellite tables and physical-center
corrections in a registry installation, use:

```toml
[dependencies]
rust-eph = { version = "0.1.0", default-features = false }
```

Use [named source groups](docs/api-guide.md#shared-named-ephemeris-sources)
to combine main-body data, supplemental small-body files, custom orbits
and a stellar catalog. For working examples see
[`examples/`](examples/) and the [API guide](docs/api-guide.md).

## What you can build

| Area | Capabilities and documentation |
| --- | --- |
| Time and coordinates | [Time scales, frames, positions and corrections](docs/api-guide.md#tt-ut1-and-geocentric-apparent-position); [UTC, EOP and leap seconds](docs/api-guide.md#utc-tai-tt-and-ut1-from-earth-orientation-data); [local solar time](docs/api-guide.md#equation-of-time-and-local-solar-time) |
| Observing | [Topocentric positions](docs/api-guide.md#topocentric-positions-and-horizontal-coordinates), [rise/set and transits](docs/api-guide.md#rise-set-and-meridian-transit), [twilight and visibility](docs/api-guide.md#twilight-visibility) |
| Solar-system events | [Solar and lunar crossings](docs/api-guide.md#solar-and-lunar-crossings), [planetary longitude events](docs/api-guide.md#planetary-longitude-events), [Mercury/Venus transits](docs/api-guide.md#mercury-and-venus-transits) |
| Eclipses and occultations | [Solar eclipses](docs/api-guide.md#global-solar-eclipses), [lunar eclipses](docs/api-guide.md#global-lunar-eclipses), [paths and map polygons](docs/api-guide.md#solar-eclipse-paths), [lunar occultations](docs/api-guide.md#lunar-occultations-of-fixed-stars); optional TLL1 lunar-limb profiles |
| Stars and minor bodies | [Fixed-star astrometry](docs/api-guide.md#fixed-stars), TSC1/TSF1 catalogs, [TKC1/TKE1 orbital elements](docs/api-guide.md#small-bodies-from-a-tkc1-catalog) |
| Astrology | [Tropical houses](docs/api-guide.md#tropical-houses), [sidereal positions and ayanamshas](docs/api-guide.md#sidereal-positions-houses-and-ayanamsha), [lunar nodes and mean Black Moon](docs/api-guide.md#lunar-nodes-and-mean-black-moon) |
| Physical geometry | [Planetary phase, elongation and apparent diameter](docs/api-guide.md#planetary-phase-elongation-and-apparent-diameter), [osculating elements and apsides](docs/api-guide.md#osculating-orbits-reference-points-apsides-and-nodes) |

## RustEph and Taiyin Ephemeris

RustEph is a standalone Rust library, not a binding. It shares Taiyin
Ephemeris's core astronomical algorithms but deliberately uses a smaller
runtime and extension surface.

| | RustEph | Taiyin C++ 1.4.0 |
| --- | --- | --- |
| Sources | Explicit named groups and instance default source | Runtime source catalog, explicit routes and optional priority-based automatic routing |
| Undefined coverage | Returns an error; no automatic fallback | User-configurable routing and fallback |
| File access | Explicit files, indexed packages or documented directory conventions | Source discovery, descriptors and OPC catalogs |
| Cache and concurrency | Shared file backing; segment and computation caches per instance | Shared runtime catalog and ephemeris cache; independent calculation contexts |
| Model selection | Typed enums and options, selected custom registrations | Model IDs, dispatch registries and richer custom callbacks |
| Public API | Native Rust `Result<T, Error>`; km and km/s states | C++ and versioned C ABI; AU and AU/day states |
| Chinese calendar, BaZi, Ziwei | Not in scope | Dedicated modules |
| Language integration | Native Rust, no ready-to-use WASM backend | C ABI and language bindings |
| External data | Supply your own numerical files, stellar catalogs and EOP/leap seconds | Default compact numerical data and selected catalogs supplied separately or with distributions |

See the [detailed architectural comparison](docs/api-guide.md#rusteph-and-taiyin-ephemeris)
for source conflicts, unsupported custom model callbacks and other
differences. Neither numerical parity nor a performance advantage is
assumed simply from porting the algorithms.

## Ephemeris data and accuracy

### Available sources

| Source | Coverage | Distribution |
| --- | --- | --- |
| Built-in planetary and lunar series | Approximately −6000 to +10000 | Compiled into RustEph |
| Built-in 12 satellite models and 4 physical-center corrections | Model-specific intervals | Default optional Cargo feature |
| Original JPL SPK/BSP | Kernel-dependent; DE441 and DE442 release presets | User-supplied |
| DE442 OPM2 | 1550–2650 | [4.09 MB major-body dataset](https://github.com/RedSC1/taiyin-ephemeris/tree/v1.4.0/data/ephemerides/opm2/major-bodies/de442-full) |
| Full DE441 OPM2 v2 | Approximately 30,370 years | 109.55 MiB unpacked; [106.00 MiB ZIP download](https://github.com/RedSC1/taiyin-ephemeris/releases/tag/opm2-de441-full-v2) |
| TSC1/TSF1 stars and TKC1/TKE1 orbital catalogs | Catalog-dependent | User-supplied |

Numerical files and stellar catalogs are **not bundled** with RustEph.
Select the release corresponding to your data. Coverage includes all
required emission epochs for apparent calculations.

### Built-in semi-analytical ephemeris

The planetary and lunar series are ported from Taiyin Ephemeris, with
compact planetary models based on VSOP2013/TOP2013, a folded,
DE441-calibrated lunar series, a separate Pluto composite series and a
Sun/SSB model. The original ELP coefficient tables and reference
evaluator are not included. The Earth series is evaluated directly.

The following results were measured in RustEph against the original DE441
BSP over **1550–2650**: 65,538 stratified geometric epochs and 16,386
stratified apparent epochs per body. Apparent directions use the true
ecliptic of date and the same default corrections in both calculations.

| Body | Heliocentric geometric RMS / Max (″) | Geocentric apparent RMS / P99 / Max (″) | Apparent velocity RMS (m/s) |
| --- | ---: | ---: | ---: |
| Sun | — | 0.023 / 0.054 / 0.086 | 0.0090 |
| Moon¹ | 0.134 / 0.821 | 0.134 / 0.322 / 0.722 | 0.0016 |
| Mercury | 0.023 / 0.140 | 0.026 / 0.071 / 0.116 | 0.0171 |
| Venus | 0.025 / 0.117 | 0.040 / 0.154 / 0.288 | 0.0120 |
| Earth | 0.023 / 0.090 | — | — |
| Mars | 0.059 / 0.275 | 0.081 / 0.288 / 0.943 | 0.0149 |
| Jupiter | 0.072 / 0.314 | 0.073 / 0.242 / 0.375 | 0.0135 |
| Saturn | 0.142 / 0.683 | 0.143 / 0.489 / 0.748 | 0.0170 |
| Uranus | 0.289 / 1.318 | 0.290 / 0.889 / 1.387 | 0.0439 |
| Neptune | 0.134 / 0.521 | 0.134 / 0.400 / 0.528 | 0.0660 |
| Pluto system | 0.693 / 2.609 | 0.693 / 2.225 / 2.659 | 0.2050 |

¹ The Moon's geometric column is relative to Earth, not the Sun. Planet
names other than physical Earth refer to system barycenters.
RMS is root-mean-square error, P99 is the 99th percentile, and Max is the
largest sampled error, not a guaranteed error bound.

The high-precision Pluto interior is approximately 1600–2200. Outside it,
the compact long-range model has larger errors. Long-range errors also
increase for giant planets and the Moon; see the
[1600–2200 and full-range accuracy tables](docs/api-guide.md#semi-analytic-accuracy).
These are agreements with a numerical ephemeris, not measurements of
absolute sky-position accuracy.

Reproduce the dense comparison:

```sh
DE441_BSP=/path/to/de441.bsp \
  cargo test --release --locked --test de441_modern_probe modern_accuracy_probe -- --ignored --nocapture
```

### Numerical OPM2 ephemeris

OPM2 reconstructs positions and velocities from compact Chebyshev
representations of the JPL solution. The following numbers are **Taiyin
dataset validation results**, not measurements of RustEph against
independent observations. RustEph reads the same files and has separate
[same-file parity tests](docs/api-guide.md#verification).

| Body | DE442 geocentric geometric P99 / Max (mas) | DE442 apparent Mean / Max (mas) | DE441 v2 apparent Mean / Max (mas) |
| --- | ---: | ---: | ---: |
| Sun | 0.068 / 0.102 | 0.028 / 0.100 | 0.028 / 0.111 |
| Moon | 0.055 / 0.102 | 0.022 / 0.102 | 0.029 / 0.223 |
| Mercury | 0.092 / 0.148 | 0.030 / 0.146 | 0.031 / 0.162 |
| Venus | 0.183 / 0.368 | 0.039 / 0.364 | 0.038 / 0.376 |
| Mars | 0.115 / 0.209 | 0.026 / 0.205 | 0.025 / 0.238 |
| Jupiter | 0.155 / 0.239 | 0.048 / 0.239 | 0.048 / 0.292 |
| Saturn | 0.020 / 0.032 | 0.007 / 0.032 | 0.007 / 0.047 |
| Uranus | 0.013 / 0.023 | 0.005 / 0.023 | 0.005 / 0.024 |
| Neptune | 0.012 / 0.017 | 0.005 / 0.017 | 0.005 / 0.025 |
| Pluto | 0.011 / 0.020 | 0.004 / 0.020 | 0.004 / 0.022 |

The corresponding heliocentric geometric direction errors (P99 / Max,
in mas) published by Taiyin are:

| Body | DE442 | Full DE441 v2 |
| --- | ---: | ---: |
| Moon | 0.068 / 0.102 | 0.068 / 0.113 |
| Mercury | 0.013 / 0.024 | 0.011 / 0.026 |
| Venus | 0.028 / 0.047 | 0.028 / 0.056 |
| Earth (reconstructed) | 0.068 / 0.102 | 0.068 / 0.112 |
| Earth–Moon barycenter | 0.068 / 0.102 | 0.068 / 0.112 |
| Mars | 0.032 / 0.056 | 0.031 / 0.059 |
| Jupiter | 0.141 / 0.201 | 0.140 / 0.246 |
| Saturn | 0.017 / 0.029 | 0.018 / 0.040 |
| Uranus | 0.013 / 0.022 | 0.013 / 0.023 |
| Neptune | 0.012 / 0.016 | 0.012 / 0.022 |
| Pluto | 0.011 / 0.018 | 0.011 / 0.020 |

1 mas = 0.001″. The full heliocentric tables, speed errors, sampling
methodology, and comparisons with Swiss Ephemeris data are in Taiyin's
[data-package documentation](https://github.com/RedSC1/taiyin-ephemeris/blob/v1.4.0/docs/ephemeris_data_packages.md).

RustEph's own DE442 reader check compared 2,080 Cartesian states
(16 target/center pairs at 130 epochs) to the original BSP. The sampled
maximum vector differences were 0.719 km in position and 0.313 mm/s in
velocity, across all pairs. These are compression plus reader differences,
not observational errors. Reproduce with:

```sh
DE442_BSP=/path/to/de442.bsp DE442_OPM2_BUNDLE=/path/to/de442-full \
  cargo test --release --locked --test opm2_de442 -- --ignored --nocapture
```

## Performance

### Native comparison on Arch Linux

Intel Core i7-4785T, one CPU core, GCC 16.2.1 and Rust 1.96.0 release
builds. RustEph and Taiyin C++ use the same DE441 v2 OPM2 shard; Swiss
Ephemeris 2.10.03 and 3.00.01 use their own DE441 SE1 and SE3 data. Each
measurement is the median of seven warm rounds, excluding initialization
and file loading. Swiss uses its ordinary per-body calls at the same epoch;
the batch rows use RustEph's and Taiyin's same-epoch batch interfaces.

| Workload | RustEph | Taiyin C++ | Swiss 2.10.03 | Swiss 3.00.01 |
| --- | ---: | ---: | ---: | ---: |
| Sun apparent position + velocity, sequential (µs) | 13.27 | 19.13 | 12.50 | 15.09 |
| Sun apparent position + velocity, spread over 30 years (µs) | 25.46 | 19.94 | 26.76 | 31.19 |
| Random single-body apparent state, 1900–2000 (µs) | 36.87 | 36.07 | 30.94 | 35.78 |
| 10-body geometric ICRF chart, batch (µs/chart) | 7.88 | 22.97 | 7.05 | 9.11 |
| 10-body astrometric ICRF chart, batch (µs/chart) | 26.90 | 80.70 | 27.67 | 43.88 |
| 10-body apparent ICRF chart, batch (µs/chart) | 29.87 | 85.70 | 30.05 | 46.21 |
| 10-body apparent chart, individual calls (µs/chart) | 55.03 | 119.51 | 50.08 | 59.94 |
| 10-body apparent chart, batch (µs/chart) | 40.26 | 94.30 | 50.08 | 59.94 |
| 10-body apparent chart, spread over 30 years, batch (µs/chart) | 65.06 | 99.40 | 82.60 | 96.65 |
| 10-body apparent chart, random epochs, batch (µs/chart) | 77.79 | 121.58 | 96.58 | 110.23 |
| Consecutive global solar eclipses, 68 events (ms/event) | 0.443 | 0.626 | 1.462 | 1.908 |
| Consecutive global lunar eclipses, 69 events (ms/event) | 0.253 | 0.470 | 0.851 | 1.172 |
| Next local solar eclipse, Dallas, 30 queries (ms/query) | 2.881 | 4.692 | 5.676 | 9.157 |

Position workloads include velocity, using each engine's native models.
All four engines agreed on the global eclipse classifications. Local eclipse
visibility conventions differ near sunset; these timings compare native
workloads, not identical output conventions. Taiyin C++ also provides general
source routing and automatic fallback, while RustEph requires explicit sources.
These measurements reflect those design choices, not a universal speed ranking.

The [comparison driver](examples/compare_performance.rs) can be run against
the same `shard-025-jd-2382295` from the
[DE441 v2 data release](https://github.com/RedSC1/taiyin-ephemeris/releases/tag/opm2-de441-full-v2):

```sh
cargo run --release --locked --example compare_performance -- /path/to/shard-025-jd-2382295
```

For the full timings, other engines' drivers and numerical verification,
see the [native comparison notes](https://github.com/RedSC1/taiyin-ephemeris/tree/v1.4.0/benchmark/native_comparison).

### BSP, OPM2 and built-in series on Apple M5

Native release build on an Apple M5 (arm64, Rust 1.95.0), with
the same original DE442 BSP and DE442 OPM2 dataset. Position benchmarks
use 2,048 different epochs at 15-minute intervals from J2000, including
velocity. Eclipse benchmarks search the same 30 Julian years from J2000
with contacts, excluding local visibility and maps. Values are the median
of seven warm rounds, excluding initialization and file loading.

| Calculation | Original BSP (µs) | OPM2 (µs) | Built-in series (µs) |
| --- | ---: | ---: | ---: |
| Geometric Sun/SSB state | 0.130 | 0.075 | 10.323 |
| Geometric Moon/Earth state | 0.232 | 0.081 | 5.980 |
| Apparent Sun position and velocity | 2.869 | 2.630 | 66.484 |
| Apparent Moon position and velocity | 2.803 | 4.094 | 115.371 |
| Apparent Mars position and velocity | 2.422 | 3.361 | 99.666 |
| Global solar eclipse, average per event (68 events) | 65.094 | 84.923 | — |
| Global lunar eclipse, average per event (69 events) | 27.483 | 40.801 | — |

These earlier single-machine throughput measurements compare data backends,
not different libraries or CPU architectures. In particular,
the direct state and full apparent-position paths have different
computational costs; the built-in series trade compact distribution
for trigonometric evaluation work.

Reproduce the native throughput benchmark with the matching original and
compressed DE442 major-body datasets:

```sh
cargo run --release --locked --example performance -- \
  /path/to/de442.bsp /path/to/de442-full
```

## Build and verification

```sh
cargo build --release --locked
cargo test --locked
# Omits the twelve satellite tables and physical-center corrections:
cargo build --release --locked --no-default-features
cargo test --locked --no-default-features
cargo doc --no-deps --locked
```

The default `analytic-satellites` feature adds models for Phobos, Deimos,
Io, Europa, Ganymede, Callisto, Triton, Charon, Nix, Hydra, Kerberos
and Styx. With this feature disabled, the main-body analytical series
remain available, and compatible numerical files can still supply
satellite states. See the [satellite coverage guide](docs/api-guide.md#built-in-satellites-and-physical-planet-centers).

GitHub Actions exercises the self-contained tests on Linux, macOS and
Windows with and without the satellite tables. External-data checks are
opt-in. The
[verification guide](docs/api-guide.md#verification) documents the inputs
and commands used for numerical and event parity against Taiyin and
comparison with independent references.

## Current limits

- One mutable `Ephemeris` instance per concurrent worker; share immutable
  source data rather than sharing a mutable calculation cache.
- A source must cover the requested target, origin and epochs. Missing
  coverage is an error; distinct overlapping solutions should use
  distinct source IDs.
- Prediction accuracy depends on the input ephemeris, time/rotation
  models, lunar-limb and observer parameters, particularly at historical
  and future epochs.
- No ready-made C ABI, language bindings, browser WASM loader,
  Chinese-calendar, BaZi or Ziwei modules.

## License

RustEph's original implementation and the Taiyin-derived implementation use
[Apache-2.0](TAIYIN-LICENSE). ERFA-derived code, SE-OP planetary tables
and compact Galilean satellite tables retain their applicable
BSD-3-Clause, Etalab Open Licence 2.0 and MIT terms.

The built-in lunar series contains ELP/MPP02-derived coefficients calibrated
to DE441. As in Taiyin, redistribution terms for the upstream coefficients
and derived tables have not been confirmed. The Apache-2.0 grant covers
original implementation code; it does not grant redistribution rights to
those coefficient tables in source or compiled form. A replacement lunar
series is planned. See [NOTICE](NOTICE.md) for the complete attribution and
the scope of the applicable licenses. This qualification is separate from
the JPL-derived OPM2 Moon data.
