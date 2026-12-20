# RustEph API and verification guide

[Return to the project overview](../README.md).

Run the shell commands in this guide from the RustEph repository root.
The overview contains the denser 1550–2650 accuracy comparison and
current same-machine throughput benchmark.

A Rust ephemeris library for positions and velocities, fixed stars, rise/set
times, eclipses, occultations, and planetary events. Start with the built-in
series or choose your own JPL SPK or Taiyin OPM2 files. RustEph does not
download data or silently switch sources.

## Quick start without data files

Add a local RustEph checkout to your app's `Cargo.toml`. Adjust the path if
your checkout is elsewhere:

```toml
[dependencies]
rust-eph = { path = "../rust-eph" }
```

Put this in `src/main.rs` and run `cargo run --release`:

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

This prints the geometric Cartesian state of the Mars system barycenter
relative to Earth at J2000 TDB. For sky coordinates and light-time,
aberration, and deflection, use the [apparent-position APIs](#tt-ut1-and-geocentric-apparent-position).

## RustEph and Taiyin Ephemeris

RustEph is a standalone Rust implementation, not a Rust binding around
[Taiyin Ephemeris](https://github.com/RedSC1/taiyin-ephemeris). It ports
Taiyin's astronomical algorithms and supports the same OPM2 format, but
uses a more explicit runtime with a narrower configuration surface.
The comparison below is with Taiyin C++ 1.4.0 and the current RustEph
0.1.0 development version.

### Architectural differences

| | RustEph | Taiyin C++ |
| --- | --- | --- |
| Source selection | Register named source groups, select one per `Ephemeris` instance, and switch explicitly with `set_default`. | Runtime catalog with configurable route tables, source priorities, and an automatic routing mode. Explicit single-method routes are also available. |
| File lookup | Open explicit files, indexed OPM2 packages, or directories with documented target and shard names. | Discover files and descriptors under configured source paths, including persistent OPC catalogs. |
| Multiple sources | A named group can combine OPM2, SPK, custom orbits, and one stellar catalog. Competing mounts covering the same target are an error. Separate competing solutions into different groups. | The route table resolves competing sources by priority and controls which auxiliary sources can be combined. |
| Cache and concurrency | Shared immutable source snapshots and process-wide file mappings; decoded segment and calculation caches belong to each instance. Calculation methods borrow the instance mutably; use separate instances in parallel. | Shared runtime catalog and ephemeris cache; independent calculation contexts carry their own model selections, observer settings and local caches. |
| Configuration | Rust enums and typed options select built-in models; named source groups and registrable functions cover selected extension points. | Integer model IDs, dispatch registries and configurable context/route options expose a wider set of extension points. |
| API and errors | Native Rust `Result<T, Error>` and typed output structures; geometric Cartesian states use km and km/s. Missing coverage does not trigger another ephemeris. | C++ functions and a versioned C ABI, with status codes, result flags and diagnostics; ephemeris states use AU and AU/day. |

For example, two named groups can have different DE releases or data
formats, while all calculation instances reuse the same mapped files.
See [Shared named ephemeris sources](#shared-named-ephemeris-sources)
for source registration, the immutable-file contract for mmap, and
custom orbit callbacks.

### Feature coverage and current limits

The two libraries share the main astronomical capabilities: built-in
semi-analytical planetary and lunar states, SPK and OPM2 numerical ephemerides,
apparent and observed positions, stellar astrometry, time-scale conversions,
rise/set and heliacal visibility, planetary events, solar and lunar eclipses,
lunar occultations, and geographic event paths. RustEph also implements
the 14 built-in house cusp systems, geometric placement for eight systems,
nine built-in ayanamshas, sidereal projections, and lunar nodes and apsides.

The following C++ functionality and infrastructure are not fully reproduced
in RustEph:

| Area | Current RustEph scope |
| --- | --- |
| Chinese calendar and astrology modules | No lunisolar-calendar conversion, historical Chinese calendar rules, Ganzhi, BaZi or Ziwei. These domain-specific modules are intentionally outside RustEph's scope; astronomical new moons and longitude crossings remain available. |
| Automatic routing and fallback | No general priority-based cross-source fallback or automatic directory discovery. Register and select the required data explicitly. |
| Custom model callbacks | Custom orbits (position and velocity), house cusp functions, named tidal accelerations and reference-epoch ayanamshas are supported. No general C++-style callback registry for arbitrary ayanamsha, precession, nutation, ΔT/TDB, refraction, frame routes, aberration or heliacal profiles. Eclipse shadow and radius choices use built-in presets rather than registered custom models. An acceleration request for a custom orbit returns an error. |
| Numerical source families | The direct file constructors expose DE441 and DE442 as declared JPL releases. Unlike Taiyin's broader named-product registry, RustEph does not automatically recognize historical DE versions from file names. |
| Data distribution and UTC | Taiyin distributes compact DE442 data, stellar and selected small-body catalogs, and built-in leap-second/EOP data. RustEph supplies the built-in series but requires the caller to provide these external files. |
| Language and Web integration | A Rust library rather than a stable C ABI, Python/Dart/JavaScript binding or ready-to-use browser WASM backend. The optional satellite feature is a build-size choice, not a Web loader. |

These are scope and interface differences, not a claim that every calculation
is bit-identical or faster than Taiyin C++. The numerical implementation
is checked against Taiyin using the same ephemeris files and model selections;
see [Verification](#verification) and
[Semi-analytic accuracy](#semi-analytic-accuracy) for the available comparisons.

## Choose an ephemeris source

| Source | Use it when | How to open it |
| --- | --- | --- |
| [Built-in semi-analytical](#built-in-semi-analytical-source) | You want to start without data files and the compact model's [accuracy](#semi-analytic-accuracy) is enough. | `register_semi_analytic("builtin")`, then `Ephemeris::from_source("builtin")` |
| [JPL SPK (.bsp)](#loading-spk-bsp) | You want to evaluate the original JPL kernel, or already have a compatible SPK with the coverage you need. | `Ephemeris::load_spk(path, release)` |
| [Taiyin OPM2](#loading-opm2-instead-of-spk) | You want a smaller numerical dataset than the original BSP and accept the compression error. | `Ephemeris::load_opm2(path, release)` or `load_opm2_parts`; native builds also accept `.opm2.gz` |

JPL kernels, OPM2 bundles, and star catalogs are not shipped with the crate.
Choose `JplRelease::De441` or `JplRelease::De442` to match the numerical
dataset you supply. Missing coverage or targets are errors, not a request to
try another source.

### Build without the satellite tables

The default `analytic-satellites` feature adds 12 compact satellite models and
four physical-planet center corrections. If you only need the main bodies,
disable the feature in your app's `Cargo.toml`:

```toml
[dependencies]
rust-eph = { path = "../rust-eph", default-features = false }
```

When building RustEph itself, use `cargo build --release --no-default-features`.
The [built-in planetary barycenters and Earth's Moon](#built-in-semi-analytical-source)
still work, and you can still read satellite states from a covering SPK or OPM2
file. The quick-start example works in both builds.

See the [0.1.0 changelog](../CHANGELOG.md) for a release summary and [License](#license)
for source and coefficient attributions.

## Loading SPK (BSP)

For a single BSP file and a geometric position:

```rust
use rust_eph::{body_id, Ephemeris, JplRelease};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut eph = Ephemeris::load_spk("de441.bsp", JplRelease::De441)?;
    // Mars system barycenter (4) relative to Earth (399), at J2000 TDB.
    let mars = eph.state(body_id::MARS_BARYCENTER, body_id::EARTH, 0.0)?;
    println!("{:?} km; {:?} km/s", mars.position_km, mars.velocity_km_s);
    Ok(())
}
```

Or from the shell:

```sh
cargo run --release --example state -- /path/to/de441.bsp 4 399 0
```

- Inputs: NAIF target and reference-center IDs, and `f64` TDB seconds past
  J2000. Outputs: geometric Cartesian state, SPK J2000 frame, km and km/s.
  `state()` remains geometric; use the apparent entry points below for corrections.
- `load_spk_parts([...], JplRelease::De441)` accepts parts of the same declared
  solution. Overlapping segments have deterministic SPK ordering: last file,
  then last matching segment. Missing coverage, missing target, and read
  failures are errors. There is no directory scan, automatic fallback, or
  substitution of a system barycenter for a physical center.
- Supports IEEE DAF/SPK Types 2, 3, 20, and 21 in frame 1. Type 2 differentiates
  its position series; Type 3 reads its own velocity series; Type 20 integrates
  its scaled velocity from the position at each record's midpoint. Type 21
  evaluates extended modified difference arrays and uses the first record
  whose end epoch equals or exceeds the requested epoch.
  File offsets are 64 bit; the loader
  reads segment metadata, then individual polynomial records as needed.
  Each opened file reuses up to 16 recently loaded coefficient records.
  Leave SPK files unchanged while they are open.
  Choose `JplRelease::De441` or `JplRelease::De442` explicitly; the solution is
  not inferred from a filename or verified by the generic SPK header. Do not
  mix different solutions as parts.

Use `rust_eph::body_id` for Taiyin-compatible names for common bodies. A
center such as `body_id::MARS` (499) is distinct from `MARS_BARYCENTER` (4).
The constants do not promise that a loaded file covers the body, and the
APIs still accept raw `i32` IDs for other bodies.

Rust code normally selects a model by enum variant, for example
`PrecessionModel::Iau2006`. When exchanging settings with Taiyin C++, use
`PrecessionModel::Iau2006.taiyin_id()` or `PrecessionModel::from_taiyin_id(id)`.
The same conversions cover nutation, apparent frames, houses, built-in
ayanamsha presets, and heliacal visibility profiles. Refraction and heliacal
extinction expose their model IDs separately from the caller-supplied input
parameters. Unsupported IDs are not aliases for default models.

`JplRelease::De441` and `JplRelease::De442` remain explicit solution presets;
`de_number()` returns 441 or 442. Those release numbers are neither OPM2
header codes nor the user-chosen names passed to `from_source()`.

The optional SPK conformance test compares against CSPICE (via Python
SpiceyPy) using Type 3/20 files written by CSPICE and a Horizons Chiron
Type 21 BSP. The reader itself has no SPICE dependency.

```sh
SPK_TYPE21_BSP=/path/to/chiron.bsp cargo test --release --test explicit_spk \
    spk_types_3_20_21_match_cspice -- --ignored --nocapture
```

To include Taiyin's direct and compiled SPK readers in that same check,
build this helper and set `SPK_TYPES_TAIYIN_ORACLE` before running the test:

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" tests/spk_types_taiyin_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -o /tmp/spk-types-taiyin
export SPK_TYPES_TAIYIN_ORACLE=/tmp/spk-types-taiyin
```

## Loading OPM2 instead of SPK

```rust
use rust_eph::{Ephemeris, JplRelease, JulianDate};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut eph = Ephemeris::load_opm2_parts(
        ["neptune.opm2", "emb.opm2", "moon.opm2"],
        JplRelease::De442, // Taiyin's DE442 OPM2 bundle
    )?;
    let tdb = JulianDate::from_parts(2_451_545, 0.0)?;
    let neptune = eph.state_tdb_jd(8, 399, tdb)?;
    println!("{:?} km; {:?} km/s", neptune.position_km, neptune.velocity_km_s);
    Ok(())
}
```

The example is geometric; supply `sun.opm2` as well for the apparent-position
pipeline. A single file can be opened with `load_opm2`, for instance to get
Neptune's barycenter relative to the SSB without the Earth/Moon files.
`state` also accepts TDB seconds past J2000, with either source.

This reader supports uncompressed OPM2 container version 1, including the raw
Chebyshev, shared-shape and lunar coefficient-reference models. Only the
selected coefficients are unpacked, in a bounded per-instance segment cache.
The selected solution must match every explicitly listed legacy file's source ID:
`De441` accepts the original legacy ID 0 and ID 1, while `De442` accepts ID 2.
Unknown IDs and mixed DE441/DE442 parts are rejected. The last supplied
covering file wins for overlapping data from the same solution.
There is no directory discovery, SPK fallback or automatic physical-center
substitution. Earth is reconstructed from the supplied EMB and geocentric Moon
when a direct Earth entry is absent, as in the Taiyin major-body OPM2 products.
On native builds, `Ephemeris::load_opm2`, `load_opm2_parts` and named OPM2
mounts also accept a `.opm2.gz` path. An indexed package can list that path
explicitly in `index.opc`; name-based unindexed lookup still looks for
`.opm2`. A gzip file is decoded into an owned buffer once per file open
(up to 256 MiB uncompressed per file). Plain OPM2 still uses its existing
read or mmap path. For larger files, decompress to disk first and open the
plain OPM2. This does not add a WebAssembly loader.

### Quick start: one source for planets, stars, and eclipses

Point the [observing example](../examples/observing.rs) at a DE442 OPM2 bundle
and Taiyin's TSC1 lite catalog (`stars-bright-v5.tsc1`):

```sh
cargo run --release --example observing -- /path/to/de442-full /path/to/stars-bright-v5.tsc1
```

It mounts the bundle and catalog under the same source ID, prints apparent
RA/Dec for the Mars system barycenter and Spica, and searches a 30-day window
for a global solar eclipse. The TT start date is fixed, so the example
doesn't depend on your system clock or EOP files. Pass an optional TKC1
catalog containing Ceres as the third argument.

## Built-in semi-analytical source

Use this source for heliocentric geometric or geocentric apparent positions
and velocities without downloading an ephemeris file:

```rust
use rust_eph::{body_id, register_semi_analytic, ApparentCorrections, ApparentFrame, Ephemeris, JulianDate};

register_semi_analytic("planets")?;
let mut eph = Ephemeris::from_source("planets")?;
let tdb = JulianDate::from_parts(2_451_545, 0.0)?;
let mars = eph.state_tdb_jd(body_id::MARS_BARYCENTER, body_id::SUN, tdb)?;
println!("{:?} km; {:?} km/s", mars.position_km, mars.velocity_km_s);
let tt = JulianDate::from_parts(2_451_545, 0.0)?;
let apparent = eph.apparent_kinematics_tt(
    body_id::MARS_BARYCENTER, tt, ApparentFrame::TrueEclipticOfDate,
    ApparentCorrections::default(),
)?;
println!("{:?} km; {:?} km/s", apparent.position_km, apparent.velocity_km_s);
# Ok::<(), rust_eph::Error>(())
```

This source provides the nine planetary **system barycenters** relative to
the Sun, including the Earth–Moon barycenter (`body_id::EMB`, 3) and the
Pluto system barycenter (`body_id::PLUTO_BARYCENTER`, 9). It also provides
physical Earth/Sun, Moon/Earth, and Sun/SSB, all in ICRF/J2000 axes. Inclusive
JD TDB coverage is −470455 to 5373545 (approximately −6000 to +10000).
Requests outside coverage fail. Earth/Sun uses the finished Earth series; it does not
reconstruct the geocenter from a separate lunar state at runtime.

Sun/SSB uses Taiyin's mass-weighted planetary-system sum with its compact
interior, long-range exterior, and ten-year C² joins. EMB combines Taiyin's
Earth and Moon states by mass. The Pluto system uses the existing composite
series, with its high-precision interior spanning approximately 1600–2200.
The apparent-place pipeline uses the resulting states for light time, solar
deflection and aberration; reception and all required emission epochs must be covered.
Each `Ephemeris` keeps four recent exact TDB entries for the built-in Sun/SSB
state. This cache is separate from file selection and the SPK/OPM2 caches.
Calculation methods require exclusive access (`&mut self`); use one
instance per concurrent worker.

The Moon uses Taiyin's folded, DE441-calibrated lunar series, not the
original ELP tables or their reference code.
Mount non-overlapping supplemental data under the same ID if needed; use a
separate source ID for a complete JPL solution. Simultaneous routes for
the same target are ambiguous, not an implicit fallback. Registering a
new group selects the DE441 historical tidal preset; existing groups keep
their configured preset.

#### Built-in satellites and physical planet centers

The default `analytic-satellites` Cargo feature adds Taiyin's 12 compact
satellite orbits and four physical-center corrections to the same named
source. Query them by `body_id` with `state_tdb_jd` as usual. For example,
`state_tdb_jd(body_id::CHARON, body_id::PLUTO, tdb)` returns Charon relative
to the physical center (999); `state_tdb_jd(body_id::PLUTO, body_id::PLUTO_BARYCENTER, tdb)`
returns that center relative to the system barycenter (9).

| System | Built-in satellites | Model |
| --- | --- | --- |
| Mars | Phobos, Deimos | MAR099 residual fits |
| Jupiter | Io, Europa, Ganymede, Callisto | Compact L1.2 |
| Neptune | Triton | NEP098 residual fit |
| Pluto | Charon, Nix, Hydra, Kerberos, Styx | PLU060 residual and Poisson fits |

Each satellite keeps its original C++ model interval. A physical-center
correction requires the intersection of its satellites' intervals. The
Jupiter and Neptune corrections only include the moons listed above. An
out-of-range request errors; it does not substitute a system barycenter or
switch sources. These compact models are not substitutes for precision
satellite SPKs.

See [Build without the satellite tables](#build-without-the-satellite-tables)
to omit these models. The opt-out only controls what is compiled in; it
does not select a source or provide a browser loader.

To reproduce satellite parity against a locally built Taiyin:

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" tests/satellite_analytic_oracle.cpp \
  "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -o /tmp/rusteph-satellite-oracle
RUSTEPH_SATELLITE_ANALYTIC_ORACLE=/tmp/rusteph-satellite-oracle \
  cargo test --release --lib same_taiyin_satellites_and_primary_corrections -- --ignored --nocapture
```

#### Semi-analytic accuracy

These are heliocentric geometric errors versus the original DE441 BSP,
sampled at 401 epochs over 1600–2200 and 1,201 over the full range. They
are RMS values, not worst-case bounds or apparent-position errors.

| Target | 1600–2200 (km / arcsec) | Full coverage (km / arcsec) |
| --- | ---: | ---: |
| Mercury | 6.05 / 0.0216 | 25.37 / 0.0891 |
| Venus | 10.49 / 0.0193 | 94.99 / 0.1797 |
| Earth (physical center) | 15.40 / 0.0212 | 97.67 / 0.1335 |
| Earth–Moon barycenter | 15.40 / 0.0212 | 97.67 / 0.1335 |
| Mars | 40.55 / 0.0364 | 398.53 / 0.3585 |
| Jupiter | 79.80 / 0.0209 | 773.38 / 0.2005 |
| Saturn | 91.68 / 0.0132 | 2383.72 / 0.3150 |
| Uranus | 373.02 / 0.0254 | 14431.59 / 1.0142 |
| Neptune | 793.72 / 0.0347 | 6114.83 / 0.2592 |
| Pluto system barycenter | 743.93 / 0.0189 | 791411.77 / 25.5634 |

The following RMS errors use **geocentric apparent** positions and velocities
in the true ecliptic of date, against the same pipeline using the DE441 BSP.
The grids contain 401 modern and 2,401 full-range stratified epochs per body.
Here velocity means the Cartesian vector difference in the stated axes.

| Target | 1600–2200 (arcsec / m/s) | Full coverage (arcsec / m/s) |
| --- | ---: | ---: |
| Sun | 0.01950 / 0.00788 | 0.13691 / 0.06813 |
| Mercury | 0.02283 / 0.01555 | 0.14622 / 0.09175 |
| Venus | 0.03718 / 0.01025 | 0.23445 / 0.08457 |
| Mars | 0.05626 / 0.01222 | 0.46766 / 0.09727 |
| Jupiter | 0.02170 / 0.00968 | 0.20641 / 0.07563 |
| Saturn | 0.01340 / 0.00989 | 0.32322 / 0.08904 |
| Uranus | 0.02519 / 0.01979 | 1.00473 / 0.15293 |
| Neptune | 0.03406 / 0.06290 | 0.25517 / 0.12525 |
| Moon | 0.12997 / 0.00156 | 1.20608 / 0.00614 |

These are agreement with DE441, not observational accuracy. Use an explicit
SPK or OPM2 source when the compact series are not precise enough.

## Shared named ephemeris sources

Register paths once, then construct independent calculation instances:

```rust
use rust_eph::{load_with_options, Ephemeris, FileType, LoadOptions};

let files = LoadOptions { id: Some("opm2_de442") };
load_with_options("/data/de442-full", FileType::Opm2, files)?;
load_with_options("/data/asteroids/eros.bsp", FileType::Spk, files)?;
load_with_options("/data/stars-bright-v5.tsc1", FileType::Tsc1, files)?;
let mut eph = Ephemeris::from_source("opm2_de442")?;
let spica = eph.star("角宿一")?;
# Ok::<(), rust_eph::Error>(())
```

`load(path, format)` uses `opm2`, `spk`, or `tsc1` as its group ID. Use
`load_with_options` to give mounts a common name, or to keep editions under
separate names. A live instance uses a snapshot. `set_default(id)` selects the
latest snapshot without changing this instance's orientation, UTC settings
or tidal override, or discarding cached file segments.
`state_from(id, target, center, tdb)` selects a group just for a geometric TDB
query, without changing the default.

Use `Ephemeris::new` only if you want to set multiple options at construction:

```rust
use rust_eph::{Ephemeris, EphemerisOptions, NutationModel, PrecessionModel};

let mut eph = Ephemeris::new("opm2_de442", EphemerisOptions {
    precession_model: PrecessionModel::Iau2006,
    nutation_model: NutationModel::Iau2000A,
    ..EphemerisOptions::default()
})?;
# Ok::<(), rust_eph::Error>(())
```

The historical ΔT default belongs to a source group, not an individual
mount. `set_source_tidal_acceleration(id, "de441")` assigns that group's
default. Already-open instances keep their existing source snapshot until
they reselect it with `set_default`. To override the current instance only:

```rust
use rust_eph::{register_tidal_acceleration, Ephemeris};

let mut eph = Ephemeris::from_source("opm2_de442")?; // already registered
eph.set_tidal_acceleration("de431")?;
register_tidal_acceleration("my_tide", -25.88)?;  // register once
eph.set_tidal_acceleration("my_tide")?;
eph.set_default("spk_de441")?;                    // the override is still active
eph.reset_tidal_acceleration();                   // follow the current source
# Ok::<(), rust_eph::Error>(())
```

Built-in presets use the same reference values as Taiyin, in arcseconds per
Julian century squared:

| Preset | Reference acceleration |
| --- | ---: |
| `de200` | −23.8946 |
| `de245` | −25.625 |
| `de403`, `de404` | −25.580 |
| `de405`, `de406` | −25.826 |
| `de421`, `de422` | −25.85 |
| `de430` | −25.82 |
| `de431` | −25.80 |
| `de441` | −25.936 |
| `unadjusted`, `de442` (compatibility alias) | No correction |

These names select a time convention only. They do not infer a file's
release, add reader support for earlier DE releases, or change planetary
or lunar coefficients. An unconfigured named group still uses the
unadjusted baseline. Explicit DE441 and DE442 file constructors retain their
previous defaults. Presets are resolved during configuration; queries do
not consult the registry. None of these settings changes values from 1953
onward or affects precise EOP conversion.

- **OPM2 directories:** if `index.opc` exists, it is read as an OPM2 descriptor
  index, with no directory scan. The indexed Taiyin asteroid bundles can
  be mounted at their package root alongside a major-body mount in the same
  group. Look up an asteroid by its NAIF ID, e.g. `2_000_001` for Ceres.
  The index only describes the existing coefficients and coverage; it does not
  add coverage or change the group's time model. Otherwise, use `sun/full.opm2` for an
  unsharded target (or the current `sun.opm2` layout). For a sharded target
  use `sun/<bucket>.opm2`, where the signed bucket is
  `floor(TDB Julian day / 219150)`. Real file coverage wins at cuts;
  only the two neighboring names are checked if the nominal file does not
  cover the epoch. Other targets use their decimal NAIF ID as the directory
  name. A separately mounted OPM2 file can have any file name.
- **SPK directories:** lookup opens `<NAIF target ID>.bsp` directly. A
  multi-target kernel such as `de441.bsp` can instead be mounted as a file;
  it doesn't need one copy per target.
- **TSC1 / TSF1:** each group may mount one shared catalog. `eph.star(name)`
  returns astrometry without querying the group's orbit files; use
  `star_apparent_tt` for the apparent place using the same group's Sun and Earth.
  TSF1 is a text catalog parsed once at load time; TSC1 also supports mapping.
- **Resolution:** mounts may supply different targets or disjoint coverage.
  If multiple mounts cover the same target at the requested epoch, the
  named-source query reports an ambiguity. Keep competing DE releases in
  separate groups. Connecting the target and observer can use legs from
  different formats within a group, but evaluation errors are not retried.
- **Native mapping:** use `unsafe { load_mapped(path, format, options) }`
  for files guaranteed immutable while any mount or instance may read them.
  Mappings are shared in the process; per-instance caches retain decoded
  SPK records and OPM2 coefficient segments. Safe loading instead uses file
  I/O. Neither entry point decompresses a directory on registration.

For a custom orbit, call
`register_orbit(id, target, center, (start_tdb, end_tdb), position, velocity)`.
Both callbacks are required, in J2000 equatorial axes, with km and km/s
outputs. `position_tdb_jd` only calls the position callback; state queries
also call velocity. If desired, explicitly use
`central_difference(tdb, step_seconds, position)` inside your velocity
callback. The library never runs this as a fallback. An acceleration
request on a selected custom orbit returns an error.

Run `cargo run --example custom_orbit` for a file-free demo that registers
two named Rust functions, without closures.

## Small bodies from a TKC1 catalog

```rust
use rust_eph::{JulianDate, SmallBodyCatalog};

let catalog = SmallBodyCatalog::load_tkc1("sbdb-tier0-core.tkc1")?;
let ceres = catalog.find("(1) Ceres")?; // or catalog.get(2_000_001)?
let tdb = JulianDate::from_parts(2_460_000, 0.5)?;
let state = ceres.state_tdb_jd(tdb)?;
println!("relative to {}: {:?} km", ceres.center_id(), state.position_km);
```

Opening a standalone `SmallBodyCatalog` does not modify any `Ephemeris`.
Alternatively, mount the whole catalog once with
`load_with_options(path, FileType::Tkc1, LoadOptions { id: Some("chart") })`
in the same source group as the chosen ephemeris. Then the normal state and
apparent-position methods can select a catalog target by ID. If two mounts
provide the same covering route, resolution reports ambiguity. The Taiyin
repository provides JPL small-body catalogs under `data/kepler/sbdb/`.

`find()` and `get()` borrow a record from the catalog. Keep that record around
if you will query it at multiple epochs; there is no separate per-object cache.
For an immutable file, `unsafe { SmallBodyCatalog::load_tkc1_mapped(path) }`
shares one read-only mapping across open catalogs in the process. The safe
`load_tkc1()` reads into its own buffer instead.

The results are geometric, in ICRF/J2000 equatorial axes, relative to the
record's center (the Sun for the bundled Taiyin catalogs). This propagates
elliptic osculating elements with the same two-body model as Taiyin; it does
not include perturbations, light time or aberration. `state_tdb_jd` returns
km and km/s, and `state_with_acceleration_tdb_jd` also returns km/s². The
Taiyin target ID returned by `target_id()` can differ from `sbdb_spkid()`.
`coverage_tdb()` returns optional start and end dates; `None` denotes an
unbounded endpoint and does not imply that the source for the orbit's center
or the observer covers that date.

For an apparent place, pass the catalog object to
`eph.small_body_apparent_tt(ceres, tt, ApparentFrame::TrueEquatorOfDate)`.
`small_body_apparent_ut1` uses the instance's UT1-to-TT policy;
`small_body_topocentric_at` and `small_body_horizontal_at` take an explicit
UT1/TT pair and an observer. None of these APIs applies atmospheric refraction.
They use the instance's Earth and Sun states and evaluate both the object
and its orbit center at the retarded epoch. The TKC1 orbit is still a
two-body model: apparent corrections do not make it equivalent to a numerical
SPK integration. Missing coverage at reception or during the light-time
iteration is an error, never a reason to switch the object's source.

To reproduce the comparison against the C++ implementation with Taiyin's own
catalogs and a built static library:

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" tests/tkc1_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -o /tmp/rust-eph-tkc1-oracle
TKC1_CATALOG_DIR="$TAIYIN_SRC/data/kepler/sbdb" TKC1_TAIYIN_ORACLE=/tmp/rust-eph-tkc1-oracle \
    cargo test --release --test tkc1 bundled_tkc1_catalogs_match_taiyin -- --ignored --nocapture
```

To compare apparent places on the same catalog and DE442 OPM2 data:

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" tests/tkc1_apparent_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -o /tmp/rust-eph-tkc1-apparent
DE442_OPM2_BUNDLE="$TAIYIN_SRC/data/ephemerides/opm2/major-bodies/de442-full" \
    TKC1_CATALOG_DIR="$TAIYIN_SRC/data/kepler/sbdb" TKC1_APPARENT_ORACLE=/tmp/rust-eph-tkc1-apparent \
    cargo test --release --test tkc1 tkc1_apparent_places_match -- --ignored --nocapture
```

### Single-object TKE1 text files

Use `KeplerFile::load_tke1(path)` to query an orbit directly (or
`KeplerFile::from_tke1(text)` for an in-memory file). The state is relative to
the file's center in ICRF/J2000 equatorial axes;
`state_with_acceleration_tdb_jd` also returns analytic acceleration.
To use the orbit in geocentric or apparent calculations, mount it explicitly
with `load_with_options(path, FileType::Tke1, LoadOptions { id: Some("my-source") })`
under the ID of a source that supplies the required center and observer states.
TKE1 does not implicitly discover files, replace an existing mount, or supply
an alternate orbit outside its declared coverage.

The [Hamburg hypothetical-planet example](../examples/hamburg_neely/README.md)
provides one optional TKC1 catalog for all eight Neely orbits. They represent
astrological constructs and are never mounted automatically.

## TT, UT1 and geocentric apparent position

```rust
use rust_eph::{ApparentFrame, Ephemeris, JplRelease, JulianDate};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut eph = Ephemeris::load_spk("de441.bsp", JplRelease::De441)?;
    let ut1 = JulianDate::from_parts(2_451_545, 0.0)?;
    let tt = eph.ut1_to_tt(ut1)?;
    let moon = eph.apparent_tt(301, tt)?; // or eph.apparent_ut1(301, ut1)?
    println!("RA = {} rad, Dec = {} rad", moon.right_ascension_rad, moon.declination_rad);
    let ecliptic = eph.apparent_ut1_in_frame(301, ut1, ApparentFrame::TrueEclipticOfDate)?;
    println!("Longitude = {} rad, latitude = {} rad", ecliptic.longitude_rad, ecliptic.latitude_rad);
    Ok(())
}
```

- `apparent_tt` applies iterative light time, Sun-only point-mass deflection
  (using a finite near-alignment denominator limit) and relativistic annual
  aberration. `apparent_tt` and `apparent_ut1` still return **geocentric ICRF**
  coordinates. Add `_in_frame` and select `TrueEquatorOfDate` for RA/Dec in the
  true equatorial frame, or `TrueEclipticOfDate` for ecliptic longitude/latitude
  from the true equinox. All angular outputs are radians.
- By default the of-date frames use Vondrák 2011 precession (with the 2012
  correction) and IAU 2000B nutation. The selected Earth orientation model is
  evaluated at reception TT, not at the light-time-shifted emission TDB.
  Both frame rotations are reused at the same TT within one instance.
  The position calls do not compute rates. The default is still the short
  periodic TT/TDB model and solar deflection only, with no Shapiro delay or
  atmospheric refraction.
- `delta_t_seconds(ut1)` estimates TT−UT1. The DE441 preset adjusts the
  ancient parabola from −26.0 and the historical spline from −25.82 to
  −25.936 arcsec/century². The two adjusted pieces join smoothly at the
  ends of the −820 to −720 bridge; a short bridge from 1950 joins the
  unchanged annual values at 1953. DE442 uses Taiyin's unadjusted baseline,
  without assuming a separate DE442 tidal constant. Neither preset changes
  values from 1953 onward or the BSP's Moon position. The UT1 path uses this
  model, not UTC or EOP.
- `ut1_to_tt` and `tt_to_ut1` use split Julian dates; use `from_parts` when
  fractional precision matters. The inverse may return an error at tiny jumps
  in the rounded historical spline. No alternate model is selected if a
  conversion fails, or if the reception or emission epoch is outside the BSP.

### Output frames and velocities

`ApparentFrame` supports ICRF, true equator/ecliptic of date, mean
equator/ecliptic of date, J2000 mean equator/ecliptic, and CIRS. The
position selector also works for stars, sites, and TKC1 targets. In mean
frames, the selected precession model supplies the mean equator and
obliquity; changing nutation does not change the axes. J2000 frames
evaluate that model at J2000 TT, not at the reception date. CIRS uses
the selected pole and CIO without an observed dX/dY correction.

```rust
use rust_eph::ApparentFrame;

let frame = ApparentFrame::MeanEclipticOfDate;
let moon = eph.apparent_tt_in_frame(301, tt, frame)?;
let state = eph.apparent_state_in_frame_tt(301, tt, frame)?; // km and km/s
let rotation = eph.apparent_frame_matrix_tt(tt, frame); // ICRF to frame, row-major
```

Changing axes does not change the physical corrections. The native
Cartesian velocity includes the motion of date-dependent axes; the
fixed ICRF and J2000 frames add no frame-rotation velocity. Use
`apparent_state_from_body_tt_in_frame_with_corrections` to specify a body
observer or non-default relativistic corrections. The matrix-only API
does not evaluate a planetary ephemeris.

### Optional time and apparent-position corrections

```rust
use rust_eph::{ApparentCorrections, ApparentFrame, DeflectionModel, Deflector, TdbModel};

eph.set_tdb_model(TdbModel::SofaFull); // full geocentric Fairhead series
let tdb = rust_eph::tt_to_tdb(tt, TdbModel::SofaFull)?;
let recovered_tt = rust_eph::tdb_to_tt(tdb, TdbModel::SofaFull)?;

let deflectors = [
    Deflector::SUN,
    Deflector {
        body_id: 5, // Jupiter barycenter, as represented in the major-body bundle
        schwarzschild_radius_km: 0.002819,
        deflection_limit: 1e-9,
    },
];
let corrections = ApparentCorrections {
    deflectors: &deflectors, shapiro_delay: true, ..Default::default()
};
let moon = eph.apparent_tt_with_corrections(301, tt, ApparentFrame::TrueEquatorOfDate, corrections)?;
let moon_icrf = eph.apparent_state_tt_with_corrections(301, tt, corrections)?; // km and km/s
let (moon_ecliptic, longitude_rate) =
    eph.apparent_ecliptic_tt_with_longitude_rate_and_corrections(301, tt, corrections)?;
```

`SofaFull` is the full geocentric series, not a numerical time ephemeris or
a site-dependent TT/TDB model. The instance setting also applies to
TT-to-TDB conversion inside queries. The deflector list is per call, is
applied in order, and requires coverage for each active body; no model is
substituted on failure. For Earth-center or other body-center observers,
the explicit speed calls also propagate the analytic light-time, deflection
and aberration derivatives. The ecliptic rate is in radians per day and uses
the same moving-frame matrix derivative as the existing rate API. Use
`observed_motion_at` or `observed_motion_utc` for a site. The default rate
and event-search APIs retain their original algorithms and corrections.

Use `PositionOptions` for Taiyin's geometric, astrometric, and apparent
position choices. `Geometric` has no light time; `Astrometric` has light
time but no Shapiro delay, aberration, or deflection. `Apparent` independently
selects aberration and deflection, with Shapiro delay controlled by
`corrections.shapiro_delay`. The output axes remain a separate choice.

```rust
use rust_eph::{ApparentFrame, PositionMode, PositionOptions};

let opts = PositionOptions { mode: PositionMode::Astrometric, ..Default::default() };
let state = eph.state_tt_with_position_options(301, tt, ApparentFrame::Icrf, opts)?;
let ra_rate = state.spherical()?.longitude_rad_per_day;
```

Use `position_tt_with_options` for position only. The explicit site variants
use Taiyin's simple WGS84 observer, without observed polar motion; as with
Taiyin's native planetary `TRUEPOS` flag, geometric mode omits the site offset.

For multiple geocentric targets at the same instant, use
`positions_tt_with_options` or `states_tt_with_position_options` (also
`_ut1`, `_utc`, or explicit `_tdb` with a separate frame TT). The batch computes the
common time once and preserves the order and duplicates of its inputs. Each
row is a `Result`; a missing target does not stop the remaining rows. The
state batch also shares the output rotation and its derivative while still
solving each light time independently.
The UTC methods return a `UtcConversion` with ordered rows and the source of
the time conversion (EOP or an explicitly allowed estimate), including for
fixed-star batches.

Use `position_tt_allow_barycenter_approximation` or
`state_tt_allow_barycenter_approximation` (also in UT1) to allow a missing or
out-of-coverage physical Mars through Pluto to use its system barycenter.
The return value records which NAIF target was evaluated and whether the
approximation was used. Data stays in the selected source, ambiguity and
numerical errors still fail, and the ordinary position methods are strict.

Opt in to Taiyin's solar-disc deflection with
`corrections.with_deflection_model(DeflectionModel::SolarDisk)`. The
default `Erfa` model remains point-mass. Solar-disc deflection uses the
same 696,000 km optical-model radius and enclosed-mass prescription as
Taiyin C++; it does not change the Sun's disc radius in visibility or
eclipse calculations, and does not switch Shapiro delay on. Deflectors
with other Schwarzschild radii still use point-mass deflection. The
model affects the computed ray only; it does not decide whether a
source is visible through the Sun.

For Cartesian acceleration (km/s²), use
`eph.apparent_kinematics_tt(301, tt, frame, corrections)?`,
`apparent_kinematics_from_body_tt`, or `topocentric_kinematics_at` with
explicit UT1 and TT. Light time and optional Shapiro delay are
differentiated analytically. As in Taiyin C++, the deflection and
aberration second derivatives use the local constant-acceleration
stencil at ±8.64 s. It does not sample the ephemeris at those two offsets.
Moving axes also include both matrix derivatives. Missing accelerations
are errors, not a request to estimate a custom orbit's derivatives.

For global eclipses, opt in to the same corrections per call:

```rust
use rust_eph::{EclipseSearchDirection, SolarEclipseFilter};

let next_solar = eph.search_solar_eclipse_tt_with_corrections(
    start_tt, end_tt, EclipseSearchDirection::Next, SolarEclipseFilter::default(), corrections,
)?;
let lunar = eph.solve_lunar_eclipse_at_tt_with_corrections(near_tt, corrections)?;
```

Both events have TT and UT1 search and single-lunation methods with
`_with_corrections`. As in Taiyin C++, the solar search interpolates only
the optical deltas and the output matrix between three-hour samples;
geometric positions are still evaluated at every trial epoch. The lunar
search uses direct apparent-position samples. Candidate selection, lunar
contact fitting and root solvers are unchanged. This option does not change
lunar or solar radii. Missing required ephemeris coverage is an error;
there is no retry with fewer corrections.

For an identified solar eclipse, use
`solve_local_solar_eclipse_tt_with_corrections(near_tt, site, corrections)`
or the UT1 equivalent. For a date range, use
`search_next_local_solar_eclipse_tt_with_corrections(start_tt, end_tt, site, visibility, corrections)`
(also available in UT1). The seed stages use geocentric rays; maximum,
contacts, and unrefracted upper-limb horizon crossings use the station's
barycentric reception state. For circular-limb contacts the local solver
uses a correction window centered on the refined maximum to seed the
contacts before solving with exact station rays. With explicit optics it uses the precise
horizon solver. The instantaneous solar circumstances, boundary, and
shadow queries, sampled path and closed map all offer TT and UT1
`_with_corrections` variants.

Use `search_next_local_lunar_eclipse_ut1_with_corrections` (or the TT
equivalent) to apply the same optics to the global event and the local
Moon directions and horizon crossings. The
`local_lunar_eclipse_visibility_ut1_with_corrections` projection takes
an already-solved event and leaves its contact times unchanged.

For lunar occultations, use `search_lunar_star_occultation_ut1_with_corrections` or
`search_lunar_body_occultation_ut1_with_corrections` with the default
apparent place in the search options. Pass `None` for a geocentric search
or `Some(site)` for a local search. A catalog star receives the configured
deflection but no extra light-time or Shapiro term. The star and planet
`*_occultation_visibility_ut1_with_corrections` queries use those optics for
horizontal directions and visible/dark windows without changing contact times.
The `*_occultation_where_ut1_with_corrections` and
`*_occultation_ground_track_ut1_with_corrections` methods also apply the
optics to the center line and both limits. Call `visible_region_polygon()`
on the track to stitch those same limits; the footprint remains circular
as in Taiyin C++.

To combine TLL1 and explicit optics, pass the same model selection to the
`_with_models` eclipse or occultation solvers. Both choices are per-call:

```rust
use rust_eph::{EclipseModels, LunarLimbModel};

let limb = LunarLimbModel::load_tll1("kaguya_lalt_16ppd.tll1")?;
let models = EclipseModels::with_limb_and_corrections(&limb, corrections)?;
let result = eph.solve_local_solar_eclipse_tt_with_models(near_tt, site, models)?;
```

TLL1 occultations search neighboring peaks of the modeled limb separately
when lunar position angle changes rapidly. On a continuous OPM2 window the
search may shortlist peaks with interpolated smooth geometry, checked at
withheld epochs. The terrain grid is not fitted. Finalists and contacts use
exact ephemeris samples. If the shortlist cannot be verified, the full scan
uses the same source and models.

The external acceleration regression can be reproduced with a built
Taiyin C++ static library and the DE441 OPM2 shard:

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" -I "$TAIYIN_SRC/src" \
    tests/apparent_acceleration_oracle.cpp "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -o /tmp/rusteph-acceleration
APPARENT_ACCELERATION_ORACLE=/tmp/rusteph-acceleration DE441_OPM2_SHARD=/path/to/de441-opm2 \
    cargo test --release --test apparent_acceleration -- --include-ignored --nocapture
```

For direct horizontal positions, use
`eph.horizontal_at_with_refraction(target, ut1, tt, site, model)?` or call
`.with_refraction(model)?` on an unrefracted `HorizontalPosition` (including
fixed stars and TKC1 targets). This changes altitude only. Do not apply it a
second time to the same result. Existing rise/set functions have their own
refraction option.

### Apparent positions from another body

```rust
use rust_eph::body_id::{MARS_BARYCENTER, VENUS_BARYCENTER};

let venus = eph.apparent_from_body_tt(VENUS_BARYCENTER, MARS_BARYCENTER, tt, ApparentFrame::Icrf)?;
```

`apparent_from_body_tt` uses the observer's position and velocity at
reception and the target's position at the iterated emission epoch. The
observer is an exact NAIF ID: `4` requires the Mars system barycenter,
while `499` requires the physical center. If the requested data is missing,
no substitute is used. Observer `399` gives the same result as
`apparent_tt_in_frame`. `apparent_from_body_ut1` accepts Earth UT1 and
converts it using the ephemeris's time model.

The of-date frames still refer to the Earth's equator and ecliptic; there is
no planet-fixed horizon model. The current solar-deflection and aberration
model does not support an observer at the Sun's center (`10`).

Use `apparent_longitude_rate_from_body_tt(target, observer, tt)` (or its
`_ut1` variant) for the true-ecliptic longitude rate, in radians per TT day.
`apparent_ecliptic_from_body_tt_with_longitude_rate` returns both the place
and rate together. The rate differentiates light time, deflection and
aberration rather than resampling apparent positions; the frame derivative
is unchanged from the geocentric API. The observer needs an acceleration
state for the aberration derivative. An observer that supplies only a
position and velocity cannot use this rate API.

To reproduce the comparison against Taiyin on the same files:

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" tests/apparent_observer_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -o /tmp/rust-eph-apparent-observer
DE442_OPM2_BUNDLE="$TAIYIN_SRC/data/ephemerides/opm2/major-bodies/de442-full" \
    APPARENT_OBSERVER_ORACLE=/tmp/rust-eph-apparent-observer \
    cargo test --release --test apparent_observers -- --include-ignored --nocapture
```

### UTC, TAI, TT and UT1 from Earth orientation data

UTC is a civil label with nanosecond resolution, not an ordinary Julian
date. For example, `23:59:60.25` on 2016-12-31 is distinct from
`00:00:00.25` on 2017-01-01.

```rust,no_run
use rust_eph::{EopTable, LeapSeconds, UtcDateTime};

fn main() -> Result<(), rust_eph::Error> {
    let leaps = LeapSeconds::load("leap-seconds.list")?;
    let eop = EopTable::load_finals2000a("finals2000A.all")?;
    let utc = UtcDateTime::new(2016, 12, 31, 23, 59, 60.25)?;
    let tt = leaps.utc_to_tt(utc)?;
    let ut1 = eop.utc_to_ut1(utc, &leaps)?;
    let (year, month, day, hour, minute, second) = eop.ut1_to_utc(ut1, &leaps)?.calendar_parts();
    println!("{year}-{month:02}-{day:02} {hour:02}:{minute:02}:{second:06.3} UTC; TT {tt:?}");
    Ok(())
}
```

- Supply an [IERS/NTP leap-second list](https://data.iana.org/time-zones/tzdb/leap-seconds.list)
  and [IERS finals2000A data](https://datacenter.iers.org/versionMetadata.php?filename=latestVersionMeta%2F9_FINALS.ALL_IAU2000_V2013_019.txt)
  yourself. UTC ↔ TAI/TT needs only the leap-second list. TAI ↔ TT needs no
  file (`tai_to_tt`, `tt_to_tai`). UTC dates before 1972 or at or beyond the
  list's `#@` expiration are unsupported. No files are downloaded or bundled.
- UT1 conversions use Bulletin A DUT1 only. `eop.dut1(utc, &leaps)` reports
  whether any contributing row is predicted. Interpolation uses continuous
  UT1−TAI between adjacent daily records, including on leap-second days.
  Missing days, uncovered dates and expired leap data are errors.
  `eop.earth_orientation(utc, &leaps)` also exposes polar motion, LOD and
  celestial pole offsets. It uses Bulletin A polar motion and LOD, and
  the Bulletin B dX/dY pair when present (otherwise Bulletin A), as indexed
  in the [USNO format specification](https://maia.usno.navy.mil/ser7/readme.finals2000A).
  The DUT1-only APIs still work where the additional columns are blank.
- The existing `Ephemeris::*_ut1` calls still use their historical ΔT model
  when they need TT. To use your loaded data, pass `tt` to a `_tt` method or
  both `ut1` and `tt` to an explicit-pair call such as `horizontal_at`.

#### Instance UTC policy

For repeated civil-time calls, attach the same files to an `Ephemeris`:

```rust,ignore
use std::sync::Arc;

eph.set_utc_tables(Some(Arc::new(leaps)), Some(Arc::new(eop)));
let strict = eph.scales_from_utc(utc)?; // UTC, TAI, TT, UT1 and model TDB

// Optional: only for this instance's UTC convenience calls.
eph.set_allow_utc_out_of_range_estimate(true);
let result = eph.scales_from_utc(utc)?;
println!("{:?}", result.source);
```

`scales_from_utc`, `utc_to_ut1` and `ut1_to_utc` are strict by default. The
opt-in treats a civil label as nominal UT1 when the required data is absent
or out of coverage, then uses the selected DE solution's historical ΔT.
`UtcTimeSource::EstimatedDeltaT(reason)` identifies that path, and it returns
no TAI. It does not turn malformed inputs or inserted/deleted clock seconds
into nominal dates. `UtcTimeSource::Eop { dut1, .. }` identifies table-based
conversions; `dut1.predicted` distinguishes Bulletin A predictions from
observed data. Direct TT/UT1 and standalone table methods are unchanged.

To compare the two libraries on the same tables (no BSP needed):

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" tests/time_scales_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -o /tmp/rust-eph-time-oracle
IERS_LEAP_SECONDS=/path/to/leap-seconds.list IERS_FINALS2000A=/path/to/finals2000A.all \
    RUST_EPH_TIME_SCALES_ORACLE=/tmp/rust-eph-time-oracle \
    cargo test --release --locked --test time_scales -- --include-ignored --nocapture
RUST_EPH_TIME_SCALES_ORACLE=/tmp/rust-eph-time-oracle \
    cargo test --release --locked --lib utc_estimate_matches_taiyin_delta_t_path -- --ignored --nocapture
RUST_EPH_TIME_SCALES_ORACLE=/tmp/rust-eph-time-oracle \
    cargo test --release --locked --lib historical_delta_t_matches_taiyin_for_split_ut1 -- --ignored --nocapture
```

Use the `all` series for this test: it covers dates from 1973. On a leap day,
the test deliberately checks the difference caused by Taiyin's raw DUT1
interpolation instead of treating it as the reference.
The UTC estimate comparison selects Taiyin's DE441 ΔT model for DE441 and
the unadjusted model for DE442. The direct split-UT1 comparison checks all
the named tidal presets against Taiyin, including the ancient and annual-table
joins.

For a calendar label in an already-known scale (e.g. historical UT1), use
`JulianDate::from_calendar(CalendarDateTime { year, month, day, hour, minute, second })`
and `jd.to_calendar()`. These use the Julian calendar through 1582-10-04 and
the Gregorian calendar from 1582-10-15, with astronomical year numbering
(year 0 is 1 BCE). Omitted reform dates and invalid fields are errors. This
is a calendar conversion, not a UTC or ΔT conversion; use `UtcDateTime`
when you need a UTC label or leap seconds.

### Geocentric apparent longitude rate

```rust
let rate = eph.apparent_longitude_rate_ut1(199, ut1)?; // Mercury, radians per TT day
println!("Mercury: {:.8}°/day", rate.to_degrees());
let retrograde = rate < 0.0;
```

`apparent_longitude_rate_tt` accepts TT directly. Use
`apparent_ecliptic_tt_with_longitude_rate` to get both the place and its
longitude rate from one calculation. The native path propagates the
ephemeris velocity through retarded light time, solar deflection and
aberration, using Earth's acceleration. Only the output rotation matrix
is differenced at TT ±0.001 day, as in Taiyin. There is no difference of
wrapped longitudes, including at 359° → 0°.

For comparison, `apparent_longitude_rate_differential_tt` retains the
independent fourth-order stencil of whole apparent places at TT ±30 and
±60 seconds. Neither route extrapolates or uses the other as a fallback.

## Equation of time and local solar time

```rust,ignore
let equation = eph.equation_of_time_ut1(ut1)?;
let longitude = 120.0_f64.to_radians(); // east of Greenwich
let local_mean = ut1.add_seconds(longitude / std::f64::consts::TAU * 86_400.0)?;
let local_apparent = eph.local_mean_to_apparent_solar_time(local_mean, longitude)?;
let restored = eph.local_apparent_to_mean_solar_time(local_apparent, longitude)?;
```

The equation of time is apparent (true) solar time minus mean solar time.
It is computed from the Sun's geocentric apparent right ascension and
Greenwich apparent sidereal time using the selected models and ephemeris.
Use `equation_of_time_tt` if the instant is supplied in TT. The local
clock readings are not UTC, time-zone civil time, or topocentric
observations; longitude is east-positive in radians. Missing ephemeris
coverage is an error.

## Topocentric positions and horizontal coordinates

```rust
use rust_eph::{ApparentFrame, GeodeticObserver};

let site = GeodeticObserver::wgs84(118.5_f64.to_radians(), 37.5_f64.to_radians(), 20.0);
let moon = eph.topocentric_ut1(301, ut1, site, ApparentFrame::TrueEclipticOfDate)?;
let horizon = eph.horizontal_ut1(301, ut1, site)?;
println!("Moon longitude {:.6}°, altitude {:.6}°", moon.longitude_rad.to_degrees(), horizon.altitude_rad.to_degrees());
```

Longitude is east-positive, latitude north-positive, and height is in meters
above the WGS84 ellipsoid, not above the geoid. The observer is supplied per
call. Its position and rotation enter the apparent calculation before the
light-time iteration, so the result includes site parallax and diurnal
aberration. Horizontal azimuth is measured from north through east and is
`None` at zenith or nadir. Altitude is unrefracted, relative to the local
tangent plane; no atmospheric model or horizon dip is applied.

Both `_ut1` calls estimate TT with the selected ΔT preset. If measured UT1
and TT are available, pass them directly to `topocentric_at` or
`horizontal_at`. Optional corrections can be supplied on the same site:

```rust
use rust_eph::EarthRotationCorrections;

let corrected = GeodeticObserver {
    earth_rotation: EarthRotationCorrections {
        xp_rad: 1.9e-6, yp_rad: -8e-7, tio_locator_rad: -7e-11, lod_seconds: 0.004,
    },
    ..site
};
let horizon = eph.horizontal_at(301, ut1, tt, corrected)?;
```

The sample values illustrate units only. The existing snapshot APIs shown
above do not read the attached EOP tables. For rates or table-backed station
motion, use the explicit APIs below.

### Station motion and observed rates

```rust
use rust_eph::{ApparentCorrections, ObservedOptions, Refraction};

let opts = ObservedOptions {
    apparent: ApparentCorrections::default(),
    refraction: Refraction::Bennett { pressure_hpa: 1010.0, temperature_c: 10.0 },
};
let observed = eph.observed_motion_at(301, ut1, tt, site, opts)?;
println!("{:?} rad/day", observed.refracted_rates.altitude_rad_per_day);

// Requires the leap and full EOP tables attached with set_utc_tables().
let precise = eph.observed_motion_utc(301, utc, site, opts)?;
let station = eph.station_motion_utc(utc, site)?; // ICRF km, km/s, km/s²
```

The rates include site motion, light time, the selected deflection and
Shapiro options, and aberration. Refraction affects only altitude and its
rate. Angular rates are undefined at zenith/nadir and are then `None`.
For UTC station motion, polar motion, LOD and dX/dY come from the loaded
table and are not combined with manually supplied station corrections.
Queries with missing EOP fields or coverage fail even if the instance's
UTC estimate policy is enabled. The geodetic horizon projection follows
Taiyin's true-equator convention; the observed celestial pole correction
is applied to the station transform, not to the public equator of date.
These API additions do not change the snapshot or event-search paths.

`observed_motions_ut1` and `observed_motions_utc` evaluate multiple targets
with a shared station and horizon transform. `star_observed_motions_ut1` does
the same for fixed stars, using the simple WGS84 station as in the scalar
fixed-star API. UTC body batches still require full EOP.

## Rise, set and meridian transit

```rust
use rust_eph::{Disc, HorizonOptions, Refraction, RiseSet, RiseSetOutcome, TransitKind, SUN_MEAN_RADIUS_KM};

let end = ut1.add_seconds(86_400.0)?;
let horizon = HorizonOptions {
    horizon_altitude_rad: 0.0,
    disc: Disc::UpperLimb { radius_km: SUN_MEAN_RADIUS_KM },
    refraction: Refraction::Bennett { pressure_hpa: 1010.0, temperature_c: 15.0 },
};
if let RiseSetOutcome::Found(sunrise) = eph.search_rise_set_ut1(10, ut1, end, site, RiseSet::Rise, horizon)? {
    println!("Sunrise (UT1): {:?}", sunrise.ut1.parts());
}
let upper = eph.search_meridian_transit_ut1(10, ut1, end, site, TransitKind::Upper)?;
```

To get sunrise and sunset together in a 24-hour window centered on a UT1
date, use Taiyin's two-step solar fast path:

```rust
let center_ut1 = ut1.add_seconds(43_200.0)?;
let day = eph.solar_rise_set_fast_ut1(center_ut1, site, horizon)?;
println!("Sunrise: {:?}, sunset: {:?}", day.rise_ut1, day.set_ut1);
```

This fast method normally needs four solar position evaluations for the pair
(six with refraction). It approximates the observed direction by applying
site parallax after the geocentric apparent solve. For the full topocentric
calculation or a non-daily window, use `search_rise_set_ut1` above. Difficult
windows use the bounded search with the same ephemeris.

For the Sun's upper meridian transit near local mean noon, use
`eph.solar_meridian_transit_fast_ut1(center_ut1, site)` or its `_tt` variant.
It uses a three-point hour-angle predictor and topocentric refinement, and
returns the TT and UT1 event times, unrefracted altitude and azimuth, and
evaluation counts. This shortcut uses a WGS84 site without observed polar
motion or LOD corrections; use the ordinary transit search for those.

Searches return the first requested event in `(start, end]`. They use the
same topocentric pipeline, supplied site and selected DE solution's TT−UT1
preset. Sites with additional Earth rotation corrections keep that sample
fixed across the window. No data are read outside the search window for the
purpose of bracketing (the position calculation still needs emission-time
SPK coverage).

- The threshold is geometric with `Refraction::None`, apparent when a model is selected.
  No horizon dip is inferred from site height. For civil twilight, use
  `Disc::Center`, no refraction, and a −6° threshold.
- Upper-limb searches use the caller's spherical radius and the instantaneous
  topocentric range. The Moon's mean radius is also provided; neither radius
  is selected automatically, and no fitted lunar limb profile is implied.
- Choose `Bennett`, `Skyfield`, `Hybrid`, `AuerStandish`, or `Sofa`.
  All require local pressure (0 < pressure ≤ 1500 hPa) and temperature
  (−100 ≤ temperature ≤ 100 °C). `Sofa` also takes
  `relative_humidity_percent` (0–100) and `wavelength_micrometer` (optical
  through 100 µm; radio above). RustEph neither infers the weather nor switches
  refraction models.
- The corrections have Taiyin's −1° true-altitude cutoff. Apparent thresholds
  below the value mapped from −1° return `RefractionOutsideModel`, rather than
  mistaking the cutoff for a crossing. Use `None` for deeper geometric thresholds.
  Skyfield also cuts off at 89.9°; the horizon search rejects a requested
  apparent altitude in the overlap rather than choosing one of two roots.
  Auer–Standish uses the same 10-iteration cap as Taiyin, with the center
  tolerance for ordinary center searches and the visibility tolerance for
  upper-limb searches and solar Fast2.
- `AboveHorizon` and `BelowHorizon` describe only the searched window, not the
  object's long-term visibility. A tangency is `Grazes`, and a crossing in
  only the opposite direction is `NoRequestedCrossing`. The search refines
  altitude extrema so brief crossings can be found even if both coarse
  endpoints are on one side of the threshold. The mesh is intended for the
  Sun, Moon and planets, not rapid Earth satellites.
- Upper and lower meridian transits solve the center's topocentric hour
  angle (0 or π); they are not altitude extrema and can occur below the
  horizon. They do not take limb or refraction options. `None` means no
  such transit in the interval; an undefined meridian or missing SPK is
  an error, not a switch to a different model.

## Twilight visibility

`heliacal_visibility_ut1` estimates whether a target is visible to the naked
eye at a WGS84 site and one UT1 epoch. It returns the limiting magnitude,
visibility margin, and the unrefracted target and solar altitudes. The
Belokrylov 2011 profile is the default; Schaefer 1993 takes an explicit
extinction measurement or weather and can model moonlight. A measured sky
background replaces the modeled background, including moonlight.

```rust,ignore
use rust_eph::{GeodeticObserver, HeliacalOptions, HeliacalTarget, JulianDate};

let ut1 = JulianDate::from_jd(2_460_409.0)?;
let site = GeodeticObserver::wgs84(0.0, 51.5_f64.to_radians(), 30.0);
let venus = HeliacalTarget::Body { id: 2, magnitude: None };
let result = eph.heliacal_visibility_ut1(venus, ut1, site, HeliacalOptions::default())?;
println!("visible: {}, limiting magnitude: {:.2}", result.visible, result.limiting_magnitude);
```

The built-in body photometry covers Mercury through Neptune (excluding Earth)
and Pluto. To evaluate another body, pass its extra-atmospheric visual
magnitude explicitly. For a
fixed star, pass ICRF astrometry and magnitude or use
`HeliacalTarget::catalog_star` with a catalog record that has a magnitude.
There is no terrain, horizon refraction, or ephemeris fallback. Results are
model estimates, not guarantees of a sighting.

For dates of first or last visibility, use
`search_next_heliacal_visibility_ut1` with `HeliacalEventKind::MorningFirst`,
`MorningLast`, `EveningFirst`, or `EveningLast` and an explicit limit in days:

```rust,ignore
use rust_eph::HeliacalEventKind;

let result = eph.search_next_heliacal_visibility_ut1(
    venus, ut1, HeliacalEventKind::MorningFirst, 90.0, site, HeliacalOptions::default(),
)?;
if let Some(event) = result.event {
    println!("Best visibility: {:?}", event.best_ut1);
}
```

The search groups windows by UT1 day, between Sun-center altitudes −18° and
−0.85°. Days without a complete window do not count as invisible and break
the transition sequence. A last-visibility event reports the last visible
window, not the following invisible one. `best_ut1` is an optimum within that
window, not the instant an observer first sees the target. Data must cover the
preceding day and complete twilight windows even when the reported event is
inside a shorter requested range.

## Solar and lunar crossings

Find the first event in an explicit TT or UT1 window. For example, to find
the March 2024 crossing of solar longitude 0° and the next new Moon:

```rust
use rust_eph::{JulianDate, LunarPhase};

let start = JulianDate::from_jd(2_460_388.5)?;
let end = start.add_seconds(35.0 * 86_400.0)?;
let equinox_tt = eph.search_solar_longitude_tt(start, end, 0.0)?;
let new_moon_tt = eph.search_lunar_phase_tt(start, end, LunarPhase::NewMoon)?;
```

`search_moon_longitude_tt` searches for any specified longitude, in radians.
Use `search_lunar_node_tt` with `LunarNode::Ascending` or `LunarNode::Descending`
to find a zero of the Moon's apparent geocentric latitude in the true
ecliptic of date. That crossing is not the direction of the instantaneous
osculating node. The four phases are crossings of the corresponding apparent
Moon–Sun longitude differences, not extrema of illuminated fraction.

All four searches also have `_ut1` forms. Windows are **`(start, end]`**:
an event exactly at the start is skipped, and an event exactly at the end
is included. `Ok(None)` is a searched window without that event, not missing
ephemeris data. An evaluation failure is returned immediately; neither the
selected precession or nutation models nor the loaded SPK are replaced. The solver
samples only reception epochs inside the window; apparent-place light time
still requires coverage at the corresponding emission epochs.

To collect **all** directional Moon-minus-Sun crossings at a custom angle,
use `eph.search_lunar_phase_crossings_tt(angle_rad, start, end, None)` or
its `_ut1` variant. This separate bulk search includes both endpoints and
defaults to a maximum grid step of one day. For example, `45_f64.to_radians()`
selects the waxing 45° phase, not both unsigned 45° elongations.

## Planetary longitude events

```rust
use rust_eph::{Ephemeris, JplRelease, JulianDate};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut eph = Ephemeris::load_opm2_parts(
        ["sun.opm2", "emb.opm2", "moon.opm2", "mercury.opm2"],
        JplRelease::De442,
    )?;
    let start = JulianDate::from_jd(2_460_375.5)?;
    let end = JulianDate::from_jd(2_460_460.5)?;
    let crossings = eph.search_body_longitude_crossings_tt(
        1, 20_f64.to_radians(), start, end, None,
    )?;
    let stations = eph.search_body_longitude_stations_tt(1, start, end, None)?;
    let aspects = eph.search_body_exact_aspects_tt(
        1, 10, &[0.0, 20_f64.to_radians()], start, end, None,
    )?;
    println!("{} crossings, {} stations, {} aspects", crossings.len(), stations.len(), aspects.len());
    Ok(())
}
```

These searches return events in the closed interval `[start, end]`. The
`_ut1` forms use UT1 for both input and output. Angles are apparent geocentric
longitudes in the true ecliptic of date. Use barycenter IDs with a
barycenter-only bundle. Exact aspects use unsigned separations and report the
directed branches separately; for a single direction use
`search_body_aspect_crossings_tt` or its UT1 counterpart. A station that
touches the requested aspect without crossing can also be reported.

Set `max_step_days` to override the default body-specific grid. Use a finer
grid when multiple crossings could lie close together. The search follows
Taiyin's sign-change and station refinement, using the native apparent
longitude rate. No event returns an empty list; a failed ephemeris
evaluation returns an error without changing sources.

### Greatest elongation and closest approach

```rust,ignore
use rust_eph::InnerPlanet;

let elongation = eph.search_greatest_elongation_ut1(InnerPlanet::Mercury, start_ut1, end_ut1)?;
let closest = eph.search_minimum_angular_separation_tt(4, 5, start_tt, end_tt, 0.5)?;
println!("Mars–Jupiter: {:.3}°", closest.separation_rad.to_degrees());
```

Greatest elongation returns the largest **internal** apparent elongation in
the window (or `None`), its eastern or western direction, and the planet's
phase and apparent diameter. It uses the Mercury or Venus system barycenter
explicitly. A window covering several peaks returns the largest, not the first.

Closest approach minimizes the apparent **great-circle** angle between two
body directions, not their difference in ecliptic longitude. It supports
TT and UT1, with a caller-supplied maximum step in days. If no internal
minimum is found, a window endpoint can be the answer. Both searches use
the supplied data only; outside coverage is an error.

To search the minimum separation from a fixed star on the same kind of
bounded interval, pass its astrometry explicitly:

```rust,ignore
let spica = stars.find("Spica")?.astrometry;
let closest = eph.search_minimum_body_star_angular_separation_tt(
    301, spica, start, end, 0.4,
)?;
```

This uses geocentric apparent positions, includes stellar parallax and
proper motion, and can return a window endpoint. Use the `_ut1` variant
for a UT1 search. The loaded ephemeris is not changed.

### Osculating orbits, reference points, apsides, and nodes

```rust,ignore
use rust_eph::{ApsisKind, ApsisSearchDirection, OrbitFrame};

let mars = eph.osculating_orbit_tt(4, tt, OrbitFrame::J2000Ecliptic)?;
let points = eph.orbit_reference_points_tt(4, tt, OrbitFrame::J2000Ecliptic)?;
let next = eph.search_body_apsis_tt(4, ApsisKind::Pericenter, tt, ApsisSearchDirection::Next)?;
println!("a = {} au, e = {}", mars.semi_major_axis_au, mars.eccentricity);
```

The orbit uses the instantaneous **geometric** state, relative to Earth for
the Moon and to the Sun for the major planets, Earth and the Earth–Moon
barycenter. It reports the classical elements in the selected frame; the
frame rotates the physical velocity without adding the frame's motion.
Use the actual NAIF ID in your files: `4` is the Mars system barycenter,
while `499` is the physical center and requires its own coverage.

`points` gives Cartesian positions, angles and distances for the ellipse's
ascending and descending nodes, periapsis, apoapsis, and second focus. These
are points on the instantaneous ellipse; they do not give the times or
locations of actual passages.

An apsis search uses the osculating orbit to seed a search, but solves for
zero radial velocity on the loaded ephemeris. It can search forward or
backward, and starting at an apsis searches for a different occurrence.
These operations also have `_ut1` variants. Missing coverage remains an error;
an apsis search with no bracketed event in its local scan returns `None`.

```rust,ignore
use rust_eph::{OrbitFrame, OrbitNodeKind, OrbitalSearchDirection};

let crossing = eph.search_body_plane_node_tt(
    301, OrbitNodeKind::Ascending, tt,
    OrbitFrame::TrueEclipticOfDate, OrbitalSearchDirection::Next,
)?;
```

Unlike the instantaneous nodes in `points`, this search returns the time
of an actual crossing, its angle in the chosen plane, and its distance from
the orbit's center. Of-date planes move with the epoch. The `_ut1` variant
accepts and returns UT1. No local bracket returns `None`; failure to refine
a bracket returns an error. Neither case switches ephemeris source.

## Mercury and Venus transits

`search_solar_transit_ut1` is geocentric. For the same event at a site, use
`local_solar_transit_ut1(&global, site, radius_target, refraction)`. It
recomputes greatest transit and all four contacts in station geometry.
`search_local_solar_transit_ut1` searches by the station's greatest transit
and returns local daylight information separately; a transit can exist
and be below the horizon throughout. Pass the same explicit radius target
used by the global search. Refraction affects only the Sun's visibility,
not the transit geometry.

```rust,ignore
use rust_eph::{InnerPlanet, SolarTransitOptions};

let event = eph.search_solar_transit_ut1(
    InnerPlanet::Mercury, start, SolarTransitOptions::default(),
)?;
```

This searches for a transit as seen from Earth's center and returns greatest
transit, minimum separation, semidiameters and T1–T4 in UT1. A grazing
transit has no T2 or T3. Forward and backward searches exclude a transit
whose greatest phase is at the start.

As in Taiyin, the search uses the planet's system barycenter for the
center-to-center separation; by default the semidiameter uses the distance
to the physical center (NAIF 199 or 299). If the loaded OPM2 only has the
system barycenters, explicitly set
`SolarTransitOptions::radius_target` to `SolarTransitRadiusTarget::Barycenter`.
The engine never silently substitutes the barycenter or switches sources.
The initial conjunction search also needs coverage on both sides of its
seed; otherwise it returns a coverage error. Local visibility is not
calculated by this API.

## Global lunar eclipses

`EclipseModels::default().with_lunar_shadow(model)` selects NASA Danjon,
Chauvenet, geometrical (no enlargement), or the original Danjon scaling
for lunar eclipses. Use `with_moon_radius(EclipseMoonRadius::Almanac)` on
the same options for solar or lunar eclipse solves. The default is the
1737.4 km mean radius; TLL1, when enabled, still defines the directional
limb where the solver samples it.

Search for the first eclipse whose greatest phase falls in `(start, end]`.
For example, to find the September 2025 total lunar eclipse:

```rust
use rust_eph::JulianDate;

let start = JulianDate::from_jd(2_460_924.5)?;
let end = JulianDate::from_jd(2_460_928.5)?;
if let Some(event) = eph.search_lunar_eclipse_tt(start, end)? {
    println!("{:?}, maximum TT JD {:?}", event.kind, event.maximum.parts());
    println!("Totality: {:?} to {:?}", event.contacts.u2, event.contacts.u3);
}
```

The result includes the kind, time of greatest eclipse, umbral and penumbral
magnitudes, and contacts: P1/P4 for the penumbra, U1/U4 when there is umbral
contact, and U2/U3 for totality. Absent contacts are `None`. To find later
eclipses, use the returned `maximum` as the start of the next search.
`search_lunar_eclipse_ut1` accepts UT1 limits and returns all times in UT1.

Use `search_lunar_eclipses_tt(start, end)` or `search_lunar_eclipses_ut1`
for every global lunar eclipse in the closed interval `[start, end]`, in
chronological order. `solve_lunar_eclipse_at_tt(near)` or its `_ut1` variant
checks just the Meeus lunation selected by a date close to the expected event;
it returns `None` when that lunation has no eclipse.

For a subset of types, pass `&[LunarEclipseKind::Total]` (or another slice) to
`search_lunar_eclipse_tt_with_filter(start, end, direction, kinds)` or
`search_lunar_eclipses_tt_with_filter(start, end, kinds)`. Both have UT1
variants; an empty slice accepts all types. `EclipseSearchDirection::Previous`
scans from `end` toward `start`, using `[start, end)` so a returned maximum
can be reused as the next upper bound. `Next` uses `(start, end]`, and the
batch query includes both endpoints and returns results in time order.

This follows Taiyin's global circular-limb solver. Meeus screens and seeds
candidate lunations; apparent Sun/Moon positions refine greatest eclipse.
Global searches automatically use nine apparent-position samples when the
track is available. Local visibility and explicit lunar-limb or correction
options keep their existing evaluation paths.
Five samples in the true ecliptic of date fit cubic shadow elements used
for the contacts. A contact without a valid fitted bracket uses Taiyin's
local linear shadow-motion solution from the same ephemeris. The default
NASA Danjon shadow enlargement and 1737.4 km mean lunar radius are unchanged.
Contacts can fall outside the search interval. If a required sample is
outside the loaded ephemeris's coverage, the search returns an error.
For observer-dependent visibility, use the local APIs below.

For topographic contacts of a specific lunation, explicitly load a TLL1 grid
and pass it to the solver (no implicit lookup):

```rust
use rust_eph::{JulianDate, LunarLimbModel};

let limb = LunarLimbModel::load_tll1("kaguya_lalt_16ppd.tll1")?;
let near = JulianDate::from_parts(2_460_926, 0.25)?;
let eclipse = eph.solve_lunar_eclipse_at_tt_with_limb(near, &limb)?;
```

`solve_lunar_eclipse_at_ut1_with_limb` is the UT1 equivalent. TLL1 changes the
contact radii and can change the kind of a grazing eclipse. Greatest eclipse
and the reported magnitudes retain their usual definitions. A libration
outside the loaded grid is an error, not a switch back to the circular limb.
The same applies if the fitted contact cannot be refined within Taiyin's
30-second correction limit. For a range, use
`search_lunar_eclipse_tt_with_limb(start, end, direction, kinds, &limb)` for
the first/last match, or `search_lunar_eclipses_tt_with_limb(start, end,
kinds, &limb)` for all matches. Both have UT1 equivalents. An error aborts
the search; it is not silently rerun with a circular limb. The TLL1 data
file is supplied by the caller and is not bundled with RustEph.

### Lunar eclipses at a site

For local TLL1 searches, use `search_next_local_lunar_eclipse_tt_with_limb`
or its UT1 variant with the same refraction and visibility options as the
circular-limb search. The global contacts use TLL1; horizon visibility uses
the Moon's center at those times. For an event you already solved, pass it
to `local_lunar_eclipse_visibility_tt` or `local_lunar_eclipse_visibility_ut1`.

`search_next_local_lunar_eclipse_ut1` (or `_tt`) skips globally occurring
eclipses that are not visible from the supplied WGS84 site. If you already
have a global result, pass it to `local_lunar_eclipse_visibility_ut1` (or
`_tt`) to get visibility without searching again.

```rust
use rust_eph::{GeodeticObserver, JulianDate, Refraction};

let london = GeodeticObserver::wgs84((-0.1276_f64).to_radians(), 51.5072_f64.to_radians(), 15.0);
let start = JulianDate::from_jd(2_460_924.5)?;
let end = JulianDate::from_jd(2_460_928.5)?;
if let Some(local) = eph.search_next_local_lunar_eclipse_ut1(start, end, london, Refraction::None)? {
    println!("Maximum visible: {}", local.contacts.maximum.visible);
    println!("Moonrise during eclipse: {:?}", local.moonrise);
}
```

The result keeps the global contact times and adds center altitude, azimuth
and visibility at each contact, plus the first moonrise and moonset within
the eclipse, if they occur. A site can see part of the eclipse even when its
maximum is below the horizon. The horizon is 0° at the Moon's center, with no
terrain or horizon dip; optional Bennett refraction takes local pressure and
temperature and changes only the visibility results. The search window
bounds the global maximum, not the contacts. There is no ephemeris fallback.

The explicit `search_next_local_lunar_eclipse_{tt,ut1}_with_visibility` and
`search_next_local_solar_eclipse_{tt,ut1}_with_visibility` methods share
`LocalEclipseVisibility`. `VisibleOnly` requires some visible portion, not a
visible geometric maximum. `IncludeInvisible` also returns entirely hidden
events with their geometric contacts. For solar searches, match on
`LocalSolarEclipseSearchMatch::Visible` or `::Invisible`. The shorter search
methods still return only visible events.

For an explicit horizon search strategy, use the corresponding
`*_with_options` method with `LocalEclipseVisibilityOptions`. The default
`VisibilitySearchMode::Fast` uses the existing solar fast path or shares
exact lunar altitude samples between moonrise and moonset.
`VisibilitySearchMode::Precise` uses the full horizon search separately for
each direction. Neither option changes the geometric eclipse contacts,
refraction settings, or selected ephemeris. Existing lunar results can
also be projected with `local_lunar_eclipse_visibility_{tt,ut1}_with_mode`.

## Global solar eclipses

`search_solar_eclipse_tt` and `search_solar_eclipse_ut1` return the first
partial, total, annular or hybrid eclipse with greatest eclipse in
`(start, end]`. P1/P4 mark first and last contact of the penumbra with Earth; C1/C4
are crossings of the shadow axis with Earth, not local totality contacts.
There are no C contacts if the eclipse is noncentral. The global search takes
no observer and does not compute a path or select an ephemeris fallback.

Use `search_solar_eclipses_tt(start, end)` or `search_solar_eclipses_ut1`
to collect the events in the closed interval `[start, end]` in a single scan.
For the first few events, `search_first_solar_eclipses_tt(start, end, limit)`
stops after that many matches in `(start, end]` without re-solving the previous eclipse.
For only the Meeus lunation at a date near an expected eclipse, use
`solve_solar_eclipse_at_tt(near)` or `solve_solar_eclipse_at_ut1(near)`.
Neither entry point clips contacts to the requested interval.

Use `search_solar_eclipse_tt_with_filter` for the next or previous match,
or `search_solar_eclipses_tt_with_filter` for a filtered chronological list.
Both also have UT1 variants. For example, to find the last central annular
or hybrid eclipse in a TT window:

```rust,ignore
let event = eph.search_solar_eclipse_tt_with_filter(
    start, end, EclipseSearchDirection::Previous,
    SolarEclipseFilter {
        kinds: &[SolarEclipseKind::Annular, SolarEclipseKind::Hybrid],
        centrality: Some(SolarEclipseCentrality::Central),
    },
)?;
```

Supply `start < end` in either direction. The endpoint rules are the same
as for lunar eclipses. Centrality is independent of type: a noncentral
annular or total eclipse is still classified as annular or total, and has
no shadow-axis contacts. `centrality()` reports this distinction.

The search uses Taiyin's Meeus lunation and eclipse-season filter, then
seeds the direct solver at the approximate conjunction. The seed does not
replace the loaded ephemeris. The direct solver follows Taiyin's
circular-limb WGS84 geometry, nine-step greatest-eclipse refinement and the
1 ms contact bracket. It normally fits the apparent Sun/Moon positions from
nine samples, with no speed option to select. If that track is unavailable,
the solver uses the same ephemeris without it. The search checks coverage half a day
before the start, and half a day after the end if no eclipse is found.
Missing required samples are errors.

Global solar eclipses use the 1737.4 km mean lunar radius, matching
Taiyin's default solar model. The total/annular test uses the signed core
radius at greatest eclipse and at the center-line tangencies, so it can
detect a short annular phase at the beginning or end of a hybrid eclipse.

To refine the global penumbral contacts P1/P4 with an explicitly loaded
TLL1 model, use `solve_solar_eclipse_at_tt_with_limb(near, &limb)` or
`solve_solar_eclipse_at_ut1_with_limb`. The solver finds the tangent on the
WGS84 ellipsoid using the directional lunar radius. C1/C4 (shadow-axis
contacts) do not change. For a range, use
`search_solar_eclipse_tt_with_limb(start, end, direction, filter, &limb)`
or `search_solar_eclipses_tt_with_limb(start, end, filter, &limb)`.
Both have UT1 equivalents. Geographic limits and maps still use the circular
limb.

## Solar eclipse paths

Pass the global maximum to `solar_eclipse_path_tt` (or use the `_ut1`
variant for a UT1 anchor):

```rust
let start = JulianDate::from_jd(2_460_408.5)?;
let end = JulianDate::from_jd(2_460_410.5)?;
if let Some(eclipse) = eph.search_solar_eclipse_tt(start, end)? {
    if let Some(path) = eph.solar_eclipse_path_tt(eclipse.maximum, 400)? {
        for point in &path.penumbral_south_limit {
            println!("{}, {}", point.longitude_deg, point.latitude_deg);
        }
    }
}
```

`center_line`, `north_limit`, and `south_limit` describe the central shadow.
`penumbral_north_limit` and `penumbral_south_limit` describe the outer edges
of partial visibility. These are open WGS84 curves, with TT, UT1, and
latitude/longitude in degrees on each point. The sample count (32–4096)
controls resolution, not the number of returned points.

`penumbral_horizon` contains `sunrise_a`, `sunrise_b`, `sunset_a`, and
`sunset_b`: the two branches of greatest eclipse at the geographic sunrise
and sunset edge. These use Taiyin's projected Earth limb and connect to the
penumbral limits where present. A branch may contain a single connector.
They are map curves, not rise/set predictions for an individual observer.

Use `solar_eclipse_partial_contacts_tt(near_tt, samples, models)` or its
`_ut1` variant for the projected-limb **partial begin and end** curves
(`begin_a/b`, `end_a/b`). These are separate from the sunrise/sunset maximum
curves. An uninterrupted intersection occupies only `begin_a/b`, as in
Taiyin. Ordinary path and map calls do not compute these extra curves.

Use `solar_eclipse_map_product_tt(near_tt, samples, models)` (or `_ut1`)
when the renderer needs both open layers and closed rings. One eclipse
solution, one Besselian fit, and the same route scan produce `map.path`, the
three rings in `map`, the four `partial_contacts`, two raw central horizon
caps, and the open `half_magnitude` edges and sunrise/sunset branches.

A partial eclipse returns the available penumbral curves, with all three
central curves empty. A north or south limit is empty if that side of the
shadow does not intersect Earth. `None` means no eclipse in the selected
lunation. Do not time-sort penumbral limits or horizon branches: connector
points follow Taiyin's curve order. Split a polyline at the antimeridian if
your renderer does not wrap longitudes.

Both passes use the same fourth-degree Besselian fit and integer scan
padding (ten steps on each side). The penumbra uses an evenly spaced P1–P4
grid, including for its sunrise/sunset branches. The central pass samples
more densely near the ends and follows the umbra or antumbra as a hybrid
changes phase. Use the map API for filled polygons, central horizon caps, or
the half-magnitude layer. The default path uses the circular lunar limb. Use
`solar_eclipse_path_{tt,ut1}_with_models` to select a lunar radius, optics, or
TLL1. As in C++, the terrain adjusts the sampled shadow limits; the horizon
connectors are based on the circular cone.

Global solar and lunar events expose `geometry` at greatest eclipse. The
solar fields report distances in km and a WGS84 axis intersection for central
events. The lunar fields report apparent shadow and reference Moon radii in
radians.

### Instantaneous shadow and local circumstances

Use `solar_eclipse_where_tt` or `solar_eclipse_where_ut1` to get the shadow axis
and the penumbral and central limits at the requested instant, without sampling
a path. An intersection that misses Earth is absent. The `_with_models`
variants accept the same lunar radius, optical corrections, and TLL1 profile
as the path and map methods.

Use `solar_eclipse_route_row_tt(tt, models)` or its UT1 counterpart when
you also need half-magnitude limits, solar altitude and azimuth, and
central-phase width and duration. Each available `SolarEclipseRoutePoint`
contains the unrefracted direction of the Sun at that sea-level position,
including at a boundary when the center line is absent. Width is measured
across the swept visible track, not simply between the two instantaneous
limits. Circular limbs use the continuous Besselian envelope and geometric
solar horizon; width does not depend on map sampling. TLL1 uses the
profiled core polygon. Partial rows can have penumbral limits without a
central width or duration. Use
`solar_eclipse_route_rows_tt(start, end, step_minutes, models)` or
`solar_eclipse_route_rows_ut1` for a table over an interval.

Use `local_solar_eclipse_circumstances_tt` or
`local_solar_eclipse_circumstances_ut1` for magnitude, obscuration, and geometric
solar altitude and azimuth at a WGS84 site. These calls neither search for
contacts nor filter below-horizon results. No overlap gives negative magnitude
and zero obscuration.

Site circumstances, contact refinement and local maximum use the observer's
barycentric position at reception for light time. The site's rotational
velocity enters the one aberration correction. Besselian seeds and map
geometry keep their geocentric-ray approximation.

### Low-level Besselian elements

`solar_besselian_elements_tt(tt)` evaluates the elements at one instant,
without searching for an eclipse or fitting a path. To supply measured or
predicted Earth rotation explicitly, use `solar_besselian_elements_at(ut1, tt)`.
Distances are in WGS84 equatorial Earth radii; angles are in degrees.
The `_with_models` variants select the same optics and circular Moon radius
as the path API. TLL1 is directional and does not change the circular elements.

```rust,ignore
let fit = eph.solar_besselian_polynomial_tt(tt, SolarBesselianFitOptions::default())?;
let at_90_minutes = fit.evaluate(1.5)?;
println!("x={}, y={}, μ={}°", at_90_minutes.x, at_90_minutes.y, at_90_minutes.mu_deg);
```

The default fit is fourth degree, covering ±6 hours at one-hour spacing.
The span, spacing and degree (1–7) can be supplied explicitly. Coefficients
are ordered by increasing powers of hours from the supplied TT. `mu_deg`
is unwrapped in the fit and normalized on output. `max_residual()` measures
the fit only at its sample times, not between them. Polynomial evaluation
does not read ephemeris data; outside the fitted interval it extrapolates
the polynomial, not the ephemeris. Prefer `solar_eclipse_where_*` for
instantaneous geographic limits.

For compatibility with Taiyin's standalone circular-cone boundary, use
`local_solar_eclipse_boundary_tt(tt, longitude_deg, latitude_deg)` or
`local_solar_eclipse_boundary_ut1(ut1, longitude_deg, latitude_deg)`.
These return the shadow axis, core and penumbral limits, and the approximate
core width in kilometres when both core limits intersect Earth. The width
uses the short longitude difference across the date line. The supplied
sea-level site affects only the reported total/annular disc-size comparison,
not the geographic limits. This is distinct from the `solar_eclipse_where_*`
route snapshot; neither searches for eclipse contacts.

### Closed map polygons

Use `solar_eclipse_map_tt` or `solar_eclipse_map_ut1` for a filled map. The
result includes the open `path` and up to three closed rings: the umbra or
antumbra (`core`), the full partial-visibility footprint (`penumbral`), and
the 0.5 eclipse magnitude contour (`half_magnitude`). A partial eclipse has
no core ring. A shallow eclipse may also have no half-magnitude ring.

```rust
if let Some(map) = eph.solar_eclipse_map_tt(JulianDate::from_jd(2_460_409.26)?, 400)? {
    if let Some(penumbra) = map.penumbral {
        for vertex in penumbra.vertices {
            println!("{}, {}", vertex.unwrapped_longitude_deg, vertex.point.latitude_deg);
        }
    }
}
```

Rings use Taiyin's geographic boundary order, include the central horizon
caps where present, and repeat the first geographic vertex at the end.
For one-sided polar paths the surviving core limit extends over the full
core-cone contact interval and is closed by a continuous horizon curve.
The opposite limit remains empty; a second physical limit is not invented.
Every vertex carries its boundary curve, TT, UT1, and both normalized and
unwrapped longitude. `crosses_antimeridian` tells a renderer when normalized
longitudes jump across the date line. For a ring that winds around a pole,
the last unwrapped longitude can differ from the first by 360°. The API does
not clip rings into separate antimeridian-safe polygons. The default uses a
circular lunar limb. Use `solar_eclipse_map_{tt,ut1}_with_models` for explicit
optics, lunar radius and TLL1, without switching ephemeris or falling back to
a smooth limb on error.

## Solar eclipse at a site

`EclipseModels::with_solar_refraction` enables atmospheric refraction for
the visibility window in the `search_next_local_solar_eclipse_*_with_models`
and `search_previous_local_solar_eclipse_{tt,ut1}` methods. It does not shift
the geometric contacts. The reverse solar and lunar site searches select the
last maximum in `[start, end)`: both accept the same visibility policy as
forward searches. For the Moon, the maximum is geocentric. Use
`local_solar_eclipse_contact_angles_tt` or its UT1 form for the position
and vertex angles at C1 and C4, passing the same site and optics as the solve.

For an explicitly selected eclipse, `solve_local_solar_eclipse_tt_with_limb`
and `solve_local_solar_eclipse_ut1_with_limb` accept a `&LunarLimbModel` after
the observer. The model determines the contacts and eclipse kind. Annular
inner contacts use the limb opposite the Sun; the outer contacts and total
inner contacts use the limb facing the Sun. The reported maximum, magnitude
and obscuration use smooth discs. If the smooth-disc maximum falls outside
the TLL1 contacts of a grazing eclipse, the directional-overlap maximum is
reported instead, and the smooth-disc metrics are evaluated at that time.
`search_next_local_solar_eclipse_tt_with_limb` and its UT1 variant
also take a `LocalEclipseVisibilityOptions`: you can include events below
the horizon, or keep only the visible ones. Visibility clips the corrected
contact times; the horizon crossing itself is unchanged.

Pass a nearby global maximum to `solve_local_solar_eclipse_ut1` (or use the
`_tt` variant with a TT seed). The result includes the site's own maximum,
C1/C4 for the outer contacts and C2/C3 for the inner contacts when present.

```rust
use rust_eph::{Ephemeris, GeodeticObserver, JplRelease, JulianDate};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut eph = Ephemeris::load_opm2_parts(
        ["sun.opm2", "emb.opm2", "moon.opm2"], JplRelease::De441,
    )?;
    let seed_ut1 = JulianDate::from_jd(2_460_409.262_231_433)?;
    let dallas = GeodeticObserver::wgs84((-96.797_f64).to_radians(), 32.7767_f64.to_radians(), 131.0);
    if let Some(local) = eph.solve_local_solar_eclipse_ut1(seed_ut1, dallas)? {
        println!("{:?} at {:?}, C1 {:?}, C4 {:?}", local.kind, local.maximum, local.contacts.c1, local.contacts.c4);
    }
    Ok(())
}
```

This is a geometric fixed-event solve. `None` means the discs do not overlap
at the site; it does not mean the Sun is below the horizon. Contacts are
not clipped to sunrise or sunset, and `sun_altitude_rad` is unrefracted.
The solver uses the same apparent-pair convention as Taiyin's local API:
barycentric light time with Earth at reception, one annual aberration
correction, then a single site-parallax subtraction. A Besselian polynomial
seeds the maximum; the solver automatically reuses a station fit for the
maximum and C1–C4 brackets when eligible. Contact times still use the
ephemeris for final refinement.

To find the next **visible** eclipse at a site without supplying a seed,
call `search_next_local_solar_eclipse_ut1` (or `_tt`) on the same `eph`.
The interval `(start, end]` is tested against the local **geometric** maximum.
Eligible searches reuse one station-specific fit for the maximum and contact
brackets; final contacts are refined against the ephemeris:

```rust
let site = GeodeticObserver::wgs84(25_f64.to_radians(), (-25_f64).to_radians(), 0.0);
let start = JulianDate::from_jd(2_459_015.0)?;
let end = JulianDate::from_jd(2_459_023.0)?;
if let Some(eclipse) = eph.search_next_local_solar_eclipse_ut1(start, end, site)? {
    println!("{:?} at {:?}", eclipse.visible_maximum_kind, eclipse.visible_maximum);
    println!("Visible C1: {:?}; C4: {:?}", eclipse.visible_contacts.c1, eclipse.visible_contacts.c4);
}
```

Visibility follows Taiyin's geometric solar upper limb, without refraction
or terrain. For a fixed observer the local search uses the fast rise/set
solve when it can, and a bracketed search for difficult crossings, including
at high latitudes. If the geometric maximum is below the horizon, the visible
maximum can be at sunrise or sunset. Hidden contacts are `None` in
`visible_contacts`; `geometric` keeps their original times. Missing ephemeris
data is an error, not a fallback. These calls do not apply polar-motion or LOD
corrections. Use the explicit `_with_limb` overloads above for TLL1 contacts.

## Tropical houses

```rust
use rust_eph::{ApparentFrame, Ephemeris, HouseSystem, JplRelease, JulianDate};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut eph = Ephemeris::load_spk("de441.bsp", JplRelease::De441)?;
    let ut1 = JulianDate::from_jd(2_460_409.26)?;
    let (longitude, latitude) = ((-97.0_f64).to_radians(), 32.8_f64.to_radians());
    let geometry = eph.house_geometry_ut1(ut1, longitude, latitude)?;
    let chart = geometry.houses(HouseSystem::Placidus)?;
    let moon = eph.apparent_ut1_in_frame(301, ut1, ApparentFrame::TrueEclipticOfDate)?;
    let place = geometry.geometric_position(HouseSystem::Placidus, moon.longitude_rad, moon.latitude_rad)?;
    println!("ASC: {}°, Moon: house {}", chart.ascendant_rad.to_degrees(), place.continuous());
    Ok(())
}
```

`houses_ut1` and `houses_tt` are one-step equivalents for computing a chart.
`HouseGeometry::from_armc` bypasses the time model when ARMC and true obliquity
are already known. Longitude is east-positive, all angles are radians, and
house numbers start at 1. The chart includes ASC, MC, Vertex and East Point.

Use `houses_tt_with_rates` / `houses_ut1_with_rates` or the corresponding
`sidereal_houses_*_with_rates` when velocities are needed. They return the
chart and optional cusp, ARMC, ASC, MC, Vertex and East Point rates in radians
per day of the input scale. Rates use centered ±1 s samples and are absent
at a Whole Sign discontinuity or if a neighboring chart is undefined.

| Systems | Fractional position |
| --- | --- |
| Placidus, Koch, Regiomontanus, Campanus, Alcabitius, Polich/Page, Meridian | System-specific geometry using both ecliptic longitude and latitude |
| Morinus | System-specific equatorial grid using longitude only |
| Whole Sign, Equal, Porphyry, Equal MC, Vehlow, Sripati | `chart.position_from_longitude()` interpolates directly along the ecliptic between adjacent cusps |

All 14 return cusp longitudes when defined; cusp-arc interpolation is also
available for any ordered chart. The two position methods are intentionally
separate. For Sripati, RustEph measures the actual cusp arcs rather than using
the different shortcut in Swiss's `swe_house_pos()`.

No fallback: Placidus and Koch cusp requests at or beyond the polar circle
return `UndefinedHouse`. A circumpolar target or missing semi-arc in a geometric
method also fails when that arc is required. Other house systems still work at
high latitude wherever their own geometry is defined. To opt in to Taiyin's
Koch-only horizon-tangency approximation, call `geometric_position_with_options`
with `HousePositionOptions { allow_koch_approximation: true }`. A successful
approximation is marked by `used_koch_approximation`; undefined sectors still
fail. For Placidus, handle `UndefinedHouse(Placidus)` and select a different
system explicitly if desired.

### Custom tropical house systems

Register a named cusp function and select it explicitly. For example:

```rust
use rust_eph::{register_house_system, CustomHouseInput, HouseGeometry};

fn my_house(input: CustomHouseInput) -> Option<[f64; 12]> {
    // Demo rule, not a named astrological house system.
    let first = input.ascendant_rad + 5_f64.to_radians();
    Some(std::array::from_fn(|i| first + (30.0 * i as f64).to_radians()))
}

let system = register_house_system("my_house", my_house)?;
let geometry = HouseGeometry::from_armc(2.0, 0.5, 0.4)?;
let chart = system.houses(geometry)?; // or geometry.custom_houses("my_house")?
let position = chart.position_from_longitude(1.0)?;
```

Use `eph.custom_houses_tt` or `eph.custom_houses_ut1` to select the named
system directly from a time and site. The callback receives the local
ARMC, latitude, true obliquity, ASC and MC. It returns twelve tropical cusp
longitudes in radians, or `None` to report undefined geometry. There is no
automatic fallback, and the callback does not define a geometric (latitude-aware)
placement or a sidereal chart. Cusp-arc placement requires ordered cusps.

The registry rejects duplicate custom names and does not modify built-ins.
Use the returned handle for repeat calls without registry lookups. Callbacks
may run concurrently and no registry lock is held during evaluation.
Run `cargo run --example custom_house` for the standalone example.

## Sidereal positions, houses and ayanamsha

```rust
use rust_eph::{Ayanamsha, HouseSystem, JulianDate};

let chart = eph.sidereal_houses_ut1(ut1, longitude, latitude, HouseSystem::WholeSign, Ayanamsha::Lahiri)?;
println!("First cusp: {}°", chart.cusps_rad[0].to_degrees());

let custom = Ayanamsha::ReferenceEpoch {
    reference_tt: JulianDate::from_jd(2_451_545.0)?,
    mean_offset_rad: 23.75_f64.to_radians(),
};
let offset = eph.ayanamsha_ut1(ut1, custom)?;
println!("Mean offset: {}°", offset.mean_rad.to_degrees());
```

Built-ins: Fagan/Bradley, Lahiri, Raman, Krishnamurti, Galactic Center 0
Sagittarius, True Chitra, True Revati, True Pushya, and True Mula. The first
four preserve their historical anchor conventions while using the instance's
precession model. Stellar presets use built-in astrometry and require Earth
and Sun states from the loaded SPK. They do not require a star catalog at
runtime and do not switch to an approximate zodiac if the SPK is unavailable.
Reference-epoch models do not require a planetary state. A custom reference
always takes TT and the **mean** offset at that instant, in radians.

`ayanamsha_tt` and `ayanamsha_ut1` return mean and true offsets. The latter
offset includes longitude nutation and is subtracted from the true-of-date
cusps and angles. Whole Sign cusps start at the beginning of the *sidereal*
ascendant's sign. ARMC and the returned house geometry remain unshifted.
`sidereal_houses_tt` takes TT instead of UT1. These calls do not set a global
zodiac or change the behavior of `houses_ut1` or `houses_tt`.

Use the same `Ayanamsha` for a geocentric apparent position and longitude rate:

```rust
use rust_eph::Ayanamsha;

let mercury = eph.sidereal_position_ut1(199, ut1, Ayanamsha::Lahiri)?;
let rate = eph.sidereal_longitude_rate_ut1(199, ut1, Ayanamsha::Lahiri)?;
println!("{:.6}°, {:.8}°/day", mercury.longitude_rad.to_degrees(), rate.to_degrees());
```

The sidereal longitude is the true tropical longitude minus the true
ayanamsha; latitude, distance and light time are unchanged. The rate uses
native apparent velocity at reception, with a centered difference only for
the sidereal frame (TT ±0.001 day). A negative rate denotes retrograde motion.
Both the TT and UT1 entry points return radians per TT day. Use the
corresponding `_tt` methods when the instant is already in TT.

These methods return `Result<T, Error>`, not numeric status flags. A failed
position, unavailable stellar anchor sample, or invalid reference offset
returns an error.

### Advanced sidereal state output

`SiderealDefinition` selects an ayanamsha, output plane, and historical
precession policy for one query. For example, this uses Lahiri's original
precession convention on the fixed J2000 ecliptic:

```rust
use rust_eph::{Ayanamsha, SiderealAxes, SiderealDefinition, SiderealPlane, SiderealPrecessionPolicy};

let zodiac = SiderealDefinition {
    ayanamsha: Ayanamsha::Lahiri,
    plane: SiderealPlane::J2000Ecliptic,
    precession: SiderealPrecessionPolicy::ReferencePrecession,
};
let state = eph.sidereal_coordinates_tt(301, tt, zodiac, SiderealAxes::Zodiac, Default::default())?;
let coordinates = state.spherical()?;
```

The advanced API follows Taiyin's generic coordinate output: of-date
sidereal coordinates are on its **mean** ecliptic. `TrueEquator` and
`MeanEquator` return **tropical** equatorial coordinates, just like Taiyin's
equatorial selector. `State` holds Cartesian position and velocity, and
`spherical()` gives longitude, latitude, distance and all three rates.
`sidereal_houses_at_with_definition` accepts the same zodiac definition.
Use `sidereal_houses_tt_with_definition_and_rates` or its UT1 variant for
all cusp and axis rates, sampled ±1 s in the input time scale. A Whole Sign
jump or unavailable neighboring sample leaves the central chart valid and
returns `None` for the rates.
These calls do not change the instance's models or the simpler sidereal APIs.

### Explicit reference-epoch projection

Use `ProjectedReferenceEpoch` for the equivalents of Swiss Ephemeris's
optional `SE_SIDM_USER` projections. Existing `ReferenceEpoch` values still
use the traditional convention. The reference epoch is always TT, and the
reference offset is the mean tropical minus sidereal longitude, in radians.

```rust
use rust_eph::{Ayanamsha, HouseSystem, JulianDate, SiderealProjection};

let zodiac = Ayanamsha::ProjectedReferenceEpoch {
    reference_tt: JulianDate::from_jd(2_451_545.0)?,
    mean_offset_rad: 23.75_f64.to_radians(),
    projection: SiderealProjection::ReferenceEcliptic,
};
let moon = eph.sidereal_position_ut1(301, ut1, zodiac)?;
let moon_rate = eph.sidereal_longitude_rate_ut1(301, ut1, zodiac)?;
let houses = eph.sidereal_houses_ut1(ut1, longitude, latitude, HouseSystem::Placidus, zodiac)?;
```

| Projection | Swiss option | What changes |
| --- | --- | --- |
| `EclipticOfDate` | `ECL_DATE` | Measures the offset on the observation date's ecliptic; retains that plane. |
| `ReferenceEcliptic` | `ECL_T0` | Positions, rates and house angles use the mean ecliptic of the reference epoch. |
| `SolarSystemPlane` | `SSY_PLANE` | Positions, rates and house angles use the conventional solar-system invariable plane. |

The last two are full three-dimensional transforms: latitude may change,
including the latitude of a lunar node projected from the ecliptic of date.
The offsets returned by `ayanamsha_tt` remain ecliptic-of-date diagnostics,
not a recipe for applying either fixed-plane transform. Fixed-plane houses use
the selected plane's intersection with the true equator and return the auxiliary
geometry used for the calculation. Like Swiss, their Whole Sign cusps are
snapped in that auxiliary geometry *before* the shift of the zodiac zero;
they need not be multiples of 30° in the returned coordinates. Of-date Whole
Sign cusps still snap in the output zodiac. Undefined houses still return an
error rather than switching to another system.
At the reference epoch the fixed-plane house geometry uses a signed angle
from the plane intersection, without switching its sign at the anchor date.
It does not reproduce the Swiss 3.00.01 cusp discontinuity around `ECL_T0`.

For the optional comparison against Swiss 3, the C adapter links to Swiss
only in the test executable. `DE441_OPM2_SHARDS` is the `opm2/shards` directory
from the full DE441 OPM2 package.

```sh
cc -std=c11 -O2 -I "$SWISS_SRC" tests/sidereal_projection_oracle.c \
    "$SWISS_LIB" -lm -o /tmp/sidereal-projection-oracle
SIDEREAL_PROJECTION_ORACLE=/tmp/sidereal-projection-oracle \
    SWISS_EPHE_PATH=/path/to/se3 DE441_OPM2_SHARDS=/path/to/opm2/shards \
    cargo test --lib projected_ayanamsha_against_swiss3 -- --ignored --nocapture
```
Neither the projection APIs nor the advanced state API substitutes another
reference plane on failure.

## Fixed stars

Mount a TSC1 v1 catalog in a named source to use `eph.star(name)`, or load it
directly as below. Taiyin's `stars-bright-v5.tsc1` lite catalog accepts names and
aliases such as `Spica` and `角宿一`. RustEph neither bundles a catalog nor
searches for one automatically.

For a hand-written Taiyin TSF1 v1 catalog, use `StarCatalog::load_tsf1(path)`,
`StarCatalog::from_tsf1(text)`, or mount the file with `FileType::Tsf1`.
The loader compiles it into memory and uses the same alias and astrometry
lookup as TSC1. See the [two-star TSF1 example](../tests/fixtures/manual-stars.tsf1).

```rust
use rust_eph::{ApparentFrame, Ephemeris, JplRelease, JulianDate, StarCatalog};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut eph = Ephemeris::load_opm2_parts(
        ["sun.opm2", "emb.opm2", "moon.opm2"],
        JplRelease::De441,
    )?;
    let stars = StarCatalog::load_tsc1("stars-bright-v5.tsc1")?;
    let spica = stars.find("角宿一")?; // "Spica" also works.
    let tt = JulianDate::from_parts(2_460_310, 0.5)?;
    let place = eph.star_apparent_tt(spica.astrometry, tt, ApparentFrame::TrueEquatorOfDate)?;
    println!("RA = {} rad, Dec = {} rad", place.longitude_rad, place.latitude_rad);
    Ok(())
}
```

You can pass a `StarAstrometry` directly instead: ICRF right ascension and
declination in radians, a TDB catalog epoch, proper motion μα* = (dα/dt) cos δ
and μδ in mas/Julian year, parallax in mas, and radial velocity in km/s
(positive for recession). The standalone `barycentric_state_tdb` method
returns the propagated inertial position and velocity without an ephemeris.
Zero parallax uses Taiyin's nominal 10⁹ AU direction distance; it is not
a distance measurement. Use zero for an unknown radial velocity.

Apparent positions use that linear three-dimensional space motion, observer
parallax, solar deflection and aberration. No separate stellar light time is
applied to catalog astrometry. For a specific site, use `star_topocentric_at`
or `star_horizontal_at` with explicit UT1 and TT; their `_ut1` variants use
the selected ΔT model. Horizontal altitudes are unrefracted. An unknown alias
or missing Earth/Sun coverage is an error. Barnard's Star is not in the lite
catalog; pass its astrometry or opt in to a catalog containing HIP 87937.

Use `star_apparent_state_tt` (or `_ut1`) for Cartesian apparent velocity
and `state.spherical()` for angular and radial rates. For the fixed-star
counterpart of Taiyin's observed UT1 API, use `star_observed_motion_ut1`,
which returns the horizon and refracted rates for a simple WGS84 site.
`StarMotionOptions` selects the stellar corrections independently; unlike
planets, no mode applies another light-time delay to a catalogue star.

The `star_apparent_positions_tt` and `star_apparent_states_tt` batches
(also UT1 and explicit TDB) accept both `StarTarget::Astrometry` and
`StarTarget::Name` in the same slice. Name lookup uses the mounted catalog;
failed lookups are kept in their original rows.

Use `search_star_rise_set_ut1` for the first rise or set in a UT1 window.
It accepts the same `HorizonOptions` as the body search, with `Disc::Center`:
set the horizon altitude and choose whether to apply refraction. At high
latitudes the result can be `AboveHorizon` or `BelowHorizon` rather than an
event. `search_star_meridian_transit_ut1` finds the first upper or lower
transit, even below the horizon. It follows Taiyin's fixed-star convention:
GAST plus site longitude minus geocentric apparent right ascension, without
refraction. The event also reports the unrefracted topocentric coordinates.

### Lunar occultations of fixed stars

Pass the same astrometry to `search_geocentric_lunar_star_occultation_ut1`
or `search_local_lunar_star_occultation_ut1`. The geocentric search tests
the apparent disks from Earth's center, not from a point anywhere on Earth.
The local search takes a WGS84 site; it returns the geometric event even if
part or all of it is below the horizon. It does not use polar motion,
refraction, or terrain. These entry points use a circular lunar limb.

```rust,ignore
use rust_eph::{GeodeticObserver, JulianDate, StarOccultationOptions};

let star = stars.find("Spica")?.astrometry;
let start = JulianDate::from_jd(2_460_310.5)?;
let site = GeodeticObserver::wgs84(76.0281623659_f64.to_radians(), 61.2488816605_f64.to_radians(), 0.0);
let search = eph.search_local_lunar_star_occultation_ut1(star, start, site, StarOccultationOptions::default())?;
if let Some(event) = search.event {
    println!("{:?} to {:?}", event.ingress_ut1, event.egress_ut1);
}
```

The fixed-star search follows Taiyin: geocentric conjunction seeds, a
latitude gate, golden-section minimum separation, then bracketed outer
contacts against a smooth **1737.4 km** lunar radius. A star is a point
source and has no two inner contacts. The start is strict at maximum,
not at ingress. Set `direction` to `Backward` for the previous event,
or `one_candidate` to probe just the first conjunction. Missing coverage
is an error, not a reason to try a different source.

### Lunar occultations of planets

Supply the target's NAIF ID and spherical radius in kilometres. For example,
this searches for a local occultation of Saturn using a DE441 OPM2 shard with
the Saturn system barycenter (`6`). For Saturn's physical center use `699`
and explicitly load the corresponding center-of-body product. The search
does not substitute a barycenter or switch to another ephemeris.

```rust,ignore
use rust_eph::{BodyOccultationOptions, GeodeticObserver, JulianDate};

let start = JulianDate::from_jd(2_460_310.5)?;
let site = GeodeticObserver::wgs84(101.0409276906_f64.to_radians(), -61.7913652289_f64.to_radians(), 0.0);
let search = eph.search_local_lunar_body_occultation_ut1(6, 58_232.0, start, site, BodyOccultationOptions::default())?;
if let Some(event) = search.event {
    println!("{:?}", event.contacts); // C1, optional C2/C3, C4 (UT1)
}
```

Use `search_geocentric_lunar_body_occultation_ut1` for the view from Earth's
center. C1 and C4 are external contacts. C2 and C3 are present only when one
disk is completely inside the other; a zero-radius target is a point and has
no separate internal contacts. Both searches use a smooth 1737.4 km lunar
radius and the Taiyin minimum and contact solvers. The local API returns
geometric contacts even below the horizon; no terrain, refraction or lunar
limb profile is applied.

For type selection, call `search_lunar_star_occultation_ut1` or
`search_lunar_body_occultation_ut1` with `LunarOccultationFilter`. The filters
are **ORed**: selecting `total` and `central` accepts any event in either category.
An empty filter accepts all events. The observer argument is `None` for the
geocentric view or `Some(site)` for a local event. `one_candidate` still stops
after the first conjunction, even if a filter rejects the event there.

To account for lunar topography, load a TLL1 file once and pass it to
`search_lunar_star_occultation_ut1_with_limb` or
`search_lunar_body_occultation_ut1_with_limb` after the filter. These use the
same conjunction seed, then maximize the topographic overlap margin and
refine the contacts using the direction-dependent lunar radius. A missing
grid sample is an error; there is no fallback to the circular limb. The
corrected contact times can be supplied to the existing visibility APIs;
ground tracks and maps still use the circular limb.

Both event types expose `event.phenomena()` without another ephemeris lookup.
For the fraction of the target actually covered, use `occulted_fraction` (0–1).
Taiyin's uncapped `obscuration` uses the disk area ratio when one disk is
wholly inside the other; it can exceed 1 during a total occultation.

### Local occultation visibility

Pass an event from the **local** search and the same observing site to
`lunar_star_occultation_visibility_ut1` or `lunar_body_occultation_visibility_ut1`.
The result keeps the original contact times and reports Moon, target and Sun
altitude/azimuth there, along with visible subintervals of C1–C4.

```rust,ignore
use rust_eph::Refraction;

if let Some(event) = search.event {
    let visibility = eph.lunar_body_occultation_visibility_ut1(&event, site, Refraction::None)?;
    for interval in visibility.visible_intervals {
        println!("{:?} to {:?}", interval.begin_ut1, interval.end_ut1);
    }
}
```

Visibility tests the centers of the Moon and target against the horizon;
`dark_intervals` additionally require the Sun's center below it. This is not
a twilight, terrain or naked-eye detectability model. Pass a `Refraction`
model with explicit weather to use refracted center altitudes; by default
`Refraction::None` leaves them unrefracted. Like Taiyin, the visibility solver
brackets crossings on a five-minute grid. A below-horizon maximum does not
discard visible portions before or after it.

### Occultation ground tracks

Pass a reference UT1 epoch (normally the search result's `maximum_ut1`) to
`lunar_star_occultation_ground_track_ut1` or `lunar_body_occultation_ground_track_ut1`.
Use the same target, target radius (for a planet), and `OccultationPlace` as
the original search. The center-line edges are Earth-limb crossings of the
Moon–target axis, not contacts as seen from a particular observer.
The path endpoints are the ellipsoid tangencies themselves, not the last
points at which the axis still intersects the Earth.

```rust,ignore
use rust_eph::OccultationPlace;

if let Some(track) = eph.lunar_body_occultation_ground_track_ut1(
    1, 2_439.7, event.maximum_ut1, OccultationPlace::default(),
)? {
    println!("{} center points, {} outer limit pairs", track.center_line.len(), track.outer_limits.len());
    if let Some(polygon) = track.visible_region_polygon() {
        println!("{} vertices", polygon.vertices.len());
    }
}
```

Taiyin's geometry samples up to 16 center points and pairs outer limits on
opposite sides of the track. `None` means the axis misses Earth at the
reference epoch; a noncentral occultation may still be seen from some sites.
`track.visible_region_polygon()` stitches the north limit in time order and
the south limit in reverse. Two complete limit pairs are required. The ring
closes implicitly, without repeating the first vertex, as in Taiyin. Its
longitudes continue across the antimeridian and may exceed ±180°; its bounds
use those same unwrapped longitudes. This is the smooth-limb footprint, not
a local horizon or twilight visibility test. It requires no new ephemeris lookup.

If you also want the surface location and local conditions, use
`lunar_star_occultation_where_ut1` or `lunar_body_occultation_where_ut1`.
These report the axis intersection for a central event, or the point on the
reference ellipsoid nearest the Moon–target axis for a noncentral one. The
result includes the local disk geometry and horizon sample. Noncentral
events have a point, but no center line or polygon. The supplied refraction
model only affects that horizon sample; it never moves the path.

## Lunar nodes and mean Black Moon

```rust
use rust_eph::{Ayanamsha, LunarPoint, LunarPointFrame};

let north_node = eph.lunar_point_ut1(
    LunarPoint::TrueAscendingNode,
    ut1,
    LunarPointFrame::TrueEclipticOfDate,
)?;
println!("North node: {:.6}°", north_node.longitude_rad.to_degrees());

let lilith = eph.lunar_point_ut1(
    LunarPoint::MeanApogee,
    ut1,
    LunarPointFrame::Sidereal(Ayanamsha::Lahiri),
)?;
println!("Mean Lilith: {:.6}°", lilith.longitude_rad.to_degrees());
```

`lunar_point_tt` also accepts TT directly. Each call returns longitude,
latitude, and signed longitude rate (radians per TT day), with no physical
distance. Select either tropical ecliptic of date (mean or true) or pass the
same sidereal ayanamsha as for planets and houses.

The **true** ascending and descending nodes are the intersection of the
instantaneous, geocentric lunar orbital plane from the loaded SPK with the
selected model's mean ecliptic of date. The true-ecliptic output refers the
longitude to the true equinox; it does not apply light time, aberration or
deflection. The **mean** nodes use the IERS 2003 mean ascending node;
`MeanApogee` is Taiyin's Delaunay mean Black Moon, not the instantaneous
apoapsis or an interpolated natural apogee. These mean directions do not
use the SPK unless the requested sidereal preset needs a stellar apparent
direction. Ascending and descending nodes are 180° apart.

The rate uses the centered ±30 s and ±60 s stencil. True nodes return an
error if a required sample falls outside SPK coverage: no extrapolation,
one-sided derivative, or substitution of the mean node.

For the physical lunar apogee use `lunar_apogee_tt` or `lunar_apogee_ut1`.
`LunarApogeeModel::OsculatingGeometric` uses the selected source's instantaneous
geocentric lunar state and acceleration;
`OsculatingApparent(corrections)` uses the corrected state instead.
`FittedDe441` uses Taiyin's fixed DE441 fit, irrespective of the loaded
source. Its output is explicitly marked extrapolated outside its fit range
(JD −3100015.5 to 8000016.5 TT). The return value includes latitude,
longitude, distance in kilometres, and their rates per TT day. These are
separate choices; a missing source or derivative never selects another apogee.

## Planetary phase, elongation and apparent diameter

Use `apparent_magnitude_tt` or `apparent_magnitude_ut1` for Taiyin's empirical
visual magnitude of the Sun, Moon, major planets and Pluto before atmospheric
extinction. The model includes the Moon's distinct waxing and waning curves,
Mars's rotational and seasonal corrections, Saturn's rings, and Uranus's
latitude-dependent brightness. Lunar photometry samples the phase an hour
on either side, so coverage is required at those epochs too. The caller may
explicitly supply a planet barycenter as a positional proxy for the same
photometric model; the evaluator never substitutes that ID for a missing
physical center.

```rust
let venus = eph.phenomena_ut1(299, ut1, 6_051.8)?; // NAIF target, UT1, radius in km
println!("Phase angle: {:.6}°, illuminated: {:.3}%",
    venus.phase_angle_rad.to_degrees(), 100.0 * venus.illuminated_fraction);
println!("Solar elongation: {:.6}°, diameter: {:.3} arcsec",
    venus.solar_elongation_rad.to_degrees(),
    3600.0 * venus.apparent_diameter_rad.to_degrees());
```

`phenomena_tt` accepts TT directly. Both calls return geocentric values.
Elongation is the apparent Sun–body separation at Earth; phase angle is at
the body in the triangle formed by the apparent Sun and body vectors, each
with its own light-time correction. This matches Taiyin and is not a
separate light-time solution for sunlight traveling to the body. The Sun
itself returns phase angle 0, illuminated fraction 1, and elongation 0.

Supply the spherical radius in **kilometers**. It affects only the diameter,
`2 × asin(radius / geocentric range)`; the API does not
infer a size from the target, include Saturn's rings, or compute magnitudes.
Invalid radii, an observer on or inside the sphere, missing targets, and
out-of-coverage times are errors. A target such as `499` (Mars center) is
never silently substituted with `4` (Mars system barycenter).

For the Moon, `horizontal_parallax_rad` is the WGS84 equatorial horizontal
parallax from the instantaneous geometric Earth–Moon distance. The apparent
diameter still uses the light-time-corrected range. For parallax alone, use
`lunar_horizontal_parallax_tt` or `_ut1`; these do not need a solar state.

## Choosing precession and nutation

Set either model on the existing `Ephemeris` instance before computing houses
or true-of-date apparent positions. Each setter leaves the other model alone:

```rust
use rust_eph::{NutationModel, PrecessionModel};

eph.set_precession_model(PrecessionModel::Iau2006);
eph.set_nutation_model(NutationModel::Iau2000A);
```

Choose any of `Vondrak2011`, `Iau2006`, `Iau2000`, `Iau1976` or
`Newcomb1895` for precession and any of `Iau2000B`, `Iau2000A` or
`Iau1980` for nutation. The mean obliquity comes from the selected
precession. P03 adjustments to IAU 2000A apply only with IAU 2006.
The default remains `Vondrak2011` and `Iau2000B`; there is no additional
flag, and no automatic substitution of another model.

Houses, horizontal coordinates, and the standalone
`eph.greenwich_apparent_sidereal_time(ut1, tt)` use **ERA(UT1) − EO(TT)**.
The EO uses the same equator and equinox as true-of-date apparent positions.
The four standard pairings match ERFA: IAU 1976/1980 (`gst94`),
IAU 2000/2000A (`gst00a`), IAU 2000/2000B (`gst00b`), and
IAU 2006/2000A (`gst06a`). For the older one-date `gst94` and `gst00b`
conventions, use identical numerical inputs to reproduce that behavior.
With distinct dates, rotation stays on UT1 and the celestial origin on TT.

Other choices do **not** borrow the IAU 2006 CIO locator series.
They use an integrated mean pole (Vondrák Table 9 as a corrected predictor
for that model), the actual selected nutation, and a fast approximation
for the small nutational contribution to the CIO locator. A local cache
reuses the mean-pole integration for nearby dates. The pole itself is not
approximated by a different nutation model.

The Vondrák paper's ±200,000-year range is for **precession**, not for
nutation, UT1 or apparent positions; it does not extend RustEph's
`JulianDate` or SPK coverage. For the default pair, the fast locator
differed from direct integration of the same pole by about **0.015 mas**
at ±24.27 years and at most **0.631 mas** at the sampled ±2,000.27 years.
Those are sampled implementation differences, not physical accuracy bounds.
The orientation selection does not change ICRF positions, SPK selection,
the ΔT policy, or apply observed EOP corrections.

## Verification

GitHub Actions runs the self-contained `cargo test --locked` suite on Linux,
macOS and Windows. The external data and C++ oracles are opt-in and are not
downloaded by that workflow.

The 0.1.0 package was also tested with default features and with
`--no-default-features` on macOS, Arch Linux, and native Windows. The Windows
package run used the GNU Rust target and the Rust toolchain's bundled LLD,
not an MSVC runtime test. The checks included BSP, memory-mapped OPM2, and
gzip-wrapped OPM2 reads.

To compare the built-in series, internal Pluto/Sun joins and state derivatives
against the original C++ implementation, and apparent positions against DE441:

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" tests/semi_analytic_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -o /tmp/rusteph-semi-analytic
DE441_BSP=/path/to/de441.bsp RUSTEPH_SEMI_ANALYTIC_ORACLE=/tmp/rusteph-semi-analytic \
    cargo test --release --locked --lib matches_taiyin_and_measures_against_de441 -- --ignored --nocapture
DE441_BSP=/path/to/de441.bsp \
    cargo test --release --locked --test semi_analytic_de441 -- --ignored --nocapture
```

To verify explicit position options, stellar velocity, advanced sidereal
output, and the complete eclipse map product using Taiyin's public APIs:

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" tests/position_map_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_astrology_extension.a" \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -o /tmp/rusteph-position-map
DE441_OPM2_SHARD=/path/to/600y DE442_OPM2_BUNDLE=/path/to/de442-full \
    TAIYIN_LITE_TSC1=/path/to/stars-bright-v5.tsc1 \
    RUSTEPH_POSITION_MAP_ORACLE=/tmp/rusteph-position-map \
    cargo test --release --locked --test position_map_opm2 -- --include-ignored --nocapture
```

Set `TLL1_PATH` to the Kaguya profile to add the profiled hybrid map case.
The same suite checks lunar horizontal parallax, ordered body/star batches
with a failed row, and advanced sidereal cusp and axis rates at Whole Sign
boundaries against Taiyin. It also checks Koch's explicit approximation,
observed batches, a physical-planet/barycenter pair, and a two-element TKE1
orbit at both sides of its element switch.
Custom house callbacks are compared in both TT and UT1 on both bundles,
and DE442 also runs apparent and geometric state checks near both ends
of the bundle and at modern dates.

To compare cusp and axis rates, lunar phase batches, fast solar meridian
transits, partial solar eclipse contact curves, historical calendar dates,
and TSF1 against Taiyin:

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" tests/remaining_parity_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_astrology_extension.a" \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -o /tmp/rusteph-remaining-parity
DE441_OPM2_SHARD=/path/to/600y LUNA_REMAINING_PARITY_ORACLE=/tmp/rusteph-remaining-parity \
    cargo test --release --locked --test remaining_parity_opm2 -- --include-ignored --nocapture
```

To verify the visual magnitude models on the same DE442 and physical-center
kernels, compile the Taiyin oracle below. The satellite directory must
contain `mar099.bsp`, `jup365.bsp`, `sat441.bsp`, `ura111xl-799.bsp`,
`nep097.bsp`, and `plu060.bsp`. Neither implementation substitutes
barycenters for these test targets.

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" tests/magnitude_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -o /tmp/rust-eph-magnitude
DE442_BSP=/path/to/de442.bsp MAGNITUDE_SATELLITE_BSP_DIR=/path/to/satellites \
    RUST_EPH_MAGNITUDE_ORACLE=/tmp/rust-eph-magnitude \
    cargo test --release --locked --test magnitude_de442 -- --ignored --nocapture
```

For instantaneous twilight visibility, use the same DE441 OPM2 shard and
TSC1 lite catalog for both libraries. The oracle compares Venus and Sirius
with both profiles, measured extinction, derived extinction, moonlight,
and measured sky background.

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" tests/heliacal_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -o /tmp/rust-eph-heliacal
DE441_OPM2_SHARD=/path/to/600y TAIYIN_LITE_TSC1=/path/to/stars-bright-v5.tsc1 \
    RUST_EPH_HELIACAL_ORACLE=/tmp/rust-eph-heliacal \
    cargo test --release --locked --test heliacal_opm2 --test heliacal_search_opm2 \
    -- --ignored --nocapture
```

The fixed-star comparison is opt-in. It exercises Spica and Barnard's Star,
two observing sites, and eight epochs from 1850 to 2350. Taiyin and RustEph
use the same DE441 OPM2 files and both the TSC1 and direct-astrometry paths.
Swiss 3 uses its own DE441 compressed ephemeris and `sefstars.txt`; the
test also feeds its two ICRS records directly to RustEph to separate catalog
differences from calculation differences.

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" -I "$TAIYIN_SRC/src" -I "$SWISS3_SRC" \
    tests/fixed_star_oracle.cpp "$TAIYIN_BUILD/libtaiyin_ephemeris.a" \
    "$SWISS3_BUILD/libswe.a" -pthread -o /tmp/luna-fixed-star-oracle
DE441_OPM2_SHARD=/path/to/de441-opm2 \
    TAIYIN_LITE_TSC1=/path/to/stars-bright-v5.tsc1 \
    TAIYIN_FULL_TSC1=/path/to/stars-hipparcos-gaia.tsc1 \
    SWISS3_EPHE_PATH=/path/to/swiss3/ephe \
    LUNA_FIXED_STAR_ORACLE=/tmp/luna-fixed-star-oracle \
    cargo test --release --test fixed_stars_de441 -- --ignored --nocapture
```

The fixed-star horizon and transit comparison uses the same DE441 OPM2 and
TSC1 inputs. It includes refracted and geometric crossings, raised horizons,
and circumpolar stars both above and below the horizon.

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" tests/star_visibility_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -o /tmp/rust-eph-star-visibility
DE441_OPM2_SHARD=/path/to/600y TAIYIN_LITE_TSC1=/path/to/stars-bright-v5.tsc1 \
    RUST_EPH_STAR_VISIBILITY_ORACLE=/tmp/rust-eph-star-visibility \
    cargo test --release --locked --test star_visibility_opm2 -- --ignored --nocapture
```

To verify lunar occultation contacts, substitute
`tests/star_occultation_oracle.cpp` in that command, linking those same
Taiyin and Swiss libraries. Set `LUNA_OCCULTATION_ORACLE` to the compiled
executable and run `cargo test --release --test star_occultation_de441 --
--ignored --nocapture` with the same catalog and data variables. The test
checks Taiyin on identical OPM2 and catalogs, and independently solves
contacts from Swiss 3 positions with a matched lunar radius. For fixed
sites it also checks the native Swiss local occultation contacts, which
use a different effective lunar radius.

For planets, compile `tests/body_occultation_oracle.cpp` with those same
include paths and libraries. Set `LUNA_BODY_OCCULTATION_ORACLE` to that
executable, `DE441_OPM2_SHARD` to the major-body shard, `DE441_OPM2_COB` to
the directory with the Jupiter and Saturn center-of-body files, and
`SWISS3_EPHE_PATH` to the Swiss 3 data directory. Run
`cargo test --release --test body_occultation_de441 -- --ignored --nocapture`.
It checks C1–C4 against Taiyin on the same OPM2 files, then independently
solves each contact from Swiss 3 positions with the same radii. The native
Swiss search is checked separately for local sites: its global occultation
API searches for an event anywhere on Earth, not a view from Earth's center.

For local visibility, compile `tests/occultation_visibility_oracle.cpp` with
Taiyin's headers and static library only. Set `LUNA_OCCULTATION_VISIBILITY_ORACLE`
to that executable and keep `DE441_OPM2_SHARD` and `TAIYIN_LITE_TSC1` set.
Run `cargo test --release --test occultation_visibility_opm2 -- --ignored --nocapture`
to compare both engines' horizon and darkness windows at the same contact epochs.

For center and outer tracks and the map ring, compile `tests/occultation_ground_track_oracle.cpp`
with Taiyin's headers and static library. Set `LUNA_OCCULTATION_GROUND_TRACK_ORACLE`
to that executable and use the same `DE441_OPM2_SHARD`, `DE441_OPM2_COB` and
`TAIYIN_LITE_TSC1` inputs as above. Run
`cargo test --release --test occultation_ground_track_opm2 -- --ignored --nocapture`.

On the same DE441 BSP, the Rust and C++ public searches matched 85 eclipse
results, including remote dates and all four eclipse kinds. Their largest
sampled differences were **0.830 ms** for a contact and **28 µs** for
greatest eclipse. The separate test feeding 115 identical Meeus seeds to
both geometry solvers found a maximum contact difference of **0.831 ms**.
The Meeus filter agreed on all 1,204 sampled lunations; with C++ floating-point
contraction disabled, the seed times also matched exactly on the tested host.

```sh
c++ -std=c++11 -O3 -DNDEBUG -I "$TAIYIN_SRC/include" -I "$TAIYIN_SRC/src" \
    tests/solar_seed_oracle.cpp "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -o /tmp/luna-solar-seed
DE441_BSP=/path/to/de441.bsp LUNA_SOLAR_SEED_ORACLE=/tmp/luna-solar-seed \
    cargo test --release --lib solar_eclipse::tests -- --include-ignored --nocapture
```

For local eclipses, the same DE441 OPM2 shard is supplied to both engines.
Across seven local events (including a below-horizon maximum) and two misses,
the largest differences on the tested host were **29.7 µs** for local maximum
and **2.4 µs** for a contact. These are implementation differences, not
physical predictions of contact accuracy. The adapter uses Taiyin's public
API for daylight cases and omits visibility clipping for the geometric
below-horizon comparisons.

```sh
c++ -std=c++11 -O3 -DNDEBUG -I "$TAIYIN_SRC/include" -I "$TAIYIN_SRC/src" \
    tests/solar_local_oracle.cpp "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -o /tmp/luna-solar-local
DE441_OPM2_SHARD=/path/to/de441-opm2 LUNA_SOLAR_LOCAL_ORACLE=/tmp/luna-solar-local \
    cargo test --release --test solar_local_de441 -- --ignored --nocapture
```

The next-local oracle also checks eclipse kind, contact clipping, and the
visible maximum (including at sunrise and sunset) against Taiyin's public
search. On the same OPM2 data, use the same variables and run
`cargo test --release --test solar_local_search_de441 -- --ignored --nocapture`.
In ten test windows, the largest differences were **49.1 µs** at geometric
and visible maximum, and **1.05 µs** for a contact. These are implementation
differences, not physical accuracy. The tests include the annular eclipse
in Albuquerque and a partial eclipse in Sisimiut whose fourth contact
remains visible after sunrise even though sunset was the first crossing
in the search window.

The Besselian oracle compares exact elements, fitted coefficients and
residuals, off-grid evaluation, and the standalone TT/UT1 boundaries on
the same DE441 OPM2. It includes total, annular, hybrid, and partial eclipses,
a `mu_deg` wrap at 360°, and an annular core straddling the date line.

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" tests/solar_besselian_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -o /tmp/rust-eph-besselian
DE441_OPM2_SHARD=/path/to/de441-opm2 RUST_EPH_BESSELIAN_ORACLE=/tmp/rust-eph-besselian \
    cargo test --release --locked --test solar_besselian_opm2 -- --ignored --nocapture
```

For geographic paths the public APIs were compared on the same DE441 OPM2
files for the 2024 total, 2023 annular, and 2023 and 2013 hybrid eclipses.
The independent solves used the expected integer grids and returned equal
point counts for all three central curves in each case, despite differences
of up to **0.535 ms** at a global contact. On identical event epochs, all
**15,006** central points agreed within **1.65 × 10⁻⁸ degrees** in either
coordinate on the tested host.

The same comparison covered both penumbral limits and the partial eclipses
of March and September 2025, which have only one limit each. Across
**5,431 penumbral points**, the independently solved curves matched within
**0.42 µs** in time and **1.02 × 10⁻⁷ degrees** in either coordinate. These
measure agreement between implementations, not the physical accuracy of the
path.

For the sunrise/sunset branches, **2,546 points** agreed with Taiyin's
public path on the same DE441 OPM2 files within **0.42 µs** and
**1.63 × 10⁻⁷ degrees**. The comparison includes shallow partial eclipses,
single-sided penumbral limits, and branches reaching the polar region or
crossing the antimeridian. It checks the order of the seam connectors too.

The closed map comparison covers seven eclipses (total, annular, two hybrids
and three partials) at 32–4096 samples, plus a lunation without an eclipse.
Counts, boundary order, and closing vertices matched across **25,880**
vertices. Given the same event epochs, TT/UT1 agreed within **42 ns** and
both coordinates within **1.7 × 10⁻⁸ degrees**. With independently solved
contacts, the largest difference was **0.536 ms** and **2.19 × 10⁻⁴ degrees**
on the 2023 annular core boundary, where the two global solvers' C1 epochs
already differ by 0.534 ms.

```sh
c++ -std=c++11 -O3 -DNDEBUG -I "$TAIYIN_SRC/include" -I "$TAIYIN_SRC/src" \
    tests/solar_path_oracle.cpp "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -o /tmp/luna-solar-path
DE441_OPM2_SHARD=/path/to/de441-opm2 LUNA_SOLAR_PATH_ORACLE=/tmp/luna-solar-path \
    cargo test --release --lib solar_eclipse::route -- --ignored --nocapture
```

The OPM2 evaluator was checked against Taiyin's C++ OPM2 route on the same
51 DE441-derived shards and 59,400 geometric states. The maximum position
difference was **3.94 mm** and the maximum velocity difference
**6.28 × 10⁻¹⁴ km/s**. A separate comparison against Python `jplephem` reading the
original DE441 BSP measured a maximum sampled geocentric directional
difference of **0.002342 arcsec** across the ten major bodies; this is the
product's compression residual, not a decoder error or a full-range bound.

The J2000 shard regression also checks each native body plus composed routes
and epochs at or near internal seams. It requires an external local build:

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" tests/opm2_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -o /tmp/luna-opm2-oracle
DE441_OPM2_SHARD=/path/to/shard-025-jd-2382295 LUNA_OPM2_ORACLE=/tmp/luna-opm2-oracle \
    cargo test --release --test opm2_de441 -- --ignored --nocapture
```

`cargo test` runs self-contained tests, including both byte orders, seam and
endpoint selection, derivative evaluation, and no fallback after an I/O error.
It also checks published ERFA GST fixtures, cache boundaries, and the
mixed locator against direct integration. For deeper locator checks and
an independent GAST/true-equator comparison against ERFA and Taiyin:

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" -I "$TAIYIN_SRC/src" \
    -I "$ERFA_INCLUDE" tests/earth_orientation_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" "$ERFA_LIB" -o /tmp/luna-earth-oracle
LUNA_EARTH_ORIENTATION_ORACLE=/tmp/luna-earth-oracle \
    cargo test --release --lib earth_orientation::tests -- --include-ignored --nocapture
```

On the test grid (all 15 pairings and the same-date and split-date
conventions at nine epochs), the maximum GAST difference was about
0.0000061 arcsec against the appropriate ERFA or Taiyin reference.

To verify solar/lunar longitude events, phases, nodes, and window boundaries
against Taiyin using the **same original DE441 BSP**:

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" -I "$TAIYIN_SRC/src" \
    tests/lunar_event_oracle.cpp "$TAIYIN_BUILD/libtaiyin_ephemeris.a" \
    -o /tmp/luna-event-oracle
DE441_BSP=/absolute/path/to/de441.bsp LUNA_EVENT_ORACLE=/tmp/luna-event-oracle \
    cargo test --release --test lunar_events_de441 -- --ignored --nocapture
```

The C++ oracle calls Taiyin's longitude and lunar-phase search functions.
For apparent lunar nodes it separately brackets zero latitude using Taiyin's
apparent positions. The test oracle explicitly selects Taiyin's DE441 ΔT
model for UT1 comparisons.
Coverage errors at the two ends of the BSP are compared against raw Taiyin
positions, since Taiyin's bounded event API can report those as no event.
Across 145 interior TT/UT1 queries, the largest event-time difference among
the 144 matches was **0.051 ms**, and one query correctly found no event.

Global eclipse verification uses the same DE441 OPM2 files (or the same
original BSP for the lunar comparison), with the same shadow/radius and ΔT:

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" -I "$TAIYIN_SRC/src" \
    tests/lunar_eclipse_oracle.cpp "$TAIYIN_BUILD/libtaiyin_ephemeris.a" \
    -o /tmp/luna-eclipse-oracle
export LUNA_ECLIPSE_ORACLE=/tmp/luna-eclipse-oracle
export DE441_OPM2_SHARD=/absolute/path/to/600y  # sun.opm2, emb.opm2, moon.opm2
cargo test --release --test global_eclipse_queries_opm2 -- --ignored --nocapture
cargo test --release --test lunar_eclipse_de441 same_opm2_matches -- --ignored --nocapture
cargo test --release --test lunar_eclipse_de441 benchmark_same_opm2 -- --ignored --nocapture
# Optional comparison on the raw BSP:
DE441_BSP=/absolute/path/to/de441.bsp \
    cargo test --release --test lunar_eclipse_de441 same_de441_matches -- --ignored --nocapture
```

The same-OPM2 comparison matched 78 results (25 penumbral, 21 partial,
32 total, including repeated events in different time-scale windows).
Greatest eclipse differed by at most **2.9 µs**, and ingress/egress contacts
by at most **0.72 µs**. C++'s cubic contacts differed from its own direct
roots by up to **16.0 ms**; these are solver differences, not observational
accuracy. Tests also cover an ordinary full moon, exact window endpoints,
and missing ephemeris coverage.

For 69 consecutive eclipses in the modern interval, the local release
benchmark (30 warm runs, excluding file load) took a median of **4.5 ms**
in Rust and **10.4 ms** in C++. The earlier Rust full-moon/direct-contact
solver took about **276 ms** on the same workload.

In an earlier BSP comparison, switching from the Almanac lunar radius to
the mean radius changed neither classification nor greatest-eclipse time
in 78 results. The median absolute
contact shift was around one second for each contact type. Near a grazing
boundary the same radius change can move a contact farther: the largest
shift in this sample was **29.85 s** for the 2027-07-18 penumbral eclipse.

To reproduce the independent Taiyin evaluator comparison with a built Taiyin
static astronomy library:

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" tests/taiyin_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -o /tmp/luna-taiyin-oracle
DE441_BSP=/absolute/path/to/de441.bsp TAIYIN_ORACLE=/tmp/luna-taiyin-oracle \
    cargo test --release --test de441 --test apparent_de441 --test longitude_rate_de441 \
    -- --ignored --nocapture
```

The geometric oracle uses the exact same TDB seconds in both readers. The
apparent oracle uses Taiyin's correction pipeline with the same light-time,
deflection and aberration options and Taiyin's two true-of-date matrices.
Its UT1 comparison selects Taiyin's DE441 ΔT model so a model difference
is not counted as a position error. These tests compare implementations, not
the physical accuracy of the ephemeris or historical ΔT, precession and nutation models.

Local verification against the 3.31 GB merged DE441 BSP: 5,058 geometric
states and 2,200 TT/UT1 places per apparent frame. The largest ICRF Cartesian
difference was 4.08 mm; both true-of-date frames stayed below 15.2 mm in
Cartesian position and 0.000056 mas in direction. The sample includes remote
epochs near year 10000 to exercise the long-term obliquity model.

On that BSP the 2,069 true-ecliptic longitude rates differed from Taiyin's
native speed path by at most **8.66 × 10⁻¹¹ deg/day** in the local run. The
sample includes both Mercury stations in April 2024 and the Sun's passage
through 0° that March. At the start of coverage, a native rate
can succeed when the center is covered but an off-epoch sample needed by
the independent differential reference is not.

The house oracle is a separate **test-only** executable. To run it, provide
the Swiss headers and a built library exposing its internal frame functions
(a static build works), as well as Taiyin's two static libraries:

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" -I "$TAIYIN_SRC/src" -I "$SWISS_SRC" tests/house_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_astrology_extension.a" "$TAIYIN_BUILD/libtaiyin_ephemeris.a" \
    "$SWISS_LIB" -o /tmp/luna-house-oracle
DE441_BSP=/absolute/path/to/de441.bsp HOUSE_ORACLE=/tmp/luna-house-oracle \
    SWISS_EPHE_PATH=/absolute/path/to/swiss/ephe \
    cargo test --release --test houses_swiss -- --ignored --nocapture
```

Swiss 3.00.00: 588 charts with shared ARMC and true obliquity differed by at
most 0.000787 arcsec; 327 geometric and 252 cusp-arc positions differed by at
most 0.000000055 house. Running both time APIs at the same UT1 and location
without aligning the time/frame models gave a maximum cusp difference of
0.00515 arcsec across 70 modern charts. Eight undefined charts were rejected.

Selecting IAU 2006 precession and IAU 2000A nutation, and the corresponding
models in Swiss, the same 70 charts (same UT1, TT, and location) differed by at
most **0.000578 arcsec** at the cusps and **0.000194 arcsec** in ARMC.
With shared ARMC and obliquity, 40
geometric positions differed by at most **0.000000042 house**. The GAST
calculation also passes the ERFA `gst06a` reference case; the measured Swiss
differences are comparisons between implementations, not accuracy bounds.

The IAU 1976 and Newcomb models were checked on those same 70 charts,
each with both nutation choices. Swiss's IERS sidereal routine retains its
IAU 2006 sidereal polynomial even when an older precession is selected.
RustEph instead derives the equation of the origins from the selected matrix.
The first two error columns therefore measure different things.

| Precession | Max difference rotating a basis vector | Max cusp difference, direct UT1/TT | Max cusp/angle difference, shared ARMC and obliquity |
| --- | ---: | ---: | ---: |
| IAU 1976 | <0.000000001″ | 0.136″ | 0.000202″ |
| Newcomb 1895 | 0.00000489″ | 0.538″ | 0.000202″ |

The Newcomb precession port keeps Taiyin's B1850 origin, JD 2396758.0;
Swiss uses JD 2396758.2035810 for the precession angles. The true equator
rotations also pass an independent check against the Taiyin matrices and
the requested nutation series.

The same five sites and fourteen house systems were compared using all nine
sidereal presets and two custom TT anchors: **770 charts** against Swiss
3.00.00. With the same UT1 and TT, maximum differences across the cusps and
angles were 0.0134″ for historical presets, 0.0429″ for stellar presets
(True Revati), and 0.00653″ for the custom anchors. Whole Sign cusps selected
the same signs in all cases. This comparison uses Swiss's native ephemeris
and star catalog for its stellar anchors; RustEph uses the loaded DE441 and
Taiyin's astrometry. The test needs the Swiss `.se3` data and `sefstars.txt`
in `SWISS_EPHE_PATH`.

The sidereal position oracle links both libraries for comparison only:

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" -I "$SWISS_SRC" tests/sidereal_position_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_astrology_extension.a" "$TAIYIN_BUILD/libtaiyin_ephemeris.a" \
    "$SWISS_LIB" -o /tmp/luna-sidereal-position-oracle
DE441_BSP=/absolute/path/to/de441.bsp SWISS_EPHE_PATH=/absolute/path/to/swiss/ephe \
    SIDEREAL_POSITION_ORACLE=/tmp/luna-sidereal-position-oracle \
    cargo test --release --test sidereal_position_de441 -- --ignored --nocapture
```

Across 555 sidereal position and longitude-rate checks, including Mercury
before and after a station and the Sun crossing 0°:

| Reference | Max longitude difference | Max latitude difference | Max range difference | Max longitude-rate difference |
| --- | ---: | ---: | ---: | ---: |
| Taiyin, same DE441 SPK | 1.82 × 10⁻⁸″ | 1.60 × 10⁻⁸″ | 2.87 mm | 2.91 × 10⁻¹¹ deg/day |
| Swiss 3.00.01, native files and star catalog | 0.0439″ | 0.000532″ | 15.8 km | 5.31 × 10⁻⁷ deg/day |

The largest Swiss range difference occurred for Neptune at a range of
4.64 billion km. Differentiating Swiss's longitudes independently also gave
agreement within 3.65 × 10⁻⁷ deg/day. These are observed differences for the
sample, not accuracy bounds.

The lunar-point comparison uses the same DE441 BSP for RustEph and Taiyin,
and Swiss's native `.se3` data for the Swiss true nodes. Both references
are evaluated at the same TT; the true nodes are geometric (`TRUEPOS`).

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" -I "$SWISS_SRC" tests/lunar_points_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_astrology_extension.a" "$TAIYIN_BUILD/libtaiyin_ephemeris.a" \
    "$SWISS_LIB" -o /tmp/luna-lunar-points-oracle
DE441_BSP=/absolute/path/to/de441.bsp SWISS_EPHE_PATH=/absolute/path/to/swiss/ephe \
    LUNAR_POINTS_ORACLE=/tmp/luna-lunar-points-oracle \
    cargo test --release --test lunar_points_de441 -- --ignored --nocapture
```

Across 570 cases from 1970 to 2024 (38 epochs × 5 points × 3 frames),
including the ascending mean node's retrograde 0° crossing:

| Point | Max longitude difference vs Taiyin | Max longitude-rate difference vs Taiyin | Max longitude difference vs Swiss 3.00.00 | Max longitude-rate difference vs Swiss 3.00.00 |
| --- | ---: | ---: | ---: | ---: |
| Mean nodes | 7.33 × 10⁻¹⁰″ | 2.53 × 10⁻¹⁰ deg/day | 0.0635″ | 2.89 × 10⁻⁸ deg/day |
| True nodes | 5.50 × 10⁻¹⁰″ | 5.05 × 10⁻¹⁰ deg/day | 0.0187″ | 2.49 × 10⁻⁵ deg/day |
| Mean apogee | 1.06 × 10⁻⁷″ | 4.97 × 10⁻⁸ deg/day | 0.0694″ | 7.89 × 10⁻⁸ deg/day |

The largest latitude differences were 8.67 × 10⁻⁹″ vs Taiyin and 0.00134″ vs
Swiss, both for the mean apogee. The Swiss values compare distinct models
and implementations, not absolute errors: its mean points use a different
lunar theory, and the rates above use the speed reported by each library.

For the topocentric comparison, select IAU 2006/2000A in both references and
match the actual UT1 and TT. Taiyin uses the same DE441 BSP and its independent
CIO/ERA observer transform; Swiss 3.00.00 uses its native `.se3` data and is
compared only on the zero-polar-motion, nominal-spin cases. The oracle takes
the unrefracted altitude from Swiss.

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" -I "$SWISS_SRC" tests/topocentric_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" "$SWISS_LIB" -o /tmp/luna-topocentric-oracle
DE441_BSP=/absolute/path/to/de441.bsp SWISS_EPHE_PATH=/absolute/path/to/swiss/ephe \
    TOPOCENTRIC_ORACLE=/tmp/luna-topocentric-oracle \
    cargo test --release --test topocentric_de441 -- --ignored --nocapture
```

Maxima across ten bodies, six epochs and five sites, including negative
height, 4,650 m height and latitude 89.9°:

| Reference | Cases | Longitude | Latitude | Azimuth | Altitude | Range |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Taiyin, with and without explicit corrections | 600 | 3.16 × 10⁻⁸″ | 1.90 × 10⁻⁸″ | 4.21 × 10⁻⁶″ | 1.54 × 10⁻⁶″ | 2.87 mm |
| Swiss 3.00.00, no corrections | 300 | 0.00116″ | 0.000584″ | 0.00237″ | 0.00110″ | 15.8 km |

The Swiss range difference is dominated by Neptune; the Moon's range differed
by at most 0.692 m. These are differences between implementations on this
sample, not accuracy bounds. The tests also verify that changing site, height,
UT1, polar motion or LOD affects the intended calculation without leaking
settings into the subsequent call.

The rise/set oracle compares the same DE441 BSP against Taiyin's public
Sun, Moon and planet visibility entry points, and against Swiss 3.00.00
`swe_rise_trans_true_hor` using its own DE441-derived `.se3` data. Three
ordinary sites include sea-level and high-altitude weather; ±78° sites
cover both polar day and polar night. All eight no-rise/no-set cases agreed,
and upper and lower transits were still found there.

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" -I "$SWISS_SRC" tests/rise_set_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" "$SWISS_LIB" -o /tmp/luna-rise-set-oracle
DE441_BSP=/absolute/path/to/de441.bsp SWISS_EPHE_PATH=/absolute/path/to/swiss/ephe \
    RISE_SET_ORACLE=/tmp/luna-rise-set-oracle \
    cargo test --release --test rise_set_de441 -- --ignored --nocapture
```

| Event | Matches | Max difference vs Taiyin | Max difference vs Swiss 3.00.00 |
| --- | ---: | ---: | ---: |
| Unrefracted center crossing, including custom horizons | 162 | 0.027 ms | 0.00673 s |
| Unrefracted upper limb | 36 | 0.027 ms | 0.0631 s |
| Refracted center / upper limb | 108 | 0.027 ms | 2.845 s |
| Upper / lower meridian transit | 80 | 0.027 ms | 0.000108 s |

The Swiss geometric upper-limb comparison uses its own built-in radii,
not the caller-supplied Taiyin radii. The refracted comparison keeps each
library's own atmospheric model. These differences are not accuracy bounds.

The model-specific refraction test uses the same DE441 OPM2 shard for both
libraries, covering center and upper-limb crossings down to a true altitude
just above −1°. It also tests the fast solar pair and SOFA's radio branch.
The oracle passes the same physical inputs to both libraries, including
50% relative humidity for the high-latitude radio moonrise. Use a Taiyin
build with the SOFA observed-center humidity unit fix.

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" -I "$TAIYIN_SRC/src" \
    tests/refraction_rise_set_oracle.cpp "$TAIYIN_BUILD/libtaiyin_ephemeris.a" \
    -pthread -o /tmp/luna-refraction-oracle
DE441_OPM2_SHARD=/absolute/path/to/de441-opm2 \
    LUNA_REFRACTION_ORACLE=/tmp/luna-refraction-oracle \
    cargo test --release --lib four_refraction_models_match_taiyin_on_opm2 -- --ignored --nocapture
```

In the older BSP comparison, the near-equal maxima against Taiyin share a
sidereal-time offset: its event
path uses an equinox-based equation of the equinoxes, while the selected
RustEph IAU 2006/2000A mode uses ERA minus the equation of the origins. In a
diagnostic run, converting the measured sidereal-angle difference at the
same epochs to time explained the result to within 8 µs. Tightening the
RustEph root tolerance from 50 µs to 0.1 µs did not remove the offset.

For phase and elongation, the oracle uses the same DE441 BSP and identical
explicit target IDs in Taiyin. It also checks Taiyin's public phenomena API
for the Sun, Moon, Mercury and Venus, which have physical centers in the
file. Swiss 3.00.00 is checked both through `swe_pheno` and by computing the
same apparent-position triangle from Swiss's positions and the caller's radius.

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" -I "$SWISS_SRC" tests/phenomena_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" "$SWISS_LIB" -o /tmp/luna-phenomena-oracle
DE441_BSP=/absolute/path/to/de441.bsp SWISS_EPHE_PATH=/absolute/path/to/swiss/ephe \
    PHENOMENA_ORACLE=/tmp/luna-phenomena-oracle \
    cargo test --release --test phenomena_de441 -- --ignored --nocapture
```

Maxima across 444 cases, including new/full Moon, the 2004 Venus transit,
and custom Sun, Moon, Venus and Neptune radii:

| Reference | Phase angle | Illuminated fraction | Elongation | Diameter |
| --- | ---: | ---: | ---: | ---: |
| Taiyin, same DE441 | 2.82 × 10⁻⁸″ | 6.82 × 10⁻¹⁴ | 2.82 × 10⁻⁸″ | 3.31 × 10⁻¹⁰″ |
| Swiss 3.00.00, native conventions | 23.1″ | 4.85 × 10⁻⁵ | 0.00110″ | 3.69 × 10⁻⁶″ |
| Swiss 3.00.00, matched triangle and radius | 0.00110″ | 2.43 × 10⁻⁹ | 0.00110″ | 3.69 × 10⁻⁶″ |

Native Swiss evaluates its heliocentric leg at the retarded planetary epoch,
unlike the two apparent vectors used by Taiyin and RustEph. The native Swiss
fraction comparison excludes the Sun (its unfilled phase fraction is 0),
and the native diameter comparison uses only Swiss's built-in radii.

The solar-time oracle uses the same DE442 OPM2 data for Rust and Taiyin.
It covers five precession/nutation selections, TT and UT1, east and west
longitudes, and local clocks crossing midnight in both directions.

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" tests/solar_time_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -pthread -o /tmp/luna-solar-time-oracle
DE442_OPM2_BUNDLE="$TAIYIN_SRC/data/ephemerides/opm2/major-bodies/de442-full" \
    LUNA_SOLAR_TIME_ORACLE=/tmp/luna-solar-time-oracle \
    cargo test --release --test solar_time_de442 -- --ignored --nocapture
```

The body–star separation oracle uses the same DE442 OPM2 files and TSC1
lite catalog for both implementations. It checks interior minima, monotone
windows with an endpoint minimum, and canonical names and aliases.

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" tests/body_star_minimum_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -pthread -o /tmp/luna-body-star-oracle
DE442_OPM2_BUNDLE="$TAIYIN_SRC/data/ephemerides/opm2/major-bodies/de442-full" \
    TAIYIN_LITE_TSC1="$TAIYIN_SRC/data/stars/catalogs/lite/stars-bright-v5.tsc1" \
    LUNA_BODY_STAR_ORACLE=/tmp/luna-body-star-oracle \
    cargo test --release --test body_star_minimum_opm2 -- --ignored --nocapture
```

The transit oracle checks geocentric Mercury/Venus transits against
Taiyin on both the same original DE442 BSP and the same DE442 OPM2 (with
the barycenter option explicitly enabled). It includes the grazing Mercury
transit of May 1937 and forward and backward searches.

```sh
c++ -std=c++11 -O2 -I "$TAIYIN_SRC/include" tests/solar_transit_oracle.cpp \
    "$TAIYIN_BUILD/libtaiyin_ephemeris.a" -pthread -o /tmp/luna-solar-transit-oracle
DE442_BSP=/absolute/path/to/de442.bsp \
    DE442_OPM2_BUNDLE="$TAIYIN_SRC/data/ephemerides/opm2/major-bodies/de442-full" \
    LUNA_SOLAR_TRANSIT_ORACLE=/tmp/luna-solar-transit-oracle \
    cargo test --release --test solar_transit_de442 -- --ignored --nocapture
```

Format references: [NAIF DAF](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/req/daf.html)
and [NAIF SPK](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/req/spk.html).

## License

The original RustEph and Taiyin implementation code uses Apache-2.0
([license text](../TAIYIN-LICENSE)).
ERFA-derived portions retain their three-clause BSD terms and attribution
([ERFA license](../ERFA-LICENSE)). The planetary tables retain the applicable
[Etalab Open Licence 2.0](https://www.data.gouv.fr/pages/legal/licences/etalab-2-0)
terms. The compact Galilean-moon tables retain the
[Astronomy Engine MIT notice](../ASTRONOMY-ENGINE-LICENSE).
The legacy ELP/MPP02 and derived-table redistribution terms have not been
confirmed. The implementation's Apache-2.0 license does not grant
redistribution rights to the ELP-derived coefficient tables in source or
compiled form. See [NOTICE](../NOTICE.md) for attribution, provenance and
the planned replacement of the lunar series.
