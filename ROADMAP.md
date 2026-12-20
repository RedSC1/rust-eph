# Roadmap

Last reviewed: 2026-12-18
Next release: 0.1.0 (unreleased)

RustEph is a standalone native Rust astronomical ephemeris. Its scope is
precise positions, observational astronomy and astrology, with explicit
ephemeris selection and no automatic fallback. Taiyin Ephemeris remains a
separate C++ engine with its own routing architecture and optional modules.

## 0.1.0 — Current development baseline

| Area | Implemented |
| --- | --- |
| Numerical sources | JPL SPK Types 2/3/20/21, OPM2 and `.opm2.gz`, named source groups |
| Analytical sources | Built-in planetary and lunar series, optional satellite models and physical-center corrections |
| Catalogs | TSC1/TSF1 stellar catalogs, TKC1/TKE1 orbital elements, optional Hamburg/Neely fictional orbits |
| Time and orientation | TT/TDB/UT1/UTC conversions, EOP, independent precession/nutation selection, historical tidal acceleration |
| Positions | Geometric, astrometric and apparent positions and velocities, fixed stars, topocentric observations, same-epoch batches |
| Observational events | Rise/set, transit, twilight, heliacal visibility, solar/lunar longitude events, planetary transits |
| Eclipses and occultations | Global and local searches, contacts, visibility, solar eclipse and lunar occultation paths and map products, optional TLL1 correction |
| Astrology | Tropical and sidereal houses, geometric placement, ayanamshas, longitude events, lunar nodes and apsides |
| Extension points | Explicit named sources, custom position/velocity callbacks, custom houses and tidal acceleration registration |

See the [API guide](docs/api-guide.md) and [changelog](CHANGELOG.md) for
the concrete interfaces and verification details. The default native build
has been exercised on macOS, Linux and Windows, including a configuration
without the optional satellite models.

## Before the first release

- Finish the versioned API reference, examples and data-source documentation.
- Re-run the package and platform validation on the final release commit,
  including native and no-default-features configurations, BSP, OPM2 and
  gzip-wrapped OPM2. Check the optional data and feature boundaries.
- Keep the [accuracy tables](README.md#ephemeris-data-and-accuracy) and
  [performance benchmarks](README.md#performance) reproducible. Check the
  selected feature set and numerical output against Taiyin and independent
  ephemerides before introducing changes to mathematical algorithms.
- Review license and coefficient attribution, package contents, crate metadata
  and publishing readiness. Existing lunar-series attribution and licensing
  qualifications remain in [NOTICE.md](NOTICE.md).

The crate metadata is prepared for an explicit crates.io release. CI does
not publish. Publishing and opening the repository are separate release
decisions, not automatic build steps.

## Later work

- WebAssembly: evaluate the native API's data-loading and ownership requirements
  on Web; design an optional lightweight build without requiring native mmap
  or satellite tables. RustEph does not yet ship a ready-to-use Wasm backend.
- Broaden independent verification of historical epochs, file and segment
  seams, near-grazing events, and high-latitude observations. Extend throughput
  measurements to mobile-class devices when suitable hardware is available.
- Adopt improved semi-analytical models when independently validated and with
  clearly documented coefficient provenance. A replacement lunar series is
  research work, not a promised first-release feature. Additional small-body
  series remain optional research; use numerical files or orbital catalogs
  for minor bodies in the meantime.
- Extend observational models and narrowly scoped registrations in response to
  demonstrated use cases. Avoid speculative abstractions and preserve explicit
  error behavior when a model or ephemeris does not cover the requested input.

## Design boundaries

- Explicit sources and named groups, with an instance-specific default source
  and no automatic fallback between unrelated ephemerides.
- Shared immutable data and file mappings; decoded segment and computation
  caches belong to the calculation instance. Independent instances support
  concurrent work without requiring shared mutable calculation state.
- Custom functions supply position and velocity explicitly. The library does
  not silently substitute a numerical differentiation strategy for a missing
  callback.
- Keep the original numerical algorithms aligned with their validated models.
  Evaluate algorithm changes separately for accuracy and performance.
- Chinese calendar, BaZi and Ziwei are outside RustEph's scope. C++ ABI
  compatibility and automatic source routing are not goals.
