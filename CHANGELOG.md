# Changelog

## 0.1.2

- After the last forecast point in December 2027, ΔT now transitions over
  200 years to a quadratic trend with periodic terms. Future TT–UT1 conversions
  and event times can change. Historical data and tidal corrections are unchanged.
- Preserve fractional-day precision in semi-analytic Earth and Moon longitudes.
  This removes spurious jumps around the March 9900 new moon in both single
  and range searches, without changing solver tolerances.

## 0.1.1

- Fix polar central solar eclipses with only one physical core limit.
  Extend that limit across the actual core-cone overlap and close it with
  the continuous horizon curve. Circular-limb route widths now use the
  swept visible core envelope rather than the sampled map, including on
  the TT and UT1 batch routes.
- Use the same future ΔT prediction as Taiyin 1.4.1. Historical ΔT and
  tidal-acceleration corrections are unchanged.
- Add regression coverage for the inverse conversion at the first supported
  UTC epoch.

## 0.1.0 — 2026-12-20

Initial RustEph release. Select one explicit ephemeris source for an
instance; missing coverage or targets do not switch it to another source.

### Ephemerides and data formats

- Built-in semi-analytical planetary and lunar series, including the
  Earth–Moon and Pluto system barycenters. The default
  `analytic-satellites` feature adds 12 satellites and physical-center
  corrections for Mars, Jupiter, Neptune, and Pluto. Disable that feature
  with `default-features = false`; satellite files remain usable.
- Explicit JPL DE441/DE442 BSP loading for SPK Types 2, 3, 20, and 21.
  Direct and shared-center queries avoid building full center chains
  without changing segment precedence.
- Taiyin OPM2, including native `.opm2.gz` loading without changing the
  plain-file mmap path. Named sources can combine non-overlapping data
  and fixed-star catalogs. TSC1/TSF1 star catalogs and TKC1/TKE1 small-body
  data are loaded explicitly.

### Calculations

- Geometric, apparent, and topocentric states; terrestrial time-scale
  conversion and observation with EOP; refraction and local solar time.
- Rise, set, and meridian transit; lunar phases and planetary longitude
  events; Mercury and Venus transits; global and local solar/lunar
  eclipses; and lunar occultations of stars and planets. Solar eclipse
  and lunar occultation paths and map products are available.
- Tropical and sidereal house cusps and placement, built-in and
  reference-epoch ayanamshas, and lunar nodes and apsides.

### Package validation

The package passed its self-contained tests on macOS, Arch Linux, and
native Windows in both feature configurations. Windows was tested with the
GNU target and Rust's bundled LLD. On each platform, native OPM2 and
`.opm2.gz` gave bit-identical positions, velocities, and accelerations over
76,187 DE442 test states. Release CI also passed the default and
no-default-features suites on macOS, Linux, and Windows, plus crate package
verification. See the [README](README.md) for the data-source
trade-offs and [NOTICE](NOTICE.md) for coefficient attribution and terms.
