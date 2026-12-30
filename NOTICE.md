# RustEph NOTICE

Copyright 2026 RedSC1.

Unless noted otherwise, RustEph's original implementation and documentation
are licensed under Apache-2.0 (see `TAIYIN-LICENSE`). Third-party software,
model coefficients and data retain their applicable terms and attribution;
the project's code license does not replace those terms.

## Time and apparent-place sources

The Rust ΔT tables, baseline interpolation and short TT/TDB model follow
[Taiyin Ephemeris](https://github.com/RedSC1/taiyin-ephemeris), copyright 2026
RedSC1, at revision `e2821d5`. The applicable Apache-2.0 license text is in
`TAIYIN-LICENSE`. RustEph ports the calculations to Rust and adds an explicit
DE441 time preset and split-epoch SPK evaluation.

- The historical spline follows Table S5 of Morrison et al., *Addendum
  2020*, [DOI 10.1098/rspa.2020.0776](https://doi.org/10.1098/rspa.2020.0776),
  which updates the original Stephenson, Morrison & Hohenkerk 2016 series.
- Taiyin's 1962–2025 January control points are derived from the
  [IERS 20 C04 series](https://hpiers.obspm.fr/eop-pc/products/combined/C04.html)
  and [published TAI−UTC history](https://hpiers.obspm.fr/iers/bul/bulc/UTC-TAI.history).
  Earlier annual points are inherited from the Taiyin model.
- Short-term ΔT values use IERS Bulletin A (17 December 2026).
  The 200-year Hermite bridge and long-term extrapolation adapted from
  the earlier js-ephemeris-lite periodic model are not IERS predictions.
  <https://datacenter.iers.org/bulletins.php>
- The historical lunar-acceleration correction convention is documented by
  [NASA's eclipse catalog](https://eclipse.gsfc.nasa.gov/SEcat5/secular.html) and
  [R. H. van Gent](https://webspace.science.uu.nl/~gent0113/deltat/deltat_modern.htm).
  The DE441 acceleration used in that correction is documented in the
  [Swiss Ephemeris 3 technical notes](https://www.astro.com/swisseph/swisseph3.htm?lang=r&nho2=143).
- The apparent-position test oracle links to Taiyin only for verification.
  The Rust runtime does not link against Taiyin or Swiss Ephemeris.

The full geocentric TT/TDB option ports Taiyin's `src/time.cpp` Fairhead
series, adapted from ERFA's `dtdb` (NumFOCUS Foundation); the applicable
notice is in `ERFA-LICENSE`. The optional multi-body deflection and Shapiro
delay calculations follow Taiyin's `src/corrections.cpp`.

The Rust frame rotations and tables follow Taiyin's `src/coordinates.cpp`
and `src/internal/coordinate_model_data.cpp`. The underlying references are
[Vondrák, Capitaine & Wallace (2011)](https://doi.org/10.1051/0004-6361/201117274),
[the 2012 corrigendum](https://www.aanda.org/articles/aa/pdf/2011/10/aa17274-11.pdf#page=1),
and the 77-term [IAU 2000B series](https://github.com/liberfa/erfa/blob/master/src/nut00b.c).
The nutation regression uses the ERFA `t_nut00b` reference values; see
`ERFA-LICENSE` for the ERFA/SOFA heritage and license notice.

The IAU 2006/2000A pairing uses the complete MHB2000 nutation and
CIO locator tables from Taiyin's ERFA subset (`src/internal/erfa_cirs_subset.cpp`),
with the ERFA ERA and equation-of-origins conventions. See
[`gst06a`](https://github.com/liberfa/erfa/blob/master/src/gst06a.c) and
`ERFA-LICENSE` (NumFOCUS Foundation). The ERFA `t_nut06a`, `t_era00`,
`t_xys06a` and `t_gst06a` reference values are used for regression tests.
The IAU 1976 and Newcomb 1895 precession and obliquity polynomials follow
Taiyin's `src/coordinates.cpp`. The latter uses the Kinoshita (1975) form
with Taiyin's J2000 and B1850 epoch conventions.

The model-specific equation-of-origins implementation and the Vondrák
Table 9 predictor with mean-pole correction follow Taiyin's
`src/internal/earth_orientation.cpp` at public revision `9505df2`.
The numerical pole integration follows
[IERS Conventions (2010), chapter 5](https://iers-conventions.obspm.fr/chapter5.php).
The IAU 1980 nutation data, IAU 2000 complementary terms and associated
standard algorithms are adapted from ERFA v2.0.1 (NumFOCUS Foundation);
see `ERFA-LICENSE`. ERFA is linked only by the optional external oracle,
not the Rust runtime.

## Built-in semi-analytical series

The Rust evaluator ports the standalone heliocentric planetary routes of
[Taiyin Ephemeris](https://github.com/RedSC1/taiyin-ephemeris)
under Apache-2.0. Its implementation, term selection and DE441 calibration
are Taiyin contributions. The transformed planetary tables retain the
applicable data terms of the Space Service of the Paris Observatory
(SE-OP), [Licence Ouverte / Open Licence 2.0](https://www.data.gouv.fr/pages/legal/licences/etalab-2-0);
see [SE-OP's data terms](https://seop.obspm.fr/en/terms/).

- Mercury, Venus, the physical Earth and Mars use the official IMCCE
  [VSOP2013 solutions](https://ftp.imcce.fr/pub/ephem/planets/vsop2013/solution/)
  (VSOP2013p1 through p4). Jupiter through Neptune use the official
  [TOP2013 L/B/R table](https://ftp.imcce.fr/pub/ephem/planets/top2013/).
  The upstream listings date these inputs to 2013-06-12.
- The runtime transcribes the frozen Taiyin
  `src/internal/long_range_lbr_coefficients.inc` (SHA-256
  `4f8b9e28ad8b5cbcef41b37bc3803b2f75382bc09f7b9b8d09362139d9143066`)
  with `tools/import_semi_analytic.py`. That artifact identifies
  taiyin-lite revision `98cb7a07db154dd779815699af7b8ee4dca8674a`. The
  original IMCCE files and the JPL DE441 calibration kernel are not bundled.
  Sun/SSB uses Taiyin's mass-weighted planetary models and the NAIF DE440
  GMs. The interior uses Taiyin's compact planetary coefficients from
  `src/legacy/compact_primary_coefficients.inc` (SHA-256
  `5c888a0e55fa1a8dc10fa41d6cc64ac0a6881a5efe68af815c3e5e4c459b1942`).
  No legacy lunar evaluator or coefficient table is imported.

The physical-Earth table incorporates a lunar offset at generation time.
The separate runtime Moon table contains Taiyin's 1,241 folded terms and
763 shared phases, calibrated to DE441 from ELP/MPP02. ELP is the work of
Michelle Chapront-Touzé and Jean Chapront. ELP/MPP02 is by Jean Chapront
and Gérard Francou, incorporating P. Bidart's MPP01 perturbations
([paper](https://doi.org/10.1051/0004-6361:20030529)). The frozen Taiyin
source is `src/internal/long_range_lunar_elp_coefficients.inc` (SHA-256
`b31db9f914c0a1a9e8a8f640ec45541e55f76b80b813776b61698e529ec26351`).

Only the finished runtime series is transcribed. Taiyin's candidate pool was
converted in DE405 mode from the six published ELP/MPP02 files
`ELP_MAIN.S1` through `ELP_MAIN.S3` and `ELP_PERT.S1` through `ELP_PERT.S3`.
The complete upstream coefficient package, upstream implementation and
documentation are not included. See Taiyin's
[coefficient provenance](https://github.com/RedSC1/taiyin-ephemeris/blob/v1.4.0/docs/ephemeris_provenance.md)
for input identity and processing details.

The upstream coefficients retain their original attribution and any applicable
copyrights. Redistribution terms for the legacy ELP/MPP02 release and the
derived tables have not been confirmed. For this built-in model, RustEph and
Taiyin's Apache-2.0 grant covers only their original implementation, including
conversion, fitting and evaluation code. It does not grant redistribution
rights to the coefficient tables, including the DE441-calibrated tables,
whether in source or compiled form. This also applies to the ELP-derived
contribution incorporated into the physical-Earth table. The generated
coefficients are kept separate from the evaluators, and a replacement lunar
series is planned.

The residual was fitted against the NASA/JPL DE441 planetary and lunar
ephemeris. The DE441 BSP is a regeneration and verification input and is not
bundled with RustEph. This notice concerns the built-in semi-analytical
model, not the separate JPL-derived OPM2 Moon data.

### Built-in satellite series

`tools/import_satellite_series.py` transcribes the shipped Taiyin fits to
MAR099 (Phobos and Deimos), PLU060 (Pluto's five moons), and NEP098 (Triton).
It pins the Taiyin runtime artifacts by SHA-256 and records the original
generator input hashes in the generated source. No original SPK files are
included.

The compact Galilean-moon L1.2 coefficients come from Taiyin's adapted
[Astronomy Engine](https://github.com/cosinekitty/astronomy) subset,
copyright 2019–2025 Don Cross, under MIT. See `ASTRONOMY-ENGINE-LICENSE`.
The underlying L1.2 theory is by Duriez, Lainey, and Vienne.

```sh
python3 tools/import_semi_analytic.py /path/to/taiyin-ephemeris src/semi_analytic
```


The built-in house geometries and model-aware sidereal time were adapted from
Taiyin's `src/astrology/house_systems.cpp` and `src/earth_rotation.cpp` under
the same Apache-2.0 terms. RustEph uses strict errors instead of the Taiyin cusp
fallback or a Koch approximation. `tests/house_oracle.cpp` links Swiss
Ephemeris only as an external reference; no Swiss code or library is included
in the Rust crate.

The traditional sidereal house conversion, ayanamsha anchor conventions,
and five astrometric reference records follow Taiyin's
`src/astrology/houses.cpp` and `src/astrology/ayanamsha_models.cpp`.
The stellar mode propagates the same catalog records used by Taiyin,
including Gaia DR3 for ζ Piscium A and δ Cancri and Hipparcos I/239 for
λ Scorpii. Swiss data files are used only by the external verification tool.

The fixed-star space-motion and apparent-place calculation and the TSC1 v1
format and alias rules follow Taiyin's `src/runtime/apparent/star_position.cpp`
and `src/star_catalog_tsc1.cpp` at public revision `1bc0061` (Apache-2.0).
The Rust crate does not include star catalogs. Taiyin and Swiss star catalogs
and Swiss Ephemeris itself are used only by the external verification test.

The smooth-limb lunar fixed-star and planetary searches follow Taiyin's
`src/runtime/occultation/occultation_search.cpp` and
`src/runtime/occultation/occultation_geometry.cpp` at public revision
`1bc0061` under Apache-2.0. The separate body and stellar observer
transforms follow Taiyin's `observed_position.cpp` and `native_context.cpp`.

The lunar-node and conventional mean-apogee definitions follow Taiyin's
`src/astrology/lunar_points.cpp`. The mean points use the Delaunay arguments
from [IERS Conventions (2003), chapter 5](https://iers-conventions.obspm.fr/archive/2003/tn32.pdf).
The lunar-point verification tool compares the Rust port against Taiyin
and Swiss; neither is a dependency of the Rust crate.
The osculating and fitted lunar apogee also follow `src/astrology/lunar_points.cpp`.
`tools/import_lunar_apogee.py` transcribes the Apache-2.0 coefficients from
Taiyin's `src/astrology/generated/lunar_apogee_de441_fit.h` without refitting
or changing the numeric literals. Taiyin generated that fit from JPL DE441.

The WGS84 observer and instantaneous terrestrial rotation follow Taiyin's
`src/observer.cpp` and `include/taiyin/geodetic_constants.h`. The topocentric
test oracle uses Taiyin and Swiss only for comparison.

The Bennett/Saemundsson refraction convention and mean solar and lunar
radii follow Taiyin's `src/observer.cpp` and `include/taiyin/internal/body_disc_radius.h`.
The rise/set and transit searches are implemented in Rust; the test oracle
compares with Taiyin's visibility APIs and Swiss's native event searches.

The geocentric apparent-triangle convention for phase and elongation follows
Taiyin's `src/runtime/events/phenomena.cpp`. The Rust interface computes no
magnitudes and requires a caller-supplied radius. Swiss is used by the test
oracle only.

The global lunar eclipse implementation follows Taiyin's Apache-2.0
`lunar_eclipse_search.cpp`, `lunar_shadow_geometry.cpp`, and eclipse model
registry: Meeus screening, greatest-eclipse refinement and circular-limb
contacts from five-point cubic shadow elements. Direct shadow roots and
the optional C++ adapter are test references only.

Observer-dependent lunar eclipse visibility follows Taiyin's
`src/runtime/eclipse/local_lunar_eclipse.cpp` under the same terms. RustEph's
bounded search skips invisible events; its test oracle uses the C++ local
projection with the same ephemeris files.

The global solar eclipse direct solver follows Taiyin's
`solar_eclipse_besselian_solver.cpp`, `solar_shadow_geometry.cpp` and the
position-only correction interpolation in `fast_apparent.cpp` under the
same Apache-2.0 terms. RustEph uses its existing new-moon search for conjunctions.

The local circular-limb solar eclipse solver follows Taiyin's
`local_solar_eclipse.cpp` and `solar_besselian.cpp` at public revision
`6c6a454` under the same Apache-2.0 terms. The test oracle links to Taiyin
only for same-file verification.

The local solar eclipse search and daylight clipping also follow Taiyin's
`solar_eclipse_search.cpp`, `local_solar_eclipse.cpp`, and
`solar_visibility.cpp` at public revision `2640110`, under Apache-2.0.

The geographic solar eclipse center line, shadow limits, and penumbral
sunrise/sunset curves follow Taiyin's `eclipse_search.cpp`,
`solar_besselian.cpp`, `solar_route_geometry.cpp`, and `solar_shadow_geometry.cpp`
at public revision `6870867`, under Apache-2.0.

The solar eclipse map rings, central horizon caps and half-magnitude contours
follow Taiyin's `src/runtime/eclipse/eclipse_search.cpp` and
`solar_route_geometry.cpp` at public revision `2cef19b`, under the same terms.

The OPM2 loader follows Taiyin's `src/opm2.cpp` and `src/chebyshev.cpp` under
the same Apache-2.0 terms, including the packed residual layout, analytic
velocity, time-domain normalization and reference-frame reconstruction.
The optional OPM2 oracle links to Taiyin only for same-file verification.
