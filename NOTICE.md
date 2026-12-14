# Time and apparent-place sources

The Rust ΔT tables, baseline interpolation and short TT/TDB model follow
[Taiyin Ephemeris](https://github.com/RedSC1/taiyin-ephemeris), copyright 2026
RedSC1, at revision `e2821d5`. The applicable Apache-2.0 license text is in
`TAIYIN-LICENSE`. Luna ports the calculations to Rust and adds an explicit
DE441 time preset and split-epoch SPK evaluation.

- The historical spline follows Table S5 of Morrison et al., *Addendum
  2020*, [DOI 10.1098/rspa.2020.0776](https://doi.org/10.1098/rspa.2020.0776),
  which updates the original Stephenson, Morrison & Hohenkerk 2016 series.
- Taiyin's 1962–2025 January control points are derived from the
  [IERS 20 C04 series](https://hpiers.obspm.fr/eop-pc/products/combined/C04.html)
  and [published TAI−UTC history](https://hpiers.obspm.fr/iers/bul/bulc/UTC-TAI.history).
  Earlier annual points and later forecasts are inherited from the Taiyin model.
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

The built-in house geometries and model-aware sidereal time were adapted from
Taiyin's `src/astrology/house_systems.cpp` and `src/earth_rotation.cpp` under
the same Apache-2.0 terms. Luna uses strict errors instead of the Taiyin cusp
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
`src/runtime/eclipse/local_lunar_eclipse.cpp` under the same terms. Luna's
bounded search skips invisible events; its test oracle uses the C++ local
projection with the same ephemeris files.

The global solar eclipse direct solver follows Taiyin's
`solar_eclipse_besselian_solver.cpp`, `solar_shadow_geometry.cpp` and the
position-only correction interpolation in `fast_apparent.cpp` under the
same Apache-2.0 terms. Luna uses its existing new-moon search for conjunctions.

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
