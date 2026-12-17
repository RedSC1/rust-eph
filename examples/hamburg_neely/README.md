# Hamburg hypothetical planets

This optional preset is shared with Taiyin C++. The eight members are
astrological constructs, not observed bodies. No files are mounted by default.

Run the no-data-file heliocentric example:

```sh
cargo run --example hamburg_neely -- 2451545
```

Cupido through Poseidon use preset-local IDs 2100000000 to 2100000007,
in this order: Cupido, Hades, Zeus, Kronos, Apollon, Admetos, Vulkanus,
Poseidon. One TKC1 catalog holds all eight Sun-centered orbits in ICRF.
Use `SmallBodyCatalog::find` for direct name lookup, or mount the catalog
once to compute geocentric or apparent position. Use the same
source ID as an ephemeris that supplies the Earth and Sun before creating
the instance:

```rust
use rust_eph::{load_with_options, register_semi_analytic, FileType, LoadOptions};

register_semi_analytic("chart")?;
load_with_options(
    "examples/hamburg_neely/hamburg-neely.tkc1",
    FileType::Tkc1,
    LoadOptions { id: Some("chart") },
)?;
# Ok::<(), rust_eph::Error>(())
```

The elements come from James Neely, *Orbital Elements for the
Transneptunian Planets*, Matrix Magazine VII (1980), Table I, p. 8. The
catalog uses a fixed J1900 plane transformed once to ICRF and Gaussian mean
motion, not the rates printed in the article. The orbits have no imposed
date limits (`coverage_tdb()` returns `(None, None)`). Date queries must
still be finite, and geocentric coverage depends on the chosen Earth/Sun
ephemeris. The data is the same as the
[Taiyin C++ preset](https://github.com/RedSC1/taiyin-ephemeris/tree/main/extras/hamburg-neely).
