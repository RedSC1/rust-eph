#!/usr/bin/env python3
"""Transcribe Taiyin's shipped satellite tables, preserving decimal literals."""

import argparse
import re
from pathlib import Path

from import_semi_analytic import array, checked, fields, vector


INPUTS = {
    "mars_satellite": "de82b0e998b88012fdc1b81fff1fdfe19b44ad01a5cd2049274a159b46d7e788",
    "charon_plu060": "8078adebb386f3bbbb09c0624be7596f23a20ff53cc9265d8a4516c20a040d42",
    "triton_nep098": "5ee48fea1300603006929a0485becd76d9d7e7abbe1265e4da1c7aba00a9abbb",
    "pluto_small_satellite": "cff28c3599e92faa4b3731e3263365040b0a1bc6691d7a1e846f92a0adaada1b",
    "jupiter_moons_l1": "78dd2b394e6c206ea9d22e901590dd8f7b5f2e913d5c1d9705ff025ff31aa2f4",
}


def array_body(text, name):
    return re.search(rf"\b{name}\[[^\n=]*\]\s*=\s*\{{(.*?)\}};", text, re.S)[1]


def table(text, name):
    return [fields(row) for row in re.findall(r"\{([^{}]+)\}", array_body(text, name))]


def floats(values):
    return tuple(v if any(c in v for c in ".eE") else v + ".0" for v in values)


def flatten_array(text, cpp):
    return floats(fields(array_body(text, cpp)))


def read_metadata(text, cpp):
    data = re.search(rf"\b{cpp}\s*=\s*\{{([^{{}}]+)\}};", text)[1]
    return fields(data)


def satellite(text, cpp, rust, kind):
    metadata = read_metadata(text, cpp + "Table")
    sha = re.search(rf'\b{metadata[0]}\[\]\s*=\s*"([0-9a-f]{{64}})"', text)[1]
    start, end = floats(metadata[1:3])
    plane_offset = 6 if kind == "Residual" else 3
    plane, carrier, _ = metadata[plane_offset:plane_offset + 3]
    prefix = rust + "_"
    result = [f"// Taiyin generator input SHA-256: {sha}"]
    result += array(prefix + "PLANE", [floats(row) for row in table(text, plane)], "[f64; 3]")
    result += vector(prefix + "CARRIER", flatten_array(text, carrier), "f64")
    model = [
        f"    start: {start},",
        f"    end: {end},",
        f"    plane: &{prefix}PLANE,",
        f"    carrier: &{prefix}CARRIER,",
    ]
    if kind == "Residual":
        segment_days, blend_days = floats(metadata[3:5])
        segments = metadata[5]
        base, base_count, base_harmonics, base_degree, residual, residual_count, residual_degree, harmonics, amplitude = metadata[9:]
        base_values, residual_values = flatten_array(text, base), flatten_array(text, residual)
        assert int(base_count) == int(base_degree) + 1 + 2 * int(base_harmonics)
        assert int(residual_count) == int(residual_degree) + 1 + 2 * int(harmonics) * (int(amplitude) + 1)
        assert len(base_values) == 3 * int(base_count)
        assert len(residual_values) == 3 * int(segments) * int(residual_count)
        result += vector(prefix + "BASE", base_values, "f64")
        result += vector(prefix + "RESIDUAL", residual_values, "f64")
        model += [
            f"    segment_days: {segment_days},",
            f"    blend_days: {blend_days},",
            f"    segments: {segments},",
            f"    base: &{prefix}BASE,",
            f"    base_count: {base_count},",
            f"    base_harmonics: {base_harmonics},",
            f"    base_degree: {base_degree},",
            f"    residual: &{prefix}RESIDUAL,",
            f"    residual_count: {residual_count},",
            f"    residual_degree: {residual_degree},",
            f"    residual_harmonics: {harmonics},",
            f"    amplitude_degree: {amplitude},",
        ]
    else:
        perturber, _, terms, _, degree, coefficients, count = metadata[6:]
        terms, coefficients = table(text, terms), flatten_array(text, coefficients)
        assert int(count) == int(degree) + 1 + 2 * len(terms)
        assert len(coefficients) == 3 * int(count)
        result += vector(prefix + "PERTURBER", flatten_array(text, perturber), "f64")
        result += array(prefix + "TERMS", terms, "(i16, i16)", lambda row: "    (" + ", ".join(row) + "),")
        result += vector(prefix + "COEFFICIENTS", coefficients, "f64")
        model += [
            f"    perturber: &{prefix}PERTURBER,",
            f"    terms: &{prefix}TERMS,",
            f"    coefficients: &{prefix}COEFFICIENTS,",
            f"    count: {count},",
            f"    degree: {degree},",
        ]
    return result + [f"pub(super) static {rust}: {kind} = {kind} {{", *model, "};", ""]


def jupiter(text):
    result = [*text.splitlines()[:9], "", "use super::Elements;", ""]
    models = re.findall(
        r"\{([^{}]+),\s*\{(\d+),\s*(\w+)\},\s*\{(\d+),\s*(\w+)\},\s*"
        r"\{(\d+),\s*(\w+)\},\s*\{(\d+),\s*(\w+)\}\}",
        array_body(text, "kAstronomyEngineJupiterMoonModels"),
    )
    assert len(models) == 4
    descriptors = []
    for name, (scalars, *series) in zip(("IO", "EUROPA", "GANYMEDE", "CALLISTO"), models):
        # The C++ evaluator never reads the tabulated GM field.
        _, phase, frequency = floats(fields(scalars))
        descriptor = [f"pub(super) static {name}: Elements = Elements {{",
                      f"    phase: {phase},", f"    frequency: {frequency},"]
        for attr, (count, cpp) in zip(("axis", "longitude", "eccentricity", "inclination"),
                                      zip(series[::2], series[1::2])):
            rows = [floats(row) for row in table(text, cpp)]
            assert len(rows) == int(count)
            rust = f"{name}_{attr.upper()}"
            result += array(rust, rows, "[f64; 3]")
            descriptor.append(f"    {attr}: &{rust},")
        descriptors += descriptor + ["};", ""]
    return result + descriptors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("taiyin", type=Path)
    parser.add_argument("--output", type=Path, default=Path("src/semi_analytic/satellites"))
    args = parser.parse_args()
    sources = args.taiyin / "src"
    data = {name: checked(
        sources / ("third_party/astronomy_engine/jupiter_moons_l1.inc" if name == "jupiter_moons_l1"
                   else f"internal/{name}_coefficients.inc"), digest)
        for name, digest in INPUTS.items()}
    for system, bodies in {
        "mars": [("mars_satellite", "kPhobosMar099", "PHOBOS"),
                 ("mars_satellite", "kDeimosMar099", "DEIMOS")],
        "neptune": [("triton_nep098", "kTritonNep098", "TRITON")],
        "pluto": [("charon_plu060", "kCharonPlu060", "CHARON"),
                  *(("pluto_small_satellite", f"k{name}Plu060", name.upper())
                    for name in ("Nix", "Hydra", "Kerberos", "Styx"))],
    }.items():
        use = "use super::{Poisson, Residual};" if system == "pluto" else "use super::Residual;"
        lines = [use, ""]
        for source, cpp, rust in bodies:
            kind = "Poisson" if source == "pluto_small_satellite" else "Residual"
            lines += satellite(data[source], cpp, rust, kind)
        save(args.output / f"{system}_coefficients.rs", lines)
    save(args.output / "jupiter_coefficients.rs", jupiter(data["jupiter_moons_l1"]))


def save(path, lines):
    path.write_bytes(("// Generated by tools/import_satellite_series.py; do not edit.\n"
                      + "\n".join(lines).rstrip() + "\n").encode("utf-8"))


if __name__ == "__main__":
    main()
