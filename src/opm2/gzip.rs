//! Decode a native gzip-wrapped OPM2 file once, before parsing its image.

use std::fs::File;
use std::io::{self, Read};
use std::path::Path;

use flate2::read::MultiGzDecoder;

// Bound the decompressed image per file, not per gzip member. Larger
// products can be unpacked to disk and opened with the ordinary mmap API.
const MAX_IMAGE: usize = 256 * 1024 * 1024;

pub(super) fn open(path: &Path) -> io::Result<Vec<u8>> {
    decode(File::open(path)?, MAX_IMAGE)
}

fn decode(input: impl Read, max: usize) -> io::Result<Vec<u8>> {
    let mut decoder = MultiGzDecoder::new(input);
    let mut chunk = [0; 16 * 1024];
    let mut bytes = Vec::new();
    loop {
        let count = match decoder.read(&mut chunk) {
            Err(error) if error.kind() == io::ErrorKind::Interrupted => continue,
            result => result?,
        };
        if count == 0 {
            return Ok(bytes);
        }
        if count > max - bytes.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "gzip-wrapped OPM2 exceeds the decompressed size limit",
            ));
        }
        bytes.try_reserve(count).map_err(io::Error::other)?;
        bytes.extend_from_slice(&chunk[..count]);
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::file_store::Access;
    use crate::opm2::{File as OpmFile, Image, SegmentCache};
    use crate::{Ephemeris, Error, JplRelease, JulianDate};
    use flate2::{write::GzEncoder, Compression};
    use std::io::Write;
    use std::path::PathBuf;

    struct Temp(PathBuf);

    impl Temp {
        fn new() -> Self {
            let path = std::env::temp_dir().join(format!(
                "rusteph-opm2-gzip-{}-{}",
                std::process::id(),
                crate::file_store::next_file_id()
            ));
            std::fs::create_dir(&path).unwrap();
            Self(path)
        }
    }

    impl Drop for Temp {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    pub(crate) fn encode(bytes: &[u8]) -> Vec<u8> {
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(bytes).unwrap();
        encoder.finish().unwrap()
    }

    #[test]
    fn reads_every_member_and_enforces_an_inclusive_total_output_limit() {
        let mut gzip = encode(b"OP");
        gzip.extend(encode(b"M2"));
        assert_eq!(decode(gzip.as_slice(), 4).unwrap(), b"OPM2");
        assert_eq!(
            decode(gzip.as_slice(), 3).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
    }

    #[test]
    fn rejects_bad_magic_truncation_and_bad_trailers_in_any_member() {
        let data = encode(b"OPM2");
        let len = data.len();
        assert!(decode(&data[..len - 1], 8).is_err());
        assert!(decode(b"OPM2".as_slice(), 8).is_err());
        for trailer_byte in [len - 8, len - 4] {
            let mut corrupt = data.clone();
            corrupt[trailer_byte] ^= 1;
            let mut members = encode(b"OPM2");
            members.extend(corrupt);
            assert!(decode(members.as_slice(), 8).is_err());
        }
        let mut trailing = data;
        trailing.extend_from_slice(b"not a member");
        assert!(decode(trailing.as_slice(), 8).is_err());
    }

    #[test]
    fn direct_load_keeps_the_release_and_inner_opm2_validation() {
        let temp = Temp::new();
        let raw = crate::opm2::tests::raw_file_with_grid(2, 2_451_545.0, 1.0, 0, [20, 40]);
        let path = temp.0.join("neptune.opm2.gz");
        std::fs::write(&path, encode(&raw)).unwrap();
        let mut eph = Ephemeris::load_opm2(&path, JplRelease::De442).unwrap();
        for (jd, x) in [(2_451_545.5, 10.0), (2_451_546.0, 20.0)] {
            let t = JulianDate::from_jd(jd).unwrap();
            assert_eq!(
                eph.state_tdb_jd(8, 0, t).unwrap().position_km,
                [x, 0.0, 0.0]
            );
        }
        assert!(matches!(
            Ephemeris::load_opm2(&path, JplRelease::De441),
            Err(Error::UnsupportedOpm2(_, 2))
        ));
        std::fs::write(&path, encode(b"not an OPM2 file")).unwrap();
        assert!(matches!(
            Ephemeris::load_opm2(&path, JplRelease::De442),
            Err(Error::InvalidOpm2(_))
        ));
    }

    #[test]
    #[ignore = "requires Taiyin's original DE442 OPM2 bundle"]
    fn same_de442_opm2_contents_and_states_with_gzip() {
        let temp = Temp::new();
        let root =
            PathBuf::from(std::env::var_os("DE442_OPM2_BUNDLE").expect("set DE442_OPM2_BUNDLE"));
        let mut samples = 0;
        for body in [
            "sun", "emb", "moon", "mercury", "venus", "mars", "jupiter", "saturn", "uranus",
            "neptune", "pluto",
        ] {
            let plain_path = root.join(format!("{body}.opm2"));
            let gzip_path = temp.0.join(format!("{body}.opm2.gz"));
            std::fs::write(&gzip_path, encode(&std::fs::read(&plain_path).unwrap())).unwrap();
            // These test inputs are immutable for the entire comparison.
            let plain =
                OpmFile::open(&plain_path, Some(JplRelease::De442), Access::Mapped).unwrap();
            let gzip = OpmFile::open(&gzip_path, Some(JplRelease::De442), Access::Mapped).unwrap();
            assert!(matches!(&plain.image, Image::Mapped(_)));
            assert!(matches!(&gzip.image, Image::Bytes(_)));
            assert_eq!(plain.image.bytes(), gzip.image.bytes(), "{body}");
            assert_eq!(plain.coverage, gzip.coverage, "{body}");
            let (mut mapped_cache, mut owned_cache) =
                (SegmentCache::default(), SegmentCache::default());
            for epoch in [plain.coverage.0, plain.coverage.1].into_iter().chain(
                plain
                    .starts
                    .iter()
                    .flat_map(|t| [-1e-6, 0.0, 1e-6].map(|dt| t.add_seconds(dt).unwrap()))
                    .filter(|&t| plain.covers(t)),
            ) {
                let unpacked = plain.evaluate::<true>(epoch, &mut mapped_cache).unwrap();
                let unpacked_gzip = gzip.evaluate::<true>(epoch, &mut owned_cache).unwrap();
                assert_eq!(
                    unpacked.0.position_km.map(f64::to_bits),
                    unpacked_gzip.0.position_km.map(f64::to_bits),
                    "{body} {epoch:?}"
                );
                assert_eq!(
                    unpacked.0.velocity_km_s.map(f64::to_bits),
                    unpacked_gzip.0.velocity_km_s.map(f64::to_bits),
                    "{body} {epoch:?}"
                );
                assert_eq!(
                    unpacked.1.map(f64::to_bits),
                    unpacked_gzip.1.map(f64::to_bits),
                    "{body} {epoch:?}"
                );
                samples += 1;
            }
        }
        println!("{samples} states with bit-identical position, velocity and acceleration");
    }
}
