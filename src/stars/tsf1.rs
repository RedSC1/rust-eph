//! Compile Taiyin TSF1 records to the existing in-memory TSC1 provider.

use std::collections::{BTreeSet, HashMap};

use super::{
    fnv1a, normalize_alias, Error, ALIAS_BYTES, HAS_PARALLAX, HAS_RADIAL_VELOCITY, HEADER_BYTES,
    STAR_BYTES,
};

const BAD: Error = Error::InvalidTsf1;

fn put_string(table: &mut Vec<u8>, value: &[u8]) -> Result<u32, Error> {
    if value.contains(&0) {
        return Err(BAD);
    }
    let offset = u32::try_from(table.len()).map_err(|_| BAD)?;
    table.extend(value);
    table.push(0);
    Ok(offset)
}

pub(super) fn compile(text: &str) -> Result<Vec<u8>, Error> {
    let mut lines = text
        .lines()
        .map(str::trim)
        .filter(|s| !s.is_empty() && !s.starts_with('#'));
    if lines.next() != Some("TSF1") {
        return Err(BAD);
    }
    let mut fields = HashMap::new();
    for line in lines {
        let (key, value) = line.split_once('=').ok_or(BAD)?;
        let (key, value) = (key.trim(), value.trim());
        if key.is_empty() || value.is_empty() {
            return Err(BAD);
        }
        fields.insert(key, value);
    }
    if fields.get("version").and_then(|v| v.parse::<u32>().ok()) != Some(1) {
        return Err(BAD);
    }
    let count = fields
        .get("star_count")
        .and_then(|n| n.parse::<u32>().ok())
        .ok_or(BAD)?;
    if count == 0 || count as usize > fields.len() / 3 {
        return Err(BAD);
    }

    let mut strings = vec![0];
    let mut stars = Vec::new();
    let mut aliases = Vec::new();
    let mut epoch_min = f64::INFINITY;
    let mut epoch_max = f64::NEG_INFINITY;
    for i in 0..count {
        let key = |field| format!("star.{i}.{field}");
        let lookup = |field| fields.get(key(field).as_str()).copied();
        let number = |field, default: Option<f64>| {
            lookup(field).map_or_else(|| default.ok_or(BAD), |s| s.parse::<f64>().map_err(|_| BAD))
        };
        let id = lookup("id").ok_or(BAD)?;
        let name = lookup("name").unwrap_or(id);
        let canonical = normalize_alias(id);
        if canonical.is_empty() {
            return Err(BAD);
        }
        let record = [
            number("ra_deg", None)?,
            number("dec_deg", None)?,
            number("pm_ra_mas_yr", Some(0.0))?,
            number("pm_dec_mas_yr", Some(0.0))?,
            number("parallax_mas", Some(0.0))?,
            number("radial_velocity_km_s", Some(0.0))?,
            number("reference_epoch", Some(2000.0))?,
        ];
        if !record.iter().all(|v| v.is_finite())
            || !(-90.0..=90.0).contains(&record[1])
            || record[4] < 0.0
        {
            return Err(BAD);
        }
        let mut row = [0; STAR_BYTES];
        row[..4].copy_from_slice(&put_string(&mut strings, &canonical)?.to_le_bytes());
        row[4..8].copy_from_slice(&put_string(&mut strings, name.as_bytes())?.to_le_bytes());
        for (dst, value) in row[28..84].chunks_exact_mut(8).zip(record) {
            dst.copy_from_slice(&value.to_le_bytes());
        }
        let magnitude = number("magnitude", Some(f64::NAN))? as f32;
        row[84..88].copy_from_slice(&magnitude.to_le_bytes());
        row[88..90].copy_from_slice(&4_u16.to_le_bytes()); // TSC1_SOURCE_MANUAL
        let mut flags = if record[4] > 0.0 {
            HAS_PARALLAX
        } else {
            1 << 6
        };
        if record[5] != 0.0 {
            flags |= HAS_RADIAL_VELOCITY;
        }
        row[90..92].copy_from_slice(&flags.to_le_bytes());
        stars.extend(row);
        epoch_min = epoch_min.min(record[6]);
        epoch_max = epoch_max.max(record[6]);

        let names: BTreeSet<_> = std::iter::once(canonical)
            .chain(std::iter::once(normalize_alias(name)))
            .chain(
                lookup("aliases")
                    .unwrap_or("")
                    .split(',')
                    .map(normalize_alias),
            )
            .filter(|name| !name.is_empty())
            .collect();
        aliases.extend(names.into_iter().map(|name| (fnv1a(&name), name, i)));
    }
    aliases.sort_unstable();
    let mut alias_table = Vec::new();
    let alias_count = u32::try_from(aliases.len()).map_err(|_| BAD)?;
    for (hash, alias, index) in aliases {
        alias_table.extend(put_string(&mut strings, &alias)?.to_le_bytes());
        alias_table.extend(index.to_le_bytes());
        alias_table.extend(hash.to_le_bytes());
    }
    let mut bytes = vec![0; HEADER_BYTES];
    bytes[..4].copy_from_slice(b"TSC1");
    bytes[4..8].copy_from_slice(&1_u32.to_le_bytes());
    bytes[12..16].copy_from_slice(&count.to_le_bytes());
    bytes[16..20].copy_from_slice(&alias_count.to_le_bytes());
    for (dst, value) in bytes[20..52].chunks_exact_mut(8).zip([
        HEADER_BYTES,
        HEADER_BYTES + stars.len(),
        HEADER_BYTES + stars.len() + alias_count as usize * ALIAS_BYTES,
        strings.len(),
    ]) {
        dst.copy_from_slice(&(value as u64).to_le_bytes());
    }
    bytes[52..60].copy_from_slice(&epoch_min.to_le_bytes());
    bytes[60..68].copy_from_slice(&epoch_max.to_le_bytes());
    bytes.extend(stars);
    bytes.extend(alias_table);
    bytes.extend(strings);
    Ok(bytes)
}
