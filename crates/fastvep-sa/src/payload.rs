//! The container that `.osa.idx`, `.osi` and `.oga` files share: a magic, the schema version, the length
//! of the payload, the payload (bincode), and a CRC-32 of the payload.
//!
//! The CRC-32 comes after the payload and is not counted in the length, because files were written for a
//! long time without it. A reader from before it takes `length` bytes and stops, so it reads the files that
//! have one. A file that ends where its payload ends is one of the old files, and is read as it is: nothing
//! in it says whether it is damaged, and rebuilding it is what adds the check.

use crate::common::{MAX_INDEX_PAYLOAD, SCHEMA_VERSION};
use anyhow::{Context, Result};
use flate2::Crc;
use serde::de::DeserializeOwned;
use serde::{Serialize, Serializer};
use std::collections::{BTreeMap, HashMap};
use std::io::{Read, Write};

/// What stands between the payload and its CRC-32.
const CRC_TAG: &[u8; 8] = b"FSTCRC32";

fn crc32(bytes: &[u8]) -> u32 {
    let mut crc = Crc::new();
    crc.update(bytes);
    crc.sum()
}

/// Write `value` as the file that starts with `magic`.
pub(crate) fn write<T: Serialize>(
    writer: &mut impl Write,
    magic: &[u8; 8],
    value: &T,
) -> Result<()> {
    let payload = bincode::serialize(value)?;
    writer.write_all(magic)?;
    writer.write_all(&SCHEMA_VERSION.to_le_bytes())?;
    writer.write_all(&(payload.len() as u64).to_le_bytes())?;
    writer.write_all(&payload)?;
    writer.write_all(CRC_TAG)?;
    writer.write_all(&crc32(&payload).to_le_bytes())?;
    Ok(())
}

/// Read what [`write`] wrote. `kind` is the extension of the file, for the messages.
///
/// Nothing is deserialized before the CRC-32 is checked.
pub(crate) fn read<T: DeserializeOwned>(
    reader: &mut impl Read,
    magic: &[u8; 8],
    kind: &str,
) -> Result<T> {
    let ends_early = || format!("the {kind} file ends early: it is part of a copy or a download");
    let mut head = [0u8; 18];
    reader.read_exact(&mut head).with_context(ends_early)?;
    anyhow::ensure!(
        head[..8] == *magic,
        "this is not a {kind} file: it starts with {:?} and not {:?}",
        String::from_utf8_lossy(&head[..8]),
        String::from_utf8_lossy(magic)
    );
    let version = u16::from_le_bytes([head[8], head[9]]);
    anyhow::ensure!(
        version == SCHEMA_VERSION,
        "unsupported schema version {version} of a {kind} file: this build reads {SCHEMA_VERSION}"
    );
    let len = u64::from_le_bytes(head[10..].try_into()?);
    let mut payload = usize::try_from(len)
        .ok()
        .filter(|_| len <= MAX_INDEX_PAYLOAD)
        .map(|len| vec![0u8; len])
        .with_context(|| format!("the {kind} file says it holds {len} bytes, which none does"))?;
    reader.read_exact(&mut payload).with_context(ends_early)?;

    let mut trailer = Vec::new();
    // One byte more than there should be, to notice what follows it.
    reader
        .take(CRC_TAG.len() as u64 + 5)
        .read_to_end(&mut trailer)?;
    if !trailer.is_empty() {
        let recorded = trailer
            .strip_prefix(CRC_TAG)
            .and_then(|crc| Some(u32::from_le_bytes(crc.try_into().ok()?)));
        let found = crc32(&payload);
        anyhow::ensure!(
            recorded == Some(found),
            "the {kind} file is damaged: its CRC-32 is {found:08x} and should be {}",
            recorded.map_or_else(|| "at its end".to_string(), |crc| format!("{crc:08x}"))
        );
    }
    Ok(bincode::deserialize(&payload)?)
}

/// For `#[serde(serialize_with)]`: a map in the order of its keys.
///
/// The iteration order of a `HashMap` is another one in every process, so one database built twice was two
/// files with one content, and a rebuilt database could not be checked against the one it replaces by its
/// hash. A sorted map is written as a `HashMap` is, its length and then its entries, so the format is the same.
pub(crate) fn in_key_order<S: Serializer, V: Serialize>(
    map: &HashMap<String, V>,
    serializer: S,
) -> std::result::Result<S::Ok, S::Error> {
    map.iter().collect::<BTreeMap<_, _>>().serialize(serializer)
}

#[cfg(test)]
mod tests {
    use super::*;

    const MAGIC: &[u8; 8] = b"TESTS_01";

    fn file() -> Vec<u8> {
        let mut bytes = Vec::new();
        write(&mut bytes, MAGIC, &("BRCA1".to_string(), 0.000026f64)).unwrap();
        bytes
    }

    fn open(bytes: &[u8]) -> Result<(String, f64)> {
        read(&mut &bytes[..], MAGIC, ".test")
    }

    /// The layout that every reader before the CRC-32 reads: it takes `length` bytes and stops.
    #[test]
    fn the_crc_comes_after_a_file_that_older_readers_take_whole() {
        let payload = bincode::serialize(&("BRCA1".to_string(), 0.000026f64)).unwrap();
        let mut old = MAGIC.to_vec();
        old.extend_from_slice(&SCHEMA_VERSION.to_le_bytes());
        old.extend_from_slice(&(payload.len() as u64).to_le_bytes());
        old.extend_from_slice(&payload);

        assert!(file().starts_with(&old));
        assert_eq!(file().len(), old.len() + 12);
        // and an old file, which ends there, is read
        assert_eq!(open(&old).unwrap(), open(&file()).unwrap());
    }

    #[test]
    fn a_file_that_ends_early_or_goes_on_is_refused() {
        let whole = file();
        let payload_ends = whole.len() - 12;
        for len in (0..whole.len()).filter(|&len| len != payload_ends) {
            assert!(open(&whole[..len]).is_err(), "cut to {len} bytes");
        }
        let mut longer = whole.clone();
        longer.push(0);
        assert!(open(&longer).is_err());
    }

    #[test]
    fn a_length_that_no_file_has_is_refused_before_memory_is_set_aside() {
        let mut bytes = file();
        bytes[10..18].copy_from_slice(&u64::MAX.to_le_bytes());
        let err = open(&bytes).unwrap_err().to_string();
        assert!(err.contains("which none does"), "{err}");
    }
}
