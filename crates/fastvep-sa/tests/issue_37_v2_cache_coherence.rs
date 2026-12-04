//! Regression test for the v2 reader half of issue #37.
//!
//! The `Osa2Reader` keyed its chunk LRU on the raw query chromosome
//! while only resolving aliases deep inside `build_chunk`. A pipeline
//! that mixed `chr1` and `1` for the same physical chunk — or warmed
//! the cache via `preload("chr1")` and then served queries with `"1"`
//! — would double-key the cache (wasted RAM + re-decoded chunk) and
//! silently miss preload entirely. The fix canonicalizes the chromosome
//! against the archive's on-disk chrom set at every public entry point
//! before constructing any cache key.

use fastvep_cache::annotation::AnnotationProvider;
use fastvep_sa::fields::{Field, FieldType};
use fastvep_sa::reader_v2::Osa2Reader;
use fastvep_sa::writer_v2::{Osa2Metadata, Osa2Record, Osa2Writer};

fn metadata() -> Osa2Metadata {
    Osa2Metadata {
        format_version: 2,
        name: "gnomAD".into(),
        version: "v4.1".into(),
        assembly: "GRCh38".into(),
        json_key: "gnomad".into(),
        match_by_allele: true,
        is_array: false,
        is_positional: false,
        chunk_bits: 20,
        description: "test".into(),
    }
}

fn one_int_field() -> Vec<Field> {
    vec![Field {
        field: "AC".into(),
        alias: "allAc".into(),
        ftype: FieldType::Integer,
        multiplier: 1,
        zigzag: false,
        missing_value: u32::MAX,
        missing_string: ".".into(),
        description: String::new(),
    }]
}

#[test]
fn v2_reader_resolves_chr_query_against_bare_keyed_archive() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("v2_bare.osa2");

    let fields = one_int_field();
    let records: Vec<Osa2Record> = (0..16)
        .map(|i| Osa2Record {
            chrom: "1".into(),
            position: 10_000 + i * 100,
            ref_allele: b"A".to_vec(),
            alt_allele: b"G".to_vec(),
            values: vec![i + 1],
            json_blob: None,
        })
        .collect();

    let writer = Osa2Writer::new(metadata(), fields);
    writer
        .write_all(std::fs::File::create(&path).unwrap(), &records)
        .unwrap();

    let reader = Osa2Reader::open(&path).unwrap();

    // chr*-prefixed query hits a bare-keyed archive.
    let hit = reader.annotate_position("chr1", 10_500, "A", "G").unwrap();
    assert!(
        hit.is_some(),
        "chr1 query must resolve against bare archive"
    );

    // And the bare form still works.
    let hit = reader.annotate_position("1", 10_500, "A", "G").unwrap();
    assert!(
        hit.is_some(),
        "bare query must resolve against bare archive"
    );
}

#[test]
fn v2_reader_preload_chr_warms_cache_for_bare_query() {
    // The original bug: preload("chr1") only resolved aliases inside
    // `build_chunk`, but `load_chunk` keyed the LRU on the raw chrom.
    // A subsequent `query("1", ...)` then missed the cache and went
    // back to disk. Now both sides canonicalize against the archive,
    // so the preload and the query share a single cache slot.
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("v2_preload.osa2");

    let fields = one_int_field();
    let records: Vec<Osa2Record> = (0..16)
        .map(|i| Osa2Record {
            chrom: "1".into(),
            position: 10_000 + i * 100,
            ref_allele: b"A".to_vec(),
            alt_allele: b"G".to_vec(),
            values: vec![i + 1],
            json_blob: None,
        })
        .collect();
    let writer = Osa2Writer::new(metadata(), fields);
    writer
        .write_all(std::fs::File::create(&path).unwrap(), &records)
        .unwrap();

    let reader = Osa2Reader::open(&path).unwrap();

    // Warm the cache via the chr*-prefixed style.
    reader.preload("chr1", &[10_500u64]).unwrap();

    // Now query with the bare form. If the cache key is not canonicalized this
    // re-decodes the chunk, which is exactly the expensive path the preload is
    // supposed to amortize. `chunk_load_count` makes that observable: the
    // preload is the only chunk build, and every later query - in either
    // spelling - must be served from the cache it warmed.
    let after_preload = reader.chunk_load_count();
    assert_eq!(after_preload, 1, "preload should build exactly one chunk");

    let hit = reader.annotate_position("1", 10_500, "A", "G").unwrap();
    assert!(hit.is_some());
    for chrom in ["1", "chr1"] {
        for pos in [10_000u64, 10_500, 11_500] {
            reader.annotate_position(chrom, pos, "A", "G").unwrap();
        }
    }
    assert_eq!(
        reader.chunk_load_count(),
        after_preload,
        "queries after preload must hit the warmed chunk, not rebuild it"
    );
}

#[test]
fn v2_reader_misses_absent_chromosomes_without_touching_the_chunk_cache() {
    // `resolve_chrom` used to fall back to the raw query name when no alias
    // matched, so a query for a contig the archive does not carry still built a
    // cache key and went looking for a chunk. Returning a miss up front keeps
    // the shared cache free of keys that can never hit — which matters on a
    // per-chromosome `--sa-dir`, where every shard is asked about every contig.
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("v2_absent.osa2");

    let fields = one_int_field();
    let records: Vec<Osa2Record> = (0..8)
        .map(|i| Osa2Record {
            chrom: "chr1".into(),
            position: 10_000 + i * 100,
            ref_allele: b"A".to_vec(),
            alt_allele: b"G".to_vec(),
            values: vec![i + 1],
            json_blob: None,
        })
        .collect();
    let writer = Osa2Writer::new(metadata(), fields);
    writer
        .write_all(std::fs::File::create(&path).unwrap(), &records)
        .unwrap();

    let reader = Osa2Reader::open(&path).unwrap();

    // Contigs the shard does not carry: a real one, an alias of a real one that
    // is still absent, and a nonsense name.
    for chrom in ["chr2", "2", "chrM", "MT", "not_a_contig", ""] {
        assert!(
            reader
                .annotate_position(chrom, 10_000, "A", "G")
                .unwrap()
                .is_none(),
            "query on absent contig '{chrom}' should miss"
        );
        reader.preload(chrom, &[10_000u64]).unwrap();
    }
    assert_eq!(
        reader.chunk_load_count(),
        0,
        "absent contigs must not build or key any chunk"
    );

    // The contig that IS present still works, in either spelling.
    assert!(reader
        .annotate_position("chr1", 10_000, "A", "G")
        .unwrap()
        .is_some());
    assert!(reader
        .annotate_position("1", 10_000, "A", "G")
        .unwrap()
        .is_some());
    assert_eq!(reader.chunk_load_count(), 1);
}

/// #198: an archive that holds an unplaced or alternate contig under UCSC's name or under the
/// accession Ensembl names it by answers a query in either, and another accession is another
/// contig.
#[test]
fn v2_reader_resolves_both_spellings_of_an_unplaced_contig() {
    for stored in ["chr16_KI270728v1_random", "KI270728.1"] {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("v2_contig.osa2");
        let records: Vec<Osa2Record> = (0..4)
            .map(|i| Osa2Record {
                chrom: stored.into(),
                position: 10_000 + i * 100,
                ref_allele: b"A".to_vec(),
                alt_allele: b"G".to_vec(),
                values: vec![i + 1],
                json_blob: None,
            })
            .collect();
        Osa2Writer::new(metadata(), one_int_field())
            .write_all(std::fs::File::create(&path).unwrap(), &records)
            .unwrap();
        let reader = Osa2Reader::open(&path).unwrap();

        for query in ["chr16_KI270728v1_random", "KI270728.1", "chrUn_KI270728v1"] {
            let hit = reader.annotate_position(query, 10_100, "A", "G").unwrap();
            assert!(hit.is_some(), "stored as {stored}, queried as {query}");
        }
        for other in ["chr16_KI270729v1_random", "KI270728.2"] {
            let miss = reader.annotate_position(other, 10_100, "A", "G").unwrap();
            assert!(
                miss.is_none(),
                "stored as {stored}, {other} is another contig"
            );
        }
    }
}
