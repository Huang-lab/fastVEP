//! Pins the allocation behaviour of `supplementary_for_alleles`.
//!
//! It is asked once per record that has transcript rows, and the answer does not depend on the
//! transcript: one question per distinct allele, however many transcripts the variant overlaps.
//! The loop that finds the distinct alleles used to print every (transcript, allele) slot into a
//! `String` and only then ask whether the allele had been answered, so a variant with 200
//! transcripts (a window of `--distance 500000` has hundreds) built 200 strings to keep one.
//!
//! This file installs a counting global allocator that counts the allocations of the thread that is
//! measured and of no other: the test harness has a thread of its own that allocates while a test
//! runs, and a count of the whole process took those into the window.

use anyhow::Result;
use fastvep_annotate::{annotate_intergenic, supplementary_for_alleles};
use fastvep_cache::annotation::{AnnotationProvider, AnnotationValue, SaMetadata};
use fastvep_io::variant::VariationFeature;
use fastvep_io::vcf::VcfParser;
use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;

thread_local! {
    static ALLOCS: Cell<usize> = const { Cell::new(0) };
}

struct Counting;

unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        ALLOCS.with(|count| count.set(count.get() + 1));
        unsafe { System.alloc(layout) }
    }
    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        unsafe { System.dealloc(ptr, layout) }
    }
    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        ALLOCS.with(|count| count.set(count.get() + 1));
        unsafe { System.realloc(ptr, layout, new_size) }
    }
}

#[global_allocator]
static ALLOCATOR: Counting = Counting;

fn allocations_during<F: FnOnce()>(f: F) -> usize {
    let before = ALLOCS.with(Cell::get);
    f();
    ALLOCS.with(Cell::get) - before
}

/// A database that holds nothing and allocates nothing when asked, so that what is counted is the
/// loop around the question.
struct Empty(SaMetadata);

impl AnnotationProvider for Empty {
    fn name(&self) -> &str {
        &self.0.name
    }
    fn json_key(&self) -> &str {
        &self.0.json_key
    }
    fn metadata(&self) -> &SaMetadata {
        &self.0
    }
    fn annotate_position(
        &self,
        _chrom: &str,
        _pos: u64,
        _ref_allele: &str,
        _alt_allele: &str,
    ) -> Result<Option<AnnotationValue>> {
        Ok(None)
    }
}

fn provider() -> Box<dyn AnnotationProvider> {
    Box::new(Empty(SaMetadata {
        name: "db".into(),
        version: "1".into(),
        description: "test".into(),
        assembly: "GRCh38".into(),
        json_key: "db".into(),
        match_by_allele: true,
        is_array: false,
        is_positional: false,
    }))
}

/// A multi-allelic record whose rows (one per ALT) are each repeated `copies` times, as a record
/// that overlaps `copies` transcripts has each of its alleles repeated on every one of them.
fn variant_over(copies: usize) -> VariationFeature {
    let vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t100\t.\tA\tG,T\t.\t.\t.\n";
    let mut vfs = VcfParser::new(vcf.as_bytes()).unwrap().read_all().unwrap();
    let mut vf = vfs.remove(0);
    annotate_intergenic(&mut vf);
    let rows = std::mem::take(&mut vf.transcript_variations);
    vf.transcript_variations = rows
        .iter()
        .flat_map(|row| std::iter::repeat_n(row.clone(), copies))
        .collect();
    vf
}

#[test]
fn the_lookup_allocates_per_distinct_allele_and_not_per_transcript() {
    let providers = vec![provider()];
    let few = variant_over(1);
    let many = variant_over(100);
    assert_eq!(few.transcript_variations.len(), 2, "one row per ALT");
    assert_eq!(
        many.transcript_variations.len(),
        200,
        "the fixture has to overlap many transcripts"
    );

    let mut answered_few = 0;
    let mut answered_many = 0;
    let on_few = allocations_during(|| {
        answered_few = supplementary_for_alleles(&few, &providers, None, false)
            .by_allele
            .len();
    });
    let on_many = allocations_during(|| {
        answered_many = supplementary_for_alleles(&many, &providers, None, false)
            .by_allele
            .len();
    });

    assert_eq!(answered_few, 2, "two ALTs, so two distinct alleles");
    assert_eq!(answered_many, 2, "the same alleles are answered either way");
    assert_eq!(
        on_many, on_few,
        "{on_many} allocations over 200 transcripts against {on_few} over two: the lookup pays per transcript"
    );
}
