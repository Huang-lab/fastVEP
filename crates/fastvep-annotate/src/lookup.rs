//! How an allele of a variant is looked up in what is kept by allele: the databases, the curated
//! functional evidence, ClinVar's splice index and the curated frequency exceptions.

use anyhow::Result;
use fastvep_cache::annotation::{AnnotationProvider, AnnotationValue};
use fastvep_cache::normalize::{normalize_variant, NormalizedVariant};
use fastvep_cache::providers::SequenceProvider;
use fastvep_core::Allele;
use fastvep_io::variant::VariationFeature;
use std::borrow::Cow;
use std::cell::OnceCell;

/// An allele of a variant, to look up as if it had a VCF record of its own.
///
/// A record has one `REF` for all of its `ALT`s, so it writes an allele with bases that the allele
/// does not change whenever another one is longer: `CTT` to `C,ATT` is a deletion and C>A. What an
/// allele is looked up in has a record for each change, with no more bases than the change takes and,
/// for an indel in a repeat, at the leftmost of its places. Asked for `CTT>ATT`, gnomAD has nothing,
/// which is also what it has for a variant that nobody carries: a common SNV beside a deletion was
/// "absent from gnomAD" and PM2, where the same SNV alone was BA1.
///
/// Neither is it asked with the alleles as the parser trims them for the consequence step (`-` for an
/// empty allele, the position moved past the anchor), which no database has.
pub struct AlleleQuery<'a> {
    vf: &'a VariationFeature,
    pos: u64,
    reference: Cow<'a, str>,
    alternate: Cow<'a, str>,
    sequence: Option<&'a dyn SequenceProvider>,
    rewritten: OnceCell<Vec<NormalizedVariant>>,
}

impl<'a> AlleleQuery<'a> {
    /// The alternate allele numbered `alt`, from 0. `sequence` is what an indel is moved to the leftmost
    /// place by; without it, the bases that the allele does not change are left out all the same.
    pub fn new(
        vf: &'a VariationFeature,
        alt: usize,
        sequence: Option<&'a dyn SequenceProvider>,
    ) -> Self {
        let written = vf
            .vcf_fields
            .as_ref()
            .and_then(|vcf| Some((vcf.pos, &vcf.ref_allele, vcf.alt.split(',').nth(alt)?)));
        match written {
            Some((pos, reference, alternate)) => Self {
                vf,
                pos,
                reference: reference.into(),
                alternate: alternate.into(),
                sequence,
                rewritten: OnceCell::new(),
            },
            // The variant is not from a VCF.
            None => Self::parsed(vf, &vf.alt_alleles[alt], sequence),
        }
    }

    /// An allele as the parser has it, for one that is no `ALT` of the record.
    pub(crate) fn parsed(
        vf: &'a VariationFeature,
        allele: &Allele,
        sequence: Option<&'a dyn SequenceProvider>,
    ) -> Self {
        Self {
            vf,
            pos: vf.position.start,
            reference: vf.ref_allele.to_string().into(),
            alternate: allele.to_string().into(),
            sequence,
            rewritten: OnceCell::new(),
        }
    }

    /// What `look` finds for the allele at a position, by its `REF` and `ALT`.
    ///
    /// It is asked for the allele as the VCF wrote it and then, while there is nothing, for it without
    /// the bases that it does not change and for it at the leftmost of its places. What is looked in can
    /// have it in any of the three: padded as the VCF has it, if it has several alleles in a record;
    /// where its source has it, if `sa-build` took those bases off, since that has no reference sequence
    /// to move an indel by; and at the leftmost place, where a release has its indels.
    pub fn find<T>(&self, look: impl Fn(u64, &str, &str) -> Option<T>) -> Option<T> {
        look(self.pos, &self.reference, &self.alternate).or_else(|| {
            let mut others = self.rewritten().iter();
            others.find_map(|way| look(way.pos, &way.ref_allele, &way.alt_allele))
        })
    }

    /// What a database holds for the allele, or, if it is not kept by allele, for the first base that
    /// the allele changes.
    pub fn ask(&self, database: &dyn AnnotationProvider) -> Result<Option<AnnotationValue>> {
        let chromosome = &self.vf.position.chromosome;
        if !database.metadata().match_by_allele {
            return database.annotate_position(chromosome, self.start(), "", "");
        }
        self.find(|pos, reference, alternate| {
            database
                .annotate_position(chromosome, pos, reference, alternate)
                .transpose()
        })
        .transpose()
    }

    pub(crate) fn chromosome(&self) -> &str {
        &self.vf.position.chromosome
    }

    /// Where the VCF has the allele.
    pub(crate) fn position(&self) -> u64 {
        self.pos
    }

    /// The change by itself: `POS`, `REF` and `ALT`, the same whichever way a record writes it.
    pub(crate) fn change(&self) -> (u64, &str, &str) {
        match self.rewritten().last() {
            Some(change) => (change.pos, &change.ref_allele, &change.alt_allele),
            None => (self.pos, &self.reference, &self.alternate),
        }
    }

    /// The other ways to write the allele, in the order they are looked up in: without the bases that
    /// it does not change, and that at the leftmost of its places. One that is as the VCF has it, or
    /// like the one before it, is left out.
    fn rewritten(&self) -> &[NormalizedVariant] {
        self.rewritten.get_or_init(|| {
            // One base for another is as short as it gets, and most alleles are that.
            let is_a_base = |allele: &str| matches!(allele.as_bytes(), [b'A'..=b'Z']);
            if is_a_base(&self.reference) && is_a_base(&self.alternate) {
                return Vec::new();
            }
            let chromosome = &self.vf.position.chromosome;
            let (reference, alternate) = (&*self.reference, &*self.alternate);
            let by =
                |sequence| normalize_variant(sequence, chromosome, self.pos, reference, alternate);
            let as_written = |way: &NormalizedVariant| {
                (way.pos, &*way.ref_allele, &*way.alt_allele) == (self.pos, reference, alternate)
            };
            let leftmost = by(self.sequence);
            // What is as short as it gets and leftmost has no base to take off.
            if as_written(&leftmost) {
                return Vec::new();
            }
            let mut ways = vec![by(None), leftmost];
            ways.dedup();
            ways.retain(|way| !as_written(way));
            ways
        })
    }

    /// The first and the last base that the allele changes, by itself: another allele of its record can
    /// reach farther. One that only puts bases between two has the second of them for its first, and
    /// the first for its last.
    pub(crate) fn span(&self) -> (u64, u64) {
        let (pos, reference, alternate) = self.change();
        let is_bases = |allele: &str| allele.bytes().all(|base| base.is_ascii_alphabetic());
        if !is_bases(reference) || !is_bases(alternate) {
            // a symbolic allele, or one that is not from a VCF
            return (self.vf.position.start, self.vf.position.end);
        }
        let (reference, alternate) = (reference.as_bytes(), alternate.as_bytes());
        let same = |(r, a): &(&u8, &u8)| r == a;
        let before = reference.iter().zip(alternate).take_while(same).count();
        let (reference, alternate) = (&reference[before..], &alternate[before..]);
        let from_the_end = reference.iter().rev().zip(alternate.iter().rev());
        let changed = reference.len() - from_the_end.take_while(same).count();
        let start = pos + before as u64;
        (start, start + changed as u64 - 1)
    }

    /// The first base that the allele changes, or that it puts bases before.
    fn start(&self) -> u64 {
        self.span().0
    }

    /// Whether the allele puts bases between two that it leaves as they are.
    pub(crate) fn is_pure_insertion(&self) -> bool {
        let (_, reference, alternate) = self.change();
        // The base that it is anchored on is the one before it, or at the start of a contig the one after.
        let is_anchored = alternate.starts_with(reference) || alternate.ends_with(reference);
        reference == "-" || (reference.len() == 1 && alternate.len() > 1 && is_anchored)
    }
}
