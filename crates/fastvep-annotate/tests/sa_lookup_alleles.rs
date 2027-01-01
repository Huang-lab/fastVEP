//! What the supplementary-annotation lookup asks each database, and in what form.
//!
//! Every database of alleles (`.osa`, `.osa2`, the ClinVar indices) is keyed on REF and ALT as a VCF
//! writes them, anchor base included. The parser trims an indel the way VEP does for the consequence
//! step: an insertion `A>AT` at 100 becomes `->T` at 101. Asked with the trimmed form, a database has
//! no record of an indel that it holds, which reads as "absent from gnomAD" and lets PM2 fire on a
//! common variant: both web servers did so once. Asked with the form of the record, it has none of an
//! allele that a longer one beside it pads: `CTT>ATT` is the SNV C>A. These tests hold what
//! `supplementary_for_alleles` asks.

use anyhow::Result;
use fastvep_annotate::{annotate_intergenic, sa_duplicate_answers, supplementary_for_alleles};
use fastvep_cache::annotation::{AnnotationProvider, AnnotationValue, SaMetadata};
use fastvep_cache::providers::SequenceProvider;
use fastvep_io::variant::VariationFeature;
use fastvep_io::vcf::VcfParser;
use std::sync::{Arc, Mutex};

/// A database that holds the records it was given, keyed as the real ones are, and remembers every
/// question it was asked.
struct Keyed {
    metadata: SaMetadata,
    holds: Vec<(String, u64, String, String)>,
    asked: Mutex<Vec<(u64, String, String)>>,
}

impl Keyed {
    fn new(json_key: &str, match_by_allele: bool, holds: Vec<(&str, u64, &str, &str)>) -> Self {
        Self {
            metadata: SaMetadata {
                name: json_key.into(),
                version: "1".into(),
                description: "test".into(),
                assembly: "GRCh38".into(),
                json_key: json_key.into(),
                match_by_allele,
                is_array: false,
                is_positional: !match_by_allele,
            },
            holds: holds
                .into_iter()
                .map(|(c, p, r, a)| (c.into(), p, r.into(), a.into()))
                .collect(),
            asked: Mutex::new(Vec::new()),
        }
    }
}

impl AnnotationProvider for Keyed {
    fn name(&self) -> &str {
        &self.metadata.name
    }
    fn json_key(&self) -> &str {
        &self.metadata.json_key
    }
    fn metadata(&self) -> &SaMetadata {
        &self.metadata
    }
    fn annotate_position(
        &self,
        chrom: &str,
        pos: u64,
        ref_allele: &str,
        alt_allele: &str,
    ) -> Result<Option<AnnotationValue>> {
        self.asked
            .lock()
            .unwrap()
            .push((pos, ref_allele.to_string(), alt_allele.to_string()));
        let found = if self.metadata.match_by_allele {
            self.holds.iter().any(|(c, p, r, a)| {
                *c == chrom && *p == pos && *r == ref_allele && *a == alt_allele
            })
        } else {
            self.holds
                .iter()
                .any(|(c, p, _, _)| *c == chrom && *p == pos)
        };
        Ok(found
            .then(|| AnnotationValue::Json(format!(r#"{{"from":"{}"}}"#, self.metadata.json_key))))
    }
}

/// One record of a VCF, parsed as the annotation loops parse it and given the placeholder rows
/// that stand for a variant with no overlapping transcript, which is all the lookup needs.
fn variant(chrom: &str, pos: u64, reference: &str, alt: &str) -> VariationFeature {
    let vcf = format!(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n{chrom}\t{pos}\t.\t{reference}\t{alt}\t.\t.\t.\n"
    );
    let mut vfs = VcfParser::new(vcf.as_bytes()).unwrap().read_all().unwrap();
    let mut vf = vfs.remove(0);
    annotate_intergenic(&mut vf);
    vf
}

fn ask(
    vf: &VariationFeature,
    providers: Vec<Box<dyn AnnotationProvider>>,
) -> std::collections::HashMap<String, Vec<(String, String)>> {
    supplementary_for_alleles(vf, &providers, None).by_allele
}

#[test]
fn an_insertion_is_looked_up_as_the_vcf_wrote_it() {
    let vf = variant("1", 100, "A", "AT");
    // What makes this a test of the form: the parser has trimmed the allele the databases hold.
    assert_eq!(vf.position.start, 101);
    assert_eq!(vf.ref_allele.to_string(), "-");

    let gnomad = Keyed::new("gnomad", true, vec![("1", 100, "A", "AT")]);
    let results = ask(&vf, vec![Box::new(gnomad)]);
    let found = &results["T"];
    assert_eq!(
        found.len(),
        1,
        "gnomAD holds `1:100 A>AT` and was not asked for it: {results:?}"
    );
    assert_eq!(found[0].0, "gnomad");
}

#[test]
fn a_deletion_is_looked_up_as_the_vcf_wrote_it() {
    let vf = variant("1", 200, "CAG", "C");
    assert_eq!(vf.position.start, 201);
    let clinvar = Keyed::new("clinvar", true, vec![("1", 200, "CAG", "C")]);
    let results = ask(&vf, vec![Box::new(clinvar)]);
    assert_eq!(
        results.values().map(Vec::len).sum::<usize>(),
        1,
        "ClinVar holds `1:200 CAG>C` and was not asked for it: {results:?}"
    );
}

#[test]
fn a_substitution_is_asked_as_it_always_was() {
    let vf = variant("1", 300, "A", "G");
    let db = Keyed::new("gnomad", true, vec![("1", 300, "A", "G")]);
    let results = ask(&vf, vec![Box::new(db)]);
    assert_eq!(results["G"].len(), 1);
}

/// A database that a test asks about after the run.
struct Shared(Arc<Keyed>);

impl AnnotationProvider for Shared {
    fn name(&self) -> &str {
        self.0.name()
    }
    fn json_key(&self) -> &str {
        self.0.json_key()
    }
    fn metadata(&self) -> &SaMetadata {
        self.0.metadata()
    }
    fn annotate_position(
        &self,
        c: &str,
        p: u64,
        r: &str,
        a: &str,
    ) -> Result<Option<AnnotationValue>> {
        self.0.annotate_position(c, p, r, a)
    }
}

/// A site with a substitution and an insertion is not minimised by the parser as a single-ALT record
/// is, and each of its alleles is asked as the VCF wrote it.
#[test]
fn each_allele_of_a_multiallelic_site_is_looked_up_as_the_vcf_wrote_it() {
    let vf = variant("1", 400, "A", "G,AT");
    let db = Keyed::new(
        "gnomad",
        true,
        vec![("1", 400, "A", "G"), ("1", 400, "A", "AT")],
    );
    let results = ask(&vf, vec![Box::new(db)]);
    assert_eq!(results.len(), 2, "{results:?}");
    for (allele, found) in &results {
        assert_eq!(found.len(), 1, "allele {allele} found nothing: {results:?}");
    }
}

/// A source that is not keyed by allele is asked by position alone, as the command line has always asked it.
#[test]
fn a_source_not_keyed_by_allele_is_asked_by_position_alone() {
    let vf = variant("1", 100, "A", "AT");
    let phylop = Arc::new(Keyed::new("phylop", false, vec![("1", 101, "", "")]));
    let results = ask(&vf, vec![Box::new(Shared(phylop.clone()))]);
    assert_eq!(results["T"].len(), 1, "{results:?}");
    let asked = phylop.asked.lock().unwrap();
    assert_eq!(asked.as_slice(), [(101, String::new(), String::new())]);
}

/// Two databases of one source that both hold an allele are recorded at the position the VCF gave,
/// which is the position the databases were asked at, and not at the trimmed one.
#[test]
fn a_source_answered_twice_is_recorded_at_the_position_it_was_asked_at() {
    let vf = variant("1", 100, "A", "AT");
    let first = Keyed::new("twice_for_the_test", true, vec![("1", 100, "A", "AT")]);
    let second = Keyed::new("twice_for_the_test", true, vec![("1", 100, "A", "AT")]);
    ask(&vf, vec![Box::new(first), Box::new(second)]);
    let lines = sa_duplicate_answers().report_lines();
    let line = lines
        .iter()
        .find(|l| l.contains("`twice_for_the_test`"))
        .unwrap_or_else(|| panic!("the duplicate was not reported: {lines:?}"));
    assert!(line.contains("at 1:100)"), "{line}");
}

/// A source with several alleles in a record can have padded them as the VCF has, and is asked for
/// them in that form before any other.
#[test]
fn a_database_that_pads_an_allele_as_the_vcf_does_is_found() {
    let vf = variant("1", 100, "CTT", "C,CT");
    let dbsnp = Arc::new(Keyed::new("dbsnp", true, vec![("1", 100, "CTT", "CT")]));
    let results = ask(&vf, vec![Box::new(Shared(dbsnp.clone()))]);
    assert_eq!(results["T"].len(), 1, "{results:?}");
    assert_eq!(results["-"].len(), 0, "{results:?}");
    let asked = dbsnp.asked.lock().unwrap();
    assert_eq!(
        *asked,
        [
            // minimal as it is written
            (100, "CTT".into(), "C".into()),
            (100, "CTT".into(), "CT".into()),
        ]
    );
}

/// The reference of the test below: runs of a base and repeats of two and three, which are where an
/// indel can be written in several places.
const REFERENCE: &str = "GATTTTTACACACAGCAGCAGCTTAGGGGCATCATCATCGTATATACCCCAGTCGGAAAAATGC";

struct Reference;

impl SequenceProvider for Reference {
    fn fetch_sequence(&self, _: &str, start: u64, end: u64) -> Result<Vec<u8>> {
        let bases = REFERENCE.get(start as usize - 1..end as usize);
        bases
            .map(|bases| bases.as_bytes().to_vec())
            .ok_or_else(|| anyhow::anyhow!("not on the contig"))
    }
}

/// `sa-build` takes off the bases that a record pads an allele with, and has no reference sequence to
/// move an indel by. So a database can have one where its source has it, and the same record asked for it
/// as it is written and at the leftmost of its places alone.
#[test]
fn an_indel_is_looked_up_where_its_record_has_it_as_well() {
    // the run of T at 3 to 7: the second allele takes one of them out, written at 5
    let vf = variant("1", 5, "TTTA", "T,TTA");
    let ask = |holds| {
        let database = Arc::new(Keyed::new("onekg", true, holds));
        let providers: Vec<Box<dyn AnnotationProvider>> = vec![Box::new(Shared(database.clone()))];
        let found = supplementary_for_alleles(&vf, &providers, Some(&Reference)).by_allele;
        let asked = database.asked.lock().unwrap().clone();
        (found[&vf.alt_alleles[1].to_string()].len(), asked)
    };
    let (found, asked) = ask(vec![("1", 5, "TTTA", "T")]);
    assert_eq!(found, 0);
    assert_eq!(
        asked[1..],
        [
            (5, "TTTA".into(), "TTA".into()),
            (5, "TT".into(), "T".into()),
            (2, "AT".into(), "A".into()),
        ]
    );
    for (pos, reference, alternate) in [(5, "TTTA", "TTA"), (5, "TT", "T"), (2, "AT", "A")] {
        let (found, _) = ask(vec![("1", pos, reference, alternate)]);
        assert_eq!(found, 1, "{pos} {reference}>{alternate}");
    }
}

fn normalized(
    sequence: Option<&dyn SequenceProvider>,
    pos: usize,
    reference: &str,
    alternate: &str,
) -> (u64, String, String) {
    let normalize = fastvep_cache::normalize::normalize_variant;
    let n = normalize(sequence, "1", pos as u64, reference, alternate);
    (n.pos, n.ref_allele, n.alt_allele)
}

/// An allele has the same answers whatever else is in its record: those that it has in a record of its
/// own, with no more bases than it takes and at the leftmost of its places. And it is found in what
/// `sa-build` makes of the record itself.
///
/// Every two of the changes of up to five bases that `changes_at` makes at a place of the reference are
/// written as one record, whose REF spans both and whose ALTs are padded to it.
#[test]
fn an_allele_is_answered_as_it_is_in_a_record_of_its_own() {
    // (REF, ALT) from `pos` on, as a caller writes the change by itself
    let changes_at = |pos: usize| -> Vec<(String, String)> {
        let here = |length: usize| REFERENCE[pos - 1..pos - 1 + length].to_string();
        let mut changes = Vec::new();
        for base in ["A", "C", "G", "T"] {
            changes.push((here(1), base.to_string()));
            for next in ["A", "C", "G", "T"] {
                changes.push((here(2), format!("{base}{next}")));
                changes.push((here(1), format!("{}{base}{next}", here(1))));
            }
            changes.push((here(1), format!("{}{base}", here(1))));
        }
        changes.extend((2..=6).map(|length| (here(length), here(1))));
        changes.retain(|(reference, alternate)| reference != alternate);
        changes
    };
    // what a VCF of one change to a record has for it, and what `sa-build` keeps of an allele
    let alone = |pos, reference: &str, alternate: &str| {
        normalized(Some(&Reference), pos, reference, alternate)
    };
    let kept = |pos, reference: &str, alternate: &str| normalized(None, pos, reference, alternate);
    // the answers for each ALT of a record: whether the database of alleles has it, and the base that
    // the database of positions was asked for
    let answers = |pos: usize, reference: &str, alts: &str, holds: &[(u64, String, String)]| {
        let vf = variant("1", pos as u64, reference, alts);
        let holds = holds
            .iter()
            .map(|(p, r, a)| ("1", *p, r.as_str(), a.as_str()))
            .collect();
        let positions = Arc::new(Keyed::new("phylop", false, vec![]));
        let providers: Vec<Box<dyn AnnotationProvider>> = vec![
            Box::new(Keyed::new("clinvar", true, holds)),
            Box::new(Shared(positions.clone())),
        ];
        let by_allele = supplementary_for_alleles(&vf, &providers, Some(&Reference)).by_allele;
        let found = |allele: usize| by_allele[&vf.alt_alleles[allele].to_string()].len();
        let asked = positions.asked.lock().unwrap();
        (0..vf.alt_alleles.len())
            .map(|allele| (found(allele), asked[allele].0))
            .collect::<Vec<_>>()
    };

    let mut padded = 0;
    for pos in 3..REFERENCE.len() - 8 {
        let changes = changes_at(pos);
        for (i, one) in changes.iter().enumerate() {
            for other in &changes[i + 1..] {
                let longest = one.0.len().max(other.0.len());
                let reference = &REFERENCE[pos - 1..pos - 1 + longest];
                let pad = |(r, a): &(String, String)| format!("{a}{}", &reference[r.len()..]);
                let (first, second) = (pad(one), pad(other));
                if first == second {
                    continue; // one change, written in two ways
                }
                let own = [alone(pos, &one.0, &one.1), alone(pos, &other.0, &other.1)];
                let together = answers(pos, reference, &format!("{first},{second}"), &own);
                let apart: Vec<_> = own
                    .iter()
                    .flat_map(|(p, r, a)| answers(*p as usize, r, a, &own))
                    .collect();
                assert_eq!(
                    together, apart,
                    "{pos} {reference}>{first},{second}, which are {own:?}"
                );
                assert_eq!((apart[0].0, apart[1].0), (1, 1), "{own:?}");

                let built = [&first, &second].map(|alternate| kept(pos, reference, alternate));
                let found = answers(pos, reference, &format!("{first},{second}"), &built);
                assert_eq!(
                    (found[0].0, found[1].0),
                    (1, 1),
                    "{pos} {reference}>{first},{second}, kept as {built:?}"
                );
                padded += usize::from(first.len() != one.1.len() || second.len() != other.1.len());
            }
        }
    }
    assert!(padded > 10_000, "{padded} records had a padded allele");
}
