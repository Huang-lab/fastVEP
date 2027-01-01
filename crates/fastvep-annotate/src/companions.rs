//! The other variants of a gene that the proband has and that ClinVar calls Pathogenic or Likely
//! pathogenic, which PM3 and BP2 assess a variant against, and in a recessive gene PS2 and PM6.
//!
//! The other of such a pair can be anywhere in the VCF. So it is looked for in a pass over the whole of
//! it ([`Trio::find_companions`]), before any variant is classified, and each is then classified once,
//! with what was found.
//!
//! They were looked for among the variants of a batch, once those were annotated, by the rows that
//! each had. A pair with 1,023 records between its two was missed. A variant was its own companion
//! once for every other transcript of its gene, which made nine transcripts a Likely pathogenic call.
//! And with a pick, a variant had a row in one gene only, which could be another gene than the pair's.

use crate::lookup::AlleleQuery;
use crate::phase::CarriedAllele;
use crate::trio::Trio;
use crate::variant::{KnownVariants, VariantAnnotator};
use anyhow::Result;
use fastvep_cache::annotation::AnnotationValue;
use fastvep_classification::{
    gnomad_record, ClinvarData, CompanionVariant, CompanionVariants, GnomadData, LoadedSources,
    Source,
};
use fastvep_core::Impact;
use fastvep_io::known::KnownFlags;
use fastvep_io::variant::{AlleleAnnotation, VariationFeature};
use rayon::prelude::*;
use std::borrow::Borrow;
use std::collections::{HashMap, HashSet};
use std::sync::Arc;

/// How many records are held at a time, for the threads to share out.
const BATCH: usize = 1024;

/// What the pass over the VCF found.
#[derive(Debug, Default)]
pub(crate) struct Companions {
    /// By chromosome, and there by the symbol of the gene.
    genes: HashMap<String, HashMap<String, InGene>>,
    /// Whether all of the VCF was looked through, with a ClinVar to ask.
    searched: bool,
}

#[derive(Debug, Default)]
struct InGene {
    found: Vec<Companion>,
    /// ClinVar could not be read for a variant of the gene.
    unread: bool,
}

#[derive(Debug)]
struct Companion {
    allele: CarriedAllele,
    /// Its HGVSc on the transcripts of the gene, by the name of the transcript.
    descriptions: Vec<(Arc<str>, String)>,
    clinvar: ClinvarData,
    gnomad: Option<GnomadData>,
    sources: LoadedSources,
}

impl Trio {
    /// Look for the companions among `records`, all those of the VCF. `annotator` is what the run
    /// annotates its variants with.
    pub fn find_companions<V: Borrow<VariationFeature> + Send + Sync>(
        &mut self,
        annotator: &VariantAnnotator<'_>,
        records: impl IntoIterator<Item = Result<V>>,
    ) -> Result<()> {
        // Without ClinVar there is nothing to ask, and that none was found says nothing.
        let has_clinvar = |sources: LoadedSources| sources.has(Source::Clinvar);
        if !annotator.classifier.is_some_and(|c| has_clinvar(c.sources)) {
            return Ok(());
        }
        let mut records = records.into_iter();
        loop {
            let batch: Vec<V> = records.by_ref().take(BATCH).collect::<Result<_>>()?;
            if batch.is_empty() {
                break;
            }
            let found: Vec<_> = batch
                .par_iter()
                .flat_map_iter(|vf| self.companions_in(vf.borrow(), annotator))
                .collect();
            for (chromosome, gene, companion) in found {
                let genes = self.companions.genes.entry(chromosome).or_default();
                let gene = genes.entry(gene).or_default();
                match companion {
                    None => gene.unread = true,
                    // A VCF can have a variant in two records.
                    Some(companion) if gene.has(&companion.allele) => {}
                    Some(companion) => gene.found.push(companion),
                }
            }
        }
        self.companions.searched = true;
        Ok(())
    }

    /// What `vf` is a companion with, by the chromosome and the gene. `None` in the place of one is an
    /// allele that ClinVar could not be read for.
    fn companions_in(
        &self,
        vf: &VariationFeature,
        annotator: &VariantAnnotator<'_>,
    ) -> Vec<(String, String, Option<Companion>)> {
        // A structural variant has no classification.
        let Some(classifier) = annotator.classifier.filter(|_| vf.sv.is_none()) else {
            return Vec::new();
        };
        // This is asked of every variant that the proband has, and few have an answer.
        let calls = self.calls(vf);
        let candidates: Vec<(usize, CarriedAllele, Option<ClinvarData>)> = (0..vf
            .alt_alleles
            .len())
            .filter_map(|alt| {
                let query = AlleleQuery::new(vf, alt, annotator.sequence);
                // A genotype numbers the alternate alleles from 1.
                let number = alt as u32 + 1;
                let allele = CarriedAllele::new(self, vf, number, query.change(), &calls)?;
                match clinvar_record(&query, annotator) {
                    Ok(record) => {
                        let record = record.filter(|record| record.companion_class().is_some())?;
                        Some((alt, allele, Some(record)))
                    }
                    // This is reported when the variant itself is annotated.
                    Err(_) => Some((alt, allele, None)),
                }
            })
            .collect();
        if candidates.is_empty() {
            return Vec::new();
        }

        // On every transcript, whatever the run writes: with a pick, a variant can be left with the row
        // of another gene.
        let annotator = VariantAnnotator {
            pick: None,
            hgvs: true,
            known: KnownFlags::default(),
            classifier: None,
            ..*annotator
        };
        let mut annotated = vf.clone();
        annotator.annotate(&mut annotated, &KnownVariants::default());
        // Of the annotated one, which knows the lookups that failed.
        let coverage = classifier.coverage;
        let sources = coverage.sources_for(classifier.sources, &annotated);
        let mut companions = Vec::new();
        for (alt, allele, clinvar) in candidates {
            // the gene, the transcript, and what the allele is there
            let rows: Vec<(&str, &Arc<str>, &AlleleAnnotation)> = annotated
                .transcript_variations
                .iter()
                .filter_map(|row| {
                    let gene = row.gene_symbol.as_deref().filter(|gene| is_a_name(gene))?;
                    let is_it = |aa: &&AlleleAnnotation| aa.allele == vf.alt_alleles[alt];
                    let aa = row.allele_annotations.iter().find(is_it)?;
                    Some((gene, &row.transcript_id, aa))
                })
                .collect();
            let effects: Vec<_> = rows
                .iter()
                .map(|(gene, _, aa)| (*gene, aa.impact, aa.distance))
                .collect();
            for gene in genes_affected(&effects) {
                let companion = clinvar.as_ref().map(|clinvar| {
                    let of_the_gene = rows.iter().filter(|(symbol, ..)| *symbol == gene);
                    // the databases answer for the allele, whatever the row
                    let (gnomad, mut sources) = gnomad_record(&rows[0].2.supplementary, sources);
                    if gnomad.is_none() {
                        let query = AlleleQuery::new(vf, alt, annotator.sequence);
                        let config = classifier.config;
                        sources = coverage.sources_without_a_record(sources, &query, config);
                    }
                    Companion {
                        allele: allele.clone(),
                        descriptions: of_the_gene
                            .filter_map(|(_, transcript, aa)| {
                                Some(((*transcript).clone(), aa.hgvsc.clone()?))
                            })
                            .collect(),
                        clinvar: clinvar.clone(),
                        gnomad,
                        sources,
                    }
                });
                companions.push((vf.position.chromosome.to_string(), gene.into(), companion));
            }
        }
        companions
    }

    /// How many variants were found, or `None` if they could not be looked for.
    pub fn companions_found(&self) -> Option<usize> {
        let variants = |genes: &HashMap<String, InGene>| {
            let found = genes.values().flat_map(|gene| &gene.found);
            let changes: HashSet<_> = found.map(|companion| companion.allele.change()).collect();
            changes.len()
        };
        let by_chromosome = self.companions.genes.values();
        self.companions
            .searched
            .then(|| by_chromosome.map(variants).sum())
    }

    /// The companions in `gene` of an allele that the proband has, by their names on `transcript`.
    pub(crate) fn companions(
        &self,
        allele: &CarriedAllele,
        chromosome: &str,
        gene: &str,
        transcript: &str,
    ) -> CompanionVariants {
        if !is_a_name(gene) {
            return CompanionVariants::default();
        }
        let genes = self.companions.genes.get(chromosome);
        let Some(gene) = genes.and_then(|genes| genes.get(gene)) else {
            return CompanionVariants {
                found: Vec::new(),
                complete: self.companions.searched,
            };
        };
        CompanionVariants {
            found: gene
                .found
                .iter()
                // the allele is there itself when it is one that ClinVar calls pathogenic
                .filter(|companion| companion.allele.change() != allele.change())
                .map(|companion| CompanionVariant {
                    name: companion.name(chromosome, transcript),
                    phase: allele.phase(&companion.allele),
                    clinvar: companion.clinvar.clone(),
                    gnomad: companion.gnomad.clone(),
                    sources: companion.sources,
                })
                .collect(),
            complete: self.companions.searched && !gene.unread,
        }
    }
}

impl InGene {
    fn has(&self, allele: &CarriedAllele) -> bool {
        let same = |companion: &Companion| companion.allele.change() == allele.change();
        self.found.iter().any(same)
    }
}

impl Companion {
    /// What the evidence calls it: its description on `transcript`, on another transcript of the gene
    /// where it has none there, or the change to the genome.
    fn name(&self, chromosome: &str, transcript: &str) -> String {
        let on_the_transcript = self.descriptions.iter().find(|(id, _)| **id == *transcript);
        match on_the_transcript.or_else(|| self.descriptions.first()) {
            Some((_, description)) => description.clone(),
            None => {
                let (pos, reference, alternate) = self.allele.change();
                format!("{chromosome}:{pos} {reference}>{alternate}")
            }
        }
    }
}

/// ClinVar's record of an allele.
fn clinvar_record(
    query: &AlleleQuery<'_>,
    annotator: &VariantAnnotator<'_>,
) -> Result<Option<ClinvarData>> {
    let is_clinvar = |key: &str| Source::from_json_key(key) == Some(Source::Clinvar);
    // from the last, which is the one that the classification reads if there are several
    for database in annotator.sa_providers.iter().rev() {
        if is_clinvar(database.json_key()) {
            if let Some(AnnotationValue::Json(record)) = query.ask(database.as_ref())? {
                return Ok(Some(serde_json::from_str(&record)?));
            }
        }
    }
    Ok(None)
}

/// Whether a gene symbol is one: a gene that has none is written `-`, and all of those would be one gene.
fn is_a_name(symbol: &str) -> bool {
    !symbol.is_empty() && symbol != "-"
}

/// The genes that an allele does most to, by the impact and the distance of its rows: those whose protein
/// it changes, or if there are none those that it is synonymous or beside a splice site in, or that it is
/// within, or nearest to.
///
/// ClinVar calls a variant pathogenic for what it does to one gene, and it has rows for every other one
/// within `--distance`. A missense variant of a gene that lies in an intron of another is no companion
/// of the other's variants.
fn genes_affected<'r>(rows: &[(&'r str, Impact, Option<i64>)]) -> Vec<&'r str> {
    let effect = |impact, distance: Option<i64>| match (impact, distance) {
        (Impact::High | Impact::Moderate, _) => (0, 0),
        (Impact::Low, _) => (1, 0),
        (Impact::Modifier, None) => (2, 0),
        (Impact::Modifier, Some(distance)) => (3, distance.abs()),
    };
    let greatest = rows
        .iter()
        .map(|(_, impact, distance)| effect(*impact, *distance))
        .min();
    let mut genes: Vec<&str> = Vec::new();
    for (gene, impact, distance) in rows {
        if Some(effect(*impact, *distance)) == greatest && !genes.contains(gene) {
            genes.push(gene);
        }
    }
    genes
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_companion_is_one_in_the_genes_that_it_does_most_to() {
        use Impact::{High, Low, Moderate, Modifier};
        for (rows, expected) in [
            // a protein that it changes, before one that it does not, and either way of changing one
            (
                vec![("A", Modifier, None), ("B", Moderate, None)],
                vec!["B"],
            ),
            (
                vec![("A", High, None), ("B", Moderate, None), ("C", Low, None)],
                vec!["A", "B"],
            ),
            // on another transcript of the gene
            (
                vec![
                    ("A", Modifier, None),
                    ("A", Moderate, None),
                    ("B", Low, None),
                ],
                vec!["A"],
            ),
            // synonymous or beside a splice site, before within, before near
            (vec![("A", Modifier, None), ("B", Low, None)], vec!["B"]),
            (
                vec![("A", Modifier, Some(-20)), ("B", Modifier, None)],
                vec!["B"],
            ),
            (
                vec![("A", Modifier, Some(300)), ("B", Modifier, Some(-20))],
                vec!["B"],
            ),
            (vec![], vec![]),
        ] {
            assert_eq!(genes_affected(&rows), expected, "{rows:?}");
        }
    }
}
