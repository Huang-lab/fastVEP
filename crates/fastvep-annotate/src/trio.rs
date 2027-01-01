//! The trio of a run: which columns of the VCF its samples have, and what their genotypes say.
//!
//! What else the proband has in a gene is in [`companions`](crate::companions), and which chromosomes
//! two of its alleles are on in [`phase`](crate::phase).

use crate::companions::Companions;
use anyhow::{bail, Result};
use fastvep_classification::{GenotypeInfo, TrioConfig};
use fastvep_io::sample::GenotypeCall;
use fastvep_io::variant::VariationFeature;

/// The samples of a trio, by the place of each among the samples of the VCF, and the variants of the
/// proband that the others of their genes are assessed against.
#[derive(Debug)]
pub struct Trio {
    proband: usize,
    mother: Option<usize>,
    father: Option<usize>,
    /// What the genotype of a parent has to pass to say what the child has from that parent.
    min_depth: u32,
    min_gq: u32,
    pub(crate) companions: Companions,
}

/// The genotypes of a trio at one record. `None` for a parent who is not in the trio, and for a
/// sample with no genotype.
#[derive(Debug, Clone, Default)]
pub(crate) struct TrioCalls {
    pub proband: Option<GenotypeCall>,
    pub mother: Option<GenotypeCall>,
    pub father: Option<GenotypeCall>,
}

impl Trio {
    /// Find the samples that `names` names among `samples`, those of the VCF in the order of their
    /// columns.
    ///
    /// A name that the VCF does not have is an error. It was a genotype that is "not available" at
    /// every record, so a misspelt name was a run with nothing de novo and no compound heterozygote,
    /// and nothing said why.
    pub fn new(names: &TrioConfig, samples: &[String]) -> Result<Self> {
        let column = |who: &str, name: &str| match samples.iter().position(|s| s == name) {
            Some(column) => Ok(column),
            None => bail!(
                "The VCF has no sample {name:?}, which is given as the {who}. {}",
                describe_samples(samples)
            ),
        };
        let proband = names.proband.as_deref().unwrap_or_default();
        let trio = Self {
            proband: column("proband", proband)?,
            mother: names
                .mother
                .as_ref()
                .map(|name| column("mother", name))
                .transpose()?,
            father: names
                .father
                .as_ref()
                .map(|name| column("father", name))
                .transpose()?,
            min_depth: names.min_depth,
            min_gq: names.min_gq,
            companions: Companions::default(),
        };
        let parents = [trio.mother, trio.father];
        if parents.contains(&Some(trio.proband))
            || (trio.mother.is_some() && trio.mother == trio.father)
        {
            bail!(
                "The proband, the mother and the father are different samples, and one is given twice: {:?}, {:?}, {:?}",
                proband,
                names.mother.as_deref().unwrap_or("-"),
                names.father.as_deref().unwrap_or("-")
            );
        }
        Ok(trio)
    }

    /// What the genotypes of the trio say at `vf`.
    pub(crate) fn calls(&self, vf: &VariationFeature) -> TrioCalls {
        TrioCalls {
            proband: call(vf, self.proband),
            mother: self.mother.and_then(|column| call(vf, column)),
            father: self.father.and_then(|column| call(vf, column)),
        }
    }

    /// Whether the genotype of a parent is good enough to say what the child has from that parent.
    pub(crate) fn relies_on(&self, genotype: &GenotypeInfo) -> bool {
        genotype.passes_quality(self.min_depth, self.min_gq)
    }
}

/// The genotype call in the sample column numbered `column` of `vf`.
fn call(vf: &VariationFeature, column: usize) -> Option<GenotypeCall> {
    // the FORMAT column, and then one for each sample
    let (format, samples) = vf.vcf_fields.as_ref()?.rest.split_first()?;
    GenotypeCall::read(format, samples.get(column)?)
}

/// What a genotype says of the allele numbered `number` in it: 0 is the reference, and the alternate
/// alleles count from 1.
pub(crate) fn genotype_of(call: &GenotypeCall, number: u32) -> GenotypeInfo {
    let mut genotype = GenotypeInfo {
        depth: call.depth,
        quality: call.quality,
        ..Default::default()
    };
    for allele in &call.alleles {
        match allele {
            Some(it) if *it == number => genotype.copies += 1,
            Some(_) => genotype.others += 1,
            None => genotype.uncalled += 1,
        }
    }
    genotype
}

/// The samples of a VCF for a message, the first of them when there are many.
fn describe_samples(samples: &[String]) -> String {
    const SHOWN: usize = 20;
    if samples.is_empty() {
        return "It has no samples.".into();
    }
    let more = match samples.len().saturating_sub(SHOWN) {
        0 => String::new(),
        more => format!(" and {more} more"),
    };
    let shown = &samples[..samples.len().min(SHOWN)];
    format!("Its samples are {}{more}.", shown.join(", "))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn samples(names: &[&str]) -> Vec<String> {
        names.iter().map(|name| name.to_string()).collect()
    }

    fn names(proband: &str, mother: Option<&str>, father: Option<&str>) -> TrioConfig {
        TrioConfig::new(
            proband.into(),
            mother.map(Into::into),
            father.map(Into::into),
        )
    }

    #[test]
    fn the_samples_are_found_by_name_wherever_they_are() {
        let trio = Trio::new(
            &names("child", Some("mother"), Some("father")),
            &samples(&["father", "someone", "child", "mother"]),
        )
        .unwrap();
        assert_eq!(
            (trio.proband, trio.mother, trio.father),
            (2, Some(3), Some(0))
        );
    }

    #[test]
    fn a_name_that_the_vcf_does_not_have_is_an_error_that_says_what_it_has() {
        let in_the_vcf = samples(&["child", "mother", "father"]);
        for (asked, missing) in [
            (
                names("Child", Some("mother"), None),
                "\"Child\", which is given as the proband",
            ),
            (
                names("child", Some("mum"), None),
                "\"mum\", which is given as the mother",
            ),
            (
                names("child", None, Some("dad")),
                "\"dad\", which is given as the father",
            ),
        ] {
            let error = Trio::new(&asked, &in_the_vcf).unwrap_err().to_string();
            assert!(error.contains(missing), "{error}");
            assert!(error.contains("child, mother, father"), "{error}");
        }
        let error = Trio::new(&names("child", None, None), &[]).unwrap_err();
        assert!(error.to_string().contains("no samples"), "{error}");
        let many: Vec<String> = (1..=2_504).map(|i| format!("S{i}")).collect();
        let error = Trio::new(&names("child", None, None), &many).unwrap_err();
        assert!(error.to_string().ends_with("S20 and 2484 more."), "{error}");
    }

    #[test]
    fn one_sample_is_not_two_of_the_trio() {
        let in_the_vcf = samples(&["child", "mother", "father"]);
        for asked in [
            names("child", Some("child"), Some("father")),
            names("child", Some("mother"), Some("child")),
            names("child", Some("mother"), Some("mother")),
        ] {
            let error = Trio::new(&asked, &in_the_vcf).unwrap_err().to_string();
            assert!(error.contains("different samples"), "{error}");
        }
        assert!(Trio::new(&names("child", None, None), &in_the_vcf).is_ok());
    }

    #[test]
    fn a_genotype_is_counted_for_one_allele_of_the_record() {
        let of = |genotype: &str, number: u32| {
            let call = GenotypeCall::read("GT:DP:GQ", genotype).unwrap();
            let genotype = genotype_of(&call, number);
            assert_eq!(
                (genotype.depth, genotype.quality),
                (call.depth, call.quality)
            );
            (genotype.copies, genotype.others, genotype.uncalled)
        };
        assert_eq!(of("0/2:30:99", 1), (0, 2, 0));
        assert_eq!(of("0/2:30:99", 2), (1, 1, 0));
        assert_eq!(of("1/2", 1), (1, 1, 0));
        assert_eq!(of("1|1", 1), (2, 0, 0));
        assert_eq!(of("1", 1), (1, 0, 0));
        assert_eq!(of("./1", 1), (1, 0, 1));
        assert_eq!(of("./.", 1), (0, 0, 2));
    }
}
