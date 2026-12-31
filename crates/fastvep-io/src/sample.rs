//! A sample's genotype call, from the FORMAT and sample columns of a VCF record.

/// What the column of one sample says of a record.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct GenotypeCall {
    /// `GT`: the allele on each chromosome, 0 for the reference and 1 for the first alternate
    /// allele, and `None` where none was called (`.`). A diploid call has two, a haploid one has one.
    pub alleles: Vec<Option<u32>>,
    /// Whether `GT` says which chromosome each allele is on (`0|1`), among the genotypes of its
    /// [`phase_set`](Self::phase_set).
    pub phased: bool,
    /// `PS`, the genotypes that this one was phased with. Those that name no set are of one set.
    pub phase_set: Option<String>,
    /// `DP`, the read depth.
    pub depth: Option<u32>,
    /// `GQ`, the quality of the genotype.
    pub quality: Option<u32>,
}

impl GenotypeCall {
    /// The call in `sample`, the column of a sample, as `format`, the FORMAT column of the record,
    /// lays it out. `None` when it has no genotype.
    pub fn read(format: &str, sample: &str) -> Option<Self> {
        // The fields at the end of a sample can be left out.
        let field = |key: &str| {
            let at = format.split(':').position(|name| name == key)?;
            sample.split(':').nth(at).filter(|value| !value.is_empty())
        };
        let number = |key: &str| field(key)?.parse().ok();
        let genotype = field("GT")?;
        // VCF 4.4 has a genotype say how its first allele is phased as well: `/0/1`, `|0|1`.
        let genotype = genotype.strip_prefix(['/', '|']).unwrap_or(genotype);
        Some(Self {
            alleles: genotype
                .split(['/', '|'])
                .map(|allele| allele.parse().ok())
                .collect(),
            phased: genotype.contains('|') && !genotype.contains('/'),
            phase_set: field("PS").filter(|set| *set != ".").map(str::to_string),
            depth: number("DP"),
            quality: number("GQ"),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn alleles(genotype: &str) -> Vec<Option<u32>> {
        GenotypeCall::read("GT", genotype).unwrap().alleles
    }

    #[test]
    fn a_genotype_is_an_allele_for_each_chromosome() {
        assert_eq!(alleles("0/1"), [Some(0), Some(1)]);
        assert_eq!(alleles("1|2"), [Some(1), Some(2)]);
        assert_eq!(alleles("./."), [None, None]);
        assert_eq!(alleles("./1"), [None, Some(1)]);
        assert_eq!(alleles("1"), [Some(1)]);
        assert_eq!(alleles("."), [None]);
        assert_eq!(alleles("0/1/12"), [Some(0), Some(1), Some(12)]);
        // VCF 4.4: the phasing of the first allele can be written too
        assert_eq!(alleles("/0/1"), [Some(0), Some(1)]);
        assert_eq!(alleles("|0|1"), [Some(0), Some(1)]);
    }

    #[test]
    fn a_genotype_is_phased_when_all_of_it_is() {
        for (genotype, phased) in [
            ("0|1", true),
            ("|0|1", true),
            ("0/1", false),
            ("/0/1", false),
            ("0/1|2", false),
            ("1", false),
        ] {
            let call = GenotypeCall::read("GT", genotype).unwrap();
            assert_eq!(call.phased, phased, "{genotype}");
        }
    }

    #[test]
    fn the_fields_are_found_by_the_format_of_the_record() {
        let call = GenotypeCall::read("AD:GQ:GT:PS:DP", "15,15:99:0|1:165:30").unwrap();
        assert_eq!(call.alleles, [Some(0), Some(1)]);
        assert_eq!((call.depth, call.quality), (Some(30), Some(99)));
        assert_eq!(call.phase_set.as_deref(), Some("165"));
    }

    #[test]
    fn a_field_that_is_missing_or_left_out_is_none() {
        for sample in ["0/1", "0/1:.:.:.", "0/1:::"] {
            let call = GenotypeCall::read("GT:DP:GQ:PS", sample).unwrap();
            assert_eq!(call.alleles, [Some(0), Some(1)], "{sample}");
            assert_eq!(
                (call.depth, call.quality, call.phase_set),
                (None, None, None),
                "{sample}"
            );
        }
        assert_eq!(GenotypeCall::read("DP:GQ", "30:99"), None);
        assert_eq!(GenotypeCall::read("GT:DP", ""), None);
    }
}
