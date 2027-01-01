//! Which chromosomes of the proband two of its alleles are on: one on each (in trans), as PM3 asks, or
//! both on one (in cis), as BP2 does.

use crate::trio::{genotype_of, Trio, TrioCalls};
use fastvep_classification::{Phase, PhaseEvidence};
use fastvep_io::sample::GenotypeCall;
use fastvep_io::variant::VariationFeature;

/// An allele that the proband has beside another one, with what says which chromosome it is on.
#[derive(Debug, Clone)]
pub(crate) struct CarriedAllele {
    /// `POS`, `REF` and `ALT` of the change by itself, the same whichever way a record writes it.
    change: (u64, String, String),
    /// `POS`, `REF` and `ALT` of its record.
    record: (u64, String, String),
    /// Its number in the genotypes of the record, and that of the allele on the other chromosome.
    number: u32,
    beside: Option<u32>,
    /// The chromosome that a phased genotype has it on, and the set that the genotype was phased in.
    phased: Option<(usize, Option<String>)>,
    /// What the mother and the father have of it. They are in this order wherever there are two of
    /// something.
    parents: [InParent; 2],
    /// Whether the proband can have it from the mother, and from the father.
    from: [bool; 2],
}

/// What the genotype of a parent says of an allele.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum InParent {
    Has,
    /// It has the allele, and is not to be relied on.
    MayHave,
    Lacks,
    Unknown,
}

impl InParent {
    fn new(trio: &Trio, call: Option<&GenotypeCall>, number: u32) -> Self {
        let Some(genotype) = call.map(|call| genotype_of(call, number)) else {
            return Self::Unknown;
        };
        match (genotype.carries_variant(), trio.relies_on(&genotype)) {
            (true, true) => Self::Has,
            (true, false) => Self::MayHave,
            (false, true) if genotype.lacks_variant() => Self::Lacks,
            (false, _) => Self::Unknown,
        }
    }
}

impl CarriedAllele {
    /// The alternate allele numbered `number` of `vf`, whose change by itself is `change`. `None` if the
    /// proband does not have it beside another allele.
    pub fn new(
        trio: &Trio,
        vf: &VariationFeature,
        number: u32,
        change: (u64, &str, &str),
        calls: &TrioCalls,
    ) -> Option<Self> {
        let proband = calls.proband.as_ref()?;
        if !genotype_of(proband, number).is_het() {
            return None;
        }
        let vcf = vf.vcf_fields.as_ref()?;
        let place = proband.alleles.iter().position(|a| *a == Some(number))?;
        let beside = match proband.alleles[..] {
            [Some(a), Some(b)] => Some(if place == 0 { b } else { a }),
            _ => None,
        };
        let in_parents = |number| {
            [&calls.mother, &calls.father].map(|call| InParent::new(trio, call.as_ref(), number))
        };
        let parents = in_parents(number);
        // It is from one parent if the other can have given what is beside it.
        let lacks = |parent| parent == InParent::Lacks;
        let [mother, father] = parents.map(lacks);
        let [mother_beside, father_beside] =
            beside.map_or([false; 2], |n| in_parents(n).map(lacks));
        Some(Self {
            change: (change.0, change.1.to_string(), change.2.to_string()),
            record: (vcf.pos, vcf.ref_allele.clone(), vcf.alt.clone()),
            number,
            beside,
            phased: proband.phased.then(|| (place, proband.phase_set.clone())),
            parents,
            from: [!mother && !father_beside, !father && !mother_beside],
        })
    }

    /// `POS`, `REF` and `ALT` of the change.
    pub fn change(&self) -> (u64, &str, &str) {
        (self.change.0, &self.change.1, &self.change.2)
    }

    /// Which chromosomes this allele and `other` are on, where something says so.
    pub fn phase(&self, other: &Self) -> Option<Phase> {
        let said_by = |evidence, in_trans| Phase { in_trans, evidence };
        if self.is_in_the_place_of(other) {
            return Some(said_by(PhaseEvidence::OnePlace, true));
        }

        let ([a_mother, a_father], [b_mother, b_father]) = (self.from, other.from);
        let in_cis = (a_mother && b_mother) || (a_father && b_father);
        let in_trans = (a_mother && b_father) || (a_father && b_mother);
        let by_parents = (in_cis != in_trans).then_some(in_trans);
        match (self.phased_apart_from(other), by_parents) {
            // One of the genotypes is wrong, and nothing says which.
            (Some(phased), Some(parents)) if phased != parents => None,
            (Some(phased), _) => Some(said_by(PhaseEvidence::PhasedGenotypes, phased)),
            (None, Some(parents)) => Some(said_by(PhaseEvidence::Parents, parents)),
            (None, None) => (in_trans && self.one_parent_has_one_of(other))
                .then_some(said_by(PhaseEvidence::OneParent, true)),
        }
    }

    /// Whether the two are alternatives, of which a chromosome has one: the two alleles of a genotype,
    /// or two bases for the same one, which some VCFs have in two records.
    fn is_in_the_place_of(&self, other: &Self) -> bool {
        let base = |allele: &Self| {
            let (pos, reference, alternate) = allele.change();
            (reference.len() == 1 && alternate.len() == 1).then_some(pos)
        };
        (self.record == other.record && self.beside == Some(other.number))
            || (base(self).is_some() && base(self) == base(other))
    }

    /// Whether the proband's genotypes have the two on different chromosomes, for two that were phased
    /// together: VCF 4.3 compares phased genotypes "that are on the same chromosome and have the same PS
    /// value", and those without one are of one set.
    fn phased_apart_from(&self, other: &Self) -> Option<bool> {
        let ((a, a_set), (b, b_set)) = (self.phased.as_ref()?, other.phased.as_ref()?);
        (a_set == b_set).then_some(a != b)
    }

    /// "If only one parent is tested and found to carry one allele, variants can be counted as in trans"
    /// (ClinGen SVI PM3 v1.0, Phasing). The other parent can have that allele as well, with the second
    /// one beside it, so this is not for a pair where the other was seen to have it, however poor the
    /// call.
    fn one_parent_has_one_of(&self, other: &Self) -> bool {
        use InParent::{Has, Lacks, MayHave};
        [(self, other), (other, self)].iter().any(|(one, second)| {
            [(0, 1), (1, 0)].iter().any(|&(tested, untested)| {
                (one.parents[tested], second.parents[tested]) == (Has, Lacks)
                    && !matches!(one.parents[untested], Has | MayHave)
            })
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fastvep_classification::TrioConfig;
    use fastvep_io::vcf::VcfParser;

    const HET: &str = "0/1:30:99";
    const REFERENCE: &str = "0/0:30:99";
    const NOTHING: &str = "./.";

    /// The alternate allele `alt` of a record with these genotypes of the child, the mother and the
    /// father.
    fn carried(pos: u64, alts: &str, alt: &str, genotypes: [&str; 3]) -> Option<CarriedAllele> {
        let names = ["child", "mother", "father"].map(String::from);
        let [child, mother, father] = names.clone();
        let trio = Trio::new(&TrioConfig::new(child, Some(mother), Some(father)), &names).unwrap();
        let vcf = format!(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tchild\tmother\tfather\n\
             1\t{pos}\t.\tC\t{alts}\t.\t.\t.\tGT:DP:GQ:PS\t{}\n",
            genotypes.join("\t")
        );
        let vf = VcfParser::new(vcf.as_bytes())
            .unwrap()
            .next_variant()
            .unwrap()
            .unwrap();
        let number = alts.split(',').position(|it| it == alt).unwrap() as u32 + 1;
        CarriedAllele::new(&trio, &vf, number, (pos, "C", alt), &trio.calls(&vf))
    }

    /// The phase of two variants, and that it does not depend on which of them is asked.
    fn phase(a: [&str; 3], b: [&str; 3]) -> Option<(bool, PhaseEvidence)> {
        let (a, b) = (
            carried(100, "A", "A", a).unwrap(),
            carried(200, "A", "A", b).unwrap(),
        );
        let phase = a.phase(&b);
        assert_eq!(phase, b.phase(&a));
        phase.map(|phase| (phase.in_trans, phase.evidence))
    }

    use PhaseEvidence::{OneParent, OnePlace, Parents, PhasedGenotypes};
    const IN_TRANS: bool = true;
    const IN_CIS: bool = false;

    #[test]
    fn only_an_allele_beside_another_one_is_carried() {
        for genotype in ["0/1", "1|0", "1/2", "0/0/1"] {
            assert!(
                carried(100, "A,G", "A", [genotype, NOTHING, NOTHING]).is_some(),
                "{genotype}"
            );
        }
        for genotype in ["1/1", "0/0", "0/2", "1", "./1", NOTHING] {
            assert!(
                carried(100, "A,G", "A", [genotype, NOTHING, NOTHING]).is_none(),
                "{genotype}"
            );
        }
    }

    #[test]
    fn genotypes_that_were_phased_together_say_it() {
        let alone = |child| [child, NOTHING, NOTHING];
        for (a, b, expected) in [
            ("0|1", "1|0", Some((IN_TRANS, PhasedGenotypes))),
            ("0|1", "0|1", Some((IN_CIS, PhasedGenotypes))),
            (
                "0|1:30:99:7",
                "1|0:30:99:7",
                Some((IN_TRANS, PhasedGenotypes)),
            ),
            ("0|1:30:99:7", "1|0:30:99:8", None),
            ("0|1:30:99:7", "1|0", None),
            ("0|1", "0/1", None),
            ("0/1", "0/1", None),
        ] {
            assert_eq!(phase(alone(a), alone(b)), expected, "{a} and {b}");
        }
    }

    #[test]
    fn both_parents_say_it() {
        for (a, b, expected) in [
            // one from each, and both from one
            (
                [HET, HET, REFERENCE],
                [HET, REFERENCE, HET],
                Some((IN_TRANS, Parents)),
            ),
            (
                [HET, HET, REFERENCE],
                [HET, HET, REFERENCE],
                Some((IN_CIS, Parents)),
            ),
            // a parent with two copies gave one, and the other parent what is beside it
            (
                [HET, "1/1:30:99", REFERENCE],
                [HET, REFERENCE, HET],
                Some((IN_TRANS, Parents)),
            ),
            (
                [HET, "1/1:30:99", HET],
                [HET, REFERENCE, HET],
                Some((IN_TRANS, Parents)),
            ),
            (
                [HET, "1/1:30:99", HET],
                [HET, HET, REFERENCE],
                Some((IN_CIS, Parents)),
            ),
            // each parent can have given either
            ([HET, HET, HET], [HET, HET, HET], None),
            ([HET, HET, HET], [HET, REFERENCE, HET], None),
            // new in the child, on either chromosome
            ([HET, REFERENCE, REFERENCE], [HET, HET, REFERENCE], None),
        ] {
            assert_eq!(phase(a, b), expected, "{a:?} and {b:?}");
        }
    }

    #[test]
    fn one_parent_who_has_one_of_the_two_says_it() {
        for (a, b, expected) in [
            (
                [HET, HET, NOTHING],
                [HET, REFERENCE, NOTHING],
                Some((IN_TRANS, OneParent)),
            ),
            (
                [HET, NOTHING, REFERENCE],
                [HET, NOTHING, HET],
                Some((IN_TRANS, OneParent)),
            ),
            // the other parent's call is not to be relied on, and does not have it
            (
                [HET, HET, "0/0:3:5"],
                [HET, REFERENCE, "0/1:3:5"],
                Some((IN_TRANS, OneParent)),
            ),
            // or has it: the two can be on the chromosome from the father
            ([HET, HET, "0/1:3:5"], [HET, REFERENCE, "0/1:3:5"], None),
            // the tested parent has both, or neither: then both are from the other one
            ([HET, HET, NOTHING], [HET, HET, NOTHING], None),
            (
                [HET, REFERENCE, NOTHING],
                [HET, REFERENCE, NOTHING],
                Some((IN_CIS, Parents)),
            ),
            // the call of the tested parent is not to be relied on
            ([HET, "0/1:3:5", NOTHING], [HET, REFERENCE, NOTHING], None),
            ([HET, HET, NOTHING], [HET, "0/0:3:5", NOTHING], None),
            ([HET, HET, NOTHING], [HET, "./0:30:99", NOTHING], None),
            // nobody was tested
            ([HET, NOTHING, NOTHING], [HET, NOTHING, NOTHING], None),
        ] {
            assert_eq!(phase(a, b), expected, "{a:?} and {b:?}");
        }
    }

    #[test]
    fn genotypes_that_contradict_the_parents_say_nothing() {
        let (from_mother, from_father) = ([HET, REFERENCE], [REFERENCE, HET]);
        let of = |child, [mother, father]: [&'static str; 2]| [child, mother, father];
        let agree = phase(of("0|1", from_mother), of("1|0", from_father));
        assert_eq!(agree, Some((IN_TRANS, PhasedGenotypes)));
        assert_eq!(phase(of("0|1", from_mother), of("0|1", from_father)), None);
        assert_eq!(phase(of("0|1", from_mother), of("1|0", from_mother)), None);
    }

    #[test]
    fn two_alleles_of_one_place_are_on_a_chromosome_each() {
        let phase = |a: Option<CarriedAllele>, b: Option<CarriedAllele>| {
            let phase = a.unwrap().phase(&b.unwrap());
            phase.map(|phase| (phase.in_trans, phase.evidence))
        };
        let of = |alts, alt, child| carried(100, alts, alt, [child, NOTHING, NOTHING]);
        // in one record, phased or not, whatever the two are, and in a record each
        for child in ["1/2", "1|2", "2|1"] {
            for alts in ["A,G", "A,CT", "CTT,CT"] {
                let (first, second) = alts.split_once(',').unwrap();
                let (a, b) = (of(alts, first, child), of(alts, second, child));
                assert_eq!(phase(a, b), Some((IN_TRANS, OnePlace)), "{alts} {child}");
            }
        }
        let (a, g) = (of("A", "A", "0/1"), of("G", "G", "0/1"));
        assert_eq!(phase(a, g), Some((IN_TRANS, OnePlace)));
        // an insertion and a change of the base before it can be on one chromosome
        let (insertion, base) = (of("CT", "CT", "0/1"), of("A", "A", "0/1"));
        assert_eq!(phase(insertion, base), None);
    }
}
