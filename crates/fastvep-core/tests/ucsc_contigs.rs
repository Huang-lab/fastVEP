//! The rule that turns a UCSC contig name into the accession Ensembl names the contig by
//! (`chr16_KI270728v1_random` is `KI270728.1`, #198), against UCSC's own tables of the names of
//! every contig of an assembly (`<assembly>.chromAlias.txt`, whose columns after the name are its
//! aliases: the INSDC accession, the assembly's own name and the RefSeq accession).
//!
//! What the documentation says of how far the rule has been checked is what these tests say: the
//! counts below are the ones the doc comment of `ucsc_contig_accession` and the README give.

use fastvep_core::{
    chrom_alias_map, chrom_aliases, resolve_contig, same_contig, ucsc_contig_accession,
    LazyContigMap,
};

/// One assembly's table: the fixture, how many contigs it lists, how many of their names the rule
/// turns into an accession, and how many of those accessions are among UCSC's own names for the
/// contig. The two differ for rn6 alone.
struct Assembly {
    name: &'static str,
    table: &'static str,
    contigs: usize,
    fires: usize,
    correct: usize,
}

const ASSEMBLIES: [Assembly; 6] = [
    Assembly {
        name: "hg38",
        table: include_str!("fixtures/hg38.chromAlias.txt"),
        contigs: 454,
        fires: 429,
        correct: 429,
    },
    // the patch release: `_fix` contigs, which hg38 itself has none of
    Assembly {
        name: "hg38.p14",
        table: include_str!("fixtures/hg38.p14.chromAlias.txt"),
        contigs: 711,
        fires: 686,
        correct: 686,
    },
    Assembly {
        name: "mm39",
        table: include_str!("fixtures/mm39.chromAlias.txt"),
        contigs: 61,
        fires: 39,
        correct: 39,
    },
    Assembly {
        name: "danRer11",
        table: include_str!("fixtures/danRer11.chromAlias.txt"),
        contigs: 1923,
        fires: 1897,
        correct: 1897,
    },
    Assembly {
        name: "dm6",
        table: include_str!("fixtures/dm6.chromAlias.txt"),
        contigs: 1870,
        fires: 1862,
        correct: 1862,
    },
    // UCSC's table lists `AABR07023006.1` for `chrUn_AABR07022993v1`: see below
    Assembly {
        name: "rn6",
        table: include_str!("fixtures/rn6.chromAlias.txt"),
        contigs: 953,
        fires: 930,
        correct: 929,
    },
];

fn contigs_of(assembly: &Assembly) -> Vec<(String, Vec<String>)> {
    assembly
        .table
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
        .map(|l| {
            let mut columns = l.split('\t').map(str::to_string);
            (columns.next().unwrap(), columns.collect())
        })
        .collect()
}

#[test]
fn the_tables_are_the_whole_assemblies() {
    for assembly in &ASSEMBLIES {
        assert_eq!(
            contigs_of(assembly).len(),
            assembly.contigs,
            "{}",
            assembly.name
        );
    }
    // hg38: 25 contigs are chr1 to chrM and the other 429 carry an accession
    let hg38 = contigs_of(&ASSEMBLIES[0]);
    assert_eq!(hg38.iter().filter(|(n, _)| n.contains('_')).count(), 429);
}

/// The rule's accession is one of the names UCSC gives the contig, for every contig that the rule
/// fires on, in every assembly it is documented for, and the one that is not is the one the doc
/// comment names.
#[test]
fn the_accession_is_one_of_ucscs_own_names_for_the_contig() {
    for assembly in &ASSEMBLIES {
        let (mut fires, mut correct) = (0, 0);
        let mut wrong = Vec::new();
        for (name, aliases) in contigs_of(assembly) {
            let Some(accession) = ucsc_contig_accession(&name) else {
                continue;
            };
            fires += 1;
            if aliases.contains(&accession) {
                correct += 1;
                assert!(chrom_aliases(&name).contains(&accession), "{name}");
                assert!(same_contig(&name, &accession), "{name}");
            } else {
                wrong.push(name);
            }
        }
        assert_eq!(
            fires, assembly.fires,
            "{}: contigs the rule fires on",
            assembly.name
        );
        assert_eq!(
            correct, assembly.correct,
            "{}: of those, in UCSC's own names",
            assembly.name
        );
        if assembly.name == "rn6" {
            assert_eq!(wrong, ["chrUn_AABR07022993v1"]);
        } else {
            assert!(wrong.is_empty(), "{}: {wrong:?}", assembly.name);
        }
    }
}

/// A name the rule does not fire on has no accession in it to turn into one: for hg38 that is
/// exactly chr1 to chrM, and no underscore-named contig is missed.
#[test]
fn the_rule_is_silent_exactly_where_the_name_has_no_accession() {
    for (name, _) in contigs_of(&ASSEMBLIES[0]) {
        assert_eq!(
            ucsc_contig_accession(&name).is_none(),
            !name.contains('_'),
            "{name}"
        );
    }
}

/// `same_contig` and `chrom_aliases` are two views of one rule, so a name is the same contig as
/// every alias it lists, whichever of the two is asked: over every contig of hg38.
#[test]
fn same_contig_agrees_with_chrom_aliases_for_every_contig_of_grch38() {
    for (name, _) in contigs_of(&ASSEMBLIES[0]) {
        for alias in chrom_aliases(&name) {
            assert!(same_contig(&name, &alias), "{name} and its alias {alias}");
            assert!(same_contig(&alias, &name), "{alias} and {name}");
        }
    }
}

/// A source that holds a whole assembly under one spelling answers a query in the other, for every
/// contig of it, and it does so through the lazily-made map as through the eager one.
#[test]
fn a_source_of_the_whole_assembly_answers_the_other_spelling_for_every_contig() {
    for assembly in &ASSEMBLIES {
        let contigs = contigs_of(assembly);
        let ucsc_names: Vec<&str> = contigs.iter().map(|(n, _)| n.as_str()).collect();
        let ensembl_names: Vec<String> = contigs
            .iter()
            .map(|(name, _)| {
                ucsc_contig_accession(name)
                    .unwrap_or_else(|| name.trim_start_matches("chr").to_string())
            })
            .collect();

        let held_as_ucsc = chrom_alias_map(&ucsc_names);
        let held_as_ensembl = chrom_alias_map(&ensembl_names);
        let lazily_held_as_ucsc = LazyContigMap::new();
        for ((ucsc, _), ensembl) in contigs.iter().zip(&ensembl_names) {
            assert_eq!(
                resolve_contig(&held_as_ucsc, ensembl),
                Some(ucsc.as_str()),
                "{}: Ensembl {ensembl} against a source named as UCSC",
                assembly.name
            );
            assert_eq!(
                resolve_contig(&held_as_ensembl, ucsc),
                Some(ensembl.as_str()),
                "{}: UCSC {ucsc} against a source named as Ensembl",
                assembly.name
            );
            assert_eq!(
                lazily_held_as_ucsc.resolve(|| ucsc_names.clone(), ensembl),
                Some(ucsc.as_str()),
                "{}: lazily",
                assembly.name
            );
        }
    }
}
