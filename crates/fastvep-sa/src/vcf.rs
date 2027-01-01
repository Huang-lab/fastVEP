//! The VCFs that databases of alleles are built from.
//!
//! What a source takes from a line is its own ([`VcfSource`]). The rest is the same for all of
//! them and is here: which lines have a record, how INFO is read, where each allele is, and the
//! order in which a writer gets them.

use crate::common::{normalize_chrom, sort_by_place, AnnotationRecord};
use anyhow::{Context, Result};
use std::collections::{HashMap, VecDeque};
use std::io::BufRead;

/// What one source takes from its VCF.
pub(crate) trait VcfSource {
    /// What the database has for an allele.
    type Record;

    /// The name of the source, for the message of an error in reading the file.
    const NAME: &'static str;

    /// A contig of the file as the database keys it.
    fn contig(&self, name: &str) -> String {
        normalize_chrom(name)
    }

    /// Learn from a line of the header. All of them come before the first record.
    fn header(&mut self, _line: &str) {}

    /// Give `out` the records of the alleles of a line.
    fn read(&mut self, line: &VcfLine<'_>, out: &mut Records<Self::Record>) -> Result<()>;
}

/// A line with a record.
pub(crate) struct VcfLine<'l> {
    /// The contig as the database keys it, and its number in the order of the contigs.
    pub chrom: &'l str,
    pub chrom_idx: u16,
    pub position: u32,
    pub id: &'l str,
    pub reference: &'l str,
    /// All of them, as the line has them.
    pub alternates: &'l str,
    pub filter: &'l str,
    pub info: &'l str,
}

/// An allele of a line.
pub(crate) struct VcfAllele<'l> {
    pub position: u32,
    pub reference: &'l str,
    pub alternate: &'l str,
}

impl<'l> VcfLine<'l> {
    /// The alternate alleles, each with its number, which is its place in an INFO value that has
    /// one for each of them. `.` is no allele, and `*` says that a deletion in another record has
    /// this place. Both are left out, and counted, since INFO has a value for them as well.
    pub fn alleles(&self) -> impl Iterator<Item = (usize, VcfAllele<'l>)> + '_ {
        self.alternates
            .split(',')
            .enumerate()
            .filter(|(_, alternate)| !matches!(*alternate, "." | "*"))
            .map(|(number, alternate)| (number, self.allele(alternate)))
    }

    /// How many alternate alleles the line has, with those that [`Self::alleles`] leaves out.
    pub fn allele_count(&self) -> usize {
        self.alternates.split(',').count()
    }

    /// An alternate allele of the line.
    pub fn allele(&self, alternate: &'l str) -> VcfAllele<'l> {
        VcfAllele {
            position: self.position,
            reference: self.reference,
            alternate,
        }
    }
}

/// The keys of INFO in the order of the line, each with its value, which a flag does not have.
pub(crate) fn info_pairs(column: &str) -> impl Iterator<Item = (&str, Option<&str>)> {
    column
        .split(';')
        .map(str::trim)
        .filter(|pair| !matches!(*pair, "" | "."))
        .map(|pair| match pair.split_once('=') {
            Some((key, value)) => (key, Some(value)),
            None => (pair, None),
        })
}

/// INFO by key.
pub(crate) struct Info<'l>(HashMap<&'l str, Option<&'l str>>);

impl<'l> Info<'l> {
    /// A line is to have a key once. Of one that it has again the last value counts, and a flag by
    /// the name of a key that has a value does not take it away.
    pub fn of(column: &'l str) -> Self {
        let mut info = HashMap::new();
        for (key, value) in info_pairs(column) {
            let held = info.entry(key).or_insert(value);
            *held = value.or(*held);
        }
        Self(info)
    }

    pub fn has(&self, key: &str) -> bool {
        self.0.contains_key(key)
    }

    pub fn get(&self, key: &str) -> Option<&'l str> {
        self.0.get(key).copied().flatten()
    }

    /// The values of a key that has several, and none for a key that is not there.
    pub fn values(&self, key: &str) -> Vec<&'l str> {
        self.get(key)
            .map(|values| values.split(',').collect())
            .unwrap_or_default()
    }
}

/// The records on their way from the lines to the writer.
pub(crate) struct Records<T>(VecDeque<T>);

impl<T> Records<T> {
    /// Take the record of an allele.
    pub fn push(&mut self, record: T) {
        self.0.push_back(record);
    }
}

impl Records<AnnotationRecord> {
    /// Take what a v1 database has for an allele.
    pub fn push_json(&mut self, line: &VcfLine<'_>, allele: VcfAllele<'_>, json: String) {
        let record = AnnotationRecord {
            chrom_idx: line.chrom_idx,
            position: allele.position,
            ref_allele: allele.reference.to_string(),
            alt_allele: allele.alternate.to_string(),
            json,
        };
        self.push(record);
    }
}

/// The records of a VCF, in the order of their places if its lines are.
///
/// A line has none if it has no position, fewer columns than a record has, or a contig that the
/// database does not have.
pub(crate) struct VcfRecords<'m, R, S: VcfSource> {
    reader: R,
    source: S,
    contigs: &'m HashMap<String, u16>,
    /// The contig of the last line, by the name that the file has for it.
    contig: Option<Contig>,
    line: String,
    records: Records<S::Record>,
}

struct Contig {
    written: String,
    name: String,
    number: Option<u16>,
}

impl<'m, R: BufRead, S: VcfSource> VcfRecords<'m, R, S> {
    pub fn new(reader: R, contigs: &'m HashMap<String, u16>, source: S) -> Self {
        Self {
            reader,
            source,
            contigs,
            contig: None,
            line: String::new(),
            records: Records(VecDeque::new()),
        }
    }
}

impl<R: BufRead, S: VcfSource> Iterator for VcfRecords<'_, R, S> {
    type Item = Result<S::Record>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if let Some(record) = self.records.0.pop_front() {
                return Some(Ok(record));
            }

            self.line.clear();
            match self.reader.read_line(&mut self.line) {
                Ok(0) => return None,
                Ok(_) => {}
                Err(e) => return Some(Err(e).context(format!("Reading the {} VCF", S::NAME))),
            }
            let line = self.line.trim_end_matches(['\n', '\r']);
            if line.starts_with('#') {
                self.source.header(line);
                continue;
            }
            let Some([chrom, position, id, reference, alternates, _, filter, info]) = columns(line)
            else {
                continue;
            };
            let Ok(position) = position.parse() else {
                continue;
            };

            let same_contig = self.contig.as_ref().is_some_and(|c| c.written == chrom);
            if !same_contig {
                let name = self.source.contig(chrom);
                self.contig = Some(Contig {
                    written: chrom.to_string(),
                    number: self.contigs.get(&name).copied(),
                    name,
                });
            }
            let Some(Contig {
                name,
                number: Some(chrom_idx),
                ..
            }) = &self.contig
            else {
                continue;
            };

            let line = VcfLine {
                chrom: name,
                chrom_idx: *chrom_idx,
                position,
                id,
                reference,
                alternates,
                filter,
                info,
            };
            if let Err(e) = self.source.read(&line, &mut self.records) {
                return Some(Err(e));
            }
        }
    }
}

/// The eight columns that every record has.
fn columns(line: &str) -> Option<[&str; 8]> {
    let mut columns = line.split('\t');
    let mut first = [""; 8];
    for column in &mut first {
        *column = columns.next()?;
    }
    Some(first)
}

/// All the records of a VCF in the order of their places, whatever the order of its lines.
pub(crate) fn collect<R: BufRead, S: VcfSource<Record = AnnotationRecord>>(
    reader: R,
    contigs: &HashMap<String, u16>,
    source: S,
) -> Result<Vec<AnnotationRecord>> {
    let mut records = VcfRecords::new(reader, contigs, source).collect::<Result<Vec<_>>>()?;
    sort_by_place(&mut records);
    Ok(records)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Keeps the number of each allele and the INFO of its line.
    struct Numbers;

    impl VcfSource for Numbers {
        type Record = AnnotationRecord;
        const NAME: &'static str = "test";

        fn read(&mut self, line: &VcfLine<'_>, out: &mut Records<AnnotationRecord>) -> Result<()> {
            for (number, allele) in line.alleles() {
                out.push_json(line, allele, format!("{}:{number}", line.info));
            }
            Ok(())
        }
    }

    fn contigs() -> HashMap<String, u16> {
        [("chr1".to_string(), 0), ("chr2".to_string(), 1)].into()
    }

    /// `contig:position ref>alt json` of every record, in the order that the writer gets them.
    fn streamed(lines: &[&str]) -> Vec<String> {
        let vcf: String = lines.iter().map(|line| format!("{line}\n")).collect();
        VcfRecords::new(vcf.as_bytes(), &contigs(), Numbers)
            .map(|record| {
                let r = record.unwrap();
                format!(
                    "{}:{} {}>{} {}",
                    r.chrom_idx, r.position, r.ref_allele, r.alt_allele, r.json
                )
            })
            .collect()
    }

    /// INFO has a value for an allele that is left out as well. Counted without it, the other
    /// alleles had the values of their neighbours.
    #[test]
    fn an_allele_that_is_left_out_is_counted() {
        assert_eq!(
            streamed(&["1\t100\t.\tC\tA,*,G,.,T\t.\t.\tx"]),
            ["0:100 C>A x:0", "0:100 C>G x:2", "0:100 C>T x:4"]
        );
    }

    #[test]
    fn a_line_without_a_record_is_passed_over() {
        assert_eq!(
            streamed(&[
                "##fileformat=VCFv4.2",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                "1\t100\t.\tC\tA,T\t.\t.\ta",
                "GL000220.1\t7\t.\tC\tA\t.\t.\tno such contig",
                "1\there\t.\tC\tA\t.\t.\tno place",
                "1\t101\t.\tC\tA\t.\t.",
                "",
                "chr1\t101\t.\tC\tA\t.\t.\tb\r",
            ]),
            ["0:100 C>A a:0", "0:100 C>T a:1", "0:101 C>A b:0"]
        );
    }

    #[test]
    fn a_flag_is_a_key_without_a_value() {
        let info = Info::of("AF=0.1,0.2;segdup; AN=100;.;;X=");
        assert_eq!(info.values("AF"), ["0.1", "0.2"]);
        assert_eq!(info.get("AN"), Some("100"));
        assert!(info.has("segdup") && info.get("segdup").is_none());
        assert_eq!(info.get("X"), Some(""));
        assert!(!info.has("lcr") && !info.has(".") && !info.has(""));
        assert!(info.values("nothing").is_empty());
    }

    #[test]
    fn a_key_that_a_line_has_twice_keeps_its_last_value() {
        for (column, value) in [
            ("AF=0.1;AF=0.2", "0.2"),
            ("AF=0.1;DP=7;AF", "0.1"),
            ("AF;AF=0.1", "0.1"),
        ] {
            assert_eq!(Info::of(column).get("AF"), Some(value), "{column}");
        }
    }

    /// Of two records for one allele the readers answer with the first. Few enough records, and an
    /// unstable sort leaves them as they were.
    #[test]
    fn records_of_one_place_keep_the_order_of_the_file() {
        let vcf: String = (0..200)
            .map(|number| format!("1\t{}\t.\tC\tA\t.\t.\t{number}\n", 100 - number % 2))
            .collect();
        let records = collect(vcf.as_bytes(), &contigs(), Numbers).unwrap();
        let of_place = |place: u32| -> Vec<u32> {
            let records = records.iter().filter(|record| record.position == place);
            let number = |record: &AnnotationRecord| record.json[..record.json.len() - 2].parse();
            records.map(|record| number(record).unwrap()).collect()
        };
        assert!(records.windows(2).all(|r| r[0].position <= r[1].position));
        assert!(of_place(99).into_iter().eq((1..200).step_by(2)));
        assert!(of_place(100).into_iter().eq((0..200).step_by(2)));
    }

    #[test]
    fn a_file_that_cannot_be_read_is_an_error_with_the_name_of_the_source() {
        let broken: &[u8] = b"1\t100\t.\tC\tA\t.\t.\t\xff\xfe\n";
        let contigs = contigs();
        let mut records = VcfRecords::new(broken, &contigs, Numbers);
        let error = records.next().unwrap().unwrap_err();
        assert_eq!(error.to_string(), "Reading the test VCF");
    }
}
