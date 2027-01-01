//! Whether a population database looked at a place that it has no record of.
//!
//! gnomAD publishes the variants that somebody carries. It has no record of a variant that none of
//! its 730,947 exomes carries, which is what the ACMG criterion PM2 is about, and none of a variant
//! in a place that the exomes do not reach, which says nothing. The records around it tell the two
//! apart: where the exomes were called, two places in three have a record, and elsewhere there is
//! none for thousands of bases.
//!
//! The distances were measured against gnomAD itself, which also publishes in how many chromosomes
//! every place was called (`allele_number_all_sites` of the v4.1 exomes). Of the 3,716,343 variants of
//! a healthy genome that the exomes have no record of, 123 lie where 2,000 chromosomes or more were
//! called: [`Nearest`] takes 634 for such, 117 of them rightly. Of the 129,483 such records of the
//! ACMG benchmark it misses 3.
//!
//! A record on one side only is the edge of something. Where gnomAD's own coverage ends, the last
//! places were called in fewer and fewer of its chromosomes, and a variant beyond them was not looked
//! at. Where somebody cut the database to the exons, the last place was called like any other, and
//! gnomAD looked at the splice site behind it. So one record is enough if it was called in most of the
//! chromosomes. To ask every variant for two would miss 4,969 of the benchmark's 72,047 pathogenic ones
//! in a database that was cut to the coding exons, and not 318. And to take one for enough whatever it
//! was called in would read 4,311 variants of that genome as absent where gnomAD never looked, and not
//! 517.

/// How near a record of a well covered place has to be to show a look without another on the other
/// side.
const NEAR: u64 = 10;

/// How far apart two records can be and belong to one stretch of a [`Sample`].
const GAP: u32 = 100;

/// How many stretches have to be narrow for a database to be one of single places. In a genome a
/// stretch is hundreds of thousands of bases long and a [`Sample`] has a few, so that one record by
/// itself would be a large part of them.
const LONE: usize = 5;

/// How far the nearest records before and after a place are.
pub(crate) struct Nearest {
    start: u64,
    end: u64,
    before: u64,
    after: u64,
    /// The nearest one that was called in most of the chromosomes, on either side.
    well_covered: u64,
}

impl Nearest {
    /// Nothing found yet around `start..=end`. An insertion has its start after its end.
    pub(crate) fn to(start: u64, end: u64) -> Self {
        Self {
            start: start.min(end),
            end: start.max(end),
            before: u64::MAX,
            after: u64::MAX,
            well_covered: u64::MAX,
        }
    }

    /// A record at `place`. One within the span is before and after it.
    pub(crate) fn add(&mut self, place: u64, well_covered: bool) {
        let (before, after) = (
            self.start.saturating_sub(place),
            place.saturating_sub(self.end),
        );
        if place <= self.end {
            self.before = self.before.min(before);
        }
        if place >= self.start {
            self.after = self.after.min(after);
        }
        if well_covered {
            self.well_covered = self.well_covered.min(before.max(after));
        }
    }

    /// Whether they show that the source looked at the place: one on each side within `flank`, or one
    /// of a well covered place within [`NEAR`] bases.
    pub(crate) fn show_a_look(&self, flank: u64) -> bool {
        self.before.max(self.after) <= flank || self.well_covered <= NEAR.min(flank)
    }
}

/// Some of the records that a database has of one chromosome, as the stretches they lie in.
///
/// A database that was cut to the places of somebody's variants has nothing around them, and that a
/// new variant has no neighbour there says nothing about gnomAD. Such a database holds many stretches
/// of a few bases. In gnomAD's exomes, whole or cut to the coding exons, at most 3.5% of a
/// chromosome's stretches are narrower than ten bases. In the databases that were cut to the variants
/// of the ACMG benchmark, or of a trio, it is 8% and more.
pub(crate) struct Sample {
    /// In how many chromosomes a record has to be called to be one of them. The places that gnomAD
    /// called in a few are scattered, and a database would seem to hold single places because of them.
    least: u64,
    places: usize,
    stretches: usize,
    narrow: usize,
    /// In how many chromosomes each was called, of those that say.
    called: Vec<u32>,
}

impl Sample {
    pub(crate) fn of_records_called_in(least: u64) -> Self {
        Self {
            least,
            places: 0,
            stretches: 0,
            narrow: 0,
            called: Vec::new(),
        }
    }

    /// Add the records of one chunk, in their order: the place of each, and in how many chromosomes
    /// it was called, which is `u32::MAX` for one that does not say.
    pub(crate) fn add(&mut self, records: impl Iterator<Item = (u32, u32)>) {
        let mut stretch: Option<(u32, u32)> = None;
        for (place, called) in records {
            if u64::from(called) < self.least {
                continue;
            }
            self.places += 1;
            if called < u32::MAX {
                self.called.push(called);
            }
            stretch = match stretch {
                Some((first, last)) if place - last <= GAP => Some((first, place)),
                ended => {
                    self.count(ended);
                    Some((place, place))
                }
            };
        }
        self.count(stretch);
    }

    fn count(&mut self, stretch: Option<(u32, u32)>) {
        if let Some((first, last)) = stretch {
            self.stretches += 1;
            self.narrow += usize::from(u64::from(last - first) < NEAR);
        }
    }

    /// Whether more of the chromosome would not change what it shows.
    pub(crate) fn is_enough(&self) -> bool {
        self.stretches >= 1_000 || self.places >= 200_000
    }

    /// In how many chromosomes a well covered place is called at least. `None` if the records do not
    /// lie as they do where a large cohort was called, so that they do not show where it looked. A few
    /// records cannot say.
    ///
    /// It is seven tenths of what nine records in ten stay below, which on the autosomes of gnomAD's
    /// exomes is within two thousandths of the most. The most itself depends on the sample on X, whose
    /// ends are called in every chromosome of the cohort and the rest in three quarters of them, and it
    /// is of the chromosome that the question is about: every place of Y is called in a quarter of them.
    pub(crate) fn well_covered(mut self) -> Option<u64> {
        let of_single_places = self.narrow >= LONE && self.narrow * 20 > self.stretches;
        if self.places < 1_000 || of_single_places {
            return None;
        }
        let Some(last) = self.called.len().checked_sub(1) else {
            // No record says in how many, and one is as good as another.
            return Some(0);
        };
        let (_, usual, _) = self.called.select_nth_unstable(last * 9 / 10);
        Some(u64::from(*usual) * 7 / 10)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// In how many chromosomes gnomAD's exomes are called where they cover a place well.
    const WELL: u32 = 1_400_000;

    fn shows((start, end): (u64, u64), flank: u64, records: &[u64], well_covered: bool) -> bool {
        let mut nearest = Nearest::to(start, end);
        records
            .iter()
            .for_each(|place| nearest.add(*place, well_covered));
        nearest.show_a_look(flank)
    }

    #[test]
    fn one_on_each_side_shows_a_look_and_a_well_covered_one_nearby_does_alone() {
        let at = (1_000, 1_000);
        for (records, well_covered, poorly_covered) in [
            (&[][..], false, false),
            (&[1_000], true, true),
            (&[990], true, false),
            (&[1_010], true, false),
            (&[989], false, false),
            (&[1_011], false, false),
            (&[989, 1_011], true, true),
            (&[950, 1_050], true, true),
            (&[949, 1_050], false, false),
            (&[950, 1_051], false, false),
            // two on one side are not one on each
            (&[970, 980], false, false),
            (&[1_020, 1_030], false, false),
            (&[995, 996], true, false),
        ] {
            assert_eq!(shows(at, 50, records, true), well_covered, "{records:?}");
            assert_eq!(shows(at, 50, records, false), poorly_covered, "{records:?}");
        }
    }

    /// The nearest record of all can be a poorly covered one, and the well covered one behind it.
    #[test]
    fn a_well_covered_record_is_found_behind_another() {
        let of = |far: u64| {
            let mut nearest = Nearest::to(1_000, 1_000);
            nearest.add(far, true);
            nearest.add(998, false);
            nearest.show_a_look(50)
        };
        assert!(of(990));
        assert!(!of(989));
    }

    #[test]
    fn a_shorter_flank_holds_for_the_near_record_too() {
        assert!(shows((1_000, 1_000), 5, &[995], true));
        assert!(!shows((1_000, 1_000), 5, &[994], true));
    }

    #[test]
    fn a_span_is_measured_from_its_ends_and_an_insertion_from_the_bases_beside_it() {
        // a deletion of 1000-1049
        let deletion = (1_000, 1_049);
        for (records, expected) in [
            (&[1_020][..], true),
            (&[990], true),
            (&[1_059], true),
            (&[989], false),
            (&[1_060], false),
            (&[950, 1_099], true),
            (&[949, 1_099], false),
            (&[950, 1_100], false),
        ] {
            assert_eq!(shows(deletion, 50, records, true), expected, "{records:?}");
        }
        // a record within it is on both sides, whatever it was called in
        assert!(shows(deletion, 50, &[1_020], false));
        // between 1000 and 1001
        let insertion = (1_001, 1_000);
        for (record, expected) in [(990, true), (1_011, true), (989, false), (1_012, false)] {
            assert_eq!(shows(insertion, 50, &[record], true), expected, "{record}");
        }
    }

    fn empty() -> Sample {
        Sample::of_records_called_in(2_000)
    }

    /// A sample of `wide` stretches of 148 bases with a record at every third base, and `narrow` ones
    /// of two records.
    fn sample(wide: u32, narrow: u32) -> Sample {
        let mut sample = empty();
        let wide = (0..wide).flat_map(|n| (0..150).step_by(3).map(move |at| n * 1_000 + at));
        sample.add(wide.map(|place| (place, WELL)));
        let narrow = (0..narrow).flat_map(|n| [n * 1_000, n * 1_000 + 9]);
        sample.add(narrow.map(|place| (place, WELL)));
        sample
    }

    #[test]
    fn a_database_of_exons_shows_where_it_looked_and_one_of_single_places_does_not() {
        assert!(sample(100, 0).well_covered().is_some());
        assert!(sample(0, 2_000).well_covered().is_none());
        // one in twenty is the most
        assert!(sample(95, 5).well_covered().is_some());
        assert!(sample(95, 6).well_covered().is_none());
    }

    /// A genome is a few long stretches. One lone record was more than one in twenty of them, and with
    /// it every variant of the run that gnomAD has no record of was absent from it again.
    #[test]
    fn a_few_lone_records_in_a_genome_do_not_make_it_a_database_of_single_places() {
        let genome = |lone: u32| {
            let mut sample = empty();
            sample.add((0..50_000).map(|n| (n * 4, WELL)));
            sample.add((1..=lone).map(|n| (n * 1_000, WELL)));
            (sample.stretches, sample.well_covered().is_some())
        };
        assert_eq!(genome(0), (1, true));
        assert_eq!(genome(1), (2, true));
        assert_eq!(genome(4), (5, true));
        assert_eq!(genome(5), (6, false));
    }

    #[test]
    fn a_well_covered_place_is_called_in_seven_tenths_of_what_is_usual() {
        assert_eq!(sample(100, 0).well_covered(), Some(980_000));
        // the ends of X are called in more chromosomes than the rest, and are a small part of it
        let x = |ends: u32| {
            let mut sample = empty();
            sample.add((0..10_000).map(|n| (n, if n < ends { 1_460_000 } else { 1_090_000 })));
            sample.well_covered()
        };
        assert_eq!(x(0), Some(763_000));
        assert_eq!(x(999), Some(763_000));
        assert_eq!(x(1_100), Some(1_022_000));
        // one that does not say in how many is none that says
        let mut silent = sample(100, 0);
        silent.add((0..5_000).map(|n| (n, u32::MAX)));
        assert_eq!(silent.well_covered(), Some(980_000));
        let mut silent = empty();
        silent.add((0..5_000).map(|n| (n, u32::MAX)));
        assert_eq!(silent.well_covered(), Some(0));
    }

    #[test]
    fn a_stretch_ends_where_no_record_follows_within_a_hundred_bases() {
        let of = |records: &[(u32, u32)]| {
            let mut sample = empty();
            sample.add(records.iter().copied());
            (sample.places, sample.stretches, sample.narrow)
        };
        let at = |places: &[u32]| of(&places.iter().map(|p| (*p, WELL)).collect::<Vec<_>>());
        assert_eq!(at(&[]), (0, 0, 0));
        assert_eq!(at(&[5]), (1, 1, 1));
        assert_eq!(at(&[5, 14]), (2, 1, 1));
        assert_eq!(at(&[5, 15]), (2, 1, 0));
        assert_eq!(at(&[5, 105]), (2, 1, 0));
        assert_eq!(at(&[5, 106]), (2, 2, 2));
        // one that was called in a few chromosomes is not there
        assert_eq!(of(&[(5, WELL), (60, 1_999), (106, WELL)]), (2, 2, 2));
        assert_eq!(of(&[(5, WELL), (60, 2_000), (106, WELL)]), (3, 1, 0));
    }

    #[test]
    fn a_few_records_cannot_say() {
        assert!(sample(19, 0).well_covered().is_none());
        assert!(sample(20, 0).well_covered().is_some());
    }

    #[test]
    fn a_sample_is_enough_by_its_stretches_or_by_its_places() {
        assert!(!sample(0, 999).is_enough());
        assert!(sample(0, 1_000).is_enough());
        let mut genome = empty();
        genome.add((0..199_999).map(|place| (place, WELL)));
        assert!(!genome.is_enough());
        genome.add([(0, WELL)].into_iter());
        assert!(genome.is_enough());
    }
}
