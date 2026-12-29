// Written for solidcorex. Apache-2.0.
//! The entities of AP242 and the editions that have each: [`ENTITIES`], which the lists of
//! [`kinds`](super::kinds) are held against. `tests/data/NOTICE` says where it is from.

use std::collections::HashMap;

use scx_base::hash::FixedState;
use scx_p21::protocol::Ap242Edition;
use scx_p21::{Instance, Param};

/// Every entity of AP242 Editions 1 to 4, one a line, by name. The first and the last edition that
/// have it follow, as `2-4`, where they are not the first and the fourth.
pub(super) const ENTITIES: &str = include_str!("ap242_entities.txt");

/// [`ENTITIES`], to look a name up in.
pub(crate) struct Editions(HashMap<&'static str, &'static str, FixedState>);

impl Editions {
    pub(crate) fn new() -> Self {
        let mut all = HashMap::with_hasher(FixedState);
        all.extend(
            ENTITIES
                .lines()
                .map(|l| l.split_once(' ').unwrap_or((l, "1-4"))),
        );
        Self(all)
    }

    /// The first and the last edition that have the entity `name`: `None` where none has.
    pub(crate) fn of(&self, name: &str) -> Option<(Ap242Edition, Ap242Edition)> {
        let edition = |digit: &str| match digit {
            "1" => Some(Ap242Edition::First),
            "2" => Some(Ap242Edition::Second),
            "3" => Some(Ap242Edition::Third),
            "4" => Some(Ap242Edition::Fourth),
            _ => None,
        };
        let (first, last) = self.0.get(name)?.split_once('-')?;
        Some((edition(first)?, edition(last)?))
    }

    /// The first and the last edition that have all entity types of `e`; the last can be before
    /// the first. `None` where one of them is in none. A `GPS_FILTER` with a word of
    /// `gps_filtration_enumeration` is of edition 4, where that type came in.
    pub(crate) fn all(&self, e: &Instance) -> Option<(Ap242Edition, Ap242Edition)> {
        let any = (Ap242Edition::First, Ap242Edition::Fourth);
        e.records().iter().try_fold(any, |(first, last), r| {
            let (mut came, ended) = self.of(&r.name)?;
            if r.name == "GPS_FILTER"
                && let Some(Param::Typed { name, .. }) = r.params.first()
                && name == "GPS_FILTRATION_ENUMERATION"
            {
                came = came.max(Ap242Edition::Fourth);
            }
            Some((first.max(came), last.min(ended)))
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every line reads, each edition has as many entities as its published schema, and the names
    /// are sorted.
    #[test]
    fn the_editions_have_as_many_entities_as_their_schemas() {
        let editions = Editions::new();
        let names = ENTITIES.lines().filter_map(|l| l.split(' ').next());
        let names: Vec<&str> = names.collect();
        assert!(names.is_sorted_by(|a, b| a < b));
        let all: Vec<_> = names.iter().map(|n| editions.of(n).unwrap()).collect();
        let having = |e| all.iter().filter(|(a, b)| *a <= e && e <= *b).count();
        let counts = [
            Ap242Edition::First,
            Ap242Edition::Second,
            Ap242Edition::Third,
            Ap242Edition::Fourth,
        ];
        assert_eq!(counts.map(having), [1726, 2122, 2140, 2407]);
        assert_eq!(editions.of("MY_OWN"), None);
    }
}
