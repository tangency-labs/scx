// Written for solidcorex. Apache-2.0.
//! The index over the DATA sections against the plain walk over them, section by section, and
//! the work one look-up takes, counted.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use scx_base::hash::Rng;

use super::Sections;
use crate::error::Warning;
use crate::exchange::{DataSection, Exchange, Header, Instance, Param};
use crate::parse;

/// `#id=A(tag);`
fn instance(id: u64, tag: i64) -> (u64, Instance) {
    (id, Instance::simple("A", vec![Param::Int(tag)]))
}

/// An exchange of one section per list of ids, each instance tagged with its place in the file.
fn exchange(ids: &[Vec<u64>]) -> Exchange {
    let mut tag = 0;
    let sections: Vec<DataSection> = ids
        .iter()
        .map(|ids| {
            let instances = ids.iter().map(|&id| {
                tag += 1;
                instance(id, tag)
            });
            DataSection::new(None, instances.collect()).0
        })
        .collect();
    Exchange {
        header: Header::default(),
        sections: sections.into(),
        ..Exchange::default()
    }
}

/// `ex` answers every read over its sections as a walk over them, one after another, does.
fn answers_as_the_walk(ex: &Exchange, ids: impl Iterator<Item = u64>) {
    for id in ids {
        assert_eq!(
            ex.get(id),
            ex.sections.iter().find_map(|s| s.get(id)),
            "#{id}"
        );
    }
    let mut firsts: BTreeMap<u64, &Instance> = BTreeMap::new();
    for (id, e) in ex.instances() {
        firsts.entry(id).or_insert(e);
    }
    assert_eq!(
        ex.in_id_order().iter().collect::<Vec<_>>(),
        firsts.iter().map(|(id, e)| (*id, *e)).collect::<Vec<_>>()
    );
    assert_eq!(ex.last_id(), firsts.keys().last().copied());
}

/// The most index entries one look-up over `ex` compares, of the ids given.
fn most_compared(ex: &Exchange, ids: impl Iterator<Item = u64>) -> usize {
    ids.map(|id| {
        let mut n = 0;
        ex.sections.first_of(id, || n += 1);
        n
    })
    .max()
    .unwrap_or(0)
}

/// A look-up compares no more ids over 4096 sections of one instance than over two of 2048: one
/// binary search. Section by section it was one search in each, up to 4096.
#[test]
fn a_look_up_is_one_search_however_many_sections() {
    const N: u64 = 4096;
    let two = exchange(&[(1..=N / 2).collect(), (N / 2 + 1..=N).collect()]);
    let each = exchange(&(1..=N).map(|id| vec![id]).collect::<Vec<_>>());
    // Every second section empty, and the ids falling through the file.
    let gaps: Vec<_> = (1..=N).rev().flat_map(|id| [vec![id], vec![]]).collect();
    let gaps = exchange(&gaps);
    for ex in [&two, &each, &gaps] {
        assert_eq!(ex.len(), 4096);
        // Every id, and the misses either side.
        assert!(most_compared(ex, 0..=N + 1) <= 13);
        answers_as_the_walk(ex, 0..=N + 1);
    }
}

/// Seeded exchanges with ids repeated in a section and across sections, and empty sections:
/// built here, and written and read back.
#[test]
fn the_index_answers_as_the_walk_over_the_sections() {
    let mut rng = Rng::new(0x5ec7);
    let mut below = |n: u64| rng.next_u64() % n;
    let mut repeats = 0;
    for _ in 0..400 {
        let range = 1 + below(40);
        let ids: Vec<Vec<u64>> = (0..below(8))
            .map(|_| (0..below(12)).map(|_| 1 + below(range)).collect())
            .collect();
        let ex = exchange(&ids);
        answers_as_the_walk(&ex, 0..=range + 1);

        // Read from text, the repeats of a section warned as it ends, those across sections last.
        let mut warned = Vec::new();
        let mut text = String::from("ISO-10303-21;HEADER;ENDSEC;");
        for ids in &ids {
            text.push_str("DATA;");
            let mut sorted = ids.clone();
            sorted.sort_unstable();
            for pair in sorted.windows(2) {
                if pair[0] == pair[1] {
                    warned.push(pair[0]);
                }
            }
            for id in ids {
                let _ = write!(text, "#{id}=A('sixteen bytes');");
            }
            text.push_str("ENDSEC;");
        }
        text.push_str("END-ISO-10303-21;");
        let mut seen = BTreeSet::new();
        for (id, _) in ex.instances() {
            if !seen.insert(id) {
                warned.push(id);
            }
        }
        repeats += warned.len();
        let read = parse(&text).unwrap();
        let warned: Vec<_> = (warned.into_iter())
            .map(|id| Warning::DuplicateId { id })
            .collect();
        assert_eq!(read.warnings, warned, "{text}");
        answers_as_the_walk(&read.exchange, 0..=range + 1);
    }
    assert!(repeats > 400, "{repeats} repeats");
}

/// Every way to change the sections empties the index, and the next look-up reads them as they
/// then are.
#[test]
fn a_change_of_the_sections_is_seen() {
    let tag = |ex: &Exchange, id| ex.get(id).map(|e| e.params()[0].clone());
    let mut ex = exchange(&[vec![2], vec![2, 3]]);
    assert_eq!(tag(&ex, 2), Some(Param::Int(1)));

    ex.sections
        .push(DataSection::new(None, vec![instance(9, 90)]).0);
    assert_eq!(tag(&ex, 9), Some(Param::Int(90)));
    assert_eq!(ex.last_id(), Some(9));

    ex.sections[0] = DataSection::default();
    assert_eq!(tag(&ex, 2), Some(Param::Int(2)));

    for s in &mut ex.sections {
        let turned = s.instances().iter().map(|(id, _)| instance(id + 10, -1));
        *s = DataSection::new(None, turned.collect()).0;
    }
    assert_eq!(tag(&ex, 2), None);
    assert_eq!(tag(&ex, 12), Some(Param::Int(-1)));

    ex.sections.swap(0, 2);
    answers_as_the_walk(&ex, 0..=20);

    // A copy answers alone, and equality is of the sections, not of what was looked up.
    let mut copy = ex.clone();
    assert_eq!(copy, exchange_of(&ex));
    copy.sections[1] = DataSection::default();
    assert_eq!(tag(&copy, 12), None);
    assert_eq!(tag(&ex, 12), Some(Param::Int(-1)));
}

/// `ex`'s sections in an exchange nothing was looked up in.
fn exchange_of(ex: &Exchange) -> Exchange {
    Exchange {
        sections: ex.sections.to_vec().into(),
        ..Exchange::default()
    }
}

/// A read fills the index of several sections once; one section, or none, has none to hold.
#[test]
fn one_section_holds_no_index() {
    let held = |s: &Sections| s.index.get().map(Vec::len);
    let read = |data: &str| {
        parse(&format!(
            "ISO-10303-21;HEADER;ENDSEC;{data}END-ISO-10303-21;"
        ))
        .unwrap()
        .exchange
    };
    let one = read("DATA;#1=A();#2=A();ENDSEC;");
    assert!(one.get(2).is_some() && one.get(3).is_none());
    assert_eq!(
        (one.last_id(), one.in_id_order().iter().count()),
        (Some(2), 2)
    );
    assert_eq!(held(&one.sections), None);
    assert_eq!(held(&read("").sections), None);

    let two = read("DATA;#1=A();#2=A();ENDSEC;DATA;#2=B();#3=A();ENDSEC;");
    assert_eq!(held(&two.sections), Some(3));
}
