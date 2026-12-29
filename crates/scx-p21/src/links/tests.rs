// Written for solidcorex.
//! How much is compared: at most the sections' own bytes, a few times over, however many lookups
//! follow and however many keys an exchange stands under.

#![allow(clippy::unwrap_used)]

use super::*;
use crate::{DataSection, parse};

const MANY: usize = 1000;

/// A file whose references `#2`, `#3` and on all name `relay`, and that names `#1`, whose resource
/// has [`MANY`] letters and then `end`. An anchor has as many letters and then `b`.
fn relayed(end: char) -> Exchange {
    let long = "a".repeat(MANY);
    let many: Vec<_> = (2..MANY + 2).map(|id| format!("#{id}=<#relay>;")).collect();
    let many = many.concat();
    parse(&format!(
        "ISO-10303-21;HEADER;ENDSEC;ANCHOR;<relay>=#1;<{long}b>=#{};ENDSEC;\
         REFERENCE;#1=<#{long}{end}>;{many}ENDSEC;DATA;#{}=A();ENDSEC;END-ISO-10303-21;",
        MANY + 2,
        MANY + 2
    ))
    .unwrap()
    .exchange
}

/// The bytes of the two sections.
fn bytes(ex: &Exchange) -> usize {
    ex.anchor.as_ref().unwrap().len() + ex.reference.as_ref().unwrap().len()
}

#[test]
fn a_long_name_that_many_share_is_compared_once() {
    let long = "a".repeat(MANY);
    // A miss told by the last letter, and a hit.
    for end in ['c', 'b'] {
        let ex = relayed(end);
        let mut read = 0;
        let resolver = Resolver::counted(BTreeMap::from([("file", &ex)]), &mut |n| read += n);
        assert!(read <= 2 * bytes(&ex), "{read} of {}", bytes(&ex));
        let mut read = 0;
        for id in 1..MANY + 2 {
            let got = resolver.follow("file", id as u64, &mut |n| read += n);
            if end == 'b' {
                assert_eq!(got.unwrap().id, MANY as u64 + 2);
            } else {
                let bad = got.unwrap_err();
                assert_eq!((bad.source, bad.id), (id as u64, 1));
                assert_eq!(bad.problem, Problem::MissingAnchor(&format!("{long}c")));
            }
        }
        // The caller's key alone.
        assert_eq!(read, (MANY + 1) * "file".len());
    }
}

#[test]
fn an_exchange_under_many_keys_is_gone_through_once() {
    let ex = relayed('c');
    let keys: Vec<_> = (0..MANY).map(|i| format!("{i:04}")).collect();
    let mut read = 0;
    let exchanges = keys.iter().map(|key| (&key[..], &ex)).collect();
    let resolver = Resolver::counted(exchanges, &mut |n| read += n);
    assert_eq!((resolver.documents.len(), resolver.files.len()), (MANY, 1));
    assert!(read <= 2 * bytes(&ex), "{read} of {}", bytes(&ex));
    let bad = resolver.resolve("0999", 5).unwrap_err();
    assert_eq!((bad.document, bad.id), ("0999", 1));
}

/// The caller's key is compared as the root is found, and no lookup compares a name again.
#[test]
fn a_long_root_key_that_many_sources_share_is_compared_once() {
    let ex = relayed('b');
    let long = "r".repeat(MANY);
    let other = format!("{long}2");
    let files = || BTreeMap::from([(&long[..], &ex), (&other[..], &ex)]);
    let mut read = 0;
    let root = Resolver::new(files())
        .rooted(&other, &mut |n| read += n)
        .unwrap();
    assert!(read <= 2 * other.len(), "{read}");
    assert_eq!(root.ids().len(), MANY + 1);
    for id in root.ids() {
        assert!(root.gives(id));
        let got = root.resolve(id).unwrap();
        // The key asked for, not the other one of the same exchange.
        assert_eq!((got.document, got.id), (&other[..], MANY as u64 + 2));
    }
    assert!(!root.gives(MANY as u64 + 2));
    assert!(Resolver::new(files()).into_root("r").is_none());
}

#[test]
fn the_index_of_the_instances_is_made_with_the_resolver() {
    let mut ex = relayed('b');
    let section = DataSection::new(None, vec![(9000, Instance::simple("B", Vec::new()))]).0;
    ex.sections.push(section);
    assert!(!ex.sections.is_prepared());
    let resolver = Resolver::new(BTreeMap::from([("file", &ex)]));
    assert!(ex.sections.is_prepared());
    assert_eq!(resolver.resolve("file", 1).unwrap().id, MANY as u64 + 2);
}
