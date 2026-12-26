// Written for solidcorex. Apache-2.0.
//! The edition a file is taken in, and what goes with a record it does not hold. Edition 1 holds
//! every PMI record these tests have, so they say themselves which edition a record needs, and run
//! the whole write with that ([`write_with`]).

use std::collections::BTreeMap;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::protocol::{Ap242Edition, Protocol, of_exchange};

use super::super::composite::Composite;
use super::super::nets::Given;
use super::super::pmi::{First, first as real};
use super::super::{Body, Omitted, Part, PmiCause, WriteError, WriteOptions, Written, write_with};
use super::{Element, Need};
use crate::pmi::{
    Compartment, Datum, DatumRef, Dimension, Item, Location, Measured, On, Pmi, Record, Size,
    Standard, Target, TargetKind, TargetShape, Tolerance, ToleranceKind,
};

use Ap242Edition::{Fourth, Second, Third};

fn block() -> Brep {
    let size = [40.0, 30.0, 10.0].map(Length::from_mm);
    let doc = Document::default();
    scx_make::block(&Frame::WORLD, size, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn to(letters: &[&str]) -> Compartment {
    Compartment(letters.iter().map(|l| DatumRef::new(*l)).collect())
}

/// PMI on the block's faces in which every kind of record has another that rests on it: a
/// composite position to A and B whose lower frame is to A, a flatness, a profile to the common
/// datum A-C, a perpendicularity to B; C is a size's, and A rests on two datum targets.
fn pmi(b: &Brep) -> Pmi<On> {
    let faces: Vec<Vec<On>> = b
        .faces()
        .map(|f| {
            vec![On {
                body: 0,
                item: Item::Face(f.id()),
            }]
        })
        .collect();
    let datum = |letters: &str, k: usize| Datum {
        letters: letters.into(),
        items: faces[k].clone(),
    };
    let dimension = |measured, value, datum: Option<&str>| Dimension {
        datum: datum.map(Into::into),
        ..Dimension::new(measured, value)
    };
    let target = |id: &str, shape| Target {
        datum: "A".into(),
        id: id.into(),
        kind: TargetKind::Placed {
            shape,
            at: Frame::WORLD,
            on: faces[0].clone(),
            movable: None,
        },
    };
    let frame = |kind, name: &str, datums, lower| Tolerance {
        name: name.into(),
        datums,
        lower,
        ..Tolerance::new(kind, 0.1, faces[3].clone())
    };
    let lower = frame(ToleranceKind::Position, "F1.1", vec![to(&["A"])], vec![]);
    let upper = vec![to(&["A"]), to(&["B"])];
    Pmi {
        standard: Some(Standard::Asme2009),
        datums: vec![datum("A", 0), datum("B", 1)],
        dimensions: vec![
            dimension(
                Measured::Distance {
                    location: Location::Linear,
                    from: faces[0].clone(),
                    to: faces[1].clone(),
                },
                10.0,
                None,
            ),
            dimension(
                Measured::Size {
                    size: Size::Thickness,
                    items: faces[2].clone(),
                },
                30.0,
                Some("C"),
            ),
        ],
        targets: vec![
            target("1", TargetShape::Point),
            target("2", TargetShape::Circle { diameter: 4.0 }),
        ],
        tolerances: vec![
            frame(ToleranceKind::Position, "F1", upper, vec![lower]),
            frame(ToleranceKind::Flatness, "F2", vec![], vec![]),
            frame(
                ToleranceKind::SurfaceProfile,
                "F3",
                vec![to(&["A", "C"])],
                vec![],
            ),
            frame(
                ToleranceKind::Perpendicularity,
                "F4",
                vec![to(&["B"])],
                vec![],
            ),
        ],
        ..Pmi::default()
    }
}

fn written(
    parts: &[Part<'_>],
    opts: &WriteOptions,
    first: First<'_>,
) -> Result<Written, Box<WriteError>> {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    write_with(
        parts,
        0,
        &BTreeMap::new(),
        &Composite::default(),
        opts,
        &Given::default(),
        first,
        &mut cx,
    )
    .map_err(Box::new)
}

fn part(b: &Brep, pmi: Pmi<On>) -> [Part<'_>; 1] {
    [Part {
        name: "Block",
        bodies: vec![Body::new("Block", b)],
        pmi,
        ..Part::default()
    }]
}

fn named(edition: Ap242Edition) -> WriteOptions {
    WriteOptions::default().in_edition(edition)
}

const fn need(record: Record, first: Ap242Edition) -> Need {
    Need {
        element: Element::Pmi { part: 0, record },
        first,
    }
}

/// Of `needs` those of the records themselves, without their validation properties'.
fn of_records(needs: &[Need]) -> Vec<Need> {
    let own = |n: &&Need| matches!(n.element, Element::Pmi { .. });
    needs.iter().filter(own).copied().collect()
}

/// The records `omitted` names with their causes, and the rest of it.
fn split(omitted: &[(usize, Omitted)]) -> (Vec<(Record, PmiCause)>, Vec<Omitted>) {
    let mut records = Vec::new();
    let mut rest = Vec::new();
    for (part, o) in omitted {
        assert_eq!(*part, 0);
        match o {
            Omitted::Pmi { record, cause } => records.push((*record, cause.clone())),
            o => rest.push(o.clone()),
        }
    }
    (records, rest)
}

fn keep<T: Clone>(list: &[T], gone: impl Fn(usize) -> bool) -> Vec<T> {
    let kept = list.iter().enumerate().filter(|(k, _)| !gone(*k));
    kept.map(|(_, x)| x.clone()).collect()
}

/// `pmi` without the records `omitted` names, taken out by hand.
fn without(pmi: &Pmi<On>, omitted: &[(usize, Omitted)]) -> Pmi<On> {
    let gone = |r: Record| {
        omitted
            .iter()
            .any(|(_, o)| matches!(o, Omitted::Pmi { record, .. } if *record == r))
    };
    Pmi {
        standard: pmi.standard.clone(),
        datums: keep(&pmi.datums, |k| gone(Record::Datum(k))),
        dimensions: keep(&pmi.dimensions, |k| gone(Record::Dimension(k))),
        tolerances: keep(&pmi.tolerances, |k| gone(Record::Tolerance(k))),
        targets: keep(&pmi.targets, |k| gone(Record::Target(k))),
        ..Pmi::default()
    }
}

/// With no edition named the file is in the lowest that holds all of it, whole, and names the
/// records that asked for more than the first.
#[test]
fn the_lowest_edition_that_holds_everything_is_taken() {
    let b = block();
    let parts = part(&b, pmi(&b));
    let default = WriteOptions::default();
    let bare = default.clone().without_validation();
    let w = written(&parts, &bare, &real).unwrap();
    assert_eq!((w.edition, w.needing), (Ap242Edition::First, vec![]));

    let first = |_: &Pmi<On>, record| match record {
        Record::Datum(1) => Third,
        Record::Tolerance(1) => Second,
        _ => Ap242Edition::First,
    };
    let w = written(&parts, &default, &first).unwrap();
    assert_eq!(w.edition, Third);
    assert_eq!(w.omitted, []);
    assert_eq!(
        of_records(&w.needing),
        [
            need(Record::Datum(1), Third),
            need(Record::Tolerance(1), Second)
        ]
    );
    // The bytes of a file of that edition whose records ask for nothing.
    let same = written(&parts, &named(Third), &real).unwrap();
    assert_eq!(of_records(&same.needing), []);
    let (file, same) = (w.into_parts().0, same.into_parts().0);
    assert_eq!(file.text, same.text);
    let read = of_exchange(&file.exchange).protocol;
    assert_eq!(read, Protocol::Ap242(Some(Third)));
}

/// Each record in turn needs edition 3. In edition 2 it is left out with what rests on it, each
/// with its cause, and the file is byte for byte the one of the PMI without them, counts and
/// all. In editions 3 and 4, and with none named, everything is in it.
#[test]
fn a_named_edition_leaves_out_what_it_does_not_hold_and_what_rests_on_it() {
    let b = block();
    let whole = pmi(&b);
    let lost = |letters: &str| PmiCause::DatumLeftOut {
        letters: letters.into(),
    };
    let reduced = || PmiCause::DatumTargetLeftOut {
        letters: "A".into(),
    };
    let cases = [
        (
            Record::Datum(0),
            vec![
                (Record::Target(0), lost("A")),
                (Record::Target(1), lost("A")),
                (Record::Tolerance(0), lost("A")),
                (Record::Tolerance(2), lost("A")),
            ],
        ),
        (
            Record::Datum(1),
            vec![
                (Record::Tolerance(0), lost("B")),
                (Record::Tolerance(3), lost("B")),
            ],
        ),
        (Record::Dimension(0), vec![]),
        (
            Record::Dimension(1),
            vec![(Record::Tolerance(2), lost("C"))],
        ),
        (
            Record::Target(1),
            vec![
                (Record::Tolerance(0), reduced()),
                (Record::Tolerance(2), reduced()),
            ],
        ),
        (Record::Tolerance(0), vec![]),
    ];
    let own = PmiCause::Edition { first: Third };
    assert_eq!(own.name(), "step_pmi_edition");
    assert_eq!(own.to_string(), "it needs edition 3 of AP242");
    for (record, resting) in cases {
        let first = |_: &Pmi<On>, r| if r == record { Third } else { Second };
        let parts = part(&b, whole.clone());
        let w = written(&parts, &named(Second), &first).unwrap();
        assert_eq!(w.edition, Second);
        let mut left = vec![(record, own.clone())];
        left.extend(resting);
        let (got, rest) = split(&w.omitted);
        assert_eq!(got, left, "{record:?}");
        // The set of A's targets that got smaller.
        let targets = match record {
            Record::Datum(0) => Some(0),
            Record::Target(_) => Some(1),
            _ => None,
        };
        let set = targets.map(|written| Omitted::TargetSet {
            datum: "A".into(),
            given: 2,
            written,
        });
        assert_eq!(rest, Vec::from_iter(set), "{record:?}");
        // All the others need edition 2, but only those in the file are told of.
        let all = whole.datums.len()
            + whole.dimensions.len()
            + whole.targets.len()
            + whole.tolerances.len();
        assert_eq!(of_records(&w.needing).len(), all - left.len(), "{record:?}");
        assert!(w.needing.iter().all(|n| {
            let (Element::Pmi { record: r, .. } | Element::Check { record: r, .. }) = n.element
            else {
                panic!("{n:?}")
            };
            n.first == Second && left.iter().all(|l| l.0 != r)
        }));
        let by_hand = part(&b, without(&whole, &w.omitted));
        let by_hand = written(&by_hand, &named(Second), &real).unwrap();
        assert_eq!(by_hand.omitted, []);
        assert_eq!(w.into_parts().0.text, by_hand.into_parts().0.text);

        for (opts, edition) in [
            (named(Third), Third),
            (named(Fourth), Fourth),
            (WriteOptions::default(), Third),
        ] {
            let w = written(&parts, &opts, &first).unwrap();
            let needing = of_records(&w.needing).len();
            assert_eq!((w.edition, needing), (edition, all));
            assert_eq!(w.omitted, []);
            let plain = written(&parts, &named(edition), &real).unwrap();
            assert_eq!(w.into_parts().0.text, plain.into_parts().0.text);
        }
    }
}

/// With the strict option nothing is left out, for whichever reason: a record the named edition
/// does not hold refuses the file as one that does not write does.
#[test]
fn the_strict_option_refuses_for_an_edition_too() {
    let b = block();
    let mut parts = part(&b, pmi(&b));
    let first = |_: &Pmi<On>, r| if r == Record::Datum(1) { Third } else { Second };
    let strict = |edition| named(edition).refusing_unwritable();
    let refused = |record, cause| WriteError::Pmi {
        part: 0,
        record,
        cause,
    };
    let error = written(&parts, &strict(Second), &first).unwrap_err();
    let edition = refused(Record::Datum(1), PmiCause::Edition { first: Third });
    assert_eq!(*error, edition);
    assert_eq!(written(&parts, &strict(Third), &first).unwrap().omitted, []);
    let lowest = WriteOptions::default().refusing_unwritable();
    assert_eq!(written(&parts, &lowest, &first).unwrap().edition, Third);

    parts[0].pmi.dimensions[1].value = Some(0.0);
    let error = written(&parts, &strict(Second), &first).unwrap_err();
    let cause = PmiCause::NotALength { value: 0.0 };
    assert_eq!(*error, refused(Record::Dimension(1), cause));
}

/// Records left out for either reason are one list, in the order they are written in, and the
/// file is byte for byte the one of the PMI without them.
#[test]
fn what_does_not_write_and_what_the_edition_does_not_hold_are_one_list() {
    let b = block();
    let mut whole = pmi(&b);
    whole.targets[0].id = String::new();
    whole.dimensions[1].value = Some(0.0);
    let first = |_: &Pmi<On>, r| if r == Record::Datum(1) { Third } else { Second };
    let lost = |letters: &str| PmiCause::DatumLeftOut {
        letters: letters.into(),
    };
    let a = || "A".to_owned();
    let parts = part(&b, whole.clone());
    let w = written(&parts, &named(Second), &first).unwrap();
    let (left, rest) = split(&w.omitted);
    assert_eq!(
        left,
        [
            (Record::Datum(1), PmiCause::Edition { first: Third }),
            (Record::Dimension(1), PmiCause::NotALength { value: 0.0 }),
            (
                Record::Target(0),
                PmiCause::TargetId {
                    datum: a(),
                    id: String::new()
                }
            ),
            (
                Record::Tolerance(0),
                PmiCause::DatumTargetLeftOut { letters: a() }
            ),
            (
                Record::Tolerance(2),
                PmiCause::DatumTargetLeftOut { letters: a() }
            ),
            (Record::Tolerance(3), lost("B")),
        ]
    );
    let set = Omitted::TargetSet {
        datum: a(),
        given: 2,
        written: 1,
    };
    assert_eq!(rest, [set]);
    let kept = [
        Record::Datum(0),
        Record::Dimension(0),
        Record::Target(1),
        Record::Tolerance(1),
    ];
    let kept = kept.map(|record| need(record, Second));
    assert_eq!(of_records(&w.needing), kept);
    let by_hand = part(&b, without(&whole, &w.omitted));
    let by_hand = written(&by_hand, &named(Second), &real).unwrap();
    assert_eq!(w.into_parts().0.text, by_hand.into_parts().0.text);
}

/// The lowest edition is that of what can be written: neither a record that does not write nor
/// one that goes because of it raises it.
#[test]
fn a_record_that_does_not_write_asks_for_no_edition() {
    let b = block();
    let mut whole = pmi(&b);
    whole.datums[1].items.clear();
    let first = |_: &Pmi<On>, r| match r {
        // B, which names no face, and the tolerance to it.
        Record::Datum(1) | Record::Tolerance(3) => Fourth,
        Record::Tolerance(1) => Second,
        _ => Ap242Edition::First,
    };
    let parts = part(&b, whole);
    let w = written(&parts, &WriteOptions::default(), &first).unwrap();
    assert_eq!(w.edition, Second);
    let needing = of_records(&w.needing);
    assert_eq!(needing, [need(Record::Tolerance(1), Second)]);
    let left: Vec<Record> = split(&w.omitted).0.into_iter().map(|l| l.0).collect();
    assert_eq!(
        left,
        [Record::Datum(1), Record::Tolerance(0), Record::Tolerance(3)]
    );
}

/// A part whose every record is left out has no PMI at all, and a whole sphere's seam that only
/// a record left out is on is not written: the file is the one of the bare part.
#[test]
fn a_part_left_with_no_record_is_the_bare_part() {
    let doc = Document::default();
    let centre = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let ball = scx_make::sphere(
        &centre.unwrap(),
        Length::from_mm(10.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let seam = ball.edges().next().unwrap().id();
    let on_seam = Pmi {
        standard: Some(Standard::Asme2009),
        datums: vec![Datum {
            letters: "A".into(),
            items: vec![On {
                body: 0,
                item: Item::Edge(seam),
            }],
        }],
        ..Pmi::default()
    };
    let parts = part(&ball, on_seam);
    let first = |_: &Pmi<On>, _| Third;
    let w = written(&parts, &named(Second), &first).unwrap();
    let (left, rest) = split(&w.omitted);
    assert_eq!((left.len(), w.needing.len()), (1, 0));
    assert_eq!(rest, [Omitted::WholePmi { records: 1 }]);
    assert!(w.edges[0][0].is_empty());
    let bare = written(&part(&ball, Pmi::default()), &named(Second), &real).unwrap();
    assert_eq!(w.into_parts().0.text, bare.into_parts().0.text);
    // In edition 3 it is written, with the seam it is on.
    let w = written(&parts, &named(Third), &first).unwrap();
    assert_eq!((w.omitted.len(), w.needing.len()), (0, 1));
    assert_eq!(w.edges[0][0].len(), 1);
}

/// A part the root does not reach is not written, so its records ask for no edition.
#[test]
fn a_part_outside_the_tree_needs_no_edition() {
    let b = block();
    let [with] = part(&b, pmi(&b));
    let [bare] = part(&b, Pmi::default());
    let w = written(&[bare, with], &WriteOptions::default(), &|_, _| Fourth).unwrap();
    assert_eq!((w.edition, w.needing), (Ap242Edition::First, vec![]));
    assert_eq!(w.omitted, []);
}
