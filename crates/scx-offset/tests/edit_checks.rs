// Written for solidcorex. Apache-2.0.
//! The check of an edit against the check of the whole result (issue #2468): `check_edit` and `check_since`, given
//! what the check of the body before found, say after every feature what `check` says of the whole body, and where
//! they leave a question out they name it as owed. Cuts, bosses, rounds, chamfers, a moved face, an offset and a
//! shell, one after another, on a block and on a block with a spline wall.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::collections::BTreeSet;

use scx_blend::{BlendAsk, Chamfer, Size};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, Entity, FaceId};
use scx_check::{Finding, Findings, Scope, Undecided, check, check_edit, check_since};
use scx_local::{Motion, move_faces};
use scx_num::budget::Stop;
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces, shell};
use scx_surface::blend::Section;
use scx_testkit::bodies::spline_block;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn made<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with(Proofs::Prove, f)
}

fn at(p: [f64; 3]) -> Frame {
    Frame::new(Point3::new(p[0], p[1], p[2]), Vec3::Z, Vec3::X).unwrap()
}

fn block(p: [f64; 3], size: [f64; 3]) -> Brep {
    made(|cx| scx_make::block(&at(p), size.map(mm), cx).unwrap().body)
}

fn rod(p: [f64; 3], r: f64, h: f64) -> Brep {
    made(|cx| scx_make::cylinder(&at(p), mm(r), mm(h), cx).unwrap().body)
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    made(|cx| boolean(a, b, op, cx).unwrap().body)
}

fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    (b.edges())
        .find(|e| e.start().point().midpoint(e.end().point()).distance(p) < 1e-6)
        .unwrap()
        .id()
}

fn blended(b: &Brep, edge: [f64; 3], size: Size, section: Section) -> Brep {
    let ask = BlendAsk {
        edges: vec![edge_at(b, edge)],
        size,
        section,
    };
    made(|cx| scx_blend::blend(b, &[ask], cx).unwrap().done.body)
}

/// The face whose box is flat at `z`.
fn level(b: &Brep, z: f64) -> FaceId {
    let flat = |f: &scx_brep::Face<'_>| {
        let x = f.surface_box().unwrap();
        (x.min().z - z).abs() < 1e-6 && (x.max().z - z).abs() < 1e-6
    };
    b.faces().find(flat).unwrap().id()
}

/// A body after each of a run of edits.
fn history(first: Brep) -> Vec<(&'static str, Brep)> {
    let mut all = vec![("start", first)];
    let mut add = |name, f: &dyn Fn(&Brep) -> Brep| {
        let next = f(&all.last().unwrap().1);
        all.push((name, next));
    };
    add("hole", &|b| {
        joined(b, &rod([10.0, 30.0, -1.0], 2.0, 32.0), BooleanOp::Subtract)
    });
    add("pocket", &|b| {
        let tool = block([20.0, 25.0, 15.0], [8.0, 8.0, 20.0]);
        joined(b, &tool, BooleanOp::Subtract)
    });
    add("nothing", &Brep::clone);
    add("boss", &|b| {
        joined(b, &rod([34.0, 30.0, 10.0], 2.5, 30.0), BooleanOp::Union)
    });
    add("round", &|b| {
        blended(b, [0.0, 40.0, 15.0], Size::Radius(mm(3.0)), Section::Circle)
    });
    add("chamfer", &|b| {
        blended(
            b,
            [40.0, 40.0, 15.0],
            Size::Chamfer(Chamfer::Equal(mm(2.0))),
            Section::Chord,
        )
    });
    add("moved floor", &|b| {
        let by = Motion::Translate(Vec3::new(0.0, 0.0, -3.0));
        made(|cx| move_faces(b, &[level(b, 15.0)], by, cx).unwrap().body)
    });
    add("lower floor", &|b| {
        let asks = [(level(b, 12.0), mm(1.0))];
        made(|cx| offset_faces(b, &asks, Join::Extend, cx).unwrap().body)
    });
    all
}

fn bodies() -> Vec<(&'static str, Vec<(&'static str, Brep)>)> {
    let doc = Document::default();
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let net = [[0.0, 0.0], [13.0, 6.0], [27.0, -6.0], [40.0, 0.0]];
    let wall = spline_block((3, &knots), &net, 40.0, [0.0, 30.0], &doc).unwrap();
    let plain = block([0.0; 3], [40.0, 40.0, 30.0]);
    let shelled = |b: &Brep| {
        let open = [level(b, 30.0)];
        made(|cx| shell(b, &open, mm(1.5), Join::Extend, cx).unwrap().body)
    };
    let hollow = vec![
        ("start", plain.clone()),
        ("shell", shelled(&plain)),
        (
            "hole",
            joined(
                &shelled(&plain),
                &rod([20.0, 20.0, -1.0], 3.0, 5.0),
                BooleanOp::Subtract,
            ),
        ),
    ];
    vec![
        ("plain walls", history(plain)),
        ("spline wall", history(wall.draft.finish(&doc).unwrap().0)),
        ("shell", hollow),
    ]
}

/// What a check says is wrong, from before the edit or not.
fn faults(f: &Findings) -> BTreeSet<String> {
    let all = f.list.iter().chain(&f.carried);
    // an old surface's crease belongs to the feature that made it, by rule
    all.filter(|x| !matches!(x, Finding::SurfaceFlaw { .. }))
        .map(|x| format!("{x:?}"))
        .collect()
}

/// What it leaves open, an edge whose order is open by its name alone: it may be owed in place of undecided.
fn open(f: &Findings) -> BTreeSet<String> {
    let order = |e: EdgeId| format!("order of {e:?}");
    let named = f.undecided.iter().map(|u| match u {
        Undecided::RadialOrder { edge, .. } => order(*edge),
        _ => format!("{u:?}"),
    });
    let owed = f.unchecked.iter().filter_map(|x| match x {
        (Entity::Edge(e), Owed::RadialOrderAtPoint) => Some(order(*e)),
        _ => None,
    });
    named.chain(owed).collect()
}

/// `b`, an edit of `base` that `earlier` is the check of, by the two checks of an edit, held against the whole one.
fn agrees(name: &str, b: &Brep, base: &Brep, earlier: &Findings, proofs: Proofs) -> Findings {
    let whole = with(proofs, |cx| check(b, cx, Scope::Feature).unwrap());
    let edited = with(proofs, |cx| {
        check_edit(b, base, Some(earlier), cx, Scope::Feature).unwrap()
    });
    assert_eq!(faults(&edited), faults(&whole), "{name}");
    assert_eq!(open(&edited), open(&whole), "{name}");
    assert_eq!(edited.class, whole.class, "{name}");
    assert_eq!(edited.is_proved(), whole.is_proved(), "{name}");
    assert_eq!(edited.ran_short(), whole.ran_short(), "{name}");
    // a debt that is not of a gap's record stays
    for x in whole.unchecked.iter().filter(|x| {
        matches!(
            x.1,
            Owed::RadialOrderAtPoint
                | Owed::LensBends
                | Owed::EditPairs
                | Owed::CrossPairs
                | Owed::OwnEdgeCross
        )
    }) {
        assert!(edited.unchecked.contains(x), "{name}: {x:?}");
    }
    // it costs no more than the whole check, but for a look at each edge and each earlier entry
    let looks = b.edges().len()
        + earlier.list.len()
        + earlier.carried.len()
        + earlier.undecided.len()
        + earlier.unchecked.len();
    assert!(
        edited.spent.work <= whole.spent.work + looks as u64,
        "{name}: {} past {}",
        edited.spent.work,
        whole.spent.work
    );
    let since = with(proofs, |cx| {
        check_since(b, base, Some(earlier), &[], cx, Scope::Feature).unwrap()
    });
    assert!(faults(&since).is_superset(&faults(&whole)), "{name}");
    assert!(open(&since).is_superset(&open(&whole)), "{name}");
    let unasked = with(proofs, |cx| {
        check_edit(b, base, None, cx, Scope::Feature).unwrap()
    });
    assert!(faults(&unasked).is_subset(&faults(&whole)), "{name}");
    assert!(!unasked.is_proved() || b.changed_since(base).is_none());
    edited
}

/// Every feature of every body, each result handed on to the check of the next one.
#[test]
fn the_check_of_an_edit_says_what_the_check_of_the_whole_body_does() {
    for (body, steps) in bodies() {
        for proofs in Proofs::ALL {
            let mut earlier = with(proofs, |cx| check(&steps[0].1, cx, Scope::Feature).unwrap());
            for pair in steps.windows(2) {
                let [(_, base), (step, b)] = pair else {
                    unreachable!()
                };
                let name = format!("{body}, {step}, {proofs:?}");
                earlier = agrees(&name, b, base, &earlier, proofs);
            }
        }
    }
}
