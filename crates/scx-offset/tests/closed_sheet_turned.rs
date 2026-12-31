// Written for solidcorex. Apache-2.0.
//! A closed sheet with its faces turned over (row `PF12274`), and the wall `thicken` gives it
//! after.
//!
//! One that records its inside (a solid's faces with the material taken out) turns like any
//! other sheet: the inside recorded stays the inside, so `Out` is outside it before and after, and
//! the turning says so (`WarningKind::InsideKept`, Brett's D207).
//! One with a single shell round both sides of its faces records none, and `Out` goes the way its
//! faces look, as solidcore's does. A solid is refused.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Warning, WarningKind};
use scx_brep::{Brep, Entity, FaceId, FaceSide, RegionId, ReverseError, ShellRecord, VertexRecord};
use scx_check::{Class, Scope, check};
use scx_offset::{Join, Thicken, thicken};

use crate::sc_b11::{block, cut, cylinder, mm, p3, torus, vol, with_cx};
use crate::thicken_closed_two_sided::{block_moved, six, stitched};

const WALL: f64 = 1.5;

fn faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

/// The faces of `solid` with nothing behind them, the inside recorded.
fn recorded(solid: &Brep) -> Brep {
    with_cx(|cx| {
        let mut d = solid.edit();
        for r in solid.regions().filter(|r| r.is_solid()) {
            d.region_mut(r.id()).unwrap().solid = false;
        }
        d.finish(cx.doc).unwrap().0
    })
}

/// The same faces with one shell round both their sides.
fn unrecorded(solid: &Brep) -> Brep {
    with_cx(|cx| {
        let mut d = scx_brep::Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let vertices: std::collections::BTreeMap<_, _> = solid
            .vertices()
            .map(|v| (v.id(), d.add_vertex(v.record().clone()).unwrap()))
            .collect();
        let edges: std::collections::BTreeMap<_, _> = solid
            .edges()
            .map(|e| {
                let mut g = e.geometry().clone();
                g.ends = g.ends.map(|v| *vertices.get(&v).unwrap());
                (e.id(), d.add_edge(g).unwrap())
            })
            .collect();
        for f in solid.faces() {
            let mut f = f.record().clone();
            f.sides = [shell; 2];
            for u in f.loops.iter_mut().flat_map(|l| &mut l.uses) {
                u.edge = *edges.get(&u.edge).unwrap();
            }
            d.add_face(f).unwrap();
        }
        d.finish(cx.doc).unwrap().0
    })
}

/// `b` with `faces` turned over, and what the turning says.
fn turned(b: &Brep, faces: &[FaceId]) -> (Brep, Option<Warning>) {
    with_cx(|cx| {
        let mut d = b.edit();
        let said = d.turn_over(cx.doc, faces).unwrap();
        (d.finish(cx.doc).unwrap().0, said)
    })
}

/// How many faces look out of the inside `b` records.
fn looking_out(b: &Brep) -> usize {
    let out = |s: scx_brep::Shell<'_>| s.region().is_outside();
    b.faces()
        .filter(|f| out(f.shell(FaceSide::Front)) && !out(f.shell(FaceSide::Back)))
        .count()
}

fn clean(name: &str, b: &Brep) {
    let found = with_cx(|cx| check(b, cx, Scope::Full).unwrap());
    assert!(found.is_clean(), "{name}: {found:?}");
    assert_eq!(found.class, Class::Sheet, "{name}");
}

fn walls(name: &str, b: &Brep, out: f64, inside: f64) {
    for (how, right) in [
        (Thicken::Out(mm(WALL)), out),
        (Thicken::In(mm(WALL)), inside),
    ] {
        let made = with_cx(|cx| thicken(b, how, Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{name} {how:?}: {e:?}"));
        let got = vol(&made.body);
        assert!(
            (got - right).abs() < 1e-7 * right,
            "{name} {how:?}: {got} for {right}"
        );
    }
}

/// A solid, its volume moved out by `w`.
type Part = (&'static str, Brep, fn(f64) -> f64);

fn parts() -> [Part; 3] {
    let o = [0.0; 3];
    let plate = block(o, [30.0, 20.0, 8.0]);
    // (cut by a Boolean: the bore's own normal looks into the material, the block's out of it)
    let bore = cylinder([15.0, 10.0, -1.0], [0.0, 0.0, 1.0], 4.0, 10.0);
    [
        ("box", block(o, [12.0, 9.0, 7.0]), |w| {
            (12.0 + 2.0 * w) * (9.0 + 2.0 * w) * (7.0 + 2.0 * w)
        }),
        ("tube", torus(o, 20.0, 4.0), |w| {
            2.0 * PI * PI * 20.0 * (4.0 + w) * (4.0 + w)
        }),
        ("bored plate", cut(&plate, &bore), |w| {
            let hole = PI * (4.0 - w) * (4.0 - w);
            ((30.0 + 2.0 * w) * (20.0 + 2.0 * w) - hole) * (8.0 + 2.0 * w)
        }),
    ]
}

#[test]
fn a_closed_sheet_that_records_its_inside_keeps_it_when_turned() {
    let sewn: Part = (
        "stitched box",
        stitched(&six(0.0, false), 1e-5),
        block_moved,
    );
    for (name, solid, volume) in parts().into_iter().chain([sewn]) {
        let (out, inside) = (volume(WALL) - volume(0.0), volume(0.0) - volume(-WALL));
        let sheet = recorded(&solid);
        let all = faces(&sheet);
        let within = sheet.regions().find(|r| !r.is_outside()).unwrap().id();
        let kept = Some(Warning {
            entity: Entity::Region(within),
            kind: WarningKind::InsideKept,
        });
        let (once, said) = turned(&sheet, &all);
        assert_eq!(said, kept, "{name}, once");
        let (twice, said) = turned(&once, &all);
        assert_eq!(said, kept, "{name}, twice");
        let (one, said) = turned(&sheet, all.get(..1).unwrap());
        assert_eq!(said, kept, "{name}, one face");
        assert_eq!(turned(&sheet, &[]).1, None, "{name}, no face");
        let (n, first) = (all.len(), looking_out(&sheet));
        assert_eq!(looking_out(&once), n - first, "{name}");
        assert_eq!(looking_out(&twice), first, "{name}");
        assert_eq!(looking_out(&one).abs_diff(first), 1, "{name}");
        for (a, b) in sheet.faces().zip(twice.faces()) {
            assert_eq!(
                (a.id(), a.record().sides),
                (b.id(), b.record().sides),
                "{name}"
            );
        }
        for (step, b) in [
            ("as made", &sheet),
            ("once", &once),
            ("twice", &twice),
            ("one face", &one),
        ] {
            let name = format!("{name}, {step}");
            assert_eq!((b.shells().count(), b.regions().count()), (2, 2), "{name}");
            assert_eq!(faces(b), all, "{name}");
            clean(&name, b);
            walls(&name, b, out, inside);
        }
    }
}

#[test]
fn one_that_records_none_grows_the_way_its_faces_look() {
    for (name, solid, volume) in parts().into_iter().take(2) {
        let (out, inside) = (volume(WALL) - volume(0.0), volume(0.0) - volume(-WALL));
        let sheet = unrecorded(&solid);
        let all = faces(&sheet);
        let (once, said) = turned(&sheet, &all);
        assert_eq!(said, None, "{name}, once");
        let (twice, said) = turned(&once, &all);
        assert_eq!(said, None, "{name}, twice");
        for (step, b, out, inside) in [
            ("as made", &sheet, out, inside),
            ("once", &once, inside, out),
            ("twice", &twice, out, inside),
        ] {
            let name = format!("{name}, {step}");
            assert_eq!((b.shells().count(), b.regions().count()), (1, 1), "{name}");
            clean(&name, b);
            walls(&name, b, out, inside);
        }
    }
}

#[test]
fn a_solid_is_not_turned() {
    for (name, solid, _) in parts() {
        let all = faces(&solid);
        let refused = with_cx(|cx| solid.edit().turn_over(cx.doc, &all));
        assert_eq!(
            refused,
            Err(ReverseError::NotSheet {
                face: *all.first().unwrap()
            }),
            "{name}"
        );
    }
}

/// `sheet` with a lone point in a shell of its own in `region`.
fn with_point(sheet: &Brep, region: RegionId, at: [f64; 3]) -> Brep {
    with_cx(|cx| {
        let mut d = sheet.clone().edit();
        let v = d.add_vertex(VertexRecord::new(p3(at))).unwrap();
        let mut shell = ShellRecord::new(region);
        shell.lone_vertices.push(v);
        d.add_shell(shell).unwrap();
        d.finish(cx.doc).unwrap().0
    })
}

/// The turning speaks where `Out` stays outside: a point beside the sheet leaves both as they are, one
/// inside it leaves the sheet no wall at all, and nothing is said.
#[test]
fn a_point_beside_the_sheet_does_not_silence_it() {
    let sheet = recorded(&block([0.0; 3], [10.0; 3]));
    let within = sheet.regions().find(|r| !r.is_outside()).unwrap().id();
    let kept = Some(Warning {
        entity: Entity::Region(within),
        kind: WarningKind::InsideKept,
    });
    for (name, region, at, said) in [
        ("outside", RegionId::OUTSIDE, [50.0, 5.0, 5.0], kept),
        ("inside", within, [5.0; 3], None),
    ] {
        let marked = with_point(&sheet, region, at);
        assert_eq!(marked.shells().count(), 3, "{name}");
        let whole = with_cx(|cx| {
            let mut d = marked.clone().edit();
            let said = d.reverse_sheet(cx.doc).unwrap();
            (d.finish(cx.doc).unwrap().0, said)
        });
        let one = turned(&marked, faces(&marked).get(..1).unwrap());
        for (how, (body, got)) in [("reversed", whole), ("one face", one)] {
            assert_eq!(got, said, "{name}, {how}");
            if said.is_some() {
                walls(
                    &format!("{name}, {how}"),
                    &body,
                    13.0 * 13.0 * 13.0 - 1000.0,
                    1000.0 - 343.0,
                );
            } else {
                for side in [Thicken::Out(mm(WALL)), Thicken::In(mm(WALL))] {
                    let made = with_cx(|cx| thicken(&body, side, Join::Extend, cx));
                    assert!(made.is_err(), "{name}, {how}, {side:?}");
                }
            }
        }
    }
}
