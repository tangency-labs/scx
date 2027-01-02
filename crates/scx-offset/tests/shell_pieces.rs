// Written for solidcorex. Apache-2.0.
//! Shells of bodies in several pieces (row `PF11848`, issue #1741): each piece is hollowed as it
//! would be alone, and what the walls of two pieces both fill is one wall.
//!
//! The volumes of the boxes are counted by hand on the grid of their planes ([`Case::volume`]): a place
//! is wall where it is in a grown box and in no box given (a wall outward), or in a box and not in
//! its hollow (inward).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Mutex;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{
    Cx, Event, NoTrace, NotHonoured, Proofs, Scratch, Settings, Trace, Warning, WarningKind,
};
use scx_brep::{Brep, Changes, Document, Entity, FaceId, Origin};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, shell};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn frame(at: [f64; 3]) -> Frame {
    Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap()
}

fn vol(b: &Brep) -> f64 {
    let (accuracy, budget) = (RelAccuracy::new(1e-10).unwrap(), &mut Budget::unlimited());
    volume(b, accuracy, &mut Scratch::new(), budget, &Stop::new())
        .unwrap()
        .value
}

/// A box from its lowest corner to its highest.
#[derive(Clone, Copy, Debug)]
struct Cell([f64; 3], [f64; 3]);

/// A side of a box: the axis it is square to, and whether it is the upper one.
type Side = (usize, bool);
const TOP: Side = (2, true);
const EAST: Side = (0, true);
const WEST: Side = (0, false);

impl Cell {
    fn body(self) -> Brep {
        let size = [0, 1, 2].map(|i| mm(self.1[i] - self.0[i]));
        with(Proofs::Prove, |cx| {
            scx_make::block(&frame(self.0), size, cx)
        })
        .unwrap()
        .body
    }

    /// Each side but `open` moved out by `by`.
    fn grown(self, by: f64, open: &[Side]) -> Self {
        let mut c = self;
        for i in 0..3 {
            if !open.contains(&(i, false)) {
                c.0[i] -= by;
            }
            if !open.contains(&(i, true)) {
                c.1[i] += by;
            }
        }
        c
    }

    fn holds(self, p: [f64; 3]) -> bool {
        (0..3).all(|i| self.0[i] < p[i] && p[i] < self.1[i])
    }

    /// The place in `side` a third of the way along it.
    fn on(self, side: Side) -> Point3 {
        let mut p = [0, 1, 2].map(|i| self.0[i] + (self.1[i] - self.0[i]) / 3.0);
        p[side.0] = if side.1 { self.1 } else { self.0 }[side.0];
        Point3::new(p[0], p[1], p[2])
    }
}

/// The volume of what is in one of `add` and in none of `less`.
fn count(add: &[Cell], less: &[Cell]) -> f64 {
    let cuts = [0, 1, 2].map(|i| {
        let of = |c: &Cell| [c.0[i], c.1[i]];
        let mut at: Vec<f64> = add.iter().chain(less).flat_map(of).collect();
        at.sort_by(f64::total_cmp);
        at
    });
    let mut sum = 0.0;
    for x in cuts[0].windows(2) {
        for y in cuts[1].windows(2) {
            for z in cuts[2].windows(2) {
                let mid = [x, y, z].map(|w| f64::midpoint(w[0], w[1]));
                let within = |list: &[Cell]| list.iter().any(|c| c.holds(mid));
                if within(add) && !within(less) {
                    sum += (x[1] - x[0]) * (y[1] - y[0]) * (z[1] - z[0]);
                }
            }
        }
    }
    sum
}

/// Boxes apart from each other, each with its open sides, and the wall: above zero outward.
#[derive(Clone)]
struct Case {
    boxes: Vec<(Cell, Vec<Side>)>,
    wall: f64,
}

impl Case {
    fn of(boxes: &[(Cell, &[Side])], wall: f64) -> Self {
        let boxes = boxes.iter().map(|&(c, s)| (c, s.to_vec())).collect();
        Self { boxes, wall }
    }

    fn volume(&self) -> f64 {
        let given: Vec<Cell> = self.boxes.iter().map(|b| b.0).collect();
        let moved = self.boxes.iter().map(|(c, open)| c.grown(self.wall, open));
        if self.wall > 0.0 {
            return count(&moved.collect::<Vec<_>>(), &given);
        }
        // a box thinner than its walls has no hollow
        let hollows: Vec<Cell> = moved.filter(|m| (0..3).all(|i| m.0[i] < m.1[i])).collect();
        count(&given, &hollows)
    }

    fn body(&self) -> Brep {
        let parts = self.boxes.iter().map(|b| b.0.body());
        parts.reduce(|a, b| union(&a, &b)).unwrap()
    }

    /// The faces of `body` that are the open sides.
    fn open(&self, body: &Brep) -> Vec<FaceId> {
        let sides = self.boxes.iter();
        sides
            .flat_map(|(c, open)| open.iter().map(|&s| face_at(body, c.on(s))))
            .collect()
    }
}

fn union(a: &Brep, b: &Brep) -> Brep {
    with(Proofs::Prove, |cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

fn minus(a: &Brep, b: &Brep) -> Brep {
    with(Proofs::Prove, |cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The flat face of `b` with the place `p` in the box of its corners, which all lie in one plane with `p`.
fn face_at(b: &Brep, p: Point3) -> FaceId {
    let of = |p: Point3| [p.x, p.y, p.z];
    let found = b.faces().filter(|f| {
        let all: Vec<[f64; 3]> = (f.uses())
            .flat_map(|u| [0.0, 0.25, 0.5, 0.75].map(|s| along(u.edge(), s)))
            .map(of)
            .collect();
        let span = |i: usize| {
            let at = all.iter().map(|q| q[i]);
            (
                at.clone().fold(f64::INFINITY, f64::min),
                at.fold(f64::NEG_INFINITY, f64::max),
            )
        };
        let flat = (0..3).any(|i| {
            let (lo, hi) = span(i);
            hi - lo < 1e-6 && (of(p)[i] - lo).abs() < 1e-6
        });
        flat && (0..3).all(|i| {
            let (lo, hi) = span(i);
            lo - 1e-6 <= of(p)[i] && of(p)[i] <= hi + 1e-6
        })
    });
    let ids: Vec<FaceId> = found.map(scx_brep::Face::id).collect();
    assert_eq!(ids.len(), 1, "faces at {p:?}");
    ids[0]
}

/// The place a part `s` of the way along `e`.
fn along(e: scx_brep::Edge<'_>, s: f64) -> Point3 {
    match e.shape() {
        scx_brep::EdgeShape::Curve { curve, interval } => {
            curve.point(interval.min() + s * (interval.max() - interval.min()))
        }
        scx_brep::EdgeShape::Collapsed => e.start().point(),
    }
}

/// The same body with every face a spline face.
fn nets(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}

struct Made {
    body: Brep,
    changes: Changes,
    warnings: Vec<Warning>,
    work: u64,
}

fn shelled(b: &Brep, open: &[FaceId], wall: f64, proofs: Proofs) -> Result<Made, OffsetError> {
    with(proofs, |cx| shell(b, open, mm(wall), Join::Extend, cx)).map(|d| Made {
        body: d.body,
        changes: d.changes,
        warnings: d.report.warnings,
        work: d.report.work,
    })
}

/// The shell in both modes, of the body and of its spline copy: each of volume `want`, a solid and
/// clean under the full check. Gives the plain body's under `Prove`.
fn holds(what: &str, b: &Brep, open: &[FaceId], wall: f64, want: f64) -> Made {
    let mut first = None;
    for (copy, body) in [("plain", b.clone()), ("spline", nets(b))] {
        for proofs in MODES {
            let what = format!("{what}, wall {wall}, {copy}, {proofs:?}");
            let made =
                shelled(&body, open, wall, proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let got = vol(&made.body);
            assert!((got - want).abs() < 1e-7 * want, "{what}: {got} for {want}");
            let full = with(proofs, |cx| {
                scx_check::check(&made.body, cx, Scope::Full).unwrap()
            });
            assert!(
                full.is_clean() && full.class == Class::Solid,
                "{what}: {full:?}"
            );
            first.get_or_insert(made);
        }
    }
    first.unwrap()
}

fn case_holds(what: &str, case: &Case) -> (Brep, Vec<FaceId>, Made) {
    let body = case.body();
    let open = case.open(&body);
    let made = holds(what, &body, &open, case.wall, case.volume());
    (body, open, made)
}

const A: Cell = Cell([0.0; 3], [20.0; 3]);

/// A box of 20 that stands `gap` past [`A`].
fn beside(gap: f64) -> Cell {
    Cell([20.0 + gap, 0.0, 0.0], [40.0 + gap, 20.0, 20.0])
}

/// Two boxes 10 apart: inward each is 8000 less its hollow, 16 x 16 x 18 under an open top and 16^3
/// closed; outward 24 x 24 x 22 or 24^3 less the 8000.
#[test]
fn two_boxes_apart() {
    let rows: [([&[Side]; 2], f64, f64); 4] = [
        ([&[TOP][..], &[TOP][..]], 6784.0, 9344.0),
        ([&[TOP], &[]], 7296.0, 10_496.0),
        ([&[], &[TOP]], 7296.0, 10_496.0),
        ([&[], &[]], 7808.0, 11_648.0),
    ];
    for (open, inward, outward) in rows {
        for (wall, want) in [(-2.0, inward), (2.0, outward)] {
            let case = Case::of(&[(A, open[0]), (beside(10.0), open[1])], wall);
            assert!((case.volume() - want).abs() < 1e-9);
            let (_, _, made) = case_holds("two boxes", &case);
            assert!(made.warnings.is_empty(), "{:?}", made.warnings);
            assert_eq!(made.body.lumps().count(), 2);
        }
    }
}

/// Walls of 2 outward of boxes nearer than 4, level or not: what both fill is one wall, and the other box stays hollow
/// where a wall reaches into it. At 0.5 and 1.5 a wall reaches into the box beside it, at 2 it ends at its side.
#[test]
fn walls_outward_that_meet_are_one() {
    for gap in [0.5, 1.5, 2.0, 3.0, 4.0, 4.5] {
        let low = Cell([20.0 + gap, 0.0, 0.0], [40.0 + gap, 12.0, 15.0]);
        for other in [beside(gap), low] {
            for open in [[&[TOP][..], &[TOP][..]], [&[TOP], &[]], [&[], &[]]] {
                let case = Case::of(&[(A, open[0]), (other, open[1])], 2.0);
                case_holds(&format!("gap {gap}, {other:?}, {open:?}"), &case);
                let turned = Case::of(&[(other, open[1]), (A, open[0])], 2.0);
                case_holds(&format!("gap {gap}, the other first"), &turned);
            }
        }
    }
}

/// The side that looks at the box beside it is picked, and that box's wall covers all of it: the pick can't open, so it
/// gets its wall and is named. With both sides picked the two hollows are one way through, and nothing is covered.
#[test]
fn a_pick_the_other_wall_covers_is_named() {
    for gap in [0.5, 1.5, 2.0] {
        let case = Case::of(&[(A, &[EAST]), (beside(gap), &[])], 2.0);
        let body = case.body();
        let open = case.open(&body);
        let want = Case::of(&[(A, &[]), (beside(gap), &[])], 2.0).volume();
        for b in [body.clone(), nets(&body)] {
            for proofs in MODES {
                let made = shelled(&b, &open, 2.0, proofs).unwrap();
                assert!((vol(&made.body) - want).abs() < 1e-7 * want, "{gap}");
                let named = Warning {
                    entity: Entity::Face(open[0]),
                    kind: WarningKind::PickNotHonoured {
                        why: NotHonoured::ShellSealed,
                    },
                };
                assert!(
                    made.warnings.contains(&named),
                    "{gap}, {proofs:?}: {:?}",
                    made.warnings
                );
            }
        }
        let both = Case::of(&[(A, &[EAST]), (beside(gap), &[WEST])], 2.0);
        let (_, _, made) = case_holds("both sides", &both);
        assert!(made.warnings.is_empty(), "{:?}", made.warnings);
    }
}

/// A plate beside the box with no room for its walls stays solid, and is named: by its pick, or with none
/// by its region. At 4 thick, closed, its walls just meet; at 4.1 it has a hollow.
#[test]
fn a_piece_without_room_stays_solid() {
    for (high, open, solid) in [
        (1.5, &[TOP][..], true),
        (2.0, &[TOP], true),
        (3.0, &[TOP], false),
        (3.0, &[WEST], true),
        (3.0, &[], true),
        (4.0, &[], true),
        (4.1, &[], false),
    ] {
        let plate = Cell([30.0, 0.0, 0.0], [50.0, 20.0, high]);
        let case = Case::of(&[(A, &[TOP]), (plate, open)], -2.0);
        let (_, picks, made) = case_holds(&format!("plate {high}, {open:?}"), &case);
        let named = |w: &Warning| match w.kind {
            WarningKind::PickNotHonoured {
                why: NotHonoured::ShellWallsMeet,
            } => w.entity == Entity::Face(picks[1]),
            WarningKind::CavityGone => open.is_empty(),
            _ => false,
        };
        let said = &made.warnings;
        assert_eq!(said.len(), usize::from(solid), "{high}, {open:?}: {said:?}");
        assert!(said.iter().all(named), "{high}, {open:?}: {said:?}");
    }
}

/// A pin too thin for its walls, its cylinder in place of flat sides: it stays solid too, upright and on its side.
#[test]
fn a_thin_pin_beside_a_box_stays_solid() {
    for z in [Vec3::Z, Vec3::new(0.0, 1.0, 0.0)] {
        let at = Frame::new(Point3::new(30.0, 2.0, 3.0), z, Vec3::X).unwrap();
        let pin = with(Proofs::Prove, |cx| {
            scx_make::cylinder(&at, mm(1.5), mm(14.0), cx)
        })
        .unwrap()
        .body;
        let body = union(&A.body(), &pin);
        let open = face_at(&body, A.on(TOP));
        let want = 8000.0 - 16.0 * 16.0 * 18.0 + PI * 2.25 * 14.0;
        let made = holds("thin pin", &body, &[open], -2.0, want);
        assert_eq!(made.warnings.len(), 1, "{:?}", made.warnings);
        assert_eq!(made.warnings[0].kind, WarningKind::CavityGone);
    }
}

/// A box and a round post of radius 10 and height 14, its seam in three places: inward the post is hollow to radius 8,
/// outward it grows to 12.
#[test]
fn a_box_and_a_post() {
    for [x, y] in [[1.0, 0.0], [0.8178, 0.5755], [-0.8, 0.6]] {
        let x = Vec3::new(x, y, 0.0);
        let at = Frame::new(Point3::new(50.0, 10.0, 0.0), Vec3::Z, x).unwrap();
        let post = with(Proofs::Prove, |cx| {
            scx_make::cylinder(&at, mm(10.0), mm(14.0), cx)
        })
        .unwrap()
        .body;
        let body = union(&A.body(), &post);
        let top = face_at(&body, A.on(TOP));
        let lid = face_at(&body, Point3::new(51.0, 11.0, 14.0));
        for (open, closed) in [
            (&[top, lid][..], false),
            (&[lid, top], false),
            (&[top], true),
        ] {
            let end = if closed { 2.0 } else { 0.0 };
            let inward = 8000.0 - 16.0 * 16.0 * 18.0 + PI * (1400.0 - 64.0 * (12.0 - end));
            holds("post", &body, open, -2.0, inward);
            let outward = 24.0 * 24.0 * 22.0 - 8000.0 + PI * (144.0 * (16.0 + end) - 1400.0);
            holds("post", &body, open, 2.0, outward);
        }
    }
}

/// A block cut in two by a slot, each half open at the top.
#[test]
fn a_block_cut_in_two_by_a_slot() {
    let whole = Cell([0.0; 3], [60.0, 20.0, 20.0]).body();
    let body = minus(&whole, &Cell([25.0, -1.0, -1.0], [35.0, 21.0, 21.0]).body());
    let halves = [
        (Cell([0.0; 3], [25.0, 20.0, 20.0]), &[TOP][..]),
        (Cell([35.0, 0.0, 0.0], [60.0, 20.0, 20.0]), &[TOP][..]),
    ];
    for wall in [-2.0, 2.0] {
        let case = Case::of(&halves, wall);
        holds("slot", &body, &case.open(&body), wall, case.volume());
    }
}

/// A box of 10 in the hollow of a block, inward: the block's own walls, the skin about its hollow, and the
/// inner box's walls.
#[test]
fn a_piece_in_the_hollow_of_another() {
    let (outer, hollow) = (Cell([0.0; 3], [40.0; 3]), Cell([8.0; 3], [32.0; 3]));
    let inner = Cell([15.0; 3], [25.0; 3]);
    let body = union(&minus(&outer.body(), &hollow.body()), &inner.body());
    for wall in [2.0, 3.0] {
        for (out, own) in [
            (&[][..], &[][..]),
            (&[TOP], &[]),
            (&[], &[TOP]),
            (&[TOP], &[TOP]),
        ] {
            let walls = |c: Cell, open| count(&[c], &[c.grown(-wall, open)]);
            let skin = count(&[hollow.grown(wall, &[])], &[hollow]);
            let want = walls(outer, out) + skin + walls(inner, own);
            let mut open: Vec<FaceId> = out.iter().map(|&s| face_at(&body, outer.on(s))).collect();
            open.extend(own.iter().map(|&s| face_at(&body, inner.on(s))));
            holds(
                &format!("nested {out:?} {own:?}"),
                &body,
                &open,
                -wall,
                want,
            );
        }
    }
}

/// Every face of the shell comes from a face of the body: it is a piece of it, in its plane, or its offset, 2 from that
/// plane. Every face of the body is named, the second box's as the first's.
#[test]
fn each_wall_comes_from_its_face() {
    for (gap, wall, count) in [
        (10.0, -2.0, 2_u32),
        (10.0, 2.0, 2),
        (1.5, 2.0, 2),
        (1.5, 2.0, 4),
    ] {
        let boxes: Vec<(Cell, &[Side])> = (0..count)
            .map(|i| {
                let x = f64::from(i) * (20.0 + gap);
                (Cell([x, 0.0, 0.0], [x + 20.0, 20.0, 20.0]), &[TOP][..])
            })
            .collect();
        let case = Case::of(&boxes, wall);
        let body = case.body();
        let made = shelled(&body, &case.open(&body), wall, Proofs::Prove).unwrap();
        let mut named = std::collections::BTreeSet::new();
        for f in made.body.faces() {
            let faces = &made.changes.faces;
            let mut from: Vec<Origin> = faces.origins(f.id()).map_or_else(
                || vec![Origin::Face(f.id())],
                |o| o.iter().copied().collect(),
            );
            // what a face took in when two walls in one plane became one
            for m in faces.merged.iter().filter(|m| m.survivor == f.id()) {
                from.extend(m.absorbed.iter().map(|&a| Origin::Face(a)));
                from.extend(&m.taken);
            }
            assert!(!from.is_empty());
            for o in from {
                let (of, by) = match o {
                    Origin::Face(x) => (x, 0.0),
                    Origin::Offset(Entity::Face(x)) => (x, 2.0),
                    o => panic!("gap {gap}, wall {wall}: {:?} from {o:?}", f.id()),
                };
                let scx_surface::Surface::Plane(p) = body.face(of).unwrap().surface() else {
                    panic!("no plane");
                };
                let at = f.uses().next().unwrap().start().point();
                let off = (at - p.frame().origin()).dot(p.frame().z().into()).abs();
                assert!((off - by).abs() < 1e-9, "{:?} from {o:?}: {off}", f.id());
                named.insert(of);
            }
        }
        assert_eq!(
            named.len(),
            body.faces().len(),
            "gap {gap}, wall {wall}, {count}"
        );
    }
}

/// A shell on exactly the work it tells builds, on one unit less it runs out, and a stop set before ends it.
#[test]
fn the_work_of_all_pieces_is_one_grant() {
    for (gap, wall) in [(10.0, -2.0), (1.5, 2.0)] {
        let case = Case::of(&[(A, &[TOP]), (beside(gap), &[TOP])], wall);
        let body = case.body();
        let open = case.open(&body);
        let on = |grant: u64, stop: &Stop| {
            let (doc, mut scratch) = (Document::default(), Scratch::new());
            let settings = Settings::new().with_budget(grant);
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            shell(&body, &open, mm(wall), Join::Extend, &mut cx)
                .map(|d| vol(&d.body))
                .map_err(|e| e.kind())
        };
        let work = shelled(&body, &open, wall, Proofs::Prove).unwrap().work;
        let (go, halt) = (Stop::new(), Stop::new());
        halt.set();
        let full = on(work, &go).unwrap();
        assert!((full - case.volume()).abs() < 1e-6, "{full}");
        for short in [0, 1, work / 4, work / 2, work - 1] {
            assert_eq!(
                on(short, &go),
                Err(ErrorKind::Exhausted),
                "{short} of {work}"
            );
        }
        assert_eq!(on(work, &halt), Err(ErrorKind::Cancelled));
    }
}

/// Four times as many boxes take well under sixteen times the work.
#[test]
fn a_row_of_boxes() {
    let work = [8_u32, 32].map(|n| {
        let row: Vec<(Cell, &[Side])> = (0..n)
            .map(|i| {
                let x = f64::from(i) * 25.0;
                (Cell([x, 0.0, 0.0], [x + 20.0, 20.0, 20.0]), &[TOP][..])
            })
            .collect();
        let case = Case::of(&row, -2.0);
        let body = case.body();
        let made = shelled(&body, &case.open(&body), -2.0, Proofs::Prove).unwrap();
        let want = 3392.0 * f64::from(n);
        assert!((vol(&made.body) - want).abs() < 1e-7 * want);
        made.work
    });
    assert!(work[1] < 10 * work[0], "{work:?}");
}

/// Two boxes that touch along an upright edge, or at a corner: each is hollowed as if the other were not there, and
/// they touch as before. Outward the walls run into one another about the place. A touch at a corner is named, and is
/// in the full check of the body given as well.
#[test]
fn pieces_that_touch_along_an_edge() {
    let edge = Cell([20.0, 20.0, 0.0], [40.0, 40.0, 20.0]);
    let corner = Cell([20.0; 3], [40.0; 3]);
    for wall in [-2.0, 2.0] {
        for open in [[&[TOP][..], &[TOP][..]], [&[WEST], &[]], [&[], &[]]] {
            case_holds("edge", &Case::of(&[(A, open[0]), (edge, open[1])], wall));
            let case = Case::of(&[(A, open[0]), (corner, open[1])], wall);
            let body = case.body();
            for proofs in MODES {
                let made = shelled(&body, &case.open(&body), wall, proofs).unwrap();
                let want = case.volume();
                assert!(
                    (vol(&made.body) - want).abs() < 1e-7 * want,
                    "corner {wall}"
                );
                let pinched = |w: &Warning| matches!(w.kind, WarningKind::Pinched { .. });
                assert!(made.warnings.iter().any(pinched), "{:?}", made.warnings);
            }
        }
    }
}

/// Outward with [`Join::Round`] each of two closed boxes gets its own rounded wall: 2 on its six sides, quarter tubes on
/// its twelve edges and the eighths of a ball at its corners. Inward a box has nothing to round.
#[test]
fn round_walls_of_two_boxes() {
    let case = Case::of(&[(A, &[]), (beside(10.0), &[])], 2.0);
    let body = case.body();
    let outward = 2.0 * (6.0 * 400.0 * 2.0 + 12.0 * 20.0 * PI + 4.0 / 3.0 * PI * 8.0);
    for (wall, want) in [(2.0, outward), (-2.0, 2.0 * (8000.0 - 4096.0))] {
        for proofs in MODES {
            let made = with(proofs, |cx| shell(&body, &[], mm(wall), Join::Round, cx));
            let made = made.unwrap_or_else(|e| panic!("wall {wall}, {proofs:?}: {e:?}"));
            let got = vol(&made.body);
            assert!((got - want).abs() < 1e-6 * want, "{got} for {want}");
        }
    }
}

/// Sets its stop when it has been told of `at` events, and keeps the names of the phases.
struct StopAt {
    at: usize,
    seen: Mutex<Vec<&'static str>>,
    stop: Stop,
}

impl Trace for StopAt {
    fn event(&self, e: Event) {
        if let Event::Phase(name) = e {
            let mut seen = self.seen.lock().unwrap();
            seen.push(name);
            if seen.len() == self.at {
                self.stop.set();
            }
        }
    }
}

/// A stop set on the way ends the shell as a stop: before each piece, before the two are put together and, outward,
/// before each is taken out of the walls.
#[test]
fn a_stop_on_the_way_ends_it() {
    for (gap, wall, steps) in [(10.0, -2.0, [2, 1, 0]), (1.5, 2.0, [2, 1, 2])] {
        let case = Case::of(&[(A, &[TOP]), (beside(gap), &[TOP])], wall);
        let body = case.body();
        let open = case.open(&body);
        let run = |at: usize| {
            let (doc, settings, mut scratch) =
                (Document::default(), Settings::new(), Scratch::new());
            let sink = StopAt {
                at,
                seen: Mutex::new(Vec::new()),
                stop: Stop::new(),
            };
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &sink.stop, &sink);
            let made = shell(&body, &open, mm(wall), Join::Extend, &mut cx);
            (
                made.map(|_| ()).map_err(|e| e.kind()),
                sink.seen.into_inner().unwrap(),
            )
        };
        let (made, told) = run(usize::MAX);
        assert_eq!(made, Ok(()));
        let names = ["piece", "joined", "taken out"].map(|n| format!("shell of pieces: {n}"));
        let of = names.map(|n| told.iter().filter(|t| **t == n).count());
        assert_eq!(of, steps, "{told:?}");
        for at in 1..=told.len() {
            let (made, heard) = run(at);
            assert_eq!(made, Err(ErrorKind::Cancelled), "{at} of {told:?}");
            assert_eq!(heard, told[..at], "nothing is begun after the stop");
        }
    }
}
