// Written for solidcorex. Apache-2.0.
//! PF9846 (#640): strips between two walls that lean a hair. Which pairs of kept pieces are one
//! place where a witness is missing, what record covers a strip's lump, and the work of the
//! walks, charged before it is done.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::nurbs_twin_of;
use scx_brep::op::{Cx, Done, NoTrace, Removal, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::made::{Span, extrude};

use super::run;
use super::whole::volume;
use crate::build::{Place, Told, kept_apart, pinched, third_walls};
use crate::cells::{Labels, Rule};
use crate::classify::{Class, Classes, FlatGap, Reading, Strips, classify, flat_gap, strips};
use crate::faceface::{FaceFace, face_face};
use crate::geom::{Operands, Side};
use crate::imprint::{Dangling, Imprint, imprint};
use crate::plane_strip::{Between, plane_strip_class, stands_apart};
use crate::removed::contrary_parts;
use crate::{BooleanError, BooleanOp, NoItems, boolean};

/// The section `points` (x, then z), extruded over `y`.
pub(crate) fn prism(points: &[[f64; 2]], y: [f64; 2]) -> Brep {
    let doc = Document::default();
    let q = |&[x, z]: &[f64; 2]| Point2::new(x, z);
    let next = points.iter().cycle().skip(1);
    let sides = (points.iter().zip(next))
        .map(|(a, b)| Segment::line(q(a), q(b)))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let span = Span::new(Length::from_mm(-y[1]), Length::from_mm(-y[0]));
    extrude(&region, &f, span, &doc).unwrap().body
}

fn cube() -> Brep {
    prism(
        &[[-10.0, 0.0], [10.0, 0.0], [10.0, 20.0], [-10.0, 20.0]],
        [-10.0, 10.0],
    )
}

/// The block 20.000001 wide on the cube's top, turned 1e-6 into it about the edge x = -10.
fn wide() -> Brep {
    let (s, c) = fmath::sin_cos(1e-6);
    let q = |u: f64, v: f64| [-10.0 + u * c + v * s, 20.0 - u * s + v * c];
    let w = 20.000_001;
    prism(
        &[q(0.0, 0.0), q(w, 0.0), q(w, 20.0), q(0.0, 20.0)],
        [-10.0, 10.0],
    )
}

/// The two bodies met and imprinted.
pub(crate) fn met(ops: Operands<'_>) -> (FaceFace, Imprint) {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut i = run(ops.a, ops.b).unwrap();
    let f = face_face(ops, &mut i, &mut budget, &stop).unwrap();
    let m = imprint(
        ops,
        &i,
        &f,
        Document::default(),
        Proofs::Prove,
        Dangling::Dropped,
        &mut budget,
        &stop,
    )
    .unwrap();
    (f, m)
}

/// The wide block less the cube keeps both walls of the strip beside x = 10, 1e-6 apart: the
/// block's piece out of the cube, the cube's in the block. They bound a film, and are one place.
#[test]
fn two_kept_pieces_of_a_strip_are_one_place() {
    let (a, b) = (wide(), cube());
    let ops = Operands { a: &a, b: &b };
    let (f, m) = met(ops);
    let read = Reading::certified(Proofs::Prove);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let c = classify(ops, &f, &m, read, &mut budget, &stop).unwrap();
    let one_place = |op: BooleanOp| -> Vec<[FaceId; 2]> {
        let settled = kept_apart(ops, &c, &Rule::of(op), Labels::PLAIN).unwrap();
        settled.map_or_else(Vec::new, |s| {
            let new = s.strips.iter().filter(|p| !c.strips.contains(p));
            new.copied().collect()
        })
    };
    let new = one_place(BooleanOp::Subtract);
    let [[pa, pb]] = new.as_slice() else {
        panic!("{new:?} of {:?}", c.apart);
    };
    assert!(matches!(
        (c.class[pa], c.class[pb]),
        (Class::Out(_), Class::In(_))
    ));
    // One of the two alone bounds the union, and the common part.
    for op in [BooleanOp::Union, BooleanOp::Intersect] {
        assert_eq!(one_place(op), Vec::<[FaceId; 2]>::new(), "{op:?}");
    }
}

/// A wall of the body passes between a point and its foot where the two are on its two sides and
/// it is there, and only then: the class of a strip is not told past it.
#[test]
fn a_wall_between_a_point_and_its_foot_is_seen() {
    let doc = Document::default();
    let at = Frame::new(Point3::new(0.0, 0.0, 5.0), Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let drum = scx_testkit::bodies::made::cylinder(&at, mm(4.0), mm(30.0), &doc).unwrap();
    let body = done(&cube(), &drum.body, BooleanOp::Subtract).body;
    let top = body
        .faces()
        .find(|f| f.bounding_box().unwrap().min().z > 19.0)
        .unwrap()
        .id();
    let ops = Operands { a: &body, b: &body };
    let clear = |a: [f64; 3], b: [f64; 3]| {
        let ends = [a, b].map(|[x, y, z]| Point3::new(x, y, z));
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        (Between::new(ops).clear(Side::A, top, ends, &mut budget, &stop)).unwrap()
    };
    // Over the top, and beside either wall on one side of it, however near.
    assert!(clear([7.0, 0.0, 20.0], [7.0, 0.0, 20.0 + 9e-6]));
    assert!(clear([10.0 - 1e-9, 0.0, 18.0], [10.0 - 9e-6, 0.0, 18.0]));
    assert!(clear([4.0 + 2e-5, 0.0, 18.0], [4.0 + 2.9e-5, 0.0, 18.0]));
    // Across the flat wall, and across the drum's.
    assert!(!clear([10.0 - 4e-6, 0.0, 18.0], [10.0 + 4e-6, 0.0, 18.0]));
    assert!(!clear([4.0 - 4e-6, 0.0, 18.0], [4.0 + 4e-6, 0.0, 18.0]));
    // Across the flat wall's plane above the wall.
    assert!(clear([10.0 - 4e-6, 0.0, 21.0], [10.0 + 4e-6, 0.0, 21.0]));
}

/// A run that leaves the body through a wall neither of its ends has its foot on: a pyramid upside down,
/// `max(|x|, |y|) <= z`, under the plane `z + 1.25 y = 2.09375`. The point `(0.5, 0.875, 1)` of that plane is
/// the foot of `(0.5, -0.375, 0)`, and the run between them passes through the wall `x = z` at
/// `(0.5, 0.25, 0.5)`; the ends' feet on that wall are beside it. A run along the same way that stays
/// inside is clear. Every step is paid for before it is taken, and the stop is asked.
#[test]
fn a_run_through_a_wall_beside_its_ends_feet_is_seen() {
    let v = |half: f64| [[0.0, 0.0], [half, half], [-half, half]];
    let along_y = prism(&v(100.0), [-150.0, 150.0]);
    let along_x = {
        let doc = Document::default();
        let q = v(100.0).map(|[y, z]| Point2::new(y, z));
        let sides = (0..3)
            .map(|i| Segment::line(q[i], q[(i + 1) % 3]))
            .collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let f = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        let span = Span::new(Length::from_mm(-150.0), Length::from_mm(150.0));
        extrude(&region, &f, span, &doc).unwrap().body
    };
    let over = {
        let doc = Document::default();
        let at = |y: f64| Point2::new(y, 2.09375 - 1.25 * y);
        let q = [at(-200.0), at(200.0), Point2::new(200.0, 500.0)];
        let sides = (0..3)
            .map(|i| Segment::line(q[i], q[(i + 1) % 3]))
            .collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let f = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        let span = Span::new(Length::from_mm(-200.0), Length::from_mm(200.0));
        extrude(&region, &f, span, &doc).unwrap().body
    };
    let whole = done(&along_y, &along_x, BooleanOp::Intersect).body;
    let body = done(&whole, &over, BooleanOp::Subtract).body;
    assert_eq!(body.faces().count(), 6);
    let foot = Point3::new(0.5, 0.875, 1.0);
    let ops = Operands { a: &body, b: &body };
    let g = (body.faces())
        .find(|f| {
            let n = f
                .surface()
                .normal(Point2::new(0.0, 0.0), [Approach::Above; 2]);
            n.is_some_and(|n| n.y.abs() > 0.75)
        })
        .unwrap();
    let ask = |to: Point3, limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let got = (|| {
            let mut between = Between::new(ops);
            let on = between.foot(Side::A, g, to, &mut budget, stop)?.unwrap();
            assert!((on.point - foot).length() < 1e-12);
            between.clear(Side::A, g.id(), [on.point, to], &mut budget, stop)
        })();
        (got, budget.used())
    };
    let through = Point3::new(0.5, -0.375, 0.0);
    let short = foot + (through - foot) * 0.4;
    for (to, clear) in [(through, false), (short, true)] {
        let (got, work) = ask(to, u64::MAX, &Stop::new());
        assert_eq!(got.unwrap(), clear, "{to:?}");
        for limit in 0..work {
            let (got, did) = ask(to, limit, &Stop::new());
            assert!(matches!(got, Err(BooleanError::Exhausted { .. })));
            assert_eq!(did, limit + 1);
        }
        let stop = Stop::new();
        stop.set();
        let (got, did) = ask(to, u64::MAX, &stop);
        assert!(matches!(got, Err(BooleanError::Cancelled)));
        assert_eq!(did, 0);
    }
}

/// What the corners of one block's top say of another's, the blocks 1 wide with their tops at `tops`, the
/// second's at its two ends over the first's, `y` out.
fn tops_told(tops: [f64; 2], y: f64) -> FlatGap {
    let y = [y, y + 1.0];
    let a = prism(&[[0.0, -5.0], [1.0, -5.0], [1.0, 0.0], [0.0, 0.0]], y);
    let b = prism(
        &[[0.0, -6.0], [1.0, -6.0], [1.0, tops[1]], [0.0, tops[0]]],
        y,
    );
    let top = |b: &Brep| {
        let up = |f: &scx_brep::Face<'_>| f.bounding_box().unwrap().min().z > -1.0;
        let f = b.faces().find(up).unwrap();
        let Surface::Plane(p) = f.surface() else {
            panic!("a top is a plane");
        };
        (f.id(), *p)
    };
    let ((f, own), (_, to)) = (top(&a), top(&b));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    flat_gap(&a.edit(), f, &own, &to, &mut budget, &stop)
        .unwrap()
        .unwrap()
}

/// One end 1e-8 over, 130 m out, the other `under` it: one order to 1e-9 and a crossing at 1e-8. Where the
/// order is one, what stands the other way is told however little it is, and nothing is of a corner both
/// have.
#[test]
fn an_order_is_told_only_past_the_rounding_of_its_place() {
    for (under, one_sided) in [(0.0, true), (1e-10, true), (1e-9, true), (1e-8, false)] {
        let gap = tops_told([1e-8, -under], 130_000.0);
        assert_eq!(gap.one_sided(1e-5), one_sided, "{under:e} {gap:?}");
        assert_eq!(gap.crosses(), under > 0.0, "{under:e} {gap:?}");
        // Not where the part that is not told could be as thick as the resolution.
        assert!(!gap.one_sided(1e-12), "{under:e} {gap:?}");
        let other = gap.contrary();
        assert_eq!(other.is_some(), under > 0.0, "{under:e} {gap:?}");
        assert!((other.unwrap_or(0.0) - under).abs() < 1e-15, "{gap:?}");
    }
}

/// The review's strip (1374L): 3e8 out, where a height read plainly is sure to 4e-6 only, one end 8e-6 over
/// and the other 3e-6 under. One order is proved, and the 3e-6 the other way is not taken for rounding.
#[test]
fn a_part_the_other_way_is_told_however_far_out() {
    for y in [0.0, 130_000.0, 3e8] {
        for tops in [[8e-6, -3e-6], [-3e-6, 8e-6]] {
            let gap = tops_told(tops, y);
            assert!(gap.crosses(), "{y:e} {gap:?}");
            if y == 3e8 {
                assert!(gap.one_sided(1e-5), "{gap:?}");
                let other = gap.contrary().unwrap();
                assert!((other - 3e-6).abs() < 1e-12, "{gap:?}");
            }
        }
        // the end both have is on both, and owes nothing
        let gap = tops_told([8e-6, 0.0], y);
        assert!(gap.one_sided(1e-5) && gap.contrary().is_none(), "{gap:?}");
    }
}

/// The cube and a block sunk 2 mm into its top, its end wall `inside` the cube's at its foot and 4e-6 past
/// it at the cube's top, at its place and 130 m along both walls. The wedge that is proved stays in the
/// union and out of the common part, exact. What stands the other way at the foot goes with a record on the
/// wall that held it, however thin; where the foot is the cube's own there is none.
#[test]
fn a_corner_within_rounding_does_not_cost_the_wedge_beside_it() {
    let past = 4e-6;
    for (y, inside) in [
        (0.0, 0.0),
        (0.0, 1e-13),
        (130_000.0, 0.0),
        (130_000.0, 1e-13),
    ] {
        let sunk = [
            [-5.0, 18.0],
            [10.0 - inside, 18.0],
            [10.0 + 11.0 * past, 40.0],
            [-5.0, 40.0],
        ];
        let along = [y - 10.0, y + 10.0];
        let square = [[-10.0, 0.0], [10.0, 0.0], [10.0, 20.0], [-10.0, 20.0]];
        let (a, b) = (prism(&square, along), prism(&sunk, along));
        let lost = |x: &Brep, z: &Brep, op: BooleanOp| {
            let got = done(x, z, op);
            let hows: Vec<Removal> = got.body.removed().iter().map(|r| r.how).collect();
            let named = got.report.warnings.len();
            (volume(&got.body), hows, named)
        };
        for (x, z) in [(&a, &b), (&b, &a)] {
            // the wedge: 20 mm of a triangle 2 high and 4e-6 wide
            for (op, want, how) in [
                (
                    BooleanOp::Union,
                    14_000.0 + 20.0 * past * 121.0,
                    Removal::Opened,
                ),
                (BooleanOp::Intersect, 600.0, Removal::Closed),
            ] {
                let tag = format!("{y} {inside:e} {op:?}");
                let (got, hows, named) = lost(x, z, op);
                // the volume's own rounding grows with the place
                let sure = if y == 0.0 { 1e-8 } else { 2e-6 };
                assert!((got - want).abs() < sure, "{tag}: {got} for {want}");
                let owed = usize::from(inside > 0.0);
                assert_eq!((hows, named), (vec![how; owed], owed), "{tag}");
            }
        }
        // The cube less the block has neither wall there: only what stands out of the block is lost.
        let (_, hows, named) = lost(&a, &b, BooleanOp::Subtract);
        let owed = usize::from(inside > 0.0);
        assert_eq!(
            (hows, named),
            (vec![Removal::Opened; owed], owed),
            "{y} {inside:e}"
        );
        // The block less the cube loses the proved wedge as well, one record for both.
        let (_, hows, named) = lost(&b, &a, BooleanOp::Subtract);
        assert_eq!(hows, [Removal::Opened], "{y} {inside:e}");
        assert!(named > 0, "{y} {inside:e}");
    }
}

/// The part of a strip that stands the other way is found by its pair alone: beside 100,000 strips of
/// other pairs, and one pair asked 1,000 times, each is a unit of work. The list of strips is not read,
/// which the pair's own entry at its end shows; what settles it is that the pair was made one place.
#[test]
fn a_part_the_other_way_is_asked_by_its_pair() {
    let (a, b) = (
        cube(),
        prism(
            &[
                [-5.0, 18.0],
                [10.0 - 1e-13, 18.0],
                [10.0 + 4.4e-5, 40.0],
                [-5.0, 40.0],
            ],
            [-10.0, 10.0],
        ),
    );
    let ops = Operands { a: &a, b: &b };
    let (f, m) = met(ops);
    let read = Reading::certified(Proofs::Prove);
    let mut c = classify(ops, &f, &m, read, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let one = (c.apart.iter().find(|x| x.contrary.is_some()))
        .unwrap()
        .clone();
    let other = |i: u32| [2 * i, 2 * i + 1].map(|k| FaceId::from_raw(1_000_000 + k));
    c.strips.extend((0..100_000).map(other));
    c.strips.push(one.pieces);
    c.apart = vec![one.clone(); 1_000];
    let ask = |c: &Classes, limit: u64| {
        let mut budget = Budget::new(limit);
        let rule = Rule::of(BooleanOp::Union);
        let (l, stop) = (Labels::PLAIN, Stop::new());
        let got = contrary_parts(ops, &m.draft, c, &rule, l, &mut budget, &stop);
        (got.map(|x| x.len()), budget.used())
    };
    let (got, work) = ask(&c, u64::MAX);
    assert_eq!((got.unwrap(), work), (1_000, 1_000));
    let short = ask(&c, 999);
    assert!(
        matches!(short, (Err(BooleanError::Exhausted { .. }), 1_000)),
        "{short:?}"
    );
    c.crossed.extend((0..100_000).map(other));
    assert_eq!(ask(&c, u64::MAX).0.unwrap(), 1_000);
    c.crossed.insert(one.pieces);
    assert_eq!(ask(&c, u64::MAX).0.unwrap(), 0);
}

/// Each pair of two places that an operation makes one is in the list once, and is marked where a part
/// of it stands the other way; no strip is of both sorts before.
#[test]
fn a_strip_made_one_place_is_marked_where_a_part_stands_the_other_way() {
    let block = |inside: f64| {
        let top = 10.0 + 4.4e-5;
        prism(
            &[
                [-5.0, 18.0],
                [10.0 - inside, 18.0],
                [top, 40.0],
                [-5.0, 40.0],
            ],
            [-10.0, 10.0],
        )
    };
    for inside in [0.0, 1e-13] {
        let (a, b) = (block(inside), cube());
        let ops = Operands { a: &a, b: &b };
        let (f, m) = met(ops);
        let read = Reading::certified(Proofs::Prove);
        let c = classify(ops, &f, &m, read, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(!c.apart.is_empty() && c.apart.iter().all(|x| !c.strips.contains(&x.pieces)));
        let rule = Rule::of(BooleanOp::Subtract);
        let s = kept_apart(ops, &c, &rule, Labels::PLAIN).unwrap().unwrap();
        for x in &c.apart {
            let listed = s.strips.iter().filter(|p| **p == x.pieces).count();
            assert!(listed <= 1);
            let marked = listed == 1 && x.contrary.is_some();
            assert_eq!(s.crossed.contains(&x.pieces), marked, "{inside:e} {x:?}");
        }
        let marked = c.apart.iter().filter(|x| s.crossed.contains(&x.pieces));
        assert_eq!(marked.count(), usize::from(inside > 0.0));
    }
}

/// A run past a wall that is a net of 60 spans each way: its box reads the whole net, and is paid for
/// before it is read, each time. A grant a unit short of the first box ends there, and the stop is asked.
#[test]
fn a_dense_net_is_paid_for_before_its_box() {
    let side = (cube().faces())
        .find(|f| f.bounding_box().unwrap().min().x > 9.0)
        .unwrap()
        .id();
    let body = nurbs_twin_of(&cube(), &[side]).unwrap().body;
    let Surface::Nurbs(net) = body.face(side).unwrap().surface() else {
        panic!("a net")
    };
    let mut fine = net.as_ref().clone();
    for axis in [ParamAxis::U, ParamAxis::V] {
        let (lo, hi) = (fine.knots(axis)[0], *fine.knots(axis).last().unwrap());
        for i in 1..60 {
            let t = lo + (hi - lo) * f64::from(i) / 60.0;
            fine = fine.insert_knot(axis, t, 1).unwrap();
        }
    }
    let mut draft = body.edit();
    draft
        .restate_surface(side, Surface::Nurbs(fine.into()), 0.0)
        .unwrap();
    let body = draft.finish(&Document::default()).unwrap().0;
    let wall = body.face(side).unwrap();
    let box_work = wall.surface().box_work(wall.uv_cover().unwrap()) as u64;
    assert!(box_work > 3600);
    let ask = |x: [f64; 2], limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let ends = x.map(|x| Point3::new(x, 0.1, 10.1));
        let got = stands_apart(wall, ends, 1e-12, &mut budget, stop);
        (got, budget.used())
    };
    for (x, clear) in [
        ([10.0 - 9e-6, 10.0 - 4e-6], true),
        ([10.0 - 4e-6, 10.0 + 4e-6], false),
    ] {
        let (got, work) = ask(x, u64::MAX, &Stop::new());
        assert_eq!(got.unwrap(), clear, "{x:?}");
        // a step and a box for each reading, none left out
        assert_eq!(work % (1 + box_work), u64::from(!clear), "{work}");
        for limit in [0, 1, box_work, work - 1] {
            let (short, did) = ask(x, limit, &Stop::new());
            assert!(matches!(short, Err(BooleanError::Exhausted { .. })));
            // nothing past the first thing the grant does not hold
            assert!(did <= limit + box_work, "{limit} {did}");
        }
    }
    let stop = Stop::new();
    stop.set();
    let (stopped, did) = ask([9.0, 9.1], u64::MAX, &stop);
    assert!(matches!(stopped, Err(BooleanError::Cancelled)));
    assert_eq!(did, 0);
}

/// Two blocks whose tops cross by less than the rounding of where they stand: 1 mm wide and 130 m out,
/// the second's 1e-8 over the first's at one end and 1e-10 under it at the other. The corners tell one
/// order only. Each operation is right to the rounding there.
#[test]
fn tops_that_cross_within_the_rounding_of_their_place() {
    let y = [130_000.0, 130_001.0];
    let a = prism(&[[0.0, -5.0], [1.0, -5.0], [1.0, 0.0], [0.0, 0.0]], y);
    let b = prism(&[[0.0, -6.0], [1.0, -6.0], [1.0, -1e-10], [0.0, 1e-8]], y);
    for (x, z, own) in [(&a, &b, 0.0), (&b, &a, 1.0)] {
        for (op, want) in [
            (BooleanOp::Union, 6.0),
            (BooleanOp::Intersect, 5.0),
            (BooleanOp::Subtract, own),
        ] {
            let body = done(x, z, op).body;
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(found.is_clean(), "{op:?} {:?}", found.list);
            let got = if body.faces().count() == 0 {
                0.0
            } else {
                volume(&body)
            };
            assert!((got - want).abs() < 1e-7, "{op:?}: {got} for {want}");
        }
    }
}

/// The cube and a block sunk 2 mm into its top, their end walls 4e-6 to either side of each other,
/// `n` slots 0.5 mm wide cut through both at the cube's top edge: a strip of 4 + 4n corners, whose rim
/// lies on the block's wall in `n + 1` pieces.
fn slotted(n: u32) -> [Brep; 2] {
    let e = 4e-6;
    let sunk = prism(
        &[
            [-5.0, 18.0],
            [10.0 - e, 18.0],
            [10.0 + 21.0 * e, 40.0],
            [-5.0, 40.0],
        ],
        [-10.0, 10.0],
    );
    [cube(), sunk].map(|mut body| {
        for i in 0..n {
            let y = -9.0 + 18.0 * f64::from(i) / f64::from(n);
            body = slot(&body, [y, y + 0.5]);
        }
        body
    })
}

/// `body` less a slot over `y`, through the cube's end wall x = 10 from z = 19.3 up.
fn slot(body: &Brep, y: [f64; 2]) -> Brep {
    let tool = prism(&[[5.0, 19.3], [25.0, 19.3], [25.0, 45.0], [5.0, 45.0]], y);
    done(body, &tool, BooleanOp::Subtract).body
}

fn done(a: &Brep, b: &Brep, op: BooleanOp) -> Done<NoItems> {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap()
}

/// [`strips`] on a grant of `limit`, with the work it did.
fn walk(
    ops: Operands<'_>,
    (ff, m): (&FaceFace, &Imprint),
    limit: u64,
    stop: &Stop,
) -> (Result<Strips, BooleanError>, u64) {
    let mut owner = BTreeMap::new();
    for (&(side, of), pieces) in &m.pieces {
        owner.extend(pieces.iter().map(|&p| (p, (side, of))));
    }
    let coincident: BTreeSet<_> = (ff.coincident.iter())
        .map(|c| (c.faces[0], c.faces[1]))
        .collect();
    let mut budget = Budget::new(limit);
    let known = (&owner, &BTreeMap::new(), &coincident);
    let mut beside = BTreeMap::new();
    let found = strips(ops, ff, m, known, &mut beside, &mut budget, stop);
    (found, budget.used())
}

/// A strip whose rim lies in many pieces is read once, and each piece is noted as bounding it. The
/// work grows as the rim, and stops at the first unit past the grant and at a stop.
#[test]
fn a_rim_in_many_pieces_is_read_once_and_within_its_grant() {
    let mut works = Vec::new();
    for n in [4, 8, 16] {
        let [a, b] = slotted(n);
        let ops = Operands { a: &a, b: &b };
        let (ff, m) = met(ops);
        let (found, work) = walk(ops, (&ff, &m), u64::MAX, &Stop::new());
        let found = found.unwrap();
        assert_eq!(found.crossed.len(), 1, "{n}: {found:?}");
        assert!(found.bounding.len() > n as usize, "{n}: {found:?}");
        works.push(work);
        if n > 4 {
            continue;
        }
        for limit in 0..work {
            let (short, did) = walk(ops, (&ff, &m), limit, &Stop::new());
            assert!(
                matches!(short, Err(BooleanError::Exhausted { .. })),
                "{limit} of {work}"
            );
            assert_eq!(did, limit + 1);
        }
        let stop = Stop::new();
        stop.set();
        let (stopped, did) = walk(ops, (&ff, &m), u64::MAX, &stop);
        assert!(matches!(stopped, Err(BooleanError::Cancelled)));
        assert_eq!(did, 0);
        // Set by another thread while the walk goes on: one of the walks is cut off by it.
        let stop = Stop::new();
        std::thread::scope(|s| {
            s.spawn(|| stop.set());
            loop {
                match walk(ops, (&ff, &m), u64::MAX, &stop).0 {
                    Ok(_) => {}
                    Err(BooleanError::Cancelled) => break,
                    Err(e) => panic!("{e:?}"),
                }
            }
        });
    }
    // Twice the slots, at most twice the work: reading the outline again at each piece takes four
    // times as much.
    assert!(
        works.windows(2).all(|w| w[1] as f64 <= 2.2 * w[0] as f64),
        "{works:?}"
    );
}

/// Which wall of its block a piece is of: x = -10 or x = 10.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Wall {
    Left,
    Right,
}

/// A cube and a block whose end walls cross beside a notch at x = 10, in a strip 20 mm x 2 mm, by
/// 4e-6 mm each way: joined and cut in both orders, the result names the dropped piece of that wall,
/// and records it opened (closed in the common part) with the strip's own bound, 40 mm2 times the
/// resolution. With the walls at x = -10 crossing too, by 3e-6 in a strip 1 mm high, each wall has its
/// own names and its own record.
#[test]
fn each_wall_s_strip_is_named_with_its_own_record() {
    let right = |z: f64| 10.0 + 4e-6 * (z - 19.0);
    let left = |z: f64| -10.0 - 6e-6 * (z - 19.5);
    let one = prism(
        &[
            [-5.0, 18.0],
            [right(18.0), 18.0],
            [right(40.0), 40.0],
            [-5.0, 40.0],
        ],
        [-10.0, 10.0],
    );
    let two = prism(
        &[
            [left(19.0), 19.0],
            [0.0, 19.0],
            [0.0, 18.0],
            [right(18.0), 18.0],
            [right(40.0), 40.0],
            [left(40.0), 40.0],
        ],
        [-10.0, 10.0],
    );
    let a = slot(&cube(), [-3.0, 3.0]);
    for (b, walls) in [
        (one, vec![(Wall::Right, 40.0)]),
        (two, vec![(Wall::Right, 40.0), (Wall::Left, 20.0)]),
    ] {
        let b = slot(&b, [-3.0, 3.0]);
        for (x, y) in [(&a, &b), (&b, &a)] {
            let ops = Operands { a: x, b: y };
            let (_, m) = met(ops);
            let wall = |piece: FaceId| {
                let (&(side, of), _) = (m.pieces.iter())
                    .find(|(_, pieces)| pieces.contains(&piece))
                    .unwrap();
                let reach = ops.of(side).face(of).unwrap().bounding_box().unwrap();
                let wall = match (reach.min().x > 9.0, reach.max().x < -9.0) {
                    (true, false) => Wall::Right,
                    (false, true) => Wall::Left,
                    _ => panic!("{side:?} {of:?} is no end wall"),
                };
                (wall, side)
            };
            for (op, how) in [
                (BooleanOp::Union, Removal::Opened),
                (BooleanOp::Subtract, Removal::Opened),
                (BooleanOp::Intersect, Removal::Closed),
            ] {
                let got = done(x, y, op);
                let mut named: Vec<(Wall, Side)> = Vec::new();
                for w in &got.report.warnings {
                    assert_eq!(w.kind, WarningKind::FeatureRemoved { how }, "{op:?}");
                    let Entity::Face(f) = w.entity else {
                        panic!("{w:?}");
                    };
                    named.push(wall(f));
                }
                named.sort_unstable();
                // The first operand's wall stands in the union and the common part; a cut has
                // neither there.
                let mut want: Vec<(Wall, Side)> = Vec::new();
                for &(at, _) in &walls {
                    if op == BooleanOp::Subtract {
                        want.push((at, Side::A));
                    }
                    want.push((at, Side::B));
                }
                want.sort_unstable();
                assert_eq!(named, want, "{op:?}");
                let mut records = got.body.removed().to_vec();
                records.sort_by(|r, s| s.area.total_cmp(&r.area));
                assert_eq!(records.len(), walls.len(), "{op:?} {records:?}");
                for (r, &(_, area)) in records.iter().zip(&walls) {
                    assert_eq!((r.how, r.owed), (how, None), "{op:?}");
                    assert!((r.area - area).abs() < 1e-9, "{op:?} {r:?}");
                    let zone = x.resolution().zone().mm();
                    assert!(
                        r.bound >= area * zone * (1.0 - 1e-12)
                            && r.bound <= area * zone * (1.0 + 1e-5),
                        "{op:?} {r:?}"
                    );
                }
            }
        }
    }
}

/// A record covers a strip's lump where it names the dropped piece on the same pair of faces: not at
/// one place of the pair, on another of its pieces, or on another pair.
#[test]
fn only_a_record_of_the_dropped_piece_covers_its_lump() {
    let [f, g, h, goes, other] = [1, 2, 3, 20, 21].map(FaceId::from_raw);
    let said = |pair, place| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let told = Told::read(&[(pair, place)], &[], &mut budget, &stop).unwrap();
        told.covers([f, g], goes, &mut budget, &stop).unwrap()
    };
    assert!(said([f, g], Place::Pieces(vec![other, goes])));
    assert!(!said([f, g], Place::Pieces(vec![other])));
    assert!(!said([f, g], Place::Ball(Point3::ORIGIN, 1e3)));
    assert!(!said([f, h], Place::Pieces(vec![goes])));
}

/// Many strips beside many records: every entry and every question is one unit, a miss too, so the
/// work grows as their number. The warnings come in the order asked, one for a piece and a way it goes.
#[test]
fn many_dropped_pieces_are_asked_and_named_in_one_pass() {
    let pair = [FaceId::from_raw(1), FaceId::from_raw(2)];
    let n = 500_u64;
    let piece = |i: u64| FaceId::from_raw(10 + u32::try_from(i).unwrap());
    let gone = |i: u64, how| Warning {
        entity: Entity::Face(piece(i)),
        kind: WarningKind::FeatureRemoved { how },
    };
    // Two records of pieces 0 to n - 1, and one at a place. Piece 0 is said to be opened already.
    let (low, high): (Vec<_>, Vec<_>) = (0..n).map(piece).partition(|&p| p < piece(n / 2));
    let recorded = [
        (pair, Place::Pieces(low)),
        (pair, Place::Ball(Point3::ORIGIN, 1.0)),
        (pair, Place::Pieces(high)),
    ];
    let run = |limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let mut warnings = vec![gone(0, Removal::Opened)];
        let mut covered = Vec::new();
        let end = (|| {
            let mut told = Told::read(&recorded, &warnings, &mut budget, stop)?;
            // Every piece is covered, and the one asked last is not.
            for i in 0..=n {
                covered.push(told.covers(pair, piece(i), &mut budget, stop)?);
            }
            for i in (0..n).rev().chain([7]) {
                told.say(&mut warnings, piece(i), Removal::Opened, &mut budget, stop)?;
            }
            told.say(&mut warnings, piece(7), Removal::Closed, &mut budget, stop)
        })();
        (end, budget.used(), covered, warnings)
    };
    let (end, work, covered, warnings) = run(u64::MAX, &Stop::new());
    end.unwrap();
    assert_eq!(work, (3 + n + 1) + (n + 1) + (n + 2));
    assert!(covered[..500].iter().all(|c| *c) && !covered[500]);
    let mut want = vec![gone(0, Removal::Opened)];
    want.extend((1..n).rev().map(|i| gone(i, Removal::Opened)));
    want.push(gone(7, Removal::Closed));
    assert_eq!(warnings, want);
    for limit in 0..work {
        let (end, did, _, said) = run(limit, &Stop::new());
        assert!(
            matches!(end, Err(BooleanError::Exhausted { .. })),
            "{limit}"
        );
        assert_eq!(did, limit + 1);
        assert_eq!(said, want[..said.len()], "{limit}");
    }
    let stop = Stop::new();
    stop.set();
    let (end, did, ..) = run(u64::MAX, &stop);
    assert!(matches!(end, Err(BooleanError::Cancelled)));
    assert_eq!(did, 0);
}

/// A block under a roof of `n` ridges along x, its end wall leaning from `x = 10.000025` at z = 12 to 5e-6
/// inside x = 10 at the ridges.
fn ridged(n: u32) -> Brep {
    let mut points = vec![Point2::new(-8.0, 5.0), Point2::new(8.0, 5.0)];
    for i in 0..=2 * n {
        let y = 8.0 - 16.0 * f64::from(i) / f64::from(2 * n);
        points.push(Point2::new(y, if i % 2 == 0 { 19.75 } else { 20.0 }));
    }
    let next = points.iter().cycle().skip(1);
    let sides = (points.iter().zip(next))
        .map(|(a, b)| Segment::line(*a, *b))
        .collect();
    let doc = Document::default();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let f = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(12.0));
    let whole = extrude(&region, &f, span, &doc).unwrap().body;
    let at = |z: f64| 10.0 - 5e-6 + 3e-5 / 8.0 * (20.0 - z);
    let past = [[at(4.0), 4.0], [30.0, 4.0], [30.0, 21.0], [at(21.0), 21.0]];
    done(&whole, &prism(&past, [-9.0, 9.0]), BooleanOp::Subtract).body
}

/// The third walls at a strip's far edges, for one strip whose upper outline is a row of ridges, each of
/// its edges on both walls of a plate 1.1e-5 thick: the outline and the pieces at each edge are paid for
/// before they are read, and a piece once, not again for each other one. So is a fan of pieces at one
/// edge, when it is asked what is kept of it.
#[test]
fn third_walls_are_found_within_their_grant() {
    let mut works = Vec::new();
    for n in [8, 16, 32] {
        let plate = [
            [10.0 - 1.1e-5, 0.0],
            [10.0, 0.0],
            [10.0, 25.0],
            [10.0 - 1.1e-5, 25.0],
        ];
        let (a, b) = (ridged(n), prism(&plate, [-10.0, 10.0]));
        let ops = Operands { a: &a, b: &b };
        let (f, m) = met(ops);
        let read = Reading::certified(Proofs::Prove);
        let c = classify(ops, &f, &m, read, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let ask = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let got = third_walls(ops, &m, &c, &mut budget, stop);
            (got, budget.used())
        };
        let (got, work) = ask(u64::MAX, &Stop::new());
        let walls = got.unwrap();
        let [one] = c.apart.as_slice() else {
            panic!("{:?}", c.apart);
        };
        let corners = m.draft.face(one.pieces[0]).unwrap().uses().count();
        assert!(corners > 2 * n as usize && walls.len() > 4 * n as usize);
        works.push(work);
        if n > 8 {
            continue;
        }
        for limit in 0..work {
            let (short, did) = ask(limit, &Stop::new());
            assert!(matches!(short, Err(BooleanError::Exhausted { .. })));
            assert_eq!(did, limit + 1);
        }
        let stop = Stop::new();
        stop.set();
        let (stopped, did) = ask(u64::MAX, &stop);
        assert!(matches!(stopped, Err(BooleanError::Cancelled)));
        assert_eq!(did, 0);
        // a fan of 500 pieces with 100 third faces among them: 500 and 100, not 500 times 100
        let fan: Vec<FaceId> = (100..600).map(FaceId::from_raw).collect();
        let fan = walls[0].fan(100, &fan);
        let kept = BTreeMap::new();
        for limit in [0, 1, 499, 599, 600] {
            let mut budget = Budget::new(limit);
            let got = pinched(&fan, &kept, &mut budget, &Stop::new());
            if limit < 600 {
                assert!(matches!(got, Err(BooleanError::Exhausted { .. })));
                assert_eq!(budget.used(), limit + 1);
            } else {
                assert!(got.unwrap().is_none());
                assert_eq!(budget.used(), 600);
            }
        }
        let got = pinched(&fan, &kept, &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(BooleanError::Cancelled)));
    }
    assert!(
        works.windows(2).all(|w| w[1] as f64 <= 2.2 * w[0] as f64),
        "{works:?}"
    );
}

/// A strip of more than 160 corners is classified within its grant: its outline is charged corner by
/// corner before its inner point is found, and the stop is asked.
#[test]
fn a_strip_with_a_long_outline_is_classified_within_its_grant() {
    // The other block's wall meets the cube's at its top edge, 9e-6 inside it 2 mm down.
    let leaning = [
        [-5.0, 18.0],
        [10.0 - 9e-6, 18.0],
        [10.0 + 9e-5, 40.0],
        [-5.0, 40.0],
    ];
    let [a, b] = [cube(), prism(&leaning, [-10.0, 10.0])].map(|body| {
        (0..40).fold(body, |body, i| {
            let y = -9.0 + 0.45 * f64::from(i);
            slot(&body, [y, y + 0.2])
        })
    });
    let ops = Operands { a: &a, b: &b };
    let (f, m) = met(ops);
    let read = Reading::certified(Proofs::Prove);
    let c = classify(ops, &f, &m, read, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let pair = (c.apart.iter())
        .max_by_key(|p| m.draft.face(p.pieces[0]).unwrap().uses().count())
        .unwrap();
    let [pa, pb] = pair.pieces;
    let corners = m.draft.face(pa).unwrap().uses().count() as u64;
    assert!(corners > 160, "{corners}");
    let faces = [c.owner[&pa].1, c.owner[&pb].1];
    let farther = matches!(c.class[&pa], Class::Out(_));
    let ask = |limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let got = plane_strip_class(
            &mut Between::new(ops),
            &m,
            (Side::A, pa),
            faces,
            farther,
            &mut budget,
            stop,
        );
        (got, budget.used())
    };
    let (got, work) = ask(u64::MAX, &Stop::new());
    assert_eq!(got.unwrap(), c.class[&pa]);
    assert!(work > corners, "{work}");
    for limit in 0..work {
        let (short, did) = ask(limit, &Stop::new());
        assert!(matches!(short, Err(BooleanError::Exhausted { .. })));
        assert_eq!(did, limit + 1);
    }
    let stop = Stop::new();
    stop.set();
    let (stopped, did) = ask(u64::MAX, &stop);
    assert!(matches!(stopped, Err(BooleanError::Cancelled)));
    assert_eq!(did, 0);
}
