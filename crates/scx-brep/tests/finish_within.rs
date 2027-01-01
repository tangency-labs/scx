// Written for solidcorex. Apache-2.0.
//! `Draft::finish_within` and `Draft::finish_unoriented_within`: the same bodies, changes and causes
//! as without a budget, the same units on every run, and a draft that comes back whole from a budget
//! or a stop that ended them, wherever that was.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_brep::op::{Removal, Removed};
use scx_brep::{
    Brep, Changes, Document, Draft, EdgeId, EdgeShape, EntityKind, FaceId, FaceRecord, Fin,
    FinishCause, LinePiece, LoopRecord, OrientationCause, StructureCause, Unfinished, VertexId,
};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_testkit::bodies::{Kind, bowed_prism, generate};

type Finished = Result<(Brep, Changes), Box<Unfinished>>;
/// A finish within a budget, and the one it must agree with.
type Ways = (
    &'static str,
    fn(Draft, &Document, &mut Budget, &Stop) -> Finished,
    fn(Draft, &Document) -> Finished,
);

const WAYS: [Ways; 2] = [
    ("finish", Draft::finish_within, Draft::finish),
    (
        "finish_unoriented",
        Draft::finish_unoriented_within,
        Draft::finish_unoriented,
    ),
];

fn doc() -> Document {
    Document::default()
}

/// `d` finished within `limit` units, and the units used.
fn within(way: &Ways, d: &Draft, limit: u64) -> (Finished, u64) {
    let mut budget = Budget::new(limit);
    let done = way.1(d.clone(), &doc(), &mut budget, &Stop::new());
    (done, budget.used())
}

/// Both finish to the same body, with the same features left out at the same edges, and the same
/// changes; or are refused with the same cause.
fn same(a: &Finished, b: &Finished, label: &str) {
    match (a, b) {
        (Ok((a, of_a)), Ok((b, of_b))) => {
            assert!(a.same_content(b), "{label}");
            assert_eq!(of_a, of_b, "{label}");
            assert_eq!(a.removed(), b.removed(), "{label}");
            assert_eq!(a.noted(), b.noted(), "{label}");
            for i in 0..a.removed().len() {
                let along = |b: &Brep| b.removed_along(i).collect::<Vec<_>>();
                assert_eq!(a.removed_on(i), b.removed_on(i), "{label}");
                assert_eq!(along(a), along(b), "{label}");
            }
            let made = |b: &Brep| -> Vec<_> {
                let faces = b.faces().map(|f| f.record().made_over.clone());
                faces.collect()
            };
            assert_eq!(made(a), made(b), "{label}");
        }
        (Err(a), Err(b)) => assert_eq!(a.cause, b.cause, "{label}"),
        (a, b) => panic!("{label}: {:?}, {:?}", a.is_ok(), b.is_ok()),
    }
}

/// Both drafts hold the same records, in the same places. Their caches are not compared: a check that
/// was paid for leaves what it found.
fn unchanged(a: &Draft, b: &Draft, label: &str) {
    let faces = |d: &Draft| -> Vec<(FaceId, FaceRecord)> {
        d.faces().map(|f| (f.id(), f.record().clone())).collect()
    };
    let made = |f: &[(FaceId, FaceRecord)]| -> Vec<_> {
        f.iter().map(|(_, r)| r.made_over.clone()).collect()
    };
    let (of_a, of_b) = (faces(a), faces(b));
    assert!(of_a == of_b && made(&of_a) == made(&of_b), "{label}: faces");
    let edges = |d: &Draft| -> Vec<_> {
        d.edges()
            .map(|e| {
                let fins: Vec<Fin> = e.fins().collect();
                (e.id(), e.ends(), e.shape().cloned(), fins)
            })
            .collect()
    };
    assert!(edges(a) == edges(b), "{label}: edges");
    let vertices =
        |d: &Draft| -> Vec<_> { d.vertices().map(|v| (v.id(), v.record().clone())).collect() };
    assert!(vertices(a) == vertices(b), "{label}: vertices");
    let shells =
        |d: &Draft| -> Vec<_> { d.shells().map(|s| (s.id(), s.record().clone())).collect() };
    assert!(shells(a) == shells(b), "{label}: shells");
    let regions =
        |d: &Draft| -> Vec<_> { d.regions().map(|r| (r.id(), r.record().clone())).collect() };
    assert!(regions(a) == regions(b), "{label}: regions");
    assert_eq!(a.removed(), b.removed(), "{label}");
    assert_eq!(a.noted(), b.noted(), "{label}");
}

/// `d` under each of the two: as without a budget, with the units it uses and not with one less; and
/// for each limit of `limits`, out of that many units used, ended with nothing of `d` changed.
fn holds(d: &Draft, limits: impl Fn(u64) -> Vec<u64>, label: &str) {
    for way in &WAYS {
        let label = format!("{label}: {}", way.0);
        let free = way.2(d.clone(), &doc());
        let (done, used) = within(way, d, u64::MAX);
        same(&done, &free, &label);
        assert!(used > 0, "{label}");
        let (done, again) = within(way, d, used);
        same(&done, &free, &label);
        assert_eq!(used, again, "{label}");
        let ended = limits(used).into_iter().chain([used - 1]);
        for limit in ended.filter(|&n| n < used) {
            let e = *within(way, d, limit).0.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{label}: {limit}");
            assert!(matches!(e.cause, FinishCause::Exhausted(_)), "{label}");
            unchanged(&e.draft, d, &format!("{label}: {limit} of {used}"));
            same(&way.2(e.draft, &doc()), &free, &label);
        }
        let stop = Stop::new();
        stop.set();
        let e = way.1(d.clone(), &doc(), &mut Budget::unlimited(), &stop);
        let e = *e.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Cancelled, "{label}");
        assert!(matches!(e.cause, FinishCause::Stopped(_)), "{label}");
        unchanged(&e.draft, d, &label);
        same(&way.2(e.draft, &doc()), &free, &label);
    }
}

/// Every limit there is.
fn every(used: u64) -> Vec<u64> {
    (0..used).collect()
}

/// Some twenty limits, spread over all.
fn spread(used: u64) -> Vec<u64> {
    (0..20).map(|k| used * k / 20).collect()
}

fn body(kind: Kind, size: usize) -> Brep {
    let g = generate(kind, 1, size).unwrap();
    g.draft.finish(&doc()).unwrap().0
}

/// A vertex, an edge and a face written back as they are, and a face's record put into a new one.
fn written(b: &Brep) -> Draft {
    let mut d = b.edit();
    let v: VertexId = d.vertices().next().unwrap().id();
    let e: EdgeId = d.edges().last().unwrap().id();
    let f: FaceId = d.faces().next().unwrap().id();
    let _ = d.vertex_mut(v).unwrap();
    let _ = d.edge_mut(e).unwrap();
    let _ = d.face_mut(f).unwrap();
    d
}

#[test]
fn every_body_comes_back_whole_from_every_limit() {
    for kind in Kind::ALL {
        let new = generate(kind, 1, 1).unwrap().draft;
        holds(&new, every, &format!("{} new", kind.name()));
        let edit = written(&body(kind, 1));
        holds(&edit, every, &format!("{} written", kind.name()));
    }
}

#[test]
fn larger_bodies_come_back_whole() {
    for kind in Kind::ALL {
        let new = generate(kind, 2, 4).unwrap().draft;
        holds(&new, spread, &format!("{} new", kind.name()));
        let b = body(kind, 4);
        holds(&written(&b), spread, &format!("{} written", kind.name()));
        let mut d = b.edit();
        let shift = Affine::translation(Vec3::new(1.0, -2.0, 0.5));
        d.transform(&shift, &doc()).unwrap();
        holds(&d, spread, &format!("{} moved", kind.name()));
    }
}

/// What a finish of `d` comes to, up to where it ends.
fn units(d: &Draft) -> u64 {
    within(&WAYS[0], d, u64::MAX).1
}

/// Loops with no use, for which a draft is refused, and freed slots cost what they take to walk over.
#[test]
fn empty_loops_and_freed_slots_are_paid_for() {
    let new = || generate(Kind::Block, 1, 1).unwrap().draft;
    let with = |loops: usize| {
        let mut d = new();
        let mut rec = d.faces().next().unwrap().record().clone();
        rec.loops = vec![LoopRecord::new(Vec::new()); loops];
        let f = d.add_face(rec).unwrap();
        (d, f)
    };
    let (few, many) = (with(1).0, with(1001).0);
    assert!(units(&many) >= units(&few) + 1000);
    let (d, face) = with(1001);
    let e = *within(&WAYS[0], &d, 1000).0.unwrap_err();
    assert!(matches!(e.cause, FinishCause::Exhausted(_)), "{}", e.cause);
    let e = *within(&WAYS[0], &d, u64::MAX).0.unwrap_err();
    let empty = StructureCause::EmptyLoop { face, lp: 0 };
    assert_eq!(e.cause, FinishCause::Structure(empty));
    for kind in [EntityKind::Shell, EntityKind::Face, EntityKind::Edge] {
        let mut d = new();
        d.skip(kind, 16_000).unwrap();
        assert!(units(&d) >= units(&new()) + 1000, "{kind:?}");
    }
}

/// A body with a contact of a feature left out: what follows the checks reads it, and a limit that
/// ends there leaves the contact where it was.
#[test]
fn a_contact_left_out_stays_with_the_draft() {
    let neck = Removed {
        how: Removal::Collapsed,
        area: 0.3,
        bound: 3.0e-6,
        owed: None,
    };
    let base = body(Kind::Block, 1);
    let e = base.edges().next().unwrap().id();
    let EdgeShape::Curve { curve, interval } = base.edge(e).unwrap().shape() else {
        panic!("{e}: no curve");
    };
    let piece = LinePiece::of(curve, *interval).unwrap();
    let mut d = base.edit();
    d.note_removed_along(neck, piece, [e]);
    holds(&d, every, "noted");
    let b = d.finish(&doc()).unwrap().0;
    assert_eq!(b.removed_along(0).collect::<Vec<_>>(), [e]);
    holds(&written(&b), every, "noted, then written");
}

/// A cause the checks find is the same one, and a limit that ends before it says nothing of it.
#[test]
fn a_cause_is_found_within_a_budget_too() {
    let mut d = body(Kind::Block, 2).edit();
    let f = d.faces().next().unwrap().id();
    d.face_mut(f).unwrap().loops[0].uses.pop();
    let cause = d.clone().finish(&doc()).unwrap_err().cause;
    assert!(matches!(cause, FinishCause::Structure(_)), "{cause:?}");
    holds(&d, every, "a use short");

    let mut d = Draft::new();
    let g = generate(Kind::Block, 1, 1).unwrap().draft;
    let point = g.vertices().next().unwrap().point();
    let vertex = d.add_vertex(scx_brep::VertexRecord::new(point)).unwrap();
    let cause = d.clone().finish(&doc()).unwrap_err().cause;
    let loose = StructureCause::LooseVertex { vertex };
    assert_eq!(cause, FinishCause::Structure(loose));
    holds(&d, every, "a loose vertex");
}

/// An upright prism with every face a spline one: no plane to hold the shell on one side of, and no
/// point of a net inside a face, so its side shows in its volume alone.
fn all_splines() -> Draft {
    let outline = [[1.0, 2.0], [7.0, 1.0], [6.0, 5.0], [3.0, 3.5]];
    let mut d = bowed_prism(&outline, 2.0, (0.25, [0.0, 2.0]), &doc()).unwrap();
    let faces: Vec<FaceId> = d.faces().map(scx_brep::Face::id).collect();
    for id in faces {
        let rec = d.face_mut(id).unwrap();
        if !matches!(rec.surface, Surface::Plane(_)) {
            continue;
        }
        let e = rec.uv_extent().unwrap();
        let (u, v) = ([e.x_min(), e.x_max()], [e.y_min(), e.y_max()]);
        let knots = |[a, b]: [f64; 2]| KnotVector::new(1, vec![a, a, b, b]).unwrap();
        let points = u.iter().flat_map(|&u| v.map(|v| (u, v))).map(|(u, v)| {
            let p = rec.surface.point(Point2::new(u, v));
            [p.x, p.y, p.z]
        });
        let net = Net::new(2, 2, points.collect()).unwrap();
        let net = NurbsSurface::new(knots(u), knots(v), net, None).unwrap();
        rec.surface = Surface::Nurbs(Arc::new(net));
    }
    d
}

/// The last of the checks, which side of each closed shell is outside, by a support plane and by the
/// volume: found, and a body inside out refused, within a budget as without.
#[test]
fn the_side_of_a_shell_is_found_within_a_budget() {
    for (d, label) in [
        (generate(Kind::Block, 1, 2).unwrap().draft, "block"),
        (all_splines(), "all splines"),
    ] {
        assert!(d.clone().finish(&doc()).is_ok(), "{label}");
        let used = |k: usize| within(&WAYS[k], &d, u64::MAX).1;
        let (whole, unoriented) = (used(0), used(1));
        assert!(whole > unoriented, "{label}");
        // every limit that ends in the check of the sides, which comes last but for what follows
        holds(&d, |used| (unoriented.min(used)..used).collect(), label);
        let mut inside_out = d.clone();
        for id in d.faces().map(scx_brep::Face::id) {
            inside_out.face_mut(id).unwrap().sides.reverse();
        }
        let cause = inside_out.clone().finish(&doc()).unwrap_err().cause;
        let FinishCause::Orientation(OrientationCause::Inward { volume, .. }) = cause else {
            panic!("{label}: {cause:?}");
        };
        assert!(volume > 0.0, "{label}: {volume}");
        holds(&inside_out, spread, &format!("{label} inside out"));
    }
}

/// What a finish costs grows as the body does: four times the faces, no more than some five times the
/// units; and it is few for each record stored, where no edge has more than two fins.
#[test]
fn the_units_grow_with_the_body() {
    for kind in Kind::ALL {
        let of = |size: usize| {
            let d = generate(kind, 1, size).unwrap().draft;
            let count = d.faces().count() + d.edges().count() + d.vertices().count();
            let radial = d.edges().any(|e| e.fins().len() > 2);
            (within(&WAYS[0], &d, u64::MAX).1, count as u64, radial)
        };
        let (small, large) = (of(8), of(16));
        let ratio = large.1.div_ceil(small.1);
        println!("{} {small:?} {large:?}", kind.name());
        assert!(large.0 <= small.0 * (ratio + 1), "{}", kind.name());
        if !large.2 {
            assert!(large.0 <= 50 * large.1, "{}", kind.name());
        }
    }
}
