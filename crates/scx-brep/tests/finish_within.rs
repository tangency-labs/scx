// Written for solidcorex. Apache-2.0.
//! `Draft::finish_within` and `Draft::finish_unoriented_within`: the same bodies, changes and causes
//! as without a budget, the same units on every run, and a draft that comes back whole from a budget
//! or a stop that ended them, wherever that was.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_brep::op::{Removal, Removed};
use scx_brep::{
    Brep, Changes, Document, Draft, EdgeId, EdgeShape, EntityKind, FaceId, FaceRecord, Fin,
    FinishCause, LinePiece, LoopRecord, OrientationCause, RegionId, ShellRecord, StructureCause,
    Unfinished, UseGeom, VertexId,
};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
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

/// What is asked before anything is paid for: the stop first, then an edge without its curve, then the
/// outside region; of a new draft and of an edit, by both ways.
#[test]
fn a_stop_comes_before_what_is_told_for_nothing() {
    let base = body(Kind::Block, 1);
    let pend = |mut d: Draft| {
        let point = base.vertices().next().unwrap().point();
        let v = d.add_vertex(scx_brep::VertexRecord::new(point)).unwrap();
        (d.add_edge_pending([v, v]).unwrap(), d)
    };
    let solid = |mut d: Draft| {
        d.region_mut(RegionId::OUTSIDE).unwrap().solid = true;
        d
    };
    let outside = FinishCause::Structure(StructureCause::Outside);
    for of in [Draft::new, || body(Kind::Block, 1).edit()] {
        let (edge, pending) = pend(of());
        let missing = FinishCause::MissingCurve { edge };
        let cases = [
            (pending.clone(), Some(missing.clone())),
            (solid(of()), Some(outside.clone())),
            (solid(pending), Some(missing)),
            (of(), None),
        ];
        for (n, (d, told)) in cases.iter().enumerate() {
            for way in &WAYS {
                let label = format!("{n} {}", way.0);
                let (done, used) = within(way, d, 0);
                let cause = done.unwrap_err().cause;
                match told {
                    Some(told) => assert_eq!((cause, used), (told.clone(), 0), "{label}"),
                    None => assert!(matches!(cause, FinishCause::Exhausted(_)), "{label}"),
                }
                let stop = Stop::new();
                stop.set();
                for limit in [0, u64::MAX] {
                    let mut budget = Budget::new(limit);
                    let done = way.1(d.clone(), &doc(), &mut budget, &stop);
                    let cause = done.unwrap_err().cause;
                    assert!(
                        matches!(cause, FinishCause::Stopped(_)),
                        "{label}: {cause:?}"
                    );
                    assert_eq!(budget.used(), 0, "{label}");
                }
            }
        }
    }
}

/// Vertices that stand alone, each in a shell of its own, all merged into the first: the units grow
/// with their number, not with its square.
#[test]
fn many_merges_into_one_are_paid_for_once_each() {
    let merged = |n: usize| {
        let mut d = Draft::new();
        let all: Vec<_> = (0..=n)
            .map(|i| {
                let at = scx_num::vector3d::Point3::new(i as f64, 0.0, 0.0);
                let v = d.add_vertex(scx_brep::VertexRecord::new(at)).unwrap();
                let mut shell = ShellRecord::new(RegionId::OUTSIDE);
                shell.lone_vertices.push(v);
                (v, d.add_shell(shell).unwrap())
            })
            .collect();
        let mut d = d.finish(&doc()).unwrap().0.edit();
        for &(v, shell) in &all[1..] {
            d.remove_shell(shell).unwrap();
            d.merge_vertex(v, all[0].0).unwrap();
        }
        units(&d)
    };
    let (few, many) = (merged(512), merged(2048));
    assert!(many <= 4 * few + 64, "{few} {many}");
}

/// The units of a whole `finish_within` of `d`, which one unit less does not finish.
fn units(d: &Draft) -> u64 {
    let (done, used) = within(&WAYS[0], d, u64::MAX);
    let free = d.clone().finish(&doc());
    same(&done, &free, "whole");
    let e = within(&WAYS[0], d, used - 1).0.unwrap_err();
    assert!(
        matches!(e.cause, FinishCause::Exhausted(_)),
        "{:?}",
        e.cause
    );
    used
}

/// What an earlier finish left in the records' caches changes no count: a body finished for the first
/// time takes the units it takes again.
#[test]
fn a_second_finish_takes_as_many_units() {
    for kind in Kind::ALL {
        let new = || generate(kind, 1, 3).unwrap().draft;
        let edit = || written(&body(kind, 3));
        for d in [new(), edit()] {
            let [cold, warm] = [0, 1].map(|_| within(&WAYS[0], &d, u64::MAX).1);
            assert_eq!(cold, warm, "{}", kind.name());
            // Nor does what anybody read of a face before.
            for f in d.faces() {
                let _read = f.record().is_bounded_region();
            }
            let read = within(&WAYS[0], &d, u64::MAX).1;
            assert_eq!(cold, read, "{} read", kind.name());
        }
    }
}

/// A face of a ball clear of both poles: a box of its loop that a read left would answer for the
/// searches at the poles, and is not asked where somebody pays. Each draft is of a body of its own, as
/// what a face keeps is shared with its copies.
#[test]
fn a_ball_read_before_takes_as_many_units() {
    let mm = scx_num::units::Length::from_mm;
    let frame = scx_num::frame::Frame::WORLD;
    let new = || {
        let made = scx_testkit::bodies::made::sphere_cap(&frame, mm(1.0), mm(0.6), &doc());
        written(&made.unwrap().body)
    };
    let (cold, warm) = (new(), new());
    for f in warm.faces() {
        let _read = f.record().is_bounded_region();
    }
    let [(a, first), (b, read)] = [&cold, &warm].map(|d| within(&WAYS[0], d, u64::MAX));
    same(&a, &b, "a cap");
    assert_eq!(first, read);
    for (d, label) in [(new(), "cold"), (warm, "warm")] {
        let short = within(&WAYS[0], &d, first - 1).0.unwrap_err().cause;
        assert!(matches!(short, FinishCause::Exhausted(_)), "{label}");
        assert!(within(&WAYS[0], &d, first).0.is_ok(), "{label}");
    }
}

/// Ids left unused are gone through, and paid for, like records.
#[test]
fn deleted_slots_are_paid_for() {
    const SKIPPED: u32 = 64 * 1024;
    let new = generate(Kind::Block, 1, 1).unwrap().draft;
    let edit = written(&body(Kind::Block, 1));
    for (d, label) in [(new, "new"), (edit, "written")] {
        for kind in [
            EntityKind::Region,
            EntityKind::Shell,
            EntityKind::Face,
            EntityKind::Edge,
            EntityKind::Vertex,
        ] {
            let mut more = d.clone();
            more.skip(kind, SKIPPED).unwrap();
            let (few, many) = (units(&d), units(&more));
            let least = u64::from(SKIPPED) / 16;
            assert!(many >= few + least, "{label} {kind:?}: {few}, {many}");
        }
    }
}

/// The loops of a face are gone through to count its uses, and paid for before, each a unit at least.
#[test]
fn empty_loops_are_paid_for() {
    const LOOPS: usize = 64 * 1024;
    let mut d = generate(Kind::Block, 1, 1).unwrap().draft;
    let f = d.faces().next().unwrap().id();
    let face = d.face_mut(f).unwrap();
    face.loops.resize(LOOPS, LoopRecord::new(Vec::new()));
    let cause = d.clone().finish(&doc()).unwrap_err().cause;
    let empty = StructureCause::EmptyLoop { face: f, lp: 1 };
    assert_eq!(cause, FinishCause::Structure(empty));
    let used = units(&d);
    assert!(used >= LOOPS as u64, "{used}");
}

/// A face written back with a copy of its boundary is compared with what it was, every point of the
/// images too, and keeps the region it was made over, which is read from them.
#[test]
fn the_points_of_a_written_boundary_are_paid_for() {
    let of = |spans: usize| {
        let mut d = generate(Kind::Block, 1, 1).unwrap().draft;
        let f = d.faces().next().unwrap().id();
        let u = &mut d.face_mut(f).unwrap().loops[0].uses[0];
        let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
            panic!("no pcurve");
        };
        let at = |i: usize| {
            let s = i as f64 / spans as f64;
            interval.max() * s + interval.min() * (1.0 - s)
        };
        let mut knots = vec![interval.min()];
        knots.extend((0..=spans).map(at));
        knots.push(interval.max());
        let points = (0..=spans).map(|i| curve.point(at(i)));
        let points = points.map(|p| [p.x, p.y]).collect();
        let knots = KnotVector::new(1, knots).unwrap();
        *curve = Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let b = d.finish(&doc()).unwrap().0;
        let mut d = b.edit();
        for u in &mut d.face_mut(f).unwrap().loops[0].uses {
            if let UseGeom::Pcurve {
                curve: Curve2::Nurbs(n),
                ..
            } = &mut u.geom
            {
                *n = Arc::new((**n).clone());
            }
        }
        units(&d)
    };
    let (few, many) = (of(16), of(4096));
    // Its points and knots in the compare, and both of them twice over in the region it keeps.
    assert!(many >= few + 4 * (4096 - 16) / 16, "{few}, {many}");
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
