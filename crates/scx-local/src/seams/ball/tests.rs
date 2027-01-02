// Written for solidcorex. Apache-2.0.
//! What a ball's seam is laid again from: which edges go and which are rims, and where a pole is
//! to a rim (row `PF7666`).

use super::*;
use crate::extend::{ExtendUnsupported, ball_unbounded};
use core::f64::consts::PI;
use core::sync::atomic::{AtomicUsize, Ordering};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_brep::{FinishCause, FitCause, GeometryCause, PcurveWriteError};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_planar::{Region, Segment};
use scx_surface::Plane;
use std::sync::Mutex;

/// The faces asked for a seam to lay again, in order, by the watched calls: each by its stop's address,
/// so that the tests running beside it are not counted.
static READS: Mutex<BTreeMap<usize, Vec<FaceId>>> = Mutex::new(BTreeMap::new());

fn key(stop: &Stop) -> usize {
    core::ptr::from_ref(stop) as usize
}

/// The hook at the start of each such read.
pub(super) fn asked(face: FaceId, stop: &Stop) {
    if let Some(reads) = READS.lock().unwrap().get_mut(&key(stop)) {
        reads.push(face);
    }
}

/// What `f` gives, and the faces it asked.
fn watched<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> (T, Vec<FaceId>) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    READS.lock().unwrap().insert(key(&stop), Vec::new());
    let made = f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
    let reads = READS.lock().unwrap().remove(&key(&stop));
    (made, reads.unwrap())
}

/// `f` on a budget it cannot spend.
fn metered<T>(f: impl FnOnce(&mut Meter<'_>) -> T) -> T {
    f(&mut Meter::new(&mut Budget::unlimited(), &Stop::new()))
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
}

/// `body` less all of it from the height `from` to `from + 20`.
fn cut(body: &Brep, from: f64) -> Brep {
    let mm = Length::from_mm;
    with_cx(|cx| {
        let off = frame([-20.0, -20.0, from], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let off = scx_make::block(&off, [40.0, 40.0, 20.0].map(mm), cx).unwrap();
        boolean(body, &off.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// A ball of 5 about the origin, its axis leaning by `lean`.
fn ball(lean: f64) -> Brep {
    let f = frame([0.0; 3], [0.0, -sin(lean), cos(lean)], [1.0, 0.0, 0.0]);
    with_cx(|cx| scx_make::sphere(&f, Length::from_mm(5.0), cx).unwrap().body)
}

fn on_ball(b: &Brep) -> BTreeSet<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .map(Face::id)
        .collect()
}

/// `body` without its flat faces: a sheet, open where they were.
fn opened(body: &Brep) -> Brep {
    let flats: Vec<FaceId> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(Face::id)
        .collect();
    with_cx(|cx| crate::remove_faces(body, &flats, cx).unwrap().done.body)
}

/// The ball's faces of `body` parted by the plane through `at` square to `n`.
fn parted(body: &Brep, at: [f64; 3], n: [f64; 3]) -> Brep {
    let plane = Surface::Plane(Plane::new(frame(at, n, [0.3, 1.0, 0.1])));
    let on: Vec<FaceId> = on_ball(body).into_iter().collect();
    with_cx(|cx| split_faces(body, &on, &[Tool::Surface(&plane)], cx))
        .unwrap()
        .body
}

/// The edges with one use.
fn free(b: &Brep) -> BTreeSet<EdgeId> {
    b.edges()
        .filter(|e| e.fins().len() == 1 && !matches!(e.shape(), EdgeShape::Collapsed))
        .map(Edge::id)
        .collect()
}

fn area_of(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-11).unwrap();
    let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
    area(b, acc, &mut s, &mut n, &Stop::new()).unwrap().value
}

/// A half ball as a sheet, its equator free, in two halves: they are joined into the half ball, not
/// into a whole one, and the equator is still its open rim. So is a band's at both ends.
#[test]
fn a_split_sheet_keeps_its_free_rims() {
    for lean in [0.0, 0.4, 1.2] {
        let half = cut(&ball(lean), 0.0);
        let band = {
            let under = frame([-20.0, -20.0, -23.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            with_cx(|cx| {
                let mm = Length::from_mm;
                let under = scx_make::block(&under, [40.0, 40.0, 20.0].map(mm), cx).unwrap();
                boolean(&half, &under.body, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            })
        };
        // a part of a ball between two parallel planes has the area 2 pi r h
        for (what, solid, want) in [("half", half, 50.0 * PI), ("band", band, 30.0 * PI)] {
            let sheet = parted(&opened(&solid), [0.3, 0.0, 0.0], [1.0, 0.0, 0.0]);
            let pieces = on_ball(&sheet);
            assert!(pieces.len() > 1, "{what} at {lean}");
            assert!((area_of(&sheet) - want).abs() < 1e-9 * want);
            let mut draft = sheet.edit();
            assert!(with_cx(|cx| ball_in_one(&mut draft, &pieces, cx)).unwrap());
            let made = draft.finish(&Document::default()).unwrap().0;
            assert_eq!(made.faces().count(), 1, "{what} at {lean}");
            assert!(
                (area_of(&made) - want).abs() < 1e-9 * want,
                "{what} at {lean}: {} for {want}",
                area_of(&made)
            );
            assert!(free(&sheet).is_subset(&free(&made)), "{what} at {lean}");
            let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
            assert!(
                report.is_clean() && report.class == Class::Sheet,
                "{what} at {lean}: {report:?}"
            );
        }
    }
}

/// Pieces that are not one part of one ball are left as they are: the two caps of a ball in three,
/// which do not meet, and faces of two balls.
#[test]
fn pieces_that_are_not_one_part_of_one_ball_are_left() {
    let b = parted(&ball(0.0), [0.0, 0.0, 2.0], [0.0, 0.0, 1.0]);
    let b = parted(&b, [0.0, 0.0, -2.0], [0.0, 0.0, 1.0]);
    let caps: BTreeSet<FaceId> = (b.faces())
        .filter(|f| {
            f.uses()
                .any(|u| matches!(u.edge().shape(), EdgeShape::Collapsed))
        })
        .map(Face::id)
        .collect();
    assert_eq!((caps.len(), b.faces().count()), (2, 3));
    let mut draft = b.edit();
    assert!(!with_cx(|cx| ball_in_one(&mut draft, &caps, cx)).unwrap());
    let all = on_ball(&b);
    assert!(with_cx(|cx| ball_in_one(&mut draft, &all, cx)).unwrap());

    let other = frame([4.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let two = with_cx(|cx| {
        let other = scx_make::sphere(&other, Length::from_mm(5.0), cx).unwrap();
        boolean(&ball(0.0), &other.body, BooleanOp::Union, cx)
            .unwrap()
            .body
    });
    let both = on_ball(&two);
    assert_eq!(both.len(), 2);
    assert!(!with_cx(|cx| ball_in_one(&mut two.edit(), &both, cx)).unwrap());
}

/// A leaning ball on a rod, cut off flat above and the flat left open: when the rod's wall moves,
/// the seam is lifted and the free rim is not. The same with a free hole in the ball's side.
#[test]
fn a_moved_wall_leaves_a_free_rim_of_the_ball() {
    let mm = Length::from_mm;
    let (rod, drill) = with_cx(|cx| {
        let up = frame([0.0, 0.0, -10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let side = frame([0.0; 3], [0.0, 1.0, 0.7], [1.0, 0.0, 0.0]);
        (
            scx_make::cylinder(&up, mm(5.0), mm(10.0), cx).unwrap().body,
            scx_make::cylinder(&side, mm(1.0), mm(20.0), cx)
                .unwrap()
                .body,
        )
    });
    let whole = with_cx(|cx| boolean(&rod, &ball(0.4), BooleanOp::Union, cx))
        .unwrap()
        .body;
    let strip = opened(&cut(&whole, 4.0));
    let holed = with_cx(|cx| {
        let holed = boolean(&whole, &drill, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let inside: Vec<FaceId> = (holed.faces())
            .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() < 2.0))
            .map(Face::id)
            .collect();
        crate::remove_faces(&holed, &inside, cx).unwrap().done.body
    });
    for (what, b) in [("strip", strip), ("holed", holed)] {
        let (wall, dome) = (
            b.faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .unwrap(),
            b.face(*on_ball(&b).first().unwrap()).unwrap(),
        );
        let Surface::Cylinder(c) = wall.surface() else {
            unreachable!()
        };
        let to = scx_surface::Cylinder::new(*c.frame(), mm(4.0), c.sense()).unwrap();
        let to = Surface::Cylinder(to);
        let res = Document::default().resolution();
        let to = |f| (f == wall.id()).then_some(&to);
        let lifted = metered(|m| lifted(&b, dome, to, res, m)).unwrap().unwrap();
        let rims: BTreeSet<EdgeId> = (dome.uses().map(|u| u.edge().id()))
            .filter(|e| free(&b).contains(e))
            .collect();
        assert!(!rims.is_empty(), "{what}");
        assert!(lifted.own.is_disjoint(&rims), "{what}");
        assert_eq!(lifted.sides.len(), 2, "{what}");
        assert!(lifted.sides.iter().any(|(s, _)| *s == rims), "{what}");
    }
}

/// Where a pole is to a rim is measured to its circle. The rims are of 4 and of 0.01 on a ball of 5:
/// off the smaller by 0.001 a place is 2e-6 over its plane.
#[test]
fn a_pole_is_on_a_rim_only_where_the_rim_can_be_cut_at_it() {
    let res = Document::default().resolution();
    for rim in [4.0_f64, 0.01] {
        let height = (25.0 - rim * rim).sqrt();
        let b = cut(&ball(0.0), height);
        let dome = b.face(*on_ball(&b).first().unwrap()).unwrap();
        let Surface::Sphere(sphere) = dome.surface() else {
            unreachable!()
        };
        let of = Ball::of(sphere).unwrap();
        let own = own_with(&b, dome.id(), &BTreeSet::new()).unwrap();
        let uses: Vec<EdgeUse> = (dome.record().loops.iter())
            .flat_map(|l| l.uses.iter().cloned())
            .filter(|u| !own.contains(&u.edge))
            .collect();
        for off in [0.0, 4e-6, 6e-6, 9.9e-6, 1.01e-5, 1.5e-5, 1e-3] {
            for side in [1.0, -1.0] {
                // a place `off` from the rim, over it where the ball is cut away or under it
                let a = atan2(rim, height) + side * off / 5.0;
                let z = Vec3::new(0.0, sin(a), cos(a));
                // nearer than a check tells a rim from a pole it passes, it is on it
                let right = match metered(|m| beside(&b.edit(), &uses, &of, z, res, m)).unwrap() {
                    Some(Beside::On(_)) => off < 1e-5,
                    Some(Beside::Off { held }) => off > 1e-5 && held == (side > 0.0),
                    None => false,
                };
                assert!(right, "rim {rim}, {off} to {side}");
            }
        }
    }
}

/// A regular prism of `n` sides about `z`, its sides `far` from the axis, from `from` to `to`.
fn prism(n: usize, far: f64, from: f64, to: f64) -> Brep {
    let turn = core::f64::consts::TAU / f64::from(u32::try_from(n).unwrap());
    let r = far / cos(0.5 * turn);
    let at = |i: usize| {
        let a = turn * f64::from(u32::try_from(i % n).unwrap());
        Point2::new(r * cos(a), r * sin(a))
    };
    let sides = (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect();
    let doc = Document::default();
    let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    let mm = Length::from_mm;
    let span = scx_make::Span::new(mm(from), mm(to));
    with_cx(|cx| {
        scx_make::extrude(&region, &Frame::WORLD, span, cx)
            .unwrap()
            .body
    })
}

/// The flat faces of `body` that stand upright, each moved out by `by`.
fn sides_out(body: &Brep, by: f64) -> Vec<(FaceId, Surface)> {
    let upright = |f: Face<'_>| match f.surface() {
        Surface::Plane(p) if p.frame().z().as_vec().z.abs() < 0.5 => {
            let (o, z, x) = (p.frame().origin(), p.frame().z(), p.frame().x());
            let n = z.as_vec();
            let moved = Plane::new(Frame::new(o + n * by, n, x.as_vec()).unwrap());
            Some((f.id(), Surface::Plane(moved)))
        }
        _ => None,
    };
    body.faces().filter_map(upright).collect()
}

/// A prism whose sides all move at once: each of its faces, the sides and the two ends, is asked once,
/// and told from its surface to be no ball, however many sides there are. None of their edges is read
/// for it, which would be paid.
#[test]
fn a_flat_face_beside_many_moved_ones_is_asked_once() {
    for n in [16, 64, 256] {
        let body = prism(n, 40.0, 0.0, 5.0);
        let with = sides_out(&body, 0.1);
        assert_eq!(with.len(), n);
        let (made, reads) = watched(|cx| crate::replace_faces(&body, &with, cx));
        assert_eq!(made.unwrap().body.faces().len(), n + 2);
        let each: BTreeSet<FaceId> = reads.iter().copied().collect();
        assert_eq!((reads.len(), each.len()), (n + 2, n + 2), "{n}: {reads:?}");
        let (res, mut none, stop) = (
            Document::default().resolution(),
            Budget::new(0),
            Stop::new(),
        );
        for f in reads {
            let new = |_| -> Option<&Surface> { unreachable!("a flat face's edge was read") };
            let face = body.face(f).unwrap();
            assert!(
                lifted(&body, face, new, res, &mut Meter::new(&mut none, &stop))
                    .unwrap()
                    .is_none()
            );
        }
        assert_eq!(none.used(), 0);
    }
}

/// A ball cut by many flat sides, whose edges are no circles on one plane: it keeps its seam, and that
/// is found out once, for a replacement of all the sides and for a mate of all its edges.
#[test]
fn a_ball_that_keeps_its_seam_is_read_once() {
    for n in [8, 32] {
        let body = with_cx(|cx| {
            let whole = scx_make::sphere(&Frame::WORLD, Length::from_mm(10.0), cx).unwrap();
            boolean(
                &whole.body,
                &prism(n, 9.0, -20.0, 20.0),
                BooleanOp::Intersect,
                cx,
            )
            .unwrap()
        })
        .body;
        let balls = on_ball(&body);
        let with = sides_out(&body, 0.1);
        assert_eq!(with.len(), n);
        // (what becomes of the move is not asked here)
        let (_, reads) = watched(|cx| crate::replace_faces(&body, &with, cx));
        for b in &balls {
            let times = reads.iter().filter(|f| *f == b).count();
            // once by the plan, and once before it, for the seams that are turned out of the way
            assert!((1..=2).contains(&times), "{n}: {times}");
        }

        let sheet = opened(&body);
        let onto: Vec<(EdgeId, &Surface)> = (free(&sheet).into_iter())
            .map(|e| {
                let mid = |s: &Surface| {
                    let Surface::Plane(p) = s else { unreachable!() };
                    let edge = sheet.edge(e).unwrap();
                    let [a, b] = edge
                        .geometry()
                        .ends
                        .map(|v| sheet.vertex(v).unwrap().point());
                    let off =
                        |q: Point3| (q - p.frame().origin()).dot(p.frame().z().as_vec()).abs();
                    off(a).max(off(b))
                };
                let near = with
                    .iter()
                    .min_by(|(_, a), (_, b)| mid(a).total_cmp(&mid(b)));
                (e, &near.unwrap().1)
            })
            .collect();
        assert!(onto.len() >= n);
        let (_, reads) = watched(|cx| crate::mate_sheet_edges(&sheet, &onto, cx));
        assert_eq!(reads.len(), on_ball(&sheet).len(), "{n}: {reads:?}");
    }
}

/// A leaning ball of 5 standing in a prism of `n` sides, its one rim on the prism's top: laying its seam
/// again costs the same whatever `n` is, and the pass for the old seam's corners a unit for each edge at
/// most. Exactly what it costs is enough, each unit less ends as spent, and a stop as itself.
#[test]
fn a_seam_laid_beside_many_edges_is_paid_for() {
    let res = Document::default().resolution();
    let mut alone = None;
    for n in [16, 64, 256] {
        let body = with_cx(|cx| {
            let foot = prism(n, 9.0, -12.0, -2.0);
            boolean(&foot, &ball(0.4), BooleanOp::Union, cx)
                .unwrap()
                .body
        });
        let dome = *on_ball(&body).first().unwrap();
        let own = own_with(&body, dome, &BTreeSet::new()).unwrap();
        let lay = |grant: u64, stop: &Stop| {
            let (mut budget, mut draft) = (Budget::new(grant), body.edit());
            let made = (|| {
                let meter = &mut Meter::new(&mut budget, stop);
                let laying = read(&draft, &[dome], &own, res, meter)?.unwrap();
                let written = write(&mut draft, dome, &own, laying, meter)?;
                let before = meter.used();
                drop_loose(&mut draft, written.loose, meter)?;
                Ok::<_, LocalError>(before)
            })();
            (made, budget.used(), draft.edges().len())
        };
        let (made, all, edges) = lay(u64::MAX, &Stop::new());
        let before = made.unwrap();
        assert_eq!(*alone.get_or_insert(before), before, "{n}");
        assert!(
            all - before <= edges as u64 + 8,
            "{n}: {all} {before} {edges}"
        );
        assert!(lay(all, &Stop::new()).0.is_ok());
        for grant in (0..all)
            .step_by(if n == 16 { 1 } else { 17 })
            .chain([all - 1])
        {
            let (made, spent, _) = lay(grant, &Stop::new());
            assert_eq!(
                made.unwrap_err().kind(),
                ErrorKind::Exhausted,
                "{n}: {grant} of {all}"
            );
            assert!(spent > grant, "{spent} of {grant}");
        }
        let stop = Stop::new();
        stop.set();
        let (made, spent, _) = lay(u64::MAX, &stop);
        assert_eq!((made.unwrap_err(), spent), (LocalError::Stopped, 0));
    }
}

/// A ball with a row of open holes down its seam: the seam is laid through each of them, and twice the
/// holes cost twice the work. Every smaller grant ends as spent.
#[test]
fn a_seam_through_many_holes_costs_as_much_for_each() {
    let res = Document::default().resolution();
    let cost = |holes: u32| {
        let mut body = ball(0.0);
        for i in 0..holes {
            let a = 0.35 + 2.4 * f64::from(i) / 8.0;
            let n = [sin(a), 0.0, cos(a)];
            body = parted(&body, n.map(|x| 4.98 * x), n);
        }
        let uses = |f: &Face<'_>| f.uses().count();
        let dome = body.faces().max_by_key(uses).unwrap().id();
        let caps: Vec<FaceId> = body.faces().map(Face::id).filter(|f| *f != dome).collect();
        let body = with_cx(|cx| crate::remove_faces(&body, &caps, cx).unwrap().done.body);
        let dome = *on_ball(&body).first().unwrap();
        let own = own_with(&body, dome, &BTreeSet::new()).unwrap();
        // the two poles, and a piece of the seam on each side of every hole
        assert_eq!(own.len(), holes as usize + 3);
        let lay = |grant: u64| {
            let (mut budget, mut draft) = (Budget::new(grant), body.edit());
            let stop = Stop::new();
            let meter = &mut Meter::new(&mut budget, &stop);
            let made = read(&draft, &[dome], &own, res, meter)
                .and_then(|l| write_one(&mut draft, dome, &own, l.unwrap(), meter));
            (made, budget.used(), draft)
        };
        let (made, all, mut draft) = lay(u64::MAX);
        assert!(!made.unwrap());
        with_cx(|cx| {
            draft.write_pcurves(dome, cx.doc).unwrap();
            let (made, _) = draft.finish(cx.doc).unwrap();
            assert!((area_of(&made) / area_of(&body) - 1.0).abs() < 1e-9);
            let report = scx_check::check(&made, cx, Scope::Full).unwrap();
            assert!(
                report.is_clean() && report.class == Class::Sheet,
                "{report:?}"
            );
        });
        for grant in 0..all {
            assert_eq!(
                lay(grant).0.unwrap_err().kind(),
                ErrorKind::Exhausted,
                "{grant}"
            );
        }
        all
    };
    let [two, four, eight] = [2, 4, 8].map(cost);
    assert!(eight - four <= 2 * (four - two) + 8, "{two} {four} {eight}");
}

/// A stop set while the edges of a ball are gone over ends the reading at the next one.
#[test]
fn a_stop_in_the_middle_of_a_balls_edges_ends_the_reading() {
    let body = with_cx(|cx| {
        let whole = scx_make::sphere(&Frame::WORLD, Length::from_mm(10.0), cx).unwrap();
        boolean(
            &whole.body,
            &prism(8, 9.0, -20.0, 20.0),
            BooleanOp::Intersect,
            cx,
        )
        .unwrap()
    })
    .body;
    let dome = body.face(*on_ball(&body).first().unwrap()).unwrap();
    let uses: Vec<EdgeUse> = (dome.record().loops.iter())
        .flat_map(|l| l.uses.iter().cloned())
        .collect();
    let (stop, seen, mut all) = (Stop::new(), AtomicUsize::new(0), Budget::unlimited());
    let count = || {
        if seen.fetch_add(1, Ordering::Relaxed) == 2 {
            stop.set();
        }
    };
    let onto = |_: &EdgeUse| -> Option<&Surface> {
        count();
        None
    };
    let res = Document::default().resolution();
    let read = lifted_onto(&body, dome, onto, res, &mut Meter::new(&mut all, &stop));
    assert_eq!(
        (read.err(), seen.load(Ordering::Relaxed)),
        (Some(LocalError::Stopped), 3)
    );

    let (stop, seen) = (Stop::new(), AtomicUsize::new(0));
    let watched = uses.iter().inspect(|_| {
        if seen.fetch_add(1, Ordering::Relaxed) == 2 {
            stop.set();
        }
    });
    let far = Point3::new(99.0, 0.0, 0.0);
    let place = place_at(
        &body.edit(),
        watched,
        far,
        1e-5,
        &mut Meter::new(&mut all, &stop),
    );
    assert_eq!(
        (place.err(), seen.load(Ordering::Relaxed)),
        (Some(LocalError::Stopped), 3)
    );
}

/// A mated ball that kept its seam is named only where its loops don't close with that seam. A spent
/// budget and a stop inside the cause stay themselves, and so does what says nothing of the seam, or is
/// said of a flat face, or of a ball whose seam was laid again.
#[test]
fn a_ball_is_blamed_for_its_seam_alone() {
    let body = cut(&ball(0.4), 2.0);
    let dome = *on_ball(&body).first().unwrap();
    let flat = body.faces().map(Face::id).find(|f| *f != dome).unwrap();
    let own = own_with(&body, dome, &BTreeSet::new()).unwrap();
    let (&seam, rim) = (own.first().unwrap(), {
        let mut edges = body.edges().map(Edge::id);
        edges.find(|e| !own.contains(e)).unwrap()
    });
    let none = BTreeMap::new();
    let (given, lp, at) = (Some(&none), 0, 0);
    let named = |f, why: &LocalDefect, balls| {
        let e = ball_unbounded(&body, f, balls, why.clone());
        let told = e == ExtendUnsupported::BallSeam(f).into();
        assert!(told || e == LocalError::Defect(why.clone()), "{e}");
        told
    };
    let fit = |cause| LocalDefect::Pcurves(PcurveWriteError::Fit { edge: seam, cause });
    for (cause, kind) in [
        (
            FitCause::Exhausted(Exhausted { limit: 7 }),
            ErrorKind::Exhausted,
        ),
        (FitCause::Stopped, ErrorKind::Cancelled),
    ] {
        assert!(!named(dome, &fit(cause), given));
        assert_eq!(ball_unbounded(&body, dome, given, fit(cause)).kind(), kind);
    }
    assert!(!named(dome, &fit(FitCause::WideBand), given));
    let winds = LocalDefect::Pcurves(PcurveWriteError::Winds { lp });
    assert!(named(dome, &winds, given));
    assert!(!named(flat, &winds, given));
    assert!(!named(dome, &winds, None));
    let laid = Lifted {
        own: own.clone(),
        arcs: BTreeSet::new(),
        sides: Vec::new(),
        broken: false,
        loose: Vec::new(),
    };
    let again = BTreeMap::from([(dome, laid)]);
    assert!(!named(dome, &winds, Some(&again)));
    let line = None;
    let open = PcurveWriteError::PoleNeedsEdge { lp, at, line };
    assert!(named(dome, &LocalDefect::Pcurves(open), given));
    for (edge, right) in [(seam, true), (rim, false)] {
        let length = Length::from_mm(0.0);
        let short = GeometryCause::EdgeTooShort {
            edge,
            length,
            allowed: length,
        };
        let short = LocalDefect::Finish(FinishCause::Geometry(short));
        assert_eq!(named(dome, &short, given), right);
    }
}

/// A block of 40 x 40 x 20 with a ball of 10 about the middle of its top edge joined, the ball's axis
/// along `z` and its seam towards `x`, and each edge of the ball's rim cut in `n`.
fn on_an_edge(z: [f64; 3], x: [f64; 3], n: usize) -> (Brep, FaceId) {
    on_an_edge_at(0.0, z, x, n)
}

/// [`on_an_edge`] with all of it moved by `far` along x.
fn on_an_edge_at(far: f64, z: [f64; 3], x: [f64; 3], n: usize) -> (Brep, FaceId) {
    let mm = Length::from_mm;
    let made = with_cx(|cx| {
        let at = frame([far, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let block = scx_make::block(&at, [40.0, 40.0, 20.0].map(mm), cx).unwrap();
        let ball = frame([far + 20.0, 0.0, 20.0], z, x);
        let ball = scx_make::sphere(&ball, mm(10.0), cx).unwrap();
        boolean(&block.body, &ball.body, BooleanOp::Union, cx)
            .unwrap()
            .body
    });
    let g = *on_ball(&made).first().unwrap();
    let own = own_with(&made, g, &BTreeSet::new()).unwrap();
    let mut draft = made.edit();
    for u in made.face(g).unwrap().uses() {
        let e = u.edge();
        let EdgeShape::Curve { interval, .. } = &e.geometry().shape else {
            continue;
        };
        if own.contains(&e.id()) || n < 2 {
            continue;
        }
        let step = interval.length() / n as f64;
        let at: Vec<f64> = (1..n).map(|i| interval.min() + step * i as f64).collect();
        draft.split_edge_at(e.id(), &at).unwrap();
    }
    (draft.finish(&Document::default()).unwrap().0, g)
}

/// The block's walls and the ball itself, `w` further in.
fn walls_in(b: &Brep, w: f64) -> BTreeMap<FaceId, Surface> {
    walls_in_at(0.0, b, w)
}

/// [`walls_in`] of a part moved by `far` along x.
fn walls_in_at(far: f64, b: &Brep, w: f64) -> BTreeMap<FaceId, Surface> {
    b.faces()
        .filter_map(|f| {
            Some((
                f.id(),
                match f.surface() {
                    Surface::Plane(p) => {
                        let at = p.frame();
                        let out = at.z().as_vec();
                        let middle = Point3::new(far + 20.0, 20.0, 10.0);
                        let away = (at.origin() - middle).dot(out).signum();
                        let to = at.origin() - out * (w * away);
                        let to = Frame::new(to, out, at.x().as_vec())?;
                        Surface::Plane(Plane::new(to))
                    }
                    Surface::Sphere(s) => {
                        let r = Length::from_mm(s.radius().mm() - w);
                        Surface::Sphere(Sphere::new(*s.frame(), r, s.sense()).ok()?)
                    }
                    _ => return None,
                },
            ))
        })
        .collect()
}

/// Reading whether the seam stays, reading the rims and laying it again are paid for before they are
/// done and end where they are stopped, on a rim cut in many pieces; and the work grows with the rim.
#[test]
fn a_much_divided_rim_is_paid_for_and_stops() {
    let res = Document::default().resolution();
    let run = |n: usize, budget: &mut Budget, stop: &Stop, after: Option<u64>| {
        let (b, g) = on_an_edge([0.0, 0.0, 1.0], [0.8, 0.6, 0.0], n);
        let to = walls_in(&b, 1.0);
        let mut meter = Meter::new(budget, stop);
        meter.stop_after = after;
        let ball = lifted(&b, b.face(g).unwrap(), |f| to.get(&f), res, &mut meter)?;
        let own = ball.expect("its pole stood on the rim").own;
        let mut draft = b.edit();
        let laying = read(&draft, &[g], &own, res, &mut meter)?;
        write_one(&mut draft, g, &own, laying.unwrap(), &mut meter)
    };
    let used = |n| {
        let mut budget = Budget::unlimited();
        run(n, &mut budget, &Stop::new(), None).unwrap();
        budget.used()
    };
    let (some, more) = (used(16), used(64));
    assert!(more > 3 * some && more < 5 * some, "{some} {more}");
    run(64, &mut Budget::new(more), &Stop::new(), None).unwrap();
    for short in [0, 1, some, more / 2, more - 1] {
        let e = run(64, &mut Budget::new(short), &Stop::new(), None).unwrap_err();
        assert!(e.spent() && e != LocalError::Stopped, "{short}: {e:?}");
    }
    for after in [0, 1, some, more / 2] {
        let e = run(64, &mut Budget::unlimited(), &Stop::new(), Some(after)).unwrap_err();
        assert_eq!(e, LocalError::Stopped, "{after}");
    }
}

/// Whether the ball's own seam is laid again is told from the walls alone: it stays where its ends
/// slide on their own arcs, and is laid again where a pole or an end of it stood at the rim's corner,
/// or comes to it.
#[test]
fn a_seam_whose_ends_stay_on_their_arcs_is_not_laid_again() {
    let res = Document::default().resolution();
    // the seam towards +y runs down inside the block's top, so its upper end is off the face; aslant
    // between the walls it ends on the top's arc or on the front's
    for (z, x, w, again) in [
        ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1.0, true),
        ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 1.0, true),
        ([1.0, 2.0, 3.0], [-0.17, 0.98, 0.3], 0.01, false),
        ([1.0, 2.0, 3.0], [-0.17, 0.98, 0.3], -0.01, false),
    ] {
        for n in [1, 5] {
            let (b, g) = on_an_edge(z, x, n);
            let to = walls_in(&b, w);
            let face = b.face(g).unwrap();
            let got = metered(|m| lifted(&b, face, |f| to.get(&f), res, m)).unwrap();
            assert_eq!(got.is_some(), again, "{z:?} {x:?} {w} in {n}");
        }
    }
}

/// What the seam's end is where the walls bring a corner of the ball's rim to within `e` of it, or a
/// little more: the corner itself up to half the resolution, a cut of the arc from the resolution on.
/// Between the two the piece from the corner to the cut is too short to be an edge, and the walls are
/// refused by that name. The same far from the origin, and proved or sampled.
#[test]
fn a_seam_beside_a_moved_corner_ends_at_it_or_cuts_or_is_refused() {
    let root = 79.0_f64.sqrt();
    let z = [0.0, 1.0, -2.0];
    for proofs in [scx_num::cert::Proofs::Sample, scx_num::cert::Proofs::Prove] {
        for far in [0.0, 5000.0] {
            let made = |z, x| {
                let (b, _) = on_an_edge_at(far, z, x, 1);
                let with: Vec<_> = walls_in_at(far, &b, 1.0).into_iter().collect();
                let doc = Document::default();
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                crate::replace_faces(&b, &with, cx).map(|done| {
                    let full = scx_check::check(&done.body, cx, Scope::Full).unwrap();
                    assert!(
                        full.is_clean() && full.class == Class::Solid,
                        "{x:?}: {full:?}"
                    );
                    done.body
                })
            };
            let volume_of = |b: &Brep| {
                let acc = RelAccuracy::new(1e-12).unwrap();
                let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
                scx_mass::volume(b, acc, &mut s, &mut n, &Stop::new())
                    .unwrap()
                    .value
            };
            // the same solid with the ball's seam well off every corner
            let want = volume_of(&made([1.0, 2.0, 3.0], [1.0, 0.0, 0.3]).unwrap());
            for (e, edges) in [
                (-2e-5, Some(18)),
                (-4.9e-6, Some(17)),
                (0.0, Some(17)),
                (1e-6, Some(17)),
                (4.9e-6, Some(17)),
                (5.1e-6, None),
                (6e-6, None),
                (9.9e-6, None),
                // the arc is 9.9998e-6 long
                (1e-5, None),
                (1.01e-5, Some(18)),
                (2e-5, Some(18)),
            ] {
                let what = format!("{e} at {far}, {proofs:?}");
                match (made(z, [root, 1.0 + e, -1.0]), edges) {
                    (Ok(b), Some(edges)) => {
                        assert_eq!(b.edges().count(), edges, "{what}");
                        let v = volume_of(&b);
                        assert!((v - want).abs() < 1e-9 * want, "{what}: {v} {want}");
                    }
                    (Err(why), None) => assert!(
                        matches!(
                            why,
                            LocalError::Refused(crate::LocalRefusal::Replace(
                                ReplaceRefusal::GapDoesNotClose {
                                    cause: GapCause::EdgeVanishes { .. },
                                    ..
                                }
                            ))
                        ),
                        "{what}: {why:?}"
                    ),
                    (got, _) => panic!("{what}: {:?}", got.map(|b| b.edges().count())),
                }
            }
        }
    }
}

/// A draft with many edges deleted from it is walked slot by slot: the gap is paid for too, and a stop is
/// heard in it.
#[test]
fn deleted_edges_are_paid_for_where_they_are_walked() {
    let res = Document::default().resolution();
    let (b, g) = on_an_edge([0.0, 0.0, 1.0], [0.8, 0.6, 0.0], 1);
    let to = walls_in(&b, 1.0);
    let sparse = |spare: usize| {
        let mut draft = b.edit();
        let at = draft.add_vertex(VertexRecord::new(Point3::ORIGIN)).unwrap();
        let spares: Vec<EdgeId> = (0..spare)
            .map(|_| {
                let pole = EdgeGeom::new(EdgeShape::Collapsed, [at, at]);
                draft.add_edge(pole).unwrap()
            })
            .collect();
        for e in spares {
            draft.remove_edge(e).unwrap();
        }
        draft.remove_vertex(at).unwrap();
        draft
    };
    // the work of laying the seam, and what of it was done where the walk of `drop_loose` begins and ends
    let run = |spare: usize, budget: &mut Budget, stop: &Stop, after: Option<u64>| {
        let mut meter = Meter::new(budget, stop);
        meter.stop_after = after;
        let ball = lifted(&b, b.face(g).unwrap(), |f| to.get(&f), res, &mut meter)?;
        let own = ball.expect("its pole stood on the rim").own;
        let mut draft = sparse(spare);
        let laying = read(&draft, &[g], &own, res, &mut meter)?;
        write_one(&mut draft, g, &own, laying.unwrap(), &mut meter)
    };
    let used = |spare| {
        let mut budget = Budget::unlimited();
        run(spare, &mut budget, &Stop::new(), None).unwrap();
        budget.used()
    };
    let (few, many, more) = (used(0), used(4096), used(65536));
    assert!(
        many >= few + 4096 && more >= few + 65536,
        "{few} {many} {more}"
    );
    // the walks and nothing else grow with the gaps
    assert_eq!((more - few) % 65536, 0, "{few} {more}");
    assert_eq!(
        (more - few) / 65536,
        (many - few) / 4096,
        "{few} {many} {more}"
    );
    run(65536, &mut Budget::new(more), &Stop::new(), None).unwrap();
    for short in [few, many, more / 2, more - 1] {
        let e = run(65536, &mut Budget::new(short), &Stop::new(), None).unwrap_err();
        assert!(e.spent() && e != LocalError::Stopped, "{short}: {e:?}");
    }
    // a stop a good way into the gap is heard one block on at most
    let after = few + 20_000;
    let mut budget = Budget::unlimited();
    let e = run(65536, &mut budget, &Stop::new(), Some(after)).unwrap_err();
    assert_eq!(e, LocalError::Stopped);
    assert!(budget.used() <= after + 1024, "{} {after}", budget.used());
}

/// Two cuts of one arc nearer each other than the resolution leave no edge between them, in whichever
/// order they are told; nor does one beside the arc's end, or the stretch of the seam between two stops.
/// Farther apart they do.
#[test]
fn each_piece_between_two_cuts_has_to_be_an_edge() {
    let res = Document::default().resolution();
    let (b, g) = on_an_edge([0.0, 0.0, 1.0], [0.8, 0.6, 0.0], 1);
    let face = b.face(g).unwrap();
    let Surface::Sphere(sphere) = face.surface() else {
        unreachable!()
    };
    let of = Ball::of(sphere).unwrap();
    let own = own_with(&b, g, &BTreeSet::new()).unwrap();
    let arc = (face.uses().map(scx_brep::Use::edge))
        .find(|e| !own.contains(&e.id()))
        .unwrap();
    let EdgeShape::Curve { curve, interval } = arc.shape() else {
        unreachable!()
    };
    let speed = curve.jet::<1>(interval.min(), Approach::Above).d[0].length();
    let asked = |cuts: [f64; 2], stops: &[Halt]| {
        let hits = (cuts.iter().enumerate())
            .map(|(i, &t)| (hit(0, i as f64), Place::Inside(arc.id(), t, curve.point(t))))
            .collect();
        let to = Standing::default();
        metered(|m| short(&b.edit(), &of, stops, &hits, &to, res, m)).unwrap()
    };
    let (from, middle) = (interval.min(), 0.5 * (interval.min() + interval.max()));
    for (apart, none) in [
        (6e-6, true),
        (9.9e-6, true),
        (1.01e-5, false),
        (1e-3, false),
    ] {
        let why = none.then_some(Unlaid::Short(arc.id()));
        let next = middle + apart / speed;
        assert_eq!(asked([middle, next], &[]), why, "{apart}");
        assert_eq!(asked([next, middle], &[]), why, "{apart}, the other way");
        assert_eq!(
            asked([from + apart / speed, middle], &[]),
            why,
            "{apart} from the end"
        );
        let down = [(1.0, 1.0, None), (1.0 + apart / 10.0, 2.0, None)];
        let why = none.then_some(Unlaid::Rims);
        assert_eq!(asked([middle, middle + 0.1], &down), why, "{apart} of seam");
    }
}

/// A ball of 16384 about the origin, its axis along z and its seam towards x, and the circle that a wall
/// through its centre cuts out of it, all of it or `run` of it from the wall's own x.
fn on_a_great_ball(wall: &Surface, run: f64) -> (Ball, Arc) {
    let ball = Ball {
        centre: Point3::ORIGIN,
        r: 16384.0,
        x: Vec3::new(1.0, 0.0, 0.0),
        z: Vec3::new(0.0, 0.0, 1.0),
        sign: 1.0,
    };
    let (axis, cut) = height(wall, &ball, 1e-5).unwrap();
    let (cut, at) = (
        cut.unwrap(),
        match wall {
            Surface::Cylinder(c) => *c.frame(),
            Surface::Plane(p) => *p.frame(),
            _ => unreachable!(),
        },
    );
    let from = ball.centre + axis * cut.h + at.x().as_vec() * cut.q;
    (ball, Arc::moved(&ball, &cut, from, run).unwrap())
}

fn round_wall(z: [f64; 3], x: [f64; 3], q: f64) -> Surface {
    let at = frame([0.0; 3], z, x);
    let round = scx_surface::Cylinder::new(at, Length::from_mm(q), Sense::Forward);
    Surface::Cylinder(round.unwrap())
}

/// A circle 2.4e-4 in radius on a ball of 16384 is as high over the centre as the ball's radius, to
/// rounding. Whether the seam's meridian meets it is told from its own radius: 1.8e-5 short of it there
/// is no meeting, by hand the circle's least y, and with a radius twice as large there are two.
#[test]
fn a_small_rim_beside_the_seam_is_told_by_its_radius() {
    let res = Document::default().resolution();
    let (lean, x) = (1.6e-8, [0.0, 0.0, 1.0]);
    for (q, met) in [(1.0 / 4096.0, 0), (1.0 / 2048.0, 2)] {
        // all of it, and the half of it through its least y
        for run in [2.0 * PI, PI] {
            let (ball, arc) = on_a_great_ball(&round_wall([1.0, lean, 0.0], x, q), run);
            let least = 16384.0 * lean - q;
            let places = (0..=1000).map(|i| arc.circle.point(run * f64::from(i) / 1000.0).y);
            let low = places.fold(f64::INFINITY, f64::min);
            if run > PI || arc.circle.point(0.5 * PI).y < 1e-4 {
                assert!((low - least).abs() < 1e-9, "{low} {least}");
            }
            let all = metered(|m| crossings(&[arc], &ball, told(&ball, res), m)).unwrap();
            assert_eq!(all.unwrap().len(), met, "{q} over {run}");
            let down = Half {
                z: ball.z,
                x: ball.x,
            };
            let at = down.meets(&arc, &ball, ALLOWANCE * res.zone().mm());
            assert_eq!(at.len(), met, "{q} over {run}");
            for a in at {
                let p = ball.seam(a);
                assert!(arc.distance(p) < 1e-9, "{q}: {}", arc.distance(p));
            }
        }
    }
}

/// A pole 2.144e-6 from such a circle is at it, and one 1.8e-5 from it is not.
#[test]
fn a_pole_beside_a_small_rim_is_told_by_its_radius() {
    let res = Document::default().resolution();
    for (q, near) in [(0.00026, true), (1.0 / 4096.0, false)] {
        let wall = round_wall([1.6e-8, 0.0, 1.0], [0.0, 1.0, 0.0], q);
        let (ball, arc) = on_a_great_ball(&wall, 2.0 * PI);
        let pole = ball.centre + ball.z * ball.r;
        let off = (16384.0 * 1.6e-8 - q).abs();
        assert!((arc.distance(pole) - off).abs() < 1e-9, "{q}");
        assert_eq!(through(&[arc], pole, at_pole(&ball, res)), near, "{q}");
    }
}

/// What a plane cuts off that ball 3.6e-12 under its top has a radius that the plane's place does not
/// tell: neither the seam nor the pole is clear of it.
#[test]
fn a_small_rim_on_a_flat_wall_is_not_told() {
    let res = Document::default().resolution();
    let top = 16384.0 - 4.0 * f64::EPSILON * 4096.0;
    for z in [[1.0, 2e-8, 0.0], [2e-8, 0.0, 1.0]] {
        let n = frame([0.0; 3], z, [0.0, 1.0, 1.0]).z().as_vec() * top;
        let wall = Surface::Plane(Plane::new(frame([n.x, n.y, n.z], z, [0.0, 1.0, 1.0])));
        let (ball, arc) = on_a_great_ball(&wall, 2.0 * PI);
        assert!(arc.loose > 1e-4, "{}", arc.loose);
        if z[0] < 0.5 {
            let pole = ball.centre + ball.z * ball.r;
            assert!(through(&[arc], pole, at_pole(&ball, res)));
        } else {
            let all = metered(|m| crossings(&[arc], &ball, told(&ball, res), m)).unwrap();
            assert_eq!(all, None);
        }
    }
}

/// Where a plane cuts a small circle of that ball, either way round and told on either side: by hand
/// at the height of the plane and half the chord from the circle's axis. A cut that only just reaches the
/// circle says how little its place is told.
#[test]
fn a_corner_on_a_small_rim_is_read_off_its_radius() {
    let q = 1.0 / 1024.0;
    let wall = round_wall([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], q);
    for (y, sure) in [
        (0.0, true),
        (0.6 * q, true),
        (-0.8 * q, true),
        (q - 1e-12, false),
    ] {
        let plane = Plane::new(frame([0.0, y, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]));
        let (ball, _) = on_a_great_ball(&wall, 2.0 * PI);
        let cut = |s: &Surface| height(s, &ball, 1e-5).unwrap().1.unwrap();
        let (c1, c2) = (cut(&wall), cut(&Surface::Plane(plane)));
        for side in [1.0, -1.0] {
            let old = Vec3::new(1.0, 0.0, side);
            let want = side * ((q - y) * (q + y)).sqrt();
            for two in [[&c1, &c2], [&c2, &c1]] {
                let (p, by) = corner(two, &ball, old).unwrap();
                let off = (p.y - y).abs().max((p.z - want).abs());
                assert!(off <= by + 1e-15, "{y}: {off} {by}");
                assert_eq!(by < 1e-8, sure, "{y}: {by}");
            }
        }
    }
}
