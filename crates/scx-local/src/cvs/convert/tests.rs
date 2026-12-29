// Written for solidcorex. Apache-2.0.
//! What [`super::plans`] has read when its grant ends or a stop comes, and [`super::on_plane`] on a
//! plane whose origin is far out.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use super::*;
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::{Bound, Span};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::Net;
use scx_planar::{Region, Segment};
use scx_surface::{Extrusion, Procedural};
use std::sync::{Mutex, PoisonError};
use std::thread::{ThreadId, current};

/// A read [`super::plan`] pays for first.
#[derive(Clone, Copy)]
pub(super) enum Read {
    /// A loop of the face, counted as it is reached.
    Loop,
    /// The net's form and sheet.
    Net,
    /// The uv box.
    Box,
    /// The image over it.
    Image,
}

/// What a test counts on its thread.
struct Count {
    on: ThreadId,
    /// Loops, nets, boxes, images.
    reads: [usize; 4],
    /// The charges of the uv box's enclosures: one a part, or one for a box read before.
    parts: usize,
    /// The part whose charge finds a stop set, and the stop.
    fuse: Option<(usize, Arc<Stop>)>,
}

/// The counts of the tests that count, by thread.
static READS: Mutex<Vec<Count>> = Mutex::new(Vec::new());

/// Counts `read` for the test on this thread, if it counts.
pub(super) fn reached(read: Read) {
    let mut all = READS.lock().unwrap_or_else(PoisonError::into_inner);
    let here = current().id();
    if let Some(n) = all.iter_mut().find(|n| n.on == here) {
        n.reads[read as usize] += 1;
    }
}

/// Counts a charge of the uv box's walk, and sets the stop where it is the fuse's.
pub(super) fn reached_part() {
    let mut all = READS.lock().unwrap_or_else(PoisonError::into_inner);
    let here = current().id();
    if let Some(n) = all.iter_mut().find(|n| n.on == here) {
        n.parts += 1;
        if let Some((at, stop)) = &n.fuse
            && *at == n.parts
        {
            stop.set();
        }
    }
}

/// Starts this thread's count at nothing.
fn count_from_here(fuse: Option<(usize, Arc<Stop>)>) {
    let mut all = READS.lock().unwrap_or_else(PoisonError::into_inner);
    let here = current().id();
    all.retain(|n| n.on != here);
    all.push(Count {
        on: here,
        reads: [0; 4],
        parts: 0,
        fuse,
    });
}

/// What this thread has counted: the reads, and the parts of the uv box.
fn counted() -> ([usize; 4], usize) {
    let all = READS.lock().unwrap_or_else(PoisonError::into_inner);
    let here = current().id();
    let n = all.iter().find(|n| n.on == here).unwrap();
    (n.reads, n.parts)
}

/// The plan of `face` on a budget of `limit` units: the units spent, or `None` where they ran out,
/// and the reads reached (loops, nets, boxes, images).
fn planned(body: &Brep, face: FaceId, limit: u64) -> (Option<u64>, [usize; 4]) {
    count_from_here(None);
    let doc = Document::default();
    let mut budget = Budget::new(limit);
    let mut own = PlainCx::with_budget(limit);
    let got = plans(body, [face].into_iter(), &mut budget, &mut own.cx(&doc));
    let spent = match got {
        Ok(_) => Some(budget.used()),
        Err(e) if e.kind() == ErrorKind::Exhausted => None,
        Err(e) => panic!("{e}"),
    };
    (spent, counted().0)
}

/// The least grant, at most `most`, that reaches the read `k` of [`planned`]'s count.
fn first_at(body: &Brep, face: FaceId, k: usize, most: u64) -> u64 {
    let (mut lo, mut hi) = (0, most);
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if planned(body, face, mid).1[k] > 0 {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    lo
}

fn plain() -> Frame {
    let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    Frame::new(Point3::ORIGIN, z, x).unwrap()
}

/// A plate with 400 holes. A grant of ten units past the pick reaches a few loops of its top's 401
/// and nothing after; one unit short of its box's price no box is read, one short of its image's
/// no image is made.
#[test]
fn a_face_of_many_loops_is_left_where_the_grant_ends() {
    let doc = Document::default();
    let p = Point2::new;
    let [a, b, c, d] = [p(0.0, 0.0), p(80.0, 0.0), p(80.0, 80.0), p(0.0, 80.0)];
    let outer = [(a, b), (b, c), (c, d), (d, a)].map(|(s, e)| Segment::line(s, e));
    let holes = (0..400)
        .map(|k| {
            let (x, y) = (f64::from(4 * (k % 20) + 2), f64::from(4 * (k / 20) + 2));
            let start = p(x + 1.0, y);
            vec![Segment::circle_seamed_at(p(x, y), 1.0, start, Sense::Forward).unwrap()]
        })
        .collect();
    let region = Region::new(outer.to_vec(), holes, doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
    let m = scx_make::extrude(&region, &plain(), span, &mut PlainCx::new().cx(&doc)).unwrap();
    let top = m.faces.end;

    let (all, reads) = planned(&m.body, top, u64::MAX);
    assert_eq!(reads, [401, 1, 1, 1]);
    let (none, reads) = planned(&m.body, top, 11);
    assert_eq!(none, None);
    assert!(reads[0] <= 6 && reads[1..] == [0; 3], "{reads:?}");
    for k in [2, 3] {
        let first = first_at(&m.body, top, k, all.unwrap());
        assert_eq!(planned(&m.body, top, first).1[k], 1);
        let (short, reads) = planned(&m.body, top, first - 1);
        assert_eq!((short, reads[k]), (None, 0));
    }
}

/// An extruded spline of 4,000 points, a face of four edges on a net of 8,000. Whole, its net is
/// made; cut to an L in uv, its image. Either is paid before it is made: one unit short, it is
/// not reached.
#[test]
fn a_large_conversion_is_paid_before_it_is_made() {
    let doc = Document::default();
    let n = 4000_u32;
    let last = f64::from(n - 1);
    let points = (0..n)
        .map(|i| [0.01 * f64::from(i), 0.0, 0.0])
        .collect::<Vec<_>>();
    let mut knots = vec![0.0];
    knots.extend((0..n).map(f64::from));
    knots.push(last);
    let spline = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
    let along = Extent1d::new(0.0, last).unwrap();
    let up = Extent1d::new(0.0, 1.0).unwrap();
    let height = Vec3::new(0.0, 0.0, 10.0);
    let e = Extrusion::new(&Curve::Nurbs(Arc::new(spline)), along, height, up).unwrap();
    let wall = Surface::Procedural(Arc::new(Procedural::new(e).unwrap()));
    let p = Point2::new;
    let [a, b, c] = [p(0.0, 0.0), p(last, 0.0), p(last, 0.5)];
    let [d, e, f] = [p(0.5 * last, 0.5), p(0.5 * last, 1.0), p(0.0, 1.0)];
    let cut = [(a, b), (b, c), (c, d), (d, e), (e, f), (f, a)].map(|(s, e)| Segment::line(s, e));
    let cut = Region::new(cut.to_vec(), vec![], doc.resolution()).unwrap();
    for (bound, k, want) in [
        (
            Bound::Box(Extent2d::from_intervals(along, up)),
            1,
            [1, 1, 0, 0],
        ),
        (Bound::Region(cut), 3, [1, 1, 1, 1]),
    ] {
        // made on the wall's image, which has its parameters; then put on the wall itself
        let m = scx_make::face(&wall, &bound, &mut PlainCx::new().cx(&doc)).unwrap();
        let mut draft = m.body.edit();
        draft.face_mut(m.faces).unwrap().surface = wall.clone();
        let (body, _) = draft.finish(&doc).unwrap();
        let (all, reads) = planned(&body, m.faces, u64::MAX);
        assert_eq!(reads, want);
        let first = first_at(&body, m.faces, k, all.unwrap());
        assert!(first > 2 * u64::from(n), "{first}");
        let (short, reads) = planned(&body, m.faces, first - 1);
        assert_eq!((short, reads[k]), (None, 0));
    }
}

/// A thin strip between a wave of three cubics, each `3 size` long, and the same wave `gap` above it,
/// on a plane.
fn wave(size: f64, gap: f64) -> scx_make::Made<FaceId> {
    let doc = Document::default();
    let p = Point2::new;
    let piece = |k: u32, up: f64| {
        let x = 3.0 * f64::from(k);
        [
            p(size * x, up),
            p(size * (x + 1.0), up + size),
            p(size * (x + 2.0), up - size),
            p(size * (x + 3.0), up),
        ]
    };
    let mut sides = (0..3)
        .map(|k| {
            let [a, b, c, d] = piece(k, 0.0);
            Segment::cubic(a, b, c, d)
        })
        .collect::<Vec<_>>();
    sides.push(Segment::line(p(9.0 * size, 0.0), p(9.0 * size, gap)));
    sides.extend((0..3).rev().map(|k| {
        let [a, b, c, d] = piece(k, gap);
        Segment::cubic(d, c, b, a)
    }));
    sides.push(Segment::line(p(0.0, gap), p(0.0, 0.0)));
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let plane = Surface::Plane(Plane::new(plain()));
    let bound = Bound::Region(region);
    scx_make::face(&plane, &bound, &mut PlainCx::new().cx(&doc)).unwrap()
}

/// The strip's six curves are cut 64 times a part and then halved further before its area shows its
/// sign. Each part is paid for before it is enclosed: on a face read for the first time a grant that
/// ends on the way, or a stop set there, ends the walk at that part, with no image made and nothing
/// kept, so the next read walks it whole again. A face read before is charged the same at once.
#[test]
fn a_thin_faces_box_is_paid_for_part_by_part() {
    // four boxes a curve; its parts at each of the eight cuts, and the last cut's once more
    const UNIFORM: usize = 6 * 4 * (1 + 1 + 1 + 2 + 4 + 8 + 16 + 32 + 64 + 64);
    let run = |m: &scx_make::Made<FaceId>, limit: u64| {
        let (spent, reads) = planned(&m.body, m.faces, limit);
        (spent, reads, counted().1)
    };
    let (size, gap) = (200.0, 4e-5);
    let m = wave(size, gap);
    let (all, reads, parts) = run(&m, u64::MAX);
    let all = all.unwrap();
    assert_eq!(reads, [1, 1, 1, 1]);
    assert!(parts > UNIFORM, "{parts} {UNIFORM}");
    let warm = (Some(all), reads, 1);
    assert_eq!(run(&m, u64::MAX), warm);
    assert_eq!(run(&m, all), warm);

    // the last two end in the rounds after the cuts
    for paid in [1, UNIFORM / 2, UNIFORM + 1, parts - 1000] {
        let grant = all - (parts - paid) as u64;
        assert_eq!(run(&m, grant), (None, [1, 1, 1, 0], 1), "{grant}");
        let cold = wave(size, gap);
        let (spent, reads, some) = run(&cold, grant);
        assert_eq!((spent, reads), (None, [1, 1, 1, 0]), "{grant}");
        assert!(paid <= some && some < parts, "{grant}: {some}");
        // nothing of it was kept
        assert_eq!(run(&cold, all), (Some(all), [1, 1, 1, 1], parts), "{grant}");
    }
    for at in [1, UNIFORM / 2, UNIFORM + 1, parts] {
        let (doc, stop, cold) = (Document::default(), Arc::new(Stop::new()), wave(size, gap));
        count_from_here(Some((at, Arc::clone(&stop))));
        let mut own = PlainCx::new();
        let mut cx = own.cx_stopping(&doc, &stop);
        let one = [cold.faces].into_iter();
        let got = plans(&cold.body, one, &mut Budget::unlimited(), &mut cx);
        assert!(matches!(got, Err(LocalError::Stopped)), "{at}");
        assert_eq!(counted(), ([1, 1, 1, 0], at));
        assert_eq!(run(&cold, all), (Some(all), [1, 1, 1, 1], parts), "{at}");
    }
}

/// The bilinear net on the points `(k + 2^-19, k, z)`, each `2^-19 / sqrt 2` off the plane `x = y`:
/// with the plane's origin at zero, and slid in the plane to `(2^36, 2^36, 0)`, from where
/// `k + 2^-19` and `k` round to one distance, every point is put on the plane.
#[test]
fn a_net_off_a_plane_whose_origin_is_far_out_is_put_on_it() {
    let (step, far) = (1.0 / 524_288.0, 68_719_476_736.0);
    let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let at = [(0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 1.0)];
    let points = at.map(|(k, z)| [k + step, k, z]).to_vec();
    let net = Net::new(2, 2, points).unwrap();
    let net = Arc::new(NurbsSurface::new(line(), line(), net, None).unwrap());
    for o in [0.0, far] {
        let (n, x) = (Vec3::new(1.0, -1.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let plane = Plane::new(Frame::new(Point3::new(o, o, 0.0), n, x).unwrap());
        let stored = on_plane(&net, &plane).unwrap().unwrap();
        let places = [(0, 0), (0, 1), (1, 0), (1, 1)];
        for ((i, j), (k, z)) in places.into_iter().zip(at) {
            let &[x, y, up] = stored.points().get(i, j).unwrap();
            let mid = k + 0.5 * step;
            assert!((x - mid).abs() <= 4.0 * f64::EPSILON, "{o}: {x} {mid}");
            assert!((y - mid).abs() <= 4.0 * f64::EPSILON, "{o}: {y} {mid}");
            assert_eq!(up, z);
        }
    }
}

/// Points near `(2^36, 2^36, 2^36)` off a plane leaning `2^-54` from `x = y`: a few millionths, less
/// than the doubles there can show. They stay where they are, but the net counts as moved, so its
/// edges are proved and not taken as exact.
#[test]
fn a_height_too_small_to_store_still_counts_as_moved() {
    let (far, lean) = (68_719_476_736.0, 0.25 * f64::EPSILON);
    let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = [(0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 1.0)]
        .map(|(k, z)| [far + k, far + k, far + z])
        .to_vec();
    let net = Net::new(2, 2, points).unwrap();
    let net = Arc::new(NurbsSurface::new(line(), line(), net, None).unwrap());
    let (n, x) = (Vec3::new(1.0, -1.0, lean), Vec3::new(0.0, 0.0, 1.0));
    let plane = Plane::new(Frame::new(Point3::new(0.0, 0.0, 0.0), n, x).unwrap());
    let stored = on_plane(&net, &plane).unwrap();
    let stored = stored.expect("a height that is not zero is told");
    assert_eq!(stored.points(), net.points());
}

/// A stop that comes while the plans are made, which a caller's thread sets: here the list of picks
/// sets it as it is read. Set after the first face's plan, the stop ends the work at the next pick, whether that is
/// another face or the first again; unset, both picks are planned.
#[test]
fn a_stop_during_the_plans_ends_them_at_the_next_pick() {
    let doc = Document::default();
    let mut own = PlainCx::new();
    let z = plain();
    let (r, h) = (Length::from_mm(5.0), Length::from_mm(10.0));
    let m = scx_make::cylinder(&z, r, h, &mut own.cx(&doc)).unwrap();
    for next in [m.faces.top, m.faces.wall] {
        for set in [false, true] {
            let stop = Stop::new();
            let mut cx = own.cx_stopping(&doc, &stop);
            let picks = [m.faces.wall, next].into_iter().enumerate().map(|(k, f)| {
                if set && k == 1 {
                    stop.set();
                }
                f
            });
            let got = plans(&m.body, picks, &mut Budget::unlimited(), &mut cx);
            match got {
                Err(e) => assert!(set && e == LocalError::Stopped, "{e}"),
                Ok(plans) => {
                    assert!(!set);
                    assert_eq!(plans.len(), if next == m.faces.wall { 1 } else { 2 });
                }
            }
        }
    }
}
