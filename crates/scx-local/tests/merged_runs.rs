// Written for solidcorex. Apache-2.0.
//! #652: a vertex carries a list of the crossings that run beside it, and one merged into another
//! brings its own along. An operation that merges many reads those lists on its budget: the list of
//! the vertex that stays once, however many bring it a run, and one that is brought run by run,
//! whether any of it is kept or not.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common::{doc, mm};

use core::f64::consts::TAU;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Changes, CrossingRun, FaceId, VertexId};
use scx_local::{DraftAngle, LocalError, delete_faces, draft_faces};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Plane, Surface};

/// Run `i` of a crossing at `at`, each `i` of a pair of walls of its own.
fn run(at: Point3, i: u32) -> CrossingRun {
    let wall = |x: f64, r: f64| {
        let f = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        Cylinder::new(f, mm(r), Sense::Forward).unwrap()
    };
    CrossingRun::new(at, [wall(0.0, 5.0), wall(f64::from(i), 4.0)], mm(1e-4)).unwrap()
}

/// `b` with `runs` of its vertices' lists: how many, from which number on, and where.
fn with_runs(b: &Brep, runs: &[(VertexId, u32, u32, Point3)]) -> Brep {
    let mut d = b.edit();
    for &(v, n, from, at) in runs {
        let list = (from..from + n).map(|i| run(at, i)).collect();
        d.vertex_mut(v).unwrap().set_crossing_runs(list);
    }
    d.finish(&doc()).unwrap().0
}

/// The least grant `op` ends on without running out; a unit less does.
fn least(op: impl Fn(&mut PlainCx) -> Result<(), LocalError>) -> u64 {
    let on = |limit| match op(&mut PlainCx::with_budget(limit)) {
        Ok(()) => true,
        Err(e) => {
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
            false
        }
    };
    let (mut short, mut enough) = (0, 1 << 20);
    assert!(on(enough) && !on(short));
    while enough - short > 1 {
        let mid = short.midpoint(enough);
        if on(mid) { enough = mid } else { short = mid }
    }
    enough
}

/// Where the vertex that stays stands when the others are merged into it.
#[derive(Clone, Copy)]
enum Merged {
    BeforeItMoves,
    OnceMoved,
}

/// What `op` of `b` pays for the lists of `many` vertices and of the one they go into.
fn pays_once(
    b: &Brep,
    op: impl Fn(&Brep, &mut PlainCx) -> Result<(Brep, Changes), LocalError>,
    (many, merged): (u32, Merged),
) {
    let (plain, changes) = op(b, &mut PlainCx::new()).unwrap();
    let all = changes.vertices.merged.iter();
    let one = all.max_by_key(|m| m.absorbed.len()).unwrap();
    let (keep, gone) = (one.survivor, &one.absorbed);
    assert_eq!(gone.len(), many as usize);
    let stood = match merged {
        Merged::BeforeItMoves => b,
        Merged::OnceMoved => &plain,
    };
    let place = stood.vertex(keep).unwrap().point();
    let aside = Point3::new(1.0, 2.0, 3.0);

    // the least grant with `old` runs on the vertex that stays and `each` brought by every other
    // one, and the runs that vertex has after
    let grant = |old: u32, each: u32, at: Point3| {
        let brought = gone.iter().zip(0..).map(|(&v, i)| (v, each, i * each, at));
        let runs: Vec<_> = brought.chain([(keep, old, 1_000_000, aside)]).collect();
        let b = with_runs(b, &runs);
        let made = op(&b, &mut PlainCx::new()).unwrap().0;
        assert_eq!(made.vertices().count(), plain.vertices().count());
        let left = made.vertex(keep).unwrap().crossing_runs().len();
        (least(|p| op(&b, p).map(|_| ())), left)
    };
    // so many old runs that what the grant goes on is the merges
    let n = 20_000;
    let [one, two] = [n, 2 * n].map(|old| grant(old, 1, place));
    assert_eq!(
        two.0 - one.0,
        u64::from(n),
        "{many} hits read {n} runs once"
    );
    assert_eq!([one.1, two.1], [n + many, 2 * n + many].map(|x| x as usize));
    // none of the place: each is read, and the list of the vertex that stays is not
    let each = n / many;
    let [one, two, old] =
        [(n, each), (n, 2 * each), (2 * n, each)].map(|(a, b)| grant(a, b, aside));
    assert_eq!(two.0 - one.0, u64::from(each * many));
    assert_eq!(old.0, one.0);
    assert_eq!([one.1, two.1, old.1], [n, n, 2 * n].map(|x| x as usize));
}

/// A round post of radius 5 and height 10, its wall in `n` pieces.
fn post(n: u32) -> Brep {
    let on = |k: u32| {
        let (s, c) = fmath::sin_cos(TAU * f64::from(k % n) / f64::from(n));
        Point2::new(5.0 * c, 5.0 * s)
    };
    let arc = |k| Segment::arc(Point2::new(0.0, 0.0), on(k), on(k + 1), Sense::Forward);
    let region = Region::new((0..n).map(arc).collect(), vec![], doc().resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(10.0));
    scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// A post in twelve pieces drafted to a point: the eleven other ends of its top go into one.
#[test]
fn a_draft_to_a_point_reads_the_tips_runs_once() {
    let post = post(12);
    let round = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
    let walls: Vec<FaceId> = (post.faces().filter(round))
        .map(scx_brep::Face::id)
        .collect();
    let base = Plane::new(Frame::WORLD);
    let cone = |b: &Brep, p: &mut PlainCx| {
        let slope = DraftAngle::FromPull(fmath::atan(0.5));
        let done = draft_faces(b, &walls, &base, UnitVec3::Z, slope, &mut p.cx(&doc()))?;
        Ok((done.body, done.changes))
    };
    pays_once(&post, cone, (11, Merged::OnceMoved));
}

/// A cylinder with a flat rim off its edge, both rims of that in eight arcs, given its edge back:
/// all their other vertices go into one.
#[test]
fn a_deleted_ring_reads_its_corners_runs_once() {
    let on = |x: f64, z: f64| Point2::new(x, z);
    let profile = [
        on(0.0, 0.0),
        on(5.0, 0.0),
        on(5.0, 9.0),
        on(4.0, 10.0),
        on(0.0, 10.0),
    ];
    let sides = (0..5)
        .map(|k| Segment::line(profile[k], profile[(k + 1) % 5]))
        .collect();
    let region = Region::new(sides, vec![], doc().resolution()).unwrap();
    // the region's y up the axis
    let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let turn = scx_make::Turn::Full;
    let whole = scx_make::revolve(&region, &frame, turn, &mut PlainCx::new().cx(&doc()));
    let whole = whole.unwrap().body;
    let cone = |b: &Brep| {
        let mut all = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cone(_)));
        all.next().unwrap().id()
    };
    let rims: Vec<_> = (whole.face(cone(&whole)).unwrap().uses())
        .map(scx_brep::Use::edge)
        .filter(|e| e.start().id() == e.end().id())
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(rims.len(), 2);
    let mut d = whole.edit();
    for rim in rims {
        let mut rest = rim;
        for k in 1..8 {
            let scx_brep::EdgeShape::Curve { interval, .. } = whole.edge(rim).unwrap().shape()
            else {
                panic!("a rim is a circle")
            };
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 8.0;
            rest = d.split_edge(rest, t).unwrap().1;
        }
    }
    let split = d.finish(&doc()).unwrap().0;
    let gone = cone(&split);
    let healed = |b: &Brep, p: &mut PlainCx| {
        let done = delete_faces(b, &[gone], &mut p.cx(&doc()))?;
        Ok((done.body, done.changes))
    };
    // both rims go into one vertex of the edge given back
    pays_once(&split, healed, (15, Merged::BeforeItMoves));
}
