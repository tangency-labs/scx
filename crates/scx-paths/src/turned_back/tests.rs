// Written for solidcorex. Apache-2.0.
//! The proof that a leaning profile's walls keep clear (PF6369): which ends of an outline join,
//! a path that leaves its plane by its coordinates' rounding, and the work it is charged.
#![allow(clippy::unwrap_used)]

use scx_curve::PropertyError;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

use super::{Standing, clear};
use crate::space_path::{PathSeg, SpaceBezier};

const ZONE: f64 = 1e-6;

/// The bow of two cubics through (0, 0), (1, 5), (0, 10) in the plane `y = height`, tightest
/// (radius 25/3) half way, its second control point `off` that plane.
fn bow(height: f64, off: f64) -> Vec<PathSeg> {
    let at = |x: f64, k: f64, off: f64| Point3::new(x, height + off, 5.0 * k / 3.0);
    [
        [
            at(0.0, 0.0, 0.0),
            at(0.5, 1.0, off),
            at(1.0, 2.0, 0.0),
            at(1.0, 3.0, 0.0),
        ],
        [
            at(1.0, 3.0, 0.0),
            at(1.0, 4.0, 0.0),
            at(0.5, 5.0, 0.0),
            at(0.0, 6.0, 0.0),
        ],
    ]
    .into_iter()
    .map(|c| PathSeg::Bezier(SpaceBezier::cubic(c).unwrap()))
    .collect()
}

/// The runs of lines through `points`, their heights along the bow's plane's normal.
fn chain(points: &[[f64; 2]]) -> Vec<Segment> {
    points
        .windows(2)
        .map(|w| {
            let [a, b] = [w[0], w[1]].map(|[x, y]| Point2::new(x, y));
            Segment::line(a, b)
        })
        .collect()
}

fn standing(
    segs: &[PathSeg],
    outline: &[Segment],
    closed: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Standing, PropertyError> {
    // the profile lies on `z = 0`, its own y along the world's
    let plane = Frame::new(segs[0].start(), Vec3::Z, Vec3::X).unwrap();
    asked(
        segs,
        (outline, closed, &plane),
        Some((0, 1.0)),
        budget,
        stop,
    )
}

/// The proof asked for `outline` in `plane`, along an open path.
fn asked(
    segs: &[PathSeg],
    (outline, closed, plane): (&[Segment], bool, &Frame),
    tight: Option<(usize, f64)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Standing, PropertyError> {
    let normal = crate::bend::one_plane(segs).unwrap().as_vec();
    let t0 = segs[0].tangents().unwrap().0.normalized().unwrap().as_vec();
    clear(
        segs,
        (&[outline], closed, plane),
        normal,
        (segs[0].start(), t0),
        tight,
        (ZONE, false),
        budget,
        stop,
    )
}

fn free(segs: &[PathSeg], outline: &[Segment]) -> Standing {
    standing(segs, outline, false, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// An open chain whose first run rises at `x = -14` from the height `from`, and whose last
/// rises at `x = -12` to 0.9. The tracks of those two places cross in the bow, and no other
/// two of the chain's at one height do.
fn hook(from: f64) -> Vec<Segment> {
    chain(&[
        [-14.0, from],
        [-14.0, 1.5],
        [0.0, 2.0],
        [0.0, -1.0],
        [-6.0, -1.5],
        [-12.0, 0.0],
        [-12.0, 0.9],
    ])
}

/// An open chain's last run does not go on to its first: where both rise through the same
/// heights, points of one height are two points, and here their walls cross. With the first
/// starting over the last's end, the walls share no height and keep clear.
#[test]
fn an_open_chain_s_ends_do_not_join() {
    let path = bow(0.0, 0.0);
    assert_ne!(free(&path, &hook(0.2)), Standing::Clear);
    assert_eq!(free(&path, &hook(1.0)), Standing::Clear);
}

/// A path 1e10 off the origin may leave its plane by 7e-5 and still be read as in it. Two walls
/// whose heights are 2e-5 apart keep clear on the path in the plane; one control point 6.1e-5
/// off it moves them by more than that, and they are not proved clear. Walls 1e-2 apart are.
#[test]
fn heights_closer_than_the_path_leaves_its_plane_prove_nothing() {
    let (far, off) = (1e10, scx_num::fmath::powi(2.0, -14));
    assert_eq!(free(&bow(far, 0.0), &hook(0.9 + 2e-5)), Standing::Clear);
    assert_ne!(free(&bow(far, off), &hook(0.9 + 2e-5)), Standing::Clear);
    assert_eq!(free(&bow(far, off), &hook(0.91)), Standing::Clear);
}

/// A polygon of `n` sides round the path.
fn polygon(n: u32) -> Vec<Segment> {
    let points: Vec<[f64; 2]> = (0..=n)
        .map(|i| {
            let a = core::f64::consts::TAU * f64::from(i % n) / f64::from(n);
            [9.0 * scx_num::fmath::cos(a), 9.0 * scx_num::fmath::sin(a)]
        })
        .collect();
    chain(&points)
}

/// The proof's work is the operation's: a budget that runs out in it, or a stop, ends the
/// operation, at the unit it comes at, however many sides there are; and more pairs of sides
/// than the search takes are not begun.
#[test]
fn the_proof_is_charged_and_stopped() {
    let path = bow(0.0, 0.0);
    for (sides, limit) in [(10_000, 100), (300, 100), (300, 1_000), (300, 50_000)] {
        let outline = polygon(sides);
        let mut budget = Budget::new(limit);
        let e = standing(&path, &outline, true, &mut budget, &Stop::new()).unwrap_err();
        assert!(
            matches!(e, PropertyError::Exhausted(x) if x.limit == limit),
            "{sides} sides, {limit}: {e:?}"
        );
        // the last charge alone is over: a side each at the start, a few units a pair after
        assert!(
            budget.used() <= limit + u64::from(sides),
            "{sides}: {budget:?}"
        );
        let stop = Stop::new();
        stop.set();
        let e = standing(&path, &outline, true, &mut Budget::unlimited(), &stop).unwrap_err();
        assert_eq!(e, PropertyError::Stopped);
    }
    let mut budget = Budget::unlimited();
    let found = standing(&path, &polygon(10_000), true, &mut budget, &Stop::new());
    assert_eq!(found, Ok(Standing::Undecided(None)));
    assert_eq!(budget.used(), 10_000);
}

/// A wave of `n` cubics along x in the plane `z = height`, each turning half a turn or less, the
/// second control point of the last `off` that plane.
fn wave(n: u32, height: f64, off: f64) -> Vec<PathSeg> {
    (0..n)
        .map(|i| {
            let (x, up) = (20.0 * f64::from(i), if i % 2 == 0 { 0.0 } else { 10.0 });
            let last = if i + 1 == n { off } else { 0.0 };
            let at = |dx: f64, y: f64, z: f64| Point3::new(x + dx, y, height + z);
            let c = [
                at(0.0, up, 0.0),
                at(10.0, up, 0.0),
                at(10.0, 10.0 - up, last),
                at(20.0, 10.0 - up, 0.0),
            ];
            PathSeg::Bezier(SpaceBezier::cubic(c).unwrap())
        })
        .collect()
}

/// A rectangle `w` wide each way of the wave's start and `h` high each way.
fn bar(w: f64, h: f64) -> Vec<Segment> {
    chain(&[[-w, -h], [w, -h], [w, h], [-w, h], [-w, -h]])
}

/// The plane at the start of `segs`, square to its tangent but for the angles `turn` about the
/// path's plane's normal and `lean` out of it.
fn across(segs: &[PathSeg], turn: f64, lean: f64) -> Frame {
    use scx_num::fmath::{cos, sin};
    let z = Vec3::new(cos(turn) * cos(lean), sin(turn) * cos(lean), sin(lean));
    let x = Vec3::new(-sin(turn), cos(turn), 0.0);
    Frame::new(segs[0].start(), z, x).unwrap()
}

/// The flat strip a profile square to its path sweeps, or one that leans out of the path's plane or
/// along it, is told apart from itself where no section turns back; a profile that reaches past
/// a bend's centre is not, nor is one whose sections stand nearly along the plane on a path that
/// leaves it.
#[test]
fn a_strip_that_runs_on_is_clear() {
    // the wave's tightest radius is 10.42
    let of = |path: &[PathSeg], [w, h]: [f64; 2], turn: f64, lean: f64| {
        let plane = across(path, turn, lean);
        asked(
            path,
            (&bar(w, h), true, &plane),
            None,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let path = wave(6, 0.0, 0.0);
    for (size, turn, lean) in [
        ([7.0, 30.0], 0.0, 0.0),
        ([7.0, 30.0], 0.2, 0.0),
        // leaning out of the plane, a high one stands far ahead of its place on the path
        ([5.0, 4.0], 0.0, 0.5),
        ([5.0, 4.0], 0.0, -1.2),
    ] {
        assert_eq!(
            of(&path, size, turn, lean),
            Standing::Clear,
            "{turn} {lean}"
        );
    }
    assert_ne!(of(&path, [10.6, 30.0], 0.0, 0.0), Standing::Clear);
    // 6.1e-5 out of the plane, 1e10 from the origin: the heights stray, and move a section that
    // leans by `asin(1 - 5e-11)` ten thousand times as far along the plane
    let far = wave(6, 1e10, scx_num::fmath::powi(2.0, -14));
    assert_eq!(of(&far, [7.0, 30.0], 0.0, 0.0), Standing::Clear);
    assert_ne!(
        of(&far, [7.0, 1e-3], 0.0, core::f64::consts::FRAC_PI_2 - 1e-5),
        Standing::Clear
    );
}

/// The strip's proof is paid before it reads and polled as it goes: whatever is granted, it
/// ends within one look over the path of it, and a stop that comes late ends it too.
#[test]
fn the_strip_is_charged_and_stopped() {
    let path = wave(40, 0.0, 0.0);
    let plane = across(&path, 0.0, 0.0);
    let outline = bar(7.0, 30.0);
    let ask = |budget: &mut Budget, stop: &Stop| {
        asked(&path, (&outline, true, &plane), None, budget, stop)
    };
    let mut whole = Budget::unlimited();
    assert_eq!(ask(&mut whole, &Stop::new()), Ok(Standing::Clear));
    // the path is read in 16 parts a piece, or closer
    let look = 1 + 40 * 16;
    for part in 0..64 {
        let limit = whole.used() * part / 64;
        let mut budget = Budget::new(limit);
        let e = ask(&mut budget, &Stop::new()).unwrap_err();
        assert!(matches!(e, PropertyError::Exhausted(x) if x.limit == limit));
        assert!(budget.used() <= limit + 4 * look, "{limit}: {budget:?}");
    }
    let stop = Stop::new();
    std::thread::scope(|s| {
        s.spawn(|| {
            std::thread::sleep(core::time::Duration::from_millis(5));
            stop.set();
        });
        // over and over until the stop comes, wherever in the proof that is
        let ended = loop {
            match ask(&mut Budget::unlimited(), &stop) {
                Ok(found) => assert_eq!(found, Standing::Clear),
                Err(e) => break e,
            }
        };
        assert_eq!(ended, PropertyError::Stopped);
    });
}
