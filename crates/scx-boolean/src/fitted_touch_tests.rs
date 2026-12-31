// Written for solidcorex. Apache-2.0.
//! What a touch placed by the surfaces costs, and that a spent budget and a stop are its error.
#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Contact as HitContact, CurveSurfaceHit};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

use super::*;
use crate::BooleanOp;
use crate::contact::{on_the_face, placed_by_surfaces};
use crate::error::NurbsSite;

/// The radius of both holes.
const R: f64 = 1.2;

/// A rod out through the wall of the post, its axis at the height `z`.
fn rod(z: f64) -> Brep {
    rod_of(z, 30.0)
}

/// A rod from inside the post, `long` from 8 off its axis.
fn rod_of(z: f64, long: f64) -> Brep {
    let frame = Frame::new(Point3::new(0.0, 8.0, z), Vec3::Y, Vec3::X).unwrap();
    let [r, long] = [R, long].map(Length::from_mm);
    let made = made::cylinder(&frame, r, long, &Document::default());
    made.unwrap().body
}

/// A post of radius 20 with a hole cut under `Sample`.
fn holed() -> Brep {
    let doc = Document::default();
    let [r, high] = [20.0, 40.0].map(Length::from_mm);
    let post = made::cylinder(&Frame::WORLD, r, high, &doc).unwrap().body;
    less(&post, &rod(10.0))
}

fn less(a: &Brep, b: &Brep) -> Brep {
    let (doc, settings) = (
        Document::default(),
        Settings::new().with_proofs(Proofs::Sample),
    );
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    crate::boolean(a, b, BooleanOp::Subtract, cx).unwrap().body
}

/// Where the two holes of [`holed`] and `rod(10.0 + 2.0 * R)` touch in the wall.
const TOUCH: Point3 = Point3::new(0.0, 20.0, 10.0 + R);

/// The rim of the hole in `post` that passes the touch, its curve and the parameter nearest to it.
fn rim(post: &Brep) -> (Edge<'_>, &Curve, f64) {
    let near = |curve: &Curve| {
        let free = &mut Budget::unlimited();
        let foot = curve.invert_within(TOUCH, None, free, &Stop::new());
        let foot = foot.unwrap();
        (foot.foot().distance, foot.foot().at)
    };
    let rims = post.edges().filter_map(|e| match e.shape() {
        EdgeShape::Curve { curve, .. } if matches!(curve, Curve::Nurbs(_)) => Some((e, curve)),
        _ => None,
    });
    let (rim, curve) = rims
        .min_by(|a, b| near(a.1).0.total_cmp(&near(b.1).0))
        .unwrap();
    (rim, curve, near(curve).1)
}

/// The round wall of a rod.
fn wall(tool: &Brep) -> Face<'_> {
    let round = |s: &Surface| matches!(s, Surface::Cylinder(_));
    tool.faces().find(|f| round(f.surface())).unwrap()
}

/// [`placed`] for the rim of the hole in `post` against the wall of `tool`, asked `along` the rim from
/// the place nearest to the touch of two holes one over the other.
fn ask(
    post: &Brep,
    tool: &Brep,
    along: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placed>, BooleanError> {
    let ops = Operands { a: post, b: tool };
    let (rim, curve, t) = rim(post);
    let wall = wall(tool);
    let pairs: Vec<_> = post.faces().map(|f| (f.id(), wall.id())).collect();
    let touched = Touched::of(ops, &pairs);
    let by = (ops, Side::A, &touched);
    placed(by, rim, wall, (curve, t + along), 2e-5, budget, stop)
}

/// The touch is the one place of the two holes and the post, from a start beside it too. Every grant
/// short of what it takes ends the call as exhausted, and none is read as a touch that stays where it was;
/// a stop ends it as stopped.
#[test]
fn a_touch_is_paid_for_and_stopped() {
    let (post, tool) = (holed(), rod(10.0 + 2.0 * R));
    let mut all = Budget::unlimited();
    let got = ask(&post, &tool, 0.0, &mut all, &Stop::new());
    let at = got.unwrap().unwrap().at;
    assert!(at.distance(TOUCH) < 1e-12, "{at:?}");
    for limit in 0..all.used() {
        let got = ask(&post, &tool, 0.0, &mut Budget::new(limit), &Stop::new());
        assert!(
            matches!(got, Err(BooleanError::Exhausted { .. })),
            "{limit} of {}: {got:?}",
            all.used()
        );
    }
    let exact = &mut Budget::new(all.used());
    let got = ask(&post, &tool, 0.0, exact, &Stop::new());
    assert_eq!(got.unwrap().map(|x| x.at), Some(at));
    let stop = Stop::new();
    stop.set();
    let got = ask(&post, &tool, 0.0, &mut Budget::unlimited(), &stop);
    assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
}

/// A body no wall of which was read yet costs the same as one read before.
#[test]
fn a_cold_body_costs_what_a_warm_one_does() {
    let (post, tool) = (holed(), rod(10.0 + 2.0 * R));
    let used = || {
        let mut all = Budget::unlimited();
        let got = ask(&post, &tool, 0.0, &mut all, &Stop::new());
        assert!(got.unwrap().is_some());
        all.used()
    };
    assert_eq!(used(), used());
}

/// Two walls that cross where the rim is asked are put off by their normals: no closed form is read.
#[test]
fn walls_that_cross_are_put_off_by_their_normals() {
    let (post, across) = (holed(), rod(10.0 + R));
    let mut spent = Budget::unlimited();
    let got = ask(&post, &across, 0.0, &mut spent, &Stop::new());
    assert_eq!(got.unwrap(), None);
    assert!(spent.used() <= 4, "{}", spent.used());
}

/// The foot on a line stored as a net is searched on the call's budget. A search cut short is no answer.
#[test]
fn a_search_cut_short_is_the_call_s_error() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0, 4.0]);
    let bent = [
        [0.0, 0.0],
        [1.0, 2.0],
        [2.0, -1.0],
        [3.0, 2.0],
        [4.0, -1.0],
        [5.0, 0.0],
    ];
    let points = bent.map(|[x, y]| [x, y, 0.0]).to_vec();
    let line = NurbsCurve::new(knots.unwrap(), points, None).unwrap();
    let (line, from) = (Curve::Nurbs(Arc::new(line)), Point3::new(2.3, 0.4, 1.0));
    let mut all = Budget::unlimited();
    let foot = nearest(&line, from, &mut all, &Stop::new()).unwrap();
    assert!(foot.is_some() && all.used() > 2, "{foot:?} {}", all.used());
    for limit in 0..all.used() {
        let got = nearest(&line, from, &mut Budget::new(limit), &Stop::new());
        assert!(
            matches!(got, Err(BooleanError::Exhausted { .. })),
            "{limit}: {got:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    let got = nearest(&line, from, &mut Budget::unlimited(), &stop);
    assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
}

/// The boundary of the touched face is read once more for a touch the surfaces place: a unit an edge, paid
/// before the first is read.
#[test]
fn the_boundary_beside_a_touch_is_paid_for_by_its_edges() {
    let post = holed();
    let ed = post.edges().next().unwrap();
    let at = Placed {
        from: 0.0,
        at: Point3::new(0.0, 0.0, 5.0),
        uv: Point2::new(0.0, 0.0),
        foot: EdgeFoot {
            t: 0.0,
            point: Point3::new(0.0, 0.0, 5.0),
            distance: 0.0,
            owed: None,
        },
    };
    for n in [8_u32, 1024] {
        let corner = |i: u32| {
            let a = core::f64::consts::TAU * f64::from(i % n) / f64::from(n);
            Point2::new(50.0 * scx_num::fmath::cos(a), 50.0 * scx_num::fmath::sin(a))
        };
        let doc = Document::default();
        let sides = (0..n).map(|i| Segment::line(corner(i), corner(i + 1)));
        let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        let tool = made::extrude(&region, &Frame::WORLD, span, &doc).unwrap();
        let tool = tool.body;
        let top = tool.faces().max_by_key(|f| f.uses().count()).unwrap();
        let ops = Operands { a: &post, b: &tool };
        let touched = Touched::of_side(ops, Side::B, &[top.id()]);
        let ask = |budget: &mut Budget, stop: &Stop| {
            let on = (Side::A, ed);
            on_the_face(ops, &touched, on, top, at, (None, 1e-5), budget, stop)
        };
        let mut all = Budget::unlimited();
        assert!(ask(&mut all, &Stop::new()).is_ok());
        let edges = u64::from(n);
        assert!(
            (edges..=4 * edges).contains(&all.used()),
            "{n}: {}",
            all.used()
        );
        let short = ask(&mut Budget::new(edges - 1), &Stop::new());
        assert!(
            matches!(short, Err(BooleanError::Exhausted { .. })),
            "{short:?}"
        );
        let stop = Stop::new();
        stop.set();
        let ended = ask(&mut Budget::unlimited(), &stop);
        assert!(matches!(ended, Err(BooleanError::Cancelled)), "{ended:?}");
    }
}

/// The touches of the rim in `post` with the wall of `tool` found at `starts`, each so far along the rim from
/// the place of the touch, as the surfaces and the wall's trim place them: how far along the rim each is
/// left, and how many of them were placed.
fn placed_from(post: &Brep, tool: &Brep, starts: &[f64]) -> (Vec<f64>, usize) {
    let ops = Operands { a: post, b: tool };
    let (rim, curve, at) = rim(post);
    let wall = wall(tool);
    let pairs: Vec<_> = post.faces().map(|f| (f.id(), wall.id())).collect();
    let touched = Touched::of(ops, &pairs);
    let hits = starts.iter().map(|s| {
        let point = curve.point(at + s);
        let free = &mut Budget::unlimited();
        let (uv, ..) = surface_foot(wall, Side::B, point, free, &Stop::new()).unwrap();
        CurveSurfaceHit::Point {
            t: at + s,
            uv,
            point,
            contact: HitContact::Tangent,
        }
    });
    let by = (
        (ops, Side::A, &touched),
        rim,
        wall,
        (recorded(rim.accuracy()), 2e-5),
    );
    let free = &mut Budget::unlimited();
    let got = placed_by_surfaces(by, curve, hits.collect(), free, &Stop::new());
    let (hits, placed) = got.unwrap();
    let left = hits.iter().map(|h| match h {
        CurveSurfaceHit::Point { point, .. } => point.x,
        CurveSurfaceHit::Overlap { .. } => f64::NAN,
    });
    (left.collect(), placed.len())
}

/// The rod at the height `z` with a window in the underside of its wall, over the post's, from `x` to 4e-4
/// past it.
fn windowed(z: f64, x: f64) -> Brep {
    let corner = Frame::new(Point3::new(x, 19.0, 10.0), Vec3::Z, Vec3::X).unwrap();
    let sizes = [4e-4, 2.0, 1.5].map(Length::from_mm);
    let block = made::block(&corner, sizes, &Document::default()).unwrap();
    less(&rod(z), &block.body)
}

/// The surfaces place a touch without the wall's trim. Where a window in the wall, 4e-4 wide, holds the place, or
/// lies on the way there, the touch stays where it was found. Two on the one patch about the place are one
/// touch, whichever is read first.
#[test]
fn a_touch_is_not_moved_past_a_window_in_the_wall() {
    let post = holed();
    let height = 10.0 + 2.0 * R;
    let whole = rod(height);
    for starts in [[-1e-3, 1e-3], [1e-3, -1e-3]] {
        let (_, curve, at) = rim(&post);
        let found = starts.map(|s| curve.point(at + s).x);
        let (left, placed) = placed_from(&post, &windowed(height, -2e-4), &starts);
        assert_eq!((left.as_slice(), placed), (found.as_slice(), 0));
        // of a window on one side of the place, the touch found on that side
        let (left, placed) = placed_from(&post, &windowed(height, 1e-4), &starts);
        let &[on, stays] = left.as_slice() else {
            panic!("{left:?}")
        };
        assert!(on.abs() < 1e-9 && found.contains(&stays), "{left:?}");
        assert!(stays > 0.0 && placed == 1, "{left:?} {placed}");
        for tool in [windowed(height, 1e-2), whole.clone()] {
            let (left, placed) = placed_from(&post, &tool, &starts);
            let &[x] = left.as_slice() else {
                panic!("{left:?}")
            };
            assert!(x.abs() < 1e-9 && placed == 1, "{x} {placed}");
        }
    }
}

/// The wall alone, its rod ending where the holes touch: the rim there has one fin, so it ends the sheet and is
/// no seam. The touch stays where it was found.
#[test]
fn a_touch_is_not_placed_on_the_end_of_a_sheet() {
    let (post, doc) = (holed(), Document::default());
    let sheet = |long: f64| {
        let rod = rod_of(10.0 + 2.0 * R, long);
        let caps: Vec<_> = rod.faces().map(Face::id).collect();
        let round = wall(&rod).id();
        let mut d = rod.edit();
        for f in caps.into_iter().filter(|f| *f != round) {
            d.remove_face(f).unwrap();
        }
        // one shell on both sides, and nothing inside
        let rec = d.face_mut(round).unwrap();
        let [outer, inner] = rec.sides;
        rec.sides = [outer; 2];
        let inside = d.remove_shell(inner).unwrap();
        d.remove_region(inside.region).unwrap();
        d.finish(&doc).map_err(|u| u.cause).unwrap().0
    };
    let start = [1e-3];
    assert_eq!(placed_from(&post, &sheet(12.0), &start).1, 0);
    assert_eq!(placed_from(&post, &sheet(30.0), &start).1, 1);
}

/// `of` in each order.
fn orders<const N: usize>(of: [[f64; 6]; N]) -> Vec<Vec<[f64; 6]>> {
    let mut all = vec![Vec::new()];
    for x in of {
        let put = |o: &Vec<_>| {
            let at = |i| {
                let mut o = o.clone();
                o.insert(i, x);
                o
            };
            (0..=o.len()).map(at).collect::<Vec<_>>()
        };
        all = all.iter().flat_map(put).collect();
    }
    all
}

/// The line through the first three numbers in the direction of the others.
fn line([x, y, z, a, b, c]: [f64; 6]) -> Curve {
    let from = Point3::new(x, y, z);
    Curve::Line(scx_curve::Line::through(from, from + Vec3::new(a, b, c)).unwrap())
}

/// The foot of a line from the origin, read as well as a place of its coordinates is.
fn foot(l: [f64; 6]) -> (Place, Curve) {
    let at = Point3::new(l[0], l[1], l[2]);
    let (by, loose) = (at - Point3::ORIGIN, 1e-15);
    (Place { at, by, loose }, line(l))
}

/// What [`nearest_ones`] keeps of `lines` from the origin, in each order: how many, all at one x, and that x.
fn kept<const N: usize>(lines: [[f64; 6]; N]) -> Vec<Option<(usize, f64)>> {
    let of = |lines: Vec<[f64; 6]>| {
        let feet = lines.into_iter().map(foot).collect();
        match nearest_ones(feet, 1e-9) {
            Among::No => panic!("no line"),
            Among::Open => None,
            Among::One(kept) => {
                let x = kept[0].point(0.0).x;
                assert!(kept.iter().all(|c| c.point(0.0).x == x));
                Some((kept.len(), x))
            }
        }
    };
    orders(lines).into_iter().map(of).collect()
}

/// Of several lines the nearest is taken, with those as near at its place. Two as near at two places are
/// none. No order changes the answer: not where the odd one is farther by less than counts either.
#[test]
fn lines_as_near_are_no_answer_in_any_order() {
    let up = |x: f64| [x, 0.0, 0.0, 0.0, 0.0, 1.0];
    let leaning = |x: f64| [x, 0.0, 0.0, 0.0, 1.0, 1.0];
    let three = |x: f64| [up(x), up(-1e-6), leaning(-1e-6)];
    assert_eq!(kept(three(1e-6)), [None; 6]);
    assert_eq!(kept(three(1.0005e-6)), [None; 6]);
    assert_eq!(kept(three(1.002e-6)), [Some((2, -1e-6)); 6]);
    assert_eq!(kept([up(1.0005e-6), up(-1e-6)]), [None; 2]);
    assert_eq!(kept([up(2e-6), up(-1e-6)]), [Some((1, -1e-6)); 2]);
    // Each no farther than counts from the middle one, and the outer two farther from each other.
    let row = [-8e-10, 0.0, 8e-10].map(|y| [1e-6, y, 0.0, 0.0, 0.0, 1.0]);
    assert_eq!(kept(row), [None; 6]);
    assert_eq!(kept([row[0], row[1]]), [Some((2, 1e-6)); 2]);
    assert_eq!(nearest_ones(Vec::new(), 1e-9), Among::No);
}

/// Where the lines from `(0, y, 30)` along `(0, 1, lean)`, or up beside it for an infinite lean, cross the wall of
/// a post of radius 20, all of it raised by `up`, in each order.
fn crossed<const N: usize>(up: f64, y: f64, leans: [f64; N]) -> Vec<Among<Place>> {
    let at = Frame::new(Point3::new(0.0, 0.0, up), Vec3::Z, Vec3::X).unwrap();
    let [r, high] = [20.0, 40.0].map(Length::from_mm);
    let post = made::cylinder(&at, r, high, &Document::default())
        .unwrap()
        .body;
    let from = Point3::new(0.0, y, up + 30.0);
    let of = |lines: Vec<[f64; 6]>| {
        let lines: Vec<_> = lines.into_iter().map(line).collect();
        let free = &mut Budget::unlimited();
        let third = (wall(&post), Side::A);
        match one_crossing((&lines, from), third, 1e-5, free, &Stop::new()).unwrap() {
            Among::No => Among::No,
            Among::Open => Among::Open,
            Among::One(all) => {
                assert_eq!(all.len(), N);
                Among::One(all[one_place(&all, 1e-9).unwrap()])
            }
        }
    };
    let along = |z: f64| if z.is_finite() { [1.0, z] } else { [0.0, 1.0] };
    let lines = leans.map(|z| {
        let [b, c] = along(z);
        [0.0, y, up + 30.0, 0.0, b, c]
    });
    orders(lines).into_iter().map(of).collect()
}

/// The one place all of `all` are, to the last bit.
fn same(all: &[Among<Place>]) -> Point3 {
    let bits = |x: &Among<Place>| match x {
        Among::One(x) => [x.at.x, x.at.y, x.at.z].map(f64::to_bits),
        _ => panic!("{x:?}"),
    };
    assert!(all.iter().all(|x| bits(x) == bits(&all[0])), "{all:?}");
    let [x, y, z] = bits(&all[0]).map(f64::from_bits);
    Point3::new(x, y, z)
}

/// Lines through one place that is off the edge's other wall cross that wall apart if they lean from each
/// other: no answer, in any order. On the wall, or with no lean that counts, they cross it at one place, and
/// that is one place to the last bit whichever is read first.
#[test]
fn lines_through_one_place_are_asked_where_they_cross() {
    let off = 20.0 - 5e-6;
    let on = Point3::new(0.0, 20.0, 30.0);
    assert_eq!(crossed(0.0, off, [0.0, 0.0, 1.0]), vec![Among::Open; 6]);
    for got in [
        crossed(0.0, off, [0.0, 5e-5, 1e-4]),
        crossed(0.0, 20.0, [0.0, 0.5, 1.0]),
    ] {
        assert_eq!(got.len(), 6);
        assert!(same(&got).distance(on) <= 1e-9);
    }
    // One line that misses says no line, and one of two leaves both undecided.
    assert_eq!(crossed(0.0, off, [f64::INFINITY]), [Among::No]);
    assert_eq!(
        crossed(0.0, off, [0.0, f64::INFINITY]),
        vec![Among::Open; 2]
    );
}

/// Far out, where one step of a coordinate is more than what counts as apart, two crossings 2e-9 from each
/// other are still not one, and two that cannot be told apart are not taken for one. A single line needs no other.
#[test]
fn crossings_far_out_are_not_one_by_their_rounding() {
    let (off, far) = (20.0 - 5e-6, 33_554_432.0);
    for up in [0.0, far] {
        for lean in [4e-4, 4e-3] {
            let got = crossed(up, off, [0.0, lean]);
            assert_eq!(got, vec![Among::Open; 2], "{up} {lean}");
        }
        same(&crossed(up, off, [0.0]));
    }
    same(&crossed(0.0, off, [0.0, 1e-4]));
    assert_eq!(crossed(far, off, [0.0, 1e-4]), vec![Among::Open; 2]);
}

/// A tie at one of the edge's walls leaves the touch where it was found, though the other wall gives one place:
/// two feet apart, and two lines through one place that cross apart, whichever wall is read first. With no line
/// at that wall the other one places the touch.
#[test]
fn a_tie_at_one_wall_is_not_settled_by_the_other() {
    let (post, tool) = (holed(), rod(10.0 + 2.0 * R));
    let ops = Operands { a: &post, b: &tool };
    let (rim, curve, at) = rim(&post);
    let other = wall(&tool);
    let pairs: Vec<_> = post.faces().map(|f| (f.id(), other.id())).collect();
    let touched = Touched::of(ops, &pairs);
    let t = at + 1e-3;
    let (from, reach, stop) = (curve.point(t), 2e-5, Stop::new());
    let radius = |f: &Face<'_>| match f.surface() {
        Surface::Cylinder(c) => c.radius().mm(),
        _ => f64::NAN,
    };
    let own = |r: f64| {
        let faces = rim.fins().map(|f| post.face(f.face).unwrap());
        faces.into_iter().find(|f| radius(f) == r).unwrap()
    };
    let (hole, round) = (own(R), own(20.0));
    let good = || {
        let free = &mut Budget::unlimited();
        let by = (ops, Side::A, &touched);
        touch_of(by, hole, other, (from, reach * NEAR), free, &stop).unwrap()
    };
    assert!(matches!(good(), Among::One(x) if x.len() == 1));
    let ask = |tie: &Among<Vec<Curve>>| {
        let mut walls = [(good(), round), (tie.clone(), hole)];
        [(), ()].map(|()| {
            walls.reverse();
            let free = &mut Budget::unlimited();
            let by = (rim, Side::A);
            placed_by(by, other, (curve, t), &walls, reach, free, &stop).unwrap()
        })
    };
    let [a, b] = ask(&Among::No).map(Option::unwrap);
    assert!(a == b && a.at.distance(TOUCH) < 1e-9, "{a:?} {b:?}");

    let up = |x: f64| [x, 0.0, 0.0, 0.0, 0.0, 1.0];
    let feet = nearest_ones(vec![foot(up(1e-6)), foot(up(-1e-6))], reach * NEAR);
    assert_eq!(feet, Among::Open);
    assert_eq!(ask(&feet), [None; 2]);

    // the hole's wall is level here, 5e-6 below the place both lines go through
    let through = |x: f64| line([0.0, TOUCH.y, TOUCH.z + 5e-6, x, 0.0, 1.0]);
    let one = Among::One(vec![through(0.0)]);
    assert!(ask(&one).iter().all(Option::is_some));
    assert_eq!(
        ask(&Among::One(vec![through(0.0), through(1.0)])),
        [None; 2]
    );

    // Nearness is not carried on: two lines as near at the second wall, one near the good wall's place and the other
    // not. The three are no place, whichever side they lie on and whichever is read first.
    let level = |x: f64, y: f64| {
        let c = line([x, y, TOUCH.z, 0.0, 0.0, 1.0]);
        let s = nearest(&c, from, &mut Budget::unlimited(), &stop).unwrap();
        let at = c.point(s.unwrap());
        let (by, loose) = (at - from, loose_on(&c, at, reach * NEAR));
        (Place { at, by, loose }, c)
    };
    for side in [1.0, -1.0] {
        let both = |xs: [f64; 2]| {
            let tie = nearest_ones(xs.map(|x| level(side * x, TOUCH.y)).to_vec(), reach * NEAR);
            assert!(matches!(&tie, Among::One(x) if x.len() == 2), "{tie:?}");
            ask(&tie)
        };
        for xs in [[1.5e-9, 3e-9], [3e-9, 1.5e-9]] {
            assert_eq!(both(xs), [None; 2], "{side} {xs:?}");
        }
        let [a, b] = [[0.5e-9, 1.5e-9], [1.5e-9, 0.5e-9]].map(both);
        assert!(
            a[0].is_some() && a[0] == a[1] && a == b,
            "{side} {a:?} {b:?}"
        );
    }

    // Lines beside the touch, where the edge just ends to be within the reach of them. One that misses it is left
    // out, and one that does not speaks against the good wall. The two together do too, though the one that
    // stands for both misses.
    let at = |ys: &[f64]| {
        ask(&nearest_ones(
            ys.iter().map(|y| level(0.0, *y)).collect(),
            reach * NEAR,
        ))
    };
    let (mut miss, mut hit) = (TOUCH.y - 2.0 * reach, TOUCH.y - 0.5 * reach);
    assert!(at(&[miss]).iter().all(Option::is_some) && at(&[hit]) == [None; 2]);
    for _ in 0..60 {
        let y = (miss + hit) / 2.0;
        if at(&[y])[0].is_some() {
            miss = y;
        } else {
            hit = y;
        }
    }
    let (miss, hit) = (miss - 0.7e-9, hit + 0.7e-9);
    let placed = at(&[miss]).map(Option::unwrap);
    assert!(
        placed.iter().all(|x| x.at.distance(TOUCH) < 1e-9),
        "{placed:?}"
    );
    for ys in [vec![hit], vec![miss, hit], vec![hit, miss]] {
        let tie = nearest_ones(ys.iter().map(|y| level(0.0, *y)).collect(), reach * NEAR);
        assert!(
            matches!(&tie, Among::One(x) if x.len() == ys.len()),
            "{tie:?}"
        );
        assert_eq!(at(&ys), [None; 2], "{ys:?}");
    }
}

/// The touches of the rims in `post` with the wall of `tool` that the reach leaves out, none read before.
fn missed_by(
    post: &Brep,
    tool: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Placed>, BooleanError> {
    let ops = Operands { a: post, b: tool };
    let wall = wall(tool);
    let pairs: Vec<_> = post.faces().map(|f| (f.id(), wall.id())).collect();
    let touched = Touched::of(ops, &pairs);
    let over = wall.uv_box().unwrap();
    let failed = |e| {
        let site = NurbsSite::EdgeSurface;
        BooleanError::of_surface(e, Side::B.operand(), wall.id(), site)
    };
    let mut all = Vec::new();
    for ed in post.edges() {
        let EdgeShape::Curve { curve, interval } = ed.shape() else {
            continue;
        };
        all.extend(missed(
            (ops, Side::A, &touched),
            ed,
            wall,
            (curve, interval),
            (wall.surface(), &over),
            &[],
            1e-5,
            failed,
            budget,
            stop,
        )?);
    }
    Ok(all)
}

/// Two walls a hair under the resolution apart: the reading of a touch the reach leaves out is paid for and
/// stopped, and the walls that cross at an angle are not asked.
#[test]
fn a_missed_touch_is_paid_for_and_stopped() {
    let post = holed();
    let ask = |gap: f64, budget: &mut Budget, stop: &Stop| {
        let tool = rod(10.0 + 2.0 * R + gap);
        missed_by(&post, &tool, budget, stop).map(|x| x.len())
    };
    let mut all = Budget::unlimited();
    assert!(ask(9e-6, &mut all, &Stop::new()).unwrap() >= 1);
    for gap in [1e-5, 1.0001e-5] {
        let free = &mut Budget::unlimited();
        assert_eq!(ask(gap, free, &Stop::new()).unwrap(), 0, "{gap}");
    }
    let step = usize::try_from(all.used() / 200 + 1).unwrap();
    for limit in (0..all.used()).step_by(step).chain([all.used() - 1]) {
        let got = ask(9e-6, &mut Budget::new(limit), &Stop::new());
        assert!(
            matches!(got, Err(BooleanError::Exhausted { .. })),
            "{limit} of {}: {got:?}",
            all.used()
        );
    }
    let stop = Stop::new();
    stop.set();
    let got = ask(9e-6, &mut Budget::unlimited(), &stop);
    assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
    let turned = |z: Vec3| {
        let frame = Frame::new(Point3::ORIGIN, z, Vec3::X).unwrap();
        let round =
            scx_surface::Cylinder::new(frame, Length::from_mm(R), scx_num::frame::Sense::Forward)
                .unwrap();
        Surface::Cylinder(round)
    };
    assert!(leaning(&turned(Vec3::Z), &turned(Vec3::Y)));
    assert!(!leaning(
        &turned(Vec3::Z),
        &turned(Vec3::new(0.0, 0.1, -1.0))
    ));
}

/// The same guard as for a touch that was found: none is read into a window in the wall, or past one.
#[test]
fn a_missed_touch_is_not_read_past_a_window_in_the_wall() {
    let post = holed();
    let height = 10.0 + 2.0 * R + 9e-6;
    let count = |tool: &Brep| {
        let free = &mut Budget::unlimited();
        missed_by(&post, tool, free, &Stop::new()).unwrap().len()
    };
    let whole = count(&rod(height));
    assert!(whole >= 1);
    assert_eq!(count(&windowed(height, 1e-2)), whole);
    for x in [1e-5, -4.1e-4] {
        assert_eq!(count(&windowed(height, x)), 0, "{x}");
    }
}

/// A touch found is held against the hit on either side of it, however many there are, and one between two
/// overlaps against both of their ends.
#[test]
fn a_touch_is_held_against_the_hits_beside_it() {
    let line = scx_curve::Line::through(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
    let line = Curve::Line(line.unwrap());
    let floor = |z: f64| {
        let at = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        Surface::Plane(scx_surface::Plane::new(at))
    };
    let point = |t: f64| CurveSurfaceHit::Point {
        t,
        uv: Point2::new(t, 0.0),
        point: line.point(t),
        contact: HitContact::Tangent,
    };
    let over = |a, b| CurveSurfaceHit::Overlap {
        t: Extent1d::new(a, b).unwrap(),
    };
    let had = |hits: &[CurveSurfaceHit], t: f64, z: f64| {
        let all = &mut Budget::unlimited();
        let got = had_at(&runs(hits), (&line, t), &floor(z), 1e-5, all, &Stop::new());
        (got.unwrap(), all.used())
    };
    let near = 1e-6;
    let away = 1.0;
    assert!(!had(&[], 2.0, near).0);
    assert!(had(&[point(9.0)], 2.0, near).0);
    assert!(had(&[point(1.0)], 2.0, near).0);
    assert!(!had(&[point(9.0), point(1.0)], 2.0, away).0);
    assert!(had(&[point(2.0)], 2.0, away).0);
    let two = [over(5.0, 6.0), over(0.0, 4.0), over(1.0, 1.5)];
    assert!(had(&two, 3.0, away).0);
    assert!(!had(&two, 4.5, away).0);
    assert_eq!(runs(&two), [[0.0, 4.0], [1.0, 4.0], [5.0, 6.0]]);
    let cost = |n: i32| {
        let many: Vec<_> = (0..n).rev().map(|i| point(f64::from(i))).collect();
        had(&many, f64::from(n / 2) + 0.5, away).1
    };
    assert_eq!(cost(8), cost(4096));
}
