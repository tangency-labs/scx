// Written for solidcorex. Apache-2.0.
//! How far the faces of one end are shown to lean out past it.

#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_brep::op::PlainCx;
use scx_brep::{Document, EdgeShape, UseGeom};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Cylinder, Surface};

use super::{Cover, Leaning, Past, Strip, placed, reach_over, stands};

/// The net of degree 1 both ways over the unit square with the inner knots `us` and `vs` and the poles `at`.
fn net(us: &[f64], vs: &[f64], at: impl Fn(f64, f64) -> [f64; 3]) -> Surface {
    let lines = |x: &[f64]| [&[0.0], x, &[1.0]].concat();
    let knots = |x: &[f64]| {
        let all = [&[0.0, 0.0], x, &[1.0, 1.0]].concat();
        KnotVector::new(1, all).unwrap()
    };
    let (u, v) = (lines(us), lines(vs));
    let poles = u.iter().flat_map(|u| v.iter().map(|v| at(*u, *v)));
    let poles = Net::new(u.len(), v.len(), poles.collect()).unwrap();
    let net = NurbsSurface::new(knots(us), knots(vs), poles, None).unwrap();
    Surface::Nurbs(Arc::new(net))
}

fn unit() -> Extent2d {
    Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
}

/// The straight image from `a` to `b` over 0 to 1.
fn line(a: [f64; 2], b: [f64; 2]) -> Curve2 {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, vec![a, b], None).unwrap()))
}

/// The side `v = 1` of the unit square, from `a` to `b`.
fn rim(a: f64, b: f64) -> Curve2 {
    line([a, 1.0], [b, 1.0])
}

/// Whether `faces` at an end along +X are shown to lean out by no more than `held` together, and the work.
fn within(faces: &[&Surface], held: f64) -> (bool, u64) {
    within_beside(faces, &[], held)
}

/// [`within`], each face beside planes with the outward normals `flats`.
fn within_beside(faces: &[&Surface], flats: &[Vec3], held: f64) -> (bool, u64) {
    let past = Past {
        du: Vec3::X,
        faces: (faces.iter())
            .map(|s| Leaning {
                s,
                trim: None,
                uv: unit(),
                way: Vec3::X,
                outward: true,
                step: 0.0,
                flats: flats.to_vec(),
            })
            .collect(),
    };
    let mut budget = Budget::unlimited();
    let shown = past.within(held, &mut budget, &Stop::new()).unwrap();
    (shown, budget.used())
}

/// Two faces one behind the other over a part below them. Each climbs 4, falls 1 and climbs 4 (in
/// `unit`), 7 in all, so together they rise 14 (t2's 1310X): each by itself is within 8 and the two are not.
#[test]
fn two_faces_of_one_end_are_added_up() {
    for unit in [1e-6, 0.5e-6] {
        let face = |i: f64| {
            net(&[0.25, 0.75], &[], |u, v| {
                let y = if u == 0.25 {
                    4.0
                } else if u == 0.75 {
                    3.0
                } else {
                    7.0 * u
                };
                [i + u, unit * (7.0 * i + y), 1.0 - v]
            })
        };
        let (one, two) = (face(0.0), face(1.0));
        let shown = |faces: &[&Surface], of: f64| within(faces, of * unit).0;
        assert!(shown(&[&one], 8.001) && shown(&[&two], 8.001), "{unit}");
        assert!(!shown(&[&one, &two], 14.0), "{unit}");
        assert!(shown(&[&one, &two], 16.001), "{unit}");
    }
}

/// A piece 1e-5 long along the edge is never read as shorter, 2^37 from the origin too, where a
/// coordinate's own step is 3e-5; and no place is told there.
#[test]
fn a_reach_is_not_lost_far_from_the_origin() {
    for far in [0.0, 137_438_953_472.0] {
        let s = net(&[], &[], |u, v| [far + u, u, 1.0 - v]);
        let r = Extent2d::from_bounds(0.0, 0.0, 1e-5, 1.0).unwrap();
        let reach = reach_over(&s, r, Vec3::X).unwrap();
        assert!(reach >= 1e-5, "{far}: {reach}");
        assert!(far > 0.0 || reach < 1.001e-5, "{reach}");
        assert_eq!(placed(far, 1e-5), far == 0.0);
    }
}

/// A net of more knot rectangles than an end may be cut into is turned down before one is read,
/// even where every one of them faces out.
#[test]
fn a_net_of_too_many_rectangles_is_not_read() {
    let square = |n: u32| {
        let inner: Vec<f64> = (1..n).map(|k| f64::from(k) / f64::from(n)).collect();
        net(&inner, &inner, |u, v| [0.0, u, v])
    };
    assert_eq!(within(&[&square(16)], 1e-9), (true, 256));
    assert_eq!(within(&[&square(17)], 1e-9), (false, 0));
    // nor two nets that pass it together
    let half = square(12);
    assert_eq!(within(&[&half], 1e-9), (true, 144));
    assert_eq!(within(&[&half, &half], 1e-9), (false, 0));
}

/// Two nets that meet at a wedge 0.02 wide: `+-z + 0.01 y <= h(x)`, `h` out by 1e-6, back by 0.2e-6 and out by
/// 1e-6 (t2's 1315F). The sides move out by 4e-6 in all and the corner at `z = 0` by 100 times
/// `h`, 180e-6 from start to end: two sides at that angle count 50 times over. The same sides square to each other
/// move no corner farther than themselves.
#[test]
fn a_sharp_corner_s_own_travel_is_counted() {
    let h = |u: f64| {
        1e-6 * if u == 0.25 {
            1.0
        } else if u == 0.75 {
            0.8
        } else {
            1.8 * u
        }
    };
    let side = |up: f64| {
        net(&[0.25, 0.75], &[], move |u, v| {
            let w = if up > 0.0 { 1.0 - v } else { v };
            [u, 100.0 * h(u) - w, up * 0.01 * w]
        })
    };
    let wedge = [&side(1.0), &side(-1.0)];
    assert!(within(&wedge[..1], 5e-6).0 && within(&wedge[1..], 5e-6).0);
    assert!(!within(&wedge, 5e-6).0);
    assert!(!within(&wedge, 180e-6).0);
    assert!(within(&wedge, 205e-6).0);
    let (floor, wall) = (
        net(&[0.25, 0.75], &[], |u, v| [u, v, h(u)]),
        net(&[0.25, 0.75], &[], |u, v| [u, h(u), 1.0 - v]),
    );
    assert!(within(&[&floor, &wall], 5e-6).0);
}

/// A net beside a plane at a wedge 0.02 wide, their edge at `v = 1` three straight pieces that travel 4, 8 and
/// 4e-6 along the sweep and 149e-6 across it (t2's 1318Q): each is straight and within a zone of square, and
/// none stands at one place. The corner is counted, and turns the end down; without it the net alone passes.
/// The same edge with no travel along the sweep makes no corner; on a sweep that leans by a rounding it may.
#[test]
fn an_edge_a_zone_off_square_is_a_corner_and_a_square_one_is_none() {
    let beside: Vec3 = *Vec3::new(0.02, 0.01, -1.0).normalized().unwrap();
    let bitten = |travel: f64| {
        net(&[0.25, 0.75], &[], move |u, v| {
            let h = 1e-6
                * if u == 0.25 {
                    1.8
                } else if u == 0.75 {
                    1.5
                } else {
                    3.3 * u
                };
            let y = (h - 0.02 * 16e-6 * u) / 0.02 - (1.0 - v);
            [travel * u, y, h - 0.01 * y]
        })
    };
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    let off = bitten(16e-6);
    assert!(within(&[&off], 5e-6).0);
    assert!(!within_beside(&[&off], &[beside], 5e-6).0);
    for [a, b] in [[0.0, 1.0], [0.0, 0.25], [0.25, 0.75], [0.75, 1.0]] {
        assert!(!stands(&off, &rim(a, b), whole, Vec3::X), "{a} {b}");
    }
    // however little it travels: at a thousandth of that the corner still goes 149e-6 across
    assert!(!stands(&bitten(16e-9), &rim(0.0, 1.0), whole, Vec3::X));
    let square = bitten(0.0);
    assert!(stands(&square, &rim(0.0, 1.0), whole, Vec3::X));
    let leaning = Vec3::new(1.0, 1e-16, 0.0);
    assert!(!stands(&square, &rim(0.0, 1.0), whole, leaning));
}

/// The same with an edge that travels 1.6e-7 along the sweep and 149e-6 across it, the wedge 2e-4 wide (t2's
/// 1320N), as it is and moved 2^25 across the sweep. There a rounding of the largest coordinate is wider than the
/// travel, which is written with no rounding at all: the edge is a corner in both places.
#[test]
fn an_edge_s_travel_is_not_lost_in_another_coordinate() {
    let beside: Vec3 = *Vec3::new(0.02, 0.0001, -1.0).normalized().unwrap();
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    for far in [0.0, 33_554_432.0] {
        let bitten = |travel: f64| {
            net(&[0.25, 0.75], &[], move |u, v| {
                let h = 1e-8
                    * if u == 0.25 {
                        1.8
                    } else if u == 0.75 {
                        1.5
                    } else {
                        3.3 * u
                    };
                let y = (h - 0.02 * 16e-8 * u) / 0.0002 - (1.0 - v);
                [travel * u, far + y, h - 0.0001 * y]
            })
        };
        let off = bitten(16e-8);
        assert!(placed(far, 5e-6));
        assert!(within(&[&off], 5e-6).0, "{far}");
        for [a, b] in [[0.0, 1.0], [0.0, 0.25], [0.25, 0.75], [0.75, 1.0]] {
            assert!(!stands(&off, &rim(a, b), whole, Vec3::X), "{far} {a} {b}");
        }
        assert!(!within_beside(&[&off], &[beside], 5e-6).0, "{far}");
        assert!(
            stands(&bitten(0.0), &rim(0.0, 1.0), whole, Vec3::X),
            "{far}"
        );
    }
}

/// An upright line of a cylinder stands on a sweep square to its axis, whichever way that points, and its
/// rims do not; a sweep that leans by a rounding moves along the line. A net's end row is read alone, a line
/// within it by every row, and a row whose weights differ is not told to stand.
#[test]
fn only_what_is_written_square_stands() {
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    let frame = Frame::new(Point3::new(3e7, 0.1, 0.7), Vec3::Z, Vec3::X).unwrap();
    let wall = Cylinder::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap();
    let wall = Surface::Cylinder(wall);
    let upright = line([0.3, 0.0], [0.3, 1.0]);
    for way in [Vec3::X, Vec3::Y, Vec3::new(0.6, 0.8, 0.0)] {
        assert!(stands(&wall, &upright, whole, way));
        assert!(!stands(&wall, &rim(0.0, 1.0), whole, way));
    }
    assert!(stands(&wall, &rim(0.0, 1.0), whole, Vec3::Z));
    assert!(!stands(&wall, &upright, whole, Vec3::new(1.0, 0.0, 1e-17)));
    assert!(!stands(
        &wall,
        &line([0.3, 0.0], [0.3 + 1e-9, 1.0]),
        whole,
        Vec3::X
    ));

    // square to X at u = 0 and at u = 1 only
    let bent = net(&[0.5], &[], |u, v| [u + u * (1.0 - u) * v, v, 0.0]);
    let across = |u: f64| line([u, 0.0], [u, 1.0]);
    let read = [0.0, 0.5, 1.0].map(|u| stands(&bent, &across(u), whole, Vec3::X));
    assert_eq!(read, [true, false, true]);
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let weighed = |w: [f64; 4]| {
        let poles = vec![
            [0.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
        ];
        let poles = Net::new(2, 2, poles).unwrap();
        let w = Net::new(2, 2, w.to_vec()).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(knots(), knots(), poles, Some(w)).unwrap(),
        ))
    };
    for (w, alike) in [([1.0, 1.0, 0.5, 0.5], true), ([1.0, 0.5, 1.0, 0.5], false)] {
        assert_eq!(stands(&weighed(w), &across(0.5), whole, Vec3::X), alike);
    }
}

/// A side of a block 1 thick laid on a closed net that starts at -2^34, and run 1/128 past the net's cut
/// (t2's 1315F, from 1314Y): there it goes 8e-6 below its plane, which neither its uv box nor its stored
/// box holds.
#[test]
fn a_face_is_not_dropped_for_what_runs_past_a_net_s_cut() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let first = -17_179_869_184.0; // -2^34
    let last = 26_215.0 / 262_144.0 + 1.0 / 4_194_304.0;
    let round = [
        [4.0, 0.0],
        [2.0, -1.28e-4],
        [2.0, -8.0],
        [8.0, -8.0],
        [8.0, 0.0],
        [4.0, 0.0],
    ];
    let poles = round
        .iter()
        .flat_map(|p| [0.0, 10.0].map(|z| [p[0], p[1], z]));
    let u = vec![
        first,
        first,
        first + 0.125,
        -3.0,
        -2.0,
        last - 0.25,
        last,
        last,
    ];
    let net = NurbsSurface::new(
        KnotVector::new(1, u).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(6, 2, poles.collect()).unwrap(),
        None,
    )
    .unwrap()
    .with_period(ParamAxis::U)
    .unwrap();
    let wall = Surface::Nurbs(Arc::new(net));
    let (far, near) = (-0.1, last + 1.0 / 128.0);
    let [fx, nx] = [far, near].map(|t| wall.point(Point2::new(t, 0.25)).x);
    let frame = Frame::new(Point3::new(nx, -1.0, 2.5), Vec3::Z, Vec3::X).unwrap();
    let made = scx_make::block(
        &frame,
        [mm(fx - nx), mm(1.0), mm(5.0)],
        &mut PlainCx::new().cx(&doc),
    );
    let block = made.unwrap().body;
    let side = block
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().y.abs() < 1e-9))
        .unwrap();
    let id = side.id();
    let laid: Vec<UseGeom> = side
        .uses()
        .map(|u| {
            let e = u.edge();
            let [p, q] = [e.start(), e.end()].map(|v| {
                let x = v.point();
                [if x.x - nx < fx - x.x { near } else { far }, x.z / 10.0]
            });
            let EdgeShape::Curve { interval, .. } = e.shape() else {
                panic!("a block's edges are lines")
            };
            let (a, b) = (interval.min(), interval.max());
            let knots = KnotVector::new(1, vec![a, a, b, b]).unwrap();
            let c = NurbsCurve::new(knots, vec![p, q], None).unwrap();
            UseGeom::Pcurve {
                curve: Curve2::Nurbs(Arc::new(c)),
                interval: *interval,
            }
        })
        .collect();
    let mut draft = block.into_draft();
    let f = draft.face_mut(id).unwrap();
    f.surface = wall;
    for (u, geom) in f.loops[0].uses.iter_mut().zip(laid) {
        u.geom = geom;
    }
    let body = draft
        .finish_unoriented(&doc)
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let face = body.face(id).unwrap();
    let strip = Strip {
        corners: [[1.0, 0.0, 0.0], [9.0, 0.0, 0.0], [1.0, 0.0, 10.0]].map(Point3::from),
        du: Vec3::Y,
        length: 1.0,
    };
    let boxed = face.surface_box().unwrap().min().y;
    assert!(boxed > -7e-6, "the stored box ends at the cut: {boxed}");
    assert!(strip.reaches(face, [-1.0, 6e-6], -1e-5));
    let way = strip.in_way(&body, id, 1e-6).unwrap();
    assert!(way.at[0] <= -8e-6 + 1e-9, "{}", way.at[0]);
    let cover = Cover::of(face).unwrap();
    assert!(!cover.boxed && cover.step < 1e-9, "{}", cover.step);

    // of the four planes beside it the two past the upright edges meet it at one place along Y each, and are
    // left out, past the cut too, 2^34 from the net's start. Along a sweep off by 5e-7 or by a rounding they count
    let beside = |du: Vec3| {
        let strip = Strip {
            corners: strip.corners,
            du,
            length: 1.0,
        };
        strip.flats(&body, face).unwrap().len()
    };
    assert_eq!(beside(Vec3::Y), 2);
    for lean in [5e-7, 1e-17] {
        assert_eq!(beside(Vec3::new(0.0, 1.0, lean)), 4);
    }

    // and what the records of its edges allow them
    let near = [-1.0, -4e-3];
    assert!(!strip.reaches(face, near, -1e-5));
    let record = Arc::new(Recorded {
        acc: Accuracy::new(mm(5e-3)).unwrap(),
        basis: Basis::Certified(Cert {
            claim: Claim::CurveToIntersection,
            bound: mm(5e-3),
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    });
    let edges: Vec<_> = face.uses().map(|u| u.edge().id()).collect();
    let mut draft = body.clone().into_draft();
    for e in edges {
        draft.edge_mut(e).unwrap().accuracy = Some(record.clone());
    }
    let loose = draft
        .finish_unoriented(&doc)
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    assert!(strip.reaches(loose.face(id).unwrap(), near, -1e-5));
}

/// What a face steps at a cut is added to what its pieces move out by, and no cut of a piece takes it away.
#[test]
fn a_step_at_a_cut_is_part_of_the_sum() {
    let s = net(&[], &[], |u, v| [0.0, u, v]);
    let face = |step: f64| Leaning {
        s: &s,
        trim: None,
        uv: unit(),
        way: Vec3::X,
        outward: true,
        step,
        flats: Vec::new(),
    };
    let shown = |steps: [f64; 2]| {
        let past = Past {
            du: Vec3::X,
            faces: steps.map(face).into(),
        };
        past.within(5e-6, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
    };
    assert!(shown([4e-6, 0.0]) && shown([2e-6, 2e-6]));
    assert!(!shown([6e-6, 0.0]) && !shown([3e-6, 3e-6]));
}
