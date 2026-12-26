// Written for solidcorex. Apache-2.0.
//! The ball's centre about the corner's vertex, on faces set by hand.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::{Leg, LegSize, Quadric, centre};
use scx_bodyq::BodyqError;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};

fn sq(x: f64) -> f64 {
    x * x
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn plane(n: Vec3) -> Quadric {
    Quadric::Plane {
        o: v(0.0, 0.0, 0.0),
        n: n.normalized().unwrap().as_vec(),
    }
}

/// The vertex is on a cylinder of radius 5, a cone of half slope 3/4 and a sphere of 5.
fn rounds() -> [Quadric; 3] {
    [
        Quadric::Round {
            o: v(-3.0, -4.0, 7.0),
            z: v(0.0, 0.0, 1.0),
            r: 5.0,
            k: 0.0,
            sign: 1.0,
        },
        Quadric::Round {
            o: v(0.0, -5.0, -4.0),
            z: v(0.0, 0.0, 1.0),
            r: 2.0,
            k: 0.75,
            sign: -1.0,
        },
        Quadric::Sphere {
            o: v(0.0, 3.0, 4.0),
            r: 5.0,
            sign: 1.0,
        },
    ]
}

/// An offset by `d` is `d` along the normal, and has the same normal there.
#[test]
fn an_offset_is_along_the_normal() {
    let o = v(0.0, 0.0, 0.0);
    let all = rounds().into_iter().chain([plane(v(1.0, 2.0, 3.0))]);
    for q in all {
        assert!(q.form([0.0_f64; 3]).0.abs() < 1e-12, "{q:?}");
        let n = q.normal(o).unwrap();
        for d in [1.5, -1.5] {
            let (at, off) = (o + n * d, q.offset(d));
            assert!(off.form([at.x, at.y, at.z]).0.abs() < 1e-12, "{q:?} {d}");
            assert!((off.normal(at).unwrap() - n).length() < 1e-14, "{q:?} {d}");
        }
    }
}

/// With two planes, one and none, the centre is at `d` from each of the three.
#[test]
fn the_centre_is_on_the_three_offsets() {
    let [a, b, c] = rounds();
    let (x, z) = (plane(v(1.0, 0.1, 0.0)), plane(v(0.0, 0.2, 1.0)));
    for of in [
        [x, z, a],
        [x, b, z],
        [c, x, z],
        [z, a, c],
        [b, c, x],
        [a, b, c],
        [x, z, plane(v(0.1, 1.0, 0.0))],
    ] {
        for d in [0.05, -0.05] {
            let off = of.map(|q| q.offset(d));
            let Some(at) = centre(&off) else {
                panic!("{of:?} {d}");
            };
            assert!(at.length() < 3.0, "{of:?} {d}: {at:?}");
            for (q, o) in of.iter().zip(off) {
                let foot = at - o.normal(at).unwrap() * d;
                let far = q.form([foot.x, foot.y, foot.z]).0;
                assert!(far.abs() < 1e-11, "{of:?} {d}: {far}");
            }
        }
    }
}

/// Where the offsets do not meet, or touch, there is no centre to prove.
#[test]
fn offsets_that_do_not_meet_or_only_touch_have_no_centre() {
    let ball = |x: f64| Quadric::Sphere {
        o: v(x, 0.0, 0.0),
        r: 1.0,
        sign: 1.0,
    };
    let z = plane(v(0.0, 0.0, 1.0));
    // the spheres' plane section is apart, touching, and crossing at y = +-0.6
    assert!(centre(&[z, ball(-1.5), ball(1.5)]).is_none());
    assert!(centre(&[z, ball(-1.0), ball(1.0)]).is_none());
    let lifted = |y: f64| {
        [-0.8, 0.8].map(|x| Quadric::Sphere {
            o: v(x, y, 0.0),
            r: 1.0,
            sign: 1.0,
        })
    };
    let [p, q] = lifted(0.5);
    let at = centre(&[z, p, q]).unwrap();
    assert!((at - v(0.0, -0.1, 0.0)).length() < 1e-12, "{at:?}");
    // two planes whose line misses the sphere
    let y = Quadric::Plane {
        o: v(0.0, 1.5, 0.0),
        n: v(0.0, 1.0, 0.0),
    };
    assert!(centre(&[z, y, ball(0.0)]).is_none());
}

/// On its axis, its centre and a cone's other nappe a surface has no normal to go along.
#[test]
fn no_normal_on_the_axis_or_the_other_nappe() {
    let [a, b, c] = rounds();
    assert!(a.normal(v(-3.0, -4.0, 1.0)).is_none());
    assert!(c.normal(v(0.0, 3.0, 4.0)).is_none());
    assert!(b.normal(v(1.0, -5.0, -7.0)).is_none());
    assert!(b.normal(v(1.0, -5.0, -6.0)).is_some());
}

/// The torus about z through (0, 0, 0.5), radii 1 and 0.6, about its point `at` on the box's
/// corner line x = y = 1 (row `PF1144`): the ball of radius `r` inside both planes x = 1,
/// y = 1 and the tube has its centre at `(1 - r, 1 - r, 0.5 - d)`,
/// `d = sqrt((0.6 - r)^2 - (sqrt(2) (1 - r) - 1)^2)` (the pin's #20314 closed form), and
/// its feet on the three faces.
#[test]
fn a_torus_corner_s_centre_is_the_closed_form() {
    use super::Support;
    let s2 = 2.0_f64.sqrt();
    let z0 = 0.5 - (0.36 - sq(s2 - 1.0)).sqrt();
    let at = v(1.0, 1.0, z0);
    let torus = Support::Torus {
        o: v(0.0, 0.0, 0.5) - at,
        z: v(0.0, 0.0, 1.0),
        major: 1.0,
        minor: 0.6,
        sign: 1.0,
    };
    assert!(torus.form([0.0_f64; 3]).0.abs() < 1e-12);
    let faces = [
        Support::Quadric(plane(v(1.0, 0.0, 0.0))),
        Support::Quadric(plane(v(0.0, 1.0, 0.0))),
        torus,
    ];
    for r in [0.05, 0.09, 0.095] {
        let off = faces.map(|f| f.offset(-r));
        let c = super::proved(&off).unwrap().0;
        let d = (sq(0.6 - r) - sq(s2 * (1.0 - r) - 1.0)).sqrt();
        let want = v(1.0 - r, 1.0 - r, 0.5 - d) - at;
        assert!((c - want).length() < 1e-12, "r {r}: {c:?} against {want:?}");
        // the foot on the tube is r from the centre, along the torus's normal there
        let n = off[2].normal(c).unwrap();
        let foot = c + n * r;
        assert!(
            torus.form([foot.x, foot.y, foot.z]).0.abs() < 1e-12,
            "r {r}"
        );
    }
}

/// The orders of four things.
fn orders() -> Vec<[usize; 4]> {
    let all = (0..256).map(|i| [i / 64, i / 16 % 4, i / 4 % 4, i % 4]);
    all.filter(|o| (0..4).all(|k| o.contains(&k))).collect()
}

/// The three faces that define a ball are the same three whatever order the faces come in, the
/// widest, also where triples tie; two faces of one normal have none.
#[test]
fn the_defining_three_do_not_depend_on_the_faces_order() {
    let unit = |x, y, z| v(x, y, z).normalized().unwrap().as_vec();
    let tied = [
        unit(1.0, 0.0, 1.0),
        unit(-1.0, 0.0, 1.0),
        unit(0.0, 1.0, 1.0),
        unit(0.0, -1.0, 1.0),
    ];
    let one_wide = [
        v(1.0, 0.0, 0.0),
        v(0.0, 1.0, 0.0),
        unit(1.0, 1.0, 0.5),
        v(0.0, 0.0, 1.0),
    ];
    for (normals, want) in [(tied, None), (one_wide, Some([0, 1, 3]))] {
        let mut first = None;
        for o in orders() {
            let got = super::widest(&o.map(|i| normals[i])).unwrap();
            let mut got = got.map(|i| o[i]);
            got.sort_unstable();
            assert_eq!(*first.get_or_insert(got), got, "{o:?}");
        }
        assert!(want.is_none() || first == want, "{first:?}");
    }
    let [a, b, c, _] = tied;
    assert_eq!(super::widest(&[a, b, c, a]), None);
}

/// A further face that is curved (row `PF7984`): a sphere of 5 and a cylinder of 5 taken as free
/// faces, their distances from a centre known. The ball of 1 inside touches each to the
/// tolerance or not as the distance says, and what the centre's box leaves open counts against it.
#[test]
fn a_curved_further_face_is_held_by_its_enclosed_distance() {
    use super::{Free, Further, Support};
    use scx_num::frame::{Frame, Sense};
    use scx_num::interval::Ivl;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_surface::{Cylinder, Sphere, Surface};
    let (r, five) = (1.0, Length::from_mm(5.0));
    let tol = 5e-6;
    let sphere = Surface::Sphere(Sphere::new(Frame::WORLD, five, Sense::Forward).unwrap());
    let rod = Surface::Cylinder(Cylinder::new(Frame::WORLD, five, Sense::Forward).unwrap());
    for surface in [sphere, rod] {
        let start = Point2::new(0.3, 0.2);
        let at = surface.point(start);
        let (Some(kind), Some(n)) = (
            Support::of(&surface, at),
            surface.normal(start, super::ABOVE),
        ) else {
            panic!("{surface:?}");
        };
        let of = Further {
            face: scx_brep::FaceId::from_raw(0),
            kind,
            free: Some(Free {
                surface: surface.clone(),
                sign: 1.0,
                start,
                at,
            }),
        };
        // over a point of it near the vertex, as a corner's ball is, `4 + off` from the axis or
        // the centre (Newton starts at the vertex; from far off it may find no foot: no ball)
        let foot = surface.point(Point2::new(0.32, 0.22));
        let m = surface
            .normal(Point2::new(0.32, 0.22), super::ABOVE)
            .unwrap()
            .as_vec();
        assert!(n.dot(m) < 1.0);
        for (off, wide, want) in [
            (0.0, 1e-12, true),
            (0.9 * tol, 1e-12, true),
            (-0.9 * tol, 1e-12, true),
            (1.1 * tol, 1e-12, false),
            (-1.1 * tol, 1e-12, false),
            (0.9 * tol, 0.3 * tol, false),
        ] {
            let c = foot - m * (r + off) - Point3::ORIGIN - (at - Point3::ORIGIN);
            let held = [c.x, c.y, c.z].map(|x| Ivl::new(x - wide, x + wide));
            let got = of.foot(c, held, -r, tol);
            assert_eq!(got.is_some(), want, "{surface:?} {off} {wide}");
            if let Some(p) = got {
                let gap = (at + p - foot).length();
                assert!((gap - f64::abs(off)).abs() < 1e-9, "{gap}");
            }
        }
    }
}

/// A pyramid on the base corners `base` (apex at the origin), its sides made in `order`, those
/// of `flat` planes and the others nets, and its apex edges rounded `r`: whether one ball is found
/// there, and the ball's centre.
fn apex_ball(base: [[f64; 3]; 4], order: [usize; 4], flat: &[usize], r: f64) -> Option<Vec3> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    apex_within(base, order, flat, r, &mut budget, &stop).map(Result::unwrap)
}

/// [`apex_ball`] with the corner read on `budget` and `stop`.
fn apex_within(
    base: [[f64; 3]; 4],
    order: [usize; 4],
    flat: &[usize],
    r: f64,
    budget: &mut Budget,
    halt: &Stop,
) -> Option<Result<Vec3, BodyqError>> {
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::vector3d::Point3;
    let doc = scx_brep::Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut at = base.map(|[x, y, z]| Point3::new(x, y, z)).to_vec();
    at.push(Point3::ORIGIN);
    let mut rings: Vec<Vec<usize>> = order.map(|i| vec![i, (i + 1) % 4, 4]).to_vec();
    rings.push(vec![3, 2, 1, 0]);
    let made = scx_make::polyhedron(&at, &rings, &mut cx).unwrap().body;
    // the edge from the apex to the base corner `i`, and the faces beside it
    let edge = |body: &scx_brep::Brep, i: usize| {
        let to = at[i];
        let mut edges = body.edges();
        edges
            .find(|e| {
                let ends = [e.start().point(), e.end().point()];
                ends.contains(&to) && ends.contains(&Point3::ORIGIN)
            })
            .unwrap()
            .id()
    };
    let side = |i: usize| {
        let [a, b] = [i, (i + 1) % 4].map(|k| {
            let e = made.edge(edge(&made, k)).unwrap();
            e.fins().map(|f| f.face).collect::<Vec<_>>()
        });
        a.into_iter().find(|f| b.contains(f)).unwrap()
    };
    let keep: Vec<_> = flat.iter().map(|&i| side(i)).collect();
    let body = scx_bodyq::nurbs_twin(&made, &keep).unwrap().body;
    let edges = (0..4).map(|i| edge(&body, i)).collect();
    let asks = [crate::BlendAsk {
        edges,
        size: crate::Size::Radius(scx_num::units::Length::from_mm(r)),
        section: scx_surface::blend::Section::Circle,
    }];
    let tol = doc.resolution().approx();
    let plan = crate::plan(&body, &asks, tol, &mut Budget::unlimited(), &stop).unwrap();
    let [corner] = plan
        .corners()
        .iter()
        .filter(|c| c.blended().len() == 4)
        .collect::<Vec<_>>()[..]
    else {
        panic!("no apex");
    };
    let found = super::Faces::of(&body, &plan, &asks, corner, budget, halt)?;
    Some(found.map(|f| f.ball().unwrap().0))
}

/// Row `PF7984`, t2 1247Y: a square pyramid's sides, one leaning a little more, so that the ball
/// of any three stands off the fourth by three quarters of the tolerance (`near` 1) or by more
/// than twice it (3). In every order of the faces, on nets and beside planes, the first
/// is one ball, its centre the same, and the second is none. A test of three faces' balls
/// against each other, two faces held in common, told the first both ways.
#[test]
fn whether_one_ball_touches_four_faces_does_not_depend_on_their_order() {
    let tol = scx_brep::Document::default().resolution().approx().mm();
    let h = 20.0;
    for near in [1.0, 3.0] {
        let a = 1.0 + near * 1.08 * 2.0_f64.sqrt() * tol;
        let base = [[h, -a * h, -h], [h, h, -h], [-h, h, -h], [-h, -a * h, -h]];
        for flat in [vec![], vec![0], vec![1], vec![0, 1], vec![3, 1, 2]] {
            let mut first: Option<Vec3> = None;
            for order in orders() {
                let got = apex_ball(base, order, &flat, 1.0);
                assert_eq!(got.is_some(), near == 1.0, "{near} {flat:?} {order:?}");
                if let Some(c) = got {
                    let c0 = *first.get_or_insert(c);
                    assert!(
                        (c - c0).length() < 1e-12,
                        "{flat:?} {order:?}: {c:?} {c0:?}"
                    );
                    assert!((c.z + 2.0_f64.sqrt()).abs() < 2.0 * tol, "{c:?}");
                }
            }
        }
    }
}

/// A foot off its face (row `PF7984`): the square pyramid cut by a base that leans, one side 1
/// deep. The ball of `r` touches each side `r / sqrt(2)` under the apex: at 1 all four hold
/// their feet, at 1.5 the short side ends above its own, and the corner is not taken.
#[test]
fn a_ball_whose_foot_is_off_its_face_is_not_taken() {
    let base = [
        [1.0, -1.0, -1.0],
        [1.0, 1.0, -1.0],
        [-20.0, 20.0, -20.0],
        [-20.0, -20.0, -20.0],
    ];
    for order in orders() {
        assert!(apex_ball(base, order, &[], 1.0).is_some(), "{order:?}");
        assert!(apex_ball(base, order, &[], 1.5).is_none(), "{order:?}");
    }
}

/// Row `PF9898`: the corner is read on the caller's budget and stop. Where every foot is on its
/// face, a budget that runs out anywhere on the way is the answer, never another corner; a foot
/// read off its face says so though nothing is left to read the feet after it.
#[test]
fn a_corner_not_read_out_is_not_another_corner() {
    let base = [
        [1.0, -1.0, -1.0],
        [1.0, 1.0, -1.0],
        [-20.0, 20.0, -20.0],
        [-20.0, -20.0, -20.0],
    ];
    let spent = |limit| Some(Err(BodyqError::Exhausted { limit }));
    let mut cut_short = 0;
    for order in orders() {
        let read = |r: f64, limit: u64| {
            let mut budget = Budget::new(limit);
            let got = apex_within(base, order, &[], r, &mut budget, &Stop::new());
            (got, budget.used())
        };
        let (held, work) = read(1.0, u64::MAX);
        assert!(matches!(held, Some(Ok(_))), "{order:?}");
        // well inside the 100000 units each foot had of its own before
        assert!(work < 10_000, "{work}");
        for limit in [0, work / 4, work / 2, 3 * (work / 4), work - 1] {
            assert_eq!(read(1.0, limit).0, spent(limit), "{order:?}");
        }
        assert_eq!(read(1.0, work).0, held);
        let (off, enough) = read(1.5, u64::MAX);
        assert_eq!(off, None, "{order:?}");
        assert_eq!(read(1.5, enough).0, None, "{order:?}");
        assert_eq!(read(1.5, enough - 1).0, spent(enough - 1), "{order:?}");
        cut_short += u32::from(enough < work);
        let stop = Stop::new();
        stop.set();
        let halted = apex_within(base, order, &[], 1.0, &mut Budget::unlimited(), &stop);
        assert_eq!(halted, Some(Err(BodyqError::Cancelled)));
    }
    // in some orders feet are left unread past the one that is off its face
    assert!(cut_short > 0);
}

/// A round on the parabola `(t, t^2, 0)` over `over`, its vertex at the end `from`.
fn on_a_parabola(curve: &Curve, over: [f64; 2], from: f64) -> Leg<'_> {
    Leg {
        curve,
        over,
        from,
        vertex: Point3::new(from, sq(from), 0.0),
        size: LegSize::Radius(1.0),
    }
}

/// `(t, t^2, 0)` over `[a, b]` as a Bezier arc on that parameter.
fn parabola([a, b]: [f64; 2]) -> Curve {
    let points = vec![
        [a, sq(a), 0.0],
        [0.5 * (a + b), a * b, 0.0],
        [b, sq(b), 0.0],
    ];
    let knots = KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap();
    Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into())
}

/// Row PF7169 (t2 1223O): on `(t, t^2, 0)` the plane square to the edge at `t` holds the centre
/// `(-4, 2.5, 0)` where `2 t^3 - 4 t + 4 = 0`, whose one real root, -1.77, is off the edge.
/// Newton from the vertex at 1.5 runs 1, 0, 1, 0, .. inside it, four mm off that plane at 0: no
/// station. A centre straight above the point at `t = 1` has the station 1, on the same edge.
#[test]
fn a_station_newton_does_not_settle_on_is_none() {
    let over = [-0.5, 1.5];
    let curve = parabola(over);
    let leg = on_a_parabola(&curve, over, 1.5);
    assert_eq!(leg.station(v(-5.5, 0.25, 0.0), 5e-6), None);
    // the edge's normal at (1, 1), (-2, 1), 0.1 of it
    let above = v(1.0 - 0.2 - 1.5, 1.0 + 0.1 - 2.25, 0.0);
    let t = leg.station(above, 5e-6).unwrap();
    assert!((t - 1.0).abs() < 1e-12, "{t}");
}

/// At the edge's centre of curvature, `(0, 1/2)` for the parabola's bottom, the plane square to
/// the edge does not move past the centre (`2 t^3 = 0`, a triple root): it holds the centre
/// there, and is no station.
#[test]
fn a_station_at_the_centre_of_curvature_is_none() {
    let over = [-1e-5, 1.0];
    let curve = parabola(over);
    let leg = on_a_parabola(&curve, over, over[0]);
    let c = v(1e-5, 0.5 - 1e-10, 0.0);
    assert_eq!(leg.station(c, 5e-6), None);
    // below it the station is the bottom itself
    let t = leg.station(v(1e-5, 0.25 - 1e-10, 0.0), 5e-6).unwrap();
    assert!(t.abs() < 1e-12, "{t}");
}

/// An edge that stands still has no plane square to it (t2 1230A): on `(3 t^2, 3 t^3, 0)` over
/// `[-1, 1]` Newton from the vertex at 1 toward the centre `(-3, 16, 0)` steps to the cusp at 0,
/// where the miss is zero, the plane's rate 18 and the speed zero.
#[test]
fn a_station_where_the_edge_stands_still_is_none() {
    let points = vec![
        [3.0, -3.0, 0.0],
        [-1.0, 3.0, 0.0],
        [-1.0, -3.0, 0.0],
        [3.0, 3.0, 0.0],
    ];
    let knots = KnotVector::new(3, vec![-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let curve = Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into());
    let leg = Leg {
        curve: &curve,
        over: [-1.0, 1.0],
        from: 1.0,
        vertex: Point3::new(3.0, 3.0, 0.0),
        size: LegSize::Radius(1.0),
    };
    assert_eq!(leg.station(v(-6.0, 13.0, 0.0), 5e-6), None);
    // the same edge has the station 0.9 for a centre square to it there: the point (2.43, 2.187),
    // the edge's direction (5.4, 7.29)
    let above = v(2.43 - 0.3645 - 3.0, 2.187 + 0.27 - 3.0, 0.0);
    let t = leg.station(above, 5e-6).unwrap();
    assert!((t - 0.9).abs() < 1e-12, "{t}");
}

/// Row `PF8464`: a net face folds up 45 degrees along `x = 0`. A centre held 1 over the flat part, its box
/// clear of the fold, has its normal; one whose box reaches 0.03 past the fold does not: a centre
/// there is `0.97 / sqrt 2` from the rising part, not 1.
#[test]
fn a_centre_s_box_past_a_crease_of_a_net_proves_no_distance() {
    use super::Free;
    use scx_num::interval::Ivl;
    use scx_num::vector2d::Point2;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let points = [(-1.0, 0.0), (0.0, 0.0), (1.0, 1.0)]
        .iter()
        .flat_map(|&(x, z)| [[x, 0.0, z], [x, 1.0, z]])
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let surface = scx_surface::Surface::Nurbs(std::sync::Arc::new(n));
    let found = |x: f64| {
        let free = Free {
            surface: surface.clone(),
            sign: 1.0,
            start: Point2::new(x, 0.5),
            at: Point3::new(x, 0.5, 0.0),
        };
        let held = [Ivl::new(-0.05, 0.05), Ivl::from(0.0), Ivl::from(1.0)];
        free.normal_from(v(0.0, 0.0, 1.0), held, 1.0, 1e-6)
    };
    assert!(found(-0.5).is_some());
    assert!(found(-0.02).is_none());
}
