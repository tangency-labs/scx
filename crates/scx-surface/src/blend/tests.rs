// Written for solidcorex. Apache-2.0.
//! The station against closed forms (research 80, BL1's truth row).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::*;
use crate::{Cylinder, Plane, Surface, UvMap};

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn plane(origin: Point3, z: Vec3) -> Surface {
    Surface::Plane(Plane::new(
        Frame::new(origin, z, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    ))
}

fn rail(origin: Point2, direction: Vec2) -> Curve2 {
    Curve2::Line(Line2::new(origin, direction).unwrap())
}

fn x_line(origin: Point3) -> Curve {
    Curve::Line(Line::new(origin, Vec3::new(1.0, 0.0, 0.0)).unwrap())
}

/// The side of `s` at `uv` that `centre` lies on.
fn side_towards(s: &Surface, uv: Point2, centre: Point3) -> Side {
    let n = Vec3::from(s.normal(uv, ABOVE).unwrap());
    if n.dot(centre - s.point(uv)) > 0.0 {
        Side::Front
    } else {
        Side::Back
    }
}

/// The wedge between the plane `z = 0` and the plane through the x axis along
/// `(0, cos a, sin a)`, its edge the spine, both rails on the edge: the closed-form centre
/// is `(t, r cot(a/2), r)`, the feet's parameters `(t, r cot(a/2))` and `(t, centre . e)`.
struct Wedge {
    cos: f64,
    sin: f64,
}

impl Wedge {
    fn e(&self) -> Vec3 {
        Vec3::new(0.0, self.cos, self.sin)
    }

    fn cot_half(&self) -> f64 {
        (1.0 + self.cos) / self.sin
    }

    fn blend(&self, size: Size) -> Blend {
        let o = Point3::ORIGIN;
        let p1 = plane(o, Vec3::new(0.0, 0.0, 1.0));
        let p2 = plane(o, Vec3::new(0.0, -self.sin, self.cos));
        let edge = rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0));
        Blend::new(
            [
                Support::new(Arc::new(p1), Side::Front, edge.clone()),
                Support::new(Arc::new(p2), Side::Back, edge),
            ],
            x_line(o),
            size,
            Section::Circle,
        )
        .unwrap()
    }

    fn centre(&self, t: f64, r: f64) -> Point3 {
        Point3::new(t, r * self.cot_half(), r)
    }

    fn uv(&self, t: f64, r: f64) -> [Point2; 2] {
        let c = self.centre(t, r) - Point3::ORIGIN;
        [
            Point2::new(t, r * self.cot_half()),
            Point2::new(t, c.dot(self.e())),
        ]
    }
}

/// The wedges at 90 degrees (exact frames), at `cos a = 3/5` and at `cos a = -3/5`.
const WEDGES: [Wedge; 3] = [
    Wedge { cos: 0.0, sin: 1.0 },
    Wedge { cos: 0.6, sin: 0.8 },
    Wedge {
        cos: -0.6,
        sin: 0.8,
    },
];

fn holds(i: Ivl, x: f64, slack: f64) -> bool {
    i.lo - slack <= x && x <= i.hi + slack
}

/// A constant round between two planes: the station is at the closed-form centre within
/// its certified bound, its proved box holds the closed-form feet, and the bound is small.
#[test]
fn constant_round_between_planes_is_at_the_closed_form_centre() {
    for w in &WEDGES {
        for r in [0.5, 2.0, 7.25] {
            let b = w.blend(Size::Constant(mm(r)));
            let mut cache = StationCache::new();
            for t in [-3.0, 0.0, 1.5, 10.0] {
                let s = b.station_in(t, &mut cache).unwrap();
                let truth = w.centre(t, r);
                let gap = s.centre().distance(truth);
                assert!(s.bound() < 1e-9, "{} {}", s.bound(), w.cos);
                assert!(gap <= s.bound() + 1e-14 * (1.0 + r), "{gap} {}", s.bound());
                assert_eq!(s.radius(), r);
                let [a, c] = w.uv(t, r);
                let p = s.proved();
                let slack = 1e-14 * (1.0 + r + t.abs());
                for (box_, x) in p.iter().zip([a.x, a.y, c.x, c.y]) {
                    assert!(holds(*box_, x, slack), "{box_:?} {x} {}", w.cos);
                }
                let feet = s.feet();
                assert!(feet[0].distance(Point3::new(t, r * w.cot_half(), 0.0)) <= 1e-12);
                assert!((feet[1].distance(truth) - r).abs() <= 1e-12);
            }
        }
    }
}

/// The feet without the station's proof are the station's, bit for bit, from a start beside
/// them too, with nothing to speak of left of the system.
#[test]
fn unproved_feet_are_the_stations() {
    for w in &WEDGES {
        let b = w.blend(Size::Constant(mm(2.0)));
        for t in [-3.0, 0.0, 1.5] {
            let [p, q] = w.uv(t, 2.0);
            let seed = [
                Point2::new(p.x + 0.1, p.y - 0.2),
                Point2::new(q.x - 0.1, q.y + 0.2),
            ];
            let s = b.station_from(t, seed).unwrap();
            let n = b.feet_from(t, seed).unwrap();
            assert_eq!((n.uv, n.feet, n.centre), (s.uv(), s.feet(), s.centre()));
            assert_eq!((n.t, n.offsets), (s.t(), s.offsets()));
            assert!(n.residual < 1e-13, "{}", n.residual);
            assert_eq!(s.near(), n, "the station's own values");
        }
    }
    // unequal offsets: each support's own (row PF2500: the scan judges these values)
    let w = WEDGES[0].blend(Size::Constant(mm(1.0)));
    let b = Blend::new(
        w.supports().clone(),
        w.spine().clone(),
        Size::Offsets([mm(1.0), mm(3.0)]),
        Section::Chord,
    )
    .unwrap();
    let seed = WEDGES[0].uv(0.5, 2.0);
    let s = b.station_from(0.5, seed).unwrap();
    let n = b.feet_from(0.5, seed).unwrap();
    assert_eq!((n.t, n.offsets, n.uv), (s.t(), s.offsets(), s.uv()));
    assert_eq!(s.near(), n);
    let b = WEDGES[0].blend(Size::Constant(mm(2.0)));
    let at = [Point2::new(0.0, 2.0); 2];
    assert!(b.feet_from(f64::NAN, at).is_err());
}

/// At the square edge the frames are exact, so the proved box holds the exact feet with no
/// slack.
#[test]
fn square_edge_box_holds_the_exact_feet() {
    let w = &WEDGES[0];
    let b = w.blend(Size::Constant(mm(2.0)));
    let s = b.station_in(1.5, &mut StationCache::new()).unwrap();
    let p = s.proved();
    for (box_, x) in p.iter().zip([1.5, 2.0, 1.5, 2.0]) {
        assert!(holds(*box_, x, 0.0), "{box_:?} {x}");
    }
}

/// A chord-width round between two planes: the radius is `w / (2 cos(a/2))` and the feet
/// are `w` apart.
#[test]
fn chord_width_round_between_planes() {
    for wedge in &WEDGES {
        let width = 3.0;
        let b = wedge.blend(Size::ChordWidth(mm(width)));
        let half_cos = ((1.0 + wedge.cos) / 2.0).sqrt();
        let r = width / (2.0 * half_cos);
        let s = b.station_in(0.75, &mut StationCache::new()).unwrap();
        assert!((s.radius() - r).abs() <= 1e-12 * r, "{} {r}", s.radius());
        let [f1, f2] = s.feet();
        assert!((f1.distance(f2) - width).abs() <= 2.0 * s.bound() + 1e-12);
        assert!(s.centre().distance(wedge.centre(0.75, r)) <= s.bound() + 1e-12);
    }
}

/// A chamfer of two offsets `r1`, `r2` across a wedge of angle `a`: its feet lie the
/// setbacks `d1 = (r2 + r1 cos a) / sin a` and `d2 = (r1 + r2 cos a) / sin a` from the edge
/// along each plane (the triangle of the edge, the point and its feet), and the chamfer is
/// the plane through the feet's lines (row BL17).
#[test]
fn two_offsets_chamfer_a_wedge_at_the_trigonometric_setbacks() {
    for wedge in &WEDGES {
        let (r1, r2) = (0.7, 1.9);
        let w = wedge.blend(Size::Constant(mm(1.0)));
        let [s0, s1] = w.supports().clone();
        let b = Blend::new(
            [s0, s1],
            w.spine().clone(),
            Size::Offsets([mm(r1), mm(r2)]),
            Section::Chord,
        )
        .unwrap();
        let st = b.station_in(0.75, &mut StationCache::new()).unwrap();
        let d1 = (r2 + r1 * wedge.cos) / wedge.sin;
        let d2 = (r1 + r2 * wedge.cos) / wedge.sin;
        let [f1, f2] = st.feet();
        let want1 = Point3::new(0.75, d1, 0.0);
        let want2 = Point3::new(0.75, 0.0, 0.0) + wedge.e() * d2;
        let slack = st.bound() + 1e-12;
        assert!(f1.distance(want1) <= slack, "{f1:?} {want1:?}");
        assert!(f2.distance(want2) <= slack, "{f2:?} {want2:?}");
        assert_eq!(st.offsets(), [r1, r2]);
        let Some(ExactRound::Plane(p)) = b.exact() else {
            panic!("a chamfer across a wedge is a plane: {:?}", b.exact());
        };
        let n = *p.frame().z();
        for q in [want1, want2, want1 + Vec3::new(5.0, 0.0, 0.0)] {
            assert!((q - p.frame().origin()).dot(n).abs() <= 1e-12, "{q:?}");
        }
    }
}

/// Two offsets need a chord: no ball touches both supports.
#[test]
fn two_offsets_refuse_a_round_section() {
    let w = WEDGES[0].blend(Size::Constant(mm(1.0)));
    let got = Blend::new(
        w.supports().clone(),
        w.spine().clone(),
        Size::Offsets([mm(1.0), mm(2.0)]),
        Section::Circle,
    );
    assert_eq!(
        got,
        Err(BlendError::OffsetsNeedChord {
            section: Section::Circle
        })
    );
    let got = Blend::new(
        w.supports().clone(),
        w.spine().clone(),
        Size::Offsets([mm(1.0), mm(0.0)]),
        Section::Conic(Rho::new(0.5).unwrap()),
    );
    assert!(matches!(got, Err(BlendError::SizeNotPositive { .. })));
    // a chord's offsets may be signed, but one of them stands off its support (row PF1864)
    for o in [[0.0, 0.0], [-1.0, 0.0], [-1.0, -2.0]] {
        let got = Blend::new(
            w.supports().clone(),
            w.spine().clone(),
            Size::Offsets(o.map(mm)),
            Section::Chord,
        );
        assert!(
            matches!(got, Err(BlendError::SizeNotPositive { .. })),
            "{o:?}"
        );
    }
}

/// A conic's signed offsets stand off both supports by more than a millionth of the larger, on
/// either side of them and in either order (row `PF4358`).
#[test]
fn a_conics_offsets_stand_off_both_supports_on_either_side() {
    let w = WEDGES[0].blend(Size::Constant(mm(1.0)));
    let built = |o: [f64; 2]| {
        Blend::new(
            w.supports().clone(),
            w.spine().clone(),
            Size::Offsets(o.map(mm)),
            Section::Conic(Rho::new(0.5).unwrap()),
        )
        .is_ok()
    };
    let edge = 1e-6_f64;
    for (small, holds) in [
        (0.0, false),
        (5e-7, false),
        (edge.next_down(), false),
        (edge, false),
        (edge.next_up(), true),
        (0.5, true),
    ] {
        for s in [small, -small] {
            for o in [[1.0, s], [s, 1.0]] {
                assert_eq!(built(o), holds, "{o:?}");
            }
        }
    }
    for o in [[-1.0, -0.5], [f64::NAN, 1.0], [1.0, f64::INFINITY]] {
        assert!(!built(o), "{o:?}");
    }
}

/// A chord of signed offsets (row PF1864, the pin's #25564): across the acute wedge
/// `cos a = 3/5` a point on a support or past it is still the point of the feet at the
/// setbacks `d1 = (r2 + r1 cos a) / sin a` and `d2 = (r1 + r2 cos a) / sin a`, both positive,
/// and the chamfer is the plane through them.
#[test]
fn a_chord_of_signed_offsets_cuts_at_the_trigonometric_setbacks() {
    let wedge = &WEDGES[1];
    for (r1, r2) in [(-0.3, 1.9), (0.0, 1.9), (1.9, 0.0), (1.9, -0.3)] {
        let w = wedge.blend(Size::Constant(mm(1.0)));
        let [s0, s1] = w.supports().clone();
        let b = Blend::new(
            [s0, s1],
            w.spine().clone(),
            Size::Offsets([mm(r1), mm(r2)]),
            Section::Chord,
        )
        .unwrap();
        let st = b.station_in(0.75, &mut StationCache::new()).unwrap();
        let d1 = (r2 + r1 * wedge.cos) / wedge.sin;
        let d2 = (r1 + r2 * wedge.cos) / wedge.sin;
        assert!(d1 > 0.0 && d2 > 0.0);
        let [f1, f2] = st.feet();
        let want1 = Point3::new(0.75, d1, 0.0);
        let want2 = Point3::new(0.75, 0.0, 0.0) + wedge.e() * d2;
        let slack = st.bound() + 1e-12;
        assert!(f1.distance(want1) <= slack, "{r1} {r2}: {f1:?} {want1:?}");
        assert!(f2.distance(want2) <= slack, "{r1} {r2}: {f2:?} {want2:?}");
        let Some(ExactRound::Plane(p)) = b.exact() else {
            panic!("a chamfer across a wedge is a plane: {:?}", b.exact());
        };
        let n = *p.frame().z();
        for q in [want1, want2, want1 + Vec3::new(5.0, 0.0, 0.0)] {
            assert!((q - p.frame().origin()).dot(n).abs() <= 1e-12, "{q:?}");
        }
    }
}

/// A cache hit equals a fresh solve, bit for bit, and a cache used with another blend
/// answers for the new one.
#[test]
fn cache_hit_equals_fresh_solve() {
    let b = WEDGES[1].blend(Size::Constant(mm(1.25)));
    let other = WEDGES[2].blend(Size::Constant(mm(1.25)));
    let mut cache = StationCache::new();
    let first = b.station_in(0.3, &mut cache).unwrap();
    for t in [0.1, 0.2, 0.4] {
        b.station_in(t, &mut cache).unwrap();
    }
    let hit = b.station_in(0.3, &mut cache).unwrap();
    let fresh = b.station_in(0.3, &mut StationCache::new()).unwrap();
    assert_eq!(first, hit);
    assert_eq!(hit, fresh);
    let theirs = other.station_in(0.3, &mut cache).unwrap();
    assert_eq!(
        theirs,
        other.station_in(0.3, &mut StationCache::new()).unwrap()
    );
    assert_ne!(theirs.centre(), hit.centre());
    // past the slots: the oldest is replaced, the answers do not change
    for k in 0..(2 * StationCache::SLOTS) {
        let t = 0.05 * k as f64;
        let s = b.station_in(t, &mut cache).unwrap();
        assert_eq!(s, b.station_in(t, &mut StationCache::new()).unwrap());
    }
}

/// The definition is plain data: equal clones, `Send + Sync`, no cache inside.
#[test]
fn blend_is_plain_shareable_data() {
    fn shared<T: Send + Sync>() {}
    shared::<Blend>();
    let b = WEDGES[1].blend(Size::Constant(mm(1.0)));
    let c = b.clone();
    b.station_in(0.5, &mut StationCache::new()).unwrap();
    assert_eq!(b, c);
    assert_ne!(b, WEDGES[1].blend(Size::Constant(mm(1.5))));
}

/// Read with its supports in the other order (row `PF9139`), a held chamfer keeps each face's own
/// distance and own way off the edge, and its feet change places; read so twice it is as it was.
/// The ways are no part of the definition, so they are asked for by name.
#[test]
fn a_blend_read_the_other_way_takes_each_supports_fields_along() {
    let wedge = &WEDGES[1];
    let [s0, s1] = wedge.blend(Size::Constant(mm(1.0))).supports().clone();
    let spine = wedge.blend(Size::Constant(mm(1.0))).spine().clone();
    let size = Size::Offsets([mm(0.7), mm(1.9)]);
    let mut b = Blend::new([s0, s1], spine, size, Section::Chord).unwrap();
    b.narrows = [true, false];
    b.opens = Opens {
        into: [Some(true), None],
        over: [0.25, 2.0],
    };
    let turned = b.other_way();
    assert_eq!(turned.size, Size::Offsets([mm(1.9), mm(0.7)]));
    assert_eq!(turned.narrows, b.narrows);
    assert_eq!(turned.opens.into, [None, Some(true)]);
    assert_eq!(turned.opens.over, b.opens.over);
    let at = |b: &Blend| b.station_in(0.75, &mut StationCache::new()).unwrap();
    let ([f0, f1], [g1, g0]) = (at(&b).feet(), at(&turned).feet());
    let slack = at(&b).bound() + at(&turned).bound() + 1e-12;
    assert!(f0.distance(g0) <= slack && f1.distance(g1) <= slack);
    let back = turned.other_way();
    assert_eq!(back, b);
    assert_eq!(back.opens.into, b.opens.into);
}

/// A plane and a cylinder of radius `R` on it along the x axis: the round of radius `r` in
/// their corner has its centre at `(t, 2 sqrt(R r), r)`. The rails are off the feet, so
/// Newton does the work; the cylinder in closed form and as its NURBS net agree.
#[test]
fn round_between_plane_and_cylinder() {
    let (big, r) = (3.0_f64, 0.75_f64);
    let y = 2.0 * (big * r).sqrt();
    let axis_frame = Frame::new(
        Point3::new(0.0, 0.0, big),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    let cyl = Surface::Cylinder(Cylinder::new(axis_frame, mm(big), Sense::Forward).unwrap());
    let floor = plane(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0));
    let centre = |t: f64| Point3::new(t, y, r);
    let axis_at = |t: f64| Point3::new(t, 0.0, big);
    let cyl_foot = |t: f64| {
        let c = centre(t);
        axis_at(t) + (c - axis_at(t)) * (big / (big + r))
    };
    let Surface::Cylinder(k) = &cyl else {
        unreachable!()
    };
    let foot_uv = k.invert(cyl_foot(0.0), None).into_foot().at;
    let ex = Extent2d::from_bounds(foot_uv.x - 1.0, -5.0, foot_uv.x + 1.0, 5.0).unwrap();
    let net = Surface::Nurbs(Arc::new(cyl.to_nurbs(&ex).unwrap()));
    let floor_rail = rail(Point2::new(0.0, y - 0.2), Vec2::new(1.0, 0.0));
    let cyl_rail = rail(Point2::new(foot_uv.x + 0.1, 0.0), Vec2::new(0.0, 1.0));
    let mut found = Vec::new();
    for second in [cyl.clone(), net] {
        let s0 = side_towards(&floor, Point2::new(0.0, y), centre(0.0));
        let s1 = side_towards(&second, foot_uv, centre(0.0));
        let b = Blend::new(
            [
                Support::new(Arc::new(floor.clone()), s0, floor_rail.clone()),
                Support::new(Arc::new(second), s1, cyl_rail.clone()),
            ],
            x_line(Point3::new(0.0, y, r)),
            Size::Constant(mm(r)),
            Section::Circle,
        )
        .unwrap();
        let mut cache = StationCache::new();
        for t in [-1.0, 0.0, 2.5] {
            let s = b.station_in(t, &mut cache).unwrap();
            assert!(s.bound() < 1e-9, "{}", s.bound());
            assert!(s.centre().distance(centre(t)) <= s.bound() + 1e-13);
            assert!(s.feet()[1].distance(cyl_foot(t)) <= s.bound() + 1e-13);
            found.push(s.centre());
        }
    }
    for (a, b) in found.iter().zip(&found[3..]) {
        assert!(a.distance(*b) <= 1e-12);
    }
}

/// Pin #25627: far from the origin the rounding of the feet's coordinates moves Newton's
/// step by more than a fixed fraction of the feet's parameters, so a stop relative to the
/// parameters is never met (the pin's station stopped there only after it added
/// `foot_move`'s stop at 64 ulps of the feet's coordinates). scx's `newton` stops where
/// its step stops shrinking, wherever the part lies, and Krawczyk's box proves the root:
/// [`round_between_plane_and_cylinder`]'s round moved 0, 1000, 5000 and 10000 along all
/// three axes, the cylinder in closed form and as its NURBS net, is at its closed-form
/// centre within the station's bound, and that bound grows only with the coordinates'
/// rounding there.
#[test]
fn a_round_far_from_the_origin_is_solved_and_proved() {
    let (big, r) = (3.0_f64, 0.75_f64);
    let y = 2.0 * (big * r).sqrt();
    for far in [0.0, 1000.0, 5000.0, 10000.0] {
        let o = Vec3::new(far, -0.5 * far, 0.25 * far);
        let axis_frame = Frame::new(
            Point3::new(0.0, 0.0, big) + o,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, -1.0),
        )
        .unwrap();
        let cyl = Surface::Cylinder(Cylinder::new(axis_frame, mm(big), Sense::Forward).unwrap());
        let floor = plane(Point3::ORIGIN + o, Vec3::new(0.0, 0.0, 1.0));
        let centre = |t: f64| Point3::new(t, y, r) + o;
        let axis_at = |t: f64| Point3::new(t, 0.0, big) + o;
        let cyl_foot = |t: f64| {
            let c = centre(t);
            axis_at(t) + (c - axis_at(t)) * (big / (big + r))
        };
        let Surface::Cylinder(k) = &cyl else {
            unreachable!()
        };
        let foot_uv = k.invert(cyl_foot(0.0), None).into_foot().at;
        let ex = Extent2d::from_bounds(foot_uv.x - 1.0, -5.0, foot_uv.x + 1.0, 5.0).unwrap();
        let net = Surface::Nurbs(Arc::new(cyl.to_nurbs(&ex).unwrap()));
        let floor_rail = rail(Point2::new(0.0, y - 0.2), Vec2::new(1.0, 0.0));
        let cyl_rail = rail(Point2::new(foot_uv.x + 0.1, 0.0), Vec2::new(0.0, 1.0));
        // the coordinates' rounding there (an ulp of 10000 is 1.8e-12): the proved box
        // grows with it, about 4e-14 of the distance, and stays within 1e-13 of it
        let rounding = 1e-13 * (o.length() + 10.0);
        let ulps = 4.0 * f64::EPSILON * (o.length() + big + r);
        for second in [cyl.clone(), net] {
            let s0 = side_towards(&floor, Point2::new(0.0, y), centre(0.0));
            let s1 = side_towards(&second, foot_uv, centre(0.0));
            let b = Blend::new(
                [
                    Support::new(Arc::new(floor.clone()), s0, floor_rail.clone()),
                    Support::new(Arc::new(second), s1, cyl_rail.clone()),
                ],
                x_line(Point3::new(0.0, y, r) + o),
                Size::Constant(mm(r)),
                Section::Circle,
            )
            .unwrap();
            let mut cache = StationCache::new();
            for t in [-1.0, 0.0, 2.5] {
                let s = b.station_in(t, &mut cache).unwrap();
                assert!(
                    s.bound() <= rounding,
                    "{far}: bound {} over {rounding}",
                    s.bound()
                );
                let gap = s.centre().distance(centre(t));
                assert!(gap <= s.bound() + ulps, "{far}: centre off by {gap}");
                let foot = s.feet()[1].distance(cyl_foot(t));
                assert!(foot <= s.bound() + ulps, "{far}: foot off by {foot}");
            }
        }
    }
}

/// The image of a rail under the surface's uv map and the spine's reparameterisation
/// `t' = (t + by) / stretch`: `rail'(t') = map(rail(t' stretch - by))`.
fn moved_rail(origin: Point2, direction: Vec2, map: &UvMap, by: f64, stretch: f64) -> Curve2 {
    let m = map.matrix();
    let lin = |d: Vec2| Vec2::new(m[0][0] * d.x + m[0][1] * d.y, m[1][0] * d.x + m[1][1] * d.y);
    let start = map.apply(origin - direction * by);
    rail(start, lin(direction) * stretch)
}

/// Under a rigid motion and under a scaling by `s` the station moves with the blend: the
/// centre and feet are the images, the radius scales by `s`, the feet's parameters by the
/// uv map.
#[test]
fn station_is_rigid_and_scale_invariant() {
    let w = &WEDGES[1];
    let r = 1.5;
    let maps = [
        (
            Affine::rotation(Point3::new(1.0, -2.0, 0.5), Vec3::new(0.3, 0.4, 1.2), 0.7).unwrap(),
            1.0,
        ),
        (Affine::translation(Vec3::new(4.0, -1.0, 2.5)), 1.0),
        (
            Affine::uniform_scaling(Point3::new(0.5, 0.25, -1.0), 2.5).unwrap(),
            2.5,
        ),
    ];
    let base = w.blend(Size::Constant(mm(r)));
    let edge_origin = Point2::new(0.0, 0.0);
    let edge_dir = Vec2::new(1.0, 0.0);
    for (a, scale) in maps {
        let (spine, shift) = base.spine().own().transformed(&a).unwrap();
        let supports = base.supports().clone().map(|s| {
            let (moved, map) = s.surface().transformed(&a).unwrap();
            let rail = moved_rail(edge_origin, edge_dir, &map, shift.by(), shift.stretch());
            (Support::new(Arc::new(moved), s.side(), rail), map)
        });
        let maps_uv = [supports[0].1, supports[1].1];
        let moved = Blend::new(
            supports.map(|(s, _)| s),
            spine,
            Size::Constant(mm(r * scale)),
            Section::Circle,
        )
        .unwrap();
        for t in [-2.0, 0.5, 3.0] {
            let s = base.station_in(t, &mut StationCache::new()).unwrap();
            let m = moved
                .station_in(shift.apply(t), &mut StationCache::new())
                .unwrap();
            let tol = s.bound() * scale + m.bound() + 1e-12 * scale * (1.0 + t.abs());
            assert!(m.centre().distance(a.apply(s.centre())) <= tol, "{a:?}");
            for (fm, fs) in m.feet().iter().zip(s.feet()) {
                assert!(fm.distance(a.apply(fs)) <= tol);
            }
            assert!((m.radius() - s.radius() * scale).abs() <= 1e-12 * scale);
            for ((um, us), map) in m.uv().iter().zip(s.uv()).zip(&maps_uv) {
                assert!(um.distance(map.apply(us)) <= 1e-9 * scale, "{um:?} {us:?}");
            }
        }
    }
}

/// Typed refusals: a size that is not positive, a conic's rho outside `(0, 1)`, a spine
/// parameter not finite, and parallel planes (no ball touches both) undecided.
#[test]
fn refusals_are_typed() {
    let w = &WEDGES[1];
    let edge = rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0));
    let p = Arc::new(plane(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0)));
    let support = Support::new(p.clone(), Side::Front, edge.clone());
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let e = Blend::new(
            [support.clone(), support.clone()],
            x_line(Point3::ORIGIN),
            Size::Constant(mm(bad)),
            Section::Circle,
        )
        .unwrap_err();
        assert_eq!(e.name(), "blend_size_not_positive");
    }
    for rho in [0.0, 1.0, -0.5, f64::NAN] {
        assert!(matches!(
            Rho::new(rho),
            Err(SectionError::RhoOutOfRange { .. })
        ));
    }
    assert_eq!(Rho::new(0.5).unwrap().get(), 0.5);
    let b = w.blend(Size::Constant(mm(1.0)));
    let e = b
        .station_in(f64::NAN, &mut StationCache::new())
        .unwrap_err();
    assert_eq!(e.name(), "station_param_not_finite");
    // two parallel planes 1 mm apart facing each other, a round of radius 2: no station
    let up = Arc::new(plane(Point3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 0.0, 1.0)));
    let b = Blend::new(
        [
            Support::new(p, Side::Front, edge.clone()),
            Support::new(up, Side::Back, edge),
        ],
        x_line(Point3::ORIGIN),
        Size::Constant(mm(2.0)),
        Section::Circle,
    )
    .unwrap();
    let e = b.station_in(0.0, &mut StationCache::new()).unwrap_err();
    assert!(matches!(e, StationError::Undecided { t: 0.0, .. }), "{e:?}");
}

/// A rail held at a sphere's pole seeds a foot with no normal (`S_u = 0` there): the station
/// names that support and does not guess.
#[test]
fn a_foot_with_no_normal_names_its_support() {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 2.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ball = Surface::Sphere(crate::Sphere::new(frame, mm(1.0), Sense::Forward).unwrap());
    let floor = plane(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0));
    let b = Blend::new(
        [
            Support::new(
                Arc::new(floor),
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
            ),
            Support::new(
                Arc::new(ball),
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
            ),
        ],
        x_line(Point3::ORIGIN),
        Size::Constant(mm(0.5)),
        Section::Circle,
    )
    .unwrap();
    let e = b.station_in(0.0, &mut StationCache::new()).unwrap_err();
    assert!(
        matches!(e, StationError::NoFoot { t: 0.0, support: 1 }),
        "{e:?}"
    );
}

/// A cubic spine whose first two control points are one: the blend reads its start by the
/// direction `D = C' / |t - t0|` (row `PF1246`), with the curvature there proved finite for
/// a cubic along one line (the x axis written `[0, 0, 1, 2]`) and infinite for one whose third
/// point is off that line; its far end has speed and no lead.
#[test]
fn a_spine_still_at_its_start_is_led_and_its_turn_decided() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let w = &WEDGES[0];
    let cubic = |p2: [f64; 3]| -> Curve {
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![[0.0; 3], [0.0; 3], p2, [2.0, 0.0, 0.0]];
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()))
    };
    for (p2, turn) in [
        ([1.0, 0.0, 0.0], EndTurn::Finite),
        ([1.0, 0.0, 1.0], EndTurn::Infinite),
    ] {
        let base = w.blend(Size::Constant(mm(1.0)));
        let b = Blend::new(
            base.supports().clone(),
            cubic(p2),
            Size::Constant(mm(1.0)),
            Section::Circle,
        )
        .unwrap();
        let lead = b.lead_at(0.0).unwrap();
        assert_eq!(lead.t0(), 0.0);
        assert_eq!(lead.turn(), turn, "{p2:?}");
        assert!(b.lead_at(0.5).is_some_and(|l| l.t0() == 0.0));
        // D is C' over t, along it, with no rounding in its direction near the start
        let d = lead.jet::<0>(1e-9).point - Point3::ORIGIN;
        let c1 = b.spine().jet::<1>(0.25, Approach::Above).d[0];
        let d4 = lead.jet::<0>(0.25).point - Point3::ORIGIN;
        assert!((c1 * 4.0 - d4).length() < 1e-12, "{c1:?} {d4:?}");
        assert!(d.length() > 1.0, "{d:?}");
    }
    let plain = WEDGES[0].blend(Size::Constant(mm(1.0)));
    assert!(plain.lead_at(0.0).is_none());
}

/// Row `PF1594`: a rail span's box runs past a NURBS support's domain (where the support is
/// its end piece's polynomial continued) on either axis; an analytic kind has no domain.
/// The trace halves a least-step try only where a support's normal is not enclosed over
/// such a box.
#[test]
fn a_box_past_a_nurbs_patch_runs_past_its_domain_and_an_analytic_never_does() {
    use scx_nurbs_surface::ParamAxis;
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 3.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    let cyl = Surface::Cylinder(Cylinder::new(frame, mm(3.0), Sense::Forward).unwrap());
    let ex = Extent2d::from_bounds(-1.0, -5.0, 1.0, 5.0).unwrap();
    let net = cyl.to_nurbs(&ex).unwrap();
    let (du, dv) = (
        net.knot_vector(ParamAxis::U).domain(),
        net.knot_vector(ParamAxis::V).domain(),
    );
    let (u, v) = (Ivl::new(du.min(), du.max()), Ivl::new(dv.min(), dv.max()));
    let net = Surface::Nurbs(Arc::new(net));
    let w = du.max() - du.min();
    let beyond = Ivl::new(du.min() + 0.25 * w, du.max() + 0.25 * w);
    assert!(!breaks::past_domain(&net, u, v));
    assert!(breaks::past_domain(&net, beyond, v));
    assert!(breaks::past_domain(
        &net,
        u,
        Ivl::new(dv.min() - 1e-9, dv.max())
    ));
    assert!(!breaks::past_domain(&cyl, beyond, Ivl::new(-1e9, 1e9)));
}

/// Row `PF3837`: a ball of radius 1 inside the sphere of radius 5 about `(0, 0, 10)` and
/// on the plane `y = 0` (pt-31c4's third edge), Newton started where the band check's sampled
/// arm starts it: the edge's point dropped on the sphere (its seam, `u = 0`) and the foot on
/// the plane of the centre of the ball standing there. Its second step is longer than its
/// first, so [`Blend::feet_from`] stops after one step, 0.14 off the system;
/// [`Blend::feet_settled_from`] goes on to the ball, 1 off the plane and 4 from the sphere's
/// centre, as the pin's plane solve does.
#[test]
fn a_solve_settled_on_its_residual_reaches_the_ball_a_stop_on_the_step_does_not() {
    use scx_num::budget::{Budget, Stop};

    let x = Vec3::new(1.0, 0.0, 0.0);
    let c = Point3::new(0.0, 0.0, 10.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let sphere = Surface::Sphere(
        crate::Sphere::new(Frame::new(c, z, x).unwrap(), mm(5.0), Sense::Forward).unwrap(),
    );
    let wall = Surface::Plane(Plane::new(
        Frame::new(Point3::new(-10.0, 0.0, -10.0), Vec3::new(0.0, 1.0, 0.0), z).unwrap(),
    ));
    let spine = Curve::Circle(
        scx_curve::Circle::new(
            Frame::new(c, Vec3::new(0.0, -1.0, 0.0), x).unwrap(),
            mm(5.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let edge = rail(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0));
    let b = Blend::new(
        [
            Support::new(Arc::new(sphere.clone()), Side::Back, edge.clone()),
            Support::new(Arc::new(wall.clone()), Side::Front, edge),
        ],
        spine,
        Size::Constant(mm(1.0)),
        Section::Circle,
    )
    .unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    for t in [0.0222, 0.1, 0.3] {
        let p = b.spine().point(t);
        let on = sphere
            .invert(p, None, None, &mut budget, &stop)
            .unwrap()
            .foot()
            .at;
        assert!(on.x.abs() < 1e-12, "{on:?}");
        let n = Vec3::from(sphere.normal(on, ABOVE).unwrap());
        let centre = sphere.point(on) - n;
        let carried = wall
            .invert(centre, None, None, &mut budget, &stop)
            .unwrap()
            .foot()
            .at;
        let seed = [on, carried];
        let stopped = b.feet_from(t, seed).unwrap();
        assert!(stopped.residual > 0.1, "{}", stopped.residual);
        let settled = b.feet_settled_from(t, seed).unwrap();
        assert!(settled.residual < 1e-13, "{}", settled.residual);
        assert!(
            (settled.centre.y - 1.0).abs() < 1e-13,
            "{:?}",
            settled.centre
        );
        assert!(
            (settled.centre.distance(c) - 4.0).abs() < 1e-13,
            "{:?}",
            settled.centre
        );
    }
}

/// Row `PF7364`: one spine read at speeds from `1e-9` to `1e9`, a thousand from the origin, a ball
/// of 1 between two planar walls whose nets run along the edge on one uneven parameter, their cubic
/// `x(u)` of 0, 0.1, 9.9 and 10. At `x = X` the ball stands at `(X, 1, 1)`. From every start,
/// what the solver reports is how far its feet are off the ball, whatever the speed: a start that
/// comes in at speed one comes in at each, its ball that one to the rounding, and none is said to be
/// in with its feet off the station's plane.
#[test]
fn a_station_is_told_from_a_miss_whatever_the_spines_speed() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};

    let (x, y, z) = (Vec3::X, Vec3::Y, Vec3::Z);
    let c = Point3::new(1000.0, 1000.0, 1000.0);
    let knots = |degree: usize, to: f64| {
        let ends = [0.0, to].map(|k| vec![k; degree + 1]);
        KnotVector::new(degree, ends.concat()).unwrap()
    };
    let wall = |up: Vec3| {
        let row = |along: f64| [0.0, 10.0].map(|v| (c + x * along + up * v).to_array());
        let points = [0.0, 0.1, 9.9, 10.0].map(row).concat();
        let net = Net::new(4, 2, points).unwrap();
        let net = NurbsSurface::new(knots(3, 1.0), knots(1, 1.0), net, None).unwrap();
        Surface::Nurbs(Arc::new(net))
    };
    let blend = |to: f64| {
        let ends = vec![c.to_array(), (c + x * 10.0).to_array()];
        let spine = NurbsCurve::new(knots(1, to), ends, None).unwrap();
        let edge = rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0));
        let support = |up, side| Support::new(Arc::new(wall(up)), side, edge.clone());
        Blend::new(
            [support(y, Side::Back), support(z, Side::Front)],
            Curve::Nurbs(Arc::new(spine)),
            Size::Constant(mm(1.0)),
            Section::Circle,
        )
        .unwrap()
    };
    let starts = [0.02, 0.2, 0.35, 0.5, 0.65, 0.8, 0.98];
    // the share of the resolution a sampled station is held to
    let settled = 1e-8;
    for at in [0.3, 0.98] {
        let on = c + x * (10.0 * at);
        let run = |to: f64, feet: [f64; 2]| {
            let b = blend(to);
            let seed = feet.map(|u| Point2::new(u, 0.1));
            [
                b.feet_from(at * to, seed),
                b.feet_settled_from(at * to, seed),
            ]
        };
        let mut came = 0;
        for feet in starts.iter().flat_map(|&u| starts.map(|v| [u, v])) {
            let one = run(10.0, feet);
            for speed in [1e-9, 1e-6, 1e-3, 1e3, 1e6, 1e9] {
                for (one, got) in one.iter().zip(run(10.0 / speed, feet)) {
                    let what = format!("{at} {feet:?} {speed:e}: {one:?} {got:?}");
                    let is_in = |n: &FeetNear| n.residual <= settled;
                    // one resting on a wall's continuation, where its cubic comes back past the
                    // last knot and its normal turns over, is a ball too
                    let is_ball = |n: &FeetNear| {
                        let off = n.centre - on;
                        let y_z = (off.y.abs() - 1.0).abs().max((off.z.abs() - 1.0).abs());
                        off.x.abs().max(y_z) < 1e-8
                    };
                    if let Ok(n) = &got {
                        assert_eq!(is_in(n), is_ball(n), "{what}");
                    }
                    if one.as_ref().is_ok_and(is_in) {
                        assert!(got.as_ref().is_ok_and(is_in), "{what}");
                        came += 1;
                    }
                }
            }
        }
        assert!(came > 300, "{at}: {came}");
    }
}

/// Row `PF7364`: a held chamfer between the two uneven walls of
/// [`a_station_is_told_from_a_miss_whatever_the_spines_speed`], its feet at `(X, 1, 0)` and
/// `(X, 0, 1)`: at any speed what is said to be in is there, and a start that comes in at speed one
/// comes in from `1e-6` to `1e6`.
#[test]
fn a_held_chamfer_is_told_from_a_miss_whatever_the_spines_speed() {
    let (x, y, z) = (Vec3::X, Vec3::Y, Vec3::Z);
    let c = Point3::new(1000.0, 1000.0, 1000.0);
    let wall = |up: Vec3| {
        let row = |along: f64| [0.0, 10.0].map(|v| (c + x * along + up * v).to_array());
        net(3, 1, [0.0, 0.1, 9.9, 10.0].map(row).concat())
    };
    let walls = [wall(y), wall(z)];
    let blend = |speed: f64| held([1.0, 1.0], walls.clone(), c, x * 10.0, 10.0 / speed);
    let starts = [0.02, 0.2, 0.35, 0.5, 0.65, 0.8, 0.98];
    for at in [0.3, 0.98] {
        let on = c + x * (10.0 * at);
        let mut came = 0;
        for feet in starts.iter().flat_map(|&u| starts.map(|v| [u, v])) {
            let seed = feet.map(|u| Point2::new(u, 0.15));
            let run = |speed: f64| blend(speed).feet_from(at * (10.0 / speed), seed);
            let is_in = |n: &FeetNear| n.residual <= 1e-8;
            let one = run(1.0);
            for e in [-9, -6, -3, 0, 3, 6, 9] {
                let got = run(fmath::powi(10.0, e));
                let what = format!("{at} {feet:?} 1e{e}: {one:?} {got:?}");
                if let Ok(n) = &got {
                    // on a wall or on its continuation past the edge, 1 from it
                    let off = |foot: Point3, up: Vec3| {
                        let v = foot - on;
                        let side = v.dot(up).signum();
                        (v - up * side).length()
                    };
                    let there = off(n.feet[0], y).max(off(n.feet[1], z)) < 2e-8;
                    assert_eq!(is_in(n), there, "{what}");
                }
                if e.abs() <= 6 && one.as_ref().is_ok_and(is_in) {
                    assert!(got.as_ref().is_ok_and(is_in), "{what}");
                    came += 1;
                }
            }
        }
        assert!(came > 100, "{at}: {came}");
    }
}

/// Row `PF7364`: a held chamfer's foot is held by its length `L` along the section, and the system
/// holds the square of the straight distance that leaves, `h = d - L + r`. On the wall
/// `z = 4 y (1 - y)` the foot at `y = 1` is `r = 1` from the edge and `L = 2.32` along: held `L` it is
/// the station; held `L - 2`, `h` is `-1` and the squares agree on a foot 2 too far along. Neither
/// the sampled feet nor the proof take that one, at any speed of the spine.
#[test]
fn a_held_foot_at_the_other_root_of_its_square_is_no_station() {
    let row = |x: f64| [[x, 0.0, 0.0], [x, 0.5, 2.0], [x, 1.0, 0.0]];
    let bulge = net(1, 2, [-5.0, 5.0].map(row).concat());
    let flat = net(
        1,
        1,
        [-5.0, 5.0]
            .map(|x| [[x, 0.0, 0.0], [x, 0.0, -5.0]])
            .concat(),
    );
    let foot = [Point2::new(0.5, 1.0), Point2::new(0.5, 0.2)];
    let o = Vec3::new(0.0, 0.0, 0.0);
    let long = station::alone(|w| station::section_arc(&bulge, o, Vec3::X, o, foot[0], w)).unwrap();
    // the parabola's length, by its closed form: sqrt(17) / 2 + asinh(4) / 8
    let exact = 17.0_f64.sqrt() / 2.0 + fmath::ln(4.0 + 17.0_f64.sqrt()) / 8.0;
    assert!((long - exact).abs() < 0.01, "{long} {exact}");
    for e in [-6, 0, 6] {
        let to = 10.0 / fmath::powi(10.0, e);
        let walls = || [bulge.clone(), flat.clone()];
        let start = Point3::new(-5.0, 0.0, 0.0);
        let good = held([long, 1.0], walls(), start, Vec3::X * 10.0, to);
        let near = good.feet_from(0.5 * to, foot).unwrap();
        assert!(near.residual < 1e-12, "1e{e}: {near:?}");
        for (got, want) in near
            .feet
            .iter()
            .zip([Point3::new(0.0, 1.0, 0.0), Point3::new(0.0, 0.0, -1.0)])
        {
            assert!((*got - want).length() < 1e-12, "1e{e}: {near:?}");
        }
        let proved = good.station_from(0.5 * to, foot).unwrap();
        assert_eq!(proved.feet(), near.feet, "1e{e}");
        let other = held([long - 2.0, 1.0], walls(), start, Vec3::X * 10.0, to);
        for got in [
            other.feet_from(0.5 * to, foot).map(|n| n.feet),
            other.feet_settled_from(0.5 * to, foot).map(|n| n.feet),
            other.station_from(0.5 * to, foot).map(|s| s.feet()),
        ] {
            let refused = matches!(got, Err(StationError::Undecided { residual: None, .. }));
            assert!(refused, "1e{e}: {got:?}");
        }
    }
}

/// A net of degrees `du`, `dv` with no inner knots.
fn net(du: usize, dv: usize, points: Vec<[f64; 3]>) -> Surface {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    let knots = |degree: usize| {
        let ends = [0.0, 1.0].map(|k| vec![k; degree + 1]);
        KnotVector::new(degree, ends.concat()).unwrap()
    };
    let points = Net::new(du + 1, dv + 1, points).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(knots(du), knots(dv), points, None).unwrap(),
    ))
}

/// A distance and an angle held at every station ([`Size::Angled`], row `PF9077`) on two planes
/// that turn about nothing but their edge: at the wedge `w` the other foot stands
/// `d sin a / sin(w + a)` from it, whichever support the distance is along and whichever way the
/// edge runs.
#[test]
fn a_held_angle_s_far_foot_is_on_the_angle_s_line() {
    let up = Vec3::new(0.0, 0.0, 1.0);
    for (wedge, angle) in [(0.9_f64, 0.7_f64), (1.571, 0.2), (2.1, 0.8), (0.9, 1.9)] {
        for on in [0, 1] {
            for way in [1.0, -1.0] {
                // the first wall runs out along +y, the second at the wedge from it; the wedge's
                // side is the front of both
                let (s, c) = fmath::sin_cos(wedge);
                let into = [Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, c, s)];
                let normals = [up, Vec3::new(0.0, s, -c)];
                let far = 0.5 * fmath::sin(angle) / fmath::sin(wedge + angle);
                let stands = if on == 0 { [0.5, far] } else { [far, 0.5] };
                let supports: [Support; 2] = core::array::from_fn(|k| {
                    let surface = plane(Point3::ORIGIN, normals[k]);
                    let v = Vec3::new(1.0, 0.0, 0.0);
                    let seed = normals[k].cross(v).dot(into[k]) * stands[k] * 1.2;
                    let seeds = rail(Point2::new(0.0, seed), Vec2::new(way, 0.0));
                    Support::new(Arc::new(surface), Side::Front, seeds)
                });
                let spine = Line::new(Point3::ORIGIN, Vec3::new(way, 0.0, 0.0)).unwrap();
                let size = Size::Angled {
                    distance: mm(0.5),
                    angle,
                    on,
                };
                let blend = Blend::new(supports, Curve::Line(spine), size, Section::Chord).unwrap();
                let seeds = [0, 1].map(|k| blend.supports()[k].rail().point(1.0));
                let feet = blend.feet_from(1.0, seeds).unwrap().feet;
                for k in [0, 1] {
                    let want = Point3::ORIGIN + Vec3::new(way, 0.0, 0.0) + into[k] * stands[k];
                    let off = (feet[k] - want).length();
                    assert!(
                        off < 1e-9,
                        "wedge {wedge} angle {angle} on {on} foot {k}: {off:e}"
                    );
                }
            }
        }
    }
}

/// A chamfer held `sizes` from a straight spine, from `start` along `run` over `[0, to]`.
fn held(sizes: [f64; 2], walls: [Surface; 2], start: Point3, run: Vec3, to: f64) -> Blend {
    use scx_nurbs::{KnotVector, NurbsCurve};

    let ends = vec![start.to_array(), (start + run).to_array()];
    let knots = KnotVector::new(1, vec![0.0, 0.0, to, to]).unwrap();
    let edge = rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0));
    Blend::new(
        walls.map(|s| Support::new(Arc::new(s), Side::Front, edge.clone())),
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, ends, None).unwrap())),
        Size::Chords(sizes.map(mm)),
        Section::Chord,
    )
    .unwrap()
}

/// The wall of one pinned star swept round a bend (row `PF7124`): the arc of radius 26 centred
/// `major` from the z axis along `x` (below zero, across it), over `span` from `x`, revolved
/// about z, its generator the rational arc a sweep writes.
fn spindle_wall(major: f64, (t0, t1): (f64, f64)) -> Surface {
    let at = |t: f64, s: f64| {
        [
            major + 26.0 * s * fmath::cos(t),
            0.0,
            26.0 * s * fmath::sin(t),
        ]
    };
    let (mid, w) = (0.5 * (t0 + t1), fmath::cos(0.5 * (t1 - t0)));
    let arc = scx_nurbs::NurbsCurve::new(
        scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![at(t0, 1.0), at(mid, 1.0 / w), at(t1, 1.0)],
        Some(vec![1.0, w, 1.0]),
    )
    .unwrap();
    let wall = crate::Revolution::new(
        &Curve::Nurbs(Arc::new(arc)),
        scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap(),
        Point3::ORIGIN,
        Vec3::Z,
    )
    .unwrap();
    Surface::Procedural(Arc::new(crate::Procedural::new(wall).unwrap()))
}

/// The round of radius 0.2 between the plane `z = h` and `wall`, its ball at `(rho, h + dz)` in
/// the half-plane at the spine's middle, `foot` its foot's parameter along the wall's arc.
fn cap_round(wall: Surface, h: f64, foot: f64, (rho, dz): (f64, f64)) -> Blend {
    use core::f64::consts::PI;
    // the spine turns from x, read at its middle: half a turn on, at -x
    let cap = plane(Point3::new(0.0, 0.0, h), Vec3::Z);
    let centre = Point3::new(-rho, 0.0, h + dz);
    let (on_cap, on_wall) = (Point2::new(-rho, 0.0), Point2::new(0.5, foot));
    let spine = scx_curve::Circle::new(
        Frame::from_axes(Point3::new(0.0, 0.0, h), Vec3::new(1.0, 0.0, 0.0), Vec3::Z).unwrap(),
        mm(rho),
        Sense::Forward,
    )
    .unwrap();
    let sides = [
        side_towards(&cap, on_cap, centre),
        side_towards(&wall, on_wall, centre),
    ];
    Blend::new(
        [
            Support::new(
                Arc::new(cap),
                sides[0],
                rail(Point2::new(-rho, -PI), Vec2::new(0.0, 1.0)),
            ),
            Support::new(
                Arc::new(wall),
                sides[1],
                rail(Point2::new(0.0, foot), Vec2::new(0.5 / PI, 0.0)),
            ),
        ],
        Curve::Circle(spine),
        Size::Constant(mm(0.2)),
        Section::Circle,
    )
    .unwrap()
}

/// Row `PF7124`: the round between a plane square to the axis and a wall revolved from an arc
/// whose circle reaches past the axis is the torus of the meridian's closed form, on a wall of
/// the apple (the arc's centre on its own side) and of the lemon (across the axis), the ball
/// inside the tube and outside it, above the plane and below. It is one only where the support
/// was asked to read its spindle torus; asked or not, the net takes no closed form from it, as a
/// record of the blend, which does not hold the reading, is read back without one.
#[test]
fn a_round_on_a_wall_past_its_axis_is_its_torus_only_where_asked() {
    let h = 5.0;
    for major in [12.0_f64, 9.0, -12.0, -24.0] {
        // the arc from 1 below the plane to 1 above it and some, clear of the axis
        let t = |z: f64| fmath::asin(z / 26.0);
        let span = (t(h - 2.0), t(h + 2.0));
        for inside in [true, false] {
            for up in [1.0, -1.0] {
                let reach = if inside { 26.0 - 0.2 } else { 26.0 + 0.2 };
                let dz = 0.2 * up;
                let rho = major + (reach * reach - (h + dz) * (h + dz)).sqrt();
                assert!(rho > 0.5, "{major} {inside} {up}: {rho}");
                // the rail's seed: the foot, on the arc by the rational quadratic's own angle
                let angle = fmath::asin((h + dz) / reach);
                let (half, off) = (0.5 * (span.1 - span.0), angle - 0.5 * (span.0 + span.1));
                let foot = 0.5 + 0.5 * fmath::tan(0.5 * off) / fmath::tan(0.5 * half);
                let b = cap_round(spindle_wall(major, span), h, foot, (rho, dz));
                let at = format!("{major} {inside} {up}");
                assert_eq!(b.exact(), None, "{at}: not asked");
                let [cap, wall] = b.supports().clone();
                assert!(
                    cap.clone().on_spindle().spindle().is_none(),
                    "{at}: a plane"
                );
                let asked = Blend::new(
                    [cap, wall.on_spindle()],
                    b.spine().clone(),
                    b.size().clone(),
                    b.section(),
                )
                .unwrap();
                let Some(ExactRound::Torus(k)) = asked.exact() else {
                    panic!("{at}: {:?}", asked.exact());
                };
                assert!((k.major().mm() - rho).abs() < 1e-11, "{at}: {k:?}");
                assert!((k.minor().mm() - 0.2).abs() < 1e-15, "{at}: {k:?}");
                let o = k.frame().origin();
                assert!((o - Point3::new(0.0, 0.0, h + dz)).length() < 1e-11, "{at}");
                assert_eq!(exact::revolved(&asked), None, "{at}");
                assert!(asked.still(mm(0.0)).is_none(), "{at}");
            }
        }
    }
}

/// Row `PF7124`: an arc that runs across the axis is on both parts of its spindle torus, so the
/// wall is read as neither and its round has no closed form.
#[test]
fn a_wall_that_crosses_its_axis_is_not_read_as_a_spindle() {
    // centre 12 across the axis: the arc meets the axis where cos t = 12 / 26
    let cross = fmath::acos(12.0 / 26.0);
    let wall = Arc::new(spindle_wall(-12.0, (cross - 0.2, cross + 0.2)));
    let on = |w: Arc<Surface>| {
        Support::new(w, Side::Front, rail(Point2::ORIGIN, Vec2::new(1.0, 0.0))).on_spindle()
    };
    assert!(on(wall).spindle().is_none());
    // short of it, the same circle's arc is the lemon's
    let short = Arc::new(spindle_wall(-12.0, (cross - 0.4, cross - 0.1)));
    let part = on(short).spindle().and_then(SpindleView::generator_part);
    assert_eq!(part, Some(crate::TorusPart::Lemon));
}

/// A cubic rail through `foot` at both ends of `run`, exact but for a rounding on its last pole
/// and with an end span of 1e-7 at the end nearer `short`: read far past that end it is nowhere
/// near the support's feet.
fn rail_with_a_short_end(run: [f64; 2], short: f64, foot: impl Fn(f64) -> Point2) -> Curve2 {
    use scx_nurbs::{KnotVector, NurbsCurve};
    const SPAN: f64 = 1e-7;
    let [a, b] = run;
    let last = (short - b).abs() < (short - a).abs();
    let inner = if last { b - SPAN } else { a + SPAN };
    let knots = [a, a, a, a, inner, b, b, b, b];
    let mut poles: Vec<[f64; 2]> = (1..=5)
        .map(|i| {
            let p = foot((knots[i] + knots[i + 1] + knots[i + 2]) / 3.0);
            [p.x, p.y]
        })
        .collect();
    let end = &mut poles[if last { 4 } else { 0 }];
    *end = end.map(|x| x + 1e-13 * (1.0 + x.abs()));
    let knots = KnotVector::new(3, knots.to_vec()).unwrap();
    Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()))
}

/// Two cones about the z axis that meet in a groove of radius 40 on `z = 0`, and a ball rolled
/// over a small part of the turn, its rails' last span short: the round is the closed form's
/// torus, though the middle of the spine's turn is far past the rails.
#[test]
fn a_round_over_part_of_a_turn_is_read_where_its_rails_run() {
    let (groove, half, r) = (40.0, 0.5_f64, 0.5);
    let (sin, cos) = (fmath::sin(half), fmath::cos(half));
    let major = groove + r / cos;
    for run in [[0.0, 0.2], [4.0, 4.2]] {
        let end = if run[1] < core::f64::consts::PI {
            run[1]
        } else {
            run[0]
        };
        let supports = [1.0, -1.0].map(|up| {
            let cone = crate::Cone::new(Frame::WORLD, mm(groove), up * half, Sense::Forward);
            let cone = cone.unwrap();
            let foot = |t: f64| {
                let (rho, z) = (groove + r * sin * sin / cos, up * r * sin);
                let p = Point3::new(rho * fmath::cos(t), rho * fmath::sin(t), z);
                let crate::Closest::One(f) = cone.closest(p) else {
                    panic!("one foot");
                };
                assert!(f.point.distance(p) < 1e-12, "{f:?}");
                f.at
            };
            let mid = 0.5 * (run[0] + run[1]);
            let centre = Point3::new(major * fmath::cos(mid), major * fmath::sin(mid), 0.0);
            let s = Surface::Cone(cone);
            let side = side_towards(&s, foot(mid), centre);
            Support::new(Arc::new(s), side, rail_with_a_short_end(run, end, foot))
        });
        let spine = scx_curve::Circle::new(Frame::WORLD, mm(groove), Sense::Forward).unwrap();
        let ball = Size::Constant(mm(r));
        let b = Blend::new(supports, Curve::Circle(spine), ball, Section::Circle).unwrap();
        let Some(ExactRound::Torus(k)) = b.exact() else {
            panic!("{run:?}: {:?}", b.exact());
        };
        assert!((k.major().mm() - major).abs() < 1e-12, "{run:?}: {k:?}");
        assert!((k.minor().mm() - r).abs() < 1e-15, "{run:?}: {k:?}");
        let o = k.frame().origin();
        assert!((o - Point3::ORIGIN).length() < 1e-12, "{run:?}: {o:?}");
    }
}

/// A ball rolled between two planes along a line, over a run away from the line's 0 with the
/// rails' span nearest it short: the round's cylinder is on the closed form's axis, its origin
/// beside the run.
#[test]
fn a_round_along_a_line_is_read_where_its_rails_run() {
    let r = 2.0;
    for w in &WEDGES {
        for run in [[100.0, 101.0], [-101.0, -100.0]] {
            let b = w.blend(Size::Constant(mm(r)));
            let mut j = 0;
            let supports = b.supports().each_ref().map(|s| {
                let rail = rail_with_a_short_end(run, 0.0, |t| w.uv(t, r)[j]);
                j += 1;
                s.with_rail(rail)
            });
            let b = Blend::new(supports, b.spine().clone(), b.size().clone(), b.section());
            let Some(ExactRound::Cylinder(k)) = b.unwrap().exact() else {
                panic!("{run:?}: no cylinder");
            };
            assert!((k.radius().mm() - r).abs() < 1e-15, "{run:?}: {k:?}");
            let o = k.frame().origin();
            assert!(run[0] <= o.x && o.x <= run[1], "{run:?}: {o:?}");
            assert!((o - w.centre(o.x, r)).length() < 1e-12, "{run:?}: {o:?}");
        }
    }
}

/// Rails that share no run: a support standing for a plane is still read where its own rail runs,
/// within the box its claim was proved over (row `PF6347`), not at the line's 0 past it.
#[test]
fn rails_that_share_no_run_leave_a_stand_in_read_on_its_own() {
    use scx_num::budget::{Budget, Stop};
    let (w, r) = (&WEDGES[0], 2.0);
    let b = w.blend(Size::Constant(mm(r)));
    let [s0, s1] = b.supports();
    let Surface::Plane(k) = s0.surface() else {
        panic!("a plane")
    };
    let own = Extent2d::from_bounds(95.0, -5.0, 105.0, 5.0).unwrap();
    let net = Surface::Nurbs(Arc::new(k.to_nurbs(&own).unwrap()));
    let acc = scx_num::units::Accuracy::new(mm(5e-6)).unwrap();
    let claim = StandIn::of(&net, &own, acc, &mut Budget::unlimited(), &Stop::new());
    let claim = claim.unwrap().unwrap();
    let along = |run: [f64; 2], j: usize| rail_with_a_short_end(run, run[0], |t| w.uv(t, r)[j]);
    let stands = Support::standing_for(Arc::new(net), s0.side(), along([100.0, 101.0], 0), claim);
    let apart = [stands, s1.with_rail(along([0.0, 1.0], 1))];
    let b = Blend::new(apart, b.spine().clone(), b.size().clone(), b.section()).unwrap();
    let Some(ExactRound::Cylinder(k)) = b.exact() else {
        panic!("{:?}", b.exact());
    };
    assert!((k.radius().mm() - r).abs() < 1e-12, "{k:?}");
}

/// The same cylinder and plane have two stations for every positive r.
/// A radius change must continue the root picked by the seed, in either
/// direction and on the rational representation as well as the cylinder.
#[test]
fn radius_band_keeps_the_selected_root() {
    let (big, anchor) = (3.0_f64, 0.75_f64);
    let axis = Point3::new(0.0, 0.0, big);
    let cyl = Cylinder::new(
        Frame::new(axis, Vec3::X, -Vec3::Z).unwrap(),
        mm(big),
        Sense::Forward,
    )
    .unwrap();
    let floor = plane(Point3::ORIGIN, Vec3::Z);
    let seed_rail = rail(Point2::ORIGIN, Vec2::new(1.0, 0.0));
    for sign in [1.0, -1.0] {
        let centre = |r: f64| Point3::new(0.0, sign * 2.0 * (big * r).sqrt(), r);
        let point = |r: f64| axis + (centre(r) - axis) * (big / (big + r));
        let uv = cyl.invert(point(anchor), None).into_foot().at;
        let over = Extent2d::from_bounds(uv.x - 1.0, -5.0, uv.x + 1.0, 5.0).unwrap();
        let net = Surface::Nurbs(Arc::new(cyl.to_nurbs(&over).unwrap()));
        let seed = [Point2::new(0.0, centre(anchor).y), uv];
        for wall in [Surface::Cylinder(cyl), net] {
            let b = Blend::new(
                [
                    Support::new(Arc::new(floor.clone()), Side::Front, seed_rail.clone()),
                    Support::new(Arc::new(wall), Side::Front, seed_rail.clone()),
                ],
                x_line(Point3::ORIGIN),
                Size::Constant(mm(anchor)),
                Section::Circle,
            )
            .unwrap();
            let band = b.radius_band(0.0, seed, Ivl::new(0.72, 0.78)).unwrap();
            let run = b
                .radius_band_over(Ivl::new(-0.002, 0.002), seed, Ivl::new(0.749, 0.751))
                .unwrap();
            for (t, r) in [(-0.002, 0.751), (0.002, 0.749), (0.0004, 0.7501)] {
                let s = run.at_parameter(t, mm(r)).unwrap();
                assert!(s.bound() < 1e-10);
                assert!(s.centre().distance(centre(r) + Vec3::X * t) <= s.bound());
                assert!(s.feet()[1].distance(point(r) + Vec3::X * t) <= s.bound());
            }
            let knots = run.rail_knots().unwrap();
            let sub = Ivl::new(-0.001, 0.001);
            for r in [0.749, 0.751, 0.75] {
                let span = knots.span(sub, mm(r)).unwrap();
                for f in [0.0, 0.25, 0.5, 0.75, 1.0] {
                    let t = sub.lo + (sub.hi - sub.lo) * f;
                    let k = knots.at_parameter(t, mm(r)).unwrap();
                    let s = k.station().unwrap();
                    let mut moved = b.clone();
                    moved.size = Size::Constant(mm(r));
                    let other = moved.rail_knot(s, Approach::Above).unwrap();
                    for (a, o) in k
                        .velocity_enclosure()
                        .into_iter()
                        .zip(other.velocity_enclosure())
                    {
                        assert!(a.meet(o).is_some());
                    }
                    for (i, [a, b, c, d]) in span.controls().into_iter().enumerate() {
                        let lerp = |p: Point2, q: Point2| p + (q - p) * f;
                        let p = lerp(lerp(a, b), lerp(b, c));
                        let q = lerp(lerp(b, c), lerp(c, d));
                        let got = moved.supports()[i].surface().point(lerp(p, q));
                        assert!(got.distance(s.feet()[i]) <= span.bound()[i] + s.bound());
                    }
                }
            }
            assert!(knots.span(sub, mm(0.752)).is_none());
            assert!(knots.span(Ivl::new(-0.002, 0.002), mm(anchor)).is_none());
            assert!(knots.span(Ivl::from(0.0), mm(anchor)).is_none());
            for r in [0.72, 0.75, 0.78, 0.73, 0.77, 0.72] {
                let s = band.at(mm(r)).unwrap();
                assert!(s.bound() < 1e-10);
                assert!(s.centre().distance(centre(r)) <= s.bound());
                assert!(s.feet()[1].distance(point(r)) <= s.bound());
            }
            for r in [
                0.72_f64.next_down(),
                0.78_f64.next_up(),
                f64::NAN,
                f64::INFINITY,
            ] {
                assert!(band.at(mm(r)).is_none());
            }
            for outside in [Ivl::new(0.0, 0.8), Ivl::new(0.1, 0.2), Ivl::whole()] {
                assert!(b.radius_band(0.0, seed, outside).is_none());
            }
        }
    }
}

/// Keep a single span. The knot is inside a plane's net, so merely
/// checking the values at either end would find no discrepancy.
#[test]
fn radius_band_stops_at_an_interior_knot() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let points = [0.0, 1.0]
        .into_iter()
        .flat_map(|x| [0.0, 0.5, 1.0].map(|y| [x, y, 0.0]))
        .collect();
    let net = Surface::Nurbs(Arc::new(
        NurbsSurface::new(ku, kv, Net::new(2, 3, points).unwrap(), None).unwrap(),
    ));
    let seed_rail = rail(Point2::ORIGIN, Vec2::new(1.0, 0.0));
    let b = Blend::new(
        [
            Support::new(Arc::new(net), Side::Front, seed_rail.clone()),
            Support::new(
                Arc::new(plane(Point3::ORIGIN, -Vec3::Y)),
                Side::Back,
                seed_rail,
            ),
        ],
        x_line(Point3::ORIGIN),
        Size::Constant(mm(0.4)),
        Section::Circle,
    )
    .unwrap();
    let seed = [Point2::new(0.5, 0.4); 2];
    let band = b.radius_band(0.5, seed, Ivl::new(0.39, 0.41)).unwrap();
    let s = band.at(mm(0.41)).unwrap();
    assert!(s.centre().distance(Point3::new(0.5, 0.41, 0.41)) <= s.bound());
    assert!(b.radius_band(0.5, seed, Ivl::new(0.39, 0.51)).is_none());
}

#[test]
fn radius_band_holds_between_stations_and_stops_before_a_spine_knot() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let rail = rail(Point2::ORIGIN, Vec2::new(1.0, 0.0));
    let make = |curve| {
        Blend::new(
            [
                Support::new(
                    Arc::new(plane(Point3::ORIGIN, Vec3::Z)),
                    Side::Front,
                    rail.clone(),
                ),
                Support::new(
                    Arc::new(plane(Point3::ORIGIN, -Vec3::Y)),
                    Side::Back,
                    rail.clone(),
                ),
            ],
            curve,
            Size::Constant(mm(0.4)),
            Section::Circle,
        )
        .unwrap()
    };
    let knots = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let net = NurbsCurve::new(
        knots,
        vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [1.0, 0.0, 0.0]],
        None,
    )
    .unwrap();
    let seed = [Point2::new(0.25, 0.4); 2];
    let radii = Ivl::new(0.37, 0.43);
    let branch = make(Curve::Nurbs(Arc::new(net)));
    for b in [&branch, &make(x_line(Point3::ORIGIN))] {
        let path = b
            .radius_band_over(Ivl::new(0.24, 0.26), seed, radii)
            .unwrap();
        for t in [0.24, 0.26, 0.251, 0.25, 0.243] {
            for r in [0.37, 0.43, 0.405, 0.39] {
                let s = path.at_parameter(t, mm(r)).unwrap();
                assert!(s.bound() < 1e-10);
                assert!(s.centre().distance(Point3::new(t, r, r)) <= s.bound());
                for (p, exact) in s
                    .feet()
                    .iter()
                    .zip([Point3::new(t, r, 0.0), Point3::new(t, 0.0, r)])
                {
                    assert!(p.distance(exact) <= s.bound());
                }
            }
        }
        for t in [0.24_f64.next_down(), 0.26_f64.next_up(), f64::NAN] {
            assert!(path.at_parameter(t, mm(0.4)).is_none());
        }
        assert!(b.radius_band_over(Ivl::whole(), seed, radii).is_none());
    }
    for ts in [
        Ivl::new(0.49, 0.51),
        Ivl::new(0.49, 0.5),
        Ivl::new(0.5, 0.51),
    ] {
        assert!(branch.radius_band_over(ts, seed, radii).is_none());
    }
}

/// A ball rolling round a post that stands on a floor, along a curved spine: its centre runs on a
/// circle, and both feet are known at every station and radius. The seam of the post is turned to
/// several places, and either wall may come first. A seam under the ball gives no band.
#[test]
fn radius_band_follows_a_ball_round_a_post() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let (post, size) = (7.5_f64, 1.3_f64);
    let at = |angle: f64| Vec3::new(fmath::cos(angle), fmath::sin(angle), 0.0);
    let (from, to) = (0.4_f64, 1.5_f64);
    let half = fmath::cos((to - from) / 2.0);
    let ends = [at(from), at((from + to) / 2.0) * (1.0 / half), at(to)];
    let arc = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        ends.map(|e| [post * e.x, post * e.y, 0.0]).to_vec(),
        Some(vec![1.0, half, 1.0]),
    )
    .unwrap();
    let spine = Curve::Nurbs(Arc::new(arc));
    let guide = rail(Point2::ORIGIN, Vec2::new(1.0, 0.0));
    let floor = plane(Point3::ORIGIN, Vec3::Z);
    let on_the_run = f64::midpoint(from, to);
    for seam in [0.0, 0.613, on_the_run, 2.0] {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, at(seam)).unwrap();
        let wall = Cylinder::new(frame, mm(post), Sense::Forward).unwrap();
        // The outward direction, the ball's centre and its feet on the floor and on the post.
        let exact = |t: f64, r: f64| {
            let p = spine.point(t) - Point3::ORIGIN;
            let out = p * (1.0 / p.length());
            let on_floor = Point3::ORIGIN + out * (post + r);
            let up = Vec3::Z * r;
            (on_floor + up, on_floor, Point3::ORIGIN + out * post + up)
        };
        let mid = exact(0.5, size);
        let foot = wall.invert(mid.2, None).into_foot().at;
        for floor_first in [true, false] {
            let mut walls = [
                Support::new(Arc::new(floor.clone()), Side::Front, guide.clone()),
                Support::new(Arc::new(wall.into()), Side::Front, guide.clone()),
            ];
            let mut seed = [Point2::new(mid.1.x, mid.1.y), foot];
            if !floor_first {
                walls.reverse();
                seed.reverse();
            }
            let blend = |r| {
                let size = Size::Constant(mm(r));
                Blend::new(walls.clone(), spine.clone(), size, Section::Circle).unwrap()
            };
            let feet = |t, r| {
                let (_, a, b) = exact(t, r);
                if floor_first { [a, b] } else { [b, a] }
            };
            let b = blend(size);
            let band = b.radius_band_over(Ivl::new(0.49, 0.51), seed, Ivl::new(1.295, 1.305));
            if seam == on_the_run {
                assert!(band.is_none());
                continue;
            }
            let band = band.unwrap();
            let radii = [1.295, 1.2987, 1.3, 1.305];
            for t in [0.49, 0.4931, 0.5, 0.51] {
                for r in radii {
                    let s = band.at_parameter(t, mm(r)).unwrap();
                    assert!(s.bound() < 1e-9, "{}", s.bound());
                    let near = s.bound() + 1e-14 * post;
                    assert!(s.centre().distance(exact(t, r).0) <= near);
                    for (p, q) in s.feet().iter().zip(feet(t, r)) {
                        assert!(p.distance(q) <= near);
                    }
                }
            }
            let knots = band.rail_knots().unwrap();
            let sub = Ivl::new(0.493, 0.507);
            for r in radii {
                let of = blend(r);
                let shared = knots.span(sub, mm(r)).unwrap();
                let fresh = [sub.lo, sub.hi].map(|t| {
                    let s = of.station_from(t, seed).unwrap();
                    of.rail_knot(&s, Approach::Above).unwrap()
                });
                let fresh = of.rail_span(&fresh[0], &fresh[1]).unwrap();
                for span in [&shared, &fresh] {
                    for k in 0..=16 {
                        let f = f64::from(k) / 16.0;
                        let t = sub.lo + (sub.hi - sub.lo) * f;
                        for (i, [a, b, c, d]) in span.controls().into_iter().enumerate() {
                            let lerp = |p: Point2, q: Point2| p + (q - p) * f;
                            let p = lerp(lerp(a, b), lerp(b, c));
                            let q = lerp(lerp(b, c), lerp(c, d));
                            let got = of.supports()[i].surface().point(lerp(p, q));
                            let bound = span.bound()[i];
                            assert!(bound < 1e-4, "{bound}");
                            assert!(got.distance(feet(t, r)[i]) <= bound + 1e-14 * post);
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn hold_line_station_and_net_from_hold_line() {
    let kept_plane = Surface::Plane(Plane::new(Frame::WORLD));
    let cliff_frame = Frame::from_axes(Point3::new(0.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let cliff_plane = Surface::Plane(Plane::new(cliff_frame));

    // Cliff rim along y = 0, z = 2; kept rail along y = 2, z = 0 => circle of radius 2 centered at (t, 2, 2).
    let cliff_curve = Curve::Line(Line::new(Point3::new(0.0, 0.0, 2.0), Vec3::X).unwrap());
    let kept_rail = Curve2::Line(Line2::new(Point2::new(0.0, 2.0), Vec2::new(1.0, 0.0)).unwrap());
    let cliff_rail = Curve2::Line(Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap());

    let kept_sup = Support::new(Arc::new(kept_plane), Side::Front, kept_rail);
    let cliff_sup = Support::new(Arc::new(cliff_plane), Side::Front, cliff_rail);
    let base = Blend::new(
        [kept_sup, cliff_sup],
        cliff_curve.clone(),
        Size::Constant(mm(3.0)),
        Section::Circle,
    )
    .unwrap();
    let hl = HoldLine {
        kept_support: 0,
        cliff_curve,
        cliff_span: [0.0, 10.0],
        min_effective_r: mm(2.0),
    };
    let blend = base.clone().with_hold_line(hl.clone());
    assert_eq!(blend.hold_line(), Some(&hl));

    for t in [0.0, 3.5, 10.0] {
        let ev = blend.hold_line_station(t).unwrap();
        assert!((ev.effective_r - 2.0).abs() < 1.0e-12);
        assert!(ev.center.distance(Point3::new(t, 2.0, 2.0)) < 1.0e-12);
        assert!(ev.kept_point.distance(Point3::new(t, 2.0, 0.0)) < 1.0e-12);
        assert!(ev.cliff_point.distance(Point3::new(t, 0.0, 2.0)) < 1.0e-12);
    }

    // Swapping support order via `other_way()` flips `kept_support` (0 -> 1) and preserves station evaluation.
    let flipped = blend.other_way();
    assert_eq!(flipped.hold_line().map(|h| h.kept_support), Some(1));
    let ev_f = flipped.hold_line_station(3.5).unwrap();
    assert!((ev_f.effective_r - 2.0).abs() < 1.0e-12);
    assert!(ev_f.center.distance(Point3::new(3.5, 2.0, 2.0)) < 1.0e-12);

    // BlendNet::from_hold_line accepts hold-line Blend and rejects non-hold-line Blend.
    let nurbs = {
        let u_knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 10.0, 10.0]).unwrap();
        let v_knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let ctrl = scx_nurbs_surface::Net::new(
            2,
            2,
            vec![
                [0.0, 2.0, 0.0],
                [0.0, 0.0, 2.0],
                [10.0, 2.0, 0.0],
                [10.0, 0.0, 2.0],
            ],
        )
        .unwrap();
        scx_nurbs_surface::NurbsSurface::new(u_knots, v_knots, ctrl, None).unwrap()
    };
    let along = scx_num::extent1d::Extent1d::new(0.0, 10.0).unwrap();
    assert!(BlendNet::from_hold_line(base, along, 1.0e-4, nurbs.clone()).is_err());
    let built = BlendNet::from_hold_line(blend, along, 1.0e-4, nurbs).unwrap();
    assert!(built.blend().hold_line().is_some());
}
