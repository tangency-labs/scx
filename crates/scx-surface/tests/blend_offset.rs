// Written for solidcorex. Apache-2.0.
//! A blend's offset as a blend against closed forms (research 80, OF1's truth row): the
//! offset blend's exact round is the exact round's offset ([`Surface::offset`]), its stations'
//! centres are the source's, a NURBS support offsets to its definition, and each place it has
//! no blend is named.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_curve::{Circle, Circle2, Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{
    Blend, ExactRound, Fullness, NoIdentityCause, OffsetBlendError, Section, Side, Size,
    SmoothOrder, StationCache, Support,
};
use scx_surface::{Collapse, Cylinder, Definition, OffsetError, Plane, Surface, UvMap};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// [`Blend::offset`] with a loose aim (read only for a NURBS or procedural support).
fn off(b: &Blend, d: Length) -> Result<Blend, OffsetBlendError> {
    b.offset(d, 1e-3, &mut Budget::new(50_000_000), &Stop::new())
}

/// [`Surface::offset`] of an analytic kind (the box, aim and budget are not read).
fn soff(s: &Surface, d: Length) -> Result<(Surface, UvMap), OffsetError> {
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    s.offset(d, over, 1e-3, &mut Budget::new(1), &Stop::new())
}

fn frame(origin: Point3, z: Vec3) -> Frame {
    let hint = if z.x.abs() > 0.9 {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    Frame::new(origin, z, hint).unwrap()
}

fn plane(origin: Point3, z: Vec3) -> Surface {
    Surface::Plane(Plane::new(frame(origin, z)))
}

fn cylinder(origin: Point3, z: Vec3, r: f64) -> Surface {
    Surface::Cylinder(Cylinder::new(frame(origin, z), mm(r), Sense::Forward).unwrap())
}

fn rail(origin: Point2, direction: Vec2) -> Curve2 {
    Curve2::Line(Line2::new(origin, direction).unwrap())
}

fn x_line(origin: Point3) -> Curve {
    Curve::Line(Line::new(origin, Vec3::new(1.0, 0.0, 0.0)).unwrap())
}

fn support(s: Surface, side: Side, rail: Curve2) -> Support {
    Support::new(Arc::new(s), side, rail)
}

fn radius(b: &Blend) -> f64 {
    let Size::Constant(r) = b.size() else {
        panic!("{:?}", b.size())
    };
    r.mm()
}

/// The round of the edge between the planes `z = 0` (ball in front) and `y = 0` (ball in
/// front): the centres on `y = z = r`.
fn square(r: f64, section: Section) -> Blend {
    let o = Point3::ORIGIN;
    Blend::new(
        [
            support(
                plane(o, Vec3::new(0.0, 0.0, 1.0)),
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
            ),
            support(
                plane(o, Vec3::new(0.0, 1.0, 0.0)),
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
            ),
        ],
        x_line(o),
        Size::Constant(mm(r)),
        section,
    )
    .unwrap()
}

/// A boss of radius `big` on the plane `z = 0`, both balls in front, rounded by `r`.
fn boss(big: f64, r: f64, section: Section) -> Blend {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let floor_rail =
        Curve2::Circle(Circle2::new(Frame2::WORLD, mm(big + r), Sense::Forward).unwrap());
    let spine = Curve::Circle(
        Circle::new(
            frame(Point3::new(0.0, 0.0, r), z),
            mm(big + r),
            Sense::Forward,
        )
        .unwrap(),
    );
    Blend::new(
        [
            support(plane(Point3::ORIGIN, z), Side::Front, floor_rail),
            support(
                cylinder(Point3::ORIGIN, z, big),
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(big, 0.0)),
            ),
        ],
        spine,
        Size::Constant(mm(r)),
        section,
    )
    .unwrap()
}

/// The offset blend's round is the round's offset, and every station keeps its centre with
/// the radius `r - s_0 d`.
fn offsets_as_its_round(b: &Blend, d: f64, ts: &[f64]) -> Blend {
    let off = off(b, mm(d)).unwrap();
    let s0 = b.supports()[0].side().sign();
    assert!((radius(&off) - (radius(b) - s0 * d)).abs() < 1e-12 * radius(b));
    let (want, _) = soff(&b.exact().unwrap().surface(), mm(d)).unwrap();
    let got = off.exact().unwrap().surface();
    match (want, got) {
        (Surface::Cylinder(a), Surface::Cylinder(c)) => {
            assert!((a.radius().mm() - c.radius().mm()).abs() < 1e-12);
            let gap = c.frame().origin() - a.frame().origin();
            assert!(gap.cross(*a.frame().z()).length() < 1e-12, "{a:?} {c:?}");
            assert_eq!(a.sense(), c.sense());
        }
        (Surface::Torus(a), Surface::Torus(c)) => {
            assert!(
                (a.major().mm() - c.major().mm()).abs() < 1e-12,
                "{a:?} {c:?}"
            );
            assert!(
                (a.minor().mm() - c.minor().mm()).abs() < 1e-12,
                "{a:?} {c:?}"
            );
            assert!(a.frame().origin().distance(c.frame().origin()) < 1e-12);
            assert_eq!(a.sense(), c.sense());
        }
        (Surface::Plane(a), Surface::Plane(c)) => {
            assert!(
                a.frame().z().dot(*c.frame().z()) > 1.0 - 1e-15,
                "{a:?} {c:?}"
            );
            let gap = c.frame().origin() - a.frame().origin();
            assert!(gap.dot(*a.frame().z()).abs() < 1e-12, "{a:?} {c:?}");
        }
        (a, c) => panic!("{a:?} {c:?}"),
    }
    let (mut cb, mut co) = (StationCache::new(), StationCache::new());
    for &t in ts {
        let s = b.station_in(t, &mut cb).unwrap();
        let o = off.station_in(t, &mut co).unwrap();
        assert!(s.centre().distance(o.centre()) < 1e-9, "{s:?} {o:?}");
        assert!((o.radius() - radius(&off)).abs() < 1e-9);
    }
    off
}

/// A circular round between planes offsets to the round of radius `r - d` (the ball in
/// front of support 0, so the round faces its centre), the cylinder's offset, about the
/// same centres.
#[test]
fn a_planes_round_offsets_to_the_round_of_r_minus_d() {
    for d in [-1.5, 0.5, 1.25] {
        offsets_as_its_round(&square(2.0, Section::Circle), d, &[-1.0, 0.0, 3.0]);
    }
}

/// A boss's torus offsets to the torus of the offset floor and wall, its rails mapped:
/// the wall's arc length scales by `R' / R`.
#[test]
fn a_boss_round_offsets_to_its_torus_offset() {
    for d in [-0.5, 0.25, 0.75] {
        let b = boss(3.0, 1.0, Section::Circle);
        let off = offsets_as_its_round(&b, d, &[0.0, 1.0, 4.0]);
        let Curve2::Line(l) = off.supports()[1].rail() else {
            panic!()
        };
        assert!((l.direction().x - (3.0 + d)).abs() < 1e-12, "{l:?}");
        let Surface::Plane(p) = off.supports()[0].surface() else {
            panic!()
        };
        assert!((p.frame().origin().z - d).abs() < 1e-15);
    }
}

/// The pin's box chamfer (`wr669`): the edge between the faces `z = 25` and `y = 25`, the
/// ball inside, legs 2 on the plane `y + z = 48`. Offset by `d` outward it is the chamfer on
/// `y + z = 48 + d √2` with legs `2 + d (2 - √2)`; inward by `(2 + √2)` its legs reach zero.
#[test]
fn the_box_chamfer_offsets_to_its_parallel_chamfer() {
    let top = plane(Point3::new(0.0, 0.0, 25.0), Vec3::new(0.0, 0.0, 1.0));
    let side = plane(Point3::new(0.0, 25.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let b = Blend::new(
        [
            support(
                top,
                Side::Back,
                rail(Point2::new(0.0, 25.0), Vec2::new(1.0, 0.0)),
            ),
            support(
                side,
                Side::Back,
                rail(Point2::new(0.0, -25.0), Vec2::new(1.0, 0.0)),
            ),
        ],
        x_line(Point3::new(0.0, 25.0, 25.0)),
        Size::Constant(mm(2.0)),
        Section::Chord,
    )
    .unwrap();
    let Some(ExactRound::Plane(p)) = b.exact() else {
        panic!("{:?}", b.exact())
    };
    let n = Vec3::new(0.0, 1.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
    assert!(p.frame().z().dot(n) > 1.0 - 1e-15, "{p:?}");
    let root2 = 2.0_f64.sqrt();
    for d in [-1.0, 0.5, 3.0] {
        let off = off(&b, mm(d)).unwrap();
        assert!(
            (radius(&off) - (2.0 + d * (2.0 - root2))).abs() < 1e-12,
            "{off:?}"
        );
        let Some(ExactRound::Plane(q)) = off.exact() else {
            panic!()
        };
        let o = q.frame().origin();
        assert!((o.y + o.z - (48.0 + d * root2)).abs() < 1e-12, "{q:?}");
        assert!(q.frame().z().dot(n) > 1.0 - 1e-15, "{q:?}");
        let mut cache = StationCache::new();
        let s = off.station_in(1.0, &mut cache).unwrap();
        for f in s.feet() {
            assert!((f.y + f.z - (48.0 + d * root2)).abs() < 1e-9, "{f:?}");
        }
    }
    let Err(OffsetBlendError::Collapses { radius, at }) = off(&b, mm(-4.0)) else {
        panic!()
    };
    assert!(radius < 0.0);
    assert!((at + 2.0 + root2).abs() < 1e-12, "{at}");
}

/// Offsetting by the radius or past it collapses the round; a support whose own offset
/// collapses is named with its cause.
#[test]
fn collapses_are_named() {
    let b = square(2.0, Section::Circle);
    for d in [2.0, 3.0] {
        let Err(OffsetBlendError::Collapses { radius, at }) = off(&b, mm(d)) else {
            panic!()
        };
        assert_eq!(radius, 2.0 - d);
        assert_eq!(at, 2.0);
    }
    // The boss's wall (radius 3) moves by d, the round grows to 1 - d: at d = -4 the wall
    // has passed its axis.
    let b = boss(3.0, 1.0, Section::Circle);
    assert!(matches!(
        off(&b, mm(-4.0)),
        Err(OffsetBlendError::Support {
            support: 1,
            cause: OffsetError::Collapses {
                part: Collapse::Radius,
                ..
            }
        })
    ));
    assert!(matches!(
        off(&b, mm(f64::NAN)),
        Err(OffsetBlendError::NotFinite { .. })
    ));
}

/// The blends whose offset is no blend of theirs.
#[test]
fn the_other_offsets_have_no_identity() {
    let smooth = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    let b = square(2.0, smooth);
    assert_eq!(
        off(&b, mm(0.5)),
        Err(OffsetBlendError::NoIdentity {
            cause: NoIdentityCause::Section(smooth)
        })
    );

    // A plane along a cylinder's axis, cutting it: its sections are a line and a circle,
    // no wedge, so a chord and a chord width have no identity; the circular round does.
    let z = Vec3::new(0.0, 0.0, 1.0);
    let along = |size: Size, section: Section| {
        Blend::new(
            [
                support(
                    plane(Point3::new(2.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)),
                    Side::Front,
                    rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
                ),
                support(
                    cylinder(Point3::ORIGIN, z, 3.0),
                    Side::Front,
                    rail(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0)),
                ),
            ],
            Curve::Line(Line::new(Point3::new(3.0, 7.0_f64.sqrt(), 0.0), z).unwrap()),
            size,
            section,
        )
        .unwrap()
    };
    assert_eq!(
        off(&along(Size::Constant(mm(1.0)), Section::Chord), mm(0.5)),
        Err(OffsetBlendError::NoIdentity {
            cause: NoIdentityCause::Section(Section::Chord)
        })
    );
    let width = Size::ChordWidth(mm(1.0));
    assert_eq!(
        off(&along(width.clone(), Section::Circle), mm(0.5)),
        Err(OffsetBlendError::NoIdentity {
            cause: NoIdentityCause::Size(width)
        })
    );
    let round = off(&along(Size::Constant(mm(1.0)), Section::Circle), mm(0.5)).unwrap();
    assert_eq!(radius(&round), 0.5);
}

/// A NURBS support offsets to [`Definition::Offset`] of itself over its own box: a NURBS
/// plane in place of the square's second plane offsets as the plane does, to the round of
/// `r - d` on the plane moved by `d`.
#[test]
fn a_nurbs_support_offsets_to_its_definition() {
    let flat = Plane::new(frame(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0)));
    let net = Surface::Nurbs(Arc::new(
        flat.to_nurbs(&Extent2d::from_bounds(-10.0, -10.0, 10.0, 10.0).unwrap())
            .unwrap(),
    ));
    let b = Blend::new(
        [
            square(2.0, Section::Circle).supports()[0].clone(),
            support(
                net.clone(),
                Side::Front,
                rail(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
            ),
        ],
        x_line(Point3::ORIGIN),
        Size::Constant(mm(2.0)),
        Section::Circle,
    )
    .unwrap();
    let o = off(&b, mm(0.5)).unwrap();
    assert_eq!(radius(&o), 1.5);
    let moved = o.supports()[1].surface();
    let Surface::Procedural(p) = moved else {
        panic!("{moved:?}")
    };
    let Definition::Offset(def) = p.definition() else {
        panic!("{:?}", p.definition())
    };
    assert_eq!((def.base(), def.distance().mm()), (&net, 0.5));
    let (want, _) = soff(&Surface::Plane(flat), mm(0.5)).unwrap();
    for (u, v) in [(-9.0, -9.0), (0.0, 0.0), (3.0, -7.5), (9.5, 9.5)] {
        let uv = Point2::new(u, v);
        assert!(moved.point(uv).distance(want.point(uv)) <= 1e-9, "{uv:?}");
    }
    // The analytic square offsets to the same supports and radius.
    let analytic = off(&square(2.0, Section::Circle), mm(0.5)).unwrap();
    assert_eq!(radius(&analytic), radius(&o));
}

/// A circular round across a wedge with a chord width offsets with the width scaled by
/// `r' / r`, and a chord across it with its size scaled by the chord's distance from the
/// apex.
#[test]
fn a_wedge_width_scales_with_the_radius() {
    let b = Blend::new(
        square(2.0, Section::Circle).supports().clone(),
        x_line(Point3::ORIGIN),
        Size::ChordWidth(mm(2.0 * 2.0_f64.sqrt())),
        Section::Circle,
    )
    .unwrap();
    let off = off(&b, mm(0.5)).unwrap();
    let Size::ChordWidth(w) = off.size() else {
        panic!()
    };
    assert!((w.mm() - 1.5 * 2.0_f64.sqrt()).abs() < 1e-12, "{w:?}");
    let Some(ExactRound::Cylinder(c)) = off.exact() else {
        panic!()
    };
    assert!((c.radius().mm() - 1.5).abs() < 1e-12);
}
