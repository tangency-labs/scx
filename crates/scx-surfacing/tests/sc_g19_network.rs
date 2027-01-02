// Written for solidcorex. Apache-2.0.
//! SolidCraft's `surface.boundary` network cases (sc-911 G19, row PF4615), on
//! `scx_surfacing::bridge::boundary_surface` as the pin answers them: a network whose curves
//! miss is refused as missing before its corners are judged, a curve with a sharp corner is
//! refused naming the corner, and a tangent strength that folds the loft names the largest that
//! fits.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::{EndOrder, PatchSide};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surfacing::bridge::{BoundaryCurve, BridgeError, CurveSource, boundary_surface};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn line_side(a: Point3, b: Point3) -> PatchSide {
    let l = scx_curve::Line::new(a, b - a).unwrap();
    PatchSide::new(scx_curve::Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap())
}

fn g0(source: CurveSource) -> BoundaryCurve {
    BoundaryCurve {
        source,
        order: EndOrder::G0,
        strength: None,
    }
}

fn line(a: Point3, b: Point3) -> BoundaryCurve {
    g0(CurveSource::Side(line_side(a, b)))
}

/// The sketch lines through `points` chained into one curve, as SolidCraft passes a sketch
/// chain (`scx_make::chain_side`).
fn chain(points: &[Point3]) -> BoundaryCurve {
    let sides: Vec<PatchSide> = points.windows(2).map(|w| line_side(w[0], w[1])).collect();
    g0(CurveSource::Side(
        scx_make::chain_side(&sides, &Document::default()).unwrap(),
    ))
}

fn surface(
    u: &[BoundaryCurve],
    v: &[BoundaryCurve],
) -> Result<scx_make::Made<scx_surfacing::bridge::BoundaryFace>, BridgeError> {
    boundary_surface(u, v, &mut PlainCx::new().cx(&Document::default()))
}

/// SolidCraft's `hostile_networks_are_refused` case `u: [a, b], v: [far, a]`: the lines
/// `y = 0` and `y = 5` across the lines `y = 20` and `y = 0` (all from `x = 0` to `10`). The
/// curve `y = 0` given both ways meets itself tangent at the origin, but `y = 20` meets
/// neither u-curve: the pin builds the network first and refuses it there ("don't meet"),
/// before it looks for a flat corner. The nearest ends of the two curves either side of the
/// first join that misses are 5 apart (`y = 0` reversed runs to the origin, `y = 5` starts 5
/// away).
#[test]
fn a_network_whose_curves_miss_is_refused_as_missing_before_its_corners() {
    let a = || line(p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0));
    let b = line(p(0.0, 5.0, 0.0), p(10.0, 5.0, 0.0));
    let far = line(p(0.0, 20.0, 0.0), p(10.0, 20.0, 0.0));
    let e = surface(&[a(), b], &[far, a()])
        .map(|m| m.faces)
        .unwrap_err();
    let BridgeError::Miss {
        a: one,
        b: other,
        gap,
    } = e
    else {
        panic!("not a miss: {e:?}");
    };
    // one u-curve (0 or 1) and one v-curve (2 or 3)
    assert!(one.min(other) < 2 && one.max(other) >= 2, "{one} {other}");
    assert!(gap.mm() >= 5.0 - 1e-9, "{gap:?}");
    // The same four lines meeting square, a closed loop, still build.
    let made = surface(
        &[
            line(p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0)),
            line(p(0.0, 5.0, 0.0), p(10.0, 5.0, 0.0)),
        ],
        &[
            line(p(0.0, 0.0, 0.0), p(0.0, 5.0, 0.0)),
            line(p(10.0, 0.0, 0.0), p(10.0, 5.0, 0.0)),
        ],
    );
    assert!(made.is_ok(), "{:?}", made.map(|m| m.faces));
}

/// SolidCraft's `a_curve_with_a_corner_is_refused_naming_the_corner` (#17197): the V from
/// (0, 0, 0) to (10, 0, 0) and back up to (4, 6, 0), lofted to the line from (0, 0, 10) to
/// (10, 6, 10). The V turns by 135 degrees at (10, 0, 0): the pin refuses it there (its fit
/// breaks at the joint); built through, the face creases along the joint's iso line and the
/// surface check flags it. The same V as a side of a network of two each way is refused too.
#[test]
fn a_curve_with_a_corner_is_refused_naming_the_corner() {
    let vee = || chain(&[p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0), p(4.0, 6.0, 0.0)]);
    let high = line(p(0.0, 0.0, 10.0), p(10.0, 6.0, 10.0));
    let e = surface(&[vee(), high], &[]).map(|m| m.faces).unwrap_err();
    let BridgeError::Corner { curve, at, turn } = e else {
        panic!("not a corner: {e:?}");
    };
    assert_eq!(curve, 0);
    assert!(at.distance(p(10.0, 0.0, 0.0)) < 1e-9, "{at:?}");
    assert!(
        (turn.to_degrees() - 135.0).abs() < 1e-9,
        "{}",
        turn.to_degrees()
    );
    // A network: the V's ends joined by lines up to a second V above it.
    let top = chain(&[p(0.0, 0.0, 10.0), p(10.0, 0.0, 10.0), p(4.0, 6.0, 10.0)]);
    let e = surface(
        &[vee(), top],
        &[
            line(p(0.0, 0.0, 0.0), p(0.0, 0.0, 10.0)),
            line(p(4.0, 6.0, 0.0), p(4.0, 6.0, 10.0)),
        ],
    )
    .map(|m| m.faces)
    .unwrap_err();
    assert!(matches!(e, BridgeError::Corner { curve: 0, .. }), "{e:?}");
}

/// A chain whose pieces turn by less than the corner limit (half a degree) is one smooth
/// enough curve: it lofts.
#[test]
fn a_chain_turning_less_than_the_corner_limit_lofts() {
    let t = 0.5_f64.to_radians();
    let soft = chain(&[
        p(0.0, 0.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(10.0 + 10.0 * t.cos(), 10.0 * t.sin(), 0.0),
    ]);
    let high = line(p(0.0, 0.0, 10.0), p(20.0, 0.0, 10.0));
    let made = surface(&[soft, high], &[]);
    assert!(made.is_ok(), "{:?}", made.map(|m| m.faces));
}

fn edge_at(b: &Brep, at: Point3) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                curve
                    .point(0.5 * (interval.min() + interval.max()))
                    .distance(at)
                    < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// SolidCraft's `cylinder_and_line` sheet: the quarter cylinder of radius 10 about the x axis
/// from (y, z) = (0, -10) to (10, 0), x from 0 to 10. Its open top edge is the line y = 10,
/// z = 0, the face leaving it straight up.
fn sheet() -> Brep {
    use scx_make::{Bound, face};
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::Sense;
    let cyl = scx_surface::Cylinder::new(
        Frame::new(
            p(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, -1.0),
        )
        .unwrap(),
        Length::from_mm(10.0),
        Sense::Forward,
    )
    .unwrap();
    let bound = Bound::Box(Extent2d::from_intervals(
        Extent1d::new(0.0, core::f64::consts::FRAC_PI_2 * 10.0).unwrap(),
        Extent1d::new(0.0, 10.0).unwrap(),
    ));
    face(
        &Surface::Cylinder(cyl),
        &bound,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// SolidCraft's `a_tangent_strength_is_built_saved_and_reloaded` kernel side (#24168): the
/// cylinder's top edge held G1 lofted to the line straight above it at (y, z) = (10, 12) puts
/// the step along the tangent, so the section `z = 12 (sigma v + (1 - sigma) v^2)` stops at the
/// line at strength 2 and turns back over itself past it. Strengths 3, 2.5 and 2.2 are refused
/// as folding, the largest that fits just under 2 (SolidCraft names "about 1.9", the tenths
/// below it); 1.5 builds, and 3 builds toward the line at (y, z) = (3, 12), whose step is not
/// along the tangent.
#[test]
fn a_strength_past_the_fold_names_the_largest_that_fits() {
    let s = sheet();
    let edge = edge_at(&s, p(5.0, 10.0, 0.0));
    let held = |sigma: f64| BoundaryCurve {
        source: CurveSource::Edge {
            body: s.clone(),
            edge,
        },
        order: EndOrder::G1,
        strength: Some(sigma),
    };
    let at = |y: f64| line(p(0.0, y, 12.0), p(10.0, y, 12.0));
    for sigma in [3.0, 2.5, 2.2] {
        let e = surface(&[held(sigma), at(10.0)], &[])
            .map(|m| m.faces)
            .unwrap_err();
        let BridgeError::Patch(scx_make::PatchError::Refused(
            scx_make::PatchRefusal::StrengthFolds {
                curve: 0,
                strength,
                largest,
            },
        )) = e
        else {
            panic!("{sigma}: not a fold: {e:?}");
        };
        assert_eq!(strength, sigma);
        assert!(
            largest > 1.9 && largest <= 2.0,
            "{sigma}: largest {largest}"
        );
    }
    for (y, sigma) in [(10.0, 1.5), (3.0, 3.0)] {
        let made = surface(&[held(sigma), at(y)], &[]);
        assert!(made.is_ok(), "{y} {sigma}: {:?}", made.map(|m| m.faces));
    }
}

/// SolidCraft's `hostile_networks_are_refused` case `u: [l1, point, l2]`: a point between two
/// lofted lines lies inside the loft, where it cannot stand for a side (the pin's
/// `PointInside`). It was refused as a closed side.
#[test]
fn a_point_inside_a_loft_is_refused() {
    let a = line(p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0));
    let b = line(p(0.0, 5.0, 0.0), p(10.0, 5.0, 0.0));
    let point = g0(CurveSource::Point(p(5.0, 2.0, 0.0)));
    let e = surface(&[a, point, b], &[]).map(|m| m.faces).unwrap_err();
    assert!(matches!(e, BridgeError::PointInside { curve: 1 }), "{e:?}");
}
