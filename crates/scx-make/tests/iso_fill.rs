// Written for solidcorex. Apache-2.0.
//! [`iso_fill`], the pin's general fill (`fill_iso::iso_fill`) on four sides through points
//! (row PF1799):
//!
//! - a skew quadrilateral of lines at G0 through a point off its bilinear patch: one face,
//!   its sides on the lines (certified), through the point within the tolerance (the
//!   surface's own nearest point);
//! - a quarter-cylinder window of two arcs (rational sides) and two lines at G0 through a
//!   point inside the cylinder;
//! - a square in `z = 0`, G1 to faces whose normal is `z` leaving inwards, through a point 1
//!   above its middle: held flat along the rim (every station within the angle tolerance);
//! - hostile specs refused by name: a tolerance not positive, more than
//!   [`MAX_FILL_POINTS`] points, one not finite;
//! - a circle in four quarter arcs (no corner): the ring of four patches and one inside, at
//!   G0 through a point above its centre, and G1 to a cylinder's wall (the cap leaves the
//!   rim upright) through the same point, every station within the angle tolerance;
//! - a regular pentagon at G0 through a point above its centre: five patches about the
//!   centre, each side in two halves;
//! - a window in a sphere bounded by four circular arcs, filled G1 to G4 to the sphere's
//!   height jets (row PF1848, the pin's
//!   `a_sphere_window_on_rational_arcs_holds_each_order_asked_and_not_the_next`): each
//!   order asked held within the angle tolerance by the fill's own report, and from G2 the
//!   face's normal curvature across and along its sides the sphere's;
//! - a triangle: three corners take one patch about a pole, as the pin's;
//! - round rims that crease out of their opening (row PF11841): two tilted half ellipses and
//!   tilted lenses of two arcs, the fill between the least area and the flat halves', and
//!   nowhere past the rim's heights.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_forms::fill::linkage::surface_jet;
use scx_make::{
    ArcForm, IsoLayout, IsoSpec, MAX_FILL_POINTS, MatchedAcross, MatchedStation, MatchedStationsFn,
    PatchError, PatchRefusal, PatchSide, PatchUnsupported, iso_fill, spoke_foot,
};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::certificate::SpanBound;
use scx_surface::{Sphere, Surface};

const TOL: f64 = 1e-5;
const ANGLE: f64 = 0.05 * core::f64::consts::PI / 180.0;

fn line(a: Point3, b: Point3) -> PatchSide {
    PatchSide::new(
        Curve::Line(Line::through(a, b).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

fn arc(origin: Point3, r: f64, a0: f64, a1: f64) -> PatchSide {
    let frame = Frame::new(origin, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    PatchSide::new(
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()),
        Extent1d::new(a0, a1).unwrap(),
    )
}

/// G0 stations: the sides' points, nothing across.
fn plain(
    sides: &[PatchSide],
) -> impl FnMut(usize, &[f64]) -> Result<Vec<MatchedStation>, PatchError> + '_ {
    move |k, ts| {
        let s = &sides[k];
        Ok(ts
            .iter()
            .map(|&t| MatchedStation {
                point: s
                    .curve
                    .point(s.interval.min() + (s.interval.max() - s.interval.min()) * t),
                across: None,
                corner: false,
                clash: false,
            })
            .collect())
    }
}

/// The distance from `p` to the face's surface: its certified foot.
fn off(b: &Brep, face: FaceId, p: Point3) -> f64 {
    b.face(face)
        .unwrap()
        .surface()
        .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .foot()
        .distance
}

fn fill(
    sides: &[PatchSide],
    stations: &mut MatchedStationsFn<'_>,
    points: &[Point3],
) -> Result<scx_make::Made<scx_make::IsoFaces>, PatchError> {
    crowned(sides, stations, points, 0.0)
}

fn crowned(
    sides: &[PatchSide],
    stations: &mut MatchedStationsFn<'_>,
    points: &[Point3],
    crown: f64,
) -> Result<scx_make::Made<scx_make::IsoFaces>, PatchError> {
    let spec = IsoSpec {
        tol: TOL,
        angle_tol: ANGLE,
        corner_turn: 1f64.to_radians(),
        points,
        crown,
        arcs: ArcForm::Exact,
        ring: None,
    };
    iso_fill(
        sides,
        stations,
        &spec,
        &mut PlainCx::new().cx(&Document::default()),
    )
}

#[track_caller]
fn sides_on(m: &scx_make::Made<scx_make::IsoFaces>) {
    for b in &m.faces.sides {
        match b {
            SpanBound::Bounded(l) => assert!(l.mm() <= 1e-9, "{l:?}"),
            SpanBound::Unbounded => panic!("unbounded side"),
        }
    }
}

#[test]
fn a_skew_quad_passes_through_a_point() {
    let c = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(10.0, 1.0, 2.0),
        Point3::new(11.0, 9.0, -1.0),
        Point3::new(1.0, 10.0, 3.0),
    ];
    let sides = [
        line(c[0], c[1]),
        line(c[1], c[2]),
        line(c[2], c[3]),
        line(c[3], c[0]),
    ];
    let point = Point3::new(5.5, 5.0, 4.0);
    let mut st = plain(&sides);
    let m = fill(&sides, &mut st, &[point]).unwrap();
    eprintln!(
        "skew quad: {:?} spans {:?}",
        m.faces.achieved, m.faces.spans
    );
    sides_on(&m);
    assert!(m.faces.achieved.point_deviation <= TOL);
    let d = off(&m.body, m.faces.faces[0], point);
    assert!(d <= TOL, "{d}");
}

#[test]
fn a_quarter_cylinder_window_passes_through_a_point_inside() {
    let (r, h) = (10.0, 5.0);
    let sides = [
        arc(Point3::ORIGIN, r, 0.0, FRAC_PI_2),
        line(Point3::new(0.0, r, 0.0), Point3::new(0.0, r, h)),
        arc(Point3::new(0.0, 0.0, h), r, 0.0, FRAC_PI_2),
        line(Point3::new(r, 0.0, h), Point3::new(r, 0.0, 0.0)),
    ];
    let point = Point3::new(6.0, 6.0, 2.5);
    let mut st = plain(&sides);
    let m = fill(&sides, &mut st, &[point]).unwrap();
    eprintln!("window: {:?} spans {:?}", m.faces.achieved, m.faces.spans);
    sides_on(&m);
    let d = off(&m.body, m.faces.faces[0], point);
    assert!(d <= TOL, "{d}");
    assert!(matches!(
        m.body.face(m.faces.faces[0]).unwrap().surface(),
        Surface::Nurbs(_)
    ));
}

/// The square `[0, 10]^2` in `z = 0`, its sides leaving G1 to faces whose normal is `z`.
fn flat_square() -> [Point3; 4] {
    [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(10.0, 0.0, 0.0),
        Point3::new(10.0, 10.0, 0.0),
        Point3::new(0.0, 10.0, 0.0),
    ]
}

/// The flat square's G1 stations: up, leaving each side inwards.
fn flat_stations(
    c: [Point3; 4],
) -> impl FnMut(usize, &[f64]) -> Result<Vec<MatchedStation>, PatchError> {
    move |k: usize, ts: &[f64]| -> Result<Vec<MatchedStation>, PatchError> {
        let (a, b) = (c[k], c[(k + 1) % 4]);
        let along = (b - a).normalized().unwrap().as_vec();
        let up = Vec3::new(0.0, 0.0, 1.0);
        Ok(ts
            .iter()
            .map(|&t| MatchedStation {
                point: a.lerp(b, t),
                across: Some(MatchedAcross {
                    leave: up.cross(along),
                    normal: up,
                    bend: None,
                    jet: None,
                }),
                corner: false,
                clash: false,
            })
            .collect())
    }
}

#[test]
fn a_square_held_flat_along_its_rim_through_a_point() {
    let c = flat_square();
    let sides = [
        line(c[0], c[1]),
        line(c[1], c[2]),
        line(c[2], c[3]),
        line(c[3], c[0]),
    ];
    let mut st = flat_stations(c);
    let point = Point3::new(5.0, 5.0, 1.0);
    let m = fill(&sides, &mut st, &[point]).unwrap();
    let a = m.faces.achieved;
    eprintln!("flat rim: {a:?} spans {:?}", m.faces.spans);
    sides_on(&m);
    assert!(
        a.normal_excess <= ANGLE && a.normal_deviation <= ANGLE,
        "{a:?}"
    );
    let d = off(&m.body, m.faces.faces[0], point);
    assert!(d <= TOL, "{d}");
}

/// Every limit short of a fill's work ends as `Exhausted`, through one patch and through five about a
/// centre, and at its work the fill is the one without a limit. The work grows with the patches'
/// equations, not only with the refinements.
#[test]
fn a_fill_short_of_its_work_is_exhausted() {
    let flat = flat_square();
    let pentagon: Vec<Point3> = (0..5)
        .map(|k| {
            let a = f64::from(k) * core::f64::consts::TAU / 5.0;
            Point3::new(
                10.0 * scx_num::fmath::cos(a),
                10.0 * scx_num::fmath::sin(a),
                0.0,
            )
        })
        .collect();
    for (corners, above) in [
        (&flat[..], [5.0, 5.0, 1.0]),
        (&pentagon[..], [0.5, -0.5, 3.0]),
    ] {
        let n = corners.len();
        let sides: Vec<PatchSide> = (0..n)
            .map(|k| line(corners[k], corners[(k + 1) % n]))
            .collect();
        let [x, y, z] = above;
        let points = [Point3::new(x, y, z)];
        let run = |limit: u64| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let spec = IsoSpec {
                tol: TOL,
                angle_tol: ANGLE,
                corner_turn: 1f64.to_radians(),
                points: &points,
                crown: 0.0,
                arcs: ArcForm::Exact,
                ring: None,
            };
            let made = PlainCx::metered(&mut budget, &Document::default(), &stop, |cx| {
                iso_fill(&sides, &mut plain(&sides), &spec, cx)
            });
            (made.map(|m| format!("{m:?}")), budget.charged())
        };
        let (free, cost) = run(u64::MAX);
        assert!(free.is_ok(), "{free:?}");
        assert_eq!(run(cost), (free, cost));
        for limit in (0..20).map(|k| cost * k / 20).chain([cost - 1]) {
            let made = run(limit).0;
            assert!(
                matches!(made, Err(PatchError::Exhausted(_))),
                "{n}: {limit} of {cost}"
            );
        }
    }
}

#[test]
fn hostile_specs_are_refused() {
    let c = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(10.0, 0.0, 0.0),
        Point3::new(10.0, 10.0, 0.0),
        Point3::new(0.0, 10.0, 0.0),
    ];
    let sides = [
        line(c[0], c[1]),
        line(c[1], c[2]),
        line(c[2], c[3]),
        line(c[3], c[0]),
    ];
    let doc = Document::default();
    let mut st = plain(&sides);
    let zero = IsoSpec {
        tol: 0.0,
        angle_tol: ANGLE,
        corner_turn: 1f64.to_radians(),
        points: &[],
        crown: 0.0,
        arcs: ArcForm::Exact,
        ring: None,
    };
    let e = iso_fill(&sides, &mut st, &zero, &mut PlainCx::new().cx(&doc)).unwrap_err();
    assert_eq!(e, PatchError::Refused(PatchRefusal::MatchSpec));
    let many = vec![Point3::new(5.0, 5.0, 1.0); MAX_FILL_POINTS + 1];
    let e = fill(&sides, &mut st, &many).unwrap_err();
    assert_eq!(
        e,
        PatchError::Refused(PatchRefusal::MatchPoints {
            given: MAX_FILL_POINTS + 1
        })
    );
    let e = fill(&sides, &mut st, &[Point3::new(f64::NAN, 5.0, 1.0)]).unwrap_err();
    assert_eq!(
        e,
        PatchError::Refused(PatchRefusal::MatchPoints { given: 1 })
    );
}

/// The distance from `p` to the nearest of the sheet's faces.
fn off_any(m: &scx_make::Made<scx_make::IsoFaces>, p: Point3) -> f64 {
    m.faces
        .faces
        .iter()
        .map(|f| off(&m.body, *f, p))
        .fold(f64::INFINITY, f64::min)
}

/// A circle of radius 10 about the origin in `z = 0`, in four quarter arcs.
fn quarters() -> Vec<PatchSide> {
    (0..4)
        .map(|k| {
            let a = f64::from(k) * FRAC_PI_2;
            arc(Point3::ORIGIN, 10.0, a, a + FRAC_PI_2)
        })
        .collect()
}

#[test]
fn a_circle_in_four_arcs_takes_the_ring() {
    let sides = quarters();
    let point = Point3::new(1.0, 2.0, 3.0);
    let mut st = plain(&sides);
    let m = fill(&sides, &mut st, &[point]).unwrap();
    eprintln!("ring G0: {:?} spans {:?}", m.faces.achieved, m.faces.spans);
    assert_eq!(m.faces.layout, IsoLayout::Ring);
    assert_eq!(m.faces.faces.len(), 5);
    assert_eq!(
        m.faces.borders.iter().map(Vec::len).collect::<Vec<_>>(),
        [1; 4]
    );
    sides_on(&m);
    let d = off_any(&m, point);
    assert!(d <= TOL, "{d}");
}

#[test]
fn a_cylinder_cap_in_four_arcs_leaves_the_wall_upright() {
    let sides = quarters();
    let mut st = |k: usize, ts: &[f64]| -> Result<Vec<MatchedStation>, PatchError> {
        let s = &sides[k];
        Ok(ts
            .iter()
            .map(|&t| {
                let a = s.interval.min() + (s.interval.max() - s.interval.min()) * t;
                MatchedStation {
                    point: s.curve.point(a),
                    across: Some(MatchedAcross {
                        leave: Vec3::new(0.0, 0.0, 1.0),
                        normal: Vec3::new(scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.0),
                        bend: None,
                        jet: None,
                    }),
                    corner: false,
                    clash: false,
                }
            })
            .collect())
    };
    let point = Point3::new(0.0, 0.0, 5.0);
    let m = fill(&sides, &mut st, &[point]).unwrap();
    let a = m.faces.achieved;
    eprintln!("ring G1: {a:?} spans {:?}", m.faces.spans);
    assert_eq!(m.faces.layout, IsoLayout::Ring);
    sides_on(&m);
    assert!(a.normal_excess <= ANGLE, "{a:?}");
    let d = off_any(&m, point);
    assert!(d <= TOL, "{d}");
}

#[test]
fn a_pentagon_takes_patches_about_its_centre() {
    let c: Vec<Point3> = (0..5)
        .map(|k| {
            let a = f64::from(k) * core::f64::consts::TAU / 5.0;
            Point3::new(
                10.0 * scx_num::fmath::cos(a),
                10.0 * scx_num::fmath::sin(a),
                0.0,
            )
        })
        .collect();
    let sides: Vec<PatchSide> = (0..5).map(|k| line(c[k], c[(k + 1) % 5])).collect();
    let point = Point3::new(0.5, -0.5, 2.0);
    let mut st = plain(&sides);
    let m = fill(&sides, &mut st, &[point]).unwrap();
    eprintln!(
        "centre G0: {:?} spans {:?}",
        m.faces.achieved, m.faces.spans
    );
    assert_eq!(m.faces.layout, IsoLayout::Centre);
    assert_eq!(m.faces.faces.len(), 5);
    assert_eq!(
        m.faces.borders.iter().map(Vec::len).collect::<Vec<_>>(),
        [2; 5]
    );
    sides_on(&m);
    let d = off_any(&m, point);
    assert!(d <= TOL, "{d}");
}

/// The pentagon with its first side in two edges, the joint three tenths along it (six
/// edges, five corners): the side is one side of the layout, its two halves on two patches
/// about the centre; the joint falls inside the first half, so that half's sheet edge is
/// cut there. A border per given edge: the first edge's one piece, the second's the rest
/// of the first half and the second half.
#[test]
fn a_side_of_two_edges_about_a_centre_is_cut_at_its_joint() {
    let mut c: Vec<Point3> = (0..5)
        .map(|k| {
            let a = f64::from(k) * core::f64::consts::TAU / 5.0;
            Point3::new(
                10.0 * scx_num::fmath::cos(a),
                10.0 * scx_num::fmath::sin(a),
                0.0,
            )
        })
        .collect();
    let joint = c[0] + (c[1] - c[0]) * 0.3;
    c.insert(1, joint);
    let sides: Vec<PatchSide> = (0..6).map(|k| line(c[k], c[(k + 1) % 6])).collect();
    let point = Point3::new(0.5, -0.5, 2.0);
    let mut st = plain(&sides);
    let m = fill(&sides, &mut st, &[point]).unwrap();
    assert_eq!(m.faces.layout, IsoLayout::Centre);
    assert_eq!(m.faces.faces.len(), 5);
    assert_eq!(
        m.faces.borders.iter().map(Vec::len).collect::<Vec<_>>(),
        [1, 2, 2, 2, 2, 2]
    );
    sides_on(&m);
    // Each border edge runs between points of its given edge.
    for (k, edges) in m.faces.borders.iter().enumerate() {
        let (a, b) = (c[k], c[(k + 1) % 6]);
        for &e in edges {
            for v in m.body.edge(e).unwrap().ends() {
                let p = m.body.vertex(v).unwrap().point();
                let t = (p - a).dot(b - a) / (b - a).dot(b - a);
                let off = (a + (b - a) * t).distance(p);
                assert!(
                    (-1e-9..=1.0 + 1e-9).contains(&t) && off <= 1e-9,
                    "{k}: {t} {off}"
                );
            }
        }
    }
    let d = off_any(&m, point);
    assert!(d <= TOL, "{d}");
}

/// Three corners: one patch whose side `u = 0` collapses to the first corner (the pin's
/// pole). The face has the three sides and a collapsed edge at the pole, passes through the
/// point and keeps its sides.
#[test]
fn a_triangle_takes_one_patch_about_a_pole() {
    let c = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(10.0, 0.0, 0.0),
        Point3::new(0.0, 10.0, 0.0),
    ];
    let sides: Vec<PatchSide> = (0..3).map(|k| line(c[k], c[(k + 1) % 3])).collect();
    let point = Point3::new(3.0, 3.0, 1.0);
    let mut st = plain(&sides);
    let m = fill(&sides, &mut st, &[point]).unwrap();
    eprintln!("triangle: {:?} spans {:?}", m.faces.achieved, m.faces.spans);
    assert_eq!((m.faces.layout, m.faces.faces.len()), (IsoLayout::One, 1));
    assert_eq!(m.faces.borders.len(), 3);
    sides_on(&m);
    let d = off(&m.body, m.faces.faces[0], point);
    assert!(d <= TOL, "{d}");
    let collapsed = m
        .body
        .edges()
        .filter(|e| matches!(e.shape(), scx_brep::EdgeShape::Collapsed))
        .count();
    assert_eq!((m.body.edges().count(), collapsed), (4, 1));
}

/// The square `(0, 0) .. (10, 10)` at `z = 2` with its side on `y = 0` given in two edges
/// split at `(5, 0)`, in the loop's order from `(0, 0)` turned by `turn` edges.
fn split_square(turn: usize) -> Vec<PatchSide> {
    let c = [
        Point3::new(0.0, 0.0, 2.0),
        Point3::new(5.0, 0.0, 2.0),
        Point3::new(10.0, 0.0, 2.0),
        Point3::new(10.0, 10.0, 2.0),
        Point3::new(0.0, 10.0, 2.0),
    ];
    let mut sides: Vec<PatchSide> = (0..5).map(|k| line(c[k], c[(k + 1) % 5])).collect();
    sides.rotate_left(turn);
    sides
}

/// G1 stations on walls standing down from each side: the fill leaves each side upwards,
/// in the wall's plane.
fn walls(
    sides: &[PatchSide],
) -> impl FnMut(usize, &[f64]) -> Result<Vec<MatchedStation>, PatchError> + '_ {
    move |k, ts| {
        let s = &sides[k];
        let (a, b) = (
            s.curve.point(s.interval.min()),
            s.curve.point(s.interval.max()),
        );
        let along = (b - a).normalized().unwrap().as_vec();
        let up = Vec3::new(0.0, 0.0, 1.0);
        Ok(ts
            .iter()
            .map(|&t| MatchedStation {
                point: s
                    .curve
                    .point(s.interval.min() + (s.interval.max() - s.interval.min()) * t),
                across: Some(MatchedAcross {
                    leave: up,
                    normal: along.cross(up),
                    bend: None,
                    jet: None,
                }),
                corner: false,
                clash: false,
            })
            .collect())
    }
}

/// The volume between the sheet's one face and `z = 0`, over the face's unit square:
/// `|z (x_u y_v - x_v y_u)|` by 16-point Gauss-Legendre on 32 panels each way.
fn volume_under(m: &scx_make::Made<scx_make::IsoFaces>) -> f64 {
    let s = m.body.face(m.faces.faces[0]).unwrap().surface().clone();
    let rule = gauss(16);
    let panels: u32 = 32;
    let mut sum = 0.0;
    for i in 0..panels {
        for j in 0..panels {
            for &(x, wx) in &rule {
                for &(y, wy) in &rule {
                    let u = (f64::from(i) + 0.5 * (x + 1.0)) / f64::from(panels);
                    let v = (f64::from(j) + 0.5 * (y + 1.0)) / f64::from(panels);
                    let jet = s.jet::<1>(
                        scx_num::vector2d::Point2::new(u, v),
                        [Approach::Above, Approach::Above],
                    );
                    let (p, su, sv) = (jet.point(), jet.get(1, 0).unwrap(), jet.get(0, 1).unwrap());
                    sum += wx * wy * p.z * (su.x * sv.y - sv.x * su.y);
                }
            }
        }
    }
    (sum / (4.0 * f64::from(panels * panels))).abs()
}

/// The `n`-point Gauss-Legendre rule on `[-1, 1]` by Newton's method on the Legendre
/// polynomial.
fn gauss(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x =
                scx_num::fmath::cos(core::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5));
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                }
                dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-15 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// A square with one side in two edges (five edges, four corners): the pin's `loop_sides`
/// chains the two into one side of one patch, laid on it by their lengths. Filled G1 to
/// walls standing down from the sides through `(3, 3, 3)` from every edge as the loop's
/// first: one face, a border edge per given edge, the sides on it, through the point, and
/// the same volume under it to two parts in a million, whichever edge comes first (the
/// pin's volume on the prism itself is scx-surfacing's
/// `a_top_with_a_side_of_two_edges_takes_one_patch`).
#[test]
fn a_side_of_two_edges_is_one_side_of_the_patch() {
    let point = Point3::new(3.0, 3.0, 3.0);
    let mut first = None;
    for turn in 0..5 {
        let sides = split_square(turn);
        let mut st = walls(&sides);
        let m = fill(&sides, &mut st, &[point]).unwrap();
        let v = volume_under(&m);
        eprintln!(
            "split square turned {turn}: {:?} spans {:?} volume {v}",
            m.faces.achieved, m.faces.spans
        );
        assert_eq!((m.faces.layout, m.faces.faces.len()), (IsoLayout::One, 1));
        // A border per edge, the split side's two pieces among them.
        assert_eq!(m.faces.borders.len(), 5);
        assert!(m.faces.borders.iter().all(|b| b.len() == 1));
        assert_eq!(m.body.edges().count(), 5);
        sides_on(&m);
        let d = off(&m.body, m.faces.faces[0], point);
        assert!(d <= TOL, "{d}");
        let v0 = *first.get_or_insert(v);
        // Turned, the patch's u and v change places; the least squares' fairing weighs them
        // alike only to its regularisation. The pin's own volumes on the prism, its rim picked
        // from each edge in turn, spread over 9e-7 of the volume (318.250_070_7 to
        // 318.250_356_8 at 303f928276).
        assert!(
            (v - v0).abs() <= 2e-6 * v0,
            "turned {turn}: {v} against {v0}"
        );
    }
}

/// The sphere window's radius and half-widths in longitude and latitude (the pin's `R`,
/// `ALPHA`, `BETA`).
const R: f64 = 10.0;
const ALPHA: f64 = 0.5;
const BETA: f64 = 0.35;

/// A window in the sphere of radius [`R`] about the origin: longitudes `+-ALPHA`, latitudes
/// `+-BETA`; the bottom latitude east, the east meridian up, the top latitude west, the west
/// meridian down (circular arcs: rational sides).
fn window() -> Vec<PatchSide> {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let radial = |u: f64| Vec3::new(scx_num::fmath::cos(u), scx_num::fmath::sin(u), 0.0);
    let latitude = |v: f64| {
        let f = Frame::new(
            Point3::new(0.0, 0.0, R * scx_num::fmath::sin(v)),
            z,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        Curve::Circle(
            Circle::new(
                f,
                Length::from_mm(R * scx_num::fmath::cos(v)),
                Sense::Forward,
            )
            .unwrap(),
        )
    };
    let meridian = |u: f64| {
        let f = Frame::new(Point3::ORIGIN, radial(u).cross(z), radial(u)).unwrap();
        Curve::Circle(Circle::new(f, Length::from_mm(R), Sense::Forward).unwrap())
    };
    let (lon, lat) = (
        Extent1d::new(-ALPHA, ALPHA).unwrap(),
        Extent1d::new(-BETA, BETA).unwrap(),
    );
    vec![
        PatchSide::new(latitude(-BETA), lon),
        PatchSide::new(meridian(ALPHA), lat),
        PatchSide::new(latitude(BETA), lon),
        PatchSide::new(meridian(-ALPHA), lat),
    ]
}

/// The sphere of radius [`R`] about the origin.
fn sphere() -> Surface {
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Surface::Sphere(Sphere::new(f, Length::from_mm(R), Sense::Forward).unwrap())
}

/// The sphere's outward unit normal at `p`, the way it leaves side `k` into the window
/// (north, west, south, east), and from `order` 2 its height jet there, read off the
/// sphere surface by [`surface_jet`] (as the pin's test reads its own).
fn sphere_at(k: usize, p: Point3, order: usize) -> MatchedAcross {
    let n = p.to_vec() * (1.0 / R);
    let east = Vec3::new(-p.y, p.x, 0.0) * (1.0 / scx_num::fmath::hypot(p.x, p.y));
    let north = n.cross(east);
    let leave = match k {
        0 => north,
        1 => east * -1.0,
        2 => north * -1.0,
        _ => east,
    };
    let jet = (order >= 2).then(|| {
        let s = sphere();
        let uv = s
            .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .foot()
            .at;
        surface_jet(&s, uv, [Approach::Above; 2], n, leave, order).unwrap()
    });
    MatchedAcross {
        leave,
        normal: n,
        bend: None,
        jet,
    }
}

/// The sphere's stations on the window's sides at continuity `order`.
fn sphere_beside(
    sides: &[PatchSide],
    order: usize,
) -> impl FnMut(usize, &[f64]) -> Result<Vec<MatchedStation>, PatchError> + '_ {
    move |k, ts| {
        let s = &sides[k];
        let (a, b) = (s.interval.min(), s.interval.max());
        Ok(ts
            .iter()
            .map(|&t| {
                // The top latitude and the west meridian run back along their arcs.
                let x = if k < 2 {
                    a + (b - a) * t
                } else {
                    b - (b - a) * t
                };
                let point = s.curve.point(x);
                MatchedStation {
                    point,
                    across: Some(sphere_at(k, point, order)),
                    corner: false,
                    clash: false,
                }
            })
            .collect())
    }
}

/// The largest miss of the fill's normal curvature across the window's sides from the
/// sphere's `1 / R`, read off the face's own surface (independent of the fill's report)
/// at the sides' points clear of the corners, both across and along each side.
fn curvature_miss(m: &scx_make::Made<scx_make::IsoFaces>, sides: &[PatchSide]) -> f64 {
    let face = m.body.face(m.faces.faces[0]).unwrap();
    let surface = face.surface();
    let mut worst = 0.0f64;
    for (k, s) in sides.iter().enumerate() {
        let (a, b) = (s.interval.min(), s.interval.max());
        for i in 4..=16 {
            let x = a + (b - a) * f64::from(i) / 20.0;
            let p = s.curve.point(x);
            let foot = surface
                .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .foot()
                .at;
            let across = sphere_at(k, p, 2);
            let along = across.normal.cross(across.leave);
            for d in [across.leave, along] {
                let bend = surface
                    .normal_curvature(foot, [Approach::Above; 2], d)
                    .unwrap();
                worst = worst.max((bend.along.abs() - 1.0 / R).abs());
            }
        }
    }
    worst
}

/// The pin's `a_sphere_window_on_rational_arcs_holds_each_order_asked_and_not_the_next`
/// (row PF1848): a window in a sphere bounded by four circular arcs, filled G1 to G4. Each
/// fill of order n holds its jumps of orders 2 to n within the angle tolerance over the
/// window's size by its own report, and from G2 its normal curvature read off the face is
/// the sphere's within twice that, many times nearer than the G1 fill's, which nothing
/// holds to it.
#[test]
fn a_sphere_window_on_arcs_holds_each_order_asked() {
    let sides = window();
    // The window's size as the fill takes it: the diagonal of its sides' control points
    // (each arc's middle control point lies off the sphere, outside it).
    let mut misses = Vec::new();
    for order in 1..=4 {
        let mut st = sphere_beside(&sides, order);
        let m = fill(&sides, &mut st, &[]).unwrap();
        let a = m.faces.achieved;
        sides_on(&m);
        let miss = curvature_miss(&m, &sides);
        eprintln!(
            "G{order}: spans {:?}, {a:?}, curvature miss {miss:e}",
            m.faces.spans
        );
        assert_eq!(m.faces.layout, IsoLayout::One);
        assert!(a.normal_deviation <= ANGLE, "G{order}: {a:?}");
        // turn(jump, k, size) = jump (size / 2)^(k - 1) / (k - 1)!, size at most 2 R.
        for (k, jump) in a.jumps.iter().enumerate().skip(2) {
            if k <= order {
                let factorial: f64 = (1..k).map(|i| i as f64).product();
                let turned = jump * scx_num::fmath::powi(R, k as i32 - 1) / factorial;
                assert!(turned <= ANGLE, "G{order}: order {k} turns {turned:e}");
            } else {
                assert_eq!(*jump, 0.0, "G{order}: order {k} is not measured");
            }
        }
        misses.push(miss);
    }
    // From G2 the curvature is the sphere's within the angle tolerance carried over the
    // window (`miss * R <= 2 ANGLE`); at G1 it is not held, and far from it.
    for (k, miss) in misses.iter().enumerate().skip(1) {
        assert!(miss * R <= 2.0 * ANGLE, "G{}: {miss:e}", k + 1);
    }
    assert!(misses[0] > 10.0 * misses[1], "{misses:?}");
}

/// The nearest point to `p` on any of the fill's faces (their certified feet).
fn foot_on(m: &scx_make::Made<scx_make::IsoFaces>, p: Point3) -> Point3 {
    m.faces
        .faces
        .iter()
        .map(|f| {
            m.body
                .face(*f)
                .unwrap()
                .surface()
                .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .into_foot()
        })
        .min_by(|a, b| a.distance.total_cmp(&b.distance))
        .unwrap()
        .point
}

/// The pin's crown on a tube's end (row PF1848, `a_tube_end_capped_g1_holds_the_wall_and_does_not_fold`'s
/// crown): the circle in four quarter arcs G1 to the tube's wall, crowned 0.1, fills its
/// middle out of the tube (the inner patch whole) by more than 0.5.
#[test]
fn a_crowned_tube_end_fills_out_of_the_tube() {
    let sides = quarters();
    let up = |crown: f64| {
        let mut st = |k: usize, ts: &[f64]| -> Result<Vec<MatchedStation>, PatchError> {
            let s = &sides[k];
            Ok(ts
                .iter()
                .map(|&t| {
                    let a = s.interval.min() + (s.interval.max() - s.interval.min()) * t;
                    MatchedStation {
                        point: s.curve.point(a),
                        across: Some(MatchedAcross {
                            leave: Vec3::new(0.0, 0.0, 1.0),
                            normal: Vec3::new(scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.0),
                            bend: None,
                            jet: None,
                        }),
                        corner: false,
                        clash: false,
                    }
                })
                .collect())
        };
        let m = crowned(&sides, &mut st, &[], crown).unwrap();
        let a = m.faces.achieved;
        eprintln!("tube end crown {crown}: {a:?} spans {:?}", m.faces.spans);
        assert_eq!(m.faces.layout, IsoLayout::Ring);
        sides_on(&m);
        // Uncrowned the wall is held; the pin's test checks no angle once crowned (the
        // crown moves the spokes' neighbours along each patch's own normal, so the patches
        // kink across the spokes as the pin's do: docs/12 `fill-crown-spoke-kink`).
        if crown == 0.0 {
            assert!(a.normal_excess <= ANGLE, "{a:?}");
        }
        foot_on(&m, Point3::ORIGIN).z
    };
    let (plain, out) = (up(0.0), up(0.1));
    assert!(out > plain + 0.5, "{plain} {out}");
}

/// The pin's `a_crown_fills_out_to_the_side_the_neighbours_face` through its stitch's check
/// (row PF1911): the sphere window's sides are rational arcs with a double knot at their
/// middles, so the patch has a full knot across each direction there. Plain, the fill is
/// G1 across them and taken. Crowned 0.1, to the neighbours' outward normals or their
/// inward ones, the crown moves the control points either side of the knots apart and the
/// patch creases there: refused, as the pin's check refuses its patch (its surface "Test #4
/// Bad Surf Discontinuity", 303f928276 probe, both ways; its geometry-level fill, which the
/// pin's test reads, makes it and leaves the refusal to the check).
#[test]
fn a_crowned_window_creases_across_its_arcs_knots_and_is_refused_as_the_pins() {
    let sides = window();
    let fill = |crown: f64, inward: bool| {
        let mut beside = sphere_beside(&sides, 1);
        let mut st = |k: usize, ts: &[f64]| -> Result<Vec<MatchedStation>, PatchError> {
            let mut got = beside(k, ts)?;
            if inward {
                for s in &mut got {
                    if let Some(a) = s.across.as_mut() {
                        a.normal *= -1.0;
                    }
                }
            }
            Ok(got)
        };
        crowned(&sides, &mut st, &[], crown)
    };
    let plain = fill(0.0, false).unwrap();
    sides_on(&plain);
    // The knots were read smooth by test 4's samples: the returned patch owes it, though its
    // scratch was dropped unsettled (PF5491).
    assert_eq!(
        crate::loft_owing::sampled_on(&plain),
        [scx_num::cert::Owed::SurfaceHealth]
    );
    let middle = foot_on(&plain, Point3::new(R, 0.0, 0.0)).to_vec().length();
    assert!((middle - R).abs() < 0.01, "{middle}");
    for inward in [false, true] {
        let e = fill(0.1, inward).unwrap_err();
        assert!(
            matches!(
                e,
                PatchError::Unsupported(PatchUnsupported::Creased { knot, .. })
                    if (knot - 0.5).abs() < 1e-9
            ),
            "{e:?}"
        );
    }
}

/// The pin's `a_crowned_fill_cannot_report_a_pre_crown_guide_measurement`: the square at G0
/// through (5, 5, 3), crowned 0.05, no longer passes through its point, and is refused by
/// name; and the flat square G1 with no point has no control point clear of its held rows
/// (two each side of four), so a crown on it is refused as the pin's ("no room").
#[test]
fn a_crown_that_misses_its_point_or_has_no_room_is_refused() {
    let c = flat_square();
    let sides = [
        line(c[0], c[1]),
        line(c[1], c[2]),
        line(c[2], c[3]),
        line(c[3], c[0]),
    ];
    let mut st = plain(&sides);
    let e = crowned(&sides, &mut st, &[Point3::new(5.0, 5.0, 3.0)], 0.05).unwrap_err();
    assert!(
        matches!(
            e,
            PatchError::Refused(PatchRefusal::CrownMissesPoints { .. })
        ),
        "{e:?}"
    );
    let mut st = flat_stations(c);
    let e = crowned(&sides, &mut st, &[], 0.1).unwrap_err();
    assert_eq!(e, PatchError::Unsupported(PatchUnsupported::CrownRoom));
}

/// A fill is the same wherever the loop is (the pin's #2501467, its test
/// `a_fill_far_from_the_origin_is_the_fill_near_it_moved`, its inputs): the tube end 30 up,
/// the circle's quarters G1 to an upright wall with no guide (tolerance 2e-5), and the square
/// 2 up through a point over it (tolerance 1e-6), built about the origin and again a metre and
/// a kilometre away, are the same surfaces moved. Solved about the world origin, the pin's far
/// tube ends came out 0.005 mm and 7 mm off.
#[test]
fn a_fill_far_from_the_origin_is_the_fill_near_it_moved() {
    let at_tol =
        |sides: &[PatchSide], st: &mut MatchedStationsFn<'_>, points: &[Point3], tol: f64| {
            let spec = IsoSpec {
                tol,
                angle_tol: ANGLE,
                corner_turn: 1f64.to_radians(),
                points,
                crown: 0.0,
                arcs: ArcForm::Exact,
                ring: None,
            };
            iso_fill(
                sides,
                st,
                &spec,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap()
        };
    let fill_at = |shift: Vec3, guided: bool| -> scx_make::Made<scx_make::IsoFaces> {
        if guided {
            let c = flat_square().map(|p| p + Vec3::new(0.0, 0.0, 2.0) + shift);
            let sides: Vec<PatchSide> = (0..4).map(|k| line(c[k], c[(k + 1) % 4])).collect();
            let point = Point3::new(5.7, 4.6, 3.0) + shift;
            let mut st = plain(&sides);
            at_tol(&sides, &mut st, &[point], 1e-6)
        } else {
            let centre = Point3::new(0.0, 0.0, 30.0) + shift;
            let sides: Vec<PatchSide> = (0..4)
                .map(|k| {
                    let a = f64::from(k) * FRAC_PI_2;
                    arc(centre, 10.0, a, a + FRAC_PI_2)
                })
                .collect();
            let mut st = |k: usize, ts: &[f64]| -> Result<Vec<MatchedStation>, PatchError> {
                let s = &sides[k];
                Ok(ts
                    .iter()
                    .map(|&t| {
                        let a = s.interval.min() + (s.interval.max() - s.interval.min()) * t;
                        MatchedStation {
                            point: s.curve.point(a),
                            across: Some(MatchedAcross {
                                leave: Vec3::new(0.0, 0.0, 1.0),
                                normal: Vec3::new(
                                    scx_num::fmath::cos(a),
                                    scx_num::fmath::sin(a),
                                    0.0,
                                ),
                                bend: None,
                                jet: None,
                            }),
                            corner: false,
                            clash: false,
                        }
                    })
                    .collect())
            };
            at_tol(&sides, &mut st, &[], 2e-5)
        }
    };
    let surface = |m: &scx_make::Made<scx_make::IsoFaces>, f: FaceId| {
        let Surface::Nurbs(n) = m.body.face(f).unwrap().surface().clone() else {
            panic!("the fill's faces are NURBS")
        };
        n
    };
    for guided in [false, true] {
        let near = fill_at(Vec3::new(0.0, 0.0, 0.0), guided);
        for d in [1e3, 1e6] {
            let shift = Vec3::new(d, -0.7 * d, 0.3 * d);
            let far = fill_at(shift, guided);
            assert_eq!(far.faces.faces.len(), near.faces.faces.len());
            let mut worst = 0.0f64;
            for (&a, &b) in far.faces.faces.iter().zip(&near.faces.faces) {
                let (sa, sb) = (surface(&far, a), surface(&near, b));
                let (da, db) = (sa.domain(), sb.domain());
                for i in 0..=8 {
                    for j in 0..=8 {
                        let (u, v) = (f64::from(i) / 8.0, f64::from(j) / 8.0);
                        let at = |dom: scx_num::extent2d::Extent2d| {
                            let (lo, hi) = (dom.min(), dom.max());
                            [lo.x + (hi.x - lo.x) * u, lo.y + (hi.y - lo.y) * v]
                        };
                        let p = sa.point(at(da), [Approach::Above; 2]).unwrap();
                        let q = sb.point(at(db), [Approach::Above; 2]).unwrap();
                        let gap = (Point3::new(p[0], p[1], p[2]) - shift)
                            .distance(Point3::new(q[0], q[1], q[2]));
                        worst = worst.max(gap);
                    }
                }
            }
            eprintln!("guided {guided}, {d} mm away: {worst:e} from the near fill moved");
            assert!(worst < 1e-4, "guided {guided}, {d} mm away: {worst}");
        }
    }
}

/// A quarter of the ellipse about `centre` with the square half axes `a` and `b`, from
/// `centre + a` to `centre + b`.
fn quarter(centre: Point3, a: Vec3, b: Vec3) -> PatchSide {
    let (la, lb) = (a.length(), b.length());
    let on = |along: Vec3, big: f64, small: f64| {
        let frame = Frame::new(centre, a.cross(b), along).unwrap();
        if big - small <= 1e-12 * big {
            Curve::Circle(Circle::new(frame, Length::from_mm(big), Sense::Forward).unwrap())
        } else {
            let (big, small) = (Length::from_mm(big), Length::from_mm(small));
            Curve::Ellipse(Ellipse::new(frame, big, small, Sense::Forward).unwrap())
        }
    };
    if la >= lb {
        PatchSide::new(on(a, la, lb), Extent1d::new(0.0, FRAC_PI_2).unwrap())
    } else {
        PatchSide::new(on(b, lb, la), Extent1d::new(-FRAC_PI_2, 0.0).unwrap())
    }
}

/// The axes of an opening lying askew.
fn askew() -> [Vec3; 3] {
    let x = Vec3::new(2.0, -1.0, 0.5).normalized().unwrap().as_vec();
    let y = x
        .cross(Vec3::new(0.2, 1.0, 1.5))
        .normalized()
        .unwrap()
        .as_vec();
    [x, y, x.cross(y)]
}

/// The rim of an opening of radius `r` about `o`: two half ellipses in planes through its
/// diameter along `f[0]`, their middles `rise` above it, each in two quarters.
fn halves(o: Point3, f: [Vec3; 3], r: f64, rise: [f64; 2]) -> Vec<PatchSide> {
    let x = f[0] * r;
    let (y0, y1) = (f[1] * r + f[2] * rise[0], f[1] * -r + f[2] * rise[1]);
    vec![
        quarter(o, x, y0),
        quarter(o, y0, -x),
        quarter(o, -x, y1),
        quarter(o, y1, x),
    ]
}

/// The area of a fill's faces and the least and greatest height of their points over `o`
/// along `up`.
fn area_and_heights(
    m: &scx_make::Made<scx_make::IsoFaces>,
    o: Point3,
    up: Vec3,
) -> (f64, [f64; 2]) {
    let rule = gauss(4);
    let panels: u32 = 24;
    let (mut area, mut lo, mut hi) = (0.0, f64::INFINITY, f64::NEG_INFINITY);
    for &face in &m.faces.faces {
        let s = m.body.face(face).unwrap().surface();
        for i in 0..panels {
            for j in 0..panels {
                for &(x, wx) in &rule {
                    for &(y, wy) in &rule {
                        let u = (f64::from(i) + 0.5 * (x + 1.0)) / f64::from(panels);
                        let v = (f64::from(j) + 0.5 * (y + 1.0)) / f64::from(panels);
                        let jet = s.jet::<1>(
                            scx_num::vector2d::Point2::new(u, v),
                            [Approach::Above, Approach::Above],
                        );
                        let (su, sv) = (jet.get(1, 0).unwrap(), jet.get(0, 1).unwrap());
                        area += wx * wy * su.cross(sv).length();
                        let z = (jet.point() - o.to_vec()).dot(up);
                        (lo, hi) = (f64::min(lo, z), f64::max(hi, z));
                    }
                }
            }
        }
    }
    (area / (4.0 * f64::from(panels * panels)), [lo, hi])
}

/// Row PF11841: a round opening whose rim is two half ellipses in tilted planes is filled
/// beside its rim, however slight the tilt. The fill covers the disc, so it has at least the
/// disc's area; the two flat halves have the greatest area a fill that sags between them can
/// need; and it stays between the rim's heights. The spokes at the two creases were held
/// smooth across them: the fill rose as a dome, of area 1886 for 255 on a radius of 9 with
/// both halves 1 high, and reported nothing.
#[test]
fn a_round_rim_creased_out_of_its_opening_is_filled_beside_it() {
    let r = 12.0;
    let o = Point3::new(40.0, -25.0, 60.0);
    let f = askew();
    let disc = core::f64::consts::PI * r * r;
    for rise in [
        [0.002, 0.002],
        [0.15, 0.15],
        [2.0, 2.0],
        [7.0, 7.0],
        [4.0, 1.5],
        [3.0, 0.0],
        [3.0, -1.0],
        [-2.5, -2.5],
    ] {
        let sides = halves(o, f, r, rise);
        let mut st = plain(&sides);
        let m = fill(&sides, &mut st, &[]).unwrap();
        assert_eq!(m.faces.layout, IsoLayout::Ring);
        sides_on(&m);
        let (area, [lo, hi]) = area_and_heights(&m, o, f[2]);
        let flat = 0.5
            * disc
            * rise
                .iter()
                .map(|x| scx_num::fmath::hypot(x / r, 1.0))
                .sum::<f64>();
        eprintln!("rise {rise:?}: area {area} in {disc}..{flat}, heights {lo}..{hi}");
        assert!(
            area >= disc - 1e-3 && area <= flat + 1e-3,
            "{rise:?}: {area}"
        );
        let (least, most) = (rise[0].min(rise[1]).min(0.0), rise[0].max(rise[1]).max(0.0));
        assert!(
            lo >= least - 1e-3 && hi <= most + 1e-3,
            "{rise:?}: {lo}..{hi}"
        );
    }
}

/// Two half rims of radius 10 that climb at 0.01 from their chord, each one rational spline of `n`
/// equal arcs with a full knot between them, a side of the loop on every arc; and where the ring's
/// sides start.
fn many_arcs(n: usize) -> (Vec<PatchSide>, [usize; 4]) {
    let step = core::f64::consts::PI / n as f64;
    let mut sides = Vec::new();
    for half in 0..2 {
        let mut knots = vec![0.0; 3];
        for i in 1..n {
            knots.extend([i as f64; 2]);
        }
        knots.extend([n as f64; 3]);
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for i in 0..=2 * n {
            let a = core::f64::consts::PI * f64::from(half) + 0.5 * step * i as f64;
            let w = if i % 2 == 0 {
                1.0
            } else {
                scx_num::fmath::cos(0.5 * step)
            };
            let (x, y) = (
                10.0 * scx_num::fmath::cos(a) / w,
                10.0 * scx_num::fmath::sin(a) / w,
            );
            points.push([x, y, 20.0 + 0.01 * y.abs()]);
            weights.push(w);
        }
        // Both halves end on the same two points.
        let ends = [[10.0, 0.0, 20.0], [-10.0, 0.0, 20.0]];
        points[0] = ends[half as usize];
        points[2 * n] = ends[1 - half as usize];
        let knots = KnotVector::new(2, knots).unwrap();
        let c = NurbsCurve::new(knots, points, Some(weights)).unwrap();
        let c = Curve::Nurbs(std::sync::Arc::new(c));
        sides.extend((0..n).map(|i| {
            let on = Extent1d::new(i as f64, i as f64 + 1.0).unwrap();
            PatchSide::new(c.clone(), on)
        }));
    }
    (sides, [0, n / 2, n, 3 * n / 2])
}

/// The sides of a rim in many pieces are paid for, and the stop asked, before they are read: no
/// reading on no grant, one where the first sets the stop, and as much to pay again for every
/// further piece of the same spline, however long it is.
#[test]
fn a_rim_in_many_pieces_is_paid_before_it_is_read() {
    let mut least = Vec::new();
    for n in [16, 64, 256] {
        let (sides, ring) = many_arcs(n);
        let spec = IsoSpec {
            tol: TOL,
            angle_tol: ANGLE,
            corner_turn: 1f64.to_radians(),
            points: &[],
            crown: 0.0,
            arcs: ArcForm::Exact,
            ring: Some(ring),
        };
        // How many readings are made on `grant`, the stop set at the first where `stopped`.
        let run = |grant: u64, stopped: bool| {
            let (stop, mut read) = (Stop::new(), 0);
            let mut of = plain(&sides);
            let mut st = |k: usize, ts: &[f64]| {
                read += 1;
                if stopped {
                    stop.set();
                }
                of(k, ts)
            };
            let made =
                PlainCx::metered(&mut Budget::new(grant), &Document::default(), &stop, |cx| {
                    iso_fill(&sides, &mut st, &spec, cx)
                });
            (made.map(|m| m.faces.layout), read)
        };
        let (made, read) = run(0, false);
        assert!(
            matches!(made, Err(PatchError::Exhausted(_))),
            "{n}: {made:?}"
        );
        assert_eq!(read, 0, "{n}");
        let (made, read) = run(u64::MAX, true);
        assert_eq!((made, read), (Err(PatchError::Stopped), 1), "{n}");
        // The least grant that reads at all, and what each further unit reads.
        let (mut none, mut some) = (0, 1 << 30);
        while some - none > 1 {
            let mid = none + (some - none) / 2;
            if run(mid, false).1 == 0 {
                none = mid;
            } else {
                some = mid;
            }
        }
        for more in 0..8 {
            let (made, read) = run(some + more, false);
            assert!(matches!(made, Err(PatchError::Exhausted(_))), "{n}");
            assert_eq!(read as u64, 1 + more, "{n}");
        }
        least.push(some);
    }
    for w in least.windows(2) {
        assert!(w[1] <= 4 * w[0], "{least:?}");
    }
}

/// A stop set at any reading of the rim of such a ring ends its fill as a stop.
#[test]
fn a_stop_in_the_middle_of_a_creased_ring_is_heard() {
    let sides = halves(Point3::new(40.0, -25.0, 60.0), askew(), 12.0, [0.15, 0.15]);
    let spec = IsoSpec {
        tol: TOL,
        angle_tol: ANGLE,
        corner_turn: 1f64.to_radians(),
        points: &[],
        crown: 0.0,
        arcs: ArcForm::Exact,
        ring: None,
    };
    // The fill with the stop set at the reading `at`, and how many readings it made.
    let run = |at: usize| {
        let (stop, mut read) = (Stop::new(), 0);
        let mut of = plain(&sides);
        let mut st = |k: usize, ts: &[f64]| {
            read += 1;
            if read == at {
                stop.set();
            }
            of(k, ts)
        };
        let made = PlainCx::metered(
            &mut Budget::unlimited(),
            &Document::default(),
            &stop,
            |cx| iso_fill(&sides, &mut st, &spec, cx),
        );
        (made.map(|m| m.faces.layout), read)
    };
    let (made, all) = run(usize::MAX);
    assert_eq!(made.unwrap(), IsoLayout::Ring);
    assert!(all >= sides.len(), "{all}");
    for at in 1..=all {
        let (made, read) = run(at);
        assert_eq!(made.unwrap_err(), PatchError::Stopped, "{at} of {all}");
        assert!(read <= all);
    }
}

/// The same opening split off the middle of its halves, and mirrored, is filled alike (review
/// 1388R: rising by 4e-6 it took 8 spans one way and 1 the other, by which of two unequal
/// sides was read first). The level rim and a clear crease stand on either side.
#[test]
fn a_mirrored_rim_is_filled_alike() {
    let pi = core::f64::consts::PI;
    for split in [1.0, 0.4] {
        for h in [0.0, 4e-6, 5e-6, 7e-6, 1.1e-5, 2.5e-5, 0.1] {
            let [one, other] = [split, pi - split].map(|t| {
                let mut sides = Vec::new();
                for s in [1.0, -1.0] {
                    let (a, b) = (Vec3::new(9.0 * s, 0.0, 0.0), Vec3::new(0.0, 9.0 * s, h));
                    let frame = Frame::new(Point3::ORIGIN, a.cross(b), b).unwrap();
                    let (big, small) = (Length::from_mm(b.length()), Length::from_mm(9.0));
                    let curve = if h == 0.0 {
                        Curve::Circle(Circle::new(frame, small, Sense::Forward).unwrap())
                    } else {
                        Curve::Ellipse(Ellipse::new(frame, big, small, Sense::Forward).unwrap())
                    };
                    for (from, to) in [(0.0, t), (t, pi)] {
                        let on = Extent1d::new(from - FRAC_PI_2, to - FRAC_PI_2).unwrap();
                        sides.push(PatchSide::new(curve.clone(), on));
                    }
                }
                let mut st = plain(&sides);
                let m = fill(&sides, &mut st, &[]).unwrap();
                assert_eq!(m.faces.layout, IsoLayout::Ring);
                let up = Vec3::new(0.0, 0.0, 1.0);
                (m.faces.spans, area_and_heights(&m, Point3::ORIGIN, up).0)
            });
            eprintln!("split at {split}, rising by {h}: {one:?} and {other:?}");
            assert_eq!(one.0, other.0, "split at {split}, rising by {h}");
            // Not the same to the last digit: a spoke's rows are weighed by the side read
            // first, and the areas are read across the sides' own knots, to about 1e-3.
            assert!(
                (one.1 - other.1).abs() < 3e-3,
                "{split} {h}: {one:?} {other:?}"
            );
            if h == 0.0 {
                assert_eq!(one.0, [1, 1]);
            } else if h == 0.1 {
                assert_eq!(one.0, [8, 8]);
            }
        }
    }
}

/// A crown over a rim that creases out of its opening: the fill is read against its rim
/// before the crown is put on it, so the crown's own height is not taken for straying.
#[test]
fn a_crown_over_a_creased_rim_is_not_refused_as_straying() {
    let (r, o, f) = (12.0, Point3::new(40.0, -25.0, 60.0), askew());
    let sides = halves(o, f, r, [2.0, 2.0]);
    let past = |crown: f64| {
        let mut st = plain(&sides);
        let m = crowned(&sides, &mut st, &[], crown).unwrap();
        sides_on(&m);
        let (_, [lo, hi]) = area_and_heights(&m, o, f[2]);
        (hi - 2.0).max(-lo)
    };
    assert!(past(0.0) < 1e-3);
    let high = past(0.1);
    eprintln!("crown 0.1: {high} past the rim");
    assert!(high > 0.5, "{high}");
}

/// Row PF11841: a lens of two arcs tilted about the line through its corners, each corner
/// turning partly in the opening and partly out of it. Filled as above: at least its plan's
/// area, at most its two flat halves', between its heights. A lens turning 170 degrees at its
/// corners and tilted by 5 bulged 3.4 above a rim 0.7 high.
#[test]
fn a_tilted_lens_is_filled_between_its_arcs() {
    let c = 10.0;
    for (half, tilt) in [(35f64, 25f64), (55.0, 12.0), (75.0, 8.0), (85.0, 5.0)] {
        let (half, tilt) = (half.to_radians(), tilt.to_radians());
        let (sin, cos) = (scx_num::fmath::sin(half), scx_num::fmath::cos(half));
        let r = c / sin;
        let mut sides = Vec::new();
        for way in [1.0, -1.0] {
            let x = Vec3::new(way, 0.0, 0.0);
            let y = Vec3::new(
                0.0,
                way * scx_num::fmath::cos(tilt),
                scx_num::fmath::sin(tilt),
            );
            let frame = Frame::new(Point3::ORIGIN + y * (-r * cos), x.cross(y), x).unwrap();
            let circle = Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
            for (a, b) in [(FRAC_PI_2 - half, FRAC_PI_2), (FRAC_PI_2, FRAC_PI_2 + half)] {
                sides.push(PatchSide::new(
                    Curve::Circle(circle),
                    Extent1d::new(a, b).unwrap(),
                ));
            }
        }
        let mut st = plain(&sides);
        let m = fill(&sides, &mut st, &[]).unwrap();
        assert_eq!(m.faces.layout, IsoLayout::Ring);
        // Read here on the arcs: the fill's own bound of these sides is up to 0.24, for sides
        // that lie on them to 1e-14.
        for (side, face) in sides.iter().zip(&m.faces.faces) {
            let s = m.body.face(*face).unwrap().surface();
            let Curve::Circle(c) = &side.curve else {
                panic!("an arc")
            };
            for i in 0..=16 {
                let d = s.point(scx_num::vector2d::Point2::new(f64::from(i) / 16.0, 0.0))
                    - c.frame().origin();
                let off = (d.length() - r)
                    .abs()
                    .max(d.dot(c.frame().z().as_vec()).abs());
                assert!(off <= 1e-9, "{half} {tilt}: {off}");
            }
        }
        let up = Vec3::new(0.0, 0.0, 1.0);
        let (area, [lo, hi]) = area_and_heights(&m, Point3::ORIGIN, up);
        let flat = 2.0 * r * r * (half - sin * cos);
        let plan = flat * scx_num::fmath::cos(tilt);
        let top = r * (1.0 - cos) * scx_num::fmath::sin(tilt);
        eprintln!("lens {half} {tilt}: area {area} in {plan}..{flat}, {lo}..{hi} of {top}");
        assert!(
            area >= plan - 1e-3 && area <= flat + 1e-3,
            "{half} {tilt}: {area}"
        );
        assert!(lo >= -1e-3 && hi <= top + 1e-3, "{half} {tilt}: {lo}..{hi}");
    }
}

/// Row PF11841, G1 to the wall of a tube: a rim that waves by less than a corner's turn is
/// capped about as high as the level one (a half rising by 0.05 of 9 doubled the cap's
/// height); one with a corner is refused by name.
#[test]
fn a_tubes_wavy_end_is_capped_as_its_level_one_or_refused_by_name() {
    let r = 12.0;
    let f = askew();
    let o = Point3::new(-15.0, 30.0, 5.0);
    let cap = |rise: [f64; 2]| {
        let sides = halves(o, f, r, rise);
        let mut st = |k: usize, ts: &[f64]| -> Result<Vec<MatchedStation>, PatchError> {
            let mut at = plain(&sides)(k, ts)?;
            for s in &mut at {
                let d = s.point - o;
                let out = (d - f[2] * d.dot(f[2])).normalized().unwrap().as_vec();
                s.across = Some(MatchedAcross {
                    leave: f[2],
                    normal: out,
                    bend: None,
                    jet: None,
                });
            }
            Ok(at)
        };
        fill(&sides, &mut st, &[])
    };
    let height = |rise| area_and_heights(&cap(rise).unwrap(), o, f[2]).1[1];
    let level = height([0.0, 0.0]);
    for rise in [[0.05, 0.05], [0.12, 0.0], [-0.05, -0.05], [0.6, -0.6]] {
        let h = height(rise);
        eprintln!("rise {rise:?}: {h} for the level {level}");
        assert!(
            (h - level).abs() <= 0.1 * level,
            "{rise:?}: {h} for {level}"
        );
    }
    for rise in [[0.4, 0.4], [3.0, 3.0], [3.0, 0.0], [-0.7, -0.7]] {
        let e = cap(rise).unwrap_err();
        assert!(
            matches!(
                e,
                PatchError::Unsupported(PatchUnsupported::IsoRimCorner { .. })
            ),
            "{rise:?}: {e:?}"
        );
    }
}

/// Two walls that meet at a corner of the rim leave a cap no tangent plane there, so nothing
/// holds the ring's spoke at its foot: a prism on a half circle of 10 and two arcs of 20 is
/// capped level (refused before) and on rims a little and clearly out of level by nearly the
/// same cap, higher than the round one of its half circle's radius (4.77). Held smooth, the
/// spoke at such a corner made the cap bulge to 7.1 or left it short of its walls.
#[test]
fn a_rim_with_a_corner_between_walls_is_capped_level_and_out_of_level() {
    use core::f64::consts::PI;
    let up = Vec3::new(0.0, 0.0, 1.0);
    let cap = |rise: f64| {
        // Each arc tilted about the corner's far side of the plan, y = 10, so that the corner
        // drops by `rise`: the prism cut by a sloping plane, its walls upright.
        let lift = |p: Point3| (p.y - 10.0) * rise / (10.0 + 10.0 * 3f64.sqrt());
        let slope = Vec3::new(0.0, 1.0, rise / (10.0 + 10.0 * 3f64.sqrt()));
        let arc = |x: f64, r: f64, from: f64, to: f64| {
            let c = Point3::new(x, 0.0, 0.0);
            let c = Point3::new(x, 0.0, lift(c));
            let (big, small) = (slope * r, Vec3::new(r, 0.0, 0.0));
            // The angle from x, turned to the frame's first axis along the slope.
            let on = Extent1d::new(from - FRAC_PI_2, to - FRAC_PI_2).unwrap();
            let frame = Frame::new(c, small.cross(big), big).unwrap();
            let curve = if rise == 0.0 {
                Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
            } else {
                let (big, small) = (Length::from_mm(big.length()), Length::from_mm(r));
                Curve::Ellipse(Ellipse::new(frame, big, small, Sense::Forward).unwrap())
            };
            PatchSide::new(curve, on)
        };
        let sides = [
            arc(0.0, 10.0, 0.0, FRAC_PI_2),
            arc(0.0, 10.0, FRAC_PI_2, PI),
            arc(10.0, 20.0, PI, 4.0 * PI / 3.0),
            arc(-10.0, 20.0, 5.0 * PI / 3.0, 2.0 * PI),
        ];
        let centre = [0.0, 0.0, 10.0, -10.0];
        let mut st = |k: usize, ts: &[f64]| -> Result<Vec<MatchedStation>, PatchError> {
            let mut at = plain(&sides)(k, ts)?;
            for s in &mut at {
                let out = Vec3::new(s.point.x - centre[k], s.point.y, 0.0);
                s.across = Some(MatchedAcross {
                    leave: up,
                    normal: out.normalized().unwrap().as_vec(),
                    bend: None,
                    jet: None,
                });
            }
            Ok(at)
        };
        let m = fill(&sides, &mut st, &[]).unwrap();
        assert_eq!(m.faces.layout, IsoLayout::Ring);
        let (area, [lo, hi]) = area_and_heights(&m, Point3::ORIGIN, up);
        eprintln!("corner lower by {rise}: area {area}, {lo}..{hi}");
        assert!(lo >= -rise - 1e-3, "{rise}: {lo}");
        (area, hi)
    };
    let (area, high) = cap(0.0);
    assert!(high > 4.77 && high < 5.5, "{high}");
    for (rise, within) in [(1e-3, 1e-3), (0.1, 0.01), (2.0, 0.05)] {
        let (a, h) = cap(rise);
        assert!((a - area).abs() <= within * area, "{rise}: {a} for {area}");
        assert!(h <= high + within * high, "{rise}: {h} for {high}");
    }
}

/// A hole across a ridge, each half's face one of its two planes: the fill lies in the two
/// planes but for the ridge, which it rounds, so its area is between the plan's and theirs. The
/// two planes clash at the rim's ends of the ridge, where no foot can be smooth to both; it was
/// refused while the spoke there was held.
#[test]
fn a_hole_across_a_ridge_is_filled_in_its_two_planes() {
    let (r, o, f) = (12.0, Point3::new(40.0, -25.0, 60.0), askew());
    let disc = core::f64::consts::PI * r * r;
    for rise in [0.1, 2.0, -2.0] {
        let sides = halves(o, f, r, [rise, rise]);
        let mut st = |k: usize, ts: &[f64]| -> Result<Vec<MatchedStation>, PatchError> {
            let y = f[1] * if k < 2 { r } else { -r } + f[2] * rise;
            let normal = f[0].cross(y).normalized().unwrap().as_vec();
            let mut at = plain(&sides)(k, ts)?;
            for (s, t) in at.iter_mut().zip(ts) {
                let on = &sides[k].interval;
                let u = on.min() + (on.max() - on.min()) * t;
                let along = sides[k].curve.jet::<1>(u, Approach::Above).d[0];
                let leave = normal.cross(along).normalized().unwrap().as_vec();
                // Into the opening: towards its middle.
                let leave = if leave.dot(o - s.point) < 0.0 {
                    -leave
                } else {
                    leave
                };
                s.across = Some(MatchedAcross {
                    leave,
                    normal,
                    bend: None,
                    jet: None,
                });
            }
            Ok(at)
        };
        let m = fill(&sides, &mut st, &[]).unwrap();
        let (area, [lo, hi]) = area_and_heights(&m, o, f[2]);
        let flat = disc * scx_num::fmath::hypot(rise / r, 1.0);
        eprintln!("ridge {rise}: area {area} in {disc}..{flat}, heights {lo}..{hi}");
        assert!(area >= disc - 1e-3 && area <= flat + 1e-3, "{rise}: {area}");
        let (least, most) = (rise.min(0.0), rise.max(0.0));
        assert!(
            lo >= least - 1e-3 && hi <= most + 1e-3,
            "{rise}: {lo}..{hi}"
        );
    }
}

/// The join at a spoke's foot, by hand from `da + beta db = alpha l`: straight on, a corner in
/// the opening, and two sides that dip out of every plane the spoke lies in. The same whichever
/// side comes first, and the kink the same at any length of the three.
#[test]
fn a_spoke_foot_joins_smoothly_or_keeps_a_kink() {
    let v = |x: f64, y: f64, z: f64| Vec3::new(x, y, z);
    let angle = 1.0_f64.to_radians();
    for (da, db, l, beta, alpha, kink) in [
        (
            v(0.0, 4.0, 0.0),
            v(0.0, -2.0, 0.0),
            v(-5.0, 0.0, 0.0),
            2.0,
            0.0,
            false,
        ),
        (
            v(3.0, 1.0, 0.0),
            v(3.0, -1.0, 0.0),
            v(-5.0, 0.0, 0.0),
            1.0,
            -1.2,
            false,
        ),
        (
            v(0.0, 1.0, -0.1),
            v(0.0, -1.0, -0.1),
            v(-5.0, 0.0, 0.25),
            1.0,
            0.0,
            true,
        ),
    ] {
        let foot = spoke_foot(da, db, l, angle);
        assert!((foot.beta - beta).abs() < 1e-12, "{foot:?}");
        assert!((foot.alpha - alpha).abs() < 1e-12, "{foot:?}");
        assert_eq!(foot.kink, kink, "{foot:?}");
        assert_eq!(spoke_foot(db, da, l, angle).kink, kink);
        for (a, b, c) in [(1e-3, 1.0, 1.0), (1.0, 1e3, 1.0), (1e4, 1e4, 1e-4)] {
            assert_eq!(
                spoke_foot(da * a, db * b, l * c, angle).kink,
                kink,
                "{a} {b} {c}"
            );
        }
    }
}

/// The angle a kink is told from is the sides' off the plane through the spoke: two that dip by
/// a little less run on, by a little more make a kink, long or short.
#[test]
fn a_spoke_foot_keeps_a_kink_from_the_angle_asked() {
    let l = Vec3::new(-5.0, 0.0, 0.0);
    for degrees in [0.1_f64, 1.0, 20.0] {
        let angle = degrees.to_radians();
        for (share, kink) in [(0.999, false), (1.001, true)] {
            let dip = -scx_num::fmath::tan(angle * share);
            for (p, q) in [(1.0, 1.0), (1e3, 1e-3)] {
                let (da, db) = (Vec3::new(0.0, 1.0, dip) * p, Vec3::new(0.0, -1.0, dip) * q);
                assert_eq!(
                    spoke_foot(da, db, l, angle).kink,
                    kink,
                    "{degrees} {share} {p}"
                );
            }
        }
    }
}

/// A direction of no length has no plane to leave: no kink, and the numbers the text gives.
#[test]
fn a_spoke_foot_of_no_length_has_no_kink() {
    let (da, db) = (Vec3::new(0.0, 4.0, -1.0), Vec3::new(0.0, -2.0, -0.5));
    let (l, none) = (Vec3::new(-5.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.0));
    for (da, db, l, beta) in [
        (none, db, l, 0.0),
        (da, none, l, 1.0),
        (da, db, none, 2.0),
        (none, none, l, 1.0),
        (none, none, none, 1.0),
    ] {
        let foot = spoke_foot(da, db, l, 1.0_f64.to_radians());
        assert_eq!((foot.beta, foot.alpha, foot.kink), (beta, 0.0, false));
    }
}
