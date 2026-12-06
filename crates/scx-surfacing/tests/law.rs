// Written for solidcorex. Apache-2.0.
//! Truth tests for [`scx_surfacing::law::law_extend`] (KC-23): the law extension of a sheet's
//! boundary edges, ported from the pin's SolidCraft kernel `surface_extend.rs` tests
//! (`a_law_extension_at_zero_is_the_natural_one`, `a_law_extension_on_a_plane_at_30_degrees`,
//! `a_law_extension_off_a_cylinder`, `law_extensions_refused`), and of
//! [`scx_surfacing::law::law_up_to`] (`a_law_extension_up_to_a_face`,
//! `a_law_extension_up_to_sketch_curves`, `a_law_extension_up_to_a_target_short_of_a_fold_or_far_out`,
//! `a_law_extension_up_to_a_target_short_of_its_corners_meeting`). Every expected
//! value is a closed form (a rectangle's area, a cylinder's or a cone frustum's lateral area).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::f64::consts::{FRAC_PI_4, PI};

use scx_boolean::Tool;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Region, Segment};
use scx_surface::Plane;
use scx_surface::Surface;
use scx_surfacing::law::{LawError, LawRefusal, law_extend, law_up_to, law_up_to_body};
use scx_surfacing::ruled::{StripError, StripRefusal};
use scx_testkit::bodies::made::block;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-9)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let settings = Settings::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edge whose curve's middle is nearest `q`.
fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    b.edges()
        .filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let m = curve.point(0.5 * (interval.min() + interval.max()));
            Some((m.distance(q), e.id()))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// The box of a body's vertices.
fn vertex_box(b: &Brep) -> (Point3, Point3) {
    let mut lo = p(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = p(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for vx in b.vertices() {
        let q = vx.point();
        lo = p(lo.x.min(q.x), lo.y.min(q.y), lo.z.min(q.z));
        hi = p(hi.x.max(q.x), hi.y.max(q.y), hi.z.max(q.z));
    }
    (lo, hi)
}

fn polygon(pts: &[(f64, f64)]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::Line {
                start: Point2::new(a.0, a.1),
                end: Point2::new(b.0, b.1),
            }
        })
        .collect()
}

/// The pin's `square()`: the sheet 0..10 x 0..10 in z = 0, its normal +z.
fn square() -> Brep {
    let d = Document::default();
    let r = Region::new(
        polygon(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]),
        Vec::new(),
        d.resolution(),
    )
    .unwrap();
    with_cx(|cx| scx_make::sheet(&[r], &Frame::WORLD, cx))
        .unwrap()
        .body
}

/// The pin's `cylinder_strip(pi/2)`: the quarter cylinder of radius 10 about z, from the x
/// axis to the y axis, heights 0..20 (area 100 pi).
fn quarter_cylinder() -> Brep {
    let d = Document::default();
    let arc = Segment::Arc {
        centre: Point2::new(0.0, 0.0),
        start: Point2::new(10.0, 0.0),
        end: Point2::new(0.0, 10.0),
        sense: Sense::Forward,
    };
    let profile = Polycurve::new(vec![arc], d.resolution()).unwrap();
    with_cx(|cx| {
        scx_make::extrude_sheet(
            &profile,
            &Frame::WORLD,
            scx_make::Span::new(mm(0.0), mm(20.0)),
            cx,
        )
    })
    .unwrap()
    .body
}

fn law(b: &Brep, edges: &[EdgeId], deg: f64, d: f64) -> Result<Brep, LawError> {
    with_cx(|cx| law_extend(b, edges, deg.to_radians(), d, cx)).map(|done| done.body)
}

/// Law at 0 degrees off the square's edge x = 10, 5 long: the natural extension's 15 x 10
/// (area 150, box 0..15 x 0..10 in z = 0), as the square and a 10 x 5 strip sewn along the
/// edge (two faces, 4 + 4 - 1 edges). At 30 degrees the strip leaves tilted 30 degrees toward
/// the square's normal (+z), its far edge at x = 10 + 5 cos 30, z = 5 sin 30 = 2.5, its area
/// still 10 x 5; at -30 degrees it tilts down to z = -2.5 (the pin's
/// `a_law_extension_at_zero_is_the_natural_one` and `a_law_extension_on_a_plane_at_30_degrees`).
#[test]
fn a_law_extension_off_a_plane() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let flat = law(&s, &e, 0.0, 5.0).unwrap();
    assert!(rel(area_of(&flat), 150.0) < 1e-9, "{}", area_of(&flat));
    assert_eq!((flat.faces().len(), flat.edges().len()), (2, 7));
    let (lo, hi) = vertex_box(&flat);
    assert!((lo - p(0.0, 0.0, 0.0)).length() < 1e-9 && (hi - p(15.0, 10.0, 0.0)).length() < 1e-9);
    assert_eq!(flat.edges().filter(|e| e.fins().len() == 2).count(), 1);
    for (deg, z) in [(30.0, 2.5), (-30.0, -2.5)] {
        let out = law(&s, &e, deg, 5.0).unwrap();
        assert!(rel(area_of(&out), 150.0) < 1e-9, "{deg}: {}", area_of(&out));
        let (lo, hi) = vertex_box(&out);
        let x = 10.0 + 5.0 * fmath::cos(30f64.to_radians());
        assert!(
            (hi.x - x).abs() < 1e-9 && (hi.y - 10.0).abs() < 1e-9,
            "{deg}: {hi:?}"
        );
        let far = if z > 0.0 { hi.z } else { lo.z };
        assert!((far - z).abs() < 1e-9, "{deg}: {lo:?} {hi:?}");
        assert_eq!(out.faces().len(), 2);
    }
}

/// The quarter cylinder (radius 10, heights 0..20, 100 pi), its top arc extended 5: at 0
/// degrees the cylinder continued, 10 pi/2 25 = 125 pi, up to z = 25 (the strip a piece of the same
/// cylinder, `Surface::Cylinder` about z, where the pin builds its ruled NURBS form);
/// at 30 degrees (toward the outward normal) a quarter of the cone frustum from radius 10 to
/// 12.5 with slant 5, pi/4 (10 + 12.5) 5 more, up to z = 20 + 5 cos 30. The straight side
/// x = 10 extended 5 at 0 degrees: a 20 x 5 plane, 100 pi + 100, down to y = -5 (the pin's
/// `a_law_extension_off_a_cylinder`; scx measures the exact areas, the pin meshes to 1e-3).
#[test]
fn a_law_extension_off_a_cylinder() {
    let c = quarter_cylinder();
    let top = [edge_at(
        &c,
        p(
            10.0 * fmath::cos(FRAC_PI_4),
            10.0 * fmath::sin(FRAC_PI_4),
            20.0,
        ),
    )];
    let up = law(&c, &top, 0.0, 5.0).unwrap();
    assert!(rel(area_of(&up), 125.0 * PI) < 1e-9, "{}", area_of(&up));
    assert!((vertex_box(&up).1.z - 25.0).abs() < 1e-9);
    assert_eq!(up.faces().len(), 2);
    for f in up.faces() {
        let Surface::Cylinder(cyl) = &f.record().surface else {
            panic!("a cylinder: {:?}", f.record().surface)
        };
        let (o, z) = (cyl.frame().origin(), Vec3::from(cyl.frame().z()));
        assert!((cyl.radius().mm() - 10.0).abs() < 1e-9);
        assert!(
            o.x.abs() < 1e-9
                && o.y.abs() < 1e-9
                && z.cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-12
        );
    }
    let cone = law(&c, &top, 30.0, 5.0).unwrap();
    let want = 100.0 * PI + FRAC_PI_4 * 22.5 * 5.0;
    assert!(
        rel(area_of(&cone), want) < 1e-9,
        "{} vs {want}",
        area_of(&cone)
    );
    let (_, hi) = vertex_box(&cone);
    assert!(
        (hi.z - (20.0 + 5.0 * fmath::cos(30f64.to_radians()))).abs() < 1e-9,
        "{hi:?}"
    );
    assert!(
        (hi.x - 12.5).abs() < 1e-9 && (hi.y - 12.5).abs() < 1e-9,
        "{hi:?}"
    );
    assert!(
        cone.faces()
            .any(|f| matches!(f.record().surface, Surface::Cone(_))),
        "the strip a cone"
    );
    let side = [edge_at(&c, p(10.0, 0.0, 10.0))];
    let flat = law(&c, &side, 0.0, 5.0).unwrap();
    assert!(
        rel(area_of(&flat), 100.0 * PI + 100.0) < 1e-9,
        "{}",
        area_of(&flat)
    );
    assert!((vertex_box(&flat).0.y + 5.0).abs() < 1e-9);
}

/// The pin's `law_extensions_refused` by a distance: angles at or past a right angle, or not
/// finite, are refused (89 degrees is taken); the cylinder's top leaning in 60 degrees folds
/// 15 long but not 5; a solid's edge lies between two faces; a hole's edge is not extended.
#[test]
fn law_extensions_refused() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    for deg in [90.0, -90.0, 120.0, f64::NAN, f64::INFINITY] {
        assert!(
            matches!(
                law(&s, &e, deg, 5.0),
                Err(LawError::Refused(LawRefusal::Angle(_)))
            ),
            "{deg}"
        );
    }
    for d in [0.0, -1.0, f64::NAN, f64::INFINITY, 1e9] {
        assert!(
            matches!(
                law(&s, &e, 0.0, d),
                Err(LawError::Refused(LawRefusal::Distance(_)))
            ),
            "{d}"
        );
    }
    assert!(law(&s, &e, 89.0, 5.0).is_ok());
    assert_eq!(
        law(&s, &[], 0.0, 5.0).unwrap_err(),
        LawError::Refused(LawRefusal::NoEdges)
    );
    let c = quarter_cylinder();
    let top = [edge_at(
        &c,
        p(
            10.0 * fmath::cos(FRAC_PI_4),
            10.0 * fmath::sin(FRAC_PI_4),
            20.0,
        ),
    )];
    assert_eq!(
        law(&c, &top, -60.0, 15.0).unwrap_err(),
        LawError::Strip(StripError::Refused(StripRefusal::Folds { strip: 0 }))
    );
    assert!(law(&c, &top, -60.0, 5.0).is_ok());
    let solid = block(&Frame::WORLD, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body;
    let edge = edge_at(&solid, p(10.0, 5.0, 10.0));
    assert_eq!(
        law(&solid, &[edge], 0.0, 1.0).unwrap_err(),
        LawError::Refused(LawRefusal::NotBoundary(edge))
    );
    let d = Document::default();
    let holed = Region::new(
        polygon(&[(0.0, 0.0), (20.0, 0.0), (20.0, 20.0), (0.0, 20.0)]),
        vec![polygon(&[
            (7.0, 7.0),
            (7.0, 13.0),
            (13.0, 13.0),
            (13.0, 7.0),
        ])],
        d.resolution(),
    )
    .unwrap();
    let holed = with_cx(|cx| scx_make::sheet(&[holed], &Frame::WORLD, cx))
        .unwrap()
        .body;
    let hole = edge_at(&holed, p(13.0, 10.0, 0.0));
    assert_eq!(
        law(&holed, &[hole], 0.0, 1.0).unwrap_err(),
        LawError::Refused(LawRefusal::HoleEdge(hole))
    );
}

/// The plane through `o` with normal `n`.
fn plane(o: Point3, n: Vec3) -> Surface {
    let hint = if n.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    Surface::Plane(Plane::new(Frame::new(o, n, hint).unwrap()))
}

fn up_to(b: &Brep, edges: &[EdgeId], deg: f64, tool: Tool<'_>) -> Result<Brep, LawError> {
    with_cx(|cx| law_up_to(b, edges, deg.to_radians(), tool, cx)).map(|done| done.body)
}

fn up_to_plane(b: &Brep, edges: &[EdgeId], deg: f64, o: Point3, n: Vec3) -> Result<Brep, LawError> {
    let s = plane(o, n);
    up_to(b, edges, deg, Tool::Surface(&s))
}

/// The pin's `a_law_extension_up_to_a_face`: the square's edge x = 10 up to the plane x = 17
/// at 0 degrees, 100 + 10 x 7 = 170; up to z = 2 at 30 degrees, rulings 4 long, 140, reaching
/// x = 10 + 4 cos 30; up to the face x = 13 of a box (its surface, the plane x = 13), 130;
/// the slanted plane x - 3z = 5 crosses the square too (along x = 5) but only the strip is
/// cut: at 30 degrees it meets it t = 5 / (1.5 - cos 30) out, 100 + 10 t, the square whole.
#[test]
fn a_law_extension_up_to_a_face() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let x = Vec3::new(1.0, 0.0, 0.0);
    let out = up_to_plane(&s, &e, 0.0, p(17.0, 0.0, 0.0), x).unwrap();
    assert!(rel(area_of(&out), 170.0) < 1e-9, "{}", area_of(&out));
    assert!((vertex_box(&out).1.x - 17.0).abs() < 1e-9);
    assert_eq!((out.faces().len(), out.edges().len()), (2, 7));
    let out = up_to_plane(&s, &e, 30.0, p(0.0, 0.0, 2.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    assert!(rel(area_of(&out), 140.0) < 1e-9, "{}", area_of(&out));
    let (_, hi) = vertex_box(&out);
    let reach = 10.0 + 4.0 * fmath::cos(30f64.to_radians());
    assert!(
        (hi.z - 2.0).abs() < 1e-9 && (hi.x - reach).abs() < 1e-9,
        "{hi:?}"
    );
    let wall = block(
        &Frame::new(p(13.0, -5.0, -5.0), Vec3::new(0.0, 0.0, 1.0), x).unwrap(),
        [mm(7.0), mm(20.0), mm(10.0)],
        &Document::default(),
    )
    .unwrap()
    .body;
    let face = wall
        .faces()
        .find(|f| matches!(&f.record().surface, Surface::Plane(pl) if (pl.frame().origin().x - 13.0).abs() < 1e-12 && pl.frame().z().x.abs() > 0.5))
        .unwrap();
    let out = up_to(&s, &e, 0.0, Tool::Surface(&face.record().surface)).unwrap();
    assert!(rel(area_of(&out), 130.0) < 1e-9, "{}", area_of(&out));
    let out = up_to_plane(&s, &e, 30.0, p(5.0, 0.0, 0.0), Vec3::new(1.0, 0.0, -3.0)).unwrap();
    let t = 5.0 / (1.5 - fmath::cos(30f64.to_radians()));
    assert!(
        rel(area_of(&out), 100.0 + 10.0 * t) < 1e-9,
        "{} vs {}",
        area_of(&out),
        100.0 + 10.0 * t
    );
    assert!(vertex_box(&out).0.x.abs() < 1e-9);
}

/// The pin's `a_law_extension_up_to_sketch_curves`: a sketch line at x = 17 on the square's
/// plane, cutting along the sketch's normal, is the sheet x = 17 it sweeps (built here, y -5..15,
/// z -20..20). At 0 degrees the strip runs to x = 17, 170; at 30 degrees it meets the sheet
/// 7 / cos 30 out along its rulings, 100 + 10 x 7 / cos 30, the square whole.
#[test]
fn a_law_extension_up_to_sketch_curves() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let d = Document::default();
    let r = Region::new(
        polygon(&[(-5.0, -20.0), (15.0, -20.0), (15.0, 20.0), (-5.0, 20.0)]),
        Vec::new(),
        d.resolution(),
    )
    .unwrap();
    // The frame's x is world y and its y world z: the sheet lies in x = 17.
    let at = Frame::new(
        p(17.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let swept = with_cx(|cx| scx_make::sheet(&[r], &at, cx)).unwrap().body;
    let facing = swept.faces().next().unwrap().id();
    let tool = Tool::Sheet {
        sheet: &swept,
        facing,
    };
    let out = up_to(&s, &e, 0.0, tool).unwrap();
    assert!(rel(area_of(&out), 170.0) < 1e-9, "{}", area_of(&out));
    let out = up_to(&s, &e, 30.0, tool).unwrap();
    let want = 100.0 + 10.0 * 7.0 / fmath::cos(30f64.to_radians());
    assert!(
        rel(area_of(&out), want) < 1e-9,
        "{} vs {want}",
        area_of(&out)
    );
    assert_eq!(out.faces().len(), 2);
    assert!(vertex_box(&out).0.x.abs() < 1e-9);
    // Sketch curves over only half the edge (y -5..5) leave part of the strip they never
    // meet: refused as a miss.
    let r = Region::new(
        polygon(&[(-5.0, -20.0), (5.0, -20.0), (5.0, 20.0), (-5.0, 20.0)]),
        Vec::new(),
        d.resolution(),
    )
    .unwrap();
    let half = with_cx(|cx| scx_make::sheet(&[r], &at, cx)).unwrap().body;
    let facing = half.faces().next().unwrap().id();
    assert_eq!(
        up_to(
            &s,
            &e,
            0.0,
            Tool::Sheet {
                sheet: &half,
                facing
            }
        )
        .unwrap_err(),
        LawError::Refused(LawRefusal::Missed)
    );
}

/// The pin's `a_law_extension_up_to_a_target_short_of_a_fold_or_far_out`: the quarter
/// cylinder's top arc leaning 60 degrees in folds 10 / sin 60 = 11.547 out (its rulings meet on
/// the axis); up to z = 22 the rulings are 2 / cos 60 = 4 long, a quarter of the cone frustum
/// from radius 10 to 10 - 4 sin 60 with slant 4, pi/4 (20 - 2 sqrt 3) 4 more: pi (120 - 2 sqrt 3)
/// (scx's exact area; the pin meshes to 1e-3). Up to z = 26 (rulings 12 long, past the fold)
/// it is refused as a fold. The square at 0 degrees up to x = 500 (far out, short of the long
/// strip's 50 sizes): 10 x 500 = 5000.
#[test]
fn a_law_extension_up_to_a_target_short_of_a_fold_or_far_out() {
    let c = quarter_cylinder();
    let top = [edge_at(
        &c,
        p(
            10.0 * fmath::cos(FRAC_PI_4),
            10.0 * fmath::sin(FRAC_PI_4),
            20.0,
        ),
    )];
    let z = Vec3::new(0.0, 0.0, 1.0);
    let out = up_to_plane(&c, &top, -60.0, p(0.0, 0.0, 22.0), z).unwrap();
    let want = PI * (120.0 - 2.0 * 3f64.sqrt());
    assert!(
        rel(area_of(&out), want) < 1e-9,
        "{} vs {want}",
        area_of(&out)
    );
    assert!(
        (vertex_box(&out).1.z - 22.0).abs() < 1e-9,
        "{:?}",
        vertex_box(&out)
    );
    assert_eq!(
        up_to_plane(&c, &top, -60.0, p(0.0, 0.0, 26.0), z).unwrap_err(),
        LawError::Refused(LawRefusal::FoldsBefore)
    );
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let out = up_to_plane(&s, &e, 0.0, p(500.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    assert!(rel(area_of(&out), 5000.0) < 1e-9, "{}", area_of(&out));
    assert!((vertex_box(&out).1.x - 500.0).abs() < 1e-9);
}

/// The pin's `a_law_extension_up_to_a_target_short_of_its_corners_meeting`: the square with
/// the notch [2, 10] x (4, 6) cut out, its three notch edges extended at 30 degrees into the
/// notch. A strip 1.5 long has its corners cut the short strip (on x = 2) away. Up to the
/// plane z = 0.5 the rulings are 1 long, short of that, so the long strip is shortened as a
/// folding one is and the target is reached: each strip loses c = cos 30 / 2 per mitred
/// corner, 84 + (8 + 2 + 8) - 4c = 102 - 2 cos 30. Up to z = 0.7 (rulings 1.4 long, past the
/// corners meeting) it is refused as a fold.
#[test]
fn a_law_extension_up_to_a_target_short_of_its_corners_meeting() {
    let d = Document::default();
    let r = Region::new(
        polygon(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 4.0),
            (2.0, 4.0),
            (2.0, 6.0),
            (10.0, 6.0),
            (10.0, 10.0),
            (0.0, 10.0),
        ]),
        Vec::new(),
        d.resolution(),
    )
    .unwrap();
    let notched = with_cx(|cx| scx_make::sheet(&[r], &Frame::WORLD, cx))
        .unwrap()
        .body;
    let e = [p(6.0, 4.0, 0.0), p(2.0, 5.0, 0.0), p(6.0, 6.0, 0.0)].map(|q| edge_at(&notched, q));
    assert!(matches!(
        law(&notched, &e, 30.0, 1.5),
        Err(LawError::Strip(StripError::Refused(
            StripRefusal::CutAway { .. }
        )))
    ));
    let z = Vec3::new(0.0, 0.0, 1.0);
    let out = up_to_plane(&notched, &e, 30.0, p(0.0, 0.0, 0.5), z).unwrap();
    let want = 102.0 - 2.0 * fmath::cos(30f64.to_radians());
    assert!(
        rel(area_of(&out), want) < 1e-9,
        "{} vs {want}",
        area_of(&out)
    );
    assert!((vertex_box(&out).1.z - 0.5).abs() < 1e-9);
    assert_eq!(
        up_to_plane(&notched, &e, 30.0, p(0.0, 0.0, 0.7), z).unwrap_err(),
        LawError::Refused(LawRefusal::FoldsBefore)
    );
}

/// The pin's `law_extensions_refused` up to a target: a plane behind the edge, and one level
/// with the strip (never crossing it), are missed; a bad angle and no edges are refused before
/// any strip is built.
#[test]
fn law_extensions_up_to_refused() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let x = Vec3::new(1.0, 0.0, 0.0);
    assert_eq!(
        up_to_plane(&s, &e, 0.0, p(-5.0, 0.0, 0.0), x).unwrap_err(),
        LawError::Refused(LawRefusal::Missed)
    );
    assert_eq!(
        up_to_plane(&s, &e, 0.0, p(0.0, 0.0, 3.0), Vec3::new(0.0, 0.0, 1.0)).unwrap_err(),
        LawError::Refused(LawRefusal::Missed)
    );
    assert!(matches!(
        up_to_plane(&s, &e, 90.0, p(17.0, 0.0, 0.0), x),
        Err(LawError::Refused(LawRefusal::Angle(_)))
    ));
    assert_eq!(
        up_to_plane(&s, &[], 0.0, p(17.0, 0.0, 0.0), x).unwrap_err(),
        LawError::Refused(LawRefusal::NoEdges)
    );
}

/// Whether `b` records the pin's retry (`Owed::PinRetry`) on some entity.
fn retried(b: &Brep) -> bool {
    let kind = scx_brep::op::WarningKind::Sampled {
        owed: scx_num::cert::Owed::PinRetry,
    };
    scx_brep::op::sampled_warnings(b)
        .iter()
        .any(|w| w.kind == kind)
}

/// The pin's length search (RD62) is recorded on the result only where it ran more than one
/// strip: the plane x = 17 cuts the first, 500 mm strip (no retry); up to z = 0.5 the notch's
/// long strip has its corners cut a strip away and shorter ones are built (the retry).
#[test]
fn a_law_extension_up_to_records_the_pins_length_search() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let out = up_to_plane(&s, &e, 0.0, p(17.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    assert!(!retried(&out));
    let d = Document::default();
    let r = Region::new(
        polygon(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 4.0),
            (2.0, 4.0),
            (2.0, 6.0),
            (10.0, 6.0),
            (10.0, 10.0),
            (0.0, 10.0),
        ]),
        Vec::new(),
        d.resolution(),
    )
    .unwrap();
    let notched = with_cx(|cx| scx_make::sheet(&[r], &Frame::WORLD, cx))
        .unwrap()
        .body;
    let e = [p(6.0, 4.0, 0.0), p(2.0, 5.0, 0.0), p(6.0, 6.0, 0.0)].map(|q| edge_at(&notched, q));
    let out = up_to_plane(
        &notched,
        &e,
        30.0,
        p(0.0, 0.0, 0.5),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    assert!(retried(&out));
}

fn up_to_body(b: &Brep, edges: &[EdgeId], deg: f64, target: &Brep) -> Result<Brep, LawError> {
    with_cx(|cx| law_up_to_body(b, edges, deg.to_radians(), target, cx)).map(|done| done.body)
}

/// A box from `lo` of sizes `size`.
fn cuboid(lo: Point3, size: [f64; 3]) -> Brep {
    let f = Frame::new(lo, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    block(&f, size.map(mm), &Document::default()).unwrap().body
}

/// Whether `b` records `owed` on some entity.
fn owes(b: &Brep, owed: scx_num::cert::Owed) -> bool {
    let kind = scx_brep::op::WarningKind::Sampled { owed };
    scx_brep::op::sampled_warnings(b)
        .iter()
        .any(|w| w.kind == kind)
}

/// The pin's `a_law_extension_up_to_a_whole_body`: a box from x = 13 to 20 over the edge's
/// whole length, z -5 to 5. At 0 degrees the strip stops on the face x = 13, 130; at 30
/// degrees it rises 3 tan 30 by then, still on that face, 100 + 30 / cos 30. The square stays
/// whole. A box over only half the edge leaves part of the strip that never meets it: missed.
/// From the pin's `law_extensions_refused`: a box from x = 20, 100 + 10 x 10. The strip off
/// one straight edge of a plane runs one way, so the stop proves its sides and owes nothing.
#[test]
fn a_law_extension_up_to_a_whole_body() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let wall = cuboid(p(13.0, -5.0, -5.0), [7.0, 20.0, 10.0]);
    let out = up_to_body(&s, &e, 0.0, &wall).unwrap();
    assert!(rel(area_of(&out), 130.0) < 1e-9, "{}", area_of(&out));
    assert!(!owes(&out, scx_num::cert::Owed::ExtensionSide));
    let out = up_to_body(&s, &e, 30.0, &wall).unwrap();
    let want = 100.0 + 30.0 / fmath::cos(30f64.to_radians());
    assert!(
        rel(area_of(&out), want) < 1e-9,
        "{} vs {want}",
        area_of(&out)
    );
    assert_eq!(out.faces().len(), 2);
    assert!(vertex_box(&out).0.x.abs() < 1e-9);
    let half = cuboid(p(13.0, -5.0, -5.0), [7.0, 10.0, 10.0]);
    assert_eq!(
        up_to_body(&s, &e, 0.0, &half).unwrap_err(),
        LawError::Refused(LawRefusal::Missed)
    );
    let far = cuboid(p(20.0, -5.0, -5.0), [10.0, 20.0, 10.0]);
    let out = up_to_body(&s, &e, 0.0, &far).unwrap();
    assert!(rel(area_of(&out), 200.0) < 1e-9, "{}", area_of(&out));
}

/// A turning strip up to a body: the quarter cylinder's top arc continued at 0 degrees (the
/// cylinder up) stops under a slab from z = 23 covering the whole arc: 100 pi + 5 pi x 3 =
/// 115 pi. The strip runs off a curved edge, so the stop takes the pin's sampled side test
/// and the result owes it (`ExtensionSide`). A slab from z = 23 reaching only x <= 5 leaves
/// part of the strip that never meets it: missed.
#[test]
fn a_turning_law_extension_up_to_a_whole_body() {
    let c = quarter_cylinder();
    let top = [edge_at(
        &c,
        p(
            10.0 * fmath::cos(FRAC_PI_4),
            10.0 * fmath::sin(FRAC_PI_4),
            20.0,
        ),
    )];
    let slab = cuboid(p(-1.0, -1.0, 23.0), [15.0, 15.0, 7.0]);
    let out = up_to_body(&c, &top, 0.0, &slab).unwrap();
    assert!(rel(area_of(&out), 115.0 * PI) < 1e-9, "{}", area_of(&out));
    assert!((vertex_box(&out).1.z - 23.0).abs() < 1e-9);
    assert!(owes(&out, scx_num::cert::Owed::ExtensionSide));
    let part = cuboid(p(-1.0, -1.0, 23.0), [6.0, 15.0, 7.0]);
    assert_eq!(
        up_to_body(&c, &top, 0.0, &part).unwrap_err(),
        LawError::Refused(LawRefusal::Missed)
    );
}

/// `b` with edge `e`'s line written as its degree-1 NURBS form over the same interval, as
/// recorded and imported bodies carry straight edges.
fn with_nurbs_line(b: &Brep, e: EdgeId) -> Brep {
    let mut d = b.edit();
    let edge = d.edge_mut(e).unwrap();
    let EdgeShape::Curve { curve, interval } = &edge.shape else {
        panic!("edge {e:?} has no curve");
    };
    let form = curve.nurbs_form(*interval).unwrap();
    edge.shape = EdgeShape::Curve {
        curve: scx_curve::Curve::Nurbs(form.curve),
        interval: *interval,
    };
    d.finish(&Document::default()).unwrap().0
}

/// The square's edge x = 10 as a degree-1 NURBS curve continues as the line edge does: the
/// strip stops on the box face x = 13 (130 at 0 degrees, 100 + 30 / cos 30 at 30 degrees). The
/// edge is proved straight from its control points, so the strip runs one way and the stop
/// proves its sides: nothing owes `ExtensionSide`.
#[test]
fn a_law_extension_off_a_straight_nurbs_edge_up_to_a_body_is_proved() {
    let s = square();
    let e = edge_at(&s, p(10.0, 5.0, 0.0));
    let s = with_nurbs_line(&s, e);
    let e = edge_at(&s, p(10.0, 5.0, 0.0));
    assert!(matches!(
        s.edge(e).unwrap().shape(),
        EdgeShape::Curve {
            curve: scx_curve::Curve::Nurbs(_),
            ..
        }
    ));
    let wall = cuboid(p(13.0, -5.0, -5.0), [7.0, 20.0, 10.0]);
    let out = up_to_body(&s, &[e], 0.0, &wall).unwrap();
    assert!(rel(area_of(&out), 130.0) < 1e-9, "{}", area_of(&out));
    assert!(!owes(&out, scx_num::cert::Owed::ExtensionSide));
    let out = up_to_body(&s, &[e], 30.0, &wall).unwrap();
    let want = 100.0 + 30.0 / fmath::cos(30f64.to_radians());
    assert!(
        rel(area_of(&out), want) < 1e-9,
        "{} vs {want}",
        area_of(&out)
    );
    assert!(!owes(&out, scx_num::cert::Owed::ExtensionSide));
}

/// A body `a` united with `b`.
fn united(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// A turning strip that runs on past a body's side: the quarter cylinder's top arc continued
/// up meets a slab from z = 30 over the whole arc, but also a bar through the strip at
/// z 22..24 (y 6..8, hung from the slab by a post outside the cylinder). The strip around the
/// bar's hole is kept, so above the hole it leads away from the cylinder across the cut: the
/// pin's sampled side test refuses it (`PartialShadow`), and the law extension says so.
#[test]
fn a_turning_law_extension_past_a_bodys_side_is_refused() {
    let c = quarter_cylinder();
    let top = [edge_at(
        &c,
        p(
            10.0 * fmath::cos(FRAC_PI_4),
            10.0 * fmath::sin(FRAC_PI_4),
            20.0,
        ),
    )];
    let slab = cuboid(p(-1.0, -1.0, 30.0), [15.0, 15.0, 5.0]);
    let post = cuboid(p(11.0, 6.0, 22.0), [1.0, 2.0, 9.0]);
    let bar = cuboid(p(0.0, 6.0, 22.0), [12.0, 2.0, 2.0]);
    let hook = united(&united(&slab, &post), &bar);
    let err = up_to_body(&c, &top, 0.0, &hook).unwrap_err();
    assert!(
        matches!(
            &err,
            LawError::Stop(scx_boolean::stop::StopError {
                cause: scx_boolean::stop::StopCause::PartialShadow(_),
                ..
            })
        ),
        "{err:?}"
    );
}
