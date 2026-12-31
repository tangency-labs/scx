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

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use scx_boolean::{BooleanError, BooleanRefusal, Tool, TrimRefusal};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_local::{Continuation, ExtendRefusal, LocalError, LocalRefusal, Measure, extend_sheet};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::error::ErrorKind;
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
    for deg in [90.01, -90.01, 120.0, f64::NAN, f64::INFINITY] {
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
/// it is refused as a fold. Up to a whole slab z 22 to 22.2 over the whole arc (x, y -1 to 12,
/// SolidCraft's case at 22d4cd3e4c): its underside stops it, the same area. The square at 0
/// degrees up to x = 500 (far out, short of the long strip's 50 sizes): 10 x 500 = 5000. (The
/// slabs over only part of the arc, #31077: [`a_law_extension_up_to_part_of_a_slab_short_of_a_fold`].)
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
    let whole = cuboid(p(-1.0, -1.0, 22.0), [13.0, 13.0, 0.2]);
    let out = up_to_body(&c, &top, -60.0, &whole).unwrap();
    assert!(
        rel(area_of(&out), want) < 1e-9,
        "whole slab: {} vs {want}",
        area_of(&out)
    );
    assert!(
        (vertex_box(&out).1.z - 22.0).abs() < 1e-9,
        "whole slab: {:?}",
        vertex_box(&out)
    );
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let out = up_to_plane(&s, &e, 0.0, p(500.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    assert!(rel(area_of(&out), 5000.0) < 1e-9, "{}", area_of(&out));
    assert!((vertex_box(&out).1.x - 500.0).abs() < 1e-9);
}

/// SolidCraft's `a_law_extension_up_to_a_target_short_of_a_fold_or_far_out` at 22d4cd3e4c
/// (`surface_extend.rs`, #31077), its slabs over part of the arc: the quarter cylinder's top
/// arc leaning 60 degrees in, up to a slab z 22 to 22.2 over x -1 to 3 only. The long strip
/// folds and each shorter one misses the slab in part; the underside's plane, extended, stops
/// the rest at a strip built short of the fold: the same area as up to the plane z = 22,
/// pi (120 - 2 sqrt 3). A slab z 26 to 26.2 over x -1 to 3 lies past the fold: refused as one.
///
/// The strip cut is the longest one the slab missed in part (the pin's choice), built so near
/// the fold that its far arc (radius 10 - L sin 60) is under the resolution and collapses: its
/// cone may move by up to the resolution's zone there. The area is held to that: the zone times
/// the kept strip's boundary, its two arcs (pi/2) (10 + 10 - 2 sqrt 3) and two rulings 4 long
/// (probed 12-19: 1.4e-6 off; the same strip trimmed at lengths short of the collapse is exact
/// to 1e-15). The pin gives 366.108322245, max z 22 (probed 12-19, pin #31350).
#[test]
fn a_law_extension_up_to_part_of_a_slab_short_of_a_fold() {
    let c = quarter_cylinder();
    let top = [edge_at(
        &c,
        p(
            10.0 * fmath::cos(FRAC_PI_4),
            10.0 * fmath::sin(FRAC_PI_4),
            20.0,
        ),
    )];
    let want = PI * (120.0 - 2.0 * 3f64.sqrt());
    let part = cuboid(p(-1.0, -1.0, 22.0), [4.0, 13.0, 0.2]);
    let out = up_to_body(&c, &top, -60.0, &part).unwrap();
    let zone = out.resolution().zone().mm();
    let rim = FRAC_PI_2 * (20.0 - 2.0 * 3f64.sqrt()) + 8.0;
    assert!(
        (area_of(&out) - want).abs() <= zone * rim,
        "{} vs {want}, within {}",
        area_of(&out),
        zone * rim
    );
    assert_eq!(out.faces().len(), 2);
    assert!(
        (vertex_box(&out).1.z - 22.0).abs() < 1e-9,
        "{:?}",
        vertex_box(&out)
    );
    let past = cuboid(p(-1.0, -1.0, 26.0), [4.0, 13.0, 0.2]);
    assert_eq!(
        up_to_body(&c, &top, -60.0, &past).unwrap_err(),
        LawError::Refused(LawRefusal::FoldsBefore)
    );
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
        up_to_plane(&s, &e, 120.0, p(17.0, 0.0, 0.0), x),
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
        owed: Owed::PinRetry,
    };
    scx_brep::op::sampled_warnings(b)
        .iter()
        .any(|w| w.kind == kind)
}

/// The pin's length search (RD62) is recorded on the result only where it ran more than one
/// strip: the plane x = 17 cuts the first, 8.75 mm strip (no retry); up to z = 0.5 the notch's
/// first strip, 1.41 mm (a tenth of its diagonal), is past 1 / cos 30 = 1.155, where its corners
/// cut the 2 mm strip away, and shorter ones are built (the retry).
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
fn owes(b: &Brep, owed: Owed) -> bool {
    let kind = scx_brep::op::WarningKind::Sampled { owed };
    scx_brep::op::sampled_warnings(b)
        .iter()
        .any(|w| w.kind == kind)
}

/// The pin's `a_law_extension_up_to_a_whole_body`: a box from x = 13 to 20 over the edge's
/// whole length, z -5 to 5. At 0 degrees the strip stops on the face x = 13, 130; at 30
/// degrees it rises 3 tan 30 by then, still on that face, 100 + 30 / cos 30. The square stays
/// whole. A box beside the strip (y 15 to 25) is met nowhere: missed (SolidCraft's case at
/// 22d4cd3e4c; a box over only half the edge is [`a_law_extension_up_to_half_a_body`]).
/// From the pin's `law_extensions_refused`: a box from x = 20, 100 + 10 x 10. The strip off
/// one straight edge of a plane runs one way, so the stop proves its sides and owes nothing.
#[test]
fn a_law_extension_up_to_a_whole_body() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let wall = cuboid(p(13.0, -5.0, -5.0), [7.0, 20.0, 10.0]);
    let out = up_to_body(&s, &e, 0.0, &wall).unwrap();
    assert!(rel(area_of(&out), 130.0) < 1e-9, "{}", area_of(&out));
    assert!(!owes(&out, Owed::ExtensionSide));
    let out = up_to_body(&s, &e, 30.0, &wall).unwrap();
    let want = 100.0 + 30.0 / fmath::cos(30f64.to_radians());
    assert!(
        rel(area_of(&out), want) < 1e-9,
        "{} vs {want}",
        area_of(&out)
    );
    assert_eq!(out.faces().len(), 2);
    assert!(vertex_box(&out).0.x.abs() < 1e-9);
    let aside = cuboid(p(13.0, 15.0, -5.0), [7.0, 10.0, 10.0]);
    assert_eq!(
        up_to_body(&s, &e, 0.0, &aside).unwrap_err(),
        LawError::Refused(LawRefusal::Missed)
    );
    let far = cuboid(p(20.0, -5.0, -5.0), [10.0, 20.0, 10.0]);
    let out = up_to_body(&s, &e, 0.0, &far).unwrap();
    assert!(rel(area_of(&out), 200.0) < 1e-9, "{}", area_of(&out));
}

/// SolidCraft's `a_law_extension_up_to_a_whole_body` at 22d4cd3e4c (`surface_extend.rs`,
/// #31077): a box from x = 13 to 20 over only half the edge (y -5 to 5). The plane of the face
/// it meets first, x = 13, extended, stops the rest of the strip too: 100 + 10 x 3 = 130, two
/// faces.
#[test]
fn a_law_extension_up_to_half_a_body() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let half = cuboid(p(13.0, -5.0, -5.0), [7.0, 10.0, 10.0]);
    let out = up_to_body(&s, &e, 0.0, &half).unwrap();
    assert!(rel(area_of(&out), 130.0) < 1e-9, "{}", area_of(&out));
    assert_eq!(out.faces().len(), 2);
    assert!((vertex_box(&out).1.x - 13.0).abs() < 1e-9);
    // At 30 degrees the strip rises 3 tan 30 by x = 13: 100 + 30 / cos 30 (pin 134.641016151).
    let out = up_to_body(&s, &e, 30.0, &half).unwrap();
    let want = 100.0 + 30.0 / fmath::cos(30f64.to_radians());
    assert!(
        rel(area_of(&out), want) < 1e-9,
        "{} vs {want}",
        area_of(&out)
    );
    assert!((vertex_box(&out).1.x - 13.0).abs() < 1e-9);
    assert!((vertex_box(&out).1.z - 3.0 * fmath::tan(30f64.to_radians())).abs() < 1e-9);
    // A cube far smaller than the edge (y 2 to 3, z -1 to 1): its face x = 13, extended, stops
    // the whole strip, 130 (pin 130, two faces).
    let small = cuboid(p(13.0, 2.0, -1.0), [1.0, 1.0, 2.0]);
    let out = up_to_body(&s, &e, 0.0, &small).unwrap();
    assert!(rel(area_of(&out), 130.0) < 1e-9, "small: {}", area_of(&out));
    assert_eq!(out.faces().len(), 2);
}

/// A turning strip up to a body: the quarter cylinder's top arc continued at 0 degrees (the
/// cylinder up) stops under a slab from z = 23 covering the whole arc: 100 pi + 5 pi x 3 =
/// 115 pi. The strip runs off a curved edge, so the stop takes the pin's sampled side test
/// and the result owes it (`ExtensionSide`). A slab from z = 23 reaching only x <= 5 leaves
/// part of the strip that never meets it: its underside's plane z = 23, extended, stops the
/// rest (pin #31350, probed 12-19: 361.283155163 = 115 pi, max z 23), the same.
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
    assert!(owes(&out, Owed::ExtensionSide));
    let part = cuboid(p(-1.0, -1.0, 23.0), [6.0, 15.0, 7.0]);
    let out = up_to_body(&c, &top, 0.0, &part).unwrap();
    assert!(
        rel(area_of(&out), 115.0 * PI) < 1e-9,
        "part: {}",
        area_of(&out)
    );
    assert!(
        (vertex_box(&out).1.z - 23.0).abs() < 1e-9,
        "part: {:?}",
        vertex_box(&out)
    );
    assert_eq!(out.faces().len(), 2);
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
    assert!(!owes(&out, Owed::ExtensionSide));
    let out = up_to_body(&s, &[e], 30.0, &wall).unwrap();
    let want = 100.0 + 30.0 / fmath::cos(30f64.to_radians());
    assert!(
        rel(area_of(&out), want) < 1e-9,
        "{} vs {want}",
        area_of(&out)
    );
    assert!(!owes(&out, Owed::ExtensionSide));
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

/// A flat sheet of straight sides in the plane through `o` square to `n`, x along `x`.
fn flat(o: Point3, n: Vec3, x: Vec3, pts: &[(f64, f64)]) -> Brep {
    let region = Region::new(polygon(pts), Vec::new(), Document::default().resolution()).unwrap();
    with_cx(|cx| scx_make::sheet(&[region], &Frame::new(o, n, x).unwrap(), cx))
        .unwrap()
        .body
}

/// A 40 by 20 sheet runs another 10 to an upright sheet. The line at x = 50 is
/// either its bottom edge or the join of two faces (#2702). Both the straight
/// reach cut back from x = 60 and the sewn law strip must end on that line.
#[test]
fn an_extension_stops_at_a_sheets_free_edge_or_join() {
    use scx_boolean::stop::{Reach, Start, Stop as Stopped, stop_at_bodies};
    use scx_check::{Class, Scope, check};
    use scx_local::extend_sheet_to_cut;
    use scx_stitch::{Want, stitch};

    let x = Vec3::new(1.0, 0.0, 0.0);
    let y = Vec3::new(0.0, 1.0, 0.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let rect = |a, b, c, d| [(a, c), (b, c), (b, d), (a, d)];
    let s = flat(Point3::ORIGIN, z, x, &rect(0.0, 40.0, 0.0, 20.0));
    let end = [edge_at(&s, p(40.0, 10.0, 0.0))];
    let long = with_cx(|cx| {
        extend_sheet_to_cut(
            &s,
            &end,
            mm(20.0),
            Continuation::Natural,
            Measure::AtMiddle,
            cx,
        )
    })
    .unwrap()
    .body;
    let start = Start {
        edges: &[edge_at(&long, p(0.0, 10.0, 0.0))],
        along: x,
    };
    let cut = |tool: &Brep| {
        with_cx(|cx| stop_at_bodies(&long, start, Reach::Extension { original: &s }, &[tool], cx))
            .unwrap()
    };
    let wall = |lo, hi| flat(p(50.0, 0.0, 0.0), x, y, &rect(-5.0, 25.0, lo, hi));
    let free = wall(0.0, 15.0);
    let joined = with_cx(|cx| stitch(&[&free, &wall(-15.0, 0.0)], Want::Sheets, cx))
        .unwrap()
        .done
        .body;
    assert_eq!(joined.edges().filter(|e| e.fins().len() == 2).count(), 1);
    for tool in [&free, &joined] {
        let Stopped::Stopped(done) = cut(tool) else {
            panic!("the extension missed the edge")
        };
        for out in [done.body, up_to_body(&s, &end, 0.0, tool).unwrap()] {
            let found = with_cx(|cx| check(&out, cx, Scope::Full)).unwrap();
            assert!(
                found.is_clean() && found.class == Class::Sheet,
                "{:?}",
                found.list
            );
            assert!(rel(area_of(&out), 50.0 * 20.0) < 1e-9, "{}", area_of(&out));
            let (lo, hi) = vertex_box(&out);
            assert!(lo.distance(Point3::ORIGIN) < 1e-9 && hi.distance(p(50.0, 20.0, 0.0)) < 1e-9);
        }
    }

    // The plane still meets the reach, but its bounded sheet starts 20 nm above it.
    let past = wall(2e-5, 15.0);
    assert!(matches!(cut(&past), Stopped::Clear { .. }));
    assert_eq!(
        up_to_body(&s, &end, 0.0, &past).unwrap_err(),
        LawError::Refused(LawRefusal::Missed)
    );

    // A rim covering just part of its width doesn't part the reach.
    let part = flat(p(50.0, 0.0, 0.0), x, y, &rect(5.0, 15.0, 0.0, 15.0));
    assert!(matches!(cut(&part), Stopped::Clear { .. }));
}

/// The same sheet run on, natural and as a law strip, up to sheets that meet its plane along
/// their edges in other ways. It ends at the first edge across its whole width; an edge that
/// doesn't part it leaves the answer to the wall behind it, which is met by a section.
#[test]
fn an_extension_ends_at_the_first_sheet_edge_across_it() {
    use scx_boolean::stop::{Reach, Start, Stop as Stopped, stop_at_bodies};
    use scx_check::{Class, Scope, check};
    use scx_local::extend_sheet_to_cut;
    use scx_stitch::{Want, stitch};

    let x = Vec3::new(1.0, 0.0, 0.0);
    let y = Vec3::new(0.0, 1.0, 0.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let rect = |a, b, c, d| [(a, c), (b, c), (b, d), (a, d)];
    let s = flat(Point3::ORIGIN, z, x, &rect(0.0, 40.0, 0.0, 20.0));
    let end = [edge_at(&s, p(40.0, 10.0, 0.0))];
    let long = with_cx(|cx| {
        let (by, how) = (mm(20.0), Continuation::Natural);
        extend_sheet_to_cut(&s, &end, by, how, Measure::AtMiddle, cx)
    })
    .unwrap()
    .body;
    let start = Start {
        edges: &[edge_at(&long, p(0.0, 10.0, 0.0))],
        along: x,
    };
    let ends = |name: &str, tool: &Brep, area: f64| {
        let reach = Reach::Extension { original: &s };
        let cut = with_cx(|cx| stop_at_bodies(&long, start, reach, &[tool], cx));
        let Ok(Stopped::Stopped(done)) = cut else {
            panic!("{name}: {cut:?}")
        };
        for out in [done.body, up_to_body(&s, &end, 0.0, tool).expect(name)] {
            let found = with_cx(|cx| check(&out, cx, Scope::Full)).unwrap();
            assert!(found.is_clean() && found.class == Class::Sheet, "{name}");
            assert!(rel(area_of(&out), area) < 1e-9, "{name}: {}", area_of(&out));
        }
    };
    let wall = |at: f64, lo, hi| flat(p(at, 0.0, 0.0), x, y, &rect(-5.0, 25.0, lo, hi));
    let floor = |a, b| flat(Point3::ORIGIN, z, x, &rect(a, b, -5.0, 25.0));
    let sewn = |a: &Brep, b: &Brep| {
        let done = with_cx(|cx| stitch(&[a, b], Want::Sheets, cx))
            .unwrap()
            .done;
        assert_eq!(done.body.edges().filter(|e| e.fins().len() == 2).count(), 1);
        done.body
    };

    // An angle: its upright stands at 50, its floor runs on behind that, or before it.
    ends(
        "floor behind",
        &sewn(&wall(50.0, 0.0, 15.0), &floor(50.0, 70.0)),
        1000.0,
    );
    ends(
        "floor before",
        &sewn(&wall(50.0, 0.0, 15.0), &floor(45.0, 50.0)),
        900.0,
    );
    ends("floor alone", &floor(45.0, 55.0), 900.0);

    // Edges that don't part the extension, and a wall it runs into at 55.
    let far = wall(55.0, -15.0, 15.0);
    let with_far = |near: &Brep| {
        let mut both = far.edit();
        both.append(near).unwrap();
        both.finish(&Document::default()).unwrap().0
    };
    let narrow = |at: f64, lo, hi| flat(p(at, 0.0, 0.0), x, y, &rect(lo, hi, 0.0, 9.0));
    ends(
        "part of the width",
        &with_far(&narrow(45.0, 5.0, 15.0)),
        1100.0,
    );
    ends(
        "on the sheet itself",
        &with_far(&narrow(20.0, -5.0, 25.0)),
        1100.0,
    );
    // Not joined to the wall, a sheet in the plane that ends exactly in it: its edge and the
    // wall's section are one line. The whole width ends the extension, a part of it doesn't.
    ends("ends in the wall", &with_far(&floor(45.0, 55.0)), 900.0);
    let part = flat(Point3::ORIGIN, z, x, &rect(45.0, 55.0, -5.0, 10.0));
    ends("part ends in the wall", &with_far(&part), 1100.0);
    let side = flat(
        p(0.0, 20.0, 0.0),
        y,
        Vec3::new(0.0, 0.0, 1.0),
        &rect(0.0, 9.0, 42.0, 52.0),
    );
    ends("along the side", &with_far(&side), 1100.0);
}

/// The solid `a` and the sheet `b` in one body, not united.
fn with_sheet(a: &Brep, b: &Brep) -> Brep {
    let mut d = a.edit();
    d.append(b).unwrap();
    d.finish(&Document::default()).unwrap().0
}

/// A sheet over part of a law strip, in front of the slab the whole strip stops on: refused as a
/// partial shadow, for the square's straight edge (the side proved along the rulings) and for the
/// quarter cylinder's arc (the side sampled). Standing along the rulings it stops nothing: the
/// strips run past it to the slab, the square to x = 17 (170) and the cylinder to z = 30
/// (5 pi 30).
#[test]
fn a_law_extension_through_a_sheet_over_part_of_it_is_refused() {
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let strip = |lo: f64, hi: f64| [(lo, -4.0), (hi, -4.0), (hi, 4.0), (lo, 4.0)];
    let refused = |r: Result<Brep, LawError>| {
        assert!(
            matches!(
                &r,
                Err(LawError::Stop(scx_boolean::stop::StopError {
                    cause: scx_boolean::stop::StopCause::PartialShadow(_),
                    ..
                }))
            ),
            "{r:?}"
        );
    };

    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let wall = cuboid(p(17.0, -5.0, -5.0), [7.0, 20.0, 10.0]);
    let y = Vec3::new(0.0, 1.0, 0.0);
    // Across the way at x = 13, over y 6 to 12; along it at y = 6, over x 12 to 15.
    let across = flat(p(13.0, 0.0, 0.0), x, y, &strip(6.0, 12.0));
    let on_way = flat(
        p(0.0, 6.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        x,
        &strip(12.0, 15.0),
    );
    refused(up_to_body(&s, &e, 0.0, &with_sheet(&wall, &across)));
    let out = up_to_body(&s, &e, 0.0, &with_sheet(&wall, &on_way)).unwrap();
    assert!(rel(area_of(&out), 170.0) < 1e-9, "{}", area_of(&out));

    let c = quarter_cylinder();
    let d = fmath::cos(FRAC_PI_4);
    let top = [edge_at(&c, p(10.0 * d, 10.0 * d, 20.0))];
    let slab = cuboid(p(-1.0, -1.0, 30.0), [15.0, 15.0, 7.0]);
    // Level at z = 25 over x past 5; upright through the axis at 45 degrees, z 22 to 28.
    let across = flat(
        p(0.0, 0.0, 25.0),
        z,
        x,
        &[(5.0, -1.0), (14.0, -1.0), (14.0, 14.0), (5.0, 14.0)],
    );
    let on_way = flat(
        p(0.0, 0.0, 25.0),
        Vec3::new(d, -d, 0.0),
        z,
        &[(-3.0, 6.0), (3.0, 6.0), (3.0, 14.0), (-3.0, 14.0)],
    );
    refused(up_to_body(&c, &top, 0.0, &with_sheet(&slab, &across)));
    let out = up_to_body(&c, &top, 0.0, &with_sheet(&slab, &on_way)).unwrap();
    assert!(rel(area_of(&out), 150.0 * PI) < 1e-9, "{}", area_of(&out));
}

/// A sheet that follows the rim of the original where it ends and in the middle, and leaves it by up
/// to 8e-4 between (10 + 0.05 t (1 - t) (t - 1/2)^2 over y = 3 to 7), stops that width of the
/// extension: refused. One that stands on the rim all along is on the original, which the extension
/// starts past: it runs on to the wall at x = 17 (170).
#[test]
fn a_sheet_that_leaves_the_rim_between_its_ends_is_not_on_the_original() {
    use scx_boolean::stop::{Reach, Start, Stop as Stopped, StopCause, stop_at_bodies};
    let s = square();
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let long = flat(
        Point3::ORIGIN,
        z,
        x,
        &[(0.0, 0.0), (50.0, 0.0), (50.0, 10.0), (0.0, 10.0)],
    );
    let start = [edge_at(&long, p(0.0, 5.0, 0.0))];
    let wall = cuboid(p(17.0, -5.0, -5.0), [7.0, 20.0, 10.0]);
    // The Bernstein coefficients of c t (1 - t) (t - 1/2)^2 in degree 4: 0, c/16, -c/12, c/16, 0
    // (from t/4 - 5t^2/4 + 2t^3 - t^4).
    let sheet = |c: f64| {
        let by = [0.0, c / 16.0, -c / 12.0, c / 16.0, 0.0];
        let q: Vec<Point2> = (0..5_u8)
            .zip(by)
            .map(|(i, d)| Point2::new(10.0 + d, 3.0 + f64::from(i)))
            .collect();
        let side = if c == 0.0 {
            Segment::line(q[0], q[4])
        } else {
            Segment::bezier(&q).unwrap()
        };
        let line = Polycurve::new(vec![side], Document::default().resolution()).unwrap();
        with_cx(|cx| {
            let span = scx_make::Span::new(mm(-4.0), mm(4.0));
            scx_make::extrude_sheet(&line, &Frame::WORLD, span, cx)
        })
        .unwrap()
        .body
    };
    let go = |b: &Brep| {
        with_cx(|cx| {
            let start = Start {
                edges: &start,
                along: x,
            };
            stop_at_bodies(
                &long,
                start,
                Reach::Extension { original: &s },
                &[b, &wall],
                cx,
            )
        })
    };
    let r = go(&sheet(0.05));
    assert!(
        matches!(&r, Err(e) if matches!(e.cause, StopCause::PartialShadow(_))),
        "{r:?}"
    );
    match go(&sheet(0.0)) {
        Ok(Stopped::Stopped(d)) => assert!(rel(area_of(&d.body), 170.0) < 1e-9),
        other => panic!("{other:?}"),
    }
}

/// The square carried on to x = 50 as a second face, up to a wall at x = 17 with a sheet in front
/// that spans 2^-14 across the way, in one piece or eight: refused whether the side is proved along
/// the rulings or read from the nearest points of the square.
#[test]
fn a_stop_of_a_sewn_extension_sees_a_sheet_in_pieces() {
    use scx_boolean::stop::{StopCause, stop_extension};
    let s = square();
    let x = Vec3::new(1.0, 0.0, 0.0);
    let long = law(&s, &[edge_at(&s, p(10.0, 5.0, 0.0))], 0.0, 40.0).unwrap();
    let seeds: Vec<_> = long
        .faces()
        .filter(|f| {
            f.loops()
                .flat_map(|l| l.uses().map(|u| u.start().point().x).collect::<Vec<_>>())
                .all(|x| x < 11.0)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(seeds.len(), 1);
    let far = [edge_at(&long, p(50.0, 5.0, 0.0))];
    let wall = cuboid(p(17.0, -5.0, -5.0), [7.0, 20.0, 10.0]);
    for n in [1_u32, 8] {
        let line: Vec<Point2> = (0..=n)
            .map(|i| {
                let t = f64::from(i) / f64::from(n);
                Point2::new(11.0 + 5.0 * t, 4.0 + t * fmath::powi(2.0, -14))
            })
            .collect();
        let line = line.windows(2).map(|w| Segment::line(w[0], w[1])).collect();
        let line = Polycurve::new(line, Document::default().resolution()).unwrap();
        let sheet = with_cx(|cx| {
            let span = scx_make::Span::new(mm(-4.0), mm(4.0));
            scx_make::extrude_sheet(&line, &Frame::WORLD, span, cx)
        })
        .unwrap()
        .body;
        let body = with_sheet(&wall, &sheet);
        for along in [Some(x), None] {
            let r = with_cx(|cx| stop_extension(&long, &s, &seeds, &far, along, &body, cx));
            assert!(
                matches!(&r, Err(e) if matches!(e.cause, StopCause::PartialShadow(_))),
                "{n} {along:?}: {r:?}"
            );
        }
    }
}

/// A curved wall's section by a plane that leans by 1e-6 or less is drawn as a ruling, which runs
/// across nothing: the 1.5e-4 or 6e-5 the sheet does stop is told by what the edge records of its
/// accuracy and by its ends. Refused in one piece or eight, on the quarter cylinder of radius
/// sqrt(2) 250 and on the same arc as a rational surface; upright the walls run on to the plane at
/// z = 1000 (PF10709).
#[test]
fn a_leaning_sheet_through_a_curved_wall_is_seen_past_its_ruling() {
    use scx_boolean::stop::{Reach, Start, Stop as Stopped, StopCause, stop_at_bodies};
    let at = Point2::new;
    let arc = Segment::Arc {
        centre: at(250.0, -250.0),
        start: at(0.0, 0.0),
        end: at(500.0, 0.0),
        sense: Sense::Reversed,
    };
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let rational = Segment::rational(at(0.0, 0.0), at(250.0, 250.0), at(500.0, 0.0), half);
    let along = Vec3::new(0.0, 0.0, 1.0);
    let drawn = |chain: Vec<Segment>, f: &Frame, lo: f64, hi: f64| {
        let c = Polycurve::new(chain, Document::default().resolution()).unwrap();
        with_cx(|cx| scx_make::extrude_sheet(&c, f, scx_make::Span::new(mm(lo), mm(hi)), cx))
            .unwrap()
            .body
    };
    // Drawn as x across and z up, through the walls in y.
    let side = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let top = drawn(
        vec![Segment::line(at(-25.0, 1000.0), at(525.0, 1000.0))],
        &side,
        -375.0,
        375.0,
    );
    for wall in [arc, rational.unwrap()] {
        let long = drawn(vec![wall], &Frame::WORLD, 0.0, 2500.0);
        let start = [edge_at(
            &long,
            p(250.0, 250.0 * core::f64::consts::SQRT_2 - 250.0, 0.0),
        )];
        let go = |width: f64, n: u32| {
            let line: Vec<Point2> = (0..=n)
                .map(|i| {
                    let t = f64::from(i) / f64::from(n);
                    at(250.0 + t * width, 650.0 + 150.0 * t)
                })
                .collect();
            let line = line.windows(2).map(|w| Segment::line(w[0], w[1])).collect();
            let near = drawn(line, &side, -375.0, 375.0);
            with_cx(|cx| {
                let start = Start {
                    edges: &start,
                    along,
                };
                stop_at_bodies(&long, start, Reach::Walls, &[&near, &top], cx)
            })
        };
        for n in [1, 8] {
            for width in [1.5e-4, 6e-5] {
                let r = go(width, n);
                assert!(
                    matches!(&r, Err(e) if matches!(e.cause, StopCause::PartialShadow(_))),
                    "{width} {n}: {r:?}"
                );
            }
            match go(0.0, n) {
                Ok(Stopped::Stopped(d)) => {
                    let right = 250.0 * core::f64::consts::SQRT_2 * FRAC_PI_2 * 1000.0;
                    assert!(rel(area_of(&d.body), right) < 1e-9);
                }
                other => panic!("{n}: {other:?}"),
            }
        }
    }
}

/// The law strip off the quarter cylinder's top arc at -60 degrees, `length` long, stopped by
/// `body` ([`scx_boolean::stop::stop_extension`]): seeded on the cylinder's face, its far edges
/// the strip's edges of one face use with neither end on the cylinder (z above 20).
fn stopped_strip(length: f64, body: &Brep) -> (Brep, scx_boolean::stop::Stop) {
    let c = quarter_cylinder();
    let top = [edge_at(
        &c,
        p(
            10.0 * fmath::cos(FRAC_PI_4),
            10.0 * fmath::sin(FRAC_PI_4),
            20.0,
        ),
    )];
    let long = law(&c, &top, -60.0, length).unwrap();
    let seeds: Vec<_> = long
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(seeds.len(), 1);
    let far: Vec<EdgeId> = long
        .edges()
        .filter(|e| {
            e.fins().len() == 1
                && e.ends()
                    .iter()
                    .all(|&v| long.vertex(v).unwrap().point().z > 20.0 + 1e-6)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(far.len(), 1);
    let stop =
        with_cx(|cx| scx_boolean::stop::stop_extension(&long, &c, &seeds, &far, None, body, cx))
            .unwrap();
    (long, stop)
}

/// SolidCraft's `a_law_extension_up_to_a_slab_over_part_of_the_arc` (PF5180): the length
/// search of a law extension up to a slab z 22 to 22.2 over x -1 to 3 bisects toward the fold
/// at 10 / sin 60 = 11.547 and builds its last strip 11.5469974 long, whose far arc has shrunk
/// to a radius of 10 - 11.5469974 sin 60 = 6.9e-6, under the resolution. The pin's stop reads
/// every strip of the search as never meeting the slab (the strip runs on past it at x > 3 to
/// its far end), so the search ends missed and the slab's underside, extended, stops the
/// strip. scx's stop says the same ([`Stop::Clear`](scx_boolean::stop::Stop::Clear)) at
/// that length and at a strip well short of the fold (6 long, far radius 4.8), never a partial
/// shadow. A slab over the whole arc stops both at its underside, z = 22.
#[test]
fn a_law_strip_just_short_of_its_fold_never_meets_a_slab_over_part_of_the_arc() {
    use scx_boolean::stop::Stop;
    let part = cuboid(p(-1.0, -1.0, 22.0), [4.0, 13.0, 0.2]);
    let whole = cuboid(p(-1.0, -1.0, 22.0), [13.0, 13.0, 0.2]);
    for length in [6.0, 11.546_997_399_455_748] {
        let (long, stop) = stopped_strip(length, &part);
        assert!(matches!(stop, Stop::Clear { .. }), "{length}: {stop:?}");
        let top = vertex_box(&long).1.z;
        assert!(
            (top - (20.0 + length / 2.0)).abs() < 1e-9,
            "{length}: {top}"
        );
        let (_, stop) = stopped_strip(length, &whole);
        let Stop::Stopped(cut) = stop else {
            panic!("{length}: {stop:?}")
        };
        let top = vertex_box(&cut.body).1.z;
        assert!((top - 22.0).abs() < 1e-9, "{length}: {top}");
    }
}

/// The comb of the two-stopping-face cases: the boxes x 13..20, y 0..3 and
/// `second`, bridged above the strip (z 4..7, x from `bridge_x` to 20, y 0..9), all z -5..5.
fn comb(second: Point3, bridge_x: f64) -> Brep {
    let a = cuboid(p(13.0, 0.0, -5.0), [7.0, 3.0, 10.0]);
    let b = cuboid(second, [20.0 - second.x, 3.0, 10.0]);
    let bridge = cuboid(p(bridge_x, 0.0, 4.0), [20.0 - bridge_x, 9.0, 3.0]);
    united(&united(&a, &b), &bridge)
}

/// Two faces of a body met first, a law extension past it: the square's edge x = 10 at 0
/// degrees meets the face x = 13 over y 0..3 and a second face over y 6..9; between them and
/// past y 9 it runs on under the bridge. With the second face in the same plane x = 13, the
/// first face's surface, extended, cuts the strip at x = 13 and the second's no longer
/// crosses it (a tool that cuts nothing is passed over where there are several): 100 + 10 x 3
/// = 130, two faces (pin 130, probed 12-19). With the second face set back at x = 16, the
/// plane x = 13 stops the strip short of it: the cut does not end where the strip meets that
/// face, refused [`LawRefusal::StopsOff`] at 0 and 30 degrees (the pin refuses both, its
/// `ends_on`, probed 12-19).
#[test]
fn a_law_extension_up_to_two_faces_of_a_body_met_first() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let level = comb(p(13.0, 6.0, -5.0), 13.0);
    let out = up_to_body(&s, &e, 0.0, &level).unwrap();
    assert!(rel(area_of(&out), 130.0) < 1e-9, "{}", area_of(&out));
    assert_eq!(out.faces().len(), 2);
    assert!((vertex_box(&out).1.x - 13.0).abs() < 1e-9);
    let set_back = comb(p(16.0, 6.0, -5.0), 16.0);
    for deg in [0.0, 30.0] {
        assert_eq!(
            up_to_body(&s, &e, deg, &set_back).unwrap_err(),
            LawError::Refused(LawRefusal::StopsOff),
            "{deg}"
        );
    }
}

/// A trace that sets the stop flag when it sees the phase `name` the `at`-th time.
struct StopAt<'a> {
    stop: &'a Stop,
    name: &'static str,
    at: usize,
    seen: std::sync::atomic::AtomicUsize,
}

impl scx_brep::op::Trace for StopAt<'_> {
    fn event(&self, event: scx_brep::op::Event) {
        if let scx_brep::op::Event::Phase(n) = event
            && n == self.name
            && self.seen.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1 == self.at
        {
            self.stop.set();
        }
    }
}

/// [`up_to_body`] with the caller stopping it at the `at`-th phase `name`.
fn up_to_body_stopped(
    b: &Brep,
    edges: &[EdgeId],
    deg: f64,
    target: &Brep,
    name: &'static str,
    at: usize,
) -> Result<Brep, LawError> {
    let d = Document::default();
    let settings = Settings::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let trace = StopAt {
        stop: &stop,
        name,
        at,
        seen: std::sync::atomic::AtomicUsize::new(0),
    };
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &trace);
    law_up_to_body(b, edges, deg.to_radians(), target, &mut cx).map(|done| done.body)
}

/// A law extension up to a body the caller stops is told as stopped, never as a fold or a
/// miss: the box over half the square's edge (the strip the box misses in part, then rebuilt
/// to be cut by its face's plane), stopped as the rebuild starts and right after the strip the
/// box missed; the quarter cylinder's arc at -60 degrees up to the slab over part of it (a
/// long strip that folds, shorter ones the slab misses, lengthened again between them),
/// stopped right after the first strip the slab missed, so the next length is never built.
/// Unstopped, both build ([`a_law_extension_up_to_half_a_body`],
/// [`a_law_extension_up_to_part_of_a_slab_short_of_a_fold`]).
#[test]
fn a_law_extension_up_to_a_body_stopped_is_told_as_stopped() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let half = cuboid(p(13.0, -5.0, -5.0), [7.0, 10.0, 10.0]);
    for (name, at) in [("law.past_the_body", 1), ("law.missed", 1)] {
        let err = up_to_body_stopped(&s, &e, 0.0, &half, name, at).unwrap_err();
        assert_eq!(err.kind(), ErrorKind::Cancelled, "{name}: {err:?}");
    }
    let c = quarter_cylinder();
    let top = [edge_at(
        &c,
        p(
            10.0 * fmath::cos(FRAC_PI_4),
            10.0 * fmath::sin(FRAC_PI_4),
            20.0,
        ),
    )];
    let part = cuboid(p(-1.0, -1.0, 22.0), [4.0, 13.0, 0.2]);
    let err = up_to_body_stopped(&c, &top, -60.0, &part, "law.missed", 1).unwrap_err();
    assert_eq!(err.kind(), ErrorKind::Cancelled, "{err:?}");
}

/// #31971: a law extension at a right angle stands square to the surface, along its normal:
/// off the square's edge x = 10, 5 long at 90 degrees, the strip is the plane x = 10 from
/// z = 0 to 5 (at -90 degrees, to -5), area 100 + 50 (the pin's app test
/// `extend_perpendicular_stands_square_to_the_surface`).
#[test]
fn a_law_extension_at_a_right_angle_stands_along_the_normal() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    for (deg, z) in [(90.0, 5.0), (-90.0, -5.0)] {
        let out = law(&s, &e, deg, 5.0).unwrap();
        assert!(rel(area_of(&out), 150.0) < 1e-9, "{deg}: {}", area_of(&out));
        assert_eq!(out.faces().len(), 2, "{deg}");
        let (lo, hi) = vertex_box(&out);
        assert!(
            (hi.x - 10.0).abs() < 1e-9 && lo.x.abs() < 1e-9,
            "{deg}: {lo:?} {hi:?}"
        );
        let far = if z > 0.0 { hi.z } else { lo.z };
        assert!((far - z).abs() < 1e-9, "{deg}: {lo:?} {hi:?}");
    }
}

/// The plane sheet in x = `x` over y in `y`, z -20..20.
fn upright(x: f64, y: [f64; 2]) -> Brep {
    let r = Region::new(
        polygon(&[(y[0], -20.0), (y[1], -20.0), (y[1], 20.0), (y[0], 20.0)]),
        Vec::new(),
        Document::default().resolution(),
    )
    .unwrap();
    let at = Frame::new(
        p(x, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| scx_make::sheet(&[r], &at, cx)).unwrap().body
}

/// `a` and `b` as the two pieces of one sheet.
fn beside(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| scx_stitch::gather(&[a, b], cx)).unwrap().body
}

fn up_to_sheet(b: &Brep, edges: &[EdgeId], deg: f64, sheet: &Brep) -> Result<Brep, LawError> {
    let facing = sheet.faces().next().unwrap().id();
    up_to(b, edges, deg, Tool::Sheet { sheet, facing })
}

/// `out` is the square with one strip on its edge x = 10 that ends whole on x = `x`: the square
/// kept as it was, the strip's two far corners on the target at y = 0 and 10, no edge past it,
/// every edge beyond x = 10 that bounds the sheet a side of the strip or on the target.
fn ends_whole_on(out: &Brep, x: f64) {
    assert!(rel(area_of(out), 10.0 * x) < 1e-9, "{}", area_of(out));
    assert_eq!(out.faces().len(), 2);
    let corners: Vec<Point3> = out.vertices().map(scx_brep::Vertex::point).collect();
    for q in [
        (0.0, 0.0),
        (0.0, 10.0),
        (10.0, 0.0),
        (10.0, 10.0),
        (x, 0.0),
        (x, 10.0),
    ] {
        let q = p(q.0, q.1, 0.0);
        assert!(corners.iter().any(|c| c.distance(q) < 1e-9), "{q:?}");
    }
    assert_eq!(corners.len(), 6);
    let (lo, hi) = vertex_box(out);
    assert!(
        lo.x.abs() < 1e-9 && (hi.x - x).abs() < 1e-9,
        "{lo:?} {hi:?}"
    );
    let far: Vec<_> = out
        .edges()
        .filter(|e| e.fins().len() == 1)
        .filter(|e| {
            e.ends()
                .into_iter()
                .all(|v| (out.vertex(v).unwrap().point().x - x).abs() < 1e-9)
        })
        .collect();
    assert_eq!(far.len(), 1);
    assert_eq!(out.edges().filter(|e| e.fins().len() == 2).count(), 1);
}

/// A nearer sheet x = 13 over part of the edge's width (y 2..8) does not stop the strip: it
/// runs on to the farther one, x = 17, that crosses it whole. The first strip, 3.75 long (1.25
/// times the reach to the two sheets' box), meets only the nearer.
#[test]
fn a_strip_past_a_nearer_partial_crossing_stops_at_the_farther_whole_one() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let both = beside(&upright(13.0, [2.0, 8.0]), &upright(17.0, [-5.0, 15.0]));
    ends_whole_on(&up_to_sheet(&s, &e, 0.0, &both).unwrap(), 17.0);
}

/// Two sheets that each cross the strip whole, x = 17 and x = 400: it stops at the nearer. The
/// same cut on a strip that passes both (500 long, the search not run) is the same body.
#[test]
fn a_strip_stops_at_the_nearer_of_two_whole_crossings_however_long_it_is() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let both = beside(&upright(17.0, [-5.0, 15.0]), &upright(400.0, [-5.0, 15.0]));
    ends_whole_on(&up_to_sheet(&s, &e, 0.0, &both).unwrap(), 17.0);
    let long = law(&s, &e, 0.0, 500.0).unwrap();
    let tool = Tool::Sheet {
        sheet: &both,
        facing: both.faces().next().unwrap().id(),
    };
    let cut = with_cx(|cx| scx_boolean::trim_by(&long, tool, &[p(5.0, 5.0, 0.0)], cx))
        .unwrap()
        .body;
    ends_whole_on(&cut, 17.0);
}

/// The quarter cylinder's top arc leaning 30 degrees out, up to z = 22: the short strip's cut is
/// the 500 long strip's, though each is fitted at its own length. Rulings 2 / cos 30 = 2.309 long,
/// a quarter frustum of radii 10 and 11.155: pi/4 (21.155) 2.309 more.
#[test]
fn a_short_strip_off_an_arc_ends_where_a_long_one_does() {
    let c = quarter_cylinder();
    let s = 10.0 * fmath::cos(FRAC_PI_4);
    let top = [edge_at(&c, p(s, s, 20.0))];
    let z = plane(p(0.0, 0.0, 22.0), Vec3::new(0.0, 0.0, 1.0));
    let short = up_to(&c, &top, 30.0, Tool::Surface(&z)).unwrap();
    let long = law(&c, &top, 30.0, 500.0).unwrap();
    let cut = with_cx(|cx| scx_boolean::trim_by(&long, Tool::Surface(&z), &[p(s, s, 10.0)], cx))
        .unwrap()
        .body;
    let slant = 2.0 / fmath::cos(30f64.to_radians());
    let r1 = 10.0 + 2.0 * fmath::tan(30f64.to_radians());
    let want = 100.0 * PI + FRAC_PI_4 * (10.0 + r1) * slant;
    for b in [&short, &cut] {
        assert!(rel(area_of(b), want) < 1e-9, "{} vs {want}", area_of(b));
        assert!((vertex_box(b).1.z - 22.0).abs() < 1e-9);
        assert_eq!(b.faces().len(), 2);
    }
}

/// A cylinder of radius 5 about the line x = 17 at height `z`, along y -5..15.
fn roll(z: f64) -> Brep {
    let d = Document::default();
    let ring = Polycurve::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), 5.0, Sense::Forward)],
        d.resolution(),
    )
    .unwrap();
    let at = Frame::new(
        p(17.0, 0.0, z),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| scx_make::extrude_sheet(&ring, &at, scx_make::Span::new(mm(-5.0), mm(15.0)), cx))
        .unwrap()
        .body
}

/// A roll lying on the strip's plane stops the strip along the line it touches it on, x = 17, as
/// the pin's does (10 x 17 = 170 with the square). A little above the plane it does not meet the
/// strip: a miss at every length. Sunk 1 into it, it stops the strip where it first crosses,
/// 3 short of 17 (5, 4, 3).
#[test]
fn a_roll_that_touches_the_strip_stops_it_and_one_just_clear_is_a_miss() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    ends_whole_on(&up_to_sheet(&s, &e, 0.0, &roll(5.0)).unwrap(), 17.0);
    assert_eq!(
        up_to_sheet(&s, &e, 0.0, &roll(5.001)).err(),
        Some(LawError::Refused(LawRefusal::Missed))
    );
    ends_whole_on(&up_to_sheet(&s, &e, 0.0, &roll(4.0)).unwrap(), 14.0);
}

/// The plane y = 5 passes through the edge's middle, which picks the piece to keep: either half
/// of the strip would do, so it is refused as that, never as a miss tried at each length.
#[test]
fn a_target_through_the_edges_middle_is_refused_as_ambiguous() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let err = up_to_plane(&s, &e, 0.0, p(0.0, 5.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap_err();
    assert!(
        matches!(
            err,
            LawError::Trim(BooleanError::Refused(BooleanRefusal::Trim(
                TrimRefusal::AmbiguousPick(0)
            )))
        ),
        "{err:?}"
    );
}

/// `f` on a budget of `limit` units.
fn limited<T>(limit: u64, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let settings = Settings::default().with_budget(limit);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

/// The least limit `f` does not run out at, and its answer there; one unit less runs out.
fn least_limit<T>(f: impl Fn(&mut Cx<'_>) -> Result<T, LawError>) -> (u64, Result<T, LawError>) {
    let spent = |r: &Result<T, LawError>| matches!(r, Err(e) if e.kind() == ErrorKind::Exhausted);
    let mut hi = 1_u64;
    while spent(&limited(hi, &f)) {
        hi *= 2;
    }
    let mut lo = hi / 2;
    while lo + 1 < hi {
        let mid = lo + (hi - lo) / 2;
        if spent(&limited(mid, &f)) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (hi, limited(hi, &f))
}

/// `f` reports all it spent, over every strip it tried, and on too little it runs out rather than
/// answer otherwise: at the least limit it builds at it makes the same body for the same work, and
/// at limits below that it is [`ErrorKind::Exhausted`]. That limit is no less than the work, and
/// may be more: the stitch gives each edge a share of what is left, and a pair of edges needs its
/// own share to be decided, not the whole. Returns the work.
fn reports_its_whole_work(
    f: impl Fn(&mut Cx<'_>) -> Result<scx_brep::op::Done<scx_stitch::NoItems>, LawError>,
) -> u64 {
    let made = with_cx(&f).unwrap();
    let work = made.report.work;
    let (least, again) = least_limit(&f);
    let again = again.unwrap();
    assert!(least >= work, "{least} {work}");
    assert_eq!(again.report.work, work);
    assert_eq!(format!("{:?}", again.body), format!("{:?}", made.body));
    let below = (0..32).map(|i| least / 32 * i + 1);
    for limit in below.chain([work / 2, work - 1, least - 1]) {
        if limit < least {
            let short = limited(limit, &f).unwrap_err();
            assert_eq!(
                short.kind(),
                ErrorKind::Exhausted,
                "{limit} of {least}: {short}"
            );
        }
    }
    work
}

/// One budget covers a whole extension: the strip that meets x = 13 in part (3.75 long) and the
/// one twice as long, cut whole at x = 17, spend it together. A limit that covers either attempt
/// alone does not cover both.
#[test]
fn a_missed_strip_and_the_one_that_reaches_spend_one_budget() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let both = beside(&upright(13.0, [2.0, 8.0]), &upright(17.0, [-5.0, 15.0]));
    let tool = Tool::Sheet {
        sheet: &both,
        facing: both.faces().next().unwrap().id(),
    };
    let work = reports_its_whole_work(|cx| law_up_to(&s, &e, 0.0, tool, cx));
    // a strip built and cut by the same two sheets, on its own
    let attempt = |length: f64| {
        with_cx(|cx| {
            let long = law_extend(&s, &e, 0.0, length, cx).unwrap();
            let cut = scx_boolean::trim_by(&long.body, tool, &[p(5.0, 5.0, 0.0)], cx);
            long.report.work + cut.map_or(0, |c| c.report.work) + cx.scratch.unreported()
        })
    };
    let either = attempt(3.75).max(attempt(7.5));
    assert!(either < work, "{either} {work}");
    let got = limited(either, |cx| law_up_to(&s, &e, 0.0, tool, cx));
    assert_eq!(got.unwrap_err().kind(), ErrorKind::Exhausted);
}

/// A target missed at every length spends the budget over them all: it takes several times
/// what one strip does, and one unit less than that runs out.
#[test]
fn a_target_missed_at_every_length_spends_one_budget() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let behind = plane(p(-5.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    let (least, got) = least_limit(|cx| law_up_to(&s, &e, 0.0, Tool::Surface(&behind), cx));
    assert_eq!(got.err(), Some(LawError::Refused(LawRefusal::Missed)));
    let one = with_cx(|cx| law_extend(&s, &e, 0.0, 5.0, cx)).unwrap();
    assert!(least > 2 * one.report.work, "{least} {}", one.report.work);
}

/// Up to a body it misses in part, the extension is built again past the body: the search, the
/// rebuild, the cuts and the last sew spend one budget.
#[test]
fn an_extension_rebuilt_past_a_body_spends_one_budget() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let level = comb(p(13.0, 6.0, -5.0), 13.0);
    let work = reports_its_whole_work(|cx| law_up_to_body(&s, &e, 0.0, &level, cx));
    let one = with_cx(|cx| law_extend(&s, &e, 0.0, 5.0, cx)).unwrap();
    assert!(work > 2 * one.report.work, "{work} {}", one.report.work);
}

/// A sheet over 0..10 square whose lower and right sides bulge out as cubic splines meeting at a
/// crease at V = (10, 0): `y = 0.006 x^3 - 0.45 x` to the middle (5, -1.5) and its mirror past it,
/// and the same up the right side. Off the two spans that end at V stand law strips, 30 degrees and
/// 5 long, 15 degrees and 4 long (row PF7487).
fn strips_at_a_spline_corner() -> Brep {
    let q = Point2::new;
    // the mirrored half, from (5, -1.5) to (10, 0)
    let [a, b, c, e] = [
        q(5.0, -1.5),
        q(5.0 + 5.0 / 3.0, -1.5),
        q(10.0 - 5.0 / 3.0, -0.75),
        q(10.0, 0.0),
    ];
    let cubic = |start, c1, c2, end| Segment::Cubic { start, c1, c2, end };
    let mirrored = |s: Point2| q(10.0 - s.x, s.y);
    let up = |s: Point2| q(10.0 - s.y, s.x);
    let d = Document::default();
    let r = Region::new(
        vec![
            cubic(mirrored(e), mirrored(c), mirrored(b), a),
            cubic(a, b, c, e),
            cubic(up(mirrored(e)), up(mirrored(c)), up(mirrored(b)), up(a)),
            cubic(up(a), up(b), up(c), up(e)),
            Segment::line(q(10.0, 10.0), q(0.0, 10.0)),
            Segment::line(q(0.0, 10.0), q(0.0, 0.0)),
        ],
        Vec::new(),
        d.resolution(),
    )
    .unwrap();
    let base = with_cx(|cx| scx_make::sheet(&[r], &Frame::WORLD, cx))
        .unwrap()
        .body;
    let one = law(&base, &[edge_at(&base, p(7.5, -1.03125, 0.0))], 30.0, 5.0).unwrap();
    law(&one, &[edge_at(&one, p(11.03125, 2.5, 0.0))], 15.0, 4.0).unwrap()
}

/// The 15 degree strip's end edge at V pushed 2 on (SolidCraft's
/// `a_strip_extended_free_past_a_spline_corner_saved_by_0_67_0_reopens_unchanged`): the base's next
/// edge there carries the other strip, so the strip grows alone, its side running on free past V,
/// which stays. It was refused, the strip a net beside a plane and another net.
///
/// The sheet before: the region 100 + 2 x 9.375; a strip `d` long at angle `t` off a span of length
/// L that turns by f = atan 0.45 is `d L + d^2/2 cos t f`. Past V the strip is a polynomial's
/// run-on, 2 long across its middle: 8 for a strip whose far edge is the exact offset, here a
/// fitted one. Solidcore builds 181.94713292036383 in all.
#[test]
fn a_strip_extends_free_past_a_spline_corner() {
    let s = strips_at_a_spline_corner();
    let (len, turn) = (5.260_383_241_847_8, fmath::atan(0.45));
    let c = |deg: f64| fmath::cos(deg.to_radians());
    let before = 118.75 + 9.0 * len + (12.5 * c(30.0) + 8.0 * c(15.0)) * turn;
    // the far edges are fitted, off the exact offsets by 1e-4 in area
    assert!((area_of(&s) - before).abs() < 1e-3, "{}", area_of(&s));
    let end = edge_at(&s, p(11.7617, -0.7928, 0.5176));
    let grown = |by: Measure| {
        with_cx(|cx| extend_sheet(&s, &[end], mm(2.0), Continuation::Natural, by, cx))
    };
    let out = grown(Measure::AtMiddle)
        .unwrap_or_else(|e| panic!("{e}"))
        .body;
    // all along, the strip's rows differ, so one step past it is not one distance
    assert!(matches!(
        grown(Measure::AllAlong).unwrap_err(),
        LocalError::Refused(LocalRefusal::Extend(ExtendRefusal::UnevenInSheet(_)))
    ));
    assert!(
        (area_of(&out) - 181.947_132_920_363_8).abs() < 1e-6,
        "{}",
        area_of(&out)
    );
    assert_eq!(out.faces().count(), 3);
    assert_eq!(out.edges().count(), s.edges().count() + 1);
    assert_eq!(out.vertices().count(), s.vertices().count() + 1);
    let v = p(10.0, 0.0, 0.0);
    let at = out.vertices().filter(|x| x.point().distance(v) < 1e-9);
    // the two seams, the other strip's end edge, and the free side past V
    assert_eq!(at.map(|x| x.edges().count()).collect::<Vec<_>>(), [4]);
    let found = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full)).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
}

/// The strip grown free past V is checked against the faces it shares nothing with: a small level
/// plate across its way, 2/5 a side out of a point of the strip past V, is named; the same plate
/// 2 higher is not met.
#[test]
fn a_net_strip_grown_free_does_not_cross_a_face_unnoticed() {
    let s = strips_at_a_spline_corner();
    let plate = |z: f64| {
        let at = [(10.8, -1.8), (11.6, -1.8), (11.6, -1.0), (10.8, -1.0)];
        let r = Region::new(polygon(&at), Vec::new(), Document::default().resolution()).unwrap();
        let frame = Frame::new(
            p(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        with_cx(|cx| scx_make::sheet(&[r], &frame, cx))
            .unwrap()
            .body
    };
    // past V the strip rises tan 15 for each unit out, here 1.67 out
    let z = 0.447;
    for (z, crosses) in [(z, true), (z + 2.0, false)] {
        let both = with_cx(|cx| scx_stitch::gather(&[&s, &plate(z)], cx).unwrap()).body;
        let end = edge_at(&both, p(11.7617, -0.7928, 0.5176));
        let by = Measure::AtMiddle;
        let got = with_cx(|cx| extend_sheet(&both, &[end], mm(2.0), Continuation::Natural, by, cx));
        match got {
            Ok(out) => {
                assert!(!crosses, "the plate at {z} is crossed");
                assert_eq!(out.body.faces().count(), 4);
            }
            Err(e) => {
                let of = LocalRefusal::Extend(ExtendRefusal::CrossesFace(
                    both.faces().last().unwrap().id(),
                ));
                assert!(
                    crosses && matches!(&e, LocalError::Refused(r) if *r == of),
                    "{e}"
                );
            }
        }
    }
}

/// A sheet of one face, an offset 1 up from a flat net 100 square, fitted and grown under
/// `proofs`. Its new edges lie on the offset's net. The net before is an estimate under Sample; the
/// grown one is fitted again and proved in either mode, so the grown sheet owes nothing for it.
#[test]
fn a_grown_offset_s_net_is_proved_in_either_mode() {
    use scx_brep::iso_face::{box_loops, iso_sheet};
    use scx_num::extent2d::Extent2d;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Offset, Procedural, WholeBox};
    use std::sync::Arc;

    let doc = Document::default();
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for (proofs, estimated) in [(Proofs::Prove, false), (Proofs::Sample, true)] {
        let kv = || KnotVector::new(4, [[0.0; 5], [1.0; 5]].concat()).unwrap();
        let at = |i: u32, j: u32| [25.0 * f64::from(i), 25.0 * f64::from(j), 0.0];
        let points = (0..5).flat_map(|i| (0..5).map(move |j| at(i, j)));
        let net = Net::new(5, 5, points.collect()).unwrap();
        let offset = Offset::regular_on(
            Surface::Nurbs(Arc::new(NurbsSurface::new(kv(), kv(), net, None).unwrap())),
            mm(1.0),
            whole,
            (whole, &WholeBox),
            (1e-5, proofs),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let on = Arc::new(Procedural::new(offset).unwrap());
        assert_eq!(on.pad_is_estimate(), estimated, "{proofs:?}");
        let flat = iso_sheet(
            &Surface::Nurbs(Arc::clone(on.shared_net())),
            on.net(),
            box_loops(&on.net().domain()).unwrap(),
            true,
            &mut Budget::unlimited(),
            doc,
        )
        .unwrap()
        .0;
        let face = flat.faces().next().unwrap().id();
        let mut draft = flat.into_draft();
        draft.face_mut(face).unwrap().surface = Surface::Procedural(on);
        let sheet = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let side = edge_at(&sheet, p(100.0, 50.0, 1.0));
        let (settings, mut scratch) = (Settings::new().with_proofs(proofs), Scratch::new());
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let by = Measure::AtMiddle;
        let grown = extend_sheet(&sheet, &[side], mm(5.0), Continuation::Natural, by, &mut cx)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e}"));
        assert!((area_of(&grown.body) - 10_500.0).abs() < 1e-3);
        let Surface::Procedural(net) = grown.body.faces().next().unwrap().surface() else {
            panic!("{proofs:?}: no offset")
        };
        assert!(!net.pad_is_estimate(), "{proofs:?}");
        let owed = scx_brep::op::deferred(&grown.body);
        assert!(owed.iter().all(|&(_, o)| o != Owed::OffsetFit), "{owed:?}");
    }
}

/// An earlier cut that a later look leaves standing keeps what it owes, and all the looks are in its work
/// (review 1411B). The sheet is run on to x = 60 as a law strip; the body is a wall across it at 57 and a
/// sheet in its plane from 57 to 64, so that the third look has nothing left to cut. With a direction the
/// side of the cut is proved; without one it is sampled, and the body says so.
#[test]
fn an_earlier_cut_keeps_its_debt_past_a_look_that_finds_nothing() {
    use scx_boolean::stop::{Stop as Stopped, StopError, stop_extension};

    let x = Vec3::new(1.0, 0.0, 0.0);
    let y = Vec3::new(0.0, 1.0, 0.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let rect = |a, b, c, d| [(a, c), (b, c), (b, d), (a, d)];
    let s = flat(Point3::ORIGIN, z, x, &rect(0.0, 40.0, 0.0, 20.0));
    let long = law(&s, &[edge_at(&s, p(40.0, 10.0, 0.0))], 0.0, 20.0).unwrap();
    let seeds: Vec<_> = long
        .faces()
        .filter(|f| {
            f.loops()
                .flat_map(|l| l.uses().map(|u| u.start().point().x).collect::<Vec<_>>())
                .all(|x| x < 41.0)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(seeds.len(), 1);
    let far = [edge_at(&long, p(60.0, 10.0, 0.0))];
    let wall = flat(p(57.0, 0.0, 0.0), x, y, &rect(-5.0, 25.0, -10.0, 10.0));
    let tool = beside(
        &wall,
        &flat(Point3::ORIGIN, z, x, &rect(57.0, 64.0, -5.0, 25.0)),
    );
    let sampled = scx_brep::op::WarningKind::Sampled {
        owed: Owed::ExtensionSide,
    };
    for along in [Some(x), None] {
        let run = |cx: &mut Cx<'_>| match stop_extension(&long, &s, &seeds, &far, along, &tool, cx)?
        {
            Stopped::Stopped(done) => Ok::<_, StopError>(done),
            Stopped::Clear { .. } => panic!("missed the wall"),
        };
        let made = with_cx(run).unwrap();
        assert!(rel(area_of(&made.body), 1140.0) < 1e-9);
        let told = made.report.warnings.iter().any(|w| w.kind == sampled);
        assert_eq!(told, along.is_none(), "{:?}", made.report.warnings);
        assert_eq!(owes(&made.body, Owed::ExtensionSide), along.is_none());
        let work = made.report.work;
        for limit in [work / 2, work - 1] {
            let e = limited(limit, run).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {work}: {e}");
        }
        assert_eq!(limited(work, run).unwrap().report.work, work);
    }
}

/// The looks an extension takes at a body spend one budget, reported whole, and one that runs
/// out or is stopped ends the search, whichever look it is in: never another refusal in its
/// place, also where the imprint ran out (review 1410H). A wall crossed at 57 and, with it in one
/// body: a rim across the width at 47 (one look); a rim on the original sheet, alone and with
/// that one (two looks); a sheet in the plane that ends in the wall (three looks).
///
/// The third row is a known limit: right is 940, the rim at 47 (#3470).
#[test]
fn the_looks_at_a_body_spend_one_budget_and_hear_the_stop() {
    use scx_boolean::stop::{Reach, Start, Stop as Stopped, StopError, stop_at_bodies};

    let x = Vec3::new(1.0, 0.0, 0.0);
    let y = Vec3::new(0.0, 1.0, 0.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let rect = |a, b, c, d| [(a, c), (b, c), (b, d), (a, d)];
    let s = flat(Point3::ORIGIN, z, x, &rect(0.0, 40.0, 0.0, 20.0));
    let end = [edge_at(&s, p(40.0, 10.0, 0.0))];
    let long = flat(Point3::ORIGIN, z, x, &rect(0.0, 60.0, 0.0, 20.0));
    let start = Start {
        edges: &[edge_at(&long, p(0.0, 10.0, 0.0))],
        along: x,
    };
    let up = |at: f64, lo| flat(p(at, 0.0, 0.0), x, y, &rect(-5.0, 25.0, lo, 10.0));
    let wall = up(57.0, -10.0);
    let floor = flat(Point3::ORIGIN, z, x, &rect(47.0, 57.0, -5.0, 25.0));
    let on = beside(&wall, &up(25.0, 0.0));
    let rows = [
        (beside(&wall, &up(47.0, 0.0)), 940.0, 76, 1),
        (on.clone(), 1140.0, 51, 2),
        (beside(&on, &up(47.0, 0.0)), 1140.0, 51, 2),
        (beside(&wall, &floor), 940.0, 76, 3),
    ];
    for (tool, area, grant, looks) in &rows {
        let natural = |cx: &mut Cx<'_>| {
            let reach = Reach::Extension { original: &s };
            match stop_at_bodies(&long, start, reach, &[tool], cx)? {
                Stopped::Stopped(done) => Ok::<_, StopError>(done),
                Stopped::Clear { .. } => panic!("missed the wall"),
            }
        };
        let made = with_cx(natural).unwrap();
        assert!(rel(area_of(&made.body), *area) < 1e-9);
        let work = made.report.work;
        for limit in (1..work).step_by(3).chain([*grant, work - 1]) {
            match limited(limit, natural) {
                Ok(_) => assert!(limit >= work, "{limit} of {work}"),
                Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {work}: {e}"),
            }
        }
        if *looks == 1 {
            assert!(work <= *grant, "{work}");
        }
        reports_its_whole_work(|cx| law_up_to_body(&s, &end, 0.0, tool, cx));

        for at in 1..=*looks {
            let d = Document::default();
            let (settings, mut scratch) = (Settings::default(), Scratch::new());
            let stop = Stop::new();
            let trace = StopAt {
                stop: &stop,
                name: "stop.again",
                at,
                seen: std::sync::atomic::AtomicUsize::new(0),
            };
            let got = natural(&mut Cx::new(&d, &settings, &mut scratch, &stop, &trace));
            // the first look has no phase of its own: `looks - 1` can be stopped
            match got {
                Ok(_) => assert_eq!(at, *looks),
                Err(e) => assert!(at < *looks && e.kind() == ErrorKind::Cancelled, "{at}: {e}"),
            }
        }
    }
}
