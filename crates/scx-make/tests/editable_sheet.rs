// Written for solidcorex. Apache-2.0.
//! A face rebuilt as a sheet with a control net (`editable_sheet`; the pin's kernel tests
//! `face_editable_sheet.rs` and `face_spline_sheet.rs`): an analytic face is its surface's
//! exact rational form over its box, a plane face the Coons patch of its edges.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::{
    Bound, Editable, EditableError, EditableUnsupported, Made, cone, cylinder, editable_sheet,
    face, nurbs_sheet, sheet, sphere, torus,
};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Surface};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn editable(b: &Brep, f: FaceId) -> Result<Option<Made<Editable>>, EditableError> {
    editable_sheet(b, f, &mut PlainCx::new().cx(&doc()))
}

/// The sheet's one face's surface, a NURBS surface.
fn net_of(m: &Made<Editable>) -> &NurbsSurface<3> {
    let Surface::Nurbs(n) = m.body.face(m.faces.face).unwrap().surface() else {
        panic!("not a NURBS surface");
    };
    n
}

fn at(s: &NurbsSurface<3>, u: f64, v: f64) -> Point3 {
    let d = s.domain();
    let (lo, hi) = (d.min(), d.max());
    Point3::from_array(
        s.point(
            [lo.x + (hi.x - lo.x) * u, lo.y + (hi.y - lo.y) * v],
            [Approach::Above; 2],
        )
        .unwrap(),
    )
}

/// Every point of a 9 by 9 grid of the sheet's surface meets `on` within 1e-9.
fn on_the_surface(m: &Made<Editable>, on: impl Fn(Point3) -> f64) {
    let s = net_of(m);
    for i in 0..=8 {
        for j in 0..=8 {
            let p = at(s, f64::from(i) / 8.0, f64::from(j) / 8.0);
            assert!(on(p).abs() < 1e-9, "{p:?}: {}", on(p));
        }
    }
}

/// The edges of the sheet its face uses twice: its seams.
fn seams(b: &Brep) -> usize {
    b.edges().filter(|e| e.uses().count() == 2).count()
}

/// The sheet checks as a sheet, is rational and exact (owes nothing), its net `net`.
fn exact_form(m: &Made<Editable>, net: (usize, usize)) {
    let s = net_of(m);
    assert!(s.is_rational());
    assert_eq!(m.faces.basis, None);
    let count = |a| s.knot_vector(a).point_count();
    assert_eq!((count(ParamAxis::U), count(ParamAxis::V)), net);
    is_sheet(&m.body);
}

fn is_sheet(body: &Brep) {
    let doc = doc();
    let (mut scratch, stop, settings) = (
        Scratch::new(),
        scx_num::budget::Stop::new(),
        Settings::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(body, &mut cx, Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Sheet);
}

fn hypot(a: f64, b: f64) -> f64 {
    scx_num::fmath::hypot(a, b)
}

#[test]
fn a_cylinders_side_is_its_exact_form_with_one_seam_edge() {
    let b = cylinder(&frame(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let m = editable(&b.body, b.faces.wall).unwrap().expect("a sheet");
    exact_form(&m, (9, 2));
    on_the_surface(&m, |p| hypot(p.x, p.y) - 5.0);
    // the seam and the two circles
    assert_eq!(seams(&m.body), 1);
    assert_eq!(m.body.edges().count(), 3);
}

#[test]
fn a_cones_side_is_its_exact_form_with_one_seam_edge() {
    let b = cone(
        &frame(),
        [mm(5.0), mm(0.0)],
        mm(10.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let m = editable(&b.body, b.faces.wall).unwrap().expect("a sheet");
    exact_form(&m, (9, 2));
    // r = 5 (1 - z / 10)
    on_the_surface(&m, |p| hypot(p.x, p.y) - 5.0 * (1.0 - p.z / 10.0));
    assert_eq!(seams(&m.body), 1);
}

#[test]
fn a_sphere_is_its_exact_form_with_one_seam_edge() {
    let b = sphere(&frame(), mm(5.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let m = editable(&b.body, b.faces.face).unwrap().expect("a sheet");
    exact_form(&m, (9, 5));
    on_the_surface(&m, |p| hypot(hypot(p.x, p.y), p.z) - 5.0);
    // the seam from pole to pole; the poles are points
    assert_eq!(seams(&m.body), 1);
}

#[test]
fn a_torus_is_its_exact_form_with_its_two_seam_edges() {
    let b = torus(&frame(), mm(10.0), mm(3.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let m = editable(&b.body, b.faces.face).unwrap().expect("a sheet");
    exact_form(&m, (9, 9));
    on_the_surface(&m, |p| hypot(hypot(p.x, p.y) - 10.0, p.z) - 3.0);
    assert_eq!(seams(&m.body), 2);
}

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| line(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

/// A face of a cylinder trimmed inside its box (an L in uv) would lose its trims: it
/// is refused. A face that is a part of the turn but a box of its own is that box's form
/// (the pin refuses it, as it asks for the surface's whole box; nothing is lost here).
#[test]
fn a_face_trimmed_inside_its_box_is_refused_and_a_part_box_is_made() {
    let cyl = Surface::Cylinder(Cylinder::new(frame(), mm(5.0), Sense::Forward).unwrap());
    let ell = region(
        polygon(&[
            [1.0, 1.0],
            [8.0, 1.0],
            [8.0, 3.0],
            [4.0, 3.0],
            [4.0, 6.0],
            [1.0, 6.0],
        ]),
        vec![],
    );
    let b = face(&cyl, &Bound::Region(ell), &mut PlainCx::new().cx(&doc())).unwrap();
    assert_eq!(
        editable(&b.body, b.faces).err(),
        Some(EditableError::Unsupported(EditableUnsupported::NotBox))
    );

    let quarter = 2.5 * PI;
    let bx = scx_num::extent2d::Extent2d::from_bounds(0.0, 0.0, quarter, 4.0).unwrap();
    let b = face(&cyl, &Bound::Box(bx), &mut PlainCx::new().cx(&doc())).unwrap();
    let m = editable(&b.body, b.faces).unwrap().expect("a sheet");
    assert_eq!(net_of(&m).domain(), bx);
    on_the_surface(&m, |p| hypot(p.x, p.y) - 5.0);
    assert_eq!(seams(&m.body), 0);
}

#[test]
fn a_spline_face_has_none() {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = scx_nurbs_surface::Net::new(
        2,
        2,
        vec![
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [0.0, 10.0, 1.0],
            [10.0, 10.0, 0.0],
        ],
    )
    .unwrap();
    let patch = NurbsSurface::new(knots.clone(), knots, net, None).unwrap();
    let b = nurbs_sheet(patch, None, &mut PlainCx::new().cx(&doc())).unwrap();
    assert!(editable(&b.body, b.faces).unwrap().is_none());
}

/// The plane sheet of `outer` (with `holes`) in z = 0, and its one face.
fn planar(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> (Brep, FaceId) {
    let m = sheet(
        &[region(outer, holes)],
        &frame(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let f = m.faces.faces[0];
    (m.body, f)
}

/// The sheet's face is a NURBS surface in z = 0 (a 9 by 9 grid of its box) facing `+z`,
/// its fold verdict `basis`, and each of `corners` is a vertex of it.
fn on_the_plane(m: &Made<Editable>, corners: &[[f64; 2]], basis: Option<Basis>) {
    on_the_surface(m, |p| p.z);
    assert_eq!(m.faces.basis, basis);
    let s = m.body.face(m.faces.face).unwrap().surface();
    let n = s
        .normal(Point2::new(0.5, 0.5), [Approach::Above; 2])
        .unwrap();
    assert!(n.z > 0.0, "{n:?}");
    let vertices: Vec<Point3> = m.body.vertices().map(scx_brep::Vertex::point).collect();
    for c in corners {
        assert!(
            vertices
                .iter()
                .any(|q| (q.x - c[0]).abs() < 1e-9 && (q.y - c[1]).abs() < 1e-9),
            "{c:?} not among {vertices:?}"
        );
    }
    is_sheet(&m.body);
}

const SAMPLED: Option<Basis> = Some(Basis::Sampled {
    owed: Owed::CoonsFold,
});

#[test]
fn a_trapezoid_is_the_coons_patch_of_its_edges() {
    let corners = [[0.0, 0.0], [10.0, 0.0], [7.0, 6.0], [2.0, 6.0]];
    let (b, f) = planar(polygon(&corners), vec![]);
    let m = editable(&b, f).unwrap().expect("a plane");
    on_the_plane(&m, &corners, None);
}

#[test]
fn a_triangle_and_a_face_with_an_arc_edge_convert() {
    let tri = [[0.0, 0.0], [10.0, 0.0], [3.0, 7.0]];
    let (b, f) = planar(polygon(&tri), vec![]);
    let m = editable(&b, f).unwrap().expect("a plane");
    on_the_plane(&m, &tri, None);

    let arc = Segment::arc(
        Point2::new(5.0, 5.0),
        Point2::new(10.0, 5.0),
        Point2::new(0.0, 5.0),
        Sense::Forward,
    );
    let (b, f) = planar(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            line([10.0, 0.0], [10.0, 5.0]),
            arc,
            line([0.0, 5.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let m = editable(&b, f).unwrap().expect("a plane");
    on_the_plane(
        &m,
        &[[0.0, 0.0], [10.0, 0.0], [10.0, 5.0], [0.0, 5.0]],
        SAMPLED,
    );
}

#[test]
fn a_face_with_a_hole_or_five_edges_is_refused() {
    let pentagon = [
        [0.0, 0.0],
        [10.0, 0.0],
        [12.0, 6.0],
        [5.0, 10.0],
        [-2.0, 6.0],
    ];
    let (b, f) = planar(polygon(&pentagon), vec![]);
    assert_eq!(
        editable(&b, f).err(),
        Some(EditableError::Unsupported(EditableUnsupported::Sides {
            count: 5
        }))
    );
    let hole = polygon(&[[3.0, 3.0], [3.0, 6.0], [6.0, 6.0], [6.0, 3.0]]);
    let (b, f) = planar(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]),
        vec![hole],
    );
    assert_eq!(
        editable(&b, f).err(),
        Some(EditableError::Unsupported(EditableUnsupported::Holes))
    );
}

/// A dart: its Coons patch folds over the notch, its normal turning against the face's
/// inside the box, and it is refused (the pin's fold test, which no pin test reaches).
#[test]
fn a_dart_whose_patch_folds_is_refused() {
    let dart = [[0.0, 0.0], [10.0, 5.0], [0.0, 10.0], [8.0, 5.0]];
    let (b, f) = planar(polygon(&dart), vec![]);
    assert_eq!(
        editable(&b, f).err(),
        Some(EditableError::Unsupported(EditableUnsupported::Folds))
    );
}

/// A shallow dart (0, 0), (4, 0), (t, t), (0, 4) for 1.6 < t < 2: the bilinear patch's
/// Jacobian at the reflex corner is `8 t - 16 < 0`, so it folds there, but the pin's 5 by 5
/// grid misses it and the pin builds the edit (a folded face; raising the reflex corner at
/// t = 1.7 gives the pin's body a volume of -7.73). The corner's sign, exact from the net,
/// refuses it with no sampling. At t = 2.2 the outline is convex and the patch is taken, its
/// verdict from the net.
#[test]
fn a_shallow_dart_whose_patch_folds_at_its_reflex_corner_is_refused() {
    for t in [1.7, 1.8, 1.95] {
        let (b, f) = planar(
            polygon(&[[0.0, 0.0], [4.0, 0.0], [t, t], [0.0, 4.0]]),
            vec![],
        );
        assert_eq!(
            editable(&b, f).err(),
            Some(EditableError::Unsupported(EditableUnsupported::Folds)),
            "t = {t}"
        );
    }
    let corners = [[0.0, 0.0], [4.0, 0.0], [2.2, 2.2], [0.0, 4.0]];
    let (b, f) = planar(polygon(&corners), vec![]);
    let m = editable(&b, f).unwrap().expect("a plane");
    on_the_plane(&m, &corners, None);
}
