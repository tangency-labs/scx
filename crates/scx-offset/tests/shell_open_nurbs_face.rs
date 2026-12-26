// Written for solidcorex. Apache-2.0.
//! PF1904: the pin moves an inset wall's offset edge onto an open (shell) face's surface with
//! `mate_lamina_edge_to_surface` (`offset_geometry_creation.rs`, the inset at a shell face),
//! extending a NURBS open face where the section lies past it. scx's shell leaves the open
//! face unmoved in `offset_faces`, whose replacement (`scx_local::replace_faces`) extends the
//! unmoved face to the moved wall: the same job, done once.
//!
//! The case: an L-shaped block (a low leg 20 long and 5 high, a tall leg 10 long and 15 high,
//! 10 deep), the low leg's top on a bilinear NURBS patch that spans that face exactly, opened
//! and shelled 1 inward. The tall leg's inner side (x = 10) meets the open top at a concave
//! edge: moved 1 into its material, to x = 9, it meets the open top's plane past the patch
//! (x from 10 to 20), so the patch is extended to x = 9, where it carries the cavity's
//! ceiling under the moved wall.
//!
//! **Truth.** The cavity is the union of the boxes `[1, 19] x [1, 9] x [1, 5]` and
//! `[1, 9] x [1, 9] x [1, 14]`: `576 + 832 - 256 = 1152`; the block is `1000 + 1000`; the
//! shell is 848.
//!
//! Also the fold check of an open-adjacent NURBS face whose patch bends only past the face
//! ([`dipped_prism`]: the pin's #20961 proves the fold on the face's part of its box).
#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{Join, OffsetError, shell};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

/// The L-shaped block: its section in the plane y = 10 (2D (u, v) is (x, z)) extruded to
/// y = 0.
fn block() -> Brep {
    let p = Point2::new;
    let corners = [
        p(0.0, 0.0),
        p(20.0, 0.0),
        p(20.0, 5.0),
        p(10.0, 5.0),
        p(10.0, 15.0),
        p(0.0, 15.0),
    ];
    let segments = (0..corners.len())
        .map(|i| Segment::line(corners[i], corners[(i + 1) % corners.len()]))
        .collect();
    let region = Region::new(segments, vec![], Document::default().resolution()).unwrap();
    let at = Frame::new(
        Point3::new(0.0, 10.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| {
        scx_make::extrude(
            &region,
            &at,
            scx_make::Span {
                start: Length::from_mm(0.0),
                end: Length::from_mm(10.0),
            },
            cx,
        )
    })
    .unwrap()
    .body
}

/// The low leg's top, the plane z = 5 facing up.
fn low_top(b: &Brep) -> FaceId {
    let fs: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                (p.frame().origin().z - 5.0).abs() < 1e-9 && p.frame().z().as_vec().z.abs() > 0.99
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(fs.len(), 1);
    fs[0]
}

#[test]
fn an_inset_wall_extends_an_open_nurbs_face_past_its_patch() {
    let b = block();
    assert!((vol(&b) - 2000.0).abs() <= 1e-9 * 2000.0);
    let top = low_top(&b);
    let face = b.face(top).unwrap();
    let n = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
    let b = with_cx(|cx| scx_local::replace_faces(&b, &[(top, Surface::Nurbs(Arc::new(n)))], cx))
        .unwrap()
        .body;
    let open = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .unwrap()
        .id();
    assert!((vol(&b) - 2000.0).abs() <= 1e-9 * 2000.0);
    assert_eq!(class(&b), Class::Solid);
    // read as the plane it is, the open face needs no extending; kept a net, it is extended
    let [read, s] = [false, true].map(|promotion_off| {
        let d = Document::default();
        let settings = Settings::new().with_geometry_promotion_disabled(promotion_off);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let made = shell(&b, &[open], Length::from_mm(-1.0), Join::Extend, &mut cx);
        made.unwrap().body
    });
    for s in [&read, &s] {
        assert_eq!(class(s), Class::Solid);
        let got = vol(s);
        assert!((got - 848.0).abs() <= 1e-9 * 848.0, "{got}");
    }
    // The cavity's ceiling under the tall leg's moved wall, x from 9 to 10 at z = 5, lies on
    // the open face's NURBS extended past its patch (x from 10).
    let at = |p: Point3| {
        s.faces().any(|f| {
            matches!(f.surface(), Surface::Nurbs(_))
                && f.loops()
                    .flat_map(scx_brep::Loop::uses)
                    .any(|u| u.start().point().distance(p) <= 1e-6)
        })
    };
    assert!(at(Point3::new(9.0, 1.0, 5.0)) && at(Point3::new(9.0, 9.0, 5.0)));
}

/// The L block with the low leg's top replaced by the plane's bilinear patch over the box
/// `[x0, 25] x [-5, 15]` at z = 5: larger than the face (`[10, 20] x [0, 10]`), so the face
/// is not its surface's whole box.
fn block_on_patch(x0: f64) -> (Brep, FaceId) {
    let b = block();
    let top = low_top(&b);
    let face = b.face(top).unwrap();
    let Surface::Plane(p) = face.surface() else {
        unreachable!()
    };
    let f = p.frame();
    let uv = |x: f64, y: f64| {
        let d = Point3::new(x, y, 5.0) - f.origin();
        Point2::new(d.dot(*f.x()), d.dot(*f.y()))
    };
    let over = Extent2d::hull([uv(x0, -5.0), uv(25.0, 15.0)]).unwrap();
    let n = p.to_nurbs(&over).unwrap();
    let b = with_cx(|cx| scx_local::replace_faces(&b, &[(top, Surface::Nurbs(Arc::new(n)))], cx))
        .unwrap()
        .body;
    assert!((vol(&b) - 2000.0).abs() <= 1e-9 * 2000.0);
    assert_eq!(class(&b), Class::Solid);
    let open = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .unwrap()
        .id();
    (b, open)
}

/// The dispatch check for the pin's mate on a face that is not its surface's whole box
/// (`mate_lamina_edge_to_surface` lifting the extended uv trim curves, `p2.rs` 3280-3700):
/// the pin reaches it only from the inset at a shell face, which scx's shell does through
/// `replace_faces` (PF1904). The open face's patch runs past the face on three sides but
/// stops at x = 10 (`x0 = 10`), so the moved wall at x = 9 meets the patch's continuation;
/// with `x0 = 5` it meets the patch itself, past the face. Both shell to the closed form
/// (848, above).
#[test]
fn an_inset_wall_meets_an_open_face_on_a_patch_wider_than_the_face() {
    for x0 in [10.0, 5.0] {
        let (b, open) = block_on_patch(x0);
        let s = with_cx(|cx| shell(&b, &[open], Length::from_mm(-1.0), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{x0}: {e:?}"))
            .body;
        assert_eq!(class(&s), Class::Solid, "{x0}");
        let got = vol(&s);
        assert!((got - 848.0).abs() <= 1e-9 * 848.0, "{x0}: {got}");
    }
}

/// A triangular prism, legs 10 along x and y and 5 high, its top on a bicubic patch over
/// `[0, 10]^2` (knots `0, 5, 10`, control points at the Greville abscissae on z = 5): flat
/// on the triangle, the corner control point lowered by `dip`, which bends only the span
/// `[5, 10]^2`, past the triangle's hypotenuse but within its box.
fn dipped_prism(dip: f64) -> Brep {
    let p = Point2::new;
    let corners = [p(0.0, 0.0), p(10.0, 0.0), p(0.0, 10.0)];
    let segments = (0..3)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 3]))
        .collect();
    let region = Region::new(segments, vec![], Document::default().resolution()).unwrap();
    let b = with_cx(|cx| {
        scx_make::extrude(
            &region,
            &Frame::WORLD,
            scx_make::Span {
                start: Length::from_mm(0.0),
                end: Length::from_mm(5.0),
            },
            cx,
        )
    })
    .unwrap()
    .body;
    let top = level(&b, 5.0);
    let g = [0.0, 5.0 / 3.0, 5.0, 25.0 / 3.0, 10.0];
    let mut pts = Vec::new();
    for (i, &x) in g.iter().enumerate() {
        for (j, &y) in g.iter().enumerate() {
            let z = if i == 4 && j == 4 { 5.0 - dip } else { 5.0 };
            pts.push([x, y, z]);
        }
    }
    let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 5.0, 10.0, 10.0, 10.0, 10.0]).unwrap();
    let n = NurbsSurface::new(k(), k(), Net::new(5, 5, pts).unwrap(), None).unwrap();
    with_cx(|cx| scx_local::replace_faces(&b, &[(top, Surface::Nurbs(Arc::new(n)))], cx))
        .unwrap()
        .body
}

/// The plane face at height `z`, facing up or down.
fn level(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                (s.frame().origin().z - z).abs() < 1e-9 && s.frame().z().as_vec().z.abs() > 0.99
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// The prism dipped by `dip` shelled `t` inward, open at the bottom; with the closed form:
/// the inset triangle (legs `10 - (2 + sqrt 2) t`) times the cavity's height `5 - t`, from the
/// prism's 250.
fn dipped_shell(dip: f64, t: f64) -> (Result<Brep, OffsetError>, f64) {
    let b = dipped_prism(dip);
    assert!((vol(&b) - 250.0).abs() <= 1e-9 * 250.0);
    let bottom = level(&b, 0.0);
    let legs = 10.0 - (2.0 + 2f64.sqrt()) * t;
    let want = 250.0 - legs * legs / 2.0 * (5.0 - t);
    let made = with_cx(|cx| shell(&b, &[bottom], Length::from_mm(-t), Join::Extend, cx));
    (made.map(|d| d.body), want)
}

fn builds(dip: f64, t: f64) -> Brep {
    let (made, want) = dipped_shell(dip, t);
    let s = made.unwrap_or_else(|e| panic!("{dip} {t}: {e:?}"));
    assert_eq!(class(&s), Class::Solid);
    let got = vol(&s);
    assert!((got - want).abs() <= 1e-9 * want, "{dip} {t}: {got} {want}");
    s
}

/// The top's patch is flat on the face, so a wall thinner than the patch's least radius of
/// curvature on the cavity's side over its whole domain builds to the closed form, the
/// patch's bend past the face notwithstanding: 2.42 for a dip of 4 (at (10, 7.3)), 2.95 for
/// a dip of 2.
///
/// At a wall of 2 under a dip of 2 the net is fitted over the box grown by the extension
/// margin, past the patch's domain, where its continuation bends tighter than 2; proving the
/// fold there refused `WallTooThin` (row `PF1908`). The fold is proved over the face's own
/// box, as the pin's is.
#[test]
fn a_shell_under_a_patch_that_bends_off_the_face_builds() {
    builds(4.0, 0.5);
    builds(4.0, 1.0);
    builds(2.0, 2.0);
}

/// Under a dip of 4 at a wall of 2 the margin took the fit over so much of the continuation
/// that it stopped at its cap past the aim (`Uncertified`), though the fold over the face's
/// box is clear: each 45 degree corner counted the distance of its offset corner's foot, 6.83
/// from the vertex, though an inset's foot lies on the face (row `PF1908`, the 12-07 ruling:
/// a side's margin counts a corner only where its foot lands off the face).
///
/// The cavity's ceiling is the face's offset met by its walls' offsets: every point of its
/// boundary lies over the triangle itself (inside the inset by 2 between the walls, x and y
/// at least 2, x + y at most 10 - 2 sqrt 2), so within the face's own box, inside any
/// margin; the net the margin sizes covers every meet.
#[test]
fn a_shell_under_a_deep_dip_off_the_face_builds() {
    let s = builds(4.0, 2.0);
    let ceiling: Vec<_> = s
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Nurbs(_))
                && f.bounding_box().is_some_and(|b| b.max().z < 4.0)
        })
        .collect();
    assert_eq!(ceiling.len(), 1);
    let tol = 1e-6;
    let mut samples = 0;
    for u in ceiling[0].loops().flat_map(scx_brep::Loop::uses) {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            continue;
        };
        for i in 0..=16 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 16.0;
            let p = curve.point(t);
            assert!((p.z - 3.0).abs() <= tol, "{p:?}");
            assert!(p.x >= 2.0 - tol && p.y >= 2.0 - tol, "{p:?}");
            assert!(p.x + p.y <= 10.0 - 2.0 * 2f64.sqrt() + tol, "{p:?}");
            samples += 1;
        }
    }
    assert!(samples >= 3 * 17);
}

/// Under a dip of 4 at a wall of 2.5 the offset folds in the face's box (radius 2.42 at
/// (10, 7.3)) but off the triangle, whose inset (inradius 10 / (2 + sqrt 2) = 2.93) still
/// leaves a cavity: the pin's fold test reads the face's own part of its box (#20961,
/// `TrimmedFace`) and builds; the fold over the whole box refused `WallTooThin`, room 2.42
/// (row `PF1908`). (A dip of 2 folds only past a wall of 2.95, past the inradius: no cavity.)
#[test]
fn a_shell_under_a_dip_in_the_face_box_but_off_the_face_builds() {
    let _ = builds(4.0, 2.5);
}
