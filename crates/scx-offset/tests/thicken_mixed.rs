// Written for solidcorex. Apache-2.0.
//! `thicken` of a sheet of spline faces on several surfaces, or beside a face of another kind
//! (research 88 row `PF715`; the pin's shell executive thickens any sheet): the roof of two
//! flat B-spline patches meeting at a right-angled ridge, against its closed-form volume.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::SQRT_2;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Bound, face};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{Join, OffsetError, Thicken, thicken};
use scx_stitch::{Want, stitch};
use scx_surface::{Plane, Surface};

type P3 = [f64; 3];

fn thick(sheet: &Brep, how: Thicken) -> Result<Brep, OffsetError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    thicken(sheet, how, Join::Extend, &mut cx).map(|d| d.body)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sound(b: &Brep) {
    let class = scx_check::check(
        b,
        &mut PlainCx::new().cx(&Document::default()),
        Scope::Import,
    )
    .unwrap()
    .class;
    assert_eq!(class, Class::Solid);
}

/// A flat bilinear B-spline patch on its four corners (`u` from the first pair to the second).
pub fn flat(corners: [P3; 4]) -> Brep {
    let s = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(2, 2, corners.to_vec()).unwrap(),
        None,
    )
    .unwrap();
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn stitched(parts: &[&Brep]) -> Brep {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    stitch(parts, Want::Sheets, &mut cx).unwrap().done.body
}

/// The ridge runs along x at height 5; each slope falls 5 to an eave 5 off it, so the two
/// faces meet at a right angle.
const LONG: f64 = 10.0;

fn roof_of(a: &Brep) -> Brep {
    let b = flat([
        [0.0, 5.0, 0.0],
        [0.0, 0.0, 5.0],
        [LONG, 5.0, 0.0],
        [LONG, 0.0, 5.0],
    ]);
    let s = stitched(&[a, &b]);
    assert_eq!((s.faces().len(), s.edges().len()), (2, 7));
    s
}

/// Both slopes flat B-spline patches, on two surfaces.
fn roof() -> Brep {
    roof_of(&flat([
        [0.0, 0.0, 5.0],
        [0.0, -5.0, 0.0],
        [LONG, 0.0, 5.0],
        [LONG, -5.0, 0.0],
    ]))
}

/// The first slope a plane face, the second a flat B-spline patch.
fn plane_and_spline_roof() -> Brep {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 5.0),
        Vec3::new(0.0, 1.0, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = Bound::Box(Extent2d::from_bounds(0.0, 0.0, LONG, 5.0 * SQRT_2).unwrap());
    let a = face(
        &Surface::Plane(Plane::new(f)),
        &b,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    roof_of(&a)
}

/// The roof thickened `d` toward `side`: two slabs of the slopes' width, square to them
/// (their walls are square to the faces), with the right-angled kite `d^2` added on the
/// ridge's outer side (the offsets extended to their meet) or taken off its inner side.
fn roof_volume(d: f64, outer: bool) -> f64 {
    let slab = 2.0 * 5.0 * SQRT_2 * d;
    let kite = d * d;
    LONG * if outer { slab + kite } else { slab - kite }
}

fn toward(z: f64, d: f64) -> Thicken {
    Thicken::Toward {
        point: Point3::new(5.0, 0.0, z),
        thickness: Length::from_mm(d),
    }
}

/// Thickened under the ridge, the slabs' offsets meet inside both faces: a solid of eight
/// faces (the walls at each end are one plane across the crease) of the closed-form volume.
fn inward_holds(sheet: &Brep) {
    let d = 0.5;
    let b = thick(sheet, toward(-100.0, d)).unwrap();
    sound(&b);
    assert_eq!(b.faces().len(), 8);
    let (got, want) = (vol(&b), roof_volume(d, false));
    assert!((got - want).abs() <= 1e-8 * want, "{got} vs {want}");
}

#[test]
fn roof_of_two_spline_surfaces_thickened_inward_has_its_volume() {
    inward_holds(&roof());
}

#[test]
fn roof_of_a_plane_and_a_spline_thickened_inward_has_its_volume() {
    inward_holds(&plane_and_spline_roof());
}

/// Thickened over the ridge, the offsets meet past the faces: both flat patches are read as
/// their planes (the pin's thicken reads its input through `CopyAndAddAnalytics`, row
/// `PF5878`), their edges as their lines, and the planes' offsets are extended to their meet:
/// the closed-form volume with the kite added, as the pin builds it (73.210678118655, the
/// two-spline roof thickened by -0.5).
fn outward_holds(sheet: &Brep) {
    let d = 0.5;
    let b = thick(sheet, toward(100.0, d)).unwrap();
    sound(&b);
    let (got, want) = (vol(&b), roof_volume(d, true));
    assert!((got - want).abs() <= 1e-8 * want, "{got} vs {want}");
}

#[test]
fn roof_of_two_spline_surfaces_thickened_outward_has_its_volume() {
    outward_holds(&roof());
}

#[test]
fn roof_of_a_plane_and_a_spline_thickened_outward_has_its_volume() {
    outward_holds(&plane_and_spline_roof());
}

/// Row `PF5878`: a flat bilinear patch whose `u` knots are `[a, a, a + 1, a + 1]` is read as
/// its plane before a thicken. Its edges are degree-1 NURBS curves: near the origin all four
/// are written as their lines, but at `a` = 1e11 and 1e12 a line read back to the parameter's
/// zero loses the ends' digits, so the two along `u` keep their curves (the two along `v`, on
/// `[0, 1]`, are still lines). The body read is clean under the Full check either way.
#[test]
fn a_flat_patch_far_along_its_knots_keeps_the_edges_its_lines_cannot_hold() {
    for (a, lines) in [(0.0, 4), (1e11, 2), (1e12, 2)] {
        let s = NurbsSurface::new(
            KnotVector::new(1, vec![a, a, a + 1.0, a + 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(
                2,
                2,
                vec![
                    [0.1, 0.0, 0.0],
                    [0.1, 8.0, 0.0],
                    [1.1, 0.0, 0.0],
                    [1.1, 8.0, 0.0],
                ],
            )
            .unwrap(),
            None,
        )
        .unwrap();
        let doc = Document::default();
        let sheet = scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let read = scx_boolean::with_analytics(
            &sheet,
            &doc,
            scx_brep::op::Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("at {a}: {e:?}"))
        .unwrap_or_else(|| panic!("at {a}: not read"));
        assert!(
            read.faces()
                .all(|f| matches!(f.surface(), Surface::Plane(_))),
            "at {a}"
        );
        let line_edges = read
            .edges()
            .filter(|e| {
                matches!(
                    e.shape(),
                    scx_brep::EdgeShape::Curve {
                        curve: scx_curve::Curve::Line(_),
                        ..
                    }
                )
            })
            .count();
        assert_eq!(line_edges, lines, "at {a}");
        let report = scx_check::check(&read, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(report.is_clean(), "at {a}: {report:?}");
    }
}
