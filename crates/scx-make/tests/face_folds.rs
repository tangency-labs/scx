// Written for solidcorex. Apache-2.0.
//! Row `PF3003`: a planar NURBS face that folds over itself is found by the full check
//! (`scx_check::Finding::FaceFolds`), exactly, and a face that does not fold is not.
//!
//! The dart is the quadrilateral `(0,0), (4,0), (t,t), (0,4)`, reflex at `(t,t)` for `t < 2`.
//! Its bilinear patch over the unit square has the Jacobian `16 - 4(4 - t)(u + v) + ...`,
//! `8 t - 16 < 0` at the reflex corner and `16 > 0` at the origin: it folds near `(1,1)`.
//! For `t` in `(1.6, 2)` the pin's 5 by 5 grid inside the box misses it (row `PF2987`'s
//! review, F3): at `t = 1.8` the face's normal at uv `(0.99, 0.99)` points down.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::{Finding, Scope};
use scx_make::{Bound, EditableError, EditableUnsupported, editable_sheet, nurbs_sheet, sheet};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};

fn doc() -> Document {
    Document::default()
}

/// The bilinear patch over the unit square through the four corners, rows by u: `p00`,
/// `p10` (u = 1), `p01` (v = 1), `p11`.
fn bilinear(p00: [f64; 3], p10: [f64; 3], p01: [f64; 3], p11: [f64; 3]) -> NurbsSurface<3> {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(
        k(),
        k(),
        Net::new(2, 2, vec![p00, p01, p10, p11]).unwrap(),
        None,
    )
    .unwrap()
}

/// The dart's patch at height 1, mapped by `place`.
fn dart(t: f64, place: impl Fn([f64; 3]) -> [f64; 3]) -> NurbsSurface<3> {
    bilinear(
        place([0.0, 0.0, 1.0]),
        place([4.0, 0.0, 1.0]),
        place([0.0, 4.0, 1.0]),
        place([t, t, 1.0]),
    )
}

/// A turn about a skew axis and a shift: the net's points no longer lie on a plane exactly.
fn tilted(p: [f64; 3]) -> [f64; 3] {
    let (c, s) = (0.6_f64, 0.8_f64);
    let (c2, s2) = (0.28_f64, 0.96_f64);
    // about x by (c, s), then about z by (c2, s2)
    let (x, y, z) = (p[0], c * p[1] - s * p[2], s * p[1] + c * p[2]);
    [c2 * x - s2 * y + 10.1, s2 * x + c2 * y - 3.7, z + 0.3]
}

fn sheet_of(s: NurbsSurface<3>, trim: Option<&Bound>) -> Brep {
    nurbs_sheet(s, trim, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn folds(b: &Brep, scope: Scope) -> Vec<[Point2; 2]> {
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc()), scope).unwrap();
    found
        .list
        .iter()
        .filter_map(|f| match f {
            Finding::FaceFolds { at, .. } => Some(*at),
            _ => None,
        })
        .collect()
}

/// The reflex corner `(1, 1)` and the origin `(0, 0)` turn opposite ways.
fn at_the_dart(at: [Point2; 2]) {
    let corners: Vec<(f64, f64)> = at.iter().map(|p| (p.x, p.y)).collect();
    assert!(corners.contains(&(1.0, 1.0)), "{corners:?}");
    assert_ne!(corners[0], corners[1]);
}

#[test]
fn a_dart_sheet_that_folds_is_found_at_its_reflex_corner() {
    for t in [1.0, 1.7, 1.8, 1.95] {
        let b = sheet_of(dart(t, |p| p), None);
        // the fold the grid misses: the normal turns over near the reflex corner
        if let scx_surface::Surface::Nurbs(n) = b.faces().next().unwrap().surface() {
            let at = |u, v| {
                scx_surface::Surface::Nurbs(n.clone())
                    .normal(Point2::new(u, v), [Approach::Below; 2])
                    .unwrap()
                    .z
            };
            assert!(at(0.01, 0.01) * at(0.99, 0.99) < 0.0, "t {t}");
        }
        let full = folds(&b, Scope::Full);
        assert_eq!(full.len(), 1, "t {t}: {full:?}");
        at_the_dart(full[0]);
        // the feature scope asks it too; the import scope does not
        assert_eq!(folds(&b, Scope::Feature), full);
        assert!(folds(&b, Scope::Import).is_empty());
    }
}

#[test]
fn a_tilted_dart_is_found_through_its_rounding() {
    let b = sheet_of(dart(1.8, tilted), None);
    let full = folds(&b, Scope::Full);
    assert_eq!(full.len(), 1, "{full:?}");
    at_the_dart(full[0]);
}

#[test]
fn a_convex_quadrilateral_does_not_fold() {
    for t in [2.0, 2.2, 3.0] {
        assert!(
            folds(&sheet_of(dart(t, |p| p), None), Scope::Full).is_empty(),
            "t {t}"
        );
        assert!(
            folds(&sheet_of(dart(t, tilted), None), Scope::Full).is_empty(),
            "t {t}"
        );
    }
    // a square, and a triangle with a pole at a corner (that corner is not signed)
    let sq = bilinear([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]);
    assert!(folds(&sheet_of(sq, None), Scope::Full).is_empty());
}

/// A net that folds outside its face is not asked: the face is its trim, the region away
/// from the reflex corner, where the patch turns one way only (`PF2850`'s net folds past its
/// trim too).
#[test]
fn a_fold_past_the_trim_is_not_listed() {
    let bx = Bound::Box(Extent2d::from_bounds(0.0, 0.0, 0.4, 0.4).unwrap());
    let b = sheet_of(dart(1.8, |p| p), Some(&bx));
    assert!(folds(&b, Scope::Full).is_empty());
}

/// A net that is not planar to the zone is not asked: the dart with its reflex corner raised
/// by a half.
#[test]
fn a_curved_net_is_not_asked() {
    let s = bilinear(
        [0.0, 0.0, 1.0],
        [4.0, 0.0, 1.0],
        [0.0, 4.0, 1.0],
        [1.8, 1.8, 1.5],
    );
    assert!(folds(&sheet_of(s, None), Scope::Full).is_empty());
}

/// The review's repro: the dart's plane face made editable, its Coons patch the bilinear
/// dart. Built (owed `CoonsFold`, the grid misses it), the full check finds the fold;
/// refused, it is refused as folding.
#[test]
fn the_plane_edit_repro_never_passes_folded() {
    let t = 1.8;
    let pts = [(0.0, 0.0), (4.0, 0.0), (t, t), (0.0, 4.0)];
    let segs: Vec<Segment> = (0..4)
        .map(|k| {
            let (a, b) = (pts[k], pts[(k + 1) % 4]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let plane = sheet(&[region], &frame, &mut PlainCx::new().cx(&doc())).unwrap();
    let got = editable_sheet(
        &plane.body,
        plane.faces.faces[0],
        &mut PlainCx::new().cx(&doc()),
    );
    match got {
        Ok(Some(m)) => {
            let full = folds(&m.body, Scope::Full);
            assert_eq!(full.len(), 1, "{full:?}");
        }
        Err(EditableError::Unsupported(EditableUnsupported::Folds)) => {}
        other => panic!("{other:?}"),
    }
}
