// Written for solidcorex. Apache-2.0.
//! `thicken` of SolidCraft's saved sculpted, refined form (row `PF2686`): two faces of one
//! bicubic net (a 20 x 20 face of 4 x 4 segments, one segment refined 2 x 2 and its middle
//! point raised 0.35, all but two children deleted), as SolidCraft's commit hands it over.
//! Thickened 0.1 either way it is a valid solid of the Steiner volume; thickened 20 against
//! its normal, far past its least radius of curvature on that side, its offset folds and is
//! refused as the fold (the pin's `WallFolds`, `refuse_singular_or_folding_offset`), not as an
//! unproved sweep.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_offset::{Join, OffsetError, OffsetFacesError, OffsetSurfaceError, Part, Thicken, thicken};
use scx_surface::Surface;

fn sheet(doc: Document) -> Brep {
    scx_record::read_text(
        include_str!("data/sculpted_refined_sheet.scx.txt"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap()
}

fn thick(how: Thicken) -> Result<Brep, OffsetError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    thicken(&sheet(doc), how, Join::Extend, &mut cx).map(|d| d.body)
}

/// The volume between the sheet and its offset by `t` toward `+z`'s side of the normal: the
/// integral of `t - t^2 H + t^3 K / 3` over each face's uv rectangle (`H`, `K` the mean
/// and Gauss curvatures for that normal), by five Gauss points each way on 8 x 8 cells.
fn steiner(t: f64, up: f64) -> f64 {
    let doc = Document::default();
    let body = sheet(doc);
    let x = (5.0_f64 - 2.0 * (10.0_f64 / 7.0).sqrt()).sqrt() / 3.0;
    let y = (5.0_f64 + 2.0 * (10.0_f64 / 7.0).sqrt()).sqrt() / 3.0;
    let (wx, wy) = (
        (322.0 + 13.0 * 70.0_f64.sqrt()) / 900.0,
        (322.0 - 13.0 * 70.0_f64.sqrt()) / 900.0,
    );
    let rule = [(-y, wy), (-x, wx), (0.0, 128.0 / 225.0), (x, wx), (y, wy)];
    let mut total = 0.0;
    // Each face is a rectangle of the net's uv (pcurves on lines): its box.
    for face in body.faces() {
        let b = face.uv_box().unwrap();
        let rect = [b.min().x, b.max().x, b.min().y, b.max().y];
        let s = face.surface();
        assert!(matches!(s, Surface::Nurbs(_)));
        let cells = 8_u32;
        let (w, h) = (
            (rect[1] - rect[0]) / f64::from(cells),
            (rect[3] - rect[2]) / f64::from(cells),
        );
        for i in 0..cells {
            for j in 0..cells {
                for &(a, p) in &rule {
                    for &(b, q) in &rule {
                        let uv = Point2::new(
                            rect[0] + w * (f64::from(i) + f64::midpoint(a, 1.0)),
                            rect[2] + h * (f64::from(j) + f64::midpoint(b, 1.0)),
                        );
                        let jet = s.jet::<2>(uv, [Approach::Above; 2]);
                        let d = |i, j| jet.get(i, j).unwrap();
                        let (su, sv) = (d(1, 0), d(0, 1));
                        let m = su.cross(sv);
                        let mut n = m.normalized().unwrap().as_vec();
                        if n.dot(Vec3::new(0.0, 0.0, up)) < 0.0 {
                            n = -n;
                        }
                        let (l, k, g) = (d(2, 0).dot(n), d(1, 1).dot(n), d(0, 2).dot(n));
                        let (e, f, o) = (su.dot(su), su.dot(sv), sv.dot(sv));
                        let w2 = e * o - f * f;
                        let mean = (e * g - 2.0 * f * k + o * l) / (2.0 * w2);
                        let gauss = (l * g - k * k) / w2;
                        let dv = t - t * t * mean + t * t * t * gauss / 3.0;
                        total += p * q / 4.0 * w * h * m.length() * dv;
                    }
                }
            }
        }
    }
    total
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// 0.1 along the normal (up, `+z`) and against it: each a Full-clean solid whose volume is the
/// sheet's Steiner integral (SolidCraft asks 1.25 within 0.01: the area is 12.5).
#[test]
fn a_sculpted_refined_sheet_thickens_a_tenth_either_way() {
    for (how, up) in [
        (Thicken::Out(Length::from_mm(0.1)), 1.0),
        (Thicken::In(Length::from_mm(0.1)), -1.0),
    ] {
        let made = thick(how).unwrap_or_else(|e| panic!("{how:?}: {e}"));
        let found = scx_check::check(
            &made,
            &mut PlainCx::new().cx(&Document::default()),
            Scope::Full,
        )
        .unwrap();
        assert!(found.is_clean(), "{how:?}: {found:?}");
        // The new layer is a certified fit within the resolution's approximation aim, so
        // the volume is within the sheet's area (12.5) times that aim of the integral.
        let aim = Document::default().resolution().approx().mm();
        let (got, want) = (vol(&made), steiner(0.1, up));
        assert!((got - want).abs() <= 12.5 * aim, "{how:?}: {got} vs {want}");
        assert!((got - 1.25).abs() < 0.01, "{how:?}: {got}");
    }
}

/// 20 against the normal: the bump's least radius of curvature below the sheet is a few
/// millimetres, so the offset folds on a face. Refused as that fold, with the largest wall
/// under the 20 asked (SolidCraft words it "the face's offset would fold").
#[test]
fn a_sculpted_refined_sheet_thickened_past_its_bend_is_refused_as_a_fold() {
    let e = thick(Thicken::In(Length::from_mm(20.0))).unwrap_err();
    let OffsetError::Faces(OffsetFacesError::Face {
        cause:
            OffsetSurfaceError::Collapses {
                part: Part::Fold { .. },
                radius,
                at,
            },
        ..
    }) = e
    else {
        panic!("{e:?}");
    };
    assert!(
        radius < 0.0 && at.abs() < 20.0 && at.abs() > 0.1,
        "{radius} {at}"
    );
}
