// Written for solidcorex. Apache-2.0.
//! The pin's #34747 (SolidCraft issue 32235): a block with all twelve edges rounded, hollowed
//! closed (no face open), builds far from the origin `(100000, -200000, 50000)` as it does at the
//! origin. The pin extends each face's surface for the shell, and far out a corner ball's
//! extension measured a few `1e-12` off the length it was solved to (a rounding of coordinates
//! near `1e5`), so its length test failed; it now allows one rounding of the points'
//! coordinates. scx continues a sphere by its own form (`scx_surface::extend`, `Natural`): no
//! solved length, so nothing to round. The pin's test, as a geometry check: the 60 x 40 x 25
//! block round 5 wall 3 at the origin, and the 20 cube round 8 wall 2 at the origin and far
//! out, each also at a hundredth; the pin still refuses the 60 block far out (#32235 open).
//! As in the pin's test, the rounded body and the shell are each reloaded from their record
//! before the next step.
//!
//! The volumes by hand. A box rounded by `r` on every edge is its inner box `p x q x s` (each
//! side less `2r`) swept by a ball of radius `r`:
//! `pqs + 2r(pq + qs + sp) + pi r^2 (p + q + s) + 4/3 pi r^3`. The cavity is the same inner box
//! swept by `r - t`, so the wall is the difference of the last three terms. For
//! `(p, q, s) = (50, 30, 15)`, `r = 5`, `t = 3`: `16200 + 2151 pi`. For `(4, 4, 4)`, `r = 8`,
//! `t = 2`: `192 + 2192/3 pi`. A hundredth scales each by 1e-6.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The straight edge of `body` whose middle is `q`, to `tol`.
fn edge_by_middle(body: &Brep, q: Point3, tol: f64) -> EdgeId {
    body.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (curve.point(interval.mid()) - q).length() <= tol
        })
        .unwrap_or_else(|| panic!("no edge with its middle at {q:?}"))
        .id()
}

/// `body` written to its record and read back.
fn round_trip(body: &Brep, label: &str) -> Brep {
    let bytes = scx_record::encode(body).unwrap_or_else(|e| panic!("{label}: write: {e:?}"));
    scx_record::decode(&bytes, &Document::default(), scx_record::Limits::default())
        .unwrap_or_else(|e| panic!("{label}: read: {e:?}"))
}

/// Rounds every edge of the `size` block at `corner` by `r`, shells it `t` inward with no face
/// open, and checks the result is a valid solid of the closed-form `want`.
fn rounded_then_shelled(size: [f64; 3], r: f64, t: f64, want: f64, corner: [f64; 3]) {
    let label = format!("{size:?} round {r} wall {t} at {corner:?}");
    let [x, y, z] = corner;
    let [a, b, c] = size;
    let frame = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let block = made::block(&frame, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body;
    let (ha, hb, hc) = (0.5 * a, 0.5 * b, 0.5 * c);
    let middles = [
        [x + ha, y, z],
        [x + ha, y, z + c],
        [x + ha, y + b, z],
        [x + ha, y + b, z + c],
        [x, y + hb, z],
        [x, y + hb, z + c],
        [x + a, y + hb, z],
        [x + a, y + hb, z + c],
        [x, y, z + hc],
        [x, y + b, z + hc],
        [x + a, y, z + hc],
        [x + a, y + b, z + hc],
    ];
    let edges = middles
        .iter()
        .map(|&[p, q, s]| edge_by_middle(&block, Point3::new(p, q, s), 1e-3 * r))
        .collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let rounded = with_cx(|cx| blend(&block, &[ask], cx))
        .unwrap_or_else(|e| panic!("{label}: round failed: {e:?}"))
        .done
        .body;
    // As the pin's test (offset_surface.rs 671-676): the rounded body is reloaded from its
    // record before the shell, and the shell before the check.
    let rounded = round_trip(&rounded, &label);
    let hollow = with_cx(|cx| shell(&rounded, &[], Length::from_mm(-t), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{label}: shell failed: {e:?}"))
        .body;
    let hollow = round_trip(&hollow, &label);
    let report = with_cx(|cx| scx_check::check(&hollow, cx, Scope::Full)).unwrap();
    assert!(
        report.class == Class::Solid && report.list.is_empty(),
        "{label}: invalid: {report:?}"
    );
    let got = volume(
        &hollow,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    // The pin's bound: 1e-9 of the wall's volume.
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{label}: volume {got:.12} against {want:.12}"
    );
}

const FAR: [f64; 3] = [100_000.0, -200_000.0, 50_000.0];

#[test]
fn a_fully_rounded_cube_hollows_far_from_the_origin_as_at_it() {
    let want = 192.0 + 2192.0 / 3.0 * PI;
    for s in [1.0, 0.01] {
        for corner in [[0.0; 3], FAR] {
            rounded_then_shelled([20.0 * s; 3], 8.0 * s, 2.0 * s, want * s * s * s, corner);
        }
    }
}

#[test]
fn a_fully_rounded_block_hollows_at_the_origin() {
    let want = 16200.0 + 2151.0 * PI;
    for s in [1.0, 0.01] {
        rounded_then_shelled(
            [60.0 * s, 40.0 * s, 25.0 * s],
            5.0 * s,
            3.0 * s,
            want * s * s * s,
            [0.0; 3],
        );
    }
}

/// Beyond the pin, which still refuses it (#32235 open there): the 60 block far out.
#[test]
fn a_fully_rounded_block_hollows_far_from_the_origin() {
    let want = 16200.0 + 2151.0 * PI;
    for s in [1.0, 0.01] {
        rounded_then_shelled(
            [60.0 * s, 40.0 * s, 25.0 * s],
            5.0 * s,
            3.0 * s,
            want * s * s * s,
            FAR,
        );
    }
}
