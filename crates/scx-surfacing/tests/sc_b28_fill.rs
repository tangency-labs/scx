// Written for solidcorex. Apache-2.0.
//! SolidCraft's fill of a rim with a spline side bulging off its plane (batch B28 of row
//! PF3018), restated on [`patch_edges`]. The test names its SolidCraft test and path.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_brep::op::{Outcome, PlainCx, Warning, WarningKind, sampled_warnings};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_num::cert::Owed;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_repair::Fill;
use scx_surfacing::fill::{PatchSpec, patch_edges};

mod support;
use support::patch_is_sound;

/// A section in the plane `y = y0`, given as (x, z) points: its frame's x along z, its y along
/// x, so its normal is +y.
fn section(y0: f64, segs: Vec<Segment>) -> Section {
    let f = Frame::new(Point3::new(0.0, y0, 0.0), Vec3::Y, Vec3::Z).unwrap();
    Section::new(f, segs)
}

/// World (x, z) in a [`section`]'s coordinates.
fn xz(x: f64, z: f64) -> Point2 {
    Point2::new(z, x)
}

/// SolidCraft's `a_spline_edge_bulging_out_of_plane_is_never_given_a_flat_face`
/// (`crates/kernel-solidcore/src/fill.rs`), a 20 x 10 rim on z = 0 whose
/// side on y = 0 is a cubic with its second control point raised 1.5 (the walls below it 5
/// deep, here a loft from that side's section to a flat one at y = 10, its top taken off).
/// No plane holds the rim, so the patch is not a plane, and the patched body is a solid
/// clean under the Full check with nothing undecided, the patch bounded by the rim's own edges,
/// those (the peak on them) within SolidCraft's tolerance of it, its mesh without a folded
/// triangle ([`patch_is_sound`]). The same with a side of 64 spans whose 31st control
/// point is raised 1.5, a bump a few spans wide, filled so too (SolidCraft
/// allows a refusal there).
///
/// So is one narrower than the height field's first stations stand apart (a side of 200
/// spans), which its first grids pass straight under, and one of 16 spans, wide enough for
/// the stations.
///
/// All are Coons patches. The one-span side is one piece and the two narrow bumps are seen up
/// front to rise between the stations, so those are taken at once and owe nothing. On the wide
/// one no grid of the height field comes within tolerance at its stations, and the Coons patch
/// after it is the pin's own retry (`patch_loop`, RD88), owed on the body and named in the
/// report with the sampled route.
#[test]
fn a_spline_edge_bulging_out_of_plane_is_never_given_a_flat_face() {
    let bump = Segment::Cubic {
        start: xz(20.0, 0.0),
        c1: xz(40.0 / 3.0, 0.0),
        c2: xz(20.0 / 3.0, 1.5),
        end: xz(0.0, 0.0),
    };
    let flat = Segment::line(xz(20.0, 0.0), xz(0.0, 0.0));
    filled(vec![bump], vec![flat], 0.5625, false);
    filled(spans(64, 30, 1.5), spans(64, 30, 0.0), 0.0, false);
    filled(spans(200, 55, 1.5), spans(200, 55, 0.0), 0.0, false);
    filled(spans(16, 5, 1.5), spans(16, 5, 0.0), 0.0, true);
}

/// The side of `n` cubic spans along y = 0 from x = 20 back to 0, its knots even and its
/// `n + 3` control points evenly along x, the one `raised` from x = 0 (SolidCraft's 30 of 67)
/// up by `z`: each span's own control points are the spline's blossom at its two knots.
fn spans(n: usize, raised: usize, z: f64) -> Vec<Segment> {
    let count = n + 3;
    let knot = |i: usize| (i.clamp(3, count) - 3) as f64 / n as f64;
    let control = |i: usize| {
        let from_zero = count - 1 - i;
        let x = 20.0 * from_zero as f64 / (count - 1) as f64;
        [x, if from_zero == raised { z } else { 0.0 }]
    };
    // The blossom at `t` on the span whose first knot is `knot(k)`, by de Boor.
    let blossom = |k: usize, t: [f64; 3]| {
        let mut d: Vec<[f64; 2]> = (k - 3..=k).map(control).collect();
        for (r, t) in (1..=3).zip(t) {
            for j in (r..=3).rev() {
                let i = k - 3 + j;
                let (lo, hi) = (knot(i), knot(i + 4 - r));
                let a = (t - lo) / (hi - lo);
                for c in 0..2 {
                    d[j][c] = d[j - 1][c] * (1.0 - a) + d[j][c] * a;
                }
            }
        }
        xz(d[3][0], d[3][1])
    };
    (3..count)
        .map(|k| {
            let (a, b) = (knot(k), knot(k + 1));
            Segment::Cubic {
                start: blossom(k, [a, a, a]),
                c1: blossom(k, [a, a, b]),
                c2: blossom(k, [a, b, b]),
                end: blossom(k, [b, b, b]),
            }
        })
        .collect()
}

/// The rim whose side on y = 0 is `bulging` and on y = 10 `flat` (each one curve's spans),
/// filled, `middle` the height of the bulging side at x = 10. A fill is a Coons patch, after the
/// height field where `retried`, and the filled body and the patch pass [`patch_is_sound`].
fn filled(bulging: Vec<Segment>, flat: Vec<Segment>, middle: f64, retried: bool) {
    let doc = Document::default();
    let joins: Vec<bool> = (0..bulging.len() + 3)
        .map(|i| i > 2 && i < bulging.len() + 2)
        .collect();
    let side = |y: f64, top: Vec<Segment>| {
        let mut segs = vec![
            Segment::line(xz(0.0, -5.0), xz(20.0, -5.0)),
            Segment::line(xz(20.0, -5.0), xz(20.0, 0.0)),
        ];
        segs.extend(top);
        segs.push(Segment::line(xz(0.0, 0.0), xz(0.0, -5.0)));
        section(y, segs).with_joins(joins.clone())
    };
    let sections = [side(0.0, bulging), side(10.0, flat)];
    let solid = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let near = |p: Point3| Extent3d::from_corners(p, p).unwrap();
    let top: Vec<_> = solid
        .faces_meeting(near(Point3::new(10.0, 5.0, 0.5 * middle)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(top.len(), 1, "{top:?}");
    let open = scx_local::remove_faces(&solid, &top, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    // Picks on the rim: the bump's middle and the other three sides'.
    let rim = [
        Point3::new(10.0, 0.0, middle),
        Point3::new(20.0, 5.0, 0.0),
        Point3::new(10.0, 10.0, 0.0),
        Point3::new(0.0, 5.0, 0.0),
    ];
    let patched = patch_edges(
        &open,
        &rim,
        &PatchSpec::default(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(patched.hole.fill, Fill::Coons, "middle {middle}");
    let body = sampled_warnings(patched.body.body());
    for owed in [Owed::PinRetry, Owed::HeightFieldRoute] {
        let is = |w: &Warning| w.kind == WarningKind::Sampled { owed };
        assert_eq!(body.iter().any(is), retried, "{owed:?} on the body");
        let report = &patched.body.report().warnings;
        assert_eq!(report.iter().any(is), retried, "{owed:?} in the report");
    }
    patch_is_sound(&open, &patched, &format!("middle {middle}"));
}
