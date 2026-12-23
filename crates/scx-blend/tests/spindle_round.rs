// Written for solidcorex. Apache-2.0.
//! A round past half the radius of a round before it builds (row `BL55`).
//!
//! A 40 x 30 x 20 block has its top front edge (along x at y = 0, z = 20) rounded 3. The
//! chain at the end x = 40 (the vertical edge, the r3 arc, the top edge along y) is then
//! rounded `r`. Across the arc the ball rolls between the plane x = 40 and the r3 cylinder,
//! its centre at `3 - r` from the cylinder's axis, so the round there is a torus of major
//! radius `3 - r` and minor `r`: a horn torus at `r = 1.5`, a spindle past it (minor above
//! major). The part of it the face keeps is the quarter of each section toward the corner,
//! `(3 - r) + r cos` of its angle from the axis, at least `3 - r`: the spindle's self-crossing
//! (on the axis) is never reached, so the round fits up to the cylinder's radius 3; past 3
//! the centre's offset folds on the cylinder.
//!
//! The removed volume is closed form: a quarter-disc's corner `A(r) = (1 - pi/4) r^2` along
//! the straight lengths 17 and 27, and over the quarter turn of the arc, by Pappus, the
//! corner's area times its centroid's path, `(pi/2) (3 A(r) - M(r))` with
//! `M(r) = r^3 (5/6 - pi/4)` the corner's first moment about its side on the cylinder.
//! The block after the first round is `24000 - 40 A(3)`.
//!
//! Each size up to 3 builds this volume; past 3 the corner is bridged (#17346).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4};
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;
use scx_testkit::tight_corner::holds;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn round(body: &Brep, e: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_budget(1_000_000_000);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: e.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    scx_blend::blend_with(body, &asks, &BlendOptions::default(), &mut cx).map(|b| b.done.body)
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-10).unwrap();
    volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The quarter-disc corner's area.
fn corner(r: f64) -> f64 {
    (1.0 - FRAC_PI_4) * r * r
}

/// The block after the r3 round, and its end chain.
fn rounded() -> (Brep, [EdgeId; 3]) {
    let b = made::block(
        &Frame::WORLD,
        [40.0, 30.0, 20.0].map(mm),
        &Document::default(),
    )
    .unwrap()
    .body;
    let b = round(&b, &[edge_at(&b, [20.0, 0.0, 20.0])], 3.0).unwrap();
    let h = 3.0 * FRAC_1_SQRT_2;
    let chain = [
        edge_at(&b, [40.0, 0.0, 8.5]),
        edge_at(&b, [40.0, 3.0 - h, 17.0 + h]),
        edge_at(&b, [40.0, 16.5, 20.0]),
    ];
    (b, chain)
}

#[test]
fn rounds_past_half_the_earlier_radius() {
    let (b, chain) = rounded();
    let before = 24_000.0 - 40.0 * corner(3.0);
    assert!((vol(&b) - before).abs() <= 1e-9 * before);
    // 1.5 the horn torus, 2 (the case the pin builds) and 2.9 spindles, 3 the cylinder's own
    // radius
    for r in [1.5, 2.0, 2.9, 3.0] {
        let built = round(&b, &chain, r).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        let moment = r * r * r * (5.0 / 6.0 - FRAC_PI_4);
        let removed = 44.0 * corner(r) + FRAC_PI_2 * (3.0 * corner(r) - moment);
        let want = before - removed;
        let got = vol(&built);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "r {r}: {got} want {want}"
        );
        if r > 1.5 && r < 3.0 {
            // the spindle's face is the round's revolution net, its run closed form (row
            // `PF1080b`, ruled 12-06 R1; at 3 the torus is a sphere)
            assert!(
                built
                    .faces()
                    .any(|f| matches!(f.surface(), Surface::Procedural(_))),
                "r {r}"
            );
        }
    }
}

/// Past the earlier radius the ball no longer turns about the r3 cylinder: the round's two
/// flanks end on a plane cut and the r3 round's ball rolled along the flanks' crease joins them
/// (#17346's corner; row `PF7558`: the pin's patch there is no ball's). Removed: the corner `A(R)`
/// along the straight lengths `17 + 27` less the `R - 3` each flank gives up to the corner, and what
/// the corner holds (`scx_testkit::tight_corner`; continuous with the spindle at 3).
#[test]
fn past_the_earlier_radius_bridges_the_corner() {
    let (b, chain) = rounded();
    let before = 24_000.0 - 40.0 * corner(3.0);
    for big in [3.5, 5.0] {
        let built = round(&b, &chain, big).unwrap_or_else(|e| panic!("R {big}: {e:?}"));
        let removed = (50.0 - 2.0 * big) * corner(big) + holds(big, 3.0, FRAC_PI_2);
        let want = before - removed;
        let got = vol(&built);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "R {big}: {got} want {want}"
        );
    }
}

/// The same bridge where the r3 corner cylinder is a NURBS face (its exact image over the
/// face's box): the plan reads it as the cylinder it stands for (the pin's
/// `classify_base_quadric`, `BlendQuadric::from_surface`), so the corner is bridged as on the
/// analytic cylinder, to the same closed-form volume.
#[test]
fn past_the_earlier_radius_bridges_a_nurbs_corner_cylinder() {
    let (b, chain) = rounded();
    let cylinder = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let mut draft = b.clone().into_draft();
    let face = b.face(cylinder).unwrap();
    let image = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
    draft.face_mut(cylinder).unwrap().surface = Surface::Nurbs(Arc::new(image));
    let b = draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let before = 24_000.0 - 40.0 * corner(3.0);
    for big in [3.5, 5.0] {
        let built = round(&b, &chain, big).unwrap_or_else(|e| panic!("R {big}: {e:?}"));
        let removed = (50.0 - 2.0 * big) * corner(big) + holds(big, 3.0, FRAC_PI_2);
        let want = before - removed;
        let got = vol(&built);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "R {big}: {got} want {want}"
        );
    }
}
