// Written for solidcorex. Apache-2.0.
//! A crease-trimmed round that ends where its edge runs on tangentially (the pin's section
//! end in a cliff overflow, WR-674 and WR-706: `fillet_cliff_overflow::section_end`,
//! `section_edge`, `section_end_face`). In a cliff overflow the pin leaves such an end open
//! (`drop_end_rib` noting an open end with `section`), cuts the round there by the plane
//! through the vertex square to the edge and closes it with a flat face from the round's
//! section to the vertex. Here the crease trim's region is cut by that plane.
//!
//! **The body.** A plate 1 thick, its outline `(0, 0)`, `(20, 0)`, a quarter arc of radius 5
//! about `(20, -5)` to `(25, -5)` (bulging out of the part, so the edge continued stays on the
//! part: an arc into the part would leave it, a run-on ending on the faces past the vertex),
//! `(25, 10)`, `(0, 10)`. The top edge along `y = 0` is rounded
//! `r = 1.5`, wider than the wall `y = 0` below it (1 high): the round runs past the wall onto
//! the floor's continuation and is trimmed by the floor (the crease trim, an overflow off its
//! face). At `x = 0` it ends on the end wall; at `x = 20` its edge runs on tangentially into the
//! arc, not asked: the section end.
//!
//! **Truth (closed form).** Every section square to the edge from `x = 0` to `x = 20` is the
//! same: the corner at `(y, z) = (0, 1)` outside the ball's circle about `(1.5, -0.5)`, inside
//! the material `z >= 0`. With `w = z + 0.5`, its area is
//! `A = 1.5 - int_{0.5}^{1.5} sqrt(2.25 - w^2) dw`, and the round removes `20 A`. That is the round asked
//! to roll past the wall's bottom edge; by default it keeps that edge, on the same square end (row PF9623).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, EdgeOverflow, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const R: f64 = 1.5;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The plate (module docs).
fn plate() -> Brep {
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        Segment::arc(p(20.0, -5.0), p(20.0, 0.0), p(25.0, -5.0), Sense::Reversed),
        Segment::line(p(25.0, -5.0), p(25.0, 10.0)),
        Segment::line(p(25.0, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    with_cx(|cx| {
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        let span = Span::new(Length::ZERO, Length::from_mm(1.0));
        scx_make::extrude(&region, &Frame::WORLD, span, cx)
            .unwrap()
            .body
    })
}

/// The edge of `b` with a curve sample nearest `p`.
fn edge_near(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let far = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=256)
            .map(|i| interval.min() + interval.length() * f64::from(i) / 256.0)
            .map(|t| (curve.point(t) - p).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges()
        .min_by(|a, b| far(a).total_cmp(&far(b)))
        .unwrap()
        .id()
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

/// The section's area (module docs).
fn area() -> f64 {
    let a2 = R * R;
    let prim = |w: f64| 0.5 * (w * (a2 - w * w).max(0.0).sqrt() + a2 * fmath::asin(w / R));
    R - (prim(1.5) - prim(0.5))
}

fn round(b: &Brep, e: EdgeId, far: EdgeOverflow) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(Length::from_mm(R)),
        section: Section::Circle,
    };
    let options = BlendOptions {
        edge_overflow: far,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(b, &[ask], &options, cx)).map(|m| m.done.body)
}

/// The area by the midpoint rule over `w = 1.5 sin(t)` (smooth, unlike `w`, at the circle's
/// top), independent of the closed form.
#[test]
fn the_section_area_is_its_integral() {
    let (t0, t1) = (fmath::asin(0.5 / R), 0.5 * core::f64::consts::PI);
    let n = 20_000;
    let h = (t1 - t0) / f64::from(n);
    let sum: f64 = (0..n)
        .map(|i| {
            let c = fmath::cos(t0 + (f64::from(i) + 0.5) * h);
            R * R * c * c
        })
        .sum();
    let by_rule = R - sum * h;
    assert!((by_rule - area()).abs() <= 1e-9, "{by_rule} vs {}", area());
}

#[test]
fn a_crease_trimmed_round_ends_at_its_section_where_its_edge_runs_on() {
    let b = plate();
    let before = vol(&b);
    let e = edge_near(&b, [10.0, 0.0, 1.0]);
    // kept, the ball rests on the wall's bottom edge, 0.5 below its centre (row PF9623)
    let level = (R * R - 0.25).sqrt();
    let under = 0.5 * (R * R * fmath::acos(0.5 / R) - 0.5 * level);
    for (far, section) in [
        (EdgeOverflow::RollPast, area()),
        (EdgeOverflow::KeepEdges, level - under),
    ] {
        let after = round(&b, e, far).unwrap();
        let report = with_cx(|cx| scx_check::check(&after, cx, Scope::Import).unwrap());
        assert_eq!(report.class, Class::Solid, "{report:?}");
        let (removed, want) = (before - vol(&after), 20.0 * section);
        assert!(
            (removed - want).abs() <= 1e-9 * want,
            "{far:?}: {removed} vs {want}"
        );
    }
}
