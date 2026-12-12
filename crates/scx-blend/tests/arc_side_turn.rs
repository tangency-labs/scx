// Written for solidcorex. Apache-2.0.
//! A round on an arc shorter than its diameter turning into the next side's (the pin's #17511,
//! `a_round_on_an_arc_shorter_than_its_diameter_meets_the_next_side_at_its_own_crossing`; row
//! PF3164, `BL14g`): a prism 10 high on the profile (0,0), (30,0), (30,20), a quarter circle of
//! radius 10 about (20,20) to (20,30), (0,24), its five top edges rounded 8 in one ask.
//!
//! On the top, the arc's round is the torus of tube 8 about the circle of radius 2 about the
//! arc's axis at `z = 2`, a spindle torus (2 < 8), and the side's the cylinder 8 about the line 8
//! in from the side at `z = 2`. The two spines cross twice, 2.46 apart; the corner is where the
//! arc's own round meets the side's, the crossing on the arc's side of its end. The turn's
//! mitre stands on that crossing (the rails' crossing on the top) and runs down to the point
//! where both side rails leave across the upright edge at `(20, 30, 2)`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The prism: the profile swept 10 up.
fn part() -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(30.0, 0.0)),
        Segment::line(p(30.0, 0.0), p(30.0, 20.0)),
        Segment::arc(p(20.0, 20.0), p(30.0, 20.0), p(20.0, 30.0), Sense::Forward),
        Segment::line(p(20.0, 30.0), p(0.0, 24.0)),
        Segment::line(p(0.0, 24.0), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

/// The edge through `p`.
fn edge_at(body: &Brep, p: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=64).any(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 64.0;
                (curve.point(t) - p).length() < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

fn mass(b: &Brep) -> f64 {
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

/// The five top edges rounded 8, in the order `order` gives them.
fn rounded(body: &Brep, order: [usize; 5]) -> Result<Brep, InsertError> {
    let half = 0.5_f64.sqrt() * 10.0;
    let tops = [
        Point3::new(15.0, 0.0, 10.0),
        Point3::new(30.0, 10.0, 10.0),
        Point3::new(20.0 + half, 20.0 + half, 10.0),
        Point3::new(10.0, 27.0, 10.0),
        Point3::new(0.0, 12.0, 10.0),
    ];
    let ask = BlendAsk {
        edges: order.map(|i| edge_at(body, tops[i])).to_vec(),
        size: Size::Radius(Length::from_mm(8.0)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend_with(body, &[ask], &BlendOptions::default(), &mut cx)?
        .done
        .body;
    let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
    Ok(out)
}

/// The two crossings on the top of the arc's round's contact circle (radius 2 about (20, 20))
/// and the side's contact line (8 in from it), `sign` -1 on the arc's side of its end.
fn crossing(sign: f64) -> Point3 {
    let len = 436.0_f64.sqrt();
    let (t, n) = ((-20.0 / len, -6.0 / len), (6.0 / len, -20.0 / len));
    let h = 8.0 - 200.0 / len;
    let w = (4.0 - h * h).sqrt();
    Point3::new(
        20.0 + h * n.0 + sign * w * t.0,
        20.0 + h * n.1 + sign * w * t.1,
        10.0,
    )
}

/// The rounded part's volume in closed form. The profile is convex and every top edge is
/// rounded 8, so at height `2 + 8 sin p` the section is the profile set in by
/// `d = 8 (1 - cos p)`: each line moved in by `d`, the arc's radius `10 - d`, the arc's offset
/// ending where it meets the side's (the crossing on the arc's side of its end) and the
/// corners' offsets their lines' crossings. That section's area is exact (a polygon and one
/// circular segment); the volume is its integral over `p` (smooth in `p`, composite Simpson;
/// its 2000- and 200000-panel sums agree to 7e-11) plus the 2 below the rounds.
fn truth() -> f64 {
    let len = 436.0_f64.sqrt();
    let (u, n) = ((-20.0 / len, -6.0 / len), (6.0 / len, -20.0 / len));
    let area = |d: f64| {
        let r = 10.0 - d;
        let off = 200.0 / len - d;
        let w = (r * r - off * off).sqrt();
        let cross = (20.0 - off * n.0 - w * u.0, 20.0 - off * n.1 - w * u.1);
        let pts = [
            (d, d),
            (30.0 - d, d),
            (30.0 - d, 20.0),
            cross,
            (d, 30.0 + (d - (d - 20.0) * n.0) / n.1),
        ];
        let twice: f64 = (0..5)
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % 5]);
                a.0 * b.1 - b.0 * a.1
            })
            .sum();
        let alpha = fmath::atan2(cross.1 - 20.0, cross.0 - 20.0);
        0.5 * twice + 0.5 * r * r * (alpha - fmath::sin(alpha))
    };
    let f = |p: f64| area(8.0 * (1.0 - fmath::cos(p))) * 8.0 * fmath::cos(p);
    let steps = 2000;
    let h = core::f64::consts::FRAC_PI_2 / f64::from(steps);
    let sum: f64 = (0..=steps)
        .map(|i| {
            let wt = if i == 0 || i == steps {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            wt * f(h * f64::from(i))
        })
        .sum();
    2.0 * area(0.0) + sum * h / 3.0
}

fn nearest(b: &Brep, p: Point3) -> f64 {
    b.vertices()
        .map(|v| (v.point() - p).length())
        .fold(f64::INFINITY, f64::min)
}

#[test]
fn a_round_on_an_arc_shorter_than_its_diameter_meets_the_next_side_at_its_own_crossing() {
    let body = part();
    let truth = truth();
    // the pin builds 6846.984561635 (#17511's body), 12 faces
    assert!((truth - 6_846.984_561_635).abs() < 1e-8, "{truth}");
    for order in [[1, 2, 3, 4, 0], [0, 1, 2, 3, 4], [4, 3, 2, 1, 0]] {
        let b = rounded(&body, order).unwrap_or_else(|e| panic!("{order:?}: {e}"));
        let after = mass(&b);
        assert!(
            (after - truth).abs() < 1e-9 * truth,
            "{order:?}: {after} {truth}"
        );
        assert_eq!(b.faces().count(), 12, "{order:?}");
        // on the arc's side of its end (x > 20): a vertex; past it: none
        let near = nearest(&b, crossing(-1.0));
        assert!(near < 1e-6, "{order:?}: {near}");
        let far = nearest(&b, crossing(1.0));
        assert!(far > 1.0, "{order:?}: {far}");
        // where both side rails leave across the upright edge
        let side = nearest(&b, Point3::new(20.0, 30.0, 2.0));
        assert!(side < 1e-6, "{order:?}: {side}");
    }
}
