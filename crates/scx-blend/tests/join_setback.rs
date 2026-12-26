// Written for solidcorex. Apache-2.0.
//! A join of unequal rounds set back and filled (row `BL14e`'s truth). The prism over the
//! square `[0, 10]²` with a vertex at `(5, 0)` has its top front edge split at `(5, 0, 10)`
//! into `a` (x below 5) and `b`, its front face split there by a vertical seam. Rounds `r_a`
//! and `r_b` along them both stop at `s = 1.5 max(r_a, r_b)` from the joint (or at asked
//! setbacks `s_a`, `s_b` within a ratio of 3, row `BL14f`, the box below then
//! `[5 − s_a, 5 + s_b]` along x), and the hole between their sections is filled. Between planes meeting square, each round takes
//! `r² (1 − π/4)` off its straight run `5 − s`; inside the box `[5 − s, 5 + s] × [0, R] ×
//! [10 − R, 10]` (`R` the larger radius) the fill takes some of the edge and leaves some, so
//!
//! `V₀ − 2 s R² < V < V₀`, `V₀ = 1000 − (1 − π/4)(r_a² + r_b²)(5 − s)`.
//!
//! The body is a solid that passes the check, every side of the fill is proved G0 (and G1
//! by its certificate where it holds), the seam ends at the spring's middle
//! `(5, 0, 10 − (r_a + r_b)/2)`, and a second run is bit equal. The fill has no closed form,
//! so nothing tighter is claimed.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_4;

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError, SetBack, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_surface::certificate::SpanBound;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The prism over `[0, 10]²` with a vertex at `(5, 0)`, height 10.
fn split_prism() -> Brep {
    let doc = Document::default();
    let q = |x, y| Point2::new(x, y);
    let segs = vec![
        Segment::line(q(0.0, 0.0), q(5.0, 0.0)),
        Segment::line(q(5.0, 0.0), q(10.0, 0.0)),
        Segment::line(q(10.0, 0.0), q(10.0, 10.0)),
        Segment::line(q(10.0, 10.0), q(0.0, 10.0)),
        Segment::line(q(0.0, 10.0), q(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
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

/// The two halves of the top front edge.
fn halves(body: &Brep) -> [EdgeId; 2] {
    [p(2.5, 0.0, 10.0), p(7.5, 0.0, 10.0)].map(|q| edge_at(body, q))
}

fn ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn run(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, opts, &mut cx)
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

fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

/// Joins rounds `ra` and `rb` at their default setbacks and checks the result against the
/// bounds above; twice, bit equal.
fn joined(ra: f64, rb: f64) {
    let s = 1.5 * ra.max(rb);
    joined_at([ra, rb], [s, s], &BlendOptions::default());
}

/// Joins rounds `r` set back `s` under `opts` and checks the result against the bounds
/// above, with the box `[5 − s_a, 5 + s_b] × [0, R] × [10 − R, 10]`; twice, bit equal.
fn joined_at([ra, rb]: [f64; 2], [sa, sb]: [f64; 2], opts: &BlendOptions) {
    let body = split_prism();
    let [a, b] = halves(&body);
    let asks = [ask(vec![a], ra), ask(vec![b], rb)];
    let got = run(&body, &asks, opts).unwrap();
    let out = &got.done.body;
    sound(out);
    // the prism's seven faces, the two rounds and the fill's four faces
    assert_eq!(out.faces().len(), 13, "{ra} {rb}");
    assert_eq!(got.made.len(), 2);
    let fills = got.fills();
    let [fill] = fills.as_slice() else {
        panic!("{:?}", got.fills());
    };
    assert_eq!(fill.faces().len(), 4);
    assert_eq!(fill.sides().len(), 4);
    for side in fill.sides() {
        match side {
            SpanBound::Bounded(l) => assert!(l.mm() < 1e-9, "{ra} {rb}: {side:?}"),
            SpanBound::Unbounded => panic!("{ra} {rb}: unbounded"),
        }
    }
    // the seam now runs up to the front spring's middle
    let mid = 10.0 - 0.5 * (ra + rb);
    edge_at(out, p(5.0, 0.0, 0.5 * mid));
    let big = ra.max(rb);
    let upper = 1000.0 - (1.0 - FRAC_PI_4) * (ra * ra * (5.0 - sa) + rb * rb * (5.0 - sb));
    let lower = upper - (sa + sb) * big * big;
    let v = vol(out);
    assert!(lower < v && v < upper, "{ra} {rb}: {lower} < {v} < {upper}");
    let again = run(&body, &asks, opts).unwrap();
    assert_eq!(
        scx_record::encode(out).unwrap(),
        scx_record::encode(&again.done.body).unwrap()
    );
    assert_eq!(got.fills(), again.fills());
}

#[test]
fn unequal_rounds_at_a_join_are_set_back_and_filled() {
    joined(1.0, 2.0);
    joined(1.5, 0.5);
}

#[test]
fn unequal_asked_setbacks_at_a_seam_are_filled() {
    // the front spring's inner points move along the edge so its middle is on the seam
    let body = split_prism();
    let [a, b] = halves(&body);
    let asked = |edge, d| BlendOptions {
        setbacks: vec![SetBack {
            edge,
            vertex: None,
            distance: mm(d),
        }],
        ..BlendOptions::default()
    };
    joined_at([1.0, 2.0], [2.0, 3.0], &asked(a, 2.0));
    joined_at([1.5, 0.5], [2.25, 4.0], &asked(b, 4.0));
}

#[test]
fn a_seam_off_the_springs_middle_names_the_smaller_round() {
    // setbacks 3 apart or more: no shifted cubic keeps its middle on the seam
    let body = split_prism();
    let [a, b] = halves(&body);
    let opts = BlendOptions {
        setbacks: vec![SetBack {
            edge: a,
            vertex: None,
            distance: mm(1.0),
        }],
        ..BlendOptions::default()
    };
    let err = run(&body, &[ask(vec![a], 1.0), ask(vec![b], 2.0)], &opts).unwrap_err();
    // named by the size that builds: the larger round too large, the smaller its fit (row
    // PF1137, the pin's `join::unequal_blends`)
    assert!(
        matches!(err, InsertError::TooLarge { edge, fits, .. } if edge == b && fits == 1.0),
        "{err:?}"
    );
    assert_eq!(err.kind(), ErrorKind::Refused);
}
