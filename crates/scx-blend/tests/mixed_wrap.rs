// Written for solidcorex. Apache-2.0.
//! A convex round wrapped around a concave one at a mixed corner (row `BL32`), against
//! closed forms. The L-block is the foot `[0, 20] x [0, 10] x [0, 6]` joined with the upright
//! `[0, 6] x [0, 10] x [0, 20]`. Its concave edge along y at x = z = 6 meets, at the end face
//! y = 0, the convex edges up the upright and along the foot. All three are rounded to `r`.
//!
//! The concave round is a quarter cylinder about x = z = 6 + r; it leaves on y = 0 a quarter
//! circle tangent to both convex edges, so they and it are one tangent chain. Rounded one
//! after another, the convex round runs along that whole chain: a quarter cylinder along each
//! straight part (each `14 - r` long) and a quarter of a torus about the concave round's axis
//! around the arc, of major radius `2 r` and minor `r`.
//!
//! Truth (Pappus): the concave round adds its corner section `A = (1 - π/4) r²` over the
//! block's depth 10; the convex round takes `A` off both straight parts, and off the arc
//! `(π/2) (r + d) A`, where `d = r (10 - 3π) / (12 - 3π)` is the section's centroid's
//! distance from its corner, toward the concave axis's far side. The body is
//! `2040 + 10 A - 2 (14 - r) A - (π/2) (r + d) A` (brep-bench `l-block-end-mixed-corner` at
//! r = 2).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, PI};

use scx_blend::{BlendAsk, Blended, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The L-block: its profile in the xz plane, run from y = 0 to y = 10.
fn l_block() -> Brep {
    let doc = Document::default();
    let pts = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 6.0],
        [6.0, 6.0],
        [6.0, 20.0],
        [0.0, 20.0],
    ];
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // local x along x, local y along z, so the run (local z) is along -y
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::extrude(&region, &frame, Span::new(mm(-10.0), mm(0.0)), &doc)
        .unwrap()
        .body
}

/// The edge whose curve passes nearest `q` at its middle.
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

fn ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Blended {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx).unwrap()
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

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// The body's volume in closed form (the module docs).
fn truth(r: f64) -> f64 {
    let a = (1.0 - FRAC_PI_4) * r * r;
    let d = r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    2040.0 + 10.0 * a - 2.0 * (14.0 - r) * a - FRAC_PI_2 * (r + d) * a
}

/// The concave edge and the two convex edges at (6, 0, 6).
fn three(body: &Brep) -> [EdgeId; 3] {
    [p(6.0, 5.0, 6.0), p(6.0, 0.0, 13.0), p(13.0, 0.0, 6.0)].map(|q| edge_at(body, q))
}

/// The torus faces of `b`, as (centre, major, minor).
fn tori(b: &Brep) -> Vec<(Point3, f64, f64)> {
    b.faces()
        .filter_map(|f| match f.surface() {
            Surface::Torus(t) => Some((t.frame().origin(), t.major().mm(), t.minor().mm())),
            _ => None,
        })
        .collect()
}

#[test]
fn the_manifest_value_is_the_closed_form_at_r_2() {
    // brep-bench's own value for l-block-end-mixed-corner
    close(truth(2.0), 2_024.683_159_826_111);
}

#[test]
fn the_convex_round_wraps_around_the_concave_one() {
    let body = l_block();
    close(vol(&body), 2040.0);
    for r in [1.0, 2.0, 3.0] {
        let got = run(&body, &[ask(three(&body).to_vec(), r)]);
        let b = &got.done.body;
        sound(b);
        close(vol(b), truth(r));
        // one torus about the concave round's axis, at the round's centre plane y = r
        let t = tori(b);
        assert_eq!(t.len(), 1, "r {r}: {t:?}");
        let (c, major, minor) = t[0];
        assert!((c - p(6.0 + r, r, 6.0 + r)).length() < 1e-9, "r {r}: {c:?}");
        close(major, 2.0 * r);
        close(minor, r);
        // a repeat is bit-equal
        let again = run(&body, &[ask(three(&body).to_vec(), r)]);
        assert_eq!(
            scx_record::encode(b).unwrap(),
            scx_record::encode(&again.done.body).unwrap()
        );
        // every face is named by the one ask; three by the asked edges, the wrap by the arc
        // the concave pass made, which the input body does not have, or, where a rail leaves its
        // face past the corner (at r 2) and the ball is rolled round it (row `PF7525`), by the
        // convex edge the arc runs on from
        let asked = three(&body);
        assert_eq!(got.made.len(), 4, "r {r}");
        assert!(got.made.iter().all(|m| m.ask() == 0));
        let (of_input, made): (Vec<_>, Vec<_>) =
            got.made.iter().partition(|m| asked.contains(&m.edge()));
        for e in asked {
            assert!(of_input.iter().any(|m| m.edge() == e), "r {r}");
        }
        if let [arc] = made.as_slice() {
            assert!(body.edge(arc.edge()).is_none(), "r {r}");
        } else {
            assert!(made.is_empty(), "r {r}");
            let of_k = of_input.iter().filter(|m| m.edge() == asked[0]).count();
            assert_eq!(of_k, 1, "r {r}: the arc is a convex edge's");
        }
    }
}

#[test]
fn one_call_builds_what_two_calls_one_after_another_build() {
    let body = l_block();
    let r = 2.0;
    let [concave, up, foot] = three(&body);
    let once = run(&body, &[ask(vec![concave, up, foot], r)]).done.body;
    let first = run(&body, &[ask(vec![concave], r)]).done.body;
    let s = r * FRAC_1_SQRT_2;
    let chain = [
        p(6.0, 0.0, 14.0),
        p(6.0 + r - s, 0.0, 6.0 + r - s),
        p(14.0, 0.0, 6.0),
    ]
    .map(|q| edge_at(&first, q));
    let second = run(&first, &[ask(chain.to_vec(), r)]).done.body;
    sound(&second);
    close(vol(&once), vol(&second));
    close(vol(&second), truth(r));
}

#[test]
fn convex_rounds_of_two_asks_of_one_size_wrap_too() {
    let body = l_block();
    let [concave, up, foot] = three(&body);
    let b = run(&body, &[ask(vec![concave, up], 2.0), ask(vec![foot], 2.0)])
        .done
        .body;
    sound(&b);
    close(vol(&b), truth(2.0));
    assert_eq!(tori(&b).len(), 1);
}
