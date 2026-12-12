// Written for solidcorex. Apache-2.0.
//! SolidCraft's trim of a sheet by a slot swept through it (batch B28 of row PF3018), restated
//! on [`trim`] with the sheets made by `scx-make` (here, since `scx-boolean` cannot reach the
//! makers). The expected areas are closed forms.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;
use scx_num::fmath;

use core::f64::consts::PI;

use common::{doc, mm, plain, rel, total_area, with_cx};
use scx_boolean::trim;
use scx_brep::Brep;
use scx_brep::op::PlainCx;
use scx_make::{Span, extrude_sheet};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Segment};

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// `chain` in `frame`'s x, y plane swept along its normal from `a` to `b`.
fn walls_in(frame: &Frame, chain: Vec<Segment>, a: f64, b: f64) -> Brep {
    let profile = Polycurve::new(chain, doc().resolution()).unwrap();
    extrude_sheet(
        &profile,
        frame,
        Span::new(mm(a), mm(b)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn kept(target: &Brep, tool: &Brep, keep: &[Point3]) -> Brep {
    with_cx(|cx| trim(target, tool, keep, cx))
        .unwrap_or_else(|e| panic!("{keep:?}: {e}"))
        .body
}

/// SolidCraft's `a_slot_projected_onto_a_cylinder` (`crates/kernel-solidcore/src/
/// surface_trim.rs`): the slot |x| <= 3 (a straight run z = 12 to 28 and round ends) drawn in
/// the xz plane and swept along y through a half cylinder (radius 10 about z, y >= 0, 40
/// high). The piece inside it is the integral of `R / sqrt(R^2 - x^2) dx dz` over the slot:
/// the run `16 * 2R asin(3/R)`, the two round ends (Simpson's rule on 4000 pieces) one disc;
/// the piece outside is the rest of `10 pi * 40`.
#[test]
fn a_slot_projected_onto_a_cylinder() {
    let r: f64 = 10.0;
    let half = walls_in(
        &plain(),
        vec![Segment::arc(
            p2(0.0, 0.0),
            p2(r, 0.0),
            p2(-r, 0.0),
            Sense::Forward,
        )],
        0.0,
        40.0,
    );
    let a: f64 = 3.0;
    let slot = vec![
        Segment::line(p2(a, 12.0), p2(a, 28.0)),
        Segment::arc(p2(0.0, 28.0), p2(a, 28.0), p2(-a, 28.0), Sense::Forward),
        Segment::line(p2(-a, 28.0), p2(-a, 12.0)),
        Segment::arc(p2(0.0, 12.0), p2(-a, 12.0), p2(a, 12.0), Sense::Forward),
    ];
    // The xz plane: x along x, y along z.
    let front = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let tool = walls_in(&front, slot, -20.0, 20.0);
    // The round ends: x = a sin phi, the disc's height 2a cos phi, dx = a cos phi dphi.
    let n = 4000;
    let f = |phi: f64| {
        2.0 * a * a * fmath::powi(fmath::cos(phi), 2) * r
            / (r * r - fmath::powi(a * fmath::sin(phi), 2)).sqrt()
    };
    let h = PI / f64::from(n);
    let ends = (0..=n)
        .map(|k| {
            let w = if k == 0 || k == n {
                1.0
            } else if k % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * f(-PI / 2.0 + h * f64::from(k))
        })
        .sum::<f64>()
        * h
        / 3.0;
    let inside = 16.0 * 2.0 * r * fmath::asin(a / r) + ends;
    let in_slot = kept(&half, &tool, &[Point3::new(0.0, r, 20.0)]);
    assert!(
        rel(total_area(&in_slot), inside) < 1e-6,
        "{} vs {inside}",
        total_area(&in_slot)
    );
    let rest = kept(
        &half,
        &tool,
        &[Point3::new(r * fmath::cos(0.3), r * fmath::sin(0.3), 20.0)],
    );
    let all = PI * r * 40.0;
    assert!(
        rel(total_area(&rest), all - inside) < 1e-6,
        "{} vs {}",
        total_area(&rest),
        all - inside
    );
}

/// SolidCraft's `a_hole_of_one_closed_edge_is_classified` (`crates/kernel-solidcore/src/
/// smooth_edges.rs`), its kernel part: a 20 mm square sheet trimmed by a radius 4 circle
/// swept through it, keeping the outside, has a hole whose loop is one closed edge (its start
/// and end one vertex), and the area `400 - 16 pi`. SolidCraft's display classification of
/// the mesh's edges as smooth or sharp is the app's: not restated.
#[test]
fn a_hole_of_one_closed_edge_is_cut() {
    let corners = [
        p2(-10.0, -10.0),
        p2(10.0, -10.0),
        p2(10.0, 10.0),
        p2(-10.0, 10.0),
    ];
    let outer = (0..4)
        .map(|i| Segment::line(corners[i % 4], corners[(i + 1) % 4]))
        .collect();
    let region = scx_planar::Region::new(outer, vec![], doc().resolution()).unwrap();
    let square = with_cx(|cx| scx_make::sheet(&[region], &plain(), cx))
        .unwrap()
        .body;
    let ring = walls_in(
        &plain(),
        vec![Segment::circle(p2(0.0, 0.0), 4.0, Sense::Forward)],
        -1.0,
        1.0,
    );
    let holed = kept(&square, &ring, &[Point3::new(9.0, 9.0, 0.0)]);
    assert!(
        holed.edges().any(|e| e.start().id() == e.end().id()),
        "a closed edge"
    );
    let want = 400.0 - 16.0 * PI;
    assert!(
        rel(total_area(&holed), want) < 1e-9,
        "{} vs {want}",
        total_area(&holed)
    );
}
