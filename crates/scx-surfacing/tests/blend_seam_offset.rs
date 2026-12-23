// Written for solidcorex. Apache-2.0.
//! The offset of a blend round two closed rims (row PF7151).
//!
//! Two coaxial rims of radius 8, 10 apart, the lower of two half circles whose centres stand 1e-6 apart.
//! The blend is the closed cubic through 41 stations round each (the pin's `bridge_round`,
//! solidcore#3458), so the face crosses its seam without a crease, and its offset is the wall
//! at the moved radius.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, Undecided};
use scx_make::{EndOrder, SectionFrame, nurbs_sheet, section_blend_closed};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::offset_sheets;

/// How far apart the axes of the tube's two halves stand.
const GAP: f64 = 1e-6;

/// The angle the upper rim's stations start at: 8.1e-4 along the rim from the lower's.
const UPPER_START: f64 = 1.011_8e-4;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn station(x: f64, y: f64, z: f64, up: f64) -> SectionFrame {
    let mut f = SectionFrame::at(Point3::new(x, y, z));
    f.leave = Vec3::new(0.0, 0.0, up);
    f
}

/// The blend, its axis at `x`: 41 stations round each rim, the last on the first.
fn blend(x: f64) -> Brep {
    let total = 16.0 * PI + 2.0 * GAP;
    let lower = (0..=40_u32)
        .map(|k| {
            let s = total * f64::from(k % 40) / 40.0;
            // a station in the gap between the arcs is read at the end of the one before
            let (c, a) = if s <= 8.0 * PI + GAP {
                (GAP, (s / 8.0).min(PI))
            } else {
                (0.0, (s - GAP) / 8.0)
            };
            station(x + c + 8.0 * cos(a), 8.0 * sin(a), 10.0, 1.0)
        })
        .collect();
    let upper = (0..=40_u32)
        .map(|k| {
            let a = UPPER_START + 2.0 * PI * f64::from(k % 40) / 40.0;
            station(x + 8.0 * cos(a), 8.0 * sin(a), 20.0, -1.0)
        })
        .collect();
    let made = section_blend_closed(&[lower, upper], [EndOrder::G1; 2], [0.0; 2]).unwrap();
    // the net's first parameter runs along the rims
    with_cx(|cx| nurbs_sheet(made.surface.swapped(), None, cx))
        .unwrap()
        .body
}

/// Each distance both ways: one face, its seam and two rims, nothing raised, Full clean. The
/// blend's rows are closed curves with no crease, so a wall `10` high over them gains
/// `2 pi d 10` (the turning of a closed convex curve); it leans by at most 8.1e-5 rad (the
/// rims' starts 8.1e-4 apart), which its area feels squared, under 4e-6. The pin's
/// areas, 503.911033, 501.397762, 534.070289 and 471.238506, are within 4e-5 of these.
fn offsets(x: f64) {
    let b = blend(x);
    let base = area_of(&b);
    assert!((base - 502.654_397_2).abs() < 1e-5, "the blend: {base}");
    for d in [0.02, -0.02, 0.5, -0.5] {
        let face = b.faces().next().unwrap().id();
        let o = with_cx(|cx| offset_sheets(&b, &[(face, Length::from_mm(d))], 0.01, cx))
            .unwrap_or_else(|e| panic!("x {x} d {d}: {e:?}"));
        let made = &o.done.body;
        assert_eq!((made.faces().count(), made.edges().count()), (1, 3), "{d}");
        let (got, want) = (area_of(made), base + 20.0 * PI * d);
        assert!(
            (got - want).abs() < 5e-6,
            "x {x} d {d}: {got} against {want}"
        );
        assert!(o.done.report.raised.is_empty(), "{d}: {:?}", o.done.report);
        let r = with_cx(|cx| scx_check::check(made, cx, Scope::Full).unwrap());
        assert!(r.is_clean(), "x {x} d {d}: {r:?}");
    }
}

#[test]
fn a_blend_between_two_closed_rims_offsets_both_ways() {
    offsets(0.0);
}

/// The seam's two uses lie on an offset surface, whose own partials have no enclosure: the
/// order of its fins is read from the base's normal, all along the edge.
#[test]
fn the_order_of_the_two_sides_of_an_offset_s_seam_is_decided() {
    let b = blend(0.0);
    let face = b.faces().next().unwrap().id();
    let o = with_cx(|cx| offset_sheets(&b, &[(face, Length::from_mm(0.02))], 0.01, cx)).unwrap();
    let made = &o.done.body;
    let mut seams = made.edges().filter(|e| e.fins().count() == 2);
    let seam = seams.next().unwrap().id();
    assert!(seams.next().is_none());
    let r = with_cx(|cx| scx_check::check(made, cx, Scope::Full).unwrap());
    let open: Vec<_> = (r.undecided.iter())
        .filter(|u| matches!(u, Undecided::RadialOrder { edge, .. } if *edge == seam))
        .collect();
    assert!(open.is_empty(), "{open:?}");
}

/// The same 2000 mm out, where an enclosure taken about the world's origin is hundreds of
/// times wider and the rims' fits on the offset did not end in minutes.
#[test]
fn a_blend_between_two_closed_rims_offsets_far_from_the_origin() {
    offsets(2000.0);
}
