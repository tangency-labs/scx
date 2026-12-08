// Written for solidcorex. Apache-2.0.
//! PF2394: cut-outs whose arc runs along a hole's circle. A plate with a round hole loses two
//! slots that run from the hole past the plate's edges; each slot's end is an arc of the hole's
//! circle, written from its centre and two points on it, so as a conic it is the hole's circle
//! only to rounding. The Subtract once halved that shared stretch to the resolution (work in
//! its length over the resolution: never returning at 1e-9) or refused it as undecided,
//! depending on the rounding; the arcs are now one circle at the resolution, cut only where an
//! end of one lies on the other. Every expected value is a closed form.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, UnitVec2};
use scx_planar::{Region, RegionOp, Segment, boolean, boolean_with_sources};

/// The hole's centre `(cx, 0)`, its radius, the slots' half width; the plate is
/// `[cx - hx, cx + hx] x [-hy, hy]` with `hx = 2r + 10`, `hy = r + 20`. Before PF2394 the
/// first ran out of any budget, the second and third were undecided.
const CASES: [(f64, f64, f64); 5] = [
    (50.0, 12.0, 1.5),
    (80.0, 7.5, 0.7),
    (50.0, 10.0, 1.3),
    (37.5, 12.0, 2.0),
    (80.0, 15.0, 1.3),
];

/// Work a few units for each pair of atoms; the halving took more than 2^32.
const WORK: u64 = 2_000;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn res(r: f64) -> Resolution {
    Resolution::new(Length::from_mm(r)).unwrap()
}

fn line(a: Point2, b: Point2) -> Segment {
    Segment::Line { start: a, end: b }
}

fn circle(cx: f64, r: f64, sense: Sense) -> Segment {
    Segment::Circle {
        centre: p(cx, 0.0),
        radius: r,
        seam: UnitVec2::X,
        sense,
    }
}

fn extents(r: f64) -> (f64, f64) {
    (2.0 * r + 10.0, r + 20.0)
}

fn plate(cx: f64, r: f64, res: Resolution) -> Region {
    let (hx, hy) = extents(r);
    let (x0, x1) = (cx - hx, cx + hx);
    Region::new(
        vec![
            line(p(x0, -hy), p(x1, -hy)),
            line(p(x1, -hy), p(x1, hy)),
            line(p(x1, hy), p(x0, hy)),
            line(p(x0, hy), p(x0, -hy)),
        ],
        vec![vec![circle(cx, r, Sense::Reversed)]],
        res,
    )
    .unwrap()
}

/// The slot of half width `w` from the hole to `y = s (hy + over)` (`s` 1 above, -1 below), its
/// end the hole's arc between the circle's points at `x = cx +- w`.
fn slot(cx: f64, r: f64, w: f64, s: f64, over: f64, res: Resolution) -> Region {
    let h = f64::sqrt(r * r - w * w);
    let (xl, xr) = (cx - w, cx + w);
    let (yc, ye) = (s * h, s * (extents(r).1 + over));
    let segs = vec![
        line(p(xl, ye), p(xl, yc)),
        Segment::Arc {
            centre: p(cx, 0.0),
            start: p(xl, yc),
            end: p(xr, yc),
            sense: if s > 0.0 {
                Sense::Reversed
            } else {
                Sense::Forward
            },
        },
        line(p(xr, yc), p(xr, ye)),
        line(p(xr, ye), p(xl, ye)),
    ];
    Region::new(segs, vec![], res).unwrap()
}

/// The area of one slot between the circle and `y = hy`: `2 w hy` less the circle's part
/// between `x = +-w` above the centre's line, `w sqrt(r^2 - w^2) + r^2 asin(w / r)`.
fn slot_area(r: f64, w: f64) -> f64 {
    let cap = w * f64::sqrt(r * r - w * w) + r * r * fmath::asin(w / r);
    2.0 * w * extents(r).1 - cap
}

fn close(got: f64, want: f64, what: &str) {
    assert!((got - want).abs() <= 1e-9 * want, "{what}: {got} vs {want}");
}

#[test]
fn slots_ending_on_a_hole_split_the_plate_in_bounded_work() {
    for (cx, r, w) in CASES {
        for rr in [1e-9, 1e-7] {
            let res = res(rr);
            let what = format!("cx {cx} r {r} w {w} res {rr}");
            let plate = plate(cx, r, res);
            let (up, down) = (
                slot(cx, r, w, 1.0, 5.0, res),
                slot(cx, r, w, -1.0, 5.0, res),
            );
            let (hx, hy) = extents(r);
            let want = 0.5 * (4.0 * hx * hy - PI * r * r - 2.0 * slot_area(r, w));
            let out = boolean_with_sources(
                &[&plate],
                &[&up, &down],
                RegionOp::Subtract,
                res,
                &mut Budget::new(WORK),
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(out.len(), 2, "{what}: the plate cut in two halves");
            for piece in &out {
                close(piece.region.area(), want, &what);
            }
            let plain = boolean(
                &[&plate],
                &[&up, &down],
                RegionOp::Subtract,
                res,
                &mut Budget::new(WORK),
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(plain.len(), 2, "{what}");
        }
    }
}

#[test]
fn a_slot_ending_on_a_disc_unites_with_it_in_bounded_work() {
    // The disc and one slot ending at the plate's edge: the keyhole, of the two areas.
    let res = res(1e-9);
    for (cx, r, w) in CASES {
        let disc = Region::new(vec![circle(cx, r, Sense::Forward)], vec![], res).unwrap();
        let up = slot(cx, r, w, 1.0, 0.0, res);
        let out = boolean(
            &[&disc],
            &[&up],
            RegionOp::Union,
            res,
            &mut Budget::new(WORK),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(out.len(), 1);
        close(
            out[0].region.area(),
            PI * r * r + slot_area(r, w),
            &format!("cx {cx} r {r} w {w}"),
        );
    }
}
