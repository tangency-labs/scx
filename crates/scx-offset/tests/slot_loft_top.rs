// Written for solidcorex. Apache-2.0.
//! A loft from a circle up to a slot, shelled open at the slot (the pin's #38766, row `PF8954`):
//! its walls lean in, so the cavity's edges reach the open plane past the moved ends of the
//! loft's rulings, on the walls run on past the loft. The walls narrow there and are continued
//! less far than their margin, and the edges stopped short of the plane.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::Brep;
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_num::domain::ParamDomain;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_offset::{Join, shell};
use scx_planar::Segment;
use scx_surface::Surface;

use crate::sc_b11::{at, circle, face_at, mm, sound, vol, with_cx};
use crate::touching_hollows::turned;

/// A circle of radius `r` lofted `height` up to a slot `2 l` long between the middles of its ends
/// of radius `h`.
fn neck(r: f64, [l, h]: [f64; 2], height: f64) -> Brep {
    let pt = Point2::new;
    let slot = vec![
        Segment::arc(pt(l, 0.0), pt(l, -h), pt(l, h), Sense::Forward),
        Segment::line(pt(l, h), pt(-l, h)),
        Segment::arc(pt(-l, 0.0), pt(-l, h), pt(-l, -h), Sense::Forward),
        Segment::line(pt(-l, -h), pt(l, -h)),
    ];
    let low = Section::new(at([0.0; 3]), circle([0.0; 2], r)).with_joins(vec![false]);
    let high = Section::new(at([0.0, 0.0, height]), slot).with_joins(vec![false; 4]);
    with_cx(|cx| {
        loft(&[low, high], &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body
    })
}

/// Volume between the heights `z` inside the walls of `b` moved in by `t`. A wall is ruled, so
/// it is known from its two ends, past them too: `P(u, v)`, linear in `v`, and the moved wall is
/// `P - t n`. At each height, `v` is solved on every ruling and the section's area read
/// off the closed polygon through the points, at two counts, extrapolated.
fn inside(b: &Brep, height: f64, t: f64, z: [f64; 2]) -> f64 {
    let walls: Vec<_> = b
        .faces()
        .filter_map(|f| match (f.surface(), f.surface().domain().u) {
            (s @ Surface::Nurbs(_), ParamDomain::Bounded(u)) => Some((s.clone(), u)),
            _ => None,
        })
        .collect();
    assert_eq!(walls.len(), 4);
    let point = |s: &Surface, u: f64, z: f64| -> Point3 {
        let end = |v: f64| {
            let j = s.jet::<1>(Point2::new(u, v), [Approach::Below; 2]);
            (s.point(Point2::new(u, v)), j.get(1, 0).unwrap())
        };
        let ((p0, d0), (p1, d1)) = (end(0.0), end(1.0));
        let mut v = z / height;
        let mut q = p0;
        for _ in 0..12 {
            let p = p0 + (p1 - p0) * v;
            let n: Vec3 = (d0 + (d1 - d0) * v).cross(p1 - p0);
            let n = n * (1.0 / n.length());
            let n = if n.x * p.x + n.y * p.y < 0.0 { -n } else { n };
            q = p - n * t;
            v += (z - q.z) / height;
        }
        q
    };
    let area = |z: f64, n: u32| -> f64 {
        walls
            .iter()
            .map(|(s, d)| {
                let at = |i: u32| {
                    let k = f64::from(i) / f64::from(n);
                    point(s, d.min() + (d.max() - d.min()) * k, z)
                };
                let on: Vec<Point3> = (0..=n).map(at).collect();
                let sum: f64 = on
                    .windows(2)
                    .map(|w| 0.5 * (w[0].x * w[1].y - w[1].x * w[0].y))
                    .sum();
                sum.abs()
            })
            .sum()
    };
    // Gauss's four points on each half of the height
    let gauss = [
        (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
    ];
    let half = 0.25 * (z[1] - z[0]);
    let mut sum = 0.0;
    for mid in [z[0] + half, z[1] - half] {
        for (x, w) in gauss {
            for x in [-x, x] {
                let h = mid + half * x;
                sum += w * half * (4.0 * area(h, 480) - area(h, 240)) / 3.0;
            }
        }
    }
    sum
}

/// [`neck`] shelled `t` open at the slot, and at the circle too where `both`, upright and turned,
/// against the moved walls' own volume. The full check of the turned body must be clean only
/// where `decided`; upright it always must.
fn holds(r: f64, slot: [f64; 2], height: f64, t: f64, [both, decided]: [bool; 2]) {
    let b = neck(r, slot, height);
    let solid = inside(&b, height, 0.0, [0.0, height]);
    let v = vol(&b);
    assert!((v - solid).abs() < 1e-6 * v, "the loft: {v} {solid}");
    let floor = if both { 0.0 } else { t };
    let want = solid - inside(&b, height, t, [floor, height]);
    let mut open = vec![face_at(&b, [0.1, 0.1, height])];
    open.extend(both.then(|| face_at(&b, [0.1, 0.1, 0.0])));
    for (b, checked) in [(turned(&b), decided), (b, true)] {
        let got = with_cx(|cx| shell(&b, &open, mm(-t), Join::Extend, cx)).unwrap();
        let v = vol(&got.body);
        assert!((v - want).abs() < 2e-6 * want, "{v} against {want}");
        if checked {
            sound("a loft open at its slot", &got.body);
        }
    }
}

#[test]
fn a_loft_that_narrows_to_a_slot_is_shelled_open_at_the_slot() {
    holds(10.0, [5.0, 5.0], 10.0, 1.5, [false, true]);
}

/// Turned, the volume is right, and the full check leaves two pairs of walls undecided
/// (`SsiRefused`, `Untraced`), with no finding: a gap of the check, row `PF9304`.
#[test]
fn a_thin_wall_on_a_loft_that_narrows_to_a_slot_is_shelled_open_at_the_slot() {
    holds(11.5, [4.0, 6.0], 6.5, 0.2, [false, false]);
}

#[test]
fn a_loft_that_narrows_to_a_slot_is_shelled_open_at_both_ends() {
    holds(10.0, [5.0, 5.0], 10.0, 1.5, [true, true]);
}
