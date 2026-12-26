// Written for solidcorex. Apache-2.0.
//! [`flush_contact`] of two bodies whose cubic walls run side by side a constant gap apart
//! (PR #541): walls proved apart are not reported, and the proof's work is bounded, whatever the
//! gap. Truth by hand: the wall of `b` is `a`'s moved by the gap along `x`, so nowhere nearer
//! than the gap times the cosine of the wall's steepest lean.
#![allow(clippy::unwrap_used)]

use scx_bodyq::{FlushDoubt, flush_contact};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn made(sides: Vec<Segment>) -> Brep {
    let d = Document::default();
    let region = Region::new(sides, vec![], d.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

/// `a` has a cubic wall from `(0, 0)` to `(0, 4)` and a lip over it along `y = 4`; `b` stands under
/// the lip, flush with it over `9 - gap` by 10, its cubic wall `gap` from `a`'s.
fn side_by_side(gap: f64) -> [Brep; 2] {
    let p = Point2::new;
    let a = made(vec![
        Segment::line(p(-5.0, 0.0), p(0.0, 0.0)),
        Segment::cubic(p(0.0, 0.0), p(1.0, 1.0), p(-1.0, 3.0), p(0.0, 4.0)),
        Segment::line(p(0.0, 4.0), p(10.0, 4.0)),
        Segment::line(p(10.0, 4.0), p(10.0, 6.0)),
        Segment::line(p(10.0, 6.0), p(-5.0, 6.0)),
        Segment::line(p(-5.0, 6.0), p(-5.0, 0.0)),
    ]);
    let b = made(vec![
        Segment::line(p(gap, 0.0), p(9.0, 0.0)),
        Segment::line(p(9.0, 0.0), p(9.0, 4.0)),
        Segment::line(p(9.0, 4.0), p(gap, 4.0)),
        Segment::cubic(
            p(gap, 4.0),
            p(gap - 1.0, 3.0),
            p(gap + 1.0, 1.0),
            p(gap, 0.0),
        ),
    ]);
    [a, b]
}

/// Whether the two cubic walls are left unsettled, the flush area, and the work.
fn asked(gap: f64) -> (bool, f64, u64) {
    let [a, b] = side_by_side(gap);
    let mut spent = Budget::unlimited();
    let f = flush_contact(&a, &b, &mut spent, &Stop::new()).unwrap();
    let flat = |s: &Surface| matches!(s, Surface::Plane(_));
    let walls = f.unsettled.iter().any(|u| {
        assert_eq!(u.why, FlushDoubt::Surface);
        !flat(a.face(u.a).unwrap().surface()) && !flat(b.face(u.b).unwrap().surface())
    });
    (walls, f.flush.iter().map(|x| x.area).sum(), spent.used())
}

#[test]
fn cubic_walls_side_by_side_are_told_apart_or_left_unsettled_in_bounded_work() {
    for (gap, left) in [(1.0, false), (0.1, false), (1e-4, true), (0.0, true)] {
        let (walls, area, used) = asked(gap);
        assert_eq!(walls, left, "{gap}");
        assert!((area - 10.0 * (9.0 - gap)).abs() <= 1e-6, "{gap}: {area}");
        // (at 1e-4 the proof itself takes over 20 million units)
        assert!(used < 1 << 21, "{gap}: {used} units");
    }
}
