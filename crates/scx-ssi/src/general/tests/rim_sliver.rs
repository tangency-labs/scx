// Written for solidcorex. Apache-2.0.
//! A plane's short crossing beside a net's side, from the side to the corner (row PF7317): the
//! graph `z = f(x, y)` over the unit square, `f = (y - 1)(y - 0.9) + x (1 + y + x)`, is below
//! `z = 0` only between the side `x = 0` and the curve from `(0, 0.9)` to `(0, 1)`, at most
//! 1.3e-3 from that side. `f` is convex and grows with `x` everywhere, and its least point over the
//! square is `(0, 0.95)`. As the flat of a slanted cylinder's round meets the round's band beside
//! the band's own seam.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::super::intersect;
use super::frame;
use crate::error::SsiError;

fn height(x: f64, y: f64) -> f64 {
    (y - 1.0) * (y - 0.9) + x * (1.0 + y + x)
}

/// The graph as one biquadratic patch over the unit square; `turn`'s bits reverse the first
/// parameter, reverse the second, and exchange the two.
fn graph(turn: usize) -> Surface {
    let kv = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    // The Bezier coefficients of t and t^2 over [0, 1].
    let (lin, sq) = ([0.0, 0.5, 1.0], [0.0, 0.0, 1.0]);
    let mut points = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let (p, q) = if turn & 4 == 0 { (i, j) } else { (j, i) };
            let p = if turn & 1 == 0 { p } else { 2 - p };
            let q = if turn & 2 == 0 { q } else { 2 - q };
            let (x, xx, y, yy) = (lin[p], sq[p], lin[q], sq[q]);
            points.push([x, y, yy - 1.9 * y + 0.9 + x + x * y + xx]);
        }
    }
    let net = Net::new(3, 3, points).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(kv(), kv(), net, None).unwrap()))
}

#[test]
fn a_crossing_from_a_side_to_its_corner_is_a_branch() {
    let plane = Surface::Plane(Plane::new(frame(
        [0.0; 3],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    )));
    let on_plane = Extent2d::from_bounds(-4.0, -4.0, 4.0, 4.0).unwrap();
    let on_net = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let acc = [Accuracy::new(Length::from_mm(0.0)).unwrap(); 2];
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    for turn in 0..8 {
        let net = graph(turn);
        for flip in [false, true] {
            let (a, ae, b, be) = if flip {
                (&net, &on_net, &plane, &on_plane)
            } else {
                (&plane, &on_plane, &net, &on_net)
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let bar = Length::from_mm(5e-6);
            let t = intersect(a, ae, b, be, acc, res, bar, &mut budget, &stop)
                .unwrap_or_else(|e| panic!("{turn} {flip}: {e:?}"));
            assert_eq!(t.branches.len(), 1, "{turn} {flip}: {:?}", t.touches);
            let curve = &t.branches[0].curve;
            let d = curve.domain();
            let at = |k: u32| {
                let s = d.min() + (d.max() - d.min()) * f64::from(k) / 100.0;
                curve.point(s, Approach::Above).unwrap()
            };
            for p in (0..=100).map(at) {
                assert!(p[2].abs() <= 1e-5, "{turn} {flip}: {p:?} off the plane");
                let off = height(p[0], p[1]).abs();
                assert!(off <= 2e-5, "{turn} {flip}: {p:?} off the graph by {off}");
            }
            let mut ends = [at(0)[1], at(100)[1]];
            ends.sort_by(f64::total_cmp);
            assert!(
                (ends[0] - 0.9).abs() <= 1e-4 && (ends[1] - 1.0).abs() <= 1e-4,
                "{turn} {flip}: {ends:?}"
            );
        }
    }
}

/// A shallow bowl of depth 4e-10 resting on the rim of its own patch: `z = 0.001 x + 5000 (x^2 +
/// y^2) - 4e-10` over `x` in `[0, 1e-4]`, `y` in `[-5e-5, 5e-5]`, as one biquadratic patch. Its least
/// point is `(0, 0)`, on the side `x = 0` it falls out across, and it meets `z = 0` along a short arc
/// from `(0, -2.8e-7)` over `(2e-7, 0)` to `(0, 2.8e-7)`.
fn bowl() -> Surface {
    let kv = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let (lin, sq) = ([0.0, 0.5, 1.0], [0.0, 0.0, 1.0]);
    let mut points = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let (p, pp, q, qq) = (lin[i], sq[i], lin[j], sq[j]);
            let z = 1e-7 * p + 5e-5 * (pp + qq - q + 0.25) - 4e-10;
            points.push([1e-4 * p, 1e-4 * (q - 0.5), z]);
        }
    }
    let net = Net::new(3, 3, points).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(kv(), kv(), net, None).unwrap()))
}

/// The bowl against the plane `z = 0` cut to `x >= from`: `Ok` with every point answered, or the
/// refusal.
fn bowl_on_plane(from: f64, flip: bool) -> Result<Vec<[f64; 3]>, SsiError> {
    let net = bowl();
    let plane = Surface::Plane(Plane::new(frame(
        [0.0; 3],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    )));
    let on_plane = Extent2d::from_bounds(from, -4.0, 4.0, 4.0).unwrap();
    let on_net = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let acc = [Accuracy::new(Length::from_mm(0.0)).unwrap(); 2];
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let (a, ae, b, be) = if flip {
        (&net, &on_net, &plane, &on_plane)
    } else {
        (&plane, &on_plane, &net, &on_net)
    };
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let bar = Length::from_mm(5e-6);
    let t = intersect(a, ae, b, be, acc, res, bar, &mut budget, &stop)?;
    let mut points: Vec<[f64; 3]> = t
        .touches
        .iter()
        .map(|t| [t.point.x, t.point.y, t.point.z])
        .collect();
    for b in &t.branches {
        points.push(
            b.curve
                .point(b.curve.domain().mid(), Approach::Above)
                .unwrap(),
        );
    }
    Ok(points)
}

/// The plane's face starts at `x = 1e-7`, past the bowl's least point and short of the far end of
/// the arc: `(2e-7, 0, 0)` is on both faces. The contact is answered there or refused, never
/// dropped because the least point's own foot is off the face.
#[test]
fn a_contact_whose_least_point_is_off_the_face_is_not_dropped_whole() {
    for flip in [false, true] {
        match bowl_on_plane(1e-7, flip) {
            Err(SsiError::Unresolved { .. }) => {}
            Err(e) => panic!("{flip}: {e:?}"),
            Ok(points) => assert!(
                !points.is_empty() && points.iter().all(|p| p.iter().all(|x| x.abs() <= 5e-6)),
                "{flip}: {points:?}"
            ),
        }
    }
}

/// The same bowl with the face's side clear of the whole arc, which has no contact, and with the
/// least point well inside the face, which has one.
#[test]
fn a_face_clear_of_the_contact_has_none_and_one_over_it_has_it() {
    for flip in [false, true] {
        let clear = bowl_on_plane(1e-5, flip).unwrap();
        assert!(clear.is_empty(), "{flip}: {clear:?}");
        let over = bowl_on_plane(-1.0, flip).unwrap();
        assert!(
            over.len() == 1 && over[0].iter().all(|x| x.abs() <= 5e-6),
            "{flip}: {over:?}"
        );
    }
}
