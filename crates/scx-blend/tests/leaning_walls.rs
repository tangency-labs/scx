// Written for solidcorex. Apache-2.0.
//! Cap rounds past a rounded concave edge that leans (row PF6826). A block with a corner cut
//! out, the cut leaning: its two walls and the concave edge `K` between them lean alike, and
//! the cap they end on is flat. The ball of a cap round rolls along one wall, round `K`'s
//! round and along the other wall, in contact with the cap all the way.
//!
//! The contacts are closed forms, and the volumes integrals over horizontal slices, both made
//! apart from the kernel. With `w` the unit vector out of `K`'s round's axis, square to it, the
//! ball of radius `r` under the cap `z = 5` in contact with that round has its centre on the
//! cylinder of radius `k + r` about the axis at the height `5 - r`, and touches the round at
//! the depth `r (1 + w_z)`. A slice at `z` meets the ball's swept surface in the centres' curve
//! moved out by `sqrt(r^2 - (z - 5 + r)^2)`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_surface::blend::Section;

const R: f64 = 0.5;

/// The box `10 x 10` across, `depth` deep under `z = 5`, less a corner cut whose walls lean
/// `lean` degrees about `(1, ax, 0)`, their edge through `(0, 0, 5)`; and that edge's
/// direction with the walls' own two.
fn step(lean: f64, ax: f64, depth: f64) -> (Brep, [Vec3; 3]) {
    let t = lean.to_radians();
    let u = Vec3::new(1.0, ax, 0.0) * (1.0 / (1.0 + ax * ax).sqrt());
    let (c, s) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
    let turn = |v: Vec3| v * c + u.cross(v) * s + u * (u.dot(v) * (1.0 - c));
    let e = [Vec3::X, Vec3::Y, Vec3::Z].map(turn);
    let block = |frame: Frame, size: [f64; 3]| {
        let doc = Document::default();
        scx_make::block(
            &frame,
            size.map(Length::from_mm),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let base = Frame::new(Point3::new(-5.0, -5.0, 5.0 - depth), Vec3::Z, Vec3::X).unwrap();
    let cut = Frame::new(Point3::new(0.0, 0.0, 5.0) + e[2] * -5.0, e[2], e[0]).unwrap();
    let doc = Document::default();
    let b = boolean(
        &block(base, [10.0, 10.0, depth]),
        &block(cut, [12.0; 3]),
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    (b, e)
}

/// The concave edge at `(0, 0, 5)`, and the two cap edges there.
fn corner(b: &Brep) -> (EdgeId, Vec<EdgeId>) {
    let o = Point3::new(0.0, 0.0, 5.0);
    let at = |v| b.vertex(v).unwrap().point();
    let (caps, k): (Vec<_>, Vec<_>) = b
        .edges()
        .filter(|e| e.ends().into_iter().any(|v| (at(v) - o).length() < 1e-6))
        .partition(|e| e.ends().into_iter().all(|v| (at(v).z - 5.0).abs() < 1e-6));
    let ids = |es: Vec<scx_brep::Edge<'_>>| es.iter().map(|e| e.id()).collect::<Vec<_>>();
    let (caps, k) = (ids(caps), ids(k));
    assert_eq!((caps.len(), k.len()), (2, 1));
    (k[0], caps)
}

/// `b` with each ask rounded in one call, Full checked with nothing found or left open, and
/// its volume; or the refusal's text.
fn rounds(b: &Brep, asks: &[(&[EdgeId], f64)], proofs: Proofs) -> Result<(Brep, f64), String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks: Vec<_> = asks
        .iter()
        .map(|&(edges, r)| BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        })
        .collect();
    let done = blend_with(b, &asks, &BlendOptions::default(), &mut cx)
        .map_err(|e| e.to_string())?
        .done
        .body;
    let checked = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
    assert_eq!(checked.class, Class::Solid, "{checked:?}");
    assert!(checked.is_clean(), "{checked:?}");
    let v = volume(
        &done,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    Ok((done, v))
}

/// Row PF6826: what the two cap rounds take off the step whose edge is rounded already, against
/// the integral, both ways of leaning, and the ball's contact on that edge's round: every point
/// of the cap round's rail there lies on the round's cylinder at the depth `r (1 + w_z)`, over
/// the whole quarter from wall to wall. The pin fills this corner, up to 5e-3 mm3 off.
#[test]
fn cap_rounds_roll_round_a_leaning_concave_edge_s_round() {
    // (lean, axis, K's radius, the integral of what the cap rounds take)
    for (lean, ax, k, want) in [
        (0.0, 0.0, 1.0, 0.522_890),
        (-15.0, -1.0, 1.0, 0.818_072),
        (15.0, 0.0, 0.3, 0.404_718),
        (-25.0, -1.0, 0.2, 1.101_396),
        (-25.0, -3.0, 0.2, 1.068_071),
    ] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let (b, e) = step(lean, ax, 10.0);
            let (edge, caps) = corner(&b);
            let (_, before) = rounds(&b, &[(&[edge], k)], proofs).unwrap();
            let (done, after) = rounds(&b, &[(&caps, R), (&[edge], k)], proofs).unwrap();
            let got = before - after;
            // two rounds about 5 long, fitted within the resolution's 1e-5 mm
            assert!(
                (got - want).abs() <= 1e-5 * 10.0 * R * core::f64::consts::FRAC_PI_2,
                "{lean} {ax} {proofs:?}: {got} against {want}"
            );
            // the rail on K's round
            let axis = Point3::new(0.0, 0.0, 5.0) + (e[0] + e[1]) * k;
            let mut turned = [f64::INFINITY, f64::NEG_INFINITY];
            for edge in done.edges() {
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    continue;
                };
                let out = |p: Point3| {
                    let d = p - axis;
                    d - e[2] * d.dot(e[2])
                };
                let at = |i: u32| {
                    curve.point(
                        interval.min() + (interval.max() - interval.min()) * f64::from(i) / 16.0,
                    )
                };
                let points: Vec<Point3> = (0..=16).map(at).collect();
                let on = |p: &Point3| (out(*p).length() - k).abs() < 2e-5;
                // not K's seams, which run down its axis, nor its arc on the step below
                let along = (points[16] - points[0]).dot(e[2]).abs() > 2.0;
                if along || !points.iter().all(on) || points[8].z < 2.5 {
                    continue;
                }
                for p in points {
                    let w = out(p) * (1.0 / k);
                    let depth = R * (1.0 + w.z);
                    assert!(
                        (5.0 - p.z - depth).abs() < 2e-5,
                        "{lean} {ax} {proofs:?}: {p:?} not at the depth {depth}"
                    );
                    let a = scx_num::fmath::atan2(-w.dot(e[1]), -w.dot(e[0]));
                    turned = [turned[0].min(a), turned[1].max(a)];
                }
            }
            assert!(
                turned[0].abs() < 1e-3 && (turned[1] - core::f64::consts::FRAC_PI_2).abs() < 1e-3,
                "{lean} {ax} {proofs:?}: the rail turns over {turned:?}"
            );
        }
    }
}

/// Row PF6826 (the reviewer's control): leaning 30 degrees, a ball of 0.5 touches the concave
/// edge's round 0.677 deep at both its sides and 0.75 deep halfway. On a plate 0.71 deep it
/// has nothing to roll on there, though both sides are met: refused, as the rail's overflow
/// (row `BL16`; that the ball rolls off the round is not said since the concave round goes
/// first, row `PF7525`). At 0.76 the round is deep enough and the same corner builds, at the
/// integral.
#[test]
fn a_ball_that_leaves_the_concave_round_between_its_sides_is_refused_there() {
    for (k, want) in [(0.2, 1.260_611), (1.0, 1.249_438)] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let (b, _) = step(-30.0, -1.0, 0.71);
            let (edge, caps) = corner(&b);
            let e = rounds(&b, &[(&caps, R), (&[edge], k)], proofs).unwrap_err();
            assert!(e.contains("(row BL16)"), "{k} {proofs:?}: {e}");

            let (b, _) = step(-30.0, -1.0, 0.76);
            let (edge, caps) = corner(&b);
            let (_, before) = rounds(&b, &[(&[edge], k)], proofs).unwrap();
            let (_, after) = rounds(&b, &[(&caps, R), (&[edge], k)], proofs).unwrap();
            let got = before - after;
            assert!(
                (got - want).abs() <= 1e-5 * 10.0 * R * core::f64::consts::FRAC_PI_2,
                "{k} {proofs:?}: {got} against {want}"
            );
        }
    }
}

/// `b` with its cap `z = 5` stored as a net of degree 3 by 3 that stands off it by a bump,
/// `h` times a cubic B-spline across and along: `4 h / 9` high at `c`, nothing past `w` from
/// it, and leaning `8 h / (9 w)` at most. Its parameters are the plane's.
fn bowed(b: &Brep, c: [f64; 2], w: f64, h: f64) -> Brep {
    let doc = Document::default();
    let cap = b
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                p.frame().z().z.abs() > 0.999 && (p.frame().origin().z - 5.0).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap();
    let Surface::Plane(plane) = cap.surface() else {
        unreachable!()
    };
    let mid = plane.closest(Point3::new(c[0], c[1], 5.0));
    let scx_surface::Closest::One(mid) = mid else {
        panic!("{mid:?}")
    };
    let over = cap.uv_box().unwrap();
    let knots = |lo: f64, hi: f64, m: f64| {
        let (lo, hi) = (lo.min(m - w) - 1.0, hi.max(m + w) + 1.0);
        let s = w / 2.0;
        vec![
            lo,
            lo,
            lo,
            lo,
            m - w,
            m - s,
            m,
            m + s,
            m + w,
            hi,
            hi,
            hi,
            hi,
        ]
    };
    let u = knots(over.min().x, over.max().x, mid.at.x);
    let v = knots(over.min().y, over.max().y, mid.at.y);
    let points = (0..81)
        .map(|k| {
            let (i, j) = (k / 9, k % 9);
            let mean = |k: &[f64], i: usize| (k[i + 1] + k[i + 2] + k[i + 3]) / 3.0;
            let at = Point2::new(mean(&u, i), mean(&v, j));
            let p = plane.point(at);
            [p.x, p.y, if (i, j) == (4, 4) { p.z + h } else { p.z }]
        })
        .collect();
    let (ku, kv) = (KnotVector::new(3, u), KnotVector::new(3, v));
    let net = Net::new(9, 9, points).unwrap();
    let net = NurbsSurface::new(ku.unwrap(), kv.unwrap(), net, None).unwrap();
    let mut d = b.edit();
    d.edit_face(cap.id(), |rec| {
        rec.surface = Surface::Nurbs(std::sync::Arc::new(net));
    });
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// Row PF6826: the two cap edges picked in two asks of one size are the same round as in one,
/// whichever comes first: the same volume taken off the corner leaning 15 degrees, the same
/// refusal on the plate 0.71 deep and the same build at 0.76.
#[test]
fn cap_edges_picked_apart_roll_round_as_picked_together() {
    let fitted = 1e-5 * 10.0 * R * core::f64::consts::FRAC_PI_2;
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (lean, ax, depth, k, want) in [
            (15.0, 0.0, 10.0, 0.3, Some(0.404_718)),
            (-30.0, -1.0, 0.71, 0.2, None),
            (-30.0, -1.0, 0.76, 0.2, Some(1.260_611)),
        ] {
            let (b, _) = step(lean, ax, depth);
            let (edge, caps) = corner(&b);
            let (_, before) = rounds(&b, &[(&[edge], k)], proofs).unwrap();
            for [first, second] in [[caps[0], caps[1]], [caps[1], caps[0]]] {
                let asks: [(&[EdgeId], f64); 3] = [(&[first], R), (&[second], R), (&[edge], k)];
                let got = rounds(&b, &asks, proofs);
                match (want, got) {
                    (Some(want), Ok((_, after))) => {
                        let got = before - after;
                        assert!(
                            (got - want).abs() <= fitted,
                            "{lean} {depth} {proofs:?}: {got} against {want}"
                        );
                    }
                    (None, Err(e)) => {
                        assert!(e.contains("(row BL16)"), "{proofs:?}: {e}");
                    }
                    (_, got) => panic!("{lean} {depth} {proofs:?}: {:?}", got.map(|x| x.1)),
                }
            }
        }
    }
}

/// Rows PF6826, PF7525: the ball rolls round the corner however the cap lies. These caps stand
/// within the resolution's 1e-5 of a plane, so what the rounds take is the plane's integral. One
/// bowed gently right under the corner turns 2e-7 rad there, one bent 3e-5 rad far from it not at
/// all, and one bent as much under the ball itself moves its centre 1.5e-5: that last corner was
/// filled before, 4e-3 mm3 off the ball.
///
/// Row PF7258: bowed five and ten times as far, the arc ends on a knot of its own curve to
/// rounding, and the round had a crease there. The spine's joint is on that knot since row
/// `PF7282`, and the ball rolls there too.
#[test]
fn a_cap_bowed_within_the_resolution_is_rolled_round_as_a_plane() {
    let (b, _) = step(15.0, 0.0, 10.0);
    for (c, w, h) in [
        ([-0.3, -0.3], 4.5, 1e-6),
        ([-0.3, -0.3], 4.5, 5e-6),
        ([-0.3, -0.3], 4.5, 1e-5),
        ([-3.5, -3.5], 0.3, 1e-5),
        ([-0.27, -0.27], 0.3, 1e-5),
    ] {
        let b = bowed(&b, c, w, h);
        let (edge, caps) = corner(&b);
        let (_, before) = rounds(&b, &[(&[edge], 0.3)], Proofs::Sample).unwrap();
        let (_, after) = rounds(&b, &[(&caps, R), (&[edge], 0.3)], Proofs::Sample).unwrap();
        let off = (before - after - 0.404_718).abs();
        let fitted = 1e-5 * 10.0 * R * core::f64::consts::FRAC_PI_2;
        assert!(
            off <= fitted,
            "{c:?} {w} {h}: {} off the ball's",
            before - after - 0.404_718
        );
    }
}
