// Written for solidcorex. Apache-2.0.
//! Rounds on the end cap of a twisted sweep (rows PF6367, PF6368: Brett's user case 19, a
//! star swept with a 90 degree twist, every edge rounded). A straight profile edge swept with
//! a twist is a curved wall, a sweep with no closed form. Beside the cap one wall of a corner
//! leans out and the other in, so the two cap rounds' side rails reach the corner's upright
//! edge at different heights, and one round is cut by the other's side wall.
//!
//! The reference volumes are integrals over horizontal slices, made apart from the kernel: a
//! ball of radius `r` on the cap and on a wall (the section's line turned by `twist z / L`)
//! has its centres on a plane curve at `z = L - r`, so at the height `z` its round is that
//! curve moved out by `sqrt(r^2 - (z - L + r)^2)`, down to where the ball touches the wall.
//! The slice's area is the polygon the moved curves and the unrounded walls bound; the areas
//! are summed by Gauss's rule. With no twist the same sum gives the closed form, `10 r^2 (1 -
//! pi / 4)` an edge less `r^3 (5 / 3 - pi / 2)` a corner, to 1e-14; twisted, halving the step
//! moves it by 1e-6.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, InsertError, PlanError, Size, TraceError, blend_with,
};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope, Undecided};
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The sweeps' height.
const L: f64 = 10.0;

/// The polygon `at` swept `L` up Z, turning `twist` degrees on the way.
fn twisted(at: &[[f64; 2]], twist: f64) -> Brep {
    let p = |i: usize| Point2::new(at[i % at.len()][0], at[i % at.len()][1]);
    let segs = (0..at.len())
        .map(|i| Segment::line(p(i), p(i + 1)))
        .collect();
    swept(segs, twist)
}

/// The closed outline `segs` swept `L` up Z, turning `twist` degrees on the way.
fn swept(segs: Vec<Segment>, twist: f64) -> Brep {
    swept_round(segs, Vec::new(), twist)
}

/// [`swept`], with the outlines `holes` cut from the profile.
fn swept_round(segs: Vec<Segment>, holes: Vec<Vec<Segment>>, twist: f64) -> Brep {
    let doc = Document::default();
    let profile = Region::new(segs, holes, doc.resolution()).unwrap();
    let path = Path::new(
        &[Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, L),
        }],
        doc.resolution(),
    )
    .unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let frame = PathFrame::Shaped(Shape {
        twist: twist.to_radians(),
        ..Shape::PLAIN
    });
    sweep(
        &profile,
        &plane,
        &path,
        &frame,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The end cap's edges, and with `at` only those that end over the profile's point `at`.
fn cap_edges(b: &Brep, twist: f64, at: Option<[f64; 2]>) -> Vec<EdgeId> {
    let (s, c) = fmath::sin_cos(twist.to_radians());
    let corner = at.map(|[x, y]| Point3::new(c * x - s * y, s * x + c * y, L));
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
            ends.iter().all(|p| (p.z - L).abs() < 1e-6)
                && corner.is_none_or(|q| ends.iter().any(|p| (*p - q).length() < 1e-4))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The upright edge that ends on the end cap over the profile's point `at`.
fn upright(b: &Brep, twist: f64, [x, y]: [f64; 2]) -> EdgeId {
    let (s, c) = fmath::sin_cos(twist.to_radians());
    let corner = Point3::new(c * x - s * y, s * x + c * y, L);
    let mut found = b.edges().filter(|e| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
        ends.iter().any(|p| (*p - corner).length() < 1e-4) && ends.iter().any(|p| p.z < 1e-6)
    });
    let e = found.next().unwrap().id();
    assert!(found.next().is_none());
    e
}

/// `edges` rounded at `r`, checked Full with nothing found and nothing left undecided, and
/// the body's volume.
fn rounded(b: &Brep, edges: Vec<EdgeId>, r: f64, proofs: Proofs) -> (Brep, f64) {
    rounded_but(b, edges, r, proofs, &[])
}

/// [`rounded`], the Full check leaving exactly the face pairs `open` undecided: a twisted wall
/// and a cap round, whose crossing the intersector does not certify.
fn rounded_but(
    b: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
    proofs: Proofs,
    open: &[[u32; 2]],
) -> (Brep, f64) {
    rounded_under(b, edges, r, &Settings::new().with_proofs(proofs), open)
}

/// [`rounded_but`], under the settings given.
fn rounded_under(
    b: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
    settings: &Settings,
    open: &[[u32; 2]],
) -> (Brep, f64) {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }];
    let done = blend_with(b, &asks, &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("{e}"))
        .done
        .body;
    let checked = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
    assert_eq!(checked.class, Class::Solid, "{checked:?}");
    assert!(checked.list.is_empty(), "{:?}", checked.list);
    let pairs: Vec<_> = checked
        .undecided
        .iter()
        .map(|u| match u {
            Undecided::SsiRefused { a, b, .. } => Some([*a, *b]),
            _ => None,
        })
        .collect();
    let open: Vec<_> = open.iter().map(|p| Some(p.map(FaceId::from_raw))).collect();
    assert_eq!(pairs, open, "{:?}", checked.undecided);
    let v = volume(
        &done,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (done, v)
}

/// An L, its concave corner at (3, 3).
const ELL: [[f64; 2]; 6] = [
    [-2.0, -2.0],
    [8.0, -2.0],
    [8.0, 3.0],
    [3.0, 3.0],
    [3.0, 8.0],
    [-2.0, 8.0],
];

const SQUARE: [[f64; 2]; 4] = [[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]];

/// How far a body's volume may stand off the integral: `edges` cap rounds of radius `r`, each
/// a quarter of a tube 10 long, fitted within the resolution's 1e-5 mm of the ball's.
fn off(edges: f64, r: f64) -> f64 {
    edges * 10.0 * core::f64::consts::FRAC_PI_2 * r * 1e-5
}

/// Row PF6368: two adjacent cap edges of a square twisted 30 degrees, either way. The deeper
/// round is cut by the shallower one's side wall, from their mitre to where its own side rail
/// ends on the upright edge. Under Prove the Full check leaves open whether a wall and a round
/// cross, for the pairs named: a wall is a sweep with no closed form, and the intersector
/// certifies nothing on it.
#[test]
fn two_cap_edges_of_a_twisted_square_round() {
    let open: [&[[u32; 2]]; 2] = [
        &[[0, 6], [1, 6], [2, 6], [2, 7], [3, 7]],
        &[[0, 6], [1, 6], [1, 7], [2, 7], [3, 7]],
    ];
    for (twist, proofs, open) in [
        (30.0, Proofs::Sample, &[][..]),
        (-30.0, Proofs::Sample, &[]),
        (30.0, Proofs::Prove, open[0]),
        (-30.0, Proofs::Prove, open[1]),
    ] {
        let b = twisted(&SQUARE, twist);
        let edges = cap_edges(&b, twist, Some([5.0, 5.0]));
        assert_eq!(edges.len(), 2);
        let (done, v) = rounded_but(&b, edges, 0.5, proofs, open);
        assert_eq!(done.faces().count(), 8);
        let want = 998.887_338;
        assert!(
            (v - want).abs() <= off(2.0, 0.5),
            "{twist} {v} against {want}"
        );
    }
}

/// Row PF6368: the whole end cap's rim of the twisted square, the four corners alike.
#[test]
fn the_cap_rim_of_a_twisted_square_rounds() {
    let b = twisted(&SQUARE, 30.0);
    let edges = cap_edges(&b, 30.0, None);
    assert_eq!(edges.len(), 4);
    let (done, v) = rounded(&b, edges, 0.5, Proofs::Sample);
    assert_eq!(done.faces().count(), 10);
    let want = 997.796_878;
    assert!((v - want).abs() <= off(4.0, 0.5), "{v} against {want}");
}

/// Row PF6367: the three edges at a concave corner of a twisted L. The upright
/// edge's round is built first, and the cap rounds' side rails then leave their walls over
/// that round's seams, where the wall and the round are tangent by the round's definition and
/// the fitted net shows a crease of 1e-9 to 1e-7 rad whose sign turns along the seam. The
/// integral adds the round in the corner (the envelope of a ball rolled up both twisted walls,
/// cut by each slice) and rolls the cap's ball along the walls and it: either way round, and
/// on to no twist, where it is 750.002103.
#[test]
fn the_edges_at_a_twisted_concave_corner_round() {
    for (twist, want) in [
        (30.0, 749.961_702),
        (-30.0, 749.961_702),
        (3.0, 750.001_648),
        (0.1, 750.002_101),
    ] {
        let b = twisted(&ELL, twist);
        let mut edges = cap_edges(&b, twist, Some([3.0, 3.0]));
        assert_eq!(edges.len(), 2);
        edges.push(upright(&b, twist, [3.0, 3.0]));
        let (_, v) = rounded(&b, edges, 0.5, Proofs::Sample);
        assert!(
            (v - want).abs() <= off(3.0, 0.5),
            "{twist}: {v} against {want}"
        );
    }
}

/// Row PF6826: the same corner on the body's NURBS twin with geometry promotion disabled. The
/// flat cap is a net there, whose normal is proved to hold still under the ball, so the ball
/// rolls round the corner on it as on the plane. Filled instead, the corner was a dense net 5e-3 mm3 off, which
/// the Full check found crossing its neighbour.
#[test]
fn the_edges_at_a_twisted_concave_corner_round_on_the_twin() {
    let b = twisted(&ELL, 30.0);
    let b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    let mut edges = cap_edges(&b, 30.0, Some([3.0, 3.0]));
    assert_eq!(edges.len(), 2);
    edges.push(upright(&b, 30.0, [3.0, 3.0]));
    let settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_geometry_promotion_disabled(true);
    let (_, v) = rounded_under(&b, edges, 0.5, &settings, &[]);
    let want = 749.961_702;
    assert!((v - want).abs() <= off(3.0, 0.5), "{v} against {want}");
}

/// Row PF6367: the same corner is refused under Prove at 30 degrees, either way. The cap
/// rounds end where their rails cross the upright round's seams, on a twisted wall, a sweep
/// with no closed form, and nothing certifies a crossing with it yet: Prove says so by name.
#[test]
fn a_twisted_concave_corner_is_refused_by_name_under_prove() {
    for twist in [30.0, -30.0] {
        let b = twisted(&ELL, twist);
        let mut edges = cap_edges(&b, twist, Some([3.0, 3.0]));
        edges.push(upright(&b, twist, [3.0, 3.0]));
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Prove);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(0.5)),
            section: Section::Circle,
        }];
        let got = blend_with(&b, &asks, &BlendOptions::default(), &mut cx).map(|_| ());
        assert!(
            matches!(
                got,
                Err(InsertError::Plan(PlanError::Trace {
                    cause: TraceError::Procedural { .. },
                    ..
                }))
            ),
            "{twist}: {got:?}"
        );
    }
}

/// Row PF6367: the same corner between a straight side and an arc about the twist's own axis,
/// whose wall is a cylinder: the seam climbs it on a slant, and its pcurve there is read
/// through the cylinder's chart as the graph of the angle over the height.
#[test]
fn the_edges_at_a_corner_with_a_cylinder_wall_round() {
    let (x, p) = (12.0_f64.sqrt(), Point2::new);
    let segs = vec![
        Segment::line(p(0.0, -2.0), p(8.0, -2.0)),
        Segment::line(p(8.0, -2.0), p(8.0, 2.0)),
        Segment::line(p(8.0, 2.0), p(x, 2.0)),
        Segment::arc(p(0.0, 0.0), p(x, 2.0), p(0.0, 4.0), Sense::Forward),
        Segment::line(p(0.0, 4.0), p(0.0, -2.0)),
    ];
    let b = swept(segs, 30.0);
    let mut edges = cap_edges(&b, 30.0, Some([x, 2.0]));
    assert_eq!(edges.len(), 2);
    edges.push(upright(&b, 30.0, [x, 2.0]));
    let (_, v) = rounded(&b, edges, 0.5, Proofs::Sample);
    let want = 368.565_220;
    assert!((v - want).abs() <= off(3.0, 0.5), "{v} against {want}");
}

/// The rod of radius 6 swept `L` up Z, turning 90 degrees, with a hole through it, a square whose
/// sides bow out (arcs of radius 26 about points 24 off the axis); and the hole's end rim.
fn holed_rod() -> (Brep, Vec<EdgeId>) {
    let (big, c) = (26.0_f64, 24.0);
    let s = (-c + (2.0 * big * big - c * c).sqrt()) / 2.0;
    let p = Point2::new;
    let ways = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]];
    let hole: Vec<Segment> = ways
        .iter()
        .map(|&[x, y]| {
            // the side toward `(x, y)`, its centre the other way, run about the axis
            Segment::arc(
                p(-c * x, -c * y),
                p(s * (x + y), s * (y - x)),
                p(s * (x - y), s * (y + x)),
                Sense::Forward,
            )
        })
        .collect();
    let rod = vec![
        Segment::arc(p(0.0, 0.0), p(6.0, 0.0), p(-6.0, 0.0), Sense::Forward),
        Segment::arc(p(0.0, 0.0), p(-6.0, 0.0), p(6.0, 0.0), Sense::Forward),
    ];
    let b = swept_round(rod, vec![hole], 90.0);
    let rim: Vec<EdgeId> = cap_edges(&b, 90.0, None)
        .into_iter()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = b.edge(*e).unwrap().shape() else {
                return false;
            };
            let q = curve.point(interval.mid());
            fmath::hypot(q.x, q.y) < 4.0
        })
        .collect();
    (b, rim)
}

/// Row PF6368: the end cap's rim of a hole through a twisted rod, a square whose sides bow out
/// (arcs of radius 26 about points 24 off the axis), rounded 0.2 under both modes. Under Prove
/// each side rail runs on past its corner before it is cut there. The run-on lies on the gap's
/// surface, not on the wall, and the rail's stand-off over both, 0.030 mm, was left on each
/// piece and on the vertex between them: too wide for a solid, though every rail is within the
/// zone of the faces it bounds. The check names no edge or vertex now, and every record on the
/// cap's side is within the zone. The volume is the rod less the hole less the rim's slices.
#[test]
fn the_cap_rim_of_a_twisted_hole_keeps_no_stand_off_from_a_part_cut_away() {
    let (b, rim) = holed_rod();
    assert_eq!(rim.len(), 4);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [BlendAsk {
            edges: rim.clone(),
            size: Size::Radius(Length::from_mm(0.2)),
            section: Section::Circle,
        }];
        let done = blend_with(&b, &asks, &BlendOptions::default(), &mut cx)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e}"))
            .done
            .body;
        let checked = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
        assert_eq!(checked.class, Class::Solid, "{checked:?}");
        assert!(checked.list.is_empty(), "{proofs:?} {:?}", checked.list);
        // a wall and a round may stay undecided under Prove: the intersector certifies nothing
        // on a sweep with no closed form
        assert!(
            checked
                .undecided
                .iter()
                .all(|u| proofs == Proofs::Prove && matches!(u, Undecided::SsiRefused { .. })),
            "{proofs:?} {:?}",
            checked.undecided
        );
        let zone = done.resolution().zone().mm();
        for e in done.edges() {
            if let Some(r) = e.accuracy() {
                assert!(r.acc.length().mm() <= 1.001 * zone, "{proofs:?} {r:?}");
            }
        }
        let v = volume(
            &done,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        let want = 974.715_013;
        assert!(
            (v - want).abs() <= 16.0 * core::f64::consts::FRAC_PI_2 * 0.2 * 1e-5,
            "{proofs:?} {v} against {want}"
        );
    }
}

/// Row PF9477: the same rim, the end cap's of the hole through the twisted rod, chamfered. The
/// corners between two sides stand on both walls' own sides, and past a corner a chamfer's foot, measured
/// along its wall, had no wall to stand on: both sizes were refused, by a contact nobody had
/// looked for. The removal is an integral made without the kernel: each side's square section
/// between the cap, the twisted wall and the chord, less what the rim's curvature takes, and at
/// each corner, the faces taken flat there, 0.276575 d^3 more. It is right to `d^4`, 0.018 d^4 as measured.
#[test]
fn the_cap_rim_of_a_twisted_hole_is_chamfered_round_its_corners() {
    let (b, rim) = holed_rod();
    assert_eq!(rim.len(), 4);
    let vol = |b: &Brep| {
        let acc = RelAccuracy::new(1e-10).unwrap();
        let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
        volume(b, acc, &mut scratch, &mut budget, &Stop::new())
            .unwrap()
            .value
    };
    let whole = vol(&b);
    for (d, proofs, want) in [
        (0.2, Proofs::Sample, 0.315_020),
        (0.2, Proofs::Prove, 0.315_020),
        (0.5, Proofs::Sample, 2.063_390),
    ] {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [BlendAsk {
            edges: rim.clone(),
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
            section: Section::Chord,
        }];
        let done = blend_with(&b, &asks, &BlendOptions::default(), &mut cx)
            .unwrap_or_else(|e| panic!("{d} {proofs:?}: {e}"))
            .done
            .body;
        let took = whole - vol(&done);
        assert!((took - want).abs() <= 0.03 * d * d * d * d, "{d}: {took}");
        let found = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{d} {proofs:?}: {:?}", found.list);
        assert_eq!(found.class, Class::Solid);
    }
}
