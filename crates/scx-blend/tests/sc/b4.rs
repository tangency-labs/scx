// Written for solidcorex. Apache-2.0.
//! Helpers for batch B4 of the tests ported from SolidCraft's kernel adapter (row `PF3018`;
//! SolidCraft `crates/kernel-solidcore/src/{blend_corner, blend_smlib, blend_variable,
//! chamfer_sides_curved_tests, blend_wrong_way_tests, continuity}.rs` at 3ca17ff6e4): rounds
//! with a turn choice and one radius per edge, SolidCraft's `chamfer_sides` (its first face the
//! one facing up), variable radii as scx laws, a point's place against a body, and the worst
//! angle across the seams between curved faces, read by `scx_bodyq::continuity`.

#![allow(
    dead_code,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Blended, Chamfer, EdgeLaw, InsertError, Size, TurnChoice};
use scx_bodyq::{ContinuityTolerances, Order, PointClass, classify_point, continuity};
use scx_brep::{Brep, EdgeId, Entity, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};

/// Batch B3's shared helpers, which these build on.
pub mod base;

use self::base::{edge_at, edges_at, mm, round_ask, with_cx};

/// The vertex of `b` within 1e-6 of `q`.
pub fn vertex_at(b: &Brep, q: Point3) -> VertexId {
    b.vertices()
        .find(|v| (v.point() - q).length() < 1e-6)
        .unwrap_or_else(|| panic!("no vertex at {q:?}"))
        .id()
}

/// Blends `asks` with the turns `turn`.
pub fn blend_turn(b: &Brep, asks: &[BlendAsk], turn: TurnChoice) -> Result<Blended, InsertError> {
    let opts = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    with_cx(|cx| scx_blend::blend_with(b, asks, &opts, cx))
}

/// Blends `asks` with the default options, keeping what was made.
pub fn blended(b: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    with_cx(|cx| scx_blend::blend_with(b, asks, &BlendOptions::default(), cx))
}

/// SolidCraft's `blend_smlib::fillet(body, picks, r, turn)`.
pub fn fillet_turn(
    b: &Brep,
    picks: &[Point3],
    r: f64,
    turn: TurnChoice,
) -> Result<Brep, InsertError> {
    blend_turn(b, &[round_ask(edges_at(b, picks), r)], turn).map(|m| m.done.body)
}

/// SolidCraft's `fillet_radii(body, [(pick, r)])`: each picked edge its own radius, mitred.
pub fn fillet_radii(b: &Brep, picks: &[(Point3, f64)]) -> Result<Brep, InsertError> {
    let asks: Vec<BlendAsk> = picks
        .iter()
        .map(|&(q, r)| round_ask(vec![edge_at(b, q)], r))
        .collect();
    blend_turn(b, &asks, TurnChoice::Mitre).map(|m| m.done.body)
}

/// One fillet feature of [`later_round`]: its picks on the base body, its radius and its turn
/// choice.
pub type Round<'a> = (&'a [Point3], f64, TurnChoice);

/// SolidCraft's later round at a corner where earlier rounds meet in a mitre (its
/// `blend_corner::later_corners` and `blend_smlib::reblend`): the rounds are blended again in
/// one blend of `base`, the body before the earliest of them, each feature's edges at its own
/// radius with its own turn choice and its place in time as its group (the earliest `0`, the
/// later round last), so earlier rounds keep their turns where they formed a corner
/// ([`scx_blend::EdgeTurn`]). Turns no edge rules take the later round's choice. SolidCraft keeps
/// the record of which rounds made a body and on what; the kernel's part is this one blend. A
/// mitre's seam picked with the later round names no edge of its own and is left out.
pub fn later_round(base: &Brep, rounds: &[Round<'_>]) -> Result<Brep, InsertError> {
    let mut asks = Vec::with_capacity(rounds.len());
    let mut edge_turns = Vec::new();
    for (group, &(picks, r, turn)) in (0_u32..).zip(rounds) {
        let edges = edges_at(base, picks);
        edge_turns.extend(
            edges
                .iter()
                .map(|&e| scx_blend::EdgeTurn::new(e, turn, group)),
        );
        asks.push(round_ask(edges, r));
    }
    let opts = BlendOptions {
        turn: rounds.last().map_or(TurnChoice::Mitre, |r| r.2),
        edge_turns,
        ..BlendOptions::default()
    };
    with_cx(|cx| scx_blend::blend_with(base, &asks, &opts, cx)).map(|m| m.done.body)
}

/// The face of edge `e` whose outward normal at the edge's middle points higher (larger `z`):
/// SolidCraft's first face of `chamfer_sides` (the top of a box's top edge, the wall of a
/// cylinder's bottom rim), and the other.
pub fn first_face(b: &Brep, e: EdgeId) -> (FaceId, FaceId) {
    let edge = b.edge(e).unwrap();
    let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
        panic!("{e:?} has no curve")
    };
    let mid = curve.point(interval.mid());
    let mut faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    faces.dedup();
    assert_eq!(faces.len(), 2, "{e:?}: {faces:?}");
    let up = |f: FaceId| {
        scx_bodyq::face_normal_at(b, f, mid, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap()
            .z
    };
    if up(faces[0]) >= up(faces[1]) {
        (faces[0], faces[1])
    } else {
        (faces[1], faces[0])
    }
}

/// SolidCraft's `ChamferSide`: the second distance, or the angle (radians) to the first face.
#[derive(Debug, Clone, Copy)]
pub enum Side {
    Distance(f64),
    Angle(f64),
}

/// SolidCraft's `chamfer_sides(body, picks, d1, second, flip)`: `d1` back along each edge's
/// first face ([`first_face`], the other when `flip`), and `second` along the other.
pub fn chamfer_sides(
    b: &Brep,
    picks: &[Point3],
    d1: f64,
    second: Side,
    flip: bool,
) -> Result<Brep, InsertError> {
    chamfer_sides_of(b, &edges_at(b, picks), d1, second, flip)
}

/// [`chamfer_sides`] of the edges `edges`.
pub fn chamfer_sides_of(
    b: &Brep,
    edges: &[EdgeId],
    d1: f64,
    second: Side,
    flip: bool,
) -> Result<Brep, InsertError> {
    let asks: Vec<BlendAsk> = edges
        .iter()
        .map(|&e| {
            let (first, other) = first_face(b, e);
            let along = if flip { other } else { first };
            let size = match second {
                Side::Distance(d2) => Chamfer::Distances {
                    first: mm(d1),
                    second: mm(d2),
                    along,
                },
                Side::Angle(angle) => Chamfer::DistanceAngle {
                    distance: mm(d1),
                    angle,
                    along,
                },
            };
            BlendAsk {
                edges: vec![e],
                size: Size::Chamfer(size),
                section: Section::Chord,
            }
        })
        .collect();
    blended(b, &asks).map(|m| m.done.body)
}

/// A rolling-ball radius law on the edge at `at` from the vertex at `start`: SolidCraft's
/// `RadiusSpline` (degree, knots, radii).
pub fn law_ask(
    b: &Brep,
    at: Point3,
    start: Point3,
    degree: usize,
    knots: &[f64],
    radii: &[f64],
) -> Result<BlendAsk, scx_blend::SizeError> {
    let values: Vec<Length> = radii.iter().map(|&r| mm(r)).collect();
    let from = vertex_at(b, start);
    let law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::RollingBall,
        degree,
        knots,
        &values,
        from,
    )?;
    Ok(BlendAsk {
        edges: vec![edge_at(b, at)],
        size: Size::law(law),
        section: Section::Circle,
    })
}

/// SolidCraft's `RadiusSpline::through(points, smooth)`: straight between the (position,
/// radius) points, or cubic pieces with Catmull-Rom slopes (C¹ through every point), as
/// (degree, knots, radii).
pub fn through(pts: &[(f64, f64)], smooth: bool) -> (usize, Vec<f64>, Vec<f64>) {
    if !smooth || pts.len() < 3 {
        let mut knots = vec![0.0];
        knots.extend(pts.iter().map(|p| p.0));
        knots.push(1.0);
        return (1, knots, pts.iter().map(|p| p.1).collect());
    }
    let n = pts.len();
    let slope = |i: usize| {
        let (a, b) = (pts[i.saturating_sub(1)], pts[(i + 1).min(n - 1)]);
        if b.0 > a.0 {
            (b.1 - a.1) / (b.0 - a.0)
        } else {
            0.0
        }
    };
    let mut knots = vec![0.0; 4];
    let mut radii = vec![pts[0].1];
    for i in 0..n - 1 {
        let ((t0, r0), (t1, r1)) = (pts[i], pts[i + 1]);
        let h = t1 - t0;
        radii.extend([r0 + slope(i) * h / 3.0, r1 - slope(i + 1) * h / 3.0, r1]);
        knots.extend(if i + 2 == n { [1.0; 3] } else { [t1; 3] });
    }
    knots.push(1.0);
    (3, knots, radii)
}

/// The value of the clamped B-spline (degree `p`, `knots`, `values`) at `t`, by de Boor.
pub fn de_boor(p: usize, knots: &[f64], values: &[f64], t: f64) -> f64 {
    let t = t.clamp(knots[0], knots[knots.len() - 1]);
    let n = values.len();
    let mut k = p;
    while k + 1 < n && knots[k + 1] <= t {
        k += 1;
    }
    let mut d: Vec<f64> = (0..=p).map(|j| values[j + k - p]).collect();
    for r in 1..=p {
        for j in (r..=p).rev() {
            let i = j + k - p;
            let den = knots[i + p - r + 1] - knots[i];
            let a = if den > 0.0 { (t - knots[i]) / den } else { 0.0 };
            d[j] = (1.0 - a) * d[j - 1] + a * d[j];
        }
    }
    d[p]
}

/// SolidCraft's `RadiusSpline::reversed`: the same law from the other end.
pub fn reversed(knots: &[f64], radii: &[f64]) -> (Vec<f64>, Vec<f64>) {
    (
        knots.iter().rev().map(|k| 1.0 - k).collect(),
        radii.iter().rev().copied().collect(),
    )
}

/// Where `p` lies against `b`.
pub fn class(b: &Brep, p: Point3) -> PointClass {
    classify_point(b, p, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// `p` is in the body's material.
pub fn inside(b: &Brep, p: Point3) -> bool {
    match class(b, p) {
        PointClass::In(r) => b.region(r).is_some_and(scx_brep::Region::is_solid),
        _ => false,
    }
}

/// `p` is outside the body's material, not on its boundary.
pub fn outside(b: &Brep, p: Point3) -> bool {
    match class(b, p) {
        PointClass::In(r) => !b.region(r).is_some_and(scx_brep::Region::is_solid),
        _ => false,
    }
}

/// `p` lies on a face of `b` (SolidCraft's `face_at_point(p).is_some()`).
pub fn on_face(b: &Brep, p: Point3) -> bool {
    matches!(class(b, p), PointClass::On(_))
}

/// The faces of edge `e`.
pub fn faces_of(b: &Brep, e: EdgeId) -> Vec<FaceId> {
    let mut f: Vec<FaceId> = b.edge(e).unwrap().fins().map(|f| f.face).collect();
    f.sort();
    f.dedup();
    f
}

/// The continuity tolerances the seams are read at: SolidCraft's 1e-6 mm gap, half a degree.
pub fn seam_tolerances() -> ContinuityTolerances {
    ContinuityTolerances {
        gap: Length::from_mm(1e-6),
        angle: 0.5_f64.to_radians(),
        curvature: 1e-6,
        curvature_rate: 1e-6,
        curvature_accel: 1e-6,
    }
}

/// SolidCraft's `kink`: the largest angle (degrees) between the two faces' normals measured
/// along the edges between two curved faces (neither a plane).
pub fn kink(b: &Brep) -> f64 {
    let mut worst: f64 = 0.0;
    for e in b.edges() {
        let faces = faces_of(b, e.id());
        let [f, g] = faces[..] else { continue };
        let curved = |f: FaceId| !matches!(b.face(f).unwrap().surface(), Surface::Plane(_));
        if !(curved(f) && curved(g)) {
            continue;
        }
        let c = continuity(
            b,
            e.id(),
            &seam_tolerances(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        worst = worst.max(c.measured[Order::G1 as usize].bracket.hi.to_degrees());
    }
    worst
}

/// Whether `e` is a member entity naming an edge.
pub fn is_edge(e: Entity) -> bool {
    matches!(e, Entity::Edge(_))
}

/// The edge of `b` nearest `q` when it lies within `reach` of it (SolidCraft's
/// `nearest_edge(p, reach)`), else `None`: a pick that takes nothing.
pub fn pick(b: &Brep, q: Point3, reach: f64) -> Option<EdgeId> {
    let edges: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let near =
        scx_bodyq::closest_to_point(b, &[], &edges, q, &mut Budget::unlimited(), &Stop::new())
            .unwrap()?;
    match near.member {
        Entity::Edge(e) if near.distance.mm() <= reach => Some(e),
        _ => None,
    }
}

/// The 20 mm cube less what rounds `ra`, `rb`, `rc` on its edges a (along y), b (along x)
/// and c (up) at the corner (20, 0, 20) take: SolidCraft's `strips`, the strips between
/// the faces and the cylinders integrated exactly and their overlap at the corner by the
/// midpoint rule on 800 x 800 cells.
pub fn strips(ra: f64, rb: f64, rc: f64) -> f64 {
    let len = |d: f64, r: f64| {
        if d < r {
            r - (r * r - (r - d) * (r - d)).max(0.0).sqrt()
        } else {
            0.0
        }
    };
    let (n, l) = (800, 5.0);
    let hh = l / f64::from(n);
    let (mut union, mut sum) = (0.0, 0.0);
    for i in 0..n {
        let dx = (f64::from(i) + 0.5) * hh;
        for j in 0..n {
            let dy = (f64::from(j) + 0.5) * hh;
            let tc = rc > 0.0
                && dx < rc
                && dy < rc
                && (rc - dx) * (rc - dx) + (rc - dy) * (rc - dy) > rc * rc;
            let (a, b) = (len(dx, ra).min(l), len(dy, rb).min(l));
            union += if tc { l } else { a.max(b) };
            sum += a + b + if tc { l } else { 0.0 };
        }
    }
    let full = (1.0 - core::f64::consts::FRAC_PI_4) * (ra * ra + rb * rb + rc * rc) * 20.0;
    8000.0 - full + (sum - union) * hh * hh
}

/// The closed fit spline through `pts` (the pin's `fit_beziers(pts, closed)`) as cubic
/// segments, and that outline extruded from `z0` to `z1` with its side one wall (SolidCraft's
/// `extrude_whole_sides`).
pub fn spline_prism(
    pts: &[[f64; 2]],
    z0: f64,
    z1: f64,
) -> (Brep, Vec<[scx_num::vector2d::Point2; 4]>) {
    use scx_planar::spline::{Closure, fit_beziers};
    let fit: Vec<_> = pts.iter().map(|&[x, y]| base::p2(x, y)).collect();
    let pieces = fit_beziers(&fit, Closure::Closed).unwrap();
    let segs: Vec<scx_planar::Segment> = pieces
        .iter()
        .map(|&[start, c1, c2, end]| scx_planar::Segment::Cubic { start, c1, c2, end })
        .collect();
    let joins = vec![vec![true; segs.len()]];
    let doc = scx_brep::Document::default();
    let region = scx_planar::Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = with_cx(|cx| {
        scx_make::extrude_joined(
            &region,
            &joins,
            &base::plane_xy(),
            scx_make::Span::new(mm(z0), mm(z1)),
            cx,
        )
    })
    .unwrap()
    .body;
    (body, pieces)
}

/// `b` moved by `d`.
pub fn moved(b: &Brep, d: scx_num::vector3d::Vec3) -> Brep {
    let doc = scx_brep::Document::with_resolution(b.resolution());
    let mut e = b.edit();
    e.transform(&scx_num::math::Affine::translation(d), &doc)
        .unwrap();
    e.finish(&doc).unwrap().0
}

/// `b` written as an scx record and read back.
pub fn saved(b: &Brep) -> Brep {
    let doc = scx_brep::Document::with_resolution(b.resolution());
    scx_record::decode(
        &scx_record::encode(b).unwrap(),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap()
}

/// Simpson's rule for `f` on [a, b] in `n` (even) panels.
pub fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            f(a + i as f64 * h) * w
        })
        .sum::<f64>()
        * h
        / 3.0
}

/// SolidCraft's `removed_by_balls`: the material a variable round removes from a right-angled
/// edge of length `len`, what no ball reaches, the round being the union of its balls. The
/// ball at `s` along the edge has radius `law(s / len)` (the law going on past the ends along
/// its end slopes) and its centre that far from both faces. In each plane square to the edge
/// at `x`, the ray from the edge at angle θ from the first face meets the union first at the
/// least entry over the balls, and the corner up to there is taken, as far as `room(x, θ)`
/// (the body's section along the ray; ∞ where it does not end): ∫ ρ²/2 dθ, integrated over
/// `x`, both by Simpson's rule, split at `kinks` (where the law turns).
pub fn removed_by_balls(
    len: f64,
    law: &dyn Fn(f64) -> f64,
    room: &dyn Fn(f64, f64) -> f64,
    kinks: &[f64],
) -> f64 {
    let h = 1e-7;
    let (k0, k1) = (
        (law(h) - law(0.0)) / (h * len),
        (law(1.0) - law(1.0 - h)) / (h * len),
    );
    let r = |s: f64| {
        if s < 0.0 {
            law(0.0) + k0 * s
        } else if s > len {
            law(1.0) + k1 * (s - len)
        } else {
            law(s / len)
        }
    };
    let big = (0..=1000)
        .map(|i| law(f64::from(i) / 1000.0))
        .fold(0.0f64, f64::max);
    let entry = |x: f64, c: f64, sn: f64, s: f64| {
        let rr = r(s);
        let p = rr * (c + sn);
        let disc = p * p - (x - s) * (x - s) - rr * rr;
        if rr > 0.0 && disc >= 0.0 {
            p - disc.sqrt()
        } else {
            f64::INFINITY
        }
    };
    let rho = |x: f64, t: f64| {
        let (c, sn) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
        let (lo, hi, scan) = (x - 1.5 * big, x + 1.5 * big, 400);
        let step = (hi - lo) / f64::from(scan);
        let (mut best, mut at) = (f64::INFINITY, x);
        for i in 0..=scan {
            let s = lo + f64::from(i) * step;
            let e = entry(x, c, sn, s);
            if e < best {
                (best, at) = (e, s);
            }
        }
        let (mut a, mut b, g) = (at - step, at + step, (5f64.sqrt() - 1.0) / 2.0);
        for _ in 0..80 {
            let (m1, m2) = (b - g * (b - a), a + g * (b - a));
            if entry(x, c, sn, m1) < entry(x, c, sn, m2) {
                b = m2;
            } else {
                a = m1;
            }
        }
        best.min(entry(x, c, sn, 0.5 * (a + b)))
    };
    // The rays meet the union tangentially at the faces (ρ goes as the root of the angle
    // there): θ = π/4 (1 − cos(π q)) makes the integrand smooth in q.
    let area = |x: f64| {
        let q = core::f64::consts::PI;
        simpson(
            |u: f64| {
                let t = q / 4.0 * (1.0 - scx_num::fmath::cos(q * u));
                let p = rho(x, t).min(room(x, t));
                let p = if p.is_finite() { p } else { 0.0 };
                0.5 * p * p * q * q / 4.0 * scx_num::fmath::sin(q * u)
            },
            0.0,
            1.0,
            128,
        )
    };
    let mut ends = vec![0.0];
    ends.extend(kinks.iter().copied().filter(|k| *k > 0.0 && *k < len));
    ends.push(len);
    ends.windows(2)
        .map(|w| {
            let n = ((64.0 * (w[1] - w[0]) / len).ceil() as usize).max(1);
            simpson(area, w[0], w[1], 2 * n)
        })
        .sum()
}

/// No end to the body's section: the faces go on past the round.
pub fn open(_x: f64, _t: f64) -> f64 {
    f64::INFINITY
}

/// The largest size a too-large refusal names: [`InsertError::TooLarge`]'s, or a face that
/// curves tighter than the asked offset ([`TraceError::TooTight`](scx_blend::TraceError)).
pub fn named_fit(e: &InsertError) -> Option<f64> {
    match e {
        InsertError::TooLarge { fits, .. }
        | InsertError::Plan(scx_blend::PlanError::Trace {
            cause: scx_blend::TraceError::TooTight { fits, .. },
            ..
        }) => Some(*fits),
        _ => None,
    }
}
