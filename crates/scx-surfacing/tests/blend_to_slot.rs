// Written for solidcorex. Apache-2.0.
//! Blends to a rim on which a line runs smoothly into an arc (#2637): the curvature jumps there,
//! and the blend's border follows it. Judged against an integral of the blend's own law worked
//! out apart from the kernel: round both rims by the same share of their lengths, the point
//! `a + (b - a) h(u)` across, and up by the chord's third times `u - h(u)`.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use std::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{
    ChainLine, ChainPoint, EndOrder, Leave, SheetBlendError, Span, extrude, nurbs_sheet,
};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_stitch::Want;
use scx_surface::SurfaceError;
use scx_surfacing::bridge::{
    Between, BridgeError, ChainSide, FaceEnd, blend_between, boundary_gap, stitch_blend,
};
use scx_testkit::bodies::made::cylinder;

fn doc() -> Document {
    Document::default()
}

fn zone() -> f64 {
    doc().resolution().zone().mm()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn measured(b: &Brep, solid: bool) -> f64 {
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let to = RelAccuracy::new(1e-10).unwrap();
    let of = if solid { volume } else { area };
    of(b, to, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// A leg of an outline, run counter-clockwise: a line, or an arc of an ellipse with the semi-axes
/// `axes` along x and y from the angle `from` on by `turn`.
#[derive(Clone, Copy)]
enum Leg {
    Line([f64; 2], [f64; 2]),
    Arc {
        centre: [f64; 2],
        axes: [f64; 2],
        from: f64,
        turn: f64,
    },
}

const fn arc(x: f64, y: f64, r: f64, from: f64, turn: f64) -> Leg {
    Leg::Arc {
        centre: [x, y],
        axes: [r, r],
        from,
        turn,
    }
}

impl Leg {
    /// The point and the derivative at the share `t` of the leg's own parameter.
    fn at(self, t: f64) -> [[f64; 2]; 2] {
        match self {
            Self::Line(a, b) => {
                let d = [b[0] - a[0], b[1] - a[1]];
                [[a[0] + d[0] * t, a[1] + d[1] * t], d]
            }
            Self::Arc {
                centre,
                axes,
                from,
                turn,
            } => {
                let (s, c) = (from + turn * t).sin_cos();
                [
                    [centre[0] + axes[0] * c, centre[1] + axes[1] * s],
                    [-axes[0] * s * turn, axes[1] * c * turn],
                ]
            }
        }
    }

    /// The length up to the share `t`, by Simpson's rule.
    fn length(self, t: f64) -> f64 {
        let speed = |x: f64| {
            let d = self.at(x)[1];
            d[0].hypot(d[1])
        };
        match self {
            Self::Line(..) => speed(0.0) * t,
            Self::Arc { axes, .. } if axes[0] == axes[1] => speed(0.0) * t,
            Self::Arc { .. } => simpson(0.0, t, speed),
        }
    }

    fn segment(self) -> Segment {
        let q = |t: f64| Point2::new(self.at(t)[0][0], self.at(t)[0][1]);
        let (start, end, sense) = (q(0.0), q(1.0), Sense::Forward);
        match self {
            Self::Line(..) => Segment::Line { start, end },
            Self::Arc { centre, axes, .. } if axes[0] == axes[1] => Segment::Arc {
                centre: Point2::new(centre[0], centre[1]),
                start,
                end,
                sense,
            },
            Self::Arc { centre, axes, .. } => Segment::Ellipse {
                centre: Point2::new(centre[0], centre[1]),
                major: Vec2::new(axes[0], 0.0),
                ratio: axes[1] / axes[0],
                start,
                end,
                sense,
            },
        }
    }
}

const STEPS: u32 = 128;

fn simpson(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let h = (b - a) / f64::from(STEPS);
    let weight = |i: u32| match i {
        i if i == 0 || i == STEPS => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    (0..=STEPS)
        .map(|i| weight(i) * f(a + h * f64::from(i)))
        .sum::<f64>()
        * h
        / 3.0
}

/// An outline, read by its length from the point `start` (a length along it) on.
struct Outline {
    legs: Vec<Leg>,
    start: f64,
}

impl Outline {
    /// The outline that starts where it crosses the ray along +x.
    fn new(legs: Vec<Leg>) -> Self {
        let mut out = Self { legs, start: 0.0 };
        let (mut lo, mut hi) = (0.0, 0.0);
        let total = out.total();
        let side = |o: &Self, s: f64| o.at(s / total)[0];
        for k in 0..64 {
            let (a, b) = (f64::from(k) * total / 64.0, f64::from(k + 1) * total / 64.0);
            if side(&out, a)[0] > 0.0 && side(&out, a)[1] < 0.0 && side(&out, b)[1] >= 0.0 {
                (lo, hi) = (a, b);
            }
        }
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if side(&out, mid)[1] < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        out.start = hi;
        out
    }

    fn total(&self) -> f64 {
        self.legs.iter().map(|l| l.length(1.0)).sum()
    }

    /// The point at the share `f` of the whole way round, and the derivative by `f`.
    fn at(&self, f: f64) -> [[f64; 2]; 2] {
        let total = self.total();
        let mut s = (self.start + f * total).rem_euclid(total);
        for (k, l) in self.legs.iter().enumerate() {
            let length = l.length(1.0);
            if s > length && k + 1 < self.legs.len() {
                s -= length;
                continue;
            }
            let (mut lo, mut hi) = (0.0, 1.0);
            for _ in 0..50 {
                let mid = 0.5 * (lo + hi);
                if l.length(mid) < s {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let [p, d] = l.at(0.5 * (lo + hi));
            let by = total / d[0].hypot(d[1]);
            return [p, [d[0] * by, d[1] * by]];
        }
        unreachable!()
    }

    /// The shares at which its legs meet.
    fn joints(&self) -> Vec<f64> {
        let total = self.total();
        let mut s = 0.0;
        self.legs
            .iter()
            .map(|l| {
                s += l.length(1.0);
                ((s - self.start) / total).rem_euclid(1.0)
            })
            .collect()
    }

    /// Its area, by Green's theorem.
    fn area(&self) -> f64 {
        self.legs
            .iter()
            .map(|l| {
                simpson(0.0, 1.0, |t| {
                    let [p, d] = l.at(t);
                    0.5 * (p[0] * d[1] - p[1] * d[0])
                })
            })
            .sum()
    }

    /// Its prism from `z` up by `h`.
    fn prism(&self, z: f64, h: f64) -> Brep {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        if let &[Leg::Arc { axes, .. }] = self.legs.as_slice() {
            return cylinder(&frame, mm(axes[0]), mm(h), &doc()).unwrap().body;
        }
        let sides = self.legs.iter().map(|l| l.segment()).collect();
        let region = Region::new(sides, Vec::new(), doc().resolution()).unwrap();
        with_cx(|cx| extrude(&region, &frame, Span::new(mm(0.0), mm(h)), cx))
            .unwrap()
            .body
    }

    fn seam(&self, z: f64) -> Point3 {
        let p = self.at(0.0)[0];
        Point3::new(p[0], p[1], z)
    }
}

fn circle(r: f64) -> Outline {
    Outline::new(vec![arc(0.0, 0.0, r, 0.0, 2.0 * PI)])
}

/// A slot `l` between its ends' centres, its ends half circles of radius `r`.
fn slot(l: f64, r: f64) -> Outline {
    let x = 0.5 * l;
    Outline::new(vec![
        Leg::Line([-x, -r], [x, -r]),
        arc(x, 0.0, r, -FRAC_PI_2, PI),
        Leg::Line([x, r], [-x, r]),
        arc(-x, 0.0, r, FRAC_PI_2, PI),
    ])
}

/// An oval with flats `l` long: between them half ellipses `out` long and `r` high, each in two
/// quarters, which meet without a jump in curvature.
fn oval(l: f64, out: f64, r: f64) -> Outline {
    let x = 0.5 * l;
    let quarter = |x: f64, from: f64| Leg::Arc {
        centre: [x, 0.0],
        axes: [out, r],
        from,
        turn: FRAC_PI_2,
    };
    Outline::new(vec![
        Leg::Line([-x, -r], [x, -r]),
        quarter(x, -FRAC_PI_2),
        quarter(x, 0.0),
        Leg::Line([x, r], [-x, r]),
        quarter(-x, FRAC_PI_2),
        quarter(-x, PI),
    ])
}

/// A rectangle `2 x` by `2 y` with corners rounded by `r`.
fn rounded(x: f64, y: f64, r: f64) -> Outline {
    let (i, j, q) = (x - r, y - r, FRAC_PI_2);
    Outline::new(vec![
        Leg::Line([-i, -y], [i, -y]),
        arc(i, -j, r, -q, q),
        Leg::Line([x, -j], [x, j]),
        arc(i, j, r, 0.0, q),
        Leg::Line([i, y], [-i, y]),
        arc(-i, j, r, q, q),
        Leg::Line([-x, j], [-x, -j]),
        arc(-i, -j, r, PI, q),
    ])
}

/// A half circle of radius `r` with straight sides `l` long and a flat back: two sharp corners
/// and two places where a line runs into the arc.
fn dee(l: f64, r: f64) -> Outline {
    let x = 0.5 * l;
    Outline::new(vec![
        Leg::Line([-x, -r], [x, -r]),
        arc(x, 0.0, r, -FRAC_PI_2, PI),
        Leg::Line([x, r], [-x, r]),
        Leg::Line([-x, r], [-x, -r]),
    ])
}

/// The volume under the blend from `a` at height 0 to `b` at `rise`, both ends held to `order`:
/// the flux of `(x, y, 0) / 2` through it.
fn skirt(a: &Outline, b: &Outline, rise: f64, order: EndOrder) -> f64 {
    let ease = |u: f64| match order {
        EndOrder::G0 => (u, 1.0),
        EndOrder::G1 => (u * u * (3.0 - 2.0 * u), 6.0 * u * (1.0 - u)),
        EndOrder::G2 => (
            u.powi(3) * (10.0 - 15.0 * u + 6.0 * u * u),
            30.0 * (u * (1.0 - u)).powi(2),
        ),
        EndOrder::G3 => (
            u.powi(4) * (35.0 - 84.0 * u + 70.0 * u * u - 20.0 * u.powi(3)),
            140.0 * (u * (1.0 - u)).powi(3),
        ),
    };
    let mut places: Vec<f64> = [0.0, 1.0]
        .into_iter()
        .chain(a.joints())
        .chain(b.joints())
        .collect();
    places.sort_by(f64::total_cmp);
    places
        .windows(2)
        .filter(|w| w[1] - w[0] > 1e-9)
        .map(|w| {
            simpson(w[0], w[1], |f| {
                // just inside the stretch at its ends, where a joint has two tangents
                let f = f.clamp(w[0] + 1e-12, w[1] - 1e-12);
                let ([p, dp], [q, dq]) = (a.at(f), b.at(f));
                let (x, y) = (q[0] - p[0], q[1] - p[1]);
                let (dx, dy) = (dq[0] - dp[0], dq[1] - dp[1]);
                let chord = (x * x + y * y + rise * rise).sqrt();
                let turn = (x * dx + y * dy) / chord;
                simpson(0.0, 1.0, |u| {
                    let (h, dh) = ease(u);
                    let at = [p[0] + x * h, p[1] + y * h];
                    let along = [dp[0] + dx * h, dp[1] + dy * h, turn / 3.0 * (u - h)];
                    let up = [x * dh, y * dh, rise * dh + chord / 3.0 * (1.0 - dh)];
                    0.5 * (at[0] * (along[1] * up[2] - along[2] * up[1])
                        + at[1] * (along[2] * up[0] - along[0] * up[2]))
                })
            })
        })
        .sum()
}

/// Whether the edge `e` of `b` lies at height `z`.
fn level(b: &Brep, e: EdgeId, z: f64) -> bool {
    match b.edge(e).unwrap().shape() {
        EdgeShape::Curve { curve, interval } => (0..=4).all(|i| {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 4.0;
            (curve.point(t).z - z).abs() < 1e-9
        }),
        EdgeShape::Collapsed => false,
    }
}

/// `b` without its cap at height `z`.
fn open_at(b: &Brep, z: f64) -> Brep {
    let gone: Vec<_> = b
        .faces()
        .filter(|f| (f.record().loops.iter().flat_map(|l| &l.uses)).all(|u| level(b, u.edge, z)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(gone.len(), 1);
    b.without_faces(&gone, &doc()).unwrap()
}

/// The edges of `b` at height `z`, run on from one another.
fn ring(b: &Brep, z: f64) -> Vec<EdgeId> {
    let flat: Vec<_> = b.edges().filter(|e| level(b, e.id(), z)).collect();
    let mut out = vec![flat[0].id()];
    let mut end = flat[0].ends()[1];
    while out.len() < flat.len() {
        let next = flat
            .iter()
            .find(|e| !out.contains(&e.id()) && e.ends().contains(&end))
            .unwrap();
        let [s, t] = next.ends();
        end = if s == end { t } else { s };
        out.push(next.id());
    }
    out
}

fn side<'a>(
    body: &'a Brep,
    chain: &'a [EdgeId],
    order: EndOrder,
    seam: Option<Point3>,
) -> ChainSide<'a> {
    ChainSide {
        body,
        chain,
        order,
        align: None,
        seam,
    }
}

fn blend(a: &ChainSide<'_>, b: &ChainSide<'_>) -> Result<Between, BridgeError> {
    with_cx(|cx| blend_between(a, b, [0.0; 2], 41, cx))
}

fn solid(a: &ChainSide<'_>, b: &ChainSide<'_>, out: &Between) -> Brep {
    let s = with_cx(|cx| stitch_blend(a, b, out, Want::Solid, cx)).unwrap();
    let r = with_cx(|cx| scx_check::check(&s, cx, Scope::Full).unwrap());
    assert!(r.is_clean() && r.class == Class::Solid, "{r:?}");
    s
}

/// `low` 10 high and `high` standing 5 above it, all `k` times as large, joined by a blend held to
/// `order` at both ends: one closed body of the volume the law gives, at `k = 1` asked for from
/// either side (a sewing takes seconds).
fn joined(case: &str, low: &Outline, high: &Outline, k: f64, order: EndOrder, faces: usize) {
    let bl = open_at(&low.prism(0.0, 10.0 * k), 10.0 * k);
    let bh = open_at(&high.prism(15.0 * k, 10.0 * k), 15.0 * k);
    let (rl, rh) = (ring(&bl, 10.0 * k), ring(&bh, 15.0 * k));
    let sl = side(&bl, &rl, order, Some(low.seam(10.0 * k)));
    let sh = side(&bh, &rh, order, Some(high.seam(15.0 * k)));
    let between = skirt(low, high, 5.0 * k, order);
    let want = between + 10.0 * k * (low.area() + high.area());
    let sides = [(&sl, &sh), (&sh, &sl)];
    for (a, b) in sides.into_iter().take(if k == 1.0 { 2 } else { 1 }) {
        let out = blend(a, b).unwrap();
        assert!(out.gap.upper() <= zone(), "{case} {k}: {:?}", out.gap);
        assert_eq!(out.faces.len(), faces, "{case} {k}");
        let sheets: f64 = (out.faces.iter())
            .map(|f| measured(&f.blend.made.as_ref().unwrap().body, false))
            .sum();
        let s = solid(a, b, &out);
        assert_eq!(
            s.faces().count(),
            bl.faces().count() + bh.faces().count() + faces
        );
        // the border strays by less than the zone, and the sheet between with it
        let (got, room) = (measured(&s, true), sheets * zone() + 1e-9 * want);
        assert!(
            (got - want).abs() < room,
            "{case} {k}: {got} against {want}"
        );
    }
}

/// Each outline above a round post at three sizes, and below one.
fn to_a_post(case: &str, of: impl Fn(f64) -> Outline, faces: usize) {
    for k in [0.1, 1.0, 10.0] {
        joined(case, &circle(8.0 * k), &of(k), k, EndOrder::G1, faces);
    }
    joined(case, &of(1.0), &circle(8.0), 1.0, EndOrder::G1, faces);
}

#[test]
fn a_post_blends_to_a_slot() {
    to_a_post("slot", |k| slot(9.0 * k, 2.5 * k), 1);
}

#[test]
fn a_post_blends_to_a_rounded_rectangle() {
    to_a_post("rounded", |k| rounded(6.0 * k, 4.0 * k, 1.5 * k), 1);
}

#[test]
fn a_post_blends_to_an_outline_with_corners_and_smooth_joints() {
    to_a_post("dee", |k| dee(5.0 * k, 3.5 * k), 2);
}

#[test]
fn a_post_blends_to_an_oval_with_flats() {
    to_a_post("oval", |k| oval(6.0 * k, 4.0 * k, 3.0 * k), 1);
}

/// Jumps on both rims, at other shares of their lengths.
#[test]
fn a_slot_blends_to_a_rounded_rectangle() {
    for k in [0.1, 1.0, 10.0] {
        let (a, b) = (slot(9.0 * k, 2.5 * k), rounded(6.0 * k, 4.0 * k, 1.5 * k));
        joined("slot to rounded", &a, &b, k, EndOrder::G1, 1);
    }
}

/// The same border where the ends are held to no direction, to the curvature and to its change.
#[test]
fn the_border_is_met_at_every_order() {
    for order in [EndOrder::G0, EndOrder::G2, EndOrder::G3] {
        let (a, b) = (circle(8.0), slot(9.0, 2.5));
        joined("slot", &a, &b, 1.0, order, 1);
        joined("dee", &a, &dee(5.0, 3.5), 1.0, order, 2);
    }
}

/// A rounding small against the whole rim has spans of its own.
#[test]
fn a_small_rounding_on_a_long_rim_is_followed() {
    let (a, b) = (circle(60.0), rounded(50.0, 30.0, 0.5));
    joined("small rounding", &a, &b, 1.0, EndOrder::G1, 1);
}

/// The size of the issue, its starts left to the blend: the circle's own, on +x, and the slot's
/// point nearest it. solidcore's body is 3450.0805, its one cubic sewn 7e-5 or more off the slot.
#[test]
fn the_slot_of_the_issue_is_sewn() {
    let (low, high) = (circle(8.0), slot(8.0, 3.0));
    let bl = open_at(&low.prism(0.0, 10.0), 10.0);
    let bh = open_at(&high.prism(15.0, 10.0), 15.0);
    let (rl, rh) = (ring(&bl, 10.0), ring(&bh, 15.0));
    let a = side(&bl, &rl, EndOrder::G1, None);
    let b = side(&bh, &rh, EndOrder::G1, None);
    let out = blend(&a, &b).unwrap();
    assert_eq!(out.faces[0].ends, [[FaceEnd::Round; 2]; 2]);
    let got = measured(&solid(&a, &b, &out), true);
    let want = skirt(&low, &high, 5.0, EndOrder::G1) + 10.0 * (low.area() + high.area());
    assert!((got - want).abs() < 3e-3, "{got} against {want}");
}

/// A border that does miss its edges is said to, by how far, and is not sewn to them.
#[test]
fn a_border_off_its_edge_is_still_refused() {
    let (low, high, wide) = (circle(8.0), slot(8.0, 3.0), slot(8.0, 3.01));
    let bl = open_at(&low.prism(0.0, 10.0), 10.0);
    let bh = open_at(&high.prism(15.0, 10.0), 15.0);
    let bw = open_at(&wide.prism(15.0, 10.0), 15.0);
    let (rl, rh, rw) = (ring(&bl, 10.0), ring(&bh, 15.0), ring(&bw, 15.0));
    let a = side(&bl, &rl, EndOrder::G1, None);
    let b = side(&bh, &rh, EndOrder::G1, None);
    let off = side(&bw, &rw, EndOrder::G1, None);
    let out = blend(&a, &b).unwrap();
    let surface = &out.faces[0].blend.surface;
    let on = with_cx(|cx| boundary_gap(&a, &b, surface, cx)).unwrap();
    assert_eq!(on.exceeds(zone()), Some(false), "{on:?}");
    let gap = with_cx(|cx| boundary_gap(&a, &off, surface, cx)).unwrap();
    assert_eq!(gap.exceeds(zone()), Some(true), "{gap:?}");
    assert!(with_cx(|cx| stitch_blend(&a, &off, &out, Want::Solid, cx)).is_err());
}

/// A slot too large for the most stations a blend takes: the distance stated is the gap's, not
/// one as large as the rim.
#[test]
fn a_gap_past_the_zone_is_stated_closely() {
    let (low, high) = (circle(8000.0), slot(8000.0, 3000.0));
    let bl = open_at(&low.prism(0.0, 10.0), 10.0);
    let bh = open_at(&high.prism(5010.0, 10.0), 5010.0);
    let (rl, rh) = (ring(&bl, 10.0), ring(&bh, 5010.0));
    let a = side(&bl, &rl, EndOrder::G1, None);
    let b = side(&bh, &rh, EndOrder::G1, None);
    let out = blend(&a, &b).unwrap();
    assert_eq!(out.gap.exceeds(zone()), Some(true), "{:?}", out.gap);
    assert!(out.gap.upper() < 3.0 * out.gap.lower(), "{:?}", out.gap);
    assert!(matches!(
        with_cx(|cx| stitch_blend(&a, &b, &out, Want::Solid, cx)),
        Err(BridgeError::GapPastZone { .. })
    ));
}

/// The wall over `slot(2 x, r)` from `z[0]` to `z[1]`, moved by `by` along x, in one spline edge
/// round: its quarter arcs and lines are held exactly with a knot between each two. Half way up it
/// is drawn towards `belly` times the outline; at 1 it is upright.
fn spline_wall(x: f64, r: f64, z: [f64; 2], belly: f64, by: f64) -> Brep {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    // control points and weights, from the middle of the lower line round
    let round = [
        ([0.0, -r], 1.0),
        ([0.5 * x, -r], 1.0),
        ([x, -r], 1.0),
        ([x + r, -r], w),
        ([x + r, 0.0], 1.0),
        ([x + r, r], w),
        ([x, r], 1.0),
        ([0.0, r], 1.0),
        ([-x, r], 1.0),
        ([-x - r, r], w),
        ([-x - r, 0.0], 1.0),
        ([-x - r, -r], w),
        ([-x, -r], 1.0),
        ([-0.5 * x, -r], 1.0),
        ([0.0, -r], 1.0),
    ];
    // spans that give one speed on both sides of every joint
    let quarter = 2.0 * w * r;
    let mut knots = vec![0.0; 3];
    let mut at = 0.0;
    for span in [x, quarter, quarter, 2.0 * x, quarter, quarter, x] {
        at += span;
        knots.extend([at; 2]);
    }
    knots.push(at);
    let (mut net, mut weights) = (Vec::new(), Vec::new());
    for (z, f) in [(z[0], 1.0), (0.5 * (z[0] + z[1]), belly), (z[1], 1.0)] {
        net.extend(round.iter().map(|(p, _)| [p[0] * f + by, p[1] * f, z]));
        weights.extend(round.iter().map(|&(_, w)| w));
    }
    let wall = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(2, knots).unwrap(),
        Net::new(3, round.len(), net).unwrap(),
        Some(Net::new(3, round.len(), weights).unwrap()),
    )
    .unwrap();
    with_cx(|cx| nurbs_sheet(wall, None, cx)).unwrap().body
}

/// The same blend to a slot in one spline edge as to the slot's four edges.
#[test]
fn a_slot_in_one_spline_edge_is_followed_too() {
    let wall = spline_wall(4.0, 3.0, [15.0, 25.0], 1.0, 0.0);
    let low = circle(8.0).prism(0.0, 10.0);
    let (rl, rh) = (ring(&low, 10.0), ring(&wall, 15.0));
    assert_eq!(rh.len(), 1);
    let a = side(&low, &rl, EndOrder::G1, None);
    let b = side(&wall, &rh, EndOrder::G1, None);
    let out = blend(&a, &b).unwrap();
    assert_eq!(out.faces.len(), 1);
    assert!(out.gap.upper() <= zone(), "{:?}", out.gap);
}

/// The places where the curvature jumps, read round a chain.
fn jumps(
    b: &Brep,
    chain: &[EdgeId],
    grant: &mut Budget,
    stop: &Stop,
) -> Result<Vec<ChainPoint>, SheetBlendError> {
    let (mut free, never) = (Budget::unlimited(), Stop::new());
    ChainLine::new(
        b,
        chain,
        true,
        Vec3::new(0.0, 0.0, 1.0),
        Leave::Across,
        0.2,
        EndOrder::G1,
        doc().resolution(),
        &mut free,
        &never,
    )?
    .jumps(grant, stop)
}

/// A slot's curvature jumps at its four joints, from whichever edge and whichever way the chain
/// is read; a circle's in two halves nowhere; a half circle's with a flat back only where it is
/// smooth. Each place is paid for before it is read.
#[test]
fn curvature_jumps_where_a_line_runs_into_an_arc() {
    let read = |o: &Outline, turn: usize, back: bool| {
        let b = open_at(&o.prism(0.0, 10.0), 10.0);
        let mut chain = ring(&b, 10.0);
        chain.rotate_left(turn);
        if back {
            chain.reverse();
        }
        let found = jumps(&b, &chain, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let mut at: Vec<[f64; 2]> = found.iter().map(|c| [c.point().x, c.point().y]).collect();
        at.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
        at
    };
    let near = |got: &[[f64; 2]], want: &[[f64; 2]]| {
        assert_eq!(got.len(), want.len(), "{got:?}");
        for (g, w) in got.iter().zip(want) {
            assert!((g[0] - w[0]).hypot(g[1] - w[1]) < 1e-9, "{got:?}");
        }
    };
    let joints = [[-4.0, -3.0], [-4.0, 3.0], [4.0, -3.0], [4.0, 3.0]];
    for turn in 0..4 {
        for back in [false, true] {
            near(&read(&slot(8.0, 3.0), turn, back), &joints);
        }
    }
    let halves = Outline::new(vec![
        arc(0.0, 0.0, 5.0, 0.0, PI),
        arc(0.0, 0.0, 5.0, PI, PI),
    ]);
    near(&read(&halves, 0, false), &[]);
    near(&read(&dee(5.0, 3.5), 0, false), &[[2.5, -3.5], [2.5, 3.5]]);

    let b = open_at(&slot(8.0, 3.0).prism(0.0, 10.0), 10.0);
    let chain = ring(&b, 10.0);
    let mut enough = Budget::unlimited();
    jumps(&b, &chain, &mut enough, &Stop::new()).unwrap();
    let used = enough.used();
    assert!(jumps(&b, &chain, &mut Budget::new(used), &Stop::new()).is_ok());
    for short in 0..used {
        let e = jumps(&b, &chain, &mut Budget::new(short), &Stop::new()).unwrap_err();
        assert!(
            matches!(e, SheetBlendError::Surface(SurfaceError::Exhausted(_))),
            "{e:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    let e = jumps(&b, &chain, &mut Budget::unlimited(), &stop).unwrap_err();
    assert!(
        matches!(e, SheetBlendError::Surface(SurfaceError::Stopped)),
        "{e:?}"
    );
}

/// Ends held to the bend of spline walls: an upright one's is none but for its rounding, 1e-31 of
/// the tangent handle, and the sheet is the one between the same walls of planes and cylinders. A
/// bellied one's is held as well, both also 10,000 from the origin and 0.05 apart.
#[test]
fn a_slot_between_spline_walls_holds_their_bend() {
    let sheet = |out: &Between| measured(&out.faces[0].blend.made.as_ref().unwrap().body, false);
    for order in [EndOrder::G2, EndOrder::G3] {
        for (gap, by) in [(5.0, 0.0), (0.05, 10_000.0)] {
            for belly in [1.0, 1.1] {
                let low = spline_wall(2.0, 5.0, [0.0, 10.0], belly, by);
                let high = spline_wall(4.0, 3.0, [10.0 + gap, 25.0], belly, by);
                let (rl, rh) = (ring(&low, 10.0), ring(&high, 10.0 + gap));
                let out = blend(
                    &side(&low, &rl, order, None),
                    &side(&high, &rh, order, None),
                )
                .unwrap();
                assert!(out.gap.upper() <= zone(), "{order:?} {gap} {belly}");
                if belly == 1.0 && by == 0.0 {
                    let low = open_at(&slot(4.0, 5.0).prism(0.0, 10.0), 10.0);
                    let high = open_at(&slot(8.0, 3.0).prism(10.0 + gap, 10.0), 10.0 + gap);
                    let (rl, rh) = (ring(&low, 10.0), ring(&high, 10.0 + gap));
                    let start = |z| Some(Point3::new(0.0, if z > 10.0 { -3.0 } else { -5.0 }, z));
                    let same = blend(
                        &side(&low, &rl, order, start(10.0)),
                        &side(&high, &rh, order, start(10.0 + gap)),
                    )
                    .unwrap();
                    let (got, want) = (sheet(&out), sheet(&same));
                    assert!((got - want).abs() < 1e-4 * want, "{got} against {want}");
                }
            }
        }
    }
}

/// Slots in one spline edge are met within the zone at every size their four edges are, with fewer
/// than twice the stations: an edge's arc length is read from knot to knot, so the stations beside
/// a joint are even. The count is not the same, as a rim of one edge is refined all round.
#[test]
fn a_slot_in_one_spline_edge_is_met_at_every_size() {
    for k in [1.0, 3.0, 10.0] {
        let (zl, zh) = (10.0 * k, 15.0 * k);
        let read = |low: &Brep, high: &Brep| {
            let (rl, rh) = (ring(low, zl), ring(high, zh));
            let out = blend(
                &side(low, &rl, EndOrder::G1, Some(Point3::new(0.0, -5.0 * k, zl))),
                &side(
                    high,
                    &rh,
                    EndOrder::G1,
                    Some(Point3::new(0.0, -3.0 * k, zh)),
                ),
            )
            .unwrap();
            assert!(out.gap.upper() <= zone(), "{k}: {:?}", out.gap);
            out.faces[0].stations
        };
        let four = [
            open_at(&slot(4.0 * k, 5.0 * k).prism(0.0, zl), zl),
            open_at(&slot(8.0 * k, 3.0 * k).prism(zh, 10.0 * k), zh),
        ];
        let one = [
            spline_wall(2.0 * k, 5.0 * k, [0.0, zl], 1.0, 0.0),
            spline_wall(4.0 * k, 3.0 * k, [zh, 25.0 * k], 1.0, 0.0),
        ];
        let want = read(&four[0], &four[1]);
        for (low, high) in [(&one[0], &one[1]), (&one[0], &four[1]), (&four[0], &one[1])] {
            let got = read(low, high);
            assert!(got < 2 * want, "{k}: {got} against {want}");
        }
    }
}
