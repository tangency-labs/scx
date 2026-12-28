// Written for solidcorex. Apache-2.0.
//! How far a placed copy's stored records stand from the exact image of its source's, and
//! what that can add to its mass properties (PF7112).
//!
//! [`Mass::moved`] is the mass of the source's exact image. A copy stored in `f64` is not
//! that image: its frames and control points are rounded. [`Placement::between`] reads both
//! bodies' records and bounds the difference, so it depends on nothing the transform
//! promises; [`Mass::placed`] adds the bound to the errors, or gives nothing where the bound
//! is over the accuracy asked, and the copy is integrated itself.
//!
//! **What must be the same.** Each face's id, kind, sizes, sense, knots and weights, the
//! regions on its sides, and every piece its integral runs along (`face::pieces`: the
//! pcurves, their intervals and senses, the joins, which uses are closed by a strip), to the
//! bit. So both integrals run over the same uv with the same strips and fans, and differ only
//! by `D(u, v) = S'(u, v) - M S(u, v)`, `M` the map. Anything else gives `None`. A turn keeps
//! every size and uv to the bit (row PF7245), so its rounding is no such difference.
//!
//! **The patches.** Let `e` bound `|D|`, `U, V` the source's derivatives, `a, b` those of
//! `D`. The area vector `S_u x S_v` differs by at most `B = U b + V a + a b`, so the area by
//! `∫B`. On the way from the image to the copy (`M S + s D`, `s` in `[0, 1]`) the patch sweeps
//! at most `e A*`, `A* = A0 + ∫ (U b + V a)/2 + a b/3`.
//!
//! - An analytic face's copy is an affine image of the source, `M'` on the frames, so `D` is
//!   the affine map `M' - M` at the face's points: with `n` the norm of its linear part `B` is
//!   within `(2 n + n^2)` of the area element itself, a pole's too.
//! - A net's `D` is the rational surface of the differenced homogeneous points
//!   `U_i = H'_i - R H_i - w_i t` on the same weights, bounded on each cell between knots from
//!   the control points that act there.
//! - A strip and a fan are ruled between points bounded so.
//!
//! **The strips' and fans' own area** (PF7143). Each counts by the part of its area vector `N`
//! along the face's unit normal `n`, which changes by at most `|dN| + |N| |dn|`. `|dN|` follows
//! from the rails' differences as the flux does. `n` turns by at most `2 |d(S_u x S_v)|` over
//! the length of `S_u x S_v`: for an affine image twice its share of the area element, for a net
//! `2 B` over the least length, enclosed along the closed pieces ([`net_turn`]). A map a little off
//! rigid adds four times that ([`Mass::moved`] scales the face's area whole, and a strip may count
//! against it). Which of two normals a corner's fan was read along is no part of this: the
//! source's error holds the whole fan whichever it was ([`crate::closure::fan`]).
//!
//! **How often a place is covered.** The integral takes `F` over the uv by the signed count
//! `m(u, v)` of the boundary's crossings of the line `u` above `v`, `u` read in one period. The
//! boundary closes but for whole periods, and its turns along `u` cancel (`face::pieces` refuses
//! the rest), so the crossings of each line cancel in sum and `|m|` is at most half their number,
//! and zero outside the pieces' own range `H` of `v`. Over a stretch of `u` the sum of all visits is
//! therefore at most `∫∫ |m| <= H ∫|du| / 2`, the `|du|` run there by all the pieces, whatever
//! their lift: a rectangle's own area, more for a hole, a lap of any width or a thread of many
//! turns, and never less than the visits, also where windings cancel. Every integral above is
//! charged by it, a net's per knot span of `u`, the lifts of `v` each their length; the largest
//! values are not. Nothing is asked of the face: one that laps itself pays for it, and where
//! that is over the accuracy the copy is integrated. The pieces' ends meet to a rounding `g`: closing the
//! gaps adds `g / 2`, and leaving them out again `g`, to `∫|du| / 2` ([`Run::loose`]).
//!
//! **The walls.** A flux through a patch changes by its field's divergence over the volume
//! swept and by the flux through the wall its boundary sweeps, at most the field there times
//! `e` times the boundary's length. Neighbours' walls cancel only where their images of an
//! edge are the same bits, so every wall is counted: no closedness is assumed.
//!
//! With `L` the reach about the reference, a volume moment of degree `k` has a field within
//! `L^(k+1)` whose divergence is within `L^k`: it changes by at most `L^k (swept + L walls)`.

use core::convert::Infallible;

use scx_brep::{Brep, Face, FaceSide};
use scx_curve::{Curve, Curve2};
use scx_num::budget::Budget;
use scx_num::domain::ParamDomain;
use scx_num::eft::two_prod;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_surface::patch::Patch as Piecewise;

use crate::axial::Axial;
use crate::body::{counts_in_area, volume_sign};
use crate::closure::Strip;
use crate::face::{Corner, EVAL_ROUNDINGS, Path, Piece, pieces};
use crate::moved::{Motion, NEARLY_RIGID, off_rigid};
use crate::rounding::{Sum, gamma};
use crate::spec::{Mass, MassErrors, RelAccuracy, Sym3};

/// Over what is left out of a bound that is a fixed factor of it: the stretch of a map as near
/// rigid as [`Placement::between`] takes, under `1 + NEARLY_RIGID`, and the rounding of sums and
/// products of terms none of which is negative, `n` of them within `1 + 2 n eps` (so past 10^9
/// terms). A difference that cancels, a net past its end and a frame off square are each bounded
/// where they arise.
const UP: f64 = 1.0 + 16.0 * NEARLY_RIGID;
/// The most the rational quarter arc's speed is over its radius: at its middle,
/// `4 (sqrt(2) - 1)` for a parameter over `[0, 1]`.
const QUARTER: f64 = 4.0 * (core::f64::consts::SQRT_2 - 1.0);
/// The parts a curved pcurve is enclosed in.
const PARTS: u32 = 4;
/// How often a part is halved that is not read closely ([`loosely`]): a curve traced on a cylinder
/// turns with no useful bound over a part of half a turn or more, and a thread's edge has many
/// turns in one.
const HALVINGS: u32 = 8;
/// How far past a net's end, of its end span, a trim may run: a rounding of its uv. The net's
/// end pieces run on there, bounded in [`net_patch`]; a trim farther out is not read.
const PAST: f64 = 1e-9;

/// A copy's place: the rigid move from its source and bounds of how far its stored records
/// stand from the source's exact image under it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Placement {
    motion: Motion,
    /// The most a point stands off.
    drift: f64,
    /// The volume the volume faces, strips and fans sweep, and what the closure's own model
    /// (the tubes and balls it cannot count) may gain.
    swept: f64,
    /// Their walls' area.
    walls: f64,
    /// The counted area's change: the faces', and their strips' and fans'.
    area: f64,
    /// Each counted face's area, and its strips' and fans', times how far it stands off.
    shifted: f64,
}

/// What a patch adds.
#[derive(Clone, Copy, Default)]
struct Patch {
    /// The most a point stands off.
    e: f64,
    /// The area bound `A0`.
    a0: f64,
    /// `∫B`.
    b: f64,
    swept: f64,
    /// The image's largest derivatives, and the difference's.
    speed: [f64; 2],
    slip: [f64; 2],
    /// The most the unit normal turns, where one bound holds over the whole face.
    turn: Option<f64>,
}

/// `q - A p` for the point `p = h / w` and its stored image `q`, both times `w`; for a
/// direction `w = 0`. The sum of its error's bounds beside it. The products and the sum are
/// exact to a second rounding: a coordinate the map keeps to the bit gives 0, and a bound near 1e-32
/// of its size.
fn off(a: &Affine, h: [f64; 3], w: f64, q: [f64; 3]) -> (Vec3, f64) {
    let [x, y, z] = [a.x_axis(), a.y_axis(), a.z_axis()];
    let t = a.translation_part();
    let [hx, hy, hz] = h;
    let mut slack = 0.0;
    let mut row = |[a, b, c, t]: [f64; 4], q: f64| {
        let mut s = Sum::default();
        s.add(q);
        for (m, x) in [(t, w), (a, hx), (b, hy), (c, hz)] {
            let (p, e) = two_prod(-m, x);
            s.add(p);
            s.add(e);
        }
        slack += s.bound() + f64::MIN_POSITIVE;
        s.value()
    };
    let [qx, qy, qz] = q;
    let v = Vec3::new(
        row([x.x, y.x, z.x, t.x], qx),
        row([x.y, y.y, z.y, t.y], qy),
        row([x.z, y.z, z.z, t.z], qz),
    );
    (v, slack)
}

const fn array(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

/// The norm of [`off`] for a point.
fn off_point(a: &Affine, p: Point3, q: Point3) -> f64 {
    let (v, slack) = off(a, [p.x, p.y, p.z], 1.0, [q.x, q.y, q.z]);
    v.length() + slack
}

/// The norm of [`off`] for a direction.
fn off_dir(a: &Affine, p: Vec3, q: Vec3) -> f64 {
    let (v, slack) = off(a, array(p), 0.0, array(q));
    v.length() + slack
}

/// How far the affine map from the image of `f` to `g` stands off: its translation at the
/// frame's origin, and its linear part's norm.
fn off_frame(a: &Affine, f: &Frame, g: &Frame) -> (f64, f64) {
    let axes = [
        (f.x().as_vec(), g.x().as_vec()),
        (f.y().as_vec(), g.y().as_vec()),
        (f.z().as_vec(), g.z().as_vec()),
    ];
    let sum: f64 = axes
        .iter()
        .map(|&(p, q)| {
            let d = off_dir(a, p, q);
            d * d
        })
        .sum();
    (off_point(a, f.origin(), g.origin()), sum.sqrt())
}

/// A part of a piece, along `u`.
#[derive(Clone, Copy)]
struct Part {
    lo: f64,
    hi: f64,
    /// The length it runs, at most.
    along: f64,
    /// Whether it runs one way only, so over each `u` of its range at most once.
    once: bool,
}

/// The uv a face's pieces run over, and the lengths they run along `u` and along `v`.
struct Run {
    lo: [f64; 2],
    hi: [f64; 2],
    along: [f64; 2],
    parts: Vec<Part>,
    /// What the gaps between the pieces' ends may add to half the length run along `u`.
    loose: f64,
}

impl Run {
    fn empty() -> Self {
        Self {
            lo: [f64::INFINITY; 2],
            hi: [f64::NEG_INFINITY; 2],
            along: [0.0; 2],
            parts: Vec::new(),
            loose: 0.0,
        }
    }

    /// The visits of all the `u` in the span `[a, b]`, summed: half the length the pieces run
    /// there, in any period. Times a range of `v` it bounds what the integral covers.
    fn visits(&self, (a, b): (f64, f64), period: Option<f64>) -> f64 {
        let run: f64 = self
            .parts
            .iter()
            .map(|p| {
                let over = overlap((a, b), period, (p.lo, p.hi));
                if p.once || over <= 0.0 {
                    over.min(p.along)
                } else {
                    p.along
                }
            })
            .sum();
        0.5 * run + self.loose
    }

    /// The visits of every `u`.
    fn all_visits(&self) -> f64 {
        0.5 * self.parts.iter().map(|p| p.along).sum::<f64>() + self.loose
    }
}

/// The length of `[lo, hi]` inside the span `[a, b]`, in every period of a direction that has one.
fn overlap((a, b): (f64, f64), period: Option<f64>, (lo, hi): (f64, f64)) -> f64 {
    let Some(p) = period else {
        return (hi.min(b) - lo.max(a)).max(0.0);
    };
    // The length of the copies of the span below `x`, counted from `a`; it does not jump.
    let below = |x: f64| {
        let turns = ((x - a) / p).floor();
        turns * (b - a) + (x - a - turns * p).clamp(0.0, b - a)
    };
    let rounds = 16.0 * f64::EPSILON * (lo.abs() + hi.abs() + a.abs() + p);
    (below(hi) - below(lo)).max(0.0) + rounds
}

/// Whether a part's enclosure `x`, `d` over `dt` tells little: it is not finite, or the length it
/// allows is over eight times the range it stays in, by more than a millionth of its place. A
/// quarter of a circle's is under four times.
fn loosely(x: Ivl, d: Ivl, dt: f64) -> bool {
    let (wide, along) = (x.hi - x.lo, d.mag() * dt);
    let far = x.lo.abs().max(x.hi.abs());
    !(wide.is_finite() && along <= 8.0 * wide + 1e-6 * far)
}

/// Total variation of a spherical coordinate on a circular arc. Near a pole the
/// largest speed can occur over a tiny fraction of the interval (#825). In the
/// sphere's frame each of x, y and z has trigonometric degree one. Longitude
/// turns where x y' - y x' vanishes, latitude where
/// (x² + y²) z' - z (x x' + y y') does. Each has degree at most three, hence
/// at most six zeros in less than a turn unless identically zero. The chart's
/// rational arc parameters are monotone in those angles. Count all seven runs,
/// retaining the derivative bound on a singular or unbounded piece.
fn travel(curve: &Curve2, dt: f64, range: Ivl, slope: Ivl) -> f64 {
    let length = slope.mag() * dt;
    if let Curve2::OnChart(c) = curve
        && matches!(c.chart().kind(), scx_curve::ChartKind::Sphere)
        && matches!(c.curve(), Curve::Circle(_))
        && dt * c.shift().stretch() <= 6.0
        && length.is_finite()
        && range.is_finite()
    {
        return length.min(7.0 * (range.hi - range.lo));
    }
    length
}

/// The length a piece runs along `u` and along `v`, at most, and its box.
fn run_of(p: &Piece<'_>) -> Run {
    let mut run = Run::empty();
    let mut ran = Vec::new();
    let mut hold = |i: usize, lo: f64, hi: f64, along: f64| {
        if let (Some(l), Some(h), Some(s)) =
            (run.lo.get_mut(i), run.hi.get_mut(i), run.along.get_mut(i))
        {
            *l = l.min(lo);
            *h = h.max(hi);
            *s += along;
        }
    };
    match p.path {
        Path::Segment { a, d } => {
            let b = a + d;
            let (lo, hi) = (a.x.min(b.x), a.x.max(b.x));
            hold(0, lo, hi, d.x.abs());
            ran.push(Part {
                lo,
                hi,
                along: d.x.abs(),
                once: true,
            });
            hold(1, a.y.min(b.y), a.y.max(b.y), d.y.abs());
        }
        Path::Curve { curve, .. } => {
            let parts = if matches!(curve, Curve2::Line(_)) {
                1
            } else {
                PARTS
            };
            let at = |i: u32| {
                if i == parts {
                    p.hi
                } else {
                    p.lo + (p.hi - p.lo) * f64::from(i) / f64::from(parts)
                }
            };
            // perf: halved only where it is read loosely.
            let mut left: Vec<(f64, f64, u32)> =
                (0..parts).rev().map(|i| (at(i), at(i + 1), 0)).collect();
            while let Some((t0, t1, depth)) = left.pop() {
                if t0 >= t1 {
                    continue;
                }
                let j = curve.enclose_jet_over(t0, t1);
                let [d] = j.d;
                let (u, v) = (j.point.x, j.point.y);
                if depth < HALVINGS && (loosely(u, d.x, t1 - t0) || loosely(v, d.y, t1 - t0)) {
                    let mid = 0.5 * (t0 + t1);
                    left.push((mid, t1, depth + 1));
                    left.push((t0, mid, depth + 1));
                    continue;
                }
                let (lo, hi, along) = (u.lo, u.hi, travel(curve, t1 - t0, u, d.x));
                hold(0, lo, hi, along);
                let once = d.x.lo >= 0.0 || d.x.hi <= 0.0;
                ran.push(Part {
                    lo,
                    hi,
                    along: if once { along.min(hi - lo) } else { along },
                    once,
                });
                hold(1, v.lo, v.hi, travel(curve, t1 - t0, v, d.y));
            }
        }
    }
    // Each end is read rounded, within twice its box, and the join to the next piece drops whole
    // periods with roundings of the places' size.
    let wide = |t: f64| uv_at(p, t).map_or(f64::INFINITY, |b| b.x_max() - b.x_min());
    let [ulo, _] = run.lo;
    let [uhi, _] = run.hi;
    let gap = 2.0 * (wide(p.lo) + wide(p.hi)) + 32.0 * f64::EPSILON * ulo.abs().max(uhi.abs());
    run.loose = 1.5 * gap;
    run.parts = ran;
    run
}

/// A face's whole run: the hull of its pieces'. `None` for a face no piece bounds.
fn run_over(runs: &[Run], unread: f64) -> Option<Run> {
    let mut all = Run::empty();
    all.along = [0.0, unread];
    for r in runs {
        all.parts.extend_from_slice(&r.parts);
        all.loose += r.loose;
        for (a, b) in all.lo.iter_mut().zip(r.lo) {
            *a = a.min(b);
        }
        for (a, b) in all.hi.iter_mut().zip(r.hi) {
            *a = a.max(b);
        }
        for (a, b) in all.along.iter_mut().zip(r.along) {
            *a += b;
        }
    }
    let ok = all
        .lo
        .iter()
        .chain(&all.hi)
        .chain(&all.along)
        .chain([&all.loose])
        .all(|x| x.is_finite());
    ok.then_some(all)
}

/// Whether the two paths are one: the same uv at each parameter.
fn same_piece(p: &Piece<'_>, q: &Piece<'_>) -> bool {
    let path = match (&p.path, &q.path) {
        (Path::Curve { curve: c, sign: s }, Path::Curve { curve: d, sign: t }) => c == d && s == t,
        (Path::Segment { a, d }, Path::Segment { a: b, d: e }) => a == b && d == e,
        _ => false,
    };
    path && p.lo == q.lo && p.hi == q.hi && p.strip.is_some() == q.strip.is_some()
}

/// An analytic face's figures: its frame, its sizes and sense, bounds of its derivatives and
/// of the area over `run`, each place as often as it is covered.
struct Analytic<'a> {
    frame: &'a Frame,
    sizes: [f64; 2],
    sense: Sense,
    speed: [f64; 2],
    area: f64,
}

fn analytic<'a>(s: &'a Surface, run: &Run) -> Option<Analytic<'a>> {
    use core::f64::consts::PI;
    let ([_, vlo], [_, vhi]) = (run.lo, run.hi);
    let (frame, sizes, sense, speed) = match s {
        Surface::Plane(p) => (p.frame(), [0.0; 2], Sense::Forward, [1.0; 2]),
        Surface::Cylinder(c) => {
            // `u` is the arc length: a quarter arc over `pi/2`.
            let speed = [2.0 * QUARTER / PI, 1.0];
            (c.frame(), [c.radius().mm(), 0.0], c.sense(), speed)
        }
        Surface::Cone(c) => {
            let (r, half) = (c.radius().mm(), c.half_angle());
            let k = scx_num::fmath::tan(half);
            let most = (r + k * vlo).abs().max((r + k * vhi).abs());
            let speed = [4.0 * QUARTER * most, (1.0 + k * k).sqrt()];
            (c.frame(), [r, half], c.sense(), speed)
        }
        Surface::Sphere(c) => {
            let r = c.radius().mm();
            let speed = [4.0 * QUARTER * r, 2.0 * QUARTER * r];
            (c.frame(), [r, 0.0], c.sense(), speed)
        }
        Surface::Torus(c) => {
            let (major, minor) = (c.major().mm(), c.minor().mm());
            let speed = [4.0 * QUARTER * (major + minor), 4.0 * QUARTER * minor];
            (c.frame(), [major, minor], c.sense(), speed)
        }
        _ => return None,
    };
    let [su, sv] = speed;
    Some(Analytic {
        frame,
        sizes,
        sense,
        speed,
        area: run.all_visits() * (vhi - vlo) * su * sv,
    })
}

fn analytic_patch(a: &Affine, f: Face<'_>, g: Face<'_>, run: &Run) -> Option<Patch> {
    let (p, q) = (analytic(f.surface(), run)?, analytic(g.surface(), run)?);
    let kind = core::mem::discriminant(f.surface()) == core::mem::discriminant(g.surface());
    if !kind || p.sizes != q.sizes || p.sense != q.sense {
        return None;
    }
    let (shift, turn) = off_frame(a, p.frame, q.frame);
    // A point `x` of the face is at `F^-1 (x - origin)` in its frame `F`, whose axes are
    // stored rounded: `F^-1` is within `1 + q` for `F^T F` within `q` of the identity.
    let axes = [
        p.frame.x().as_vec(),
        p.frame.y().as_vec(),
        p.frame.z().as_vec(),
    ];
    let square = off_rigid(axes);
    if square.is_nan() || square > NEARLY_RIGID {
        return None;
    }
    let slip = p.speed.map(|s| s * turn);
    let turn = turn * (1.0 + square);
    let far = f.bounding_box()?.max_distance_to_point(p.frame.origin());
    let e = shift + turn * far;
    let b = (2.0 * turn + turn * turn) * p.area;
    Some(Patch {
        e,
        a0: p.area,
        b,
        swept: e * (p.area + b),
        speed: p.speed,
        slip,
        turn: Some(2.0 * (2.0 * turn + turn * turn)),
    })
}

/// A control point's figures, and the difference to the next one along each direction, as
/// the derivative's homogeneous control vectors.
#[derive(Clone, Copy, Default)]
struct Node {
    /// How far the point stands off, how far it is from the net's middle, and its weight.
    e: f64,
    r: f64,
    w: f64,
    along: [Step; 2],
}

/// The derivative's control vector to the next point along one direction.
#[derive(Clone, Copy, Default)]
struct Step {
    /// Of the homogeneous net about its middle, of the homogeneous difference, and of the
    /// weights.
    h: f64,
    u: f64,
    w: f64,
}

/// A span of one direction the face runs over: its knot's index, its ends (none where the net's
/// end piece runs on) and how far past the net's end the face goes, of the span.
struct Span {
    knot: usize,
    ends: (f64, f64),
    past: f64,
}

/// The spans of one direction the face runs over; `None` where it runs over [`PAST`] past an
/// end. A periodic direction is taken whole: a trim's lifts are read back into one period, and
/// each is counted there ([`overlap`]).
fn spans(net: &NurbsSurface<3>, axis: ParamAxis, run: (f64, f64)) -> Option<Vec<Span>> {
    let (k, p) = (net.knots(axis), net.degree(axis));
    let n = k.len().checked_sub(p + 1)?;
    let whole = net.period(axis).is_some();
    let (first, last) = (*k.get(p)?, *k.get(n)?);
    let (lo, hi) = if whole { (first, last) } else { run };
    let mut out = Vec::new();
    for s in p..n {
        let (a, b) = (*k.get(s)?, *k.get(s + 1)?);
        if a >= b {
            continue;
        }
        let from = if a == first { lo } else { a.max(lo) };
        let to = if b == last { hi } else { b.min(hi) };
        if from <= to {
            let past = (a - from).max(to - b).max(0.0) / (b - a);
            if past > PAST {
                return None;
            }
            let ends = if whole {
                (a, b)
            } else {
                let low = if a == first { f64::NEG_INFINITY } else { a };
                (low, if b == last { f64::INFINITY } else { b })
            };
            out.push(Span {
                knot: s,
                ends,
                past,
            });
        }
    }
    Some(out)
}

/// The patch of a net and its copy over `run`, cell by cell. Inside its knots a cell is a mean
/// of its control points, with shares in `[0, 1]`. Where the trim's uv is a rounding past the
/// net's end, by `x` of the span, the end piece runs on: each de Boor step's two shares leave
/// `[0, 1]` by at most `x`, so all shares sum to 1 and in absolute value to at most
/// `1 + 2 n = (1 + 2 x)^degree`, those below zero to `-n` at most. The weight is then no lower
/// than `low = w - n (W - w)`, `w` and `W` the cell's least and largest weight, and a quotient of
/// `sum N_i w_i d_i` with every `|d_i| <= d` no larger than `d (1 + 2 n W / low)`. `None` where
/// `low` is under a quarter of `w`.
fn net_patch(
    a: &Affine,
    net: &NurbsSurface<3>,
    copy: &NurbsSurface<3>,
    run: &Run,
) -> Option<Patch> {
    let axes = [ParamAxis::U, ParamAxis::V];
    let same = net.weights() == copy.weights()
        && axes.iter().all(|&x| {
            net.knots(x) == copy.knots(x)
                && net.degree(x) == copy.degree(x)
                && net.period(x) == copy.period(x)
        });
    let (rows, cols) = (net.points().nrows(), net.points().ncols());
    if !same || copy.points().nrows() != rows || copy.points().ncols() != cols {
        return None;
    }
    let h = net.weighted_points().unwrap_or_else(|| net.points());
    let g = copy.weighted_points().unwrap_or_else(|| copy.points());
    let weights = net.weights().map(scx_nurbs_surface::Net::points);
    // The middle of the points' box: the derivative of a rational net is read about it.
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in net.points().points() {
        for ((l, h), x) in lo.iter_mut().zip(hi.iter_mut()).zip(p) {
            *l = l.min(*x);
            *h = h.max(*x);
        }
    }
    let ([x0, y0, z0], [x1, y1, z1]) = (lo, hi);
    let c = Vec3::new(0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.5 * (z0 + z1));
    // Each point's homogeneous place about the middle, its difference and that one's slack.
    let mut at = Vec::with_capacity(rows * cols);
    for (i, (&p, &q)) in h.points().iter().zip(g.points()).enumerate() {
        let w = match weights {
            Some(w) => *w.get(i)?,
            None => 1.0,
        };
        // A negative weight leaves the surface outside its points' hull.
        if w.is_nan() || w <= 0.0 {
            return None;
        }
        let (d, slack) = off(a, p, w, q);
        let [x, y, z] = p;
        at.push((Vec3::new(x, y, z) - c * w, d, slack, w));
    }
    let size = Vec3::new(x1 - x0, y1 - y0, z1 - z0).length() + c.length();
    let gap = |axis: ParamAxis, i: usize| -> Option<f64> {
        let (k, p) = (net.knots(axis), net.degree(axis));
        Some((k.get(i + p + 1)? - k.get(i + 1)?) / p as f64)
    };
    let step = |i: usize, j: usize, gap: Option<f64>| -> Step {
        let (Some(gap), Some((p, d, s, w)), Some((q, e, t, v))) =
            (gap.filter(|&g| g > 0.0), at.get(i), at.get(j))
        else {
            return Step::default();
        };
        Step {
            // The places about the middle round at the coordinates' size.
            h: ((*q - *p).length() + 16.0 * f64::EPSILON * size * w.max(*v)) / gap,
            u: ((*e - *d).length() + s + t) / gap,
            w: (v - w).abs() / gap,
        }
    };
    let mut nodes = Vec::with_capacity(rows * cols);
    for i in 0..rows {
        let gu = gap(ParamAxis::U, i);
        for j in 0..cols {
            let k = i * cols + j;
            let (p, d, slack, w) = at.get(k)?;
            let u = if i + 1 < rows {
                step(k, k + cols, gu)
            } else {
                Step::default()
            };
            let v = if j + 1 < cols {
                step(k, k + 1, gap(ParamAxis::V, j))
            } else {
                Step::default()
            };
            nodes.push(Node {
                e: (d.length() + slack) / w,
                // The place about the middle rounds at the coordinates' size.
                r: (p.length() + 16.0 * f64::EPSILON * size * w) / w,
                w: *w,
                along: [u, v],
            });
        }
    }
    let ([ulo, vlo], [uhi, vhi]) = (run.lo, run.hi);
    let us = spans(net, ParamAxis::U, (ulo, uhi))?;
    let vs = spans(net, ParamAxis::V, (vlo, vhi))?;
    let (p, q) = (net.degree(ParamAxis::U), net.degree(ParamAxis::V));
    // perf: each span of `u` reads every part of the boundary, a few operations each.
    let visits: Vec<f64> = us
        .iter()
        .map(|u| run.visits(u.ends, net.period(ParamAxis::U)))
        .collect();
    let heights: Vec<f64> = vs
        .iter()
        .map(|v| overlap(v.ends, net.period(ParamAxis::V), (vlo, vhi)))
        .collect();
    let mut out = Patch::default();
    for (u, visits) in us.iter().zip(&visits) {
        for (v, height) in vs.iter().zip(&heights) {
            let (s, t) = (u.knot, v.knot);
            let (mut e, mut r) = (0.0_f64, 0.0_f64);
            let (mut w, mut heavy) = (f64::INFINITY, 0.0_f64);
            let mut most = [Step::default(); 2];
            for i in s - p..=s {
                let row = nodes.get(i * cols + t - q..=i * cols + t)?;
                for (j, n) in row.iter().enumerate() {
                    e = e.max(n.e);
                    r = r.max(n.r);
                    w = w.min(n.w);
                    heavy = heavy.max(n.w);
                    // The derivative along a direction has one control vector fewer.
                    let acts = [i < s, j < q];
                    for ((m, x), acts) in most.iter_mut().zip(&n.along).zip(acts) {
                        if acts {
                            m.h = m.h.max(x.h);
                            m.u = m.u.max(x.u);
                            m.w = m.w.max(x.w);
                        }
                    }
                }
            }
            // `(1 + 2 x)^p (1 + 2 y)^q <= exp(z) <= 1 + z + z^2`, `z` at most one.
            let z = 2.0 * (p as f64 * u.past + q as f64 * v.past);
            let n = 0.5 * (z + z * z);
            let low = w - n * (heavy - w);
            if z > 1.0 || low.is_nan() || low < 0.25 * w {
                return None;
            }
            let on = 1.0 + 2.0 * n * heavy / low;
            let (e, r) = (e * on, r * on);
            // The quotient's derivative, `(H_u - X W_u) / W`, for the net and the difference.
            let shares = (1.0 + 2.0 * n) / low;
            let [su, sv] = most.map(|m| (m.h + r * m.w) * shares);
            let [ku, kv] = most.map(|m| (m.u + e * m.w) * shares);
            let (cell, cross) = (visits * height, su * kv + sv * ku);
            out.e = out.e.max(e);
            out.a0 += su * sv * cell;
            out.b += (cross + ku * kv) * cell;
            out.swept += e * (su * sv + 0.5 * cross + ku * kv / 3.0) * cell;
            for (m, x) in out.speed.iter_mut().zip([su, sv]) {
                *m = m.max(x);
            }
            for (m, x) in out.slip.iter_mut().zip([ku, kv]) {
                *m = m.max(x);
            }
        }
    }
    Some(out)
}

/// An edge's curve over a strip: how far it stands off, its length and how far that
/// difference runs, each at most. `None` for a kind not read here, and for a NURBS curve run
/// past its knots, where it leaves its polygon.
fn off_curve(a: &Affine, c: &Curve, d: &Curve, (lo, hi): (f64, f64)) -> Option<[f64; 3]> {
    let conic = |f: &Frame, g: &Frame, r: f64| {
        let (shift, turn) = off_frame(a, f, g);
        let length = r * (hi - lo);
        [shift + turn * r, length, turn * length]
    };
    match (c, d) {
        (Curve::Line(c), Curve::Line(d)) => {
            let slip = off_dir(a, c.direction(), d.direction());
            let e = off_point(a, c.origin(), d.origin()) + slip * lo.abs().max(hi.abs());
            Some([e, c.direction().length() * (hi - lo), slip * (hi - lo)])
        }
        (Curve::Circle(c), Curve::Circle(d)) => (c.radius() == d.radius()
            && c.sense() == d.sense())
        .then(|| conic(c.frame(), d.frame(), c.radius().mm())),
        (Curve::Ellipse(c), Curve::Ellipse(d)) => {
            let same = c.semi_x() == d.semi_x() && c.semi_y() == d.semi_y();
            (same && c.sense() == d.sense())
                .then(|| conic(c.frame(), d.frame(), c.semi_x().mm().max(c.semi_y().mm())))
        }
        (Curve::Nurbs(c), Curve::Nurbs(d)) => {
            let same = c.knots() == d.knots()
                && c.weights() == d.weights()
                && c.points().len() == d.points().len();
            let over = c.domain();
            if !(same && over.min() <= lo && hi <= over.max()) {
                return None;
            }
            let h = c.weighted_points().unwrap_or_else(|| c.points());
            let g = d.weighted_points().unwrap_or_else(|| d.points());
            // A rational curve of positive weights is no longer than its polygon, whose sides
            // are differences of rounded quotients: each side's rounding is of its ends' size.
            let rounds = 8.0 * f64::EPSILON;
            let (mut e, mut length, mut slip) = (0.0_f64, 0.0, 0.0);
            let mut last: Option<(Vec3, Vec3, f64)> = None;
            for (i, (&p, &q)) in h.iter().zip(g).enumerate() {
                let w = match c.weights() {
                    Some(w) => *w.get(i)?,
                    None => 1.0,
                };
                if w.is_nan() || w <= 0.0 {
                    return None;
                }
                let (v, slack) = off(a, p, w, q);
                let [x, y, z] = p;
                let (at, v, slack) = (Vec3::new(x, y, z) * (1.0 / w), v * (1.0 / w), slack / w);
                e = e.max(v.length() + slack);
                if let Some((p, u, s)) = last {
                    length += (at - p).length() + rounds * (at.length() + p.length());
                    slip += (v - u).length() + s + slack + rounds * (v.length() + u.length());
                }
                last = Some((at, v, slack));
            }
            Some([e, length, slip])
        }
        _ => None,
    }
}

/// The most the unit normal of a net turns along its closed `pieces`, `patch` its figures: the
/// normal's length is enclosed over parts of each, halved while it may be zero. `None` where it
/// still may be (a side drawn to a point): the copy is measured itself.
// perf: at least 4 enclosures of the net's normal for each closed piece (row PF7143); the first
// part that stays unread ends it.
fn net_turn(surface: &Surface, pieces: &[Piece<'_>], patch: &Patch) -> Option<f64> {
    let ([su, sv], [ku, kv]) = (patch.speed, patch.slip);
    let off = su * kv + sv * ku + ku * kv;
    let mut least = f64::INFINITY;
    for p in pieces.iter().filter(|p| p.strip.is_some()) {
        let at = |i: u32| p.lo + (p.hi - p.lo) * f64::from(i) / f64::from(PARTS);
        let mut left: Vec<(f64, f64, u32)> =
            (0..PARTS).rev().map(|i| (at(i), at(i + 1), 0)).collect();
        while let Some((t0, t1, depth)) = left.pop() {
            let whole = uv_over(p, Ivl::new(t0, t1))?;
            let size = normal_run_on(surface, whole).map_or(0.0, |n| n.dot(n).sqrt().lo);
            if size > 0.0 {
                least = least.min(size);
                continue;
            }
            let mid = f64::midpoint(t0, t1);
            if depth == HALVINGS || !(t0 < mid && mid < t1) {
                return None;
            }
            left.push((mid, t1, depth + 1));
            left.push((t0, mid, depth + 1));
        }
    }
    // Each of the two normals as computed: its partials round at their size, and so does each
    // product of theirs, however much of it the cross product cancels.
    let rounds = 2.0 * gamma(3 * EVAL_ROUNDINGS) * (su + ku) * (sv + kv);
    Some(2.0 * (off + rounds) / least)
}

/// The normal of the net `surface` over `uv`, read as the integral reads it: past an end of the
/// net, where a trim may run by a rounding ([`PAST`]), the end piece's own formula continued, its
/// weight and its partials enclosed there as anywhere. `None` where it is not enclosed.
fn normal_run_on(surface: &Surface, uv: Extent2d) -> Option<Vec3<Ivl>> {
    let d = surface.domain();
    let past = |d: ParamDomain, lo: f64, hi: f64| matches!(d, ParamDomain::Bounded(e) if lo < e.min() || e.max() < hi);
    let (lo, hi) = (uv.min(), uv.max());
    if !past(d.u, lo.x, hi.x) && !past(d.v, lo.y, hi.y) {
        return surface.normal_over(uv);
    }
    if d.u.period().is_some() || d.v.period().is_some() {
        // the other direction may pass its cut as well, and the spans beyond that are not read here
        return None;
    }
    let (u, v) = (Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y));
    let read = Piecewise::jet1_over_pieces(surface, u, v, &mut Budget::unlimited());
    read.ok().flatten().map(|j| j.su.cross(j.sv))
}

/// Adds the area terms of the strip along a piece (the module's text), `turn` the most the face's
/// normal turns.
fn add_strip_area(
    out: &mut Placement,
    (face, piece): (&Patch, &Run),
    [e, length, slip]: [f64; 3],
    wide: f64,
    turn: f64,
) {
    let along = |[x, y]: [f64; 2]| {
        let [a, b] = piece.along;
        a * x + b * y
    };
    let slips = 0.5 * (along(face.slip) + slip);
    let run = 0.5 * (along(face.speed) + length) + slips;
    let (off, both) = (e.max(face.e), e + face.e);
    let wide = wide + both;
    out.area += run * both + slips * wide + turn.min(2.0) * run * wide;
    out.shifted += off * run * wide;
}

/// Adds the strip along a piece: ruled from the face's image to the edge, no wider than
/// `size`, the body's box's diagonal. Its tube may widen by `gain`, over the edge's length.
fn add_strip(
    out: &mut Placement,
    (face, piece): (&Patch, &Run),
    (s, t): (&Strip<'_>, &Strip<'_>),
    [e, length, slip]: [f64; 3],
    size: f64,
) {
    let along = |k: [f64; 2]| {
        let ([a, b], [x, y]) = (piece.along, k);
        a * x + b * y
    };
    let (rail, rail_slip) = (along(face.speed), along(face.slip));
    let (off, both) = (e.max(face.e), e + face.e);
    let run = 0.5 * (rail + length + rail_slip + slip);
    out.drift = out.drift.max(e);
    out.swept += off * run * (size + both);
    out.walls += off * (2.0 * run + 2.0 * (size + both));
    let wide = size + s.tol;
    let gain = both.max((t.tol - s.tol).abs());
    let tube = gain * (2.0 * wide + gain) * (length + slip) + wide * wide * slip;
    out.swept += core::f64::consts::PI * tube;
}

/// A box of the uv at `t` of a piece.
fn uv_at(p: &Piece<'_>, t: f64) -> Option<Extent2d> {
    uv_over(p, Ivl::new(t, t))
}

/// A box of the uv over `t` of a piece.
fn uv_over(p: &Piece<'_>, t: Ivl) -> Option<Extent2d> {
    let at = match p.path {
        Path::Curve { curve, .. } => curve.point_over(t),
        Path::Segment { a, d } => {
            let one = |a: f64, d: f64| Ivl::new(a, a) + Ivl::new(d, d) * t;
            Point2::new(one(a.x, d.x), one(a.y, d.y))
        }
    };
    Extent2d::from_bounds(at.x.lo, at.y.lo, at.x.hi, at.y.hi)
}

/// A box of an edge's point.
fn edge_at(c: &Curve, t: f64) -> Option<Extent3d> {
    let at = c.point_over(Ivl::new(t, t));
    Extent3d::from_corners(
        Point3::new(at.x.lo, at.y.lo, at.z.lo),
        Point3::new(at.x.hi, at.y.hi, at.z.hi),
    )
}

/// Adds a corner's fan: the triangles of its five points from their middle, and its ball.
/// `counts` says whether the face counts in the volume, and `turn`, where it counts in the area,
/// the most its normal turns.
fn add_corner(
    a: &Affine,
    out: &mut Placement,
    face: (&Patch, &Surface),
    (counts, turn): (bool, Option<f64>),
    c: &Corner<'_>,
    d: &Corner<'_>,
) -> Option<()> {
    let (patch, surface) = face;
    let ((_, leave), (enter, _)) = (c.from.params(), c.to.params());
    // Each point as a box that holds it, whatever its terms cancel.
    let q0 = surface.box_over(uv_at(&c.from, leave)?)?;
    let q1 = surface.box_over(uv_at(&c.to, enter)?)?;
    let e0 = match c.from.strip {
        Some(s) => edge_at(s.edge, leave)?,
        None => q0,
    };
    let e1 = match c.to.strip {
        Some(s) => edge_at(s.edge, enter)?,
        None => q1,
    };
    let corner = |c: &Corner<'_>| {
        let from = c.from.strip.map(|s| s.end);
        from.or_else(|| c.to.strip.map(|s| s.start))
    };
    let (v, w) = (corner(c)?, corner(d)?);
    let mut e = off_point(a, v, w).max(patch.e);
    let mut tol = 0.0_f64;
    let mut gain = 0.0_f64;
    for (s, t) in [(c.from, d.from), (c.to, d.to)] {
        if let (Some(p), Some(q)) = (s.strip, t.strip) {
            let [x, ..] = off_curve(a, p.edge, q.edge, (s.lo, s.hi))?;
            e = e.max(x);
            tol = tol.max(p.tol);
            gain = gain.max((q.tol - p.tol).abs());
        }
    }
    let points = [q0, e0, Extent3d::from_point(v)?, e1, q1];
    let mut wide = 0.0_f64;
    for (i, p) in points.iter().enumerate() {
        for q in points.iter().skip(i + 1) {
            wide = wide.max(p.max_distance(q));
        }
    }
    let wide = wide + 2.0 * e;
    // Five triangles, each of two spokes and a side no longer than `wide`, their ends off by
    // `e` each.
    let size = 2.5 * wide * wide;
    if let Some(turn) = turn {
        out.area += 10.0 * e * wide + turn.min(2.0) * size;
        out.shifted += e * size;
    }
    if !counts {
        return Some(());
    }
    out.swept += e * 2.5 * wide * wide;
    out.walls += e * 15.0 * wide;
    let ball = tol.max(wide);
    let gain = gain.max(2.0 * e);
    out.swept += 4.0 * core::f64::consts::PI * gain * (ball + gain) * (ball + gain);
    Some(())
}

/// Whether the two faces stand between the same shells, of the same kind.
fn same_sides(f: Face<'_>, g: Face<'_>) -> bool {
    [FaceSide::Back, FaceSide::Front].into_iter().all(|side| {
        let (s, t) = (f.shell(side), g.shell(side));
        s.id() == t.id()
            && s.region().id() == t.region().id()
            && s.region().is_solid() == t.region().is_solid()
            && s.region().is_outside() == t.region().is_outside()
    })
}

impl Placement {
    /// How far `copy` stands from the exact image of `source` under the rigid map `map`,
    /// read from both bodies' records; nothing is integrated. `None` where the map is not
    /// rigid (a mirror, a scaling, a shear), where the two do not correspond record for
    /// record (the module's text), and for a face or an edge of a kind not read here (a
    /// procedural face, a net with a weight not above zero): such a copy is measured itself.
    ///
    /// A face may cover a place of its surface more than once (the check allows a lap within
    /// the zone, and windings may cancel): the bounds count each visit (the module's text).
    #[must_use]
    pub fn between(source: &Brep, copy: &Brep, map: &Affine) -> Option<Self> {
        let axes = [map.x_axis(), map.y_axis(), map.z_axis()];
        let [x, y, z] = axes;
        if !(off_rigid(axes) <= NEARLY_RIGID && x.cross(y).dot(z) > 0.0) {
            return None;
        }
        let mut out = Self {
            motion: Motion::from(*map),
            drift: 0.0,
            swept: 0.0,
            walls: 0.0,
            area: 0.0,
            shifted: 0.0,
        };
        if source.faces().len() != copy.faces().len() {
            return None;
        }
        if source.faces().len() == 0 {
            return Some(out);
        }
        // An axial reading is one patch's moments in its own frame. For
        // identical charts only that frame moves. Bound the exact map G F^-1
        // by (G - M F) F^-1, retaining M as the requested move. Require the
        // same reading at both ends, and still compare every record below.
        let read = |b: &Brep| match Axial::of(b, || Ok::<(), Infallible>(())) {
            Ok(own) => own,
            Err(e) => match e {},
        };
        let axial = match (read(source), read(copy)) {
            (None, None) => None,
            (Some(p), Some(q)) if p.id == q.id => {
                let (shift, turn) = off_frame(map, &p.frame, &q.frame);
                let lever = (p.frame.origin() - Point3::ORIGIN).length();
                out.motion = out.motion.covering(turn * UP, shift * UP, lever);
                Some((p.frame, q.frame))
            }
            _ => return None,
        };
        let sides = source.bounding_box()?;
        let size = (sides.max() - sides.min()).length();
        for (f, g) in source.faces().zip(copy.faces()) {
            if f.id() != g.id() || !same_sides(f, g) {
                return None;
            }
            out.add_face(map, f, g, size, axial)?;
        }
        let up = |x: f64| x * UP;
        let out = Self {
            motion: out.motion,
            drift: up(out.drift),
            swept: up(out.swept),
            walls: up(out.walls),
            area: up(out.area),
            shifted: up(out.shifted),
        };
        let sum = out.drift + out.swept + out.walls + out.area + out.shifted;
        sum.is_finite().then_some(out)
    }

    fn add_face(
        &mut self,
        a: &Affine,
        f: Face<'_>,
        g: Face<'_>,
        size: f64,
        axial: Option<(Frame, Frame)>,
    ) -> Option<()> {
        let (volume, area) = (volume_sign(f) != 0.0, counts_in_area(f));
        if !volume && !area {
            return Some(());
        }
        let domain = f.surface().domain();
        let periods = (domain.u.period(), domain.v.period());
        let other = g.surface().domain();
        if (other.u.period(), other.v.period()) != periods {
            return None;
        }
        // A winding the integral refuses is refused for the copy by its own.
        let (b, c) = (pieces(f, periods).ok()?, pieces(g, periods).ok()?);
        let same = b.pieces.len() == c.pieces.len()
            && b.corners.len() == c.corners.len()
            && b.pieces
                .iter()
                .zip(&c.pieces)
                .all(|(p, q)| same_piece(p, q));
        if !same {
            return None;
        }
        if b.pieces.is_empty() {
            // The integral of a face no piece bounds is zero, for both.
            return Some(());
        }
        let runs: Vec<Run> = b.pieces.iter().map(run_of).collect();
        let run = run_over(&runs, b.unread)?;
        let patch = match (f.surface(), g.surface()) {
            (Surface::Nurbs(n), Surface::Nurbs(m)) => net_patch(a, n, m, &run)?,
            _ => analytic_patch(a, f, g, &run)?,
        };
        self.drift = self.drift.max(patch.e);
        let closed = b.pieces.iter().any(|p| p.strip.is_some());
        let volume = volume && axial.is_none();
        if let (Some((p, q)), Surface::Plane(u), Surface::Plane(v)) =
            (axial, f.surface(), g.surface())
        {
            // A floor carried by that very map has no independent drift.
            // Comparing its whole bounding rectangle would charge a thin
            // annulus for the empty disc inside it.
            let (s, t) = (u.frame(), v.frame());
            if (*s == p && *t == q) || (*s == p.half_turn_about_x() && *t == q.half_turn_about_x())
            {
                return Some(());
            }
        }
        let mut turn = None;
        if area {
            self.area += patch.b;
            self.shifted += patch.e * patch.a0;
            if closed {
                let own = match patch.turn {
                    Some(t) => t,
                    None => net_turn(f.surface(), &b.pieces, &patch)?,
                };
                turn = Some(own + 4.0 * off_rigid([a.x_axis(), a.y_axis(), a.z_axis()]));
            }
        }
        if volume {
            self.swept += patch.swept;
            let ([du, dv], [su, sv], [ku, kv]) = (run.along, patch.speed, patch.slip);
            self.walls += patch.e * (du * (su + ku) + dv * (sv + kv));
        }
        for ((p, q), run) in b.pieces.iter().zip(&c.pieces).zip(&runs) {
            if let (Some(s), Some(t)) = (&p.strip, &q.strip) {
                let edge = off_curve(a, s.edge, t.edge, (p.lo, p.hi))?;
                if volume {
                    add_strip(self, (&patch, run), (s, t), edge, size);
                }
                if let Some(turn) = turn {
                    add_strip_area(self, (&patch, run), edge, size + s.tol, turn);
                }
            }
        }
        for (p, q) in b.corners.iter().zip(&c.corners) {
            add_corner(a, self, (&patch, f.surface()), (volume, turn), p, q)?;
        }
        Some(())
    }

    /// The move.
    #[must_use]
    pub const fn motion(&self) -> &Motion {
        &self.motion
    }

    /// The most a point of the copy stands from the exact image, in millimetres.
    #[must_use]
    pub const fn drift(&self) -> f64 {
        self.drift
    }

    /// This placement, then `next` of the copy it made: the bounds of both, each read
    /// between a body and its own copy, over the one move.
    #[must_use]
    pub fn then(&self, next: &Self) -> Self {
        let sum = |a: f64, b: f64| (a + b) * UP;
        Self {
            motion: self.motion.then(&next.motion),
            drift: sum(self.drift, next.drift),
            swept: sum(self.swept, next.swept),
            walls: sum(self.walls, next.walls),
            area: sum(self.area, next.area),
            shifted: sum(self.shifted, next.shifted),
        }
    }
}

impl Mass {
    /// The mass properties of a copy placed by `at`: [`Mass::moved`], the errors widened by
    /// what the copy's own rounded records may add. `None` where all that is added on top of
    /// this measurement's own error, by the move (a map a little off rigid, a chain's error,
    /// the reference's rounding) and by the records, is over `accuracy` of the volume or of
    /// the area, or for a moment of degree `k` over `accuracy` of either times the reach to the
    /// `k`; where it could turn what the shells' guard read ([`Mass::guard`]); and where the
    /// move has no exact image to read. The copy is then measured itself.
    #[must_use]
    pub fn placed(&self, at: &Placement, accuracy: RelAccuracy) -> Option<Self> {
        self.placed_adding(at, accuracy).map(|(m, _)| m)
    }

    /// [`Mass::placed`], and what the copy's place adds to each error.
    fn placed_adding(&self, at: &Placement, accuracy: RelAccuracy) -> Option<(Self, MassErrors)> {
        let (m, by) = self.moved_adding(&at.motion)?;
        let reach = (m.reach + at.drift) * UP;
        let volume = (at.swept + reach * at.walls) * UP;
        let first = reach * volume * UP;
        let second = reach * first * UP;
        let area = at.area * UP;
        let area_first = (at.shifted + reach * area) * UP;
        let all = |x: f64| Vec3::new(x, x, x);
        // Each term is up already, by far more than the last sum rounds.
        let widen = |e: &MassErrors| MassErrors {
            volume: e.volume + volume,
            first: e.first + all(first),
            second: Sym3 {
                xx: e.second.xx + second,
                yy: e.second.yy + second,
                zz: e.second.zz + second,
                yz: e.second.yz + second,
                zx: e.second.zx + second,
                xy: e.second.xy + second,
            },
            area: e.area + area,
            area_first: e.area_first + all(area_first),
        };
        let (added, error) = (widen(&by), widen(&m.error));
        let share = accuracy.get();
        let (v, a) = (share * m.volume.abs(), share * m.area.abs());
        // A NaN or an infinite bound fails each.
        let holds = |x: f64, most: f64| x.is_finite() && x <= most;
        let ok = holds(added.volume, v)
            && holds(most(added.first), v * reach)
            && holds(largest(&added.second), v * reach * reach)
            && holds(added.area, a)
            && holds(most(added.area_first), a * reach)
            && volume <= m.guard;
        let out = Self {
            error,
            reach,
            guard: m.guard - volume,
            ..m
        };
        ok.then_some((out, added))
    }

    /// [`Mass::placed`] for a reader of [`Mass::inertia`]: `None` as well where what is added
    /// may move an entry of the tensor by over `accuracy` of its trace, the volume and the first
    /// moment being as far off as they state, which is an estimate
    /// ([`Mass::rounding_estimated`]). A slender body's moments
    /// are far below its reach's square times its volume, so the volume's share does not settle
    /// it. The trace is the scale: nothing is said of a needle's least principal moment.
    #[must_use]
    pub fn placed_for_inertia(&self, at: &Placement, accuracy: RelAccuracy) -> Option<Self> {
        let (m, added) = self.placed_adding(at, accuracy)?;
        let i = m.inertia()?;
        let trace = (i.xx + i.yy + i.zz) / m.density;
        // `C = S - F F^T / V`. With `F` and `V` anywhere within their stated errors and moved by
        // `x` and `y`, `F F^T / V` moves by at most `(2 F x + x^2) / (V - y) + F^2 y / (V - y)^2`.
        let f = m.first.length() + m.error.first.length();
        let low = m.volume.abs() - m.error.volume;
        if low.is_nan() || low <= 0.0 {
            return None;
        }
        let (x, y) = (added.first.length(), added.volume);
        let per = f / low;
        let d = largest(&added.second) + (2.0 * per + x / low) * x + per * per * y;
        // An entry of the tensor takes two of `C`'s.
        let d = 2.0 * d * UP;
        (d.is_finite() && d <= accuracy.get() * trace).then_some(m)
    }
}

/// The largest component of a bound, or NaN.
fn most(v: Vec3) -> f64 {
    let sum = v.x + v.y + v.z;
    if sum.is_finite() {
        v.x.max(v.y).max(v.z)
    } else {
        sum
    }
}

/// The largest entry of a bound.
fn largest(s: &Sym3) -> f64 {
    // `f64::max` would drop a NaN; the sum keeps it.
    let most = [s.xx, s.yy, s.zz, s.yz, s.zx, s.xy];
    let sum: f64 = most.iter().sum();
    if sum.is_finite() {
        most.into_iter().fold(0.0, f64::max)
    } else {
        f64::INFINITY
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

    use super::*;
    use scx_num::cert::Owed;
    use scx_num::units::Length;
    use scx_nurbs::{Approach, KnotVector};
    use scx_nurbs_surface::Net;
    use scx_surface::{Cone, Cylinder, Plane, Sphere, Torus};

    /// The run of closed loops of straight paths, each through its points in order.
    fn loops(all: &[&[[f64; 2]]]) -> Run {
        let runs: Vec<Run> = all
            .iter()
            .flat_map(|l| l.iter().zip(l.iter().cycle().skip(1)))
            .map(|(&[u, v], &[s, t])| {
                let a = Point2::new(u, v);
                run_of(&Piece {
                    path: Path::Segment {
                        a,
                        d: Point2::new(s, t) - a,
                    },
                    lo: 0.0,
                    hi: 1.0,
                    strip: None,
                })
            })
            .collect();
        run_over(&runs, 0.0).unwrap()
    }

    fn rect([a, b]: [f64; 2], [c, d]: [f64; 2]) -> Run {
        loops(&[&[[a, b], [c, b], [c, d], [a, d]]])
    }

    /// t2's sheet (1222xV): a square of side `2 H` closed in `u`, `0.1` round, `z` high.
    fn square(z: f64) -> NurbsSurface<3> {
        let u = KnotVector::new(1, vec![0., 0., 0.125, 0.375, 0.625, 0.875, 1., 1.]).unwrap();
        let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let h = 0.0125;
        let ps = [[0., -h], [h, -h], [h, h], [-h, h], [-h, -h], [0., -h]]
            .into_iter()
            .flat_map(|[x, y]| [[x, y, 0.], [x, y, z]])
            .collect();
        NurbsSurface::new(u, v, Net::new(6, 2, ps).unwrap(), None)
            .unwrap()
            .with_period(ParamAxis::U)
            .unwrap()
    }

    const TALLER: f64 = 1.0 + 1e-7;

    /// `∫B` of [`square`] made taller by 1e-7, over `run`.
    fn taller(run: &Run) -> f64 {
        let p = net_patch(&Affine::IDENTITY, &square(1.0), &square(TALLER), run).unwrap();
        assert!(p.a0 * UP >= p.b / 1.1e-7 && p.swept >= p.e * p.a0);
        p.b
    }

    /// A loop 8e-5 of a turn over the period, 8e-6 mm, inside the zone the check allows: the
    /// sliver is covered twice and paid for twice, and nothing else is.
    #[test]
    fn a_lap_over_the_period_is_paid_for() {
        let change = |round: f64| (TALLER - 1.0) * 0.1 * round;
        for (from, to) in [(0.0, 1.00008), (-0.3, 0.70008), (7.9, 8.90008)] {
            let b = taller(&rect([from, 0.0], [to, 1.0]));
            assert!(b * UP * UP >= change(1.00008), "{b:e}");
            assert!(b <= change(1.00008) * (1.0 + 1e-6), "{b:e}");
        }
        let once = taller(&rect([0.0; 2], [1.0; 2]));
        assert!(once <= change(1.0) * (1.0 + 1e-6), "{once:e}");
    }

    /// Two loops that wind against one another, the second over the first's place a period on:
    /// the signed area is almost nothing, the visits are both loops' whole.
    #[test]
    fn windings_that_cancel_are_both_paid_for() {
        let one: &[[f64; 2]] = &[[0.0, 0.0], [1.00008, 0.0], [1.00008, 1.0], [0.0, 1.0]];
        let back: &[[f64; 2]] = &[[1.0, 0.0], [1.0, 1.0], [2.0, 1.0], [2.0, 0.0]];
        let b = taller(&loops(&[one, back]));
        assert!(b * UP * UP >= (TALLER - 1.0) * 0.1 * 2.00008, "{b:e}");
        // One loop that crosses itself, a figure eight: its lobes have opposite signs.
        let eight: &[[f64; 2]] = &[[0.0, 0.0], [1.0, 1.0], [1.0, 0.0], [0.0, 1.0]];
        let b = taller(&loops(&[eight]));
        assert!(b * UP * UP >= (TALLER - 1.0) * 0.1 * 0.5, "{b:e}");
    }

    /// A band of a thread, `n` turns of pitch 1/8 and half as wide, covers each place once. It is
    /// charged for its visits and no more than for every turn on each line.
    #[test]
    fn a_thread_of_many_turns_pays_a_bounded_price() {
        let n = 6.0;
        let (rise, wide) = (n / 8.0, 1.0 / 16.0);
        let band: &[[f64; 2]] = &[[0.0, 0.0], [n, rise], [n, rise + wide], [0.0, wide]];
        let b = taller(&loops(&[band]));
        let unit = (TALLER - 1.0) * 0.1;
        assert!(b * UP * UP >= unit * n * wide, "{b:e}");
        assert!(b <= unit * n * (rise + wide) * (1.0 + 1e-6), "{b:e}");
    }

    /// A loop that runs twice round on a plane, its second turn a hair wider: winding 2 inside
    /// one box of the uv. A figure eight there has its two lobes counted.
    #[test]
    fn a_loop_over_itself_on_a_plane_is_paid_for() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let area = |run: &Run| analytic(&plane, run).unwrap().area;
        let w = 2.0 + 1e-6;
        let twice: &[[f64; 2]] = &[
            [0.0, 0.0],
            [2.0, 0.0],
            [2.0, 1.0],
            [0.0, 1.0],
            [0.0, 0.0],
            [w, 0.0],
            [w, 1.0],
            [0.0, 1.0],
        ];
        let both = area(&loops(&[twice]));
        assert!(
            both >= 2.0 + w && both <= (2.0 + w) * (1.0 + 1e-12),
            "{both}"
        );
        // A sliver at the end of a rectangle covered twice.
        let lap: &[[f64; 2]] = &[
            [0.0, 0.0],
            [w, 0.0],
            [w, 1.0],
            [2.0, 1.0],
            [2.0, 0.0],
            [w, 0.0],
            [w, 1.0],
            [0.0, 1.0],
        ];
        let lapped = area(&loops(&[lap]));
        assert!(lapped >= w + (w - 2.0), "{lapped}");
        let eight: &[[f64; 2]] = &[[0.0, 0.0], [2.0, 1.0], [2.0, 0.0], [0.0, 1.0]];
        assert!(area(&loops(&[eight])) >= 1.0);
        let plain = area(&rect([0.0; 2], [2.0, 1.0]));
        assert!((plain - 2.0).abs() <= 1e-12, "{plain}");
    }

    /// The closed kinds pay for each lift: a torus covered once and a sliver more both ways, a
    /// cylinder run round twice.
    #[test]
    fn the_closed_kinds_pay_for_each_turn() {
        use core::f64::consts::PI;
        let mm = Length::from_mm;
        let f = Frame::WORLD;
        let torus = Surface::Torus(Torus::new(f, mm(3.0), mm(1.0), Sense::Forward).unwrap());
        let whole = 4.0 * PI * PI * 3.0;
        let area = |s: &Surface, run: &Run| analytic(s, run).unwrap().area;
        assert!(area(&torus, &rect([0.0; 2], [1.0; 2])) >= whole);
        assert!(area(&torus, &rect([0.0; 2], [2.0, 3.0])) >= 6.0 * whole);
        let c = Surface::Cylinder(Cylinder::new(f, mm(3.0), Sense::Forward).unwrap());
        let round = 6.0 * PI;
        assert!(area(&c, &rect([0.0; 2], [2.0 * round, 1.0])) >= 2.0 * round);
        let ball = Surface::Sphere(Sphere::new(f, mm(3.0), Sense::Forward).unwrap());
        assert!(area(&ball, &rect([0.0; 2], [1.0; 2])) >= 36.0 * PI);
    }

    /// The span's copies under a range, against a count of them one by one.
    #[test]
    fn overlaps_count_every_period() {
        let near = |x: f64, y: f64| assert!((x - y).abs() <= 1e-12, "{x} {y}");
        near(overlap((0.25, 0.5), Some(1.0), (0.0, 3.0)), 0.75);
        near(overlap((0.25, 0.5), Some(1.0), (-0.6, 0.3)), 0.15);
        near(overlap((0.25, 0.5), Some(1.0), (0.5, 1.25)), 0.0);
        near(overlap((0.0, 1.0), Some(1.0), (0.2, 7.9)), 7.7);
        near(overlap((0.25, 0.5), None, (0.0, 3.0)), 0.25);
        near(overlap((0.25, 0.5), None, (0.6, 3.0)), 0.0);
    }

    /// The analytic kinds' derivatives stay within the speeds taken, and come near them.
    #[test]
    fn the_analytic_speeds_hold() {
        let mm = Length::from_mm;
        let f = Frame::WORLD;
        let turn = 2.0 * core::f64::consts::PI * 3.0;
        let all: [(Surface, f64); 4] = [
            (
                Surface::Cylinder(Cylinder::new(f, mm(3.0), Sense::Forward).unwrap()),
                turn,
            ),
            (
                Surface::Cone(Cone::new(f, mm(3.0), 0.4, Sense::Forward).unwrap()),
                1.0,
            ),
            (
                Surface::Sphere(Sphere::new(f, mm(3.0), Sense::Forward).unwrap()),
                1.0,
            ),
            (
                Surface::Torus(Torus::new(f, mm(3.0), mm(1.0), Sense::Forward).unwrap()),
                1.0,
            ),
        ];
        for (s, turn) in &all {
            let run = rect([0.0; 2], [*turn, 1.0]);
            let most = analytic(s, &run).unwrap().speed;
            let mut seen = [0.0_f64; 2];
            for i in 0..=64 {
                for j in 0..=64 {
                    let uv = Point2::new(turn * f64::from(i) / 64.0, f64::from(j) / 64.0);
                    let d = s.jet::<1>(uv, [Approach::Above; 2]);
                    seen[0] = seen[0].max(d.get(1, 0).unwrap().length());
                    seen[1] = seen[1].max(d.get(0, 1).unwrap().length());
                }
            }
            for (x, m) in seen.iter().zip(most) {
                assert!(*x <= m * (1.0 + 1e-12) && *x >= 0.99 * m, "{s:?}: {x} {m}");
            }
        }
    }

    /// Weights 1 and 1000 on a linear span, the second point off by `d`: the difference's
    /// derivative is `1000 d` where the first point is, which the points' own difference
    /// misses.
    #[test]
    fn unequal_weights_are_in_the_derivative() {
        let d = 1e-6;
        let net = |off: f64| {
            let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = vec![
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0 + off, 0.0, 0.0],
                [1.0 + off, 1.0, 0.0],
            ];
            let weights = Net::new(2, 2, vec![1.0, 1.0, 1000.0, 1000.0]).unwrap();
            NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), Some(weights)).unwrap()
        };
        let run = rect([0.0; 2], [1.0; 2]);
        let p = net_patch(&Affine::IDENTITY, &net(0.0), &net(d), &run).unwrap();
        assert!(p.e >= d * (1.0 - 1e-9) && p.e <= 1.001 * d, "{:e}", p.e);
        assert!(p.slip[0] >= 1000.0 * d * (1.0 - 1e-9), "{:e}", p.slip[0]);
        assert!(p.speed[0] >= 1000.0, "{}", p.speed[0]);
        assert!(p.b >= d, "{:e}", p.b);
    }

    /// t2's patch (1222wG): weights 1 and 1e9, the light end's points off by `d` along `z`, and a
    /// trim that starts half a part in 1e9 before the net's first knot. The net's end piece runs
    /// on there with half the weight: it is `2 d` off, and its difference runs at `4000`.
    #[test]
    fn a_trim_past_the_end_reads_the_weight_there() {
        let d = 1e-6;
        let net = |z: f64| {
            let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = vec![
                [0.0, 0.0, z],
                [0.0, 1.0, z],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
            ];
            let weights = Net::new(2, 2, vec![1.0, 1.0, 1e9, 1e9]).unwrap();
            NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), Some(weights)).unwrap()
        };
        let patch = |from: f64| {
            let run = rect([from, 0.0], [1.0; 2]);
            net_patch(&Affine::IDENTITY, &net(0.0), &net(d), &run)
        };
        let inside = patch(0.0).unwrap();
        assert!(inside.e <= 1.001 * d, "{:e}", inside.e);
        assert!(inside.slip[0] >= 1000.0, "{}", inside.slip[0]);
        let past = patch(-5e-10).unwrap();
        assert!(past.e >= 1.999_999_999 * d, "{:e}", past.e);
        assert!(past.slip[0] >= 3_999.999_992, "{}", past.slip[0]);
        // As far as a trim may run, the weight there is not proved above zero.
        assert!(patch(-1e-9).is_none());
        assert!(patch(-1e-8).is_none());
    }

    /// A trim a rounding past an ordinary net's end costs the bound nothing to speak of.
    #[test]
    fn a_rounding_past_the_end_is_cheap() {
        let net = |off: f64| {
            let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = vec![
                [0.0, 0.0, off],
                [0.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
            ];
            NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None).unwrap()
        };
        let patch = |by: f64| {
            let run = rect([-by, 0.0], [1.0, 1.0 + by]);
            net_patch(&Affine::IDENTITY, &net(0.0), &net(1e-6), &run).unwrap()
        };
        let (at, past) = (patch(0.0), patch(4.0 * f64::EPSILON));
        assert!(past.e >= at.e && past.e <= at.e * (1.0 + 1e-13));
        assert!(past.b >= at.b && past.b <= at.b * (1.0 + 1e-13));
    }

    /// The unit cube about its middle, measured without error.
    fn cube() -> Mass {
        let third = 1.0 / 12.0;
        Mass {
            about: Point3::new(0.5, 0.5, 0.5),
            density: 1.0,
            volume: 1.0,
            first: Vec3::new(0.0, 0.0, 0.0),
            second: Sym3 {
                xx: third,
                yy: third,
                zz: third,
                ..Sym3::default()
            },
            area: 6.0,
            area_first: Vec3::new(0.0, 0.0, 0.0),
            area_edges: 0.0,
            gaps_proved: true,
            rounding_estimated: true,
            area_owed: None,
            error: MassErrors::default(),
            reach: 0.75_f64.sqrt(),
            guard: 1.0,
            removed: 0.0,
            removed_owed: None,
            owed: None,
        }
    }

    fn exact(motion: Motion) -> Placement {
        Placement {
            motion,
            drift: 0.0,
            swept: 0.0,
            walls: 0.0,
            area: 0.0,
            shifted: 0.0,
        }
    }

    /// What the move itself adds is held to the accuracy as well: with records exactly where the
    /// map puts them, a stretch (t2's `1 + 2^-22`, 1222wG), a reference that rounds far out and
    /// a chain's error each stop the copy from reading its source's mass.
    #[test]
    fn the_move_s_own_error_is_held_to_the_accuracy() {
        let acc = |x: f64| RelAccuracy::new(x).unwrap();
        let from = |a: Affine| exact(Motion::from(a));
        let stretch = Vec3::new(1.0 + 1.0 / f64::from(1 << 22), 0.0, 0.0);
        let map = Affine::from_axes(stretch, Vec3::Y, Vec3::Z, Point3::new(0.0, 0.0, 0.0));
        let at = from(map);
        let missed = 1.0 / f64::from(1 << 22);
        assert!(cube().placed(&at, acc(1e-9)).is_none());
        assert!(cube().placed_for_inertia(&at, acc(1e-9)).is_none());
        let loose = cube().placed(&at, acc(1e-5)).unwrap();
        assert!(loose.error.volume >= missed, "{:e}", loose.error.volume);

        let out = |x: f64| from(Affine::translation(Vec3::new(x, 0.0, 0.0)));
        assert!(cube().placed_for_inertia(&out(2000.1), acc(1e-9)).is_some());
        assert!(cube().placed(&out(1e8), acc(1e-9)).is_none());

        let mut chain = Motion::from(Affine::IDENTITY);
        let far = Motion::from(Affine::translation(Vec3::new(1e5, 0.0, 0.0)));
        let back = Motion::from(Affine::translation(Vec3::new(-1e5, 0.0, 0.0)));
        assert!(cube().placed(&exact(chain), acc(1e-9)).is_some());
        for _ in 0..200 {
            chain = chain.then(&far).then(&back);
        }
        assert!(cube().placed(&exact(chain), acc(1e-9)).is_none());

        let lost = Placement {
            swept: f64::NAN,
            ..exact(Motion::from(Affine::IDENTITY))
        };
        assert!(cube().placed(&lost, acc(1.0)).is_none());
        let gone = Placement {
            shifted: f64::INFINITY,
            ..exact(Motion::from(Affine::IDENTITY))
        };
        assert!(cube().placed(&gone, acc(1.0)).is_none());
    }

    /// How far the stored edges stand off the faces is the body's, not its place's (PF7143).
    #[test]
    fn a_move_keeps_the_edges_stand_off() {
        let own = Mass {
            area_edges: 0.25,
            ..cube()
        };
        let a = Affine::rotation(Point3::new(1.0, 0.0, 0.0), Vec3::Z, 0.7).unwrap();
        let m = own.placed(&exact(Motion::from(a)), RelAccuracy::new(1e-9).unwrap());
        assert_eq!(m.unwrap().area_edges.to_bits(), 0.25_f64.to_bits());
    }

    /// A copy's stated errors hold its source's, so what is estimated there is here (PF10375),
    /// and an earlier debt stays beside it.
    #[test]
    fn a_move_keeps_that_the_rounding_is_estimated() {
        for estimated in [false, true] {
            let own = Mass {
                rounding_estimated: estimated,
                owed: Some(Owed::ScxRetry),
                removed_owed: Some(Owed::LensBound),
                ..cube()
            };
            let at = exact(Motion::from(Affine::translation(Vec3::new(3.0, 0.0, 0.0))));
            let m = own.placed(&at, RelAccuracy::new(1e-9).unwrap()).unwrap();
            assert_eq!(m.rounding_estimated, estimated);
            assert_eq!((m.owed, m.removed_owed), (own.owed, own.removed_owed));
        }
    }

    /// The inertia's bound holds the shift of the first moment squared: a volume that may be all
    /// but gone, and a first moment off by its own size.
    #[test]
    fn inertia_counts_the_first_moment_s_square() {
        let acc = RelAccuracy::new(1.0).unwrap();
        let at = |swept: f64| Placement {
            swept,
            ..exact(Motion::from(Affine::IDENTITY))
        };
        assert!(cube().placed(&at(0.999), acc).is_some());
        assert!(cube().placed_for_inertia(&at(0.999), acc).is_none());
        // Off by a tenth: `x` = reach / 10 and `x^2 / 0.9`, twice over, beside the trace 1/2.
        let own = cube().placed_for_inertia(&at(0.01), acc).unwrap();
        assert!(own.error.first.x >= 0.0086, "{}", own.error.first.x);
    }

    /// Row PF7143 (t2 1230K): `x = W u / (1 + (W - 1) u)` on one span of degree 1, its end weights 1
    /// and `W = 1e8`. From `u = 0` to `-1e-9`, a rounding past the net's end, the weight falls to
    /// 0.9 only and `x'` grows by 23 %: the normal's enclosure there holds it. Past the weight's zero
    /// at `-1.00000001e-8` nothing is enclosed, and a copy is measured.
    #[test]
    fn a_weighted_end_past_the_net_is_enclosed_or_declined() {
        let w = 1e8;
        let ends = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![[0., 0., 0.], [0., 1., 0.], [1., 0., 0.], [1., 1., 0.]];
        let weights = Net::new(2, 2, vec![1.0, 1.0, w, w]).unwrap();
        let points = Net::new(2, 2, points).unwrap();
        let net = NurbsSurface::new(ends(), ends(), points, Some(weights)).unwrap();
        let s = Surface::Nurbs(std::sync::Arc::new(net));
        let slope = |u: f64| {
            let low = 1.0 + (w - 1.0) * u;
            w / (low * low)
        };
        for u in [-1e-9, -5e-10, -1e-12] {
            let over = Extent2d::from_bounds(u, 0.25, 0.0, 0.5).unwrap();
            let n = normal_run_on(&s, over).unwrap().z;
            assert!(n.lo <= slope(0.0) && n.hi >= slope(u), "{u:e}: {n:?}");
            assert!(n.lo > 0.0 && n.hi < 2.0 * slope(u), "{u:e}: {n:?}");
        }
        assert!(slope(-1e-9) > 1.2 * slope(0.0));
        let over = Extent2d::from_bounds(-1.1e-8, 0.25, 0.0, 0.5).unwrap();
        assert!(normal_run_on(&s, over).is_none());
    }

    /// A quarter of a cone on its net from `r` round to 1, and a copy one of whose corners is
    /// off by `d`: near the pole its normal turns by about `d / r`, and the bound of a corner's fan
    /// there holds that. At the pole itself there is no bound, and the copy is measured.
    #[test]
    fn a_fan_near_a_pole() {
        let net = |r: f64, d: f64| {
            let h = std::f64::consts::FRAC_1_SQRT_2;
            let arc = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
            let mut ps: Vec<[f64; 3]> = (arc.iter())
                .flat_map(|[x, y]| [r, 1.0].map(|r| [r * x, r * y, r]))
                .collect();
            ps[0][2] += d;
            let u = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
            let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
            let weights = Net::new(3, 2, vec![1.0, 1.0, h, h, 1.0, 1.0]).unwrap();
            NurbsSurface::new(u, v, Net::new(3, 2, ps).unwrap(), Some(weights)).unwrap()
        };
        let edge = Curve::Line(scx_curve::Line::new(Point3::new(0., 0., 0.), Vec3::X).unwrap());
        let strip = Strip {
            edge: &edge,
            tol: 1e-6,
            proved: true,
            start: Point3::new(0., 0., 0.),
            end: Point3::new(1., 0., 0.),
            terms: crate::closure::EdgeTerms::of(&edge),
        };
        let side = |a: [f64; 2], b: [f64; 2]| Piece {
            path: Path::Segment {
                a: Point2::new(a[0], a[1]),
                d: Point2::new(b[0], b[1]) - Point2::new(a[0], a[1]),
            },
            lo: 0.0,
            hi: 1.0,
            strip: Some(strip),
        };
        let pieces = [side([0.0, 0.0], [1.0, 0.0]), side([0.0, 1.0], [0.0, 0.0])];
        let run = rect([0.0; 2], [1.0; 2]);
        for r in [1e-1, 1e-2, 1e-3] {
            let d = 1e-7;
            let (own, copy) = (net(r, 0.0), net(r, d));
            let patch = net_patch(&Affine::IDENTITY, &own, &copy, &run).unwrap();
            let [own, copy] = [own, copy].map(|n| Surface::Nurbs(std::sync::Arc::new(n)));
            let most = net_turn(&own, &pieces, &patch).unwrap();
            let mut seen = 0.0_f64;
            for p in &pieces {
                for i in 0..=32 {
                    let uv = match p.path {
                        Path::Segment { a, d } => a + d * (f64::from(i) / 32.0),
                        Path::Curve { .. } => panic!("a straight path"),
                    };
                    let n = |s: &Surface| s.normal(uv, [Approach::Above; 2]).unwrap().as_vec();
                    seen = seen.max((n(&own) - n(&copy)).length());
                }
            }
            assert!(seen > 0.1 * d / r, "{r}: {seen:e}");
            assert!(most >= seen, "{r}: {most:e} of {seen:e}");
            assert!(most <= 1e3 * d / r, "{r}: {most:e}");
        }
        let (own, copy) = (net(0.0, 0.0), net(0.0, 1e-7));
        let patch = net_patch(&Affine::IDENTITY, &own, &copy, &run).unwrap();
        let own = Surface::Nurbs(std::sync::Arc::new(own));
        assert!(net_turn(&own, &pieces, &patch).is_none());
    }
}
