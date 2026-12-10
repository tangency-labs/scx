// Written for solidcorex. Apache-2.0.
//! Where a screw's motion runs along its profile, across the helix: the event that decides
//! the walls' generator, and those walls built in their meridian chart.
//!
//! A wall `S(w, theta) = R(theta) P(w) + lambda theta k` has `S_w = R P'` and `S_theta = R v`,
//! `v = k x (P - o) + lambda k` the motion's velocity, so its chart folds where the profile's
//! tangent runs along `v` (a disc square to the axis: `atan(lambda / r)` apart at its points
//! nearest and farthest from the axis). On each profile curve's Bezier pieces, in homogeneous
//! form `(X, W)`, with `A = X' W - X W'` (the tangent times `W^2`) and `V = k x (X - o W) +
//! lambda k W` (`v` times `W`):
//!
//! - **flat**: `h = |A x V|^2 - sin^2(a) |A|^2 |V|^2 < 0` somewhere, `a` the parallel angle
//!   ([`PARALLEL_ANGLE_RAD`]): the profile runs along the motion there by the kernel's own
//!   test. Decided on `h`'s Bernstein coefficients in intervals, halved until proved or
//!   excluded.
//! - **grazing points**: the sign changes of `g = n . (A x V)`, `n` the region's normal: the
//!   moving rim's tangency function (Blackmore, Leu and Wang, "Analysis and modelling of
//!   deformed swept volumes", CAD 26(4), 1994; "Sweep-envelope differential equation
//!   algorithm", CAD 29(9), 1997). Each is a cut of the profile, so each ridge of the swept
//!   wall is an edge.
//!
//! A flat profile is swept in the meridian chart ([`scx_surface::Sweep::meridian`]): each
//! arc between cuts a wall of its meridian section about the middle `e` of the profile's
//! azimuth range, all walls over one screw whose stations hold every arc end's azimuth `a`
//! and `total + a`, so each end's helix (the nets' row through its section point) is exact
//! there. A face is bounded by its two ends' helices and its arc placed at both ends of the
//! turn, each given its pcurve: a helix its net row, an arc its placed section
//! ([`scx_surface::Procedural::placed_section`]), so nothing on the wall is fitted; the caps
//! are bounded by the arcs. Each wall's section continues past its arc's cuts (the profile's
//! own continuation), so its surface reaches past the face's ridges, where the wall turns
//! sharply onto its neighbour: a point near a ridge has its foot inside the surface.
//!
//! Deviations: the pin has none (written for solidcorex). No recursion: pieces are
//! halved on explicit stacks, at most [`HALVINGS`] times each and [`PIECES`] in a decision.

use core::f64::consts::TAU;
use core::fmt;
use std::sync::Arc;

use scx_brep::{EdgeId, FaceId, Given, VertexId};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::cert::{Basis, Owed};
use scx_num::certified::gamma;
use scx_num::consts::{MAX_ACCURACY_RATIO, PARALLEL_ANGLE_RAD};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::bezier::bezier_spans;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::{Generator, Plane, Procedural, Surface, Sweep};

use super::{Form, Plan, ScrewFaces, WallPlan, procedural};
use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError};

/// The most halvings of one Bezier piece: the coefficients close on the function as `4^-k`,
/// so at 40 a piece still undecided holds a value within rounding of zero along it.
const HALVINGS: usize = 40;

/// The most pieces one decision looks at (a resource bound): only pieces near a zero stay
/// undecided, a few per halving.
const PIECES: usize = 1 << 14;

/// The roundings of a knot insertion's blending step, per degree.
const INSERTION_OPS: usize = 16;

/// The roundings an azimuth read in floating point carries, each of the angle's size or of
/// the point's coordinates over its distance from the axis: the radial's `sin_cos` and
/// normalising, the profile point's evaluation, its two components about the radial and
/// `atan2` (the 64 roundings of a screw's turn, `scx_surface`'s `turn_slack`).
const AZIMUTH_OPS: f64 = 64.0;

/// The slack an azimuth range is padded by and its enclosure refined to: the rounding of an
/// azimuth read in floating point ([`AZIMUTH_OPS`]) at a point whose coordinates reach
/// `coords`, at least `least` from the axis, its angle under `pi` from the radial (PF2657).
fn azimuth_slack(coords: f64, least: f64) -> f64 {
    AZIMUTH_OPS
        * f64::EPSILON
        * (core::f64::consts::PI + 1.0 + coords / least.max(f64::MIN_POSITIVE))
}

/// The shares of the resolution's approximation tolerance a wall's use takes: the stations'
/// (the screw's net), the section's fit and the placed arcs' pcurves, adding to the whole.
const STATION_SHARE: f64 = 0.5;
const SECTION_SHARE: f64 = 0.25;
const PLACED_SHARE: f64 = 0.25;

/// Why a screw whose motion runs along its profile is not built.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FoldFault {
    /// The profile's azimuth range about the axis is not proved under half a turn: it winds
    /// about the axis, and no half-plane holds its section.
    Winds,
    /// The profile runs along the motion beside the axis, where the wall folds in every
    /// chart (the meridian chart's angle is at least `atan(r / lambda)`).
    BesideAxis,
    /// The profile has a wall that is an exact cylinder (a line along the axis, an arc about
    /// it): it is not swept in the meridian chart.
    Cylinder,
    /// The halvings cannot decide whether the motion runs along the profile, or where it
    /// grazes it.
    Undecided,
}

impl FoldFault {
    /// The stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Winds => "fold_winds",
            Self::BesideAxis => "fold_beside_axis",
            Self::Cylinder => "fold_cylinder",
            Self::Undecided => "fold_undecided",
        }
    }
}

impl fmt::Display for FoldFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Winds => {
                "the motion runs along the profile and the profile winds about the axis"
            }
            Self::BesideAxis => {
                "the motion runs along the profile beside the axis, where the wall folds in every chart"
            }
            Self::Cylinder => {
                "the motion runs along the profile and the profile has a wall that is a cylinder"
            }
            Self::Undecided => {
                "cannot decide where the motion runs along the profile within the parallel angle"
            }
        })
    }
}

fn refused(f: FoldFault) -> MakeError {
    super::refused(super::ScrewFault::Fold(f))
}

/// A screw's walls in the meridian chart: the section's radial direction, the profile's
/// azimuth range about it (enclosed), and each wall's grazing points, `[loop][wall]`.
#[derive(Debug, Clone)]
pub(super) struct Fold {
    radial: UnitVec3,
    a_lo: f64,
    a_hi: f64,
    cuts: Vec<Vec<Vec<f64>>>,
}

// ---------------------------------------------------------------- Bernstein polynomials

/// A polynomial's Bernstein coefficients on `[0, 1]`, enclosed.
type Poly = Vec<Ivl>;

/// A vector polynomial, a [`Poly`] per coordinate.
type VPoly = [Poly; 3];

fn n(x: usize) -> Ivl {
    Ivl::from(x as f64)
}

/// `C(m, k)`, enclosed.
fn binomial(m: usize, k: usize) -> Ivl {
    (0..k.min(m)).fold(Ivl::from(1.0), |c, i| c * n(m - i) / n(i + 1))
}

/// The product of two Bernstein polynomials, in the basis of the sum of their degrees.
fn product(f: &[Ivl], g: &[Ivl]) -> Poly {
    let (p, q) = (f.len().saturating_sub(1), g.len().saturating_sub(1));
    (0..=p + q)
        .map(|k| {
            let mut s = Ivl::from(0.0);
            for (i, &fi) in f.iter().enumerate() {
                let Some(j) = k.checked_sub(i) else { break };
                let Some(&gj) = g.get(j) else { continue };
                s = s + fi * gj * binomial(p, i) * binomial(q, j) / binomial(p + q, k);
            }
            s
        })
        .collect()
}

fn add(f: &[Ivl], g: &[Ivl], sign: f64) -> Poly {
    f.iter()
        .zip(g)
        .map(|(&a, &b)| a + Ivl::from(sign) * b)
        .collect()
}

/// The derivative's coefficients, one degree fewer (a constant's is zero).
fn derivative(f: &[Ivl]) -> Poly {
    let m = f.len().saturating_sub(1);
    if m == 0 {
        return vec![Ivl::from(0.0)];
    }
    f.windows(2)
        .map(|w| match w {
            [a, b] => n(m) * (*b - *a),
            _ => Ivl::from(0.0),
        })
        .collect()
}

/// The polynomial's degree raised by `by`.
fn elevate(f: &[Ivl], by: usize) -> Poly {
    let mut f = f.to_vec();
    for _ in 0..by {
        let next_len = f.len() + 1;
        let mut next = Vec::with_capacity(next_len);
        for i in 0..next_len {
            let a = n(i) / n(f.len());
            let before = i.checked_sub(1).and_then(|j| f.get(j)).copied();
            let here = f.get(i).copied();
            next.push(match (before, here) {
                (Some(b), Some(c)) => a * b + (Ivl::from(1.0) - a) * c,
                (Some(b), None) => b,
                (None, Some(c)) => c,
                (None, None) => Ivl::from(0.0),
            });
        }
        f = next;
    }
    f
}

/// `f` and `g` in the basis of the larger degree.
fn same_degree(f: &[Ivl], g: &[Ivl]) -> (Poly, Poly) {
    let (a, b) = (f.len(), g.len());
    (
        elevate(f, b.saturating_sub(a)),
        elevate(g, a.saturating_sub(b)),
    )
}

/// The coefficients split at `1/2` (de Casteljau), each half's on `[0, 1]`.
fn halve(c: &[Ivl]) -> (Poly, Poly) {
    let mut row = c.to_vec();
    let (mut left, mut right) = (Vec::new(), Vec::new());
    while let (Some(&head), Some(&tail)) = (row.first(), row.last()) {
        left.push(head);
        right.push(tail);
        row = row
            .windows(2)
            .map(|w| match w {
                [a, b] => Ivl::from(0.5) * (*a + *b),
                _ => Ivl::from(0.0),
            })
            .collect();
    }
    right.reverse();
    (left, right)
}

fn dot(a: &VPoly, b: &VPoly) -> Poly {
    let [ax, ay, az] = a;
    let [bx, by, bz] = b;
    let xy = add(&product(ax, bx), &product(ay, by), 1.0);
    add(&xy, &product(az, bz), 1.0)
}

fn cross(a: &VPoly, b: &VPoly) -> VPoly {
    let [ax, ay, az] = a;
    let [bx, by, bz] = b;
    [
        add(&product(ay, bz), &product(az, by), -1.0),
        add(&product(az, bx), &product(ax, bz), -1.0),
        add(&product(ax, by), &product(ay, bx), -1.0),
    ]
}

fn constant(d: Vec3) -> VPoly {
    [
        vec![Ivl::from(d.x)],
        vec![Ivl::from(d.y)],
        vec![Ivl::from(d.z)],
    ]
}

fn along(a: &VPoly, d: Vec3) -> Poly {
    let [x, y, z] = a;
    x.iter()
        .zip(y)
        .zip(z)
        .map(|((&x, &y), &z)| x * Ivl::from(d.x) + y * Ivl::from(d.y) + z * Ivl::from(d.z))
        .collect()
}

/// One Bezier piece of a profile curve: its homogeneous point `X - o W`, its weight, and the
/// curve's parameters it runs over.
struct Piece {
    arm: VPoly,
    weight: Poly,
    from: f64,
    to: f64,
}

/// The Bezier pieces of `c` moved by `-o`, each coefficient widened by the rounding of the
/// move and of the knot insertion. The curve is moved before its knots are inserted, so the
/// rounding scales with the profile's reach from `o`, not with its distance from the origin.
fn pieces(c: &NurbsCurve<3>, o: Point3) -> Result<Vec<Piece>, MakeError> {
    let moved: Vec<[f64; 3]> = c
        .points()
        .iter()
        .map(|p| [p[0] - o.x, p[1] - o.y, p[2] - o.z])
        .collect();
    // each moved coordinate is within half an ulp of its own size of the exact one; the
    // insertion's blends are convex in the homogeneous points, so their outputs are within
    // the largest such error times its weight
    let moved_err = moved
        .iter()
        .zip(
            c.weights()
                .map_or(&[][..], |w| w)
                .iter()
                .chain(core::iter::repeat(&1.0)),
        )
        .map(|(p, w)| f64::EPSILON * p.iter().fold(0.0_f64, |m, x| m.max(x.abs())) * w.abs())
        .fold(0.0_f64, f64::max);
    let c = &NurbsCurve::new(
        c.knot_vector().clone(),
        moved,
        c.weights().map(<[f64]>::to_vec),
    )
    .map_err(|_| MakeError::Defect(Defect::Interval))?;
    let spans = bezier_spans(c).ok_or(MakeError::Defect(Defect::Interval))?;
    let breaks: Vec<f64> = c.knot_vector().breakpoints().map(|(k, _)| k).collect();
    let size = spans
        .iter()
        .flatten()
        .map(|(p, w)| p.iter().map(|x| x.abs()).sum::<f64>() + w.abs())
        .fold(0.0_f64, f64::max);
    let err = gamma(INSERTION_OPS * c.degree()) * size + moved_err;
    let widen = |v: f64| Ivl::checked(v - err, v + err);
    let mut out = Vec::with_capacity(spans.len());
    for (span, ends) in spans.iter().zip(breaks.windows(2)) {
        let &[from, to] = ends else { continue };
        let (mut x, mut y, mut z, mut wt) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for &(p, w) in span {
            let cw = widen(w);
            x.push(widen(p[0]));
            y.push(widen(p[1]));
            z.push(widen(p[2]));
            wt.push(cw);
        }
        out.push(Piece {
            arm: [x, y, z],
            weight: wt,
            from,
            to,
        });
    }
    Ok(out)
}

/// `A` and `V` of a piece (module docs).
fn tangent_and_velocity(piece: &Piece, k: Vec3, lambda: f64) -> (VPoly, VPoly) {
    let w1 = derivative(&piece.weight);
    let a = piece.arm.clone().map(|x| {
        let x1 = derivative(&x);
        let (p, q) = same_degree(&product(&x1, &piece.weight), &product(&x, &w1));
        add(&p, &q, -1.0)
    });
    let turn = cross(&constant(k), &piece.arm);
    let lift: Poly = piece
        .weight
        .iter()
        .map(|&w| Ivl::from(lambda) * w)
        .collect();
    let rise = |c: f64| -> Poly { lift.iter().map(|&l| l * Ivl::from(c)).collect() };
    let [tx, ty, tz] = turn;
    let v = [
        add(&tx, &rise(k.x), 1.0),
        add(&ty, &rise(k.y), 1.0),
        add(&tz, &rise(k.z), 1.0),
    ];
    (a, v)
}

/// Whether `h` is negative somewhere on `[0, 1]`: an end coefficient (a value) proved
/// negative proves it, coefficients all at least zero exclude it, any other piece is halved.
fn negative_somewhere(h: Poly, budget: &mut usize) -> Result<bool, MakeError> {
    let mut stack = vec![(h, 0)];
    while let Some((h, depth)) = stack.pop() {
        let (Some(first), Some(last)) = (h.first(), h.last()) else {
            continue;
        };
        if first.hi < 0.0 || last.hi < 0.0 {
            return Ok(true);
        }
        if h.iter().all(|c| c.lo >= 0.0) {
            continue;
        }
        if depth >= HALVINGS || *budget == 0 {
            return Err(refused(FoldFault::Undecided));
        }
        *budget -= 1;
        let (left, right) = halve(&h);
        stack.push((left, depth + 1));
        stack.push((right, depth + 1));
    }
    Ok(false)
}

/// What a stretch of a curve holds of a function: one sign, or a zero within the rounding.
enum Run {
    Sign(bool),
    Zero(f64, f64),
}

/// The runs of `g`'s signs over the pieces, in order along the curve: a piece whose
/// coefficients share a sign is a run of it; any other is halved, and one still undecided
/// after [`HALVINGS`] holds a zero.
fn sign_runs(pieces: Vec<(Poly, f64, f64)>, budget: &mut usize) -> Result<Vec<Run>, MakeError> {
    let mut runs = Vec::new();
    for (g, from, to) in pieces {
        let mut stack = vec![(g, from, to, 0)];
        while let Some((g, a, b, depth)) = stack.pop() {
            if g.iter().all(|c| c.lo > 0.0) {
                runs.push(Run::Sign(true));
                continue;
            }
            if g.iter().all(|c| c.hi < 0.0) {
                runs.push(Run::Sign(false));
                continue;
            }
            if depth >= HALVINGS {
                runs.push(Run::Zero(a, b));
                continue;
            }
            if *budget == 0 {
                return Err(refused(FoldFault::Undecided));
            }
            *budget -= 1;
            let (left, right) = halve(&g);
            let mid = 0.5 * (a + b);
            stack.push((right, mid, b, depth + 1));
            stack.push((left, a, mid, depth + 1));
        }
    }
    Ok(runs)
}

/// The grazing points from the runs: a stretch of zeros between runs of opposite signs holds
/// one sign change, cut at its middle; between runs of one sign it holds none; at either end
/// of the curve it is the curve's end, already a cut.
fn grazing(runs: &[Run]) -> Vec<f64> {
    let mut cuts = Vec::new();
    let mut before: Option<bool> = None;
    let mut zeros: Option<(f64, f64)> = None;
    for run in runs {
        match *run {
            Run::Zero(a, b) => zeros = Some(zeros.map_or((a, b), |(lo, _)| (lo, b))),
            Run::Sign(s) => {
                if let (Some(prev), Some((lo, hi))) = (before, zeros)
                    && prev != s
                {
                    cuts.push(0.5 * (lo + hi));
                }
                before = Some(s);
                zeros = None;
            }
        }
    }
    cuts
}

/// A wall's profile in space as a NURBS curve over `[0, 1]`.
pub(super) fn wall_curve(wall: &WallPlan) -> Result<NurbsCurve<3>, MakeError> {
    match &wall.form {
        Form::Line { a, b } => {
            let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])
                .map_err(|_| MakeError::Defect(Defect::Interval))?;
            NurbsCurve::new(k, vec![a.to_array(), b.to_array()], None)
                .map_err(|_| MakeError::Defect(Defect::Interval))
        }
        Form::Nurbs(c) => Ok(c.clone()),
    }
}

/// Whether the screw about the axis through `o` along the unit `k`, rising `lambda` per
/// radian, runs along the profile `walls` (`[loop][wall]`, in `normal`'s plane) within the
/// parallel angle somewhere (module docs): `None` where it nowhere does, else the meridian
/// chart about the middle of the profile's azimuth range, measured from the unit radial
/// direction `e0` near it.
///
/// # Errors
///
/// [`FoldFault`], by name: a wall that is a cylinder, an azimuth range not proved under half
/// a turn, a profile beside the axis, a decision the halvings cannot settle.
pub(super) fn decide(
    walls: &[Vec<WallPlan>],
    o: Point3,
    k: Vec3,
    lambda: f64,
    normal: Vec3,
    e0: Vec3,
) -> Result<Option<Fold>, MakeError> {
    let sine = Ivl::from(PARALLEL_ANGLE_RAD).sin_cos().0;
    let sine2 = sine * sine;
    let mut curves: Vec<Vec<NurbsCurve<3>>> = Vec::with_capacity(walls.len());
    for lp in walls {
        curves.push(lp.iter().map(wall_curve).collect::<Result<_, _>>()?);
    }
    let swept = |l: usize, w: usize| {
        walls
            .get(l)
            .and_then(|lp| lp.get(w))
            .is_some_and(|p| p.axial.is_none())
    };
    let mut budget = PIECES;
    let mut flat = false;
    'curves: for (l, lp) in curves.iter().enumerate() {
        for (w, c) in lp.iter().enumerate() {
            if !swept(l, w) {
                continue;
            }
            for piece in pieces(c, o)? {
                let (a, v) = tangent_and_velocity(&piece, k, lambda);
                let c = cross(&a, &v);
                let (lhs, rhs) = same_degree(&dot(&c, &c), &product(&dot(&a, &a), &dot(&v, &v)));
                let h = add(
                    &lhs,
                    &rhs.iter().map(|&x| x * sine2).collect::<Poly>(),
                    -1.0,
                );
                if negative_somewhere(h, &mut budget)? {
                    flat = true;
                    break 'curves;
                }
            }
        }
    }
    if !flat {
        return Ok(None);
    }
    if walls.iter().flatten().any(|p| p.axial.is_some()) {
        return Err(refused(FoldFault::Cylinder));
    }
    let f0 = k.cross(e0);
    // the azimuth about e0: x = e0 . (P - o) proved positive on every piece, and tan a = y / x
    // enclosed by the coefficient ratios (a ratio of Bernstein polynomials whose denominator
    // is positive lies within its coefficients' ratios), refined towards its extremes
    let mut ratios: Vec<(Poly, Poly, Poly, usize)> = Vec::new();
    for c in curves.iter().flatten() {
        for piece in pieces(c, o)? {
            let x = along(&piece.arm, e0);
            let y = along(&piece.arm, f0);
            ratios.push((x, y, piece.weight, 0));
        }
    }
    let mut proved = Vec::new();
    while let Some((x, y, wt, depth)) = ratios.pop() {
        if x.iter().all(|c| c.lo > 0.0) {
            proved.push((x, y, wt, depth));
            continue;
        }
        if depth >= HALVINGS || budget == 0 {
            return Err(refused(FoldFault::Winds));
        }
        budget -= 1;
        let ((xl, xr), (yl, yr), (wl, wr)) = (halve(&x), halve(&y), halve(&wt));
        ratios.push((xl, yl, wl, depth + 1));
        ratios.push((xr, yr, wr, depth + 1));
    }
    let tan_range = |x: &Poly, y: &Poly| -> (f64, f64) {
        x.iter()
            .zip(y)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), (&a, &b)| {
                let r = b / a;
                (lo.min(r.lo), hi.max(r.hi))
            })
    };
    let ends = |x: &Poly, y: &Poly| -> (f64, f64) {
        let value = |a: Option<&Ivl>, b: Option<&Ivl>| match (a, b) {
            (Some(&a), Some(&b)) => b / a,
            _ => Ivl::whole(),
        };
        let (s, e) = (value(x.first(), y.first()), value(x.last(), y.last()));
        (s.hi.min(e.hi), s.lo.max(e.lo))
    };
    // the slack: the farthest control point (a rational B-spline with positive weights lies in
    // their hull) and the least distance along e0 the ratios prove (refining only raises it)
    let coords = curves
        .iter()
        .flatten()
        .flat_map(|c| c.points().iter())
        .map(|&p| Point3::from_array(p).to_vec().length())
        .fold(0.0_f64, f64::max)
        + o.to_vec().length();
    let least = proved
        .iter()
        .flat_map(|(x, _, wt, _)| x.iter().zip(wt))
        .map(|(&a, &b)| (a / b).lo)
        .fold(f64::INFINITY, f64::min);
    let slack = azimuth_slack(coords, least);
    // refine the piece holding the enclosure's extreme until it is within the slack of a value
    // (atan is 1-Lipschitz: a ratio that close is an angle that close)
    for _ in 0..PIECES {
        let (mut lo, mut hi, mut taken_lo, mut taken_hi) = (
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        );
        let (mut at_lo, mut at_hi) = (0, 0);
        for (i, (x, y, _, _)) in proved.iter().enumerate() {
            let (l, h) = tan_range(x, y);
            let (el, eh) = ends(x, y);
            if l < lo {
                (lo, at_lo) = (l, i);
            }
            if h > hi {
                (hi, at_hi) = (h, i);
            }
            taken_lo = taken_lo.min(el);
            taken_hi = taken_hi.max(eh);
        }
        let split = if hi - taken_hi > slack {
            at_hi
        } else if taken_lo - lo > slack {
            at_lo
        } else {
            break;
        };
        let Some(slot) = proved.get_mut(split) else {
            break;
        };
        if slot.3 >= HALVINGS {
            break;
        }
        let (x, y, wt, depth) = core::mem::take(slot);
        let ((xl, xr), (yl, yr), (wl, wr)) = (halve(&x), halve(&y), halve(&wt));
        *slot = (xl, yl, wl, depth + 1);
        proved.push((xr, yr, wr, depth + 1));
    }
    let (mut lo, mut hi, mut reach) = (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY);
    for (x, y, wt, _) in &proved {
        let (l, h) = tan_range(x, y);
        lo = lo.min(l);
        hi = hi.max(h);
        for (&a, &b) in x.iter().zip(wt) {
            reach = reach.min((a / b).lo);
        }
    }
    // beside the axis the meridian chart folds too: its angle is at least atan(r / lambda)
    if reach.is_nan() || reach <= lambda.abs() * fmath::tan(PARALLEL_ANGLE_RAD) {
        return Err(refused(FoldFault::BesideAxis));
    }
    // the extremes' angles enclosed outwards; the range about `mid` too
    let (a0, a1) = (
        <Ivl as Trig>::atan(Ivl::from(lo)).lo,
        <Ivl as Trig>::atan(Ivl::from(hi)).hi,
    );
    let mid = 0.5 * (a0 + a1);
    let (s, c) = fmath::sin_cos(mid);
    let radial = (e0 * c + f0 * s)
        .normalized()
        .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let n = constant(normal);
    let mut cuts = Vec::with_capacity(curves.len());
    for lp in &curves {
        let mut walls_cuts = Vec::with_capacity(lp.len());
        for c in lp {
            let mut gs = Vec::new();
            for piece in pieces(c, o)? {
                let (a, v) = tangent_and_velocity(&piece, k, lambda);
                gs.push((dot(&n, &cross(&a, &v)), piece.from, piece.to));
            }
            walls_cuts.push(grazing(&sign_runs(gs, &mut budget)?));
        }
        cuts.push(walls_cuts);
    }
    Ok(Some(Fold {
        radial,
        a_lo: (Ivl::from(a0) - Ivl::from(mid)).lo - slack,
        a_hi: (Ivl::from(a1) - Ivl::from(mid)).hi + slack,
        cuts,
    }))
}

// ---------------------------------------------------------------- the build

/// One arc of a wall between its cuts: its loop, wall, stretch and surface.
struct ArcWall {
    l: usize,
    w: usize,
    t0: f64,
    t1: f64,
    surface: Arc<Procedural>,
}

/// The screw of `plan`'s region (an axis across its plane) in the meridian chart of `fold`
/// (module docs).
pub(super) fn build(
    plan: &Plan,
    fold: &Fold,
    cx: &mut scx_brep::op::Cx<'_>,
) -> Result<Made<ScrewFaces>, MakeError> {
    let doc = cx.doc;
    let approx = doc.resolution().approx().mm();
    // Each wall's surface reaches past its face's ridges by twice the largest accuracy an
    // entity of an operation may carry: a point within that of the face has its foot on the
    // surface, never past its side.
    let reach = 2.0 * MAX_ACCURACY_RATIO * doc.resolution().zone().mm();
    let carry = &plan.carry;
    let (o, k) = (carry.origin, carry.axis);
    let total = plan.motion.turn().max();
    let e = fold.radial.as_vec();
    let f = k.cross(e);
    let azimuth = |p: Point3| {
        let d = p - o;
        fmath::atan2(d.dot(f), d.dot(e))
    };
    let mut curves: Vec<Vec<Arc<NurbsCurve<3>>>> = Vec::with_capacity(plan.loops.len());
    for lp in &plan.loops {
        curves.push(
            lp.iter()
                .map(|w| wall_curve(w).map(Arc::new))
                .collect::<Result<_, _>>()?,
        );
    }
    // each loop's arcs in order, and each arc's start point and its azimuth
    let mut arcs: Vec<Vec<(usize, f64, f64)>> = Vec::with_capacity(curves.len());
    let mut starts: Vec<Vec<(Point3, f64)>> = Vec::with_capacity(curves.len());
    let mut angles = Vec::new();
    for (l, lp) in curves.iter().enumerate() {
        let (mut la, mut ls) = (Vec::new(), Vec::new());
        for (w, c) in lp.iter().enumerate() {
            let cuts = fold
                .cuts
                .get(l)
                .and_then(|x| x.get(w))
                .ok_or(MakeError::Defect(Defect::Interval))?;
            let mut ts = vec![0.0];
            ts.extend(cuts.iter().copied());
            ts.push(1.0);
            for pair in ts.windows(2) {
                let &[t0, t1] = pair else { continue };
                let p = Point3::from_array(
                    c.point(t0, Approach::Above)
                        .map_err(|_| MakeError::Defect(Defect::Interval))?,
                );
                let a = azimuth(p);
                angles.extend([a, total + a]);
                la.push((w, t0, t1));
                ls.push((p, a));
            }
        }
        arcs.push(la);
        starts.push(ls);
    }
    let turn =
        Extent1d::new(fold.a_lo, total + fold.a_hi).ok_or(MakeError::Defect(Defect::Interval))?;
    let screw = scx_surface::Screw::breaking(
        o,
        k,
        carry.lambda * TAU,
        turn,
        approx * STATION_SHARE,
        &angles,
    )
    .map_err(procedural)?;
    let station = |t: f64| -> Result<f64, MakeError> {
        screw
            .nearest_station(t)
            .and_then(|i| screw.stations().get(i).copied())
            .ok_or(MakeError::Defect(Defect::Interval))
    };
    let mut asm = Assembly::new(doc)?;
    // each arc's surface, its start vertex at both ends of the turn, and its helix
    let mut walls: Vec<Vec<ArcWall>> = Vec::with_capacity(arcs.len());
    let mut ends: Vec<Vec<[VertexId; 2]>> = Vec::with_capacity(arcs.len());
    let mut helices: Vec<Vec<(EdgeId, Extent1d)>> = Vec::with_capacity(arcs.len());
    for (l, (la, ls)) in arcs.iter().zip(&starts).enumerate() {
        let (mut lw, mut le, mut lh) = (Vec::new(), Vec::new(), Vec::new());
        for (&(w, t0, t1), &(p, a)) in la.iter().zip(ls) {
            cx.stop.check()?;
            let c = curves
                .get(l)
                .and_then(|x| x.get(w))
                .ok_or(MakeError::Defect(Defect::Interval))?;
            let stretch = Extent1d::new(t0, t1).ok_or(MakeError::Defect(Defect::Interval))?;
            let sweep = Sweep::meridian(
                c,
                stretch,
                fold.radial,
                approx * SECTION_SHARE,
                reach,
                screw.clone(),
            )
            .map_err(procedural)?;
            let Generator::Meridian { fit, .. } = sweep.generator() else {
                return Err(MakeError::Defect(Defect::Interval));
            };
            let surface = Arc::new(Procedural::new(sweep).map_err(procedural)?);
            let section = Point3::from_array(
                fit.point(t0, Approach::Above)
                    .map_err(|_| MakeError::Defect(Defect::Interval))?,
            );
            let v = [asm.vertex(p)?, asm.vertex(carry.place(p, total))?];
            let span = Extent1d::new(station(a)?, station(total + a)?)
                .ok_or(MakeError::Defect(Defect::Interval))?;
            let row = Curve::Nurbs(Arc::new(screw.path(section).map_err(procedural)?));
            lh.push((asm.edge(row, span, v)?, span));
            le.push(v);
            lw.push(ArcWall {
                l,
                w,
                t0,
                t1,
                surface,
            });
        }
        walls.push(lw);
        ends.push(le);
        helices.push(lh);
    }
    // the arcs placed at both ends of the turn, each wall's curve once a place
    let mut placed: Vec<Vec<[EdgeId; 2]>> = Vec::with_capacity(walls.len());
    for (l, lw) in walls.iter().enumerate() {
        let le = ends.get(l).ok_or(MakeError::Defect(Defect::Interval))?;
        let count = lw.len();
        let mut lp = Vec::with_capacity(count);
        for (m, arc) in lw.iter().enumerate() {
            let c = curves
                .get(l)
                .and_then(|x| x.get(arc.w))
                .ok_or(MakeError::Defect(Defect::Interval))?;
            let at_end = carry.profile(&Form::Nurbs(NurbsCurve::clone(c)), total)?;
            let interval =
                Extent1d::new(arc.t0, arc.t1).ok_or(MakeError::Defect(Defect::Interval))?;
            let (a, b) = (
                le.get(m).ok_or(MakeError::Defect(Defect::Interval))?,
                le.get((m + 1) % count)
                    .ok_or(MakeError::Defect(Defect::Interval))?,
            );
            lp.push([
                asm.edge(Curve::Nurbs(Arc::clone(c)), interval, [a[0], b[0]])?,
                asm.edge(at_end, interval, [a[1], b[1]])?,
            ]);
        }
        placed.push(lp);
    }
    // the walls: counter-clockwise in (u, v), the start's helix, the arc at the end, the
    // end's helix back and the arc at the start back; the helices' pcurves the nets' rows
    let mut faces: Vec<Vec<Vec<FaceId>>> = plan
        .loops
        .iter()
        .map(|lp| vec![Vec::new(); lp.len()])
        .collect();
    let mut budget = cx.budget();
    for (l, lw) in walls.iter().enumerate() {
        let count = lw.len();
        for (m, arc) in lw.iter().enumerate() {
            let next = (m + 1) % count;
            let helix = |i: usize| {
                helices
                    .get(l)
                    .and_then(|v| v.get(i))
                    .copied()
                    .ok_or(MakeError::Defect(Defect::Interval))
            };
            let ((h0, s0), (h1, s1)) = (helix(m)?, helix(next)?);
            let [start, end] = *placed
                .get(l)
                .and_then(|v| v.get(m))
                .ok_or(MakeError::Defect(Defect::Interval))?;
            let row_bound = Arc::new(
                arc.surface
                    .row_record()
                    .ok_or_else(|| procedural(scx_surface::ProceduralError::NotFinite))?,
            );
            let row = |edge: EdgeId,
                       interval: Extent1d,
                       v: f64,
                       sense: Sense|
             -> Result<Given, MakeError> {
                Ok(Given {
                    edge,
                    sense,
                    pcurve: Curve2::Line(Line2::new(Point2::new(0.0, v), Vec2::new(1.0, 0.0))?),
                    interval,
                    bound: Some(Arc::clone(&row_bound)),
                })
            };
            let interval =
                Extent1d::new(arc.t0, arc.t1).ok_or(MakeError::Defect(Defect::Interval))?;
            let arc_at = |edge: EdgeId, phase: f64, sense: Sense| -> Result<Given, MakeError> {
                let (pcurve, record) = arc
                    .surface
                    .placed_section(phase, interval, approx * PLACED_SHARE)
                    .map_err(procedural)?;
                Ok(Given {
                    edge,
                    sense,
                    pcurve: Curve2::Nurbs(Arc::new(pcurve)),
                    interval,
                    bound: Some(Arc::new(record)),
                })
            };
            let given = [
                row(h0, s0, arc.t0, Sense::Forward)?,
                arc_at(end, total, Sense::Forward)?,
                row(h1, s1, arc.t1, Sense::Reversed)?,
                arc_at(start, 0.0, Sense::Reversed)?,
            ];
            let ring = vec![
                (h0, Sense::Forward),
                (end, Sense::Forward),
                (h1, Sense::Reversed),
                (start, Sense::Reversed),
            ];
            let face = asm.face_fitted(
                Surface::Procedural(Arc::clone(&arc.surface)),
                &[ring],
                &given,
                cx.settings.proofs,
                &mut budget,
                cx.stop,
            )?;
            let given_w = plan
                .given
                .get(arc.l)
                .and_then(|g| g.get(arc.w))
                .copied()
                .ok_or(MakeError::Defect(Defect::Interval))?;
            faces
                .get_mut(arc.l)
                .and_then(|v| v.get_mut(given_w))
                .ok_or(MakeError::Defect(Defect::Interval))?
                .push(face);
        }
    }
    // the caps: the region's plane at each end of the turn, bounded by the arcs there
    let cap = plan.cap.ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let mut caps = [None, None];
    for (slot, end) in caps.iter_mut().zip([false, true]) {
        let t = if end { total } else { 0.0 };
        let normal = carry.turn(cap.normal, t) * if end { -1.0 } else { 1.0 };
        let frame = Frame::new(carry.place(cap.origin, t), normal, carry.turn(cap.x, t))
            .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        let mut loops = Vec::with_capacity(placed.len());
        for lp in &placed {
            let mut uses: Vec<(EdgeId, Sense)> = lp
                .iter()
                .map(|&[at_start, at_end]| (if end { at_end } else { at_start }, Sense::Forward))
                .collect();
            if end {
                uses.reverse();
                for u in &mut uses {
                    u.1 = u.1.reversed();
                }
            }
            loops.push(uses);
        }
        *slot = Some(asm.face(Surface::Plane(Plane::new(frame)), &loops)?);
    }
    let [Some(start), Some(end)] = caps else {
        return Err(MakeError::Defect(Defect::Interval));
    };
    Ok(Made {
        body: asm.finish()?,
        faces: ScrewFaces {
            start: vec![start],
            end: vec![end],
            walls: faces,
            basis: plan.sampled.then_some(Basis::Sampled {
                owed: Owed::HelixTilt,
            }),
        },
    })
}
