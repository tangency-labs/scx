// Written for solidcorex. Apache-2.0.
//! A freeform face's silhouette, traced and certified (research 74 HL4, on research 73's field path).
//!
//! **The field.** A NURBS surface over one Bézier cell is `S = H / W` on the unit square
//! `(s, t)`. Its normal is along `S_s × S_t = M / W³`, where
//!
//! ```text
//! M = W (H_s × H_t) + W_t (H × H_s) + W_s (H_t × H)       (M = H_s × H_t when W = 1)
//! ```
//!
//! so the silhouette under the sight `d`, `n · d = 0`, is the zero set of the polynomial
//! `g = M · d`, of degrees `(3p - 1, 3q - 1)` (`(2p - 1, 2q - 1)` when polynomial), built in
//! Bernstein form with a bound of every coefficient's rounding ([`Bounded`]). The control
//! data are themselves within `gamma(32 + 8 (p + q))` of the surface's exact ones relative
//! to their size (as `scx-ssi`'s nets: an insertion is a convex combination of two
//! roundings), and `g` is cubic in them, so its bound grows by three times that relative
//! change of the largest value `g`'s terms can take.
//!
//! **Poles.** Where a cell's net collapses a whole row or column to a point (a sphere's
//! pole), `S_s × S_t` vanishes along that edge and so does `g`, which would read as a curve
//! running along the edge. The collapsed points are made one (they are within the control
//! data's rounding of one) and `g` is divided by `t` or `1 - t` (`s`, `1 - s`) exactly in
//! Bernstein form: the quotient has the same zeros inside the cell and the edge is no
//! longer a zero.
//!
//! **Edges seen end on.** Where a cell's edge row is a straight line along the sight (within
//! the control data's rounding: a loft's straight side viewed along itself), its tangent is
//! along the sight, the normal is square to it all along the edge, and `g` vanishes there:
//! the silhouette runs along the edge, but its image is one point. Read as a curve, the
//! edge's rounding over the quotient off it is a strip that widens without bound toward a
//! point where the quotient changes sign (another silhouette leaving the edge), past the
//! accuracy over a zone far wider than a node square (PF2116). It is divided out as a pole's
//! edge is, and the quotient's zeros are the silhouette leaving the edge.
//!
//! **Subdivision.** The trace is `scx-ssi`'s zero-set trace ([`trace_zeros_on_rim`], the core of its
//! field path). Each cell's square is classified:
//!
//! - every coefficient of `g` past its bound and of one sign: no silhouette there (the
//!   normal cone misses the plane normal to the sight), dropped;
//! - every coefficient within its bound: the square is seen edge-on, refused
//!   ([`Refusal::EdgeOn`]), unless the whole surface was first proved an extrusion along the
//!   sight (below);
//! - an edge of the square on the face's parameter rim within the bound: the silhouette may
//!   run along the rim. Where the field is strictly monotone along the edge, or crosses it
//!   only at simple zeros more than the accuracy apart, the silhouette crosses the rim and
//!   the square goes on. Where the quotient off the edge is strictly signed and bounds every
//!   zero of the square within an eighth of the accuracy of the edge (research 73 §34, as
//!   the field path), the square is a rim span; otherwise it is refused
//!   ([`Refusal::AlongEdge`]);
//! - `g_t` (or `g_s`) of one sign: at most one root on each column (row), a graph square;
//! - otherwise split in four, down to a square smaller than a sixty-fourth of the accuracy,
//!   where it is refused ([`Refusal::Unresolved`]).
//!
//! **Assembly.** Each graph square's edges are cut at every graph square's corners, each
//! edge segment's crossings are its 1D restriction's certified roots (shared by the squares
//! on both sides), and a square whose crossings do not make a graph is split again. A graph
//! square's arcs pair its crossings in order along the graph's parameter.
//!
//! **Certificate.** On each arc, vertices are placed on the columns at equal steps of the
//! graph's parameter, each column's root found by bisection. A vertex's distance from the
//! silhouette is `(|g| + rounding) / min |g_t|` in the column's parameter, times the
//! column's length and the bound of `|S_t|`; the chord's sag is `k h² / 8`, where `k` bounds
//! the curve's second derivative from the bounds of `g`'s second partials and of the
//! surface's. The step makes the sag at most half the accuracy. A curve is the union of the
//! arcs, linked through their crossings within a cell and by place across cells; its
//! `deviation` is the largest vertex distance plus the sag, both ways (the silhouette
//! between two vertices is a graph over the chord). Where the face is only C0 across a
//! knot line (a crease, as a thread flank's arcs joined with a small turn), the two sides'
//! crossings of that line may lie apart, the normal turning through the plane normal to the
//! sight across the crease between them: that stretch of the line is a fold, part of the
//! silhouette, and the curve runs along it (PF1935, `scx-ssi`'s `zeros::crease`).
//!
//! **Extrusions along the sight.** Before any square, the net is checked for an extrusion
//! along `d` (PF1928): every ruling of a degree direction (the control points of a fixed
//! index of the other) parallel to `d`, its weights equal. Such a surface is seen edge-on
//! everywhere (`n · d ≡ 0`), its image is a curve, and every point of that image is the image
//! of a boundary point of the face, so it has no silhouette beyond its own edges
//! ([`along_sight`]); as the analytic path's cylinder seen along its axis, none is returned.
//!
//! **Rim runs.** A rim span's zeros lie within an eighth of the accuracy of the rim
//! isocurve. On a face, that is no silhouette of its own only where the rim is the face's
//! drawn edge: the span must be covered by pcurves of edges the face uses once, drawn (not a
//! seam, not between two faces of one surface), each lying on the rim's isocurve. The
//! silhouette there is then the edge, within the span's strip, and is drawn as the edge. A
//! span not so covered (the face's region leaves its box's rim there, or the edge is not
//! drawn) is refused ([`Refusal::AlongEdge`]); over a bare surface
//! ([`trace_silhouettes`]) every span is.
//!
//! **Completeness.** Every square is dropped by its sign or traced, so no piece of the
//! silhouette is missed, however small; there is no sampling grid.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_algo::bernstein::{Bernstein2, Bounded, Poly3};
use scx_brep::{EdgeId, UvSide};
use scx_curve::{Curve2, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::invert::Inversion;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_ssi::general::{Interrupted, StallWhy, ZeroChain, ZeroRim, trace_zeros_on_rim};
use scx_surface::{Definition, Surface, net_revolution};

use crate::error::HlrError;
use crate::silhouette::{
    EdgeMeet, Exactness, OnFace, Run, Silhouette, SilhouetteCurve, Undecided, Why,
};
use crate::tolerance::{ROUNDING, Tolerances};
use crate::view::{View, place_point};

// ---------------------------------------------------------------------------------------
// The public face of the trace.

/// One traced silhouette curve: a polyline on the surface, certified within `deviation` of
/// the surface's silhouette both ways, with its image in the surface's uv.
///
/// The parameter is the chord length along the 3D polyline, from 0; the uv curve shares the
/// knots, so both give the same point's place at one parameter.
#[derive(Debug, Clone, PartialEq)]
pub struct TracedSilhouette {
    curve: Arc<NurbsCurve<3>>,
    uv: Arc<NurbsCurve<2>>,
    closed: bool,
    deviation: Length,
    range: Extent1d,
}

impl TracedSilhouette {
    /// The polyline in space, of degree 1.
    #[must_use]
    pub fn curve(&self) -> &Arc<NurbsCurve<3>> {
        &self.curve
    }

    /// The polyline in the surface's uv, over the same knots.
    #[must_use]
    pub fn uv(&self) -> &Arc<NurbsCurve<2>> {
        &self.uv
    }

    /// Whether the curve is a loop (its last point is its first).
    #[must_use]
    pub const fn closed(&self) -> bool {
        self.closed
    }

    /// How far any point of the curve may stand from the silhouette, and any point of the
    /// silhouette from the curve.
    #[must_use]
    pub const fn deviation(&self) -> Length {
        self.deviation
    }

    /// The parameter range, `[0, length]`.
    #[must_use]
    pub const fn range(&self) -> Extent1d {
        self.range
    }

    /// The curve's length: its parameter's end.
    #[must_use]
    pub fn length(&self) -> f64 {
        self.range().max()
    }

    /// The point at `t`, clamped to the range.
    #[must_use]
    pub fn point(&self, t: f64) -> Point3 {
        let [x, y, z] = lerp_at(self.curve.knots(), self.curve.points(), t);
        Point3::new(x, y, z)
    }

    /// The uv at `t`, clamped to the range.
    #[must_use]
    pub fn uv_at(&self, t: f64) -> Point2 {
        let [x, y] = lerp_at(self.uv.knots(), self.uv.points(), t);
        Point2::new(x, y)
    }

    /// The nearest parameter to `p` and its distance.
    pub(crate) fn locate(&self, p: Point3) -> (f64, f64) {
        let knots = self.curve.knots();
        let pts = self.curve.points();
        let mut best = (0.0, f64::INFINITY);
        for (k, w) in pts.windows(2).enumerate() {
            let (Some(a), Some(b), Some(&ta), Some(&tb)) =
                (w.first(), w.last(), knots.get(k + 1), knots.get(k + 2))
            else {
                continue;
            };
            let (a, b) = (to_point(*a), to_point(*b));
            let ab = b - a;
            let l2 = ab.length_squared();
            let lam = if l2 > 0.0 {
                ((p - a).dot(ab) / l2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let q = a + ab * lam;
            let d = p.distance(q);
            if d < best.1 {
                best = (ta + (tb - ta) * lam, d);
            }
        }
        best
    }

    /// The same curve on the body placed by `frame`.
    pub(crate) fn placed(&self, frame: &Frame) -> Option<Self> {
        let pts: Vec<[f64; 3]> = self
            .curve
            .points()
            .iter()
            .map(|&p| {
                let q = place_point(frame, to_point(p));
                [q.x, q.y, q.z]
            })
            .collect();
        let kv = KnotVector::new(1, self.curve.knots().to_vec()).ok()?;
        let curve = NurbsCurve::new(kv, pts, None).ok()?;
        Some(Self {
            curve: Arc::new(curve),
            ..self.clone()
        })
    }
}

/// Why a surface's silhouette is not traced, and where.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Refused {
    /// The reason.
    pub why: Refusal,
    /// A point of the surface where it arose.
    pub at: Point3,
}

/// Why a surface's silhouette is not traced.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Refusal {
    /// A part of the surface is seen edge-on: its normal is normal to the sight over a whole
    /// region (a plane or a cylinder along the sight), which is all silhouette.
    EdgeOn,
    /// The silhouette may run along the rim of the traced parameters, where its pieces
    /// cannot be told from the rim.
    AlongEdge,
    /// The silhouette is not resolved within the accuracy: a singular point (a crossing or
    /// a cusp of the silhouette in uv) or two branches closer than the accuracy.
    Unresolved,
    /// The surface has no Bézier form over a cell (a weight not positive, a value not
    /// finite).
    NoForm,
}

/// The silhouette of `surface` over `over` (inside its domain) under the sight `sight`:
/// each curve certified within the accuracy (its deviation is at most `accuracy`, with
/// rounding), every piece of the silhouette in `over` found. A curve ending on the rim of
/// `over` is open there; one inside is closed.
///
/// Charges one unit of the budget per square classified.
///
/// # Errors
///
/// [`HlrError::Exhausted`] and [`HlrError::Stopped`]. A surface whose silhouette is not
/// resolved is `Ok(Err(_))`.
pub fn trace_silhouettes(
    surface: &Surface,
    over: &Extent2d,
    sight: UnitVec3,
    accuracy: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<Vec<TracedSilhouette>, Refused>, HlrError> {
    Ok(
        trace_on_rim(surface, over, sight, accuracy, budget, stop)?.and_then(|t| {
            match t.rims.first() {
                // Over a bare surface no edge draws the rim.
                Some(r) => Err(Refused {
                    why: Refusal::AlongEdge,
                    at: surface.point(rim_mid(over, r)),
                }),
                None => Ok(t.curves),
            }
        }),
    )
}

/// A trace whose silhouette may run along the rim of the traced parameters: the curves, and
/// the spans of the rim along which the silhouette runs ([`trace_zeros_on_rim`]), each of
/// whose zeros lies within an eighth of the accuracy (in space) of the rim isocurve of the
/// extent asked for (or within a sixty-fourth more, where a rim strip thinner than that was
/// left out and the trace's rim is the knot inside it).
pub(crate) struct OnRim {
    pub(crate) curves: Vec<TracedSilhouette>,
    pub(crate) rims: Vec<ZeroRim>,
}

/// The middle of the rim span `r` on the side of `over`.
fn rim_mid(over: &Extent2d, r: &ZeroRim) -> Point2 {
    let fixed = r.side.fixed_on(over);
    let mid = 0.5 * (r.along.min() + r.along.max());
    if r.side.is_u() {
        Point2::new(fixed, mid)
    } else {
        Point2::new(mid, fixed)
    }
}

/// [`trace_silhouettes`] with the silhouette's runs along the rim answered as rim spans
/// ([`OnRim`]), which are the caller's to answer.
pub(crate) fn trace_on_rim(
    surface: &Surface,
    over: &Extent2d,
    sight: UnitVec3,
    accuracy: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<OnRim, Refused>, HlrError> {
    let refused = |why, at| Ok(Err(Refused { why, at }));
    let Ok(whole) = surface.to_nurbs(over) else {
        return refused(Refusal::NoForm, surface.point(over.mid()));
    };
    let floor = accuracy.length().mm() / 64.0;
    // An extrusion along the sight has no silhouette beyond its edges (module docs).
    if along_sight(&whole, *sight, floor) {
        return Ok(Ok(OnRim {
            curves: Vec::new(),
            rims: Vec::new(),
        }));
    }
    let mut us = breaks(&whole, ParamAxis::U, over.x_min(), over.x_max());
    let mut vs = breaks(&whole, ParamAxis::V, over.y_min(), over.y_max());
    // A rim strip thinner than the trace's floor (`over` ending a rounding past a knot) is
    // left out, and `over` ends at the knot: its field is below its rounding everywhere.
    thin_ends(surface, &mut us, &vs, ParamAxis::U, floor);
    thin_ends(surface, &mut vs, &us, ParamAxis::V, floor);
    let (Some(&u_lo), Some(&u_hi), Some(&v_lo), Some(&v_hi)) =
        (us.first(), us.last(), vs.first(), vs.last())
    else {
        return refused(Refusal::NoForm, surface.point(over.mid()));
    };
    let Some(over) = Extent2d::from_bounds(u_lo, v_lo, u_hi, v_hi) else {
        return refused(Refusal::NoForm, surface.point(over.mid()));
    };
    let over = &over;
    let d = *sight;
    let mut cells = Vec::new();
    for (&u0, &u1) in us.iter().zip(us.iter().skip(1)) {
        let strip = strip(surface, u0, u1);
        let cut = strip.as_ref().unwrap_or(surface);
        for (&v0, &v1) in vs.iter().zip(vs.iter().skip(1)) {
            let Some(uv) = Extent2d::from_bounds(u0, v0, u1, v1) else {
                continue;
            };
            let Some(g) = field(cut, &uv, d) else {
                return refused(Refusal::NoForm, surface.point(uv.mid()));
            };
            cells.push((uv, g));
        }
    }
    let traced = match trace_zeros_on_rim(surface, over, cells, accuracy.length(), budget, stop) {
        Ok(Ok(t)) => t,
        Ok(Err(stall)) => {
            let why = match stall.why {
                StallWhy::EdgeOn => Refusal::EdgeOn,
                StallWhy::AlongRim => Refusal::AlongEdge,
                StallWhy::NoBound => Refusal::NoForm,
                _ => Refusal::Unresolved,
            };
            return refused(why, surface.point(stall.at));
        }
        Err(Interrupted::Exhausted(e)) => return Err(HlrError::Exhausted(e)),
        Err(Interrupted::Stopped) => return Err(HlrError::Stopped),
    };
    Ok(Ok(OnRim {
        curves: traced
            .chains
            .into_iter()
            .filter_map(|chain| output(surface, chain))
            .collect(),
        rims: traced.rims,
    }))
}

/// Whether `n` is proved an extrusion along the sight `d` (unit) within `floor`: its rulings
/// along `u` or along `v` are parallel to `d` and their weights equal, so closely that every
/// point of the image of the surface over any region of its domain lies within `floor` of
/// the image of a boundary point of that region ([`sight_ruled`]). Such a face has no
/// silhouette apart from its edges' images; the pin's grid of `n · d` reads noise there.
fn along_sight(n: &NurbsSurface<3>, d: Vec3, floor: f64) -> bool {
    [ParamAxis::U, ParamAxis::V]
        .into_iter()
        .any(|axis| sight_ruled(n, d, axis).is_some_and(|e| 2.0 * e <= floor))
}

/// For rulings running along `axis` (the control points sharing the other index), a bound
/// `e` such that the image of `S(u, v)` under the projection `π(x) = x - (x · d) d` lies
/// within `e` of `γ(o) = Σ_k R_k(o) π(P_k0)`, the rational combination of the rulings' first
/// points over the other parameter `o` alone. `None` when a weight is not positive and
/// finite or a weight along a ruling is twice its first or more.
///
/// Write `P_km` for the `m`-th point of ruling `k` and `w_km = w_k0 (1 + δ_km)`, `|δ| <= δ`.
/// `π(S) = Σ R_km π(P_km)`, with `R_km` the rational basis; the part `Σ R_km π(P_km - P_k0)`
/// is at most `ε`, the largest `|π(P_km - P_k0)|`. The rest is `Σ_k (Σ_m R_km) π(P_k0)`, and
/// `Σ_m R_km` is within a factor `(1 ± δ) / (1 ∓ δ)` of `R_k(o)`, so it differs from `γ(o)`
/// by at most `2δ / (1 - δ)` times the largest `|π(P_k0) - π(P_00)|` (the differences sum
/// to zero). The control data's own rounding (`gamma(32 + 8 (p + q))` of their size, module
/// docs) and the projection's are added, for two points each at most `√3` times the largest
/// coordinate.
///
/// A region of the domain meets every line of fixed `o` across it at boundary points of
/// the region, which lie within `e` of the same `γ(o)`: so the region's image is within `2e`
/// of its boundary's image.
fn sight_ruled(n: &NurbsSurface<3>, d: Vec3, axis: ParamAxis) -> Option<f64> {
    let net = n.points();
    let (rows, cols) = (net.nrows(), net.ncols());
    // ruling `k`'s `m`-th point, as (row, column); rows run along `u`
    let (lines, len) = match axis {
        ParamAxis::U => (cols, rows),
        ParamAxis::V => (rows, cols),
    };
    let at = |k: usize, m: usize| match axis {
        ParamAxis::U => (m, k),
        ParamAxis::V => (k, m),
    };
    let point = |(i, j): (usize, usize)| -> Option<(Vec3, f64)> {
        let [x, y, z] = *net.get(i, j)?;
        let w = match n.weights() {
            Some(ws) => *ws.get(i, j)?,
            None => 1.0,
        };
        (w > 0.0 && w.is_finite()).then_some((Vec3::new(x, y, z), w))
    };
    let flat = |x: Vec3| x - d * x.dot(d);
    let (origin, _) = point(at(0, 0))?;
    let origin = flat(origin);
    let (mut rule, mut skew, mut spread, mut reach) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    for k in 0..lines {
        let (base, wb) = point(at(k, 0))?;
        spread = spread.max((flat(base) - origin).length());
        for m in 0..len {
            let (q, w) = point(at(k, m))?;
            rule = rule.max(flat(q - base).length());
            skew = skew.max((w / wb - 1.0).abs());
            reach = reach.max(q.x.abs().max(q.y.abs()).max(q.z.abs()));
        }
    }
    if skew >= 1.0 {
        return None;
    }
    let (p, q) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
    let e = up(rule + 2.0 * skew / (1.0 - skew) * spread + gamma(40 + 8 * (p + q)) * 4.0 * reach);
    e.is_finite().then_some(e)
}

/// A NURBS surface restricted to `[u0, u1]` in `u` over its whole `v` domain, to cut a
/// column of cells from. Restricting splits in `u` first, then in `v`, so a cell cut from
/// the strip is the cell cut from the surface bit for bit: the strip is the surface after
/// that cell's `u` splits, which are then no-ops at the strip's own ends. The `u` splits are
/// made once per column, not once per cell, on the whole net (74 §53f). `None` for another
/// kind of surface, whose cells are made from the surface itself, or where the strip fails
/// (each cell then fails or not as it would).
fn strip(s: &Surface, u0: f64, u1: f64) -> Option<Surface> {
    let Surface::Nurbs(n) = s else {
        return None;
    };
    let v = n.domain().y_interval();
    let over = Extent2d::from_bounds(u0, v.min(), u1, v.max())?;
    Some(Surface::Nurbs(Arc::new(s.to_nurbs(&over).ok()?)))
}

/// Drops the first and the last strip of the breaks `cuts` along `axis` (the other
/// direction's breaks `other` spanning it) where the surface over the strip lies within
/// `floor` of its outer iso-curve, keeping at least one strip.
///
/// Such a strip comes from a face's parameter box ending a rounding past a knot: its
/// Bézier cell is a few ulps wide, its partial across is below the net's rounding, and its
/// field `g` is within its bound everywhere, which the trace would read as a region seen
/// edge-on. The bound ([`thin_strip`]) holds at any degree with positive weights: where the
/// surface has degree 1 along the strip (a ruled strip, as a thread's flank) it is the
/// hull bound alone; otherwise (a lofted tube's quarter ending a rounding past its knot)
/// the weights across the strip add a skew term. Any silhouette in the strip then lies
/// within `floor` (the trace's own floor, a sixty-fourth of the accuracy) of the surface's
/// iso-curve at the rim of the face's box.
fn thin_ends(s: &Surface, cuts: &mut Vec<f64>, other: &[f64], axis: ParamAxis, floor: f64) {
    let (Some(&o0), Some(&o1)) = (other.first(), other.last()) else {
        return;
    };
    for far in [false, true] {
        if cuts.len() < 3 {
            return;
        }
        let n = cuts.len();
        let pair = if far {
            cuts.get(n - 2).zip(cuts.get(n - 1))
        } else {
            cuts.first().zip(cuts.get(1))
        };
        let Some((&a, &b)) = pair else {
            return;
        };
        let over = match axis {
            ParamAxis::U => Extent2d::from_bounds(a, o0, b, o1),
            ParamAxis::V => Extent2d::from_bounds(o0, a, o1, b),
        };
        let Some(over) = over else {
            continue;
        };
        if thin_strip(s, &over, axis, far).is_some_and(|w| w <= floor) {
            if far {
                cuts.pop();
            } else {
                cuts.remove(0);
            }
        }
    }
}

/// How far the surface over `over`, a strip across `axis`, lies at most from its rim
/// iso-curve (the far one when `far`). `None` unless every weight is positive and finite.
///
/// Write `P_im` for the control points, `i` along the strip and `m` across it, `r_i` the rim
/// point of row `i`, `w_im` the weights. At a fixed parameter `t` across, the surface is the
/// rational curve along the strip with points `C_i(t)` and weights `W_i(t) = Σ_m B_m(t) w_im`,
/// where `C_i(t)` is a convex combination of row `i`'s points, so within `wide` (the largest
/// `|P_im - r_i|`) of `r_i`. A point `S = Σ λ_i C_i` is then within `wide` of `Σ λ_i r_i`.
///
/// - Of degree 1 along the strip, `Σ λ_i r_i` lies on the rim polygon's segment, which is the
///   rim curve itself: the bound is `wide`.
/// - Of another degree, the rim curve at the same parameter is `Σ μ_i r_i`, `μ` the rim
///   weights' basis. With `δ` the largest `|w_im / w_i,rim - 1|` (below 1), each
///   `λ_i / μ_i` is within `(1 ± δ) / (1 ∓ δ)`, and since `Σ (λ_i - μ_i) = 0`, the two
///   differ by at most `2δ / (1 - δ)` times `spread`, the largest `|r_i - r_0|` (as
///   [`sight_ruled`]'s skew term). The control data's rounding is added as there.
fn thin_strip(s: &Surface, over: &Extent2d, axis: ParamAxis, far: bool) -> Option<f64> {
    let n = s.to_nurbs(over).ok()?;
    let along = match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    };
    let weights = n.weights();
    if weights.is_some_and(|w| w.points().iter().any(|&x| !(x > 0.0 && x.is_finite()))) {
        return None;
    }
    let net = n.points();
    let (rows, cols) = (net.nrows(), net.ncols());
    // `(i, m)`: the `m`-th point across the strip of row `i` along it, as (row, column) of
    // the net, whose rows run along `u`
    let (lines, len) = match axis {
        ParamAxis::U => (cols, rows),
        ParamAxis::V => (rows, cols),
    };
    let rim = if far { len.checked_sub(1)? } else { 0 };
    let at = |i: usize, m: usize| match axis {
        ParamAxis::U => (m, i),
        ParamAxis::V => (i, m),
    };
    let point = |ij: (usize, usize)| net.get(ij.0, ij.1).copied();
    let weight = |ij: (usize, usize)| match weights {
        Some(w) => w.get(ij.0, ij.1).copied(),
        None => Some(1.0),
    };
    let r0 = point(at(0, rim))?;
    let (mut wide, mut skew, mut spread, mut reach) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    for i in 0..lines {
        let r = point(at(i, rim))?;
        let wr = weight(at(i, rim))?;
        spread = spread.max(dist(r, r0));
        for m in 0..len {
            let q = point(at(i, m))?;
            wide = wide.max(dist(q, r));
            skew = skew.max((weight(at(i, m))? / wr - 1.0).abs());
            reach = reach.max(q[0].abs().max(q[1].abs()).max(q[2].abs()));
        }
    }
    let wide = if n.degree(along) == 1 {
        wide
    } else {
        if skew >= 1.0 {
            return None;
        }
        let (p, q) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
        up(wide + 2.0 * skew / (1.0 - skew) * spread + gamma(40 + 8 * (p + q)) * 4.0 * reach)
    };
    wide.is_finite().then_some(wide)
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    let [x, y, z] = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    (x * x + y * y + z * z).sqrt()
}

/// The distinct knots of `n` along `axis` strictly inside `[lo, hi]`, with the ends.
fn breaks(n: &NurbsSurface<3>, axis: ParamAxis, lo: f64, hi: f64) -> Vec<f64> {
    let mut out = vec![lo];
    for (k, _) in n.knot_vector(axis).breakpoints() {
        if k > lo && k < hi && out.last().is_some_and(|&l| k > l) {
            out.push(k);
        }
    }
    out.push(hi);
    out
}

fn to_point(p: [f64; 3]) -> Point3 {
    let [x, y, z] = p;
    Point3::new(x, y, z)
}

/// The point at `t` of the degree-1 curve of `knots` (`[t0, t0, t1, .., tn, tn]`) and
/// `pts`, clamped.
fn lerp_at<const D: usize>(knots: &[f64], pts: &[[f64; D]], t: f64) -> [f64; D] {
    let inner = knots.get(1..knots.len().saturating_sub(1)).unwrap_or(&[]);
    let (Some(&lo), Some(&hi)) = (inner.first(), inner.last()) else {
        return pts.first().copied().unwrap_or([0.0; D]);
    };
    let t = t.clamp(lo, hi);
    // The segment `k` from `inner[k]` to `inner[k + 1]`.
    let k = inner
        .partition_point(|&x| x <= t)
        .saturating_sub(1)
        .min(inner.len().saturating_sub(2));
    let (Some(&a), Some(&b), Some(pa), Some(pb)) =
        (inner.get(k), inner.get(k + 1), pts.get(k), pts.get(k + 1))
    else {
        return pts.first().copied().unwrap_or([0.0; D]);
    };
    let lam = if b > a { (t - a) / (b - a) } else { 0.0 };
    let mut out = [0.0; D];
    for (o, (x, y)) in out.iter_mut().zip(pa.iter().zip(pb)) {
        *o = lerp(*x, *y, lam);
    }
    out
}

// ---------------------------------------------------------------------------------------
// The field of one cell.

/// `x` raised past the rounding of the few operations that computed it from nonnegative
/// terms, and past underflow (as `scx-ssi`'s nets).
fn up(x: f64) -> f64 {
    x * (1.0 + gamma(16)) + f64::MIN_POSITIVE
}

/// The field `g = M · d` of `s` over the cell `uv` (module docs), with every collapsed edge
/// divided out; `None` when the cell has no single-patch form with positive weights.
fn field(s: &Surface, uv: &Extent2d, d: Vec3) -> Option<Bounded> {
    let n = s.to_nurbs(uv).ok()?;
    if n.domain() != *uv {
        return None;
    }
    let (p, q) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
    if p == 0 || q == 0 || !single_span(n.knots(ParamAxis::U), p) {
        return None;
    }
    if !single_span(n.knots(ParamAxis::V), q) {
        return None;
    }
    let net = n.points();
    if net.nrows() != p + 1 || net.ncols() != q + 1 {
        return None;
    }
    let mut pts: Vec<[f64; 3]> = net.points().to_vec();
    let ws: Vec<f64> = n
        .weights()
        .map_or_else(|| vec![1.0; pts.len()], |w| w.points().to_vec());
    if ws.len() != pts.len() || ws.iter().any(|&w| w.is_nan() || w <= 0.0 || !w.is_finite()) {
        return None;
    }
    let reach = pts.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
    if !reach.is_finite() {
        return None;
    }
    let eps = gamma(32 + 8 * (p + q));
    // The collapsed edges: `[s = 0, s = 1, t = 0, t = 1]`.
    let collapsed = snap_collapsed(&mut pts, p, q, up(eps * reach));
    let end_on = seen_end_on(&pts, p, q, d, up(eps * reach), collapsed);
    let rational = ws.iter().any(|&w| w != 1.0);
    let coord = |k: usize| -> Option<Bounded> {
        let c: Vec<f64> = pts
            .iter()
            .zip(&ws)
            .map(|(x, &w)| x.get(k).map(|v| v * w))
            .collect::<Option<_>>()?;
        Some(Bounded::exact(Bernstein2::new(p, q, c).ok()?))
    };
    let h = Poly3::new(coord(0)?, coord(1)?, coord(2)?);
    let h_max = [&h.x, &h.y, &h.z]
        .iter()
        .fold(0.0_f64, |m, b| m.max(b.f.max_abs_coefficient()));
    let w_max = ws.iter().copied().fold(0.0_f64, f64::max);
    let (hs, ht) = (h.deriv_u(), h.deriv_v());
    let dot = |m: &Poly3<Bounded>| -> Option<Bounded> {
        m.x.scale(d.x)
            .add_scaled(&m.y, d.y)
            .ok()?
            .add_scaled(&m.z, d.z)
            .ok()
    };
    let pq = (p * q) as f64;
    let (mut g, shift) = if rational {
        let w = Bounded::exact(Bernstein2::new(p, q, ws.clone()).ok()?);
        let (w_s, w_t) = (w.deriv_u(), w.deriv_v());
        let a = dot(&hs.cross(&ht).ok()?.mul_each(&w).ok()?)?;
        let b = dot(&h.cross(&hs).ok()?.mul_each(&w_t).ok()?)?;
        let c = dot(&ht.cross(&h).ok()?.mul_each(&w_s).ok()?)?;
        // Each component of `M` is at most `24 p q max W max|H|²` (each derivative's
        // coefficient at most twice the degree times the largest), `g` at most `sqrt 3`
        // times that, and cubic in the control data.
        let size = 24.0 * 3.0_f64.sqrt() * pq * w_max * h_max * h_max;
        (a.add(&b).ok()?.add(&c).ok()?, up(3.1 * eps * size))
    } else {
        let size = 8.0 * 3.0_f64.sqrt() * pq * h_max * h_max;
        (dot(&hs.cross(&ht).ok()?)?, up(2.1 * eps * size))
    };
    g.err = up(g.err + shift);
    let mut divided = collapsed;
    for (a, b) in divided.iter_mut().zip(end_on) {
        *a |= b;
    }
    let [s0, s1, t0, t1] = divided;
    if t0 {
        g = divide(&g, false, false)?;
    }
    if t1 {
        g = divide(&g, false, true)?;
    }
    if s0 {
        g = divide(&g, true, false)?;
    }
    if s1 {
        g = divide(&g, true, true)?;
    }
    g.is_finite().then_some(g)
}

/// The indices of the `(p + 1) x (q + 1)` net's edge rows, `[s = 0, s = 1, t = 0, t = 1]`.
fn edge_rows(p: usize, q: usize) -> [Vec<usize>; 4] {
    let cols = q + 1;
    [
        (0..=q).collect(),
        (0..=q).map(|j| p * cols + j).collect(),
        (0..=p).map(|i| i * cols).collect(),
        (0..=p).map(|i| i * cols + q).collect(),
    ]
}

/// Which edges of the net `pts` (not `collapsed`) are proved a straight line along the
/// sight `d` within `near`, the control data's rounding (as [`snap_collapsed`] reads a
/// pole): every control point of the edge within `near` of the line through its first
/// along `d`, the distance enclosed in interval arithmetic (outward rounded, `d` taken as
/// given, not assumed unit), so an edge is taken only where its upper bound is within
/// `near`. Such an edge is seen end on: its tangent is along `d` all the way, so the
/// normal is square to `d` there and `g` vanishes on it for the surface whose edge is that
/// line exactly (within the control data's rounding of this one, as a pole's points are of
/// one point). That zero is no silhouette to draw (the edge's image is a point), and it is
/// divided out as a pole's is (PF2116: 16806's loft side seen along its straight rim, where
/// `g = s h` and the quotient's rounding over `h` was a strip past the bar over a zone
/// around the junction where `h` changes sign far wider than a node square). An edge not
/// proved end on keeps the undivided field.
fn seen_end_on(
    pts: &[[f64; 3]],
    p: usize,
    q: usize,
    d: Vec3,
    near: f64,
    collapsed: [bool; 4],
) -> [bool; 4] {
    let dd = [d.x, d.y, d.z].map(Ivl::from);
    let dot = |a: &[Ivl; 3], b: &[Ivl; 3]| {
        a.iter()
            .zip(b)
            .fold(Ivl::from(0.0), |acc, (&x, &y)| acc + x * y)
    };
    let d2 = dot(&dd, &dd);
    let bar = (Ivl::from(near) * Ivl::from(near)).lo;
    let mut out = [false; 4];
    for ((flag, idx), done) in out.iter_mut().zip(&edge_rows(p, q)).zip(collapsed) {
        let Some(first) = idx.first().and_then(|&k| pts.get(k)).copied() else {
            continue;
        };
        if done {
            continue;
        }
        *flag = idx.iter().all(|&k| {
            pts.get(k).is_some_and(|x| {
                let v = [0, 1, 2].map(|c| {
                    Ivl::from(x.get(c).copied().unwrap_or(f64::NAN))
                        - Ivl::from(first.get(c).copied().unwrap_or(f64::NAN))
                });
                let a = dot(&v, &dd) / d2;
                let off = [0, 1, 2].map(|c| {
                    v.get(c).copied().unwrap_or_else(Ivl::whole)
                        - a * dd.get(c).copied().unwrap_or_else(Ivl::whole)
                });
                let gap2 = dot(&off, &off);
                gap2.is_finite() && gap2.hi <= bar
            })
        });
    }
    out
}

/// Which edges of the `(p + 1) x (q + 1)` net `pts` are collapsed to a point within `near`
/// (`[s = 0, s = 1, t = 0, t = 1]`), each made one point.
fn snap_collapsed(pts: &mut [[f64; 3]], p: usize, q: usize, near: f64) -> [bool; 4] {
    let mut out = [false; 4];
    for (flag, idx) in out.iter_mut().zip(&edge_rows(p, q)) {
        let Some(first) = idx.first().and_then(|&k| pts.get(k)).copied() else {
            continue;
        };
        let one = idx.iter().all(|&k| {
            pts.get(k)
                .is_some_and(|x| x.iter().zip(&first).all(|(a, b)| (a - b).abs() <= near))
        });
        if one {
            *flag = true;
            for &k in idx {
                if let Some(x) = pts.get_mut(k) {
                    *x = first;
                }
            }
        }
    }
    out
}

/// `g` divided by `s` or `1 - s` (`along_s`) or `t` or `1 - t`, `far` for the `1 -`
/// factor: `g`'s coefficients on that edge are zero in exact arithmetic (the edge is
/// collapsed), and `c t = sum c_j B_j` gives `c'_(j-1) = c_j n / j` (for `1 - t`,
/// `c'_j = c_j n / (n - j)`): each coefficient times at most `n`, two roundings. `None` when
/// the degree is zero or an edge coefficient is past its bound (the edge is no zero).
fn divide(g: &Bounded, along_s: bool, far: bool) -> Option<Bounded> {
    let src = if along_s { g.transpose_uv() } else { g.clone() };
    let (du, dv) = src.f.degrees();
    if dv == 0 {
        return None;
    }
    let c = src.f.coefficients();
    let n = dv as f64;
    let mut out = Vec::with_capacity((du + 1) * dv);
    for i in 0..=du {
        let edge = *c.get(i * (dv + 1) + if far { dv } else { 0 })?;
        if edge.abs() > src.err {
            return None;
        }
        for j in 0..dv {
            let (k, m) = if far {
                (j, n - j as f64)
            } else {
                (j + 1, (j + 1) as f64)
            };
            out.push(*c.get(i * (dv + 1) + k)? * n / m);
        }
    }
    let f = Bernstein2::new(du, dv - 1, out).ok()?;
    let err = up(n * src.err + gamma(2) * f.max_abs_coefficient());
    let q = Bounded { f, err };
    Some(if along_s { q.transpose_uv() } else { q })
}

/// A knot vector of one span over its domain.
fn single_span(knots: &[f64], p: usize) -> bool {
    let (lo, hi) = knots.split_at(knots.len().min(p + 1));
    knots.len() == 2 * (p + 1)
        && lo.windows(2).all(|w| w.first() == w.last())
        && hi.windows(2).all(|w| w.first() == w.last())
}

// ---------------------------------------------------------------------------------------
// Small Bernstein tools.

/// How far a NURBS net may stand from the exact revolution of its meridian for its
/// silhouette square to the axis to be the turned meridian, exactly (mm): the pin's chart of
/// a free-form patch as a revolution (`revolution(1e-9)`, solidcore-hlr `hlr.rs`).
const REVOLUTION_EXACT: f64 = 1e-9;

/// A face's surface read as a revolution ([`Run::turned`]).
struct Turning {
    /// A point of the axis.
    centre: Point3,
    /// The axis, unit.
    axis: Vec3,
    /// The meridian, in the surface's parameter that does not turn.
    meridian: NurbsCurve<3>,
    /// Whether `u` turns (else `v`).
    turn_u: bool,
}

/// `surface` as a revolution of a NURBS meridian: a procedural revolution's generator, or a
/// net read as a revolution within [`REVOLUTION_EXACT`]; `None` otherwise.
fn revolution_of(surface: &Surface) -> Option<Turning> {
    match surface {
        Surface::Procedural(p) => match p.definition() {
            Definition::Revolution(r) => Some(Turning {
                centre: r.origin(),
                axis: r.axis().as_vec(),
                meridian: r.generator_nurbs()?,
                turn_u: true,
            }),
            _ => None,
        },
        Surface::Nurbs(n) => {
            let r = net_revolution(n)?;
            (r.gap <= REVOLUTION_EXACT).then(|| Turning {
                centre: r.centre,
                axis: r.axis,
                meridian: r.meridian,
                turn_u: r.turn == ParamAxis::U,
            })
        }
        _ => None,
    }
}

/// The unit radial direction of the half-plane of the axis (through `centre` along the unit
/// `axis`) that holds `c`'s control points, the farthest one's; `None` where they leave it
/// (off it across, or behind the axis, by more than a rounding of their reach) or all lie
/// on the axis.
fn radial_of(c: &NurbsCurve<3>, centre: Point3, axis: Vec3) -> Option<Vec3> {
    let radial: Vec<Vec3> = c
        .points()
        .iter()
        .map(|&p| {
            let r = Point3::from_array(p) - centre;
            r - axis * r.dot(axis)
        })
        .collect();
    let far = radial
        .iter()
        .copied()
        .max_by(|p, q| p.length().total_cmp(&q.length()))?;
    let reach = far.length();
    let g = far.normalized()?.as_vec();
    let slack = 1e-12 * reach.max(1.0);
    radial
        .iter()
        .all(|r| r.dot(g) >= -slack && (*r - g * r.dot(g)).length() <= slack)
        .then_some(g)
}

/// `c` turned about the axis through `centre` along the unit `axis` by the angle whose
/// cosine and sine are `cos` and `sin`: its control points turned, its weights and knots
/// kept, so the same curve turned exactly.
fn turned_curve(
    c: &NurbsCurve<3>,
    centre: Point3,
    axis: Vec3,
    cos: f64,
    sin: f64,
) -> Option<NurbsCurve<3>> {
    let turn = |v: Vec3| v * cos + axis.cross(v) * sin + axis * (axis.dot(v) * (1.0 - cos));
    let pts: Vec<[f64; 3]> = c
        .points()
        .iter()
        .map(|&p| (centre + turn(Point3::from_array(p) - centre)).to_array())
        .collect();
    let kv = KnotVector::new(c.degree(), c.knots().to_vec()).ok()?;
    NurbsCurve::new(kv, pts, c.weights().map(<[f64]>::to_vec)).ok()
}

fn lerp(a: f64, b: f64, s: f64) -> f64 {
    if s == 0.0 {
        a
    } else if s == 1.0 {
        b
    } else {
        a + (b - a) * s
    }
}

// ---------------------------------------------------------------------------------------
// Output.

/// A chain as a curve: its points on the surface, zero-length chords dropped, the chord
/// length its parameter. `None` for a chain of no length.
fn output(s: &Surface, chain: ZeroChain) -> Option<TracedSilhouette> {
    let mut pts: Vec<Point3> = Vec::with_capacity(chain.verts.len() + 1);
    let mut uvs: Vec<Point2> = Vec::with_capacity(chain.verts.len() + 1);
    let mut err = 0.0_f64;
    let mut reach = 0.0_f64;
    let first = chain.verts.first().copied();
    let tail = chain.closed.then_some(first).flatten();
    for (uv, e) in chain.verts.into_iter().chain(tail) {
        let p = s.point(uv);
        err = err.max(e);
        reach = reach.max(p.x.abs()).max(p.y.abs()).max(p.z.abs());
        if pts.last().is_some_and(|&l| l == p) {
            continue;
        }
        pts.push(p);
        uvs.push(uv);
    }
    if pts.len() < 2 {
        return None;
    }
    let mut knots = Vec::with_capacity(pts.len() + 2);
    let mut t = 0.0;
    knots.push(0.0);
    knots.push(0.0);
    for w in pts.windows(2) {
        if let (Some(a), Some(b)) = (w.first(), w.last()) {
            t += a.distance(*b);
            knots.push(t);
        }
    }
    knots.push(t);
    let kv = KnotVector::new(1, knots).ok()?;
    let curve = NurbsCurve::new(
        kv.clone(),
        pts.iter().map(|p| [p.x, p.y, p.z]).collect(),
        None,
    )
    .ok()?;
    let uv = NurbsCurve::new(kv, uvs.iter().map(|p| [p.x, p.y]).collect(), None).ok()?;
    let deviation = up(err + chain.sag + gamma(64) * reach);
    let range = Extent1d::new(0.0, t)?;
    Some(TracedSilhouette {
        range,
        curve: Arc::new(curve),
        uv: Arc::new(uv),
        closed: chain.closed,
        deviation: Length::from_mm(deviation),
    })
}

// ---------------------------------------------------------------------------------------
// A freeform face.

impl Run<'_, '_> {
    /// A freeform face's silhouettes: traced over the face's uv box within its surface's
    /// domain, at the recognition accuracy, and trimmed to the face.
    pub(crate) fn freeform(
        &mut self,
        view: &View,
    ) -> Result<Result<Vec<Silhouette>, Why>, HlrError> {
        let face = self.face;
        let id = face.id();
        let (Some(uv), Some(fbox)) = (face.uv_box(), face.bounding_box()) else {
            return Ok(Err(Why::Unbounded));
        };
        let tol = Tolerances::of(&fbox, self.res).ok_or(HlrError::Defect {
            reason: "a resolution's approximation accuracy is not an accuracy",
        })?;
        if let Some(found) = self.turned(view, &uv, tol.near(None))? {
            return Ok(Ok(found));
        }
        let Surface::Nurbs(n) = face.surface() else {
            return Ok(Err(Why::Freeform));
        };
        let Some(over) = uv.intersect(n.domain()) else {
            return Ok(Err(Why::Freeform));
        };
        let traced = match trace_on_rim(
            face.surface(),
            &over,
            view.d(),
            tol.recognition(),
            self.budget,
            self.stop,
        )? {
            Ok(t) => t,
            Err(r) => return Ok(Err(Why::Refused(r.why))),
        };
        // A run along the rim is the face's own edge, drawn anyway, only where the rim is
        // proved to be that edge (module docs, rim runs).
        let floor = tol.recognition().length().mm() / 64.0;
        let mut along_omitted = Vec::new();
        for r in &traced.rims {
            match rim_is_drawn_edge(face, &over, r, floor, self.omitted) {
                Some(mut omitted) => along_omitted.append(&mut omitted),
                None => return Ok(Err(Why::Refused(Refusal::AlongEdge))),
            }
        }
        let traced = traced.curves;
        let bounds = boundary(face);
        let d = view.d().as_vec();
        let mut out = Vec::with_capacity(traced.len() + along_omitted.len());
        // A run along an edge the drawing leaves out is the face's own silhouette there, drawn
        // along the edge's line (the pin: an omitted edge covers no coincident line,
        // solidcore hlr `Prepared::omit_edges`), within a quarter of the accuracy of it (module
        // docs, rim runs).
        let deviation = Length::from_mm(tol.recognition().length().mm() / 4.0);
        for (line, on) in along_omitted {
            out.push(Silhouette {
                face: id,
                accuracy: Exactness::Traced { deviation },
                curve: SilhouetteCurve::Line(line),
                on_face: OnFace::Proved(vec![on]),
                meets: Vec::new(),
            });
        }
        for t in traced {
            let (on_face, meets) = self.trim_uv(t.uv(), t.range(), t.closed(), &bounds, d)?;
            if matches!(&on_face, OnFace::Proved(p) if p.is_empty()) {
                continue;
            }
            out.push(Silhouette {
                face: id,
                accuracy: Exactness::Traced {
                    deviation: t.deviation(),
                },
                curve: SilhouetteCurve::Traced(t),
                on_face,
                meets,
            });
        }
        Ok(Ok(out))
    }

    /// A face that is a revolution of a spline seen square to its axis: its silhouettes are
    /// its meridian turned into the two half-planes that face the view sideways, exactly
    /// (the meridian plane there holds the view direction, so the normal along the whole
    /// meridian is square to it). `None` for any other face or view, which is traced.
    ///
    /// The pin's square-to-axis arm of `rev_silhouette` (solidcore-hlr `hlr/surface.rs`),
    /// reached by its chart of a free-form patch that is a revolution (`hlr.rs`,
    /// `revolution(1e-9)`): square to the axis to a few ulps of the dot of two unit
    /// vectors, a net read as a revolution within 1e-9 mm ([`REVOLUTION_EXACT`]). Each
    /// turned meridian is trimmed to the face by its line of constant turn in uv, found by
    /// inverting its points; a meridian off the face (a part turn) has none there.
    fn turned(
        &mut self,
        view: &View,
        uv: &Extent2d,
        near: f64,
    ) -> Result<Option<Vec<Silhouette>>, HlrError> {
        let face = self.face;
        let Some(rev) = revolution_of(face.surface()) else {
            return Ok(None);
        };
        let d = view.d().as_vec();
        if d.dot(rev.axis).abs() > 4.0 * f64::EPSILON {
            return Ok(None);
        }
        let Some(g) = radial_of(&rev.meridian, rev.centre, rev.axis) else {
            return Ok(None);
        };
        // Both unit and square to each other: unit.
        let side = rev.axis.cross(d);
        let bounds = boundary(face);
        let mut out = Vec::with_capacity(2);
        for r in [side, -side] {
            let (c, s) = (g.dot(r), g.cross(r).dot(rev.axis));
            let Some(curve) = turned_curve(&rev.meridian, rev.centre, rev.axis, c, s) else {
                return Ok(None);
            };
            let range = curve.domain();
            let Some(line) = self.turn_line(&curve, rev.turn_u, uv, near)? else {
                continue;
            };
            let closed = match (curve.points().first(), curve.points().last()) {
                (Some(a), Some(b)) => a == b,
                _ => false,
            };
            let (on_face, meets) = self.trim_uv(&line, range, closed, &bounds, d)?;
            if matches!(&on_face, OnFace::Proved(p) if p.is_empty()) {
                continue;
            }
            out.push(Silhouette {
                face: face.id(),
                curve: SilhouetteCurve::Spline(Arc::new(curve)),
                accuracy: Exactness::Exact,
                on_face,
                meets,
            });
        }
        Ok(Some(out))
    }

    /// The line in uv a meridian `curve` of the face's revolution runs along: the turn's
    /// parameter fixed (`turn_u`: `u` turns), the other the curve's own. Read by inverting
    /// three of its points off the axis, which must agree with it there; `None` where one
    /// is off the face or they disagree (the surface's other parameter is not the curve's).
    fn turn_line(
        &mut self,
        curve: &NurbsCurve<3>,
        turn_u: bool,
        uv: &Extent2d,
        near: f64,
    ) -> Result<Option<NurbsCurve<2>>, HlrError> {
        let face = self.face;
        let id = face.id();
        let range = curve.domain();
        let (lo, hi) = (range.min(), range.max());
        let mut fixed: Option<f64> = None;
        for f in [0.25, 0.5, 0.75] {
            let t = lerp(lo, hi, f);
            let Ok(p) = curve.point(t, Approach::Above) else {
                return Ok(None);
            };
            self.budget.charge(1)?;
            let inv = face
                .surface()
                .invert(
                    Point3::from_array(p),
                    None,
                    Some(uv),
                    self.budget,
                    self.stop,
                )
                .map_err(|e| HlrError::surface(id, e))?;
            let Inversion::Inside(foot) = inv else {
                return Ok(None);
            };
            if foot.distance > near || foot.distance.is_nan() {
                return Ok(None);
            }
            let (turn, along) = if turn_u {
                (foot.at.x, foot.at.y)
            } else {
                (foot.at.y, foot.at.x)
            };
            // The curve's parameter is the surface's other one; the turn the same at each.
            let eps = 1e-9 * (1.0 + lo.abs().max(hi.abs()));
            if (along - t).abs() > eps || fixed.is_some_and(|w| (w - turn).abs() > eps) {
                return Ok(None);
            }
            fixed.get_or_insert(turn);
        }
        let Some(w) = fixed else {
            return Ok(None);
        };
        let ends = if turn_u {
            [[w, lo], [w, hi]]
        } else {
            [[lo, w], [hi, w]]
        };
        let Ok(kv) = KnotVector::new(1, vec![lo, lo, hi, hi]) else {
            return Ok(None);
        };
        Ok(NurbsCurve::new(kv, ends.to_vec(), None).ok())
    }

    /// The part on the face of the curve whose image in uv is the polyline `uv` (degree 1)
    /// over `range` (`closed`: a loop): the curve is cut where `uv` crosses the face's
    /// boundary (inclusive: an extra cut changes nothing), and the middle of each span is
    /// classified. A straight boundary piece is crossed segment against segment; a curved
    /// pcurve by [`Run::bend_crossings`]. With it, where the silhouette meets each crossed
    /// edge, refined along the edge itself ([`Run::edge_meet`]), so the drawing's cut on the
    /// edge does not rest on the traced curve's deviation.
    fn trim_uv(
        &mut self,
        uv: &NurbsCurve<2>,
        range: Extent1d,
        closed: bool,
        bounds: &Boundary<'_>,
        d: Vec3,
    ) -> Result<(OnFace, Vec<EdgeMeet>), HlrError> {
        let knots = uv.knots();
        let pts = uv.points();
        let mut chords = Vec::with_capacity(pts.len().saturating_sub(1));
        for (k, w) in pts.windows(2).enumerate() {
            if let (Some(&[ax, ay]), Some(&[bx, by]), Some(&ta), Some(&tb)) =
                (w.first(), w.last(), knots.get(k + 1), knots.get(k + 2))
            {
                chords.push(Chord {
                    a: Point2::new(ax, ay),
                    b: Point2::new(bx, by),
                    at: [ta, tb],
                });
            }
        }
        let mut splits = Vec::new();
        let mut meets = Vec::new();
        for ch in &chords {
            for seg in &bounds.segs {
                let [c, e] = seg.ends;
                for (lam, mu) in crossing(ch.a, ch.b, c, e) {
                    splits.push(lerp(ch.at[0], ch.at[1], lam));
                    let near = lerp(seg.at[0], seg.at[1], mu);
                    let half = 0.5 * (seg.at[1] - seg.at[0]).abs();
                    let at = self.edge_meet(seg.pcurve, seg.span, near, half, 4, d)?;
                    add_meet(&mut meets, seg.edge, at, seg.span);
                }
            }
        }
        for bend in &bounds.bends {
            let Some(found) = self.bend_crossings(bend, &chords)? else {
                return Ok((
                    OnFace::Undecided {
                        over: range,
                        why: Undecided::TrimCurve { edge: bend.edge },
                    },
                    meets,
                ));
            };
            for x in found {
                let Some(ch) = chords.get(x.chord) else {
                    continue;
                };
                splits.push(lerp(ch.at[0], ch.at[1], x.lam));
                // From a 128th of the chord's length along the pcurve, doubling up to about
                // eight chords: the traced crossing is within the trace's deviation of the
                // meet, far less than a chord, and a small first step keeps a second meet
                // nearby out of the bracket.
                let jet = bend.pcurve.jet::<1>(x.t, Approach::Above);
                let speed: f64 = jet.d[0].length();
                let len: f64 = (ch.b - ch.a).length();
                let half = if speed > 0.0 && len.is_finite() {
                    (len / speed / 128.0).min(bend.span.length())
                } else {
                    bend.span.length()
                };
                let at = self.edge_meet(bend.pcurve, bend.span, x.t, half, 11, d)?;
                add_meet(&mut meets, bend.edge, at, bend.span);
            }
        }
        let face = self.face;
        let mut keep = |x: f64| -> Result<Option<bool>, HlrError> {
            self.budget.charge(1)?;
            let [u, v] = lerp_at(uv.knots(), uv.points(), x);
            Ok(match face.contains_uv(Point2::new(u, v)) {
                Some(UvSide::Inside | UvSide::Near) => Some(true),
                Some(UvSide::Outside) => Some(false),
                None => None,
            })
        };
        let pieces = pieces(range, closed, splits, &mut keep)?;
        let on_face = match pieces {
            Some(p) => OnFace::Proved(p),
            None => OnFace::Undecided {
                over: range,
                why: Undecided::Classification,
            },
        };
        Ok((on_face, meets))
    }

    /// Every crossing of the traced chords with a curved pcurve, as (chord, fraction along
    /// it, pcurve parameter); `None` where the pcurve's enclosure is not finite, or where
    /// the halving does not settle within [`MAX_BEND_PARTS`] parts per chord (a stretch of
    /// pcurve lying along a chord).
    ///
    /// The pcurve's interval is halved, each part keeping the chords whose boxes meet its
    /// enclosure ([`Curve2::enclose_over`], rounded outward). Against a chord `a b` the
    /// pcurve crosses the chord's line where `f = (b - a) x (C - a)` changes sign; where the
    /// enclosure of `f' = (b - a) x C'` ([`Curve2::enclose_jet_over`]) excludes 0, `f` is
    /// monotone on the part and crosses at most once, found by halving on `f`'s sign and
    /// kept when inside the chord. A chord not settled so is carried into the halves. A part
    /// within rounding of a point cuts each chord it still holds at its middle: an extra cut
    /// changes nothing. No crossing is missed, as the enclosures hold the curve.
    fn bend_crossings(
        &mut self,
        bend: &Bend<'_>,
        chords: &[Chord],
    ) -> Result<Option<Vec<BendCrossing>>, HlrError> {
        let c = bend.pcurve;
        let scale = chords
            .iter()
            .flat_map(|h| [h.a.x, h.a.y, h.b.x, h.b.y])
            .fold(1.0_f64, |m, x| m.max(x.abs()));
        let pad = 1e-9 * scale;
        let (lo, hi) = (bend.span.min(), bend.span.max());
        let teps = ROUNDING * lo.abs().max(hi.abs()).max(1.0);
        let all: Vec<usize> = (0..chords.len()).collect();
        let limit = MAX_BEND_PARTS.saturating_mul(chords.len().max(1));
        let mut parts = 0_usize;
        let mut stack = vec![(lo, hi, all, 0_u32)];
        let mut out: Vec<BendCrossing> = Vec::new();
        while let Some((t0, t1, cand, depth)) = stack.pop() {
            parts += 1;
            if parts > limit {
                return Ok(None);
            }
            self.budget.charge(1)?;
            self.stop.check()?;
            let e = if t1 > t0 {
                c.enclose_over(t0, t1)
            } else {
                c.point_over(Ivl::from(t0))
            };
            if !(e.x.is_finite() && e.y.is_finite()) {
                return Ok(None);
            }
            let held: Vec<usize> = cand
                .into_iter()
                .filter(|&i| {
                    chords.get(i).is_some_and(|h| {
                        h.a.x.min(h.b.x) - pad <= e.x.hi
                            && e.x.lo <= h.a.x.max(h.b.x) + pad
                            && h.a.y.min(h.b.y) - pad <= e.y.hi
                            && e.y.lo <= h.a.y.max(h.b.y) + pad
                    })
                })
                .collect();
            if held.is_empty() {
                continue;
            }
            let point = (e.x.hi - e.x.lo).max(e.y.hi - e.y.lo) <= pad;
            if point || t1 - t0 <= teps || depth >= MAX_BEND_DEPTH {
                let tm = 0.5 * (t0 + t1);
                let q = c.point(tm);
                for i in held {
                    if let Some(h) = chords.get(i)
                        && let Some(lam) = along(h, q)
                    {
                        out.push(BendCrossing {
                            chord: i,
                            lam,
                            t: tm,
                        });
                    }
                }
                continue;
            }
            let jet = c.enclose_jet_over(t0, t1);
            let dc = jet.d[0];
            let mut open = Vec::new();
            for i in held {
                let Some(h) = chords.get(i) else {
                    continue;
                };
                let r = h.b - h.a;
                let (rx, ry) = (Ivl::from(r.x), Ivl::from(r.y));
                let fp = rx * dc.y - ry * dc.x;
                if !(fp.lo > 0.0 || fp.hi < 0.0) {
                    open.push(i);
                    continue;
                }
                let f = |t: f64| {
                    let q = c.point(t) - h.a;
                    r.x * q.y - r.y * q.x
                };
                let (f0, f1) = (f(t0), f(t1));
                if (f0 > 0.0 && f1 > 0.0) || (f0 < 0.0 && f1 < 0.0) {
                    continue;
                }
                let (mut a, mut b, mut fa) = (t0, t1, f0);
                let root = loop {
                    if fa == 0.0 {
                        break a;
                    }
                    let m = 0.5 * (a + b);
                    if m <= a || m >= b || b - a <= teps {
                        break m;
                    }
                    self.budget.charge(1)?;
                    let fm = f(m);
                    if fm == 0.0 {
                        break m;
                    }
                    if (fm < 0.0) == (fa < 0.0) {
                        (a, fa) = (m, fm);
                    } else {
                        b = m;
                    }
                };
                if let Some(lam) = along(h, c.point(root)) {
                    out.push(BendCrossing {
                        chord: i,
                        lam,
                        t: root,
                    });
                }
            }
            if !open.is_empty() {
                let m = 0.5 * (t0 + t1);
                stack.push((m, t1, open.clone(), depth + 1));
                stack.push((t0, m, open, depth + 1));
            }
        }
        Ok(Some(out))
    }

    /// The edge's parameter where the silhouette meets the edge whose pcurve is `pcurve`
    /// over `span`, near `near` (where the traced curve crosses it): a root of
    /// `g = (S_u x S_v) . d` along the pcurve, bracketed outward from `near` from `half`,
    /// doubling at most `doublings - 1` times, within `span`, and halved down to rounding. `None` where
    /// `g` does not change sign there (the traced curve only grazes the edge, or the
    /// crossing is a collinear overlap's end with the silhouette along the edge).
    fn edge_meet(
        &mut self,
        pcurve: &Curve2,
        span: Extent1d,
        near: f64,
        half: f64,
        doublings: u32,
        d: Vec3,
    ) -> Result<Option<f64>, HlrError> {
        let surface = self.face.surface();
        let (lo, hi) = (span.min(), span.max());
        let budget = &mut *self.budget;
        let mut g = |x: f64| -> Result<f64, HlrError> {
            budget.charge(1)?;
            let jet = surface.jet::<1>(pcurve.point(x), [Approach::Above; 2]);
            let (Some(su), Some(sv)) = (jet.get(1, 0), jet.get(0, 1)) else {
                return Ok(0.0);
            };
            Ok(su.cross(sv).dot(d))
        };
        let near = near.clamp(lo, hi);
        let g0 = g(near)?;
        if g0 == 0.0 {
            return Ok(Some(near));
        }
        let mut w = half;
        if w <= 0.0 || !w.is_finite() {
            return Ok(None);
        }
        let mut bracket = None;
        for _ in 0..doublings {
            let (a, b) = ((near - w).max(lo), (near + w).min(hi));
            let (ga, gb) = (g(a)?, g(b)?);
            if ga == 0.0 {
                return Ok(Some(a));
            }
            if gb == 0.0 {
                return Ok(Some(b));
            }
            if (ga < 0.0) != (g0 < 0.0) {
                bracket = Some((a, near, ga));
                break;
            }
            if (gb < 0.0) != (g0 < 0.0) {
                bracket = Some((near, b, g0));
                break;
            }
            if a <= lo && b >= hi {
                break;
            }
            w *= 2.0;
        }
        let Some((mut a, mut b, mut ga)) = bracket else {
            return Ok(None);
        };
        let eps = ROUNDING * lo.abs().max(hi.abs()).max(1.0);
        while b - a > eps {
            let m = 0.5 * (a + b);
            if m <= a || m >= b {
                break;
            }
            let gm = g(m)?;
            if gm == 0.0 {
                return Ok(Some(m));
            }
            if (gm < 0.0) == (ga < 0.0) {
                (a, ga) = (m, gm);
            } else {
                b = m;
            }
        }
        Ok(Some(0.5 * (a + b)))
    }
}

/// A straight piece of a face's boundary in uv: its ends, the edge it lies on, the edge's
/// parameters at its ends (a pcurve shares its edge's parameter), and the pcurve with its
/// interval.
struct Seg<'a> {
    ends: [Point2; 2],
    edge: EdgeId,
    at: [f64; 2],
    pcurve: &'a Curve2,
    span: Extent1d,
}

/// A curved pcurve of a face's boundary: neither a line nor of degree 1.
struct Bend<'a> {
    edge: EdgeId,
    pcurve: &'a Curve2,
    span: Extent1d,
}

/// A face's boundary in uv: its straight pieces and its curved pcurves.
struct Boundary<'a> {
    segs: Vec<Seg<'a>>,
    bends: Vec<Bend<'a>>,
}

/// One segment of a traced curve's uv polyline, with the curve's parameters at its ends.
struct Chord {
    a: Point2,
    b: Point2,
    at: [f64; 2],
}

/// Where a curved pcurve crosses a chord: the chord's index, the fraction along it, and
/// the pcurve's parameter.
struct BendCrossing {
    chord: usize,
    lam: f64,
    t: f64,
}

/// The deepest halving of a curved pcurve's interval in [`Run::bend_crossings`].
const MAX_BEND_DEPTH: u32 = 80;

/// The most parts [`Run::bend_crossings`] examines per traced chord before it gives the
/// pcurve up as undecided. A crossing settles in a few dozen parts; a pcurve lying along a
/// chord would halve down to rounding, about one part per 1e-9 of its length.
const MAX_BEND_PARTS: usize = 256;

/// The fraction along the chord of `q`'s foot, when within the chord (a little past its
/// ends included, as [`crossing`]).
fn along(h: &Chord, q: Point2) -> Option<f64> {
    let r = h.b - h.a;
    let rr = r.x * r.x + r.y * r.y;
    if rr == 0.0 || !rr.is_finite() {
        return None;
    }
    let lam = ((q - h.a).x * r.x + (q - h.a).y * r.y) / rr;
    (-1e-9..=1.0 + 1e-9)
        .contains(&lam)
        .then(|| lam.clamp(0.0, 1.0))
}

/// Records a meet unless one on the same edge is within rounding of it (a crossing at a
/// chord's or segment's shared end is found from both sides).
fn add_meet(meets: &mut Vec<EdgeMeet>, edge: EdgeId, at: Option<f64>, span: Extent1d) {
    let Some(t) = at else {
        return;
    };
    let eps = 1e3 * ROUNDING * span.min().abs().max(span.max().abs()).max(1.0);
    if !meets
        .iter()
        .any(|m| m.edge == edge && (m.t - t).abs() <= eps)
    {
        meets.push(EdgeMeet { edge, t });
    }
}

/// Whether the rim span `r` on the side of `over` (the face's uv box within its surface's
/// domain) is covered by drawn edges of `face` lying along that side, within `floor` (the
/// trace's floor, a sixty-fourth of the accuracy) in space: edges the face uses once,
/// drawn ([`crate::visibility::drawn_between`]), each pcurve running along the side's
/// isocurve (a line through its two ends, or a NURBS pcurve with positive weights, which
/// lies in its control points' hull), together reaching over the span.
///
/// The face's box is its pcurves' enclosure, rounded outward, so the side lies a few
/// roundings off the pcurve: the largest gap across, from the pcurve's points to the side,
/// times the bound of the surface's partial across ([`ZeroRim::speed`]), is how far the
/// side's isocurve lies from the edge in space, and must be within `floor`; so must each
/// stretch of the span no pcurve reaches (at its ends, the same rounding), times the partial
/// along. A pcurve covers at least the stretch between its two ends, as it runs along the
/// side continuously.
///
/// Then every zero in the span's squares lies within the span's strip (an eighth of the
/// accuracy) and three `floor`s (the gaps across and along, and a thin rim strip left out
/// of the trace) of the edge, within a quarter of the accuracy: the silhouette there is
/// drawn as the edge, so
/// it adds no curve. Otherwise (the face's region leaves its box's rim there, or the edge
/// is not drawn: a seam, or between two faces of one surface) it is refused as before:
/// `None`.
///
/// A covering edge the drawing leaves out (`omitted`) draws nothing, so the silhouette
/// along it is the face's own: each such straight edge is returned with the part of its
/// line the span covers (a line pcurve maps the span's ends onto the edge's interval; a
/// curved pcurve must lie wholly in the span, else `None`). A curved omitted edge is
/// refused as an undrawn one.
fn rim_is_drawn_edge(
    face: scx_brep::Face<'_>,
    over: &Extent2d,
    r: &ZeroRim,
    floor: f64,
    omitted: &dyn Fn(EdgeId) -> bool,
) -> Option<Vec<(Line, Extent1d)>> {
    use scx_num::interval::Ivl;
    let fixed = r.side.fixed_on(over);
    let u = r.side.is_u();
    let across = |p: Point2| if u { p.x } else { p.y };
    let along = |p: Point2| if u { p.y } else { p.x };
    let [su, sv] = r.speed;
    let (speed_across, speed_along) = if u { (su, sv) } else { (sv, su) };
    // Whether a parameter gap `g` is within `floor` in space at `speed`.
    let small = |g: f64, speed: f64| (Ivl::from(g.abs()) * Ivl::from(speed)).hi <= floor;
    let mut count: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for w in face.uses() {
        *count.entry(w.edge().id()).or_insert(0) += 1;
    }
    let mut covered: Vec<(f64, f64)> = Vec::new();
    let mut omitted_runs: Vec<(Line, Extent1d)> = Vec::new();
    for w in face.uses() {
        let edge = w.edge();
        if count.get(&edge.id()) != Some(&1) {
            continue;
        }
        let around: Vec<scx_brep::Face<'_>> = edge.uses().map(scx_brep::Use::face).collect();
        if !crate::visibility::drawn_between(&around) {
            continue;
        }
        let scx_brep::UseGeom::Pcurve { curve, interval } = w.geom() else {
            continue;
        };
        let near = |p: Point2| {
            small(
                (Ivl::from(across(p)) - Ivl::from(fixed)).mag(),
                speed_across,
            )
        };
        let lies = match curve {
            Curve2::Line(_) => [interval.min(), interval.max()]
                .into_iter()
                .all(|t| near(curve.point(t))),
            Curve2::Nurbs(n) => {
                n.weights()
                    .is_none_or(|ws| ws.iter().all(|&x| x > 0.0 && x.is_finite()))
                    && n.points().iter().all(|&[x, y]| near(Point2::new(x, y)))
            }
            _ => false,
        };
        if lies {
            let (a, b) = (
                along(curve.point(interval.min())),
                along(curve.point(interval.max())),
            );
            if omitted(edge.id()) {
                match omitted_run(edge, curve, *interval, (a, b), r.along) {
                    OmittedRun::On(line, on) => omitted_runs.push((line, on)),
                    OmittedRun::Off => {}
                    OmittedRun::Unread => return None,
                }
            }
            covered.push((a.min(b), a.max(b)));
        }
    }
    covered.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut reach = r.along.min();
    for (a, b) in covered {
        if a > reach && !small(a - reach, speed_along) {
            return None;
        }
        reach = reach.max(b);
    }
    (reach >= r.along.max() || small(r.along.max() - reach, speed_along)).then_some(omitted_runs)
}

/// What a rim span holds of an omitted edge ([`omitted_run`]).
enum OmittedRun {
    /// The part of the edge's line the span covers, over the edge's parameter.
    On(Line, Extent1d),
    /// The span misses the edge.
    Off,
    /// It cannot be told: a curved edge, or a curved pcurve the span does not hold whole.
    Unread,
}

/// The part of the omitted straight edge `edge` a rim span `span` (along the rim) covers,
/// its pcurve running from `ends.0` to `ends.1` along the rim over `interval`.
fn omitted_run(
    edge: scx_brep::Edge<'_>,
    pcurve: &Curve2,
    interval: Extent1d,
    ends: (f64, f64),
    span: Extent1d,
) -> OmittedRun {
    let scx_brep::EdgeShape::Curve {
        curve: scx_curve::Curve::Line(line),
        interval: whole,
    } = edge.shape()
    else {
        return OmittedRun::Unread;
    };
    let (a, b) = ends;
    let (t0, t1) = if matches!(pcurve, Curve2::Line(_)) && a != b {
        // along the rim linearly in the pcurve's parameter, which is the edge's
        let at = |x: f64| interval.min() + (x - a) / (b - a) * (interval.max() - interval.min());
        let (p, q) = (
            at(span.min().clamp(a.min(b), a.max(b))),
            at(span.max().clamp(a.min(b), a.max(b))),
        );
        (p.min(q), p.max(q))
    } else if span.min() <= a.min(b) && span.max() >= a.max(b) {
        (interval.min(), interval.max())
    } else {
        return OmittedRun::Unread;
    };
    let (t0, t1) = (t0.max(whole.min()), t1.min(whole.max()));
    match Extent1d::new(t0, t1) {
        Some(on) if t1 > t0 => OmittedRun::On(*line, on),
        _ => OmittedRun::Off,
    }
}

/// The face's boundary in uv: each pcurve of an edge it uses once, as segments when a line
/// or a degree-1 NURBS curve (its control polygon, which holds it), else as a curved
/// pcurve.
fn boundary(face: scx_brep::Face<'_>) -> Boundary<'_> {
    let mut count: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for u in face.uses() {
        *count.entry(u.edge().id()).or_insert(0) += 1;
    }
    let mut segs = Vec::new();
    let mut bends = Vec::new();
    for u in face.uses() {
        let edge = u.edge().id();
        if count.get(&edge) != Some(&1) {
            continue;
        }
        match u.geom() {
            scx_brep::UseGeom::Point(_) => {}
            scx_brep::UseGeom::Pcurve { curve, interval } => match curve {
                Curve2::Line(l) => segs.push(Seg {
                    ends: [l.point(interval.min()), l.point(interval.max())],
                    edge,
                    at: [interval.min(), interval.max()],
                    pcurve: curve,
                    span: *interval,
                }),
                Curve2::Nurbs(n) if n.knots().len() == n.points().len() + 2 => {
                    // Degree 1: the control point `k` is the curve's point at knot `k + 1`.
                    for (k, w) in n.points().windows(2).enumerate() {
                        if let (Some(&[ax, ay]), Some(&[bx, by]), Some(&ta), Some(&tb)) = (
                            w.first(),
                            w.last(),
                            n.knots().get(k + 1),
                            n.knots().get(k + 2),
                        ) {
                            segs.push(Seg {
                                ends: [Point2::new(ax, ay), Point2::new(bx, by)],
                                edge,
                                at: [ta, tb],
                                pcurve: curve,
                                span: *interval,
                            });
                        }
                    }
                }
                _ => bends.push(Bend {
                    edge,
                    pcurve: curve,
                    span: *interval,
                }),
            },
        }
    }
    Boundary { segs, bends }
}

/// Where the segment `a b` meets the segment `c d`, as fractions along `a b` and `c d`,
/// inclusive of the ends and a little past them; both ends of a collinear overlap.
fn crossing(a: Point2, b: Point2, c: Point2, d: Point2) -> Vec<(f64, f64)> {
    let r = b - a;
    let s = d - c;
    let den = r.x * s.y - r.y * s.x;
    let ac = c - a;
    let slack = 1e-9;
    let scale = (r.x.abs() + r.y.abs()) * (s.x.abs() + s.y.abs());
    if den.abs() <= ROUNDING * scale {
        // Parallel: a collinear overlap is cut at both ends of `a b`'s part.
        let off = ac.x * r.y - ac.y * r.x;
        let rr = r.x * r.x + r.y * r.y;
        if rr == 0.0 || off.abs() > slack * (rr.sqrt() * (s.x.abs() + s.y.abs()) + rr) {
            return Vec::new();
        }
        let at = |p: Point2| ((p - a).x * r.x + (p - a).y * r.y) / rr;
        let (u0, u1) = (at(c), at(d));
        let (lo, hi) = (u0.min(u1).max(0.0), u0.max(u1).min(1.0));
        // The fraction along `c d` of the point at `u` along `a b`.
        let back = |u: f64| {
            if u1 == u0 {
                0.0
            } else {
                ((u - u0) / (u1 - u0)).clamp(0.0, 1.0)
            }
        };
        return if lo <= hi {
            vec![(lo, back(lo)), (hi, back(hi))]
        } else {
            Vec::new()
        };
    }
    let lam = (ac.x * s.y - ac.y * s.x) / den;
    let mu = (ac.x * r.y - ac.y * r.x) / den;
    if (-slack..=1.0 + slack).contains(&lam) && (-slack..=1.0 + slack).contains(&mu) {
        vec![(lam.clamp(0.0, 1.0), mu.clamp(0.0, 1.0))]
    } else {
        Vec::new()
    }
}

/// The kept spans of a curve over `range` (closed: of period its length), cut at `splits`;
/// `None` when one cannot be classified.
fn pieces(
    range: Extent1d,
    closed: bool,
    splits: Vec<f64>,
    keep: &mut impl FnMut(f64) -> Result<Option<bool>, HlrError>,
) -> Result<Option<Vec<Extent1d>>, HlrError> {
    let (lo, hi) = (range.min(), range.max());
    let period = hi - lo;
    let eps = ROUNDING * lo.abs().max(hi.abs()).max(1.0);
    let span = |a: f64, b: f64| {
        Extent1d::new(a, b).ok_or(HlrError::Defect {
            reason: "a silhouette's span is not ordered and finite",
        })
    };
    let mut cuts: Vec<f64> = splits.into_iter().map(|s| s.clamp(lo, hi)).collect();
    cuts.sort_by(f64::total_cmp);
    cuts.dedup_by(|b, a| *b <= *a + eps);
    if closed {
        // The ends are one point: a cut at either is a cut at `lo`.
        if cuts.last().is_some_and(|&l| l >= hi - eps) {
            cuts.pop();
            if cuts.first().is_none_or(|&f| f > lo + eps) {
                cuts.insert(0, lo);
            }
        }
        let Some(&first) = cuts.first() else {
            return Ok(match keep(lo + 0.5 * period)? {
                None => None,
                Some(true) => Some(vec![range]),
                Some(false) => Some(Vec::new()),
            });
        };
        cuts.push(first + period);
    } else {
        cuts.retain(|&s| lo + eps < s && s < hi - eps);
        cuts.insert(0, lo);
        cuts.push(hi);
    }
    let wrap = |x: f64| if x > hi { x - period } else { x };
    let mut out: Vec<Extent1d> = Vec::new();
    for (&a, &b) in cuts.iter().zip(cuts.iter().skip(1)) {
        if b <= a {
            continue;
        }
        match keep(wrap(0.5 * (a + b)))? {
            None => return Ok(None),
            Some(false) => {}
            Some(true) => match out.last_mut() {
                Some(last) if last.max() == a => *last = span(last.min(), b)?,
                _ => out.push(span(a, b)?),
            },
        }
    }
    if closed {
        let first = cuts.first().copied().unwrap_or(lo);
        let end = first + period;
        if let [only] = out.as_slice()
            && only.min() == first
            && only.max() == end
        {
            return Ok(Some(vec![range]));
        }
        if out.len() > 1
            && out.first().is_some_and(|p| p.min() == first)
            && out.last().is_some_and(|p| p.max() == end)
        {
            let head = out.remove(0);
            if let Some(last) = out.last_mut() {
                *last = span(last.min(), head.max() + period)?;
            }
        }
    }
    Ok(Some(out))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::fmath;

    /// A line from `a` to `b` as a degree-1 NURBS curve.
    fn line(a: [f64; 3], b: [f64; 3]) -> NurbsCurve<3> {
        NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            vec![a, b],
            None,
        )
        .unwrap()
    }

    /// Ported from the pin
    /// (`a_profile_leaving_its_meridian_by_more_than_the_rounding_is_not_turned_as_the_silhouette`,
    /// #27334 review; the pin's `Rev::meridian_angle`): a meridian is turned onto the outline
    /// only when it lies in its half-plane through the axis to the rounding: a line turned about
    /// the axis is; a line whose ends lie in planes 5e-7 apart on a 1e6 long profile is not;
    /// neither decision depends on where along the axis its point is given, or how far along it
    /// the profile lies.
    #[test]
    fn a_meridian_leaving_its_half_plane_by_more_than_the_rounding_is_not_turned() {
        let axis = Vec3::new(0.0, 0.0, 1.0);
        let (c, s) = (fmath::cos(0.3), fmath::sin(0.3));
        let turned = |x: f64, z: f64| [x * c, x * s, z];
        for z in [0.0, 1e15] {
            let centre = Point3::new(0.0, 0.0, z);
            let on = line(turned(5.0, 0.0), turned(20.0, 1e6));
            assert!(radial_of(&on, centre, axis).is_some(), "{z}");
            let off = line([5e-7, 0.0, 0.0], [0.0, 1e-6, 1e6]);
            assert!(radial_of(&off, centre, axis).is_none(), "{z}");
            let off = line([5.0, 0.0, 0.0], [0.0, 10.0, 30.0]);
            assert!(radial_of(&off, centre, axis).is_none(), "{z}");
        }
        for z in [0.0, 1e8] {
            let off = line([5e-7, 0.0, z], [0.0, 1e-6, z + 1.0]);
            assert!(
                radial_of(&off, Point3::new(0.0, 0.0, 0.0), axis).is_none(),
                "{z}"
            );
        }
    }
}
