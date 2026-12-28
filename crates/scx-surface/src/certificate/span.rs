// Written for solidcorex. Apache-2.0.
//! The loft's certificate: a proved bound of the distance between a surface and a rail
//! between two nodes (research 75 §4.3, solidcore's `span_bound`).
//!
//! **Across a closed surface's seam** (solidcore#27346, its `seams` and `across_seam`). Where
//! the surface closes on itself in a direction (its two boundary curves there within the
//! zone, [`closes`]), a rail along or beside the seam can have one node near the low end of
//! the parameter and the next near the high end. The line between them runs the long way,
//! across the whole surface, and no halving brings it back (a closed section given as one
//! curve, a rail through its start). A piece whose nodes lie more than half the domain apart in
//! that direction is taken the short way instead ([`across_seam`]): from its first node to the
//! seam at one end of the domain, and from the other end on to its second node, the seam reached
//! at the rail parameter and other surface parameter that fraction of the way along. Each of
//! the two is a correspondence like any other, so its bound holds for it whatever the seam's
//! gap; the closure test only steers.

use std::sync::Arc;

use scx_algo::bernstein::{Bernstein2, Bounded};
use scx_curve::{Curve, CurveError};
use scx_num::binomial::binomial;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::consts::ZONE_DEFAULT;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::closure::{Tol, closes};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::{EPS, curve_spans, defect, forms, local_net, max_ratio, restricted};
use crate::error::SurfaceError;
use crate::nurbs_invert::{Patch, farther_than, invert, local_foot, patches, up};

/// The most times one segment of the correspondence is halved.
const MAX_HALVINGS: usize = 12;
/// The most segments [`span_bound`] bounds in all (research 75 R6). Past it no segment is
/// halved again; the bound stands.
const MAX_SEGMENTS: usize = 1 << 16;
/// The largest degree `p + q` of a patch's diagonal whose binomials `f64` holds exactly.
const MAX_DIAGONAL: usize = 52;

/// One end of a span: the rail's parameter there and the surface's parameters.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Node {
    /// The rail's parameter.
    pub t: f64,
    /// The surface's parameters.
    pub uv: Point2,
}

/// What [`span_bound`] proves.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SpanBound {
    /// The distance between the surface and the rail along the correspondence is at most
    /// this, everywhere between the nodes.
    Bounded(Length),
    /// No bound holds: a piece's weights are not proved positive, or its coefficients are
    /// not finite, or a patch's degree is past what the diagonal reads exactly.
    Unbounded,
}

/// The proved bound of the distance between the surface `surface` and the rail `rail`
/// between the nodes `a` and `b` (research 75 §4.3).
///
/// **How.** The correspondence starts as the line between the nodes: the rail's parameter
/// and the surface's move together, linearly in `tau` on `[0, 1]`. Cut at the surface's
/// knot lines and the rail's knots, each piece has the surface's Bezier patch along a
/// segment of its square, which (restricted and turned so both parameters rise with
/// `tau`) is its diagonal `(tau, tau)`, a polynomial of degree `p + q` (Farouki and Rajan's
/// product rule), and the rail's span on its interval. In homogeneous form about the
/// rail's control points' centre, `S - R = (s r_w - r s_w) / (s_w r_w)`, each coordinate's
/// quotient bounded by its coefficients' (positive weights), and the distance by their
/// norm. A piece whose bound is above `tol` is halved at the rail's middle parameter, the
/// new node the rail's point there found on the surface (not trusted: the bound holds for
/// any correspondence), at most 12 times; a piece with an end farther than `tol` from its
/// rail point (a cut placed by the line where the correspondence slides) keeps its bound,
/// since that end stays an end of one half (the pin's `bound_reaching`, PF4820), and so
/// does a piece whose rail point is itself farther than `tol` from the surface (no
/// correspondence brings it within). The node is
/// found by Newton from the line's middle; where that finds no point within `tol`, a
/// branch and bound over the patches decides whether the rail point is farther than `tol`
/// from the whole surface (certified lower bounds, at most 256 pieces), and only where it
/// cannot decide does the global inversion.
/// Each segment is one unit of `budget` and polls `stop`; past `2^16` segments none is
/// halved again. Returns the largest bound over the pieces.
///
/// Solidcore returned an infinite bound past its segment limit; this returns the bound
/// reached, which is proved.
///
/// # Errors
///
/// [`SurfaceError::OutsideDomain`] for a node outside the surface's domain (`min` and `max`
/// the node's coordinate), [`SurfaceError::OffRail`] for one outside the rail's;
/// [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when `stop`
/// is set; [`SurfaceError::Defect`] where a Bernstein form cannot be built, and those of the
/// inversion.
pub fn span_bound(
    surface: &NurbsSurface<3>,
    rail: &NurbsCurve<3>,
    a: Node,
    b: Node,
    tol: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SpanBound, SurfaceError> {
    SpanCertificate::new(surface, rail).bound(a, b, tol, budget, stop)
}

/// The proved bound of the distance between the surface's line at one `u` and the rail between
/// the nodes `a` and `b`, both at that `u`: [`span_bound`] with every new node found on the line,
/// not anywhere on the surface.
///
/// A rail along an edge between two walls lies on both. Measured against the surface it may be
/// found inside one of them, a flat wall reaching past the rail, while the edge and the wall on
/// its other side are far off (PF10626). Measured against the line it is held by the edge.
///
/// # Errors
///
/// [`span_bound`]'s, and [`SurfaceError::Defect`] for nodes at two `u`.
pub fn line_bound(
    surface: &NurbsSurface<3>,
    rail: &NurbsCurve<3>,
    a: Node,
    b: Node,
    tol: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SpanBound, SurfaceError> {
    if a.uv.x != b.uv.x {
        return Err(SurfaceError::Defect {
            reason: "a line's nodes at two parameters across it",
        });
    }
    let line = surface
        .iso(ParamAxis::U, a.uv.x)
        .map_err(|_| SurfaceError::Defect {
            reason: "a surface's line inside its domain could not be read",
        })?;
    let line = Curve::Nurbs(Arc::new(line));
    SpanCertificate::new(surface, rail).bound_along(a, b, tol, Some(&line), budget, stop)
}

/// [`span_bound`] for many spans of one surface and one rail: the surface's Bezier patches,
/// the rail's spans and the knot lines are built once, at the first span, and each patch's
/// forms when a segment first lands in it, then shared by every later span. The bounds are
/// [`span_bound`]'s, bit for bit.
#[derive(Debug)]
pub struct SpanCertificate<'a> {
    surface: &'a NurbsSurface<3>,
    rail: &'a NurbsCurve<3>,
    prepared: Option<Prepared>,
}

/// What every span of a [`SpanCertificate`] shares.
#[derive(Debug)]
struct Prepared {
    /// The centre of the rail's control points, the frame's origin.
    centre: Point3,
    patches: Vec<Patch>,
    /// Each patch's forms about `centre`, once a segment has landed in it.
    forms_of: Vec<Option<Piece>>,
    rails: Vec<(f64, f64, [Bounded; 4])>,
    /// The surface's `u` and `v` knot lines and the rail's knots.
    knots: [Vec<f64>; 3],
    /// The largest diagonal degree `p + q`.
    most: usize,
    /// Per direction (`u`, then `v`) the ends of the domain where the surface closes across
    /// them ([`seams`]).
    seams: [Option<[f64; 2]>; 2],
}

/// The frame's axes.
const UNIT: [Vec3; 3] = [
    Vec3::new(1.0, 0.0, 0.0),
    Vec3::new(0.0, 1.0, 0.0),
    Vec3::new(0.0, 0.0, 1.0),
];

impl Prepared {
    fn new(surface: &NurbsSurface<3>, rail: &NurbsCurve<3>) -> Result<Self, SurfaceError> {
        // The coefficients about the centre of the rail's control points: the distance is a
        // length, so the shift rounds as one.
        let centre = centre(rail.points());
        let patches = patches(surface);
        let mut rails = Vec::new();
        for (s0, s1, net) in curve_spans(rail, centre, UNIT) {
            rails.push((s0, s1, forms(&net, (rail.degree(), 0))?));
        }
        let lines = |f: &dyn Fn(&Patch) -> [f64; 2]| {
            let mut v: Vec<f64> = patches.iter().flat_map(f).collect();
            v.sort_by(f64::total_cmp);
            v.dedup();
            v
        };
        let knots = [
            lines(&|p| [p.lo.x, p.hi.x]),
            lines(&|p| [p.lo.y, p.hi.y]),
            {
                let mut v: Vec<f64> = rails.iter().flat_map(|r| [r.0, r.1]).collect();
                v.sort_by(f64::total_cmp);
                v.dedup();
                v
            },
        ];
        let most = patches
            .iter()
            .map(|p| p.degrees.0 + p.degrees.1)
            .max()
            .unwrap_or(0);
        let seams = seams(surface);
        Ok(Self {
            centre,
            seams,
            forms_of: vec![None; patches.len()],
            patches,
            rails,
            knots,
            most,
        })
    }
}

impl<'a> SpanCertificate<'a> {
    /// The certificate of `rail` against `surface`; nothing is built until the first span.
    #[must_use]
    pub fn new(surface: &'a NurbsSurface<3>, rail: &'a NurbsCurve<3>) -> Self {
        Self {
            surface,
            rail,
            prepared: None,
        }
    }

    /// The proved bound of the distance between the surface and the rail between the nodes
    /// `a` and `b`: [`span_bound`]'s, with its errors.
    ///
    /// # Errors
    ///
    /// Those of [`span_bound`].
    pub fn bound(
        &mut self,
        a: Node,
        b: Node,
        tol: Accuracy,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<SpanBound, SurfaceError> {
        self.bound_along(a, b, tol, None, budget, stop)
    }

    /// [`SpanCertificate::bound`] with every new node on `line`, the surface's own at the `u`
    /// both nodes are at, where one is given ([`line_bound`]).
    fn bound_along(
        &mut self,
        a: Node,
        b: Node,
        tol: Accuracy,
        line: Option<&Curve>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<SpanBound, SurfaceError> {
        let (surface, rail) = (self.surface, self.rail);
        let tol = tol.length().mm();
        for n in [a, b] {
            let (tl, th) = (rail.domain().min(), rail.domain().max());
            if !(tl <= n.t && n.t <= th) {
                return Err(SurfaceError::OffRail { at: n.t });
            }
            for (axis, x) in [(ParamAxis::U, n.uv.x), (ParamAxis::V, n.uv.y)] {
                let k = surface.knots(axis);
                let p = surface.degree(axis);
                let (lo, hi) = (
                    k.get(p).copied().unwrap_or(f64::NAN),
                    k.get(k.len().saturating_sub(p + 1))
                        .copied()
                        .unwrap_or(f64::NAN),
                );
                if !(lo <= x && x <= hi) {
                    return Err(SurfaceError::OutsideDomain {
                        axis,
                        min: x,
                        max: x,
                    });
                }
            }
        }
        let prepared = match &mut self.prepared {
            Some(p) => p,
            slot @ None => slot.insert(Prepared::new(surface, rail)?),
        };
        if prepared.most > MAX_DIAGONAL {
            return Ok(SpanBound::Unbounded);
        }
        let Prepared {
            centre,
            patches,
            forms_of,
            rails,
            knots,
            seams,
            ..
        } = prepared;
        let (centre, unit) = (*centre, UNIT);
        let mut worst = 0.0_f64;
        let mut segments = 0_usize;
        let mut work = vec![Segment {
            uv0: a.uv,
            t0: a.t,
            uv1: b.uv,
            t1: b.t,
            depth: 0,
        }];
        while let Some(seg) = work.pop() {
            budget.charge(1).map_err(SurfaceError::Exhausted)?;
            stop.check().map_err(|_| SurfaceError::Stopped)?;
            segments += 1;
            if let Some(parts) = across_seam(seg, seams) {
                work.extend(parts);
                continue;
            }
            if let Some(parts) = cut(seg, knots) {
                work.extend(parts);
                continue;
            }
            let uv_mid = seg.uv0.midpoint(seg.uv1);
            let t_mid = 0.5 * (seg.t0 + seg.t1);
            let inside = |lo: f64, x: f64, hi: f64| lo <= x && x <= hi;
            let (Some(at), Some(span)) = (
                patches.iter().position(|p| {
                    inside(p.lo.x, uv_mid.x, p.hi.x) && inside(p.lo.y, uv_mid.y, p.hi.y)
                }),
                rails.iter().find(|(s0, s1, _)| inside(*s0, t_mid, *s1)),
            ) else {
                // The nodes are inside both domains, and so is every segment between them.
                return Err(SurfaceError::Defect {
                    reason: "a span's segment outside the surface's patches or the rail's spans",
                });
            };
            let piece = match (forms_of.get_mut(at), patches.get(at)) {
                (Some(Some(piece)), _) => piece,
                (Some(slot), Some(patch)) => {
                    let net = local_net(&patch.net, centre, unit);
                    slot.insert((patch.lo, patch.hi, forms(&net, patch.degrees)?))
                }
                _ => {
                    return Err(SurfaceError::Defect {
                        reason: "a span's segment outside the surface's patches or the rail's spans",
                    });
                }
            };
            let bound = segment_bound(piece, span, seg)?;
            let wide = bound.is_none_or(|b| b > tol);
            if wide && seg.depth < MAX_HALVINGS && segments < MAX_SEGMENTS {
                // An end farther than `tol` from its rail point (a cut's node placed by the
                // line where the correspondence slides, or a span's own node) stays an end of
                // one half, and the distance there is the first or last coefficient of that
                // half's bound: no halving brings it within `tol`, so the piece's bound
                // stands (the pin's `bound_reaching`). The distance only steers: an end that
                // does not evaluate is taken as on the rail, and the piece is halved. A piece
                // with no bound (weights not proved positive) is halved as before.
                if let Some(b) = bound.filter(|_| {
                    off_rail(surface, rail, seg.uv0, seg.t0, tol)
                        || off_rail(surface, rail, seg.uv1, seg.t1, tol)
                }) {
                    worst = worst.max(b);
                    continue;
                }
                // The rail's middle found on the surface: the new node (the line's middle where
                // the foot is off the surface's domain).
                let q = rail
                    .point(t_mid, Approach::Above)
                    .map_err(|_| SurfaceError::Defect {
                        reason: "a rail's point inside its domain could not be evaluated",
                    })?;
                let q = Point3::new(q[0], q[1], q[2]);
                // Newton from the line's middle finds the node where it is near (any node
                // serves the bound). Where it finds none within `tol`, the decision search may
                // prove the rail's point farther than `tol` from the whole surface, so no
                // correspondence brings this piece within it; only where it cannot does the
                // global search decide.
                let foot = if let Some(line) = line {
                    let f = line
                        .invert_within(q, None, budget, stop)
                        .map_err(on_line)?
                        .into_foot();
                    (f.distance <= tol).then_some(Point2::new(uv_mid.x, f.at))
                } else {
                    match local_foot(surface, q, uv_mid, budget, stop)? {
                        Some((at, distance)) if distance <= tol => Some(at),
                        _ if farther_than(patches, q, tol, budget, stop)? == Some(true) => None,
                        _ => {
                            let f =
                                invert(surface, q, Some(uv_mid), None, budget, stop)?.into_foot();
                            (f.distance <= tol).then_some(f.at)
                        }
                    }
                };
                let Some(foot) = foot else {
                    // No correspondence brings this piece within the tolerance.
                    match bound {
                        Some(b) => worst = worst.max(b),
                        None => return Ok(SpanBound::Unbounded),
                    }
                    continue;
                };
                let uv = if patches
                    .iter()
                    .any(|p| inside(p.lo.x, foot.x, p.hi.x) && inside(p.lo.y, foot.y, p.hi.y))
                {
                    foot
                } else {
                    uv_mid
                };
                let depth = seg.depth + 1;
                work.push(Segment {
                    uv0: uv,
                    t0: t_mid,
                    uv1: seg.uv1,
                    t1: seg.t1,
                    depth,
                });
                work.push(Segment {
                    uv0: seg.uv0,
                    t0: seg.t0,
                    uv1: uv,
                    t1: t_mid,
                    depth,
                });
                continue;
            }
            match bound {
                Some(b) => worst = worst.max(b),
                None => return Ok(SpanBound::Unbounded),
            }
        }
        Ok(SpanBound::Bounded(Length::from_mm(worst)))
    }
}

/// A failed search for a rail's point on a surface's line.
fn on_line(e: CurveError) -> SurfaceError {
    match e {
        CurveError::Exhausted(e) => SurfaceError::Exhausted(e),
        CurveError::Stopped => SurfaceError::Stopped,
        _ => SurfaceError::Defect {
            reason: "a rail's point could not be found on the surface's line",
        },
    }
}

/// Whether the surface's point at `uv` is farther than `tol` from the rail's point at `t`
/// (the pin's `off` in `bound_reaching`); `false` where either does not evaluate. It only
/// steers [`SpanCertificate::bound`]'s halving, never the bound.
fn off_rail(surface: &NurbsSurface<3>, rail: &NurbsCurve<3>, uv: Point2, t: f64, tol: f64) -> bool {
    match (
        surface.point(uv.to_array(), [Approach::Above; 2]),
        rail.point(t, Approach::Above),
    ) {
        (Ok(s), Ok(r)) => Point3::from_array(s).distance(Point3::from_array(r)) > tol,
        _ => false,
    }
}

/// The centre of the box of `points`.
fn centre(points: &[[f64; 3]]) -> Point3 {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in points {
        for k in 0..3 {
            if let (Some(l), Some(h), Some(&x)) = (lo.get_mut(k), hi.get_mut(k), p.get(k)) {
                *l = l.min(x);
                *h = h.max(x);
            }
        }
    }
    Point3::new(
        0.5 * (lo[0] + hi[0]),
        0.5 * (lo[1] + hi[1]),
        0.5 * (lo[2] + hi[2]),
    )
}

/// A patch of the surface: its parameter corners and its four homogeneous forms.
type Piece = (Point2, Point2, [Bounded; 4]);

/// A piece of the correspondence: its two nodes and how many times it was halved.
#[derive(Clone, Copy, Debug)]
struct Segment {
    uv0: Point2,
    t0: f64,
    uv1: Point2,
    t1: f64,
    depth: usize,
}

/// Per direction (`u`, then `v`) the ends of the surface's domain where it closes on itself
/// across them: its two boundary curves in that direction within the zone (the pin's
/// `zone_tol_3d`, [`ZONE_DEFAULT`]) by [`closes`]; `None` for a direction that does not close
/// (the pin's `seams`).
fn seams(surface: &NurbsSurface<3>) -> [Option<[f64; 2]>; 2] {
    [ParamAxis::U, ParamAxis::V].map(|axis| {
        let (lo, hi) = surface.knot_vector(axis).ends();
        (lo < hi && closes(surface, axis, Tol::Within(ZONE_DEFAULT))).then_some([lo, hi])
    })
}

/// `seg` taken the short way across a seam of `seams` where its nodes lie more than half the
/// domain apart in that direction (the [module](self)'s "Across a closed surface's seam"; the
/// pin's `across_seam`): from its first node to the seam at one end of the domain, and from
/// the other end on to its second node, a part of no length left out. `None` where it crosses
/// no seam that way.
fn across_seam(seg: Segment, seams: &[Option<[f64; 2]>; 2]) -> Option<Vec<Segment>> {
    for (axis, ends) in seams.iter().enumerate() {
        let Some([lo, hi]) = *ends else {
            continue;
        };
        let pick = |p: Point2| if axis == 0 { (p.x, p.y) } else { (p.y, p.x) };
        let put = |along: f64, other: f64| {
            if axis == 0 {
                Point2::new(along, other)
            } else {
                Point2::new(other, along)
            }
        };
        let ((a, oa), (b, ob)) = (pick(seg.uv0), pick(seg.uv1));
        // A node off the domain or not finite crosses nothing.
        let inside = |x: f64| (lo..=hi).contains(&x);
        if !(inside(a) && inside(b) && 2.0 * (b - a).abs() > hi - lo) {
            continue;
        }
        // The first node's way to its end of the domain, and the second node's from the other.
        let (end_a, end_b, to_seam, from_seam) = if a > b {
            (hi, lo, (hi - a).max(0.0), (b - lo).max(0.0))
        } else {
            (lo, hi, (a - lo).max(0.0), (hi - b).max(0.0))
        };
        let sum = to_seam + from_seam;
        let f = if sum > 0.0 { to_seam / sum } else { 0.0 };
        let t = seg.t0 + (seg.t1 - seg.t0) * f;
        let other = oa + (ob - oa) * f;
        let mut out = Vec::with_capacity(2);
        if f > 0.0 {
            out.push(Segment {
                uv1: put(end_a, other),
                t1: t,
                ..seg
            });
        }
        if f < 1.0 {
            out.push(Segment {
                uv0: put(end_b, other),
                t0: t,
                ..seg
            });
        }
        return Some(out);
    }
    None
}

/// `seg` cut where it crosses a knot line (`knots`: the surface's `u` and `v` lines and the
/// rail's knots), the cut's crossing coordinate set to the knot itself (so a cut is not cut
/// again); `None` where it crosses none.
fn cut(seg: Segment, knots: &[Vec<f64>; 3]) -> Option<Vec<Segment>> {
    // each crossing: its fraction along the segment, which coordinate is the knot, the knot
    let mut cuts: Vec<(f64, usize, f64)> = Vec::new();
    let ends = [
        (seg.uv0.x, seg.uv1.x),
        (seg.uv0.y, seg.uv1.y),
        (seg.t0, seg.t1),
    ];
    for (which, ((x0, x1), ks)) in ends.iter().zip(knots).enumerate() {
        for &k in ks {
            if (*x0 < k && k < *x1) || (*x1 < k && k < *x0) {
                cuts.push(((k - x0) / (x1 - x0), which, k));
            }
        }
    }
    if cuts.is_empty() {
        return None;
    }
    cuts.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut out = Vec::new();
    let (mut uv, mut t) = (seg.uv0, seg.t0);
    for (f, which, knot) in cuts {
        let mut uv_at = Point2::new(
            seg.uv0.x + (seg.uv1.x - seg.uv0.x) * f,
            seg.uv0.y + (seg.uv1.y - seg.uv0.y) * f,
        );
        let mut t_at = seg.t0 + (seg.t1 - seg.t0) * f;
        match which {
            0 => uv_at.x = knot,
            1 => uv_at.y = knot,
            _ => t_at = knot,
        }
        out.push(Segment {
            uv0: uv,
            t0: t,
            uv1: uv_at,
            t1: t_at,
            depth: seg.depth,
        });
        (uv, t) = (uv_at, t_at);
    }
    out.push(Segment {
        uv0: uv,
        t0: t,
        uv1: seg.uv1,
        t1: seg.t1,
        depth: seg.depth,
    });
    Some(out)
}

/// `f` with its first parameter reversed (`ru`) and its second (`rv`).
fn reversed(f: &Bounded, ru: bool, rv: bool) -> Result<Bounded, SurfaceError> {
    if !(ru || rv) {
        return Ok(f.clone());
    }
    let (du, dv) = f.f.degrees();
    let c = f.f.coefficients();
    let mut out = Vec::with_capacity(c.len());
    for i in 0..=du {
        for j in 0..=dv {
            let (si, sj) = (if ru { du - i } else { i }, if rv { dv - j } else { j });
            out.push(c.get(si * (dv + 1) + sj).copied().unwrap_or(f64::NAN));
        }
    }
    Ok(Bounded {
        f: defect(Bernstein2::new(du, dv, out))?,
        err: f.err,
    })
}

/// The patch form `f` read along its diagonal `(s, s)`: degree `du + dv` in `s`, each
/// coefficient `c_k = sum_(i + j = k) b_ij C(du, i) C(dv, j) / C(du + dv, k)` (a convex
/// combination, so the carried error passes; the weights round twice each and the sum once
/// per term).
fn diagonal(f: &Bounded) -> Result<Bounded, SurfaceError> {
    let (du, dv) = f.f.degrees();
    let n = du + dv;
    let c = f.f.coefficients();
    let mut out = vec![0.0; n + 1];
    for i in 0..=du {
        for j in 0..=dv {
            if let (Some(slot), Some(&x)) = (out.get_mut(i + j), c.get(i * (dv + 1) + j)) {
                *slot += x * (binomial(du, i) * binomial(dv, j) / binomial(n, i + j));
            }
        }
    }
    let err = up(f.err + gamma(n + 4) * (f.f.max_abs_coefficient() + f.err));
    Ok(Bounded {
        f: defect(Bernstein2::new(n, 0, out))?,
        err,
    })
}

/// The bound over one segment: the patch `piece` (its box in the surface's parameters and
/// its forms) and the rail's span `span` (its range and forms), or `None` where the
/// weights are not proved positive.
fn segment_bound(
    piece: &(Point2, Point2, [Bounded; 4]),
    span: &(f64, f64, [Bounded; 4]),
    seg: Segment,
) -> Result<Option<f64>, SurfaceError> {
    let (lo, hi, h) = piece;
    let local = |x: f64, lo: f64, hi: f64| ((x - lo) / (hi - lo)).clamp(0.0, 1.0);
    let (su0, su1) = (local(seg.uv0.x, lo.x, hi.x), local(seg.uv1.x, lo.x, hi.x));
    let (sv0, sv1) = (local(seg.uv0.y, lo.y, hi.y), local(seg.uv1.y, lo.y, hi.y));
    let mut s = Vec::with_capacity(4);
    for f in h {
        let f = restricted(
            f,
            (su0.min(su1), su0.max(su1)),
            (sv0.min(sv1), sv0.max(sv1)),
        );
        s.push(diagonal(&reversed(&f, su0 > su1, sv0 > sv1)?)?);
    }
    let (s0, s1, rh) = span;
    let (r0, r1) = (local(seg.t0, *s0, *s1), local(seg.t1, *s0, *s1));
    let mut r = Vec::with_capacity(4);
    for f in rh {
        let f = restricted(f, (r0.min(r1), r0.max(r1)), (0.0, 1.0));
        r.push(reversed(&f, r0 > r1, false)?);
    }
    let (Some(sw), Some(rw)) = (s.get(3), r.get(3)) else {
        return Ok(None);
    };
    let den = defect(sw.mul(rw))?;
    let mut sum = 0.0_f64;
    for (sk, rk) in s.iter().zip(&r).take(3) {
        let num = defect(defect(sk.mul(rw))?.sub(&defect(rk.mul(sw))?))?;
        let Some(m) = max_ratio(&num, &den) else {
            return Ok(None);
        };
        sum += m * m;
    }
    let bound = up(sum.sqrt() * (1.0 + 4.0 * EPS));
    Ok(bound.is_finite().then_some(bound))
}

#[cfg(test)]
mod seam_tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    fn seg(uv0: (f64, f64), uv1: (f64, f64)) -> Segment {
        Segment {
            uv0: Point2::new(uv0.0, uv0.1),
            t0: 0.0,
            uv1: Point2::new(uv1.0, uv1.1),
            t1: 1.0,
            depth: 0,
        }
    }

    /// Each part as `[u0, v0, t0, u1, v1, t1]`.
    fn parts(s: Segment, seams: &[Option<[f64; 2]>; 2]) -> Option<Vec<[f64; 6]>> {
        across_seam(s, seams).map(|ps| {
            ps.iter()
                .map(|p| [p.uv0.x, p.uv0.y, p.t0, p.uv1.x, p.uv1.y, p.t1])
                .collect()
        })
    }

    const V_CLOSED: [Option<[f64; 2]>; 2] = [None, Some([0.0, 1.0])];

    // The pin's `seam_tests` (solidcore#27346), each figure exact.
    #[test]
    fn nodes_on_either_side_of_the_seam_go_the_short_way_across_it() {
        // v 0.125 to 0.875: an eighth to the seam at v = 0, an eighth on from v = 1, so the
        // seam is reached halfway, at u and t halfway too
        assert_eq!(
            parts(seg((0.25, 0.125), (0.75, 0.875)), &V_CLOSED),
            Some(vec![
                [0.25, 0.125, 0.0, 0.5, 0.0, 0.5],
                [0.5, 1.0, 0.5, 0.75, 0.875, 1.0]
            ])
        );
        // the other way round crosses from v = 1 to v = 0
        assert_eq!(
            parts(seg((0.25, 0.875), (0.75, 0.125)), &V_CLOSED),
            Some(vec![
                [0.25, 0.875, 0.0, 0.5, 1.0, 0.5],
                [0.5, 0.0, 0.5, 0.75, 0.125, 1.0]
            ])
        );
        // across a seam in u the same way
        assert_eq!(
            parts(seg((0.875, 0.25), (0.125, 0.75)), &[Some([0.0, 1.0]), None]),
            Some(vec![
                [0.875, 0.25, 0.0, 1.0, 0.5, 0.5],
                [0.0, 0.5, 0.5, 0.125, 0.75, 1.0]
            ])
        );
    }

    #[test]
    fn a_node_on_the_seam_starts_from_its_other_side() {
        // v = 0 is v = 1 across the seam: the whole piece runs from v = 1 to 0.875
        assert_eq!(
            parts(seg((0.25, 0.0), (0.75, 0.875)), &V_CLOSED),
            Some(vec![[0.25, 1.0, 0.0, 0.75, 0.875, 1.0]])
        );
    }

    #[test]
    fn nodes_within_half_the_domain_or_off_it_cross_nothing() {
        assert!(parts(seg((0.25, 0.125), (0.75, 0.625)), &V_CLOSED).is_none());
        // the same nodes on a surface that does not close in v, or closes in u only
        assert!(parts(seg((0.25, 0.125), (0.75, 0.875)), &[None, None]).is_none());
        assert!(parts(seg((0.25, 0.125), (0.75, 0.875)), &[Some([0.0, 1.0]), None]).is_none());
        // a node off the domain or not finite is left to the checks after
        for bad in [1.5, -0.5, f64::NAN, f64::INFINITY] {
            assert!(parts(seg((0.25, 0.125), (0.75, bad)), &V_CLOSED).is_none());
        }
    }
}
