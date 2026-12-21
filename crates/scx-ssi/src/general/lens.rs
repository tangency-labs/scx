// Written for solidcorex. Apache-2.0.
//! The depth of a traced closed loop on the field path (04 11-30, SS4 thin lens; research
//! 73, "SS-align as built").
//!
//! A closed loop whose lens is no deeper than the coincidence is a touch, in every method:
//! the closed forms type it by the depth `big - |d| <= tol` of their cap or lens, and the
//! field path by this proof. The loop's lens is the part of the net side inside it, which
//! lies on the far side of the field surface; it is no deeper than the coincidence when
//! every point of it is within the coincidence of the field surface.
//!
//! Let `B` be the box of the chain's vertices in the net side's uv and `G` that box grown
//! by half its larger side on every side (and clipped to the extent). The trace claims every
//! zero of the field over the extent (topology up to the coincidence, 73 §4.6), so when no
//! other chain's box, no critical cell and no coincident region meets `G`, the loop is the
//! only zero there: the field has one sign `s` outside the loop in `G` and the other inside.
//! `s` is proved at `G`'s corners, which lie outside the loop. Then
//!
//! `s g + c W^k > 0` over every square of the pieces that meets `G`,
//!
//! with `c` the piece's coincidence bound (field module docs: `|g| <= c W^k` puts the point
//! within the coincidence of the field surface), proves the lens shallow: inside the loop
//! `s g < 0`, so `|g| < c W^k` there. The squares are the pieces' own, halved exactly
//! (Bernstein quarters), so the proof reads the same coefficients the trace does.
//!
//! A loop deeper than the coincidence fails the proof by its own depth, and fails it at
//! once: the value `s g + c W^k` at the vertices' centroid, or at the middle of a square the
//! coefficients do not settle, proved negative, keeps the loop. So does any proof not
//! closed within [`LEVELS`] halvings below `G`'s size or [`SQUARES`] squares, and any
//! piece of `G` no pair names (it is apart from the field side by the survey's boxes, so a
//! lens reaching it is deep). A loop within the shifts and the net's distance of the
//! coincidence (`c` is `m (tol - shift - delta)`, not `m tol`) stays traced: the proof errs
//! only towards the trace.
//!
//! A loop about a corner of a net side that is periodic (a torus's `u = v = 0`, say) is
//! cut by the seams into open chains whose ends lie on the extent's rims. Where the extent
//! spans a whole period those two rims are one seam, so [`seam_loops`] joins chains whose
//! ends meet across it (by the slack `link` joins pieces with) into one loop, in uv
//! unwrapped across the seams. The proof is then the same, over `G` in that unwrapped uv:
//! the pieces are read with their copies a period away, `G` stays narrower than a period
//! (so no copy overlaps another), and the other chains and touches are met with their
//! copies too (research 74, the seam loops as built 12-01).

use std::collections::BTreeMap;

use scx_algo::bernstein::{Bounded, Half};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs_surface::{ParamAxis, closure};
use scx_surface::Surface;

use super::field::bounds;
use super::implicit::Implicit;
use super::net::Net;
use super::zeros::{Chain, Claim, Near, Open, RIM_ULPS, casteljau_err, strict_sign};
use crate::error::SsiError;

/// Halvings below `G`'s larger side past which a square the coefficients do not settle
/// leaves the loop traced.
const LEVELS: u32 = 6;

/// Newton steps towards the lens's deepest point.
const NEWTON: usize = 8;

/// Squares per loop past which the proof leaves the loop traced.
const SQUARES: usize = 4096;

/// One piece's field over its uv, with its coincidence bound.
struct Field {
    /// The piece's uv, moved by `shift` for a copy across a seam.
    uv: Extent2d,
    shift: Vec2,
    g: Bounded,
    wk: Bounded,
    c: f64,
}

/// What the trace around the loops holds, besides the chains.
pub(super) struct Around<'a> {
    pub(super) ns: &'a Surface,
    pub(super) ne: &'a Extent2d,
    pub(super) form: &'a Implicit,
    /// The pieces of the net side the pairs name: uv and box.
    pub(super) pieces: &'a [(Extent2d, Extent3d)],
    pub(super) near: &'a [Near],
    pub(super) overlaps: bool,
    pub(super) tol: f64,
    /// The net side's periods in `u` and `v` where the extent spans one whole period (its
    /// seams: [`seams`]).
    pub(super) seams: [Option<f64>; 2],
    /// The caller's proved crossings of the field side's face rim with the net side, in the
    /// net side's uv (row PF3434, [`super::RimCrossing`]).
    pub(super) crossings: &'a [Point2],
}

/// A loop of open chains joined across the net side's periodic seams ([`seam_loops`]): its
/// vertices in uv unwrapped across the seams, and the chains it joins.
pub(super) struct SeamLoop {
    verts: Vec<Point2>,
    members: Vec<usize>,
}

impl SeamLoop {
    /// The chains the loop joins.
    pub(super) fn members(&self) -> &[usize] {
        &self.members
    }
}

/// The proof's answers: for each chain, the net uv of its touch when it is a closed loop
/// proved no deeper than the coincidence; for each seam loop, the same, in the extent.
pub(super) struct Lenses {
    pub(super) closed: Vec<Option<Point2>>,
    pub(super) joined: Vec<Option<Point2>>,
}

/// Where the proof's region may lie, and the copies of the net side's pieces it reads.
struct Tiling {
    /// `G` is clipped to this.
    window: Extent2d,
    /// The moves by whole periods that place a piece's copy (the first is none).
    shifts: Vec<Vec2>,
    /// `G`'s side along a seam stays below that seam's period, so no copy overlaps another.
    seams: [Option<f64>; 2],
}

impl Tiling {
    /// The extent alone: no copies.
    fn plain(ne: &Extent2d) -> Self {
        Self {
            window: *ne,
            shifts: vec![Vec2::ZERO],
            seams: [None, None],
        }
    }

    /// The extent and its copies a period away across each seam.
    fn across(ne: &Extent2d, seams: [Option<f64>; 2]) -> Option<Self> {
        let [pu, pv] = seams;
        let du = pu.map_or_else(|| vec![0.0], |p| vec![0.0, -p, p]);
        let dv = pv.map_or_else(|| vec![0.0], |p| vec![0.0, -p, p]);
        let window = ne.expanded_vec(Vec2::new(pu.unwrap_or(0.0), pv.unwrap_or(0.0)))?;
        let shifts = du
            .iter()
            .flat_map(|&x| dv.iter().map(move |&y| Vec2::new(x, y)))
            .collect();
        Some(Self {
            window,
            shifts,
            seams,
        })
    }

    /// Whether `g` is narrower than a period along each seam.
    fn fits(&self, g: &Extent2d) -> bool {
        let [pu, pv] = self.seams;
        pu.is_none_or(|p| g.x_length() < p) && pv.is_none_or(|p| g.y_length() < p)
    }
}

/// `e` moved by `t`.
fn moved(e: &Extent2d, t: Vec2) -> Option<Extent2d> {
    if t == Vec2::ZERO {
        return Some(*e);
    }
    Extent2d::from_bounds(
        e.x_min() + t.x,
        e.y_min() + t.y,
        e.x_max() + t.x,
        e.y_max() + t.y,
    )
}

/// The net side's periods in `u` and `v` along which the extent spans one whole period (to
/// its rim's rounding, as [`link`](super::zeros::link) reads the rim): there its two rims
/// are one seam.
///
/// A NURBS net side with no period whose end rows along a direction are one row within `tol`
/// ([`closure::ends_within`], a certificate; their weights may be apart by rounding, row
/// PF1840) is read with the domain's length as that direction's period: the pieces beside one
/// rim are then the neighbours of those beside the other and a copy a length away reads them
/// there. The proof's inequality is read on the pieces themselves, so a gap across the seam
/// within `tol`, or a length rounded off its knots' difference, leaves it sound (every point
/// of `G` is on the outside's sign or within the coincidence). A dome built from a sphere and
/// mapped by an affine map is such a surface (its end rows `1e-15` apart): a cap cut on its
/// seam is two chains, rim to rim, the pin's two pieces of one cap (PF3943; the pin's
/// `cap_centre_within_tolerance` reads each piece's cap and makes one touch of them).
pub(super) fn seams(ns: &Surface, ne: &Extent2d, tol: f64) -> [Option<f64>; 2] {
    let d = ns.domain();
    // Whether the extent's length `len` along a direction is the period `p` (one whole turn).
    let spans = |p: f64, len: f64| (len - p).abs() <= RIM_ULPS * f64::EPSILON * p.max(1.0);
    // perf: the end rows' certificate is read only where the extent spans the domain's whole
    // length, the one place its answer is kept (an extent shorter than the length has no seam
    // either way); the same answer, without taking the two end iso curves for every ask.
    let closed = |p: Option<f64>, axis: ParamAxis, len: f64| match (p, ns) {
        (None, Surface::Nurbs(n)) => {
            let k = n.knot_vector(axis).domain();
            let whole = k.max() - k.min();
            (whole.is_finite()
                && whole > 0.0
                && spans(whole, len)
                && closure::ends_within(n, axis, tol))
            .then_some(whole)
        }
        _ => p.filter(|&p| spans(p, len)),
    };
    [
        closed(d.u.period(), ParamAxis::U, ne.x_length()),
        closed(d.v.period(), ParamAxis::V, ne.y_length()),
    ]
}

/// The loops of open chains that join across seams: each chain's ends lie on a seam's two
/// rims, each end meets exactly one end on the opposite rim within the larger of their
/// ports' slack (`reach`, as `link` joins pieces), and walking the joins comes back to the
/// first chain's start having crossed each seam as often one way as the other (a loop that
/// winds about the surface encloses no lens). The rest are left as they are.
pub(super) fn seam_loops(
    chains: &[Chain],
    ne: &Extent2d,
    seams: [Option<f64>; 2],
    reach: impl Fn(Point2) -> Option<f64>,
) -> Vec<SeamLoop> {
    if seams.iter().all(Option::is_none) {
        return Vec::new();
    }
    let at = |x: f64, b: f64| (x - b).abs() <= RIM_ULPS * f64::EPSILON * b.abs().max(1.0);
    // The seam rim an end lies on: (direction, upper), when it is on exactly one.
    let side = |p: Point2| {
        let mut found = None;
        let mut count = 0;
        for (d, (x, lo, hi)) in [(p.x, ne.x_min(), ne.x_max()), (p.y, ne.y_min(), ne.y_max())]
            .into_iter()
            .enumerate()
        {
            if at(x, lo) || at(x, hi) {
                count += 1;
                if seams.get(d).copied().flatten().is_some() {
                    found = Some((d, at(x, hi)));
                }
            }
        }
        found.filter(|_| count == 1)
    };
    // (chain, end, point, slack, direction, upper) for every end of an eligible chain.
    let mut ends = Vec::new();
    for (i, c) in chains.iter().enumerate() {
        if c.ends != Some([Open::Rim, Open::Rim]) {
            continue;
        }
        let (Some(&(a, _)), Some(&(b, _))) = (c.verts.first(), c.verts.last()) else {
            continue;
        };
        let got = [a, b].map(|p| side(p).zip(reach(p)).map(|(s, r)| (p, r, s)));
        if let [Some(x), Some(y)] = got {
            for (e, (p, r, (d, up))) in [x, y].into_iter().enumerate() {
                ends.push((i, e, p, r, d, up));
            }
        }
    }
    // Each end's one partner on the opposite rim.
    let mut partner: BTreeMap<(usize, usize), (usize, usize, usize, bool)> = BTreeMap::new();
    for &(i, e, p, r, d, up) in &ends {
        let across = |q: Point2| {
            if d == 0 {
                (p.y - q.y).abs()
            } else {
                (p.x - q.x).abs()
            }
        };
        let found: Vec<_> = ends
            .iter()
            .filter(|&&(j, f, q, s, dd, uu)| {
                (j, f) != (i, e) && dd == d && uu != up && across(q) <= r.max(s)
            })
            .collect();
        if let &[&(j, f, ..)] = found.as_slice() {
            partner.insert((i, e), (j, f, d, up));
        }
    }
    let mutual = |k: (usize, usize)| {
        partner
            .get(&k)
            .is_some_and(|&(j, f, ..)| partner.get(&(j, f)).is_some_and(|&(i, e, ..)| (i, e) == k))
    };
    let mut seen = vec![false; chains.len()];
    let mut out = Vec::new();
    for &(i0, e0, ..) in &ends {
        if e0 != 0 || seen.get(i0) != Some(&false) {
            continue;
        }
        let (mut cur, mut enter) = (i0, 0_usize);
        // Periods crossed along `u` and `v` so far, up positive.
        let mut wound = [0_i32; 2];
        let (mut verts, mut members) = (Vec::new(), Vec::new());
        let closed = loop {
            let Some(c) = chains.get(cur) else {
                break false;
            };
            if let Some(s) = seen.get_mut(cur) {
                *s = true;
            }
            members.push(cur);
            let [tu, tv] = [0, 1].map(|d| {
                let w = wound.get(d).copied().unwrap_or(0);
                seams
                    .get(d)
                    .copied()
                    .flatten()
                    .map_or(0.0, |p| f64::from(w) * p)
            });
            let shift = |(p, _): &(Point2, f64)| Point2::new(p.x + tu, p.y + tv);
            if enter == 0 {
                verts.extend(c.verts.iter().map(shift));
            } else {
                verts.extend(c.verts.iter().rev().map(shift));
            }
            let leave = (cur, 1 - enter);
            if !mutual(leave) {
                break false;
            }
            let Some(&(j, f, d, up)) = partner.get(&leave) else {
                break false;
            };
            // Leaving by the upper rim enters the next period's lower rim.
            if let Some(w) = wound.get_mut(d) {
                *w += if up { 1 } else { -1 };
            }
            if j == i0 {
                break f == 0 && wound == [0, 0];
            }
            if seen.get(j) != Some(&false) {
                break false;
            }
            (cur, enter) = (j, f);
        };
        if closed && members.len() > 1 {
            out.push(SeamLoop { verts, members });
        }
    }
    out
}

/// For each chain, the net uv of its touch when it is a closed loop proved no deeper than
/// the coincidence, and the same for each seam loop (module docs); `None` keeps it.
pub(super) fn shallow(
    chains: &[Chain],
    loops: &[SeamLoop],
    around: &Around<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Lenses, SsiError> {
    let boxes: Vec<Option<Extent2d>> = chains
        .iter()
        .map(|c| Extent2d::hull(c.verts.iter().map(|(uv, _)| *uv)))
        .collect();
    let plain = Tiling::plain(around.ne);
    let mut closed = Vec::with_capacity(chains.len());
    for (i, chain) in chains.iter().enumerate() {
        let lens = match boxes.get(i).copied().flatten() {
            Some(b) if chain.ends.is_none() && chain.verts.len() >= 3 && !around.overlaps => {
                let at = centroid(chain.verts.iter().map(|(uv, _)| *uv));
                one(&[i], b, at, &boxes, around, &plain, budget, stop)?
            }
            _ => None,
        };
        closed.push(lens);
    }
    let mut joined = Vec::with_capacity(loops.len());
    let across = Tiling::across(around.ne, around.seams);
    for l in loops {
        let lens = match (Extent2d::hull(l.verts.iter().copied()), &across) {
            (Some(b), Some(tiling)) if l.verts.len() >= 3 && !around.overlaps => {
                let at = centroid(l.verts.iter().copied());
                one(&l.members, b, at, &boxes, around, tiling, budget, stop)?
            }
            _ => None,
        };
        joined.push(lens);
    }
    Ok(Lenses { closed, joined })
}

/// Whether the open lens of the branches `own` (row PF1093 rule 2: two curves from a
/// crossing node to the rims, one more rim to rim beside them) with net-side vertex box `b`
/// is no deeper than the coincidence: the closed-loop proof ([`one`]) over `b` with a margin,
/// clipped to the extent, against the other branches' boxes `boxes` and the touches.
pub(super) fn open_lens(
    own: &[usize],
    b: Extent2d,
    boxes: &[Option<Extent2d>],
    around: &Around<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    if around.overlaps {
        return Ok(false);
    }
    let plain = Tiling::plain(around.ne);
    Ok(one(own, b, b.mid(), boxes, around, &plain, budget, stop)?.is_some())
}

/// The mean of the points.
fn centroid(pts: impl ExactSizeIterator<Item = Point2>) -> Point2 {
    let n = pts.len() as f64;
    let sum = pts.fold((0.0, 0.0), |(x, y), uv| (x + uv.x, y + uv.y));
    Point2::new(sum.0 / n, sum.1 / n)
}

/// The proof for the loop of chains `own` with vertex box `b` and vertex centroid
/// `centroid`, over the pieces and their copies `tiling` places.
#[allow(clippy::too_many_arguments)]
fn one(
    own: &[usize],
    b: Extent2d,
    centroid: Point2,
    boxes: &[Option<Extent2d>],
    around: &Around<'_>,
    tiling: &Tiling,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point2>, SsiError> {
    let side = longer(&b);
    let Some(g_box) = (side > 0.0)
        .then(|| b.expanded(0.5 * side))
        .flatten()
        .and_then(|g| g.intersect(tiling.window))
        .filter(|g| tiling.fits(g))
    else {
        return Ok(None);
    };
    let meets = |o: &Extent2d| {
        tiling
            .shifts
            .iter()
            .any(|&t| moved(o, t).and_then(|o| o.intersect(g_box)).is_some())
    };
    let alone = boxes
        .iter()
        .enumerate()
        .all(|(j, o)| own.contains(&j) || o.is_none_or(|o| !meets(&o)))
        && around
            .near
            .iter()
            .all(|n| n.claim == Claim::Slope || !meets(&n.rect));
    if !alone {
        return Ok(None);
    }
    // A proved crossing of the field side's face rim in `G` is a zero of the field there, so
    // the loop (the only zero in `G`) runs through it: the loop crosses that rim, at two
    // places the caller proved farther apart than the reach, and is no one point however
    // shallow (row PF3434). It stays traced, and the face's piece of it is a curve.
    if around.crossings.iter().any(|&c| {
        tiling
            .shifts
            .iter()
            .any(|&t| g_box.contains_point(c + t, 0.0))
    }) {
        return Ok(None);
    }
    // The pieces (and their copies) over `G`, and whether they cover it.
    let mut fields = Vec::new();
    let mut area = Ivl::from(0.0);
    for (uv, bbox) in around.pieces {
        let parts: Vec<(Extent2d, Extent2d, Vec2)> = tiling
            .shifts
            .iter()
            .filter_map(|&t| {
                let at = moved(uv, t)?;
                at.intersect(g_box).map(|part| (at, part, t))
            })
            .collect();
        if parts.is_empty() {
            continue;
        }
        let built = || -> Option<(Bounded, Bounded, f64)> {
            let net = Net::of(around.ns, uv)?;
            let g = around.form.field(&net)?;
            let wk = net.weight_power(around.form.degree())?;
            let c = bounds(around.form, bbox, &net, around.tol)?.coincident;
            (c > 0.0).then_some((g, wk, c))
        };
        let Some((g, wk, c)) = built() else {
            return Ok(None);
        };
        for (at, part, shift) in parts {
            area = area + Ivl::from(part.x_length()) * Ivl::from(part.y_length());
            fields.push(Field {
                uv: at,
                shift,
                g: g.clone(),
                wk: wk.clone(),
                c,
            });
        }
    }
    let whole = Ivl::from(g_box.x_length()) * Ivl::from(g_box.y_length());
    if area.hi < whole.lo {
        return Ok(None);
    }
    // The sign outside the loop, at `G`'s corners.
    let corners = [
        g_box.min(),
        Point2::new(g_box.x_max(), g_box.y_min()),
        Point2::new(g_box.x_min(), g_box.y_max()),
        g_box.max(),
    ];
    let mut sign = None;
    for p in corners {
        let s = at(&fields, p).and_then(|(g, _, _)| {
            if g.lo > 0.0 {
                Some(1.0)
            } else if g.hi < 0.0 {
                Some(-1.0)
            } else {
                None
            }
        });
        match (s, sign) {
            (Some(s), None) => sign = Some(s),
            (Some(s), Some(t)) if s == t => {}
            _ => return Ok(None),
        }
    }
    let Some(s) = sign else {
        return Ok(None);
    };
    // The deepest point found: (s g / W^k, uv); the centroid first, which also answers a
    // deep loop at once.
    let mut best: Option<(f64, Point2)> = None;
    if let Some((g, w, c)) = at(&fields, centroid) {
        let sg = Ivl::from(s) * g;
        if (sg + Ivl::from(c) * w).hi < 0.0 {
            return Ok(None);
        }
        best = Some((sg.mid() / w.mid(), centroid));
    }
    let floor = longer(&g_box) / f64::from(1_u32 << LEVELS);
    let mut squares = 0_usize;
    for f in &fields {
        let mut stack = vec![(f.uv, f.g.clone(), f.wk.clone())];
        while let Some((rect, g, wk)) = stack.pop() {
            if rect.intersect(g_box).is_none() {
                continue;
            }
            budget.charge(1)?;
            stop.check()?;
            squares += 1;
            let Ok(p) = g.scale(s).add_scaled(&wk, f.c) else {
                return Ok(None);
            };
            if strict_sign(&p) == Some(1) {
                continue;
            }
            let (du, dv) = p.f.degrees();
            let e = casteljau_err(&p, du + dv);
            let mid = rect.mid();
            let inner = g_box.contains_point(mid, 0.0);
            if inner && (Ivl::from(p.f.eval(0.5, 0.5)) + Ivl::from(e)).hi < 0.0 {
                return Ok(None);
            }
            let depth = s * g.f.eval(0.5, 0.5) / wk.f.eval(0.5, 0.5);
            if inner && best.is_none_or(|(d, _)| depth < d) {
                best = Some((depth, mid));
            }
            if longer(&rect) <= floor || squares >= SQUARES {
                return Ok(None);
            }
            for (hu, hv) in [
                (Half::Lower, Half::Lower),
                (Half::Upper, Half::Lower),
                (Half::Lower, Half::Upper),
                (Half::Upper, Half::Upper),
            ] {
                let pick = |h: Half, lo: f64, hi: f64| {
                    let m = 0.5 * (lo + hi);
                    match h {
                        Half::Lower => (lo, m),
                        Half::Upper => (m, hi),
                    }
                };
                let (x0, x1) = pick(hu, rect.x_min(), rect.x_max());
                let (y0, y1) = pick(hv, rect.y_min(), rect.y_max());
                let Some(r) = Extent2d::from_bounds(x0, y0, x1, y1) else {
                    return Ok(None);
                };
                stack.push((r, g.quarter(hu, hv), wk.quarter(hu, hv)));
            }
        }
    }
    // The touch's uv in the extent: the deepest point moved back from the copy holding it.
    Ok(best.map(|(_, uv)| {
        let p = deepest(&fields, uv, s, &g_box);
        let t = fields
            .iter()
            .find(|f| f.uv.contains_point(p, 0.0))
            .map_or(Vec2::ZERO, |f| f.shift);
        if t == Vec2::ZERO {
            return p;
        }
        let ne = around.ne;
        Point2::new(
            (p.x - t.x).clamp(ne.x_min(), ne.x_max()),
            (p.y - t.y).clamp(ne.y_min(), ne.y_max()),
        )
    }))
}

/// `g`, `W^k` (each with its rounding) and the coincidence bound at `uv`, from the first
/// piece holding it.
fn at(fields: &[Field], uv: Point2) -> Option<(Ivl, Ivl, f64)> {
    let f = fields.iter().find(|f| f.uv.contains_point(uv, 0.0))?;
    let local = |x: f64, lo: f64, hi: f64| ((x - lo) / (hi - lo)).clamp(0.0, 1.0);
    let su = local(uv.x, f.uv.x_min(), f.uv.x_max());
    let sv = local(uv.y, f.uv.y_min(), f.uv.y_max());
    let value = |b: &Bounded| {
        let (du, dv) = b.f.degrees();
        let e = Ivl::from(casteljau_err(b, du + dv));
        let v = Ivl::from(b.f.eval(su, sv));
        Ivl::new((v - e).lo, (v + e).hi)
    };
    Some((value(&f.g), value(&f.wk), f.c))
}

/// The longer side of a box.
fn longer(b: &Extent2d) -> f64 {
    let d = b.size();
    d.x.max(d.y)
}

/// From `start`, a point of the lens, the stationary point of `s g` that Newton's method on
/// its gradient reaches within `G` and its piece, while `s g` keeps falling: the lens's
/// deepest point, where the closed forms answer a touch. `start` when the first step fails.
/// (`W^k` is left out: the point is only chosen here, and placed and checked by the caller.)
fn deepest(fields: &[Field], start: Point2, s: f64, g_box: &Extent2d) -> Point2 {
    let Some(f) = fields.iter().find(|f| f.uv.contains_point(start, 0.0)) else {
        return start;
    };
    let g = &f.g.f;
    let (gu, gv) = (g.deriv_u(), g.deriv_v());
    let (guu, guv, gvv) = (gu.deriv_u(), gu.deriv_v(), gv.deriv_v());
    let (x0, y0) = (f.uv.x_min(), f.uv.y_min());
    let (wx, wy) = (f.uv.x_length(), f.uv.y_length());
    let to_uv = |(a, b): (f64, f64)| Point2::new(x0 + a * wx, y0 + b * wy);
    let mut at = ((start.x - x0) / wx, (start.y - y0) / wy);
    let mut low = s * g.eval(at.0, at.1);
    for _ in 0..NEWTON {
        let (u, v) = at;
        let (p, q) = (gu.eval(u, v), gv.eval(u, v));
        let (h11, h12, h22) = (guu.eval(u, v), guv.eval(u, v), gvv.eval(u, v));
        let det = h11 * h22 - h12 * h12;
        if det.is_nan() || det == 0.0 {
            break;
        }
        let next = (u - (h22 * p - h12 * q) / det, v - (h11 * q - h12 * p) / det);
        let inside = (0.0..=1.0).contains(&next.0) && (0.0..=1.0).contains(&next.1);
        let value = s * g.eval(next.0, next.1);
        if !inside || !g_box.contains_point(to_uv(next), 0.0) || value.is_nan() || value > low {
            break;
        }
        (at, low) = (next, value);
    }
    to_uv(at)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_num::extent2d::Extent2d;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;

    use super::seams;

    /// A square tube of side `sqrt 2` about the z axis, one unit tall: degree 1 round its four
    /// sides along u over `[0, 4]` (its first and last rows one), straight along v over `[0, 1]`.
    /// No period of its own, so its seam is read from its end rows.
    fn tube() -> Surface {
        let corners = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
        let pts: Vec<[f64; 3]> = corners
            .iter()
            .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
            .collect();
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(5, 2, pts).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    }

    /// Row PF6110: the seam of a NURBS net whose end rows are one is read where an ask's box
    /// spans the whole length along it, and only there (a shorter box has none, and its end
    /// rows' certificate is not read for it); v, open, has none either way.
    #[test]
    fn a_closed_nets_seam_is_read_only_across_its_whole_length() {
        let s = tube();
        let whole = Extent2d::from_bounds(0.0, 0.0, 4.0, 1.0).unwrap();
        assert_eq!(seams(&s, &whole, 1e-9), [Some(4.0), None]);
        let part = Extent2d::from_bounds(0.0, 0.0, 2.5, 1.0).unwrap();
        assert_eq!(seams(&s, &part, 1e-9), [None, None]);
        let shifted = Extent2d::from_bounds(0.5, 0.0, 3.5, 1.0).unwrap();
        assert_eq!(seams(&s, &shifted, 1e-9), [None, None]);
    }
}
