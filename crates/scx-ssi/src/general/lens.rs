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
//! by half its own size each way (and clipped to the extent). The trace claims every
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
//! closed within [`LEVELS`] halvings below twice the loop's size each way or [`SQUARES`] squares
//! (a square is halved in the parameter it is coarser in against the loop), and any
//! piece of `G` no pair names (it is apart from the field side by the survey's boxes, so a
//! lens reaching it is deep). A loop within the shifts and the net's distance of the
//! coincidence (`c` is `m (tol - shift - delta)`, not `m tol`) stays traced: the proof errs
//! only towards the trace. `c` is taken over what `G` holds of the piece, so that `m` is the
//! gradient at the loop: over a quarter of a rod it is so much less that a lens half as deep as
//! the coincidence stayed traced (PF11532).
//!
//! A loop about a corner of a net side that is periodic (a torus's `u = v = 0`, say) is
//! cut by the seams into open chains whose ends lie on the extent's rims. Where the extent
//! spans a whole period those two rims are one seam, so [`seam_loops`] joins chains whose
//! ends meet across it (by the slack `link` joins pieces with) into one loop, in uv
//! unwrapped across the seams. The proof is then the same, over `G` in that unwrapped uv:
//! the pieces are read with their copies a period away, `G` stays narrower than a period
//! (so no copy overlaps another), and the other chains and touches are met with their
//! copies too (research 74, the seam loops as built 12-01).
//!
//! # A lens cut by a rim (PF11532)
//!
//! Where one rim of the net side's extent cuts a loop, a chain is left whose two ends lie on
//! that rim (or chains, joined across the seams, whose two free ends do: [`rim_loops`]). The
//! chain and the rim's stretch between its ends bound what the extent holds of the lens, `G`
//! is clipped at the rim, and the proof is the same: inside, every point is within the
//! coincidence. The touch is then the lens's deepest point on the rim ([`deepest_on`]), where
//! the rim's own edge touches the field surface: that edge bounds the next face too, whose
//! part of the lens is cut by the same rim, and the two parts are one touch. Two rods whose
//! walls part by less than the resolution at one rod's foot are so read as they are read
//! where they touch half way up. A chain between two rims stays traced.
//!
//! Only the caller's operation says that such a lens goes ([`super::RimCrossing::Gone`]): a
//! subtraction and a common part leave it out, and a union keeps it as the surfaces' crossing.

use std::collections::{BTreeMap, BTreeSet};

use scx_algo::bernstein::{Bernstein2, Bounded, Half};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs_surface::{ParamAxis, closure};
use scx_surface::Surface;

use super::feet::Meter;
use super::field::bounds;
use super::implicit::Implicit;
use super::net::Net;
use super::zeros::{Chain, Claim, Near, Open, RIM_ULPS, casteljau_err, strict_sign};
use crate::error::SsiError;

/// Halvings below twice the loop's size, in each parameter, past which a square the coefficients do not settle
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
    /// The rim that closes the loop, where one does ([`rim_loops`]).
    rim: Option<Rim>,
}

/// A rim of the net side's extent that is no seam.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Rim {
    /// The parameter fixed along it: 0 for `u`, 1 for `v`.
    dir: usize,
    /// Whether it is the upper one.
    upper: bool,
    /// The parameter's value on it.
    at: f64,
}

/// A chain's end on a seam's rim: the chain, which end, its point, its port's slack, the
/// seam's direction and whether the rim is the upper one.
type SeamEnd = (usize, usize, Point2, f64, usize, bool);

/// Each seam end's one partner on the opposite rim, by chain and end: the partner's chain and
/// end, the seam's direction, and whether the end asked of is on the upper rim.
type Partners = BTreeMap<(usize, usize), (usize, usize, usize, bool)>;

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
/// ports' slack (`ports`, as `link` joins pieces), and walking the joins comes back to the
/// first chain's start having crossed each seam as often one way as the other (a loop that
/// winds about the surface encloses no lens). The rest are left as they are.
///
/// One unit for each chain, port, end met and vertex copied, paid before it is read.
pub(super) fn seam_loops(
    chains: &[Chain],
    ne: &Extent2d,
    seams: [Option<f64>; 2],
    ports: impl Iterator<Item = (Point2, f64)>,
    meter: &mut Meter<'_>,
) -> Result<Vec<SeamLoop>, SsiError> {
    if seams.iter().all(Option::is_none) {
        return Ok(Vec::new());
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
    let mut eligible = Vec::new();
    for (i, c) in chains.iter().enumerate() {
        meter.pay(1)?;
        if c.ends != Some([Open::Rim, Open::Rim]) {
            continue;
        }
        if let (Some(&(a, _)), Some(&(b, _))) = (c.verts.first(), c.verts.last())
            && let [Some(x), Some(y)] = [a, b].map(|p| side(p).map(|s| (p, s)))
        {
            eligible.push((i, [x, y]));
        }
    }
    if eligible.is_empty() {
        return Ok(Vec::new());
    }
    let reach = slacks(ports, meter)?;
    // (chain, end, point, slack, direction, upper) for every end of an eligible chain.
    let mut ends = Vec::new();
    for (i, found) in eligible {
        if let [Some(r), Some(s)] = found.map(|(p, _)| reach.get(&bits(p)).copied()) {
            for (e, ((p, (d, up)), r)) in found.into_iter().zip([r, s]).enumerate() {
                ends.push((i, e, p, r, d, up));
            }
        }
    }
    let partner = partners(&ends, meter)?;
    let mutual = |k| mutual(&partner, k);
    let mut seen = vec![false; chains.len()];
    let mut out = Vec::new();
    for &(i0, e0, ..) in &ends {
        if e0 != 0 || seen.get(i0) != Some(&false) {
            continue;
        }
        let (mut cur, mut enter) = (i0, 0_usize);
        // Periods crossed along `u` and `v` so far, up positive.
        let mut wound = [0_i32; 2];
        let mut walk = Vec::new();
        let closed = loop {
            meter.pay(1)?;
            if let Some(s) = seen.get_mut(cur) {
                *s = true;
            }
            let [tu, tv] = [0, 1].map(|d| {
                let w = wound.get(d).copied().unwrap_or(0);
                seams
                    .get(d)
                    .copied()
                    .flatten()
                    .map_or(0.0, |p| f64::from(w) * p)
            });
            walk.push((cur, enter, Vec2::new(tu, tv)));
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
        if closed && walk.len() > 1 {
            out.push(joined(chains, &walk, None, meter)?);
        }
    }
    Ok(out)
}

/// The loop of the chains of `walk`, each entered by the end named there and moved by its shift, their
/// vertices paid for before they are copied.
fn joined(
    chains: &[Chain],
    walk: &[(usize, usize, Vec2)],
    rim: Option<Rim>,
    meter: &mut Meter<'_>,
) -> Result<SeamLoop, SsiError> {
    let mut verts = Vec::new();
    for &(i, enter, by) in walk {
        let c = chains.get(i).map_or(&[][..], |c| &c.verts);
        meter.pay(c.len())?;
        let shift = |(p, _): &(Point2, f64)| *p + by;
        if enter == 0 {
            verts.extend(c.iter().map(shift));
        } else {
            verts.extend(c.iter().rev().map(shift));
        }
    }
    Ok(SeamLoop {
        verts,
        members: walk.iter().map(|w| w.0).collect(),
        rim,
    })
}

/// A point's bits, which name the port a chain's end stands at.
fn bits(p: Point2) -> [u64; 2] {
    [p.x.to_bits(), p.y.to_bits()]
}

/// The largest slack of the ports at each point.
fn slacks(
    ports: impl Iterator<Item = (Point2, f64)>,
    meter: &mut Meter<'_>,
) -> Result<BTreeMap<[u64; 2], f64>, SsiError> {
    let mut out = BTreeMap::new();
    for (p, s) in ports {
        meter.pay(1)?;
        out.entry(bits(p))
            .and_modify(|most: &mut f64| *most = most.max(s))
            .or_insert(s);
    }
    Ok(out)
}

/// Each end's one partner on the opposite rim of its seam, within the larger of the two
/// slacks; an end with none, or with more than one, has no partner.
///
/// The ends of each rim are looked up in order along it, so an end meets only those within the largest
/// slack on the opposite rim, and no more once a second one fits. One unit for each end met.
fn partners(ends: &[SeamEnd], meter: &mut Meter<'_>) -> Result<Partners, SsiError> {
    let along = |p: Point2, d: usize| if d == 0 { p.y } else { p.x };
    let mut rims: BTreeMap<(usize, bool), (Vec<&SeamEnd>, f64)> = BTreeMap::new();
    for end in ends {
        meter.pay(1)?;
        let (on, most) = rims.entry((end.4, end.5)).or_default();
        on.push(end);
        *most = most.max(end.3);
    }
    for (&(d, _), (on, _)) in &mut rims {
        on.sort_by(|x, y| along(x.2, d).total_cmp(&along(y.2, d)));
    }
    let mut partner = Partners::new();
    for &(i, e, p, r, d, up) in ends {
        meter.pay(1)?;
        let Some((on, most)) = rims.get(&(d, !up)) else {
            continue;
        };
        let (at, far) = (along(p, d), r.max(*most));
        let first = on.partition_point(|q| at - along(q.2, d) > far);
        let mut found = None;
        for &&(j, f, q, s, ..) in on.iter().skip(first) {
            meter.pay(1)?;
            let off = along(q, d) - at;
            if off > far {
                break;
            }
            if (j, f) != (i, e) && off.abs() <= r.max(s) && found.replace((j, f)).is_some() {
                found = None;
                break;
            }
        }
        if let Some((j, f)) = found {
            partner.insert((i, e), (j, f, d, up));
        }
    }
    Ok(partner)
}

/// Whether `k`'s partner has `k` as its partner.
fn mutual(partner: &Partners, k: (usize, usize)) -> bool {
    partner
        .get(&k)
        .is_some_and(|&(j, f, ..)| partner.get(&(j, f)).is_some_and(|&(i, e, ..)| (i, e) == k))
}

/// The chains, joined across the seams as [`seam_loops`] joins them, whose two free ends lie
/// on one rim of the extent that is no seam: with the rim's stretch between the ends, each is
/// a loop (module docs, "A lens cut by a rim"). `loops` holds the chains answered already.
/// Paid as [`seam_loops`] is.
pub(super) fn rim_loops(
    chains: &[Chain],
    loops: &[SeamLoop],
    ne: &Extent2d,
    seams: [Option<f64>; 2],
    ports: impl Iterator<Item = (Point2, f64)>,
    meter: &mut Meter<'_>,
) -> Result<Vec<SeamLoop>, SsiError> {
    let at = |x: f64, b: f64| (x - b).abs() <= RIM_ULPS * f64::EPSILON * b.abs().max(1.0);
    // The one rim an end lies on, and whether it is a seam's.
    let side = |p: Point2| {
        let rims = [
            (p.x, 0, false, ne.x_min()),
            (p.x, 0, true, ne.x_max()),
            (p.y, 1, false, ne.y_min()),
            (p.y, 1, true, ne.y_max()),
        ];
        let mut on = rims
            .into_iter()
            .filter(|&(x, _, _, b)| at(x, b))
            .map(|(_, dir, upper, at)| Rim { dir, upper, at });
        let rim = on.next()?;
        on.next()
            .is_none()
            .then(|| (rim, seams.get(rim.dir).copied().flatten().is_some()))
    };
    let mut answered = vec![false; chains.len()];
    for l in loops {
        meter.pay(l.members.len())?;
        for &i in &l.members {
            if let Some(a) = answered.get_mut(i) {
                *a = true;
            }
        }
    }
    let mut on_seams = Vec::new();
    let mut free: BTreeMap<(usize, usize), Rim> = BTreeMap::new();
    for (i, (c, answered)) in chains.iter().zip(answered).enumerate() {
        meter.pay(1)?;
        if c.ends != Some([Open::Rim, Open::Rim]) || answered {
            continue;
        }
        let (Some(&(a, _)), Some(&(b, _))) = (c.verts.first(), c.verts.last()) else {
            continue;
        };
        let (Some(x), Some(y)) = (side(a), side(b)) else {
            continue;
        };
        for (e, (p, (rim, seam))) in [(a, x), (b, y)].into_iter().enumerate() {
            if seam {
                on_seams.push((i, e, p, rim));
            } else {
                free.insert((i, e), rim);
            }
        }
    }
    if free.is_empty() {
        return Ok(Vec::new());
    }
    let mut across: Vec<SeamEnd> = Vec::new();
    if !on_seams.is_empty() {
        let reach = slacks(ports, meter)?;
        for (i, e, p, rim) in on_seams {
            if let Some(&r) = reach.get(&bits(p)) {
                across.push((i, e, p, r, rim.dir, rim.upper));
            }
        }
    }
    let partner = partners(&across, meter)?;
    let mut done: BTreeSet<(usize, usize)> = BTreeSet::new();
    let mut out = Vec::new();
    for (&(i0, e0), &rim) in &free {
        meter.pay(1)?;
        if done.contains(&(i0, e0)) {
            continue;
        }
        let (mut cur, mut enter) = (i0, e0);
        let mut by = Vec2::ZERO;
        let mut walk = Vec::new();
        // Partners are mutual and a free end has none, so no chain is met twice and the walk ends.
        let last = loop {
            meter.pay(1)?;
            walk.push((cur, enter, by));
            let leave = (cur, 1 - enter);
            if let Some(&r) = free.get(&leave) {
                break Some((leave, r));
            }
            let Some(&(j, f, d, up)) = partner.get(&leave).filter(|_| mutual(&partner, leave))
            else {
                break None;
            };
            let period = seams.get(d).copied().flatten().unwrap_or(0.0);
            let step = if up { period } else { -period };
            by += if d == 0 {
                Vec2::new(step, 0.0)
            } else {
                Vec2::new(0.0, step)
            };
            (cur, enter) = (j, f);
        };
        let Some((end, r)) = last else { continue };
        done.insert(end);
        if r == rim {
            out.push(joined(chains, &walk, Some(rim), meter)?);
        }
    }
    Ok(out)
}

/// For each chain, the net uv of its touch when it is a closed loop proved no deeper than
/// the coincidence, and the same for each seam loop (module docs); `None` keeps it. Each vertex read
/// and each branch, touch, crossing and piece a loop is held against is paid for ([`one`]).
pub(super) fn shallow(
    chains: &[Chain],
    loops: &[SeamLoop],
    around: &Around<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Lenses, SsiError> {
    let mut boxes: Vec<Option<Extent2d>> = Vec::with_capacity(chains.len());
    for c in chains {
        let mut meter = Meter {
            budget: &mut *budget,
            stop,
        };
        meter.pay(c.verts.len())?;
        boxes.push(Extent2d::hull(c.verts.iter().map(|(uv, _)| *uv)));
    }
    let plain = Tiling::plain(around.ne);
    let mut closed = Vec::with_capacity(chains.len());
    for (i, chain) in chains.iter().enumerate() {
        let lens = match boxes.get(i).copied().flatten() {
            Some(b) if chain.ends.is_none() && chain.verts.len() >= 3 && !around.overlaps => {
                let at = centroid(chain.verts.iter().map(|(uv, _)| *uv));
                one(&[i], b, (at, None), &boxes, around, &plain, budget, stop)?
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
                let own = &l.members;
                one(own, b, (at, l.rim), &boxes, around, tiling, budget, stop)?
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
    let at = (b.mid(), None);
    Ok(one(own, b, at, boxes, around, &plain, budget, stop)?.is_some())
}

/// The mean of the points.
fn centroid(pts: impl ExactSizeIterator<Item = Point2>) -> Point2 {
    let n = pts.len() as f64;
    let sum = pts.fold((0.0, 0.0), |(x, y), uv| (x + uv.x, y + uv.y));
    Point2::new(sum.0 / n, sum.1 / n)
}

/// The proof for the loop of chains `own` with vertex box `b` and vertex centroid
/// `centroid`, over the pieces and their copies `tiling` places; `rim` closes the loop, where
/// a rim does, and holds its touch.
///
/// What it is held against is looked at one by one, a unit each before it is, whether it meets the
/// loop or not: the branches' boxes, the touches, the crossings and the pieces.
#[allow(clippy::too_many_arguments)]
fn one(
    own: &[usize],
    b: Extent2d,
    (centroid, rim): (Point2, Option<Rim>),
    boxes: &[Option<Extent2d>],
    around: &Around<'_>,
    tiling: &Tiling,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point2>, SsiError> {
    let side = longer(&b);
    // The loop's own size each way: a lens of two rods leaning by a degree is 70 times as long
    // as it is wide (PF11532). Half of it is the margin about the loop, so that `G` does not
    // reach over what lies beside a slim loop; a square is halved where it is the coarser.
    let least = side / f64::from(1_u32 << LEVELS);
    let own_size = [b.x_length(), b.y_length()].map(|x| x.max(least));
    let Some(g_box) = (side > 0.0)
        .then(|| b.expanded_vec(Vec2::new(0.5 * own_size[0], 0.5 * own_size[1])))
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
    let mut meter = Meter {
        budget: &mut *budget,
        stop,
    };
    // Its own chains in order, passed as the boxes are.
    meter.pay(own.len())?;
    let mut own = own.to_vec();
    own.sort_unstable();
    let mut own = own.into_iter().peekable();
    for (j, o) in boxes.iter().enumerate() {
        meter.pay(1)?;
        let mut mine = false;
        while own.next_if(|&k| k <= j).is_some() {
            mine = true;
        }
        if !mine && o.is_some_and(|o| meets(&o)) {
            return Ok(None);
        }
    }
    for n in around.near {
        meter.pay(1)?;
        if n.claim != Claim::Slope && meets(&n.rect) {
            return Ok(None);
        }
    }
    // A proved crossing of the field side's face rim in `G` is a zero of the field there, so
    // the loop (the only zero in `G`) runs through it: the loop crosses that rim, at two
    // places the caller proved farther apart than the reach, and is no one point however
    // shallow (row PF3434). It stays traced, and the face's piece of it is a curve.
    for &c in around.crossings {
        meter.pay(1)?;
        let mut copies = tiling.shifts.iter();
        if copies.any(|&t| g_box.contains_point(c + t, 0.0)) {
            return Ok(None);
        }
    }
    // The pieces (and their copies) over `G`, and whether they cover it.
    let mut fields = Vec::new();
    let mut area = Ivl::from(0.0);
    for (uv, bbox) in around.pieces {
        budget.charge(1)?;
        stop.check()?;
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
        // A unit for the piece's field, before it is made, and one for each net over a part.
        budget.charge(1)?;
        stop.check()?;
        let made = || -> Option<(Net, Bounded, Bounded, f64)> {
            let net = Net::of(around.ns, uv)?;
            let g = around.form.field(&net)?;
            let wk = net.weight_power(around.form.degree())?;
            let whole = bounds(around.form, bbox, &net, around.tol)?.coincident;
            Some((net, g, wk, whole))
        };
        let Some((net, g, wk, whole)) = made() else {
            return Ok(None);
        };
        // perf: PF11532: one more net over what `G` holds of the piece, per loop: over a
        // quarter of a rod the least gradient is far below the one at the loop.
        let mut near = Some(f64::INFINITY);
        for &(_, part, t) in &parts {
            budget.charge(1)?;
            stop.check()?;
            let held = || -> Option<f64> {
                let part = moved(&part, Vec2::ZERO - t)?.intersect(*uv)?;
                let mut held = Net::of(around.ns, &part)?;
                held.delta = held.delta.max(net.delta);
                let bbox = around.ns.box_over(part)?;
                Some(bounds(around.form, &bbox, &held, around.tol)?.coincident)
            };
            near = near.zip(held()).map(|(c, x)| c.min(x));
            if near.is_none() {
                break;
            }
        }
        let c = near.map_or(whole, |x| whole.max(x));
        if c.is_nan() || c <= 0.0 {
            return Ok(None);
        }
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
            let coarse = [
                0.5 * rect.x_length() / own_size[0],
                0.5 * rect.y_length() / own_size[1],
            ];
            let floor = 1.0 / f64::from(1_u32 << LEVELS);
            if coarse[0].max(coarse[1]) <= floor || squares >= SQUARES {
                return Ok(None);
            }
            let m = rect.mid();
            let us: &[(Option<Half>, f64, f64)] = &[
                (Some(Half::Lower), rect.x_min(), m.x),
                (Some(Half::Upper), m.x, rect.x_max()),
            ];
            let vs: &[(Option<Half>, f64, f64)] = &[
                (Some(Half::Lower), rect.y_min(), m.y),
                (Some(Half::Upper), m.y, rect.y_max()),
            ];
            let (whole_u, whole_v) = (
                [(None, rect.x_min(), rect.x_max())],
                [(None, rect.y_min(), rect.y_max())],
            );
            let us = if coarse[1] >= 2.0 * coarse[0] {
                &whole_u
            } else {
                us
            };
            let vs = if coarse[0] >= 2.0 * coarse[1] {
                &whole_v
            } else {
                vs
            };
            for &(hu, x0, x1) in us {
                for &(hv, y0, y1) in vs {
                    let Some(r) = Extent2d::from_bounds(x0, y0, x1, y1) else {
                        return Ok(None);
                    };
                    stack.push((r, part_of(&g, hu, hv), part_of(&wk, hu, hv)));
                }
            }
        }
    }
    // The touch's uv in the extent: the deepest point moved back from the copy holding it.
    Ok(best.map(|(_, uv)| {
        let p = match rim {
            Some(rim) => deepest_on(&fields, rim, b.mid(), s, &g_box),
            None => deepest(&fields, uv, s, &g_box),
        };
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

/// The half `u` by the half `v` of the square of `p`, `None` all of that parameter.
fn part_of(p: &Bounded, u: Option<Half>, v: Option<Half>) -> Bounded {
    let half = |p: &Bounded, h: Half| {
        let [lower, upper] = p.halves_u();
        match h {
            Half::Lower => lower,
            Half::Upper => upper,
        }
    };
    match (u, v) {
        (Some(u), Some(v)) => p.quarter(u, v),
        (Some(u), None) => half(p, u),
        (None, Some(v)) => half(&p.transpose_uv(), v).transpose_uv(),
        (None, None) => p.clone(),
    }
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

/// From `start`, a point of the lens, the stationary point of `s g / W^k` that Newton's method
/// reaches within `G`, each step read on the piece it stands in, while the value keeps falling:
/// the lens's deepest point, where the closed forms answer a touch. `start` when the first step
/// fails. (Without `W^k` the point lay 2.3e-4 up the wall of a rod leaning by a degree, 5e-6 deep,
/// and was no longer the place where the other wall's seam touches: PF11532. Held to the piece of
/// `start`, a lens over the line between two pieces had its touch up to 2e-3 beside that point, in
/// another place for each order of the two surfaces: issue #4792.)
fn deepest(fields: &[Field], start: Point2, s: f64, g_box: &Extent2d) -> Point2 {
    let on = |p: Point2| fields.iter().find(|f| f.uv.contains_point(p, 0.0));
    let Some(mut f) = on(start) else {
        return start;
    };
    // `[d/du, d/dv, d2/du2, d2/dudv, d2/dv2]` of `g` and of `W^k`.
    let slopes = |f: &Field| {
        [&f.g.f, &f.wk.f].map(|h| {
            let (hu, hv) = (h.deriv_u(), h.deriv_v());
            let (huu, huv, hvv) = (hu.deriv_u(), hu.deriv_v(), hv.deriv_v());
            [hu, hv, huu, huv, hvv]
        })
    };
    let ratio = |f: &Field, u: f64, v: f64| f.g.f.eval(u, v) / f.wk.f.eval(u, v);
    let to_uv = |f: &Field, (a, b): (f64, f64)| {
        Point2::new(
            f.uv.x_min() + a * f.uv.x_length(),
            f.uv.y_min() + b * f.uv.y_length(),
        )
    };
    let local = |f: &Field, p: Point2| {
        (
            (p.x - f.uv.x_min()) / f.uv.x_length(),
            (p.y - f.uv.y_min()) / f.uv.y_length(),
        )
    };
    let mut parts = slopes(f);
    let mut at = local(f, start);
    let mut low = s * ratio(f, at.0, at.1);
    for _ in 0..NEWTON {
        let (u, v) = at;
        // Where `g / W^k` is least, `g - r W^k` has no slope, `r` its value there.
        let r = ratio(f, u, v);
        let [g, w] = parts.each_ref().map(|h| h.each_ref().map(|d| d.eval(u, v)));
        let ([p, q, h11, h12, h22], [wu, wv, wuu, wuv, wvv]) = (g, w);
        let (p, q) = (p - r * wu, q - r * wv);
        let (h11, h12, h22) = (h11 - r * wuu, h12 - r * wuv, h22 - r * wvv);
        let det = h11 * h22 - h12 * h12;
        if det.is_nan() || det == 0.0 {
            break;
        }
        let next = (u - (h22 * p - h12 * q) / det, v - (h11 * q - h12 * p) / det);
        let inside = (0.0..=1.0).contains(&next.0) && (0.0..=1.0).contains(&next.1);
        let value = s * ratio(f, next.0, next.1);
        let to = to_uv(f, next);
        if !g_box.contains_point(to, 0.0) || value.is_nan() || value > low {
            break;
        }
        if inside {
            (at, low) = (next, value);
        } else if let Some(beside) = on(to) {
            f = beside;
            (parts, at) = (slopes(f), local(f, to));
            low = s * ratio(f, at.0, at.1);
        } else {
            break;
        }
    }
    to_uv(f, at)
}

/// The place on `rim` where `s g / W^k` is least: from beside `start`, by Newton's method along the
/// rim, each step read on the piece it stands in, within `G`. (Only chosen here, as
/// [`deepest`]'s: a step that does not lower it ends it.)
fn deepest_on(fields: &[Field], rim: Rim, start: Point2, s: f64, g_box: &Extent2d) -> Point2 {
    let on = |x: f64| match rim.dir {
        0 => Point2::new(rim.at, x.clamp(g_box.y_min(), g_box.y_max())),
        _ => Point2::new(x.clamp(g_box.x_min(), g_box.x_max()), rim.at),
    };
    // `s g / W^k` at `p`, and the step along the rim to where its slope is 0, as in `deepest`.
    let read = |p: Point2| -> Option<(f64, f64)> {
        let f = fields.iter().find(|f| f.uv.contains_point(p, 0.0))?;
        let (wx, wy) = (f.uv.x_length(), f.uv.y_length());
        let (x, y) = ((p.x - f.uv.x_min()) / wx, (p.y - f.uv.y_min()) / wy);
        let r = f.g.f.eval(x, y) / f.wk.f.eval(x, y);
        let [(g1, g2), (w1, w2)] = [&f.g.f, &f.wk.f].map(|h| {
            let turn = |h: &Bernstein2| {
                if rim.dir == 0 {
                    h.deriv_v()
                } else {
                    h.deriv_u()
                }
            };
            let first = turn(h);
            (first.eval(x, y), turn(&first).eval(x, y))
        });
        let len = if rim.dir == 0 { wy } else { wx };
        Some((s * r, -(g1 - r * w1) / (g2 - r * w2) * len))
    };
    let along = |p: Point2| if rim.dir == 0 { p.y } else { p.x };
    let mut p = on(along(start));
    let Some((mut low, mut step)) = read(p) else {
        return p;
    };
    for _ in 0..NEWTON {
        let next = on(along(p) + step);
        match read(next) {
            Some((v, d)) if v < low && next != p => (p, low, step) = (next, v, d),
            _ => break,
        }
    }
    p
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;
    use std::sync::atomic::{AtomicUsize, Ordering};

    use scx_num::budget::{Budget, Stop};
    use scx_num::extent2d::Extent2d;
    use scx_num::extent3d::Extent3d;
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Plane, Surface};

    use super::super::implicit::Implicit;
    use super::{
        Around, Chain, Claim, Meter, Near, Open, SeamLoop, Tiling, one, rim_loops, seam_loops,
        seams, shallow,
    };
    use crate::error::SsiError;

    const TOL: f64 = 1e-5;

    fn square(half: f64) -> Extent2d {
        Extent2d::from_bounds(-half, -half, half, half).unwrap()
    }

    /// The bowl `x = u, y = v, z = 0.001 (u^2 + v^2) - d` over `[-1, 1]^2`, one patch: `d` deep under
    /// the plane `z = 0`, at its middle.
    fn bowl(d: f64) -> Surface {
        let (at, sq) = ([-1.0, 0.0, 1.0], [1.0, -1.0, 1.0]);
        let pts = (0..3)
            .flat_map(|i| (0..3).map(move |j| [at[i], at[j], 0.001 * (sq[i] + sq[j]) - d]))
            .collect();
        let knots = || KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]).unwrap();
        let net = Net::new(3, 3, pts).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(knots(), knots(), net, None).unwrap(),
        ))
    }

    /// The proof for the bowl's loop, over `pieces`.
    fn read(
        d: f64,
        pieces: &[Extent2d],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Point2>, SsiError> {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let z = Frame::new(Point3::ORIGIN, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let form = Implicit::of(&Surface::Plane(Plane::new(z))).unwrap();
        let (ns, ne) = (bowl(d), square(1.0));
        let pieces: Vec<(Extent2d, Extent3d)> = (pieces.iter())
            .map(|uv| (*uv, ns.box_over(uv.intersect(ne).unwrap()).unwrap()))
            .collect();
        let around = Around {
            ns: &ns,
            ne: &ne,
            form: &form,
            pieces: &pieces,
            near: &[],
            overlaps: false,
            tol: TOL,
            seams: [None, None],
            crossings: &[],
        };
        let b = square((d / 0.001).sqrt());
        let plain = Tiling::plain(&ne);
        let own = [Some(b)];
        one(
            &[0],
            b,
            (Point2::ORIGIN, None),
            &own,
            &around,
            &plain,
            budget,
            stop,
        )
    }

    /// PF11532: against a plane placed exactly the loop is a touch as soon as it is less deep than the
    /// tolerance, by the proof's own rounding (`1e-14` here), and at the tolerance it stays.
    #[test]
    fn a_loop_is_a_touch_up_to_the_tolerance() {
        for (d, touch) in [
            (5e-6, true),
            (9.99e-6, true),
            (9.999_995e-6, true),
            (1e-5, false),
            (1.001e-5, false),
        ] {
            let mut budget = Budget::unlimited();
            let got = read(d, &[square(1.0)], &mut budget, &Stop::new()).unwrap();
            assert_eq!(got.is_some(), touch, "{d:e}");
            assert!(got.is_none_or(|p| p.distance(Point2::ORIGIN) < 1e-12));
            assert!(budget.used() >= 2, "{d:e}: {}", budget.used());
        }
    }

    /// PF11532: the fields and nets are charged, and the stop is read, before each is made: also those of
    /// a piece that gives none, and of pieces found not to cover the loop.
    #[test]
    fn the_fields_are_charged_before_they_are_made() {
        let quarters: Vec<Extent2d> = [[-1.0, -1.0], [0.0, -1.0], [-1.0, 0.0], [0.0, 0.0]]
            .map(|[x, y]| Extent2d::from_bounds(x, y, x + 1.0, y + 1.0).unwrap())
            .to_vec();
        let stop = Stop::new();
        let mut all = Budget::unlimited();
        assert!(read(5e-6, &quarters, &mut all, &stop).unwrap().is_some());
        // Its own chain and the one box, and three for each of the four, all before the first square.
        for grant in 0..14 {
            let mut short = Budget::new(grant);
            let got = read(5e-6, &quarters, &mut short, &stop);
            assert!(matches!(got, Err(SsiError::Budget(_))), "{grant}: {got:?}");
            assert_eq!(short.used(), grant + 1);
        }
        // What the caller has spent already stays spent.
        let mut spent = Budget::unlimited();
        spent.charge(100).unwrap();
        read(5e-6, &quarters, &mut spent, &stop).unwrap();
        assert_eq!(spent.used(), 100 + all.used());
        // The last quarter missing: known only when the others are made.
        let mut miss = Budget::unlimited();
        assert_eq!(read(5e-6, &quarters[..3], &mut miss, &stop).unwrap(), None);
        assert_eq!(miss.used(), 11);
        // A piece past the patch has no net.
        let past = Extent2d::from_bounds(-1.0, -1.0, 1.5, 1.0).unwrap();
        let mut failed = Budget::unlimited();
        assert_eq!(read(5e-6, &[past], &mut failed, &stop).unwrap(), None);
        assert_eq!(failed.used(), 4);
        let set = Stop::new();
        set.set();
        let mut stopped = Budget::unlimited();
        let got = read(5e-6, &quarters, &mut stopped, &set);
        assert!(matches!(got, Err(SsiError::Stopped)), "{got:?}");
        assert_eq!(stopped.used(), 1);
    }

    /// A chain from rim to rim over `pts`.
    fn open(pts: &[(f64, f64)]) -> Chain {
        Chain {
            verts: pts.iter().map(|&(x, y)| (Point2::new(x, y), 0.0)).collect(),
            ends: Some([Open::Rim, Open::Rim]),
            sag: 0.0,
            net: 0.0,
            d2: 0.0,
        }
    }

    /// The loops of `chains` over the square of half side 1, across its seams along `u` where `seam`
    /// and then at its rims, as [`traced`](super::super::field::traced) asks for them, every end a port.
    fn cut_loops(
        chains: &[Chain],
        seam: bool,
        budget: &mut Budget,
        stop: &Stop,
        port: impl Fn(),
    ) -> Result<[usize; 2], SsiError> {
        let ne = square(1.0);
        let seams = [seam.then_some(2.0), None];
        let ports = || {
            let ends = chains
                .iter()
                .flat_map(|c| [c.verts.first(), c.verts.last()]);
            ends.flatten().map(|v| (v.0, 1e-9)).inspect(|_| port())
        };
        let mut meter = Meter { budget, stop };
        let across = seam_loops(chains, &ne, seams, ports(), &mut meter)?;
        let at_rims = rim_loops(chains, &across, &ne, seams, ports(), &mut meter)?;
        Ok([across.len(), at_rims.len()])
    }

    /// PF11532: the loops cut open are looked for in work that grows as the chains do, every pass of it
    /// paid for and stopped: loops cut by a rim, chains from rim to rim (none), loops a seam cuts in two,
    /// loops both cut, and ends on a seam that all fit each other (none).
    #[test]
    fn cut_loops_are_found_in_linear_work_and_paid_for() {
        type Make = fn(f64) -> Vec<Chain>;
        let kinds: [(Make, bool, [usize; 2]); 5] = [
            (
                |x| vec![open(&[(x, -1.0), (x, 0.0), (x + 1e-5, -1.0)])],
                false,
                [0, 1],
            ),
            (
                |x| vec![open(&[(x, -1.0), (x, 0.0), (x, 1.0)])],
                false,
                [0, 0],
            ),
            (
                |x| {
                    let half = |u: f64| open(&[(u, x), (0.5 * u, x), (u, x + 1e-5)]);
                    vec![half(-1.0), half(1.0)]
                },
                true,
                [1, 0],
            ),
            (
                |x| {
                    let half = |u: f64| open(&[(u, x), (u * (0.5 - 0.4 * x), -1.0)]);
                    vec![half(-1.0), half(1.0)]
                },
                true,
                [0, 1],
            ),
            (
                |x| {
                    let half = |u: f64| open(&[(u, 1e-13 * x), (0.5 * u, -1.0)]);
                    vec![half(-1.0), half(1.0)]
                },
                true,
                [0, 0],
            ),
        ];
        for (k, (make, seam, each)) in kinds.into_iter().enumerate() {
            let chains = |n: u32| -> Vec<Chain> {
                (0..n)
                    .flat_map(|i| make(1.8 * f64::from(i) / f64::from(n) - 0.9))
                    .collect()
            };
            let work = |n: u32| {
                let mut all = Budget::unlimited();
                let got = cut_loops(&chains(n), seam, &mut all, &Stop::new(), || ()).unwrap();
                assert_eq!(got, each.map(|e| e * n as usize), "kind {k}, {n}");
                all.used()
            };
            let (one, two) = (work(1000), work(2000));
            assert!(
                two <= 2 * one + 8 && one <= 40_000,
                "kind {k}: {one}, {two}"
            );
            // Every unit is asked for: one short refuses wherever it falls.
            let few = chains(3);
            for grant in 0..work(3) {
                let got = cut_loops(&few, seam, &mut Budget::new(grant), &Stop::new(), || ());
                assert!(matches!(got, Err(SsiError::Budget(_))), "kind {k}, {grant}");
            }
            // A stop set with the last port read for the seams.
            if seam {
                let (stop, read) = (Stop::new(), AtomicUsize::new(1));
                let got = cut_loops(&few, seam, &mut Budget::unlimited(), &stop, || {
                    if read.fetch_add(1, Ordering::Relaxed) == 2 * few.len() {
                        stop.set();
                    }
                });
                assert!(matches!(got, Err(SsiError::Stopped)), "kind {k}");
            }
        }
    }

    /// PF11532: what a loop is held against is paid for one by one before it is looked at, also what lies
    /// clear of it, and a stop is read there: branches, touches, crossings and pieces, of which the last
    /// meets each loop, or none does. The units are those looked at, one for each loop's own chain, and
    /// one a vertex.
    #[test]
    fn what_a_loop_is_held_against_is_paid_for() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let z = Frame::new(Point3::ORIGIN, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let form = Implicit::of(&Surface::Plane(Plane::new(z))).unwrap();
        let (ns, ne) = (bowl(5e-6), square(1.0));
        let bbox = ns.box_over(ne).unwrap();
        let touch = |rect: Extent2d| Near {
            rect,
            bbox,
            uv: rect.mid(),
            depth: 0.0,
            zeros: None,
            wide: false,
            proved: true,
            rim: false,
            claim: Claim::Contact,
        };
        let far = Extent2d::from_bounds(-0.9, 0.9, 0.9, 0.95).unwrap();
        let line = Extent2d::from_bounds(-1.0, -0.9989, 1.0, -0.9987).unwrap();
        for (kind, name) in ["branch", "touch", "crossing", "piece"].iter().enumerate() {
            // `n` loops at the rim, and `n` of the kind clear of all of them but the last.
            let run = |n: u32, budget: &mut Budget, stop: &Stop| {
                let mut chains: Vec<Chain> = (0..n)
                    .map(|i| 1.8 * f64::from(i) / f64::from(n) - 0.9)
                    .map(|x| open(&[(x, -1.0), (x, -0.999), (x + 1e-5, -1.0)]))
                    .collect();
                let mut paid = Meter {
                    budget: &mut Budget::unlimited(),
                    stop: &Stop::new(),
                };
                let none = std::iter::empty();
                let loops = rim_loops(&chains, &[], &ne, [None, None], none, &mut paid).unwrap();
                assert_eq!(loops.len(), n as usize);
                let of = |k: usize| if kind == k { n as usize } else { 0 };
                if kind == 0 {
                    chains.push(open(&[(-1.0, -0.9988), (1.0, -0.9988)]));
                }
                let mut near = vec![touch(far); of(1)];
                if let Some(last) = near.last_mut() {
                    *last = touch(line);
                }
                // Crossings that lie on no loop, and pieces that cover none.
                let crossings = vec![Point2::new(0.0, 0.9); of(2)];
                let pieces = vec![(far, bbox); of(3)];
                let around = Around {
                    ns: &ns,
                    ne: &ne,
                    form: &form,
                    pieces: &pieces,
                    near: &near,
                    overlaps: false,
                    tol: TOL,
                    seams: [None, None],
                    crossings: &crossings,
                };
                let got = shallow(&chains, &loops, &around, budget, stop)?;
                assert!(got.joined.iter().chain(&got.closed).all(Option::is_none));
                Ok::<_, SsiError>(())
            };
            for n in [3, 40] {
                let mut all = Budget::unlimited();
                run(n, &mut all, &Stop::new()).unwrap();
                let m = u64::from(n);
                // Three vertices a loop and the line's two; each loop's chain and the loops' boxes.
                let own = 3 * m + m * (1 + m);
                let more = if kind == 0 { 2 + m } else { m * m };
                assert_eq!(all.used(), own + more, "{name}, {n}");
            }
            let mut all = Budget::unlimited();
            run(3, &mut all, &Stop::new()).unwrap();
            for grant in 0..all.used() {
                let got = run(3, &mut Budget::new(grant), &Stop::new());
                assert!(matches!(got, Err(SsiError::Budget(_))), "{name}, {grant}");
            }
            let set = Stop::new();
            set.set();
            let got = run(3, &mut Budget::unlimited(), &set);
            assert!(matches!(got, Err(SsiError::Stopped)), "{name}");
        }
    }

    /// PF11532: a loop of many chains is told from what lies beside it in work that grows as they do, in
    /// whatever order it names them, and none of them stands in its way.
    #[test]
    fn a_loop_of_many_chains_is_no_obstacle_to_itself() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let z = Frame::new(Point3::ORIGIN, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let form = Implicit::of(&Surface::Plane(Plane::new(z))).unwrap();
        let (ns, ne) = (bowl(5e-6), square(1.0));
        let pieces = [(ne, ns.box_over(ne).unwrap())];
        let around = Around {
            ns: &ns,
            ne: &ne,
            form: &form,
            pieces: &pieces,
            near: &[],
            overlaps: false,
            tol: TOL,
            seams: [None, None],
            crossings: &[],
        };
        let r = (5e-6_f64 / 0.001).sqrt();
        let work = |n: usize, whole: bool| {
            let on =
                |i: usize| scx_num::fmath::sin_cos(i as f64 * core::f64::consts::TAU / n as f64);
            let at = |i: usize| (r * on(i).1, r * on(i).0);
            let chains: Vec<Chain> = (0..n).map(|i| open(&[at(i), at(i + 1)])).collect();
            let ring = SeamLoop {
                verts: chains.iter().map(|c| c.verts.first().unwrap().0).collect(),
                members: (usize::from(!whole)..n).rev().collect(),
                rim: None,
            };
            let mut budget = Budget::unlimited();
            let got = shallow(&chains, &[ring], &around, &mut budget, &Stop::new()).unwrap();
            assert_eq!(got.joined.len(), 1);
            assert_eq!(got.joined.iter().all(Option::is_some), whole, "{n}");
            budget.used()
        };
        let (one, two) = (work(1000, true), work(2000, true));
        assert_eq!(two - one, 4 * 1000, "{one}, {two}");
        work(1000, false);
    }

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
