// Written for solidcorex. Apache-2.0.
//! Two curved faces that meet along shared edges, proved to meet nowhere else (row `PF6873`).
//!
//! The walls of an offset layer meet it along edges whose side bands took many pieces, and the
//! rest of each pair was then searched whole: 1.7 s for one pair of a thickened loft, where
//! nothing crosses. Here the pair is settled from both faces' enclosures before the bands.
//!
//! **What is proved.** That every common point `S(x) = S'(y)` of the two faces lies within the
//! allowance of a shared edge or an end of one, so of both faces' boundary: it then scores at
//! most the allowance on either (`sd`), and the pair holds no crossing. It says nothing of near
//! contact, which is asked only of pairs that share no edge.
//!
//! **The proof.** The whole of `A x B`, the product of the faces' uv boxes, is one pair of
//! cells. Every pair of cells is settled by a rule below or halved, one of its cells in two, and
//! the pair of faces is proved only where all are settled, within [`MAX_PAIRS`] and the budget.
//! So no combination of parts of the two faces is left out: not a stretch of one edge against a
//! stretch of another, nor two stations of one ring. A pair of cells is settled where:
//!
//! - **Apart**: the boxes of the two images are apart, or the images' ranges along some direction
//!   are ([`parted`]). The directions tried are a choice of method; the ranges are enclosures.
//! - **At an end**: either image lies within the allowance of one end of a shared edge.
//! - **Outside**: either cell is proved outside its face (`Face::side_of_cell`).
//! - **Beside one edge** ([`beside`]), the edge's curve `C` with the pcurves `p` and `p'`.
//!
//! **Beside one edge.** On each face take the chart's coordinate that runs along the edge near
//! the cell (read at the nearest of [`NODES`] points: a choice, made for each cell) and `d`, the
//! other. A stretch of the edge's parameters is found at whose ends `p` lies on either side of
//! the cell in that coordinate (outward enclosures, [`stretch`]). `p` is continuous, so each `x`
//! of the cell is `p(t) + s d` for a `t` of the stretch, exactly. Where the stretch ends at the
//! edge's own end and the cell runs on past it, `t` is the end, and the step along the edge that
//! remains is bounded and counted with the image error. The same on the other face:
//! `y = p'(t') + s' d'`.
//!
//! Let `T` hold both stretches *and any gap between them*, and `H` the hull of the cell and `p`
//! over `T`, `H'` the other's: they hold the segments from `p(t)` to `x` and from `p'(t')` to
//! `y`. `S(p(t))` lies within `E` of `C(t)` and `S'(p'(t'))` within `E'` of `C(t')`, `C` the one
//! stored curve on both sides. If `S(x) = S'(y)`, then
//!
//! `(t - t') c + s a - s' b = r`, `|r| <= E + E'`,
//!
//! where `c`, `a` and `b` are the averages of `C'` between `t'` and `t` and of `S_d` and `S'_d'`
//! along the two segments. They lie, coordinate by coordinate, in the enclosures of `C'` over
//! `T`, `S_d` over `H` and `S'_d'` over `H'` (which hold both sides' values at a knot). With `Y`
//! any fixed matrix, here the inverse of the columns at the middle, and `q < 1` the largest row
//! sum of the magnitudes of `I - Y [c a -b]`, the largest of `|t - t'|`, `|s|` and `|s'|` is at
//! most `(E + E') max |row of Y| / (1 - q)`. (The columns are scaled to unit length and the
//! scale undone.) `x`'s image is then within `|s| sup |S_d| + E` of the edge, and `y`'s, the
//! same point, within `|s'| sup |S'_d'| + E'`. The pair is settled where the smaller is within
//! the allowance. This is the band's Cramer bound, read on a pair of cells.
//!
//! A wall that comes back through the other face holds a common point off the edge, which no
//! rule settles; there the cells are halved until they are smaller than the allowance, and the
//! pair is searched as before.
//!
//! **When it is tried** ([`foreseen`]). Readings at points along the edges, one of them beside each
//! end, tell whether the proof is likely to come out. They only spare its work: nothing is settled by them.
//!
//! **Which pairs.** Neither face flat (`crease` has those) nor both of kinds the closed forms
//! answer; each a closed form or exactly its net, not a fitted one. A face that uses a shared edge
//! twice is left to the search.

use std::borrow::Cow;
use std::collections::BTreeMap;

use scx_brep::{CellSides, EdgeId, Face, FaceId, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Along, AlongKept, Surface};

use super::crease::{Image, Kept, NODES, WIDENINGS, farthest, image_of, nodes_of};
use crate::cross::boxes_apart;

/// The most pairs of cells one pair of faces is cut into: past it the pair is not proved here (a
/// choice of method, as `crease`'s count of cells is).
const MAX_PAIRS: usize = 4096;

/// How many points of each shared edge [`foreseen`] reads, even in its parameter, besides one
/// beside each end.
const READINGS: u32 = 15;

/// How many allowances [`foreseen`] steps in from an edge's end to read beside it, at the edge's
/// speed there (a choice of method). Along a curve the step may land nearer or farther; the point is
/// read only where it lies over one allowance from that end, which then does not settle it.
const FROM_END: f64 = 2.0;

/// The most stretches of the edges [`foreseen`] lets a pair be tried at: each takes some pairs of
/// cells, so an eighth of [`MAX_PAIRS`] (a choice of method).
const MAX_STRETCHES: f64 = 512.0;

/// How many times the lengths read at its middle a cell's box is before [`halving`] ranks the cell
/// by those lengths (a choice of method). A flat even cell's box is never over their sum; one that
/// bends a little is, by little, and there the box is the better rank.
const SLACK: f64 = 2.0;

/// One shared edge as both faces read it.
struct Joint<'a> {
    curve: &'a Curve,
    span: (f64, f64),
    feet: [Foot<'a>; 2],
    ends: [Point3<Ivl>; 2],
}

/// One face's side of a [`Joint`].
struct Foot<'a> {
    image: Image<'a>,
    nodes: Vec<(f64, Point2)>,
}

/// One face's surface, and its enclosures as they are worked out.
struct Side<'s> {
    surface: &'s Surface,
    kept: AlongKept<'s>,
}

/// The surface `f` is read on: a net, a blend's exact one, or a closed form. `None` for a plane
/// (`crease`) and for a fitted net, whose definition's enclosures were not tried here.
fn read(f: Face<'_>) -> Option<Cow<'_, Surface>> {
    match f.surface() {
        Surface::Plane(_) => None,
        Surface::Procedural(p) => p
            .exact_shared_net()
            .map(|n| Cow::Owned(Surface::Nurbs(n.clone()))),
        s => Some(Cow::Borrowed(s)),
    }
}

/// Whether `faces`, which share the edges `shared`, are proved to hold no crossing past
/// `allowed` (module doc); false where they are not of the kinds read here, where the proof is not
/// expected to come out and where a pair of cells is left. `zone` is the resolution's; `kept` keeps
/// the faces' images of the edges for the proofs asked after this one ([`Kept`]); `budget`
/// is charged the work whether the pair is proved or not.
///
/// # Errors
///
/// [`Stopped`] where the caller stopped the check.
pub(in crate::cross) fn joined_clean<'a>(
    faces: [Face<'a>; 2],
    shared: &[EdgeId],
    allowed: f64,
    zone: f64,
    kept: &mut BTreeMap<FaceId, Kept<'a>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Stopped> {
    if shared.is_empty() || allowed.is_nan() || allowed <= 0.0 {
        return Ok(false);
    }
    let [fa, fb] = faces;
    let (Some(sa), Some(sb)) = (read(fa), read(fb)) else {
        return Ok(false);
    };
    // Two closed forms are answered as such.
    if !matches!(*sa, Surface::Nurbs(_)) && !matches!(*sb, Surface::Nurbs(_)) {
        return Ok(false);
    }
    let (Some(ua), Some(ub)) = (fa.uv_box(), fb.uv_box()) else {
        return Ok(false);
    };
    let surfaces = [&*sa, &*sb];
    let mut joints = Vec::with_capacity(shared.len());
    for &e in shared {
        let Some(joint) = joint(faces, e, zone, kept, budget) else {
            return Ok(false);
        };
        joints.push(joint);
    }
    if !foreseen(surfaces, &joints, allowed, budget) {
        return Ok(false);
    }
    let [mut ca, mut cb] = faces.map(Face::cell_sides);
    let outside = |sides: &mut CellSides<'_>, c| sides.side_of(c) == Some(UvSide::Outside);
    settled(
        surfaces,
        [ua, ub],
        &joints,
        |[a, b]| outside(&mut ca, a) || outside(&mut cb, b),
        allowed,
        MAX_PAIRS,
        budget,
        stop,
    )
}

/// The shared edge `e` as both faces read it; `None` where either has no single pcurve over the
/// edge's own parameters ([`image_of`]).
fn joint<'a>(
    faces: [Face<'a>; 2],
    e: EdgeId,
    zone: f64,
    kept: &mut BTreeMap<FaceId, Kept<'a>>,
    budget: &mut Budget,
) -> Option<Joint<'a>> {
    let [a, b] = faces;
    let (a, b) = (
        image_of(a, e, zone, kept, budget)?,
        image_of(b, e, zone, kept, budget)?,
    );
    Some(Joint::new(a, b))
}

impl<'a> Joint<'a> {
    fn new(a: Image<'a>, b: Image<'a>) -> Self {
        let (curve, span) = (a.curve, a.span);
        let foot = |image: Image<'a>| Foot {
            nodes: nodes_of(image.pcurve, span),
            image,
        };
        Self {
            curve,
            span,
            feet: [foot(a), foot(b)],
            ends: [span.0, span.1].map(|t| curve.enclose_over(t, t)),
        }
    }
}

/// Whether every pair of cells of `uv` is settled (module doc, "The proof"), within `most` of
/// them and the budget: one unit each, and one for each further edge asked of it.
#[allow(clippy::too_many_arguments)]
fn settled(
    surfaces: [&Surface; 2],
    uv: [Extent2d; 2],
    joints: &[Joint<'_>],
    mut outside: impl FnMut([Extent2d; 2]) -> bool,
    allowed: f64,
    most: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Stopped> {
    let mut sides = surfaces.map(|surface| Side {
        surface,
        kept: AlongKept::over_halves(surface),
    });
    let mut stack = vec![uv];
    let mut count = 0usize;
    while let Some(cells) = stack.pop() {
        stop.check()?;
        count += 1;
        if count > most || budget.charge(1).is_err() {
            return Ok(false);
        }
        let [ca, cb] = cells;
        let [sa, sb] = surfaces;
        let (Some(ba), Some(bb)) = (sa.box_over(ca), sb.box_over(cb)) else {
            return Ok(false);
        };
        if boxes_apart(Some(ba), Some(bb), allowed) {
            continue;
        }
        let ends = || joints.iter().flat_map(|j| &j.ends);
        if [ba, bb]
            .map(|b| intervals(&b))
            .iter()
            .any(|b| ends().any(|p| farthest(b, p) <= allowed))
        {
            continue;
        }
        if outside(cells) {
            continue;
        }
        let mids = [partials(sa, ca.mid()), partials(sb, cb.mid())];
        if directions(mids)
            .into_iter()
            .flatten()
            .any(|m| parted(&mut sides, m, cells, allowed))
        {
            continue;
        }
        let mut held = false;
        for (k, j) in joints.iter().enumerate() {
            if k > 0 && budget.charge(1).is_err() {
                return Ok(false);
            }
            if beside(&mut sides, j, cells, allowed) {
                held = true;
                break;
            }
        }
        if held {
            continue;
        }
        // Under the allowance nothing here tells a pair of cells from a crossing.
        let sizes = [ba, bb].map(|b| b.size().length());
        if sizes.iter().all(|&l| l < allowed) {
            return Ok(false);
        }
        let Some((second, axis)) = halving(surfaces, mids, cells, sizes) else {
            return Ok(false);
        };
        let Some(halves) = halved(if second { cb } else { ca }, axis) else {
            return Ok(false);
        };
        stack.extend(halves.map(|h| if second { [ca, h] } else { [h, cb] }));
    }
    Ok(true)
}

fn intervals(b: &Extent3d) -> [Ivl; 3] {
    [
        Ivl::new(b.x_min(), b.x_max()),
        Ivl::new(b.y_min(), b.y_max()),
        Ivl::new(b.z_min(), b.z_max()),
    ]
}

/// `cell` in two along `axis`; `None` where it is too short to halve.
fn halved(cell: Extent2d, axis: ParamAxis) -> Option<[Extent2d; 2]> {
    let (lo, hi, m) = (cell.min(), cell.max(), cell.mid());
    let (low, high, inside) = match axis {
        ParamAxis::U => (
            Extent2d::from_bounds(lo.x, lo.y, m.x, hi.y),
            Extent2d::from_bounds(m.x, lo.y, hi.x, hi.y),
            lo.x < m.x && m.x < hi.x,
        ),
        ParamAxis::V => (
            Extent2d::from_bounds(lo.x, lo.y, hi.x, m.y),
            Extent2d::from_bounds(lo.x, m.y, hi.x, hi.y),
            lo.y < m.y && m.y < hi.y,
        ),
    };
    inside.then_some([low?, high?])
}

/// The partials of `s` at `at`.
fn partials(s: &Surface, at: Point2) -> Option<[Vec3; 2]> {
    let jet = s.jet::<1>(at, [Approach::Above; 2]);
    Some([jet.get(1, 0)?, jet.get(0, 1)?])
}

/// Unit normal from the two surface partials.
fn normal([su, sv]: [Vec3; 2]) -> Option<Vec3> {
    su.cross(sv).normalized().map(|n| *n)
}

/// The directions two images are tried apart along: the faces' normals at the cells' middles, and
/// the direction square to both.
fn directions(mids: [Option<[Vec3; 2]>; 2]) -> [Option<Vec3>; 3] {
    let [na, nb] = mids.map(|m| m.and_then(normal));
    let nc = na
        .zip(nb)
        .and_then(|(a, b)| a.cross(b).normalized().map(|n| *n));
    [na, nb, nc]
}

/// Whether the ranges of the two images along the unit direction `m` lie over `reach` apart, the
/// gap rounded down.
fn parted(sides: &mut [Side<'_>; 2], m: Vec3, cells: [Extent2d; 2], reach: f64) -> bool {
    let [a, b] = sides;
    let [ca, cb] = cells;
    let (Some(x), Some(y)) = (a.kept.along(m, ca), b.kept.along(m, cb)) else {
        return false;
    };
    let (x, y) = (x.range, y.range);
    let gap = (Ivl::from(y.lo) - Ivl::from(x.hi))
        .lo
        .max((Ivl::from(x.lo) - Ivl::from(y.hi)).lo);
    gap > reach
}

/// Which cell to halve (true for the second), along its longer side. Over many
/// knot spans a net's box can be the control hull, still the full width of a
/// ruled strip after repeated cuts across it. Ranking by that box alone can
/// keep splitting the thinner strip while the other cell stays wide.
///
/// Where the box is over [`SLACK`] times the sum of the two lengths estimated at the middle, the
/// rank is that sum. This is only a choice of subdivision. Both halves are still searched and only
/// the original bounds enter the separation and stopping tests.
///
/// The partials at one point say nothing of a net that runs slowly just there. So where they
/// alone pass over the cell with the larger box, that cell is measured too, from its middle to the
/// middles of its sides, and is halved after all where that is over the other's rank: else the
/// other is cut down to a length the first only seems to have, and the pairs of cells run out.
fn halving(
    surfaces: [&Surface; 2],
    mids: [Option<[Vec3; 2]>; 2],
    cells: [Extent2d; 2],
    sizes: [f64; 2],
) -> Option<(bool, ParamAxis)> {
    let rank = |mid: Option<[Vec3; 2]>, cell: Extent2d, size: f64| {
        let Some([su, sv]) = mid else {
            return (size, None);
        };
        let span = cell.size();
        let (u, v) = (su.length() * span.x, sv.length() * span.y);
        let axis = if u >= v { ParamAxis::U } else { ParamAxis::V };
        let estimate = u + v;
        let rank = if estimate > 0.0 && size > SLACK * estimate {
            estimate
        } else {
            size
        };
        (rank, Some(axis))
    };
    let [size_a, size_b] = sizes;
    let (a, left) = rank(mids[0], cells[0], size_a);
    let (b, right) = rank(mids[1], cells[1], size_b);
    let [sa, sb] = surfaces;
    let [ca, cb] = cells;
    let second = match (size_a < size_b, a < b) {
        (true, false) => half_length(sb, cb) > a,
        (false, true) => half_length(sa, ca) <= b,
        (_, capped) => capped,
    };
    Some((second, if second { right? } else { left? }))
}

/// The furthest the middles of `cell`'s sides lie from its own middle on `s`: no more than the
/// image's true extent.
fn half_length(s: &Surface, cell: Extent2d) -> f64 {
    let (lo, hi, m) = (cell.min(), cell.max(), cell.mid());
    let mid = s.point(m);
    [(lo.x, m.y), (hi.x, m.y), (m.x, lo.y), (m.x, hi.y)]
        .map(|(u, v)| (s.point(Point2::new(u, v)) - mid).length())
        .into_iter()
        .fold(0.0, f64::max)
}

/// A stretch of a shared edge that brackets a cell ([`stretch`]).
struct Stretch {
    span: (f64, f64),
    /// How far the cell runs past the edge's own end, in the coordinate along it.
    past: f64,
    /// The chart's coordinate that runs along the edge; the direction across is the other.
    on: ParamAxis,
}

/// The stretch of the edge at whose ends `foot`'s pcurve lies on either side of `cell`, in the
/// coordinate that runs along it by the nearest node (module doc, "Beside one edge").
fn stretch(
    surface: &Surface,
    foot: &Foot<'_>,
    (t0, t1): (f64, f64),
    cell: Extent2d,
) -> Option<Stretch> {
    let m = cell.mid();
    let (k, &(near, at)) = foot
        .nodes
        .iter()
        .enumerate()
        .min_by(|x, y| (x.1.1 - m).length().total_cmp(&(y.1.1 - m).length()))?;
    let next = foot
        .nodes
        .get(k + 1)
        .or_else(|| k.checked_sub(1).and_then(|j| foot.nodes.get(j)))?
        .1;
    // How the pcurve runs there, read in space.
    let [su, sv] = partials(surface, at)?;
    let step = next - at;
    let on = if su.length() * step.x.abs() >= sv.length() * step.y.abs() {
        ParamAxis::U
    } else {
        ParamAxis::V
    };
    let (lo, hi) = match on {
        ParamAxis::U => (cell.min().x, cell.max().x),
        ParamAxis::V => (cell.min().y, cell.max().y),
    };
    let dt = (t1 - t0) / NODES as f64;
    // The first half-width: about the cell's reach along the edge.
    let mut half = (hi - lo) / step.length() * dt;
    if !(half.is_finite() && half > 0.0) {
        half = dt;
    }
    let g = |t: f64| {
        let q = foot.image.pcurve.enclose_over(t, t);
        match on {
            ParamAxis::U => q.x,
            ParamAxis::V => q.y,
        }
    };
    for _ in 0..WIDENINGS {
        let (ta, tb) = ((near - half).max(t0), (near + half).min(t1));
        half *= 2.0;
        if ta >= tb {
            continue;
        }
        let (at_a, at_b) = ((g(ta), ta <= t0), (g(tb), tb >= t1));
        let ((low, low_end), (high, high_end)) = if at_a.0.lo <= at_b.0.lo {
            (at_a, at_b)
        } else {
            (at_b, at_a)
        };
        let (under, over) = (lo < low.hi, hi > high.lo);
        if low.hi <= high.lo && (!under || low_end) && (!over || high_end) {
            let by = |missed: bool, x: f64, y: f64| {
                if missed {
                    (Ivl::from(x) - Ivl::from(y)).hi.max(0.0)
                } else {
                    0.0
                }
            };
            return Some(Stretch {
                span: (ta, tb),
                past: by(under, low.hi, lo).max(by(over, hi, high.lo)),
                on,
            });
        }
        if ta <= t0 && tb >= t1 {
            return None;
        }
    }
    None
}

/// One face's part of the bound beside an edge: the hull `H` that holds the paths from the edge,
/// and what is enclosed over it.
struct Path {
    hull: Extent2d,
    on: ParamAxis,
    /// `S_d` at the hull's middle: a column of the matrix `Y` inverts.
    column: Vec3,
    /// `sup |S_d|` over the hull.
    speed: f64,
    /// The image error, with the step along the edge past its end.
    error: Ivl,
}

fn across(a: &Along, on: ParamAxis) -> (Ivl, Ivl) {
    match on {
        ParamAxis::U => (a.dv, a.du),
        ParamAxis::V => (a.du, a.dv),
    }
}

fn path(
    side: &mut Side<'_>,
    foot: &Foot<'_>,
    cell: Extent2d,
    near: &Stretch,
    (ta, tb): (f64, f64),
) -> Option<Path> {
    let q = foot.image.pcurve.enclose_over(ta, tb);
    let hull = cell.union(Extent2d::from_bounds(q.x.lo, q.y.lo, q.x.hi, q.y.hi)?);
    let [su, sv] = partials(side.surface, hull.mid())?;
    let column = match near.on {
        ParamAxis::U => sv,
        ParamAxis::V => su,
    };
    let mut sums = (Ivl::from(0.0), Ivl::from(0.0));
    for axis in [Vec3::X, Vec3::Y, Vec3::Z] {
        let (d, o) = across(&side.kept.along(axis, hull)?, near.on);
        let square = |x: Ivl| Ivl::from(x.mag()) * Ivl::from(x.mag());
        sums = (sums.0 + square(d), sums.1 + square(o));
    }
    Some(Path {
        hull,
        on: near.on,
        column,
        speed: sums.0.sqrt().hi,
        error: Ivl::from(foot.image.acc) + Ivl::from(near.past) * Ivl::from(sums.1.sqrt().hi),
    })
}

/// Whether every common point with its parameters in `cells` lies within `allowed` of the edge
/// (module doc, "Beside one edge").
fn beside(sides: &mut [Side<'_>; 2], j: &Joint<'_>, cells: [Extent2d; 2], allowed: f64) -> bool {
    reach(sides, j, cells).is_some_and(|x| x.is_finite() && x <= allowed)
}

/// The bound [`beside`] reads: how far from the edge a common point may lie; `None` where the
/// cells are not bracketed or the matrix is not proved to have an inverse.
fn reach(sides: &mut [Side<'_>; 2], j: &Joint<'_>, cells: [Extent2d; 2]) -> Option<f64> {
    let [a, b] = sides;
    let ([fa, fb], [ca, cb]) = (&j.feet, cells);
    let near_a = stretch(a.surface, fa, j.span, ca)?;
    let near_b = stretch(b.surface, fb, j.span, cb)?;
    // One stretch that holds both, and any gap between them.
    let t = (
        near_a.span.0.min(near_b.span.0),
        near_a.span.1.max(near_b.span.1),
    );
    let pa = path(a, fa, ca, &near_a, t)?;
    let pb = path(b, fb, cb, &near_b, t)?;
    let c = j.curve.enclose_jet_over(t.0, t.1).d[0];
    let mid = |x: Ivl| 0.5 * (x.lo + x.hi);
    let columns = [
        Vec3::new(mid(c.x), mid(c.y), mid(c.z)),
        pa.column,
        pb.column * -1.0,
    ];
    let sizes = columns.map(Vec3::length);
    if sizes.iter().any(|l| !(l.is_finite() && *l > 0.0)) {
        return None;
    }
    let ([c0, a0, b0], [lc, la, lb]) = (columns, sizes);
    let (c0, a0, b0) = (c0 / lc, a0 / la, b0 / lb);
    let det = c0.dot(a0.cross(b0));
    // `Y`: any finite matrix serves the bound.
    let rows = [a0.cross(b0), b0.cross(c0), c0.cross(a0)].map(|r| r / det);
    let units = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let (mut q, mut longest) = (0.0f64, 0.0f64);
    for (y, unit) in rows.into_iter().zip(units) {
        if !(y.x.is_finite() && y.y.is_finite() && y.z.is_finite()) {
            return None;
        }
        let [x, z, w] = [y.x, y.y, y.z].map(Ivl::from);
        let entries = [
            x * c.x + z * c.y + w * c.z,
            across(&a.kept.along(y, pa.hull)?, pa.on).0,
            Ivl::from(0.0) - across(&b.kept.along(y, pb.hull)?, pb.on).0,
        ];
        let sum = entries
            .into_iter()
            .zip(sizes)
            .zip(unit)
            .map(|((e, l), one)| (Ivl::from(one) - e.div_ulp(Ivl::from(l))).mag())
            .fold(Ivl::from(0.0), |s, x| s + Ivl::from(x))
            .hi;
        if sum.is_nan() || sum >= 1.0 {
            return None;
        }
        q = q.max(sum);
        longest = longest.max((x * x + z * z + w * w).sqrt().hi);
    }
    // How far the scaled steps reach.
    let step = ((pa.error + pb.error) * Ivl::from(longest))
        .div_ulp(Ivl::from(1.0) - Ivl::from(q))
        .hi;
    let far = |p: &Path, l: f64| {
        ((Ivl::from(step) * Ivl::from(p.speed)).div_ulp(Ivl::from(l)) + p.error).hi
    };
    Some(far(&pa, la).min(far(&pb, lb)))
}

/// Whether the proof is worth trying, read in floats at points along the edges, a unit each.
/// Nothing is settled by it, neither that the pair is clear nor that it cannot be proved: a pair
/// it turns away is searched. It is turned away where
///
/// - the bound beside the edge, never under `(E + E') / sin + min(E, E')` at a point of it, is
///   over the allowance (`sin` between the faces there). At the even readings each error is read as
///   no less than the rounding of the points. The point beside each end ([`FROM_END`]) is read with
///   the errors as they are: the proof takes them so, and a joint that is shallow at its end far
///   from the origin is proved where that rounding would turn it away. Two rounds that match
///   curvature close to a tangent at their mitre's end, about as the cube of the way from it, and
///   the even readings were all steep enough (issue #1855: 200 s on two strips, and not proved);
/// - the normals turn so much along the edge that it takes over [`MAX_STRETCHES`] stretches each
///   turning less than the angle between the faces.
fn foreseen(
    [sa, sb]: [&Surface; 2],
    joints: &[Joint<'_>],
    allowed: f64,
    budget: &mut Budget,
) -> bool {
    let mut stretches = 0.0f64;
    for j in joints {
        let [fa, fb] = &j.feet;
        let (t0, t1) = j.span;
        // The faces' normals at `t`, the sine between them, and whether the bound may hold there;
        // `None` where a face has no normal. Each image error is read as no less than `least` units
        // in the last place of the point. So written that a bound that is no number may not.
        let read = |t: f64, least: f64| {
            let at = [(sa, fa), (sb, fb)]
                .map(|(s, f)| partials(s, f.image.pcurve.point(t)).and_then(normal));
            let [Some(na), Some(nb)] = at else {
                return None;
            };
            let sin = na.cross(nb).length();
            let p = j.curve.point(t);
            let floor = least * f64::EPSILON * p.x.abs().max(p.y.abs()).max(p.z.abs());
            let (ea, eb) = (fa.image.acc.max(floor), fb.image.acc.max(floor));
            let beside = (ea + eb) / sin + ea.min(eb) <= allowed;
            Some(([na, nb], sin, beside))
        };
        for (end, by, side) in [(t0, 1.0, Approach::Above), (t1, -1.0, Approach::Below)] {
            if budget.charge(1).is_err() {
                return false;
            }
            let (from, speed) = (
                j.curve.point(end),
                j.curve.jet::<1>(end, side).d[0].length(),
            );
            let t = end + by * FROM_END * allowed / speed;
            // Where the edge starts too slowly to tell, or is too short, its end is not read.
            let inside = t0 < t && t < t1 && (j.curve.point(t) - from).length() > allowed;
            if inside && read(t, 0.0).is_some_and(|(.., beside)| !beside) {
                return false;
            }
        }
        let mut last = None::<[Vec3; 2]>;
        for i in 1..=READINGS {
            if budget.charge(1).is_err() {
                return false;
            }
            let t = t0 + (t1 - t0) * f64::from(i) / f64::from(READINGS + 1);
            let Some(([na, nb], sin, beside)) = read(t, 4.0) else {
                continue;
            };
            if let Some([x, y]) = last {
                stretches += x.cross(na).length().max(y.cross(nb).length()) / sin;
            }
            last = Some([na, nb]);
            // A reading that is no number turns the pair away here too.
            if !(beside && stretches <= MAX_STRETCHES) {
                return false;
            }
        }
    }
    true
}

#[cfg(test)]
mod tests {
    //! The proof alone, on nets given by their control points: `rows` across an edge (`v`), each
    //! along it (`u`), row 0 the edge. Bodies are in `tests/faces_cross_curved_joint.rs`.
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use std::sync::Arc;

    use super::*;
    use scx_curve::{Curve2, Line2};
    use scx_num::vector2d::Vec2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};

    type Row = Vec<[f64; 3]>;

    const ALLOWED: f64 = 1e-5;
    const C: f64 = core::f64::consts::FRAC_1_SQRT_2;
    /// The weights of a circle in four quarters.
    const ROUND: [f64; 9] = [1.0, C, 1.0, C, 1.0, C, 1.0, C, 1.0];

    /// One Bezier piece, or a circle's quarters.
    fn knots(p: usize, round: bool) -> KnotVector {
        let inner: &[f64] = if round {
            &[0.25, 0.25, 0.5, 0.5, 0.75, 0.75]
        } else {
            &[]
        };
        KnotVector::new(
            p,
            [vec![0.0; p + 1], inner.to_vec(), vec![1.0; p + 1]].concat(),
        )
        .unwrap()
    }

    fn net(rows: &[Row], round: bool) -> Surface {
        let (nu, nv) = (rows[0].len(), rows.len());
        let points = (0..nu)
            .flat_map(|i| rows.iter().map(move |r| r[i]))
            .collect();
        let weights = round
            .then(|| Net::new(nu, nv, ROUND.iter().flat_map(|&w| vec![w; nv]).collect()).unwrap());
        let ku = knots(if round { 2 } else { nu - 1 }, round);
        let points = Net::new(nu, nv, points).unwrap();
        let net = NurbsSurface::new(ku, knots(nv - 1, false), points, weights).unwrap();
        Surface::Nurbs(Arc::new(net))
    }

    /// The strip is one unit along its many spans and eight across. Just
    /// one sixty-fourth of that width is in the cell. The other face has
    /// two units across it and must get a turn in either face order.
    #[test]
    fn a_wide_control_hull_does_not_keep_the_split_on_a_narrow_strip() {
        let ticks = (0..=128).map(|i| f64::from(i) / 128.0);
        let knots_u =
            KnotVector::new(1, [vec![0.0], ticks.clone().collect(), vec![1.0]].concat()).unwrap();
        let points = ticks.flat_map(|u| [[u, 0.0, 0.0], [u, 8.0, 0.0]]).collect();
        let strip = NurbsSurface::new(
            knots_u,
            knots(1, false),
            Net::new(129, 2, points).unwrap(),
            None,
        )
        .unwrap();
        let strip = Surface::Nurbs(Arc::new(strip));
        let wall = net(
            &[
                vec![[0., 0., 0.], [1., 0., 0.]],
                vec![[0., 0., 2.], [1., 0., 2.]],
            ],
            false,
        );
        let cell = |h| Extent2d::from_bounds(0.0, 0.0, 1.0, h).unwrap();
        for (height, wider) in [(1.0, 0), (1.0 / 64.0, 1)] {
            let faces = [(&strip, cell(height)), (&wall, cell(1.0))];
            for order in [[0, 1], [1, 0]] {
                let pair = order.map(|i| faces[i]);
                let mids = pair.map(|(s, c)| partials(s, c.mid()));
                let sizes = pair.map(|(s, c)| s.box_over(c).unwrap().size().length());
                let cells = pair.map(|(_, c)| c);
                assert_eq!(
                    halving(pair.map(|(s, _)| s), mids, cells, sizes),
                    Some((order[1] == wider, ParamAxis::V))
                );
            }
        }
    }

    fn curve(row: &Row, round: bool) -> Curve {
        let k = knots(if round { 2 } else { row.len() - 1 }, round);
        let w = round.then(|| ROUND.to_vec());
        Curve::Nurbs(Arc::new(NurbsCurve::new(k, row.clone(), w).unwrap()))
    }

    fn off(row: &Row, d: [f64; 3]) -> Row {
        row.iter()
            .map(|p| [p[0] + d[0], p[1] + d[1], p[2] + d[2]])
            .collect()
    }

    /// Two nets that share the rows `v` (each net's own) over the stretches `spans`, `acc` off.
    struct Pair {
        nets: [Surface; 2],
        edges: Vec<(Curve, f64)>,
        spans: Vec<(f64, f64)>,
        acc: f64,
    }

    impl Pair {
        /// Both nets on their row 0.
        fn on(rows: [&[Row]; 2], round: bool) -> Self {
            Self {
                edges: vec![(curve(&rows[0][0], round), 0.0)],
                nets: rows.map(|r| net(r, round)),
                spans: vec![(0.0, 1.0)],
                acc: 1e-8,
            }
        }

        /// Each edge's pcurve, the same on both nets.
        fn lines(&self) -> Vec<Curve2> {
            self.edges
                .iter()
                .map(|e| Line2::new(Point2::new(0.0, e.1), Vec2::new(1.0, 0.0)).unwrap())
                .map(Curve2::Line)
                .collect()
        }

        fn joints<'a>(&'a self, lines: &'a [Curve2]) -> Vec<Joint<'a>> {
            self.edges
                .iter()
                .zip(lines)
                .flat_map(|(e, pcurve)| self.spans.iter().map(move |&span| (&e.0, pcurve, span)))
                .map(|(curve, pcurve, span)| {
                    let image = || Image {
                        curve,
                        span,
                        pcurve,
                        acc: self.acc,
                    };
                    Joint::new(image(), image())
                })
                .collect()
        }

        /// Whether the proof is worth trying, on `budget`.
        fn foreseen(&self, swap: bool, budget: &mut Budget) -> bool {
            let [a, b] = &self.nets;
            let nets = if swap { [b, a] } else { [a, b] };
            foreseen(nets, &self.joints(&self.lines()), ALLOWED, budget)
        }

        fn ask(&self, swap: bool, budget: &mut Budget, stop: &Stop) -> Result<bool, Stopped> {
            let lines = self.lines();
            let joints = self.joints(&lines);
            let [a, b] = &self.nets;
            let nets = if swap { [b, a] } else { [a, b] };
            let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
            settled(
                nets,
                [unit; 2],
                &joints,
                |_| false,
                ALLOWED,
                MAX_PAIRS,
                budget,
                stop,
            )
        }

        /// Proved with either face first, or with neither; and what each took.
        fn proved(&self) -> (bool, [u64; 2]) {
            let one = |swap| {
                let mut budget = Budget::unlimited();
                let proved = self.ask(swap, &mut budget, &Stop::new()).unwrap();
                (proved, budget.used())
            };
            let ((p, n), (q, m)) = (one(false), one(true));
            assert_eq!(p, q);
            (p, [n, m])
        }
    }

    /// A curved edge 10 long.
    fn edge() -> Row {
        vec![
            [0.0, 0.0, 0.0],
            [3.0, 0.0, 1.0],
            [7.0, 0.5, 1.0],
            [10.0, 0.0, 0.0],
        ]
    }

    /// The faces of [`edge`] whose rows lie at these steps off it.
    fn faces(sheet: &[[f64; 3]], wall: &[[f64; 3]]) -> Pair {
        let rows = |by: &[[f64; 3]]| {
            let steps = by.iter().map(|&d| off(&edge(), d));
            core::iter::once(edge()).chain(steps).collect::<Vec<_>>()
        };
        Pair::on([&rows(sheet), &rows(wall)], false)
    }

    const SHEET: [[f64; 3]; 2] = [[0.0, -2.0, 0.1], [0.0, -4.0, 0.6]];

    /// A wall square to a sheet on a curved edge, whole and with its edge split, takes few pairs
    /// of cells; with exactly the units it takes it is proved, and with one fewer it is not.
    #[test]
    fn a_curved_joint_is_proved_in_the_units_it_takes_and_not_in_one_fewer() {
        let mut p = faces(&SHEET, &[[0.0, 0.1, 2.0], [0.0, 0.5, 4.0]]);
        assert_eq!(p.proved(), (true, [1, 1]));
        p.spans = vec![(0.0, 0.4), (0.4, 1.0)];
        let (proved, units) = p.proved();
        assert!(proved);
        for (swap, n) in [false, true].into_iter().zip(units) {
            assert!(n > 1 && n < 2_000, "{n}");
            for (limit, want) in [(n, true), (n - 1, false)] {
                let got = p.ask(swap, &mut Budget::new(limit), &Stop::new());
                assert_eq!(got, Ok(want), "{limit} of {n}");
            }
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(p.ask(false, &mut Budget::unlimited(), &stop), Err(Stopped));
    }

    /// Cells that run on past the edge's lower end, its upper end and both: the faces' charts go on
    /// there, both on the edge's own line, so they meet at every point of it. Where the furthest
    /// such point is just over the allowance from the end the bound is over it too; the mate a
    /// third as far on is within. The wall's chart runs back along the edge, on another scale.
    #[test]
    fn a_meeting_past_the_edge_s_end_is_as_far_as_it_lies() {
        // `x` along the edge `(x, 0, 0)`, 0 to 10: `(x + 10) / 30` on the sheet and
        // `(30 - x) / 40` on the wall, both square to it.
        let row = |a: f64, b: f64| vec![[a, 0.0, 0.0], [b, 0.0, 0.0]];
        let (low, back) = (row(-10.0, 20.0), row(30.0, -10.0));
        let nets = [
            net(&[low.clone(), off(&low, [0.0, 4.0, 0.0])], false),
            net(&[back.clone(), off(&back, [0.0, 0.0, 4.0])], false),
        ];
        let edge = curve(&row(0.0, 10.0), false);
        let at = [|x: f64| (x + 10.0) / 30.0, |x: f64| (30.0 - x) / 40.0];
        let pcurves = at.map(|u| {
            let by = Vec2::new(u(10.0) - u(0.0), 0.0);
            Curve2::Line(Line2::new(Point2::new(u(0.0), 0.0), by).unwrap())
        });
        let image = |k: usize| Image {
            curve: &edge,
            span: (0.0, 1.0),
            pcurve: &pcurves[k],
            acc: 1e-9,
        };
        let wide = 1e-8;
        for past in [1.01 * ALLOWED, 0.3 * ALLOWED] {
            for [from, to, met] in [
                [-past, wide - past, -past],
                [10.0 + past - wide, 10.0 + past, 10.0 + past],
                [-past, 10.0 + past, 10.0 + past],
            ] {
                let cells = at.map(|u| {
                    let (a, b) = (u(from), u(to));
                    Extent2d::from_bounds(a.min(b), 0.0, a.max(b), 1e-9).unwrap()
                });
                // The meeting, on both faces.
                for (s, u) in nets.iter().zip(at) {
                    let p = s.point(Point2::new(u(met), 0.0));
                    assert!((p - Point3::new(met, 0.0, 0.0)).length() < 1e-13);
                }
                for order in [[0, 1], [1, 0]] {
                    let j = Joint::new(image(order[0]), image(order[1]));
                    let mut sides = order.map(|k| Side {
                        surface: &nets[k],
                        kept: AlongKept::over_halves(&nets[k]),
                    });
                    let far = reach(&mut sides, &j, order.map(|k| cells[k])).unwrap();
                    assert!(far >= past, "{far} from {from} to {to}");
                    let held = beside(&mut sides, &j, order.map(|k| cells[k]), ALLOWED);
                    assert_eq!(held, past < ALLOWED, "{far} from {from} to {to}");
                }
            }
        }
    }

    /// Both nets' charts run slowly along the edge at its middle, the sheet's across it too: there
    /// its partials come to a fiftieth of its size. Ranked by them alone the wall was cut until
    /// the pairs of cells ran out; the sheet is measured, and the joint proved. With the wall
    /// taken down through the sheet it still is not.
    #[test]
    fn a_net_that_runs_slowly_at_its_middle_is_halved_and_the_joint_proved() {
        let slow = [0.0, 0.99, 0.01, 1.0];
        let even = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
        let rows = |across: [f64; 4], point: &dyn Fn(f64, f64) -> [f64; 3]| -> Vec<Row> {
            across
                .iter()
                .map(|&y| slow.iter().map(|&x| point(x, y)).collect())
                .collect()
        };
        let arch = |x: f64| x * (1.0 - x);
        let sheet = rows(slow, &|x, y| [10.0 * x, -4.0 * y, arch(x)]);
        // At `y` 1 a quarter of the way down the sheet, `far` over it.
        let wall = |far: f64| {
            rows(even, &|x, y| {
                [10.0 * x, -y, arch(x) + 6.0 * y * (1.0 - y) + far * y]
            })
        };
        let [clear, through] = [1.0, -1.0].map(|far| Pair::on([&sheet, &wall(far)], false));
        let (proved, units) = clear.proved();
        assert!(
            proved && units.iter().all(|&n| n < MAX_PAIRS as u64),
            "{units:?}"
        );
        assert!(!through.proved().0);
        // The one choice: the sheet's box is the larger, its partials at the middle the smaller.
        let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let [s, w] = clear.nets.each_ref();
        for (pair, second) in [([s, w], false), ([w, s], true)] {
            let mids = pair.map(|n| partials(n, unit.mid()));
            let sizes = pair.map(|n| n.box_over(unit).unwrap().size().length());
            let sum = mids.map(|m| m.unwrap().map(Vec3::length).iter().sum::<f64>());
            assert_eq!([sizes[0] < sizes[1], sum[0] < sum[1]], [second, !second]);
            let got = halving(pair, mids, [unit; 2], sizes).unwrap();
            assert_eq!(got.0, second);
        }
    }

    /// Issue #1855: a wall that closes onto its sheet at one end of their edge, as the cube of the
    /// way from it, is steep enough at every even reading, and not proved by any number of cells:
    /// the reading beside that end turns it away first, at either end and in either order. A wall
    /// that only leans more there, and is proved, is let through for a unit a reading, no fewer.
    #[test]
    fn a_joint_that_closes_to_a_tangent_at_its_end_is_not_tried() {
        let sheet = [edge(), off(&edge(), [0.0, -2.0, 0.0])];
        // the wall's step across at the edge's four control points: along the sheet, or up by `up`
        let pair = |up: [f64; 4]| {
            let step = |(p, &h): (&[f64; 3], &f64)| [p[0], p[1] - 2.0 + h, p[2] + h];
            let wall = [edge(), edge().iter().zip(&up).map(step).collect()];
            let mut p = Pair::on([&sheet, &wall], false);
            p.acc = 1e-10;
            p
        };
        let all = u64::from(READINGS) + 2;
        for (up, tried) in [
            ([0.0, 0.0, 0.0, 2.0], 1),
            ([2.0, 0.0, 0.0, 0.0], 2),
            ([1.0, 2.0, 2.0, 2.0], all),
        ] {
            let p = pair(up);
            let clear = tried == all;
            assert_eq!(p.proved().0, clear, "{up:?}");
            for swap in [false, true] {
                let mut budget = Budget::unlimited();
                assert_eq!(p.foreseen(swap, &mut budget), clear, "{up:?}");
                assert_eq!(budget.used(), tried, "{up:?}");
                assert_eq!(p.foreseen(swap, &mut Budget::new(tried)), clear, "{up:?}");
                assert!(!p.foreseen(swap, &mut Budget::new(tried - 1)), "{up:?}");
            }
        }
        // with the even readings alone it was tried: the bound is under the allowance at each
        let p = pair([0.0, 0.0, 0.0, 2.0]);
        let sin = |u: f64| {
            let at = p.nets.each_ref().map(|s| partials(s, Point2::new(u, 0.0)));
            let [a, b] = at.map(|d| normal(d.unwrap()).unwrap());
            a.cross(b).length()
        };
        let most = (1..=READINGS)
            .map(|i| 2.0 * p.acc / sin(f64::from(i) / f64::from(READINGS + 1)) + p.acc)
            .fold(0.0, f64::max);
        assert!(most < ALLOWED, "{most:e}");
    }

    /// Two faces 100 m from the origin that leave each other at 1.72e-5 at one end of their edge and
    /// at twice that at the other, on one side of it and on either: proved in one pair of cells, and
    /// tried. The rounding of such points, read as the images' error, is past the allowance at the
    /// shallow end alone, and the proof does not take it so.
    #[test]
    fn a_joint_shallow_at_its_end_far_from_the_origin_is_tried_and_proved() {
        let far = 1e5;
        let least = 0.97 * 8.0 * f64::EPSILON * far / ALLOWED;
        let row = |y: f64, z: &dyn Fn(f64) -> f64| -> Row {
            [0.0, 0.5, 1.0].map(|u| [far + 10.0 * u, y, z(u)]).to_vec()
        };
        let flat = row(0.0, &|_| 0.0);
        for shallow_first in [true, false] {
            let lean = |u: f64| least * (1.0 + if shallow_first { u } else { 1.0 - u });
            for way in [-1.0, 1.0] {
                let sheet = [flat.clone(), row(-2.0, &|_| 0.0), row(-4.0, &|_| 1e-4)];
                let wall = [
                    flat.clone(),
                    row(way, &|u| lean(u)),
                    row(2.0 * way, &|u| 2.0 * lean(u) + 2.5e-5),
                ];
                let mut p = Pair::on([&sheet, &wall], false);
                p.acc = 2.9e-11;
                assert!(p.proved().0, "{shallow_first} {way}");
                for swap in [false, true] {
                    let mut budget = Budget::unlimited();
                    assert!(p.foreseen(swap, &mut budget), "{shallow_first} {way}");
                    assert_eq!(budget.used(), u64::from(READINGS) + 2);
                }
            }
        }
    }

    /// Image errors past what the allowance leaves are not proved away.
    #[test]
    fn images_as_far_off_as_the_allowance_prove_nothing() {
        let mut p = faces(&SHEET, &[[0.0, 0.1, 2.0], [0.0, 0.5, 4.0]]);
        p.acc = 1e-6;
        assert!(p.proved().0);
        p.acc = 1.1 * ALLOWED;
        assert!(!p.proved().0);
    }

    /// The wall leaves the sheet at these sines, over the sheet's own side and bending away.
    #[test]
    fn shallow_curved_joints_are_proved() {
        for sin in [0.05f64, 0.1, 0.2, 0.5, 1.0] {
            let cos = (1.0 - sin * sin).sqrt();
            let wall = [
                [0.0, -2.0 * cos, 0.1 * cos + 2.0 * sin],
                [0.0, -4.0 * cos, 0.6 * cos + 4.0 * sin + 0.5],
            ];
            let (proved, units) = faces(&SHEET, &wall).proved();
            assert!(
                proved && units.iter().all(|&n| n < 2000),
                "{sin}: {units:?}"
            );
        }
    }

    /// The wall goes up, over and down through the sheet: at the far row it is under it. Turned
    /// back above it, it is clear.
    #[test]
    fn a_wall_folded_down_through_its_sheet_is_not_proved() {
        let fold = |end: f64| {
            faces(
                &SHEET,
                &[[0.0, 0.3, 4.0], [0.0, -2.0, 3.0], [0.0, -2.5, end]],
            )
        };
        assert!(fold(2.0).proved().0);
        assert!(!fold(-4.0).proved().0);
    }

    /// Two walls on one ring: one clear, and one that runs across the axis and meets the collar at
    /// the station opposite. The first is not proved either where the ring closes: its edge ends
    /// there and nothing brackets a cell across it.
    #[test]
    fn a_wall_that_meets_a_ring_s_far_station_is_not_proved() {
        let xy = [
            [1.0, 0.0],
            [1.0, 1.0],
            [0.0, 1.0],
            [-1.0, 1.0],
            [-1.0, 0.0],
            [-1.0, -1.0],
            [0.0, -1.0],
            [1.0, -1.0],
            [1.0, 0.0],
        ];
        let ring = |r: f64, z: f64| xy.map(|[x, y]| [r * x, r * y, z]).to_vec();
        let collar = [ring(5.0, 0.0), ring(6.0, 0.2), ring(8.0, 0.0)];
        let over = [ring(5.0, 0.0), ring(0.0, 1.5), ring(-6.5, -0.1)];
        assert!(!Pair::on([&collar, &over], true).proved().0);
    }

    /// An edge that doubles back on itself, its legs 1 apart, and a wall on the one leg that comes
    /// down through the shelf beside the other: a common point whose two stretches of the edge
    /// are disjoint, the edge turned right round between them.
    #[test]
    fn a_wall_that_comes_down_at_the_edge_s_other_leg_is_not_proved() {
        let hair: Row = vec![
            [0.0, 0.0, 0.0],
            [20.0, 0.0, 0.0],
            [20.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ];
        let shelf = [
            hair.clone(),
            off(&hair, [0.0, 1.5, 0.1]),
            off(&hair, [0.0, 3.0, 0.0]),
        ];
        let lean = |down: f64| {
            let wall = [
                hair.clone(),
                off(&hair, [0.0, 0.7, 2.0]),
                off(&hair, [0.0, 1.5, down]),
            ];
            Pair::on([&shelf, &wall], false)
        };
        let p = lean(-1.0);
        assert!(!p.proved().0);
        // The leg at `u` 0.1 and the other at 0.9, and the bound between them.
        let line = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        let image = || Image {
            curve: &p.edges[0].0,
            span: (0.0, 1.0),
            pcurve: &line,
            acc: 1e-8,
        };
        let j = Joint::new(image(), image());
        let cell = |u: f64| Extent2d::from_bounds(u - 0.01, 0.1, u + 0.01, 0.12).unwrap();
        for at in [[0.1, 0.9], [0.9, 0.1]] {
            let mut sides = p.nets.each_ref().map(|surface| Side {
                surface,
                kept: AlongKept::over_halves(surface),
            });
            assert_eq!(reach(&mut sides, &j, at.map(cell)), None);
        }
    }
}
