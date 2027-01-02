// Written for solidcorex. Apache-2.0.

//! How far a run may be carried on past a net's open end (row PF1992, t2's 1221zzQZ item 1):
//! while both feet stay inside their supports' domains grown as the pin grows them before it
//! traces a fillet past an `extend_before`/`extend_after` end, and no farther than the run's
//! own constraints there (an arc's closing extension, the turn two runs share, a joined end,
//! a law's held span).
//!
//! The pin traces over each base surface's natural domain (`c3_trace_setup`,
//! `fillet_solver/p4.rs`) grown by `domain_extension` (`fillet_solver/trace_reach.rs`):
//! half the domain's size each way (`surface_extension_factor`), and in the directions that
//! run across the edge at least the trace's reach (`sm_ExtendTraceToItsRails`,
//! `fillet_executive/session/trace_reach.rs`, WR-609), the reach in 3D converted to the
//! direction's parameter by the domain's length in 3D through its middle. A direction is
//! across the edge unless the edge's trim tangent at its middle, scaled to 3D proportions,
//! runs along it by 0.9 or more. The trace's step is clipped to those domains and the trace
//! ends where a foot meets their boundary (`StepSolve`'s clip). So the room past an end is
//! decided by both feet, not by one spine interval: a broad support lets the run go on, a
//! foot moving fast across a narrow one stops it.
//!
//! scx's analytic supports have no natural domain in an unbounded direction (the pin's
//! planes and cylinders carry their NURB's, made over the body's face): there the face's
//! own box in that parameter stands for it. A periodic direction's natural range is its whole
//! turn, grown a tenth of a turn past each end (the pin's trace stops where it comes back onto
//! itself, `extension_stops_on_closure`); here the face's own part of the turn stands for it,
//! grown alike both ways and to half a turn from its middle at most ([`turned_past`]). The along-edge reach at an oblique end is ported
//! ([`along_reach`], the pin's `oblique_end_reach` / `trace_reach_along`). With no closing
//! extension the run's spine limit is a bound the grown domains always meet first
//! ([`Room::caps`]), never a reach.

use std::sync::Arc;

use crate::flat::{Halt, pay};
use crate::link_edge::LinkEdge;
use scx_brep::{Brep, EdgeId, FaceId, UseGeom};
use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::domain::ParamDomain;
use scx_num::expansion::Expansion;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO_SQRT;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::Boundary::{UMax, UMin, VMax, VMin};
use scx_nurbs_surface::{NurbsSurface, NurbsSurfaceError, ParamAxis, Regularity};
use scx_surface::Surface;
use scx_surface::blend::{Blend, RailSpan};

/// The pin's `surface_extension_factor` (`fillet_solver/p1.rs`): half a domain's size.
pub(crate) const SURFACE_EXTENSION: f64 = 0.5;

/// The pin's `periodic_extension_factor` (`setup_offset_extension`, `fillet_solver/p1.rs`):
/// a periodic direction is extended by a fifth of the extension.
const PERIODIC_EXTENSION: f64 = 0.2;

/// The hard stop of a run round a support that closes on itself, in turns from the middle of
/// the face it leaves ([`turned_past`]).
const HALF_TURN: f64 = 0.5;

/// Each support's grown domain, `[u, v]` each `[lo, hi]` (infinite where unclipped).
pub(crate) type Domains = [[[f64; 2]; 2]; 2];

/// The room a run has past each open end ([`super::past_end`], [`Room::spans_until`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Room {
    /// Per end, how far along the spine the run may go on, by its own constraints only (no
    /// reach): an arc's closing extension, a shared turn, a joined or still end, a law held
    /// above half its least value. Infinite where none applies.
    pub(crate) caps: [f64; 2],
    /// Each support's domain grown by the trace's reach ([`grown`]).
    pub(crate) grown: Domains,
    /// Each support's period per axis, where periodic ([`periods`]): a periodic axis's window
    /// is read in the turn that holds the run's feet ([`Room::aligned`]).
    pub(crate) periods: [[Option<f64>; 2]; 2],
}

/// Each of `blend`'s supports' periods, per axis (`None` where not periodic).
pub(crate) fn periods(blend: &Blend) -> [[Option<f64>; 2]; 2] {
    blend.supports().each_ref().map(|s| {
        let d = s.surface().domain();
        [d.u, d.v].map(|p| match p {
            ParamDomain::Periodic { period, .. } => Some(period),
            _ => None,
        })
    })
}

impl Room {
    /// The room with each periodic axis's window moved by whole periods to the turn that holds
    /// `uv`, the feet the run leaves from: the feet's parameters run on continuously from
    /// there, in whichever turn the trace read them.
    pub(crate) fn aligned(&self, uv: [Point2; 2]) -> Self {
        let mut out = *self;
        for (j, p) in uv.iter().enumerate() {
            for (i, c) in [p.x, p.y].into_iter().enumerate() {
                let (Some(Some(period)), Some(w)) = (
                    self.periods.get(j).and_then(|a| a.get(i)).copied(),
                    out.grown.get_mut(j).and_then(|a| a.get_mut(i)),
                ) else {
                    continue;
                };
                if !(period > 0.0) || !w[0].is_finite() || (w[0] <= c && c <= w[1]) {
                    continue;
                }
                let k = ((c - w[0]) / period).floor();
                *w = [w[0] + k * period, w[1] + k * period];
            }
        }
        out
    }

    /// Whether both feet `uv` lie inside their grown domains.
    pub(crate) fn holds(&self, uv: [Point2; 2]) -> bool {
        self.grown.iter().zip(uv).all(|(axes, p)| {
            let [u, v] = axes;
            u[0] <= p.x && p.x <= u[1] && v[0] <= p.y && p.y <= v[1]
        })
    }

    /// Whether the box `cell` of support `j`'s uv lies inside its grown domain.
    fn holds_box(&self, j: usize, [lo, hi]: [Point2; 2]) -> bool {
        self.grown
            .get(j)
            .is_some_and(|[u, v]| u[0] <= lo.x && hi.x <= u[1] && v[0] <= lo.y && hi.y <= v[1])
    }

    /// The farthest spine parameter past `from` at `end` (0 or 1) to which `spans` carry both
    /// feet inside the grown domains and within [`Room::caps`] (t2 1221zzQZ: the same rule
    /// as a march, so the room does not depend on whether the trace already reached it;
    /// 1221zzRL: proved over each span, never read at its ends alone). The spans are read in
    /// traversal order away from `from`; each is admitted whole where its cells (boxes holding
    /// the exact feet and the stored rails over it, [`RailSpan::cells`]) lie inside, else
    /// over its parts ([`Piece::reach`]) up to the first exit or the first part not settled.
    /// `None` where nothing past `from` is admitted.
    pub(crate) fn spans_until(&self, spans: &[RailSpan], from: f64, end: usize) -> Option<f64> {
        // the windows in the turn of the feet at `from` (the span holding it, its near end)
        let at = spans
            .iter()
            .find(|x| x.t()[0] <= from && from <= x.t()[1])
            .map(|x| x.controls().map(|c| if end == 0 { c[3] } else { c[0] }));
        let aligned = at.map(|uv| self.aligned(uv));
        let room = aligned.as_ref().unwrap_or(self);
        let pieces: Vec<Piece> = spans
            .iter()
            .map(|span| Piece {
                t: span.t(),
                controls: span.controls(),
                cells: Some(span.cells().map(|c| [c.min(), c.max()])),
                deviation: span.deviation(),
            })
            .collect();
        room.pieces_until(&pieces, from, end)
    }

    /// [`Room::spans_until`] over the pieces `pieces`, in spine order.
    fn pieces_until(&self, pieces: &[Piece], from: f64, end: usize) -> Option<f64> {
        let cap = self.caps.get(end).copied()?;
        let ordered: Vec<&Piece> = if end == 0 {
            pieces.iter().rev().collect()
        } else {
            pieces.iter().collect()
        };
        let mut reached: Option<f64> = None;
        for piece in ordered {
            let [a, b] = piece.t;
            let far = if end == 0 { a } else { b };
            // only the part past `from`
            if (far - from) * dir(end) <= 0.0 {
                continue;
            }
            match self.reach(piece, from, cap, end) {
                Reach::Whole(t) => reached = Some(t),
                Reach::Stops(t) => {
                    if (t - from) * dir(end) > 0.0 {
                        reached = Some(t);
                    }
                    break;
                }
            }
        }
        reached
    }

    /// How far toward `end` past `from` (and within `cap`) the piece `p` keeps both stored
    /// rails, padded by their certified uv deviation (so the exact feet too), inside the grown
    /// domains: [`Reach::Whole`] to the piece's far end, or [`Reach::Stops`] at the start of
    /// the first part that leaves them or that bisection to the spine's resolution does not
    /// settle. Parts are read in traversal order, so a rail that leaves and comes back (a
    /// cubic bulging out of the domain) stops at its first exit.
    fn reach(&self, p: &Piece, from: f64, cap: f64, end: usize) -> Reach {
        let [a, b] = p.t;
        let (near, far) = if end == 0 { (b, a) } else { (a, b) };
        let start = if (near - from) * dir(end) < 0.0 {
            from
        } else {
            near
        };
        // the cap cuts the piece: no farther than it
        let capped = (far - cap) * dir(end) > 0.0;
        let stop = if capped { cap } else { far };
        if (stop - start) * dir(end) <= 0.0 {
            return Reach::Stops(start);
        }
        let whole = !capped
            && start == near
            && p.cells.is_some_and(|c| {
                c.iter()
                    .enumerate()
                    .all(|(j, cell)| self.holds_box(j, *cell))
            });
        if whole {
            return Reach::Whole(far);
        }
        // the parts in traversal order, bisected where unsettled; the stack holds parts not
        // yet read, the next to read on top
        let length = (b - a).abs();
        let resolution = length * f64::EPSILON.sqrt() * f64::EPSILON.sqrt().sqrt();
        let mut parts = vec![[start, stop]];
        while let Some([x, y]) = parts.pop() {
            if p.inside(self, [x, y]) {
                continue;
            }
            let mid = 0.5 * (x + y);
            // on a span so short that the resolution is under the parameters' own spacing, two
            // neighbours have no middle
            if (y - x).abs() <= resolution || mid == x || mid == y {
                return Reach::Stops(x);
            }
            parts.push([mid, y]);
            parts.push([x, mid]);
        }
        if capped {
            Reach::Stops(stop)
        } else {
            Reach::Whole(far)
        }
    }
}

/// One span of both rails as [`Room::spans_until`] reads it: its spine parameters, each rail's
/// cubic Bézier controls over them, the cells holding the exact feet over the whole span
/// (where known), and the certified uv deviation of the stored rails from the exact feet
/// (`u1, v1, u2, v2`, [`RailSpan::deviation`]).
#[derive(Clone, Copy, Debug)]
struct Piece {
    t: [f64; 2],
    controls: [[Point2; 4]; 2],
    cells: Option<[[Point2; 2]; 2]>,
    deviation: [f64; 4],
}

/// How far a piece is admitted ([`Room::reach`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Reach {
    /// To its far end (the next piece is read).
    Whole(f64),
    /// To this parameter, and no farther.
    Stops(f64),
}

impl Piece {
    /// Whether both rails over the spine parameters `[x, y]` (either order), the hull of
    /// their Bézier controls there padded by the deviation, lie inside `room`'s domains.
    fn inside(&self, room: &Room, [x, y]: [f64; 2]) -> bool {
        let [a, b] = self.t;
        let s = |t: f64| if b > a { (t - a) / (b - a) } else { 0.0 };
        let (s0, s1) = (s(x.min(y)), s(x.max(y)));
        self.controls.iter().enumerate().all(|(j, k)| {
            let part = sub_bezier(*k, s0, s1);
            let du = self.deviation.get(2 * j).copied().unwrap_or(f64::INFINITY);
            let dv = self
                .deviation
                .get(2 * j + 1)
                .copied()
                .unwrap_or(f64::INFINITY);
            let lo = Point2::new(
                part.iter().map(|q| q.x).fold(f64::INFINITY, f64::min) - du,
                part.iter().map(|q| q.y).fold(f64::INFINITY, f64::min) - dv,
            );
            let hi = Point2::new(
                part.iter().map(|q| q.x).fold(f64::NEG_INFINITY, f64::max) + du,
                part.iter().map(|q| q.y).fold(f64::NEG_INFINITY, f64::max) + dv,
            );
            room.holds_box(j, [lo, hi])
        })
    }
}

/// The cubic Bézier `k` over `[s0, s1]` of its own `[0, 1]`, as a cubic Bézier. Not
/// `scx_nurbs::bezier::part`: a coordinate that two neighbours share stays as it is to the bit
/// here ([`split`]), so a rail along a domain's side is not read a rounding outside it.
fn sub_bezier(k: [Point2; 4], s0: f64, s1: f64) -> [Point2; 4] {
    // the part `[0, s1]`, then of it the part `[s0 / s1, 1]`
    let left = split(k, s1).0;
    if s1 > 0.0 {
        split(left, s0 / s1).1
    } else {
        [k[0]; 4]
    }
}

/// de Casteljau's split of `k` at `s`: the parts `[0, s]` and `[s, 1]`.
fn split(k: [Point2; 4], s: f64) -> ([Point2; 4], [Point2; 4]) {
    let lerp = |p: Point2, q: Point2| Point2::new(p.x + s * (q.x - p.x), p.y + s * (q.y - p.y));
    let [p0, p1, p2, p3] = k;
    let (a, b, c) = (lerp(p0, p1), lerp(p1, p2), lerp(p2, p3));
    let (d, e) = (lerp(a, b), lerp(b, c));
    let f = lerp(d, e);
    ([p0, a, d, f], [f, e, c, p3])
}

fn dir(end: usize) -> f64 {
    if end == 0 { -1.0 } else { 1.0 }
}

/// The planes of the end faces that cut a net at an open end past its rails' ends, each
/// normal turned away from the run's inside: where the march past the end stops, and how far
/// the net past it is kept (the rails' ends on the end faces and one section past them).
///
/// scx's own design (row PF1992), not a port. Its model is the pin's planned end
/// (`fillet_executive/session/support_plan.rs`, `planned.rs`, `LastPieceEnd::of_end`), but the
/// pin plans only an end cut by one plane with one transfer of the side rail onto another
/// surface (`support_plan.rs` `finish_plan`, G3 and G4, else `NoPlan::CuttingFace`); a plain
/// Cut end with no transfer has no planned end there. Elsewhere the pin's trace past an
/// `extend_before`/`extend_after` end runs on while its feet stay in the grown domains
/// ([`Room`]) and keeps what it traced where its solver stops (`c4_trace`); on the touching
/// pipes (the corpus' exact cylinders touching at a point) and the cove chamfer chain the pin's
/// march past the end never ran (probe, row PF1992 checkpoint 11): it solved those by other
/// routes, so no pin stop past a plain Cut end was found to port. Only plane end faces: a
/// curved end face has no planned end in the pin, and none is made for it here (the run is
/// kept by its room alone).
#[derive(Clone, Debug)]
pub(crate) struct EndCut {
    outs: Vec<(Point3, Vec3)>,
}

/// How many of an [`EndCut`]'s planes one unit reads: a chain of end faces may be of any length.
const PLANES_A_UNIT: usize = 64;

impl EndCut {
    /// The cut by `planes`, oriented away from `inner`, a point on the run's inside; `None`
    /// where there is no plane, or where the side of any of them `inner` lies on isn't told by its
    /// enclosed distance (the run is then kept by its room alone). A plane left out on its own would
    /// let a section count as past that is still short of it.
    /// For a plane or two; a chain's planes are paid for ([`Self::paid_for`]).
    pub(crate) fn new(planes: &[Frame], inner: Point3) -> Option<Self> {
        let free = |_| Ok::<_, core::convert::Infallible>(());
        match Self::paid_for(planes, inner, free) {
            Ok(cut) => cut,
            Err(never) => match never {},
        }
    }

    /// [`Self::new`], `paid` told of each block of [`PLANES_A_UNIT`] planes before it is read.
    pub(crate) fn paid_for<E>(
        planes: &[Frame],
        inner: Point3,
        mut paid: impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<Self>, E> {
        let mut outs = Vec::new();
        for block in planes.chunks(PLANES_A_UNIT) {
            paid(1)?;
            for f in block {
                let z = f.z().as_vec();
                let side = off(inner, (f.origin(), z));
                let n = if side.is_positive() {
                    -z
                } else if side.hi < 0.0 {
                    z
                } else {
                    return Ok(None);
                };
                outs.push((f.origin(), n));
            }
        }
        Ok((!outs.is_empty()).then_some(Self { outs }))
    }

    /// Whether the section on the feet `p` and `q` lies wholly past every plane: both feet
    /// past each by more than their chord (a round's arc is at most a half turn, inside the
    /// circle on its chord; a chamfer is its chord). The distances and the chord are enclosed: a
    /// plane's origin may lie far off along it, where a distance read plainly loses its sign.
    pub(crate) fn past(&self, p: Point3, q: Point3) -> bool {
        let w = length(from(q, p)).hi;
        self.outs
            .iter()
            .all(|&plane| [p, q].iter().all(|&x| off(x, plane).lo > w))
    }

    /// How far the chord on the feet `p` and `q` lies past every plane, the least a foot is past any,
    /// at least, and whether by more than the chord's length: [`Self::past`]. Below zero where a foot is
    /// short of a plane. `paid` is told of each block of [`PLANES_A_UNIT`] planes before it is read.
    pub(crate) fn past_by<E>(
        &self,
        [p, q]: [Point3; 2],
        mut paid: impl FnMut(u64) -> Result<(), E>,
    ) -> Result<(f64, bool), E> {
        let mut least = f64::INFINITY;
        for block in self.outs.chunks(PLANES_A_UNIT) {
            paid(1)?;
            for &plane in block {
                least = least.min(off(p, plane).lo).min(off(q, plane).lo);
            }
        }
        Ok((least, least > length(from(q, p)).hi))
    }

    /// Whether a ball's section, the arc about `centre` between its feet, lies wholly past every
    /// plane (row `PF9238`): it is inside the triangle of its feet and the point their two tangents
    /// meet at. Everything is read relative to the centre and enclosed, so nothing of the arc's
    /// height is lost far from the origin. With the feet at `a` and `b` from the centre, `ra` and
    /// `rb` long, `m = rb a + ra b` runs along the bisector, and a radius `r` puts the tangents'
    /// point at `2 r ra rb m / |m|^2`; `r` stands for every radius between the two.
    /// [`EndCut::past`], by the chord alone, where the two radii differ, where the feet are near a
    /// half turn apart, which have no such point, and where the triangle isn't proved past.
    ///
    /// This only sizes how far a run is carried on. It proves nothing of the end built there: the
    /// station's solve and the plane that stands for an end wall have errors of their own.
    pub(crate) fn arc_past(&self, centre: Point3, [p, q]: [Point3; 2]) -> bool {
        let (a, b) = (from(p, centre), from(q, centre));
        let (ra, rb) = (length(a), length(b));
        let r = ra.hull(rb);
        let round = r.is_finite() && r.hi - r.lo <= EFF_ZERO_SQRT * r.lo;
        let ([ax, ay, az], [bx, by, bz]) = (a, b);
        let m = [ax * rb + bx * ra, ay * rb + by * ra, az * rb + bz * ra];
        let [mx, my, mz] = m;
        let m2 = mx.square() + my.square() + mz.square();
        let clear = |&(o, normal): &(Point3, Vec3)| {
            let n = [normal.x, normal.y, normal.z].map(Ivl::from);
            let c = off(centre, (o, normal));
            (ra * c + r * dot(a, n)).is_positive()
                && (rb * c + r * dot(b, n)).is_positive()
                && (m2 * c + Ivl::from(2.0) * r * ra * rb * dot(m, n)).is_positive()
        };
        (round && m2.is_positive() && self.outs.iter().all(clear)) || self.past(p, q)
    }
}

/// `x - o`, enclosed.
fn from(x: Point3, o: Point3) -> [Ivl; 3] {
    [(x.x, o.x), (x.y, o.y), (x.z, o.z)].map(|(x, o)| Ivl::difference(x, o))
}

/// The dot product of `a` and `b`, enclosed.
fn dot([ax, ay, az]: [Ivl; 3], [bx, by, bz]: [Ivl; 3]) -> Ivl {
    ax * bx + ay * by + az * bz
}

/// How far `x` lies off the plane through `o` toward its normal `n`, enclosed.
fn off(x: Point3, (o, n): (Point3, Vec3)) -> Ivl {
    dot(from(x, o), [n.x, n.y, n.z].map(Ivl::from))
}

/// The length of `v`, enclosed.
fn length([x, y, z]: [Ivl; 3]) -> Ivl {
    (x.square() + y.square() + z.square()).sqrt()
}

/// Each of `blend`'s supports' domains grown as the pin grows its base surfaces' before a
/// trace past an end (module docs): `faces` the edge `e`'s faces the supports are read on,
/// `reach` WR-609's (`2 d + r`, [`super`]'s).
pub(crate) fn grown(
    body: &Brep,
    e: &LinkEdge<'_>,
    faces: [FaceId; 2],
    blend: &Blend,
    [reach, along]: [f64; 2],
) -> Domains {
    let supports = blend.supports();
    core::array::from_fn(|j| {
        let (Some(s), Some(&f)) = (supports.get(j), faces.get(j)) else {
            return [[f64::NEG_INFINITY, f64::INFINITY]; 2];
        };
        grown_one(body, e, f, s.surface(), [reach, along])
    })
}

/// The domain a flat B-spline support `s` is carried on over so that a trace may run `past`
/// (3D) beyond it: its own, grown at each side by that much of its size there or by the pin's
/// half, whichever is more. `None`, the pin's half domain kept, where `s` is no B-spline, or
/// is not proved both flat and regular over all of that domain (row PF1992).
///
/// A plane's trace has no such bound, so a flat patch in its place is held to one only by how
/// it is written: a wall patch as high as the wall stopped a rail that the wall's plane carries
/// to its crossing with the next blend's rail. The surface traced stays the patch, its end
/// pieces' polynomials continued, which is what the proof reads ([`scx_nurbs_surface`]'s
/// `extended_within`): every control point of the continuation in one plane, to what moving a
/// net leaves of one ([`FLAT`]) and the continuation's own bound, every weight positive (the
/// continuation refuses any other), and its normal vanishing nowhere, as a flat patch's
/// parameters may still fold or run out past its sides. A curved patch keeps the pin's bound:
/// its continuation is no surface the face names.
///
/// # Errors
///
/// [`Stopped`] once `stop` is set.
pub(crate) fn flat_past(
    s: &Surface,
    past: f64,
    stop: &Stop,
) -> Result<Option<[[f64; 2]; 2]>, Stopped> {
    let Surface::Nurbs(n) = s else {
        return Ok(None);
    };
    if flat_off(n).is_none_or(|(off, size)| off > FLAT * size) {
        return Ok(None);
    }
    let d = n.domain();
    let m = d.mid();
    let length = |p: Point2, q: Point2| (s.point(p) - s.point(q)).length();
    let along = [
        length(Point2::new(d.min().x, m.y), Point2::new(d.max().x, m.y)),
        length(Point2::new(m.x, d.min().y), Point2::new(m.x, d.max().y)),
    ];
    if !along.iter().all(|&l| l > EFF_ZERO_SQRT) {
        return Ok(None);
    }
    let [du, dv] = along;
    let size = d.max() - d.min();
    let by = [(size.x, du), (size.y, dv)].map(|(w, l)| w * SURFACE_EXTENSION.max(past / l));
    let [bu, bv] = by;
    let Some(to) = d.expanded_vec(Vec2::new(bu, bv)) else {
        return Ok(None);
    };
    let Ok((net, Some(within))) = n.extended_within(to) else {
        return Ok(None);
    };
    if flat_off(&net).is_none_or(|(off, size)| off > FLAT * size + within) {
        return Ok(None);
    }
    match net.certify_regular(within, stop) {
        Ok(Regularity::Regular) => Ok(Some([[to.min().x, to.max().x], [to.min().y, to.max().y]])),
        Err(NurbsSurfaceError::Stopped(s)) => Err(s),
        Ok(Regularity::NotCertified) | Err(_) => Ok(None),
    }
}

/// The domain a net's stations are read over past its own: grown on each side as far as the pin
/// grows a support's ([`SURFACE_EXTENSION`]), a periodic direction as it is. `None` where the net's
/// domain is none.
pub(crate) fn continued(n: &NurbsSurface<3>) -> Option<Extent2d> {
    let d = n.domain();
    let size = d.max() - d.min();
    let by = |axis: ParamAxis, w: f64| {
        if n.period(axis).is_some() {
            0.0
        } else {
            w * SURFACE_EXTENSION
        }
    };
    d.expanded_vec(Vec2::new(
        by(ParamAxis::U, size.x),
        by(ParamAxis::V, size.y),
    ))
}

/// The surface `s` a chamfer held from its edge rolls off, for the lead that measures over it
/// ([`scx_surface::blend::RolledOff`]): a net carried on past its domain by its own end pieces'
/// polynomials, as far as the pin grows a support's ([`SURFACE_EXTENSION`]), a periodic direction
/// as it is. Past the edge's open end the section meets the seam past the net's end, where a
/// point of the net itself is searched for no farther than its domain (row `PF1992`). A net that
/// has no such continuation is given as it is: a section past its end then has no length.
pub(crate) fn led_from(s: &Arc<Surface>) -> Arc<Surface> {
    let Surface::Nurbs(n) = s.as_ref() else {
        return s.clone();
    };
    continued(n)
        .and_then(|to| n.extended(to).ok())
        .map_or_else(|| s.clone(), |x| Arc::new(Surface::Nurbs(Arc::new(x))))
}

/// How far, relative to the size of its coordinates, a net that is flat may read off its
/// plane: what turning and moving it leaves of a flat one, a few of the last bits, with room.
/// On coordinates up to 10 mm that is 1e-12 mm, up to 1 m 1e-10 mm. It only says how far a net is
/// carried on for the search ([`flat_past`], and which walls the trace carries on): no plane takes
/// its place, and every station and bound is read on the patch itself. Which law a chamfer is made
/// by is asked of [`plane_net`].
const FLAT: f64 = 1e-13;

/// Whether `s` is a plane all over its domain and past it, exactly: a plane, or a net whose control
/// points as stored lie in one with no rounding, a rational one's with its weights (`(w P, w)`, all
/// `w` above zero). Every point of it, past its domain too, is in that plane then: its sections are
/// straight, and a distance along one is the distance across. (Row `PF1992`, reviews 1245B and
/// 1257M point 2: a net within any allowance of a plane is not one. A ripple inside the allowance,
/// steep where it is short, adds length to its sections, and a short last span carried on leaves the
/// plane by far more than its points stand off it.)
pub(crate) fn plane_net(s: &Surface) -> bool {
    match s {
        Surface::Plane(_) => true,
        Surface::Nurbs(n) => coplanar(n).unwrap_or(false),
        _ => false,
    }
}

/// Whether `n`'s control points as stored are exactly coplanar ([`plane_net`]); `None` where they
/// give no plane.
// perf: three points and a plane in exact terms, then one sum a point up to the first that is off
fn coplanar(n: &NurbsSurface<3>) -> Option<bool> {
    let rows: Vec<[f64; 4]> = match (n.weighted_points(), n.weights()) {
        (Some(points), Some(weights)) => (points.points().iter().zip(weights.points()))
            .map(|(&[x, y, z], &w)| [x, y, z, w])
            .collect(),
        _ => (n.points().points().iter())
            .map(|&[x, y, z]| [x, y, z, 1.0])
            .collect(),
    };
    if !rows.iter().all(|r| r[3] > 0.0) {
        return Some(false);
    }
    // three points well apart, so that the plane is one
    let at = |i: usize| (n.points().points().get(i)).map(|p| Vec3::from(*p));
    let first = at(0)?;
    let farthest = |of: &dyn Fn(Vec3) -> f64| {
        (0..rows.len())
            .filter_map(|i| Some((i, of(at(i)? - first))))
            .max_by(|p, q| p.1.total_cmp(&q.1))
            .map(|(i, _)| i)
    };
    let second = farthest(&|p| p.length())?;
    let along = at(second)? - first;
    let third = farthest(&|p| along.cross(p).length())?;
    let of = |i: usize| rows.get(i).map(|r| r.map(Expansion::of));
    let [a, b, c] = [of(0)?, of(second)?, of(third)?];
    // the plane's four numbers: the minors of the three rows, one column left out of each
    let minor = |[i, j, k]: [usize; 3]| -> Option<Expansion> {
        let two = |p: usize, q: usize| -> Option<Expansion> {
            Some((b.get(p)?.mul(c.get(q)?)).sub(&b.get(q)?.mul(c.get(p)?)))
        };
        let sum = a.get(i)?.mul(&two(j, k)?).sub(&a.get(j)?.mul(&two(i, k)?));
        Some(sum.add(&a.get(k)?.mul(&two(i, j)?)))
    };
    let plane = [
        minor([1, 2, 3])?,
        minor([0, 2, 3])?.neg(),
        minor([0, 1, 3])?,
        minor([0, 1, 2])?.neg(),
    ];
    if plane.iter().all(|m| m.sign() == 0) {
        return None;
    }
    Some(rows.iter().all(|r| {
        (plane.iter().zip(r))
            .fold(Expansion::default(), |sum, (m, &x)| {
                sum.add(&m.mul(&Expansion::of(x)))
            })
            .sign()
            == 0
    }))
}

/// Whether `s` is a plane, or a net whose control points lie in one to the rounding of their
/// coordinates ([`FLAT`]), weights above zero or none: what the search for a rail's end carries on.
pub(crate) fn flat_net(s: &Surface) -> bool {
    match s {
        Surface::Plane(_) => true,
        Surface::Nurbs(n) => {
            n.weights()
                .is_none_or(|w| w.points().iter().all(|&w| w > 0.0))
                && flat_off(n).is_some_and(|(off, size)| off <= FLAT * size)
        }
        _ => false,
    }
}

/// How far `n`'s control points lie at most off the plane through three of them (the first,
/// the farthest from it, and the farthest from their line), and the largest of their
/// coordinates and spread. `None` where they lie on one line.
fn flat_off(n: &NurbsSurface<3>) -> Option<(f64, f64)> {
    let points = n.points().points();
    let at = |p: &[f64; 3]| Vec3::from(*p);
    let a = at(points.first()?);
    let farthest = |of: &dyn Fn(Vec3) -> f64| {
        points
            .iter()
            .map(|p| at(p) - a)
            .max_by(|p, q| of(*p).total_cmp(&of(*q)))
    };
    let b = farthest(&|p| p.length())?;
    let normal = b.cross(farthest(&|p| b.cross(p).length())?);
    let len = normal.length();
    if !(len > EFF_ZERO_SQRT * b.length() * b.length()) {
        return None;
    }
    let off = |p: &[f64; 3]| ((at(p) - a).dot(normal) / len).abs();
    let size = points
        .iter()
        .flatten()
        .fold(b.length(), |m, x| m.max(x.abs()));
    Some((points.iter().map(off).fold(0.0, f64::max), size))
}

fn grown_one(
    body: &Brep,
    e: &LinkEdge<'_>,
    f: FaceId,
    s: &Surface,
    [reach, along_reach]: [f64; 2],
) -> [[f64; 2]; 2] {
    let d = s.domain();
    let face = body.face(f);
    // the box the support was made over, where the face is still on that surface (the pin's
    // analytic surfaces carry the NURB made over it, `natural_uv_domain_with_nurb`: a box
    // plane's whole side, probe 12-21), with the face's own box (a domain holds its face; a
    // made box kept across a split need not, t2 1221zzRL)
    let own = face.and_then(scx_brep::Face::uv_box);
    let made = face
        .filter(|x| x.surface() == s)
        .and_then(|x| x.record().made_box());
    let boxed = match (made, own) {
        (Some(m), Some(b)) => Some(m.union(b)),
        (m, b) => m.or(b),
    };
    let axis = |i: usize| boxed.map(|b| [b.min(), b.max()].map(|p| if i == 0 { p.x } else { p.y }));
    // the natural domain per axis: the surface's own where bounded; else the box (a periodic
    // axis too: a finite representative period, so the other axis's middle line is read)
    let natural = |p: ParamDomain, boxed: Option<[f64; 2]>| -> Option<[f64; 2]> {
        match p {
            ParamDomain::Bounded(x) => Some([x.min(), x.max()]),
            // the pin's periodic support is made over its whole turn (both touching pipes'
            // cylinders: u over [0, 2 pi r] whatever part of the turn the face holds, probe
            // 12-21): one period from the box's start
            ParamDomain::Periodic { period, base, .. } => {
                let lo = boxed.map_or(base, |[lo, _]| lo);
                Some([lo, lo + period])
            }
            ParamDomain::AtLeast { from, .. } => boxed.map(|[lo, hi]| [lo.max(from), hi]),
            ParamDomain::AtMost { to, .. } => boxed.map(|[lo, hi]| [lo, hi.min(to)]),
            ParamDomain::Unbounded => boxed,
        }
    };
    let u = natural(d.u, axis(0));
    let v = natural(d.v, axis(1));
    let mid = |a: Option<[f64; 2]>| a.map(|[lo, hi]| 0.5 * (lo + hi));
    // the domain's length in 3D through its middle, per axis
    let length = |p: Point2, q: Point2| (s.point(p) - s.point(q)).length();
    let du = match (u, mid(v)) {
        (Some([lo, hi]), Some(m)) => length(Point2::new(lo, m), Point2::new(hi, m)),
        _ => 0.0,
    };
    let dv = match (v, mid(u)) {
        (Some([lo, hi]), Some(m)) => length(Point2::new(m, lo), Point2::new(m, hi)),
        _ => 0.0,
    };
    // the directions across the edge, by its trim tangent at its middle in 3D proportions
    let scale = |a: Option<[f64; 2]>, d3d: f64| match a {
        Some([lo, hi]) if hi > lo => d3d / (hi - lo),
        _ => 0.0,
    };
    let (mut across, mut along_dirs) = ((true, true), (true, true));
    if let Some(t) = trim_tangent(body, e, f) {
        let along = (t.x * scale(u, du), t.y * scale(v, dv));
        let len = scx_num::fmath::hypot(along.0, along.1);
        if len > 0.0 {
            let ratio = (along.0.abs() / len, along.1.abs() / len);
            across = (ratio.0 < 0.9, ratio.1 < 0.9);
            along_dirs = (ratio.0 > 0.1, ratio.1 > 0.1);
        }
    }
    // the extension (the pin's `domain_extension`): half the size, at least the reaches
    // converted to the parameter; round a periodic axis [`turned_past`]; a collapsed side not
    // grown through
    let grow = |p: ParamDomain,
                a: Option<[f64; 2]>,
                (across, along): (bool, bool),
                d3d: f64,
                sides: [bool; 2],
                on_face: Option<[f64; 2]>| {
        let Some([lo, hi]) = a else {
            return [f64::NEG_INFINITY, f64::INFINITY];
        };
        let size = hi - lo;
        let mut by = SURFACE_EXTENSION * size;
        if across && d3d > EFF_ZERO_SQRT {
            by = by.max(reach * size / d3d);
        }
        if along && along_reach > 0.0 && d3d > EFF_ZERO_SQRT {
            by = by.max(along_reach * size / d3d);
        }
        // round a periodic axis the run is measured from the face, not from where its box
        // starts in the turn: that let a run go nearly a whole turn one way and a tenth the
        // other, so a mirrored rib built and the rib did not
        if let ParamDomain::Periodic { period, .. } = p {
            return turned_past(on_face.unwrap_or([lo, hi]), period);
        }
        let [c_lo, c_hi] = sides;
        [
            if c_lo { lo } else { lo - by },
            if c_hi { hi } else { hi + by },
        ]
    };
    [
        grow(
            d.u,
            u,
            (across.0, along_dirs.0),
            du,
            [s.collapsed_side(UMin), s.collapsed_side(UMax)],
            axis(0),
        ),
        grow(
            d.v,
            v,
            (across.1, along_dirs.1),
            dv,
            [s.collapsed_side(VMin), s.collapsed_side(VMax)],
            axis(1),
        ),
    ]
}

/// How far round its support, of `period`, a run goes on past a face that holds `on_face` of the
/// turn: past either side by half of what the face holds, as over a support that does not close,
/// and by a tenth of a turn at least (the pin's, past its seam); but no farther than
/// [`HALF_TURN`] from the face's middle, where the way on and the way back meet, unless the
/// tenth itself is.
fn turned_past([lo, hi]: [f64; 2], period: f64) -> [f64; 2] {
    let size = (hi - lo).min(period);
    let least = SURFACE_EXTENSION * PERIODIC_EXTENSION * period;
    let left = HALF_TURN * period - 0.5 * size;
    let by = (SURFACE_EXTENSION * size).min(left).max(least);
    [lo - by, lo + size + by]
}

/// The edge `e`'s pcurve tangent on face `f` at its middle, where it has one.
fn trim_tangent(body: &Brep, e: &LinkEdge<'_>, f: FaceId) -> Option<Vec2> {
    let (_, [lo, hi]) = e.curve(body).ok()?;
    let (e, t) = e.at(0.5 * (lo + hi));
    let edge = body.edge(e)?;
    edge.uses_on(|x| x.id() == f).find_map(|u| match u.geom() {
        UseGeom::Pcurve { curve, .. } => Some(curve.jet::<1>(t, Approach::Above).d[0]),
        UseGeom::Point(_) => None,
    })
}

/// How far past each end of the edge `e` a rail beside it, `d_rail` from it, meets the straight side
/// edges of `faces` that leave that end obliquely on past it: the largest `d_rail cos / sin` of their
/// angles with the edge, `[of all, of those past the pin's tangency of an edge that is straight]`.
/// `0` where there is none, and at both ends where `e` is closed.
///
/// An estimate with the largest setback: for unequal feet, or a size that runs by a law, the foot at
/// that end can be nearer.
/// `tol` reads a side as straight ([`crate::flat::line_of`]).
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn oblique_ends(
    body: &Brep,
    e: &LinkEdge<'_>,
    faces: [FaceId; 2],
    d_rail: f64,
    tol: f64,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<[[f64; 2]; 2], Halt> {
    let mut far = [[0.0; 2]; 2];
    let Ok([v0, v1]) = e.ends(body) else {
        return Ok(far);
    };
    if v0 != v1 {
        for (far, v) in far.iter_mut().zip([v0, v1]) {
            *far = past_oblique(body, e, faces, (v, d_rail), tol, (budget, stop))?;
        }
    }
    Ok(far)
}

/// The pin's `oblique_end_reach` (`fillet_executive/session/trace_reach.rs`, its
/// `trace_reach_along`): twice the farthest a rail runs past either end of its edge to a straight
/// side that leaves it obliquely ([`oblique_ends`]), plus `radius`; `0` where there is none.
pub(crate) fn along_reach(ends: [[f64; 2]; 2], radius: f64) -> f64 {
    let most = ends[0][0].max(ends[1][0]);
    if most > 0.0 { 2.0 * most + radius } else { 0.0 }
}

/// How far past one end the trace has to run for its rails to meet the sides there, `at` as
/// [`oblique_ends`] gives it: as far as [`along_reach`] counts it, where they meet no sooner than the
/// trace's own `reach` ends, within `tol`; `0` where that reach is enough or no side is met (row
/// `PF13303`).
///
/// A side within the pin's tangency of the edge's line, that angle included, carries the edge on, and a
/// rail is not followed to it: the blend ends there by the rules of a smooth end.
pub(crate) fn oblique_reach(at: [f64; 2], [reach, radius]: [f64; 2], tol: f64) -> f64 {
    let far = at[1];
    if far > 0.0 && far + tol > reach {
        2.0 * far + radius
    } else {
        0.0
    }
}

/// The edges at a vertex, or the control points of one, read for a unit.
const BLOCK: usize = 256;

/// Before reading `at` of a row of edges or control points: at the start of each [`BLOCK`] the stop is
/// looked at, and a unit is paid for each but the first, which the trace's own work covers. So a common
/// edge, with its few sides, costs no more than before.
fn pay_block(at: usize, budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    if at.is_multiple_of(BLOCK) {
        pay(u64::from(at > 0), budget, stop)?;
    }
    Ok(())
}

/// Whether `curve` over `[t0, t1]` is a line within `tol`. A spline's control points are paid by
/// [`pay_block`].
fn runs_straight(
    curve: &scx_curve::Curve,
    [t0, t1]: [f64; 2],
    tol: f64,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, Halt> {
    let Some(over) = scx_num::extent1d::Extent1d::new(t0, t1) else {
        return Ok(false);
    };
    let mut read = 0_usize;
    let line = curve.line_within_paid(over, tol, || {
        let at = read;
        read += 1;
        pay_block(at, budget, stop)
    })?;
    Ok(line.is_some())
}

/// The farthest past `v` that a rail `d_rail` beside the edge `e`'s line meets a straight side edge of
/// `faces` which leaves `v` obliquely on past it: `d_rail cos / sin`, the sine held at 1e-3 at least.
/// Of all of them, and of those at an angle past the pin's tangency. `0` where there is none.
///
/// The second is `0` too where `e` itself is not straight: the line it would be told from is not its rail's.
///
/// The edges at `v` and the control points of one are paid by [`pay_block`].
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
fn past_oblique(
    body: &Brep,
    e: &LinkEdge<'_>,
    faces: [FaceId; 2],
    (v, d_rail): (scx_brep::VertexId, f64),
    tol: f64,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<[f64; 2], Halt> {
    // the pin's `EFF_ZERO_RAD` (1e-4 degrees)
    const LEAST: f64 = 1.0e-4 * core::f64::consts::PI / 180.0;
    // the pin's `MIN_SLOPE_SIN`
    const MIN_SLOPE_SIN: f64 = 1.0e-3;
    let straight = |x: EdgeId, budget: &mut Budget| match crate::chain::curve_of(body, x) {
        Ok((c, over)) => runs_straight(c, over, tol, (budget, stop)),
        Err(_) => Ok(false),
    };
    let leaving = |x: EdgeId| -> Option<Vec3> {
        let (curve, [t0, t1]) = crate::chain::curve_of(body, x).ok()?;
        let ends = body.edge(x)?.ends();
        let (t, sign, side) = if ends[0] == v {
            (t0, 1.0, Approach::Above)
        } else if ends[1] == v {
            (t1, -1.0, Approach::Below)
        } else {
            return None;
        };
        let d = curve.jet::<1>(t, side).d[0] * sign;
        let len = d.length();
        (len > 0.0).then(|| d * (1.0 / len))
    };
    let (Some(own), Some(vertex)) = (e.at_vertex(body, v), body.vertex(v)) else {
        return Ok([0.0; 2]);
    };
    let Some(t_fil) = leaving(own) else {
        return Ok([0.0; 2]);
    };
    let mut most = [0.0_f64; 2];
    for (i, side) in vertex.edges().enumerate() {
        pay_block(i, budget, stop)?;
        let id = side.id();
        let [a, b] = side.ends();
        if e.covers(id) || a == b || !side.fins().any(|fin| faces.contains(&fin.face)) {
            continue;
        }
        let Some(t_side) = leaving(id) else {
            continue;
        };
        let cos_back = -t_side.dot(t_fil);
        let sin = t_side.cross(t_fil).length();
        if !(cos_back > 0.0 && sin > LEAST) {
            continue;
        }
        if !straight(id, budget)? {
            continue;
        }
        let proj = d_rail * (cos_back / sin.max(MIN_SLOPE_SIN));
        if proj.is_finite() {
            most[0] = most[0].max(proj);
            if !crate::chain::within_tangency(t_side, -t_fil) {
                most[1] = most[1].max(proj);
            }
        }
    }
    // beside an edge that bends the rail leaves its tangent, and the cotangent doesn't say where it meets
    if most[1] > 0.0 && !straight(own, budget)? {
        most[1] = 0.0;
    }
    Ok(most)
}

/// Whether the side edge on `curve`, from the parameter `near` at a vertex to `far`, is proved to
/// run straight on from an edge that leaves the vertex along the unit vector `back`: the curve lies
/// along the line between its ends ([`crate::flat::line_of`]), and its far end on the line through
/// the vertex against `back`, both within `zone`. A side at an angle to that line does not, and
/// neither does one that bends.
fn runs_straight_on(
    curve: &scx_curve::Curve,
    [near, far]: [f64; 2],
    back: Vec3,
    zone: f64,
) -> bool {
    let straight = scx_num::extent1d::Extent1d::new(near.min(far), near.max(far))
        .is_some_and(|i| crate::flat::line_of(curve, i, zone).is_some());
    let along = curve.point(far) - curve.point(near);
    straight && along.dot(back) < 0.0 && along.cross(back).length() <= zone
}

/// How far past its end vertex `v` a held chamfer's rail can run along the edge `e` before it
/// meets a side edge of one of its `faces` that leaves `v` on past the end at a shallow angle:
/// twice the largest `d cos / sin` of those sides' angles with the edge, plus `radius`, and no
/// farther than the side is long. `0` where every side leaves `v` square to the edge, back along
/// it, or straight on from it ([`runs_straight_on`]): a rail held beside the edge's line comes no
/// nearer to a side on that line, however long (row PF8828). Any other side at a small angle, or
/// one that bends, is allowed its whole length.
///
/// [`along_reach`] is the pin's, for straight sides only, and grows the supports' domains. The
/// pin's chamfer keeps the offsets of its middle section, and where the faces open towards the
/// end its feet come nearer the edge there. Feet held at `d` do not, and meet such a side later:
/// on the root of a boss leaning 20 degrees, whose disc's rim leaves the root at about 9 degrees,
/// about 7 `d` past the end, where the trace's own reach is about 3 `d` (row PF1992).
pub(crate) fn side_reach(
    body: &Brep,
    e: &LinkEdge<'_>,
    faces: [FaceId; 2],
    v: scx_brep::VertexId,
    [d, radius]: [f64; 2],
) -> f64 {
    /// The chords a side's length is summed over.
    const CHORDS: i32 = 16;
    let zone = body.resolution().zone().mm();
    let leaving = |x: EdgeId| -> Option<(Vec3, f64)> {
        let (curve, [t0, t1]) = crate::chain::curve_of(body, x).ok()?;
        let [a, b] = body.edge(x)?.ends();
        let (t, sign, side) = if a == b {
            return None;
        } else if a == v {
            (t0, 1.0, Approach::Above)
        } else if b == v {
            (t1, -1.0, Approach::Below)
        } else {
            return None;
        };
        let dir = curve.jet::<1>(t, side).d[0] * sign;
        let at = |i: i32| curve.point(t0 + (t1 - t0) * f64::from(i) / f64::from(CHORDS));
        let long = (0..CHORDS).map(|i| (at(i + 1) - at(i)).length()).sum();
        let len = dir.length();
        (len > 0.0).then(|| (dir * (1.0 / len), long))
    };
    let (Some((into, _)), Some(vertex)) = (e.at_vertex(body, v).and_then(leaving), body.vertex(v))
    else {
        return 0.0;
    };
    let straight_on = |side: scx_brep::Edge<'_>| {
        crate::chain::curve_of(body, side.id()).is_ok_and(|(curve, [t0, t1])| {
            let run = if side.start().id() == v {
                [t0, t1]
            } else {
                [t1, t0]
            };
            runs_straight_on(curve, run, into, zone)
        })
    };
    let mut most = 0.0_f64;
    for side in vertex.edges() {
        if e.covers(side.id()) || !side.fins().any(|f| faces.contains(&f.face)) {
            continue;
        }
        let Some((out, long)) = leaving(side.id()) else {
            continue;
        };
        let (cos, sin) = (-out.dot(into), out.cross(into).length());
        if cos > 0.0 {
            let far = 2.0 * d * cos / sin + radius;
            most = most.max(if far <= long {
                far
            } else if straight_on(side) {
                0.0
            } else {
                long
            });
        }
    }
    most
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_num::units::Length;

    /// Row `PF14361`: a chain of 1,000 end planes is paid for in blocks, each before it is read: one
    /// unit short is spent, a stop set while the planes are read ends the reading, and what is read is
    /// what [`EndCut::past`] reads, whichever way the planes are listed.
    #[test]
    fn a_long_chain_of_end_planes_is_paid_for_and_stopped_in_blocks() {
        let n = 1000_usize;
        let units = n.div_ceil(PLANES_A_UNIT) as u64;
        let at = |h: f64| Frame::new(Point3::new(0.0, 0.0, h), Vec3::Z, Vec3::X).unwrap();
        let mut planes: Vec<Frame> = (0..n).map(|k| at(0.001 * k as f64)).collect();
        let inner = Point3::new(0.0, 0.0, -1.0);
        let feet = |z: f64| [Point3::new(0.0, 0.0, z), Point3::new(0.5, 0.0, z)];
        for _ in 0..2 {
            let cut = EndCut::new(&planes, inner).unwrap();
            for (z, want) in [(0.5, false), (1.25, false), (1.75, true)] {
                let stop = Stop::new();
                let mut budget = Budget::new(units);
                let (by, past) = cut
                    .past_by(feet(z), |k| pay(k, &mut budget, &stop))
                    .unwrap();
                assert!(
                    (by - (z - 0.999)).abs() < 1e-12 && past == want,
                    "{z}: {by}"
                );
                let [p, q] = feet(z);
                assert_eq!(cut.past(p, q), want);
                assert!(
                    pay(1, &mut budget, &stop).is_err(),
                    "all of the grant is used"
                );
            }
            let mut budget = Budget::new(units - 1);
            let stop = Stop::new();
            let short = cut.past_by(feet(1.0), |k| pay(k, &mut budget, &stop));
            assert!(matches!(short, Err(Halt::Exhausted(_))));
            let mut budget = Budget::new(units - 1);
            let short = EndCut::paid_for(&planes, inner, |k| pay(k, &mut budget, &stop));
            assert!(matches!(short, Err(Halt::Exhausted(_))));
            // stopped in the middle: no block is read after it
            let (mut budget, mut blocks) = (Budget::unlimited(), 0);
            let halted = cut.past_by(feet(1.0), |k| {
                blocks += 1;
                if blocks == 8 {
                    stop.set();
                }
                pay(k, &mut budget, &stop)
            });
            assert!(matches!(halted, Err(Halt::Stopped)) && blocks == 8);
            planes.reverse();
        }
    }

    /// Row `PF7118`: a pair's trim runs, at the pair's middle, along the pair's curve there: on the
    /// flat face it lies on, whichever of its two edges the middle is on.
    #[test]
    fn the_trim_tangent_of_a_pair_is_its_curves_at_its_middle() {
        for turn in [86.0, 90.0, 274.0] {
            let body = crate::link_edge::tests::rods(turn);
            let pair = crate::link_edge::tests::a_pair(&body);
            let (curve, [lo, hi]) = pair.curve(&body).unwrap();
            let along = curve.jet::<1>(0.5 * (lo + hi), Approach::Above).d[0];
            let flat = |f: &FaceId| match body.face(*f).unwrap().surface() {
                Surface::Plane(p) => Some((*f, *p.frame())),
                _ => None,
            };
            let (face, frame) = pair.faces(&body).iter().find_map(flat).unwrap();
            let t = trim_tangent(&body, &pair, face).unwrap();
            let got = frame.x().as_vec() * t.x + frame.y().as_vec() * t.y;
            assert!((got - along).length() < 1e-6 * along.length(), "{turn}");
        }
    }

    /// Row PF1992: the planned end past an end face z = 2, the run's inside below it. A section
    /// lies past it where both feet stand above the plane by more than their chord: feet 2
    /// apart at z 4.5 are past (2.5 > 2); at z 3.5 the lower foot is not (1.5 < 2), as the
    /// arc on that chord can still dip to the plane; with no plane there is no planned end.
    #[test]
    fn a_section_is_past_the_end_faces_where_both_feet_clear_them_by_its_chord() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let plane = Frame::new(Point3::new(0.0, 0.0, 2.0), up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        // the plane's normal is turned away from the inside whichever way it was made
        for z in [up, -up] {
            let plane = Frame::new(plane.origin(), z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
            let cut = EndCut::new(&[plane], Point3::new(0.0, 0.0, -5.0)).unwrap();
            assert!(cut.past(Point3::new(0.0, 0.0, 4.5), Point3::new(2.0, 0.0, 4.5)));
            assert!(!cut.past(Point3::new(0.0, 0.0, 3.5), Point3::new(0.0, 2.0, 5.5)));
            assert!(!cut.past(Point3::new(0.0, 0.0, -4.5), Point3::new(2.0, 0.0, -4.5)));
        }
        assert!(EndCut::new(&[], Point3::new(0.0, 0.0, 0.0)).is_none());
    }

    /// Row `PF9238`: feet a hair short of a half turn apart, both past a plane that the arc between
    /// them reaches 0.002 back over, are not past it; nor is that lost 2^30 from the origin, where
    /// the arc's middle, formed there, rounds onto the centre. Past it by more than their chord
    /// they are.
    #[test]
    fn an_arc_that_reaches_back_over_a_plane_is_not_past_it_far_from_the_origin() {
        let h = scx_num::fmath::powi(0.5, 22);
        for far in [0.0, scx_num::fmath::powi(2.0, 30)] {
            let at = |x: f64, y: f64, z: f64| Point3::new(far + x, y, z);
            let cut = |x: f64| {
                let (n, up) = (Vec3::new(-1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
                EndCut::new(
                    &[Frame::new(at(x, 0.0, 0.0), n, up).unwrap()],
                    at(5.0, 0.0, 0.0),
                )
                .unwrap()
            };
            let (p, q) = (at(h, 0.01, 0.0), at(0.0, -0.01, h));
            for feet in [[p, q], [q, p]] {
                assert!(!cut(0.005).arc_past(at(0.0, 0.0, 0.0), feet), "{far}");
                assert!(cut(0.03).arc_past(at(0.0, 0.0, 0.0), feet), "{far}");
            }
        }
    }

    /// Row `PF9238`: a quarter turn of radius 1 is past a plane its feet and its tangents' point
    /// are past, though its chord is longer than a foot's distance; not past one its middle reaches
    /// over, and with feet at two radii only the chord counts.
    #[test]
    fn a_quarter_turn_is_past_a_plane_its_tangents_point_is_past() {
        for far in [0.0, scx_num::fmath::powi(2.0, 30)] {
            let at = |x: f64, y: f64| Point3::new(far + x, y, 0.0);
            let cut = |x: f64, y: f64, n: Vec3, inner: Point3| {
                let up = Vec3::new(0.0, 0.0, 1.0);
                EndCut::new(&[Frame::new(at(x, y), n, up).unwrap()], inner).unwrap()
            };
            let (c, p, q) = (at(0.0, 0.0), at(1.0, 0.0), at(0.0, 1.0));
            let side = cut(-0.25, 0.0, Vec3::new(1.0, 0.0, 0.0), at(-5.0, 0.0));
            // across the bisector, `d` from the centre: the arc's middle is 1 from it
            let across = |d: f64| {
                let s = d * core::f64::consts::FRAC_1_SQRT_2;
                cut(s, s, Vec3::new(1.0, 1.0, 0.0), at(5.0, 5.0))
            };
            for feet in [[p, q], [q, p]] {
                assert!(
                    side.arc_past(c, feet) && !side.past(feet[0], feet[1]),
                    "{far}"
                );
                assert!(!across(0.8).arc_past(c, feet), "{far}");
                assert!(across(1.5).arc_past(c, feet), "{far}");
            }
            assert!(!side.arc_past(c, [p, at(0.0, 1.5)]), "{far}");
        }
    }

    /// Row `PF9238`: feet 0.00005 and 0.00002 inside a plane through the origin are not past it,
    /// wherever on the plane its own origin lies: 2^43 off, a distance read plainly comes out
    /// 0.00098 past. Moved 0.017 past it they are, by more than their chord.
    #[test]
    fn a_section_inside_a_plane_is_not_past_it_wherever_the_planes_origin_lies() {
        let n = Vec3::new(1.0, 1.0, -1.0);
        for h in [0.0, scx_num::fmath::powi(2.0, 43)] {
            let plane = Frame::new(Point3::new(-h, 0.0, -h), n, Vec3::new(1.0, -1.0, 0.0)).unwrap();
            let cut = EndCut::new(&[plane], Point3::new(-5.0, -5.0, 5.0)).unwrap();
            let (p, q) = (
                Point3::new(0.0, 0.000_86, 0.000_95),
                Point3::new(0.0, 0.000_91, 0.000_95),
            );
            let c = Point3::new(-0.000_025, 0.000_885, 0.000_95);
            let on = n * 0.01;
            for [a, b] in [[p, q], [q, p]] {
                assert!(!cut.past(a, b) && !cut.arc_past(c, [a, b]), "{h}");
                assert!(cut.past(a + on, b + on), "{h}");
                assert!(cut.arc_past(c + on, [a + on, b + on]), "{h}");
            }
        }
    }

    /// Row `PF9238`: a run's inside point 0.00005 off a plane through the origin orients it, and feet
    /// on the inside with it are not past. With the plane's own origin 2^43 off along it the side
    /// isn't told, so there is no cut by it, nor by it and a plane that is told.
    #[test]
    fn a_plane_whose_inside_is_not_told_leaves_no_cut() {
        let inner = Point3::new(0.0, 0.000_86, 0.000_95);
        let n = Vec3::new(1.0, 1.0, -1.0);
        let plane =
            |h: f64| Frame::new(Point3::new(-h, 0.0, -h), n, Vec3::new(1.0, -1.0, 0.0)).unwrap();
        let cut = EndCut::new(&[plane(0.0)], inner).unwrap();
        let (p, q) = (Point3::new(0.0, -0.05, 0.0), Point3::new(0.001, -0.05, 0.0));
        let c = Point3::new(0.0005, -0.0505, 0.0);
        assert!(!cut.past(p, q) && !cut.arc_past(c, [p, q]));
        let on = n * 0.05;
        assert!(cut.past(p + on, q + on) && cut.arc_past(c + on, [p + on, q + on]));
        let far = plane(scx_num::fmath::powi(2.0, 43));
        assert!(EndCut::new(&[far], inner).is_none());
        assert!(EndCut::new(&[plane(0.0), far], inner).is_none());
        // on the plane itself neither side is the inside
        assert!(EndCut::new(&[plane(0.0)], Point3::new(1.0, -1.0, 0.0)).is_none());
    }

    /// Row PF1992: a flat patch is carried on over the whole reach asked, twice its height, and
    /// one asked for less than the pin's half keeps the half. A patch bent off its plane is not;
    /// nor is a flat one whose sides, 4 apart at its foot and 2 at its top 2 above, meet 2
    /// further up, inside the reach: its parameters turn over there. The same patch asked for a
    /// reach short of that is.
    #[test]
    fn a_flat_patch_alone_is_carried_on_and_only_while_its_parameters_stay_regular() {
        let patch = |top: f64, lift: f64| {
            let k = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = vec![
                [-2.0, 0.0, 0.0],
                [-top, 0.0, 2.0],
                [2.0, 0.0, 0.0],
                [top, lift, 2.0],
            ];
            let net = scx_nurbs_surface::Net::new(2, 2, points).unwrap();
            Surface::Nurbs(Arc::new(
                NurbsSurface::new(k.clone(), k, net, None).unwrap(),
            ))
        };
        let stop = Stop::default();
        let over = |s: &Surface, past| flat_past(s, past, &stop).unwrap();
        assert_eq!(
            over(&patch(2.0, 0.0), 4.0),
            Some([[-1.0, 2.0], [-2.0, 3.0]])
        );
        assert_eq!(
            over(&patch(2.0, 0.0), 0.5),
            Some([[-0.5, 1.5], [-0.5, 1.5]])
        );
        assert_eq!(over(&patch(2.0, 1e-6), 4.0), None);
        assert_eq!(over(&patch(1.0, 0.0), 4.0), None);
        assert!(over(&patch(1.0, 0.0), 0.5).is_some());
    }

    /// Review 1245B: a wall 10 square, leaning, is flat; with one row of its points 4e-6 off, a
    /// ripple 1e-6 wide in the middle, it still lies within 5e-6 of its plane, but a section across
    /// the ripple is 7e-6 longer, so it is not taken for flat; nor is one bent only past a
    /// face's end.
    #[test]
    fn a_net_that_ripples_within_the_tolerance_is_not_flat() {
        let wall = |rows: &[f64], off: &[f64]| {
            let along = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let mut knots = vec![rows[0]];
            knots.extend(rows);
            knots.push(rows[rows.len() - 1]);
            let up = scx_nurbs::KnotVector::new(1, knots).unwrap();
            // in the plane through x and (0, 0.6, 0.8), `off` along (0, 0.8, -0.6)
            let points = [0.0, 10.0]
                .iter()
                .flat_map(|&x| {
                    (rows.iter().zip(off))
                        .map(move |(&v, &d)| [x, 0.6 * v + 0.8 * d, 0.8 * v - 0.6 * d])
                })
                .collect();
            let net = scx_nurbs_surface::Net::new(2, rows.len(), points).unwrap();
            Surface::Nurbs(Arc::new(NurbsSurface::new(along, up, net, None).unwrap()))
        };
        let rows = [0.0, 5.0, 5.0 + 5e-7, 5.0 + 1e-6, 10.0];
        assert!(flat_net(&wall(&rows, &[0.0; 5])));
        let rippled = wall(&rows, &[0.0, 0.0, 4e-6, 0.0, 0.0]);
        assert!(!flat_net(&rippled) && !plane_net(&rippled));
        let at = |v: f64| rippled.point(Point2::new(0.5, v));
        let long: f64 = rows
            .windows(2)
            .map(|w| (at(w[1]) - at(w[0])).length())
            .sum();
        assert!(long - 10.0 > 5e-6, "{long}");
        assert!(!flat_net(&wall(&[0.0, 9.0, 10.0], &[0.0, 0.0, 1e-6])));
    }

    /// Review 1257M point 2: the law is chosen by the stored points alone, wherever the wall stands
    /// and however short its last span. The ripple 4e-6 high and 1e-6 wide, its heights in `y`, passes
    /// for flat once the wall stands at z = 1e8, whose rounding is larger; a last quadratic span 1e-5
    /// wide with its last control 5e-14 up passes too, and carried on by half stands 1.2e-4 off. Neither
    /// is a plane, and the flat ones are, moved or leaning by an exact slope.
    #[test]
    fn only_a_net_whose_stored_points_are_coplanar_is_a_plane() {
        let ruled = |knots: Vec<f64>, degree: usize, points: &[[f64; 2]], z: f64, lean: f64| {
            let along = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let up = scx_nurbs::KnotVector::new(degree, knots).unwrap();
            let net = [z, z + 16.0]
                .iter()
                .flat_map(|&z| points.iter().map(move |&[x, y]| [x, y + lean * x, z]))
                .collect();
            let net = scx_nurbs_surface::Net::new(2, points.len(), net).unwrap();
            Surface::Nurbs(Arc::new(NurbsSurface::new(along, up, net, None).unwrap()))
        };
        let (a, b, c) = (5.0, 5.0 + 5e-7, 5.0 + 1e-6);
        let knots = || vec![0.0, 0.0, a, b, c, 10.0, 10.0];
        let ripple = |h: f64| [[0.0, 0.0], [a, 0.0], [b, h], [c, 0.0], [10.0, 0.0]];
        let far = ruled(knots(), 1, &ripple(4e-6), 1e8, 0.0);
        assert!(flat_net(&far), "the case: flat to the rounding of 1e8");
        assert!(!plane_net(&far));
        for (z, lean) in [(0.0, 0.0), (1e8, 0.0), (1e8, 0.5)] {
            assert!(
                plane_net(&ruled(knots(), 1, &ripple(0.0), z, lean)),
                "{z} {lean}"
            );
        }

        let last = 1.0 - 1e-5;
        let knots = || vec![0.0, 0.0, 0.0, last, 1.0, 1.0, 1.0];
        let row = |up: f64| {
            let x = [0.0, 0.5 * last, 0.5 * (last + 1.0), 1.0];
            [[x[0], 0.0], [x[1], 0.0], [x[2], 0.0], [x[3], up]]
        };
        let bent = ruled(knots(), 2, &row(5e-14), 0.0, 0.0);
        assert!(flat_net(&bent) && !plane_net(&bent));
        assert!(plane_net(&ruled(knots(), 2, &row(0.0), 0.0, 0.0)));
        let Surface::Nurbs(n) = &bent else {
            panic!("a net");
        };
        let to = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.5).unwrap();
        let on = Surface::Nurbs(Arc::new(n.extended(to).unwrap())).point(Point2::new(0.0, 1.5));
        assert!(on.y > 1.2e-4 && on.y < 1.3e-4, "{on:?}");
    }

    /// The pin's along-edge reach (`oblique_end_reach`): a prism's top edge from (0, 0) to
    /// (10, 0) whose top face's side leaves its end (10, 0) back toward (14, 10), an obtuse
    /// corner with cot 0.4; the side up the other end, and the vertical edges, leave square.
    /// So the reach is 2 (0.4 d) + r.
    #[test]
    fn an_oblique_straight_side_at_an_end_sets_the_along_reach() {
        use scx_testkit::bodies::made::{self, Region, Segment, Span};
        let at =
            [[0.0, 0.0], [10.0, 0.0], [14.0, 10.0], [0.0, 10.0]].map(|[x, y]| Point2::new(x, y));
        let sides = (0..4)
            .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
            .collect();
        let doc = scx_brep::Document::default();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        let body = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        let e = body
            .edges()
            .find_map(|e| {
                let (c, [a, b]) = crate::chain::curve_of(&body, e.id()).ok()?;
                let p = c.point(0.5 * (a + b));
                ((p - Point3::new(5.0, 0.0, 5.0)).length() < 1e-9).then_some(e.id())
            })
            .unwrap();
        let mut fins = body.edge(e).unwrap().fins().map(|f| f.face);
        let faces = [fins.next().unwrap(), fins.next().unwrap()];
        let (d, r) = (1.0, 0.5);
        let free = &mut Budget::unlimited();
        let go = Stop::new();
        let ends = oblique_ends(&body, &e.into(), faces, d, 1e-9, (free, &go)).unwrap();
        let got = along_reach(ends, r);
        assert!((got - (2.0 * 0.4 * d + r)).abs() < 1e-12, "{got}");
        // of the two ends only the oblique one has a side to meet
        for (v, far) in body.edge(e).unwrap().ends().into_iter().zip(ends) {
            let x = body.vertex(v).unwrap().point().x;
            let want = if x > 5.0 { 0.4 * d } else { 0.0 };
            assert!((far[0] - want).abs() < 1e-12, "at {x}: {far:?}");
        }
        // the grown domains hold the feet at the edge's middle on both faces
        let blendless = Room {
            caps: [0.0, 0.0],
            grown: [[[-1.0, 1.0], [-1.0, 1.0]], [[0.0, 2.0], [0.0, 2.0]]],
            periods: [[None; 2]; 2],
        };
        assert!(blendless.holds([Point2::new(0.5, -1.0), Point2::new(2.0, 0.0)]));
        assert!(!blendless.holds([Point2::new(0.5, -1.0), Point2::new(2.0 + 1e-12, 0.0)]));
    }

    /// Row `PF13303`: a side that leaves the end of an edge along x obliquely on past it is followed from
    /// over the pin's tangency of 10 degrees on; up to it, it carries the edge's line on. Where the trace's
    /// own reach gets there, it is left as it is.
    #[test]
    fn a_side_within_the_tangency_has_no_reach_of_its_own() {
        use scx_testkit::bodies::made::{self, Region, Segment, Span};
        for (degrees, met) in [
            (5.0, false),
            (9.99, false),
            (10.01, true),
            (18.0, true),
            (30.0, false),
        ] {
            let slope = scx_num::fmath::tan(f64::to_radians(degrees));
            let at = [
                [0.0, 0.0],
                [10.0, 0.0],
                [30.0, 20.0 * slope],
                [0.0, 20.0 * slope],
            ]
            .map(|[x, y]| Point2::new(x, y));
            let sides = (0..4)
                .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
                .collect();
            let doc = scx_brep::Document::default();
            let region = Region::new(sides, vec![], doc.resolution()).unwrap();
            let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
            let body = made::extrude(&region, &Frame::WORLD, span, &doc)
                .unwrap()
                .body;
            let e = body
                .edges()
                .find(|e| {
                    let [a, b] = e.ends().map(|v| body.vertex(v).unwrap().point());
                    let ends = [Point3::new(0.0, 0.0, 5.0), Point3::new(10.0, 0.0, 5.0)];
                    ends.iter()
                        .all(|p| (*p - a).length().min((*p - b).length()) < 1e-9)
                })
                .unwrap()
                .id();
            let ends = body.edge(e).unwrap().ends();
            let far = ends.map(|v| body.vertex(v).unwrap().point().x > 5.0);
            let mut fins = body.edge(e).unwrap().fins().map(|f| f.face);
            let faces = [fins.next().unwrap(), fins.next().unwrap()];
            let read = |budget: &mut Budget, stop: &Stop| {
                oblique_ends(&body, &e.into(), faces, 1.0, 1e-9, (budget, stop))
            };
            let mut free = Budget::unlimited();
            let got = read(&mut free, &Stop::new()).unwrap();
            // a few edges are within the trace's own work
            assert_eq!(free.used(), 0);
            let stop = Stop::new();
            stop.set();
            let mut unread = Budget::unlimited();
            assert!(matches!(read(&mut unread, &stop), Err(Halt::Stopped)));
            assert_eq!(unread.used(), 0);
            let want = if met { 2.0 / slope + 0.5 } else { 0.0 };
            for (at, far) in got.into_iter().zip(far) {
                let got = oblique_reach(at, [2.5, 0.5], 1e-9);
                let want = if far { want } else { 0.0 };
                assert!((got - want).abs() < 1e-9, "{degrees}: {got}, not {want}");
            }
        }
    }

    /// A spline of 600 control points on a line: 601 readings with its ends, a unit for each 256 past the
    /// first.
    #[test]
    fn a_long_spline_is_paid_while_it_is_read() {
        let points: Vec<_> = (0..600).map(|i| [f64::from(i), 0.0, 0.0]).collect();
        let knots = core::iter::once(0.0)
            .chain((0..600).map(f64::from))
            .chain([599.0]);
        let knots = scx_nurbs::KnotVector::new(1, knots.collect::<Vec<_>>()).unwrap();
        let line = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
        let (line, over) = (scx_curve::Curve::from(line), [0.0, 599.0]);
        let read =
            |budget: &mut Budget, stop: &Stop| runs_straight(&line, over, 1e-9, (budget, stop));
        let mut free = Budget::unlimited();
        assert!(read(&mut free, &Stop::new()).unwrap());
        assert_eq!(free.used(), 2);
        let mut short = Budget::new(1);
        assert!(matches!(
            read(&mut short, &Stop::new()),
            Err(Halt::Exhausted(_))
        ));
        let stop = Stop::new();
        stop.set();
        assert!(matches!(read(&mut free, &stop), Err(Halt::Stopped)));
        assert_eq!(free.used(), 2);
    }

    /// t2 1221zzRL: a span whose ends both lie inside but whose rail leaves between them is
    /// not admitted whole. Unit-square domains, caps [0, 1], one rail's U controls
    /// [0.5, 1.5, 1.5, 0.5] (U = 0.5 + 3 t (1 - t), up to 1.25), every other coordinate 0.5:
    /// the rail leaves at 3 t (1 - t) = 1/2, t = (3 -+ sqrt 3) / 6, so the room runs forward
    /// from 0 to 0.2113248654 and backward from 1 to 0.7886751346. The same extent read over
    /// the span split in two (de Casteljau, at 0.1 and at 0.9): the room is the rails', not
    /// the spans'.
    #[test]
    fn a_rail_leaving_inside_a_span_stops_the_room_at_its_first_exit() {
        let half = Point2::new(0.5, 0.5);
        let bulge = [0.5, 1.5, 1.5, 0.5].map(|u| Point2::new(u, 0.5));
        let whole = Piece {
            t: [0.0, 1.0],
            controls: [bulge, [half; 4]],
            cells: None,
            deviation: [0.0; 4],
        };
        let room = Room {
            caps: [0.0, 1.0],
            grown: [[[0.0, 1.0], [0.0, 1.0]]; 2],
            periods: [[None; 2]; 2],
        };
        let (exit_fwd, exit_back) = ((3.0 - 3.0_f64.sqrt()) / 6.0, (3.0 + 3.0_f64.sqrt()) / 6.0);
        assert!((exit_fwd - 0.211_324_865_4).abs() < 1e-10);
        let fwd = room.pieces_until(&[whole], 0.0, 1).unwrap();
        let back = room.pieces_until(&[whole], 1.0, 0).unwrap();
        assert!((fwd - exit_fwd).abs() < 1e-9, "{fwd}");
        assert!((back - exit_back).abs() < 1e-9, "{back}");
        // split in two: the parts' controls by de Casteljau, each over its own spine interval
        let cut = |at: f64| {
            let (l, r) = split(bulge, at);
            let (hl, hr) = split([half; 4], at);
            [
                Piece {
                    t: [0.0, at],
                    controls: [l, hl],
                    ..whole
                },
                Piece {
                    t: [at, 1.0],
                    controls: [r, hr],
                    ..whole
                },
            ]
        };
        for at in [0.1, 0.5, 0.9] {
            let parts = cut(at);
            let f = room.pieces_until(&parts, 0.0, 1).unwrap();
            let b = room.pieces_until(&parts, 1.0, 0).unwrap();
            assert!(
                (f - fwd).abs() < 1e-9,
                "split at {at}: forward {f} vs {fwd}"
            );
            assert!(
                (b - back).abs() < 1e-9,
                "split at {at}: backward {b} vs {back}"
            );
        }
        // a rail wholly inside is admitted whole, to the cap
        let flat = Piece {
            controls: [[half; 4]; 2],
            ..whole
        };
        assert_eq!(room.pieces_until(&[flat], 0.0, 1), Some(1.0));
        let short = Room {
            caps: [0.0, 0.25],
            ..room
        };
        assert_eq!(short.pieces_until(&[flat], 0.0, 1), Some(0.25));
    }

    /// A span of 5.76e-7 at `t = 10` (a rail run on past its edge's end by the tolerance), its
    /// rail leaving at `f` of the way: the resolution asked of the bisection, 1e-18, is under the
    /// spacing of the parameters there (1.8e-15), so it ends at two neighbours, the exit between
    /// them. It halved the same two neighbours for ever.
    #[test]
    fn a_rail_leaving_a_span_shorter_than_its_parameters_resolve_stops_the_room() {
        let (a, b) = (10.0, 10.000_000_576_121_5);
        let ulp = 1.8e-15;
        for f in [0.3, 0.5, 0.77] {
            let half = Point2::new(0.5, 0.5);
            let rising = [0.0, 1.0, 2.0, 3.0].map(|k| Point2::new(k / 3.0 - f, 0.5));
            let span = Piece {
                t: [a, b],
                controls: [rising, [half; 4]],
                cells: None,
                deviation: [0.0; 4],
            };
            let room = Room {
                caps: [a, b],
                grown: [[[-1.0, 0.0], [0.0, 1.0]], [[0.0, 1.0]; 2]],
                periods: [[None; 2]; 2],
            };
            let got = room.pieces_until(&[span], a, 1).unwrap();
            assert!((got - (a + f * (b - a))).abs() <= 2.0 * ulp, "{f}: {got}");
        }
    }

    /// A plate 1 thick with the vertex v at (0, 0, 1), its top's edge from there back to
    /// (-10, 0, 1) and its top's edge from there along `side`, in that order.
    fn two_in_a_row(side: scx_planar::Segment) -> (Brep, [EdgeId; 2], scx_brep::VertexId) {
        use scx_planar::Segment;
        let [back, v, far, aside] = [
            Point2::new(-10.0, 0.0),
            side.start(),
            side.end(),
            Point2::new(60.0, 200.0),
        ];
        let ring = vec![
            Segment::line(back, v),
            side,
            Segment::line(far, aside),
            Segment::line(aside, back),
        ];
        let doc = scx_brep::Document::default();
        let region = scx_planar::Region::new(ring, Vec::new(), doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
        let mut plain = scx_brep::op::PlainCx::new();
        let made = scx_make::extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc));
        let b = made.unwrap().body;
        let at = |q: Point2| {
            let q = Point3::new(q.x, q.y, 1.0);
            let v = b.vertices().find(|v| (v.point() - q).length() < 1e-9);
            v.unwrap().id()
        };
        let v = at(v);
        let edges = [back, far].map(|q| {
            let ends = [v, at(q)];
            let e = b.edges().find(|e| {
                ends.iter()
                    .all(|&x| e.start().id() == x || e.end().id() == x)
            });
            e.unwrap().id()
        });
        (b, edges, v)
    }

    /// The straight side from (0, 0) to `far`.
    fn to(far: [f64; 2]) -> scx_planar::Segment {
        scx_planar::Segment::line(Point2::new(0.0, 0.0), Point2::new(far[0], far[1]))
    }

    /// [`side_reach`] at the end `v` of the edge `e` of `b`, feet `d` off it.
    fn reach_at(b: &Brep, e: EdgeId, v: scx_brep::VertexId, d: f64) -> f64 {
        let mut fins = b.edge(e).unwrap().fins();
        let faces = [fins.next().unwrap().face, fins.next().unwrap().face];
        side_reach(b, &e.into(), faces, v, [d, 0.0])
    }

    /// Row PF8828 (review 1282J): the picked edge runs back along -x and the next side goes on to
    /// (120, 1.5). The rail 1 off the edge crosses that side at x 80. Twice that, 160, is past the
    /// side's end, so the reach is the side's length; at 0.5 it is 80. With the other edge picked
    /// the side is the one 10 long. The same with the side turned the other way.
    #[test]
    fn a_straight_side_at_a_small_angle_is_reached_for_over_its_whole_length() {
        for y in [1.5, -1.5] {
            let (b, [back, on], v) = two_in_a_row(to([120.0, y]));
            let long = scx_num::fmath::hypot(120.0, 1.5);
            assert!((reach_at(&b, back, v, 1.0) - long).abs() < 1e-9);
            assert!((reach_at(&b, back, v, 0.5) - 80.0).abs() < 1e-9);
            assert!((reach_at(&b, on, v, 1.0) - 10.0).abs() < 1e-9);
        }
    }

    /// Row PF8828, the control: the side goes on along the edge's own line, so a rail beside the
    /// edge never meets it, from either of the two. A hair more than the zone off that line at its
    /// far end, it is a side at an angle again.
    #[test]
    fn a_side_straight_on_from_the_edge_adds_no_reach() {
        let (b, [back, on], v) = two_in_a_row(to([120.0, 0.0]));
        for d in [0.05, 1.0] {
            assert_eq!(reach_at(&b, back, v, d), 0.0);
            assert_eq!(reach_at(&b, on, v, d), 0.0);
        }
        let zone = b.resolution().zone().mm();
        let (b, [back, _], v) = two_in_a_row(to([120.0, 1.5 * zone]));
        assert!((reach_at(&b, back, v, 1.0) - 120.0).abs() < 1e-9);
    }

    /// Row PF8828: a side that leaves along the edge's own line and bends off it, to 10 at its far
    /// end, does not run straight on, and keeps its whole length.
    #[test]
    fn a_side_that_bends_off_the_edges_line_keeps_its_whole_length() {
        let [a, b, c, d] = [[0.0, 0.0], [40.0, 0.0], [80.0, 0.0], [120.0, 10.0]]
            .map(|[x, y]: [f64; 2]| Point2::new(x, y));
        let (b, [back, _], v) = two_in_a_row(scx_planar::Segment::cubic(a, b, c, d));
        let reach = reach_at(&b, back, v, 0.05);
        assert!(reach > 120.0 && reach < 130.0, "{reach}");
    }

    /// Row PF8828 (review 1282J): a side's curve read from either end. One with all its points on
    /// the edge's line runs straight on; the same with a bow 1.5 high between x 60.1 and 61, which
    /// stands between two of 64 even stations, does not; nor does the straight one from an edge
    /// that leaves the vertex the same way it does.
    #[test]
    fn a_bow_between_stations_is_not_straight_on() {
        let side = |high: f64| {
            let knots = vec![0.0, 0.0, 0.0, 60.1, 60.4, 60.7, 61.0, 120.0, 120.0, 120.0];
            let poles = [0.0, 30.05, 60.25, 60.55, 60.85, 90.5, 120.0]
                .map(|x| [x, if x == 60.55 { high } else { 0.0 }, 0.0]);
            let knots = scx_nurbs::KnotVector::new(2, knots).unwrap();
            let curve = scx_nurbs::NurbsCurve::new(knots, poles.to_vec(), None).unwrap();
            scx_curve::Curve::Nurbs(Arc::new(curve))
        };
        let x = Vec3::new(1.0, 0.0, 0.0);
        for (run, back) in [([0.0, 120.0], -x), ([120.0, 0.0], x)] {
            assert!(runs_straight_on(&side(0.0), run, back, 1e-5));
            assert!(!runs_straight_on(&side(0.0), run, -back, 1e-5));
            assert!(!runs_straight_on(&side(2.0), run, back, 1e-5));
        }
        assert!((side(2.0).point(60.55).y - 1.5).abs() < 1e-9);
        for i in 0..=64 {
            assert_eq!(side(2.0).point(120.0 * f64::from(i) / 64.0).y, 0.0);
        }
    }
}
