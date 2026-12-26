// Written for solidcorex. Apache-2.0.
//! The feet's proof over a segment (row `FB-b`, the pin's `prove_feet`, #15129).
//!
//! Over each piece `T` of the joint between a side's own stations, Krawczyk's test
//! ([`krawczyk_region`]) on the foot's equations `G₁ = w·e′`, `G₂ = |w|² − z²`, `w = S(x) −
//! e(t)`, with `t` over all of `T` and the unknowns the correction `δ` to the straight path
//! between the piece's ends' feet on the support's own parameters, `x(t) = x̃ + s (t − t̃) +
//! δ` ([`Joint::prove_piece`]). A pass proves, for every `t` of `T`, one foot in the box and
//! no other: the continuation of the ends' feet. A piece not proved is halved, at most
//! [`PROOF_HALVINGS`] times. Then the corner's rise `(n₁ × n₂)·e′` is proved of one sign
//! over the segment ([`Joint::prove_rise`]), each normal over the root's proved place on its
//! support ([`Joint::root_box`]). A segment's stations then solve their feet from the proved
//! pieces ([`Joint::piece_foot`]), checked against the box the proof holds the foot in.
//!
//! A shaped end's zone is proved by the same proof under its leg law ([`LegLaw`], the pin's
//! `prove_law`, row PF591): each piece's leg enclosed between its ends' (the law is monotone
//! over the zone), over the part of the zone from its whole section to where the legs have
//! fallen to [`PROOF_LEG_SHARE`] of the weld's ([`LegLaw::proved`]). Nearer the tip the feet
//! close on the root and the pieces, a share of the leg, on nothing: those stations are
//! searched, sampled and owed (`Owed::FootRamp`), as in the pin.
//!
//! Where a piece's leg holds over it, the chain from the root to its foot is proved too
//! ([`Joint::prove_chain`], the pin's `prove_chain`): boxes up the leg, each Krawczyk's test
//! with the distance from the root a range ([`Joint::prove_box`]), so the foot is on the
//! branch of the support's section that leaves the root along the face, the toe a leg gauge
//! finds. In a shaped end's zone, where the leg changes, the feet alone are proved, as in
//! the pin.
//!
//! The pin runs the proof on each support's NURBS form, placing the feet on it; here each
//! support is enclosed natively over its own parameters ([`Surface::jet1_over`]), and the
//! feet's parameters are the stations' own, unwrapped across a periodic seam. So the chain
//! reads the side's sense as the support's own, where the pin checks its form's normal
//! against the support's.

use scx_algo::krawczyk::{Invert, ProvedRoot, krawczyk_by_component, krawczyk_region};
use scx_brep::op::Cx;
use scx_num::budget::Budget;
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_surface::patch::{Jet, Jet1};
use std::sync::Arc;

use super::{
    Joint, Miss, Newton, RimEdge, Support, dropped, newton, normal_at, on_rim, partials, rim_foot,
};

mod series;
mod strip;

use crate::error::{BeadError, BeadRefusal, BeadUnsupported};
use crate::run::Ramp;
pub(super) use series::{FEET_SERIES_ORDER, FootSeries, JointDerivs, ivl_norm};
pub(super) use strip::{Ray, Rims, Strip, StripCover, strip_margin};

/// The times a piece not proved is halved before the side is not certified: five take a piece
/// of [`PIECE_OF_LEG`] to a 128th of the leg, the finest piece proved when pieces started at an
/// eighth of the leg, halved four times (the pin's `PROOF_HALVINGS`, #33999).
pub(super) const PROOF_HALVINGS: usize = 5;
/// The longest piece, as a share of the smaller leg: over a piece the toe moves along the
/// joint as the root does, and the box encloses the two apart. A piece not proved is halved
/// ([`PROOF_HALVINGS`]), so a longer first piece proves no less, only in fewer boxes where the
/// toe runs along the joint as smoothly as the root (the pin's `PIECE_OF_LEG`, a quarter since
/// #33999: a bead round a 30 mm rod proved its feet in 512 chains from an eighth and in 264
/// from a quarter; half a leg stopped converging near a face's end).
const PIECE_OF_LEG: f64 = 0.25;
/// The mark in a side's work list ([`SideWork`]) of a whole stretch between two stations
/// tried as one piece ([`Joint::long_piece`]); not proved, it is cut into pieces of
/// [`PIECE_OF_LEG`] ([`Joint::cut_stretch`]), never halved (the pin's `LONG_PIECE`, #35311).
const LONG_PIECE: usize = usize::MAX;
/// The most pieces between two of a side's stations.
const MAX_PIECES: f64 = 1024.0;
/// The times a piece of the rise not decided is halved.
const RISE_HALVINGS: usize = 10;
/// The share of the weld's legs down to which a shaped end's zone is proved (the pin's
/// `PROOF_LEG_SHARE`, 0.25): nearer the tip the feet close on the root.
const PROOF_LEG_SHARE: f64 = 0.25;

/// The first of [`Joint::prove_chain`]'s steps up the leg ends at this share of it: one
/// eighth of the leg (the pin's `CHAIN_FIRST`).
const CHAIN_FIRST: f64 = 0.125;

/// Each of [`Joint::prove_chain`]'s further steps ends this many times as far from the root
/// as it starts: a step of a quarter of its distance, over which the box's centred form
/// spreads its rate in `ρ` by that share (the pin's `CHAIN_GROWTH`).
const CHAIN_GROWTH: f64 = 1.25;

/// The most times [`Joint::prove_chain`] halves one of its steps up the leg where its test
/// fails (the first step toward the root, or a box of the climb, each its own count; the
/// pin's `CHAIN_HALVINGS`, #29531). A box spans the section's turn over its step, which no
/// halving along the joint shrinks: a leg near a rod's radius fails over a whole step there.
const CHAIN_HALVINGS: usize = 4;

/// How far from the root [`Joint::prove_chain`] starts, in bounds on the gap between the
/// support's point on the root's path and the root: there the gap moves the branch's
/// direction by at most one part in this many (the pin's `ROOT_GAP`).
const ROOT_GAP: f64 = 64.0;

/// The most Krawczyk steps one of [`Joint::prove_chain`]'s boxes gets, widening one unknown
/// at a time (the pin's `CHAIN_KRAWCZYK_STEPS`).
const CHAIN_KRAWCZYK_STEPS: usize = 16;

/// The legs along a segment (the pin's `LegLaw`): the weld's at every parameter, or in a
/// shaped end's zone (`ramp`) the weld's times the zone's share there ([`Ramp::share`]).
/// What the feet's proof takes ([`Joint::prove_law`]), so a zone is proved by the same proof
/// as the rest of a span.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct LegLaw {
    pub(super) legs: [f64; 2],
    pub(super) ramp: Option<Ramp>,
}

impl LegLaw {
    /// The same legs at every parameter.
    pub(super) const fn whole(legs: [f64; 2]) -> Self {
        Self { legs, ramp: None }
    }

    /// The legs at `t`.
    pub(super) fn at(&self, t: f64) -> [f64; 2] {
        match self.ramp {
            Some(r) => {
                let share = r.share(t);
                self.legs.map(|z| z * share)
            }
            None => self.legs,
        }
    }

    /// Side `i`'s leg at `t` (0 for no side).
    pub(super) fn leg(&self, i: usize, t: f64) -> f64 {
        self.at(t).get(i).copied().unwrap_or(0.0)
    }

    /// The part of the segment `a..b` the feet are proved over: all of it, or of a shaped
    /// end's zone the part from its whole section to where the legs have fallen to
    /// [`PROOF_LEG_SHARE`] of the weld's.
    pub(super) fn proved(&self, a: f64, b: f64) -> [f64; 2] {
        let Some(r) = self.ramp else {
            return [a, b];
        };
        let edge = r.at_share(PROOF_LEG_SHARE);
        [r.full.min(edge), r.full.max(edge)]
    }
}

/// No error: the enclosures here answer `None`, never fail.
type Never = core::convert::Infallible;

/// The path a foot's piece is proved about ([`Joint::prove_piece`]): `x(t) = mid + slope
/// (t − t̃) + δ` on the support's parameters, `t̃` the piece's middle, `held` the box of `δ`
/// the test proved the foot in and `region` the box it ran on, in which that foot is the
/// only one, for every `t` of the piece.
#[derive(Debug, Clone, Copy)]
pub(super) struct PiecePath {
    pub(super) mid: [f64; 2],
    pub(super) slope: [f64; 2],
    pub(super) held: [Ivl; 2],
    pub(super) region: [Ivl; 2],
}

/// A piece `from..to` of the joint one side's foot is proved over, and its path.
#[derive(Debug, Clone, Copy)]
pub(super) struct SidePiece {
    pub(super) from: f64,
    pub(super) to: f64,
    pub(super) path: PiecePath,
}

/// What [`Joint::prove_law`] proved: each side's pieces in order along the joint, the
/// halvings they took, the chains from the root proved ([`Joint::prove_chain`]: one per
/// piece, none in a shaped end's zone) and the stations they started from with the halved
/// pieces' middles.
#[derive(Debug, Clone, Default)]
pub(super) struct SegmentProof {
    /// The part of the segment proved ([`LegLaw::proved`]): all of it but in a shaped end's
    /// zone, whose stations nearer the tip are searched.
    pub(super) within: [f64; 2],
    pub(super) sides: [Vec<SidePiece>; 2],
    pub(super) halvings: usize,
    pub(super) chains: usize,
    pub(super) stations: usize,
}

/// One side's foot alone at `t` ([`Joint::side_toe`]).
#[derive(Debug, Clone, Copy)]
pub(super) struct Toe {
    pub(super) t: f64,
    root: Point3,
    tangent: Vec3,
    pub(super) foot: Point3,
    pub(super) uv: Point2,
    root_uv: Point2,
}

/// Why one side's feet are not proved over a segment.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum SideMiss {
    /// One of the side's own stations is not made: where and why.
    Foot { t: f64, miss: Miss },
    /// A piece stays unproved after its halvings; `graze` the end of it where the foot's
    /// equations are near singular (the leg's circle grazes the face's section: its two
    /// toes meet), where one is.
    Unproved {
        halvings: usize,
        stations: usize,
        graze: Option<f64>,
    },
}

/// One side's pieces still to prove, the last the first along the joint, each with its two
/// ends' toes and the times it was halved; and the stations the side started from.
type SideWork = (Vec<WorkPiece>, usize);
/// A piece of a side's work: its ends and the times it was halved ([`LONG_PIECE`]: a whole
/// stretch tried as one).
type WorkPiece = (Toe, Toe, usize);

/// One side's proved pieces in order along the joint, the halvings they took and the
/// stations they started from with the halved pieces' middles.
type SideProved = (Vec<SidePiece>, usize, usize);

/// The box `u × v` as an extent, `None` where it is not finite.
fn extent(u: Ivl, v: Ivl) -> Option<Extent2d> {
    if !(u.is_finite() && v.is_finite()) {
        return None;
    }
    Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)
}

/// The exact NURBS form a support's proof encloses it through, where it has one there (the
/// pin's `ProofSupport::of`, which reads every support's NURBS form): a sphere's or a
/// torus's over its whole domain ([`Surface::to_nurbs`]). Their own enclosures
/// ([`Surface::jet1_over`]) are the rational arcs' formulas in intervals, several times
/// wider over the proof's small boxes than the form's piece about its middle; the other
/// kinds keep their own. A plane's are exact. A cylinder's or a cone's are tighter than
/// the form's (its `v` partial exact, its `u` partial narrower), so the pin's form route
/// for them would only widen the proof's boxes
/// (`a_cylinders_and_a_cones_own_enclosures_are_no_wider_than_their_form`).
pub(super) fn nurbs_form(surface: &Surface) -> Option<Arc<NurbsSurface<3>>> {
    if !matches!(surface, Surface::Sphere(_) | Surface::Torus(_)) {
        return None;
    }
    let range = |d: &ParamDomain| match d {
        ParamDomain::Periodic { period, base, .. } => Some((*base, base + period)),
        ParamDomain::Bounded(e) => Some((e.min(), e.max())),
        _ => None,
    };
    let domain = surface.domain();
    let ((u0, u1), (v0, v1)) = (range(&domain.u)?, range(&domain.v)?);
    let over = Extent2d::from_bounds(u0, v0, u1, v1)?;
    surface.to_nurbs(&over).ok().map(Arc::new)
}

/// One direction of a box `t` on a form's pieces (the pin's `ProofSupport::partials`): in a
/// periodic direction (`period`) a box past the knots' range moved by whole periods into
/// it, and cut at the seam where it runs across; then cut at the knot lines inside the
/// range, each part with its piece's span; a part past the range on the end piece,
/// continued. `None` where the box spans a period or is not finite.
fn form_parts(kv: &KnotVector, t: Ivl, period: Option<f64>) -> Option<Vec<(Ivl, usize)>> {
    if !(t.lo.is_finite() && t.hi.is_finite() && t.lo <= t.hi) {
        return None;
    }
    let d = kv.domain();
    let (first, last) = (d.min(), d.max());
    let mut ranges = vec![(t.lo, t.hi)];
    if let Some(p) = period.filter(|p| *p > 0.0)
        && (t.lo < first || t.hi > last)
    {
        if t.hi - t.lo >= p {
            return None;
        }
        let shift = -p * ((t.lo - first) / p).floor();
        let (a, b) = (t.lo + shift, t.hi + shift);
        ranges = if b <= last {
            vec![(a, b)]
        } else {
            vec![(a, last), (first, b - p)]
        };
    }
    let span = |x: f64| {
        let side = if x >= last {
            Approach::Below
        } else {
            Approach::Above
        };
        kv.span(x, side).ok()
    };
    let mut out = Vec::new();
    for (a, b) in ranges {
        if a < first {
            out.push((Ivl::new(a, b.min(first)), span(first)?));
        }
        let (ca, cb) = (a.max(first), b.min(last));
        if ca <= cb {
            let mut lo = ca;
            for &k in kv.knots().iter().filter(|&&k| k > ca && k < cb) {
                if k > lo {
                    out.push((Ivl::new(lo, k), span(0.5 * (lo + k))?));
                    lo = k;
                }
            }
            out.push((Ivl::new(lo, cb), span(0.5 * (lo + cb))?));
        }
        if b > last {
            out.push((Ivl::new(a.max(last), b), span(last)?));
        }
    }
    Some(out)
}

/// The partials to order `N` of the form `n` over `u × v` ([`form_parts`] in each
/// direction, the periods `domain`'s), each part on its own piece
/// ([`NurbsSurface::partials_over_piece`]: the homogeneous Taylor polynomial at the part's
/// middle, then the quotient in intervals), and the hull.
fn form_jet<const N: usize>(
    n: &NurbsSurface<3>,
    domain: &scx_num::domain::UvDomain,
    u: Ivl,
    v: Ivl,
) -> Option<SurfaceJet<[Ivl; 3], N>> {
    let us = form_parts(n.knot_vector(ParamAxis::U), u, period(&domain.u))?;
    let vs = form_parts(n.knot_vector(ParamAxis::V), v, period(&domain.v))?;
    let mut out: Option<SurfaceJet<[Ivl; 3], N>> = None;
    for &(ur, ku) in &us {
        for &(vr, kv) in &vs {
            let p = n
                .partials_over_piece::<N>([ku, kv], [ur, vr], About::Origin)
                .ok()?;
            out = Some(match out {
                None => p,
                Some(h) => SurfaceJet::from_fn(|i, j| match (h.get(i, j), p.get(i, j)) {
                    (Some([a0, a1, a2]), Some([b0, b1, b2])) => {
                        [a0.hull(b0), a1.hull(b1), a2.hull(b2)]
                    }
                    _ => [Ivl::new(f64::NEG_INFINITY, f64::INFINITY); 3],
                }),
            });
        }
    }
    out
}

/// The partial `(i, j)` of a form's jet as a vector.
fn form_at<const N: usize>(j: &SurfaceJet<[Ivl; 3], N>, i: usize, k: usize) -> Option<Vec3<Ivl>> {
    j.get(i, k).map(|[x, y, z]| Vec3::new(x, y, z))
}

/// The point and first partials of support `sup` over `u × v`: through its NURBS form
/// where it has one ([`nurbs_form`]), else its surface's own ([`Surface::jet1_over`]).
pub(super) fn jet1(sup: &Support<'_>, u: Ivl, v: Ivl) -> Option<Jet1> {
    match &sup.form {
        Some(n) => {
            let j = form_jet::<1>(n, &sup.domain, u, v)?;
            Some(Jet1 {
                p: form_at(&j, 0, 0)?,
                su: form_at(&j, 1, 0)?,
                sv: form_at(&j, 0, 1)?,
            })
        }
        None => sup.surface.jet1_over(extent(u, v)?),
    }
}

/// The point and partials to order 2 of support `sup` over `u × v`, as [`jet1`].
pub(super) fn jet2(sup: &Support<'_>, u: Ivl, v: Ivl) -> Option<Jet> {
    match &sup.form {
        Some(n) => {
            let j = form_jet::<2>(n, &sup.domain, u, v)?;
            Some(Jet {
                p: form_at(&j, 0, 0)?,
                su: form_at(&j, 1, 0)?,
                sv: form_at(&j, 0, 1)?,
                suu: form_at(&j, 2, 0)?,
                suv: form_at(&j, 1, 1)?,
                svv: form_at(&j, 0, 2)?,
            })
        }
        None => sup.surface.jet_over(extent(u, v)?),
    }
}

/// The point of support `sup` over `u × v`, as [`jet1`].
fn point_of(sup: &Support<'_>, u: Ivl, v: Ivl) -> Option<Vec3<Ivl>> {
    match &sup.form {
        Some(n) => form_at(&form_jet::<0>(n, &sup.domain, u, v)?, 0, 0),
        None => point_over(sup.surface, u, v),
    }
}

/// The point of `surface` over `u × v`.
pub(super) fn point_over(surface: &Surface, u: Ivl, v: Ivl) -> Option<Vec3<Ivl>> {
    let b = surface.box_over(extent(u, v)?)?;
    let (lo, hi) = (b.min(), b.max());
    Some(Vec3::new(
        Ivl::new(lo.x, hi.x),
        Ivl::new(lo.y, hi.y),
        Ivl::new(lo.z, hi.z),
    ))
}

/// The middle of each component of an enclosure.
fn middle(v: Vec3<Ivl>) -> Vec3<Ivl> {
    v.map(|c| Ivl::from(c.mid()))
}

/// The distance of `p` from an enclosure: 0 inside it.
fn ivl_gap(v: Vec3<Ivl>, p: Point3) -> f64 {
    [(v.x, p.x), (v.y, p.y), (v.z, p.z)]
        .iter()
        .map(|(c, x)| (c.lo - x).max(x - c.hi).max(0.0))
        .map(|d| d * d)
        .sum::<f64>()
        .sqrt()
}

/// The period of a periodic direction.
fn period(d: &ParamDomain) -> Option<f64> {
    match d {
        ParamDomain::Periodic { period, .. } => Some(*period),
        _ => None,
    }
}

/// `x` moved by whole periods `p` nearest `near`.
fn unwrap(x: f64, near: f64, p: Option<f64>) -> f64 {
    match p {
        Some(p) if p > 0.0 => x + p * ((near - x) / p).round(),
        _ => x,
    }
}

/// Krawczyk's test about `δ = 0` for the equations `value` and their Jacobian by columns
/// `jacobian`, preconditioned by the Jacobian's middle at 0 inverted: the box holding the
/// root and the box the test ran on, in which it is the only one.
fn krawczyk_zero(
    value: impl Fn([Ivl; 2]) -> Option<[Ivl; 2]>,
    jacobian: impl Fn([Ivl; 2]) -> Option<[[Ivl; 2]; 2]>,
) -> Option<ProvedRoot<2>> {
    let j = jacobian([Ivl::from(0.0); 2])?;
    let c = j.map(|col| col.map(Ivl::mid)).inverse_of_columns()?;
    let proved =
        krawczyk_region::<Never, _, _, 2>([0.0; 2], c, |d| Ok(value(d)), |d| Ok(jacobian(d)));
    let Ok(p) = proved;
    p
}

/// Krawczyk's test about `mid` for the chain's boxes ([`Joint::prove_chain`], the pin's
/// `krawczyk_about`): preconditioned by the Jacobian's middle at `mid` inverted, widening
/// only the unknowns whose `K` is not inside, for at most [`CHAIN_KRAWCZYK_STEPS`] steps
/// ([`krawczyk_by_component`]).
fn krawczyk_chain(
    mid: [f64; 2],
    value: impl Fn([Ivl; 2]) -> Option<[Ivl; 2]>,
    jacobian: impl Fn([Ivl; 2]) -> Option<[[Ivl; 2]; 2]>,
) -> Option<ProvedRoot<2>> {
    let j = jacobian(mid.map(Ivl::from))?;
    let c = j.map(|col| col.map(Ivl::mid)).inverse_of_columns()?;
    let proved = krawczyk_by_component::<Never, _, _, 2>(
        mid,
        c,
        |d| Ok(value(d)),
        |d| Ok(jacobian(d)),
        CHAIN_KRAWCZYK_STEPS,
    );
    let Ok(p) = proved;
    p
}

/// The support over one of [`Joint::prove_box`]'s boxes, centred at the piece's middle `t̃`
/// and the step's `rm`.
struct Swept {
    /// The swept box of the parameters.
    at: [Ivl; 2],
    /// `w = S − e` over the box, the piece and the step.
    w: Vec3<Ivl>,
    /// `w`'s rate along the joint.
    rate: Vec3<Ivl>,
    /// `w`'s rate out along the leg.
    outward: Vec3<Ivl>,
    /// `S`'s first partials over the swept box.
    su: Vec3<Ivl>,
    sv: Vec3<Ivl>,
    /// `w` at `(t̃, rm)`.
    wm: Vec3<Ivl>,
}

impl Swept {
    /// Over the points `mid + along (t − t̃) + out (ρ − rm) + delta` of `sup`'s parameters, `t`
    /// over `edge`'s piece and `ρ` over `r`; `None` where the support is not enclosed there.
    #[allow(clippy::too_many_arguments)]
    fn over(
        sup: &Support<'_>,
        edge: &EdgeOver,
        r: [f64; 2],
        rm: f64,
        mid: [f64; 2],
        along: [f64; 2],
        out: [f64; 2],
        delta: [Ivl; 2],
    ) -> Option<Self> {
        let [r0, r1] = r;
        let EdgeOver { dt, em, d, .. } = *edge;
        let dr = Ivl::new(r0, r1) - Ivl::from(rm);
        let [m0, m1] = mid.map(Ivl::from);
        let [s0, s1] = along.map(Ivl::from);
        let [q0, q1] = out.map(Ivl::from);
        let [d0, d1] = delta;
        let here = point_of(sup, m0 + d0, m1 + d1)?;
        let at = [m0 + d0 + s0 * dt + q0 * dr, m1 + d1 + s1 * dt + q1 * dr];
        let [u, v] = at;
        let p = jet1(sup, u, v)?;
        let rate = p.su * s0 + p.sv * s1 - d;
        let outward = p.su * q0 + p.sv * q1;
        let wm = here - em;
        Some(Self {
            at,
            w: wm + rate * dt + outward * dr,
            rate,
            outward,
            su: p.su,
            sv: p.sv,
            wm,
        })
    }
}

/// A point of [`Joint::prove_chain`]'s branch at the piece's middle where two of its boxes
/// meet.
#[derive(Clone, Copy)]
struct ChainNode {
    /// Its distance from the root.
    rho: f64,
    /// The parameters the box up to it is anchored at.
    mid: [f64; 2],
    /// Its parameters, proved to rounding.
    held: [Ivl; 2],
    /// How often the box up to it was halved.
    halved: usize,
}

/// The joint's edge over a piece `lo..hi` about its middle `t̃`, as the chain's boxes read
/// it: `t − t̃` over the piece, `e(t̃)` and `e′(t̃)`, `e`, `e′` and `e″` over the piece.
#[derive(Clone, Copy)]
struct EdgeOver {
    dt: Ivl,
    /// `e` over the piece.
    e: Vec3<Ivl>,
    em: Vec3<Ivl>,
    dm: Vec3<Ivl>,
    d: Vec3<Ivl>,
    dd: Vec3<Ivl>,
}

impl Joint<'_> {
    /// The edge's enclosures over `lo..hi` about `tm` ([`EdgeOver`]).
    fn edge_over(&self, lo: f64, hi: f64, tm: f64) -> EdgeOver {
        let at_mid = self.curve.enclose_derivs_over::<1>(Ivl::from(tm));
        let over = self.curve.enclose_derivs_over::<2>(Ivl::new(lo, hi));
        let [dm] = at_mid.d;
        let [d, dd] = over.d;
        EdgeOver {
            dt: Ivl::new(lo, hi) - Ivl::from(tm),
            e: over.point.to_vec(),
            em: at_mid.point.to_vec(),
            dm,
            d,
            dd,
        }
    }

    /// The parameters the proofs over `a..b` start from: its ends and the joint's breaks
    /// inside it, each stretch split evenly so there are at least four, the first stations
    /// [`Joint::segment`] makes its net through.
    pub(super) fn proof_stations(&self, a: f64, b: f64) -> Vec<f64> {
        let breaks = self.segment_breaks(a, b);
        let spans = breaks.len().saturating_sub(1).max(1);
        super::spread(&breaks, 3_usize.div_ceil(spans).max(1))
    }

    /// Proves the feet under the leg law `law` over the segment `a..b` (the pin's
    /// `prove_law`; the joint's whole legs: its `prove_segment`): each side on its own over
    /// the part [`LegLaw::proved`] gives, then the corner's rise over all of `a..b`. The
    /// definition's, not the net's: it reads the joint, the law and the segment only.
    ///
    /// # Errors
    ///
    /// The refusal of a side's station that is not made; for a piece unproved after its
    /// halvings, no toe where the foot's equations are near singular at one of its ends,
    /// else [`BeadUnsupported::NotCertified`]; [`BeadRefusal::NotInsideCorner`] where the
    /// rise is proved of two signs, [`BeadUnsupported::NotCertified`] where its sign is not
    /// decided; budget and stop.
    pub(super) fn prove_law(
        &self,
        law: LegLaw,
        a: f64,
        b: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<SegmentProof, BeadError> {
        let within = law.proved(a, b);
        let [lo, hi] = within;
        // both sides' stations first, then their pieces: a station not made is refused
        // before a piece not proved
        let mut works = Vec::with_capacity(2);
        for i in 0..2 {
            match self.side_pieces(i, law, lo, hi, budget, cx)? {
                Ok(work) => works.push(work),
                Err(miss) => return Err(self.side_refusal(i, miss, law, budget, cx)?),
            }
        }
        let mut proof = SegmentProof {
            within,
            ..SegmentProof::default()
        };
        for (i, work) in works.into_iter().enumerate() {
            match self.prove_work(i, law, work, budget, cx)? {
                Ok((pieces, halvings, stations)) => {
                    proof.halvings += halvings;
                    // (a zone's pieces are proved without their chains)
                    if law.ramp.is_none() {
                        proof.chains += pieces.len();
                    }
                    proof.stations += stations;
                    if let Some(side) = proof.sides.get_mut(i) {
                        *side = pieces;
                    }
                }
                Err(miss) => return Err(self.side_refusal(i, miss, law, budget, cx)?),
            }
        }
        self.prove_rise(a, b, budget, cx)?;
        Ok(proof)
    }

    /// The refusal of a corner that is not inside: named by the joint's edge, or by its two
    /// faces for a joint between faces.
    fn not_inside_corner(&self) -> BeadRefusal {
        match self.edge {
            Some(edge) => BeadRefusal::NotInsideCorner { edge },
            None => BeadRefusal::FacesNotInsideCorner {
                faces: self.supports.each_ref().map(|s| s.face),
            },
        }
    }

    /// The refusal of side `i`'s feet not proved under the leg law `law` for `miss` (the
    /// pin's `side_refusal`, its misses refused under the law, `law_refusal`).
    fn side_refusal(
        &self,
        i: usize,
        miss: SideMiss,
        law: LegLaw,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<BeadError, BeadError> {
        match miss {
            SideMiss::Foot { t, miss } => self.refusal(t, i, law, miss, budget, cx),
            SideMiss::Unproved { graze: Some(t), .. } => {
                self.refusal(t, i, law, Miss::NoToe, budget, cx)
            }
            SideMiss::Unproved {
                halvings,
                stations,
                graze: None,
            } => Ok(BeadError::Unsupported(BeadUnsupported::NotCertified {
                halvings,
                stations,
            })),
        }
    }

    /// Side `i`'s foot alone at `t` at the leg `z`, from `near`'s.
    pub(super) fn side_toe(
        &self,
        i: usize,
        t: f64,
        z: f64,
        near: Option<&Toe>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<Toe, Miss>, BeadError> {
        budget.charge(1)?;
        let Some((root, tangent)) = self.root_at(t) else {
            return Ok(Err(Miss::Stage));
        };
        let near = near.map(|n| (n.root_uv, n.uv));
        Ok(self
            .foot(i, root, tangent, z, near, budget, cx)?
            .map(|(foot, uv, root_uv)| Toe {
                t,
                root,
                tangent,
                foot,
                uv,
                root_uv,
            }))
    }

    /// Side `i`'s toes at the segment's [`Joint::proof_stations`], each from the one before,
    /// and its pieces between them ([`Joint::side_work`]); or the toe not made.
    pub(super) fn side_pieces(
        &self,
        i: usize,
        law: LegLaw,
        a: f64,
        b: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<SideWork, SideMiss>, BeadError> {
        let mut solved: Vec<Toe> = Vec::new();
        for t in self.proof_stations(a, b) {
            match self.side_toe(i, t, law.leg(i, t), solved.last(), budget, cx)? {
                Ok(s) => solved.push(s),
                Err(miss) => return Ok(Err(SideMiss::Foot { t, miss })),
            }
        }
        self.side_work(i, law, &solved, budget, cx)
    }

    /// Both sides' pieces over `a..b` on one partition of the joint, for the consumers that
    /// read the two feet of a piece together (the sagitta's bound, the toes' going on): each
    /// side's [`Joint::side_pieces`] with a whole stretch tried as one ([`LONG_PIECE`], one
    /// side's alone: a plane) cut as [`Joint::cut_stretch`] cuts it, which is the same on both
    /// sides (the smaller leg of both and the roots' distance). The pieces paired end to end,
    /// or `None` where a toe is not made or the two partitions' parameters differ (the pin's
    /// `part_bound_over` cuts both feet together; t2 1221zzPO).
    pub(super) fn paired_pieces(
        &self,
        law: LegLaw,
        a: f64,
        b: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Vec<[[Toe; 2]; 2]>>, BeadError> {
        let mut sides: [Vec<WorkPiece>; 2] = [Vec::new(), Vec::new()];
        for (i, cut) in sides.iter_mut().enumerate() {
            let Ok((work, _)) = self.side_pieces(i, law, a, b, budget, cx)? else {
                return Ok(None);
            };
            // side_work's list runs last to first
            for (from, to, depth) in work.into_iter().rev() {
                if depth != LONG_PIECE {
                    cut.push((from, to, depth));
                    continue;
                }
                let Ok(pieces) = self.cut_stretch(i, law, from, to, budget, cx)? else {
                    return Ok(None);
                };
                cut.extend(pieces);
            }
        }
        let [one, two] = sides;
        if one.len() != two.len() {
            return Ok(None);
        }
        let mut paired = Vec::with_capacity(one.len());
        // last to first, as the consumers pop them
        for (&(a1, b1, _), &(a2, b2, _)) in one.iter().zip(&two).rev() {
            if a1.t != a2.t || b1.t != b2.t {
                return Ok(None);
            }
            paired.push([[a1, a2], [b1, b2]]);
        }
        Ok(Some(paired))
    }

    /// Side `i`'s pieces between its toes `solved`: each stretch cut into pieces no longer
    /// than [`PIECE_OF_LEG`] of the smaller leg under `law` at either end, their ends side
    /// `i`'s own toes, each at its leg under `law`.
    pub(super) fn side_work(
        &self,
        i: usize,
        law: LegLaw,
        solved: &[Toe],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<SideWork, SideMiss>, BeadError> {
        let mut work: Vec<WorkPiece> = Vec::new();
        for pair in solved.windows(2) {
            let &[a, b] = pair else { continue };
            if self.long_piece(i, law, &a, &b) {
                work.push((a, b, LONG_PIECE));
                continue;
            }
            match self.cut_stretch(i, law, a, b, budget, cx)? {
                Ok(pieces) => work.extend(pieces),
                Err(miss) => return Ok(Err(miss)),
            }
        }
        work.reverse();
        Ok(Ok((work, solved.len())))
    }

    /// Whether the stretch from `a` to `b` (side `i`'s stations) is first tried as one piece
    /// ([`LONG_PIECE`]): the joint straight between them (both tangents along the chord),
    /// support `i` a plane and the weld's legs (no shaped end's zone). There the foot runs
    /// parallel to the root, the centred form's rate nearly vanishes, and the piece's length
    /// does not spread the Jacobian. A guess only: a piece not proved is cut as
    /// [`Joint::cut_stretch`] cuts it, so what is proved does not rest on it (the pin's
    /// `FootBlend::long_piece`, #35311; its `1e-9` is the pin's).
    fn long_piece(&self, i: usize, law: LegLaw, a: &Toe, b: &Toe) -> bool {
        let plane = self
            .supports
            .get(i)
            .is_some_and(|side| matches!(side.surface, Surface::Plane(_)));
        let chord = b.root - a.root;
        let length = chord.length();
        let along = |tangent: Vec3| (tangent.dot(chord).abs() - length).abs() <= 1e-9 * length;
        plane && law.ramp.is_none() && length > 0.0 && along(a.tangent) && along(b.tangent)
    }

    /// The stretch from `a` to `b` (side `i`'s stations) cut into pieces no longer than a
    /// share of the smaller leg ([`PIECE_OF_LEG`], [`Joint::side_work`]), each not yet halved;
    /// or the station of its own that is not made (the pin's `FootBlend::cut_stretch`).
    fn cut_stretch(
        &self,
        i: usize,
        law: LegLaw,
        a: Toe,
        b: Toe,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<Vec<WorkPiece>, SideMiss>, BeadError> {
        // the smaller leg at a parameter: the weld's, or in a zone the law's there
        let least = |t: f64| law.at(t).iter().fold(f64::INFINITY, |m, leg| m.min(*leg));
        let reach = least(a.t).min(least(b.t)) * PIECE_OF_LEG;
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let count = (a.root.distance(b.root) / reach)
            .ceil()
            .clamp(1.0, MAX_PIECES) as usize;
        let mut pieces = Vec::with_capacity(count);
        let mut from = a;
        for j in 1..=count {
            let to = if j == count {
                b
            } else {
                let t = a.t + (b.t - a.t) * j as f64 / count as f64;
                match self.side_toe(i, t, law.leg(i, t), Some(&from), budget, cx)? {
                    Ok(s) => s,
                    Err(miss) => return Ok(Err(SideMiss::Foot { t, miss })),
                }
            };
            pieces.push((from, to, 0));
            from = to;
        }
        Ok(Ok(pieces))
    }

    /// Proves side `i`'s feet over its pieces `work` ([`Joint::prove_piece`]) under `law`,
    /// each piece's leg enclosed between its ends' (the law is monotone over a zone), and
    /// where the leg holds over the piece the chain from the root to its foot
    /// ([`Joint::prove_chain`]), halving a piece not proved at most [`PROOF_HALVINGS`]
    /// times: its pieces, the halvings and the stations, or the miss.
    pub(super) fn prove_work(
        &self,
        i: usize,
        law: LegLaw,
        work: SideWork,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<SideProved, SideMiss>, BeadError> {
        let (mut work, mut stations) = work;
        let mut pieces = Vec::with_capacity(work.len());
        let mut halvings = 0;
        while let Some((a, b, depth)) = work.pop() {
            cx.stop.check()?;
            budget.charge(1)?;
            let (za, zb) = (law.leg(i, a.t), law.leg(i, b.t));
            let z = Ivl::new(za.min(zb), za.max(zb));
            let mut proved = self.prove_piece(i, &a, &b, z);
            // the chain where the leg holds over the piece; in a shaped end's zone, where it
            // changes, the feet alone are proved
            if let Some(path) = proved.filter(|_| za == zb)
                && self
                    .prove_chain(i, &a, &b, za, &path, None, budget, cx)?
                    .is_none()
            {
                proved = None;
            }
            if let Some(path) = proved {
                pieces.push(SidePiece {
                    from: a.t.min(b.t),
                    to: a.t.max(b.t),
                    path,
                });
                continue;
            }
            // a long piece not proved: its stretch cut as it would have been, each piece
            // proved and halved as before
            if depth == LONG_PIECE {
                match self.cut_stretch(i, law, a, b, budget, cx)? {
                    Ok(pieces) => work.extend(pieces.into_iter().rev()),
                    Err(miss) => return Ok(Err(miss)),
                }
                continue;
            }
            if depth >= PROOF_HALVINGS {
                return Ok(Err(SideMiss::Unproved {
                    halvings,
                    stations,
                    graze: self.graze(i, &a, &b),
                }));
            }
            let m = 0.5 * (a.t + b.t);
            let mid = match self.side_toe(i, m, law.leg(i, m), Some(&a), budget, cx)? {
                Ok(s) => s,
                Err(miss) => return Ok(Err(SideMiss::Foot { t: m, miss })),
            };
            halvings += 1;
            stations += 1;
            work.push((mid, b, depth + 1));
            work.push((a, mid, depth + 1));
        }
        Ok(Ok((pieces, halvings, stations)))
    }

    /// The end of the piece `a..b` at which side `i`'s foot equations are near singular,
    /// where one is: the leg's circle grazes the face's section there.
    fn graze(&self, i: usize, a: &Toe, b: &Toe) -> Option<f64> {
        let sup = self.supports.get(i)?;
        [a, b].into_iter().find_map(|s| {
            let (_, du, dv) = partials(sup.surface, s.uv)?;
            let w = s.foot - s.root;
            let (a11, a12) = (du.dot(s.tangent), dv.dot(s.tangent));
            let (a21, a22) = (2.0 * w.dot(du), 2.0 * w.dot(dv));
            let det = a11 * a22 - a12 * a21;
            let scale = fmath::hypot(a11, a21) * fmath::hypot(a12, a22);
            (det.abs() <= 1e-6 * scale).then_some(s.t)
        })
    }

    /// Krawczyk's test for side `i`'s foot over the piece from `a` to `b` at every leg of `z`,
    /// about the straight path between the ends' feet on the support's parameters plus a
    /// correction `δ`; `w(t) = S(x(t)) − e(t)` in its centred form `w(t̃) + w′ (t − t̃)`, `w′
    /// = S_u s_u + S_v s_v − e′` (the root and the toe move together, and the centred form
    /// keeps them together). The equations `G₁ = w·e′`, `G₂ = |w|² − z²` in their centred
    /// form along the path. The path, or `None` where the test does not pass or its box does
    /// not hold the ends' feet (`δ = 0`).
    pub(super) fn prove_piece(&self, i: usize, a: &Toe, b: &Toe, z: Ivl) -> Option<PiecePath> {
        let sup = self.supports.get(i)?;
        let ua = a.uv;
        let pu = period(&sup.domain.u);
        let pv = period(&sup.domain.v);
        let ub = Point2::new(unwrap(b.uv.x, ua.x, pu), unwrap(b.uv.y, ua.y, pv));
        let span = b.t - a.t;
        if span == 0.0 {
            return None;
        }
        let (lo, hi) = (a.t.min(b.t), a.t.max(b.t));
        let tm = 0.5 * (lo + hi);
        let dt = Ivl::new(lo, hi) - Ivl::from(tm);
        let mid = [0.5 * (ua.x + ub.x), 0.5 * (ua.y + ub.y)];
        let slope = [(ub.x - ua.x) / span, (ub.y - ua.y) / span];
        let at_mid = self.curve.enclose_derivs_over::<1>(Ivl::from(tm));
        let over = self.curve.enclose_derivs_over::<2>(Ivl::new(lo, hi));
        let (em, [dm]) = (at_mid.point.to_vec(), at_mid.d);
        let [d, dd] = over.d;
        let [s0, s1] = slope.map(Ivl::from);
        let [m0, m1] = mid.map(Ivl::from);
        // w over the δ box and the piece, centred at t̃; its rate w′ along the path; S's
        // first partials over the box x(T) + δ; and w at t̃
        let centred = |delta: [Ivl; 2]| {
            let [d0, d1] = delta;
            let here = point_of(sup, m0 + d0, m1 + d1)?;
            let p = jet1(sup, m0 + d0 + s0 * dt, m1 + d1 + s1 * dt)?;
            let rate = p.su * s0 + p.sv * s1 - d;
            let wm = here - em;
            let w = wm + rate * dt;
            Some((w, rate, p.su, p.sv, wm))
        };
        let zz = z * z;
        let two = Ivl::from(2.0);
        // G(t̃) + G′(T) (t − t̃), G′ the total rate along the path (w′·e′ + w·e″, 2 w·w′),
        // which nearly vanishes where the path follows the foot
        let value = |delta: [Ivl; 2]| {
            centred(delta).map(|(w, rate, _, _, wm)| {
                let g1 = wm.dot(dm) + (rate.dot(d) + w.dot(dd)) * dt;
                let g2 = wm.dot(wm) - zz + two * w.dot(rate) * dt;
                [g1, g2]
            })
        };
        let jacobian = |delta: [Ivl; 2]| {
            centred(delta).map(|(w, _, su, sv, _)| {
                [[su.dot(d), two * w.dot(su)], [sv.dot(d), two * w.dot(sv)]]
            })
        };
        // proved: one foot in the region for every t, and the region holds the path's ends
        // (the toes, δ = 0 there), so that foot is theirs. The pin asks the root's box to
        // hold δ = 0; on a sliver (a rate's piece) that box is rounding wide and the toes,
        // solved to rounding, can miss it, though the one foot near them is proved all the
        // same
        let ProvedRoot { root: held, region } = krawczyk_zero(value, jacobian)
            .filter(|p| p.region.iter().all(|x| x.lo <= 0.0 && x.hi >= 0.0))?;
        Some(PiecePath {
            mid,
            slope,
            held,
            region,
        })
    }

    /// The chain from the root to side `i`'s foot over the piece from `a` to `b`, the foot
    /// proved about `foot` ([`Joint::prove_piece`]) at the leg `z` (the pin's
    /// `prove_chain`): for every `t` of the piece, the points of the support's section in
    /// the station's plane at each distance `ρ` from the root, `ρ` from near the root to
    /// `z`, are one branch, one point at each `ρ`, that leaves the root along the face (on
    /// the side the support's `side` names) and ends in the foot. So the foot is the first
    /// point of that branch at the leg: the toe a leg gauge finds, not a point of the
    /// section that curves back, or of another sheet of it.
    ///
    /// The leg is climbed in steps from [`CHAIN_FIRST`] of it, each [`CHAIN_GROWTH`] times
    /// as far from the root as the one before, each a box ([`Joint::prove_box`]: Krawczyk's
    /// test with `t` over the piece and `ρ` over the step), the last about the foot's own
    /// path. A step whose test fails is halved in `ρ`, at most [`CHAIN_HALVINGS`] times, its
    /// middle a point proved as the steps' are (the first step toward the root, never to the
    /// start or below); a chain proved without one takes the same steps (#29531). Below the
    /// first step, where the equations' two rows meet at the root (`|S −
    /// e|² = ρ²` loses its rank), the points are taken as `x = r(t) + ρ y` about the root's
    /// path `r(t)` (the stations' roots on the support, joined), and the test runs on `y`
    /// with the equations divided by `ρ` and `ρ²` (`W = (S(x) − e)/ρ`: `W·e′ = 0`, `|W|² =
    /// 1`), from `ρ` = [`ROOT_GAP`] times the bound on the gap `S(r(t)) − e(t)`. There `W`
    /// leaves along the face: `W·b > 0`, `b` the side times `n × e′`. Where two boxes meet,
    /// the branch's point at the piece's middle `t̃` is proved to rounding (a box of no
    /// extent in `t` and `ρ`) and lies strictly inside the regions of both, each of which
    /// holds one root only; the toe's lies so in the last box's and in the foot's own. Each
    /// box's root is continuous in `t` and `ρ` (its Jacobian is regular over its region), so
    /// the boxes' roots are one branch over all of the piece.
    ///
    /// `Some(n)` where it is proved, `n` the support's normal `S_u × S_v` over the root's
    /// path; `None` where any of it is not proved. With `cover`, each box's points of the
    /// branch are enclosed and added to it (the support over the box's region of the
    /// parameters, at the box's `t` and `ρ`), with a ball of the first's reach about the
    /// joint's piece for the points nearer the root ([`StripCover`]).
    ///
    /// # Errors
    ///
    /// Budget and stop.
    #[allow(clippy::too_many_arguments, clippy::too_many_lines)]
    pub(super) fn prove_chain(
        &self,
        i: usize,
        a: &Toe,
        b: &Toe,
        z: f64,
        foot: &PiecePath,
        mut cover: Option<&mut StripCover>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Vec3<Ivl>>, BeadError> {
        let Some(sup) = self.supports.get(i) else {
            return Ok(None);
        };
        let span = b.t - a.t;
        if span == 0.0 || z <= 0.0 || !z.is_finite() {
            return Ok(None);
        }
        budget.charge(1)?;
        let (lo, hi) = (a.t.min(b.t), a.t.max(b.t));
        let tm = 0.5 * (lo + hi);
        // the edge over the piece and at t̃, once for all the boxes
        let edge = self.edge_over(lo, hi, tm);
        let at_tm = self.edge_over(tm, tm, tm);
        let EdgeOver {
            dt, em, dm, d, dd, ..
        } = edge;
        // the roots on the support, on the foot's side of a seam
        let (pu, pv) = (period(&sup.domain.u), period(&sup.domain.v));
        let near = |p: Point2, n: Point2| Point2::new(unwrap(p.x, n.x, pu), unwrap(p.y, n.y, pv));
        let [fm0, fm1] = foot.mid;
        let ra = near(a.root_uv, Point2::new(fm0, fm1));
        let rb = near(b.root_uv, ra);
        let mr = [0.5 * (ra.x + rb.x), 0.5 * (ra.y + rb.y)];
        let [mr0, mr1] = mr;
        let sr = [(rb.x - ra.x) / span, (rb.y - ra.y) / span];
        let [m0, m1] = mr.map(Ivl::from);
        let [s0, s1] = sr.map(Ivl::from);
        let path = [m0 + s0 * dt, m1 + s1 * dt];
        let [p0, p1] = path;
        let (Some(pm), Some(pr)) = (jet1(sup, m0, m1), jet2(sup, p0, p1)) else {
            return Ok(None);
        };
        // the gap S(r(t)) − e(t), to second order about t̃ (to first, the root's travel along
        // the joint would enter it at its full size)
        let two = Ivl::from(2.0);
        let g0 = pm.p - em;
        let g1 = pm.su * s0 + pm.sv * s1 - dm;
        let g2 = pr.suu * (s0 * s0) + pr.suv * (two * s0 * s1) + pr.svv * (s1 * s1) - dd;
        let h = Ivl::from(dt.mag());
        let dt2 = Ivl::new(0.0, (h * h).hi);
        let gap = g0 + g1 * dt + g2 * (Ivl::from(0.5) * dt2);
        // (finer where a cover asks, for a section read closely)
        let cuts = cover.as_deref().map_or(0, |c| c.halved);
        let growth = 1.0 + (CHAIN_GROWTH - 1.0) * (0..cuts).fold(1.0, |f, _| 0.5 * f);
        let mut steps: Vec<f64> = Vec::new();
        let mut up = z * CHAIN_FIRST;
        steps.push(up);
        while up < z {
            up = (up * growth).min(z);
            steps.push(up);
        }
        let Some(&first) = steps.first() else {
            return Ok(None);
        };
        let start = (ROOT_GAP * gap.norm().hi).max(f64::MIN_POSITIVE);
        if !start.is_finite() || start >= first {
            return Ok(None);
        }
        // the branch's point at (t̃, ρ) (the station's foot there), near `n`, and it proved at
        // its own (t̃, ρ), to rounding: where two boxes meet, this point in the regions of both
        // (each the only root there) makes their roots one
        let Some((root, tangent)) = self.root_at(tm) else {
            return Ok(None);
        };
        let point = |rho: f64, n: Point2, budget: &mut Budget| {
            let Ok((_, uv, _)) = self.foot(i, root, tangent, rho, None, budget, cx)? else {
                return Ok::<_, BeadError>(None);
            };
            let at = near(uv, n);
            let mid = [at.x, at.y];
            let proved = Self::prove_box(sup, &at_tm, [rho, rho], rho, mid, [0.0; 2], [0.0; 2]);
            Ok(proved.map(|p| {
                let [k0, k1] = p.root;
                (mid, [Ivl::from(at.x) + k0, Ivl::from(at.y) + k1])
            }))
        };
        // each step's leg, the point its box is anchored at (the last at the foot's path's
        // middle), its proved point and how often the box up to it was halved
        let mut nodes: Vec<ChainNode> = Vec::with_capacity(steps.len());
        let mut at = Point2::new(mr0, mr1);
        for &rho in &steps {
            let Some((mid, held)) = point(rho, at, budget)? else {
                return Ok(None);
            };
            let [u, v] = mid;
            at = Point2::new(u, v);
            nodes.push(ChainNode {
                rho,
                mid,
                held,
                halved: 0,
            });
        }
        if let Some(last) = nodes.last_mut() {
            last.mid = foot.mid;
        }
        let normal = pr.su.cross(pr.sv);
        // below the first step: y = (x − r(t))/ρ about the first point, W = gap/ρ + S̄_x y
        // (S̄_x the support's partials over the segment from r(t) to x, in r(T) + [0, ρ₁] Y)
        // a first step not proved is halved toward the root, at most CHAIN_HALVINGS times and
        // never to `start` or below; its upper half becomes a box of the climb
        let lift = |first: f64, y: [Ivl; 2]| {
            let [y0, y1] = y;
            let reach = Ivl::new(0.0, first);
            let p = jet1(sup, p0 + reach * y0, p1 + reach * y1)?;
            let lifted_gap = gap * (Ivl::from(1.0) / Ivl::new(start, first));
            let w = lifted_gap + (p.su * y0 + p.sv * y1);
            Some((w, p.su, p.sv))
        };
        let mut halvings = 0;
        let (ky, region, first) = loop {
            let Some(&ChainNode {
                rho: first,
                mid: [x1u, x1v],
                ..
            }) = nodes.first()
            else {
                return Ok(None);
            };
            let y_mid = [(x1u - mr0) / first, (x1v - mr1) / first];
            let value =
                |y: [Ivl; 2]| lift(first, y).map(|(w, ..)| [w.dot(d), w.dot(w) - Ivl::from(1.0)]);
            let jacobian = |y: [Ivl; 2]| {
                lift(first, y)
                    .map(|(w, su, sv)| [[su.dot(d), two * w.dot(su)], [sv.dot(d), two * w.dot(sv)]])
            };
            if let Some(ProvedRoot { root, region }) = krawczyk_chain(y_mid, value, jacobian) {
                break (root, region, first);
            }
            let half = 0.5 * first;
            if halvings >= CHAIN_HALVINGS || start >= half {
                return Ok(None);
            }
            halvings += 1;
            let Some((mid, held)) = point(half, Point2::new(mr0, mr1), budget)? else {
                return Ok(None);
            };
            nodes.insert(
                0,
                ChainNode {
                    rho: half,
                    mid,
                    held,
                    halved: 0,
                },
            );
        };
        // it leaves along the face
        let Some((w, ..)) = lift(first, ky) else {
            return Ok(None);
        };
        let into = w.dot(normal.cross(d)) * Ivl::from(sup.side);
        if into.lo <= 0.0 {
            return Ok(None);
        }
        // the strip's points below the first step, `x = r(t) + ρ y` with `ρ` from `start` to
        // the first step and `y` in Krawczyk's box: their enclosure; and those nearer the
        // root than `start`, in the ball of that radius about the joint's piece
        if let Some(c) = cover.as_deref_mut() {
            let reach = Ivl::new(0.0, first);
            let [ky0, ky1] = ky;
            let Some(q) = point_of(sup, p0 + reach * ky0, p1 + reach * ky1) else {
                return Ok(None);
            };
            c.boxes.push(([lo, hi], q));
            let ball = Ivl::new(-start, start);
            let e = edge.e;
            c.boxes
                .push(([lo, hi], Vec3::new(e.x + ball, e.y + ball, e.z + ball)));
        }
        // the same points less the joint's: `ρ W`, and those nearer than `start`
        let ball = |r: f64| Ivl::new(-r, r);
        if let Some(rays) = cover.as_deref_mut().and_then(|c| c.rays.as_mut()) {
            let reach = Ivl::new(0.0, first);
            let [ky0, ky1] = ky;
            let near = Vec3::new(ball(start), ball(start), ball(start));
            let (Some((w, ..)), Some(at_root)) =
                (lift(first, ky), Ray::over(sup, path, [0.0, start], near, d))
            else {
                return Ok(None);
            };
            let at = [p0 + reach * ky0, p1 + reach * ky1];
            let Some(low) = Ray::over(sup, at, [0.0, first], w * reach, d) else {
                return Ok(None);
            };
            rays.push(at_root);
            rays.push(low);
        }
        // the point at (t̃, ρ₁) in its region: y = (x − r(t̃))/ρ₁
        let inside = |e: Ivl, r: Ivl| e.lo > r.lo && e.hi < r.hi;
        let Some(&ChainNode {
            held: [p0u, p0v], ..
        }) = nodes.first()
        else {
            return Ok(None);
        };
        let [g0r, g1r] = region;
        let lift1 = Ivl::from(1.0) / Ivl::from(first);
        if !inside((p0u - m0) * lift1, g0r) || !inside((p0v - m1) * lift1, g1r) {
            return Ok(None);
        }
        // the climb, box by box: a box not proved is halved in ρ, its middle a point proved as
        // the steps' are
        let mut q = 0;
        while q + 1 < nodes.len() {
            cx.stop.check()?;
            let (Some(&low), Some(&high)) = (nodes.get(q), nodes.get(q + 1)) else {
                return Ok(None);
            };
            let ChainNode {
                rho: r0,
                mid: [u0, v0],
                held: [a0, a1],
                ..
            } = low;
            let ChainNode {
                rho: r1,
                mid: [u1, v1],
                held: [b0, b1],
                halved,
            } = high;
            let top = q + 2 == nodes.len();
            // along the joint, the root's slope moved toward the foot's with the leg; the
            // last step the foot's own
            let along = if top {
                foot.slope
            } else {
                let [fs0, fs1] = foot.slope;
                let [rs0, rs1] = sr;
                [rs0 + (fs0 - rs0) * r1 / z, rs1 + (fs1 - rs1) * r1 / z]
            };
            let out = [(u1 - u0) / (r1 - r0), (v1 - v0) / (r1 - r0)];
            let Some(ProvedRoot {
                root: kq,
                region: yq,
            }) = Self::prove_box(sup, &edge, [r0, r1], r1, [u1, v1], along, out)
            else {
                if halved >= CHAIN_HALVINGS {
                    return Ok(None);
                }
                let rho = 0.5 * (r0 + r1);
                let Some((mid, held)) = point(rho, Point2::new(u0, v0), budget)? else {
                    return Ok(None);
                };
                if let Some(n) = nodes.get_mut(q + 1) {
                    n.halved = halved + 1;
                }
                nodes.insert(
                    q + 1,
                    ChainNode {
                        rho,
                        mid,
                        held,
                        halved: halved + 1,
                    },
                );
                continue;
            };
            // the strip's points over the step: `x = mid + along (t − t̃) + out (ρ − r1) + δ`,
            // `δ` in Krawczyk's box, and their enclosure
            if let Some(c) = cover.as_deref_mut() {
                let [o0, o1] = out;
                let [l0, l1] = along;
                let [d0, d1] = kq;
                let back = Ivl::new(r0, r1) - Ivl::from(r1);
                let x0 = Ivl::from(u1) + Ivl::from(l0) * dt + Ivl::from(o0) * back + d0;
                let x1 = Ivl::from(v1) + Ivl::from(l1) * dt + Ivl::from(o1) * back + d1;
                let Some(q) = point_of(sup, x0, x1) else {
                    return Ok(None);
                };
                c.boxes.push(([lo, hi], q));
            }
            if let Some(rays) = cover.as_deref_mut().and_then(|c| c.rays.as_mut()) {
                let swept = Swept::over(sup, &edge, [r0, r1], r1, [u1, v1], along, out, kq);
                let Some(ray) = swept.and_then(|s| Ray::over(sup, s.at, [r0, r1], s.w, d)) else {
                    return Ok(None);
                };
                rays.push(ray);
            }
            // the points at (t̃, r0) and (t̃, r1) in this box's region there
            let [y0, y1] = yq;
            let [o0, o1] = out;
            let down = Ivl::from(r0) - Ivl::from(r1);
            if !inside(a0, Ivl::from(u1) + Ivl::from(o0) * down + y0)
                || !inside(a1, Ivl::from(v1) + Ivl::from(o1) * down + y1)
                || !inside(b0, Ivl::from(u1) + y0)
                || !inside(b1, Ivl::from(v1) + y1)
            {
                return Ok(None);
            }
            // and the toe at (t̃, z) in the foot's own region, about the same path
            if top {
                let [f0, f1] = foot.region;
                if !inside(b0, Ivl::from(u1) + f0) || !inside(b1, Ivl::from(v1) + f1) {
                    return Ok(None);
                }
            }
            q += 1;
        }
        Ok(Some(normal))
    }

    /// Krawczyk's test for support `sup`'s points at the distances `r` from the root
    /// over the piece `t` of the joint (the pin's `prove_box`): the point of the support in
    /// the plane square to the joint through `e(t)` at the distance `ρ` from it, for every
    /// `t` in `t` and `ρ` in `r`, about the path `x(t, ρ) = mid + along (t − tm) + out (ρ −
    /// rm) + δ` ([`Joint::prove_piece`]'s test with the distance a range too, its equations
    /// centred in both: `G₁ = w·e′`, `G₂ = |w|² − ρ²`, their rates in `ρ` `w_ρ·e′` and `2
    /// w·w_ρ − 2ρ`, `w_ρ = S_u out_u + S_v out_v`). Proved, Krawczyk's box of `δ` (one point
    /// in it for every `t` and `ρ`) and the box the test ran on (that point the only one in
    /// it); `None` where it is not proved.
    #[allow(clippy::too_many_arguments)]
    fn prove_box(
        sup: &Support<'_>,
        edge: &EdgeOver,
        r: [f64; 2],
        rm: f64,
        mid: [f64; 2],
        along: [f64; 2],
        out: [f64; 2],
    ) -> Option<ProvedRoot<2>> {
        let [r0, r1] = r;
        let EdgeOver { dt, dm, d, dd, .. } = *edge;
        let rho = Ivl::new(r0, r1);
        let dr = rho - Ivl::from(rm);
        let two = Ivl::from(2.0);
        let centred = |delta: [Ivl; 2]| Swept::over(sup, edge, r, rm, mid, along, out, delta);
        let rr = Ivl::from(rm) * Ivl::from(rm);
        let value = |delta: [Ivl; 2]| {
            centred(delta).map(|s| {
                let Swept {
                    w,
                    rate,
                    outward,
                    wm,
                    ..
                } = s;
                let g1 = wm.dot(dm) + (rate.dot(d) + w.dot(dd)) * dt + outward.dot(d) * dr;
                let g2 = wm.dot(wm) - rr
                    + two * w.dot(rate) * dt
                    + (two * w.dot(outward) - two * rho) * dr;
                [g1, g2]
            })
        };
        let jacobian = |delta: [Ivl; 2]| {
            centred(delta).map(|Swept { w, su, sv, .. }| {
                [[su.dot(d), two * w.dot(su)], [sv.dot(d), two * w.dot(sv)]]
            })
        };
        krawczyk_chain([0.0; 2], value, jacobian)
    }

    /// Proves that the corner's rise `(n₁ × n₂)·e′` keeps one sign over `a..b`, each normal
    /// over the root's proved place on its support ([`Joint::root_box`]), the pieces the
    /// stretches between the segment's [`Joint::proof_stations`], each halved where the
    /// sign is not decided (at most [`RISE_HALVINGS`] times). No leg enters it.
    ///
    /// # Errors
    ///
    /// [`BeadRefusal::NotInsideCorner`] where it is proved of two signs;
    /// [`BeadUnsupported::NotCertified`] where its sign is not decided; budget and stop.
    pub(super) fn prove_rise(
        &self,
        a: f64,
        b: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        let ts = self.proof_stations(a, b);
        let mut work: Vec<(f64, f64, usize)> = ts
            .windows(2)
            .rev()
            .filter_map(|p| match *p {
                [lo, hi] => Some((lo, hi, 0)),
                _ => None,
            })
            .collect();
        let mut rise: Option<bool> = None;
        let mut halvings = 0;
        while let Some((lo, hi, depth)) = work.pop() {
            cx.stop.check()?;
            budget.charge(1)?;
            let sign = self.rise_over(lo, hi, budget, cx)?;
            match (sign, rise) {
                (Some(s), Some(was)) if s != was => {
                    return Err(BeadError::Refused(self.not_inside_corner()));
                }
                (Some(s), _) => rise = Some(s),
                (None, _) if depth >= RISE_HALVINGS => {
                    return Err(BeadError::Unsupported(BeadUnsupported::NotCertified {
                        halvings,
                        stations: ts.len(),
                    }));
                }
                (None, _) => {
                    let m = 0.5 * (lo + hi);
                    halvings += 1;
                    work.push((m, hi, depth + 1));
                    work.push((lo, m, depth + 1));
                }
            }
        }
        Ok(())
    }

    /// The rise's sign over `lo..hi` (positive or not), `None` where it is not decided.
    fn rise_over(
        &self,
        lo: f64,
        hi: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<bool>, BeadError> {
        let (Some(n1), Some(n2)) = (
            self.root_normal_over(0, lo, hi, budget, cx)?,
            self.root_normal_over(1, lo, hi, budget, cx)?,
        ) else {
            return Ok(None);
        };
        let [d] = self.curve.enclose_derivs_over::<1>(Ivl::new(lo, hi)).d;
        let r = n1.cross(n2).dot(d);
        Ok(if r.lo > 0.0 {
            Some(true)
        } else if r.hi < 0.0 {
            Some(false)
        } else {
            None
        })
    }

    /// Support `i`'s normal `S_u × S_v` over the root's place on it for every `t` of
    /// `lo..hi` ([`Joint::root_box`]), `None` where that is not proved.
    fn root_normal_over(
        &self,
        i: usize,
        lo: f64,
        hi: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Vec3<Ivl>>, BeadError> {
        let Some(sup) = self.supports.get(i) else {
            return Ok(None);
        };
        let (from, to) = (self.curve.point(lo), self.curve.point(hi));
        let Some(ua) = dropped(sup.surface, from, None, budget, cx)? else {
            return Ok(None);
        };
        let Some(ub) = dropped(sup.surface, to, Some(ua), budget, cx)? else {
            return Ok(None);
        };
        Ok(self
            .root_box(i, ua, ub, lo, hi)
            .and_then(|[u, v]| jet1(sup, u, v))
            .map(|j| j.su.cross(j.sv)))
    }

    /// The box of support `i`'s parameters that holds the root's place on it for every `t`
    /// of `lo..hi`, proved: Krawczyk's test about the straight path between the ends'
    /// places `ua`, `ub`, on `w·a = 0`, `w·b = 0`, `w = S(x(t)) − e(t)` in its centred form
    /// and `a`, `b` the support's partials at the path's middle, held fixed: one point, and
    /// no other, at which `S − e(t)` is square to both (the root, or its foot on the
    /// support where the joint lies off it by the edge's tolerance). `None` where the test
    /// does not pass.
    fn root_box(&self, i: usize, ua: Point2, ub: Point2, lo: f64, hi: f64) -> Option<[Ivl; 2]> {
        let sup = self.supports.get(i)?;
        let ub = Point2::new(
            unwrap(ub.x, ua.x, period(&sup.domain.u)),
            unwrap(ub.y, ua.y, period(&sup.domain.v)),
        );
        let span = hi - lo;
        if span == 0.0 {
            return None;
        }
        let tm = 0.5 * (lo + hi);
        let dt = Ivl::new(lo, hi) - Ivl::from(tm);
        let [m0, m1] = [0.5 * (ua.x + ub.x), 0.5 * (ua.y + ub.y)].map(Ivl::from);
        let [s0, s1] = [(ub.x - ua.x) / span, (ub.y - ua.y) / span].map(Ivl::from);
        let em = self
            .curve
            .enclose_derivs_over::<0>(Ivl::from(tm))
            .point
            .to_vec();
        let [rate_e] = self.curve.enclose_derivs_over::<1>(Ivl::new(lo, hi)).d;
        // the two fixed directions: the partials at the path's middle
        let here = jet1(sup, m0, m1)?;
        let (along_u, along_v) = (middle(here.su), middle(here.sv));
        let centred = |delta: [Ivl; 2]| {
            let [d0, d1] = delta;
            let at = point_of(sup, m0 + d0, m1 + d1)?;
            let p = jet1(sup, m0 + d0 + s0 * dt, m1 + d1 + s1 * dt)?;
            let rate = p.su * s0 + p.sv * s1 - rate_e;
            Some((at - em, rate, p.su, p.sv))
        };
        let value = |delta: [Ivl; 2]| {
            centred(delta).map(|(wm, rate, ..)| {
                [
                    wm.dot(along_u) + rate.dot(along_u) * dt,
                    wm.dot(along_v) + rate.dot(along_v) * dt,
                ]
            })
        };
        let jacobian = |delta: [Ivl; 2]| {
            centred(delta).map(|(_, _, su, sv)| {
                [
                    [su.dot(along_u), su.dot(along_v)],
                    [sv.dot(along_u), sv.dot(along_v)],
                ]
            })
        };
        let [d0, d1] = krawczyk_zero(value, jacobian)?.root;
        Some([m0 + d0 + s0 * dt, m1 + d1 + s1 * dt])
    }

    /// Side `i`'s foot at `t` (root `root`, unit tangent `tangent`) at the leg `z`, solved
    /// from the proved piece of `pieces` that covers `t`: Newton from the middle of the box
    /// the proof holds the foot in there, the foot found checked against that box enclosed
    /// on the support, within `1e-8 (1 + the root's size + z)`. A miss is never "no toe":
    /// the proof has the foot in that box, so a solve that does not converge is
    /// [`Miss::NotConverged`], and no covering piece, the other branch, a singular point or
    /// a foot off the box is [`Miss::NotProved`].
    #[allow(clippy::too_many_arguments)]
    pub(super) fn piece_foot(
        &self,
        i: usize,
        pieces: &[SidePiece],
        root: Point3,
        tangent: Vec3,
        t: f64,
        z: f64,
        near_root: Option<Point2>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<(Point3, Point2, Point2), Miss>, BeadError> {
        let Some(sup) = self.supports.get(i) else {
            return Ok(Err(Miss::Stage));
        };
        let Some(root_uv) = dropped(sup.surface, root, near_root, budget, cx)? else {
            return Ok(Err(Miss::Stage));
        };
        let Some(n) = normal_at(sup.surface, root_uv) else {
            return Ok(Err(Miss::Stage));
        };
        let b = n.cross(tangent) * sup.side;
        let Some(b) = (b - tangent * b.dot(tangent)).normalized() else {
            return Ok(Err(Miss::Stage));
        };
        let size = 1.0 + root.max_dimension() + z;
        let tol = 1e-11 * size;
        let Some(piece) = pieces.iter().find(|p| t <= p.to && t >= p.from) else {
            return Ok(Err(Miss::NotProved));
        };
        // the box the proof holds the foot in at t, and its points
        let dt = Ivl::from(t) - Ivl::from(0.5 * (piece.from + piece.to));
        let [m0, m1] = piece.path.mid.map(Ivl::from);
        let [s0, s1] = piece.path.slope.map(Ivl::from);
        let [h0, h1] = piece.path.held;
        let (u, v) = (m0 + s0 * dt + h0, m1 + s1 * dt + h1);
        let Some(held) = point_of(sup, u, v) else {
            return Ok(Err(Miss::NotProved));
        };
        let start = Point2::new(u.mid(), v.mid());
        Ok(
            match newton(sup.surface, root, tangent, b.as_vec(), z, start, tol) {
                Newton::Found(p, w) if ivl_gap(held, p) <= 1e-8 * size => Ok((p, w, root_uv)),
                Newton::Found(..) | Newton::WrongSide | Newton::Singular => Err(Miss::NotProved),
                // stopped on the rim of the support's domain, the toe past it by no more than
                // the root is off the support ([`rim_foot`]), and within the proof's box
                Newton::NotConverged { uv, .. } if on_rim(&sup.domain, uv) => {
                    let edge = RimEdge {
                        domain: &sup.domain,
                        root,
                        root_uv,
                        tangent,
                        b: b.as_vec(),
                        z,
                        tol,
                    };
                    match rim_foot(sup.surface, &edge, uv) {
                        Some((p, w)) if ivl_gap(held, p) <= 1e-8 * size => Ok((p, w, root_uv)),
                        _ => Err(Miss::NotProved),
                    }
                }
                Newton::NotConverged { residual, step, .. } => Err(Miss::NotConverged {
                    residual,
                    step,
                    tolerance: tol,
                }),
            },
        )
    }
}

#[cfg(test)]
pub(super) mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_brep::op::PlainCx;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_brep::{Brep, Document, EdgeId, FaceId};
    use scx_curve::{Curve, Line};
    use scx_make::{Span, extrude};
    use scx_num::budget::Stop;
    use scx_num::cert::Owed;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_planar::{Region, Segment};
    use scx_surface::Plane;

    use super::super::Support;
    use super::*;

    /// The x axis from 0 to 10, the floor z = 0 (natural normal +z, its face toward +y) and
    /// the wall y = 0 (natural normal −y, its face toward +z): a square inside corner.
    fn surfaces() -> (Curve, Surface, Surface) {
        surfaces_at(core::f64::consts::FRAC_PI_2)
    }

    /// As [`surfaces`], the wall at `angle` from the floor about the x axis (its natural
    /// normal `(0, −sin, cos)`, its face toward `(0, cos, sin)`).
    fn surfaces_at(angle: f64) -> (Curve, Surface, Surface) {
        let o = Point3::new(0.0, 0.0, 0.0);
        let curve = Curve::Line(Line::new(o, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let floor = Surface::Plane(Plane::new(Frame::WORLD));
        let (sin, cos) = fmath::sin_cos(angle);
        let wall = Surface::Plane(Plane::new(
            Frame::new(o, Vec3::new(0.0, -sin, cos), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
        ));
        (curve, floor, wall)
    }

    /// A unit cube: the body the supports name, whose faces do not include theirs, so no
    /// toe is read off a face's trim.
    pub(in crate::foot) fn body(doc: Document) -> Brep {
        let p = |x, y| Point2::new(x, y);
        let r = [p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)];
        let outer = (0..4)
            .map(|i| Segment::Line {
                start: r[i],
                end: r[(i + 1) % 4],
            })
            .collect();
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        let span = Span::new(Length::ZERO, Length::from_mm(1.0));
        extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    pub(in crate::foot) fn joint<'a>(
        body: &'a Brep,
        curve: &'a Curve,
        floor: &'a Surface,
        wall: &'a Surface,
    ) -> Joint<'a> {
        let support = |raw: u32, surface: &'a Surface| Support {
            body,
            face: FaceId::from_raw(1000 + raw),
            surface,
            domain: surface.domain(),
            side: 1.0,
            solid_front: false,
            leg: 5.0,
            form: None,
            onward: Arc::default(),
            holes: Arc::default(),
        };
        Joint {
            edge: Some(EdgeId::from_raw(0)),
            curve,
            lo: 0.0,
            hi: 10.0,
            closed: false,
            supports: [support(0, floor), support(1, wall)],
            breaks: vec![0.0, 10.0],
            within: vec![[0.0, 10.0]],
            cuts: Vec::new(),
            owed: Owed::FootNet,
        }
    }

    /// Why a cylinder or a cone keeps its own enclosure (the pin's `ProofSupport::of` reads
    /// every support through its NURBS form): its form, made over a whole turn and a `v`
    /// range (linear in `v`, so its end piece continued past it is the surface too),
    /// encloses the point and first partials over small boxes inside and past that range,
    /// but the surface's own enclosure ([`Surface::jet1_over`]) of the partials is no wider:
    /// its `v` partial exact to rounding, its `u` partial narrower.
    #[test]
    fn a_cylinders_and_a_cones_own_enclosures_are_no_wider_than_their_form() {
        use scx_num::frame::Sense;
        use scx_surface::{Cone, Cylinder};
        let r = Length::from_mm(5.0);
        let cylinder = Surface::Cylinder(Cylinder::new(Frame::WORLD, r, Sense::Forward).unwrap());
        let cone = Surface::Cone(Cone::new(Frame::WORLD, r, 0.4, Sense::Forward).unwrap());
        for s in [&cylinder, &cone] {
            assert!(nurbs_form(s).is_none());
            let ParamDomain::Periodic { period, .. } = s.domain().u else {
                panic!("periodic in u")
            };
            let over = Extent2d::from_bounds(0.0, -3.0, period, 7.0).unwrap();
            let form = s.to_nurbs(&over).unwrap();
            let width = |v: Vec3<Ivl>| [v.x, v.y, v.z].iter().map(|c| c.hi - c.lo).sum::<f64>();
            for (u, v) in [(0.13, 2.0), (0.61, -2.9), (0.87, 21.0), (0.3, -9.0)] {
                let (u, w) = (u * period, 1e-3 * period);
                let (ui, vi) = (Ivl::new(u, u + w), Ivl::new(v, v + 1e-2));
                let j = form_jet::<1>(&form, &s.domain(), ui, vi).unwrap();
                let own = s.jet1_over(extent(ui, vi).unwrap()).unwrap();
                let mid = Point2::new(u + 0.5 * w, v + 5e-3);
                let truth: SurfaceJet<Vec3, 1> = s.jet(mid, [Approach::Above; 2]);
                for (i, k) in [(0, 0), (1, 0), (0, 1)] {
                    let got = form_at(&j, i, k).unwrap();
                    let want = truth.get(i, k).unwrap();
                    for (c, x) in [(got.x, want.x), (got.y, want.y), (got.z, want.z)] {
                        let slack = 1e-12 * (1.0 + x.abs());
                        assert!(c.lo - slack <= x && x <= c.hi + slack, "{s:?} {i}{k}");
                    }
                }
                let (su, sv) = (form_at(&j, 1, 0).unwrap(), form_at(&j, 0, 1).unwrap());
                assert!(width(own.su) <= width(su), "{s:?} su");
                assert!(width(own.sv) <= width(sv), "{s:?} sv");
            }
        }
    }

    /// A side's proof is not empty. In a square corner the first side's feet at a leg of 5
    /// are proved between three of its stations, one piece between each two (a straight
    /// joint on a plane, [`Joint::long_piece`]). With the last station's foot moved onto
    /// the other branch (across the edge, on the plane's continuation) they are not: a piece
    /// stays unproved, a miss, not a pass. A station solved from the proved pieces has the
    /// feet a search finds (the closed form: the leg along each face); with a side's pieces
    /// moved off the foot, that side's foot is not proved, never "no toe" (pin #15129's
    /// `a_foot_on_the_other_branch_is_not_proved`).
    #[test]
    fn a_foot_on_the_other_branch_is_not_proved() {
        let doc = Document::default();
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = cx.budget();
        let (curve, floor, wall) = surfaces();
        let body = body(doc);
        let j = joint(&body, &curve, &floor, &wall);
        let law = LegLaw::whole([5.0; 2]);
        let mut toes: Vec<Toe> = Vec::new();
        for t in [0.0, 2.5, 5.0] {
            let toe = j
                .side_toe(0, t, 5.0, toes.last(), &mut budget, &cx)
                .unwrap();
            toes.push(toe.unwrap());
        }
        let work = j
            .side_work(0, law, &toes, &mut budget, &cx)
            .unwrap()
            .unwrap();
        let proved = j.prove_work(0, law, work, &mut budget, &cx).unwrap();
        // the joint is straight on a plane: each stretch between stations is one piece
        // (#35311, [`Joint::long_piece`])
        let pieces = proved.as_ref().map(|p| (p.0.len(), p.1));
        assert!(pieces.is_ok_and(|n| n == (2, 0)), "{proved:?}");
        let last = toes.last_mut().unwrap();
        last.foot = last.root - (last.foot - last.root);
        last.uv = Point2::new(last.foot.x, last.foot.y);
        let work = j
            .side_work(0, law, &toes, &mut budget, &cx)
            .unwrap()
            .unwrap();
        let moved = j.prove_work(0, law, work, &mut budget, &cx).unwrap();
        assert!(matches!(moved, Err(SideMiss::Unproved { .. })), "{moved:?}");

        let mut proof = j.prove_law(law, 0.0, 10.0, &mut budget, &cx).unwrap();
        let t = 3.7;
        let made = j
            .try_station(t, [5.0; 2], None, Some(&proof), &mut budget, &cx)
            .unwrap()
            .unwrap();
        let want = [Point3::new(t, 5.0, 0.0), Point3::new(t, 0.0, 5.0)];
        for (foot, want) in made.feet.iter().zip(want) {
            assert!(foot.distance(want) < 1e-9, "{foot:?} {want:?}");
        }
        for piece in &mut proof.sides[0] {
            piece.path.mid = piece.path.mid.map(|x| x + 1.0);
        }
        let off = j
            .try_station(t, [5.0; 2], None, Some(&proof), &mut budget, &cx)
            .unwrap();
        assert!(matches!(off, Err((0, Miss::NotProved))), "{off:?}");
    }

    /// Between planes at 60, 90 and 120 degrees, with equal and unequal legs, every piece of
    /// each side's feet is joined to the root by a proved chain of boxes up the leg (the
    /// pin's `the_feet_are_proved_between_the_stations`: one chain per piece, at least
    /// three pieces a side). Read with the first side's sense turned, the same toes' chains
    /// leave the root away from the face and are not proved.
    #[test]
    fn each_piece_s_foot_is_chained_to_the_root() {
        let doc = Document::default();
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = cx.budget();
        let body = body(doc);
        for deg in [60.0_f64, 90.0, 120.0] {
            let (curve, floor, wall) = surfaces_at(deg.to_radians());
            let j = joint(&body, &curve, &floor, &wall);
            for legs in [[5.0, 5.0], [4.0, 8.0]] {
                let proof = j
                    .prove_law(LegLaw::whole(legs), 0.0, 10.0, &mut budget, &cx)
                    .unwrap();
                let pieces = proof.sides.iter().map(Vec::len).sum::<usize>();
                assert!(pieces >= 6, "{deg} {legs:?}: {proof:?}");
                assert_eq!(proof.chains, pieces, "{deg} {legs:?}: {proof:?}");
            }
        }
        let (curve, floor, wall) = surfaces();
        let j = joint(&body, &curve, &floor, &wall);
        let mut toes: Vec<Toe> = Vec::new();
        for t in [0.0, 1.0] {
            let toe = j
                .side_toe(0, t, 5.0, toes.last(), &mut budget, &cx)
                .unwrap();
            toes.push(toe.unwrap());
        }
        let (a, b) = (&toes[0], &toes[1]);
        let path = j.prove_piece(0, a, b, Ivl::from(5.0)).unwrap();
        let chain = j
            .prove_chain(0, a, b, 5.0, &path, None, &mut budget, &cx)
            .unwrap();
        assert!(chain.is_some());
        let mut turned = j.clone();
        turned.supports[0].side = -1.0;
        let chain = turned
            .prove_chain(0, a, b, 5.0, &path, None, &mut budget, &cx)
            .unwrap();
        assert!(chain.is_none(), "{chain:?}");
    }

    /// The rise of a square inside corner is proved of one sign over the whole joint.
    #[test]
    fn the_rise_of_a_square_corner_is_proved() {
        let doc = Document::default();
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = cx.budget();
        let (curve, floor, wall) = surfaces();
        let body = body(doc);
        let j = joint(&body, &curve, &floor, &wall);
        j.prove_rise(0.0, 10.0, &mut budget, &cx).unwrap();
    }

    /// A shaped end's zone is proved under its leg law (PF591, the pin's `prove_law`): a
    /// taper from its whole section at 4 to its tip at 0 is proved from 4 to where the legs
    /// are a quarter of the weld's (1), each side's pieces covering that part; a station
    /// there is solved from the pieces, at the law's legs (the closed form: the leg along
    /// each face), and one nearer the tip than the proof reaches is searched, not refused. A
    /// round's proof reaches `1 - sqrt(1 - 1/16)` of the zone from the tip.
    #[test]
    fn a_shaped_end_s_zone_is_proved_under_its_leg_law() {
        use crate::BeadEnd;
        let doc = Document::default();
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = cx.budget();
        let (curve, floor, wall) = surfaces();
        let body = body(doc);
        let j = joint(&body, &curve, &floor, &wall);
        let ramp = Ramp {
            full: 4.0,
            tip: 0.0,
            shape: BeadEnd::Taper,
        };
        let law = LegLaw {
            legs: [5.0; 2],
            ramp: Some(ramp),
        };
        let proof = j.prove_law(law, 0.0, 4.0, &mut budget, &cx).unwrap();
        assert_eq!(proof.within, [1.0, 4.0]);
        for side in &proof.sides {
            let from = side.iter().map(|p| p.from).fold(f64::INFINITY, f64::min);
            let to = side.iter().map(|p| p.to).fold(f64::NEG_INFINITY, f64::max);
            assert_eq!([from, to], [1.0, 4.0]);
        }
        for t in [2.5, 0.5] {
            let z = law.at(t)[0];
            let made = j
                .try_station(t, law.at(t), None, Some(&proof), &mut budget, &cx)
                .unwrap()
                .unwrap();
            let want = [Point3::new(t, z, 0.0), Point3::new(t, 0.0, z)];
            for (foot, want) in made.feet.iter().zip(want) {
                assert!(foot.distance(want) < 1e-9, "{t}: {foot:?} {want:?}");
            }
        }
        let round = LegLaw {
            legs: [5.0; 2],
            ramp: Some(Ramp {
                shape: BeadEnd::Round,
                ..ramp
            }),
        };
        let [lo, hi] = round.proved(0.0, 4.0);
        assert_eq!(hi, 4.0);
        assert!((lo - 4.0 * (1.0 - (1.0 - 1.0 / 16.0_f64).sqrt())).abs() < 1e-15);
        assert!((round.at(lo)[0] - 1.25).abs() < 1e-12);
    }

    /// Pin `no_toe_in_a_tapered_end_is_decided_at_the_station_s_leg` (#26844): a foot whose
    /// solve did not settle is "no toe" where the face's section is proved short of the leg
    /// the law gives at the station, not the weld's. The floor is the top of a 10 by 40 slab,
    /// so its section reaches 40 from the joint (the x axis); legs of 45. Under the whole law
    /// the face is short at the middle; tapered from the whole section at 0 to the tip at 10,
    /// the leg at the middle is 22.5, which the face reaches (not decided), and at 0.5 it is
    /// 42.75, past it. The joint has no segments, so only the station asked is read (the
    /// pin's empty list).
    #[test]
    fn no_toe_in_a_tapered_end_is_decided_at_the_stations_leg() {
        use crate::run::{BeadEnd, Ramp};
        let doc = Document::default();
        let p = |x, y| Point2::new(x, y);
        let r = [p(0.0, 0.0), p(10.0, 0.0), p(10.0, 40.0), p(0.0, 40.0)];
        let outer = (0..4)
            .map(|i| Segment::Line {
                start: r[i],
                end: r[(i + 1) % 4],
            })
            .collect();
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(-1.0), Length::ZERO);
        let slab = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let top = slab
            .faces()
            .find(|f| match f.surface() {
                Surface::Plane(pl) => {
                    pl.frame().origin().z.abs() < 1e-12 && pl.frame().z().as_vec().z.abs() > 0.5
                }
                _ => false,
            })
            .unwrap();
        let (curve, _, wall) = surfaces();
        let floor = top.surface();
        let mut j = joint(&slab, &curve, floor, &wall);
        j.supports[0].face = top.id();
        // the floor's face toward +y about its natural normal
        let n = normal_at(floor, Point2::new(5.0, 0.0)).unwrap();
        j.supports[0].side = if n.cross(Vec3::X).y > 0.0 { 1.0 } else { -1.0 };
        j.within = Vec::new();
        let missed = Miss::NotConverged {
            residual: 1.0,
            step: 1.0,
            tolerance: 1e-9,
        };
        let stop = Stop::new();
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = Budget::unlimited();
        let mut no_toe = |law: LegLaw, t: f64| {
            let (at, miss) = j.decided(t, 0, law, missed, &mut budget, &cx).unwrap();
            assert_eq!(at, t);
            miss == Miss::NoToe
        };
        let whole = LegLaw::whole([45.0; 2]);
        assert!(no_toe(whole, 5.0), "the whole leg is past the face");
        let taper = LegLaw {
            legs: [45.0; 2],
            ramp: Some(Ramp {
                full: 0.0,
                tip: 10.0,
                shape: BeadEnd::Taper,
            }),
        };
        assert!(!no_toe(taper, 5.0), "the face reaches the leg there");
        assert!(no_toe(taper, 0.5), "the leg near the whole section");
        // the tip's leg is zero: nothing decided
        assert!(!no_toe(taper, 10.0), "no leg at the tip");
        // under the whole law, legs the face reaches are not decided either
        assert!(!no_toe(LegLaw::whole([30.0; 2]), 5.0));
    }
    /// The joint along the x axis from 0 to 10, on the face of a tube of radius 20 about the
    /// axis through (0, 0, 20) along x (a main tube's face along the pin's `tubes` tee, #23874),
    /// its section in a station's plane a circle through the root, whose far side is 40 from
    /// it: the body (the tube from x = -30 to 30) and its face.
    fn tube() -> (Brep, FaceId) {
        let doc = Document::default();
        let frame = Frame::new(
            Point3::new(-30.0, 0.0, 20.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        let body = scx_make::cylinder(
            &frame,
            Length::from_mm(20.0),
            Length::from_mm(60.0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let face = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        (body, face)
    }

    /// Pin #23874 (`decided`, `reach_below`): on a main tube's face a foot whose solve did not
    /// settle is "no toe" exactly where the face's section is proved short of the leg: the
    /// section across the joint is a circle of diameter 40 through the root, so a leg of 45 is
    /// no toe (as the tee's main tube answers a leg of 45, `NoToe` naming the tube's face,
    /// tests/beads.rs), while a leg the circle reaches, 30 or 39.9, is not decided, and a leg
    /// just past the diameter, 40.1, is. Any other miss is left as it is.
    #[test]
    fn no_toe_on_a_tube_is_decided_past_its_diameter() {
        let doc = Document::default();
        let (curve, _, wall) = surfaces();
        let (tube_body, face) = tube();
        let Surface::Cylinder(_) = tube_body.face(face).unwrap().surface() else {
            panic!("the tube's face")
        };
        let surface = tube_body.face(face).unwrap().surface().clone();
        let mut j = joint(&tube_body, &curve, &surface, &wall);
        j.supports[0].face = face;
        let missed = Miss::NotConverged {
            residual: 1.0,
            step: 1.0,
            tolerance: 1e-9,
        };
        let stop = Stop::new();
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = Budget::unlimited();
        let mut no_toe = |leg: f64, miss: Miss| {
            let (at, got) = j
                .decided(5.0, 0, LegLaw::whole([leg; 2]), miss, &mut budget, &cx)
                .unwrap();
            assert_eq!(at, 5.0);
            got == Miss::NoToe
        };
        assert!(no_toe(45.0, missed), "past the diameter");
        assert!(no_toe(40.1, missed), "just past the diameter");
        assert!(!no_toe(39.9, missed), "the circle reaches 39.9");
        assert!(!no_toe(30.0, missed), "the circle reaches 30");
        // a miss the solve ended on is no toe already; any other is left as it is
        assert!(no_toe(45.0, Miss::NoToe));
        assert!(!no_toe(45.0, Miss::NotProved));
    }

    /// Pin #23874 (`leg_fit`): a refusal names a size only where the legs are the joint's
    /// own; a shaped end's zone, whose legs are shrunk below them, names none (the size of a
    /// leg is searched at the whole legs, so a smaller leg's fit would not be the zone's).
    /// On a square corner of legs 5 (the closed form: the leg along each face) the leg at the
    /// joint's legs is named whole, and with the first leg shrunk to 2.5, or the other to 4,
    /// none is.
    #[test]
    fn a_zone_s_shrunk_legs_name_no_size() {
        let doc = Document::default();
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = cx.budget();
        let (curve, floor, wall) = surfaces();
        let body = body(doc);
        let j = joint(&body, &curve, &floor, &wall);
        let own = j.legs();
        assert_eq!(own, [5.0; 2]);
        for i in 0..2 {
            let named = j.leg_size(5.0, i, own, &mut budget, &cx).unwrap();
            assert_eq!(named, Some(Length::from_mm(5.0)), "side {i}");
        }
        for shrunk in [[2.5, 5.0], [5.0, 4.0], [2.5, 2.5]] {
            for i in 0..2 {
                let named = j.leg_size(5.0, i, shrunk, &mut budget, &cx).unwrap();
                assert_eq!(named, None, "side {i}, legs {shrunk:?}");
            }
        }
    }
}
