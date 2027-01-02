// Written for solidcorex. Apache-2.0.
//! The blend face geometry (row `BL8b`; research 80 §4): what one planned chain's faces are,
//! read from the plan and the body, before anything is inserted (row `BL8c`). A pure read of
//! `&Brep` that returns one [`BlendFace`] per run of the chain's trace.
//!
//! | pin (`fillet_geom/`) | here |
//! |---|---|
//! | `MakeFaceBrep`: the face's surface from the solver, a B-spline fit | [`BlendFace::surface`]: the analytic round where the definition is one ([`ExactRound`]), else the certified net as a procedural blend surface |
//! | `TrimRailCurves` (WR-664's knot snap) and `sm_CreateUVCurve`: the rails as fitted curves with fitted uv curves | [`FaceRail`]: an exact line or circle where the round is analytic, checked against the traced rail; its pcurves by [`pcurve_of`]'s closed forms, else the traced rail's own (by the spine parameter, so nothing is snapped) |
//! | `CreateEndCurve` / `CalcFilletIntSideFace`: the end rib as the section, or the fillet cut by the side face | [`Rib`]: the section where the chain runs on, the round cut by the end face in closed form where the chain ends on one face |
//!
//! **Surface.** Where the run's blend is an analytic round ([`crate::Run::exact`]) the face's
//! surface is that round, its normal continuing support 0's at the foot. Otherwise it is the
//! blend's net over the rails' runs ([`Blend::to_nurbs`]), `u` the spine parameter and `v`
//! the section's, as a procedural blend surface turned so its normal agrees with support 0's
//! at its rail (scx-make's rolling face takes the same rule).
//!
//! **Rails.** Each rail runs over its own run of spine parameters: from where it leaves its
//! face ([`Leave::t`]'s middle) or, where it runs on, the traced end. On an analytic round
//! the rail is the spine moved rigidly (a line along a line spine, a coaxial circle along a
//! circle), built from the traced foot at the run's middle and checked against the traced
//! rail at nine stations within its bound plus the tolerance; the closed forms of
//! [`pcurve_of`] then give its pcurve on the round and on the support. Where the support has
//! no closed form for it, the pcurve is the rail's projection onto the support, its gap
//! certified within the rail's reach, else [`GeomError::RailOff`] (row `EC2c`). On a net the rail is
//! the net's boundary row (`v` fixed), its pcurve on the face the line `v = const`; on the
//! support [`pcurve_of`]'s closed form where it holds (any curve on a plane), else the traced
//! rail, with the certified gap between the two recorded ([`FaceRail::bound`]).
//!
//! **Ends.** At each end of the run:
//!
//! - both rails run on into the chain's next edge (or the edge closes), or the vertex is a
//!   [`JoinKind::Plain`] join and one rail runs on while the other crosses the smooth seam
//!   onto the next edge's face: the section there is the boundary the two faces share, a
//!   [`FaceEnd::Join`];
//! - the vertex is an [`EndKind::OnEndFace`] end and both rails leave onto one face (or, where
//!   the plan left the run's leaves unsettled, both meet their faces' boundaries and the
//!   corner's other edges share one face besides the supports): the round
//!   cut by that face's surface is the rib, in closed form ([`scx_ssi::analytic::intersect`],
//!   or a net's section where the face is the section's plane), a [`FaceEnd::Cut`];
//! - the vertex is an [`EndKind::OnEndFace`] end of three other edges whose rails leave onto
//!   two faces `F` and `G` that share the third edge `x` (row `BL14h`): `x` crosses the round
//!   at one point `P`, and the round cut by `F` from rail 0's end to `P`, then by `G` from
//!   `P` to rail 1's end, are the two ribs, a [`FaceEnd::Cuts`] (an `x` that does not cross
//!   the round at one point, as beside a concave round, is [`GeomError::Crossing`]);
//! - the vertex is a [`JoinKind::Cliff`] join, the rail on the shared face runs on into the
//!   next edge and the other leaves onto (or runs on to) the cliff across its pinched face
//!   (row `BL12`): the cliff's cut of the round is the rib, a [`FaceEnd::Cut`] as above,
//!   reaching the running rail where the cliff crosses it;
//! - the vertex is an [`EndKind::AtSmooth`] end the corner step builds (a plane round along a
//!   line, row `BL10`): both rails stop at the vertex's spine parameter, and the section
//!   there, on the plane through the vertex square to the edge, is the rib, a
//!   [`FaceEnd::Capped`] (a rail that leaves before it is [`GeomError::CapShort`]); where the
//!   section leans off that plane (a cylinder the plane cuts at a slant, row `PF973`), each
//!   rail stops where it crosses the plane and the round cut by it is the rib, as below;
//! - the vertex is an [`EndKind::OnEndFace`] end of two plane end faces where neither side
//!   edge lies along the other's end face (row `PF922`): both rails stop where they cross the
//!   plane of the squarer end face, and the round cut by that plane is the rib, a
//!   [`FaceEnd::Capped`] ([`GeomError::EndPlane`] where that plane does not close it);
//! - otherwise the end is the corner step's (row `BL9`) or the overflow's (`BL16`): the rails
//!   end where they leave, and no rib is built, a [`FaceEnd::Corner`].
//!
//! A NURBS support takes the traced rail as its pcurve, with the trace's certified bound, as
//! any support `pcurve_of` has no closed form for (row `BL8n`; research 80, `BL8n` as built
//! decision 4). A procedural support takes it likewise, the pcurve's gap read against the
//! definition where one smooth piece of it holds the face, else against its net (row
//! `PF1739`: a round on a twisted sweep's walls); an end
//! face a closed form does not cut is traced by the general intersector
//! ([`scx_ssi::general::intersect`], row `BL14h`), each branch certified to the resolution's
//! approximation tolerance on both surfaces; where the tracer refuses, or no branch is so
//! certified, the end is row `BL7n`'s ([`GeomError::RibTrace`]), and a closed form that
//! answers other than in pieces is [`GeomError::RibNeedsGeneral`]. A net round (a procedural
//! face whose points are exactly its NURBS net) keeps its end section where the end face is
//! a plane holding it; else the net itself is cut, one face or two, the same way (row
//! `BL7p`): the cut traced on the net is the cut on the round, its pcurve the same `uv`.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::fmt;
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, FaceId, FaceSide, ShellId, VertexId};
use scx_curve::{
    AngleAxis, AngleLine2, Circle, Curve, Curve2, CurveError, INNER_POLE_ZONE, Line, Line2,
};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::cert::{
    Basis, BoundSite, Cert, Claim, Debts, DecisionSite, Method, Owed, Proofs, Reads, Recorded, Site,
};
use scx_num::certified::{UNIT, gamma};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::{Ivl, round_up};
use scx_num::math::EFF_ZERO;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_ssi::SsiError;
use scx_ssi::analytic::{self, Intersection};
use scx_ssi::general::{CurveBound, Implicit, OnSurface as TracedOn};
use scx_surface::blend::{
    Blend, BlendNet, ExactRound, Leader, LuneClip, LuneClipError, LuneSide, NetError, NetFit,
    RailError, RailSpan, Section, SpanEnd, Spine, StationError, StationSides, Support, ValleyLune,
    move_lifted, span_lifted,
};
use scx_surface::{
    Aim, BlendSurface, Closed, Contact, CurveKind, CurveSurfaceHit, Definition, GapError, NetProof,
    PcurveAim, PcurveError, PcurveFitError, Plane, Procedural, ProceduralError, Short, Standing,
    Surface, SurfaceError, SurfaceKind, TOL_GAP_GAIN, knot_span_sample_params, pcurve_edge_gap,
    pcurve_of, pcurve_of_projection, pcurve_standing, pcurve_through, spline_pcurve,
};

use crate::closed::{Pole, constant2, constant3};
use crate::cone_join::Conic;
use crate::corner::{CornerError, OpenEnd};
use crate::own_turn::OwnTurn;
use crate::pieces::EdgePieces;
use crate::plan::{Fin, Seam};
use crate::rail_line;
use crate::rib_march::{Miss, Touch};
use crate::run_on::{self, Continued};
use crate::{CornerKind, EndKind, JoinKind, Leave, Plan, Run, TraceEnd};

/// Row `PF6113`: how many of the blend's tolerances apart a held chamfer's joint rib's foot
/// must lie from its rail's corner to be apart from it; nearer, the two coincide.
const COINCIDE: f64 = 10.0;

/// Row `PF6113` (t2 1221zzQH): how many times [`turn_within`] halves the ruling before it
/// leaves a joint's rib in place.
const TURN_DEPTH: u32 = 12;

/// Where a held chamfer's joint section lies against the face's end sections
/// ([`joint_at_corner`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum JointAtCorner {
    /// Neither foot is at its rail's corner: the section is clear of the ends, split there.
    Apart,
    /// Each foot is at its own rail's corner at the same end: the end's section is the
    /// joint's, the boundary already.
    AtEnd,
    /// One foot is at its rail's corner and its mate is not, or the two are at different
    /// ends: neither.
    OneFoot,
    /// A foot's own rail is not told (the two rails at one `v`), or its rail's two corners
    /// lie within twice the reach of each other, so which end a foot is at is not told.
    Ambiguous,
}

/// Row `PF6113` (t2 1221zzOZ, 1221zzQH): the joint section's `feet` (at the net's `v` ends,
/// `own` the index of each one's rail, kept from the rails' `v` on the net) against their own
/// rails' corners, within `near`: the section is the end's only where both are at their rails'
/// corners at the same end.
fn joint_at_corner(
    feet: [Point3; 2],
    rails: &[FaceRail; 2],
    own: [Option<usize>; 2],
    near: f64,
) -> JointAtCorner {
    let [Some(r0), Some(r1)] = own else {
        return JointAtCorner::Ambiguous;
    };
    if r0 == r1 {
        return JointAtCorner::Ambiguous;
    }
    // the end of its own rail whose corner the foot lies within `near` of
    let mut ends = [None; 2];
    for ((slot, q), r) in ends.iter_mut().zip(feet).zip([r0, r1]) {
        let Some(rail) = rails.get(r) else {
            return JointAtCorner::Ambiguous;
        };
        let corners = [rail.over.min(), rail.over.max()].map(|v| rail.curve.point(v));
        let [c0, c1] = corners;
        if (c0 - c1).length() <= 2.0 * near {
            return JointAtCorner::Ambiguous;
        }
        *slot = corners.iter().position(|&c| (c - q).length() <= near);
    }
    match ends {
        [None, None] => JointAtCorner::Apart,
        [Some(j0), Some(j1)] if j0 == j1 => JointAtCorner::AtEnd,
        _ => JointAtCorner::OneFoot,
    }
}

/// Row `PF6113` (t2 1221zzQT): a ruling's two end normals `n` (the unnormalised `S_u x D`
/// at its rows), each within `r` of the exact one on the row data (`S_u` read at the rows,
/// `D` their points' difference), and an upper bound `len` on the ruling's length.
#[derive(Debug, Clone, Copy, PartialEq)]
struct RulingNormals {
    n: [Vec3; 2],
    r: f64,
    len: f64,
}

/// Row `PF6113` (t2 1221zzQT): [`RulingNormals`] from a ruling's row data, its points `p` and
/// `S_u` there `su`: each normal component `a_y d_z - a_z d_y` subtracts two rounded products
/// of a rounded difference, so it is off the exact one on the data by at most
/// `2.01 EPS (|a_y| |d_z| + |a_z| |d_y|)` (the products and subtraction, and the difference's
/// own rounding through `a`); taken at twice that, so its own evaluation's rounding is covered.
/// `None` where the data are not finite.
fn ruling_normals(p: [Vec3; 2], su: [Vec3; 2]) -> Option<RulingNormals> {
    let d = p[1] - p[0];
    let abs = |v: Vec3| Vec3::new(v.x.abs(), v.y.abs(), v.z.abs());
    let ad = abs(d);
    let mut r: f64 = 0.0;
    for a in su {
        let aa = abs(a);
        // the cross's components' terms, unsigned: what cancellation may have rounded off
        let terms = Vec3::new(
            aa.y * ad.z + aa.z * ad.y,
            aa.z * ad.x + aa.x * ad.z,
            aa.x * ad.y + aa.y * ad.x,
        );
        r = r.max(4.0 * f64::EPSILON * terms.length());
    }
    // the difference is off by at most EPS of each component, the length's rounding a few more
    let len = d.length() * (1.0 + 8.0 * f64::EPSILON);
    let n = su.map(|a| a.cross(d));
    let finite = |v: Vec3| v.x.is_finite() && v.y.is_finite() && v.z.is_finite();
    (r.is_finite() && len.is_finite() && n.iter().all(|&v| finite(v))).then_some(RulingNormals {
        n,
        r,
        len,
    })
}

/// Row `PF6113` (t2 1221zzQH, 1221zzQT): a D59 chord piece's normal across its ruling at `u`
/// (on the side `side` of a joint there), between the net's rows `v`: the net is degree 1 in
/// `v` with unit weights (`Layout::Chord`), `S(u, v) = A(u) + t D(u)`, so `S_u` is affine in
/// `t` and the unnormalised normal `S_u x D` is `(1 - t) n0 + t n1`, enclosed from the rows'
/// data ([`ruling_normals`]). `None` where the jets are not read or the piece does not read
/// as so ruled (its `S_v` at either row, or its `S_u` midway, off the affine form beyond
/// rounding), so no turn is claimed from it.
fn ruled_normals(piece: &Surface, u: f64, v: [f64; 2], side: Approach) -> Option<RulingNormals> {
    let [v0, v1] = v;
    let dv = v1 - v0;
    if !(dv > 0.0) {
        return None;
    }
    let jet = |v: f64, across: Approach| piece.jet::<1>(Point2::new(u, v), [side, across]);
    let (j0, j1) = (jet(v0, Approach::Above), jet(v1, Approach::Below));
    let mid = jet(0.5 * (v0 + v1), Approach::Above);
    let d = j1.point() - j0.point();
    let (su0, su1, sv0, sv1, sum) = (
        j0.get(1, 0)?,
        j1.get(1, 0)?,
        j0.get(0, 1)?,
        j1.get(0, 1)?,
        mid.get(1, 0)?,
    );
    let len = d.length();
    let scale = len + su0.length() + su1.length();
    let off = |a: Vec3, b: Vec3| (a - b).length() > 1e-9 * scale;
    if !len.is_finite() || off(sv0 * dv, d) || off(sv1 * dv, d) || off(sum, (su0 + su1) * 0.5) {
        return None;
    }
    ruling_normals([j0.point(), j1.point()], [su0, su1])
}

/// Row `PF6113` (t2 1221zzRB): an upper bound on a vector's length, its components scaled by
/// the largest first so no square underflows (a ratio's square lost below the smallest normal
/// f64 is far inside the rounding up); infinite where not finite.
fn length_up(v: Vec3) -> f64 {
    let m = v.x.abs().max(v.y.abs()).max(v.z.abs());
    if !m.is_finite() {
        return f64::INFINITY;
    }
    if m == 0.0 {
        return 0.0;
    }
    let (x, y, z) = (v.x / m, v.y / m, v.z / m);
    m * (x * x + y * y + z * z).sqrt() * (1.0 + 4.0 * f64::EPSILON)
}

/// Row `PF6113` (t2 1221zzQH, 1221zzQT): whether two affine normal fields along one ruling,
/// `near` and `far` (each `(1 - t) n0 + t n1`, `t` in `[0, 1]`, each end within its `r` of
/// the exact one), turn by at most `allowed` radians everywhere on it, proved for every pair
/// of fields within those enclosures. Their dot and cross are quadratic in `t`, so each is enclosed by
/// its Bernstein coefficients on a span, halved while a span is not decided (at most
/// [`TURN_DEPTH`] times): a span holds where the dot is positive and the cross's length at
/// most `allowed` times the dot (`tan` of the turn at most `allowed`, so the turn is too),
/// with the coefficients' rounding and the enclosures' reach taken against it (a field's
/// error is a convex mix of its ends', so within its `r` all along: the dot and cross move by
/// at most `|n| r_f + |f| r_n + r_n r_f`). `false` where an enclosure does not tell a
/// normal's direction, a span's end turns past it, the dot is not positive, or a span is
/// undecided at the depth: a turn not ruled out.
fn turn_within(
    near: RulingNormals,
    far: RulingNormals,
    allowed: f64,
    budget: &mut Budget,
) -> Result<bool, Exhausted> {
    let [n0, n1] = near.n;
    let [f0, f1] = far.n;
    let (rn, rf) = (near.r, far.r);
    let (n_most, f_most) = (n0.length().max(n1.length()), f0.length().max(f1.length()));
    let (n_least, f_least) = (n0.length().min(n1.length()), f0.length().min(f1.length()));
    let scale = n_most * f_most;
    // an enclosure reaching the origin does not tell its normal's direction
    if !(allowed >= 0.0 && scale.is_finite() && rn < n_least && rf < f_least) {
        return Ok(false);
    }
    // t2 1221zzRB: a scale whose squares underflow (the normals' lengths, or the coefficients'
    // rounding against them) is not resolved: no turn is claimed from it
    let floor = f64::MIN_POSITIVE;
    let rounding = 64.0 * f64::EPSILON * scale;
    if !(n_least * n_least >= floor && f_least * f_least >= floor && rounding * rounding >= floor) {
        return Ok(false);
    }
    // t2 1221zzRH: nor one whose coefficients' sums (up to four terms before their halving)
    // may overflow
    if scale > f64::MAX / 8.0 {
        return Ok(false);
    }
    // the rounding of a coefficient and of its halvings, against the products' size, and the
    // enclosures' reach into the dot and the cross
    let reach = (n_most * rf + f_most * rn + rn * rf) * (1.0 + 8.0 * f64::EPSILON);
    let err = rounding + reach;
    if !err.is_finite() {
        return Ok(false);
    }
    let dot = [n0.dot(f0), 0.5 * (n0.dot(f1) + n1.dot(f0)), n1.dot(f1)];
    let cross = [
        n0.cross(f0),
        (n0.cross(f1) + n1.cross(f0)) * 0.5,
        n1.cross(f1),
    ];
    let mut spans = vec![(dot, cross, 0_u32)];
    while let Some((d, c, depth)) = spans.pop() {
        budget.charge(1)?;
        // a coefficient not finite decides nothing (t2 1221zzRH)
        let finite = |v: Vec3| v.x.is_finite() && v.y.is_finite() && v.z.is_finite();
        if !(d.iter().all(|x| x.is_finite()) && c.iter().all(|&v| finite(v))) {
            return Ok(false);
        }
        // the span's ends are the fields' own values there
        for (dk, ck) in [(d[0], c[0]), (d[2], c[2])] {
            if !(dk > err) || length_up(ck) > allowed * dk + err {
                return Ok(false);
            }
        }
        let least = d[0].min(d[1]).min(d[2]) - err;
        // each component's largest coefficient bounds it on the span (the convex hull)
        let most = c
            .iter()
            .map(|v| Vec3::new(v.x.abs(), v.y.abs(), v.z.abs()))
            .fold(Vec3::new(0.0_f64, 0.0, 0.0), |m: Vec3, v| {
                Vec3::new(m.x.max(v.x), m.y.max(v.y), m.z.max(v.z))
            });
        let side = length_up(most) + err;
        if least > 0.0 && side <= allowed * least {
            continue;
        }
        if depth >= TURN_DEPTH {
            return Ok(false);
        }
        let mid = (d[0] + 2.0 * d[1] + d[2]) * 0.25;
        let cm = (c[0] + c[1] * 2.0 + c[2]) * 0.25;
        spans.push((
            [d[0], 0.5 * (d[0] + d[1]), mid],
            [c[0], (c[0] + c[1]) * 0.5, cm],
            depth + 1,
        ));
        spans.push((
            [mid, 0.5 * (d[1] + d[2]), d[2]],
            [cm, (c[1] + c[2]) * 0.5, c[2]],
            depth + 1,
        ));
    }
    Ok(true)
}

/// The stations an analytic rail is checked at against the traced one.
const CHECKS: usize = 9;

/// The share of each side an extent is widened by before a closed-form cut.
const PAD: f64 = 0.25;

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]
mod deferred_tests;
mod groups;
pub(crate) use groups::EndSlots;
mod other_way;
mod plane_side;
mod sampled;
mod turns_back;

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// One run's blend face: its surface, the two rails it meets its supports along, and how it
/// ends at each end of the run.
#[derive(Debug, Clone, PartialEq)]
pub struct BlendFace {
    pub(crate) edges: EdgePieces,
    pub(crate) surface: Surface,
    pub(crate) exact: Option<ExactRound>,
    /// The ball's radius where the face is a circle-section round of one constant radius
    /// ([`crate::turn::circle_of`]), its surface exact or a net (row `PF5402`).
    pub(crate) ball: Option<f64>,
    pub(crate) proof: Option<NetProof>,
    /// What the rails' bounds owe where they are sampled, not certified
    /// ([`BlendFace::sampled`]).
    pub(crate) sampled: Option<Basis>,
    pub(crate) rails: [FaceRail; 2],
    pub(crate) ends: [FaceEnd; 2],
    /// Per end, the rail that ends past its side edge's far end, where one does (the pin's
    /// #15767, [`crate::turned_back`]): that end is a [`FaceEnd::Cut`] whose rib runs to it.
    pub(crate) turned: [Option<crate::turned_back::TurnedBack>; 2],
    /// Per rail and end, the proof owed where that rail's end was found at samples (a
    /// [`Leave`] owing one, row `PF1144`) and its gap from the edge it ends on: the end's
    /// vertex records it. An end may owe proofs of several kinds, each once with its widest gap.
    pub(crate) ends_owed: EndSlots,
    /// Per end and rail, where a turn mitre's rail ends on the one vertex both rounds' rails
    /// share there: the vertex's place. On the side edge (row `PF1955`; the pin's
    /// `RailXEdgeuse` corner vertex, made by topology and placed at the rails' crossing with
    /// the side edge, `calc_rail_int_edgeuse`), set for sampled side rails, whose ends stand
    /// off the edge within their bounds, and for the second link's side rail where the two
    /// reach the edge apart within the pin's corner tolerance (row `PF4528`, the crossing then
    /// the first's); on a split of the shared support, for the second link's shared rail at a
    /// slight turn, whose rib ends on the first's (row `PF7802`)
    /// ([`crate::turn::net_mitre`]). Insert makes the vertex there and records each rail
    /// end's distance on it.
    pub(crate) meet: [[Option<Point3>; 2]; 2],
    /// Whether the face's parameter runs against its edge's own (row `PF2489`): a group's
    /// member read backwards on the joined spine its shared net is built on, its ends then in
    /// the spine's order, not its edge's. Insert turns the rails' uses that take its edge's
    /// place (or a far edge's read along its edge) the other way.
    pub(crate) against: bool,
    /// Per end, the group on one closed form the face runs on in across it ([`groups`]):
    /// `(chain, group)`. A planar group's members (row `PF2540`:
    /// [`Blend::exact`](scx_surface::blend::Blend::exact) proves each of a chain's faces on one
    /// pair of plane supports lies on one plane) name it at both ends; a round group's (row
    /// `PF7072`: closed forms of one point set on one pair of supports) at the ends toward a
    /// neighbour, so a ring keeps its split at a support's seam. Each member is built on the
    /// group's one surface, and insert merges the faces across their Join ribs by this key
    /// (keyed by construction, as a shared net is by its `Arc`).
    pub(crate) surface_group: [Option<(usize, usize)>; 2],
    /// How far, at most, the closed form the rails were traced on stands from the face's
    /// surface, its group's (row `PF7072`): what each rail's use on the face records. `0`
    /// where the surface is the face's own.
    pub(crate) moved: f64,
    /// Row `PF6113` (ruling D59, t2 1221zzNF): where a chamfer held from the edge
    /// ([`scx_surface::blend::Size::Chords`]) runs on past its spine's joint along the next link's edge, its
    /// section at each joint inside the face, in increasing spine parameter. The station plane
    /// turns at another rate either side of a joint where the spine's curvature jumps, so the
    /// face's normal turns across that section: insert splits the face there, the section one
    /// edge both pieces share (`Insert::split_at_joints`). Each with the face's edge's vertex
    /// the joint is at, where it is one of its ends (`None` for a joint further on).
    pub(crate) joints: Vec<(Option<VertexId>, Rib)>,
    /// With `joints`, each piece's own surface, in increasing spine parameter: the face's net
    /// over the piece's run alone ([`BlendNet::edited`], its spans kept), so no piece's net
    /// holds the joint's break inside it. Empty where `joints` is.
    pub(crate) pieces: Vec<Surface>,
    /// The held chamfer's spine joints one rail or both end before at an end left to the
    /// corner solve ([`FaceEnd::Corner`]): whether the section there cuts the face is told
    /// only once the corner has ended it ([`BlendFace::settled`], row `PF8804`).
    pub(crate) later: Vec<f64>,
}

impl BlendFace {
    /// Whether a held chamfer's face turns across its end section `rib`, on a net it shares with the
    /// face beyond (row `PF1992`): the net's normals on the two sides of the section part by more
    /// than `tol` over its length. Then the section is an edge between two faces, as at a joint
    /// inside one face ([`Self::joints`]); on any doubt it turns. `false` for any other face.
    ///
    /// # Errors
    ///
    /// A spent budget.
    pub(crate) fn turns_across(
        &self,
        rib: &Rib,
        tol: f64,
        budget: &mut Budget,
    ) -> Result<bool, Exhausted> {
        // what the net is of, not which debt its trace left: a held chamfer's sections
        let held = match &self.surface {
            Surface::Procedural(p) => match p.definition() {
                Definition::Blend(b) => {
                    let size = b.base().blend().size();
                    size.from_edge()
                }
                _ => false,
            },
            _ => false,
        };
        if !held {
            return Ok(false);
        }
        let [p, q] = [rib.over.min(), rib.over.max()].map(|t| rib.on_blend.point(t));
        let v = [p.y.min(q.y), p.y.max(q.y)];
        let sides = [Approach::Below, Approach::Above];
        let [Some(near), Some(far)] = sides.map(|s| ruled_normals(&self.surface, p.x, v, s)) else {
            return Ok(true);
        };
        let allowed = tol / near.len.max(far.len) * (1.0 - 4.0 * f64::EPSILON);
        Ok(!turn_within(near, far, allowed, budget)?)
    }

    /// What the face's net owes for a retry it took on the way: [`Owed::PinRetry`] where a
    /// walled net's plane foot took the pin's retry (RD80,
    /// [`scx_surface::blend::Blend::to_nurbs_walled`]); the caller holding `cx` notes it.
    #[must_use]
    pub(crate) fn net_retried(&self) -> Option<Owed> {
        match &self.surface {
            Surface::Procedural(p) => match p.definition() {
                Definition::Blend(b) => b.base().owed(),
                _ => None,
            },
            _ => None,
        }
    }

    /// The first edge the face rounds ([`EdgePieces::lead`]).
    #[must_use]
    pub const fn lead(&self) -> EdgeId {
        self.edges.lead()
    }

    /// Whether `edge` is one of the edges it runs over.
    #[must_use]
    pub fn covers(&self, edge: EdgeId) -> bool {
        self.edges.covers(edge)
    }

    /// The edges it runs over, first to last.
    #[must_use]
    pub const fn edges(&self) -> &EdgePieces {
        &self.edges
    }

    /// Its edge that ends at `v` ([`EdgePieces::at_vertex`]).
    pub(crate) fn at_vertex(&self, body: &Brep, v: VertexId) -> EdgeId {
        self.edges.at_vertex(body, v)
    }

    /// The face's surface, its normal continuing support 0's at the rail.
    #[must_use]
    pub const fn surface(&self) -> &Surface {
        &self.surface
    }

    /// The analytic round the surface is, where it is one.
    #[must_use]
    pub fn exact(&self) -> Option<ExactRound> {
        self.exact.clone()
    }

    /// The net's certificate, where the surface is the procedural blend (none for a round).
    #[must_use]
    pub const fn proof(&self) -> Option<NetProof> {
        self.proof
    }

    /// How far the face's net stands from the blend where a span of it is over its tolerance
    /// ([`scx_surface::blend::BlendNet::overrun`]).
    pub(crate) fn net_overrun(&self) -> Option<f64> {
        let Surface::Procedural(p) = &self.surface else {
            return None;
        };
        let Definition::Blend(b) = p.definition() else {
            return None;
        };
        b.base().overrun()
    }

    /// What the rails' bounds owe where they are sampled rather than certified: a net far
    /// out whose certificate stopped at the bisection floor (row `MR1z`,
    /// `Owed::FarNetSpan`), or one in place that stopped there with its sampled distance within
    /// the fit tolerance (the pin's #2406, `Owed::NetSpanFloor`), a run across its face's seam built by the pin's sampled fit
    /// (research 80 `SE1j`, `Owed::TraceAtSeam`) or traced sampled where its box test held
    /// the march (row `BB1b`, `Owed::TraceContraction`), as the [`Basis::Sampled`] the rails'
    /// uses record. `None` where certified.
    #[must_use]
    pub const fn sampled(&self) -> Option<Basis> {
        self.sampled
    }

    /// The rails, rail `j` on support `j` (the run's face `j`).
    #[must_use]
    pub const fn rails(&self) -> &[FaceRail; 2] {
        &self.rails
    }

    /// How the face ends at its run's start and end.
    #[must_use]
    pub const fn ends(&self) -> &[FaceEnd; 2] {
        &self.ends
    }
}

/// Where a blend face meets one support: the new boundary of both, by the spine parameter.
#[derive(Debug, Clone, PartialEq)]
pub struct FaceRail {
    pub(crate) face: FaceId,
    pub(crate) curve: Curve,
    pub(crate) over: Extent1d,
    pub(crate) on_blend: Curve2,
    pub(crate) on_support: Curve2,
    pub(crate) closed_form: bool,
    pub(crate) bound: Option<f64>,
    /// The rail stands at one point (row `BL31b`): its curve and pcurves are constant.
    pub(crate) pole: bool,
}

impl FaceRail {
    /// Whether the rail stands at one point, a pole of the round (row `BL31b`): its curve
    /// and pcurves are constant there.
    #[must_use]
    pub const fn is_pole(&self) -> bool {
        self.pole
    }

    /// The support face, trimmed on this rail.
    #[must_use]
    pub const fn face(&self) -> FaceId {
        self.face
    }

    /// The rail's 3-D curve, by the spine parameter.
    #[must_use]
    pub const fn curve(&self) -> &Curve {
        &self.curve
    }

    /// The run of spine parameters the rail spans.
    #[must_use]
    pub const fn over(&self) -> Extent1d {
        self.over
    }

    /// The rail's point at its face's end `k` (`0` the run's start: the rails run by the
    /// spine parameter). A face's end is read by its index, never as the rail end nearer a
    /// vertex: where the radius falls steeply toward the far end, or the piece is short
    /// against its radius, the far end can lie nearer (rows `PF2319`, `PF2334`).
    #[must_use]
    pub(crate) fn end_point(&self, k: usize) -> Point3 {
        self.curve.point(if k == 0 {
            self.over.min()
        } else {
            self.over.max()
        })
    }

    /// The pcurve on the blend face's surface, by the same parameter: the closed form on a
    /// round, the line `v = const` on a net. Either lifts onto [`FaceRail::curve`].
    #[must_use]
    pub const fn on_blend(&self) -> &Curve2 {
        &self.on_blend
    }

    /// The pcurve on the support, by the same parameter.
    #[must_use]
    pub const fn on_support(&self) -> &Curve2 {
        &self.on_support
    }

    /// Whether [`FaceRail::on_support`] is [`pcurve_of`]'s closed form of the curve (else it
    /// is the traced rail on a net, or the projection of an analytic rail).
    #[must_use]
    pub const fn closed_form(&self) -> bool {
        self.closed_form
    }

    /// The distance from the curve to the lift of the support's pcurve at the same parameter,
    /// to be read with [`BlendFace::sampled`]: where that is `None` a certified upper bound,
    /// else an estimate that owes what the basis names (under Prove itself certified, on a net
    /// that is not).
    ///
    /// `0` can mean "not measured": a closed form on a net that is not sampled states `0`, its
    /// use's gap being the insert's to measure. Otherwise a closed form gives `0` where it is
    /// on its curve to rounding, and its gap where it is only near it, on an analytic round or
    /// a sampled net (row PF6788); one lifted again where the rail was run on, its certified
    /// gap over the new span; a traced rail on a net, its bound plus the net's; a projection,
    /// its certified gap (row `EC2c`). `None` where the net is not certified.
    #[must_use]
    pub const fn bound(&self) -> Option<f64> {
        self.bound
    }
}

/// The box an end face's surface is continued over for a rib past the face (row `PT10c`), and
/// the surface the rib was made on (row PF6348). The face may take on another continuation
/// than the rib's, over a larger box where another rib grew the face too. Each is within a
/// certified bound of the surface's exact continuation ([`scx_surface::extend_ruling`]), so
/// within the two bounds' sum of the other.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Grown {
    /// The box.
    pub(crate) over: Extent2d,
    /// The rib was made on the face's own surface, read past its domain, not on that surface
    /// continued to `over` ([`scx_surface::extend_ruling`], as the face takes it).
    pub(crate) on_own: bool,
    /// The net was run on for the rib between ends on the face ([`crate::run_on`], row
    /// `PF6102`), not taken to a rail end past it (row `PT10c`): the face is then held to
    /// [`crate::run_on::one_sheet`].
    pub(crate) run_on: bool,
    /// The face goes on along its tangents past its old sides ([`crate::trace::ruled_over`]), as
    /// the blend beside it was traced on it, not by its own end pieces (issue 3695).
    pub(crate) straight: bool,
}

impl Grown {
    /// `own` continued over `to` as the face takes it: along its tangents where it is
    /// `straight`, else by its own end pieces ([`scx_surface::extend_ruling`]). `None` where it
    /// has no such continuation.
    pub(crate) fn surface(own: &Surface, to: Extent2d, straight: bool) -> Option<Surface> {
        match own {
            Surface::Nurbs(n) if straight => crate::trace::ruled_over(n, to)
                .ok()
                .map(|x| Surface::Nurbs(Arc::new(x))),
            _ => scx_surface::extend_ruling(own, to).ok().map(|x| x.0),
        }
    }

    /// How far the surface the rib was made on is, at most, from the one the face takes on,
    /// `own` continued to `to`: what the rib's bounds do not hold; infinite where a net's
    /// continuation has no bound. With `used`, the box the rib runs in, it is read there and not
    /// over the two boxes: a net run on far past a short last span is off by its rounding at its
    /// far side, and by next to none of it where the rib is (row PF9615). A procedural surface's
    /// carries none and adds none: a rib on one is marched, its accuracy sampled and owed.
    pub(crate) fn owed(&self, own: &Surface, to: Extent2d, used: Option<Extent2d>) -> f64 {
        if matches!(own, Surface::Procedural(_)) {
            return 0.0;
        }
        // two runs along the same tangents carry no bound of each other: they are taken over one
        // box ([`crate::turn::net_side_turn`]), or not at all
        if self.straight {
            return if self.over == to { 0.0 } else { f64::INFINITY };
        }
        let from = |b: Extent2d| match used {
            Some(used) => {
                scx_surface::extend_ruling_within_over(own, b, used).unwrap_or(f64::INFINITY)
            }
            None => Self::from_own(own, b),
        };
        if self.on_own {
            from(to)
        } else if self.over == to {
            0.0
        } else {
            round_up(from(self.over) + from(to))
        }
    }

    /// Whether a cut made so, in the box `used`, has no bound on a face whose `own` surface went on
    /// `straight`, along its tangents, or by its own end pieces: the cut was made on the other way, and past
    /// the face's old sides the two part. On the old face they are one (#4193).
    pub(crate) fn parts(&self, own: &Surface, straight: bool, used: Extent2d) -> bool {
        let Surface::Nurbs(n) = own else {
            return false;
        };
        let old = n.domain();
        self.straight != straight && old.union(used) != old
    }

    /// How far the net a face takes over `to` is, at most, from the exact continuation of `own`, its
    /// own; infinite where that has no bound.
    pub(crate) fn from_own(own: &Surface, to: Extent2d) -> f64 {
        let made = scx_surface::extend_ruling(own, to).ok();
        made.and_then(|x| x.1).unwrap_or(f64::INFINITY)
    }
}

/// `b`, the padded box of a cut between `feet`, within `d` along each direction the surface ends
/// in, where it repeats along the other and both feet are in `d`: they are past the face's box by a
/// turn, which the surface holds as it is. Padded past `d` it was run on over a sphere's net's poles
/// (row `PF6060`).
fn held_by_period(d: UvDomain, b: Extent2d, feet: [Point2; 2]) -> Extent2d {
    let inside = |d: ParamDomain, x: [f64; 2]| match d {
        ParamDomain::Bounded(e) => x.iter().all(|&x| e.min() <= x && x <= e.max()),
        _ => d.period().is_some(),
    };
    let repeats = d.u.period().is_some() || d.v.period().is_some();
    if !repeats || !inside(d.u, feet.map(|p| p.x)) || !inside(d.v, feet.map(|p| p.y)) {
        return b;
    }
    let cut = |d: ParamDomain, e: Extent1d| match d {
        ParamDomain::Bounded(x) => e.intersect(x).unwrap_or(e),
        _ => e,
    };
    Extent2d::from_intervals(cut(d.u, b.x_interval()), cut(d.v, b.y_interval()))
}

/// The box an end face takes its own surface over once a rib asks for `b`, `had` the box earlier
/// ribs grew it to: the box of both, so every cut on the face lies in its domain, where the
/// bounds of [`Grown::owed`] hold; `None` where `had` holds `b`, within the pin's `EFF_ZERO`.
/// The pin's (`add_extended_original_surface_with_map`, `fillet_corner/p1.rs`, row `PF4391`) is
/// `b` alone, the later one, where `had` does not hold it.
pub(crate) fn grown_box(b: Extent2d, had: Option<Extent2d>) -> Option<Extent2d> {
    let Some(had) = had else { return Some(b) };
    let tol = EFF_ZERO;
    let past = b.x_min() < had.x_min() - tol
        || b.y_min() < had.y_min() - tol
        || b.x_max() > had.x_max() + tol
        || b.y_max() > had.y_max() + tol;
    past.then(|| b.union(had))
}

/// How far a traced branch's pcurves on `surfaces` stand from its curve at most, by its
/// certificate `c`: the larger of the two residuals, and of a chart's gap where a pcurve is a
/// chart's inverse ([`Rib::stands`]).
pub(crate) fn traced_stands(surfaces: [&Surface; 2], c: &scx_ssi::general::Certificate) -> Length {
    let off = surfaces.into_iter().zip(c.on_surface).map(|(s, o)| {
        let on = match o {
            TracedOn::Within(w) => w.mm(),
            TracedOn::Exact => 0.0,
        };
        let chart = scx_brep::chart_gap(s, c.curve.to_surfaces()).map_or(0.0, Length::mm);
        on.max(chart)
    });
    Length::from_mm(off.fold(0.0, f64::max))
}

/// An end rib: the curve a blend face ends on, from rail 0's end to rail 1's (in either
/// order of its parameter).
#[derive(Debug, Clone, PartialEq)]
pub struct Rib {
    pub(crate) curve: Curve,
    pub(crate) over: Extent1d,
    pub(crate) on_blend: Curve2,
    pub(crate) on_face: Option<Curve2>,
    /// The record of a marched rib (row `BL7r`): its sampled accuracy, Sampled with the proof
    /// it owes, or, for a tangent end's rib whose gaps from both surfaces are proved, its
    /// certified [`Claim::CurveOnSurfaces`] (row `PF1001`); for a traced cut rib its
    /// certificate's bound, Certified (row `PF1568`), or Sampled owing [`Owed::ScxRetry`] where
    /// the tracing took its own retry (PF1216); `None` for a closed form's cut rib (exact).
    pub(crate) sampled: Option<Arc<Recorded>>,
    /// The box the end face's surface is continued over where the cut ran past the face
    /// (row `PT10c`): the face takes on the continued surface with this rib (an analytic one
    /// is its own continuation); `None` for a cut within the face.
    pub(crate) grown: Option<Grown>,
    /// A traced cut's pcurves' certified distance from its curve, the larger of the two
    /// (row `PF1562`): the general intersector's residual of each pcurve on its surface
    /// ([`scx_ssi::general::Certificate::on_surface`]), or for a chart's inverse the chart's
    /// gap of the curve's distance from the surface ([`scx_brep::chart_gap`]), as a
    /// Boolean's section records them (`QK3c`). Both of the rib's uses record it (01 §2.1:
    /// a form not exact on its surface carries a bound, even inside the resolution, so the
    /// volume closes the gap between the two faces). For a closed form that states its distance from the
    /// surfaces, the enclosed gaps of the pcurves written for it. `None` for an exact or marched rib.
    pub(crate) stands: Option<Length>,
    /// A tangent end's rib solved at the end surface's standoff `lambda0` from that end
    /// (`rib_march::Standoff`, the pin's `TangentEndRib::standoff`): its pcurve on the end
    /// face is up to `|lambda0|` off its curve, past the body's resolution where the standoff
    /// is, so both uses record the rib's sampled accuracy, which holds it. `None` otherwise.
    pub(crate) standoff: Option<f64>,
    /// Where a run-on's rib across the material it takes off turns its corner
    /// ([`crate::rib_march::Marched::corner`], row `PF4137`): its edge is split there, into the
    /// foot along the rail line and the cut. `None` otherwise.
    pub(crate) corner: Option<f64>,
}

impl Rib {
    /// The 3-D curve.
    #[must_use]
    pub const fn curve(&self) -> &Curve {
        &self.curve
    }

    /// Its parameter's span.
    #[must_use]
    pub const fn over(&self) -> Extent1d {
        self.over
    }

    /// Its pcurve on the blend face's surface.
    #[must_use]
    pub const fn on_blend(&self) -> &Curve2 {
        &self.on_blend
    }

    /// Its pcurve on the end face it cuts, for a [`FaceEnd::Cut`].
    #[must_use]
    pub const fn on_face(&self) -> Option<&Curve2> {
        self.on_face.as_ref()
    }
}

/// A spoke end's shape (row `BL35s`, [`FaceEnd::Cuts`]): the run-out rail, its support's
/// edge on the end face (which goes), that edge's far vertex, the end face's and the
/// support's next edges there and the face beyond them, and the rail's end.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Spoke(pub(crate) crate::runout::SpokeAt);

/// A crest end's cap (row `NG4`, [`FaceEnd::Crest`]): the run-out rail's support `support`,
/// its edge `edge` on the end face, which re-ends at `point` (`Q`, where it crosses the
/// section's plane), the cap's plane, its normal toward the round's empty side, with its
/// sides as a [`crate::corner::Cap`]'s, and the end face's crossing of the plane from `Q`.
#[derive(Debug, Clone, PartialEq)]
pub struct Crest {
    pub(crate) support: FaceId,
    pub(crate) edge: EdgeId,
    /// `edge` and the pieces that continue it across seams' vertices to `far`, which `point`
    /// was sought on (row PF4831, the pin's `side_edge_pieces`): `edge` alone where it
    /// continues across none, or the end faces no other.
    pub(crate) pieces: Vec<EdgeId>,
    /// The vertex the last of `pieces` ends at: where a crest end facing this one is.
    pub(crate) far: VertexId,
    /// The crossing D of the section and the end face.
    pub(crate) foot: Point3,
    pub(crate) point: Point3,
    pub(crate) plane: Surface,
    pub(crate) sides: [ShellId; 2],
    /// The end face's crossing of the plane from `point` to the section's foot on the face,
    /// its pcurves on the plane and on the face.
    pub(crate) side: Rib,
    /// The reach the cap's points were told apart with: the rib reach at the crest's station
    /// alone (row `PF1599`).
    pub(crate) reach: f64,
}

/// The lens past a chain's end (row `PF997`, [`FaceEnd::Lens`]): the end link's round, its
/// net over the link, on the near side of the end face. Its loop is the join's section
/// (the edge shared with the run before) and the end face's cut `cut` between the
/// section's two ends, round the tip.
#[derive(Debug, Clone, PartialEq)]
pub struct Lens {
    /// The end link.
    pub(crate) edge: EdgeId,
    /// The chain's end vertex, which goes with the link.
    pub(crate) end: VertexId,
    /// The end link's round, its normal continuing support 0's as the run before's does.
    pub(crate) surface: Surface,
    /// The end link's blend.
    pub(crate) blend: Blend,
    /// The end face's cut, its pcurves on the lens and on the end face.
    pub(crate) cut: Rib,
}

/// The pin's bevel gap at a side-face turn of two rounds whose side rails reach the sharp
/// edge apart (row `PF4342`, [`FaceEnd::SideCut`]'s `gap`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SideGap {
    /// The shallower round's side rail runs on past the sharp edge, by more than the zone,
    /// onto the side face's surface grown ([`Rib::grown`]); `at` is its end on the sharp
    /// edge. The gap between the run-on, the cut and the sharp edge is its own face on the
    /// grown surface (the pin's `bevel_gap_patch`), and the side face keeps its own surface
    /// and the sharp edge.
    Patch {
        /// The run-on rail's end on the sharp edge (the pin's `new_vert_s`).
        at: Point3,
    },
    /// The run-on is no longer than the zone: the gap is thinner than the resolution and
    /// goes (12-12 sub-resolution ruling, option A of row `PF4342`; the pin builds it, a
    /// sliver). The rail ends where it is, the side face takes the cut on its own surface,
    /// and the result records it ([`Removal::Collapsed`](scx_brep::op::Removal::Collapsed))
    /// with a warning on the side face.
    Gone {
        /// A bound on the gap's area, mm²: half the gap along the sharp edge times the run-on.
        area: f64,
    },
}

/// How a blend face ends at one end of its run.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum FaceEnd {
    /// The chain runs on (or the edge closes) at `vertex`: the section is shared with the
    /// next face.
    Join {
        /// The vertex.
        vertex: VertexId,
        /// The section.
        rib: Rib,
    },
    /// The chain ends on `face`: the round cut by its surface.
    Cut {
        /// The vertex.
        vertex: VertexId,
        /// The end face, trimmed on the rib too.
        face: FaceId,
        /// The cut.
        rib: Rib,
    },
    /// The chain ends on two end faces that meet along an edge (row `BL14h`): each rail
    /// leaves onto its own face, and the round cut by each face's surface runs from that
    /// rail's end to the point where the edge crosses the round, so the end is two ribs,
    /// from rail 0's end to rail 1's, each trimming its face, and the edge ends at their
    /// common point. Where the edge crosses the round at a rail's end (row `BL14j`), that
    /// rail's face is not cut: the end is the other face's one rib, from rail end to rail
    /// end. A rail run past its end face onto the face beyond (row `BL16-cove`) adds that
    /// face: three faces, two edges, the cut crossing each in turn.
    Cuts {
        /// The vertex.
        vertex: VertexId,
        /// The edges each next two `faces` share, each re-ended where it crosses the round.
        edges: Box<[EdgeId]>,
        /// The end faces in turn from rail 0's end to rail 1's (two, or three).
        faces: Box<[FaceId]>,
        /// The cuts in order from rail 0's end, each with its face (boxed: the ribs make
        /// the end larger than the others).
        cuts: Box<[(FaceId, Rib)]>,
        /// A spoke end (row `BL35s`): one end face `F` (both `faces`), a rail run out past
        /// its support's edge's far end, and `edges`' one that face's next edge there; the
        /// cut beyond it (the run-out rail's piece) is a new face on `F`'s surface facing
        /// the round. `None` for end faces in turn.
        spoke: Option<Spoke>,
    },
    /// A rail run out past the vertex that comes nearest its support's edge `e_k` on end
    /// face `face` short of it, where the edge dips away (row `NG4`, #23675, the pin's
    /// `cap_end_whose_rail_misses_side_edge`): the round ends at its section through that
    /// rail's end `T`, from `T` to `D`, where the section crosses `face`, and on `face`'s cut
    /// from `D` to the other rail's end. A cap face on the section's plane closes the round
    /// past the vertex, bounded by the section, the line from `T` to `Q` (where `e_k`
    /// crosses the plane, on the support) and the line from `Q` to `D` (on `face`). `ribs`
    /// is the cut, then the section (boxed: two ribs make the end larger than the others);
    /// the chain from rail 0's end runs the cut first where `cut_first`.
    Crest {
        /// The vertex.
        vertex: VertexId,
        /// The end face, cut.
        face: FaceId,
        /// The cut, then the section.
        ribs: Box<[Rib; 2]>,
        /// Whether rail 0's end is the cut's.
        cut_first: bool,
        /// The cap.
        crest: Box<Crest>,
    },
    /// The run before a chain's end link past the end (row `PF997`, the pin's
    /// `leaves_past_an_end`): both rails leave onto end face `face` before their join
    /// `vertex` with that link, and the round still dips below the face there. The end is the
    /// face's cut from rail 0's end to where it crosses the join's section, the section
    /// between the two crossings (shared with the lens) and the face's cut on to rail 1's
    /// end. The lens is the end link's round on the near side of the face: bounded by the
    /// section and the face's cut round its tip, it has no rails.
    Lens {
        /// The join with the end link.
        vertex: VertexId,
        /// The end face, which takes both cuts and the lens's.
        face: FaceId,
        /// The cut from rail 0's end, the section, the cut to rail 1's end (boxed: three
        /// ribs make the end larger than the others).
        ribs: Box<[Rib; 3]>,
        /// The lens.
        lens: Box<Lens>,
    },
    /// The corner step's (row `BL9`) or the overflow's (`BL16`): no rib here.
    Corner {
        /// The vertex.
        vertex: VertexId,
    },
    /// The chain ends where its edge runs on tangentially into an unasked sharp edge
    /// ([`EndKind::AtSmooth`], row `BL10`): the round stops at the plane through `vertex`
    /// square to the edge, its section there the rib, and the cap face between the rib and
    /// the vertex closes it. Also a free cap's end (row `BL14i`), on that plane or on the
    /// plane of an end face, the round cut by it the rib (row `PF922`).
    Capped {
        /// The vertex.
        vertex: VertexId,
        /// The section at the vertex.
        rib: Rib,
        /// The end face whose plane the cap was put on, which it is built into (row
        /// `PF934`): the end face of a cap on its plane (row `PF922`), or the cliff's end face
        /// of a free cap (row `PF923`). `None` for a cap whose plane no face gave.
        wall: Option<FaceId>,
    },
    /// The chain ends open at a sheet's free edges ([`EndKind::Open`], the pin's open corner,
    /// `#24959`): the round stops at the vertex's section, whose ends lie on the free edges
    /// there, or where the free edges leave that section, at the cut of the plane they lie on
    /// (row `BCE3-1`), and the rib stays a free edge of the round.
    Open {
        /// The vertex.
        vertex: VertexId,
        /// The section at the vertex.
        rib: Rib,
    },
    /// The round rolls on across a smooth seam of a support onto an earlier round (row
    /// `BL47b`): the section at the crossing, made at the chain's join `vertex`, shared by
    /// the run that ends there and the piece past it on the next link's supports.
    Seam {
        /// The join the piece runs on to.
        vertex: VertexId,
        /// The section at the crossing.
        rib: Rib,
    },
    /// A corner solved by [`blend`](crate::blend) (row `BL9`): the round ends on one of the
    /// corner's ribs, shared by every face at the corner that names the same `slot` (a
    /// mitre's two rounds, or a round and the ball at a three-round corner).
    Rounded {
        /// The vertex.
        vertex: VertexId,
        /// Which of the corner's ribs.
        slot: usize,
        /// The rib.
        rib: Rib,
    },
    /// A turn whose side rails reach the sharp edge apart (row `BL64a`, the pin's
    /// `FilletXSideFace`): the deeper round ends on the mitre it shares with the shallower
    /// one by `slot`, then on its cut by the shallower one's side face `face`, which takes
    /// that rib in its loop. Both chamfers of a turn that share no support end so (row
    /// `PF528`): each on the seam they share, then on its cut on one of the other's supports.
    /// `ribs` is the mitre, then the cut (boxed: two ribs make the end
    /// larger than the others); the chain from rail 0's end runs the cut first where
    /// `cut_first`.
    SideCut {
        /// The vertex.
        vertex: VertexId,
        /// The mitre's slot.
        slot: usize,
        /// The face cut: the shallower round's side face, or the other chamfer's support.
        face: FaceId,
        /// The mitre, then the cut.
        ribs: Box<[Rib; 2]>,
        /// Whether rail 0's end is the cut's.
        cut_first: bool,
        /// How far at most the cut stands from its pcurve on the blend face and from the one on
        /// `face`, for its two uses' records; `None` where the pcurve is a closed form.
        off: [Option<f64>; 2],
        /// The pin's bevel gap (row `PF4342`, `adjust_concave_corner_topology` and
        /// `create_corner_patch_nx2`'s `bevel_gap_patch`) between the shallower round's side
        /// rail run on past the sharp edge, the cut and the sharp edge ([`SideGap`]). `None`
        /// where the rail does not run on: `face` takes the cut in its loop.
        gap: Option<SideGap>,
    },
    /// A crossed turn whose side rails reach both sharp edges apart (the pin's
    /// `calc_rail_limited_fillet_pair`, #19144): the round deeper on both ends on the cut by
    /// the shallower round's side face beside one sharp edge, the mitre it shares with the
    /// shallower round by `slot`, and the cut by its side face beside the other. Each cut's
    /// face takes that rib in its loop, as [`FaceEnd::SideCut`]'s.
    SideCuts {
        /// The vertex.
        vertex: VertexId,
        /// The mitre's slot.
        slot: usize,
        /// The faces cut, the first's from rail 0's end.
        faces: [FaceId; 2],
        /// The cut from rail 0's end, the mitre, the cut to rail 1's end (boxed: three ribs
        /// make the end larger than the others).
        ribs: Box<[Rib; 3]>,
    },
    /// A chamfer mitred at a corner of three or more chamfers (row `BL22`): the face ends
    /// on a chain of straight ribs, from its rail 0's end to its rail 1's end, each shared
    /// with the chamfer across it (by `slot`, as for [`FaceEnd::Rounded`]); the chain's
    /// inner vertices lie on no support, but where a rib cuts one (`cuts`).
    Mitred {
        /// The vertex.
        vertex: VertexId,
        /// The ribs, from rail 0's end to rail 1's, each with its slot.
        ribs: Vec<(usize, Rib)>,
        /// The slots of the ribs that cut a support instead (a chamfer crossing a sharp edge
        /// onto a third support, row `PF1297`), each with that support: the rib is the
        /// support's too (its curve there in the rib's `on_face`), shared with no chamfer.
        cuts: Vec<(usize, FaceId)>,
    },
    /// Row PF5338: the run goes on past a valley's change-over its march passed: the face
    /// is the piece of the run on one side of it, and ends on its section at the station,
    /// from the ball's foot on the support that does not fold ([`ValleyLune::other`]) to its
    /// foot on this piece ([`ValleyLune::feet`]). The ball's lune between this piece's
    /// section and the next piece's is not built yet: insert refuses such an end.
    Valley {
        /// The ball's lune at the change-over.
        lune: ValleyLune,
        /// The change-over's spine parameter, the same at both pieces' ends: it names the
        /// lune.
        t: f64,
        /// The piece's section at its own station, where its sections pass through the
        /// ball's centre (row PF5338 s4d2: apart from `t` where the spine kinks at the fold),
        /// on this piece's net.
        rib: Rib,
        /// Row PF5338 s4e3: where an end's cap on a plane cuts the lune in part, the piece
        /// on the cap's side of the change-over, which keeps one rail (on the face beside
        /// this one in the run, its other rail wholly past the cap). Insert builds it, the lune
        /// and the sliver clipped and the cap's chain (s4e3b), or refuses by name outside that
        /// family ([`ValleyCap::Uninserted`]).
        cap: Option<Box<CapPiece>>,
    },
}

impl FaceEnd {
    /// The ribs this end is made of, none where it ends on no curve of its own.
    pub(crate) fn ribs_mut(&mut self) -> Vec<&mut Rib> {
        match self {
            Self::Cut { rib, .. } | Self::Rounded { rib, .. } | Self::Valley { rib, .. } => {
                vec![rib]
            }
            Self::Cuts { cuts, .. } => cuts.iter_mut().map(|(_, rib)| rib).collect(),
            Self::SideCut { ribs, .. } | Self::Crest { ribs, .. } => ribs.iter_mut().collect(),
            Self::SideCuts { ribs, .. } => ribs.iter_mut().collect(),
            Self::Lens { ribs, lens, .. } => ribs.iter_mut().chain([&mut lens.cut]).collect(),
            Self::Mitred { ribs, .. } => ribs.iter_mut().map(|(_, rib)| rib).collect(),
            Self::Join { .. }
            | Self::Corner { .. }
            | Self::Capped { .. }
            | Self::Open { .. }
            | Self::Seam { .. } => Vec::new(),
        }
    }

    /// Every rib an open chain's end stands on, whatever cuts it. None at a join of two faces, a
    /// corner's patch or a seam: the blend runs on there.
    pub(crate) fn last_ribs(&self) -> Vec<&Rib> {
        match self {
            Self::Cut { rib, .. }
            | Self::Rounded { rib, .. }
            | Self::Valley { rib, .. }
            | Self::Capped { rib, .. }
            | Self::Open { rib, .. } => vec![rib],
            Self::Cuts { cuts, .. } => cuts.iter().map(|(_, rib)| rib).collect(),
            Self::SideCut { ribs, .. } | Self::Crest { ribs, .. } => ribs.iter().collect(),
            Self::SideCuts { ribs, .. } | Self::Lens { ribs, .. } => ribs.iter().collect(),
            Self::Mitred { ribs, .. } => ribs.iter().map(|(_, rib)| rib).collect(),
            Self::Join { .. } | Self::Corner { .. } | Self::Seam { .. } => Vec::new(),
        }
    }

    /// How many ribs [`Self::last_ribs`] lists at most.
    pub(crate) fn rib_count(&self) -> usize {
        match self {
            Self::Cuts { cuts, .. } => cuts.len(),
            Self::Mitred { ribs, .. } => ribs.len(),
            _ => 3,
        }
    }

    /// Each cut of this end by an end face, with that face.
    pub(crate) fn cuts(&self) -> Vec<(FaceId, &Rib)> {
        match self {
            Self::Cut { face, rib, .. } => vec![(*face, rib)],
            Self::Cuts { cuts, .. } => cuts.iter().map(|(f, rib)| (*f, rib)).collect(),
            Self::SideCut { face, ribs, .. } => {
                let [_, cut] = &**ribs;
                vec![(*face, cut)]
            }
            Self::SideCuts { faces, ribs, .. } => {
                let ([f, g], [first, _, last]) = (*faces, &**ribs);
                vec![(f, first), (g, last)]
            }
            Self::Crest { face, ribs, .. } => {
                let [cut, _] = &**ribs;
                vec![(*face, cut)]
            }
            Self::Lens {
                face, ribs, lens, ..
            } => {
                let [first, _, last] = &**ribs;
                vec![(*face, first), (*face, &lens.cut), (*face, last)]
            }
            Self::Join { .. }
            | Self::Corner { .. }
            | Self::Capped { .. }
            | Self::Open { .. }
            | Self::Seam { .. }
            | Self::Rounded { .. }
            | Self::Mitred { .. }
            | Self::Valley { .. } => Vec::new(),
        }
    }

    /// Each face one of this end's cuts ran on past, with the box its surface was continued to
    /// for it ([`Rib::grown`]) and the cut.
    pub(crate) fn run_ons(&self) -> Vec<(FaceId, Extent2d, &Rib)> {
        (self.cuts().into_iter())
            .filter_map(|(f, rib)| rib.grown.map(|g| (f, g.over, rib)))
            .collect()
    }
}

/// Row PF5338 s4e3 (review-pf5338-capvalley-1218-response.md, construction steps 1-3): the
/// piece of a round split at a valley's change-over on the side of an end's cap on a plane
/// that cuts the valley's lune in part, where the cap keeps the lune's apex `w`
/// ([`ValleyLune::other`]) and the far piece's section whole and cuts this piece's section at
/// `a` (E10 and E7 on the folded block). The piece's rail on the support that folds lies
/// wholly past the cap, so the piece keeps one rail: its face is bounded by that rail from
/// the cap to `w`, its section's sub-arc from `w` to `a`, and the cap's cut of its net from
/// `a` back to the rail's end. The lune, clipped by the same plane (`clip`), shares `w` and
/// `a` with it; the cap's chain runs from the rail's end along `cut` to `a`, then along the
/// lune's cap arc. The rail's other support's rail is not extrapolated.
#[derive(Debug, Clone, PartialEq)]
pub struct CapPiece {
    /// The run's end whose cap cuts the lune.
    pub(crate) end: usize,
    /// The vertex the cap is at.
    pub(crate) vertex: Option<VertexId>,
    /// The cap's plane: a point on it and its normal out of the run.
    pub(crate) plane: (Point3, Vec3),
    /// The lune clipped by the cap's plane ([`ValleyLune::clip`]).
    pub(crate) clip: LuneClip,
    /// Which of the lune's sections is this piece's, the one the cap cuts.
    pub(crate) side: LuneSide,
    /// Where the cap's plane cuts this piece's section.
    pub(crate) a: Point3,
    /// The piece's net, its normal continuing support 0's at the rail as the face's does.
    pub(crate) surface: Surface,
    /// Which support the kept rail is on (the run's index).
    pub(crate) support: usize,
    /// The kept rail, from the cap to the piece's station.
    pub(crate) rail: FaceRail,
    /// The piece's section at its station from `w` to `a`.
    pub(crate) section: Rib,
    /// The cap's cut of the piece's net from the rail's end to `a`, on the cap's plane.
    pub(crate) cut: Rib,
    /// What the rail's bound owes where it is sampled ([`BlendFace::sampled`]).
    pub(crate) sampled: Option<Basis>,
    /// Row PF5338 s4e3c: where the cap cuts the far piece's section too (E134 on F21: the
    /// clipped lune a triangle at `w`, both sections cut, the base gone), the far piece's
    /// end at the change-over ([`FarCut`]).
    pub(crate) far: Option<FarCut>,
    /// Row PF5338 s4e3c-2: where the same cap cuts the lune of a further valley between this
    /// piece and the cap (F21's end 1: 15.67923, then 15.81116), this piece ends at that
    /// valley's change-over too: `rail` runs between the two stations, `cut` from the next
    /// valley's cut of this piece's section ([`NextValley`]) to `a`, and the piece past it is
    /// the next valley's own cap-side piece.
    pub(crate) next: Option<Box<NextValley>>,
}

/// Row PF5338 s4e3c-2: the next valley inside one cap past a [`CapPiece`] (toward the cap):
/// its lune clipped by the same cap, the piece's section at its station kept from its apex
/// to `b` (where the cap's plane cuts it), and the piece on the cap's side of it.
#[derive(Debug, Clone, PartialEq)]
pub struct NextValley {
    /// The change-over's spine parameter: it names the lune.
    pub(crate) t: f64,
    /// The ball's lune there.
    pub(crate) lune: ValleyLune,
    /// The lune clipped by the cap's plane.
    pub(crate) clip: LuneClip,
    /// Which of the lune's sections is the piece's (before it, the far side of the next).
    pub(crate) side: LuneSide,
    /// Where the cap's plane cuts that section.
    pub(crate) b: Point3,
    /// That section from the lune's apex to `b`, on the piece's net.
    pub(crate) section: Rib,
    /// D64 (mixed): where the two sections' cuts lie within the resolution of each other,
    /// the lune is not a face: both pieces share one section ending at one foot
    /// ([`SharedFoot`]).
    pub(crate) shared: Option<SharedFoot>,
    /// The piece on the cap's side of the next valley.
    pub(crate) piece: Box<CapPiece>,
}

/// D64 (mixed, coord/decisions/D64): a valley's lune clipped by a cap no wider than the
/// resolution where the cap cuts it (15.81116 on F21: its two sections' cuts 3.9e-6 apart,
/// 0.062 from the apex). The two pieces share one section from the apex, the cap-side
/// piece's ([`CapPiece::section`]), ending at one foot halfway between the two cuts; the
/// sliver of sphere between them goes, a sub-resolution removal.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SharedFoot {
    /// The merged foot: halfway between the two sections' cuts.
    pub(crate) at: Point3,
    /// How far each cut moves to it: half their distance. (No area is kept: half the
    /// distance times the section's chord underestimates the spherical sliver, t2 1218zu;
    /// the removal record takes its bound where it is made.)
    pub(crate) moved: f64,
}

impl FarCut {
    /// Where the cap's plane cuts the far piece's section.
    #[must_use]
    pub const fn b(&self) -> Point3 {
        self.b
    }

    /// The far piece's section from `w` to `b`.
    #[must_use]
    pub const fn section(&self) -> &Rib {
        &self.section
    }

    /// The cap's cut of the far piece's net from `b` to its rail's end on the cap.
    #[must_use]
    pub const fn cut(&self) -> &Rib {
        &self.cut
    }

    /// D64's shared foot, where the lune clipped is no wider than the resolution.
    #[must_use]
    pub const fn shared(&self) -> Option<&SharedFoot> {
        self.shared.as_ref()
    }
}

impl NextValley {
    /// The section of the piece before it from the lune's apex to [`NextValley::b`].
    #[must_use]
    pub const fn section(&self) -> &Rib {
        &self.section
    }

    /// The change-over's spine parameter.
    #[must_use]
    pub const fn t(&self) -> f64 {
        self.t
    }

    /// The piece on the cap's side of the next valley.
    #[must_use]
    pub fn piece(&self) -> &CapPiece {
        &self.piece
    }

    /// D64's shared foot, where the lune clipped is no wider than the resolution.
    #[must_use]
    pub const fn shared(&self) -> Option<&SharedFoot> {
        self.shared.as_ref()
    }

    /// Where the cap's plane cuts the section of the piece before it.
    #[must_use]
    pub const fn b(&self) -> Point3 {
        self.b
    }
}

impl SharedFoot {
    /// The merged foot.
    #[must_use]
    pub const fn at(&self) -> Point3 {
        self.at
    }

    /// How far each cut moves to the merged foot.
    #[must_use]
    pub const fn moved(&self) -> f64 {
        self.moved
    }
}

/// Row PF5338 s4e3c: the far piece's end where the cap cuts both sections of a valley's lune
/// (review-pf5338-capvalley-1218-response.md, E134): its section kept from `w` to `b`, where
/// the cap's plane cuts it, and the cap's cut of the far piece's net from `b` to its rail on
/// the support that folds, whose span starts on the cap past the change-over. The lune
/// clipped is the sphere's triangle `w`, `a`, `b`; the cap's chain runs from the kept rail's
/// end along [`CapPiece::cut`] to `a`, the cap arc to `b`, and this cut to the far rail's end.
#[derive(Debug, Clone, PartialEq)]
pub struct FarCut {
    /// Where the cap's plane cuts the far piece's section.
    pub(crate) b: Point3,
    /// The far piece's section from `w` to `b`.
    pub(crate) section: Rib,
    /// The cap's cut of the far piece's net from `b` to its rail's end on the cap.
    pub(crate) cut: Rib,
    /// D64 (mixed): where `b` and the cap-side piece's `a` lie within the resolution of each
    /// other, the lune is no face and the two pieces share one foot ([`SharedFoot`]).
    pub(crate) shared: Option<SharedFoot>,
}

impl CapPiece {
    /// Row PF5338 s4e3c: the far piece's end where the cap cuts both sections.
    #[must_use]
    pub const fn far(&self) -> Option<&FarCut> {
        self.far.as_ref()
    }

    /// Row PF5338 s4e3c-2: the next valley inside the same cap past this piece.
    #[must_use]
    pub fn next(&self) -> Option<&NextValley> {
        self.next.as_deref()
    }

    /// The run's end whose cap cuts the lune.
    #[must_use]
    pub const fn end(&self) -> usize {
        self.end
    }

    /// Where the cap's plane cuts the piece's section.
    #[must_use]
    pub const fn a(&self) -> Point3 {
        self.a
    }

    /// The lune clipped by the cap's plane.
    #[must_use]
    pub const fn clip(&self) -> &LuneClip {
        &self.clip
    }

    /// Which of the lune's sections is the piece's.
    #[must_use]
    pub const fn side(&self) -> LuneSide {
        self.side
    }

    /// The piece's net.
    #[must_use]
    pub const fn surface(&self) -> &Surface {
        &self.surface
    }

    /// Which support the kept rail is on.
    #[must_use]
    pub const fn support(&self) -> usize {
        self.support
    }

    /// The kept rail.
    #[must_use]
    pub const fn rail(&self) -> &FaceRail {
        &self.rail
    }

    /// The section's sub-arc from `w` to `a`.
    #[must_use]
    pub const fn section(&self) -> &Rib {
        &self.section
    }

    /// The cap's cut from the rail's end to `a`.
    #[must_use]
    pub const fn cut(&self) -> &Rib {
        &self.cut
    }
}

/// Why [`faces`] gives no geometry.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum GeomError {
    /// The plan has no chain at this index.
    NoChain {
        /// The index.
        chain: usize,
    },
    /// The chain has no trace: its round is off a face from the start (an overflow).
    NoTrace {
        /// The chain.
        chain: usize,
    },
    /// A face was built without the proof one of its rail ends owes: the body would claim that
    /// end proved. scx's own fault, never the ask's (row `PF6732`).
    DebtLost {
        /// The edge the face blends.
        edge: EdgeId,
    },
    /// A chamfer held from the edge turns back on itself just past the edge's end: its foot keeps its
    /// distance from an edge that bends as tightly as that, and runs back (row `PF14361`). Either no
    /// section gets past the end faces before it does, or the strip ends near there and the surface built
    /// for it, or a curve fitted to an edge of it, is not shown to pass the full check's tests. That
    /// does not say that no such chamfer exists: the exact one may still have room there.
    TurnsBack {
        /// The traced edge.
        edge: EdgeId,
    },
    /// A support has no implicit form and is neither NURBS nor procedural, so no certified
    /// trace gives its pcurves: they wait for the fitter (row `BL8n`'s open item; NURBS and
    /// procedural supports are built, row `PF1739`).
    NeedsFitter {
        /// The face.
        face: FaceId,
    },
    /// No piece of an end face's cut of the round runs between both rails' ends: a closed
    /// form that answers other than in pieces, a face without a uv box, or no piece through
    /// both (row `BL7n`).
    RibNeedsGeneral {
        /// The traced edge.
        edge: EdgeId,
        /// The end face.
        face: FaceId,
    },
    /// An end face whose cut runs past it (row `PT10c`) has an edge `other` at the round's
    /// end vertex that a rail end lies past the far end of: re-ended there, the edge would
    /// run on along the face's continued surface, which is not built. Decided before the
    /// cut, as insert's re-end would refuse it after.
    PastFace {
        /// The traced edge.
        edge: EdgeId,
        /// The end face.
        face: FaceId,
        /// The end face's edge the rail end lies past.
        other: EdgeId,
    },
    /// Where two end faces meet the round (row `BL14h`), their shared edge `other` does not
    /// cross it at one point, or crosses its continuation where a cut from there would cross
    /// a rail's kept run (row `PF820`).
    Crossing {
        /// The traced edge.
        edge: EdgeId,
        /// The edge the end faces share.
        other: EdgeId,
    },
    /// Whether the surface of the end face `face`, continued, holds `edge`, the other end face's
    /// side edge, is not decided ([`SurfaceError::Undecided`](scx_surface::SurfaceError::Undecided)),
    /// so neither is which face ends the blend (row `PF9162`).
    HoldUndecided {
        /// The end face.
        face: FaceId,
        /// The side edge.
        edge: EdgeId,
    },
    /// The general intersector cannot trace the round's cut by end face `face` (row
    /// `BL14h`): its typed cause.
    RibTrace {
        /// The traced edge.
        edge: EdgeId,
        /// The end face.
        face: FaceId,
        /// Why the intersector refused.
        cause: SsiError,
    },
    /// The rail on `face` leaves it before the cap at a smooth vertex (row `BL10`): the round
    /// overflows short of the vertex, the overflow rows' (`BL16`).
    CapShort {
        /// The traced edge.
        edge: EdgeId,
        /// The rail's face.
        face: FaceId,
    },
    /// The round along the edge ends at two plane end faces where neither side edge lies along
    /// the other's, and the plane of the squarer one, `face`, does not close it (row
    /// `PF922`): the rails do not both reach that plane on their faces and within the edge,
    /// or another face is in its way.
    EndPlane {
        /// The traced edge.
        edge: EdgeId,
        /// The end face.
        face: FaceId,
    },
    /// A closed edge's rail on `face` stops where its foot reaches the face's boundary with
    /// no edge across it to leave onto (the face's own seam): a rail that runs on across a
    /// seam of a NURBS support (its `uv` shifted by the closed direction's span) is not
    /// built (research 80, `BL45c`). Any edge's rail whose pcurve leaves the copies its
    /// support is unrolled into, by more than the tolerance or by a distance not bounded, is
    /// refused so too (row `PF7289`).
    AtSeam {
        /// The traced edge.
        edge: EdgeId,
        /// The rail's face.
        face: FaceId,
    },
    /// The chain's end link `edge` lies past the chain's end (row `PF997`): the run before it
    /// leaves across its supports' side edges at that end, onto `face`, and the end face's cut
    /// of the round runs across their join onto the end link's round. That lens is built only
    /// on an exact net with the join's section crossing `face` twice; otherwise (a run before
    /// on an exact round, a sampled or owed net, the section not crossing twice) this.
    PastEnd {
        /// The end link.
        edge: EdgeId,
        /// The end face.
        face: FaceId,
    },
    /// A rail that runs out at an end face (row `BL35`) does not cross its support's edge on
    /// `face`, or crosses it beyond the edge's end ([`crate::runout`]).
    RunOut {
        /// The traced edge.
        edge: EdgeId,
        /// The end face.
        face: FaceId,
        /// The end vertex whose rail it is; `None` where the refusal is not one end's.
        end: Option<VertexId>,
    },
    /// Where a rail that runs out at an end face ends was not told: the search along its support's edge on
    /// `face` could not finish. Nothing is known of a crossing there, or of none, so the blend is declined and
    /// no other route is tried after it: one could run on past an end nobody saw.
    EndUnread {
        /// The traced edge.
        edge: EdgeId,
        /// The end face.
        face: FaceId,
        /// The end vertex whose rail it is.
        end: VertexId,
    },
    /// A run-out rail comes nearest its support's edge on end face `face` short of it by
    /// `gap`, too little for the crest's cap (row `NG4`) to have any thickness: a radius
    /// below `fits` reaches the edge (the pin's `describe_end_edge_grazing_rail`).
    Grazes {
        /// The traced edge.
        edge: EdgeId,
        /// The end face.
        face: FaceId,
        /// How far the edge stays from the rail, mm.
        gap: f64,
        /// The radius below which the rail reaches the edge, mm.
        fits: f64,
    },
    /// A rail of the round leaves its support `face` partway along the run, short of the end
    /// face, across a smooth seam onto the face beyond (its fence's crossing, row `PF1143`):
    /// the round runs off its face before its end face, and a cut of the end face would not
    /// be the material's.
    MidRun {
        /// The traced edge.
        edge: EdgeId,
        /// The support the rail leaves.
        face: FaceId,
    },
    /// At an open end ([`EndKind::Open`]) a rail's point at the vertex's section is not on a
    /// free edge of its support there, and the free edges lie on no one plane whose cut of the
    /// round would end it ([`crate::corner::open_cut`]): the end between them (the pin's
    /// interpolated end curve) is not built.
    OpenOffSection {
        /// The traced edge.
        edge: EdgeId,
        /// The open end's vertex.
        vertex: VertexId,
    },
    /// At an End on the plane end face `face`, a rail of the edge's round reaches that face
    /// from its far side, the side away from the edge: the round runs past the end face
    /// before its cut ends it, so the region its rails bound on the support reaches past the
    /// end and the round would cut into the faces beyond (row `PF2332`; scx's cause where the
    /// pin's trim leaks, `TrimLoopDoesNotSeparate`, #10876's ledge).
    RailPastEndFace {
        /// The traced edge.
        edge: EdgeId,
        /// The end face.
        face: FaceId,
    },
    /// The two ends of a fill along an arc cross before its outer foot: the planes that cut it, a
    /// side face's carried out or the square one of a smooth end, meet nearer the arc than the
    /// blend reaches, and leave a rail of `left` between them, no longer than the part resolves
    /// (row `PF8781`, `own_turn::ends_cross`). Told before any end is searched.
    EndsCross {
        /// The traced edge.
        edge: EdgeId,
        /// The rail left, mm; negative where the ends have passed each other. 0 where they cross
        /// between the rails or one passes the other beside the blend, and each rail has its length
        /// (`ends_clear`).
        left: f64,
        /// The blend's size, mm (the larger of two distances).
        size: f64,
        /// The largest such size whose rail the part resolves, mm. 0 where none is named: the
        /// blend was built at it and refused (`insert::blend_with`, row `PF3343`).
        fits: f64,
    },
    /// A run-out rail crosses no point of its support's edge on end face `face`: it runs
    /// past that side edge's far end onto the faces beyond, as only a radius below `fits`
    /// does not (the pin's `refuse_end_past_side_edge`, [`crate::runout`]).
    PastSideEdge {
        /// The traced edge.
        edge: EdgeId,
        /// The end face.
        face: FaceId,
        /// The size below which the rail reaches the side edge, mm: a round's radius, an
        /// equal chamfer's distance (named so by [`crate::insert`]). 0 where none is named: the
        /// blend was built at it and refused (`insert::blend_with`, row `PF3343`).
        fits: f64,
        /// The end vertex whose rail it is.
        end: VertexId,
    },
    /// A concave round's run-out rail crosses no point of its support's side edge on end
    /// face `face`, an edge of the other convexity: the rail passes over it and the round
    /// would run on past the end face, adding material over it. Only a radius below `fits`
    /// still ends on that edge (the pin's `refuse_end_overflowing_side_edge`,
    /// [`crate::runout`]).
    OverflowsSideEdge {
        /// The traced edge.
        edge: EdgeId,
        /// The end face.
        face: FaceId,
        /// The radius below which the rail ends on the side edge, mm. 0 where none is named: the
        /// blend was built at it and refused (`insert::blend_with`, row `PF3343`).
        fits: f64,
    },
    /// A run-out rail does not reach end face `face`'s surface: the face falls away under
    /// the round, which would run on past it, and only a radius below `fits` ends on it
    /// (the pin's `largest_ball_ending_on_end_face`, SolidCraft #19454).
    PassesOverEndFace {
        /// The traced edge.
        edge: EdgeId,
        /// The end face.
        face: FaceId,
        /// The radius below which the rail ends on the face, mm. 0 where none is named: the
        /// blend was built at it and refused (`insert::blend_with`, row `PF3343`).
        fits: f64,
    },
    /// A round whose rail stands at a pole (row `BL31b`) ends other than at a join or a
    /// corner: that end has no closed form here.
    PoleEnd {
        /// The traced edge.
        edge: EdgeId,
        /// The end's vertex.
        vertex: VertexId,
    },
    /// The roll-on piece past a smooth seam (row `BL47b`) is not traced: its typed cause,
    /// [`crate::TraceError::RollOn`] where the march does not reach the join on the next
    /// link's supports. Also [`crate::TraceError::Undecided`] where a blend as wide as its face
    /// is not shown to stop short of the face's far end (row `PF8754`).
    RollOn {
        /// Why the piece is not traced.
        cause: crate::TraceError,
    },
    /// The rail on `face`'s neighbour leaves it across a same-surface edge at a plain join
    /// (row `BL9o`) and its cells do not prove it runs on in `face` to the join.
    HandOff {
        /// The traced edge.
        edge: EdgeId,
        /// The face across.
        face: FaceId,
    },
    /// The march toward the join at `vertex` ended at the boundary hit (row PF5642,
    /// [`crate::trace::Run::handed`]): a rail that left its face met its support's extended
    /// domain short of the join, and no roll-on past that rail's exit across a smooth seam
    /// carries the run on to the join.
    HandedShort {
        /// The traced edge.
        edge: EdgeId,
        /// The join's vertex.
        vertex: VertexId,
    },
    /// The tolerance is not finite and above zero, or a march's gap from its surfaces is
    /// not an accuracy (not finite and at least zero).
    Tolerance,
    /// A rolling ball of varying radius closed on itself, or not cut by end faces or a smooth
    /// vertex's cap at each end (research 80 rows `BL56c`, `BL7n-b`, `PF1092`): the envelope's joins and corners
    /// are not built.
    RollingBallLaw {
        /// The traced edge.
        edge: EdgeId,
    },
    /// The rails' runs leave no width.
    Empty {
        /// The traced edge.
        edge: EdgeId,
    },
    /// The net of a blend that is no round is refused.
    Net {
        /// The traced edge.
        edge: EdgeId,
        /// The cause.
        cause: NetError,
    },
    /// Row PF5338: the net runs over a valley's change-over its trace passed, the step there
    /// over the tolerance on the far piece (`Run::valleys`): the ball's lune
    /// between the two pieces' rounds is not built yet, so the net is refused as the pin's
    /// Defect at a valley, over the parameters from the least such station to the greatest
    /// ([`RailError::KnotLine`]).
    Valley {
        /// The traced edge.
        edge: EdgeId,
        /// The cause.
        cause: RailError,
    },
    /// Row PF5338 s4e2: a valley's change-over inside the face whose lune an end's cap does
    /// not settle (review-pf5338-capvalley-1218-response.md): the cap cuts the lune in part,
    /// whose clipped lune, cap chain and one-rail pieces are not built yet, or nothing
    /// decides it ([`ValleyCap`]). A lune the cap keeps whole splits the face as one inside
    /// the run; one it removes whole leaves no face on its side of the change-over.
    ValleyInCap {
        /// The traced edge.
        edge: EdgeId,
        /// The change-over's spine parameter.
        t: f64,
        /// The run's end whose cap it is inside (the nearer by the rails where no cap's plane
        /// reached it).
        end: usize,
        /// Why.
        cause: ValleyCap,
    },
    /// The net's procedural surface is refused.
    Surface {
        /// The traced edge.
        edge: EdgeId,
        /// The cause.
        cause: ProceduralError,
    },
    /// The net cannot be turned to agree with support 0, or a row of it cannot be read.
    Orient {
        /// The traced edge.
        edge: EdgeId,
    },
    /// A station of the section is not found.
    Station {
        /// The traced edge.
        edge: EdgeId,
        /// The cause.
        cause: StationError,
    },
    /// An analytic rail with no closed-form pcurve on its support is not proved to lie on
    /// it within `reach`, the traced bound plus the tolerance (row `EC2c`): its projection's
    /// certified gap does not come within it.
    RailOff {
        /// The traced edge.
        edge: EdgeId,
        /// The support face.
        face: FaceId,
        /// The reach the rail must lie within, mm.
        reach: f64,
        /// The certified lower bound on the gap reached, where the search gave one.
        at_least: Option<f64>,
    },
    /// A held chamfer's spine joint whose section meets the face's end section at one rail's
    /// corner only (row PF6113, t2 1221zzOZ): one foot within `COINCIDE` tolerances of its own
    /// rail's corner, the other apart from its rail's same corner. The section is neither the
    /// end's boundary nor clear of it, and a rib sharing that corner's vertex is not built. So
    /// too where which rail or which end a foot is at is not told (t2 1221zzQH).
    JointAtOneFoot {
        /// The traced edge.
        edge: EdgeId,
        /// The joint's spine parameter.
        at: f64,
    },
    /// A held chamfer's spine joint past the end of one of its rails, whose section does not
    /// cross the face's end cut at one point (row PF1992): where the section starts on the
    /// face is not told. So too where the corner solve ended the face there and the section is
    /// not shown to lie off it (row PF8804).
    JointPastRail {
        /// The traced edge.
        edge: EdgeId,
        /// The joint's spine parameter.
        at: f64,
    },
    /// A pcurve on the round or on an end face is refused.
    Pcurve {
        /// The traced edge.
        edge: EdgeId,
        /// The cause.
        cause: PcurveError,
    },
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The read was stopped.
    Stopped,
    /// A foot the step needs was not read: its inversion failed for a cause other than the
    /// budget or a stop, which is not "no foot" (row `PF1555`).
    Foot(crate::Unread),
}

impl GeomError {
    /// The same refusal with the asked edge it names as `to` gives it: the edge of a body made for
    /// the blend as the picked edge it is a piece of.
    #[must_use]
    pub(crate) fn on(mut self, to: &dyn Fn(EdgeId) -> EdgeId) -> Self {
        if let Self::DebtLost { edge, .. }
        | Self::RibNeedsGeneral { edge, .. }
        | Self::TurnsBack { edge }
        | Self::PastFace { edge, .. }
        | Self::Crossing { edge, .. }
        | Self::RibTrace { edge, .. }
        | Self::CapShort { edge, .. }
        | Self::EndPlane { edge, .. }
        | Self::AtSeam { edge, .. }
        | Self::PastEnd { edge, .. }
        | Self::RunOut { edge, .. }
        | Self::EndUnread { edge, .. }
        | Self::Grazes { edge, .. }
        | Self::MidRun { edge, .. }
        | Self::OpenOffSection { edge, .. }
        | Self::RailPastEndFace { edge, .. }
        | Self::EndsCross { edge, .. }
        | Self::PastSideEdge { edge, .. }
        | Self::OverflowsSideEdge { edge, .. }
        | Self::PassesOverEndFace { edge, .. }
        | Self::PoleEnd { edge, .. }
        | Self::HandOff { edge, .. }
        | Self::HandedShort { edge, .. }
        | Self::RollingBallLaw { edge, .. }
        | Self::Empty { edge, .. }
        | Self::Net { edge, .. }
        | Self::Valley { edge, .. }
        | Self::ValleyInCap { edge, .. }
        | Self::Surface { edge, .. }
        | Self::Orient { edge, .. }
        | Self::Station { edge, .. }
        | Self::RailOff { edge, .. }
        | Self::JointAtOneFoot { edge, .. }
        | Self::JointPastRail { edge, .. }
        | Self::HoldUndecided { edge, .. }
        | Self::Pcurve { edge, .. } = &mut self
        {
            *edge = to(*edge);
        }
        if let Self::PastFace { other, .. } | Self::Crossing { other, .. } = &mut self {
            *other = to(*other);
        }
        if let Self::RollOn { cause } = &mut self {
            *cause = cause.on(to);
        }
        self
    }
}

impl GeomError {
    /// The kind (07 §6).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NoChain { .. }
            | Self::NoTrace { .. }
            | Self::Tolerance
            | Self::Empty { .. }
            | Self::Grazes { .. }
            | Self::TurnsBack { .. }
            | Self::MidRun { .. }
            | Self::EndsCross { .. }
            | Self::PastSideEdge { .. }
            | Self::RailPastEndFace { .. }
            | Self::OverflowsSideEdge { .. }
            | Self::PassesOverEndFace { .. } => ErrorKind::Refused,
            Self::NeedsFitter { .. }
            | Self::OpenOffSection { .. }
            | Self::RibNeedsGeneral { .. }
            | Self::RibTrace { .. }
            | Self::PastFace { .. }
            | Self::Crossing { .. }
            | Self::HoldUndecided { .. }
            | Self::CapShort { .. }
            | Self::EndPlane { .. }
            | Self::AtSeam { .. }
            | Self::PastEnd { .. }
            | Self::RunOut { .. }
            | Self::EndUnread { .. }
            | Self::PoleEnd { .. }
            | Self::HandOff { .. }
            | Self::HandedShort { .. }
            | Self::RollingBallLaw { .. }
            | Self::Net { .. }
            | Self::Surface { .. }
            | Self::Orient { .. }
            | Self::Station { .. }
            | Self::ValleyInCap { .. }
            | Self::RailOff { .. }
            | Self::JointAtOneFoot { .. }
            | Self::JointPastRail { .. }
            | Self::Pcurve { .. } => ErrorKind::Unsupported,
            Self::DebtLost { .. } => ErrorKind::Defect,
            Self::RollOn { cause } => cause.kind(),
            Self::Valley { cause, .. } => cause.kind(),
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
            Self::Foot(cause) => cause.kind(),
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoChain { .. } => "geom_no_chain",
            Self::NoTrace { .. } => "geom_no_trace",
            Self::DebtLost { .. } => "geom_debt_lost",
            Self::NeedsFitter { .. } => "geom_needs_fitter",
            Self::RibNeedsGeneral { .. } => "geom_rib_needs_general",
            Self::RibTrace { .. } => "geom_rib_trace",
            Self::PastFace { .. } => "geom_past_face",
            Self::MidRun { .. } => "geom_mid_run",
            Self::OpenOffSection { .. } => "geom_open_off_section",
            Self::Crossing { .. } => "geom_crossing",
            Self::HoldUndecided { .. } => "geom_hold_undecided",
            Self::CapShort { .. } => "geom_cap_short",
            Self::EndPlane { .. } => "geom_end_plane",
            Self::AtSeam { .. } => "geom_rail_at_seam",
            Self::PastEnd { .. } => "geom_past_end",
            Self::RunOut { .. } => "geom_run_out",
            Self::EndUnread { .. } => "geom_end_unread",
            Self::Grazes { .. } => "geom_grazes",
            Self::TurnsBack { .. } => "geom_turns_back",
            Self::EndsCross { .. } => "geom_ends_cross",
            Self::PastSideEdge { .. } => "geom_past_side_edge",
            Self::RailPastEndFace { .. } => "geom_rail_past_end_face",
            Self::OverflowsSideEdge { .. } => "geom_overflows_side_edge",
            Self::PassesOverEndFace { .. } => "geom_passes_over_end_face",
            Self::PoleEnd { .. } => "geom_pole_end",
            Self::HandOff { .. } => "geom_hand_off",
            Self::HandedShort { .. } => "geom_handed_short",
            Self::RollingBallLaw { .. } => "geom_rolling_ball_law",
            Self::Tolerance => "geom_tolerance",
            Self::Empty { .. } => "geom_empty",
            Self::Net { .. } => "geom_net",
            Self::Surface { .. } => "geom_surface",
            Self::Orient { .. } => "geom_orient",
            Self::Station { .. } => "geom_station",
            Self::ValleyInCap { .. } => "geom_valley_in_cap",
            Self::RailOff { .. } => "geom_rail_off",
            Self::JointAtOneFoot { .. } => "geom_joint_at_one_foot",
            Self::JointPastRail { .. } => "geom_joint_past_rail",
            Self::Pcurve { .. } => "geom_pcurve",
            Self::RollOn { cause } => cause.name(),
            Self::Valley { cause, .. } => cause.name(),
            Self::Exhausted(_) => "geom_exhausted",
            Self::Stopped => "geom_stopped",
            Self::Foot(_) => "geom_foot",
        }
    }
}

impl fmt::Display for GeomError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoChain { chain } => write!(f, "the plan has no chain {chain}"),
            Self::NoTrace { chain } => write!(f, "chain {chain} has no trace"),
            Self::DebtLost { .. } => write!(
                f,
                "a blend face was built without the mark for a proof one of its ends still owes"
            ),
            Self::NeedsFitter { .. } => write!(
                f,
                "the support face is procedural: row BL8n's pcurves by the fitter"
            ),
            Self::RibNeedsGeneral { .. } => write!(
                f,
                "the round along the edge has no closed-form cut by the end face: \
                 row BL7n's intersector"
            ),
            // row PF7374: the end face is the general intersector's operand 1; what it is, not
            // its place in that call
            Self::RibTrace {
                cause: SsiError::Procedural { operand: 1 },
                ..
            } => write!(
                f,
                "the round along the edge ends at a face it cannot be cut by yet: a swept, \
                 offset or blended face with no closed form"
            ),
            Self::RibTrace { cause, .. } => write!(
                f,
                "the round along the edge has no traced cut by the end face: {cause}"
            ),
            Self::OpenOffSection { .. } => write!(
                f,
                "a rail of the round along the edge ends off the free edges at its open end: \
                 the end between them is not built"
            ),
            Self::MidRun { .. } => write!(
                f,
                "a rail of the round along the edge leaves its face partway along, across a \
                 smooth seam short of the end face: the end is not built"
            ),
            Self::PastFace { .. } => write!(
                f,
                "a rail end of the round along the edge lies past the far end of the end \
                 face's other edge: the cut past the face is not built"
            ),
            Self::HoldUndecided { .. } => write!(
                f,
                "whether an end face's surface holds the other end face's side edge is not \
                 decided (row PF9162)"
            ),
            Self::Crossing { .. } => write!(
                f,
                "the end faces' shared edge does not cross the round along the edge \
                 at one point"
            ),
            Self::CapShort { .. } => write!(
                f,
                "the rail along the edge leaves the face before the cap at the \
                 smooth vertex: row BL16's overflow"
            ),
            Self::EndPlane { .. } => write!(
                f,
                "the plane of the squarer end face does not close the round along the edge: \
                 a rail does not reach it on its face, or a face is in its way"
            ),
            Self::AtSeam { .. } => write!(
                f,
                "the rail along the edge does not run on across the face's seam"
            ),
            Self::PastEnd { .. } => write!(
                f,
                "the round runs past the chain's end, where the end face cuts it across the \
                 join onto the end link's round, and that lens could not be built (row PF997)"
            ),
            Self::RunOut { .. } => write!(
                f,
                "the rail along the edge that runs out does not cross its support's edge \
                 on the end face (row BL35)"
            ),
            Self::EndUnread { .. } => write!(
                f,
                "where the rail along the edge ends on the end face was not told: the search along its \
                 support's edge there could not finish"
            ),
            Self::TurnsBack { .. } => f.write_str(
                "the chamfer's edge turns back on itself close to the end of the part, and the surface or \
                 an edge fitted there is not shown to be sound; a smaller chamfer may build",
            ),
            Self::Grazes { gap, fits, .. } if *fits > 0.0 => write!(
                f,
                "the end face's edge comes within {gap:e} mm of the rail along the edge \
                 without reaching it, too close for the round's end cap to have any \
                 thickness: a radius below {fits:e} mm reaches it"
            ),
            Self::Grazes { gap, .. } => write!(
                f,
                "the end face's edge comes within {gap:e} mm of the rail along the edge \
                 without reaching it, too close for the round's end cap to have any \
                 thickness; no size shown to build is named"
            ),
            Self::RailPastEndFace { .. } => f.write_str(
                "a rail of the round reaches the end face from its far side: the round runs \
                 past the end face before it ends there, into the faces beyond",
            ),
            Self::EndsCross { fits, .. } => {
                f.write_str(
                    "the faces beside the edge's two ends cut the blend off before it reaches its \
                     full width: carried out, they meet nearer the edge than its outer side",
                )?;
                if *fits > 0.0 {
                    write!(f, "; a size of at most {fits} leaves it a side")
                } else {
                    f.write_str("; no size shown to build is named")
                }
            }
            Self::PastSideEdge { fits, .. } if *fits > 0.0 => write!(
                f,
                "the rail along the edge runs past the end of its side edge on the end face, \
                 onto the faces beyond: a size below {fits:e} mm fits"
            ),
            Self::PastSideEdge { .. } => f.write_str(
                "the rail along the edge runs past the end of its side edge on the end face, \
                 onto the faces beyond; no size shown to build is named",
            ),
            Self::OverflowsSideEdge { fits, .. } if *fits > 0.0 => write!(
                f,
                "the rail along the edge passes over its side edge on the end face, an edge \
                 of the other convexity, and the round would run on past that face: a radius \
                 below {fits:e} mm fits"
            ),
            Self::OverflowsSideEdge { .. } => f.write_str(
                "the rail along the edge passes over its side edge on the end face, an edge \
                 of the other convexity, and the round would run on past that face; no size shown to build is named",
            ),
            Self::PassesOverEndFace { fits, .. } if *fits > 0.0 => write!(
                f,
                "the rail along the edge passes over the end face, which falls away under the \
                 round: a radius below {fits:e} mm fits"
            ),
            Self::PassesOverEndFace { .. } => f.write_str(
                "the rail along the edge passes over the end face, which falls away under the \
                 round; no size shown to build is named",
            ),
            Self::RollOn { cause } => write!(f, "{cause}"),
            Self::HandOff { .. } => write!(
                f,
                "the round along the edge is not proved to run on in the face to its join"
            ),
            Self::HandedShort { .. } => write!(
                f,
                "the round along the edge leaves its face and meets the end of the surface \
                 beyond before its join, with nothing to carry it on to the join"
            ),
            Self::PoleEnd { .. } => write!(
                f,
                "the round along the edge stands at a pole and ends at the vertex \
                 other than at a join or a corner"
            ),
            Self::RollingBallLaw { .. } => write!(
                f,
                "the rolling ball of varying radius along the edge is built only open \
                 and cut by an end face at each end (rows BL56c, PF1092)"
            ),
            Self::Tolerance => write!(f, "the tolerance is not finite and above zero"),
            Self::Empty { .. } => write!(f, "the rails along the edge span nothing"),
            Self::Net { cause, .. } => write!(f, "the net along the edge: {cause}"),
            Self::Valley { cause, .. } => write!(
                f,
                "the round along the edge at a valley (its lune is not built): {cause}"
            ),
            Self::ValleyInCap { t, end, cause, .. } => write!(
                f,
                "the round along the edge at a valley at {t} inside the cap at end {end}: {cause}"
            ),
            Self::Surface { cause, .. } => {
                write!(f, "the blend surface along the edge: {cause}")
            }
            Self::Orient { .. } => {
                write!(f, "the blend surface along the edge has no normal or row")
            }
            Self::Station { cause, .. } => write!(f, "along the edge: {cause}"),
            Self::RailOff {
                reach, at_least, ..
            } => {
                write!(
                    f,
                    "the rail along the edge is not proved to lie on the support face \
                     within {reach:e} mm"
                )?;
                match at_least {
                    Some(g) => write!(f, " (its gap is at least {g:e} mm)"),
                    None => Ok(()),
                }
            }
            Self::JointPastRail { at, .. } => write!(
                f,
                "the held chamfer's section at its spine joint {at}, past one rail's end, does \
                 not cross the face's end cut at one point, or may still cut the face its \
                 corner leaves"
            ),
            Self::JointAtOneFoot { at, .. } => write!(
                f,
                "the held chamfer's section at its spine joint {at} meets the face's end at one \
                 rail's corner only: a rib from that corner's vertex is not built"
            ),
            Self::Pcurve { cause, .. } => write!(f, "along the edge: {cause}"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => write!(f, "the blend geometry was stopped"),
            Self::Foot(cause) => write!(f, "{cause} (row PF1555)"),
        }
    }
}

impl std::error::Error for GeomError {}

impl From<Exhausted> for GeomError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<scx_surface::one_to_one::Halted> for GeomError {
    fn from(e: scx_surface::one_to_one::Halted) -> Self {
        match e {
            scx_surface::one_to_one::Halted::Exhausted(x) => Self::Exhausted(x),
            scx_surface::one_to_one::Halted::Stopped => Self::Stopped,
        }
    }
}

impl From<crate::flat::Halt> for GeomError {
    fn from(h: crate::flat::Halt) -> Self {
        match h {
            crate::flat::Halt::Exhausted(e) => Self::Exhausted(e),
            crate::flat::Halt::Stopped => Self::Stopped,
        }
    }
}

impl From<Stopped> for GeomError {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

/// The faces of `plan`'s chain `chain` on `body` (the module docs), one per run in the
/// trace's order, within `tolerance` (the plan's). Each work unit is one run, one pcurve or
/// one cut, plus the net's span certificates where a round is not analytic.
///
/// # Errors
///
/// [`GeomError::NoChain`] and [`GeomError::NoTrace`] for the chain;
/// [`GeomError::NeedsFitter`] for a support with no closed form, NURBS net or procedural
/// definition (row `BL8n`);
/// [`GeomError::RibNeedsGeneral`] and [`GeomError::RibTrace`] for an end face neither a
/// closed form nor the tracer cuts (row `BL7n`); [`GeomError::Crossing`] for two end faces
/// whose shared edge does not cross the round once;
/// [`GeomError::Empty`], [`GeomError::Net`], [`GeomError::Surface`], [`GeomError::Orient`],
/// [`GeomError::Station`] and [`GeomError::Pcurve`] where a piece cannot be built;
/// [`GeomError::RailOff`] for an analytic rail not proved on its support;
/// [`GeomError::Exhausted`] and [`GeomError::Stopped`].
pub fn faces(
    body: &Brep,
    plan: &Plan,
    chain: usize,
    tolerance: Length,
    fit: NetFit,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<BlendFace>, GeomError> {
    // its callers (a crease ring, the ends past a face) read the faces' bounds to decide, so
    // the nets are proved (research 99 §3)
    chain_faces(
        body,
        plan,
        chain,
        tolerance,
        fit,
        NetPlan::PROVED,
        budget,
        stop,
    )
    .map(|(faces, _)| faces)
}

/// [`faces`] with the nets under the caller's `proofs` (as [`crate::blend`] builds them, a
/// run at a turn mitre aside): under [`Proofs::Sample`] the pin's sampled fit, on a plan
/// traced under the same proofs ([`crate::plan_under`]).
///
/// # Errors
///
/// As [`faces`].
#[allow(clippy::too_many_arguments)]
pub fn faces_under(
    body: &Brep,
    plan: &Plan,
    chain: usize,
    tolerance: Length,
    fit: NetFit,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<BlendFace>, GeomError> {
    let nets = NetPlan {
        stations: &[],
        turned: &[],
        proofs,
        balls: &[],
        small_turns: crate::SmallTurns::Bend,
    };
    chain_faces(body, plan, chain, tolerance, fit, nets, budget, stop).map(|(faces, _)| faces)
}

/// The pin's `end_passing_over_end_face` (SolidCraft #19454), asked only after chain `chain`
/// failed with `failed` and no other route built it (`insert::passes`, after the trims and
/// the flattened walls), so it never refuses a chain that builds: where an End of the chain
/// on its end face has a run-out rail that passes over that face
/// ([`crate::runout::over_end_fit`]: the largest ball whose rail still ends on the face,
/// less the fit margin, is below the round), the chain is refused
/// [`GeomError::PassesOverEndFace`] naming the least such fit over every End of the plan,
/// this chain's and every other chain's alike (the pin's least over every End of the session:
/// a size under one End's limit and over another's builds neither), at that End's edge and
/// end face. Only a chain with such an End of its own is refused so. Each End's judgement is
/// a geometric fact of its rail, whichever step failed first: the pin asks it after the End's
/// vertices, edges or face fail, so an End already refused so at its vertex (`end_fit`, with
/// its own fit) is named by that least too, and so is an End refused past its side edge's
/// far end ([`GeomError::PastSideEdge`]): the pin's judgement replaces whatever failure its
/// End's edges had (row PF1989). Anything else, a failure that already names
/// another fit or is sized later (`MidRun`, by its fit on its faces), a rail past its end
/// face off its support (`RailPastEndFace`, where the pin's trim leaks, not this judgement), or one
/// whose judgement fails, keeps `failed` (running out of budget or stopped stands as itself).
pub(crate) fn passes_over(
    body: &Brep,
    plan: &Plan,
    chain: usize,
    failed: GeomError,
    budget: &mut Budget,
    stop: &Stop,
) -> GeomError {
    if matches!(
        failed,
        GeomError::Exhausted(_)
            | GeomError::Stopped
            | GeomError::Grazes { .. }
            | GeomError::MidRun { .. }
            | GeomError::OverflowsSideEdge { .. }
            | GeomError::RailPastEndFace { .. }
            | GeomError::EndUnread { .. }
    ) {
        return failed;
    }
    let Some(own) = plan.chains().get(chain) else {
        return failed;
    };
    // an End refused at its own vertex already names its fit (`end_fit`); the least is still
    // taken over the session's Ends, as the pin asks after any failure of the End
    let named = match failed {
        GeomError::PassesOverEndFace { edge, face, fits } => Some((fits, edge, face)),
        _ => None,
    };
    let mut least = match (least_over_end(body, plan, own, budget, stop), named) {
        (Ok(Some(found)), Some(n)) if n.0 <= found.0 => n,
        (Ok(Some(found)), _) => found,
        (Ok(None), Some(n)) => n,
        (Ok(None), None) => return failed,
        (Err(e), _) => return e,
    };
    for (i, other) in plan.chains().iter().enumerate() {
        if i == chain {
            continue;
        }
        match least_over_end(body, plan, other, budget, stop) {
            Ok(Some(found)) if found.0 < least.0 => least = found,
            Ok(_) => {}
            Err(e) => return e,
        }
    }
    let (fits, edge, face) = least;
    GeomError::PassesOverEndFace { edge, face, fits }
}

/// The least fit over the Ends of `planned` whose run-out rail passes over its end face
/// ([`passes_over`]), with that End's edge and end face; `None` where no End's does.
///
/// A rail the plan read leaving its face at an End ([`Leave`]) ends there, on the face it
/// leaves onto: it does not pass over the End's face, whatever the balls along that face say,
/// and is not judged (row `PF7972`: a round that runs down past the foot of its side, whose
/// cut did not settle there, was reported as too large).
///
/// # Errors
///
/// [`GeomError::Exhausted`] and [`GeomError::Stopped`]. A judgement that fails otherwise
/// establishes no fit, as the pin's.
fn least_over_end(
    body: &Brep,
    plan: &Plan,
    planned: &crate::Planned,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, EdgeId, FaceId)>, GeomError> {
    let mut least: Option<(f64, EdgeId, FaceId)> = None;
    let runs = planned.trace().map_or(&[][..], crate::trace::Trace::runs);
    for (i, run) in runs.iter().enumerate() {
        let leaves = planned.leaves().get(i).map_or(&[][..], Vec::as_slice);
        let Ok(along) = run.along(body) else {
            continue;
        };
        let (Ok((_, tv)), Ok(verts), Some(tol)) =
            (along.curve(body), along.ends(body), along.accuracy(body))
        else {
            continue;
        };
        for (end, (v, t_v)) in verts.into_iter().zip(tv).enumerate() {
            let e = along.at_end(end);
            let f = match plan.corner(v).map(crate::Corner::kind) {
                Some(CornerKind::End(EndKind::RunsOut)) => {
                    crate::runout::end_face(body, plan, v, e)
                }
                Some(CornerKind::End(EndKind::OnEndFace)) => end_face(body, plan, v, run.faces()),
                _ => None,
            };
            let Some(f) = f else {
                continue;
            };
            for k in 0..2 {
                if leaves.iter().any(|l| l.rail == k && l.end == end) {
                    continue;
                }
                match crate::runout::over_end_fit(body, run, e, k, f, v, t_v, tol, budget, stop) {
                    Ok(Some(fits)) if fits > 0.0 && least.is_none_or(|(l, ..)| fits < l) => {
                        least = Some((fits, e, f));
                    }
                    Err(crate::runout::Missed::Exhausted(x)) => {
                        return Err(GeomError::Exhausted(x));
                    }
                    Err(crate::runout::Missed::Stopped) => return Err(GeomError::Stopped),
                    // Retry, declared (RD46, retry audit PF1219, the pin's own; Owed::PinRetry
                    // once it is in the tree): an End whose fit is not read is skipped while
                    // the least fit is named, as the pin's `end_passing_over_end_face` does
                    // (`Err(_) => None`: another End's failed judgement proves nothing). It
                    // only names the refusal; nothing is built from it.
                    Ok(_) | Err(_) => {}
                }
            }
        }
    }
    Ok(least)
}

/// How the nets of a blend's runs are built: the caller's [`Proofs`], and the runs whose
/// nets are fitted otherwise whatever it asks.
#[derive(Debug, Clone, Copy)]
pub(crate) struct NetPlan<'a> {
    /// The runs at a turn mitre whose solve reads their nets as surfaces (`corner::mitre`:
    /// the nets' general intersection and its certificate, the rails' feet on a shared
    /// support against the zone; a mitre of two net rounds, whose rib is marched on the
    /// nets, row `BL61`): their nets are proved under [`Proofs::Prove`] and
    /// [`Proofs::Defer`] (row PF2539), as that solve decides on the net itself, and a sampled
    /// net (within the allowance but not as near as a certified one) has turned its
    /// decisions (`blend_mitre`, `blend_corner_solve`, a marched rib in place of the
    /// intersector's). Under [`Proofs::Sample`] they are the pin's sampled fit, the solve
    /// deciding on them as the pin's does ([`NetBy::Turn`], the
    /// [`DecisionSite::TurnNet`](scx_num::cert::DecisionSite::TurnNet) fork, row PF3747).
    /// The same holds of the run whose net a crease ring crosses with the faces beside it
    /// (`crease_ring`, row PF3782): how many arcs cross, and between which rails, picks the
    /// round's topology.
    pub(crate) turned: &'a [EdgeId],
    /// Spine parameters where the net of each run in `turned` is the exact section
    /// ([`Run::stations`]), beside those its ends ask for: the caller meets the net there
    /// with a face it is near tangent to, where the net's distance from the round, small as it
    /// is, moves the meeting far (`crease_ring`, row PF3782). One outside the run is not read.
    pub(crate) stations: &'a [f64],
    /// The caller's proofs, for every other run.
    pub(crate) proofs: Proofs,
    /// The corners routed to the one ball that nets of a changing radius end on beside curved
    /// faces (row `PF7169`, [`crate::corner::quadric_ball`]). At any other corner where rounds
    /// meet such a net is refused.
    pub(crate) balls: &'a [VertexId],
    /// Whether a held chamfer's nets bend over the small turns of their edge
    /// ([`crate::corner::BlendOptions`], row `PF7141`).
    pub(crate) small_turns: crate::SmallTurns,
}

impl NetPlan<'_> {
    /// Every net proved and fitted to the allowance: for callers that read the faces'
    /// bounds to decide.
    pub(crate) const PROVED: NetPlan<'static> = NetPlan {
        stations: &[],
        turned: &[],
        proofs: Proofs::Prove,
        balls: &[],
        small_turns: crate::SmallTurns::Bend,
    };

    /// How the net of `run` is fitted, and under which proofs.
    fn of(&self, run: &EdgePieces) -> (NetBy, Proofs) {
        if self.turned.iter().any(|&e| run.covers(e)) {
            (NetBy::Turn, self.proofs)
        } else {
            (NetBy::Fit, self.proofs)
        }
    }
}

/// What a run's ends owe where the joint there was placed by a rail's crossing of the links'
/// seam ([`Run::met_along`]): both its rails end on that section.
fn joints_owe(met: [Option<Owed>; 2]) -> impl Iterator<Item = groups::EndOwes> {
    met.into_iter().enumerate().flat_map(|(end, owed)| {
        (0..2).filter_map(move |rail| {
            Some(groups::EndOwes {
                rail,
                end,
                owed: owed?,
                gap: 0.0,
            })
        })
    })
}

/// Row `PF6732`: what run or piece `i` of `planned` owes at the ends it shares with a roll-on
/// across a smooth seam, where a held chamfer's rail crosses it by its sampled rate: the run
/// that rolls on ends there, and the piece past the seam starts there on the same rail. So does
/// a run that meets the next link at such a crossing with no piece between.
fn seams_owe(planned: &crate::Planned, i: usize) -> impl Iterator<Item = groups::EndOwes> + '_ {
    let joined = planned.joined().iter().filter_map(move |(run, at)| {
        let owed = at.owed.filter(|_| *run == i)?;
        Some(groups::EndOwes {
            rail: at.rail,
            end: at.end,
            owed,
            gap: 0.0,
        })
    });
    let rolled = planned.seams().iter().filter_map(move |s| {
        let end = match i {
            _ if i == s.run => s.at.end,
            _ if i == s.piece => 1 - s.at.end,
            _ => return None,
        };
        s.at.owed.map(|owed| groups::EndOwes {
            rail: s.at.rail,
            end,
            owed,
            gap: 0.0,
        })
    });
    rolled.chain(joined)
}

/// [`faces`] with each face's blend: a run's, or a roll-on piece's (row `BL47b`). The pieces
/// are traced last, once every run's face is built, so a chain refused at one of its own
/// faces costs no march past its seams. Each run's net is fitted as `nets` says
/// ([`NetPlan::of`]): under [`Proofs::Defer`] a net the pin certifies is its sampled fit too,
/// recorded as deferred ([`Ctx::closing_net`], row PF2482), but for a run whose net a turn
/// mitre's solve reads (row PF2539).
#[allow(clippy::too_many_arguments)]
pub(crate) fn chain_faces(
    body: &Brep,
    plan: &Plan,
    chain: usize,
    tolerance: Length,
    fit: NetFit,
    nets: NetPlan<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<BlendFace>, Vec<Blend>), GeomError> {
    let planned = plan
        .chains()
        .get(chain)
        .ok_or(GeomError::NoChain { chain })?;
    let trace = planned.trace().ok_or(GeomError::NoTrace { chain })?;
    let tol = tolerance.mm();
    let res = Resolution::new(tolerance * 2.0).ok_or(GeomError::Tolerance)?;
    let runs = trace.runs();
    let n = runs.len() + planned.seams().len();
    let mut out = Vec::with_capacity(n);
    let mut blends = Vec::with_capacity(n);
    // every run's face made ready before any is built (row `BL47d`), so a chain refused
    // there builds none of its faces
    let past = past_the_end(body, planned, runs)?;
    // a lone edge started off its middle is judged at its first station (row PF2602)
    let lone = (planned.chain().links().len() == 1)
        .then(|| trace.lone_start())
        .flatten();
    for run in runs {
        rail_past_end_face(body, plan, run, runs, lone, tol)?;
    }
    let mut items: Vec<groups::Item<'_>> = Vec::with_capacity(n);
    for (i, run) in runs.iter().enumerate() {
        stop.check()?;
        budget.charge(1)?;
        // row PF997: the link past the chain's end is the lens, built with the run before
        if past.as_ref().is_some_and(|p| p.link == i) {
            continue;
        }
        let leaves = planned.leaves().get(i).map_or(&[][..], Vec::as_slice);
        let seams = planned.seam_ends(i);
        let mut r = ready(
            body, plan, run, leaves, seams, nets.balls, tol, res, budget, stop,
        )?;
        if let Some(p) = past.as_ref().filter(|p| p.before == i) {
            r.lens(p, runs)?;
        }
        let (net, proofs) = nets.of(run.pieces());
        let mut stations = turn_stations(body, plan, run, budget)?;
        for t in cap_stations(run, &r, tol) {
            if !stations.contains(&t) {
                stations.push(t);
            }
        }
        if net == NetBy::Turn {
            for &t in nets.stations {
                if !stations.contains(&t) {
                    stations.push(t);
                }
            }
        }
        let mut contacts = Vec::new();
        for (t, contact) in tangent_end_stations(body, run, leaves) {
            if !stations.contains(&t) {
                stations.push(t);
            }
            if let Some(c) = contact {
                contacts.push((t, c));
            }
        }
        let met_along = run.met_along();
        let run = if stations.is_empty() {
            std::borrow::Cow::Borrowed(run)
        } else {
            std::borrow::Cow::Owned(run.clone().at_stations(stations, contacts))
        };
        items.push(groups::Item {
            run,
            ready: r,
            net,
            proofs,
            owes: (leaves.iter().filter_map(groups::EndOwes::of))
                .chain(seams_owe(planned, i))
                .chain(joints_owe(met_along))
                .collect(),
        });
    }
    // the roll-on pieces, made ready once every run's face is; nothing is built before all
    // are ready, so the faces on one pair of supports can share one net (row PF2489)
    for s in planned.seams() {
        stop.check()?;
        budget.charge(1)?;
        let piece = roll_on_run(body, runs, planned.rolled(), s, tol, budget, stop)?;
        let mut seams = planned.seam_ends(s.piece);
        // row PF5771: a piece to a join off a run on its centre curve that runs on the edge's
        // own curve starts at the edge's section through the run's ball at the crossing, the
        // station it carries ([`crate::trace::Run::seam_station`]): its seam end is read there
        if let Some(t) = piece.seam_station()
            && let Some(slot) = seams.get_mut(1 - s.at.end).and_then(Option::as_mut)
        {
            slot.t = t;
        }
        // a piece to a free end is cut there as the run would have been (row PF953)
        let leaves = s.traced.map_or(&[][..], |i| planned.rolled_leaves(i));
        // a piece whose rails leave no width did not roll on: refused as such, by the seam and the
        // face past it (row PF7410: a crossing within rounding of the join, where whether the
        // ball's foot starts on that face at all is a matter of the last bit)
        let r = ready(
            body, plan, &piece, leaves, seams, nets.balls, tol, res, budget, stop,
        )
        .map_err(|e| match e {
            GeomError::Empty { .. } => GeomError::RollOn {
                cause: crate::TraceError::RollOn {
                    edge: piece.lead(),
                    boundary: s.boundary,
                    face: s.at.onto,
                },
            },
            e => e,
        })?;
        items.push(groups::Item {
            run: std::borrow::Cow::Owned(piece),
            ready: r,
            net: NetBy::Fit,
            proofs: Proofs::Prove,
            // a piece's own leaves of a held chamfer owe on its ends as a run's do (row PF6732)
            owes: (leaves.iter())
                .filter(|l| l.owed_along().is_some())
                .filter_map(groups::EndOwes::of)
                .chain(seams_owe(planned, s.piece))
                .collect(),
        });
    }
    if nets.small_turns == crate::SmallTurns::Crease {
        for item in &mut items {
            item.run = std::borrow::Cow::Owned(item.run.clone().into_owned().keeping_creases());
        }
    }
    #[cfg(test)]
    other_way::turn_every(&mut items);
    let at = (chain, plan.pinched());
    let mut built = groups::shared(body, at, &mut items, tol, fit, res, budget, stop)?;
    let one_round = groups::rounds(body, at, &mut items, &built, tol, res);
    for ((item, slot), group) in items.into_iter().zip(&mut built).zip(one_round) {
        let groups::Item {
            run,
            ready,
            net,
            proofs,
            owes,
        } = item;
        let faces = if let Some(f) = slot.take() {
            vec![f]
        } else {
            let mut faces = build(body, &run, ready, tol, fit, net, proofs, res, budget, stop)?;
            for face in &mut faces {
                groups::owe_ends(face, &owes, false, false);
            }
            for face in &mut faces {
                face.surface_group = group.ends;
                face.moved = group.moved;
            }
            faces
        };
        if !groups::debts_kept(&faces, &owes) {
            return Err(GeomError::DebtLost { edge: run.lead() });
        }
        for face in faces {
            out.push(face);
            blends.push(run.blend().clone());
        }
    }
    Ok((out, blends))
}

/// Row `PF997`: where the plan traced a chain's end link past the chain's end, the runs of
/// that link and of the run before it, and the end of the run before at their join.
struct PastTheEnd {
    at: crate::plan::PastEnd,
    link: usize,
    before: usize,
    end: usize,
}

/// Where `run`'s net takes exact stations (row PF2811, [`Run::stations`]): at each end of
/// its edge at a turn of two rounds ([`CornerKind::Turn`]), where its rail and the other
/// round's cross on the support the two share ([`crate::trace::rails_cross`]). Their mitre
/// is marched to that point and closed tangent to the support there, so each net must hold
/// it exactly: a sampled net's row between knots stands up to its allowance off the rail,
/// and the close moves by about `sqrt(2 r delta)` for a row `delta` off.
///
/// # Errors
///
/// [`GeomError::Exhausted`] where the budget runs out.
fn turn_stations(
    body: &Brep,
    plan: &Plan,
    run: &Run,
    budget: &mut Budget,
) -> Result<Vec<f64>, GeomError> {
    let Some(ends) = run.pieces().ends(body) else {
        return Ok(Vec::new());
    };
    let mut out = Vec::new();
    for (end, &v) in ends.iter().enumerate() {
        let Some(corner) = plan.corner(v).filter(|c| c.kind() == CornerKind::Turn) else {
            continue;
        };
        for &o in corner.blended().iter().filter(|&&o| !run.covers(o)) {
            let other = plan
                .chains()
                .iter()
                .filter_map(|c| c.trace())
                .flat_map(crate::Trace::runs)
                .find(|r| r.covers(o));
            let (Some(other), Some(oe)) = (other, body.edge(o)) else {
                continue;
            };
            // two marched runs only: [`crate::trace::rails_cross`] reads a closed-form run's
            // rails too (row PF3422), and a net turning with a closed-form round takes no
            // exact station here, as before
            if run.closed_form() || other.closed_form() {
                continue;
            }
            // the other edge's end at `v` (both, for an edge closed there)
            for (oend, w) in [oe.start().id(), oe.end().id()].into_iter().enumerate() {
                if w != v {
                    continue;
                }
                let got = crate::trace::rails_cross(body, [(run, end), (other, oend)], budget)
                    .map_err(GeomError::Exhausted)?;
                if let Some([t, _]) = got {
                    out.push(t);
                }
            }
        }
    }
    Ok(out)
}

/// Where a sampled run's net takes exact stations at its rails' ends on a cap's plane (row
/// PF6439, [`Run::stations`]): each rail's own crossing of the plane, where the two rails
/// cross it at different stations, so the net's own ends are not both rails'. The rail's end
/// is that point of the net, and the cap's corner is made there: between knots a sampled
/// net's row stands up to its allowance off the rail along the rail too, so the corner stood
/// off the cap's plane (6.2e-6 on a loft's rim chamfered under `Proofs::Sample`, and the
/// cap's loop did not close; 2.4e-5 on another, past the rib's cut). The pin holds the same
/// point: it finds an End's rail ends on its plane once the surface is made
/// (`c2_trace_to_edge_ends`). A station at a cut already there is that cut
/// ([`Blend::to_nurbs_across`]).
fn cap_stations(run: &Run, ready: &Ready, tol: f64) -> Vec<f64> {
    if run.sampled() != Some(Owed::SampledTrace) {
        return Vec::new();
    }
    let mut out = Vec::new();
    for (end, ts) in ready.on_plane.iter().enumerate() {
        let Some(ts @ [a, b]) = *ts else { continue };
        // past a valley from its end a rail runs on the far piece, and the trace's one curve
        // jumps across the plane there: the valley's capping makes the end's corners
        // ([`cap_rule`]), not the rails' crossings
        let valley = run.valleys().iter().any(|v| {
            ts.iter().any(|&t| match end {
                0 => t >= v.pieces[0],
                _ => t <= v.pieces[1],
            })
        });
        // two crossings too near each other for a span between are one row of the net, which
        // cannot be both rails' ends: the second would be a node of its rail's pcurve beside
        // that row and no row of its own
        if valley || run.blend().is_one_station(a, b, tol) {
            continue;
        }
        // nor is there a span between where one rail stands still from the one to the other: its
        // span would be an inner pole of the rail's curve ([`INNER_POLE_ZONE`]), which the check
        // fails. A chamfer of 0.098 on a round's end of 0.1 has a rail of radius 0.002, which
        // moves 2e-7 where the edge moves 1e-5 (row PF9769). The row is then the other rail's end;
        // the still one's is that near it
        let still = |j: usize| {
            let s = run.blend().supports().get(j);
            s.is_some_and(|s| {
                let at = |t: f64| s.surface().point(s.rail().point(t));
                at(a).distance(at(b)) < INNER_POLE_ZONE
            })
        };
        if still(0) {
            out.push(b);
        } else if still(1) {
            out.push(a);
        } else {
            out.extend(ts);
        }
    }
    out
}

/// Where a run's net takes exact stations at its rails' ends on a smooth seam (row PF5616,
/// [`Run::stations`]): each of `leaves` across a seam the face across runs on tangent from
/// (a smooth crossing, [`Leave::smooth`]), at the spine parameter the rail's run ends at
/// there ([`leaves_at`], as [`ready`] reads it: the edge's own end, a joint of the rail's
/// own, else the window's middle), so the station is the end of the rail's piece the
/// pcurve is laid on ([`NetFeet::rail`]). There the round and the face across touch, and
/// the end rib is solved from that end outward on the net (row PF4272, the pin's
/// `tangent_end_rib`), as the pin's net holds the station its trace ends on there (the
/// rail's crossing of the side edge, an event of the pin's trace). Between knots a sampled
/// net's row stands up to its allowance off the exact station, and at a touch that moves the
/// rail's end along the seam, where the net no longer touches the face (row PF5616, case
/// 25836 under `Proofs::Sample`: the rail's end 6.8e-5 along the seam from the station, the
/// net's normal 1.9e-5 off the face's, past [`TOUCH`], and the rib from it declined). A
/// station at a joint or a cut already there is that cut ([`Blend::to_nurbs_across`]).
///
/// The station is the selected leave, not the final trim endpoint: [`ready`]'s later steps
/// can still move the rail's `over` end off [`leaves_at`]'s parameter (on the spline prism
/// under `Proofs::Prove` the station is at `-1.3169e-8` and `over` ends at `-0`), so
/// [`NetFeet::rail`] matches a station to the trace node at its place before a net knot,
/// and the pcurve's end node is the trim's, never a second node beside it.
///
/// Each station carries its identified contact where the edge the rail leaves across is,
/// on the rail's face, an iso line of its support ([`crate::leave::iso::edge_iso`]): the
/// station's foot is on that knot line, the crossing proved inside [`Leave::t`] (row
/// PF5616, t2 1218zzDE: the prism's rim foot `1 - 2^-53` is the rim's `1`, not a foot a
/// unit in the last place inside it).
fn tangent_end_stations(
    body: &Brep,
    run: &Run,
    leaves: &[Leave],
) -> Vec<(f64, Option<scx_surface::blend::Contact>)> {
    let Ok((_, tv)) = run.along(body).and_then(|e| e.curve(body)) else {
        return Vec::new();
    };
    // each rail's end's leave as [`ready`] takes it: the first read there
    let first = |l: &Leave| {
        leaves
            .iter()
            .find(|m| m.rail() == l.rail() && m.end() == l.end())
            .is_some_and(|m| core::ptr::eq(m, l))
    };
    leaves
        .iter()
        .filter(|l| l.smooth() && first(l))
        .map(|l| {
            let own = tv.get(l.end()).copied().unwrap_or(f64::NAN);
            // the selected leave; the trim's endpoint is fixed later and may differ slightly
            let t = rail_end(run, own, l);
            let rail = l.rail();
            let contact = run
                .faces()
                .get(rail)
                .zip(run.blend().supports().get(rail))
                .and_then(|(&face, s)| {
                    crate::leave::iso::edge_iso(body, face, s.surface(), l.edge())
                })
                .map(|(axis, knot)| scx_surface::blend::Contact {
                    unknown: 2 * rail + axis,
                    knot,
                    // to the run's end, where that is beside the crossing
                    window: [l.t()[0].min(t), l.t()[1].max(t)],
                });
            (t, contact)
        })
        .collect()
}

/// The chain's link past its end ([`PastTheEnd`]), where the plan has one; the run before
/// is the run of the other link at the join.
fn past_the_end(
    body: &Brep,
    planned: &crate::Planned,
    runs: &[Run],
) -> Result<Option<PastTheEnd>, GeomError> {
    let Some(at) = planned.past_end() else {
        return Ok(None);
    };
    let refused = GeomError::PastEnd {
        edge: at.link,
        face: at.face,
    };
    let link = runs.iter().position(|r| r.covers(at.link));
    let before = runs.iter().enumerate().find_map(|(i, r)| {
        let ends = r.pieces().ends(body)?;
        (!r.covers(at.link) && ends.contains(&at.join))
            .then(|| (i, usize::from(ends[1] == at.join)))
    });
    let (Some(link), Some((before, end))) = (link, before) else {
        return Err(refused);
    };
    Ok(Some(PastTheEnd {
        at,
        link,
        before,
        end,
    }))
}

/// The roll-on piece past seam `s` (row `BL47b`), traced on its next link's supports, or on
/// to the run's own end (row `PF1002`). A piece the plan traced is judged there; one traced here
/// is judged here, once, before any face is made of it ([`crate::trace::piece_folds`], row
/// `PF10674`).
fn roll_on_run(
    body: &Brep,
    runs: &[Run],
    rolled: &[Run],
    s: &Seam,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Run, GeomError> {
    let typed = |cause| match cause {
        crate::TraceError::Exhausted(e) => GeomError::Exhausted(e),
        crate::TraceError::Stopped => GeomError::Stopped,
        cause => GeomError::RollOn { cause },
    };
    if let Some(i) = s.traced {
        return rolled
            .get(i)
            .cloned()
            .ok_or(GeomError::Empty { edge: s.boundary });
    }
    let Some(run) = runs.get(s.run) else {
        return Err(GeomError::Empty { edge: s.boundary });
    };
    let piece = match s.next {
        Some(next) => {
            let Some(next) = runs.get(next) else {
                return Err(GeomError::Empty { edge: s.boundary });
            };
            crate::trace::roll_on_piece(body, run, next, s.at, tol, s.scale, budget, stop)
        }
        // row PF1002: on to the run's own end, on the support across the seam
        None => {
            crate::trace::roll_on_to_end(body, run, s.at, s.boundary, tol, s.scale, budget, stop)
        }
    };
    let piece = piece.map_err(typed)?.ok_or_else(|| {
        typed(crate::TraceError::RollOn {
            edge: run.lead(),
            boundary: s.boundary,
            face: s.at.onto,
        })
    })?;
    let refused = match crate::trace::piece_folds(&piece, tol, budget, stop).map_err(typed)? {
        None => crate::touching::bent(body, [&piece], budget, stop).map_err(typed)?,
        folds => folds,
    };
    refused.map_or(Ok(piece), |cause| Err(typed(cause)))
}

/// Row `PF8629`: a rail round a circular edge whose two ends are one point a turn apart (the
/// round of a rim, of the radius of the bite in it: its rail touches the bite's edge at one
/// point, read from either side) is the whole circle, exactly one turn from its first end. Read
/// apart, the ends would overlap or leave a gap by their rounding.
fn close_touching(run: &Run, runs: &mut [[f64; 2]; 2], tol: f64) {
    let turn = core::f64::consts::TAU;
    for ([a, b], s) in runs.iter_mut().zip(run.blend().supports()) {
        if ((*b - *a) / turn).round() != 1.0 {
            continue;
        }
        // a rail proved the circle repeats after a turn; no other is closed here
        let rail = Extent1d::new(*a, *b).and_then(|over| analytic_rail(run, s, over, tol));
        if let Some(rail @ Curve::Circle(_)) = rail
            && rail.point(*a).distance(rail.point(*b)) <= tol
        {
            *b = *a + turn;
        }
    }
}

/// Each rail of a run whose end is a roll-on's seam (row `BL47b`) ends at the crossing.
fn seam_runs(runs: &mut [[f64; 2]; 2], seams: [Option<crate::plan::SeamEnd>; 2]) {
    for r in runs.iter_mut() {
        for (slot, seam) in r.iter_mut().zip(seams) {
            if let Some(seam) = seam {
                *slot = seam.t;
            }
        }
    }
}

/// A roll-on's seam end (row `BL47b`) is its section at the crossing, whatever the corner
/// at the edge's vertex there reads.
fn seam_ends(ends: [EndAt; 2], seams: [Option<crate::plan::SeamEnd>; 2]) -> [EndAt; 2] {
    let at = |end: EndAt, seam: Option<crate::plan::SeamEnd>| match seam {
        // the next link joins at the crossing itself (row PF1029): the chain's join there
        Some(s) if s.joined => EndAt::Join(s.vertex, s.t),
        Some(s) => EndAt::Seam(s.vertex, s.t),
        None => end,
    };
    let ([a, b], [sa, sb]) = (ends, seams);
    [at(a, sa), at(b, sb)]
}

/// What one end of a run is, before its rib is built.
#[derive(Clone)]
enum EndAt {
    Join(VertexId, f64),
    Cut(VertexId, FaceId),
    /// End faces meeting along edges, crossed in turn from rail 0's end to rail 1's.
    Cuts(VertexId, Chain),
    /// A spoke end on one face (row `BL35s`).
    Spoke(VertexId, FaceId, crate::runout::SpokeAt),
    /// A crest end (row `NG4`): rail `k` ran out short of its support's dipping edge on end
    /// face `f`; its cap is [`Ready`]'s.
    Crest(VertexId, FaceId, usize),
    Corner(VertexId),
    /// The cap at the vertex, at the spine's parameter, and the cliff's end face whose plane
    /// it is on (row `PF923`).
    Capped(VertexId, f64, Option<FaceId>),
    /// A free cap on the plane of an end face (row `PF922`).
    OnPlane(VertexId, FaceId),
    /// An open end at a sheet's free edges, at the spine's parameter ([`EndKind::Open`]).
    Open(VertexId, f64),
    /// An open end whose free edges leave the vertex's section on one plane (row `BCE3-1`):
    /// the round cut by that plane is the rib, its ends on the free edges.
    OpenCut(VertexId, Frame),
    /// An open end whose free edges leave the vertex's section on no one plane (row
    /// `BCE5-1`): the pin's uv conic or Hermite between the rails' ends, each on its free
    /// edge, whose unit tangent there toward the vertex is given in support order.
    OpenHermite(VertexId, [Vec3; 2]),
    /// A smooth vertex's cap on the plane square to the edge, whose rails cross it apart from
    /// the vertex's spine parameter (row `PF973`), or whose ball changes its radius (row
    /// `PF6401`): the round cut by that plane is the rib. The
    /// face is the cap's first support, named in a refusal.
    Square(VertexId, FaceId, Frame),
    /// A cap on the surface swept between two curved side edges (row `PF13441`): the round cut by
    /// it is the rib. The face is the cap's first support, named in a refusal.
    Swept(VertexId, FaceId, Surface),
    /// A roll-on's section at a smooth seam (row `BL47b`): the join and the crossing.
    Seam(VertexId, f64),
    /// A Join on another link's section across a sharp side edge (row `PF1613`,
    /// [`Run::join_cut`]): the round cut by the section's plane between both rails' ends is
    /// the rib.
    JoinCut(VertexId, Frame),
    /// The run before a link past the chain's end (row `PF997`): the join, the end face, and
    /// the link's run, its rails on their supports continued, with the chain's end vertex.
    Lens(VertexId, FaceId, Box<(Run, VertexId)>),
    /// Row PF5338: a valley's change-over inside the run ([`crate::trace::Valley`]): the
    /// face is one piece of the run, and this end its section at the piece's own station
    /// (the second value; s4d2), which meets the ball's lune there. The first is the
    /// change-over's `t`, which names the lune for both pieces.
    Valley(f64, f64, ValleyLune),
}

impl EndAt {
    /// A chain of one face, whose own seam runs whole under the blend
    /// ([`Chain::over_feet`]), as the plain cut it is, with the seam's two edges.
    fn whole_cut(self) -> (Self, Option<Vec<EdgeId>>) {
        match self {
            Self::Cuts(v, c) if c.feet.is_some() && c.faces.len() == 1 => {
                (Self::Cut(v, c.head.0), Some(c.edges))
            }
            at => (at, None),
        }
    }
}

/// `end`, a plain cut, with the edges of its face's seam that run on under the blend.
fn over_seam(end: FaceEnd, under: Option<Vec<EdgeId>>) -> FaceEnd {
    match (end, under) {
        (FaceEnd::Cut { vertex, face, rib }, Some(edges)) => FaceEnd::Cuts {
            vertex,
            edges: edges.into(),
            faces: [face].into(),
            cuts: vec![(face, rib)].into_boxed_slice(),
            spoke: None,
        },
        (end, _) => end,
    }
}

#[allow(clippy::too_many_arguments)]
/// The end faces a round's cut crosses in turn, from rail 0's end to rail 1's, and the edges
/// each next two share: two faces (row `BL14h`), three or four where a rail runs past its
/// end face onto the face beyond (row `BL16-cove`), and the faces round the far vertex of a
/// shared edge the cuts meet past (row `PF1003`), as many as the walk round it meets.
#[derive(Clone)]
struct Chain {
    faces: Vec<FaceId>,
    /// One fewer than `faces`.
    edges: Vec<EdgeId>,
    /// The first face and edge, named in a refusal.
    head: (FaceId, EdgeId),
    /// The feet of a bore's seam parted by the opening the end closes over
    /// ([`crate::seam_through`]), one of each of `edges`: the end is one face's, cut in three
    /// where the seam's line crosses it twice, whole (one face) where it does not.
    feet: Option<[VertexId; 2]>,
}

impl Chain {
    /// Two end faces meeting along `x`.
    fn two(faces: [FaceId; 2], x: EdgeId) -> Self {
        Self {
            faces: faces.into(),
            edges: vec![x],
            head: (faces[0], x),
            feet: None,
        }
    }

    /// The end faces of [`crate::corner::end_chain`].
    fn of(faces: &[FaceId], edges: &[EdgeId]) -> Option<Self> {
        let head = (*faces.first()?, *edges.first()?);
        (edges.len() + 1 == faces.len()).then(|| Self {
            faces: faces.into(),
            edges: edges.into(),
            head,
            feet: None,
        })
    }

    /// An end on `f` that closes over the feet of the two parts of `f`'s own seam, in the
    /// rails' order: its line `crossed` by the end twice, or under the blend.
    fn over_feet(f: FaceId, [a, b]: [(EdgeId, VertexId); 2], crossed: bool) -> Self {
        Self {
            faces: vec![f; if crossed { 3 } else { 1 }],
            edges: vec![a.0, b.0],
            head: (f, a.0),
            feet: Some([a.1, b.1]),
        }
    }

    fn faces(&self) -> &[FaceId] {
        &self.faces
    }

    fn edges(&self) -> &[EdgeId] {
        &self.edges
    }
}

/// An end faces' shared edge readied to cross a round ([`Ctx::crossed`]).
struct Crossed {
    x: EdgeId,
    /// The edge's curve, a NURBS one continued over `wide`.
    curve: Curve,
    /// Where the crossing is searched.
    wide: Extent1d,
    /// The edge's own interval.
    interval: Extent1d,
    /// Whether the edge is not at the round's end vertex.
    away: bool,
    /// The edge's end points.
    tips: [Point3; 2],
    /// The rails' ends.
    rails: [Point3; 2],
    /// How far from an end of its own an away edge's crossing may lie past it, or from a rail's end where it
    /// lies between the rails: the round's width.
    slack: f64,
    /// The unit direction of a straight blended edge, for an away edge: how far a crossing lies from a
    /// rail's end is read across it, where the end faces are steep the crossing is far off along it.
    along: Option<Vec3>,
    /// Which side of the corner the edge's line meets the round on.
    side: MeetsAt,
}

/// Where on the curve of an end faces' shared edge a rail's end lies ([`Crossed::through`]): the
/// curve's parameter there and the point.
#[derive(Debug, Clone, Copy)]
enum RailEnd {
    /// On the edge.
    OnEdge((f64, Point3)),
    /// Past one of the edge's ends, or so many turns out that its parameter does not tell.
    PastEdge((f64, Point3)),
}

/// The least sine between a rail and an end face's surface that tells which way the rail
/// crosses it: at a flatter one the rail's end, within the rib's reach of the surface, reads
/// either way.
///
/// A flatter rail is not cut short: the end goes to the two cuts ([`Ctx::round_cuts`]). Where
/// the end faces' shared edge passes the round beside the steeper rail, a chamfer runs on to
/// the second end face, a little farther than one cut short would; where it passes beside the
/// flat rail, and for a round, the end is refused ([`GeomError::Crossing`],
/// [`GeomError::RibNeedsGeneral`]). A cut that comes back over a rail is never built
/// ([`Ctx::clear_of_rails`]), however flat the rail.
const STEEP: f64 = 1e-3;

/// How much farther than [`MeetsAt::Before`]'s distance the crossing is looked for. Room for the
/// search alone: it proves nothing, and what the search finds is judged as any crossing is.
const BEFORE_SPARE: f64 = 1.125;

/// The side of the corner the shared edge of the end faces, carried on straight from there, meets
/// the round on, told from the rails' ends alone ([`Ctx::meets_at`], row `PF10625`).
#[derive(Debug, Clone, Copy, PartialEq)]
enum MeetsAt {
    /// The blend's side, a straight edge's line no farther off than this.
    Before(f64),
    /// The edge's own side.
    Past,
    /// It runs along the blend, or is not at its corner.
    Untold,
}

/// Where the edge two end faces share meets a round ([`Ctx::met`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Met {
    /// Strictly between its rails.
    Between,
    /// At rail `k`'s end, within [`Ctx::rib_reach`]: the cut by either face from there
    /// starts on the other's surface.
    AtRail(usize),
    /// Neither, or not settled.
    Off,
}

/// A rail ended before its own face by the other end face's cut ([`Ctx::short`]).
struct ShortRail {
    /// The rail cut back.
    rail: usize,
    /// Where it ends.
    t: f64,
    /// The end face, and its cut of the round from rail 0's end to rail 1's.
    face: FaceId,
    rib: Rib,
}

impl Crossed {
    /// The crossing of the round `surface` (over `on`) nearest `mid`, an away edge's on the
    /// edge before one past it, and its parameter on the edge's curve; `None` for none. Of more than
    /// one, the nearest between `rails` where they are given and one lies there.
    fn nearest(
        &self,
        cx: &Ctx<'_>,
        surface: &Surface,
        on: &Extent2d,
        (mid, rails): (Point3, Option<&[FaceRail; 2]>),
        budget: &mut Budget,
    ) -> Result<Option<(f64, Point3)>, GeomError> {
        self.nearest_over(cx, surface, on, (mid, rails), &self.wide, budget)
    }

    /// [`Self::nearest`], of the crossings over `wide` of the edge's curve alone.
    fn nearest_over(
        &self,
        cx: &Ctx<'_>,
        surface: &Surface,
        on: &Extent2d,
        (mid, rails): (Point3, Option<&[FaceRail; 2]>),
        wide: &Extent1d,
        budget: &mut Budget,
    ) -> Result<Option<(f64, Point3)>, GeomError> {
        let crossing = GeomError::Crossing {
            edge: cx.lead(),
            other: self.x,
        };
        let hits =
            scx_surface::intersect_curve(&self.curve, wide, surface, on, cx.res, budget, cx.stop)
                .map_err(|cause| match cause {
                SurfaceError::Exhausted(x) => GeomError::Exhausted(x),
                SurfaceError::Stopped => GeomError::Stopped,
                _ => crossing,
            })?;
        let mut found: Vec<(bool, f64, f64, Point3)> = Vec::new();
        for h in hits {
            // a run along the round is no crossing: the end is not two cuts
            let CurveSurfaceHit::Point {
                point, t, contact, ..
            } = h
            else {
                return Err(crossing);
            };
            // a touch may be crossings the zone does not tell apart, and the cuts meet at one
            // of them, not where the curve turns between them (row `PF947`)
            let mut at = Vec::new();
            if contact == Contact::Tangent {
                at = crate::apart::crossings(
                    &self.curve,
                    wide,
                    surface,
                    on,
                    t,
                    cx.res,
                    budget,
                    cx.stop,
                )
                .map_err(|open| match open {
                    crate::apart::Open::Exhausted(x) => GeomError::Exhausted(x),
                    crate::apart::Open::Stopped => GeomError::Stopped,
                    crate::apart::Open::Undecided => crossing,
                })?;
            }
            if at.is_empty() {
                at.push((t, point));
            }
            for (t, point) in at {
                let past = self.away && !self.interval.contains_value(t, 0.0);
                let near = |w: &Point3| (point - *w).length() <= self.slack;
                let beside = |w: &Point3| {
                    self.along.is_some_and(|d| {
                        let across = |u: Vec3| (u - d * u.dot(d)).length();
                        let [q0, q1] = self.rails;
                        across(point - *w) <= across(q1 - q0)
                    })
                };
                if past && !self.tips.iter().any(near) {
                    // a blend far wider on one face than on the other: the edge ends on the narrow side,
                    // and the cuts meet beside the wide side's rail, farther off than the round is wide
                    // (scx #3881)
                    let on = match rails {
                        Some(rails) if self.rails.iter().any(|w| near(w) || beside(w)) => {
                            cx.between(point, rails, budget)?
                        }
                        _ => false,
                    };
                    if !on {
                        continue;
                    }
                }
                found.push((past, (point - mid).length(), t, point));
            }
        }
        // (the first of two as near, as the search gives them)
        found.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
        // the cuts meet on the round itself where the edge crosses it there: a crossing past a rail is on
        // the round's continuation, however near it is to the middle (scx #3881)
        if let (Some(rails), [first, _, ..]) = (rails, &found[..]) {
            let past = first.0;
            for h in found.iter().take_while(|h| h.0 == past) {
                if cx.between(h.3, rails, budget)? {
                    return Ok(Some((h.2, h.3)));
                }
            }
        }
        Ok(found.first().map(|b| (b.2, b.3)))
    }

    /// Where this edge's curve passes through rail end `q`, within `reach` (row `PF2040`):
    /// the edge meets the round there, at the rail's end, whether or not that is inside
    /// `wide`. `None` where it passes farther off.
    ///
    /// The round runs on tangent to the rail's face, so an edge of that face's that runs
    /// through the rail's end on to the next end face touches the round there rather than
    /// crossing it, and the crossing search ([`Self::nearest`]) need not see it. Brett's U
    /// part's slot wall cut through a rounded block's corner (half-width 40.1): the rail on
    /// the top round ends on its smooth seam with the corner sphere, a circle in the back
    /// wall's plane, and the back wall's short arc on the sphere is that circle.
    ///
    /// `q` is on the edge itself also at its end vertices, to `reach`; a closed edge has no point
    /// past its ends, and one over its curve's seam is read on its own turn.
    fn through(
        &self,
        cx: &Ctx<'_>,
        q: Point3,
        reach: f64,
        budget: &mut Budget,
    ) -> Result<Option<RailEnd>, GeomError> {
        let i = crate::foot::on_curve(self.curve.invert_within(q, None, budget, cx.stop))?;
        let f = i.foot();
        if f.distance > reach {
            return Ok(None);
        }
        let (t, held) = on_own_turn(&self.curve, &self.interval, q, f, reach, budget)?;
        let on = held || self.tips.iter().any(|w| (q - *w).length() <= reach);
        Ok(Some(if on {
            RailEnd::OnEdge((t, q))
        } else {
            RailEnd::PastEdge((t, q))
        }))
    }

    /// Whether crossing `hit` (`None`: none in reach) of this edge, at the round's end
    /// vertex, lies past its end `far` (0 its start) by more than `reach`: the cuts meet beyond
    /// that vertex (row `PF1003`). No crossing found is one past it only where the edge's
    /// line is known to meet the round on the edge's side of the corner (row `PF10625`).
    fn passed(&self, hit: Option<(f64, Point3)>, far: usize, reach: f64) -> bool {
        let Some((t, p)) = hit else {
            return self.side == MeetsAt::Past;
        };
        let beyond = if far == 0 {
            t < self.interval.min()
        } else {
            t > self.interval.max()
        };
        beyond
            && self
                .tips
                .get(far)
                .is_some_and(|w| (p - *w).length() > reach)
    }
}

/// One run's face with its ends and rails settled, before its surface is built (row
/// `BL47d`): a chain's faces are all made ready before any is built.
struct Ready {
    ends: [EndAt; 2],
    /// Each crest end's cap, measured where its rail crested (row NG4).
    caps: [Option<CrestAt>; 2],
    /// Per end, whether a rail ran past the end face onto its surface beyond (row `TB16`):
    /// the face's cut there runs on the extended face ([`OnFace::Extended`]).
    crossed: [bool; 2],
    /// Per end, whether it is an End of mixed convexity whose rail on the side of the round's
    /// convexity ends on the end face's surface continued (the pin's `RailXExtendedEdgeuse`,
    /// rows PF5770, PF5812): the face's cut there is read on its extended surface
    /// ([`OnFace::Extended`]), as the pin extends the end face.
    mixed: [bool; 2],
    /// Per end, the rail that ends past its side edge's far end (the pin's #15767).
    turned: [Option<crate::turned_back::TurnedBack>; 2],
    /// Whether the round fills a concave edge ([`Ctx::fills`]).
    fills: bool,
    along: Extent1d,
    overs: [Extent1d; 2],
    /// Per end, each rail's station on its cap's plane, where the two part ([`cap_stations`]).
    on_plane: [Option<[f64; 2]>; 2],
    exact: Option<(ExactRound, [Curve; 2])>,
    /// Which ends the trace is run on past before the net is built, so the net holds the end
    /// face's cut where it bulges past the rails' leaves (the pin's `extend_before` and
    /// `extend_after` at a corner that is no blend of several rounds): an End cut by one end
    /// face or on its plane (row `BL7n-a`, every such end, row `PF1008`), an open end cut by
    /// its free edges' plane (row `PF12158`), and an End cut by
    /// a chain of end faces that holds a face a rail ran past its end face onto (row
    /// `PF953`), whose cut crosses the edge between them past where the rails leave, or
    /// whose shared edges all meet the round past the rails' end stations ([`chain_past`]).
    /// The length is how far past those stations the crossing may lie, 0 where none is known.
    ahead: [Option<f64>; 2],
    /// Per rail and end, the proof owed where its crossing read a refusal as the pin reads it
    /// ([`crate::runout::crossing`], RD18): the end's vertex records it, as
    /// [`BlendFace::ends_owed`].
    owed: [[Option<Owed>; 2]; 2],
    /// The vertices where the plan has a corner of its own, which an end's cut does not walk
    /// round in place of an edge ending there ([`Ctx::round_far`], row `PF2326`).
    busy: Vec<VertexId>,
}

impl Ready {
    /// Row `PF997`: the run before the link past the chain's end ends at their join on the
    /// lens ([`EndAt::Lens`]), its trace run on to the join before its net is built (its
    /// rails leave short of it), so the net holds the join's section.
    fn lens(&mut self, p: &PastTheEnd, runs: &[Run]) -> Result<(), GeomError> {
        let (Some(slot), Some(link)) = (self.ends.get_mut(p.end), runs.get(p.link)) else {
            return Err(GeomError::PastEnd {
                edge: p.at.link,
                face: p.at.face,
            });
        };
        *slot = EndAt::Lens(p.at.join, p.at.face, Box::new((link.clone(), p.at.end)));
        if let Some(a) = self.ahead.get_mut(p.end) {
            *a = Some(0.0);
        }
        Ok(())
    }
}

/// Row `PT17`: the face of `run` with rail `j` over `overs[j]`, each end cut by the plane
/// `ends[end].2` square to the edge past the edge's end ([`EndAt::Square`], with the end
/// vertex and the face a refusal names there): the round on a cone wall as the sheet of the
/// solid [`crate::cone_wall`] takes away. The net is built over the rails' runs, to the
/// tolerance ([`NetFit::Exact`]).
///
/// # Errors
///
/// [`GeomError::Empty`] for empty runs, and [`build`]'s.
#[allow(clippy::too_many_arguments)]
pub(crate) fn square_ended(
    body: &Brep,
    run: &Run,
    ends: [(VertexId, FaceId, Frame); 2],
    overs: [Extent1d; 2],
    tol: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BlendFace, GeomError> {
    let [o0, o1] = overs;
    let along = Extent1d::new(o0.min().min(o1.min()), o0.max().max(o1.max()))
        .ok_or_else(|| GeomError::Empty { edge: run.lead() })?;
    let r = Ready {
        ends: ends.map(|(v, f, frame)| EndAt::Square(v, f, frame)),
        caps: [None, None],
        crossed: [false, false],
        mixed: [false, false],
        turned: [None, None],
        fills: false,
        along,
        overs,
        on_plane: [None, None],
        exact: None,
        ahead: [Some(0.0); 2],
        owed: [[None; 2]; 2],
        busy: Vec::new(),
    };
    let faces = build(
        body,
        run,
        r,
        tol,
        NetFit::Exact,
        NetBy::Fit,
        Proofs::Prove,
        res,
        budget,
        stop,
    )?;
    one_face(run, faces)
}

/// Where rail `l.rail()` of `run` ends at the leave `l`, the edge's own end there `own`: where
/// a sampled crossing was read to end beside its window ([`Leave::beside`]), else in the window
/// ([`leaves_at`]).
fn rail_end(run: &Run, own: f64, l: &Leave) -> f64 {
    l.beside
        .unwrap_or_else(|| leaves_at(run.blend().spine(), own, l.t(), &rail_turns(run, l.rail())))
}

/// Where rail `j` of `run` turns: its own joints.
pub(crate) fn rail_turns(run: &Run, j: usize) -> Vec<f64> {
    run.joints()
        .iter()
        .filter(|x| x.line().support == j)
        .map(scx_surface::blend::NetJoint::t)
        .collect()
}

/// Whether `spine` has a knot at `t`: for a joined spine (row `PF2406`), a joint, a knot of one
/// of its pieces or an end.
pub(crate) fn has_knot(spine: &Spine, t: f64) -> bool {
    match spine.single() {
        Some(Curve::Nurbs(n)) => n.knots().contains(&t),
        Some(_) => false,
        None => {
            spine.ends().contains(&Some(t)) || spine.breaks(t.next_down(), t.next_up()).contains(&t)
        }
    }
}

/// The spine parameter a rail's run ends at where it leaves its face in the certified window
/// `[a, b]`: the edge's `own` end where the window holds it and the spine has a knot there;
/// else a joint of the rail's own (`turns`, the run's
/// [`NetJoint`](scx_surface::blend::NetJoint)s on the rail's support)
/// that the window holds; else the window's middle. A run that ended within rounding of the
/// knot would put the knot in its net (row PF766); the pin's surface is skinned through the
/// traced sections and has no knot of the spine's.
///
/// A rail turns at its joints: past a support's knot line its curve may run on at an angle
/// (a NURBS face ruled past its rim, whose curvature stops there), and a face's rim is often
/// that line, so the crossing out of the face and the joint are one point, both enclosed.
/// Read at the window's middle the rail's edge kept a hair of the turned run past the joint,
/// a kink in its curve's last span (row PF5592, #33671's case 25836: 7.9e-11 past the joint
/// in a window of 1.3e-8); read at the joint, which the window holds as well, the edge ends
/// where the curve turns, as the pin's rail curve is cut at its station there.
fn leaves_at(spine: &Spine, own: f64, [a, b]: [f64; 2], turns: &[f64]) -> f64 {
    let knot = has_knot(spine, own);
    // the crossing's window is read to its parameter's rounding: at the spine domain's
    // magnitude (row PF1955: a rail leaving a wall ruled past its face at the corner where the
    // spine ends, its window 5e-17 short of the end knot `0`, read through the ruled span's
    // home there rather than the face's)
    let scale = match spine.single() {
        Some(Curve::Nurbs(n)) => {
            let d = n.domain();
            d.min().abs().max(d.max().abs())
        }
        _ => spine
            .ends()
            .iter()
            .flatten()
            .fold(0.0, |m: f64, x| m.max(x.abs())),
    };
    // half an ulp at that magnitude (the unit roundoff): a window one step past the knot at
    // the domain's own magnitude is not held (row PF766). Read by the window's distance from
    // the knot, exact where the two are that close (Sterbenz), not by the bound moved by the
    // slack, which rounds back onto the knot
    let slack = UNIT * scale.max(own.abs());
    let (lo, hi) = (a.min(b), a.max(b));
    if a - own <= slack && own - b <= slack && knot {
        own
    } else if let Some(&turn) = turns.iter().find(|&&x| lo <= x && x <= hi) {
        turn
    } else {
        0.5 * (a + b)
    }
}

/// The kernel's effective zero of a length at `p` ([`EFF_ZERO`] scaled as the curve shape
/// check scales it): points closer are one point.
pub(crate) fn zero_at(p: Point3) -> f64 {
    EFF_ZERO * (1.0 + p.x.abs().max(p.y.abs()).max(p.z.abs()))
}

/// One end of a rail or a cut for [`ends_meet`]: its curve, its pcurve on the blend, its
/// pcurves on the faces it bounds, and the end's parameter.
struct Leg<'a> {
    curve: &'a Curve,
    on_blend: &'a Curve2,
    lifts: &'a [&'a Curve2],
    from: f64,
}

/// Whether `inner` lies within `outer`.
fn span_within(inner: Extent1d, outer: Extent1d) -> bool {
    outer.min() <= inner.min() && inner.max() <= outer.max()
}

/// A rail's lift onto its support over a new span ([`lift_over`]).
#[derive(Debug, Clone)]
enum Lift {
    /// The lift and its bound stand: the span lies within the one they were proved over, or
    /// the rail is a pole (its curve and pcurves constant).
    Kept,
    /// The rail lifted again over the new span: the pcurve, its certified bound over that
    /// span, at least the old bound (the lift may reach `max(old, tol) + tol`, so the new
    /// bound can exceed the old), and whether the pcurve is [`pcurve_of`]'s closed form
    /// (else a projection).
    Dropped(Curve2, f64, bool),
    /// The drop is not proved within that reach: the rail keeps its span.
    Unproved,
}

/// Row PF5970 (t2 reviews 1220zzJZ, 1220zzKJ): the evidence for `rail`'s lift onto
/// `support` over its span changed to `over`. A rail's lift and bound are proved over its
/// span as it was, not over its pcurve's domain (a projected line runs on without end),
/// and a closed form is too: [`pcurve_of`] promises agreement within the resolution over
/// the span it was given only, so a line leaning off the support by less than that over a
/// short span is a closed form there and not past it. So a span within the old one keeps
/// the lift, a pole keeps it over any span, and any other growth lifts the rail again over
/// the whole new span with the resolution and tolerance `ask`, in its producers' order: a
/// closed form's rail by [`pcurve_of`] over the new span, its gap certified over that span
/// ([`within`], with the live budget: the closed form is read from samples, and a knot span
/// the samples miss can leave its support between them), and where that does not hold (or
/// the rail was not a closed form) by projection ([`projected`], as a piece's rail is in
/// row PF5338 s4d). Where neither is proved the lift is [`Lift::Unproved`].
///
/// # Errors
///
/// [`GeomError::Exhausted`] and [`GeomError::Stopped`] from the drop.
fn lift_over(
    rail: &FaceRail,
    over: Extent1d,
    support: &Surface,
    (res, tol): (Resolution, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Lift, GeomError> {
    if rail.pole || span_within(over, rail.over) {
        return Ok(Lift::Kept);
    }
    let old = rail.bound.unwrap_or(0.0);
    let reach = old.max(tol) + tol;
    // a closed form is read from samples (pcurve_of's own check): a candidate only, its gap
    // certified over the whole new span before it stands (t2 review 1220zzKP: a knot span
    // past the old trim rising 10.5e-6 between the samples read exact), asked first at the
    // search's own resolution at the span's ends (`Aim::finest`'s width, as row PF3159's
    // corner records): a closed form that lies on its support records about that, not the
    // tolerance (asked against the tolerance first, a rounded extruded cubic's rails
    // recorded 5e-6 and its tight box grew by it)
    if rail.closed_form
        && let Ok(pc) = pcurve_of(&rail.curve, support, over, res)
    {
        let ends = [over.min(), over.max()].map(|t| zero_at(rail.curve.point(t)));
        let first = (4.0 * ends[0].max(ends[1])).min(tol);
        match within(
            support,
            &pc,
            &rail.curve,
            over,
            &[first, tol, reach],
            budget,
            stop,
        ) {
            Ok((_, gap)) => return Ok(Lift::Dropped(pc, gap.max(old), true)),
            Err(Off::Gap(_)) => {}
            Err(Off::Exhausted(e)) => return Err(GeomError::Exhausted(e)),
            Err(Off::Stopped) => return Err(GeomError::Stopped),
        }
    }
    let ask = Projected { res, tol, reach };
    match projected(&rail.curve, support, over, ask, budget, stop) {
        Ok((pc, gap)) => Ok(Lift::Dropped(pc, gap.max(old), false)),
        Err(Off::Gap(_)) => Ok(Lift::Unproved),
        Err(Off::Exhausted(e)) => Err(GeomError::Exhausted(e)),
        Err(Off::Stopped) => Err(GeomError::Stopped),
    }
}

/// `over`, a traced cut's between its rails' feet, with an end that stands beside a knot of
/// `curve`, inside it, moved onto the knot. A foot falls where it falls: where the intersector
/// has a vertex of its curve there too, the two stand a rounding apart, and the span between
/// them, its points one place to the curve check ([`scx_curve::INNER_POLE_ZONE`]), reads as
/// two poles that coincide or a trim turning on itself (row PF4051). An end moves only where the
/// curve between it and the knot is certified no longer than that zone: a knot near in space can
/// be far along the curve, and what lies between would be lost. Each end keeps to its own
/// rail, the one whose foot it is (`rails`, start to end, and their reach): the knot must lie
/// within reach of that one, however near the other is. And the knot must do for the pcurves
/// (`images`). On any doubt an end stays, and so do both where nothing would be left between
/// them.
fn onto_knots(
    curve: &Curve,
    over: Extent1d,
    ([first, last], reach): ([Point3; 2], f64),
    images: &dyn Fn(f64) -> bool,
) -> Extent1d {
    let Curve::Nurbs(n) = curve else {
        return over;
    };
    let (lo, hi) = (over.min(), over.max());
    let kv = n.knot_vector();
    let near = |end: f64, k: f64, rail: Point3| {
        let zone = INNER_POLE_ZONE;
        (curve.point(k) - curve.point(end)).length() <= zone
            && Extent1d::new(end.min(k), end.max(k)).is_some_and(|run| {
                matches!(
                    curve.length_at_most(run, zone, TRAVEL_PIECES),
                    Ok(Some(true))
                )
            })
            && (curve.point(k) - rail).length() <= reach
            && images(k)
    };
    let inside = |k: &f64| *k > lo && *k < hi;
    let up = kv.breakpoints_from(lo).map(|(k, _)| k).find(|&k| k > lo);
    let down = kv
        .breakpoints_down_from(hi)
        .map(|(k, _)| k)
        .find(|&k| k < hi);
    let start = up
        .filter(inside)
        .filter(|&k| near(lo, k, first))
        .unwrap_or(lo);
    let end = down
        .filter(inside)
        .filter(|&k| near(hi, k, last))
        .unwrap_or(hi);
    if start < end {
        Extent1d::new(start, end).unwrap_or(over)
    } else {
        over
    }
}

/// Pieces a certified length takes for an end's travel ([`ends_meet`]): a reach's run of a
/// curve settles in a few; where it does not, the end stays.
const TRAVEL_PIECES: usize = 64;

/// Where a rail's end and a cut's end meet on the blend (row PF5970): the crossing of their
/// pcurves there, resolved to the chart's effective zero ([`pcurves_meet`]), taken only
/// where it lies on each curve and each of its pcurves as they stand (in a bounded domain:
/// a meeting past one would carry the curves past their fit's evidence), each end's run to
/// it is certified no longer than `reach` along its curve, and the two curves' points there
/// are within `gap`. `None` otherwise: the ends then stay as they are, and nothing claims
/// they meet.
fn ends_meet(rail: &Leg<'_>, rib: &Leg<'_>, reach: f64, gap: f64) -> Option<(f64, f64)> {
    let (t, s) = pcurves_meet([rail.on_blend, rib.on_blend], [rail.from, rib.from])?;
    for (leg, x) in [(rail, t), (rib, s)] {
        let on = |d: ParamDomain| d.holds(x);
        if !(on(leg.curve.domain())
            && on(leg.on_blend.domain())
            && leg.lifts.iter().all(|c| on(c.domain())))
        {
            return None;
        }
        let run = Extent1d::new(leg.from.min(x), leg.from.max(x))?;
        if run.length() > 0.0
            && !matches!(
                leg.curve.length_at_most(run, reach, TRAVEL_PIECES),
                Ok(Some(true))
            )
        {
            return None;
        }
    }
    ((rail.curve.point(t) - rib.curve.point(s)).length() <= gap).then_some((t, s))
}

/// Newton steps for two pcurves' crossing ([`pcurves_meet`]): from starts within a reach of
/// the crossing the step converges quadratically, to rounding in a handful; the steps stop
/// where the residual no longer falls.
const MEET_STEPS: usize = 32;

/// Where pcurves `a` and `b` on one surface cross, from parameters `start`: Newton's method on
/// `a(s) - b(t) = 0`, run until the residual no longer falls (rounding). `None` unless the
/// residual it ends at is within the chart's effective zero there: a residual that fell but
/// stays wider is no crossing (the two may never meet), nor are parallel pcurves.
fn pcurves_meet([a, b]: [&Curve2; 2], start: [f64; 2]) -> Option<(f64, f64)> {
    let [mut s, mut t] = start;
    let residual = |s: f64, t: f64| a.point(s) - b.point(t);
    let mut r = residual(s, t);
    for _ in 0..MEET_STEPS {
        let da = a.jet::<1>(s, Approach::Above).d[0];
        let db = b.jet::<1>(t, Approach::Above).d[0];
        // [da, -db] (ds, dt) = -r
        let det = db.x * da.y - da.x * db.y;
        if det == 0.0 || !det.is_finite() {
            return None;
        }
        let ds = (r.x * db.y - db.x * r.y) / det;
        let dt = (r.x * da.y - da.x * r.y) / det;
        let (ns, nt) = (s + ds, t + dt);
        let nr = residual(ns, nt);
        if !(nr.length() < r.length()) {
            break;
        }
        (s, t, r) = (ns, nt, nr);
    }
    let at = a.point(s);
    (r.length() <= EFF_ZERO * (1.0 + at.x.abs().max(at.y.abs()))).then_some((s, t))
}

/// The side of the spine parameter `t`, an end of the round between `rails`, that the round
/// lies on: below at its high parameter, above at its low one, whichever way the chain is
/// walked (row PF6407: the ends are told by their parameters, not their order). A touch
/// circle there is the round's own only as its own side's centres run.
fn into_kept(t: f64, rails: &[FaceRail; 2]) -> Approach {
    kept_side(t, rails.each_ref().map(|r| [r.over.min(), r.over.max()]))
}

/// [`into_kept`] for rails whose ends are at `ends`, in either order.
pub(crate) fn kept_side(t: f64, ends: [[f64; 2]; 2]) -> Approach {
    let [[a, b], [c, d]] = ends;
    if t + t > a.min(b).min(c.min(d)) + a.max(b).max(c.max(d)) {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// Checks that each rail of `run` at spine parameter `t` (the open end `v`'s section) lies
/// within `reach` of a free edge of its support at `v` ([`EndKind::Open`]): the section is
/// then the end between the free edges, as the pin's interpolated end curve is where the free
/// edges cross the round square to its spine.
///
/// # Errors
///
/// [`GeomError::OpenOffSection`] where a rail's point is on no free edge there.
fn open_on_free_edges(
    body: &Brep,
    run: &Run,
    e: EdgeId,
    v: VertexId,
    t: f64,
    reach: f64,
) -> Result<(), GeomError> {
    let off = GeomError::OpenOffSection { edge: e, vertex: v };
    let vertex = body.vertex(v).ok_or(off)?;
    for (s, face) in run.blend().supports().iter().zip(run.faces()) {
        let p = s.surface().point(s.rail().point(t));
        let on = vertex.edges().any(|x| {
            let free = x.fins().nth(1).is_none() && x.fins().any(|f| f.face == face);
            free && crate::chain::curve_of(body, x.id()).is_ok_and(|(curve, [a, b])| {
                Extent1d::new(a, b).is_some_and(|over| {
                    matches!(
                        curve.invert(p, Some(&over)),
                        Ok(scx_curve::Inversion::Inside(foot)) if foot.distance <= reach
                    )
                })
            })
        });
        if !on {
            return Err(off);
        }
    }
    Ok(())
}

/// Row PF5642 (t2 zzDC): whether an end the march handed over at the boundary hit
/// ([`crate::trace::Run::handed`]), its rails ending `ends`, is carried on to its join: a rail
/// that left its face there ([`TraceEnd::Boundary`]) rolls on past its exit across a smooth
/// seam (`rolls`, per rail). A Join rail's own leave carries nothing: it ended at the march's
/// last knot with the other.
fn handed_join_carried(ends: [TraceEnd; 2], rolls: [bool; 2]) -> bool {
    ends.iter()
        .zip(rolls)
        .any(|(e, r)| r && matches!(e, TraceEnd::Boundary { .. }))
}

/// A run's face made ready: its ends, rails and exact round, if any.
#[allow(clippy::too_many_arguments)]
#[expect(
    clippy::too_many_lines,
    reason = "one run's face: its two ends, its rails and its exact round are read from each other"
)]
fn ready(
    body: &Brep,
    plan: &Plan,
    run: &Run,
    leaves: &[Leave],
    seams: [Option<crate::plan::SeamEnd>; 2],
    balls: &[VertexId],
    tol: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Ready, GeomError> {
    let e = run.lead();
    let blend = run.blend();
    for (s, face) in blend.supports().iter().zip(run.faces()) {
        if Implicit::of(s.surface()).is_none()
            && !matches!(s.surface(), Surface::Nurbs(_) | Surface::Procedural(_))
        {
            return Err(GeomError::NeedsFitter { face });
        }
    }
    let empty = |_| GeomError::Empty { edge: e };
    let along = run.along(body).map_err(empty)?;
    let [start, end] = along.ends(body).map_err(empty)?;
    let verts = (start, end);
    let leave = |j: usize, end: usize| leaves.iter().find(|l| l.rail() == j && l.end() == end);
    let mut owed: [[Option<Owed>; 2]; 2] = [[None; 2]; 2];
    // as wide as its face, near enough, on a net: the rail is shown short of the far end by its crossing,
    // or the blend is refused as undecided, as the trace refuses it on the end (row PF8754). No
    // `RunOut`: that is tried again on planes (row PF835), which leaves the same pair of faces undecided
    if crate::corner::bend_of(plan, e) == Some(crate::Bend::Convex)
        && let Ok((curve, [from, to])) = along.curve(body)
    {
        let mid = 0.5 * (from + to);
        let [a, b] = blend.supports();
        let feet = [a, b].map(|s| s.surface().point(s.rail().point(mid)));
        let at = (curve.point(mid), feet);
        let ends = crate::runout::far_ends(body, &along, run.faces(), at, true, tol, budget, stop)
            .map_err(tangency_halt)?;
        owed = ends.retried;
        for far in ends.value {
            // planes tell a rail on the end; a net's was refused before the trace
            if !feet.get(far.rail).is_some_and(|&p| far.untold(p))
                && !leave(far.rail, far.end).is_some_and(|l| far.shown_short(l))
            {
                let (edge, boundary) = (e, far.side);
                return Err(GeomError::RollOn {
                    cause: crate::TraceError::Undecided { edge, boundary },
                });
            }
        }
    }
    let split_faces = |end: usize| crate::corner::split_faces(plan, run, end);
    // each rail's run: from where it leaves (the certified window's middle), else the middle
    // of the trace's bracket where it met its face's boundary, else the traced end
    let mut runs = run.rails();
    // a closed edge's rail that met its face's boundary with no leave across it met the
    // face's own seam; one that ends at a roll-on's seam (row PF2075, a piece round a closed
    // chain) ends at its crossing there
    if verts.0 == verts.1 {
        for (j, (traced, face)) in run.ends().iter().zip(run.faces()).enumerate() {
            for (end, at) in traced.iter().enumerate() {
                if matches!(at, TraceEnd::Boundary { .. })
                    && leave(j, end).is_none()
                    && seams.get(end).is_none_or(Option::is_none)
                {
                    return Err(GeomError::AtSeam { edge: e, face });
                }
            }
        }
    }
    let (curve, tv) = along.curve(body).map_err(empty)?;
    for ((j, r), traced) in runs.iter_mut().enumerate().zip(run.ends()) {
        for (((end, t), at), own) in r.iter_mut().enumerate().zip(traced).zip(tv) {
            let traced_to = *t;
            if let Some(l) = leave(j, end) {
                *t = rail_end(run, own, l);
            } else if let TraceEnd::Boundary { bracket: [a, b] } = at {
                *t = 0.5 * (a + b);
            }
            // a rail that ends at its exit's inside parameter (row PF9858) has no curve past it
            if let TraceEnd::Boundary { bracket: [on, off] } = at
                && traced_to == on
                && (*t - on) * (off - on) > 0.0
            {
                *t = traced_to;
            }
        }
    }
    // at a smooth vertex's cap (row BL10) both rails stop at the vertex's spine parameter,
    // once each rail is on its face up to it: its trace left the face no earlier (a bracket
    // holding the vertex is the face's own edge in the cap plane)
    let kinds = [verts.0, verts.1].map(|v| plan.corner(v).map(crate::Corner::kind));
    ends_apart(body, run, kinds, tv)?;
    // the end faces' cut where a rail runs past its end face onto the face beyond (row
    // BL16-cove): the end faces' cut crosses that face too, no free cap
    let chained = |v: VertexId, end: usize| {
        let (Some(a), Some(b), Some(c)) = (leave(0, end), leave(1, end), plan.end_others(v)) else {
            return false;
        };
        crate::corner::end_chain(body, &c, split_faces(end), [a.onto(), b.onto()]).is_some()
    };
    // a smooth vertex's cap (row BL10), or a crowded end's free cap (row BL14i)
    let mut capped = [false; 2];
    // each rail's station, in support order, and the end face of a cap on that face's plane
    // (row PF922)
    let mut on_plane: [Option<(FaceId, [f64; 2])>; 2] = [None, None];
    // the cliff's end face a free cap is put on (row PF923)
    let mut cliff: [Option<FaceId>; 2] = [None, None];
    // the plane square to the edge of a smooth vertex's cap the rails cross apart (row PF973)
    let mut square: [Option<Frame>; 2] = [None, None];
    // the surface swept between two curved side edges, where a cap is on one (row PF13441)
    let mut swept: [Option<Surface>; 2] = [None, None];
    let at = capped
        .iter_mut()
        .zip(&mut on_plane)
        .zip(&mut square)
        .zip(&mut cliff)
        .zip(&mut swept);
    for (((((slot, plane), sq), wall), swept), (end, v)) in at.zip([(0, verts.0), (1, verts.1)]) {
        let e = along.at_end(end);
        *slot = match plan.corner(v).map(crate::Corner::kind) {
            Some(CornerKind::End(EndKind::AtSmooth { .. })) => {
                let at_v = tv.get(end).copied();
                // a ball whose radius changes touches along a circle that leans off the cap's
                // plane: that plane's cut of the round is the rib (row PF6401)
                if let Some(cap) = crate::corner::smooth_cap(body, plan, v, e)
                    && let Surface::Plane(p) = &cap.plane
                    && (law_varies(blend) || cap.spokes.iter().any(|s| Some(s.t) != at_v))
                {
                    *plane = Some((cap.spokes[0].face, cap.spokes.map(|s| s.t)));
                    *sq = Some(*p.frame());
                }
                true
            }
            // a run-out end no end face cuts, capped at the vertex (row PT6); one whose rail
            // misses its side edge on the end face, that edge nearest the rail at the vertex,
            // capped there as at a smooth vertex (row PF4311)
            Some(CornerKind::End(EndKind::RunsOut)) => {
                // a ledge-class end (row PF6133) whose cap is not proved is refused by its end
                // face, never cut by it instead
                crate::free_cap::on_tangent_plane(plan, v, e)
                    .map_err(|face| GeomError::EndPlane { edge: e, face })?;
                if let Some(cap) = crate::corner::runout_cap(body, plan, v, e) {
                    // on a tangent plane the rails cross off the vertex's section (row PF6378)
                    let at_v = tv.get(end).copied();
                    if crate::free_cap::ledge_plane(body, plan, v, e).is_some()
                        && let Surface::Plane(p) = &cap.plane
                        && cap.spokes.iter().any(|s| Some(s.t) != at_v)
                    {
                        *plane = Some((cap.spokes[0].face, cap.spokes.map(|s| s.t)));
                        *sq = Some(*p.frame());
                    }
                    true
                } else if let Some(cap) =
                    crate::corner::missed_side_cap(body, plan, v, e, budget, stop)?
                {
                    let at_v = tv.get(end).copied();
                    if let Surface::Plane(p) = &cap.plane
                        && cap.spokes.iter().any(|s| Some(s.t) != at_v)
                    {
                        *plane = Some((cap.spokes[0].face, cap.spokes.map(|s| s.t)));
                        *sq = Some(*p.frame());
                    }
                    true
                } else {
                    false
                }
            }
            // an open end (#24959): the rails stop at the vertex's section, on the free edges
            Some(CornerKind::End(EndKind::Open)) => true,
            Some(CornerKind::End(EndKind::OnEndFace)) => {
                let cap = crate::free_cap::free_cap(body, plan, (v, e), budget, stop)?
                    .map_err(|face| GeomError::EndPlane { edge: e, face })?;
                *plane = cap
                    .as_ref()
                    .and_then(|c| Some((c.on?, c.spokes.map(|s| s.t))));
                // a cap on a plane the rails cross off the vertex's section and no face's: a
                // ledge's tangent plane (row PF6378), or the side edges' (row PF6385)
                let at_v = tv.get(end).copied();
                if let Some(cap) = &cap
                    && cap.tilted
                    && let Surface::Plane(p) = &cap.plane
                    && cap.spokes.iter().any(|s| Some(s.t) != at_v)
                {
                    *plane = Some((cap.spokes[0].face, cap.spokes.map(|s| s.t)));
                    *sq = Some(*p.frame());
                }
                if let Some(cap) = &cap
                    && !matches!(cap.plane, Surface::Plane(_))
                {
                    *plane = Some((cap.spokes[0].face, cap.spokes.map(|s| s.t)));
                    *swept = Some(cap.plane.clone());
                }
                match cap {
                    // the cap on a cliff's end face comes before the cut (row PF923). A
                    // ledge's cap (row PF6133) is that end's own, whatever face its rails run
                    // on to: put on the nose it would be cut round the cylinder's seam (row
                    // PF6137)
                    Some(cap)
                        if cap.on.is_none()
                            && cap.beside.is_none()
                            && crate::free_cap::ledge_plane(body, plan, v, e).is_none()
                            && chained(v, end) =>
                    {
                        *wall = crate::corner::cliff_face(body, plan, &cap);
                        wall.is_some()
                    }
                    cap => cap.is_some(),
                }
            }
            // two rounds ending apart (row BL38b)
            // each round's cap is built into its wall where it has one (rows PF993, PF1018)
            Some(CornerKind::Turn) => crate::free_cap::two_caps(body, plan, v, budget, stop)?
                .is_some_and(|caps| {
                    *wall = caps.iter().find(|c| c.edge == e).and_then(|c| c.wall);
                    true
                }),
            // three chords or chamfers at a saddle vertex, each ending apart on its free cap
            // before their mitre (rows PF5183, PF5184)
            Some(CornerKind::Meet {
                bend: Some(crate::Bend::Concave),
            }) => crate::saddle_mitre::mitred(body, plan, v, budget, stop)?.is_some(),
            _ => false,
        };
    }
    // a roll-on's seam end (row BL47b) is at its crossing, not at the vertex's cap
    let capped = [0, 1].map(|end| {
        capped.get(end).copied().unwrap_or(false) && seams.get(end).is_some_and(Option::is_none)
    });
    // an open end whose free edges leave the vertex's section (the pin's `calc_fillet_end`):
    // both on one plane, the round cut by that plane (row BCE3-1); on no one plane, the pin's
    // uv conic or Hermite (row BCE5-1). Each rail ends on its free edge
    let mut open_cut: [Option<OpenEnd>; 2] = [None, None];
    let at = open_cut.iter_mut().zip(capped).zip(kinds).zip(tv);
    for (end, ((((slot, cap), kind), t), v)) in at.zip([verts.0, verts.1]).enumerate() {
        let e = along.at_end(end);
        if cap
            && kind == Some(CornerKind::End(EndKind::Open))
            && open_on_free_edges(body, run, e, v, t, run.one_point(tol)).is_err()
        {
            *slot = crate::corner::open_end(body, run, (e, v, end), tol, budget, stop)?;
        }
    }
    // the spine's length per unit of its parameter, a straight one's where a cap is on an end face
    let rate = Extent1d::new(tv[0], tv[1])
        .and_then(|over| crate::corner::straight_rate(curve, over, tol))
        .map_or(1.0, Vec3::length);
    // the edge of the face a capped rail ends on can lie in the cap's plane (a ruling an arc rim
    // runs past): the trace's parameter there and the vertex's are one, read two ways, and may
    // come apart by their rounding
    let rounding = 4.0 * f64::EPSILON * tv.iter().fold(0.0_f64, |m, t| m.max(t.abs()));
    if capped.iter().any(|&c| c) {
        let rails = runs.iter_mut().zip(run.ends()).zip(run.faces());
        for (j, ((r, traced), face)) in rails.enumerate() {
            let at_ends = r
                .iter_mut()
                .zip(traced)
                .zip(capped)
                .zip(tv)
                .zip(on_plane)
                .zip(open_cut)
                .zip([(-1.0, verts.0), (1.0, verts.1)]);
            for ((((((slot, at), cap), t), plane), open), (out, v)) in at_ends {
                if !cap {
                    continue;
                }
                let on = plane.and_then(|(f, ts)| Some((f, *ts.get(j)?)));
                let cut = open.and_then(|o| o.ts().get(j).copied());
                let t = on.map(|(_, t)| t).or(cut).unwrap_or(t);
                let reached = match at {
                    TraceEnd::Boundary {
                        bracket: [_, t_out],
                    } => t_out,
                    TraceEnd::RunsOut { t: at } => at,
                    TraceEnd::Join { .. } | TraceEnd::Vanishes { .. } => t,
                };
                let past = out * (reached - t);
                match on {
                    // the foot on a side edge is where the rail leaves its face: the two
                    // agree to the rail's own bound
                    Some((face, _)) if !(past * rate >= -(run.one_point(tol))) => {
                        return Err(GeomError::EndPlane { edge: e, face });
                    }
                    // an open end's rail crosses the free edges' plane where it leaves its
                    // face across its free edge: the two agree to the rail's own bound
                    None if cut.is_some() => {
                        if !(past * rate >= -(run.one_point(tol))) {
                            return Err(GeomError::OpenOffSection { edge: e, vertex: v });
                        }
                    }
                    None if !(past >= -rounding) => {
                        return Err(GeomError::CapShort { edge: e, face });
                    }
                    _ => {}
                }
                *slot = t;
            }
        }
    }
    // a rail that runs out at an end face (row BL35) ends where it crosses its support's
    // edge on that face; the end is then the face's cut
    let mut run_out = [None; 2];
    let mut spokes = [None; 2];
    // an end's rail that ran out short of its support's dipping edge (row NG4)
    let mut crests: [Option<usize>; 2] = [None; 2];
    // each crest's cap, measured as its rail crests
    let mut caps: [Option<CrestAt>; 2] = [None, None];
    // A crest needs an open, fixed-law section with no pole. On a net the
    // section must be in the cap plane (see net_crest). A held chamfer
    // of revolution can also have facing crests across seams (PF1992 R2).
    let revolves = held_revolution(blend, tol);
    let open = !law_varies(blend)
        && !run.closes().iter().any(Option::is_some)
        && run.closed().and_then(|c| c.pole).is_none();
    let exact = open && (run.exact().is_some() || revolves);
    // A straight round between flat faces is a net where a face is written as a spline: its sections are plane
    // there too, each square to the edge. Read once, and only where an end asks.
    let mut flat = (!open || exact || !may_be_between_flats(blend)).then_some(false);
    // an end whose rail crossed the end face's surface beyond the face (row TB16)
    let mut crossed_past = [false; 2];
    let mut mixed = [false; 2];
    // the ends whose rail ends past its side edge's far end ([`crate::turned_back`])
    let mut turned = [None, None];
    for (end, (v, kind)) in [verts.0, verts.1].into_iter().zip(kinds).enumerate() {
        let e = along.at_end(end);
        // (an end capped at the vertex is cut by its cap, not by an end face: row PT6's has
        // none, row PF4311's rail misses its side edge on one)
        if kind != Some(CornerKind::End(EndKind::RunsOut))
            || seams.get(end).is_some_and(Option::is_some)
            || capped.get(end).copied().unwrap_or(false)
        {
            continue;
        }
        let Some(f) = crate::runout::end_face(body, plan, v, e) else {
            continue;
        };
        let reach = run.one_point(tol);
        for (k, (r, traced)) in runs.iter_mut().zip(run.ends()).enumerate() {
            // a rail stopped on a real edge past its side edge's far end: not continued across
            // it, the End of mixed convexity refused naming its fit (row PF1095)
            if let Some(&t_v) = tv.get(end)
                && crate::runout::overflows_real_edge(body, plan, v, e, k, f)
            {
                let refused = GeomError::RunOut {
                    edge: e,
                    face: f,
                    end: Some(v),
                };
                return Err(
                    match end_fit(
                        body,
                        run,
                        (e, k, f, v),
                        (t_v, end),
                        |_| Ok(true),
                        budget,
                        stop,
                    ) {
                        Ok(found) => found.unwrap_or(refused),
                        Err(m) => fit_missed(m, refused),
                    },
                );
            }
            let (Some(TraceEnd::RunsOut { t: reached }), Some(&t_v), Some(&inner)) =
                (traced.get(end), tv.get(end), r.get(1 - end))
            else {
                continue;
            };
            // a rail traced past its face to both ends of the run may lie on the face wholly past
            // one of them (row PF7802): its end at each is looked for from the middle of the
            // rail, or the far side of a round end face would be met first
            let inner = match (traced, run.past().get(k), run.faces().get(k)) {
                ([TraceEnd::RunsOut { .. }, TraceEnd::RunsOut { .. }], Some(true), Some(&on))
                    if let Some(r) = crate::turn::circle_of(run.blend()) =>
                {
                    match crate::enters_past_end::rail_middle(body, &along, on, r, budget, stop) {
                        Ok(at) => at.unwrap_or(inner),
                        Err(crate::TraceError::Exhausted(x)) => {
                            return Err(GeomError::Exhausted(x));
                        }
                        Err(crate::TraceError::Stopped) => return Err(GeomError::Stopped),
                        Err(_) => inner,
                    }
                }
                _ => inner,
            };
            // an end whose side edge runs on across seams' vertices to the chain's other
            // end: its crest may lie on the pieces beyond (row PF4831)
            let facing = (exact || flat != Some(false))
                && run
                    .faces()
                    .get(k)
                    .is_some_and(|&sk| faces_chain_end(body, plan, e, v, sk, f))
                && (exact || told_flat(&mut flat, blend, tol, budget, stop)?);
            let crossed = crate::runout::crossing(
                body,
                run,
                k,
                f,
                v,
                [t_v, *reached, inner],
                reach,
                facing,
                budget,
                stop,
            );
            if let (Some(o), Some(slot)) = (
                crossed.retried,
                owed.get_mut(k)
                    .and_then(|e: &mut [Option<Owed>; 2]| e.get_mut(end)),
            ) {
                *slot = Some(o);
            }
            // the rail whose side edge bends as the round does at an End of mixed convexity
            // ends on the end face's surface continued (the pin's `RailXExtendedEdgeuse`, row
            // PF5812): a crossing short of the vertex lies on the side edge continued back past
            // it, off the face, and the face is extended over the round ([`Ready::mixed`]).
            // perf: read only for a crossing short of the vertex by more than the reach; at or
            // past the vertex the cut lies on the bounded face, the same rib
            if let Ok((t, false)) = crossed.value
                && (if end == 0 { t - t_v } else { t_v - t }) > reach
                && extends(body, run, (v, f), k, t_v, budget, stop)?
                && let Some(slot) = mixed.get_mut(end)
            {
                *slot = true;
            }
            let crossed = crossed.value;
            let crossed = crossed.map(|(t, beyond)| {
                if beyond && let Some(slot) = crossed_past.get_mut(end) {
                    *slot = true;
                }
                t
            });
            let crested = matches!(crossed, Err(crate::runout::Missed::Crest(_)));
            // where the rim runs on, asked, across an opening of several walls, the round
            // passes over them to its other side (row PF8692): a cap here would leave what
            // stands between the walls and the rail
            if crested
                && let Some(&on) = run.faces().get(k)
                && crate::past_opening::runs_on_across(body, |x| holds(plan, x), (e, v), on)
            {
                return Err(GeomError::PassesOverEndFace {
                    edge: e,
                    face: f,
                    fits: 0.0,
                });
            }
            // a rail nearest its dipping edge short of it ends there, capped (row NG4); one
            // per end
            let free = crested && crests.get(end).is_some_and(Option::is_none);
            let crestable = free && (exact || told_flat(&mut flat, blend, tol, budget, stop)?);
            let oblique = free
                && open
                && !crestable
                && crate::corner::bend_of(plan, e) == Some(crate::Bend::Convex)
                && matches!(
                    body.face(f).map(scx_brep::Face::surface),
                    Some(Surface::Plane(_))
                )
                && rim_section(blend, k);
            let free = crestable || oblique;
            let found = match spoke_or(body, run, (k, f, v), reach, crossed, spokes.get_mut(end)) {
                Err(crate::runout::Missed::Crest(t)) if free => {
                    if let Some(slot) = crests.get_mut(end) {
                        *slot = Some(k);
                    }
                    let t = if oblique
                        && let Some(s) = blend.supports().get(k)
                        && let Some(Surface::Plane(stop)) =
                            body.face(f).map(scx_brep::Face::surface)
                    {
                        // where the rail stays off the crest, `Ctx::net_crest` refuses it
                        rim_crest(blend, k, stop, t)
                            .and_then(|at| station_at(s, at.tp, t, [inner, *reached], tol))
                            .unwrap_or(t)
                    } else {
                        t
                    };
                    #[cfg(test)]
                    let t = crate::end_unread::beside(t, end, stop);
                    Ok(t)
                }
                found => found,
            };
            let concave = crate::corner::bend_of(plan, e) == Some(crate::Bend::Concave);
            let t = match found {
                Ok(t) => t,
                // a rail that crossed its side edge's line past the far end W, where the end
                // face stops, ends there, on the end face's surface beyond the face (the pin's
                // `rail_passes_side_edge_end`, #17590, #22188, row PF1596): the end is cut as
                // at an end face ([`crate::turned_back`]). A net's end face may end at W, and
                // the rail then crosses nothing on it: read so for a concave edge alone (row
                // PF7332), which adds material up to the end face's plane; a convex round's end
                // face may run on smoothly past W, where it does not turn back (row PF1863)
                Err(m)
                    if (matches!(m, crate::runout::Missed::PastFar(_))
                        || matches!(m, crate::runout::Missed::NoCrossing) && concave)
                        && let Some(tb) =
                            turned_end(body, plan, run, (v, f), tol, budget, stop)?
                        && tb.rail == k =>
                {
                    let runs_on = end_runs_on(body, plan, e, &tb, budget, stop)?;
                    // the trace stopped short of where the blend runs on to (row PF8754)
                    if runs_on.value {
                        return Err(missed_end(
                            body,
                            run,
                            (e, k, f, v),
                            end,
                            [t_v, *reached, inner],
                            m,
                            budget,
                            stop,
                        ));
                    }
                    if let (Some(o), Some(slot)) = (
                        runs_on.retried,
                        owed.get_mut(k).and_then(|r| r.get_mut(end)),
                    ) {
                        *slot = Some(o);
                    }
                    if let Some(slot) = turned.get_mut(end) {
                        *slot = Some(tb);
                    }
                    tb.t
                }
                Err(m) => {
                    return Err(missed_end(
                        body,
                        run,
                        (e, k, f, v),
                        end,
                        [t_v, *reached, inner],
                        m,
                        budget,
                        stop,
                    ));
                }
            };
            if let Some(slot) = r.get_mut(end) {
                *slot = t;
            }
            // the cap measured as soon as its rail crests: a grazing one refuses here, before
            // the other rail runs on, as early as a missed crossing refused before
            if crests.get(end).copied().flatten() == Some(k)
                && let Some(slot) = caps.get_mut(end)
            {
                let refused = GeomError::RunOut {
                    edge: e,
                    face: f,
                    end: Some(v),
                };
                let [a, b] = *r;
                let over = Extent1d::new(a, b).ok_or(refused)?;
                let (Some(s), Some(sk)) = (blend.supports().get(k), run.faces().get(k).copied())
                else {
                    return Err(refused);
                };
                // Only two rail points enter the crest construction. A
                // non-circular rim's are the ball's own feet at the crest,
                // and a traced one that only tells the round's side.
                let rim = if oblique
                    && let Some(Surface::Plane(stop)) = body.face(f).map(scx_brep::Face::surface)
                {
                    Some(rim_crest(blend, k, stop, if end == 0 { a } else { b }).ok_or(refused)?)
                } else {
                    None
                };
                let curve = if oblique {
                    None
                } else {
                    Some(analytic_rail(run, s, over, tol).ok_or(refused)?)
                };
                let point = |t| match &curve {
                    Some(c) => c.point(t),
                    None => s.surface().point(s.rail().point(t)),
                };
                let fills = crate::corner::bend_of(plan, e) == Some(crate::Bend::Concave);
                let on = CrestOn {
                    body,
                    run,
                    tol,
                    res,
                    stop,
                    rim,
                };
                // a cap that fails is refused as the pin refuses a failed end, naming the
                // radius that fits where one does
                let facing = faces_chain_end(body, plan, e, v, sk, f);
                let cap =
                    match crest_at(on, &point, over, sk, end, v, f, k, (fills, facing), budget) {
                        Err(refused @ GeomError::RunOut { .. }) => {
                            let at = (e, k, f, v);
                            Err(
                                // a crest's rail turned back short of its side edge: the pin's
                                // edges failing, its vertices found
                                match end_fit(body, run, at, (t_v, end), |_| Ok(true), budget, stop)
                                {
                                    Ok(found) => found.unwrap_or(refused),
                                    Err(m) => fit_missed(m, refused),
                                },
                            )
                        }
                        built => built,
                    };
                *slot = Some(cap?);
            }
        }
        if let Some(slot) = run_out.get_mut(end) {
            *slot = Some(f);
        }
    }
    // row PF1992 R2: a held chamfer's net turned about its axis whose two ends crest on one
    // rail facing each other across the turn (the pin's #32020 ends meeting, closed round
    // the axis) meets on one section, the middle of the gap between the crests, as insert
    // runs facing ends on to it ([`crate::insert`]'s `facing_crests`): that rail's run is
    // the one turn from it, so the net's two end sections are the one section turned once,
    // and its sides close rather than overlap within the tolerance. So does a ball's net on an
    // oblique rim that runs round to its own start (its crests are the only others on a net)
    if (revolves || run.exact().is_none())
        && let Some(tau) = (blend.spine().single()).and_then(|c| c.domain().period())
        && let [Some(k), Some(j)] = crests
        && k == j
        && let [Some(c0), Some(c1)] = &caps
        && c0.far == verts.1
        && c1.far == verts.0
        && let (Some(s), Some(r)) = (blend.supports().get(k), runs.get_mut(k))
    {
        let at = |t: f64| s.surface().point(s.rail().point(t));
        let gap = r[1] - r[0] - tau;
        // across the turn (not two ends on one side of it), the rail's ends one point
        if gap.abs() < 0.5 * tau && (at(r[0]) - at(r[1])).length() <= 4.0 * tol + run.bound() {
            let mid = r[0] + 0.5 * gap;
            *r = [mid, mid + tau];
        }
    }
    crate::handoff::extend(
        body,
        plan,
        run,
        [verts.0, verts.1],
        &mut runs,
        seams.map(|s| s.is_some()),
        run.one_point(tol),
        budget,
    )?;
    close_touching(run, &mut runs, body.resolution().approx().mm());
    seam_runs(&mut runs, seams);
    // a rail that ends past its side edge's far end, where the end face stops (the pin's
    // #15767): it ends where it crosses that edge's line, on the end face's surface beyond
    // the face, and the end face cuts the round there ([`crate::turned_back`])
    // A rail rolled onto the face beyond its support whose end face's edge there turns back
    // (the pin's `rolled_rail_turns_back`, #15767 case 1) ends where it crosses the end
    // face's surface, inside the face it rolled onto, read first: its end face is the
    // rolled-off face's neighbour, which [`end_face`] does not name
    for (slot, (end, v)) in turned.iter_mut().zip([(0, verts.0), (1, verts.1)]) {
        let e = along.at_end(end);
        if slot.is_some()
            || kinds.get(end).copied().flatten() != Some(CornerKind::End(EndKind::OnEndFace))
            || capped.get(end).copied().unwrap_or(true)
            || seams.get(end).is_some_and(Option::is_some)
        {
            continue;
        }
        for (k, (r, face)) in runs.iter().zip(run.faces()).enumerate() {
            let (Some(&to), Some(&from)) = (r.get(end), r.get(1 - end)) else {
                continue;
            };
            let rolled = crate::turned_back::rolled_turned_back(
                body,
                plan.rolled_over(),
                run,
                k,
                v,
                [from, to],
                budget,
                stop,
            )
            .map_err(|m| match m {
                crate::runout::Missed::Unread => GeomError::EndUnread {
                    edge: e,
                    face,
                    end: v,
                },
                m => fit_missed(m, GeomError::EndPlane { edge: e, face }),
            })?;
            if rolled.is_some() {
                *slot = rolled;
                break;
            }
        }
        if slot.is_some() {
            continue;
        }
        let Some(f) = end_face(body, plan, v, run.faces()) else {
            continue;
        };
        let tb = turned_end(body, plan, run, (v, f), tol, budget, stop)?;
        // a convex blend whose end face runs on smoothly past W into the face beyond does
        // not turn back: its rail ends on that face's edge, the plan's leave, and the cut
        // crosses both faces (row PF1863, the pin's #23834), a round's and a chamfer's alike
        // (row PF7133)
        // perf: the cut across the face beyond is enclosed and trimmed as a chain end
        // (`EndAt::Cuts`): #23834's rib top round at r 2.5 costs 787.1M instructions against
        // the plane end's 67.9M (11.6x) and the pin's 197.7M (4.0x), #3462 at r 1 61.7M
        // against 47.5M (1.30x); the plane end built a wrong volume (PF1863, SD159)
        // perf: a chamfer as wide as the side running down costs 37.1M against 30.6M for the plane
        // end's wrong body (1.2x), under Prove 56.5M against 27.4M (2.1x) (PF7133)
        if let Some(t) = &tb {
            let runs_on = end_runs_on(body, plan, e, t, budget, stop)?;
            if let (Some(o), Some(slot)) = (
                runs_on.retried,
                owed.get_mut(t.rail).and_then(|r| r.get_mut(end)),
            ) {
                *slot = Some(o);
            }
            if runs_on.value {
                if leave(t.rail, end).is_some() {
                    continue;
                }
                // the trace stopped before the rail left its face, so where the blend that
                // runs on ends is not read: the plane end would be a shelf the part does not
                // have (row PF8754)
                return Err(GeomError::RunOut {
                    edge: e,
                    face: t.end_face,
                    end: Some(v),
                });
            }
        }
        *slot = tb;
    }
    // an end on its end face that no rail turned back at, whose rail stopped past the vertex
    for (end, v) in [(0, verts.0), (1, verts.1)] {
        let e = along.at_end(end);
        if kinds.get(end).copied().flatten() == Some(CornerKind::End(EndKind::OnEndFace))
            && turned.get(end).is_some_and(Option::is_none)
            && seams.get(end).is_some_and(Option::is_none)
            && let Some(f) = crate::runout::end_face(body, plan, v, e)
        {
            stopped_past(
                body,
                run,
                (v, f, end),
                &mut runs,
                (&mut crossed_past, &mut mixed),
                &mut owed,
                |k| leave(k, end).is_some(),
                (tv, tol),
                budget,
                stop,
            )?;
        }
    }
    // a round closed by one curved end face where the other support runs on past the vertex (row
    // PF6777): that support's rail ends where it crosses the end face's surface, continued
    // beside the vertex, not at its leave further on (the pin's `rail_crossing_nearest`)
    for (end, v) in [(0, verts.0), (1, verts.1)] {
        let Some((h, k)) = crate::free_cap::running_rail(plan, run, leaves, (v, end)) else {
            continue;
        };
        let refused = GeomError::RunOut {
            edge: e,
            face: h.face,
            end: Some(v),
        };
        let (Some(&span), Some(at)) = (runs.get(k), body.vertex(v)) else {
            return Err(refused);
        };
        let t = crate::runout::end_surface_nearest(
            run,
            k,
            body,
            h.face,
            (at.point(), span),
            budget,
            stop,
        )
        .map_err(|m| match m {
            crate::runout::Missed::Unread => GeomError::EndUnread {
                edge: e,
                face: h.face,
                end: v,
            },
            m => fit_missed(m, refused),
        })?
        .ok_or(refused)?;
        // past the leave the rail is off its support: the surface does not cut it there
        let kept = leave(k, end).is_some_and(|l| {
            let [a, b] = l.t();
            if end == 0 { t > a.max(b) } else { t < a.min(b) }
        });
        if !kept {
            return Err(refused);
        }
        // the crossing is the scan's: a pair of them within one cell is not seen
        if let Some(slot) = owed.get_mut(k).and_then(|r| r.get_mut(end)) {
            *slot = Some(Owed::RailEnd);
        }
        if let Some(slot) = runs.get_mut(k).and_then(|r| r.get_mut(end)) {
            *slot = t;
        }
        if let Some(slot) = crossed_past.get_mut(end) {
            *slot = true;
        }
    }
    for (end, tb) in turned.iter().enumerate() {
        if let Some(tb) = tb {
            if let Some(slot) = runs.get_mut(tb.rail).and_then(|r| r.get_mut(end)) {
                *slot = tb.t;
            }
            if let Some(slot) = crossed_past.get_mut(end) {
                *slot = true;
            }
        }
    }
    let [[e00, e01], [e10, e11]] = run.ends();
    let [[r00, r01], [r10, r11]] = runs;
    let at_ends = [
        (0, verts.0, e00, e10, r00, r10),
        (1, verts.1, e01, e11, r01, r11),
    ];
    let ends = at_ends.map(|(end, v, a, b, ta, tb)| -> Result<EndAt, GeomError> {
        let e = along.at_end(end);
        let kind = kinds.get(end).copied().flatten();
        // a plain join shares its section; the rail on a face that runs on smoothly into
        // the next edge's face crosses that seam (a boundary), the other runs on (a join)
        let plain = kind == Some(CornerKind::Join(JoinKind::Plain));
        if capped.get(end).copied().unwrap_or(false) {
            if let Some((f, _)) = on_plane.get(end).copied().flatten() {
                if let Some(frame) = square.get(end).copied().flatten() {
                    return Ok(EndAt::Square(v, f, frame));
                }
                if let Some(on) = swept.get(end).cloned().flatten() {
                    return Ok(EndAt::Swept(v, f, on));
                }
                return Ok(EndAt::OnPlane(v, f));
            }
            let t = if end == 0 { ta.min(tb) } else { ta.max(tb) };
            if kind == Some(CornerKind::End(EndKind::Open)) {
                match open_cut.get(end).copied().flatten() {
                    Some(OpenEnd::Cut(frame, _)) => return Ok(EndAt::OpenCut(v, frame)),
                    Some(OpenEnd::Hermite(_, toward)) => return Ok(EndAt::OpenHermite(v, toward)),
                    None => {}
                }
                open_on_free_edges(body, run, e, v, t, run.one_point(tol))?;
                return Ok(EndAt::Open(v, t));
            }
            return Ok(EndAt::Capped(v, t, cliff.get(end).copied().flatten()));
        }
        if let Some(Some(f)) = run_out.get(end) {
            return match (
                spokes.get(end).copied().flatten(),
                crests.get(end).copied().flatten(),
            ) {
                (Some(_), Some(_)) => Err(GeomError::RunOut {
                    edge: e,
                    face: *f,
                    end: Some(v),
                }),
                (Some(at), None) => Ok(EndAt::Spoke(v, *f, at)),
                (None, Some(k)) => Ok(EndAt::Crest(v, *f, k)),
                // the other rail runs on over a hollow edge past the end of the blend beside this one
                // (row PF9585): the wall past it cuts the end too
                (None, None) => Ok(match plan.past_first(e, v) {
                    Some(past) => EndAt::Cuts(v, Chain::two(past.onto(), past.fold)),
                    None => EndAt::Cut(v, *f),
                }),
            };
        }
        if let Some(tb) = turned.get(end).copied().flatten() {
            return Ok(EndAt::Cut(v, tb.end_face));
        }
        // a round that vanishes at the vertex (research 80 `BL52d`): no rib, both rails end
        // at the vertex (insert reads the plan's kind)
        if kind == Some(CornerKind::End(EndKind::Vanishes)) {
            return Ok(EndAt::Corner(v));
        }
        // a plane cliff (row BL12): the rail on the shared face runs on, the rail on the
        // pinched face leaves onto its cliff (or runs on to it, a cliff square to the edge),
        // and the cliff cuts the round
        if kind == Some(CornerKind::Join(JoinKind::Cliff)) {
            let runs_on = matches!(a, TraceEnd::Join { .. }) || matches!(b, TraceEnd::Join { .. });
            let onto = [leave(0, end), leave(1, end)].map(|l| l.map(Leave::onto));
            // a tangent cliff's rim may be in two pieces, each with its own face of the
            // cliff (#33487): the one beside this end
            let tangent = plan
                .corner(v)
                .and_then(|c| crate::cliff::tangent_cliff(body, plan, c))
                .and_then(|t| t.beside(body, e, v, end));
            return Ok(
                match tangent.or_else(|| cliff_face(body, plan, v, run.faces())) {
                    Some(f) if runs_on && onto.iter().flatten().all(|&o| o == f) => {
                        EndAt::Cut(v, f)
                    }
                    _ => EndAt::Corner(v),
                },
            );
        }
        // a rolling ball of varying radius at a break of its law (row PT200): the touch
        // circles either side differ, so the corner ball's builder ends both pieces
        // ([`crate::law_corner`]); a net's at a smooth break (its slope the same either side)
        // share their touch circle, a join (row PF1092). Nets at a corner of the law are
        // classified first: a dip (or circles within the tolerance) ends on the circles, a
        // peak on their crossing (row `PF1177`); a corner that does not classify is refused
        if plain && law_varies(blend) && run.exact().is_some() {
            return Ok(EndAt::Corner(v));
        }
        if plain && law_varies(blend) && law_corner_at(body, plan, v, res) {
            return match crate::law_corner::net_kind(body, plan, v, res) {
                Some(_) => Ok(EndAt::Corner(v)),
                None => Err(GeomError::RollingBallLaw { edge: e }),
            };
        }
        if plain && let Some(frame) = run.join_cut(end) {
            return Ok(EndAt::JoinCut(v, frame));
        }
        // row PF5642 (t2 zzDC): an end the march handed over at the boundary hit ends its
        // Join rail at the march's last knot, short of the join; that parameter is the join's
        // only where the rail that left its face rolls on past its exit across a smooth seam,
        // the roll-on carrying the run on to the join (the pin's rollover retraces the part
        // past the exit, `ProcessRollOver`); without one nothing covers the part between, and
        // the end is refused
        let both = matches!((a, b), (TraceEnd::Join { .. }, TraceEnd::Join { .. }));
        let joins = matches!(a, TraceEnd::Join { .. }) || matches!(b, TraceEnd::Join { .. });
        if run.handed(end) && (both || (plain && joins)) {
            let rolls = [0, 1].map(|j| leave(j, end).is_some_and(Leave::smooth));
            if !handed_join_carried([a, b], rolls) {
                return Err(GeomError::HandedShort { edge: e, vertex: v });
            }
        }
        match (a, b) {
            (TraceEnd::Join { vertex }, TraceEnd::Join { .. }) => {
                return Ok(EndAt::Join(vertex, ta));
            }
            (TraceEnd::Join { .. }, _) if plain => return Ok(EndAt::Join(v, ta)),
            (_, TraceEnd::Join { .. }) if plain => return Ok(EndAt::Join(v, tb)),
            _ => {}
        }
        let on_end = kind == Some(CornerKind::End(EndKind::OnEndFace));
        // two end faces meeting along an edge (row BL14h): each rail's own, by the corner's
        // edges
        let two = || {
            plan.end_others(v)
                .and_then(|c| crate::corner::two_end_faces(body, &c, split_faces(end)))
        };
        Ok(match (leave(0, end), leave(1, end), a, b) {
            // one end face met across its own seam at the vertex (row PF5293, a closed wall's
            // seam through the end): its two sectors are the two end faces, the seam between
            (Some(a), Some(b), ..) if on_end && a.onto() == b.onto() => match two() {
                Some((x, fg)) if fg == [a.onto(), b.onto()] => EndAt::Cuts(v, Chain::two(fg, x)),
                _ => EndAt::Cut(v, a.onto()),
            },
            (Some(a), Some(b), ..) if on_end => match two() {
                Some((x, fg)) if fg == [a.onto(), b.onto()] => EndAt::Cuts(v, Chain::two(fg, x)),
                // faces between the end faces, one curved surface closing the round (row
                // PF6777), where both rails leave onto the faces the end was read by
                _ if let Some(crate::free_cap::EndHold::Crowded(h)) =
                    plan.corner(v).and_then(crate::Corner::hold)
                    && h.takes(split_faces(end), [a.onto(), b.onto()]) =>
                {
                    EndAt::Cut(v, h.face)
                }
                // a rail run past its end face onto the face beyond (rows BL16-cove, PF953):
                // the cut crosses that face too
                _ => match plan.end_others(v).and_then(|c| {
                    crate::corner::end_chain(body, &c, split_faces(end), [a.onto(), b.onto()])
                }) {
                    Some((faces, edges)) => {
                        Chain::of(&faces, &edges).map_or(EndAt::Corner(v), |c| EndAt::Cuts(v, c))
                    }
                    None => EndAt::Corner(v),
                },
            },
            // a leave of the end was not certified (an overflow the plan left unsettled): at an
            // end face both rails meet, the face is the one the corner's other edges share,
            // unless a rail runs past it onto a face beside it (row BL7n-b)
            (None, _, TraceEnd::Boundary { .. }, TraceEnd::Boundary { .. })
            | (_, None, TraceEnd::Boundary { .. }, TraceEnd::Boundary { .. })
                if on_end =>
            {
                match (end_face(body, plan, v, split_faces(end)), two()) {
                    (Some(f), _) => {
                        // a rail that left its plane partway along across a smooth seam (its
                        // fence's crossing, row PF1143): the round runs off its face short of
                        // the end face, and no cut of the end face is its end
                        for (j, rail) in run.ends().iter().enumerate() {
                            let Some(TraceEnd::Boundary { bracket }) = rail.get(end) else {
                                continue;
                            };
                            if leave(j, end).is_some() {
                                continue;
                            }
                            match crate::leave::leave_partway(
                                body, run, j, end, *bracket, budget, stop,
                            ) {
                                Ok(Some(l)) => {
                                    return Err(GeomError::MidRun {
                                        edge: e,
                                        face: run.faces().get(l.rail()).copied().unwrap_or(f),
                                    });
                                }
                                Err(crate::TraceError::Exhausted(x)) => {
                                    return Err(GeomError::Exhausted(x));
                                }
                                Err(crate::TraceError::Stopped) => return Err(GeomError::Stopped),
                                _ => {}
                            }
                        }
                        let reach = run.one_point(tol);
                        let others = plan.corner(v).map_or(&[][..], crate::Corner::others);
                        let ends = [ta, tb];
                        uncertified_end(body, run, (v, others), f, ends, reach, budget, stop)?
                    }
                    (None, Some((x, fg))) => EndAt::Cuts(v, Chain::two(fg, x)),
                    (None, None) => EndAt::Corner(v),
                }
            }
            _ => EndAt::Corner(v),
        })
    });
    let [end0, end1] = ends;
    let ends = [end0?, end1?];
    let ends = seam_ends(ends, seams);
    let lo = r00.min(r10);
    let hi = r01.max(r11);
    let along = Extent1d::new(lo, hi)
        .filter(|x| x.length() > 0.0)
        .ok_or(GeomError::Empty { edge: e })?;
    // a rail the end face's plane crosses beyond its other end (row PF922)
    let crossed_out = runs.iter().any(|[a, b]| !(b > a));
    if let Some((face, _)) = on_plane.iter().flatten().next()
        && crossed_out
    {
        return Err(GeomError::EndPlane {
            edge: e,
            face: *face,
        });
    }
    let overs = runs.map(|[a, b]| Extent1d::new(a, b).filter(|x| x.length() > 0.0));
    let [Some(o0), Some(o1)] = overs else {
        return Err(GeomError::Empty { edge: e });
    };
    let closing = run.closes().iter().any(Option::is_some);
    let exact = run.exact().filter(|_| !closing).and_then(|round| {
        let [s0, s1] = blend.supports();
        let rails = [(s0, o0), (s1, o1)].map(|(s, over)| analytic_rail(run, s, over, tol));
        match rails {
            [Some(a), Some(b)] => Some((round, [a, b])),
            _ => None,
        }
    });
    // A crest requested on an exact round still requires its analytic
    // rails. A crest planned on a net uses the net's own section below.
    if exact.is_none()
        && run.exact().is_some()
        && !revolves
        && let Some((v, f)) = ends.iter().find_map(|at| match at {
            EndAt::Crest(v, f, ..) => Some((*v, *f)),
            _ => None,
        })
    {
        return Err(GeomError::RunOut {
            edge: e,
            face: f,
            end: Some(v),
        });
    }
    // a rolling ball of varying radius is its exact cone (row BL56c), or elsewhere the net
    // of its touch circles (row PF1092), and each end cut by an end face (or two, row
    // `BL7n-b`) or a smooth vertex's cap (row PF6401), not a section of the cross-section round, or a law corner's (row PT200)
    if law_varies(blend)
        && (run.closed().is_some()
            || !ends.iter().zip(kinds).all(|(at, kind)| {
                matches!(
                    at,
                    EndAt::Cut(..) | EndAt::Cuts(..) | EndAt::OnPlane(..) | EndAt::Square(..)
                ) || kind == Some(CornerKind::End(EndKind::Vanishes))
                    || (matches!(at, EndAt::Corner(..))
                        && kind == Some(CornerKind::Join(JoinKind::Plain))
                        && match at {
                            EndAt::Corner(v) => {
                                run.exact().is_some() || law_corner_at(body, plan, *v, res)
                            }
                            _ => false,
                        })
                    || (matches!(at, EndAt::Join(..))
                        && kind == Some(CornerKind::Join(JoinKind::Plain)))
                    // a turn's mitre meets the exact cone as an analytic round (row PF712) and
                    // the net of the touch circles as a net (row PF6661: the mitre reads the
                    // two surfaces and their rails, no section across the edge); the corner's
                    // route decided which ([`crate::law_turn::takes`])
                    || (matches!(at, EndAt::Corner(..)) && kind == Some(CornerKind::Turn))
                    // three cones ending on one ball meet its sphere (row PF1244,
                    // [`crate::law_ball`])
                    || (matches!(at, EndAt::Corner(..))
                        && matches!(
                            kind,
                            Some(CornerKind::Meet {
                                bend: Some(crate::plan::Bend::Convex)
                            })
                        )
                        && run.exact().is_some())
                    // nets that end on one ball beside curved faces meet its sphere (row
                    // PF7169): the corner's route says so, its kind alone does not
                    || matches!(at, EndAt::Corner(v) if balls.contains(v))
            }))
    {
        return Err(GeomError::RollingBallLaw { edge: e });
    }
    // every End cut by one end face or on its plane, and a chain's cut where a rail leaves
    // onto a face beyond the faces round the vertex
    let ahead = [0, 1].map(|end| {
        let kind = kinds.get(end).copied().flatten();
        let v = match ends.get(end) {
            // an open end's cut by its free edges' plane bows past the rails' ends as a cap's
            // does (row PF12158)
            // perf: PF12158: there a net is marched on past the rails' ends, a ball's by at most
            // half the parameter span its trace had, and no farther than its other stops
            Some(
                EndAt::Cut(..)
                | EndAt::OnPlane(..)
                | EndAt::Square(..)
                | EndAt::Swept(..)
                | EndAt::OpenCut(..),
            ) => {
                return matches!(kind, Some(CornerKind::End(_))).then_some(0.0);
            }
            Some(EndAt::Cuts(v, chain)) => {
                // the end faces' shared edges all lie past the rails' ends along the spine,
                // past the station of the rail end farther along (row PF2359; rails ending
                // apart, row PF6231): their crossing with the round is on its continuation,
                // which the pin's trace runs on to past the end (`extend_before` /
                // `extend_after`; the end rib then cut by the global merge), so the net is
                // built over it. The boss round ending on two floor rounds (rails 0.012 apart
                // along the spine, the floor rounds' crease 0.4 past both) crosses there; the
                // net over the run alone holds only the crease's continuation the other way
                let spine = blend.spine();
                let t = if end == 0 { along.min() } else { along.max() };
                // where the rails end at this end, on the supports
                let [s0, s1] = blend.supports();
                let q = [(s0, o0), (s1, o1)].map(|(s, over)| {
                    let t = if end == 0 { over.min() } else { over.max() };
                    s.surface().point(s.rail().point(t))
                });
                let corner = (run.at_vertex(body, *v), *v, q);
                if matches!(kind, Some(CornerKind::End(_)))
                    && let Some(far) = chain_past(body, spine, (t, end), corner, chain, tol)
                {
                    return Some(far);
                }
                *v
            }
            // a turn between walls leaning over the shared face: two rounds' mitre bows out past
            // the rails' ends (row PF8832); two chamfers', not tangent to the walls, does not
            // perf: PF8832: there the net is marched on past the rails' end, by at most half its
            // span: the vertex only says that it is, not how far
            Some(EndAt::Corner(v))
                if exact.is_none()
                    && blend.section() != Section::Chord
                    && kind == Some(CornerKind::Turn) =>
            {
                let t = if end == 0 { along.min() } else { along.max() };
                return turn_past(body, blend.spine(), (t, end), *v, tol).then_some(0.0);
            }
            _ => return None,
        };
        let round = plan
            .end_others(v)
            .and_then(|c| crate::corner::faces_round(body, &c, split_faces(end)));
        (matches!(kind, Some(CornerKind::End(_)))
            && round.is_some_and(|(round, _)| {
                (0..2).any(|j| leave(j, end).is_some_and(|l| !round.contains(&l.onto())))
            }))
        .then_some(0.0)
    });
    Ok(Ready {
        ends,
        caps,
        crossed: crossed_past,
        mixed,
        turned,
        fills: crate::corner::bend_of(plan, e) == Some(crate::Bend::Concave),
        along,
        overs: [o0, o1],
        on_plane: {
            let ([c0, c1], [p0, p1]) = (capped, on_plane);
            [p0.filter(|_| c0), p1.filter(|_| c1)].map(|p| p.map(|(_, ts)| ts))
        },
        exact,
        ahead,
        owed,
        busy: plan
            .corners()
            .iter()
            .map(crate::plan::Corner::vertex)
            .collect(),
    })
}

/// How a run's net is fitted, where its face is one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum NetBy {
    /// Certified to the fit's allowance, or across its face's own seam the pin's sampled
    /// fit (research 80 `SE1j`).
    Fit,
    /// The run is at any other turn mitre, whose solve reads its net as a surface
    /// (`corner::mitre`, rows PF2539, PF3747), or a crease ring's, whose loops are chosen by
    /// the net's crossings (`crease_ring`, row PF3782): the certified net, or under
    /// [`Proofs::Sample`] the pin's sampled fit, through the
    /// [`DecisionSite::TurnNet`](scx_num::cert::DecisionSite::TurnNet) fork
    /// ([`Ctx::closing_net`]).
    Turn,
}

/// What a run's net is built from: its blend over `along`, the rail joints its trace crossed
/// and its exact stations, to `tol` by `fit` ([`Ctx::closing_net`]).
#[derive(Debug, Clone, Copy)]
struct NetAsk<'a> {
    blend: &'a Blend,
    along: Extent1d,
    joints: &'a [scx_surface::blend::NetJoint],
    stations: &'a [f64],
    tol: f64,
    fit: NetFit,
}

impl NetAsk<'_> {
    /// The certified net ([`Blend::to_nurbs_across`]).
    fn certified(&self, budget: &mut Budget, stop: &Stop) -> Result<BlendNet, NetError> {
        self.blend.to_nurbs_across(
            self.along,
            self.joints,
            self.stations,
            self.tol,
            self.fit,
            budget,
            stop,
        )
    }
}

/// A net's refusal from either arm of the [`DecisionSite::TurnNet`] fork, with the site whose
/// sampled arm refused it (R3: so no catch takes it for an ordinary refusal).
#[derive(Debug)]
struct NetRefusal {
    cause: NetError,
    sampled: Option<Site>,
}

impl NetRefusal {
    /// The net's own refusal, whichever arm gave it.
    fn cause(self) -> NetError {
        self.cause
    }
}

impl From<NetError> for NetRefusal {
    fn from(cause: NetError) -> Self {
        Self {
            cause,
            sampled: None,
        }
    }
}

impl scx_num::cert::MarkSampled for NetRefusal {
    fn sampled(site: Site, inner: Self) -> Self {
        Self {
            cause: inner.cause,
            sampled: Some(site),
        }
    }

    fn unmark(self) -> Result<(Site, Self), Self> {
        match self.sampled {
            Some(site) => Ok((
                site,
                Self {
                    cause: self.cause,
                    sampled: None,
                },
            )),
            None => Err(self),
        }
    }
}

/// A ready run's faces built ([`build_face`]), with its turned-back ends: one face, or one
/// per piece where valleys' change-overs split the run (row PF5338), the run's own ends on
/// the first piece and the last.
#[allow(clippy::too_many_arguments)]
fn build(
    body: &Brep,
    run: &Run,
    r: Ready,
    tol: f64,
    fit: NetFit,
    net: NetBy,
    proofs: Proofs,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<BlendFace>, GeomError> {
    let (turned, owed) = (r.turned, r.owed);
    let mut faces = build_face(body, run, r, tol, fit, net, proofs, res, budget, stop)?;
    let n = faces.len();
    for (k, face) in faces.iter_mut().enumerate() {
        let own = [k == 0, k + 1 == n];
        for ((slot, t), own) in face.turned.iter_mut().zip(turned).zip(own) {
            if own {
                *slot = t;
            }
        }
        for (slots, owed) in face.ends_owed.iter_mut().zip(owed) {
            for ((slot, owed), own) in slots.iter_mut().zip(owed).zip(own) {
                if slot.is_empty() && own {
                    slot.extend(owed.map(|o| (o, 0.0)));
                }
            }
        }
    }
    Ok(faces)
}

/// The one face [`build`] built where the caller keeps one: a run split at a valley's
/// change-over (row PF5338) is refused there, as a net over it is.
fn one_face(run: &Run, mut faces: Vec<BlendFace>) -> Result<BlendFace, GeomError> {
    match (faces.pop(), faces.is_empty()) {
        (Some(face), true) => Ok(face),
        (Some(_), false) => Err(
            match valley_refusal(run.lead(), run.valleys().iter().map(|v| v.t)) {
                Some(refused) => refused,
                None => GeomError::Empty { edge: run.lead() },
            },
        ),
        (None, _) => Err(GeomError::Empty { edge: run.lead() }),
    }
}

/// Row PF5338: the refusal over the valleys' change-overs at `ts` on `edge`'s round
/// (`None` for none): the lowest and highest, as the pin's Defect at a valley.
pub(crate) fn valley_refusal(edge: EdgeId, ts: impl Iterator<Item = f64>) -> Option<GeomError> {
    let (lo, hi) = ts.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), t| {
        (a.min(t), b.max(t))
    });
    (lo <= hi).then(|| valley_refused(edge, lo, hi))
}

/// Row PF5338: the refusal over the valleys' change-overs from `lo` to `hi` on `edge`'s
/// round.
pub(crate) const fn valley_refused(edge: EdgeId, lo: f64, hi: f64) -> GeomError {
    GeomError::Valley {
        edge,
        cause: RailError::KnotLine { t: [lo, hi] },
    }
}

/// Why a valley inside an end's cap is refused ([`GeomError::ValleyInCap`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ValleyCap {
    /// The cap's plane cuts the lune in part other than as [`CapPiece`] builds (one section
    /// cut from the apex, or both with the base gone, [`FarCut`]): the apex, a section more
    /// than once, or the cap-side piece's section is not found where the plane cuts it.
    Partial,
    /// The lune is kept whole, or no cap's plane reaches it, but a piece's station is outside
    /// a rail's span: the end is not a plane (a curved end face's cut, whose bounded face the
    /// lune is not clipped by), or the rails do not reach the change-over.
    Unsettled,
    /// The cap removes the lune whole, yet a rail's span reaches back past the far piece's
    /// station: the removed piece is not wholly past the cap.
    Reaches,
    /// The lune has no width, or the cap's plane no normal ([`LuneClipError`]).
    Unclipped,
    /// The cap cuts the lune in part, keeping its apex and the far piece's section whole,
    /// but where it cuts the cap-side piece's section lies within the resolution of the apex
    /// or of the piece's rail's end ([`CapPiece`]): the piece is thinner than an edge may be.
    /// (Where it cuts both sections within the resolution of each other the pieces share one
    /// foot, D64's [`SharedFoot`], s4e3c-2.)
    Thin,
    /// The pieces of a lune the cap cuts in part are built ([`CapPiece`]) but the cut is
    /// outside the family insert builds (row PF5338 s4e3b, t2's boundary): one section kept
    /// whole, the other cut once from the apex, the base once, one cap arc, a straight
    /// cap-side piece whose absent rail's foot lies past the cap, the fold on the cap.
    Uninserted,
    /// Row PF5338 s4e3c: the cap's signed distance over a piece's net, bounded by its control
    /// points span by span, is not proved to cross it once: another crossing is not ruled
    /// out (t2's torus).
    Crosses,
    /// t2 1218zzAB: the cap cuts both of the lune's sections, but where a piece's cut meets
    /// the cap's arc on the lune it leaves the join toward the arc's other end: the pieces'
    /// trimmed faces cover the lune at the cap, and the cap's boundary through the arc would
    /// double back over it (E134's two caps on F21). Not built until the retained boundary
    /// there is settled.
    DoublesBack,
}

impl fmt::Display for ValleyCap {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Partial => "the cap cuts the valley's lune in part (not built yet)",
            Self::Unsettled => "no plane cap settles the valley's lune and a rail misses it",
            Self::Reaches => "the cap removes the valley's lune but a rail reaches back past it",
            Self::Unclipped => "the valley's lune or the cap's plane has no width",
            Self::Thin => "the cap cuts the valley's piece within the resolution of its corner",
            Self::Uninserted => "the cap cuts the valley's lune outside the family insert builds",
            Self::Crosses => "the cap's plane is not proved to cut the valley's piece once",
            Self::DoublesBack => "the cap's cuts of the valley's pieces cover its lune at the cap",
        })
    }
}

/// How an end's cap on a plane cuts a valley's lune (row PF5338 s4e2,
/// review-pf5338-capvalley-1218-response.md step 2).
#[derive(Debug, Clone, PartialEq)]
enum CapCut {
    /// The lune is wholly on the kept side.
    Untouched,
    /// The lune is wholly cut away: a proved empty sector, no face and no refusal.
    Removed,
    /// The plane cuts the lune in part: the plane's normal out of the run, and the clip.
    Partial(Vec3, Box<LuneClip>),
}

/// How the cap on the plane through `origin` square to `z` cuts `lune`: the side of the
/// plane kept is the one `inner` (a point of the run inside its ends) is on, so the normal
/// is oriented outward before the clip ([`ValleyLune::clip`], points within `on` of the
/// plane on it).
fn cap_cut(
    lune: &ValleyLune,
    (origin, z): (Point3, Vec3),
    inner: Point3,
    on: f64,
) -> Result<CapCut, LuneClipError> {
    let n = if z.dot(inner - origin) > 0.0 { -z } else { z };
    let clip = lune.clip(origin, n, on)?;
    Ok(if clip.is_whole() {
        CapCut::Untouched
    } else if clip.is_empty() {
        CapCut::Removed
    } else {
        CapCut::Partial(n, Box::new(clip))
    })
}

/// A ready run's face built: a pole's, an exact round's, else a net.
#[allow(clippy::too_many_arguments)]
fn build_face(
    body: &Brep,
    run: &Run,
    r: Ready,
    tol: f64,
    fit: NetFit,
    net: NetBy,
    proofs: Proofs,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<BlendFace>, GeomError> {
    let Ready {
        ends,
        turned,
        caps,
        crossed,
        mixed,
        fills,
        along,
        overs,
        exact,
        ahead,
        busy,
        ..
    } = r;
    let ctx = Ctx {
        body,
        run,
        busy: &busy,
        crossed,
        mixed,
        gone: gone_at(turned),
        fills,
        blend: run.blend(),
        tol,
        fit,
        net,
        proofs,
        res,
        stop,
    };
    if let (Some(pole), Some(round)) = (run.closed().and_then(|c| c.pole), run.exact()) {
        return Ok(vec![ctx.on_pole(round, pole, overs, ends, budget)?]);
    }
    // a spindle band (row `PF1080b`) keeps its procedural blend face on the exact
    // revolution net (ruled 12-06, R1): its run is closed form, its face the net's
    if let Some((round, curves)) = exact
        && !matches!(round, ExactRound::Spindle(_))
    {
        return Ok(vec![
            ctx.on_round(round, &curves, overs, ends, caps, budget)?,
        ]);
    }
    // the ends decided to run on past before the net (rows PF953, PF1008): the net is
    // built once, over the run as far as the pin's trace reaches
    let (mut run_ahead, mut wide) = (run.clone(), along);
    // the net is kept to each end's planned end past the end faces' cut ([`planned_until`])
    let inner = run.blend().spine().point(along.mid());
    // whether the strip turns back near where its net ends ([`turns_back`])
    let mut turned_back = false;
    for (end, far) in ahead.into_iter().enumerate() {
        let Some(far) = far else {
            continue;
        };
        let planes = match ends.get(end) {
            Some(e) => end_planes(body, e, tol, budget, stop)?,
            None => Vec::new(),
        };
        let planned = (planes.as_slice(), inner);
        let on = run_on(&ctx, &run_ahead, wide, (end, far), planned, budget, stop)?;
        let turned;
        if let Some(on) = on {
            (run_ahead, wide, turned) = on;
        } else {
            // the run's spans already run on past the rails' ends: a smooth vertex's cap
            // whose rails cross its plane apart (row `PF973`; its cut bows past the rails'
            // ends, a run on the centre curve, row `PF1087`), or an end whose trace reached
            // the run's own limit there before `run_on` (row PF1906: a slot wall's round on
            // a spindle, its end face the slot's ceiling, which cuts the net past the rails'
            // span). The net covers them as far as they keep both feet in their supports'
            // grown domains (row PF1992, [`spans_on`]); spans that end at the rails' ends
            // leave it as it is
            (wide, turned) = spans_on(run, [wide, along], end, planned, tol, budget, stop)?;
        }
        turned_back |= turned;
    }
    // a lens end (row PF997) is the run's own end at the join the trace ran on to: the face
    // keeps the net up to it
    let lens = |end: usize| matches!(ends.get(end), Some(EndAt::Lens(..)));
    let keep = Extent1d::new(
        if lens(0) { wide.min() } else { along.min() },
        if lens(1) { wide.max() } else { along.max() },
    )
    .unwrap_or(along);
    let on = Ctx {
        run: &run_ahead,
        blend: run_ahead.blend(),
        ..ctx
    };
    // row PF5338: the valleys' change-overs inside the face and inside both rails split it,
    // one face per piece, each on its own net over the piece: the round is not one surface
    // across a change-over, whose ball turns from one piece's foot to the other's
    // ([`ValleyLune`]). s4e2, the cap rule (review-pf5338-capvalley-1218-response.md): each
    // change-over the net reaches is first clipped by each end's cap on a plane, whichever
    // rails' spans hold its stations (a cap can cut a lune both rails reach, E7 on the
    // folded block): a lune kept whole splits the face as above; one removed whole leaves
    // no face on the cap's side of it (a proved empty sector), the face kept from the far
    // piece's station; one cut in part is refused by name, its clipped lune and cap chain not
    // built yet ([`GeomError::ValleyInCap`])
    let mut keep = keep;
    let valleys = cap_rule(&on, &ends, overs, &mut wide, &mut keep)?;
    if valleys.is_empty() {
        let made = on.on_net(wide, keep, overs, (ends, caps), budget, stop);
        let face = turns_back::told(made, turned_back, run.lead())?;
        if on.blend.held_along() && (turned_back || wide != along) {
            let edge = run.lead();
            turns_back::refuse_folded(&face, turned_back, edge, res, budget, stop)?;
        }
        return Ok(vec![face]);
    }
    let vertex = |end: &EndAt| match end {
        EndAt::Square(v, ..) | EndAt::Swept(v, ..) | EndAt::OnPlane(v, _) => Some(*v),
        _ => None,
    };
    let caps_at = ends.each_ref().map(vertex);
    let [mut first, mut last] = ends.map(Some);
    let n = valleys.len();
    let mut out: Vec<BlendFace> = Vec::with_capacity(n + 1);
    // s4e3c-2: the cap-side pieces of the valleys one end's cap cuts in part, as built (up
    // the spine), each with its valley and the next valley toward the cap it ends at
    let mut chain: Vec<Chained<'_>> = Vec::new();
    for k in 0..=n {
        let below = k.checked_sub(1).and_then(|i| valleys.get(i));
        let above = valleys.get(k);
        // s4e3: a piece on the side of a cap that cuts its valley's lune in part: its own
        // valley (toward the far piece) and, s4e3c-2, the next valley toward the cap that the
        // same cap cuts, where the piece ends between two of them (F21's end 1)
        let capped = match (below, above) {
            (Some((v, Some(c))), next) if c.end == 1 => Some((v, c, next)),
            (next, Some((v, Some(c)))) if c.end == 0 => Some((v, c, next)),
            _ => None,
        };
        // s4e3c: the far piece beside a cap that cuts both sections (E134): its rail on the
        // support that folds starts on the cap past the station (its foot there is past the
        // cap), so each rail keeps its own span over the piece, not run back to the station
        let far_of_both = below
            .is_some_and(|(_, c)| c.as_ref().is_some_and(|c| c.end == 0 && c.both.is_some()))
            || above
                .is_some_and(|(_, c)| c.as_ref().is_some_and(|c| c.end == 1 && c.both.is_some()));
        let below = below.map(|(v, _)| v);
        let above = above.map(|(v, _)| v);
        // each piece from the station of its own sections through the ball's centre (s4d2)
        let lo = |x: Extent1d| below.map_or_else(|| x.min(), |v| v.pieces[1]);
        let hi = |x: Extent1d| above.map_or_else(|| x.max(), |v| v.pieces[0]);
        let piece = |x: Extent1d| {
            Extent1d::new(lo(x), hi(x)).ok_or_else(|| GeomError::Empty { edge: run.lead() })
        };
        // the piece's own station: the valley below's upper one, the valley above's lower
        let at = |v: Option<&crate::trace::Valley>, upper: bool, end: &mut Option<EndAt>| match v {
            Some(v) => {
                let [lo, hi] = v.pieces;
                Some(EndAt::Valley(v.t, if upper { hi } else { lo }, v.lune))
            }
            None => end.take(),
        };
        let (Some(e0), Some(e1)) = (at(below, true, &mut first), at(above, false, &mut last))
        else {
            return Err(GeomError::Empty { edge: run.lead() });
        };
        let (rails, ends, kept) = if let Some((v, c, next)) = capped {
            // the rail kept is the one on the support that does not fold, its foot at the
            // station the lune's apex; the other's span over the piece is only the net's
            // (its rail lies past the cap, [`CapPiece`]), and the end at the cap a section
            // there, both replaced by the piece's cap cut below
            let [lo, hi] = v.pieces;
            let station = if c.end == 0 { lo } else { hi };
            let spine = on.blend.supports();
            let off = |j: usize| -> f64 {
                spine.get(j).map_or(f64::INFINITY, |s| {
                    s.surface()
                        .point(s.rail().point(station))
                        .distance(v.lune.other)
                })
            };
            let s = usize::from(off(1) < off(0));
            let refuse = GeomError::ValleyInCap {
                edge: run.lead(),
                t: v.t,
                end: c.end,
                cause: ValleyCap::Partial,
            };
            let span = piece(keep)?;
            let mut rails = [span; 2];
            if let Some(r) = rails.get_mut(s) {
                *r = overs.get(s).copied().map(piece).ok_or(refuse)??;
            }
            // the next valley toward the cap is cut by the same cap ([`cap_rule`])
            let next = match next {
                None => None,
                Some((nv, Some(nc))) if nc.end == c.end && nc.face == c.face => Some((nv, nc)),
                Some(_) => return Err(refuse),
            };
            let cap_t = if c.end == 0 { span.min() } else { span.max() };
            let dummy = EndAt::Valley(v.t, cap_t, v.lune);
            let ends = match (c.end, next) {
                (_, Some(_)) => [e0, e1],
                (0, None) => [dummy, e1],
                _ => [e0, dummy],
            };
            (rails, ends, Some((v, c, s, next)))
        } else {
            let own = |o: Extent1d| {
                let x = piece(o)?;
                if !far_of_both {
                    return Ok(x);
                }
                Extent1d::new(x.min().max(o.min()), x.max().min(o.max()))
                    .ok_or_else(|| GeomError::Empty { edge: run.lead() })
            };
            let rails = overs.map(own);
            let [Ok(o0), Ok(o1)] = rails else {
                return Err(GeomError::Empty { edge: run.lead() });
            };
            ([o0, o1], [e0, e1], None)
        };
        let mut face = on.on_net(
            piece(wide)?,
            piece(keep)?,
            rails,
            (ends, [None, None]),
            budget,
            stop,
        )?;
        // row PF5622: a cap-side piece whose cut starts at its rail's end runs that rail to
        // the cap's crossing of the net's boundary ([`Ctx::rail_on_cap`]), before the rail is
        // dropped onto its support below, so its pcurve and bound cover the span it keeps
        if let Some((v, c, s, None)) = kept {
            let refuse = GeomError::ValleyInCap {
                edge: run.lead(),
                t: v.t,
                end: c.end,
                cause: ValleyCap::Crosses,
            };
            let net = exact_net(&face.surface).ok_or(refuse)?.0;
            let r = face.rails.get_mut(s).ok_or(refuse)?;
            r.over = Ctx::rail_on_cap(r, &net, c).ok_or(refuse)?;
        }
        // row PF5338 s4d: the trace's rail on a support runs through the change-over as one
        // curve, its station there the near foot, so past it (on the far piece) it stands off
        // the piece's rail until the next station (0.038 on the folded block). A piece's rail
        // that has no closed form is dropped onto its support instead, as the pin drops its
        // row (`SmSurface::DropCurve`, [`projected`]), its gap recorded
        for (j, (r, s)) in face.rails.iter_mut().zip(on.blend.supports()).enumerate() {
            if r.closed_form || r.pole || kept.is_some_and(|(_, _, s, _)| s != j) {
                continue;
            }
            let first = r.bound.unwrap_or(on.tol).max(on.tol);
            let ask = Projected {
                res: on.res,
                tol: on.tol,
                reach: first + on.tol,
            };
            let (pc, gap) = match projected(&r.curve, s.surface(), r.over, ask, budget, stop) {
                Ok(got) => got,
                Err(Off::Gap(at_least)) => {
                    return Err(GeomError::RailOff {
                        edge: run.lead(),
                        face: r.face,
                        reach: ask.reach,
                        at_least,
                    });
                }
                Err(Off::Exhausted(e)) => return Err(GeomError::Exhausted(e)),
                Err(Off::Stopped) => return Err(GeomError::Stopped),
            };
            // the bound is the certified gap of the new pcurve over the piece's own span
            // (row PF5338 s4e3c, t2 1218l): the trace's bound before the drop was against the
            // old pcurve, whose maximum (0.0383 on E10's top rail, the trace's one curve
            // jumping across the change-over) says nothing of the dropped one
            r.on_support = pc;
            r.bound = Some(gap);
        }
        if let Some((v, c, s, next)) = kept {
            let vertex = caps_at.get(c.end).copied().flatten();
            let (piece, cut) = on.cap_piece(face, v, c, s, vertex, next, budget)?;
            chain.push(Chained {
                v,
                c,
                piece,
                next: cut,
            });
            // end 1's chain ends at the run's last piece; the far piece is the face before it
            if c.end == 1 && k == n {
                let far = out
                    .last_mut()
                    .ok_or_else(|| GeomError::Empty { edge: run.lead() })?;
                on.attach_chain(far, 1, std::mem::take(&mut chain), budget)?;
            }
            continue;
        }
        if !chain.is_empty() {
            // end 0's chain, built from the cap toward this, its far piece
            chain.reverse();
            on.attach_chain(&mut face, 0, std::mem::take(&mut chain), budget)?;
        }
        out.push(face);
    }
    Ok(out)
}

/// Row PF5338 s4e3: a valley whose lune an end's cap on a plane cuts in part, keeping the
/// apex and the far piece's section whole and cutting the cap-side piece's section
/// ([`CapPiece`]): the end, the plane (its frame and the face named in a refusal), the
/// outward normal, the clip, the cut section and the angle along it where the plane cuts it.
#[derive(Debug, Clone)]
struct Capping {
    end: usize,
    frame: Frame,
    face: FaceId,
    normal: Vec3,
    clip: LuneClip,
    side: LuneSide,
    u: f64,
    /// s4e3c: both sections cut from the apex (the base gone, one cap arc): the other
    /// section's cut angle, `side` and `u` then the near section's.
    both: Option<f64>,
}

/// s4e3c-2: a cap-side piece as built ([`Ctx::cap_piece`]) with its valley and capping, and
/// the next valley toward the cap it ends at, if any ([`Ctx::attach_chain`]).
struct Chained<'a> {
    v: &'a crate::trace::Valley,
    c: &'a Capping,
    piece: CapPiece,
    next: Option<NextCut>,
}

/// s4e3c-2: a [`NextValley`] before the piece past it is built.
struct NextCut {
    t: f64,
    lune: ValleyLune,
    clip: LuneClip,
    side: LuneSide,
    b: Point3,
    /// The next lune's other cut: the next piece's `a`, checked at the join
    /// ([`Ctx::attach_chain`]).
    other: Point3,
    section: Rib,
    shared: Option<SharedFoot>,
}

/// s4e3c: the pattern where `clip` cuts both sections once from the apex, the base wholly
/// cut away and the cap at most one arc between the two cuts (E134 on F21): the near and
/// far sections' cut angles.
fn cut_both(clip: &LuneClip) -> Option<[f64; 2]> {
    let [near, far, base] = &clip.sides;
    let [an, af, _] = &clip.arcs;
    let part = |s: &[[f64; 2]], span: f64| match s {
        [[lo, hi]] if *lo == 0.0 && *hi > 0.0 && *hi < span => Some(*hi),
        _ => None,
    };
    // one cap arc between the cuts, or none where the two cuts lie closer than the clip
    // resolves an arc (t 15.81116 on E134: the cuts 0.062 from `w`, the arc between them
    // about 4e-6 long), which D64 merges into one shared foot ([`SharedFoot`])
    if !(base.is_empty() && clip.cap.len() <= 1 && clip.circle.is_some()) {
        return None;
    }
    Some([part(near, an.span)?, part(far, af.span)?])
}

/// The section `clip` cuts where it is the s4e3 pattern ([`Capping`]): one of the lune's two
/// sections kept whole, the other kept from the apex to one cut short of its foot. The
/// section and the angle of its cut.
fn cut_section(clip: &LuneClip) -> Option<(LuneSide, f64)> {
    let [near, far, _] = &clip.sides;
    let [an, af, _] = &clip.arcs;
    let whole = |s: &[[f64; 2]], span: f64| matches!(s, [[lo, hi]] if *lo == 0.0 && *hi == span);
    let part = |s: &[[f64; 2]], span: f64| match s {
        [[lo, hi]] if *lo == 0.0 && *hi > 0.0 && *hi < span => Some(*hi),
        _ => None,
    };
    if whole(far, af.span) {
        part(near, an.span).map(|u| (LuneSide::Near, u))
    } else if whole(near, an.span) {
        part(far, af.span).map(|u| (LuneSide::Far, u))
    } else {
        None
    }
}

/// Row PF5338 s4e2: the cap rule over the valleys of `on`'s run the net over `wide` reaches
/// ([`build_face`]): those to split the face at, up the spine, `wide` and `keep` cut back
/// past each one whose lune an end's cap removes whole. s4e3: a valley whose lune the cap
/// cuts in part, keeping the apex and the far piece's section ([`CapPiece`]), is split with
/// its capping; a lune cut in part otherwise, or one no cap's plane settles whose stations
/// a rail's span misses, is refused ([`GeomError::ValleyInCap`]).
fn cap_rule(
    on: &Ctx<'_>,
    ends: &[EndAt; 2],
    overs: [Extent1d; 2],
    wide: &mut Extent1d,
    keep: &mut Extent1d,
) -> Result<Vec<(crate::trace::Valley, Option<Capping>)>, GeomError> {
    let inside = |t: f64, x: Extent1d| x.min() < t && t < x.max();
    let edge = on.run.lead();
    // each end's cap on a plane: a smooth vertex's square to the edge, or an end face's
    let plane = |end: &EndAt| match end {
        EndAt::Square(_, f, frame) => Some((*frame, *f)),
        EndAt::OnPlane(_, f) => match on.body.face(*f)?.surface() {
            Surface::Plane(p) => Some((*p.frame(), *f)),
            _ => None,
        },
        _ => None,
    };
    let planes = [plane(&ends[0]), plane(&ends[1])];
    // the side each cap keeps is the run's, inside its ends
    let inner = on.blend.spine().point(keep.mid());
    let mut out = Vec::new();
    for v in on.run.valleys() {
        if !inside(v.t, *wide) {
            continue;
        }
        let refuse = |end: usize, cause: ValleyCap| GeomError::ValleyInCap {
            edge,
            t: v.t,
            end,
            cause,
        };
        let mut removed = None;
        let mut capping = None;
        for (end, p) in planes.iter().enumerate() {
            let Some((frame, face)) = *p else { continue };
            let cut = cap_cut(&v.lune, (frame.origin(), frame.z().as_vec()), inner, on.tol);
            match cut.map_err(|_| refuse(end, ValleyCap::Unclipped))? {
                CapCut::Untouched => {}
                CapCut::Partial(normal, clip) => {
                    let (side, u, both) = match (cut_section(&clip), cut_both(&clip)) {
                        (Some((side, u)), _) => (side, u, None),
                        (None, Some([un, uf])) => (LuneSide::Near, un, Some(uf)),
                        _ => return Err(refuse(end, ValleyCap::Partial)),
                    };
                    if capping.is_some() {
                        return Err(refuse(end, ValleyCap::Partial));
                    }
                    capping = Some(Capping {
                        end,
                        frame,
                        face,
                        normal,
                        clip: *clip,
                        side,
                        u,
                        both,
                    });
                }
                CapCut::Removed => removed = Some(end),
            }
        }
        if let Some(end) = removed {
            if capping.is_some() {
                return Err(refuse(end, ValleyCap::Partial));
            }
            // the piece on the cap's side is gone: every rail starts past the far piece's
            // station, and the face keeps the net from there
            let [lo, hi] = v.pieces;
            let reaches = if end == 0 {
                overs.iter().any(|o| o.min() < hi)
            } else {
                overs.iter().any(|o| o.max() > lo)
            };
            let cut = |x: Extent1d| {
                if end == 0 {
                    Extent1d::new(x.min().max(hi), x.max())
                } else {
                    Extent1d::new(x.min(), x.max().min(lo))
                }
            };
            let (Some(w), Some(k), false) = (cut(*wide), cut(*keep), reaches) else {
                return Err(refuse(end, ValleyCap::Reaches));
            };
            (*wide, *keep) = (w, k);
            continue;
        }
        // the far piece's station inside `keep` and both rails' spans; with a capping the
        // cap-side piece's inside `keep` and the span of the rail it keeps (the other's lies
        // past the cap: [`CapPiece`]), else both pieces' as the far one's
        let both = |t: f64| inside(t, *keep) && overs.iter().all(|o| inside(t, *o));
        let settled = match &capping {
            Some(c) => {
                let [near, far] = if c.end == 0 {
                    [v.pieces[0], v.pieces[1]]
                } else {
                    [v.pieces[1], v.pieces[0]]
                };
                // the cap keeps the far piece's section whole, its feet the far piece's rails'
                // starts whatever the trace's rail crossed the cap's plane at (E10: the rail
                // on the top crosses it at 0.0012255 past the change-over at 0.00095819,
                // the trace's one curve jumping across the plane there)
                let runs_on = |o: &Extent1d| {
                    if c.end == 0 {
                        o.max() > far
                    } else {
                        o.min() < far
                    }
                };
                inside(far, *keep)
                    && overs.iter().all(runs_on)
                    && inside(near, *keep)
                    && overs.iter().any(|o| inside(near, *o))
            }
            None => v.pieces.iter().all(|&t| both(t)),
        };
        if settled {
            out.push((*v, capping));
        } else {
            let end = capping.as_ref().map_or_else(
                || usize::from(v.t - keep.min() > keep.max() - v.t),
                |c| c.end,
            );
            return Err(refuse(end, ValleyCap::Unsettled));
        }
    }
    // a lune removed at end 0 past one kept before it leaves that one outside the face
    out.retain(|(v, _)| v.pieces.iter().all(|&t| inside(t, *keep)));
    // a capping's piece lies between its valley and its cap's end of the run: every valley
    // past it toward that end is cut by the same cap (s4e3c-2: F21's end 1 cuts the lunes at
    // 15.67923 and 15.81116 both, the piece between them on the cap's side of the first)
    let n = out.len();
    let capped_at = |k: usize, end: usize| {
        out.get(k)
            .and_then(|(_, c)| c.as_ref())
            .is_some_and(|c| c.end == end)
    };
    for (k, (v, c)) in out.iter().enumerate() {
        if let Some(c) = c
            && !((c.end == 0 && (0..k).all(|j| capped_at(j, 0)))
                || (c.end == 1 && (k + 1..n).all(|j| capped_at(j, 1))))
        {
            return Err(GeomError::ValleyInCap {
                edge,
                t: v.t,
                end: c.end,
                cause: ValleyCap::Partial,
            });
        }
    }
    Ok(out)
}

/// What the rails of a net with a span over its tolerance owe, where its run owes `run`: that and
/// the overrun, sampled whatever the mode (row PF7425).
pub(crate) fn with_overrun(run: Basis) -> Basis {
    run.join(Basis::Sampled {
        owed: Owed::NetOverTolerance,
    })
}

/// The certified bound of `net` (built over `wide`) over the part a face on it keeps: the
/// whole net, as [`BlendNet::bound`], or before its closing pieces where it has them
/// ([`BlendNet::backward`]); where the trace ran on past an end of the run's own span
/// `along` (row `PF1008`), only up to that end, or to `cut`'s where the end face's cut runs
/// on past it.
fn kept_bound(
    net: &BlendNet,
    wide: Extent1d,
    along: Extent1d,
    cut: Option<Extent1d>,
) -> Option<f64> {
    let over = kept(wide, along, cut)?;
    net.bound_over(over, false)
        .or_else(|| net.backward().and_then(|_| net.bound_over(over, true)))
}

/// [`kept_bound`]'s part of the net, sampled where its certificate stops at the bisection
/// floor within the fit tolerance `tol` ([`BlendNet::floor_sampled_over`]).
fn kept_floor(net: &BlendNet, wide: Extent1d, along: Extent1d, tol: f64) -> Option<f64> {
    let over = kept(wide, along, None)?;
    net.floor_sampled_over(over, false, tol).or_else(|| {
        net.backward()
            .and_then(|_| net.floor_sampled_over(over, true, tol))
    })
}

/// The span of the net a face on it keeps ([`kept_bound`]).
fn kept(wide: Extent1d, along: Extent1d, cut: Option<Extent1d>) -> Option<Extent1d> {
    let mut lo = if wide.min() < along.min() {
        along.min()
    } else {
        f64::MIN
    };
    let mut hi = if wide.max() > along.max() {
        along.max()
    } else {
        f64::MAX
    };
    if let Some(c) = cut {
        (lo, hi) = (lo.min(c.min()), hi.max(c.max()));
    }
    Extent1d::new(lo, hi)
}

/// Where a held chamfer's joint section lies on its face ([`Ctx::joint_on_face`]).
enum JointCut {
    /// It cuts the face, along this part of it.
    Cuts(Box<Rib>),
    /// It is trimmed away with the end.
    Off,
    /// The corner solve has yet to end the face there ([`BlendFace::later`]).
    Later,
}

impl BlendFace {
    /// Row `PF8804`: each joint left for the corner solve ([`Self::later`]) lies off the face,
    /// now that its ends are made: outside the span of spine parameters its whole boundary
    /// reaches (each rail's and each end curve's box on the net, on which `u` is the spine's
    /// parameter, grown by `tol`, the accuracy its extremes are proved to; no curve is sampled,
    /// so none of the boundary lies outside it). The section there
    /// then cuts nothing. A mitre trims the far part of a chamfer away so, with the section at
    /// its edge's end vertex.
    ///
    /// # Errors
    ///
    /// [`GeomError::JointPastRail`] where such a joint is within that span, or the span is not
    /// told: an end with no curve, a box not found, a surface that is no net led by its spine.
    pub(crate) fn settled(&self, tol: f64) -> Result<(), GeomError> {
        let Some(&first) = self.later.first() else {
            return Ok(());
        };
        let refused = |at| GeomError::JointPastRail {
            edge: self.lead(),
            at,
        };
        let span = self.boundary_span(tol).ok_or_else(|| refused(first))?;
        match self.later.iter().find(|&&t| span.contains_value(t, 0.0)) {
            Some(&t) => Err(refused(t)),
            None => Ok(()),
        }
    }

    /// The span of spine parameters the face's boundary reaches ([`Self::settled`]).
    fn boundary_span(&self, tol: f64) -> Option<Extent1d> {
        let Surface::Procedural(p) = &self.surface else {
            return None;
        };
        let Definition::Blend(b) = p.definition() else {
            return None;
        };
        if b.base().leader() != Leader::Spine {
            return None;
        }
        let mut curves: Vec<(&Curve2, Extent1d)> =
            self.rails.iter().map(|r| (&r.on_blend, r.over)).collect();
        for end in &self.ends {
            let ribs: Vec<&Rib> = match end {
                FaceEnd::Join { rib, .. }
                | FaceEnd::Cut { rib, .. }
                | FaceEnd::Capped { rib, .. }
                | FaceEnd::Open { rib, .. }
                | FaceEnd::Seam { rib, .. }
                | FaceEnd::Rounded { rib, .. }
                | FaceEnd::Valley { rib, .. } => vec![rib],
                FaceEnd::Cuts { cuts, .. } => cuts.iter().map(|(_, rib)| rib).collect(),
                FaceEnd::SideCut { ribs, .. } | FaceEnd::Crest { ribs, .. } => {
                    ribs.iter().collect()
                }
                FaceEnd::SideCuts { ribs, .. } => ribs.iter().collect(),
                FaceEnd::Lens { ribs, lens, .. } => ribs.iter().chain([&lens.cut]).collect(),
                FaceEnd::Mitred { ribs, .. } => ribs.iter().map(|(_, rib)| rib).collect(),
                FaceEnd::Corner { .. } => return None,
            };
            curves.extend(ribs.into_iter().map(|r| (&r.on_blend, r.over)));
        }
        let mut span: Option<Extent1d> = None;
        for (c, o) in curves {
            let u = c.extent_over(o.min(), o.max(), tol)?.x_interval();
            let u = Extent1d::new(u.min() - tol, u.max() + tol)?;
            span = Some(span.map_or(u, |s| s.union(u)));
        }
        span
    }
}

/// The span of spine parameters the end faces' cuts of a net face reach (on the net, `u` is
/// the spine's parameter `leader` maps): each cut's pcurve's box, grown by `tol`, the
/// accuracy its extremes are found to. `wide`, the whole net, where a box is not found.
fn cut_span(ends: &[FaceEnd; 2], wide: Extent1d, tol: f64, leader: Leader) -> Extent1d {
    let mut span: Option<Extent1d> = None;
    for end in ends {
        let ribs: Vec<&Rib> = match end {
            FaceEnd::Cut { rib, .. } | FaceEnd::Capped { rib, .. } | FaceEnd::Open { rib, .. } => {
                vec![rib]
            }
            FaceEnd::Cuts { cuts, .. } => cuts.iter().map(|(_, rib)| rib).collect(),
            _ => Vec::new(),
        };
        for rib in ribs {
            let o = rib.over();
            let Some(b) = rib.on_blend().extent_over(o.min(), o.max(), tol) else {
                return wide;
            };
            let (lo, hi) = (b.x_interval().min() - tol, b.x_interval().max() + tol);
            let Some(u) = Extent1d::new(leader.t(lo), leader.t(hi)) else {
                return wide;
            };
            span = Some(span.map_or(u, |s| s.union(u)));
        }
    }
    span.unwrap_or(wide)
}

/// How far past the rails' ends along the spine the shared edges of the end faces' `chain` at end
/// `end` may meet the round: to the farthest crossing of the flat below, 0 where none is read.
/// `None` unless every one meets it past them. One does that leaves the corner behind those ends
/// and heads for the round's flat ([`to_flat`]) beyond them: two walls that go on at a slight bend,
/// their edge starting behind where the farther rail leaves, unless it turns away from the flat
/// again ([`turns_away`]). `corner` is the run's edge at the corner, the
/// corner and the rails' ends. So does one that lies wholly past them (row `PF2359`): strictly ahead of the plane square to `spine`
/// at `t` (the rails' farthest end there) on the end's side, or on it within `tol`, by a
/// segment's ends, a NURBS curve's control points over its own interval (its hull), else its box's corners over its
/// own interval. The
/// round then crosses the chain only on its continuation past the end (the octahedron's upper chamfer `x + z = 8`, ending on the equator chamfers' ridge
/// `x = 8, y = 0`, which runs from `sqrt 2` to `3 sqrt 2` past its rails' ends). `None`
/// where an edge has no curve or the spine no direction at `t`.
fn chain_past(
    body: &Brep,
    spine: &Spine,
    (t, end): (f64, usize),
    (e, v, q): (EdgeId, VertexId, [Point3; 2]),
    chain: &Chain,
    tol: f64,
) -> Option<f64> {
    let (side, sign) = if end == 0 {
        (Approach::Above, -1.0)
    } else {
        (Approach::Below, 1.0)
    };
    let d = spine.tangent_dir(t, side)?;
    let (p, out) = (spine.point(t), d.as_vec() * sign);
    // a point within `tol` of the plane is on it: an edge from the rails' end station runs
    // on past it (row `PF4778`: a twin's corner, the shared edge starting at the station a
    // last digit either side of it, and the net then built over the run only, its crossing
    // past the net's end missed)
    let ahead = |q: Point3| (q - p).dot(out);
    let past = |q: Point3| ahead(q) > -tol;
    chain.edges().iter().try_fold(0.0_f64, |far, &x| {
        let Some(scx_brep::EdgeShape::Curve { curve, interval }) =
            body.edge(x).map(scx_brep::Edge::shape)
        else {
            return None;
        };
        // the round's arc bows from the flat towards the corner, so the crossing lies short of it
        let flat = to_flat(body, e, x, v, q, tol)
            .filter(|&(d, at)| d > 0.0 && past(at) && !turns_away(body, x, v, at, q, e))
            .map(|(_, at)| far.max(ahead(at)));
        flat.or_else(|| edge_past(curve, *interval, past).then_some(far))
    })
}

/// Where the line that edge `x` leaves the corner `v` along meets the flat that holds both rails'
/// ends `q` and runs along the blended edge `e`: how far from `v`, less than 0 behind it, and the
/// point. `None` where it runs along the flat or `v` lies on it.
fn to_flat(
    body: &Brep,
    e: EdgeId,
    x: EdgeId,
    v: VertexId,
    q: [Point3; 2],
    tol: f64,
) -> Option<(f64, Point3)> {
    flat_along(body, crate::runout::leaving(body, e, v)?, x, v, q, tol)
}

/// [`to_flat`] of edge `x` from its end `v`, which need not be the blended edge's, that edge running
/// `along`.
fn flat_along(
    body: &Brep,
    along: Vec3,
    x: EdgeId,
    v: VertexId,
    q: [Point3; 2],
    tol: f64,
) -> Option<(f64, Point3)> {
    let line = crate::runout::leaving(body, x, v)?;
    let normal = Vec3::from((q[1] - q[0]).cross(along).normalized()?);
    let from = body.vertex(v)?.point();
    let rise = line.dot(normal);
    let off = (q[0] - from).dot(normal);
    (rise.abs() > scx_local::TANGENT_ANGLE && off.abs() > tol).then(|| {
        let d = off / rise;
        (d, from + line * d)
    })
}

/// Whether edge `x`, which leaves the corner `v` heading for `at` on the flat of [`to_flat`], ends
/// farther from that flat than the corner lies: a bent one whose tangent at the corner does not tell
/// where it goes (two walls that level out and come back up past the blended edge's own height).
fn turns_away(body: &Brep, x: EdgeId, v: VertexId, at: Point3, q: [Point3; 2], e: EdgeId) -> bool {
    let (Some(edge), Some(from), Some(along)) = (
        body.edge(x),
        body.vertex(v).map(scx_brep::Vertex::point),
        crate::runout::leaving(body, e, v),
    ) else {
        return false;
    };
    let normal = (q[1] - q[0]).cross(along);
    let end = if edge.start().id() == v {
        edge.end().point()
    } else {
        edge.start().point()
    };
    (end - from).dot(normal) * (at - from).dot(normal) < 0.0
}

/// Whether the edge on `curve` over `interval` is shown to be `past` a plane all along it
/// ([`chain_past`]): `past` tells it of a point, and holds between points it holds at.
fn edge_past(curve: &Curve, interval: Extent1d, past: impl Fn(Point3) -> bool) -> bool {
    match curve {
        // a segment lies past the plane where both its ends do
        Curve::Line(_) => [interval.min(), interval.max()]
            .into_iter()
            .all(|t| past(curve.point(t))),
        // a NURBS curve with positive weights lies in its control points' hull, read over
        // the edge's own interval: the curve's points beyond it are not the edge's (a net
        // sphere's meridian ending at a corner below the pole, row `PF6613`)
        Curve::Nurbs(n) if n.weights().is_none_or(|w| w.iter().all(|&w| w > 0.0)) => {
            n.trimmed(interval).is_ok_and(|n| {
                n.points()
                    .iter()
                    .all(|&[x, y, z]| past(Point3::new(x, y, z)))
            })
        }
        _ => {
            let b = curve.enclose_over(interval.min(), interval.max());
            [b.x.lo, b.x.hi].into_iter().all(|cx| {
                [b.y.lo, b.y.hi].into_iter().all(|cy| {
                    [b.z.lo, b.z.hi]
                        .into_iter()
                        .all(|cz| past(Point3::new(cx, cy, cz)))
                })
            })
        }
    }
}

/// `run` traced on past its `end`, to hold a crossing `far` past it ([`crate::trace::past_end`]),
/// the net's span `wide` grown to where it reached, and whether the strip turns back near there
/// ([`Planned::turned`]). `None` where it does not run on.
fn run_on(
    ctx: &Ctx<'_>,
    run: &Run,
    wide: Extent1d,
    (end, far): (usize, f64),
    planned: (&[Frame], Point3),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Run, Extent1d, bool)>, GeomError> {
    // the march stops at the planned end, as the pin's sections past an end do
    let cut = crate::trace::room::EndCut::paid_for(planned.0, planned.1, |n| {
        crate::flat::pay(n, budget, stop)
    })?;
    let on = crate::trace::past_end(
        ctx.body,
        [run, ctx.run],
        (end, far),
        cut.as_ref(),
        ctx.tol,
        budget,
        stop,
    )
    .map_err(|cause| match cause {
        crate::TraceError::Exhausted(x) => GeomError::Exhausted(x),
        _ => GeomError::Stopped,
    })?;
    // the net runs on over the marched leg as far as its spans keep both feet in their grown
    // domains, proved over each span (t2 1221zzRL): the march's clipped predictor does not
    // establish the corrected span's containment, and the same rule reads reused spans
    // ([`spans_on`])
    let Some(on) = on else {
        return Ok(None);
    };
    // a ball's net runs as far as its march went ([`crate::trace::past_end`])
    if !run.blend().held_along() {
        let wide = marched(&on, wide, end).unwrap_or(wide);
        return Ok(Some((on, wide, false)));
    }
    let from = if end == 0 { wide.min() } else { wide.max() };
    let to = on
        .room()
        .and_then(|room| room.spans_until(on.spans(), from, end));
    // the net kept to the planned end, however far the search reached
    let pl = planned_until(
        on.blend(),
        on.spans(),
        (from, end),
        planned,
        ctx.tol,
        budget,
        stop,
    )?;
    let to = kept_to(to, pl.to, end);
    let over = match to {
        Some(to) if end == 0 => Extent1d::new(to.min(wide.min()), wide.max()),
        Some(to) => Extent1d::new(wide.min(), to.max(wide.max())),
        None => None,
    };
    Ok(Some((on, over.unwrap_or(wide), pl.turned)))
}

/// `wide` run on at `end` to where `on`'s spans end.
fn marched(on: &Run, wide: Extent1d, end: usize) -> Option<Extent1d> {
    let (first, last) = (on.spans().first()?, on.spans().last()?);
    if end == 0 {
        Extent1d::new(first.t()[0].min(wide.min()), wide.max())
    } else {
        Extent1d::new(wide.min(), last.t()[1].max(wide.max()))
    }
}

/// `wide` run on at `end` over `run`'s own spans past `along`: a ball's by at most half of `along`,
/// as [`crate::trace::past_end`] marches it; a held chamfer's as far as they carry both feet
/// inside their supports' grown domains and within the run's own limits there
/// ([`crate::trace::Run::room`], row PF1992): the same rule as the march past an open end, so
/// the net's room does not depend on whether the trace already reached it (t2 1221zzQZ).
fn spans_on(
    run: &Run,
    [wide, along]: [Extent1d; 2],
    end: usize,
    planned: (&[Frame], Point3),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Extent1d, bool), GeomError> {
    if !run.blend().held_along() {
        let (Some(first), Some(last)) = (run.spans().first(), run.spans().last()) else {
            return Ok((wide, false));
        };
        let most = crate::trace::EXTENSION * along.length();
        // no farther round an arc than leaves the net's two ends apart (row PF8856)
        let [low, high] = run
            .room()
            .map_or([f64::NEG_INFINITY, f64::INFINITY], |r| r.caps);
        let over = if end == 0 {
            let to = first.t()[0].max(along.min() - most).max(low);
            Extent1d::new(to.min(wide.min()), wide.max())
        } else {
            let to = last.t()[1].min(along.max() + most).min(high);
            Extent1d::new(wide.min(), to.max(wide.max()))
        };
        return Ok((over.unwrap_or(wide), false));
    }
    let Some(room) = run.room() else {
        return Ok((wide, false));
    };
    let from = if end == 0 { along.min() } else { along.max() };
    let (rm, pl) = (
        room.spans_until(run.spans(), from, end),
        planned_until(
            run.blend(),
            run.spans(),
            (from, end),
            planned,
            tol,
            budget,
            stop,
        )?,
    );
    let Some(to) = kept_to(rm, pl.to, end) else {
        return Ok((wide, pl.turned));
    };
    let over = if end == 0 {
        Extent1d::new(to.min(wide.min()), wide.max())
    } else {
        Extent1d::new(wide.min(), to.max(wide.max()))
    };
    Ok((over.unwrap_or(wide), pl.turned))
}

/// Whether the turn at `v` lies past the rails' end at `end`, the station `t` of `spine`, by
/// more than `tol` along the run (row `PF8832`): the two walls lean over the face the rounds
/// share, so their edge runs on outward from the rounds' side rails to `v`. The rounds' mitre
/// leaves their side rails' crossing along that edge, both rounds tangent to the walls there, so
/// it bows out past the rails' ends before it turns in to the shared face. Between walls square
/// to the face, or leaning away, it turns in at once. The vertex decides only whether the net is
/// marched on, not how far (the march has its own room, at most half the run). `false` where the
/// spine has no direction at `t`.
fn turn_past(body: &Brep, spine: &Spine, (t, end): (f64, usize), v: VertexId, tol: f64) -> bool {
    let (side, sign) = if end == 0 {
        (Approach::Above, -1.0)
    } else {
        (Approach::Below, 1.0)
    };
    let (Some(along), Some(v)) = (spine.tangent_dir(t, side), body.vertex(v)) else {
        return false;
    };
    (v.point() - spine.point(t)).dot(along.as_vec()) * sign > tol
}

/// The planes of the end faces that cut the net at `end` past its rails' ends: an end face
/// cut (`Cut`, `OnPlane`) or a chain of them (`Cuts`), or the plane of an open end's free edges
/// (`OpenCut`), each a plane or a net proved one within `tol`
/// ([`crate::flat::proved_plane`], row `PF9238`: they say only how far the net runs on). Empty where
/// the end is cut by none, or where any of them is no plane (a chamfer's net is then kept to its room
/// alone, and a round's as [`crate::trace::past_end`] says).
///
/// # Errors
///
/// A spent budget and a stop.
// perf: one recognition for each end face that is a net
fn end_planes(
    body: &Brep,
    end: &EndAt,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Frame>, GeomError> {
    let faces: Vec<FaceId> = match end {
        EndAt::Cut(_, f) | EndAt::OnPlane(_, f) => vec![*f],
        EndAt::Cuts(_, chain) => chain.faces().to_vec(),
        // no end face: the plane itself is known (row PF12158)
        EndAt::OpenCut(_, plane) => return Ok(vec![*plane]),
        _ => Vec::new(),
    };
    let Some(acc) = Accuracy::new(Length::from_mm(tol)) else {
        return Ok(Vec::new());
    };
    let mut planes = Vec::with_capacity(faces.len());
    for f in faces {
        let Some(p) = crate::flat::proved_plane(body, f, acc, budget, stop)? else {
            return Ok(Vec::new());
        };
        planes.push(*p.frame());
    }
    Ok(planes)
}

/// The planned end of the net kept past `from` at `end` (0 or 1): the far end of the first of
/// `spans` (in traversal order away from `from`) whose end station's section lies wholly past
/// every one of `planes` (the side away from `inner`, a point of the run inside its ends), so
/// the end faces' cut of the net lies inside it. scx's own design ([`crate::trace::room::EndCut`]:
/// the pin plans only an end cut by one plane with one transfer), modelled on the pin's planned end
/// (`fillet_executive/session/support_plan.rs`, `fillet_solver/p5/planned.rs`): the rails' ends
/// on the end face and the bound, the farthest station the cutting plane reaches on a
/// section, the net built a section past it (`LastPieceEnd::of_end`, the bound moved on by a
/// radius). The pin's trace searches over the supports' grown domains but keeps only the net to
/// that end (t2 1221zzRL, search vs keep). The section at a station lies within its chord `w`
/// of either foot (a round's arc is at most a half turn, inside the circle on its chord; a
/// chamfer is its chord), so both feet past each plane by more than `w` hold it past.
///
/// **A strip that folds first** (row `PF14361`). A flat cut into a cone, or leaning in a shaft,
/// narrows to a tip, and its edge turns round that tip just past the end face. The foot on the flat
/// keeps its distance from the edge, so where the edge bends as tightly as that distance the foot
/// runs back, and the strip folds over itself ([`turns_back::first`]). Where that comes before the
/// section is a chord past the planes, the net ends half as far past them as the section gets, where that
/// is more than `tol` farther than where it starts: the end faces cut it short of there all the same, and
/// the fold, which is no part of the face, stays off it. Where the section gets no farther than that, no net
/// is planned to end before the fold: the strip is planned as one that does not fold. Either way the
/// faces are checked once they are built ([`Planned::turned`]). A section that only turns away from
/// the planes as its edge bends, no foot running back, ends no net.
///
/// `to` is `None` where `planes` is empty or the section is never past.
fn planned_until(
    blend: &Blend,
    spans: &[RailSpan],
    (from, end): (f64, usize),
    (planes, inner): (&[Frame], Point3),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Planned, GeomError> {
    let none = |turned| Planned { to: None, turned };
    let mut pay = |n: u64| crate::flat::pay(n, budget, stop);
    let paid: &mut turns_back::Paid<'_> = &mut pay;
    let Some(cut) = crate::trace::room::EndCut::paid_for(planes, inner, &mut *paid)? else {
        return Ok(none(false));
    };
    let sign = if end == 0 { -1.0 } else { 1.0 };
    let [s0, s1] = blend.supports();
    // how far the chord at `t`, its feet read on the rails, is past the planes, and whether the section
    // there lies wholly past every one: a held chamfer's section is that chord
    let read = |t: f64, paid: &mut turns_back::Paid<'_>| {
        let feet = [s0, s1].map(|s| s.surface().point(s.rail().point(t)));
        cut.past_by(feet, paid)
    };
    let past = |t: f64, paid: &mut turns_back::Paid<'_>| Ok(read(t, paid)?.1);
    // the spans' parts read so far, in traversal order
    let mut seen: Vec<[f64; 2]> = Vec::new();
    let mut turned = false;
    for k in 0..spans.len() {
        paid(1)?;
        let k = if end == 0 { spans.len() - 1 - k } else { k };
        let Some(span) = spans.get(k) else { continue };
        let [a, b] = span.t();
        let (near, far) = if end == 0 { (b, a) } else { (a, b) };
        if (far - from) * sign <= 0.0 {
            continue;
        }
        // a span is the trace's step, not a section: a long leg is one span
        let lo = if (near - from) * sign < 0.0 {
            from
        } else {
            near
        };
        // the first station past, to the spine's resolution
        let hit = if past(far, paid)? {
            Some(turns_back::first_held([lo, far], past, paid)?)
        } else {
            None
        };
        if !turned {
            let over = [lo, hit.unwrap_or(far)];
            if let Some(fold) = turns_back::first(
                blend,
                over,
                |j, part| turns_back::foot_box(span, j, part),
                paid,
            )? {
                seen.push([lo, fold]);
                let start = read(from, paid)?.0.max(0.0);
                let (at, most) = turns_back::farthest(&seen, |t, paid| Ok(read(t, paid)?.0), paid)?;
                if past(at, paid)? {
                    let to = Some(turns_back::first_held([from, at], past, paid)?);
                    return Ok(Planned { to, turned });
                }
                turned = true;
                if most > start + tol {
                    let half = 0.5 * (start + most);
                    let held =
                        |t: f64, paid: &mut turns_back::Paid<'_>| Ok(read(t, paid)?.0 >= half);
                    let to = Some(turns_back::first_held([from, at], held, paid)?);
                    return Ok(Planned { to, turned });
                }
            } else {
                seen.push(over);
            }
        }
        if hit.is_some() {
            return Ok(Planned { to: hit, turned });
        }
    }
    Ok(none(turned))
}

/// Where a held strip's net ends past an end ([`planned_until`]).
struct Planned {
    /// The station, where the end faces plan one.
    to: Option<f64>,
    /// Whether the strip turns back on itself before a section is a whole chord past the end faces: the
    /// net ends close before that, or runs on through it, and what is built on it is checked
    /// ([`turns_back::refuse_folded`]).
    turned: bool,
}

/// The nearer to `along` at `end` of the room's extent `room` and the planned end `planned`
/// ([`planned_until`]): the trace's search may reach farther, the net kept stops at the
/// planned end.
fn kept_to(room: Option<f64>, planned: Option<f64>, end: usize) -> Option<f64> {
    match (room, planned) {
        (Some(r), Some(p)) => Some(if end == 0 { r.max(p) } else { r.min(p) }),
        (r, None) => r,
        // nothing admitted past `along`: nothing kept
        (None, Some(_)) => None,
    }
}

/// A net built once over a run's span, with what its faces read off it ([`Ctx::shared_net`]).
struct SharedNet {
    surface: Surface,
    /// The spine parameters it runs over.
    wide: Extent1d,
    /// Whether its run-on lost its walls and was cut short ([`BlendNet::clear_about`]).
    lost: bool,
    grid: scx_nurbs_surface::NurbsSurface<3>,
    leader: Leader,
    proof: NetProof,
    net_bound: Option<f64>,
    sampled: Option<Basis>,
    floor: Option<f64>,
    /// A walled net's plane foot as its fit gave it ([`BlendNet::walled_foot`]).
    foot: Option<Arc<NurbsCurve<3>>>,
}

/// The rails of a face on a [`SharedNet`] ([`Ctx::net_rails`]).
struct NetRails {
    rails: [FaceRail; 2],
    /// Each rail's `v` on the net (row PF6113: a joint section's foot at that `v` is on it).
    rail_vs: Vec<f64>,
    /// What both rails' bounds owe ([`BlendFace::sampled`]).
    sampled: Option<Basis>,
}

/// The stations at a net's knots, solved once for both rails where a rail's pcurve is
/// built on them ([`NetFeet::rail`], row PF2940).
struct NetFeet {
    /// The net's distinct `u` knots inside the rails' runs (spine parameters); empty for a net
    /// whose `u` is not the spine's (a revolution net).
    at: Vec<f64>,
    /// Each knot's feet and their derivatives along `t` from below and from above, once
    /// solved.
    solved: Option<Vec<FootNode>>,
}

/// One node of a rail's pcurve ([`NetFeet::rail`]): the feet's parameters (`u1, v1, u2, v2`)
/// and their derivatives along `t` read from below and from above (the same but at a spine's
/// knot).
#[derive(Clone, Copy)]
struct FootNode {
    t: f64,
    x: [f64; 4],
    below: [f64; 4],
    above: [f64; 4],
    /// A net station's reading, with what it may be off by ([`StationSides`]): every
    /// station node's span is charged in model space ([`span_lifted`]); `None` off one.
    station: Option<StationSides>,
}

impl NetFeet {
    fn new(
        grid: &scx_nurbs_surface::NurbsSurface<3>,
        leader: Leader,
        overs: [Extent1d; 2],
        closes: &[[f64; 2]],
    ) -> Self {
        let mut at = Vec::new();
        if matches!(leader, Leader::Spine) {
            let lo = overs[0].min().min(overs[1].min());
            let hi = overs[0].max().max(overs[1].max());
            // a closing piece's knots are no stations: the net there is the close's own
            // piece ([`BlendNet::closed`]), its rows no feet solved at its knots, and the
            // traced rail's piece there is the close's own feet, which the pcurve keeps
            let closed = |u: f64| closes.iter().any(|&[a, b]| a.min(b) <= u && u <= a.max(b));
            at.extend(
                grid.knots(ParamAxis::U)
                    .iter()
                    .copied()
                    .filter(|&u| lo < u && u < hi && !closed(u)),
            );
            at.dedup();
        }
        Self { at, solved: None }
    }

    /// Rail `j`'s pcurve over `over` on the net's stations: the traced rail's ends and knots
    /// (each side's derivative as the trace stored it, `C0` where the trace joined across a
    /// support's knot line) and a node at each of the net's knots outside its tangent closes,
    /// the feet there and their derivative ([`Blend::feet_jet`], seeded on the traced rails;
    /// the traced rail's where the foot stands within the zone of a support's `C0` knot line,
    /// [`near_kink`]), less any whose foot is within the zone of a trace node's; the cubic
    /// Hermite through the
    /// nodes. So the pcurve passes through the feet the net's row passes through (the pin's uv
    /// curves on its stations, the rails' knots and the net's). `None` for a
    /// revolution net, a net with no knot inside `over`, or a traced rail that is no NURBS.
    ///
    /// # Errors
    ///
    /// [`GeomError::Station`] where a net knot's feet are not found.
    fn rail(
        &mut self,
        cx: &Ctx<'_>,
        j: usize,
        rail: &Curve2,
        over: Extent1d,
        budget: &mut Budget,
    ) -> Result<Option<Curve2>, GeomError> {
        let Curve2::Nurbs(traced) = rail else {
            return Ok(None);
        };
        // the net's exact stations on the rail's piece (row PF5616, [`Run::stations`])
        let stations: Vec<f64> = cx
            .run
            .stations()
            .iter()
            .copied()
            .filter(|&t| over.min() <= t && t <= over.max())
            .collect();
        if j > 1
            || (stations.is_empty() && !self.at.iter().any(|&t| over.min() < t && t < over.max()))
        {
            return Ok(None);
        }
        if self.solved.is_none() {
            // perf: the feet and their derivative once per net knot, shared by both rails
            let mut nodes = Vec::with_capacity(self.at.len());
            for &t in &self.at {
                budget.charge(1)?;
                nodes.push(cx.foot_node(t)?);
            }
            self.solved = Some(nodes);
        }
        let Some(solved) = &self.solved else {
            return Ok(None);
        };
        let (iu, iv) = (2 * j, 2 * j + 1);
        let put = |x: &mut [f64; 4], p: Vec2| {
            if let Some(a) = x.get_mut(iu) {
                *a = p.x;
            }
            if let Some(b) = x.get_mut(iv) {
                *b = p.y;
            }
        };
        // places within the operation's resolution's zone of each other are one place: two
        // nodes there, read a hair apart, would be a span no control point could shape (a
        // hairpin)
        let surface = cx.blend.supports().get(j).map(Support::surface);
        let zone = cx.res.zone().mm();
        let same = |p: Point2, q: Point2| {
            surface.map_or(p == q, |s| (s.point(p) - s.point(q)).length() <= zone)
        };
        // the traced rail's own nodes: `over`'s ends and its knots inside `over`, each with
        // its two sides' derivatives as the trace stored them (`C0` where the trace joined
        // across a support's knot line): the pin's stations are the rails' knots and the
        // net's together. A knot at one place with an end of `over` or with the knot kept
        // before it is that node: the edge's interval may end a rounding away from the
        // trace's own knot there (6.5e-12 on `pt-859a93d35e74df8c`'s rails), and the
        // Hermite of the two would turn sharply between them
        let place = |t: f64| {
            let p = rail.point(t);
            Point2::new(p.x, p.y)
        };
        let breaks = rail_breaks(traced.knots(), over, place, same);
        let mut nodes: Vec<FootNode> = breaks
            .iter()
            .map(|b| {
                let mut n = FootNode {
                    t: b.t,
                    x: [0.0; 4],
                    below: [0.0; 4],
                    above: [0.0; 4],
                    station: None,
                };
                let p = rail.point(b.t);
                put(&mut n.x, Vec2::new(p.x, p.y));
                put(&mut n.below, rail.jet::<1>(b.below, Approach::Below).d[0]);
                put(&mut n.above, rail.jet::<1>(b.above, Approach::Above).d[0]);
                n
            })
            .collect();
        // a station of the net (row PF5616) is an exact place: the node there is the
        // station's own feet, each side's derivative read on its side ([`Ctx::station_node`]),
        // in place of the traced rail's node at that place (an end of `over` at a tangent
        // end's station, or a knot), else a node of its own. A sampled trace runs with no
        // joint across a support's knot line its rail does not turn at (the pin's
        // `knot_line_turns`), so there its own node stands off the station by up to the
        // trace's allowance and its derivative mixes the two sides' (case 25836 under
        // `Proofs::Sample`: the rail's node at the tangent end on face 17's rim, `V = 3`, read
        // `dv/dt` -0.336 where the rail runs on at -0.222, a knee of radius 3.9e-5 in the trim
        // 1.5e-5 along it); a certified trace's joint there is the station's to the rounding
        //
        // Each station is matched to the node the pcurve holds it at: a trace node at its
        // exact parameter, else the trace node at its place nearest it in the parameter (an
        // earlier pass through the same place, as at a closed rail's start, is not it; a
        // station a hair inside an end of `over` is that end, as the prism's tangent end
        // 1.3e-8 inside the rail's end at `0`, where a node of its own made a sliver span and a
        // knee); else a net knot, at its exact parameter or at its place. A station the net
        // took into a cut beside it ([`Run::stations`]) is that cut, and one with no node at
        // its place is no row of this net. A place matched once is not matched again.
        let mut held: Vec<Point2> = Vec::with_capacity(stations.len());
        let mut taken: Vec<f64> = Vec::with_capacity(stations.len());
        for &s in &stations {
            let local = |ts: &mut dyn Iterator<Item = f64>| {
                ts.filter(|&t| same(place(t), place(s)))
                    .min_by(|a, b| (a - s).abs().total_cmp(&(b - s).abs()))
            };
            let inside = |t: &f64| over.min() < *t && *t < over.max();
            let t = breaks
                .iter()
                .map(|b| b.t)
                .find(|&t| t == s)
                .or_else(|| local(&mut breaks.iter().map(|b| b.t)))
                .or_else(|| self.at.iter().copied().filter(inside).find(|&t| t == s))
                .or_else(|| local(&mut self.at.iter().copied().filter(inside)));
            let Some(t) = t.filter(|t| !taken.contains(t)) else {
                continue;
            };
            taken.push(t);
            // a node at an end of `over` reads its derivative inside it only
            let read = [t != over.min(), t != over.max()];
            let n = cx.station_node(t, read, cx.run.contact(s))?;
            let p = Point2::new(
                n.x.get(iu).copied().unwrap_or(0.0),
                n.x.get(iv).copied().unwrap_or(0.0),
            );
            if held.iter().any(|&q| same(p, q)) {
                continue;
            }
            held.push(p);
            match breaks
                .iter()
                .position(|b| b.t == t)
                .and_then(|i| nodes.get_mut(i))
            {
                Some(m) => *m = n,
                None => nodes.push(n),
            }
        }
        // a net knot whose foot is within the zone of a trace node's is that node, the one
        // station solved twice (a seam's or a knot line's crossing, solved by the trace and
        // reached again by the net's bisection, lands a hair apart): the operation holds
        // places within its resolution's zone to be one, and a span between them would be a
        // hairpin no control point could shape
        // each place read once on the support (`same`'s points): the test is every net knot
        // against every trace node (row PF3955: on `pt-859a93d35e74df8c` two surface points per
        // such pair were about 4% of the fillet under Sample)
        let lift = |p: Point2| surface.map(|s| s.point(p));
        let lifted: Vec<(Point2, Option<Point3>)> = breaks
            .iter()
            .map(|b| {
                let p = place(b.t);
                (p, lift(p))
            })
            .collect();
        let one_place = |n: &FootNode| {
            let p = Point2::new(
                n.x.get(iu).copied().unwrap_or(0.0),
                n.x.get(iv).copied().unwrap_or(0.0),
            );
            let lp = lift(p);
            lifted.iter().any(|&(q, lq)| match (lp, lq) {
                (Some(a), Some(b)) => (a - b).length() <= zone,
                _ => p == q,
            })
        };
        // a net knot whose foot stands within the zone of a support's knot line where the
        // support is no more than `C0` (a drafted wall's fit, G0 across its knots) reads the
        // feet's derivative there as the traced rail does: that line is a place, and the
        // feet's local rate within the zone of it is the fit's sub-resolution transition
        // across it, not the rail's (row PF5338: the drafted ellipse's wall foot 7e-8 short
        // of its knot line read `du/dt` 1.1786 against the rail's 1.0, and the Hermite
        // carried it over its 7.8e-3 span, 2.05e-4 off the rail in `u`). The trace holds the
        // rail within its tolerance across such a line, joined there or not; a joint's node
        // is that node already ([`one_place`]-like above)
        let kinks = surface.map_or_else(Vec::new, kink_lines);
        let traced_rate = |n: &mut FootNode| {
            let p = Point2::new(at4(n.x, iu), at4(n.x, iv));
            if surface.is_some_and(|s| near_kink(s, &kinks, p, zone)) {
                put(&mut n.below, rail.jet::<1>(n.t, Approach::Below).d[0]);
                put(&mut n.above, rail.jet::<1>(n.t, Approach::Above).d[0]);
            }
        };
        let at_station = |n: &FootNode| {
            let p = Point2::new(
                n.x.get(iu).copied().unwrap_or(0.0),
                n.x.get(iv).copied().unwrap_or(0.0),
            );
            held.iter().any(|&q| same(p, q))
        };
        nodes.extend(
            solved
                .iter()
                .filter(|n| over.min() < n.t && n.t < over.max() && !one_place(n) && !at_station(n))
                .copied()
                .map(|mut n| {
                    traced_rate(&mut n);
                    n
                }),
        );
        nodes.sort_by(|a, b| a.t.total_cmp(&b.t));
        let at = |x: &[f64; 4], i: usize| x.get(i).copied().unwrap_or(0.0);
        let Some(first) = nodes.first() else {
            return Ok(None);
        };
        let mut knots = vec![first.t; 4];
        let mut points = vec![[at(&first.x, iu), at(&first.x, iv)]];
        for (a, b) in nodes.iter().zip(nodes.iter().skip(1)) {
            let h = b.t - a.t;
            let ctl = |x: &[f64; 4], d: &[f64; 4], k: f64| {
                [
                    at(x, iu) + k * h / 3.0 * at(d, iu),
                    at(x, iv) + k * h / 3.0 * at(d, iv),
                ]
            };
            // a span with a net station at either end, lifted to model space over every
            // piece its controls' uncertainty reaches, against the operation's zone (row
            // PF5616, t2 1218zzEK (d), 1218zzEV 2, 1218zzFC): the controls as built, both ends'
            // errors applied together to the span's hull
            let (ca, cb) = (ctl(&a.x, &a.above, 1.0), ctl(&b.x, &b.below, -1.0));
            let node = |n: &FootNode| [at(&n.x, iu), at(&n.x, iv)];
            let ends = [
                SpanEnd {
                    node: node(a),
                    control: ca,
                    station: a.station.map(|st| (st, Approach::Above)),
                },
                SpanEnd {
                    node: node(b),
                    control: cb,
                    station: b.station.map(|st| (st, Approach::Below)),
                },
            ];
            let at_t = if b.station.is_some() { b.t } else { a.t };
            let total = if a.station.is_none() && b.station.is_none() {
                0.0
            } else {
                match surface {
                    Some(s) => span_lifted(s, j, h, ends, budget)?.unwrap_or(f64::INFINITY),
                    None => f64::INFINITY,
                }
            };
            if !(total <= zone) {
                return Err(GeomError::Station {
                    edge: cx.lead(),
                    cause: StationError::SideOffPiece {
                        t: at_t,
                        support: Some(j),
                    },
                });
            }
            points.extend([ca, cb, [at(&b.x, iu), at(&b.x, iv)]]);
            knots.extend([b.t; 3]);
        }
        knots.push(nodes.last().map_or(first.t, |n| n.t));
        let curve = scx_nurbs::KnotVector::new(3, knots)
            .ok()
            .and_then(|kv| NurbsCurve::new(kv, points, None).ok());
        Ok(curve.map(|c| Curve2::Nurbs(Arc::new(c))))
    }
}

/// The sides of `e` that the coordinate `of` of `rail` over `over` is not proved inside of, the
/// other as far off as may be; `None` where it is proved inside both. By halving: a piece whose
/// enclosure is inside is done. One still across a side when it can be halved no further, or
/// when the halvings are spent, counts as reaching it: it may touch the side or pass it, or be
/// inside it with an enclosure too loose to show so.
fn sides_reached(
    rail: &Curve2,
    over: &Extent1d,
    e: Extent1d,
    of: impl Fn(Point2<Ivl>) -> Ivl,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, GeomError> {
    let (mut low, mut high) = (false, false);
    let mut left = 4096_u32;
    let mut todo = vec![(over.min(), over.max())];
    while let Some((a, b)) = todo.pop() {
        stop.check()?;
        budget.charge(1)?;
        let x = of(rail.point_over(Ivl::new(a, b)));
        let (under, above) = (!(x.lo >= e.min()), !(x.hi <= e.max()));
        // nothing here that is not known already
        if (!under || low) && (!above || high) {
            continue;
        }
        let m = 0.5 * (a + b);
        let at = of(rail.point_over(Ivl::from(m)));
        // past the side for certain, or no finer piece
        let last = left == 0 || !(a < m && m < b);
        low |= at.hi < e.min() || (last && under);
        high |= at.lo > e.max() || (last && above);
        if !last {
            left -= 1;
            todo.extend([(m, b), (a, m)]);
        }
    }
    Ok((low || high).then_some([
        if low { e.min() } else { f64::NEG_INFINITY },
        if high { e.max() } else { f64::INFINITY },
    ]))
}

/// `rail`, a pcurve on the procedural support `s`, with each control point past a side of the
/// support's net that the rail over `over` reaches moved onto that side, and a bound on how
/// far any of its points moved in model space ([`move_lifted`]). `None` where the rail is
/// proved inside every side ([`sides_reached`]), though control points of it may not be; where
/// `over` runs past the rail's own domain (its points there are no mean of the control
/// points); where it has a weight other than 1 (its stored points are then its numerators over
/// its weights only to rounding, which the bound does not hold); or where a control point is
/// past the side by more than `zone`: that is a rail continued off the net, kept as it is for
/// the reader to refuse.
///
/// The rail reaches a side at its end, or between its ends: a chamfer as deep as a round
/// pocket (#29753) touches the pocket's rim, the wall's side, at the middle of its rail, read
/// at stations as 7e-15 over the side there and 7e-4 inside it at both ends.
///
/// A rail that ends on its support's side is traced there, so its foot is the side's to the
/// trace's rounding only (a wrapped wall's rim at `v = 0.2`, met at `0.2 + 6e-15`, PF5044).
/// The net ends at the side: a face bounded by the rail as traced would have no net under its
/// last strip. The curve is a mean of its control points with weights that are not negative
/// and sum to one, so it moves by no more than the farthest of them, and with them all on the
/// net it is on the net.
///
/// Only a procedural support's: its definition runs on past the net it is read through, where
/// a NURBS support ends at its knots and the face's box is cut there. A direction the net
/// covers a whole period of has no side.
// perf: one pass over the control points per rail on a procedural support, and one enclosure of
// the support's partials where one is past a side; before that, for a direction with a control
// point past a side, a search by at most 4096 halvings, each piece charged to the budget.
fn held_to_net(
    rail: &Curve2,
    over: &Extent1d,
    s: &Surface,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Curve2, f64)>, GeomError> {
    let (Curve2::Nurbs(n), Surface::Procedural(p)) = (rail, s) else {
        return Ok(None);
    };
    let on = n.domain();
    if !(on.min() <= over.min() && over.max() <= on.max())
        || n.weights().is_some_and(|w| !w.iter().all(|&w| w == 1.0))
    {
        return Ok(None);
    }
    let (have, dom) = (p.net().domain(), s.domain());
    // a side only where a control point is past it: elsewhere there is nothing to move
    let side = |e: Extent1d, d: ParamDomain, k: usize| match d {
        ParamDomain::Periodic { period, .. } if e.length() >= period => None,
        _ => n
            .points()
            .iter()
            .filter_map(|q| q.get(k))
            .any(|x| !(e.min() <= *x && *x <= e.max()))
            .then_some(e),
    };
    let [mut on_u, mut on_v] = [None; 2];
    if let Some(e) = side(have.x_interval(), dom.u, 0) {
        on_u = sides_reached(rail, over, e, |p| p.x, budget, stop)?;
    }
    if let Some(e) = side(have.y_interval(), dom.v, 1) {
        on_v = sides_reached(rail, over, e, |p| p.y, budget, stop)?;
    }
    let sides = [on_u, on_v];
    if sides == [None, None] {
        return Ok(None);
    }
    let mut points = n.points().to_vec();
    let mut by = [0.0_f64; 2];
    let mut hull = [None::<Ivl>; 2];
    for q in &mut points {
        for (((x, e), b), h) in q.iter_mut().zip(sides).zip(&mut by).zip(&mut hull) {
            *h = Some(h.map_or(Ivl::from(*x), |h| h.hull(Ivl::from(*x))));
            if let Some([lo, hi]) = e {
                let on = x.clamp(lo, hi);
                // a point on the net moves by nothing, not by an interval's rounding of 0
                if on != *x {
                    *b = b.max((Ivl::from(*x) - Ivl::from(on)).mag());
                    *x = on;
                }
            }
        }
    }
    let [Some(u), Some(v)] = hull else {
        return Ok(None);
    };
    if by == [0.0; 2] {
        return Ok(None);
    }
    let moved = move_lifted(s, [u, v], by, budget)?.filter(|&m| m <= zone);
    let Some(moved) = moved else {
        return Ok(None);
    };
    let weights = n.weights().map(<[f64]>::to_vec);
    Ok(NurbsCurve::new(n.knot_vector().clone(), points, weights)
        .ok()
        .map(|c| (Curve2::Nurbs(Arc::new(c)), moved)))
}

/// The `k`th of `x`, 0 past its end.
fn at4(x: [f64; 4], k: usize) -> f64 {
    x.get(k).copied().unwrap_or(0.0)
}

/// `surface`'s interior knot lines across which it may be no more than `C0`: each knot held
/// `degree` times or more, once per line however many times it is held (t2 1218zzDO). Such
/// multiplicity permits a kink, it does not establish one: a smooth repeated knot is listed
/// too, where the traced rail's rate is the feet's own ([`NetFeet::rail`]).
fn kink_lines(surface: &Surface) -> Vec<(ParamAxis, f64)> {
    let Surface::Nurbs(n) = surface else {
        return Vec::new();
    };
    let mut lines = Vec::new();
    for axis in [ParamAxis::U, ParamAxis::V] {
        let kv = n.knot_vector(axis);
        let dom = kv.domain();
        let all = kv.knots();
        let mut i = 0;
        while let Some(&k) = all.get(i) {
            let held = all
                .get(i..)
                .map_or(1, |rest| rest.iter().take_while(|&&x| x == k).count());
            if dom.min() < k && k < dom.max() && held >= kv.degree() {
                lines.push((axis, k));
            }
            i += held.max(1);
        }
    }
    lines
}

/// Whether the point `p` of `surface` stands within `zone` (model units) of one of its knot lines
/// `lines` ([`kink_lines`]), read along the surface: the piece of the iso-line through `p` from `p`
/// to the line (the line's parameter varying, the other held at `p`'s) lies within `zone` of `p`'s
/// point, certified span by span from each knot span's Bézier hull
/// ([`scx_nurbs_surface::NurbsSurface::iso_within`]), a single span folded back on itself included.
/// So the answer is the surface's, not its parameterization's, and a remote branch a fold brings
/// near in space is no neighbour: the way there leaves the zone (row PF5772, t2 1218zzED: a
/// first-order rate times the parameter step read the same line near or not under two regular
/// parameterizations of one sheet). Where the hull does not certify it (a piece leaving the zone, a
/// looser hull, a weight not certified positive, a refused enclosure) the line is not near, and the
/// feet keep their solved rates. A G0 fit's knot line, whose transition within the zone is below
/// the resolution ([`NetFeet::rail`]).
///
/// `p` is read where the surface's evaluation reads it ([`place_foot`]): a periodic direction
/// taken into the domain by whole periods; a foot past a bounded end by a rounding excursion is
/// put on that end, and the piece enclosed is the one from there, held within the zone less a
/// certified bound on how far the surface moves over the excursion at every point of the way to
/// the line ([`scx_nurbs_surface::NurbsSurface::strip_shift_bound`]), so it is the foot's actual,
/// continued iso-line that stands within the zone. A foot materially past a bounded end, or an
/// excursion whose bound is refused or takes the zone, is no neighbour of any line (t2 1218zzGG: a
/// clamp by any distance certified another iso-line; t2 1218zzHP: the kernel's on-range slack let
/// a foot half a domain past read the end's iso-line, flat where the continued one rises 0.5). The
/// way to the line is the one inside the domain: a line nearer across a periodic seam is not
/// taken, and the solved rates stand.
fn near_kink(surface: &Surface, lines: &[(ParamAxis, f64)], p: Point2, zone: f64) -> bool {
    let Surface::Nurbs(net) = surface else {
        return false;
    };
    let at = surface.point(p);
    let Some(foot) = place_foot(net, p) else {
        return false;
    };
    let (real, q) = (foot.real, foot.at);
    lines.iter().any(|&(axis, k)| {
        let (on, from) = if axis == ParamAxis::U {
            (Point2::new(k, real.y), q.x)
        } else {
            (Point2::new(real.x, k), q.y)
        };
        // perf: the line's own point on the foot's iso-line first, one evaluation; the piece
        // ends there, so a point outside the zone is an answer the enclosure would give too
        if !((surface.point(on) - at).length() <= zone) {
            return false;
        }
        // the piece enclosed runs from the end the foot is placed on: the zone it is held in
        // gives up how far the excursion moves the surface anywhere along the way
        let Some(shift) = foot.shift(net, axis, k) else {
            return false;
        };
        let reach = if shift > 0.0 {
            (zone - shift) * (1.0 - 2.0 * UNIT)
        } else {
            zone
        };
        // an enclosure refused (a parameter off the knot range, a rounding not bounded)
        // certifies nothing: the solved rates stand, as for an uncertified hull
        reach > 0.0
            && matches!(
                net.iso_within(axis, [q.x, q.y], [from, k], [at.x, at.y, at.z], reach),
                Ok(true)
            )
    })
}

/// A foot placed on a net's domain ([`place_foot`]).
#[derive(Clone, Copy, Debug)]
struct PlacedFoot {
    /// The foot as the evaluator reads it: taken into the domain by whole periods along a
    /// direction the net repeats in, as solved along a bounded one.
    real: Point2,
    /// The foot on the domain: `real` put on the bounded end it is past by a rounding excursion.
    at: Point2,
    /// How far `real` is past a bounded end along `u` and along `v`, rounded up; 0 on the domain.
    past: [f64; 2],
}

impl PlacedFoot {
    /// A certified bound on how far the surface moves between any point of the iso-line piece
    /// from `real` to the knot line at `k` along `line` and its counterpart on the piece from
    /// `at`, both parameters put on the domain: the excursion along each direction, over the
    /// strip it spans and every parameter the way takes across, by
    /// [`scx_nurbs_surface::NurbsSurface::strip_shift_bound`] (the end piece's polynomial
    /// continued past the end), summed and rounded up. 0 on the domain; `None` where a bound is
    /// refused.
    fn shift(
        &self,
        net: &scx_nurbs_surface::NurbsSurface<3>,
        line: ParamAxis,
        k: f64,
    ) -> Option<f64> {
        let of = |x: Point2, axis: ParamAxis| if axis == ParamAxis::U { x.x } else { x.y };
        let mut total = 0.0;
        for (axis, o) in [(ParamAxis::U, self.past[0]), (ParamAxis::V, self.past[1])] {
            if o == 0.0 {
                continue;
            }
            let across_axis = if axis == ParamAxis::U {
                ParamAxis::V
            } else {
                ParamAxis::U
            };
            let (a, b) = (of(self.real, axis), of(self.at, axis));
            let (c, d) = (of(self.real, across_axis), of(self.at, across_axis));
            let (mut lo, mut hi) = (c.min(d), c.max(d));
            if across_axis == line {
                (lo, hi) = (lo.min(k), hi.max(k));
            }
            total += net
                .strip_shift_bound(axis, [a.min(b), a.max(b)], [lo, hi], o)
                .ok()?;
        }
        Some(total * (1.0 + gamma(2)))
    }
}

/// The foot `p` on `net`'s domain where the evaluator reads it: along a direction the net repeats
/// in, taken in by whole periods ([`scx_nurbs_surface::NurbsSurface::home`]); along a bounded one,
/// kept inside, and put on the end it is past by a rounding excursion only: at rounding scale at
/// that end (within `γ(8)` of the larger of the end's magnitude and the knot span ending there,
/// the few roundings of a solved parameter) and a small fraction of that span (the kernel's
/// on-range slack [`scx_nurbs_surface::ON_RANGE_SLACK`], the pin's `BOUNDARY_ROUNDING`, of the
/// span rather than of the range's magnitude). `None` past that: the end piece's continuation is
/// no part of the net the knot lines bound (row PF5772, t2 1218zzGG, 1218zzHP: on the range's
/// magnitude the slack admitted half a domain at `v` near 1e9, and half a span 1e-9 long). The
/// excursion kept is charged by [`PlacedFoot::shift`]. The shallow ellipse boss's round solves a
/// foot at `v` 0.30000000000000016 on a side ending at 0.3: read at 0.3. A periodic foot exactly
/// on the upper end keeps it: the evaluator reads that point on the lower end's piece
/// (`home` with [`Approach::Above`]), the same point of the closed net, but the way to a line
/// runs from the end the foot is on.
fn place_foot(net: &scx_nurbs_surface::NurbsSurface<3>, p: Point2) -> Option<PlacedFoot> {
    // (the foot as read, on the domain, the excursion)
    let place = |axis: ParamAxis, t: f64| -> Option<(f64, f64, f64)> {
        if !t.is_finite() {
            return None;
        }
        let kv = net.knot_vector(axis);
        let (lo, hi) = kv.ends();
        if net.period(axis).is_some() {
            let t = if (lo..=hi).contains(&t) {
                t
            } else {
                net.home(axis, t, Approach::Above).0
            };
            return Some((t, t, 0.0));
        }
        let (end, over, span) = if t > hi {
            let inner = kv.knots().iter().rev().find(|&&x| x < hi)?;
            (hi, t - hi, hi - inner)
        } else if t < lo {
            let inner = kv.knots().iter().find(|&&x| x > lo)?;
            (lo, lo - t, inner - lo)
        } else {
            return Some((t, t, 0.0));
        };
        let over = over * (1.0 + gamma(2));
        let rounding = gamma(8) * end.abs().max(span);
        (over <= rounding && over <= scx_nurbs_surface::ON_RANGE_SLACK * span)
            .then_some((t, end, over))
    };
    let (ru, u, ou) = place(ParamAxis::U, p.x)?;
    let (rv, v, ov) = place(ParamAxis::V, p.y)?;
    Some(PlacedFoot {
        real: Point2::new(ru, rv),
        at: Point2::new(u, v),
        past: [ou, ov],
    })
}

/// One node of a rail's pcurve read off the traced rail ([`rail_breaks`]): its parameter, and
/// the parameters each side's derivative is read at. A node that stands for knots at one place
/// reads its derivative before it at the first of them and after it at the last, so neither
/// side is read on the hair-wide span between them (PF3142: a trace joined at its seed left
/// knots `7.5e-15` apart, and that span's derivative, `0.88` against the rail's `0.89`, bent
/// the Hermite `8e-6` off the rail in `u`, `2.4e-4` on the wall).
#[derive(Clone, Copy, Debug, PartialEq)]
struct RailBreak {
    t: f64,
    below: f64,
    above: f64,
}

impl RailBreak {
    const fn at(t: f64) -> Self {
        Self {
            t,
            below: t,
            above: t,
        }
    }
}

/// The traced rail's own nodes of a rail's pcurve on a net's stations ([`NetFeet::rail`]):
/// `over`'s ends and the rail's knots `knots` inside `over`, in order, less any knot at one
/// place (`same`, on the places `place` reads) with an end of `over` or with the knot kept
/// before it: the end or that knot stands for it, its derivative on that side read past the
/// knot it stands for ([`RailBreak`]). Two nodes at one place, read a hair apart, make a span
/// no control point could shape (a hairpin); an edge's interval may end a rounding away from
/// the trace's own knot there (6.5e-12 on `pt-859a93d35e74df8c`'s rails).
fn rail_breaks(
    knots: &[f64],
    over: Extent1d,
    place: impl Fn(f64) -> Point2,
    same: impl Fn(Point2, Point2) -> bool,
) -> Vec<RailBreak> {
    let end = place(over.max());
    let mut breaks = vec![RailBreak::at(over.min())];
    let mut last = place(over.min());
    // the first of the last knots inside `over` at the end's place: the end's derivative
    // before it is read there
    let mut end_below: Option<f64> = None;
    for &k in knots {
        if !(over.min() < k && k < over.max()) {
            continue;
        }
        let Some(b) = breaks.last_mut() else {
            continue;
        };
        if k <= b.above {
            continue;
        }
        let at = place(k);
        if same(at, last) {
            b.above = k;
        } else if same(at, end) {
            end_below.get_or_insert(k);
        } else {
            breaks.push(RailBreak::at(k));
            last = at;
            end_below = None;
        }
    }
    if breaks.last().is_some_and(|b| b.t < over.max()) {
        breaks.push(RailBreak {
            below: end_below.unwrap_or_else(|| over.max()),
            ..RailBreak::at(over.max())
        });
    }
    breaks
}

/// Whether `q` lies within `reach` of the piece of `curve` over `interval`: a foot past the
/// piece's end is the nearer end's ([`Curve::foot_within`], row `PF3169`), the rule of
/// `insert`'s `piece_distance`. A curve that cannot be inverted holds nothing.
fn within_reach(
    curve: &Curve,
    interval: &Extent1d,
    q: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, GeomError> {
    match curve.invert_within(q, Some(interval), budget, stop) {
        Ok(inv) => Ok(curve.foot_within(interval, q, inv).distance <= reach),
        Err(CurveError::Exhausted(e)) => Err(GeomError::Exhausted(e)),
        Err(CurveError::Stopped) => Err(GeomError::Stopped),
        // none read: not on it
        Err(_) => Ok(false),
    }
}

/// The parameter of `foot`, the foot of `q` on the whole of `curve`, on the turn of the piece over
/// `interval` (a periodic curve's foot comes on the curve's own turn, and a piece over its seam
/// holds it a turn on), and whether the piece holds `q` there.
///
/// Many turns out a parameter moved is rounded, and `foot`'s distance is not its own: the piece
/// holds `q` only where the point at the moved parameter is itself within `reach` of `q`
/// (row `PF11635`). `false` there says that this does not tell, not that `q` lies past an end.
fn on_own_turn(
    curve: &Curve,
    interval: &Extent1d,
    q: Point3,
    foot: &scx_curve::Foot,
    reach: f64,
    budget: &mut Budget,
) -> Result<(f64, bool), GeomError> {
    let at = curve.domain().period().map_or(foot.at, |per| {
        foot.at + per * ((interval.mid() - foot.at) / per).round()
    });
    let holds = interval.contains_value(at, 0.0);
    if !holds || at == foot.at {
        return Ok((at, holds && foot.distance <= reach));
    }
    if matches!(curve, Curve::Nurbs(_)) {
        budget.charge(1)?;
    }
    Ok((at, (curve.point(at) - q).length() <= reach))
}

struct Ctx<'a> {
    body: &'a Brep,
    run: &'a Run,
    /// [`Ready::busy`].
    busy: &'a [VertexId],
    /// [`Ready`]'s ends whose rails crossed past their end faces (row `TB16`).
    crossed: [bool; 2],
    /// [`Ready::mixed`].
    mixed: [bool; 2],
    /// The side edge each end's turned-back rail runs past ([`Ready::turned`]), which goes.
    gone: [Option<EdgeId>; 2],
    /// Whether the round fills a concave edge: it adds material, so each end face grows by
    /// the round's section past the face (research 80 "`BL7q` as built"), and a net's marched
    /// rib there may leave the face's uv box: the box is taken to the rail ends' feet
    /// ([`Ctx::marched_rib`], row PF3215).
    fills: bool,
    blend: &'a Blend,
    tol: f64,
    fit: NetFit,
    net: NetBy,
    /// Whether the net's span certificates run ([`Proofs::Prove`]) or are deferred
    /// ([`Ctx::closing_net`]).
    proofs: Proofs,
    res: Resolution,
    stop: &'a Stop,
}

/// One piece of a round's cut by an end face: its curve, and where the general intersector
/// traced it, its pcurves on the round and on the face (else they are the closed forms).
struct CutPiece {
    curve: Curve,
    traced: Option<[Curve2; 2]>,
    /// A traced piece whose certificate is looser than the approximation tolerance: the
    /// cut through it is refused, not built.
    loose: bool,
    /// A traced piece's certificate (its curve's bound from both surfaces, which the rib's
    /// edge records, [`Rib::sampled`]; row PF1568) and what the rib owes for the tracing
    /// ([`scx_ssi::general::Traced::debts`]; PF1216: [`Owed::ScxRetry`], the branch written by
    /// the dense cubic after the march's proof of it refused). `None` for a closed form's piece.
    traced_bound: Option<(CurveBound, Debts)>,
    /// Where the tracing's sampled arm ran (the decision site `MarchCert`, row PF3784, under
    /// [`Proofs::Sample`]): the basis its mark records, `Basis::Decided` owing
    /// [`Owed::MarchCert`], which the rib's edge records ([`Rib::sampled`]).
    decided: Option<Basis>,
    /// A traced piece's pcurves' certified distance from its curve ([`Rib::stands`]).
    stands: Option<Length>,
    /// How far a closed form that is not the section stands from the two surfaces
    /// ([`scx_ssi::analytic::IntersectionCurve::on_surfaces`]): the rib's edge records it, and its
    /// uses the gaps of the pcurves written for it. `None` for a trace and for an exact piece.
    walls: Option<Length>,
}

impl CutPiece {
    /// This closed piece written to close within `over` instead, and there the parameters of
    /// its arc past its own closing point, from `over`'s end round to its start: split at
    /// `over`'s middle and joined where it closed, the curve and its pcurves alike. `None`
    /// where it is not a NURBS curve, or its ends or a pcurve's do not meet within `tol`.
    ///
    /// No bound is taken over, whether or not an end moved: a split, a knot past the join or a
    /// control point moved on by a period may each round, and beside a short span a rounding of
    /// the parameter is a step in space. Both pcurves (those written for it, of a closed form)
    /// are enclosed against the joined curve over the whole arc, its feet included. The larger
    /// gap is how far the curve stands from both surfaces ([`CurveBound::ToSurfaces`], or a
    /// closed form's `walls`): what was proved of the intersection was of the old curve. `None`
    /// where that gap is past `tol` and the bound the trace gave, or a foot is `tol` off where it
    /// was. What the trace owes, and whether it was proved, stays.
    // perf: two certified gap searches over the arc, in every mode, only for a cut whose wanted arc
    // runs past its closing point; for a closed form the caller's two more
    #[allow(clippy::too_many_arguments)]
    fn closed_at(
        self,
        over: Extent1d,
        surfaces: [&Surface; 2],
        tol: f64,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Self, Extent1d)>, Off> {
        let Curve::Nurbs(n) = &self.curve else {
            return Ok(None);
        };
        let (dom, at) = (n.domain(), over.mid());
        let joined = n
            .split(at)
            .and_then(|(first, second)| second.joined(&first, tol));
        let (Ok(curve), Some(arc)) = (joined, Extent1d::new(over.max(), over.min() + dom.length()))
        else {
            return Ok(None);
        };
        let curve = Curve::Nurbs(Arc::new(curve));
        let feet = [(over.max(), arc.min()), (over.min(), arc.max())];
        if !feet
            .iter()
            .all(|(was, is)| self.curve.point(*was).distance(curve.point(*is)) <= tol)
        {
            return Ok(None);
        }
        let [s0, s1] = surfaces;
        let images = match &self.traced {
            Some([on_round, on_face]) => [
                image_closed_at(on_round, s0, (dom, at), tol),
                image_closed_at(on_face, s1, (dom, at), tol),
            ],
            None => surfaces.map(|s| pcurve_of(&curve, s, arc, res).ok()),
        };
        let [Some(on_round), Some(on_face)] = images else {
            return Ok(None);
        };
        let had = self.stands.or(self.walls).map_or(0.0, Length::mm);
        let mut off = 0.0_f64;
        for (s, pc) in [(s0, &on_round), (s1, &on_face)] {
            let gap = match enclosed(s, pc, &curve, arc, tol, budget, stop) {
                Ok(gap) => gap,
                Err(Off::Gap(_)) => return Ok(None),
                Err(spent) => return Err(spent),
            };
            let gap = round_up(gap + scx_surface::standing_rounding(&curve, s, arc));
            if !(gap <= tol.max(had)) {
                return Ok(None);
            }
            off = off.max(gap);
        }
        let off = Length::from_mm(off);
        let mut piece = Self { curve, ..self };
        if piece.traced.is_some() {
            piece.traced = Some([on_round, on_face]);
            piece.stands = Some(off);
            piece.traced_bound = piece
                .traced_bound
                .map(|(_, owed)| (CurveBound::ToSurfaces(off), owed));
        } else {
            piece.walls = Some(off);
        }
        Ok(Some((piece, arc)))
    }
}

/// The pcurve `on` of a closed curve on `s`, over its domain `dom`, split at `at` and joined
/// where it closed, as [`CutPiece::closed_at`]: the part moved past the join on the turn of a
/// periodic surface where the other left off, its bound the caller's to enclose. `None`
/// where it runs by another parameter, or its ends do not meet: apart on `s` by more than
/// `tol`, or at one place of `s` that its chart has twice (a seam that is no period), so that
/// the middle of the two in the chart is another place.
fn image_closed_at(
    on: &Curve2,
    s: &Surface,
    (dom, at): (Extent1d, f64),
    tol: f64,
) -> Option<Curve2> {
    let Curve2::Nurbs(n) = on else {
        return None;
    };
    if n.domain() != dom {
        return None;
    }
    let (first, second) = n.split(at).ok()?;
    let (end, start) = (on.point(dom.max()), on.point(dom.min()));
    let by = crate::rib_march::turned_to(s, end, start) - start;
    let points: Vec<[f64; 2]> = first
        .points()
        .iter()
        .map(|[u, v]| [u + by.x, v + by.y])
        .collect();
    let [u, v] = *points.first()?;
    let [x, y] = *second.points().last()?;
    let (onward, last) = (Point2::new(u, v), Point2::new(x, y));
    let joint = last + (onward - last) * 0.5;
    let place = s.point(last);
    if ![onward, joint]
        .iter()
        .all(|q| place.distance(s.point(*q)) <= tol)
    {
        return None;
    }
    let first = NurbsCurve::new(
        first.knot_vector().clone(),
        points,
        first.weights().map(<[f64]>::to_vec),
    )
    .ok()?;
    let gap = round_up((onward - last).length());
    let joined = second.joined(&first, gap).ok()?;
    Some(Curve2::Nurbs(Arc::new(joined)))
}

/// Which arc of a closed cut joins its feet ([`Ctx::inner_arc`]).
#[derive(Debug, Clone, Copy)]
enum CutArc {
    /// The one over these parameters.
    Between(Extent1d),
    /// The one past the point where the curve's domain closes, outside these parameters.
    Past(Extent1d),
}

impl CutArc {
    /// The rails whose feet this arc's ends are, start to end, where `rails` are those of
    /// `over`, the stretch between the feet: the other way round for any arc but that one,
    /// which starts at `over`'s end and closes to its start (a foot at the closing point is
    /// at either end of the domain).
    fn rails(self, over: Extent1d, [a, b]: [Point3; 2]) -> [Point3; 2] {
        if self.same(over) { [a, b] } else { [b, a] }
    }

    /// Whether this is the stretch `over` between the feet itself.
    fn same(self, over: Extent1d) -> bool {
        matches!(self, Self::Between(x) if x == over)
    }

    /// Its length in the parameter of a curve closing over `dom`.
    fn length(self, dom: Extent1d) -> f64 {
        match self {
            Self::Between(x) => x.length(),
            Self::Past(x) => dom.length() - x.length(),
        }
    }

    /// Its middle parameter on that curve.
    fn middle(self, dom: Extent1d) -> f64 {
        match self {
            Self::Between(x) => x.mid(),
            Self::Past(x) => {
                let t = x.max() + 0.5 * self.length(dom);
                if t > dom.max() { t - dom.length() } else { t }
            }
        }
    }
}

impl Ctx<'_> {
    fn lead(&self) -> EdgeId {
        self.run.lead()
    }

    fn covers(&self, edge: EdgeId) -> bool {
        self.run.covers(edge)
    }

    fn pcurve(&self, c: &Curve, s: &Surface, over: Extent1d) -> Result<Curve2, GeomError> {
        pcurve_of(c, s, over, self.res).map_err(|cause| GeomError::Pcurve {
            edge: self.lead(),
            cause,
        })
    }

    /// A net rail's pcurve on its support `s`: the closed form of `curve` where it holds,
    /// else the traced rail, its same-parameter gap to the net's row certified (row `EC2c`).
    /// `traced`, the net's bound plus the trace's, bounds how far the row stands from the
    /// support, not the gap at one parameter: the row and the traced rail are parametrised
    /// apart between the trace's nodes (on bbench's `fillet/tee-of-two-cylinders` the
    /// certified gap is at least `1.21e-5` against a `traced` of `1.14e-5`). The gap is asked
    /// against the tolerance, then against `traced` where that is larger, and recorded as the
    /// first that holds (SD132: a twisted sweep's flank rail, traced within `1.06e-4`, is on
    /// its support within `1e-7`), else against `traced` plus the tolerance and recorded as
    /// its certified upper bound,
    /// else the pcurve is the row's projection ([`projected`]), else [`GeomError::RailOff`].
    /// An uncertified net (`traced` is `None`) keeps the traced rail unbounded.
    fn on_support(
        &self,
        s: &Support,
        face: FaceId,
        curve: &Curve,
        over: Extent1d,
        traced: Option<f64>,
        sampled: bool,
        feet: &mut NetFeet,
        budget: &mut Budget,
    ) -> Result<(Curve2, bool, Option<f64>), GeomError> {
        budget.charge(1)?;
        // a closed chamfer's support is the pin's net of its offset face (research 88
        // `PF960`): the rail's pcurve is read on the face's exact offset, not the net
        let k = self.run.faces().iter().position(|&f| f == face);
        if let Some(swap) = self.swap(face) {
            return self.on_offset(s.rail(), face, curve, over, traced, swap);
        }
        if let Ok(pc) = pcurve_of(curve, s.surface(), over, self.res) {
            // the closed form is the curve's projection, held to the approximation tolerance:
            // the net's row need not lie on the support. On a sampled net the use is recorded
            // from here, so its gap is read here (row PF6788); on any other the use goes
            // unrecorded to the insert's look between the samples, which measures it
            // (`Insert::owe_between`)
            let gap = if sampled {
                self.closed_gap(s.surface(), &pc, curve, over, traced, face, budget)?
            } else {
                0.0
            };
            return Ok((pc, true, Some(gap)));
        }
        // the pin's uv curve under a net (`FilletSection::build` with `replace_rails`): the
        // Hermite of the stations' feet on the net's own knots, so the pcurve and the net's
        // row share their stations (row PF2940)
        let on_knots = match k {
            Some(j) => feet.rail(self, j, s.rail(), over, budget)?,
            None => None,
        };
        let rail = on_knots.as_ref().unwrap_or_else(|| s.rail());
        let zone = self.res.zone().mm();
        let held = held_to_net(rail, &over, s.surface(), zone, budget, self.stop)?;
        let (rail, moved) = held.as_ref().map_or((rail, 0.0), |(c, by)| (c, *by));
        let Some(traced) = traced else {
            return Ok((rail.clone(), false, None));
        };
        let reach = traced + self.tol;
        let first = traced.max(self.tol);
        // on a sampled net the rail's bound is owed, not proved (research 80 `SE1j`): under
        // Sample its gap is read at stations, as the pin reads it, and no interval proof is
        // paid; under Prove the gap is enclosed below, certified, whatever the net's basis
        // (row PF5231: the stations read 4.6e-6 on a rail whose gap is 7.1e-4, past its
        // recorded bound). The fork's two arms, one site. The Sample arm records the read
        // with the pin's gain on a sampled gap ([`TOL_GAP_GAIN`], row PF5260): the largest
        // station is at most the gap, so the read alone is a bound only where a station sits
        // on the peak (dual-ellipse rails at a wall tip read 2.6348e-4 against a certified
        // 2.6470e-4, and 4.0391e-4 at the enclosure's own lower end, undecided).
        if sampled
            && !matches!(self.proofs, Proofs::Prove)
            && let Some(gap) = sampled_gap(s.surface(), rail, curve, over, reach)
        {
            // the read is at stations, so what [`held_to_net`] moved the rail by is owed
            // beside it; the certified gaps below are of the rail as moved, and hold it
            let bound = (TOL_GAP_GAIN * gap).max(first) + moved;
            return Ok((rail.clone(), false, Some(bound)));
        }
        // perf: a rail traced past the tolerance is asked against the tolerance first, so a
        // rail that lies on its support within it records the tolerance, not the net's
        // bound: a use bound past the edge's reach sends scx_check to the face-level gap
        // through the support's net (SD132: about 20 s per flank use on a twisted sweep's
        // round). The ask costs one gap search per such rail (0.2-0.4 s on that round's flanks).
        // the Prove arm on a sampled net records what the Sample arm reads, certified: the
        // larger of the rail's gap and `first` (row PF5231: asked against the tolerance alone,
        // a chamfer's loft rails recorded 5e-6 where they had recorded their traced 1.38e-4,
        // and the check, given no room past the tolerance, left their faces undecided)
        let asks: &[f64] = if sampled {
            &[first]
        } else if traced > self.tol {
            &[self.tol, traced, reach]
        } else {
            &[first, reach]
        };
        let got = match within(s.surface(), rail, curve, over, asks, budget, self.stop) {
            Ok((pc, gap)) if sampled => Ok((pc.clone(), gap.max(first))),
            Ok((pc, gap)) => Ok((pc.clone(), gap)),
            // the Prove arm on a sampled net: the traced rail is the pin's uv curve, and its
            // gap past `first` is enclosed and recorded, certified (row PF5231: 7.12e-4
            // against a reach of 7.05e-4 at a wall tip under a centre spine), the search
            // carried on past `first`, not another route
            Err(Off::Gap(_)) if sampled => {
                enclosed(s.surface(), rail, curve, over, reach, budget, self.stop)
                    .map(|gap| (rail.clone(), gap.max(first)))
            }
            Err(Off::Gap(_)) => {
                let ask = Projected {
                    res: self.res,
                    tol: self.tol,
                    reach,
                };
                projected(curve, s.surface(), over, ask, budget, self.stop)
            }
            Err(e) => Err(e),
        };
        self.placed(face, reach, got)
    }

    /// How far the net support standing in for `face` lies off it, where one does (a closed
    /// chamfer's, research 88 `PF960`).
    fn swap(&self, face: FaceId) -> Option<f64> {
        let k = self.run.faces().iter().position(|&f| f == face)?;
        self.run.swapped().get(k).copied().flatten()
    }

    /// The rail of a round along a line of constant parameter of its support's net (issue 3647), as
    /// that line: exact where the round's row `row` is a fit of it. A round over the end of a
    /// curvature-smooth round runs along one, a single piece from foot to foot, which leaves the
    /// plane at the foot by its fourth power; the row is some thousands of pieces whose first are
    /// rounding there, and tells neither that it leaves nor to which side.
    ///
    /// The line lies off the round's face `net`, where the row is `on_net`, by no more than the fit's
    /// tolerance at the same parameter. That is proved here and not handed on: it is the round's use
    /// of the edge that stands so far off, and the insert reads that use's gap itself. Added to the
    /// support's use it stated a gap that use does not have, and the body check measured the two
    /// faces' images against each other for it (a loft's rim 11 times the work).
    ///
    /// `None` where the row runs along no line of the support's net, or along one with no fewer
    /// pieces than it has itself ([`rail_line::beside`]), where it is not proved to pass the body
    /// check's own tests of an edge's curve ([`scx_check::passes_as_an_edge`]), and where the two are
    /// not proved within the fit's tolerance.
    ///
    /// perf: two points of the contact's curve and three of the row and the net a rail; the line's rows of the
    /// support's net, a shape check and a gap search only where the row passes those.
    fn support_line(
        &self,
        s: &Support,
        net: &Surface,
        (row, on_net): (&Curve, &Curve2),
        over: Extent1d,
        budget: &mut Budget,
    ) -> Result<Option<Curve>, GeomError> {
        let (support, contact) = (s.surface(), s.rail());
        let grid = match support {
            Surface::Nurbs(n) => n,
            Surface::Procedural(p) => match p.exact_shared_net() {
                Some(n) => n,
                None => return Ok(None),
            },
            _ => return Ok(None),
        };
        let Curve::Nurbs(fit) = row else {
            return Ok(None);
        };
        let ends = [over.min(), over.max()].map(|t| contact.point(t));
        let mut pay = |units: u64| {
            self.stop.check()?;
            budget.charge(units).map_err(GeomError::from)
        };
        let Some(own) = rail_line::beside(grid, fit, over, ends, self.tol, &mut pay)? else {
            return Ok(None);
        };
        let own = Arc::new(own);
        // under the round too it may, where the row's fit has it rounder
        match scx_check::passes_as_an_edge(&own, over, self.res, budget, self.stop) {
            Ok(true) => {}
            Ok(false) => return Ok(None),
            Err(scx_check::CheckError::Exhausted { limit }) => {
                return Err(GeomError::Exhausted(Exhausted { limit }));
            }
            Err(_) => return Err(GeomError::Stopped),
        }
        let own = Curve::Nurbs(own);
        // perf: searched on until decided, but for a gap within a thousandth of the tolerance of it
        // ([`Aim::near`]). A search that may end on a bracket as wide as the tolerance ([`within`]) was
        // left undecided by a sampled net, whose spans are few and lie up to most of the tolerance off
        // (row PF13965: 4.10e-6 against 5e-6)
        let aim = Aim::near(self.tol);
        match pcurve_edge_gap(net, on_net, &own, &over, aim, budget, self.stop) {
            Ok(b) if b.exceeds(self.tol) == Some(false) => Ok(Some(own)),
            Err(GapError::Undecided {
                why: Short::Exhausted(e),
                ..
            }) => Err(GeomError::Exhausted(e)),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => Err(GeomError::Stopped),
            Ok(_) | Err(_) => Ok(None),
        }
    }

    /// Whether [`Self::on_support`] gives a net rail `curve` its closed form on `s`, so that
    /// it needs no bound of the net's.
    fn closes_on(&self, s: &Support, face: FaceId, curve: &Curve, over: Extent1d) -> bool {
        self.swap(face).is_none() && pcurve_of(curve, s.surface(), over, self.res).is_ok()
    }

    /// The certified same-parameter gap of a closed form's use, with what evaluating its two curves
    /// rounds by: in closed form for a cylinder's sinusoid, whose bound is of its rounding, and searched for
    /// any other form ([`enclosed`]).
    // perf: a search only for a use of a curve that states a distance from its surfaces, none for a
    // cylinder's (row PF7179)
    fn use_gap(
        &self,
        surface: &Surface,
        pc: &Curve2,
        curve: &Curve,
        over: Extent1d,
        face: FaceId,
        budget: &mut Budget,
    ) -> Result<Length, GeomError> {
        let gap = match (surface, pc) {
            (Surface::Cylinder(wall), Curve2::AngleWave(wave)) => {
                scx_surface::wave_gap(wall, wave, curve)
                    .ok_or(GeomError::Tolerance)?
                    .mm()
            }
            _ => enclosed(surface, pc, curve, over, self.tol, budget, self.stop)
                .map_err(|e| self.off(face, self.tol, e))?,
        };
        let rounding = scx_surface::standing_rounding(curve, surface, over);
        Ok(Length::from_mm(round_up(gap + rounding)))
    }

    /// The same-parameter gap of a closed form `pc` to a sampled net's row `curve` on `surface`,
    /// by the two arms a traced rail's is read by ([`Self::on_support`]): an estimate under Sample
    /// and Defer ([`sampled_gap`] with the pin's gain, recorded with the net's sampled basis);
    /// measured under Prove, and where a station reads it past the reach ([`enclosed`]). The
    /// gap is recorded, not judged: one past the reach is stated as it is.
    // perf: one point pair per knot span half and even station of the rail; under Prove one
    // certified gap search (row PF6788)
    #[allow(clippy::too_many_arguments)]
    fn closed_gap(
        &self,
        surface: &Surface,
        pc: &Curve2,
        curve: &Curve,
        over: Extent1d,
        traced: Option<f64>,
        face: FaceId,
        budget: &mut Budget,
    ) -> Result<f64, GeomError> {
        let reach = traced.unwrap_or(0.0) + self.tol;
        if !matches!(self.proofs, Proofs::Prove)
            && let Some(gap) = sampled_gap(surface, pc, curve, over, reach)
        {
            return Ok(TOL_GAP_GAIN * gap);
        }
        enclosed(surface, pc, curve, over, reach, budget, self.stop)
            .map_err(|e| self.off(face, reach, e))
    }

    /// The feet at the net's exact station `t` (row PF5616) and their derivative read on
    /// each side `read` asks for, below and above ([`Blend::feet_sides`], the foot of an
    /// identified `contact` held on its knot line): at a support's
    /// knot line the rail's uv derivative differs across it, and each span of the rail's
    /// pcurve takes its own side's.
    fn station_node(
        &self,
        t: f64,
        read: [bool; 2],
        contact: Option<scx_surface::blend::Contact>,
    ) -> Result<FootNode, GeomError> {
        let supports = self.blend.supports();
        let rail_at = |j: usize| {
            supports
                .get(j)
                .map_or(Point2::ORIGIN, |s| s.rail().point(t))
        };
        let seed = [rail_at(0), rail_at(1)];
        let station = |cause| GeomError::Station {
            edge: self.lead(),
            cause,
        };
        // a held chamfer's sides are sampled: the run owes their bound ([`Owed::ChamferAlong`],
        // row PF6732), and no reading stands for one here
        if self.blend.held_along() {
            let (x, [below, above]) = self
                .blend
                .feet_sides(t, seed, read, contact)
                .map_err(station)?;
            return Ok(FootNode {
                t,
                x,
                below,
                above,
                station: None,
            });
        }
        let got = self
            .blend
            .feet_sides_bounded(t, seed, read, contact)
            .map_err(station)?;
        let [below, above] = got.sides;
        Ok(FootNode {
            t,
            x: got.x,
            below,
            above,
            station: Some(got),
        })
    }

    /// The feet at the spine parameter `t` and their derivatives from each side
    /// ([`NetFeet::rail`]).
    fn foot_node(&self, t: f64) -> Result<FootNode, GeomError> {
        let supports = self.blend.supports();
        let rail_at = |j: usize| {
            supports
                .get(j)
                .map_or(Point2::ORIGIN, |s| s.rail().point(t))
        };
        let seed = [rail_at(0), rail_at(1)];
        let station = |cause| GeomError::Station {
            edge: self.lead(),
            cause,
        };
        // perf: the feet and their first derivative only (no station proof, no knot probe)
        let (x, above) = self
            .blend
            .feet_jet(t, seed, Approach::Above)
            .map_err(station)?;
        let below = if self.blend.at_spine_knot(t) {
            self.blend
                .feet_jet(t, seed, Approach::Below)
                .map_err(station)?
                .1
        } else {
            above
        };
        Ok(FootNode {
            t,
            x,
            below,
            above,
            station: None,
        })
    }

    /// The rail `rail`, traced on a closed chamfer's support net (unrolled) whose certified
    /// distance from the face's exact offset is `swap`, as its pcurve on the face: its
    /// same-parameter gap to `curve` read on the face's own offset at the pin's stations, each
    /// taken home across the face's period ([`crate::unroll::Homing::place`]), within the traced bound
    /// plus `swap` plus the tolerance. The run is the pin's sampled one (`TraceAtSeam`), so the
    /// gap is owed, as on any sampled net. An uncertified net keeps the rail unbounded.
    fn on_offset(
        &self,
        rail: &Curve2,
        face: FaceId,
        curve: &Curve,
        over: Extent1d,
        traced: Option<f64>,
        swap: f64,
    ) -> Result<(Curve2, bool, Option<f64>), GeomError> {
        let Some(traced) = traced else {
            return Ok((rail.clone(), false, None));
        };
        // rounded up: the sum is widened by its own rounding
        let traced = (traced + swap) * (1.0 + f64::EPSILON);
        let reach = traced + self.tol;
        let off = GeomError::RailOff {
            edge: self.lead(),
            face,
            reach,
            // a station's reading is no certified bound
            at_least: None,
        };
        let surface = self
            .body
            .face(face)
            .map(|f| f.surface().clone())
            .ok_or(off)?;
        // an offset's, closed by its definition: no walk
        let homing = crate::unroll::Homing::read(&surface);
        let mut most = 0.0_f64;
        for i in 0..=GAP_STATIONS {
            let t = over.min() + over.length() * f64::from(i) / f64::from(GAP_STATIONS);
            let uv = homing.place(rail.point(t));
            let d = (surface.point(uv) - curve.point(t)).length();
            if !(d <= reach) {
                return Err(off);
            }
            most = most.max(d);
        }
        Ok((rail.clone(), false, Some(most.max(traced.max(self.tol)))))
    }

    /// The pcurve and its recorded bound from [`within`] or [`projected`], or the error.
    fn placed(
        &self,
        face: FaceId,
        reach: f64,
        got: Result<(Curve2, f64), Off>,
    ) -> Result<(Curve2, bool, Option<f64>), GeomError> {
        got.map(|(pc, gap)| (pc, false, Some(gap)))
            .map_err(|e| self.off(face, reach, e))
    }

    /// The refusal of a rail on `face` whose gap was not proved within `reach`.
    fn off(&self, face: FaceId, reach: f64, why: Off) -> GeomError {
        match why {
            Off::Gap(at_least) => GeomError::RailOff {
                edge: self.lead(),
                face,
                reach,
                at_least,
            },
            Off::Exhausted(e) => GeomError::Exhausted(e),
            Off::Stopped => GeomError::Stopped,
        }
    }

    /// An analytic rail's pcurve on its support `s` (row `EC2c`): the closed form of `curve`
    /// where it holds, else its projection onto the support with its certified gap
    /// ([`projected`]). The traced rail is no pcurve of `curve`: the two are parametrised
    /// apart between the trace's nodes, so the traced bound says nothing of `|S(p(t)) -
    /// C(t)|`. The claim is geometric (the rail lies on its support within the traced bound
    /// plus the tolerance), and the projection is the pcurve that makes it a same-parameter
    /// one.
    fn on_support_exact(
        &self,
        s: &Support,
        face: FaceId,
        curve: &Curve,
        over: Extent1d,
        budget: &mut Budget,
    ) -> Result<(Curve2, bool, Option<f64>), GeomError> {
        budget.charge(1)?;
        if let Ok((pc, standing)) = pcurve_standing(curve, s.surface(), over, self.res) {
            let gap = match standing {
                // a spline off a net is so at samples alone: insert reads its use between them,
                // under the caller's proofs, as it does every new spline edge with no gap recorded
                // (`owe_between`, `BoundSite::PcurveEdgeGap`; row PF6835)
                Standing::Exact => 0.0,
                // the form of a curve near this one, within the approximation tolerance
                // perf: one certified gap search, only where the samples show a gap past
                // rounding (row PF6788)
                Standing::Near => {
                    let reach = self.run.bound() + self.tol;
                    enclosed(s.surface(), &pc, curve, over, reach, budget, self.stop)
                        .map_err(|e| self.off(face, reach, e))?
                }
            };
            return Ok((pc, true, Some(gap)));
        }
        // a still ball's circle inside a NURBS round's domain (row PF896): the iso curve the
        // run's own pcurve is
        if self.run.closed().is_some_and(|c| c.pole.is_some())
            && let Some(pc) = pcurve_through(
                curve,
                s.surface(),
                s.rail().point(over.mid()),
                over,
                self.res,
            )
        {
            return Ok((pc, true, Some(self.run.bound())));
        }
        let reach = self.run.bound() + self.tol;
        // across a span break of the round's iso (row PF1021): the run's own pcurve, traced
        // from the ball's sections ([`crate::closed`]), with its gap certified as a
        // projection's; likewise on a net support that stands for a quadric (research 88
        // `quadric_face`), where the round is the quadric's exact one and the net has no
        // projection
        if (self.run.closed().is_some_and(|c| c.pole.is_some()) || s.analytic().is_some())
            && matches!(s.surface(), Surface::Nurbs(_) | Surface::Procedural(_))
            && let Ok((pc, gap)) = within(
                s.surface(),
                s.rail(),
                curve,
                over,
                &[self.tol, reach],
                budget,
                self.stop,
            )
        {
            return Ok((pc.clone(), false, Some(gap)));
        }
        let ask = Projected {
            res: self.res,
            tol: self.tol,
            reach,
        };
        let got = projected(curve, s.surface(), over, ask, budget, self.stop);
        self.placed(face, reach, got)
    }

    /// A rail's pcurve on `s`, closed-form mark and bound as `placed`, the bound with what the
    /// pcurve leaves the copies `s` is unrolled into by ([`crate::unroll::past_copies`], row
    /// `PF7289`): the pcurve is on `s`, whose polynomial past its last copy is no part of `face`.
    ///
    /// # Errors
    ///
    /// [`GeomError::AtSeam`] where that is not proved within the tolerance;
    /// [`GeomError::RailOff`] where a closed form's own gap has no bound to add it to
    /// ([`charged`]).
    fn on_copies(
        &self,
        s: &Support,
        face: FaceId,
        (pc, closed_form, bound): (Curve2, bool, Option<f64>),
        (curve, over): (&Curve, Extent1d),
        budget: &mut Budget,
    ) -> Result<(Curve2, bool, Option<f64>), GeomError> {
        let at_seam = GeomError::AtSeam {
            edge: self.lead(),
            face,
        };
        let own = self.body.face(face).ok_or(at_seam)?.surface();
        let past = crate::unroll::past_copies(own, s.surface(), &pc, over, budget, self.stop)?
            .filter(|&past| past <= self.tol)
            .ok_or(at_seam)?;
        let reach = self.run.bound() + self.tol;
        let bound = charged(
            s.surface(),
            (&pc, closed_form, bound),
            (curve, over),
            past,
            reach,
            budget,
            self.stop,
        )
        .map_err(|e| self.off(face, reach, e))?;
        Ok((pc, closed_form, bound))
    }

    /// The exact round's two rails over `overs`, on one turn of its `surface`.
    fn round_rails(
        &self,
        surface: &Surface,
        curves: &[Curve; 2],
        overs: [Extent1d; 2],
        budget: &mut Budget,
    ) -> Result<[FaceRail; 2], GeomError> {
        let mut rails = Vec::with_capacity(2);
        let sides = self
            .blend
            .supports()
            .iter()
            .zip(self.run.faces())
            .zip(overs);
        for (curve, ((s, face), over)) in curves.iter().zip(sides) {
            budget.charge(1)?;
            let on_blend = self.pcurve(curve, surface, over)?;
            let placed = self.on_support_exact(s, face, curve, over, budget)?;
            let (on_support, closed_form, bound) =
                self.on_copies(s, face, placed, (curve, over), budget)?;
            rails.push(FaceRail {
                face,
                curve: curve.clone(),
                over,
                on_blend,
                on_support,
                closed_form,
                bound,
                pole: false,
            });
        }
        let mut rails: [FaceRail; 2] = rails
            .try_into()
            .map_err(|_| GeomError::Empty { edge: self.lead() })?;
        same_turn(surface, &mut rails).map_err(|cause| GeomError::Pcurve {
            edge: self.lead(),
            cause,
        })?;
        Ok(rails)
    }

    /// Where an end on two end faces ends on one of them alone (row `PF820`; the pin's cliff
    /// overflow, `fillet_cliff_overflow.rs`). Rail `j` leaves onto `G`, the other onto `F`.
    /// `F`'s surface cuts the round from the other rail's end; where that cut reaches rail `j`
    /// at `C`, before the rail's own end, without crossing `G`'s surface on the way, the edge
    /// `F` and `G` share never meets the round between its rails. The round then ends on `F`
    /// and rail `j` at `C`; a cut by both would come back over the rail, a face whose sides
    /// cross. Rail `j` crosses `F`'s surface at `C` the way the other does at its
    /// end, or `C` is on another side of it (a cylinder's far one). The rail's crossings and
    /// the cut's are certified ([`scx_surface::intersect_curve`]). `None` where neither rail,
    /// or both, end so, or a crossing is not settled.
    ///
    /// `shared`: the rail whose end the shared edge meets the round at ([`Met::AtRail`]). The
    /// cut from that end starts on `G`, so it is never clear of `G`, and it is not made: a
    /// cut to a crossing beside a tangency can be a general trace that refuses only after
    /// costing many times the whole blend (the fillets corpus' round between cone and plane
    /// chamfers, 65 times).
    #[allow(clippy::too_many_arguments)]
    fn short(
        &self,
        surface: &Surface,
        re: &Extent2d,
        rails: &[FaceRail; 2],
        end: usize,
        chain: &Chain,
        shared: Option<usize>,
        budget: &mut Budget,
    ) -> Result<Option<ShortRail>, GeomError> {
        let reach = self.rib_reach();
        let mut found = None;
        for (j, rail) in rails.iter().enumerate() {
            if shared == Some(1 - j) {
                continue;
            }
            let (Some(&g), Some(&f), Some(other)) = (
                chain.faces().get(j),
                chain.faces().get(1 - j),
                rails.get(1 - j),
            ) else {
                return Ok(None);
            };
            let (l, q) = (rail.end_point(end), other.end_point(end));
            let Some(hits) = self.meets(rail.curve(), rail.over(), f, budget)? else {
                continue;
            };
            // the crossing nearest the rail's end, off it
            let mut best: Option<(f64, Point3)> = None;
            for h in hits {
                let CurveSurfaceHit::Point { t, point, .. } = h else {
                    continue;
                };
                let later = best.is_none_or(|(b, _)| if end == 0 { t < b } else { t > b });
                if later && (point - l).length() > reach {
                    best = Some((t, point));
                }
            }
            let Some((t, c)) = best else { continue };
            let o = other.over();
            let tq = if end == 0 { o.min() } else { o.max() };
            let (Some(a), Some(b)) = (
                self.across(rail.curve(), t, f, budget)?,
                self.across(other.curve(), tq, f, budget)?,
            ) else {
                continue;
            };
            if a * b <= 0.0 || a.abs().min(b.abs()) < STEEP {
                continue;
            }
            let p = if j == 0 { [c, q] } else { [q, c] };
            let rib = match self.cut_between(
                surface,
                re,
                f,
                p,
                OnFace::Extended,
                None,
                self.march(),
                budget,
            ) {
                Ok(rib) => rib,
                Err(e @ (GeomError::Exhausted(_) | GeomError::Stopped)) => return Err(e),
                Err(_) => continue,
            };
            let clear = self
                .meets(rib.curve(), rib.over(), g, budget)?
                .is_some_and(|hits| hits.is_empty());
            if !clear {
                continue;
            }
            if found.is_some() {
                return Ok(None);
            }
            found = Some(ShortRail {
                rail: j,
                t,
                face: f,
                rib,
            });
        }
        Ok(found)
    }

    /// Where the edge two end faces share meets the round, read before [`Ctx::short`] (which
    /// costs more): strictly between its rails (the two cuts then meet there, and no rail is
    /// short), at a rail's end, or neither ([`Met::Off`] too where that is not settled).
    fn met(
        &self,
        surface: &Surface,
        re: &Extent2d,
        rails: &[FaceRail; 2],
        end: usize,
        chain: &Chain,
        budget: &mut Budget,
    ) -> Result<Met, GeomError> {
        let [r0, r1] = rails;
        let q = [r0.end_point(end), r1.end_point(end)];
        let mid = q[0] + (q[1] - q[0]) * 0.5;
        let [x] = chain.edges() else {
            return Ok(Met::Off);
        };
        let met = self
            .crossed(*x, q)
            .and_then(|x| x.nearest(self, surface, re, (mid, Some(rails)), budget));
        let p = match met {
            Ok(Some((_, p))) => p,
            Err(e @ (GeomError::Exhausted(_) | GeomError::Stopped)) => return Err(e),
            Ok(None) | Err(_) => return Ok(Met::Off),
        };
        if self.between(p, rails, budget)? {
            return Ok(Met::Between);
        }
        let reach = self.rib_reach();
        Ok(q.iter()
            .position(|e| (p - *e).length() <= reach)
            .map_or(Met::Off, Met::AtRail))
    }

    /// Whether `p`, on the round or its continuation, lies strictly between the rails. `false`
    /// where that is not settled.
    fn between(
        &self,
        p: Point3,
        rails: &[FaceRail; 2],
        budget: &mut Budget,
    ) -> Result<bool, GeomError> {
        let [r0, r1] = rails;
        // a failed inversion is the step's refusal, not no foot (row `PF1555`)
        let mut foot = |r: &FaceRail| -> Result<Option<Point3>, GeomError> {
            let i = crate::foot::on_curve(r.curve().invert_within(p, None, budget, self.stop))?;
            Ok(Some(i.foot().point))
        };
        let (Some(a), Some(b)) = (foot(r0)?, foot(r1)?) else {
            return Ok(false);
        };
        // the round spans less than half a turn: a point on it past a rail lies behind that
        // rail along the chord
        let w = (b - a).length();
        let reach = self.rib_reach();
        Ok((p - a).dot(b - a) > reach * w && (p - b).dot(a - b) > reach * w)
    }

    /// The sine of `curve` at `t` to the surface of `f`, signed by the surface's normal; `None`
    /// where either has no direction.
    fn across(
        &self,
        curve: &Curve,
        t: f64,
        f: FaceId,
        budget: &mut Budget,
    ) -> Result<Option<f64>, GeomError> {
        let Some(face) = self.body.face(f) else {
            return Ok(None);
        };
        let fs = face.surface();
        // an undecided foot is none, any other failure the step's refusal (row `PF1555`)
        let Some(i) =
            crate::foot::on_surface(fs.invert(curve.point(t), None, None, budget, self.stop))?
        else {
            return Ok(None);
        };
        let at = i.into_foot().at;
        Ok(fs
            .normal(at, ABOVE)
            .zip(curve.tangent_dir(t, Approach::Above))
            .map(|(n, d)| Vec3::from(n).dot(d.into())))
    }

    /// Where `curve` over `over` meets the surface of `f`, past the face too; `None` where the
    /// crossing is not settled.
    fn meets(
        &self,
        curve: &Curve,
        over: Extent1d,
        f: FaceId,
        budget: &mut Budget,
    ) -> Result<Option<Vec<CurveSurfaceHit>>, GeomError> {
        let Some(face) = self.body.face(f) else {
            return Ok(None);
        };
        let fs = face.surface();
        let on = if let Surface::Nurbs(n) = fs {
            n.domain()
        } else {
            let mut feet = Vec::with_capacity(3);
            for t in [over.min(), over.mid(), over.max()] {
                // an undecided foot is none, any other failure the step's refusal (row
                // `PF1555`)
                let inverted = fs.invert(curve.point(t), None, None, budget, self.stop);
                let Some(i) = crate::foot::on_surface(inverted)? else {
                    return Ok(None);
                };
                feet.push(i.into_foot().at);
            }
            let Some(b) = face
                .uv_box()
                .zip(Extent2d::hull(feet))
                .map(|(a, b)| a.union(b))
                .and_then(|b| padded(&b))
            else {
                return Ok(None);
            };
            b
        };
        match scx_surface::intersect_curve(curve, &over, fs, &on, self.res, budget, self.stop) {
            Ok(hits) => Ok(Some(hits)),
            Err(SurfaceError::Exhausted(x)) => Err(GeomError::Exhausted(x)),
            Err(SurfaceError::Stopped) => Err(GeomError::Stopped),
            Err(_) => Ok(None),
        }
    }

    /// `ends` with each [`EndAt::Cut`] whose cut crosses a seam of its end face made the
    /// cuts either side of that seam ([`EndAt::Cuts`] of the face twice, the seam between;
    /// row `PF2610`, the pin's `on_across_closed_seam`): the end face's seam ends at a seam's
    /// vertex on a side edge's walk ([`crate::chain::side_chain`]) from the vertex, and that
    /// side edge's rail ends past the seam's vertex, on a piece of the walk beyond it, not on
    /// the side edge (a torus groove whose seam is a parallel ending on the wall beside a rim's
    /// end). The round's cut then runs from that rail's end across the seam to the other's;
    /// the side edge goes, as an end faces' shared edge's piece inside the round does (row
    /// `PF1003`), and the seam re-ends where the cut crosses it. Decided before any cut is
    /// traced: a seam's vertex the rail end does not lie past leaves the end a plain cut.
    /// Where both rails end past a foot of the seam, each on its own part of it, the seam's
    /// line tells whether the end is in three or whole ([`Ctx::over_feet`], row `PF9223`);
    /// `on` gives the round, over its rails' box, to read it against.
    ///
    /// # Errors
    ///
    /// [`GeomError::Exhausted`] and [`GeomError::Stopped`] from the feet;
    /// [`GeomError::Crossing`] where the line's crossings are not settled.
    fn across_end_seams(
        &self,
        ends: [EndAt; 2],
        rails: &[FaceRail; 2],
        on: &dyn Fn() -> Option<(Surface, Extent2d)>,
        budget: &mut Budget,
    ) -> Result<[EndAt; 2], GeomError> {
        let [a, b] = ends;
        Ok([
            self.across_end_seam(a, rails, 0, on, budget)?,
            self.across_end_seam(b, rails, 1, on, budget)?,
        ])
    }

    /// The end on `f` at `v` whose two rails end past `feet`, the feet of two parts of `f`'s
    /// seam: whole, or in three.
    // perf: PF9223: one curve and surface intersection, only where both rails end past a foot
    fn over_feet(
        &self,
        (v, f): (VertexId, FaceId),
        feet: [(EdgeId, VertexId); 2],
        on: &dyn Fn() -> Option<(Surface, Extent2d)>,
        budget: &mut Budget,
    ) -> Result<EndAt, GeomError> {
        let refused = GeomError::Crossing {
            edge: self.lead(),
            other: feet[0].0,
        };
        let (curve, _, gap) = self.seam_gap(feet).ok_or(refused)?;
        let (surface, re) = on().ok_or(refused)?;
        let hits =
            scx_surface::intersect_curve(&curve, &gap, &surface, &re, self.res, budget, self.stop)
                .map_err(|cause| match cause {
                    SurfaceError::Exhausted(x) => GeomError::Exhausted(x),
                    SurfaceError::Stopped => GeomError::Stopped,
                    _ => refused,
                })?;
        // both feet lie in the fill, so the line leaves it as often as it comes back; a touch
        // is no crossing and would leave the seam on the end's cut
        let crosses = hits.iter().all(|h| {
            matches!(
                h,
                CurveSurfaceHit::Point {
                    contact: Contact::Crossing,
                    ..
                }
            )
        });
        match hits.len() {
            0 => Ok(EndAt::Cuts(v, Chain::over_feet(f, feet, false))),
            2 if crosses => Ok(EndAt::Cuts(v, Chain::over_feet(f, feet, true))),
            _ => Err(refused),
        }
    }

    /// The curve of the first of two parts of one seam, its interval there, and the gap between
    /// their feet on it.
    fn seam_gap(&self, [a, b]: [(EdgeId, VertexId); 2]) -> Option<(Curve, Extent1d, Extent1d)> {
        let geom = |e: EdgeId| self.body.edge(e).map(scx_brep::Edge::geometry);
        let (ga, gb) = (geom(a.0)?, geom(b.0)?);
        let t = crate::seam_through::through((ga, a.1), (gb, b.1))?;
        match &ga.shape {
            scx_brep::EdgeShape::Curve { curve, interval } => {
                Some((curve.clone(), *interval, t.gap))
            }
            scx_brep::EdgeShape::Collapsed => None,
        }
    }

    /// [`Ctx::across_end_seams`] of one end.
    fn across_end_seam(
        &self,
        at: EndAt,
        rails: &[FaceRail; 2],
        end: usize,
        on: &dyn Fn() -> Option<(Surface, Extent2d)>,
        budget: &mut Budget,
    ) -> Result<EndAt, GeomError> {
        let EndAt::Cut(v, f) = at else {
            return Ok(at);
        };
        let Some(vx) = self.body.vertex(v) else {
            return Ok(at);
        };
        let reach = self.run.one_point(self.tol);
        let seam_of_f = |x: EdgeId| {
            self.body
                .edge(x)
                .is_some_and(|e| e.fins().len() == 2 && e.fins().all(|fin| fin.face == f))
        };
        // per rail, the seam it ends past the foot of
        let mut feet: [Option<(EdgeId, VertexId)>; 2] = [None; 2];
        for x in vx.edges() {
            if self.covers(x.id()) || !x.fins().any(|fin| fin.face == f) {
                continue;
            }
            // the rail on the side edge's other face
            let Some((rail, foot)) = rails
                .iter()
                .zip(&mut feet)
                .find(|(r, _)| r.face() != f && x.fins().any(|fin| fin.face == r.face()))
            else {
                continue;
            };
            let steps = match crate::chain::side_chain(self.body, x.id(), v) {
                Ok(steps) => steps,
                Err(crate::TraceError::Exhausted(e)) => return Err(GeomError::Exhausted(e)),
                Err(crate::TraceError::Stopped) => return Err(GeomError::Stopped),
                // a walk that does not read: the end stays a plain cut, as before the walk
                Err(_) => continue,
            };
            let Some(k) = steps.iter().position(|s| s.seam.is_some_and(seam_of_f)) else {
                continue;
            };
            let q = rail.end_point(end);
            if self.foot_within(x.id(), q, reach, budget)? {
                continue;
            }
            // the rail ends on another side edge at the vertex on the same face: a tangent
            // cliff's rim in two pieces (#33487), the rail beside the other piece, which it
            // crosses short of the seam
            let mut sibling = false;
            for y in vx.edges() {
                if y.id() != x.id()
                    && !self.covers(y.id())
                    && !seam_of_f(y.id())
                    && y.fins().any(|fin| fin.face == f)
                    && y.fins().any(|fin| fin.face == rail.face())
                    && self.foot_within(y.id(), q, reach, budget)?
                {
                    sibling = true;
                    break;
                }
            }
            if sibling {
                continue;
            }
            let mut past = false;
            for s in steps.iter().skip(k) {
                if self.foot_within(s.next, q, reach, budget)? {
                    past = true;
                    break;
                }
            }
            if let (true, Some(s)) = (past, steps.get(k)) {
                *foot = foot.or(s.seam.map(|seam| (seam, s.at)));
            }
        }
        match feet {
            [Some(a), Some(b)] if a.0 != b.0 => self.over_feet((v, f), [a, b], on, budget),
            [Some((seam, _)), _] | [_, Some((seam, _))] => {
                Ok(EndAt::Cuts(v, Chain::two([f, f], seam)))
            }
            _ => Ok(at),
        }
    }

    /// Whether `q` lies within `reach` of edge `x`'s piece: a foot past the piece's end is
    /// the nearer end's ([`Curve::foot_within`], the rule of `insert`'s `piece_distance`,
    /// row `PF3169`), so a point at an end is on the edge whichever way its foot rounds.
    fn foot_within(
        &self,
        x: EdgeId,
        q: Point3,
        reach: f64,
        budget: &mut Budget,
    ) -> Result<bool, GeomError> {
        let Some(scx_brep::EdgeShape::Curve { curve, interval }) =
            self.body.edge(x).map(scx_brep::Edge::shape)
        else {
            return Ok(false);
        };
        within_reach(curve, interval, q, reach, budget, self.stop)
    }

    fn on_round(
        &self,
        round: ExactRound,
        curves: &[Curve; 2],
        overs: [Extent1d; 2],
        ends: [EndAt; 2],
        caps: [Option<CrestAt>; 2],
        budget: &mut Budget,
    ) -> Result<BlendFace, GeomError> {
        let surface = round.surface();
        let mut rails = self.round_rails(&surface, curves, overs, budget)?;
        let on = || Some((surface.clone(), round_box(&surface, &rails)?));
        let ends = self.across_end_seams(ends, &rails, &on, budget)?;
        // an end whose one face's surface cuts a rail before the other face is reached (row
        // PF820): the rail ends there
        let mut shorts = [None, None];
        for (end, (at, slot)) in ends.iter().zip(&mut shorts).enumerate() {
            if let EndAt::Cuts(_, chain) = at
                && chain.faces.len() == 2
                && let Some(re) = round_box(&surface, &rails)
            {
                let shared = match self.met(&surface, &re, &rails, end, chain, budget)? {
                    Met::Between => continue,
                    Met::AtRail(k) => Some(k),
                    Met::Off => None,
                };
                *slot = self.short(&surface, &re, &rails, end, chain, shared, budget)?;
            }
        }
        if shorts.iter().any(Option::is_some) {
            let mut overs = overs;
            for (end, s) in shorts.iter().enumerate() {
                if let Some(s) = s
                    && let Some(o) = overs.get_mut(s.rail)
                {
                    let (a, b) = if end == 0 {
                        (s.t, o.max())
                    } else {
                        (o.min(), s.t)
                    };
                    *o = Extent1d::new(a, b)
                        .filter(|x| x.length() > 0.0)
                        .ok_or_else(|| GeomError::Empty { edge: self.lead() })?;
                }
            }
            rails = self.round_rails(&surface, curves, overs, budget)?;
        }
        let mut out = Vec::with_capacity(2);
        let mut crests = caps.into_iter();
        for (end, (at, short)) in ends.into_iter().zip(shorts).enumerate() {
            let pre = crests.next().flatten();
            let (at, under) = at.whole_cut();
            let made = match at {
                EndAt::Cuts(vertex, _) if let Some(s) = short => FaceEnd::Cut {
                    vertex,
                    face: s.face,
                    rib: s.rib,
                },
                EndAt::Join(vertex, t) => FaceEnd::Join {
                    vertex,
                    rib: self.round_section(&surface, t, into_kept(t, &rails), budget)?,
                },
                EndAt::JoinCut(vertex, _) if let Some(conic) = self.run.cones_meet(end) => {
                    FaceEnd::Join {
                        vertex,
                        rib: self.cones_rib(
                            &surface,
                            &rails,
                            end,
                            (rails[0].face, conic),
                            budget,
                        )?,
                    }
                }
                EndAt::JoinCut(vertex, frame) => FaceEnd::Join {
                    vertex,
                    rib: self.square_cut(
                        &surface,
                        round_box(&surface, &rails),
                        &rails,
                        end,
                        (rails[0].face, frame),
                        budget,
                    )?,
                },
                EndAt::Seam(vertex, t) => FaceEnd::Seam {
                    vertex,
                    rib: self.round_section(&surface, t, into_kept(t, &rails), budget)?,
                },
                EndAt::Cut(vertex, f) => {
                    let rib = self.round_cut(
                        &surface,
                        round_box(&surface, &rails).as_ref(),
                        &rails,
                        end,
                        Some(vertex),
                        f,
                        budget,
                    )?;
                    FaceEnd::Cut {
                        vertex,
                        face: f,
                        rib: self.rails_meet_rib(&mut rails, end, rib, budget)?,
                    }
                }
                EndAt::Cuts(vertex, chain) => {
                    let (cuts, chain) = self.round_cuts(
                        &surface,
                        round_box(&surface, &rails).as_ref(),
                        &rails,
                        end,
                        &chain,
                        budget,
                    )?;
                    FaceEnd::Cuts {
                        vertex,
                        edges: chain.edges().into(),
                        faces: chain.faces().into(),
                        cuts: cuts.into_boxed_slice(),
                        spoke: None,
                    }
                }
                EndAt::Spoke(vertex, f, at) => {
                    self.round_spoke(&surface, &rails, end, vertex, f, at, budget)?
                }
                EndAt::Crest(vertex, f, k) => {
                    let pre = pre.ok_or_else(|| GeomError::RunOut {
                        edge: self.lead(),
                        face: f,
                        end: Some(vertex),
                    })?;
                    let section = self.rib_between(&surface, [pre.d, pre.tp], pre.c, pre.r)?;
                    self.round_crest(&surface, &rails, end, (vertex, f, k), pre, section, budget)?
                }
                // the lens past the end is a net's (row PF997): an exact round's run before
                // it is not built
                EndAt::Lens(_, f, link) => {
                    return Err(GeomError::PastEnd {
                        edge: link.0.lead(),
                        face: f,
                    });
                }
                // a run is split at a valley only on a net (row PF5338, `build_face`)
                EndAt::Valley(t, ..) => return Err(valley_refused(self.lead(), t, t)),
                EndAt::Corner(vertex) => FaceEnd::Corner { vertex },
                EndAt::Capped(vertex, t, wall) => FaceEnd::Capped {
                    vertex,
                    rib: self.round_section(&surface, t, into_kept(t, &rails), budget)?,
                    wall,
                },
                EndAt::Open(vertex, t) => FaceEnd::Open {
                    vertex,
                    rib: self.round_section(&surface, t, into_kept(t, &rails), budget)?,
                },
                EndAt::OpenCut(vertex, frame) => FaceEnd::Open {
                    vertex,
                    rib: self.square_cut(
                        &surface,
                        round_box(&surface, &rails),
                        &rails,
                        end,
                        (rails[0].face, frame),
                        budget,
                    )?,
                },
                EndAt::OpenHermite(vertex, toward) => FaceEnd::Open {
                    vertex,
                    rib: self.open_hermite(&surface, &rails, (end, vertex), toward, budget)?,
                },
                EndAt::OnPlane(vertex, f) => FaceEnd::Capped {
                    vertex,
                    rib: self.plane_cut(
                        &surface,
                        round_box(&surface, &rails),
                        &rails,
                        end,
                        f,
                        budget,
                    )?,
                    wall: Some(f),
                },
                EndAt::Square(vertex, f, frame) => FaceEnd::Capped {
                    vertex,
                    rib: self.square_cut(
                        &surface,
                        round_box(&surface, &rails),
                        &rails,
                        end,
                        (f, frame),
                        budget,
                    )?,
                    wall: None,
                },
                EndAt::Swept(vertex, f, on) => FaceEnd::Capped {
                    vertex,
                    rib: self.swept_cut(
                        &surface,
                        round_box(&surface, &rails),
                        &rails,
                        end,
                        (f, &on),
                        budget,
                    )?,
                    wall: None,
                },
            };
            out.push(over_seam(made, under));
        }
        let ends: [FaceEnd; 2] = out
            .try_into()
            .map_err(|_| GeomError::Empty { edge: self.lead() })?;
        Ok(BlendFace {
            edges: self.run.pieces().clone(),
            surface,
            exact: Some(round),
            ball: crate::turn::circle_of(self.blend),
            proof: None,
            sampled: None,
            rails,
            ends,
            turned: [None, None],
            ends_owed: EndSlots::default(),
            meet: [[None; 2]; 2],
            against: false,
            surface_group: [None; 2],
            moved: 0.0,
            joints: Vec::new(),
            pieces: Vec::new(),
            later: Vec::new(),
        })
    }

    /// A round whose rail `pole.rail` stands at one point (row `BL31b`): a sphere about the
    /// ball's fixed centre with its pole there, or the cone of a chamfer to its apex. The
    /// other rail is the spine's rigid copy; the pole's rail is that point as a constant
    /// curve, its pcurve on the round the pole's point (the loop's segment along the pole
    /// line is written where the face is made, [`crate::insert`]). Each joined end's section
    /// runs from the other rail's point to the pole: an arc about the centre, or the chord.
    fn on_pole(
        &self,
        round: ExactRound,
        pole: Pole,
        overs: [Extent1d; 2],
        ends: [EndAt; 2],
        budget: &mut Budget,
    ) -> Result<BlendFace, GeomError> {
        let e = self.lead();
        let orient = GeomError::Orient { edge: e };
        let surface = round.surface();
        let (centre, radius, at_pole) = match &round {
            ExactRound::Sphere(k) => (k.frame().origin(), k.radius().mm(), k.poles()[1]),
            ExactRound::Cone(k) => (pole.point, 0.0, k.pole()),
            _ => return Err(orient),
        };
        if !((at_pole.point - pole.point).length() <= self.tol) {
            return Err(orient);
        }
        let mut rails = Vec::with_capacity(2);
        let sides = self
            .blend
            .supports()
            .iter()
            .zip(self.run.faces())
            .zip(overs);
        for (j, ((s, face), over)) in sides.enumerate() {
            budget.charge(1)?;
            if j == pole.rail {
                let (Some(curve), Some(on_support), Some(on_blend)) = (
                    constant3(pole.point),
                    constant2(pole.uv),
                    constant2(Point2::new(0.0, at_pole.v)),
                ) else {
                    return Err(orient);
                };
                rails.push(FaceRail {
                    face,
                    curve,
                    over,
                    on_blend,
                    on_support,
                    closed_form: true,
                    bound: Some(0.0),
                    pole: true,
                });
                continue;
            }
            let curve = analytic_rail(self.run, s, over, self.tol).ok_or(orient)?;
            let on_blend = self.pcurve(&curve, &surface, over)?;
            let placed = self.on_support_exact(s, face, &curve, over, budget)?;
            let (on_support, closed_form, bound) =
                self.on_copies(s, face, placed, (&curve, over), budget)?;
            rails.push(FaceRail {
                face,
                curve,
                over,
                on_blend,
                on_support,
                closed_form,
                bound,
                pole: false,
            });
        }
        let rails: [FaceRail; 2] = rails.try_into().map_err(|_| orient)?;
        let section = |t: f64| {
            let p = rails.each_ref().map(|r| r.curve().point(t));
            self.rib_between(&surface, p, centre, radius)
        };
        let mut out = Vec::with_capacity(2);
        for at in ends {
            budget.charge(1)?;
            out.push(match at {
                EndAt::Join(vertex, t) => FaceEnd::Join {
                    vertex,
                    rib: section(t)?,
                },
                EndAt::Seam(vertex, t) => FaceEnd::Seam {
                    vertex,
                    rib: section(t)?,
                },
                EndAt::Corner(vertex) => FaceEnd::Corner { vertex },
                EndAt::Cut(vertex, _)
                | EndAt::Cuts(vertex, ..)
                | EndAt::Capped(vertex, ..)
                | EndAt::Open(vertex, _)
                | EndAt::OpenCut(vertex, _)
                | EndAt::OpenHermite(vertex, _)
                | EndAt::OnPlane(vertex, _)
                | EndAt::Square(vertex, ..)
                | EndAt::Swept(vertex, ..)
                | EndAt::Spoke(vertex, ..)
                | EndAt::Crest(vertex, ..)
                | EndAt::JoinCut(vertex, _)
                | EndAt::Lens(vertex, ..) => {
                    return Err(GeomError::PoleEnd { edge: e, vertex });
                }
                EndAt::Valley(t, ..) => return Err(valley_refused(e, t, t)),
            });
        }
        let ends: [FaceEnd; 2] = out.try_into().map_err(|_| orient)?;
        Ok(BlendFace {
            edges: self.run.pieces().clone(),
            surface,
            exact: Some(round),
            ball: crate::turn::circle_of(self.blend),
            proof: None,
            sampled: None,
            rails,
            ends,
            turned: [None, None],
            ends_owed: EndSlots::default(),
            meet: [[None; 2]; 2],
            against: false,
            surface_group: [None; 2],
            moved: 0.0,
            joints: Vec::new(),
            pieces: Vec::new(),
            later: Vec::new(),
        })
    }

    /// The section of a round at `t`: the ball's arc (or the chord) between the feet, a
    /// varying ball's touch circle read from `side`, the side the round lies on ([`into_kept`]).
    fn round_section(
        &self,
        surface: &Surface,
        t: f64,
        side: Approach,
        budget: &mut Budget,
    ) -> Result<Rib, GeomError> {
        budget.charge(1)?;
        let e = self.lead();
        let [s0, s1] = self.blend.supports();
        // a still ball's lune (pin #26424, [`crate::closed::still::lune`]): every section is
        // the one ball's arc between its two rails, no station of the spine's solved (its
        // system is singular where both faces' offsets collapse)
        if let Some(closed) = self.run.closed()
            && let (Some(c), None) = (closed.still, closed.pole)
        {
            let feet = [s0, s1].map(|s| s.surface().point(s.rail().point(t)));
            let r = 0.5 * ((feet[0] - c).length() + (feet[1] - c).length());
            return self.rib_between(surface, feet, c, r);
        }
        let st = self
            .blend
            .station_from(t, [s0.rail().point(t), s1.rail().point(t)])
            .map_err(|cause| GeomError::Station { edge: e, cause })?;
        let [f0, f1] = st.feet();
        // a rolling ball of varying radius's section is its touch circle (row PF1092)
        let (c, r) = self
            .blend
            .section_circle(&st, side)
            .map_err(|cause| GeomError::Station { edge: e, cause })?;
        self.rib_between(surface, [f0, f1], c, r)
    }

    /// The section from `f0` to `f1`: the ball's arc about `c` of radius `r`, or the chord.
    fn rib_between(
        &self,
        surface: &Surface,
        [f0, f1]: [Point3; 2],
        c: Point3,
        r: f64,
    ) -> Result<Rib, GeomError> {
        let (curve, over) = arc_between(self.blend, self.lead(), [f0, f1], c, r)?;
        let on_blend = self.pcurve(&curve, surface, over)?;
        Ok(Rib {
            grown: None,
            curve,
            over,
            on_blend,
            on_face: None,
            sampled: None,
            stands: None,
            standoff: None,
            corner: None,
        })
    }

    /// The round `surface` over `re` cut by end face `f` at `end`: the piece through both
    /// rails' ends, between them. `vertex`, the round's end vertex, where `f`'s edges there
    /// are re-ended at the rails' ends ([`Self::reaches_past`]); a spoke end crosses one.
    #[allow(clippy::too_many_arguments)]
    fn round_cut(
        &self,
        surface: &Surface,
        re: Option<&Extent2d>,
        rails: &[FaceRail; 2],
        end: usize,
        vertex: Option<VertexId>,
        f: FaceId,
        budget: &mut Budget,
    ) -> Result<Rib, GeomError> {
        budget.charge(1)?;
        let general = GeomError::RibNeedsGeneral {
            edge: self.lead(),
            face: f,
        };
        let re = re.ok_or(general)?;
        let [r0, r1] = rails;
        let p = [r0.end_point(end), r1.end_point(end)];
        // a rail that ends past the end face, on its surface (a run-out's crossing past the
        // vertex, row TB16): the face is extended to cover the round, as the pin's Nx1 end
        // extends its end face (`fillet_corner/topology/nx1_end.rs`), and the rib is the
        // round's march with that surface first; the cut over the face's own box, which
        // stops at its edge, only where the march finds none
        if self.crossed.get(end).copied().unwrap_or(false) {
            if let Some(rib) = self.marched_rib(
                surface,
                re,
                f,
                p,
                OnFace::Extended,
                self.march(),
                None,
                None,
                vertex,
                None,
                budget,
            )? {
                return Ok(self.past_domain(f, rib));
            }
            return self.cut_between(
                surface,
                re,
                f,
                p,
                OnFace::Extended,
                vertex,
                self.march(),
                budget,
            );
        }
        // an End of mixed convexity: its end face is extended over the round
        // ([`Ready::mixed`]); the cut as at any end, its march on the extended surface
        let on = if self.mixed.get(end).copied().unwrap_or(false) {
            OnFace::Extended
        } else {
            OnFace::Within
        };
        self.cut_between(surface, re, f, p, on, vertex, self.march(), budget)
    }

    /// `rib`, marched on end face `f`'s surface read past its bounded domain (a crossed rail
    /// end's march, [`Self::round_cut`]), with the box the face is continued over
    /// ([`Rib::grown`]): its pcurve's control points and the face's box, padded, as the pin
    /// marches the rib on its end face's extended surface and the face takes that surface
    /// (`fillet_corner/topology/nx1_end.rs`). A blend face past its section's feet is
    /// continued across them ([`scx_surface::extend`], row PF4972): a chamfer ending on an
    /// earlier chamfer beside a cone wall. A revolution's wall, round whose turn
    /// nothing ends, is continued along its generator (row PF7310: a spline cap edge's round at the
    /// twisted star's hole). The rib as it is where its pcurve lies in the domain, or the face's
    /// surface is analytic.
    fn past_domain(&self, f: FaceId, rib: Rib) -> Rib {
        let Some(face) = self.body.face(f) else {
            return rib;
        };
        let fs = face.surface();
        let (Some(Curve2::Nurbs(c)), true) = (
            rib.on_face.as_ref(),
            matches!(fs, Surface::Nurbs(_) | Surface::Procedural(_)),
        ) else {
            return rib;
        };
        if rib.grown.is_some() {
            return rib;
        }
        let d = fs.domain();
        let uv: Vec<Point2> = c.points().iter().map(|q| Point2::new(q[0], q[1])).collect();
        let Some(over) = Extent2d::hull(uv) else {
            return rib;
        };
        let inside = |o: Extent1d, d: Extent1d| d.min() <= o.min() && o.max() <= d.max();
        let (ou, ov) = (over.x_interval(), over.y_interval());
        // a direction round a turn has no end to run past: held to the pcurve's own run
        let held = |d: ParamDomain, o: Extent1d| match d {
            ParamDomain::Bounded(b) => b,
            _ => o,
        };
        let (du, dv) = (held(d.u, ou), held(d.v, ov));
        if inside(ou, du) && inside(ov, dv) {
            return rib;
        }
        let Some(pad) = face.uv_box().and_then(|raw| padded(&over.union(raw))) else {
            return rib;
        };
        // padded only past an end the pcurve leaves the domain by: elsewhere the face keeps
        // its own run (a blend's spine is not edited for a cut across its section, nor its
        // other foot continued)
        let keep = |o: Extent1d, d: Extent1d, p: Extent1d| {
            let lo = if o.min() < d.min() { p.min() } else { d.min() };
            let hi = if o.max() > d.max() { p.max() } else { d.max() };
            Extent1d::new(lo, hi).unwrap_or(d)
        };
        // the rib was made on the face's own surface, read past its domain
        let grown = Some(Grown {
            over: Extent2d::from_intervals(
                keep(ou, du, pad.x_interval()),
                keep(ov, dv, pad.y_interval()),
            ),
            on_own: true,
            run_on: false,
            straight: false,
        });
        Rib { grown, ..rib }
    }

    /// The round `surface` over `re` cut by the plane of end face `f` between both rails' ends
    /// at `end` (row `PF922`): the rib of a cap on that plane, which the face itself need not
    /// reach.
    fn plane_cut(
        &self,
        surface: &Surface,
        re: Option<Extent2d>,
        rails: &[FaceRail; 2],
        end: usize,
        f: FaceId,
        budget: &mut Budget,
    ) -> Result<Rib, GeomError> {
        budget.charge(1)?;
        let re = re.ok_or_else(|| GeomError::RibNeedsGeneral {
            edge: self.lead(),
            face: f,
        })?;
        let [r0, r1] = rails;
        let p = [r0.end_point(end), r1.end_point(end)];
        let on = OnFace::Extended;
        self.cut_between(surface, &re, f, p, on, None, self.march(), budget)
    }

    /// The round `surface` over `re` cut by the plane `frame` square to the edge at a smooth
    /// vertex's cap, between both rails' ends at `end`, where they cross it apart (row
    /// `PF973`), as [`Self::plane_cut`] cuts by an end face's plane: over the plane's uv about
    /// both rail ends, within the rib's reach. `f`, the cap's first support, is named in a
    /// refusal.
    fn square_cut(
        &self,
        surface: &Surface,
        re: Option<Extent2d>,
        rails: &[FaceRail; 2],
        end: usize,
        (f, frame): (FaceId, Frame),
        budget: &mut Budget,
    ) -> Result<Rib, GeomError> {
        let [r0, r1] = rails;
        let p = [r0.end_point(end), r1.end_point(end)];
        self.square_cut_between(surface, re, p, (f, frame), budget)
    }

    /// The round `surface` over `re` cut by the swept surface `on` of a cap (row `PF13441`), over all of
    /// it, between both rails' ends at `end`. `f`, the cap's first support, is named in a refusal.
    fn swept_cut(
        &self,
        surface: &Surface,
        re: Option<Extent2d>,
        rails: &[FaceRail; 2],
        end: usize,
        (f, on): (FaceId, &Surface),
        budget: &mut Budget,
    ) -> Result<Rib, GeomError> {
        budget.charge(1)?;
        let general = GeomError::RibNeedsGeneral {
            edge: self.lead(),
            face: f,
        };
        let re = re.ok_or(general)?;
        let Surface::Nurbs(net) = on else {
            return Err(general);
        };
        let [r0, r1] = rails;
        let p = [r0.end_point(end), r1.end_point(end)];
        self.cut_through_on(surface, &re, f, (on, net.domain()), p, None, true, budget)
    }

    /// [`Self::square_cut`] between the points `p` on the plane `frame` (row PF5338 s4e3: a
    /// rail's end and a section's cut, [`CapPiece::cut`]).
    fn square_cut_between(
        &self,
        surface: &Surface,
        re: Option<Extent2d>,
        p: [Point3; 2],
        (f, frame): (FaceId, Frame),
        budget: &mut Budget,
    ) -> Result<Rib, GeomError> {
        budget.charge(1)?;
        let general = GeomError::RibNeedsGeneral {
            edge: self.lead(),
            face: f,
        };
        let re = re.ok_or(general)?;
        let (o, x, y) = (frame.origin(), Vec3::from(frame.x()), Vec3::from(frame.y()));
        let [a, b] = p.map(|q| Point2::new((q - o).dot(x), (q - o).dot(y)));
        // the cut between rail ends that cross the plane far apart bows out of the box the
        // two ends span (row `PF1087`: a round on the centre curve whose rail on a convex
        // round crosses the End's plane well back): the box reaches the chord's length past
        // them, which holds the cut of a section no wider than its chord
        let [p0, p1] = p;
        let reach = self.rib_reach().max((p1 - p0).length());
        let raw = Extent2d::spanning(a, b)
            .and_then(|e| e.expanded(reach))
            .ok_or(general)?;
        let plane = Surface::Plane(Plane::new(frame));
        self.cut_through_on(surface, &re, f, (&plane, raw), p, None, true, budget)
    }

    /// Where valley `v`'s lune clipped by `c` is cut on `rib` (a piece's section at its
    /// station, over `o`): of the cap's cuts of the lune's sections (`c.u`, and `c.both`'s
    /// where it cuts both), the one within the rib's reach of it. Its side, point, parameter
    /// on the rib and distance from it; `None` where neither lies on the rib.
    fn cut_on_rib(
        &self,
        rib: &Rib,
        v: &ValleyLune,
        c: &Capping,
        budget: &mut Budget,
    ) -> Result<Option<(LuneSide, Point3, f64, f64)>, GeomError> {
        let o = rib.over();
        let reach = self.rib_reach();
        let sides = match c.both {
            None => vec![(c.side, c.u)],
            Some(uf) => vec![(LuneSide::Near, c.u), (LuneSide::Far, uf)],
        };
        let mut fits: Vec<(LuneSide, Point3, f64, f64)> = Vec::with_capacity(2);
        for (side, u) in sides {
            let a = c.clip.side_point(v, side, u);
            let at = match rib.curve().invert_within(a, Some(&o), budget, self.stop) {
                Ok(at) => at,
                Err(CurveError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(GeomError::Stopped),
                Err(_) => return Ok(None),
            };
            if at.foot().distance <= reach {
                fits.push((side, a, at.foot().at, at.foot().distance));
            }
        }
        // both cuts within reach of the rib (t2 1218zj: the first fit was taken). The rib
        // follows its own side's great arc within the trace's tolerance, so the side is the
        // one whose cut lies within it where the other's does not (E134 at 13.95889: the
        // other section 1.14e-5 off at the cut); where both cuts lie within the resolution of
        // each other either serves (D64's shared foot, the nearer taken); else undecided
        let tol = self.tol;
        Ok(match fits[..] {
            [one] => Some(one),
            [x, y] if x.3 <= tol && y.3 > tol => Some(x),
            [x, y] if y.3 <= tol && x.3 > tol => Some(y),
            [x, y] if x.1.distance(y.1) <= self.res.zone().mm() => {
                Some(if y.3 < x.3 { y } else { x })
            }
            _ => None,
        })
    }

    /// The part of `rib` (a section at a station, its apex `w` at one end) from `w` to its
    /// parameter `at`.
    fn from_apex(rib: &Rib, w: Point3, at: f64) -> Option<Rib> {
        let o = rib.over();
        let [p0, p1] = [o.min(), o.max()].map(|t| rib.curve().point(t));
        let from_w = if p0.distance(w) <= p1.distance(w) {
            o.min()
        } else {
            o.max()
        };
        let over = Extent1d::new(from_w.min(at), from_w.max(at))?;
        Some(Rib {
            over,
            ..rib.clone()
        })
    }

    /// Row PF5338 s4e3: the cap-side piece `face` of the round split at valley `v`, whose lune
    /// `c`'s cap cuts in part, as built over the piece with its rail on support `s` and a
    /// section at each end ([`build_face`]): the rail kept, the section at the station cut
    /// back from the apex to `a` (where the cap's plane cuts it), and the cap's cut of the
    /// net from the rail's end to `a` ([`CapPiece`]). Refused by name
    /// ([`ValleyCap::Thin`]) where `a` lies within the resolution of the apex or of the rail's
    /// end: the piece is thinner than an edge may be (review step 4, not merged here).
    ///
    /// s4e3c-2: where the piece ends at the `next` valley toward the cap, whose lune the same
    /// cap cuts on both sections (F21's end 1), its other end is that valley's section, cut
    /// back from its apex to `b` ([`NextValley`]), and the net's cut runs from `b` to `a`.
    /// D64 (mixed): where `b` and the next lune's other cut lie within the resolution of each
    /// other, the two pieces share one foot halfway between them ([`SharedFoot`]).
    #[allow(clippy::too_many_arguments)]
    fn cap_piece(
        &self,
        face: BlendFace,
        v: &crate::trace::Valley,
        c: &Capping,
        s: usize,
        vertex: Option<VertexId>,
        next: Option<(&crate::trace::Valley, &Capping)>,
        budget: &mut Budget,
    ) -> Result<(CapPiece, Option<NextCut>), GeomError> {
        budget.charge(1)?;
        let e = self.lead();
        let refuse = |cause: ValleyCap| GeomError::ValleyInCap {
            edge: e,
            t: v.t,
            end: c.end,
            cause,
        };
        let BlendFace {
            surface,
            rails,
            ends,
            sampled,
            ..
        } = face;
        let [r0, r1] = rails;
        let rail = if s == 0 { r0 } else { r1 };
        // the station's end: the piece's far end from the cap; the other, the next valley's
        let [end0, end1] = ends;
        let (own, toward) = if c.end == 0 {
            (end1, end0)
        } else {
            (end0, end1)
        };
        let FaceEnd::Valley { rib, .. } = own else {
            return Err(refuse(ValleyCap::Partial));
        };
        let w = rail.end_point(usize::from(c.end == 0));
        // the piece's section is the one cut (s4e3b); where the cap cuts both (s4e3c) it is
        // the one whose cut lies on the piece's own section
        let Some((side, a, va, gap)) = self.cut_on_rib(&rib, &v.lune, c, budget)? else {
            return Err(refuse(ValleyCap::Partial));
        };
        let res = self.res.zone().mm();
        let (net, re) = exact_net(&surface).ok_or_else(|| refuse(ValleyCap::Partial))?;
        // row PF5622: a piece whose cut starts at its rail's end has its rail run to the
        // cap's crossing of its net's boundary ([`Self::rail_on_cap`]), its end checked here
        // where the rail is final ([`Self::meets_cap`]); one ending at the next valley keeps
        // its rail between the stations
        if next.is_none() && !self.meets_cap(&rail, &net, c) {
            return Err(refuse(ValleyCap::Crosses));
        }
        let end_at_cap = rail.end_point(c.end);
        if !(gap <= self.rib_reach()) {
            return Err(refuse(ValleyCap::Partial));
        }
        if !(a.distance(w) > res && a.distance(end_at_cap) > res) {
            return Err(refuse(ValleyCap::Thin));
        }
        let section = Self::from_apex(&rib, w, va).ok_or_else(|| refuse(ValleyCap::Thin))?;
        // s4e3c-2: the next valley's end, its section cut back to `b`
        let next = match next {
            None => None,
            Some((nv, nc)) => {
                let refuse_next = |cause: ValleyCap| GeomError::ValleyInCap {
                    edge: e,
                    t: nv.t,
                    end: nc.end,
                    cause,
                };
                // both lunes cut on both sections from the apex, the base gone (E134's end 1):
                // the cap's cut crosses the piece from one valley's section to the other's
                let (FaceEnd::Valley { rib: nrib, .. }, Some(_), Some(_)) =
                    (toward, c.both, nc.both)
                else {
                    return Err(refuse_next(ValleyCap::Partial));
                };
                let Some((nside, b, vb, ngap)) = self.cut_on_rib(&nrib, &nv.lune, nc, budget)?
                else {
                    return Err(refuse_next(ValleyCap::Partial));
                };
                let nw = nv.lune.other;
                if !(ngap <= self.rib_reach()) {
                    return Err(refuse_next(ValleyCap::Partial));
                }
                if !(b.distance(nw) > res && b.distance(a) > res) {
                    return Err(refuse_next(ValleyCap::Thin));
                }
                let section =
                    Self::from_apex(&nrib, nw, vb).ok_or_else(|| refuse_next(ValleyCap::Thin))?;
                // the next lune's other cut: the next piece's `a`
                let other = match nside {
                    LuneSide::Near => nc
                        .both
                        .map(|uf| nc.clip.side_point(&nv.lune, LuneSide::Far, uf)),
                    LuneSide::Far => Some(nc.clip.side_point(&nv.lune, LuneSide::Near, nc.u)),
                    LuneSide::Base => None,
                }
                .ok_or_else(|| refuse_next(ValleyCap::Partial))?;
                let apart = b.distance(other);
                // D64: no wider than the resolution, one shared foot halfway
                let shared = (apart <= res).then(|| SharedFoot {
                    at: b + (other - b) * 0.5,
                    moved: 0.5 * apart,
                });
                Some(NextCut {
                    t: nv.t,
                    lune: nv.lune,
                    clip: nc.clip.clone(),
                    side: nside,
                    b,
                    other,
                    section,
                    shared,
                })
            }
        };
        let from = next.as_ref().map_or(end_at_cap, |n| n.b);
        let cut = self.square_cut_between(&net, Some(re), [from, a], (c.face, c.frame), budget)?;
        let piece = CapPiece {
            end: c.end,
            vertex,
            plane: (c.frame.origin(), c.normal),
            clip: c.clip.clone(),
            side,
            a,
            surface,
            support: s,
            rail,
            section,
            cut,
            sampled,
            far: None,
            next: None,
        };
        Ok((piece, next))
    }

    /// Row PF5622 (coordinator ruling (b), t2 1218zzA0): the cap-side piece's `rail` run to
    /// where the cap `c`'s plane crosses its net `net`'s boundary on the rail's side, the
    /// line `v = v0` its rail lifts onto ([`FaceRail::on_blend`]). The cap's cut starts at
    /// the rail's end there: one point, solved twice before (on the rail where it crosses the
    /// plane and where the cut's trace meets the net's boundary), apart by up to the rail's
    /// fit (6.0e-11 in `u` on E134's at 13.83336 under Sample, past the trim's rounding), so
    /// the cut was refused as leaving its trim. The root is solved once, on the net
    /// ([`plane_side::boundary_root`], isolated from the rail's end within the net's `u`
    /// up to the piece's far station), and its enclosure's outer end is both the rail's end
    /// and the trim's, so the trim holds every `u` the zero may be at; the cut's trace and
    /// its containment in the trim ([`bound_to_trim`]) stay independent of it.
    ///
    /// Called before a fitted rail is dropped onto its support, so its pcurve and certified
    /// bound are made over the span returned; the end is checked once the rail is final
    /// ([`Self::meets_cap`]). The new span, `None` where the root is not isolated or the
    /// rail's curve is not defined over it: the caller refuses ([`ValleyCap::Crosses`]).
    fn rail_on_cap(rail: &FaceRail, net: &Surface, c: &Capping) -> Option<Extent1d> {
        let Surface::Nurbs(n) = net else {
            return None;
        };
        let Curve2::Line(l) = &rail.on_blend else {
            return None;
        };
        if l.direction().y != 0.0 {
            return None;
        }
        let v0 = l.origin().y;
        let ParamDomain::Bounded(du) = net.domain().u else {
            return None;
        };
        let r = rail.over;
        let (u0, span) = if c.end == 0 {
            (r.min(), Extent1d::new(du.min(), r.max())?)
        } else {
            (r.max(), Extent1d::new(r.min(), du.max())?)
        };
        // the root's enclosure's outer end: the trim holds every `u` the plane's zero may be
        let root = plane_side::boundary_root(n, v0, (c.frame.origin(), c.normal), u0, span)?;
        let over = if c.end == 0 {
            Extent1d::new(root.min(), r.max())?
        } else {
            Extent1d::new(r.min(), root.max())?
        };
        let ParamDomain::Bounded(dc) = rail.curve.domain() else {
            return Some(over);
        };
        (dc.min() <= over.min() && over.max() <= dc.max()).then_some(over)
    }

    /// Row PF5622 (t2 1218zzA0): whether the cap-side piece's final `rail` (dropped onto its
    /// support where fitted) holds the end [`Self::rail_on_cap`] gave it, the vertex the cap's
    /// chain starts at: its pcurves defined over its span, and its end's point within the
    /// tolerance plus the rail's certified fit of the cap's plane, of the net `net`'s
    /// boundary point at that `u` and of the support's point at its pcurve's.
    fn meets_cap(&self, rail: &FaceRail, net: &Surface, c: &Capping) -> bool {
        let over = rail.over;
        let u = if c.end == 0 { over.min() } else { over.max() };
        let defined = |d: ParamDomain| match d {
            ParamDomain::Bounded(d) => d.min() <= over.min() && over.max() <= d.max(),
            _ => true,
        };
        let Some(fit) = rail.bound else {
            return false;
        };
        let Some(face) = self.body.face(rail.face) else {
            return false;
        };
        let allow = self.tol + fit;
        let q = rail.curve.point(u);
        let on_net = net.point(rail.on_blend.point(u));
        let on_support = face.surface().point(rail.on_support.point(u));
        defined(rail.on_blend.domain())
            && defined(rail.on_support.domain())
            && (q - c.frame.origin()).dot(c.normal).abs() <= allow
            && q.distance(on_net) <= allow
            && q.distance(on_support) <= allow
    }

    /// Row PF5338 s4e3c-2: hangs the cap-side pieces `chain` of one end's cap (from the far
    /// piece's side toward the cap, each but the last ending at the next one's valley) on
    /// the far piece `far`'s end `k`: each piece's [`NextValley`] holds the next, and the
    /// first gets the far piece's end where the cap cuts both its sections ([`FarCut`]).
    fn attach_chain(
        &self,
        far: &mut BlendFace,
        k: usize,
        chain: Vec<Chained<'_>>,
        budget: &mut Budget,
    ) -> Result<(), GeomError> {
        let empty = GeomError::Empty { edge: self.lead() };
        let mut back = chain.into_iter().rev();
        let mut acc = back.next().ok_or(empty)?;
        if acc.next.is_some() {
            return Err(empty);
        }
        for mut c in back {
            let cut = c.next.take().ok_or(empty)?;
            // t2 1218zu: each piece's side at a join is chosen on its own section
            // ([`Self::cut_on_rib`]); the two must be the lune's two sections, the piece
            // past the join starting at the very cut the piece before it names as the other
            // (a shared foot too: its two uses are the two sections' cuts)
            let opposite = match cut.side {
                LuneSide::Near => Some(LuneSide::Far),
                LuneSide::Far => Some(LuneSide::Near),
                LuneSide::Base => None,
            };
            if !(opposite == Some(acc.piece.side)
                && acc.v.t == cut.t
                && acc.piece.a.distance(cut.other) <= self.tol)
            {
                return Err(GeomError::ValleyInCap {
                    edge: self.lead(),
                    t: cut.t,
                    end: acc.c.end,
                    cause: ValleyCap::Partial,
                });
            }
            c.piece.next = Some(Box::new(NextValley {
                t: cut.t,
                lune: cut.lune,
                clip: cut.clip,
                side: cut.side,
                b: cut.b,
                section: cut.section,
                shared: cut.shared,
                piece: Box::new(acc.piece),
            }));
            acc = c;
        }
        let Chained {
            v, c, mut piece, ..
        } = acc;
        piece.far = self.far_cut(far, v, c, &piece, budget)?;
        match far.ends.get_mut(k) {
            Some(FaceEnd::Valley { cap, .. }) => *cap = Some(Box::new(piece)),
            _ => return Err(empty),
        }
        Ok(())
    }

    /// Row PF5338 s4e3c: the far piece `face`'s end at valley `v` where the cap cuts both
    /// sections ([`FarCut`]): its section at the station kept from `w` to `b` (the other
    /// section's cut, `piece` holding the cap-side one's), and the cap's cut of its net from
    /// `b` to its rail on the support `fold` that folds, whose span starts on the cap. D64
    /// (mixed): the clipped lune is built as a sphere face only where it is wider than the
    /// resolution, `a` and `b` apart by more than it; below, the pieces share one foot
    /// ([`SharedFoot`]). Each piece's net, every cap-side piece of the chain (s4e3c-2), is
    /// proved to cross the cap's plane once ([`plane_side::along_u`]), else refused
    /// ([`ValleyCap::Crosses`]).
    fn far_cut(
        &self,
        face: &BlendFace,
        v: &crate::trace::Valley,
        c: &Capping,
        piece: &CapPiece,
        budget: &mut Budget,
    ) -> Result<Option<FarCut>, GeomError> {
        budget.charge(1)?;
        let e = self.lead();
        let refuse = |cause: ValleyCap| GeomError::ValleyInCap {
            edge: e,
            t: v.t,
            end: c.end,
            cause,
        };
        let plane = (c.frame.origin(), c.normal);
        // the allowance: the tolerance plus the fit error the pieces carry (the largest
        // certified rail bound, t2 1218zc: the trimmed nets bounded against the cap with
        // their fit error); an uncertified rail proves nothing
        // every cap-side piece, toward the cap (s4e3c-2: several inside one cap)
        let pieces: Vec<&CapPiece> =
            std::iter::successors(Some(piece), |p| p.next().map(NextValley::piece)).collect();
        let fit = face
            .rails
            .iter()
            .chain(pieces.iter().map(|p| &p.rail))
            .map(|r| r.bound)
            .try_fold(0.0_f64, |m, b| b.map(|b| m.max(b)));
        let Some(fit) = fit else {
            return Err(refuse(ValleyCap::Crosses));
        };
        let on = self.tol + fit;
        // the cap's signed distance over both pieces' nets: each net's zeros one connected
        // arc, no other component (t2's torus, review-batch-1218l-response.md). A proved
        // miss is no cut (t2 1218zj: `Clear` was taken as one): a cut is required on every
        // cap-side piece (its rail ends on the cap) and on the far piece where the cap cuts
        // its section too (its rail on the support that folds starts on the cap); only the
        // far piece of a lune cut on one section, its section kept whole, may miss
        let crosses = |surface: &Surface, over: Extent1d| {
            exact_net(surface).and_then(|(net, _)| {
                let Surface::Nurbs(n) = &net else {
                    return None;
                };
                plane_side::along_u(n, over, plane, on)
            })
        };
        let crosses_once = |surface: &Surface, over: Extent1d| {
            crosses(surface, over) == Some(plane_side::Side::OneCut)
        };
        // the band a piece's traced cut may fill: its trim, widened by the ends' rounding
        // only where the cut over the widened trim is proved one arc too (t2 1218zz13)
        let band = |surface: &Surface, over: Extent1d| {
            exact_net(surface).and_then(|(net, _)| {
                let Surface::Nurbs(n) = &net else {
                    return None;
                };
                plane_side::trace_band(n, over, plane, on)
            })
        };
        let [lo, hi] = v.pieces;
        let near_over = if c.end == 0 {
            Extent1d::new(piece.rail.over.min(), lo)
        } else {
            Extent1d::new(hi, piece.rail.over.max())
        };
        let far_over = face.rails.iter().fold(None::<Extent1d>, |x, r| {
            Some(x.map_or(r.over, |x| x.union(r.over)))
        });
        let (Some(near_over), Some(far_over)) = (near_over, far_over) else {
            return Err(refuse(ValleyCap::Crosses));
        };
        // the pieces past the first, each over its kept rail's span between its stations
        let past = pieces
            .iter()
            .skip(1)
            .all(|p| crosses_once(&p.surface, p.rail.over));
        // the far piece: cut where the cap cuts its section too; else it is kept untrimmed,
        // so the plane must miss it on the kept side (t2 1218zu: a cut there was taken as
        // retained, `Clear` now a proved `h < 0` over its trim)
        let far_ok = matches!(
            (crosses(&face.surface, far_over), c.both),
            (Some(plane_side::Side::OneCut), Some(_)) | (Some(plane_side::Side::Clear), None)
        );
        // each cap-side piece's traced cut is the arc proved on its trim (t2 1218zu: the
        // trace runs over the whole net and takes any piece with ends in reach)
        let bound = std::iter::once((piece, near_over))
            .chain(pieces.iter().skip(1).map(|p| (*p, p.rail.over)))
            .all(|(p, over)| bound_to_trim(&p.cut, band(&p.surface, over)));
        if !(crosses_once(&piece.surface, near_over) && past && far_ok && bound) {
            return Err(refuse(ValleyCap::Crosses));
        }
        let Some(uf) = c.both else {
            return Ok(None);
        };
        let (side, u) = if piece.side == LuneSide::Near {
            (LuneSide::Far, uf)
        } else {
            (LuneSide::Near, c.u)
        };
        let b = c.clip.side_point(&v.lune, side, u);
        let res = self.res.zone().mm();
        // D64 (mixed): a clipped lune no wider than the resolution is no face, the pieces
        // share one foot halfway between the cuts
        let apart = b.distance(piece.a);
        let shared = (apart <= res).then(|| SharedFoot {
            at: b + (piece.a - b) * 0.5,
            moved: 0.5 * apart,
        });
        let fold = piece.support ^ 1;
        let k = usize::from(c.end == 1);
        let Some(FaceEnd::Valley { rib, .. }) = face.ends.get(k) else {
            return Err(refuse(ValleyCap::Partial));
        };
        let rib = rib.clone();
        let o = rib.over();
        let at = rib
            .curve()
            .invert_within(b, Some(&o), budget, self.stop)
            .map_err(|x| match x {
                CurveError::Exhausted(x) => GeomError::Exhausted(x),
                CurveError::Stopped => GeomError::Stopped,
                _ => refuse(ValleyCap::Partial),
            })?;
        let (vb, gap) = (at.foot().at, at.foot().distance);
        let w = v.lune.other;
        let [p0, p1] = [o.min(), o.max()].map(|t| rib.curve().point(t));
        let from_w = if p0.distance(w) <= p1.distance(w) {
            o.min()
        } else {
            o.max()
        };
        let rail = face
            .rails
            .get(fold)
            .ok_or_else(|| refuse(ValleyCap::Partial))?;
        let end_at_cap = rail.end_point(c.end);
        if !(gap <= self.rib_reach()) {
            return Err(refuse(ValleyCap::Partial));
        }
        if !(b.distance(w) > res && b.distance(end_at_cap) > res) {
            return Err(refuse(ValleyCap::Thin));
        }
        let over =
            Extent1d::new(from_w.min(vb), from_w.max(vb)).ok_or_else(|| refuse(ValleyCap::Thin))?;
        let section = Rib { over, ..rib };
        let (net, re) = exact_net(&face.surface).ok_or_else(|| refuse(ValleyCap::Partial))?;
        let cut =
            self.square_cut_between(&net, Some(re), [b, end_at_cap], (c.face, c.frame), budget)?;
        if !bound_to_trim(&cut, band(&face.surface, far_over)) {
            return Err(refuse(ValleyCap::Crosses));
        }
        Ok(Some(FarCut {
            b,
            section,
            cut,
            shared,
        }))
    }

    /// The rib of a Join across a sharp side edge between two cones of one quadratic form
    /// (row `PF1982`, [`Run::cones_meet`]): both links' rails end on the plane the cones
    /// meet on, and the rib is `conic`, their common section there, made once at the trace
    /// ([`crate::cone_join::conic_between`]) and run here from rail 0's end, so both faces
    /// lift one curve. Its pcurve is the curve through the cone's chart, lifted within the
    /// resolution. `f`, the face named in a refusal: [`GeomError::RibNeedsGeneral`] where the
    /// surface is no cone or the conic gives no curve.
    fn cones_rib(
        &self,
        surface: &Surface,
        rails: &[FaceRail; 2],
        end: usize,
        (f, conic): (FaceId, Conic),
        budget: &mut Budget,
    ) -> Result<Rib, GeomError> {
        budget.charge(1)?;
        let general = GeomError::RibNeedsGeneral {
            edge: self.lead(),
            face: f,
        };
        if !matches!(surface, Surface::Cone(_)) {
            return Err(general);
        }
        let from = rails[0].end_point(end);
        let curve = Curve::Nurbs(Arc::new(conic.curve(from).ok_or(general)?));
        let over = Extent1d::new(0.0, 1.0).ok_or(general)?;
        let on_blend = self.pcurve(&curve, surface, over)?;
        Ok(Rib {
            grown: None,
            curve,
            over,
            on_blend,
            on_face: None,
            sampled: None,
            stands: None,
            standoff: None,
            corner: None,
        })
    }

    /// An open end whose free edges lie on no one plane (row `BCE5-1`, the pin's
    /// `calc_fillet_end_with_lookup`): the pin's uv conic or Hermite on `surface` from rail
    /// 0's end to rail 1's ([`crate::open_end::uv_curve`]), leaving rail 0's end along its free
    /// edge toward `vertex` and reaching rail 1's along its free edge away from it (`toward`,
    /// each edge's unit tangent toward the vertex, dropped into uv), as the pin orients its
    /// side edges' tangents. The pcurve is that curve; the 3D curve its image
    /// ([`crate::open_end::lift`]: exact on a plane and on an exact NURBS form, else a fit
    /// owing [`Owed::OpenEndLift`]).
    fn open_hermite(
        &self,
        surface: &Surface,
        rails: &[FaceRail; 2],
        (end, vertex): (usize, VertexId),
        toward: [Vec3; 2],
        budget: &mut Budget,
    ) -> Result<Rib, GeomError> {
        budget.charge(1)?;
        let off = GeomError::OpenOffSection {
            edge: self.lead(),
            vertex,
        };
        let uv = |r: &FaceRail| {
            let o = r.over();
            r.on_blend.point(if end == 0 { o.min() } else { o.max() })
        };
        let [r0, r1] = rails;
        let (a, b) = (uv(r0), uv(r1));
        let da = crate::open_end::dropped(surface, a, toward[0]).ok_or(off)?;
        let db = crate::open_end::dropped(surface, b, -toward[1]).ok_or(off)?;
        let on_blend = crate::open_end::uv_curve(a, b, da, db).ok_or(off)?;
        let over = Extent1d::new(0.0, 1.0).ok_or(off)?;
        let (curve, sampled) = crate::open_end::lift(
            surface, &on_blend, over, self.tol, budget, self.stop,
        )
        .map_err(|m| match m {
            crate::open_end::LiftMiss::Exhausted(x) => GeomError::Exhausted(x),
            crate::open_end::LiftMiss::Stopped => GeomError::Stopped,
            crate::open_end::LiftMiss::Unbuilt => off,
        })?;
        Ok(Rib {
            grown: None,
            curve,
            over,
            on_blend,
            on_face: None,
            sampled,
            stands: None,
            standoff: None,
            corner: None,
        })
    }

    /// Cut the net's own section at the crest, from the rail end T to
    /// the crossing D nearest the one found on the ball or chord. The
    /// section is the net's u line, so its pcurve on the net is exact.
    fn net_crest(
        &self,
        rails: &[FaceRail; 2],
        end: usize,
        (f, k): (FaceId, usize),
        mut at: CrestAt,
        section: &dyn Fn(f64, &mut Budget) -> Result<Rib, GeomError>,
        budget: &mut Budget,
    ) -> Result<(CrestAt, Rib), GeomError> {
        let e = self.lead();
        let refused = GeomError::RunOut {
            edge: e,
            face: f,
            end: None,
        };
        let rail = rails.get(k).ok_or(refused)?;
        let o = rail.over();
        let t = if end == 0 { o.min() } else { o.max() };
        let whole = section(t, budget)?;
        // A fitted section can drift off the ball's plane, or stand
        // off it along the rim. `at` is the ball's own section at the
        // crest: bound the whole section by its positive-weight control
        // hull before using it to close a planar cap, and hold its two
        // ends, T and D below, to that ball.
        let ball = self.blend.section() == Section::Circle;
        if ball {
            let (Curve::Nurbs(row), Surface::Plane(plane)) = (whole.curve(), &at.plane) else {
                return Err(refused);
            };
            let frame = plane.frame();
            if !row.points().iter().all(|&[x, y, z]| {
                frame.z().dot(Point3::new(x, y, z) - frame.origin()).abs() <= self.tol
            }) {
                return Err(refused);
            }
        }
        let tp = rail.end_point(end);
        let face = self.body.face(f).ok_or(refused)?;
        let fb = face.uv_box().ok_or(refused)?;
        let hits = scx_surface::intersect_curve(
            whole.curve(),
            &whole.over(),
            face.surface(),
            &fb,
            self.res,
            budget,
            self.stop,
        )
        .map_err(|cause| match cause {
            SurfaceError::Exhausted(x) => GeomError::Exhausted(x),
            SurfaceError::Stopped => GeomError::Stopped,
            _ => refused,
        })?;
        let (vd, d) = hits
            .into_iter()
            .filter_map(|h| match h {
                CurveSurfaceHit::Point { t, point, .. } => Some((t, point)),
                CurveSurfaceHit::Overlap { .. } => None,
            })
            .min_by(|a, b| (a.1 - at.d).length().total_cmp(&(b.1 - at.d).length()))
            .ok_or(refused)?;
        // the section's end at `T`: the net's `v` there, the rail's row
        let w = whole.over();
        let vt = match whole.curve().invert_within(tp, Some(&w), budget, self.stop) {
            Ok(scx_curve::Inversion::Inside(x)) if x.distance <= at.reach => x.at,
            Err(CurveError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(GeomError::Stopped),
            _ => return Err(refused),
        };
        let over = Extent1d::new(vd.min(vt), vd.max(vt))
            .filter(|x| x.length() > 0.0)
            .ok_or(refused)?;
        // the cap has width: `Q` stands off `D` on the net as on the chord
        if !((d - at.q).length() > at.reach) {
            return Err(GeomError::Grazes {
                edge: e,
                face: f,
                gap: (at.q - at.tp).length(),
                fits: at.fits,
            });
        }
        if ball
            && !((tp - at.tp).length() <= self.tol
                && ((d - at.c).length() - at.r).abs() <= self.tol)
        {
            return Err(refused);
        }
        at.d = d;
        at.tp = tp;
        Ok((at, Rib { over, ..whole }))
    }

    /// A crest end (row `NG4`, #23675, the pin's `cap_end_whose_rail_misses_side_edge`):
    /// rail `k` ran out past `vertex` to where it comes nearest its support's edge `e_k` on
    /// end face `f`, short of it (where the edge dips away). The round's section there runs
    /// from that rail's end `T`; it crosses `f`'s surface at `D`, and `e_k` crosses its plane
    /// at `Q`. The round ends on the section from `D` to `T` and on `f`'s cut from the other
    /// rail's end to `D`, and a cap on the plane closes it ([`FaceEnd::Crest`]): its normal
    /// toward the round's empty side (the round's own side where it cuts material away,
    /// past the section where it `fills`), its sides as a smooth vertex's cap's. Refused as
    /// [`GeomError::Grazes`] where `Q` lies within the rib reach of `T` or of `D` (the cap
    /// has no thickness), naming the radius whose rail reaches the edge; as
    /// [`GeomError::RunOut`] where the section is neither an arc nor a chord (row PF4802), or
    /// `e_k` or `f` does not cross it.
    /// `section`, the round's section from `D` to `T` (the arc or chord of [`Ctx::rib_between`]
    /// on an exact round; the net's own section on a held chamfer's net, [`Ctx::net_crest`]).
    #[allow(clippy::too_many_arguments)]
    fn round_crest(
        &self,
        surface: &Surface,
        rails: &[FaceRail; 2],
        end: usize,
        (vertex, f, k): (VertexId, FaceId, usize),
        at: CrestAt,
        section: Rib,
        budget: &mut Budget,
    ) -> Result<FaceEnd, GeomError> {
        let e = self.lead();
        let refused = GeomError::RunOut {
            edge: e,
            face: f,
            end: Some(vertex),
        };
        let CrestAt {
            support: sk,
            edge: ek,
            pieces,
            far,
            q,
            d,
            plane,
            square,
            reach,
            ..
        } = at;
        let other = rails.get(1 - k).ok_or(refused)?;
        let re = round_box(surface, rails)
            .and_then(|re| match surface {
                Surface::Nurbs(_) => crest_box(&re, rails, (end, k)),
                _ => Some(re),
            })
            .ok_or(GeomError::RibNeedsGeneral { edge: e, face: f })?;
        let a = other.end_point(end);
        let p = if k == 0 { [d, a] } else { [a, d] };
        let cut = self.cut_between(
            surface,
            &re,
            f,
            p,
            OnFace::Within,
            Some(vertex),
            self.crest_march(),
            budget,
        )?;
        // the end face's crossing of the plane from Q to D, the pin's E ∩ P trace
        let side = self.cut_between(
            &plane,
            &square,
            f,
            [q, d],
            OnFace::Within,
            None,
            self.crest_march(),
            budget,
        )?;
        let f0 = self.body.face(sk).ok_or(refused)?;
        let [front, back] = f0.record().sides;
        let sides = if f0.shell(FaceSide::Front).region().is_solid() {
            [back, front]
        } else {
            [front, back]
        };
        Ok(FaceEnd::Crest {
            vertex,
            face: f,
            ribs: Box::new([cut, section]),
            cut_first: k == 1,
            crest: Box::new(Crest {
                support: sk,
                edge: ek,
                pieces,
                far,
                foot: d,
                point: q,
                plane,
                sides,
                side,
                reach,
            }),
        })
    }

    /// A spoke end (row `BL35s`): the round cut by end face `f` from rail end to rail end
    /// ([`Ctx::round_cut`]), split at `Q`, where `f`'s next edge `N` at the far vertex
    /// crosses the round. `N`'s line, as far again each way as the cut and `N` are long, must
    /// cross the round once, inside `N` and the cut, so the piece from `Q` to the run-out
    /// rail's end is the one beyond `N`'s face `X` (on `X`'s inner side); that piece, with
    /// the spoke and `N` from the far vertex to `Q`, bounds the new face, and the body must
    /// leave it room ([`crate::runout::clear`]). Refused as [`GeomError::RunOut`] otherwise.
    #[allow(clippy::too_many_arguments)]
    fn round_spoke(
        &self,
        surface: &Surface,
        rails: &[FaceRail; 2],
        end: usize,
        vertex: VertexId,
        f: FaceId,
        at: crate::runout::SpokeAt,
        budget: &mut Budget,
    ) -> Result<FaceEnd, GeomError> {
        budget.charge(1)?;
        let e = self.lead();
        let refused = GeomError::RunOut {
            edge: e,
            face: f,
            end: Some(vertex),
        };
        let reach = self.run.one_point(self.tol);
        let full = self.round_cut(
            surface,
            round_box(surface, rails).as_ref(),
            rails,
            end,
            None,
            f,
            budget,
        )?;
        let re = round_box(surface, rails).ok_or(refused)?;
        let n = self.body.edge(at.across).ok_or(refused)?;
        let scx_brep::EdgeShape::Curve { curve, interval } = n.shape() else {
            return Err(refused);
        };
        let [r0, r1] = rails;
        let q = [r0.end_point(end), r1.end_point(end)];
        let span = (q[0] - q[1]).length() + interval.length();
        let wide = Extent1d::new(interval.min() - span, interval.max() + span).ok_or(refused)?;
        let hits =
            scx_surface::intersect_curve(curve, &wide, surface, &re, self.res, budget, self.stop)
                .map_err(|cause| match cause {
                SurfaceError::Exhausted(x) => GeomError::Exhausted(x),
                SurfaceError::Stopped => GeomError::Stopped,
                _ => refused,
            })?;
        // the round is searched over its box's padding too, where a floor a little under the
        // edge's face meets it again past the rail's end: only a place on the cut is one
        let o = full.over();
        let mut met = Vec::with_capacity(1);
        for hit in hits {
            let CurveSurfaceHit::Point { point: p, .. } = hit else {
                return Err(refused);
            };
            match full.curve().invert_within(p, Some(&o), budget, self.stop) {
                Ok(scx_curve::Inversion::Inside(x)) if x.distance <= reach => met.push((p, x.at)),
                Ok(_) => {}
                Err(CurveError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(GeomError::Stopped),
                Err(_) => return Err(refused),
            }
        }
        let [(p, tq)] = met[..] else {
            return Err(refused);
        };
        // inside N, clear of its ends, and clear of the cut's ends
        let ends_n = [interval.min(), interval.max()].map(|t| curve.point(t));
        let on_n = match curve.invert_within(p, Some(interval), budget, self.stop) {
            Ok(scx_curve::Inversion::Inside(x)) => x.distance,
            Err(CurveError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(GeomError::Stopped),
            _ => return Err(refused),
        };
        // (two points the zone tells apart: the crossing is met on the edge and the cut as they
        // are stored, not found along a rail)
        let apart = self.res.zone().mm() + self.run.bound();
        let away = |a: Point3| (a - p).length() > apart;
        let cut_ends = [o.min(), o.max()].map(|t| full.curve().point(t));
        if !(on_n <= reach && ends_n.into_iter().chain(cut_ends).all(away)) {
            return Err(refused);
        }
        let fs = self.body.face(f).ok_or(refused)?.surface();
        let piece = |lo: f64, hi: f64| -> Result<Rib, GeomError> {
            let over = Extent1d::new(lo, hi)
                .filter(|x| x.length() > 0.0)
                .ok_or(refused)?;
            Ok(Rib {
                grown: None,
                curve: full.curve().clone(),
                over,
                on_blend: self.pcurve(full.curve(), surface, over)?,
                on_face: Some(self.pcurve(full.curve(), fs, over)?),
                sampled: None,
                stands: None,
                standoff: None,
                corner: None,
            })
        };
        let (lo, hi) = (piece(o.min(), tq)?, piece(tq, o.max())?);
        // which piece ends at the run-out rail's end, and which at rail 0's
        let r = at.end;
        let near = |a: Point3, b: Point3| (a - b).length() <= reach;
        let [c_lo, c_hi] = cut_ends;
        let beyond = match (near(c_lo, r), near(c_hi, r)) {
            (true, false) => 0,
            (false, true) => 1,
            _ => return Err(refused),
        };
        let mut region = Extent3d::hull([p, r]).ok_or(refused)?;
        if let Some(w) = self.body.vertex(at.far) {
            region = region.union(Extent3d::from_point(w.point()).ok_or(refused)?);
        }
        let low = if beyond == 0 { &lo } else { &hi };
        let lo_over = low.over();
        for i in 0..SPOKE_BOXES {
            let a = lo_over.min() + lo_over.length() * (i as f64 / SPOKE_BOXES as f64);
            let b = lo_over.min() + lo_over.length() * ((i + 1) as f64 / SPOKE_BOXES as f64);
            let x = low.curve().enclose_over(a, b);
            let bx = Extent3d::from_corners(
                Point3::new(x.x.lo, x.y.lo, x.z.lo),
                Point3::new(x.x.hi, x.y.hi, x.z.hi),
            )
            .ok_or(refused)?;
            region = region.union(bx);
        }
        let sk = *self.run.faces().get(at.rail).ok_or(refused)?;
        if !crate::runout::clear(self.body, &at, [sk, f], region, reach) {
            return Err(refused);
        }
        let first_at_rail0 = near(c_lo, q[0]);
        let cuts = if first_at_rail0 {
            vec![(f, lo), (f, hi)]
        } else {
            vec![(f, hi), (f, lo)]
        };
        Ok(FaceEnd::Cuts {
            vertex,
            edges: [at.across].into(),
            faces: [f, f].into(),
            cuts: cuts.into_boxed_slice(),
            spoke: Some(Spoke(at)),
        })
    }

    /// Whether both faces the blend lies on go on past its end `end`, tangent, into faces that bend away from it
    /// ([`crate::free_cap::FallsAway`], row `PF12587`).
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn over_foot(&self, end: usize, budget: &mut Budget) -> Result<bool, GeomError> {
        let ends = self.run.pieces().ends(self.body);
        let Some(v) = ends.and_then(|x| x.get(end).copied()) else {
            return Ok(false);
        };
        let bend = if self.fills {
            crate::Bend::Concave
        } else {
            crate::Bend::Convex
        };
        let at = (v, self.run.at_vertex(self.body, v), bend);
        let faces = self.run.faces();
        let sized = |wedge| crate::free_cap::set_back(self.run.blend(), wedge);
        let found = crate::free_cap::FallsAway::at(self.body, at, faces, sized, budget, self.stop)?;
        // (over side edges that curve no chamfer runs on: row `PF13441`)
        Ok(found.is_some_and(|at| !at.bent))
    }

    /// The round cut by end faces in turn (row `BL14h`, two that meet along `x`): `P`, where
    /// `x` crosses the round nearest the vertex, then rail 0's face's cut from rail 0's end
    /// to `P` and rail 1's face's from `P` to rail 1's end. Three faces (row `BL16-cove`)
    /// cross at two such points, the middle face's cut between them. Cuts that meet on the
    /// round's continuation past a rail are refused ([`GeomError::Crossing`]) where one comes
    /// back over a rail ([`Ctx::clear_of_rails`]). Where the cuts meet past the far vertex
    /// of a shared edge at the round's end vertex, the faces round that vertex take the
    /// edge's place (row `PF1003`, [`Ctx::round_far`]). The chain cut is returned with the
    /// cuts.
    fn round_cuts(
        &self,
        surface: &Surface,
        re: Option<&Extent2d>,
        rails: &[FaceRail; 2],
        end: usize,
        chain: &Chain,
        budget: &mut Budget,
    ) -> Result<(Vec<(FaceId, Rib)>, Chain), GeomError> {
        budget.charge(1)?;
        let given = (surface, re);
        let e = self.lead();
        let general = GeomError::RibNeedsGeneral {
            edge: e,
            face: chain.head.0,
        };
        let re = *re.ok_or(general)?;
        let [r0, r1] = rails;
        let q = [r0.end_point(end), r1.end_point(end)];
        let mid = q[0] + (q[1] - q[0]) * 0.5;
        // Over a seam's two feet (row PF9223) the chain stands as given: one read anew from the
        // round would carry no feet.
        let walked = if chain.feet.is_some() {
            None
        } else {
            self.past_cusp(surface, &re, rails, end, chain, budget)?
        };
        let chain = walked.as_ref().unwrap_or(chain);
        let faces = chain.faces();
        let mut along = chain
            .edges()
            .iter()
            .map(|&x| self.crossed(x, q))
            .collect::<Result<Vec<_>, _>>()?;
        // the two parts of one seam (row PF9223) cross the round on one line: each at the
        // crossing nearest its own foot, looked for all the way to the other's
        let mut near = vec![mid; along.len()];
        let own = chain.feet.is_none().then_some(rails);
        if let (Some([v0, v1]), &[x0, x1]) = (chain.feet, chain.edges()) {
            let feet = [(x0, v0), (x1, v1)];
            for ((a, near), [own, far]) in along
                .iter_mut()
                .zip(&mut near)
                .zip([feet, [feet[1], feet[0]]])
            {
                let (_, over, gap) = self.seam_gap([own, far]).ok_or(general)?;
                a.wide = over.union(gap);
                *near = self.body.vertex(own.1).ok_or(general)?.point();
            }
        }
        // with no crossing on the round, the cuts meet on its continuation past a rail
        // (row `PT11g`): the pin's end patch takes the round over its extended domain, so
        // the search and the cuts run across it by its own width again each side. A kind
        // with a chart continues as itself; a NURBS round runs on as its end pieces (row
        // `PT11h`; the pin extends a NURBS round for its end patch too), so both are searched
        let mut re = re;
        let continued;
        let mut surface = surface;
        let reach = self.run.one_point(self.tol);
        // an end edge whose curve passes through its rail's end (row `PF2040`,
        // `Crossed::through`) meets the round there: the rail's face is left whole (row
        // `BL14j` below), and where that point is on the edge itself the crossing search is not
        // asked (past the edge's ends it is, over the edge: row `PF11635`). Only the first edge can meet
        // rail 0's end and the last rail 1's; an edge through both is no chain, and is
        // searched as any other. On the edge this holds whatever the search would find: an edge almost
        // tangent to the round crosses it a way off the rail's end (row `PF4403`, the pin's
        // rail end on its side edge, `calc_rail_int_edgeuse`; SolidCraft's 2362cb7b62b7:
        // 4.2e-5 along the cone's circle from a rail end 9e-7 off it), and the end face's
        // piece between is a sliver; and an edge on the rail's own face's surface, running on
        // from the rail's end, touches the round there along a tangent the search does not
        // settle (row `PF5200`: two pieces of one wall meeting smoothly along an upright
        // through the corner, the pin's multi-neighbour end on the one surface that holds both
        // side edges, `finish_nx1_end`)
        //
        // The edge then ends at the rail's end, so its curve must pass there within the zone
        // and the run's bound, what a body lets an edge miss its vertex by (row PF6164: a
        // generator 1.26e-5 beside the end, under four zones, was ended on it, and the body's
        // two cone faces crossed; its own crossing with the round is 9.5e-5 on, a real point)
        let through = self.tol + self.run.bound();
        let n = along.len();
        let mut best = Vec::with_capacity(n);
        for (j, (a, &near)) in along.iter().zip(&near).enumerate() {
            let mut on = Vec::with_capacity(2);
            for (tip, side) in q.iter().zip([j == 0, j + 1 == n]) {
                if side && let Some(hit) = a.through(self, *tip, through, budget)? {
                    on.push(hit);
                }
            }
            best.push(match on[..] {
                [RailEnd::OnEdge(hit)] => Some(hit),
                // the rail ends on the edge's curve past the edge's own ends (row `PF11635`: an
                // earlier round's arc in the top, a quarter turn on from its end): where the edge
                // itself crosses the round, the cuts meet there. Only a search over the whole edge
                // that finds none leaves the rail's end; one that gives no answer is the refusal
                [RailEnd::PastEdge(hit)] => a
                    .nearest_over(self, surface, &re, (near, own), &a.interval, budget)?
                    .or(Some(hit)),
                _ => a.nearest(self, surface, &re, (near, own), budget)?,
            });
        }
        // one wall held as two faces (the pin's `wall_in_two_faces`, #25596): the edge between
        // the two end faces meets the round at the far rail's end, so the face that rail
        // ends on is left whole and the one cut runs on the wall face's surface
        if let (&[f0, f1], &[x], [b @ None]) = (faces, chain.edges(), best.as_mut_slice()) {
            *b = self.wall_in_two_faces([f0, f1], x, q, budget)?;
        }
        if best.iter().any(Option::is_none) {
            let mut grown =
                re.expanded_vec(Vec2::new(0.0, re.size().y))
                    .ok_or(GeomError::Crossing {
                        edge: e,
                        other: chain.head.1,
                    })?;
            // and along the spine toward the end, as far as the end chain's edges reach past
            // the rails' ends (row `PF2359`)
            if let Some(u) = self.toward_chain(surface, &re, rails, end, &along) {
                let x = grown.x_interval();
                let x = Extent1d::new(x.min().min(u), x.max().max(u)).ok_or(general)?;
                grown = grown.with_x_interval(x);
            }
            // a chamfer's plane that runs on over the faces past the vertex meets their edges farther
            // aside than its own width where the faces flare (row `PF12587`: a post's filled foot):
            // as far as those edges reach. There alone: elsewhere a crossing so far off is another one
            if let Surface::Plane(p) = surface
                && self.over_foot(end, budget)?
            {
                for a in &along {
                    self.stop.check()?;
                    budget.charge(1)?;
                    if !a.away {
                        continue;
                    }
                    for tip in a.tips {
                        let d = tip - p.frame().origin();
                        let uv = Point2::new(
                            d.dot(p.frame().x().as_vec()),
                            d.dot(p.frame().y().as_vec()),
                        );
                        grown = grown.union(Extent2d::from_point(uv).ok_or(general)?);
                    }
                }
            }
            // a blend round an arc turns about its tube, and a box more than once round it names
            // each point twice: one turn at most, the same each side of the rails (row `PF9234`)
            if self.run.stops()
                && let Some(period) = surface.domain().v.period()
                && grown.size().y > period
            {
                let from = re.mid().y - 0.5 * period;
                let to = from + period;
                let to = if to - from > period {
                    to.next_down()
                } else {
                    to
                };
                let turn = Extent1d::new(from, to).ok_or(general)?;
                grown = grown.with_y_interval(turn);
            }
            let ext = scx_surface::extend_paid(surface, grown, budget, self.stop);
            continued = ext
                .map_err(|cause| match cause {
                    SurfaceError::Exhausted(x) => GeomError::Exhausted(x),
                    SurfaceError::Stopped => GeomError::Stopped,
                    _ => GeomError::Crossing {
                        edge: e,
                        other: chain.head.1,
                    },
                })?
                .surface;
            surface = &continued;
            re = grown;
            for ((b, a), &near) in best.iter_mut().zip(&along).zip(&near) {
                if b.is_none() {
                    *b = a.nearest(self, surface, &re, (near, own), budget)?;
                }
            }
        }
        // the cuts meet past the far vertex of a shared edge at the round's end vertex, or
        // on its side and out of reach (row `PF1003`): the edge lies inside the round, and the cut
        // crosses the faces round that vertex in its place, as the pin's insertion cuts the
        // round by every face it crosses. Their edges are away from the corner, so this is
        // asked once. Where those cuts are not made either, the end is answered as before
        for (i, (b, a)) in best.iter().zip(&along).enumerate() {
            if a.away {
                continue;
            }
            if let Some((far, w)) = self.far_end(a.x)
                && a.passed(*b, far, reach)
                && let Some(round) = self.round_far(chain, i, w)
            {
                match self.round_cuts(given.0, given.1, rails, end, &round, budget) {
                    Err(e @ (GeomError::Exhausted(_) | GeomError::Stopped)) => return Err(e),
                    Err(_) => break,
                    cut => return cut,
                }
            }
        }
        // each crossing at the round's and its two end faces' common point (the pin's #3062)
        for (j, (b, a)) in best.iter_mut().zip(&along).enumerate() {
            if let (Some((_, p)), Some(&f0), Some(&f1)) =
                (b.as_mut(), faces.get(j), faces.get(j + 1))
            {
                *p = self.on_three(surface, [f0, f1], a, *p, reach, budget)?;
            }
        }
        // the points the cut runs through in turn: rail 0's end, each crossing, rail 1's end
        let mut at = Vec::with_capacity(best.len() + 2);
        at.push(q[0]);
        for (b, a) in best.iter().zip(&along) {
            at.push(
                b.ok_or(GeomError::Crossing {
                    edge: e,
                    other: a.x,
                })?
                .1,
            );
        }
        at.push(q[1]);
        // an edge crosses at a rail's end: that rail's face is left whole, the next cut
        // runs from the rail's end (row `BL14j`; the pin's cap on the face that holds both);
        // a crossing at a rail's end it does not neighbour is no chain
        // (at the rail's end as insert has two new vertices at one, [`Self::rib_reach`], wider
        // than `through`: that asks whether the edge's curve runs to the rail's end, wherever the
        // two cross; a crossing this near is one vertex with the rail's end, whose accuracy holds
        // what the edge misses it by)
        let near = |p: Point3| q.map(|q| (q - p).length() <= reach);
        let last = along.len();
        for (j, a) in along.iter().enumerate() {
            let [n0, n1] = at.get(j + 1).map_or([true, true], |&p| near(p));
            if (n0 && j != 0) || (n1 && j + 1 != last) || (n0 && n1) {
                return Err(GeomError::Crossing {
                    edge: e,
                    other: a.x,
                });
            }
        }
        let mut pieces: Vec<(FaceId, [Point3; 2])> = Vec::with_capacity(faces.len());
        for (i, &f) in faces.iter().enumerate() {
            let (Some(&a), Some(&b)) = (at.get(i), at.get(i + 1)) else {
                return Err(general);
            };
            let gone = (i == 0 && near(b)[0]) || (i == last && near(a)[1]);
            if !gone {
                pieces.push((f, [a, b]));
            }
        }
        // the one cut may run past its face onto the face's surface: the pin's Nx1 end
        // extends the end face to cover the round (row `BL62`)
        if let [(f, _)] = pieces[..] {
            let one = vec![(
                f,
                self.cut_between(
                    surface,
                    &re,
                    f,
                    q,
                    OnFace::Extended,
                    None,
                    self.march(),
                    budget,
                )?,
            )];
            return Ok((one, chain.clone()));
        }
        let n = pieces.len();
        let mut out = Vec::with_capacity(n);
        for (k, (f, [a, b])) in pieces.into_iter().enumerate() {
            // a dropped neighbour's crossing is its rail's end
            let a = if k == 0 { q[0] } else { a };
            let b = if k + 1 == n { q[1] } else { b };
            out.push((
                f,
                self.cut_between(
                    surface,
                    &re,
                    f,
                    [a, b],
                    OnFace::Within,
                    None,
                    self.march(),
                    budget,
                )?,
            ));
        }
        let mut between = true;
        for &(_, p) in best.iter().flatten() {
            between = between && self.between(p, rails, budget)?;
        }
        if !between && !self.clear_of_rails(&out, rails, end, budget)? {
            return Err(GeomError::Crossing {
                edge: e,
                other: chain.head.1,
            });
        }
        Ok((out, chain.clone()))
    }

    /// The faces the round's cut crosses where both rails run past a sharp edge's own patch at
    /// its cusp ([`crate::corner::end_chain`], row `PF8521`), and `None` at any other end. Which
    /// they are depends on the radius: short of the middle of the corner's fill the cut goes
    /// over the two parts beside the cusp's patch, past it over the third part too. So they are
    /// read from the round itself, before any cut is made: from rail 0's face, each next face
    /// is across the edge that meets the round between its rails, the one nearest where the cut
    /// came in, until rail 1's face, which no further edge leaves.
    fn past_cusp(
        &self,
        surface: &Surface,
        re: &Extent2d,
        rails: &[FaceRail; 2],
        end: usize,
        chain: &Chain,
        budget: &mut Budget,
    ) -> Result<Option<Chain>, GeomError> {
        let supports = self.run.faces();
        let (&[first, ..], &[.., last]) = (chain.faces(), chain.faces()) else {
            return Ok(None);
        };
        let ends = self.run.along(self.body).and_then(|e| e.ends(self.body));
        let at_cusp = ends.is_ok_and(|ends| {
            ends.into_iter().any(|v| {
                crate::corner::cusp_patch(self.body, v, supports).is_some_and(|f| {
                    crate::corner::one_between(self.body, f, first, supports).is_some()
                })
            })
        });
        if !at_cusp {
            return Ok(None);
        }
        let [r0, r1] = rails;
        let q = [r0.end_point(end), r1.end_point(end)];
        let (mut faces, mut edges) = (vec![first], Vec::new());
        let (mut face, mut from) = (first, q[0]);
        loop {
            budget.charge(1)?;
            let refused = GeomError::Crossing {
                edge: self.lead(),
                other: chain.head.1,
            };
            let mut next: Option<(f64, Point3, EdgeId, FaceId)> = None;
            for u in self.body.face(face).ok_or(refused)?.uses() {
                let x = u.edge();
                let Some(onto) = x.fins().map(|f| f.face).find(|&f| f != face) else {
                    continue;
                };
                if edges.contains(&x.id()) || supports.contains(&onto) {
                    continue;
                }
                let read = self.crossed(x.id(), q)?;
                let Some((t, p)) = read.nearest(self, surface, re, (from, None), budget)? else {
                    continue;
                };
                if !read.interval.contains_value(t, 0.0) || !self.between(p, rails, budget)? {
                    continue;
                }
                let d = (p - from).length();
                if next.is_none_or(|n| d < n.0) {
                    next = Some((d, p, x.id(), onto));
                }
            }
            let Some((_, p, x, onto)) = next else { break };
            edges.push(x);
            faces.push(onto);
            (face, from) = (onto, p);
        }
        if face != last {
            return Err(GeomError::Crossing {
                edge: self.lead(),
                other: edges.last().copied().unwrap_or(chain.head.1),
            });
        }
        Ok(Chain::of(&faces, &edges))
    }

    /// Where two end faces `faces` (in the supports' order) meeting along `x` are one wall
    /// held as two faces (the pin's `wall_in_two_faces`, #25596 for SolidCraft #24512; the
    /// T-4956 housing's round ending where a ball runs on smoothly past its side edge): `x`'s
    /// parameter at the corner's vertex and the end `q` of the rail that ends on the second
    /// face, where that edge then meets the round; `None` where they are not.
    ///
    /// They are such a wall where, as the pin reads its corner: four edges meet at the vertex;
    /// one rail leaves its support onto the wall face across a tangent seam (the pin's seam
    /// side); the two faces meet tangentially at the vertex along `x`
    /// ([`crate::corner::tangent_at`], the pin's `check_tangential_edgeuse_at_vertex`); and
    /// the wall face's surface, continued, holds the whole of the other rail's side edge
    /// ([`Ctx::continued_holds`], the pin's `continued_face_holds_edge`). The pin then
    /// closes the corner by the seam as on one face, the end cut on that surface from the seam
    /// to the other side edge; here `x`'s crossing at that rail's end leaves the second face
    /// whole ([`Ctx::round_cuts`], row `BL14j`), the same one cut. A tangency read refused
    /// (the pin's retry, `NoFoot` read as not tangent) answers no wall, the end refused as
    /// before.
    fn wall_in_two_faces(
        &self,
        faces: [FaceId; 2],
        x: EdgeId,
        q: [Point3; 2],
        budget: &mut Budget,
    ) -> Result<Option<(f64, Point3)>, GeomError> {
        let body = self.body;
        let (Some(xe), Some(ends)) = (body.edge(x), self.run.pieces().ends(body)) else {
            return Ok(None);
        };
        let Some(v) = xe.ends().into_iter().find(|w| ends.contains(w)) else {
            return Ok(None);
        };
        if body.vertex(v).map_or(0, |w| w.edges().count()) != 4 {
            return Ok(None);
        }
        let scx_brep::EdgeShape::Curve { interval, .. } = xe.shape() else {
            return Ok(None);
        };
        let t = if xe.start().id() == v {
            interval.min()
        } else {
            interval.max()
        };
        let tangent = |y: EdgeId, budget: &mut Budget| match crate::corner::tangent_at(
            body, y, v, budget, self.stop,
        ) {
            Ok(r) => Ok(r.retried.is_none() && r.value),
            Err(crate::TraceError::Exhausted(x)) => Err(GeomError::Exhausted(x)),
            Err(crate::TraceError::Stopped) => Err(GeomError::Stopped),
            Err(_) => Ok(false),
        };
        if !tangent(x, budget)? {
            return Ok(None);
        }
        let ([f0, f1], [s0, s1], [q0, q1]) = (faces, self.run.faces(), q);
        // the wall face, its rail's support, the other face, its rail's support and end
        for (wall, own, beyond, other, at) in [(f0, s0, f1, s1, q1), (f1, s1, f0, s0, q0)] {
            let (Some(seam), Some(side)) = (
                crate::corner::shared_edge(body, own, wall),
                crate::corner::shared_edge(body, other, beyond),
            ) else {
                continue;
            };
            if tangent(seam, budget)? && self.continued_holds(wall, side, budget)? {
                return Ok(Some((t, at)));
            }
        }
        Ok(None)
    }

    /// Whether the surface of face `f`, continued, holds the whole of edge `y` (the pin's
    /// `continued_face_holds_edge`: the face's surface continued as itself, a cylinder, cone,
    /// sphere or torus as that kind and any other over its own domain, its coincidence check of
    /// the edge there).
    ///
    /// A NURBS face proved within the approximation tolerance of an analytic surface over its
    /// uv box ([`scx_surface::recognize`]'s certificate, as the run-out reads a net that is a
    /// plane continued) is read as that surface, continued as itself; any other surface is read
    /// over its uv box grown to the edge's feet. The edge lies on it where [`curve_on_surface`]
    /// finds it on the surface over the whole of its interval (proved, or every event isolated
    /// near): an exact answer, not the pin's sampled one. The T-4956 ball is a rational net
    /// that is a sphere; the side edge it holds is a circle on the net's own rim, where the
    /// net's isolation does not decide, and on the sphere it is a closed form.
    ///
    /// [`curve_on_surface`]: scx_surface::curve_on_surface
    fn continued_holds(
        &self,
        f: FaceId,
        y: EdgeId,
        budget: &mut Budget,
    ) -> Result<bool, GeomError> {
        let body = self.body;
        let (Some(face), Some(side)) = (body.face(f), body.edge(y)) else {
            return Ok(false);
        };
        // an edge of the face itself lies on it
        if side.fins().any(|fin| fin.face == f) {
            return Ok(true);
        }
        let scx_brep::EdgeShape::Curve { curve, interval } = side.shape() else {
            return Ok(false);
        };
        let Some(uv_box) = face.uv_box() else {
            return Ok(false);
        };
        let lift = |e: SurfaceError| match e {
            SurfaceError::Exhausted(x) => Err(GeomError::Exhausted(x)),
            SurfaceError::Stopped => Err(GeomError::Stopped),
            _ => Ok(false),
        };
        let own = face.surface();
        let recognized = match (own, Accuracy::new(body.resolution().approx())) {
            (Surface::Nurbs(_), Some(acc)) => {
                match scx_surface::recognize(own, &uv_box, acc, budget, self.stop) {
                    Ok(Some(r)) if r.deviation <= acc.length() => Some(r.surface),
                    Ok(_) => None,
                    Err(e) => return lift(e),
                }
            }
            _ => None,
        };
        let mut hull = scx_num::extent2d::Hull2d::EMPTY;
        let s = if let Some(r) = &recognized {
            r
        } else {
            hull.add_extent(uv_box);
            own
        };
        // the edge's feet at its ends and between: the box the check reads over, grown by
        // an eighth of itself so no foot lies on its side
        let (lo, hi) = (interval.min(), interval.max());
        for i in 0..=8_u32 {
            let t = lo + (hi - lo) * f64::from(i) / 8.0;
            match s.invert(curve.point(t), None, None, budget, self.stop) {
                Ok(foot) => hull.add(foot.into_foot().at),
                Err(e) => return lift(e),
            }
        }
        let Some(over) = hull
            .finish()
            .and_then(|b| b.expanded_vec(Vec2::new(0.125 * b.size().x, 0.125 * b.size().y)))
        else {
            return Ok(false);
        };
        let mut pieces = match scx_surface::curve_on_surface(
            curve,
            interval,
            s,
            &over,
            body.resolution(),
            budget,
            self.stop,
        ) {
            Ok(scx_surface::OnSurface::Proved(p) | scx_surface::OnSurface::Isolated(p)) => p,
            Ok(scx_surface::OnSurface::Leaves(_)) => return Ok(false),
            Err(SurfaceError::Undecided { .. }) => {
                let res = body.resolution();
                let stop = self.stop;
                return match crate::free_cap::stands_off((curve, interval), s, res, budget, stop) {
                    Ok(true) => Ok(false),
                    Err(SurfaceError::Exhausted(x)) => Err(GeomError::Exhausted(x)),
                    Err(SurfaceError::Stopped) => Err(GeomError::Stopped),
                    Ok(false) | Err(_) => Err(GeomError::HoldUndecided { face: f, edge: y }),
                };
            }
            Err(e) => return lift(e),
        };
        // the whole interval, in one piece or touching pieces
        pieces.sort_by(|a, b| a.min().total_cmp(&b.min()));
        let mut reached = lo;
        for p in &pieces {
            if p.min() > reached {
                return Ok(false);
            }
            reached = reached.max(p.max());
        }
        Ok(reached >= hi)
    }

    /// The `u` to which [`Ctx::round_cuts`]'s grown search runs on along the spine past the
    /// rails' end `end`, toward the end chain `along` (row `PF2359`), for a round whose `u` runs
    /// along the spine: a plane (a chamfer between planes, its rails the lines `v = const`), and
    /// a cylinder, a cone or a torus turned about its axis (a blend round an arc, row `PF9234`).
    /// The search box ends a pad past the rails' ends, a share of their own length, so where
    /// the chain's shared edges lie farther along the spine, their crossing with the round is
    /// outside the box however wide it grows across: the octahedron's upper chamfer
    /// `x + z = 8` ends on the equator chamfers `x ± y = 8` and crosses their ridge at
    /// `(8, 0, 0)`, `2 sqrt 2` past its rails' ends along the spine; and a blend round a cove's
    /// last 0.2 rad crosses a slope's edge 0.08 past them, which it reached only while its other
    /// end ran on and made the rails longer. The reach is the chain's
    /// own: the `u` of the corners of the edges' boxes (each edge over its own interval), the
    /// farthest toward the end, on a turned round within half a turn of the rails' end. `None`
    /// where none lies past the rails' ends, and for a round
    /// of another kind: a net is run on past such an end before it is built ([`ready`]'s
    /// `ahead`, the pin's trace past the end), so its own domain holds the crossing.
    fn toward_chain(
        &self,
        surface: &Surface,
        re: &Extent2d,
        rails: &[FaceRail; 2],
        end: usize,
        along: &[Crossed],
    ) -> Option<f64> {
        // by the rule before D166 a plane alone
        if !(self.run.stops() || matches!(surface, Surface::Plane(_))) {
            return None;
        }
        let at = |r: &FaceRail, k: usize| {
            let o = r.over();
            if k == 0 { o.min() } else { o.max() }
        };
        // the rails' `u` at this end and at the other: which side of `u` is the end's
        let [[o0, e0], [o1, e1]] = rails
            .each_ref()
            .map(|r| [1 - end, end].map(|k| r.on_blend().point(at(r, k)).x));
        if e0 + e1 == o0 + o1 {
            return None;
        }
        let high = e0 + e1 > o0 + o1;
        // a point's `u`: along a plane a length, round an arc its foot's, on the turn nearest the
        // rails' end (the chart is no even share of the turn)
        let round = |foot: scx_num::invert::Inversion<Point2>| {
            let at = foot.into_foot().at;
            nearest_turn(surface, at, Point2::new(0.5 * (e0 + e1), at.y)).x
        };
        let u_of = |p: Point3| match surface {
            Surface::Plane(pl) => Some((p - pl.frame().origin()).dot(*pl.frame().x())),
            Surface::Cylinder(c) => Some(round(c.invert(p, None))),
            Surface::Cone(c) => Some(round(c.invert(p, None))),
            Surface::Torus(t) => Some(round(t.invert(p, None))),
            _ => None,
        };
        let mut far: Option<f64> = None;
        for a in along {
            let b = a.curve.enclose_over(a.interval.min(), a.interval.max());
            for cx in [b.x.lo, b.x.hi] {
                for cy in [b.y.lo, b.y.hi] {
                    for cz in [b.z.lo, b.z.hi] {
                        let u = u_of(Point3::new(cx, cy, cz))?;
                        far = Some(far.map_or(u, |m| if high { m.max(u) } else { m.min(u) }));
                    }
                }
            }
        }
        // on a turned round past it as the box goes past the rails' ends: a crossing may lie at that
        // corner itself, and its `u` is read off an inverse, not a product
        let past = match (surface, re.x_interval()) {
            (Surface::Plane(_), _) => 0.0,
            (_, x) if high => (x.max() - e0.max(e1)).max(0.0),
            (_, x) => (e0.min(e1) - x.min()).max(0.0),
        };
        far.filter(|&u| if high { u > e0.max(e1) } else { u < e0.min(e1) })
            .map(|u| if high { u + past } else { u - past })
    }

    /// Crossing `p` of the end faces' shared edge `a` (between `faces`) with the round
    /// `surface`, placed at the three surfaces' common point ([`Implicit::common_point`]):
    /// the pin's `place_on_three_surfaces` (#3062). Where the round crosses the edge at a
    /// grazing angle, the edge's curve (a fit, within its recorded accuracy of the faces'
    /// true crease) fixes the crossing along the edge only to that accuracy over the angle's
    /// sine, and the round's cut on each face comes within the zone of the other face at a
    /// different point: the cuts then do not meet at `p`. The common point is taken where
    /// it lies on the edge to within the edge's recorded accuracy (`reach` for an edge with
    /// none), so the edge, re-ended there, still holds its vertex; the pin takes it where
    /// it has moved within its vertex's tolerance. Where a surface has no implicit form (a net,
    /// a blend), it is solved on their tangent planes ([`crate::common_foot`]), beside an
    /// edge that records an accuracy only; the pin leaves `p` there. Else, and where the solve
    /// does not settle or its answer is not proved the only one as near, `p` as it was (the pin's too). Decided
    /// from the geometry, not a second try: the crossing is the edge's either way.
    #[allow(clippy::too_many_arguments)]
    fn on_three(
        &self,
        surface: &Surface,
        faces: [FaceId; 2],
        a: &Crossed,
        p: Point3,
        reach: f64,
        budget: &mut Budget,
    ) -> Result<Point3, GeomError> {
        let [Some(s0), Some(s1)] = faces.map(|f| self.body.face(f).map(scx_brep::Face::surface))
        else {
            return Ok(p);
        };
        let recorded = self
            .body
            .edge(a.x)
            .and_then(scx_brep::Edge::accuracy)
            .map(|r| r.acc.length().mm());
        let within = recorded.map_or(reach, |r| r.max(reach));
        let forms = [surface, s0, s1].map(Implicit::of);
        let c = if let [Some(round), Some(f0), Some(f1)] = &forms {
            Implicit::common_point([round, f0, f1], p)
        } else if let Some(off) = recorded {
            // perf: PF9673: at an end between two faces with a net or a blend among them, and
            // only on an edge that records how far it stands off its faces, three inversions a
            // step, three to five steps, then one enclosure of each surface's partials and
            // boxes over all the rest of each net's parameters
            crate::common_foot::common_foot(
                [surface, s0, s1],
                p,
                (off, self.tol),
                budget,
                self.stop,
            )?
        } else {
            None
        };
        let Some(c) = c.filter(|c| *c != p) else {
            return Ok(p);
        };
        let off = match a.curve.invert_within(c, Some(&a.wide), budget, self.stop) {
            Ok(i) => i.foot().distance,
            Err(CurveError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(GeomError::Stopped),
            Err(_) => return Ok(p),
        };
        Ok(if off <= within { c } else { p })
    }

    /// Edge `x`'s end away from the round's edge (0 its start) and that vertex, where `x` has
    /// one end on it.
    fn far_end(&self, x: EdgeId) -> Option<(usize, VertexId)> {
        let ours = self.run.pieces().ends(self.body)?;
        match self.body.edge(x)?.ends() {
            [a, b] if ours.contains(&a) && !ours.contains(&b) => Some((1, b)),
            [a, b] if ours.contains(&b) && !ours.contains(&a) => Some((0, a)),
            _ => None,
        }
    }

    /// `chain` with its `i`th edge, which ends at `w`, replaced by the faces round `w` between
    /// the edge's two faces and the edges between them in turn (row `PF1003`,
    /// [`crate::corner::faces_round`]); `None` where `w` has no such walk or a face would be
    /// met twice, or where `w` is a corner of the plan's own (row `PF2326`: another asked
    /// edge's blend ends there, so the faces round it are not the body's).
    fn round_far(&self, chain: &Chain, i: usize, w: VertexId) -> Option<Chain> {
        if self.busy.contains(&w) {
            return None;
        }
        let x = *chain.edges().get(i)?;
        let (f, g) = (*chain.faces().get(i)?, *chain.faces().get(i + 1)?);
        let mut others: Vec<EdgeId> = self
            .body
            .vertex(w)?
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&o| o != x)
            .collect();
        others.sort_unstable();
        others.dedup();
        let (path, _) = crate::corner::faces_round(self.body, &others, [f, g])?;
        if path.iter().any(|p| chain.faces().contains(p)) {
            return None;
        }
        // the edge at `w` between each next two faces of the walk, `f` first and `g` last
        let walk: Vec<FaceId> = core::iter::once(f)
            .chain(path.iter().copied())
            .chain(core::iter::once(g))
            .collect();
        let mut between = Vec::with_capacity(walk.len() - 1);
        for pair in walk.windows(2) {
            let &[a, b] = pair else { return None };
            let mut on = others.iter().filter(|&&o| {
                self.body.edge(o).is_some_and(|e| {
                    let fs: Vec<FaceId> = e.fins().map(|fin| fin.face).collect();
                    fs.len() == 2 && fs.contains(&a) && fs.contains(&b)
                })
            });
            let (Some(&o), None) = (on.next(), on.next()) else {
                return None;
            };
            between.push(o);
        }
        let faces: Vec<FaceId> = chain
            .faces()
            .get(..i)?
            .iter()
            .copied()
            .chain(walk)
            .chain(chain.faces().get(i + 2..)?.iter().copied())
            .collect();
        let edges: Vec<EdgeId> = chain
            .edges()
            .get(..i)?
            .iter()
            .copied()
            .chain(between)
            .chain(chain.edges().get(i + 1..)?.iter().copied())
            .collect();
        Chain::of(&faces, &edges)
    }

    /// Whether no one of `cuts`, which meet past a rail, crosses a rail's kept
    /// run off that rail's end (row `PF820`): a cut lies on its face's surface, so it crosses
    /// the rail only where the rail meets that surface. A crossing that is not settled is not
    /// clear.
    fn clear_of_rails(
        &self,
        cuts: &[(FaceId, Rib)],
        rails: &[FaceRail; 2],
        end: usize,
        budget: &mut Budget,
    ) -> Result<bool, GeomError> {
        let reach = self.rib_reach();
        let surface = |f: FaceId| self.body.face(f).map(scx_brep::Face::surface);
        for rail in rails {
            let l = rail.end_point(end);
            for (f, rib) in cuts {
                // a cut on another face of the rail's own surface (its support split at the
                // vertex, row `PF2326`) is the round's contact with that surface, the rail's
                // own curve run on: every point of it meets the surface, so it is clear
                // where it runs on along the rail's curve off the kept run instead
                if *f != rail.face() && surface(*f).is_some() && surface(*f) == surface(rail.face())
                {
                    if !self.runs_on_rail(rail, rib, l, budget)? {
                        return Ok(false);
                    }
                    continue;
                }
                let Some(hits) = self.meets(rail.curve(), rail.over(), *f, budget)? else {
                    return Ok(false);
                };
                for h in hits {
                    let point = match h {
                        CurveSurfaceHit::Point { point, .. } => point,
                        // the rail runs along the cut's surface there, as a round as wide as
                        // its wall ends along the wall's far edge, on the face across it: the
                        // cut, on that surface too, is clear where the two are proved to come
                        // near each other at the rail's end alone (row `PF7063`)
                        // perf: one search of the cut against the rail's stretch
                        CurveSurfaceHit::Overlap { t } => {
                            let (run, cut) = (rail.curve(), rib.curve());
                            match run.meets_only_at(
                                t,
                                cut,
                                rib.over(),
                                reach,
                                l,
                                2.0 * reach,
                                self.stop,
                            ) {
                                Ok(true) => continue,
                                Ok(false) => return Ok(false),
                                Err(_) => return Err(GeomError::Stopped),
                            }
                        }
                    };
                    if (point - l).length() <= reach {
                        continue;
                    }
                    match rib
                        .curve()
                        .invert_within(point, Some(&rib.over()), budget, self.stop)
                    {
                        Ok(scx_curve::Inversion::Inside(x)) if x.distance <= reach => {
                            return Ok(false);
                        }
                        Ok(_) => {}
                        Err(CurveError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
                        Err(CurveError::Stopped) => return Err(GeomError::Stopped),
                        Err(_) => return Ok(false),
                    }
                }
            }
        }
        Ok(true)
    }

    /// Whether the cut `rib`, on the surface of `rail`'s support, is the rail's own curve run
    /// on past its end `l` (row `PF2326`): its ends and middle lie on the rail's curve within
    /// the rib's reach, and none but a point at `l` on the rail's kept run. A foot that is
    /// not settled is not.
    fn runs_on_rail(
        &self,
        rail: &FaceRail,
        rib: &Rib,
        l: Point3,
        budget: &mut Budget,
    ) -> Result<bool, GeomError> {
        let reach = self.rib_reach();
        let over = rib.over();
        for t in [over.min(), over.mid(), over.max()] {
            let p = rib.curve().point(t);
            let on = |r: Result<scx_curve::Inversion, CurveError>| match r {
                Ok(i) => Ok(Some(i)),
                Err(CurveError::Exhausted(x)) => Err(GeomError::Exhausted(x)),
                Err(CurveError::Stopped) => Err(GeomError::Stopped),
                Err(_) => Ok(None),
            };
            let Some(whole) = on(rail.curve().invert_within(p, None, budget, self.stop))? else {
                return Ok(false);
            };
            if whole.foot().distance > reach {
                return Ok(false);
            }
            if (p - l).length() <= reach {
                continue;
            }
            match on(rail
                .curve()
                .invert_within(p, Some(&rail.over()), budget, self.stop))?
            {
                Some(scx_curve::Inversion::Inside(x)) if x.distance <= reach => return Ok(false),
                Some(_) => {}
                None => return Ok(false),
            }
        }
        Ok(true)
    }

    /// End faces' shared edge `x`, ready to cross the round whose rails end at `q` (row
    /// `BL14h`).
    fn crossed(&self, x: EdgeId, q: [Point3; 2]) -> Result<Crossed, GeomError> {
        let e = self.lead();
        let crossing = GeomError::Crossing { edge: e, other: x };
        let shared = self.body.edge(x).ok_or(crossing)?;
        let scx_brep::EdgeShape::Curve { curve, interval } = shared.shape() else {
            return Err(crossing);
        };
        let interval = *interval;
        // the cuts may meet on `x`'s extension past the corner (a concave end): `x` then
        // runs on to `P` (row `BL14j`), so the search reaches as far again each way, within
        // a turn of a closed curve and a bounded curve's domain
        let reach = match curve.domain() {
            ParamDomain::Periodic { period, .. } => interval
                .length()
                .min(0.5 * (period - interval.length()).max(0.0)),
            _ => interval.length(),
        };
        // where `x` runs on smoothly from the round's edge (row PF982, as the pin's End cut by
        // both end faces), the round touches both end faces' surfaces along the corner and
        // crosses `x`'s line on both sides of the vertex. The faces lie past the corner, so the
        // cuts meet there, never behind it
        let [s, t] = shared.ends();
        let ends = self.run.pieces().ends(self.body);
        let smooth = |v: VertexId| {
            let e = self.run.at_vertex(self.body, v);
            ends.is_some_and(|y| y.contains(&v))
                && matches!(crate::chain::runs_on(self.body, e, x, v), Ok(true))
        };
        let mut back = if smooth(s) { 0.0 } else { reach };
        let mut on = if smooth(t) { 0.0 } else { reach };
        // a wide blend's end meets a short `x`'s line farther before the corner than `x` is long
        let mut side = MeetsAt::Untold;
        for (v, end, past) in [(s, interval.min(), &mut back), (t, interval.max(), &mut on)] {
            if !ends.is_some_and(|y| y.contains(&v)) {
                continue;
            }
            side = if smooth(v) {
                MeetsAt::Past
            } else {
                self.meets_at(x, v, q)
            };
            if let MeetsAt::Before(d) = side
                && matches!(curve, Curve::Line(_) | Curve::Nurbs(_))
            {
                let speed = curve.jet::<1>(end, Approach::Above).d[0].length();
                if speed > 0.0 {
                    *past = past.max(BEFORE_SPARE * d / speed);
                }
            }
        }
        // an `x` that stops short of the corner, a fill ending on both of its faces carried on (row
        // PF14242), meets the round past its own end, farther off than it is long where it is short
        let away = ends.is_some_and(|ends| !shared.ends().iter().any(|w| ends.contains(w)));
        if away
            && crate::flat::line_of(curve, interval, self.tol).is_some()
            && let Some(along) = ends
                .map(|[v, _]| (self.run.at_vertex(self.body, v), v))
                .and_then(|(e, v)| crate::runout::leaving(self.body, e, v))
        {
            for (w, end, past) in [(s, interval.min(), &mut back), (t, interval.max(), &mut on)] {
                let Some((d, _)) = flat_along(self.body, along, x, w, q, self.tol) else {
                    continue;
                };
                let speed = curve.jet::<1>(end, Approach::Above).d[0].length();
                if d < 0.0 && speed > 0.0 {
                    *past = past.max(BEFORE_SPARE * -d / speed);
                }
            }
        }
        let mut wide =
            Extent1d::new(interval.min() - back, interval.max() + on).unwrap_or(interval);
        // a NURBS `x` runs on past its knots as its end pieces, as the end faces do past
        // theirs ([`Ctx::end_box`]) and as the pin extends the edge (row `PT11h`)
        let mut curve = curve.clone();
        if let ParamDomain::Bounded(d) = curve.domain() {
            match &curve {
                Curve::Nurbs(n) if wide.min() < d.min() || wide.max() > d.max() => {
                    match n.extended(wide).ok() {
                        Some(n) => curve = Curve::Nurbs(Arc::new(n)),
                        None => wide = wide.intersect(d).unwrap_or(interval),
                    }
                }
                _ => wide = wide.intersect(d).unwrap_or(interval),
            }
        }
        // where `x` is `away` from the corner (a rail run past its end face onto the face
        // beyond, row `BL7n-b`) the crossing is on `x` itself, which bounds both faces
        // there, or past its far end by less than the round's width: beside a concave round
        // the face beyond runs on over the round's end (row `BL16-cove`)
        let tips = [shared.start().point(), shared.end().point()];
        Ok(Crossed {
            x,
            curve,
            wide,
            interval,
            away,
            tips,
            rails: q,
            slack: (q[1] - q[0]).length(),
            along: match self.run.blend().spine().single() {
                Some(Curve::Line(l)) if away => l.direction().normalized().map(Vec3::from),
                _ => None,
            },
            side,
        })
    }

    /// Which side of the corner `v` the line of the end faces' shared edge `x` meets the flat on
    /// that holds both rails' ends `q` and runs along the blended edge (row `PF10625`).
    ///
    /// A chamfer of one section is that flat, and a round's arc lies between it and the corner: a
    /// straight `x`'s line meets either one on that side, no farther off. For an `x` that bends, or
    /// a blend along a bent edge, the tangents at `v` prove no side: they choose how far to look and
    /// whether the faces past `x`'s far vertex are asked, and any end is still checked as made.
    fn meets_at(&self, x: EdgeId, v: VertexId, q: [Point3; 2]) -> MeetsAt {
        let e = self.run.at_vertex(self.body, v);
        match to_flat(self.body, e, x, v, q, self.tol) {
            Some((d, _)) if d < 0.0 => MeetsAt::Before(-d),
            Some(_) => MeetsAt::Past,
            None => MeetsAt::Untold,
        }
    }

    /// The piece of the round `surface` (over `re`) cut by end face `f` that passes through
    /// both points `p`, over the run between them, with its pcurves on the round and on the
    /// face.
    #[allow(clippy::too_many_arguments)]
    fn cut_between(
        &self,
        surface: &Surface,
        re: &Extent2d,
        f: FaceId,
        p: [Point3; 2],
        on: OnFace,
        at: Option<VertexId>,
        march: March,
        budget: &mut Budget,
    ) -> Result<Rib, GeomError> {
        let general = GeomError::RibNeedsGeneral {
            edge: self.lead(),
            face: f,
        };
        let face = self.body.face(f).ok_or(general)?;
        let raw = face.uv_box().ok_or(general)?;
        let met = self.rails_meet(surface, re, face.surface(), p, budget)?;
        let reach = self.rib_reach();
        let end = self.end_box(f, face.surface(), raw, [p, met], at, reach, budget)?;
        // an end face the blend uncovers more of: the rib may stand past the face's old box
        // between rail ends that lie in it (row PF6102), so both the cut and the march run in
        // the box taken past it
        // perf: PF6102: at a convex blend's curved end between concave side edges only, up to 24
        // boxes of the end face and a cut over the wider box: a ball's four analytic ends cost
        // 0.020 G more, 2.1 times the whole chamfer before (its nets were refused); where a net
        // is run on, its extension and the proofs of it besides
        let wide = match at {
            Some(v) if self.uncovers(f, v, p, budget)? => {
                let with = end.as_ref().and_then(|b| b.grown).map(|g| g.over);
                self.uncovered_box((surface, re), (face.surface(), with), raw, p, budget)?
            }
            _ => None,
        };
        let (wide, continued) = match wide {
            Some((w, continued)) => (Some(w), continued),
            None => (None, None),
        };
        let end = match wide {
            Some(w) => Some(widened(w, continued, end)),
            None => end,
        };
        // a face the cut runs past takes on its continued surface: an edge of it at the
        // round's end vertex that a rail end lies past the far end of cannot be re-ended
        // there, which is known before the cut
        if let Some(v) = at
            && end.as_ref().is_some_and(|b| b.grown.is_some())
        {
            self.reaches_past(f, v, p, budget)?;
        }
        // a rail end off a bounded end surface's domain: the rib is cut on the face's continued
        // surface, and marched there where the cut gives none, as on an unbounded one
        let past = end
            .as_ref()
            .filter(|b| b.off)
            .map(|b| (b.surface.clone(), b.grown));
        // a net run on for the rib is marched on as it was run on, within `wide`
        let ran = end
            .as_ref()
            .filter(|b| b.grown.is_some_and(|g| g.run_on))
            .map(|b| (b.surface.clone(), b.grown));
        let ran = ran.as_ref().map(|(s, g)| (s.as_ref(), *g));
        let net = matches!(surface, Surface::Nurbs(_));
        // a run-on past material it takes off within the zone (row PF4137): its rib runs from
        // the touch along the rail line to where the cut leaves it, then on the cut
        // ([`crate::rib_march::between_touching`]), decided here from the plan's reading of
        // the vertex before any cut; the cut through both rail ends is not that rib
        let touch = if net || crate::rib_march::contact_order(self.run.blend()) != Some(2) {
            None
        } else {
            // a fin within half the accuracy the cut closes across (its rib stands off the fin
            // by the fin's depth and its own sag, together within the accuracy, row PF4046,
            // [`Self::marched_rib`]); deeper, up to the zone, the rib turns its corner where the
            // cut meets the rail line again
            self.run_on_fin(at, f, budget)?
                .filter(|fin| fin.depth > 0.5 * self.res.approx().mm())
                .map(|fin| Touch {
                    depth: fin.depth,
                    length: fin.length,
                })
        };
        if let Some(touch) = touch {
            let past = past.as_ref().map(|(s, g)| (s.as_ref(), *g));
            return self
                .marched_rib(
                    surface,
                    re,
                    f,
                    p,
                    on,
                    march,
                    past,
                    Some(touch),
                    at,
                    wide,
                    budget,
                )?
                .ok_or_else(|| GeomError::RibTrace {
                    edge: self.lead(),
                    face: f,
                    cause: SsiError::Untraced { at: p[0] },
                });
        }
        // A rib there with one rail end a tangent end is marched before any cut, whatever the
        // surfaces are written as (row PF7162): it leaves that end round a knee as tight as the
        // angle, which the trace keeps whole or stalls before, and which the march from the
        // other end closes on
        let marched = match &past {
            None => false,
            Some((s, _)) => {
                let fs = s.as_ref().unwrap_or_else(|| face.surface());
                self.rib_feet(surface, re, fs, p, budget)?
                    .and_then(|(dom, ends)| {
                        let tol = self.res.approx().mm();
                        crate::rib_march::tangent_end(surface, fs, dom, ends, tol)
                    })
                    .is_some()
            }
        };
        if let Some((s, g)) = past.as_ref().filter(|_| marched) {
            let (edge, face) = (self.lead(), f);
            let past = Some((s.as_ref(), *g));
            return self
                .marched_rib(surface, re, f, p, on, march, past, None, at, wide, budget)?
                .ok_or(GeomError::RibTrace {
                    edge,
                    face,
                    cause: SsiError::Untraced { at: p[0] },
                });
        }
        // a tangent end's rib is solved from that end outward and never intersected into it
        // (the pin's `calc_fillet_int_side_face`, WR-600; row PF4272): decided from the rail
        // ends' feet before any cut, so the general intersector's trace, which cannot certify
        // a cut through a touch, is not paid first. A closed form's cut still stands first,
        // and where the march does not close on the rib the general intersector takes it
        // So is a rib between two near-tangent ends of one cut (row PF7001): the
        // trace between two such crossings a hair apart took 12 to 42 s and up to 4.9 GB
        let touch = past.is_none() && self.at_tangent_end(surface, re, f, p, budget)?;
        if touch {
            match self.cut_through(surface, re, f, p, end.as_ref(), false, budget) {
                Err(GeomError::RibNeedsGeneral { .. }) => {}
                found => return found,
            }
            if let Some(rib) =
                self.marched_rib(surface, re, f, p, on, march, ran, None, at, wide, budget)?
            {
                return Ok(rib);
            }
        }
        match self.cut_through(surface, re, f, p, end.as_ref(), true, budget) {
            // perf: SD293 (PF2559): the general intersector's trace that comes back loose
            // (the cone wall's single ruling round ending on the tangent torus) is paid
            // before the march replaces it, 66 ms of the op's 0.27 s at r 1.1 (its refit no
            // longer, `intersect_within`); the op is 2.6-3.3x the pin's at r 1.0-1.3. A tangent
            // end that touches is marched before the trace (above, PF4272)
            // A closed form's curve that has no pcurve on a net, or none that holds, gives no rib
            // either
            Err(
                refused @ (GeomError::RibNeedsGeneral { .. }
                | GeomError::RibTrace { .. }
                | GeomError::Pcurve {
                    cause: PcurveError::NoClosedForm { .. } | PcurveError::Inexact { .. },
                    ..
                }),
            ) if !touch => {
                // row PF13022 (#3751): the same march whether the end surface goes on without end
                // or stops with its net, and whether the round is exact or a net. A procedural
                // end surface, whose patches the general intersector does not read, comes here
                // too (row PF5807).
                // perf: PF13022: an exact round's rib on a continued net is traced before it is
                // marched (it was marched at once), so that a cut the trace certifies is kept
                let ran = past.as_ref().map_or(ran, |(s, g)| Some((s.as_ref(), *g)));
                self.marched_rib(surface, re, f, p, on, march, ran, None, at, wide, budget)?
                    .ok_or(refused)
            }
            found => found,
        }
    }

    /// A rib's march: to the part's approximation accuracy, owing [`Owed::RibTrace`] (or
    /// [`Owed::RibTangentEnd`] from a tangent end).
    fn march(&self) -> March {
        March {
            tol: self.res.approx().mm(),
            owed: None,
        }
    }

    /// A crest's ribs' march (row `LP1-NG4`): to a hundredth of [`Self::march`]. The crest's
    /// cap sits where the end face's edge dips away from the rail, and at the part's accuracy
    /// its ribs stray enough for the cap to miss its neighbours by more than the insert joins.
    /// Owed [`Owed::CrestMarch`] (PF526).
    fn crest_march(&self) -> March {
        March {
            tol: self.res.approx().mm() / 100.0,
            owed: Some(Owed::CrestMarch),
        }
    }

    /// Row PF5970: each rail's end at `end` and the matching end of `rib`, the cut of the
    /// round by an end face, moved to where the two meet on the round: the rail's pcurve
    /// there (on a net, an iso row of the net) crosses the rib's, so the rail, the rib and
    /// the vertex they share are one point by construction (nets and exact rounds alike).
    /// The cut is solved through the rails' ends ([`Self::round_cut`]), each rib end the foot
    /// of a rail's end on the cut, and a rail on a net is its row, which stands off its
    /// support by the net's bound: where the end face meets the rail at a shallow angle the
    /// cut passes the row's end that far off and the foot lies along it (`case_32`'s groove
    /// tip, d 0.2: 3.65e-6, where the end face's boundary then doubles back on itself).
    ///
    /// Each rail takes the cut's end strictly nearer its own, fixed before either moves, one
    /// end to each; a tie, or both rails nearer one end, moves nothing. The meeting is taken
    /// only as [`ends_meet`] proves it: a crossing resolved to the chart's zero, on every
    /// curve and pcurve as it stands (no curve is run on past its domain), each end's run to
    /// it certified within the rib's reach along its curve, and the two curves' points there
    /// within the effective zero plus the cut's recorded bound (a rail lies on the blend: a
    /// net's is its row, an exact round's its closed form; its own bound is off its
    /// support, a different lift). Ends already one point (to the effective zero) are left
    /// as they are, as are ends not so proved: those keep the gap they were built with
    /// (within the vertex reach insert reads), and nothing claims they meet.
    ///
    /// A rail's and a cut's recorded evidence covers the span it was proved over. A rail
    /// grown past that span keeps its lift only where the lift is exact; otherwise it is
    /// dropped onto its support again over the new span ([`lift_over`]) and its ends stay
    /// where that drop is not proved. A cut whose evidence is a recorded bound is not grown
    /// at all (its trace's certificate is over its traced span); an exact cut may be.
    ///
    /// # Errors
    ///
    /// [`GeomError::Exhausted`] and [`GeomError::Stopped`] from a rail's drop.
    fn rails_meet_rib(
        &self,
        rails: &mut [FaceRail; 2],
        end: usize,
        mut rib: Rib,
        budget: &mut Budget,
    ) -> Result<Rib, GeomError> {
        let reach = self.rib_reach();
        // each rail's end of the cut, fixed from the cut as traced before either moves: the
        // strictly nearer to it, one end to each rail; a tie leaves both as they are, so
        // reversing the cut's parameter cannot turn one rail's edit into a skip
        let ends = [rib.over.min(), rib.over.max()];
        let picks = rails.each_ref().map(|r| {
            let p = r.end_point(end);
            let near = ends.map(|s| (rib.curve.point(s) - p).length());
            (near[0] != near[1]).then_some(near[1] < near[0])
        });
        let [Some(a), Some(b)] = picks else {
            return Ok(rib);
        };
        if a == b {
            return Ok(rib);
        }
        // the cut stands off the blend and its face by its recorded bound, proved over its
        // traced span; a cut with none is exact there and over its whole curve
        let rib_off = rib
            .stands
            .map_or(0.0, Length::mm)
            .max(rib.sampled.as_ref().map_or(0.0, |r| r.acc.length().mm()));
        let rib_exact = rib.stands.is_none() && rib.sampled.is_none() && rib.standoff.is_none();
        for (rail, at_max) in rails.iter_mut().zip([a, b]) {
            let t0 = if end == 0 {
                rail.over.min()
            } else {
                rail.over.max()
            };
            let p = rail.end_point(end);
            let s0 = if at_max { ends[1] } else { ends[0] };
            // ends one point already are left as they are
            if (rib.curve.point(s0) - p).length() <= zero_at(p) {
                continue;
            }
            let gap = zero_at(p) + rib_off;
            let rib_lifts: Vec<&Curve2> = rib.on_face.iter().collect();
            let Some((t, s)) = ends_meet(
                &Leg {
                    curve: &rail.curve,
                    on_blend: &rail.on_blend,
                    lifts: &[],
                    from: t0,
                },
                &Leg {
                    curve: &rib.curve,
                    on_blend: &rib.on_blend,
                    lifts: &rib_lifts,
                    from: s0,
                },
                reach,
                gap,
            ) else {
                continue;
            };
            let over = if end == 0 {
                Extent1d::new(t, rail.over.max())
            } else {
                Extent1d::new(rail.over.min(), t)
            };
            let ribs = if at_max {
                Extent1d::new(rib.over.min(), s)
            } else {
                Extent1d::new(s, rib.over.max())
            };
            let (Some(over), Some(ribs)) = (
                over.filter(|x| x.length() > 0.0),
                ribs.filter(|x| x.length() > 0.0),
            ) else {
                continue;
            };
            // a cut grown past its traced span would carry its bound past its certificate
            if !rib_exact && !span_within(ribs, rib.over) {
                continue;
            }
            let Some(support) = self.body.face(rail.face).map(scx_brep::Face::surface) else {
                continue;
            };
            let ask = (self.res, self.tol);
            match lift_over(rail, over, support, ask, budget, self.stop)? {
                Lift::Kept => {}
                Lift::Dropped(pc, bound, closed) => {
                    rail.on_support = pc;
                    rail.closed_form = closed;
                    rail.bound = Some(bound);
                }
                Lift::Unproved => continue,
            }
            rail.over = over;
            rib.over = ribs;
        }
        Ok(rib)
    }

    /// How far a rib's end may lie from a rail's end.
    fn rib_reach(&self) -> f64 {
        self.run.one_point(self.tol)
    }

    /// Refuses as [`GeomError::PastFace`] where end face `f`'s cut runs past it and a rail
    /// end `p` lies past the far end of an edge of `f` at the round's end vertex `v` (row
    /// `PT10c`): the edge's re-end at the nearer rail end (insert's, a foot on the edge
    /// before one past it) would leave it no length, as the pin runs it on along the
    /// face's continued surface, which is not built. A rail end on the edge's far vertex is
    /// not past it: the edge lies whole inside the round and insert collapses it (row
    /// `BL33`).
    fn reaches_past(
        &self,
        f: FaceId,
        v: VertexId,
        p: [Point3; 2],
        budget: &mut Budget,
    ) -> Result<(), GeomError> {
        let reach = self.rib_reach();
        let Some(vx) = self.body.vertex(v) else {
            return Ok(());
        };
        for x in vx.edges() {
            // a turned-back rail's side edge goes, so it is not re-ended (row PF7332)
            if self.covers(x.id())
                || self.gone.contains(&Some(x.id()))
                || !x.fins().any(|fin| fin.face == f)
            {
                continue;
            }
            let scx_brep::EdgeShape::Curve { curve, interval } = x.shape() else {
                continue;
            };
            let k = match x.ends() {
                [a, b] if a == v && b == v => continue,
                [a, _] if a == v => 0,
                [_, b] if b == v => 1,
                _ => continue,
            };
            let mut best: Option<(bool, f64, f64)> = None;
            for &q in &p {
                let foot = match curve.invert_within(q, None, budget, self.stop) {
                    Ok(inv) => *inv.foot(),
                    Err(CurveError::Exhausted(e)) => return Err(GeomError::Exhausted(e)),
                    Err(CurveError::Stopped) => return Err(GeomError::Stopped),
                    Err(_) => continue,
                };
                // a rail end off the edge's line says nothing of its ends (row PF14411): its foot
                // on the vertex itself was past it or not by rounding, and hid the other rail's
                if !(foot.distance <= reach) {
                    continue;
                }
                let (_, held) = on_own_turn(curve, interval, q, &foot, reach, budget)?;
                let past = !held;
                if best.is_none_or(|b| (past, foot.distance) < (b.0, b.1)) {
                    best = Some((past, foot.distance, foot.at));
                }
            }
            let Some((_, d, mut s)) = best else { continue };
            if !(d <= reach) {
                continue;
            }
            let old = if k == 0 {
                interval.min()
            } else {
                interval.max()
            };
            if let Some(per) = curve.domain().period() {
                s += per * ((old - s) / per).round();
            }
            let left = if k == 0 {
                interval.max() - s
            } else {
                s - interval.min()
            };
            // a rail end on the edge's far vertex, by insert's vertex test (its reach, this
            // run's bound in it): the edge lies whole inside the round, and insert's re-end
            // collapses it there (both its ends at one point, row `BL33`, the same test) with
            // nothing run on past the face (row PF1785, SolidCraft's #851: the top front edge
            // rounded after the arc's top edge, the front rail ending where the arc's round
            // meets the wall)
            let far_v = if k == 0 { x.end() } else { x.start() };
            let far = far_v.point();
            let at_far = p.iter().any(|q| (*q - far).length() <= reach);
            let past = GeomError::PastFace {
                edge: self.lead(),
                face: f,
                other: x.id(),
            };
            if !(left > 0.0) && !at_far {
                let across = crate::runout::on_side_chain(
                    self.body,
                    x.id(),
                    v,
                    &p,
                    reach,
                    budget,
                    self.stop,
                );
                match across {
                    Ok(true) => {}
                    Ok(false) if self.on_rolled_edge(f, x, far_v, &p, reach, budget)? => {}
                    Ok(false) => return Err(past),
                    Err(m) => return Err(fit_missed(m, past)),
                }
            }
        }
        Ok(())
    }

    /// Row `PF14411`: whether one of the rail ends `p` is on the edge that end face `f` and a
    /// support meet in past `far`, the far vertex of `f`'s edge `x`. So it is where the round
    /// rolled off `x`'s other face, no support of this piece, onto the support across a seam that
    /// ends at `far`: `x` lies whole inside the round and goes, and the rail ends on the next edge
    /// of `f`. Where the two edges are one line (an earlier round hardly larger than the bevel it
    /// runs onto), the rail end is on `x`'s line too.
    fn on_rolled_edge(
        &self,
        f: FaceId,
        x: scx_brep::Edge<'_>,
        far: scx_brep::Vertex<'_>,
        p: &[Point3],
        reach: f64,
        budget: &mut Budget,
    ) -> Result<bool, GeomError> {
        let supports = self.run.faces();
        if x.fins().any(|fin| supports.contains(&fin.face)) {
            return Ok(false);
        }
        for y in far.edges() {
            self.stop.check()?;
            budget.charge(1)?;
            let ends_it = y.fins().any(|fin| fin.face == f)
                && y.fins().any(|fin| supports.contains(&fin.face));
            let scx_brep::EdgeShape::Curve { curve, interval } = y.shape() else {
                continue;
            };
            if y.id() == x.id() || !ends_it {
                continue;
            }
            for &q in p {
                match curve.invert_within(q, Some(interval), budget, self.stop) {
                    Ok(scx_curve::Inversion::Inside(foot)) if foot.distance <= reach => {
                        return Ok(true);
                    }
                    Err(CurveError::Exhausted(e)) => return Err(GeomError::Exhausted(e)),
                    Err(CurveError::Stopped) => return Err(GeomError::Stopped),
                    Ok(_) | Err(_) => {}
                }
            }
        }
        Ok(false)
    }

    /// What the model allows between the end face `face` and the round's supports where they
    /// meet: over its edges shared with a support face, the largest sum of the recorded bounds
    /// of an edge's uses, how far apart the two faces may stand along it (0 where none is
    /// recorded). It is the standoff a tangent end's rib may be solved with where the seam is
    /// a touch (`rib_march::Standoff`; the pin's `standoff_tol`, the gap the seam's edge
    /// check takes, from the seam's and the face's tolerances). The pin reads only the seam
    /// the tangent rail crosses; this reads every edge of the face on either support.
    fn seam_allowance(&self, face: scx_brep::Face<'_>) -> f64 {
        let supports = self.run.faces();
        face.uses()
            .map(scx_brep::Use::edge)
            .filter(|e| {
                e.uses()
                    .any(|w| w.face().id() != face.id() && supports.contains(&w.face().id()))
            })
            .map(|e| {
                e.uses()
                    .filter_map(scx_brep::Use::bound)
                    .map(|r| r.acc.length().mm())
                    .sum::<f64>()
            })
            .fold(0.0, f64::max)
    }

    /// The fin the round's run-on takes off on end face `f` at its end vertex `at` (rows
    /// `PF4137` and `PF4046`): where the round runs on past `at` along an edge of `f` that continues the
    /// round's edge there and bends under it by no more than the zone
    /// ([`crate::plan::run_on_fin`]), the fin between them. `None` elsewhere.
    fn run_on_fin(
        &self,
        at: Option<VertexId>,
        f: FaceId,
        budget: &mut Budget,
    ) -> Result<Option<Fin>, GeomError> {
        let Some(v) = at.and_then(|v| self.body.vertex(v)) else {
            return Ok(None);
        };
        let e = self.run.at_vertex(self.body, v.id());
        for o in v.edges().map(scx_brep::Edge::id).filter(|&o| o != e) {
            let on_f = self
                .body
                .edge(o)
                .is_some_and(|x| x.fins().any(|g| g.face == f));
            if !on_f || !crate::plan::continues_at(self.body, e, o, v.id()) {
                continue;
            }
            let reach = (crate::plan::Reach::of_run(self.run), self.run.cut());
            match crate::plan::run_on_fin(self.body, v.id(), e, o, reach, budget, self.stop) {
                Ok(Some(fin)) => return Ok(Some(fin)),
                Err(crate::PlanError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
                Err(crate::PlanError::Stopped) => return Err(GeomError::Stopped),
                // the plan read the same edges where it ran the round on
                Ok(None) | Err(_) => {}
            }
        }
        Ok(None)
    }

    /// The rib of the round `surface` and end face `f` marched from rail end `p[0]` to
    /// `p[1]` (row `BL7r`), where the certified cut gave none, or on an end face's
    /// continuation, the route chosen there before any cut (PF1256); `None` where the march
    /// finds no rib between them. The rib is sampled: the march's span enclosures are the
    /// certificate it is owed.
    #[allow(clippy::too_many_arguments)]
    fn marched_rib(
        &self,
        surface: &Surface,
        re: &Extent2d,
        f: FaceId,
        p: [Point3; 2],
        on: OnFace,
        march: March,
        past: Option<(Option<&Surface>, Option<Grown>)>,
        touch: Option<Touch>,
        at: Option<VertexId>,
        wide: Option<Extent2d>,
        budget: &mut Budget,
    ) -> Result<Option<Rib>, GeomError> {
        let Some(face) = self.body.face(f) else {
            return Ok(None);
        };
        // On a net (row `BL7s`) the marched rib must lie in the end face's uv box: one off
        // it follows the face's surface beyond the face, and the pieces after it do not hold
        // (row `BL7q`'s held finding: `blend_rib` and `blend_too_large` downstream), so
        // there the certified cut's refusal stands. The one cut of a two-end-face end is
        // the exception ([`OnFace::Extended`], row `BL62`), and so is a concave round's
        // end ([`Ctx::fills`], row PF3215): it adds material, so the end face grows by the
        // round's section, and the rib through both rails' ends lies past the face's box
        // by up to the radius (a drafted web on a drafted disc rim, SolidCraft's
        // `fillet_drafted_plane_meets_drafted_cylinder`), as the pin's two-point march
        // (`calc_fillet_int_side_face`) takes it. So is a rib marched on the end face's
        // continuation (`past`, row PF5807): a rail end lies off the face, so the rib does,
        // as the certified cut over the same box ([`Self::cut_through`]) may. An end face the
        // blend uncovers more of is held to `wide`, its box taken past the old one
        // ([`Self::uncovered_box`], row PF6102).
        let run_on = past.is_some_and(|(_, g)| g.is_some_and(|g| g.run_on));
        let in_box = if on == OnFace::Within
            && (past.is_none() || run_on)
            && matches!(surface, Surface::Nurbs(_))
        {
            let Some(b) = wide.or_else(|| face.uv_box()) else {
                return Ok(None);
            };
            Some(b)
        } else {
            None
        };
        let (fs, grown) = match past {
            Some((continued, grown)) => (continued.unwrap_or_else(|| face.surface()), grown),
            None => (face.surface(), None),
        };
        let Some((dom, ends)) = self.rib_feet(surface, re, fs, p, budget)? else {
            return Ok(None);
        };
        let reach = self.run.one_point(self.tol);
        let tol = march.tol;
        // a tangent end's rib is solved from that end outward (row `PT11d`), else marched, two
        // near-tangent ends the cut is proved to join by that proof (row PF7001); a
        // run-on's cut past the material it takes off runs from the touch along the rail line
        // to where the cut leaves it, then on the cut (row PF4137, [`Touch`])
        let order = crate::rib_march::contact_order(self.run.blend());
        let got = if let Some(touch) = touch {
            order.map_or(Err(Miss::Declined), |k| {
                crate::rib_march::between_touching(
                    surface, fs, dom, re, k, ends, tol, reach, touch, budget, self.stop,
                )
            })
        } else {
            let allow = self.seam_allowance(face);
            let solved = order.map_or(Err(Miss::Declined), |k| {
                crate::rib_march::from_tangent_end(
                    surface, fs, dom, re, k, ends, tol, reach, allow, budget, self.stop,
                )
            });
            match solved {
                // the one takes ends that are both near-tangent, which the other declines
                Err(Miss::Declined) => {
                    match crate::rib_march::chord_between(
                        surface, fs, dom, ends, tol, reach, budget,
                    ) {
                        Err(Miss::Declined) => {
                            // a fin the run-on takes off at the vertex: the cut comes ashore at
                            // its far end, and the rib closes across it (row PF4046)
                            let fin = self.run_on_fin(at, f, budget)?;
                            crate::rib_march::between_past_fin(
                                surface,
                                fs,
                                dom,
                                ends,
                                tol,
                                reach,
                                Some(re),
                                fin,
                                budget,
                                self.stop,
                            )
                        }
                        got => got,
                    }
                }
                got => got,
            }
        };
        match got {
            Ok(m) => {
                // off the box by the plan's tolerance and the run's recorded bound at most
                // a concave round's end face grows by the round's section, which runs between
                // the rail ends and bulges toward the face's corner: the box taken to the rail
                // ends' own feet holds it (row PF3215)
                let in_box = in_box.map(|b| {
                    if self.fills {
                        to_feet(b, [ends[0].1[1], ends[1].1[1]], fs)
                    } else {
                        b
                    }
                });
                if let Some(b) = in_box
                    && !in_face_box(&m.on[1], &b, fs, self.tol + self.run.bound())
                {
                    return Ok(None);
                }
                let [on_blend, on_face] = m.on;
                // a tangent end's rib (row PF1001): certified where its gaps from both
                // surfaces are proved within the tolerance, the claim a tangent section
                // makes (on both surfaces, nothing of where they cross)
                // (a rib at a standoff is off the end surface by it: no such claim)
                // (a touch's rib's foot is off the end surface by the material's depth: no
                // such claim)
                //
                // The bound site RibOnSurfaces (row PF1081): under Defer and Sample the proof
                // is skipped and the march's gap recorded Deferred, as the pin checks the
                // marched points only (`tangent_end_rib_with`). The rib is the same either
                // way; nothing reads the record to choose a route.
                let on_both = if m.tangent_end
                    && march.owed.is_none()
                    && m.standoff.is_none()
                    && m.corner.is_none()
                {
                    rib_on_both(
                        self.proofs,
                        &[(surface, &on_blend), (fs, &on_face)],
                        (&m.curve, m.over, m.gap),
                        tol,
                        budget,
                        self.stop,
                    )?
                } else {
                    None
                };
                let record = match on_both {
                    Some(rec) => rec,
                    None => Arc::new(Recorded {
                        acc: Accuracy::new(Length::from_mm(m.gap)).ok_or(GeomError::Tolerance)?,
                        basis: Basis::Sampled {
                            owed: march.owed.or(m.owed).unwrap_or(if m.tangent_end {
                                Owed::RibTangentEnd
                            } else {
                                Owed::RibTrace
                            }),
                        },
                    }),
                };
                Ok(Some(Rib {
                    grown,
                    curve: m.curve,
                    over: m.over,
                    on_blend,
                    on_face: Some(on_face),
                    sampled: Some(record),
                    stands: None,
                    standoff: m.standoff,
                    corner: m.corner,
                }))
            }
            Err(Miss::Exhausted(x)) => Err(GeomError::Exhausted(x)),
            Err(Miss::Stopped) => Err(GeomError::Stopped),
            Err(Miss::Declined) => Ok(None),
        }
    }

    /// The bounded domains a rib of the round `surface` (over `re`) and end surface `fs` is
    /// solved in, and the rail ends `p` with their feet on each: `None` where a foot is
    /// undecided (row `PF1555`), any other failure the step's refusal.
    fn rib_feet(
        &self,
        surface: &Surface,
        re: &Extent2d,
        fs: &Surface,
        p: [Point3; 2],
        budget: &mut Budget,
    ) -> Result<Option<RibFeet>, GeomError> {
        let bounded = |s: &Surface, e: Option<&Extent2d>| match s {
            Surface::Nurbs(n) => e.copied().or_else(|| Some(n.domain())),
            _ => None,
        };
        let dom = [bounded(surface, Some(re)), bounded(fs, None)];
        let mut ends = [(p[0], [Point2::new(0.0, 0.0); 2]); 2];
        for (end, q) in ends.iter_mut().zip(p) {
            end.0 = q;
            for (k, s) in [surface, fs].into_iter().enumerate() {
                let inverted = s.invert(
                    q,
                    None,
                    dom.get(k).copied().flatten().as_ref(),
                    budget,
                    self.stop,
                );
                let Some(i) = crate::foot::on_surface(inverted)? else {
                    return Ok(None);
                };
                let foot = i.into_foot();
                if let Some(slot) = end.1.get_mut(k) {
                    *slot = foot.at;
                }
            }
        }
        Ok(Some((dom, ends)))
    }

    /// Whether rail ends `p` hold a tangent end of the round `surface` and end face `f`
    /// ([`crate::rib_march::tangent_end`]): there the rib is solved from that end outward
    /// and never intersected into it, the pin's route (`calc_fillet_int_side_face` at a
    /// tangent end, WR-600; row PF4272). Only a round with a section order of contact
    /// ([`crate::rib_march::contact_order`]) takes that rib, and only at a touch: the normals
    /// within [`TOUCH`]. A near miss (a crossing at `1e-4` rad, still a tangent end to the
    /// march's thousandth of a radian) keeps the cut first: the march from it takes the
    /// crossing's knee sharper than the curve check passes. Two near misses, one at each end,
    /// that one branch of the cut is proved to join take that branch by its proof
    /// ([`crate::rib_march::chord_between`]), so they are marched first on any blend (row
    /// PF7001).
    fn at_tangent_end(
        &self,
        surface: &Surface,
        re: &Extent2d,
        f: FaceId,
        p: [Point3; 2],
        budget: &mut Budget,
    ) -> Result<bool, GeomError> {
        let Some(face) = self.body.face(f) else {
            return Ok(false);
        };
        let fs = face.surface();
        let Some((dom, ends)) = self.rib_feet(surface, re, fs, p, budget)? else {
            return Ok(false);
        };
        let tol = self.res.approx().mm();
        let reach = self.run.one_point(self.tol);
        match crate::rib_march::chord_between(surface, fs, dom, ends, tol, reach, budget) {
            Ok(_) => return Ok(true),
            Err(Miss::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
            Err(Miss::Stopped) => return Err(GeomError::Stopped),
            Err(Miss::Declined) => {}
        }
        if crate::rib_march::contact_order(self.run.blend()).is_none() {
            return Ok(false);
        }
        Ok(crate::rib_march::tangent_end(surface, fs, dom, ends, tol)
            .is_some_and(|(_, sine)| sine <= TOUCH))
    }

    /// [`Self::cut_between`] by the certified cut: the closed forms, then the general
    /// intersector (unless `traced` is false: the closed forms alone, refused
    /// [`GeomError::RibNeedsGeneral`] past them), over the face's box or `end`, the box past it
    /// ([`Self::end_box`]).
    fn cut_through(
        &self,
        surface: &Surface,
        re: &Extent2d,
        f: FaceId,
        p: [Point3; 2],
        end: Option<&EndBox>,
        traced: bool,
        budget: &mut Budget,
    ) -> Result<Rib, GeomError> {
        let general = GeomError::RibNeedsGeneral {
            edge: self.lead(),
            face: f,
        };
        let face = self.body.face(f).ok_or(general)?;
        let raw = face.uv_box().ok_or(general)?;
        self.cut_through_on(
            surface,
            re,
            f,
            (face.surface(), raw),
            p,
            end,
            traced,
            budget,
        )
    }

    /// [`Self::cut_through`] by the surface `fs` over its uv box `raw`, that of end face `f`
    /// or of a cap's plane (row `PF973`); `f` is named in a refusal.
    #[allow(clippy::too_many_arguments)]
    fn cut_through_on(
        &self,
        surface: &Surface,
        re: &Extent2d,
        f: FaceId,
        (fs, raw): (&Surface, Extent2d),
        p: [Point3; 2],
        end: Option<&EndBox>,
        traced: bool,
        budget: &mut Budget,
    ) -> Result<Rib, GeomError> {
        let e = self.lead();
        let general = GeomError::RibNeedsGeneral { edge: e, face: f };
        let reach = self.rib_reach();
        // a rail end past the face's box: the cut runs on over the surface's continuation
        // (row `PT10c`)
        let (fs, raw, grown) = match end {
            Some(EndBox {
                surface,
                over,
                grown,
                ..
            }) => (surface.as_ref().unwrap_or(fs), *over, *grown),
            None => (fs, raw, None),
        };
        let fe = padded(&raw).ok_or(general)?;
        let pieces = self.cut_pieces(surface, re, f, fs, [&fe, &raw], traced, budget)?;
        // the pieces that hold both feet, each between them
        let mut through = Vec::with_capacity(1);
        for piece in pieces {
            let mut feet = [None; 2];
            for (slot, q) in feet.iter_mut().zip(p) {
                *slot = match piece.curve.invert_within(q, None, budget, self.stop) {
                    Ok(i) => Some(*i.foot()),
                    Err(CurveError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
                    Err(CurveError::Stopped) => return Err(GeomError::Stopped),
                    Err(_) => None,
                };
            }
            let [Some(a), Some(b)] = feet else { continue };
            if !(a.distance <= reach && b.distance <= reach) {
                continue;
            }
            let (ta, mut tb) = (a.at, b.at);
            if matches!(piece.curve, Curve::Circle(_) | Curve::Ellipse(_)) {
                let tau = core::f64::consts::TAU;
                while tb - ta > 0.5 * tau {
                    tb -= tau;
                }
                while ta - tb > 0.5 * tau {
                    tb += tau;
                }
            }
            let Some(over) = Extent1d::new(ta.min(tb), ta.max(tb)).filter(|x| x.length() > 0.0)
            else {
                continue;
            };
            // the rail whose foot each end is
            let rails = if ta <= tb { p } else { [p[1], p[0]] };
            through.push((piece, over, rails));
        }
        // a closed cut parted at both feet (the end face's own seam runs through them, row
        // `PF9222`) comes as two open pieces that each join them: the one wanted leaves each
        // foot toward the other, as of a closed one ([`Self::inner_arc`])
        // perf: PF9222: two feet and two directions a piece, only where two pieces hold both feet
        let rivals = through.len() > 1;
        for (piece, over, rails) in through {
            if rivals {
                match self.leaves_toward(&piece.curve, over, surface, re, f, budget) {
                    Err(e @ (GeomError::Exhausted(_) | GeomError::Stopped)) => return Err(e),
                    // a closed one's other arc may be the one ([`Self::inner_arc`])
                    Ok(Some(false)) if !self.closes(&piece.curve) => continue,
                    _ => {}
                }
            }
            let arc = self.inner_arc(&piece.curve, over, [surface, fs], [re, &raw], f, budget)?;
            let rails = arc.rails(over, rails);
            let (piece, over) = match arc {
                CutArc::Between(over) => (piece, over),
                // perf: PF9039: only where the wanted arc runs past the closing point, one split
                // and join of the cut and of its two pcurves, nothing traced again; and two gap
                // searches over the arc
                CutArc::Past(over) => piece
                    .closed_at(over, [surface, fs], self.tol, self.res, budget, self.stop)
                    .map_err(|e| self.off(f, self.tol, e))?
                    .ok_or(general)?,
            };
            let over = match &piece.traced {
                Some(images) => {
                    let had = piece.stands.map_or(self.tol, |s| s.mm().max(self.tol));
                    // both images at the knot where the curve is (a cut split or folded onto
                    // another turn)
                    let images = |k: f64| {
                        [surface, fs].iter().zip(images).all(|(s, pc)| {
                            pc.domain().holds(k)
                                && (s.point(pc.point(k)) - piece.curve.point(k)).length() <= had
                        })
                    };
                    onto_knots(&piece.curve, over, (rails, reach), &images)
                }
                None => over,
            };
            if piece.loose {
                let at = piece.curve.point(over.min());
                return Err(GeomError::RibTrace {
                    edge: e,
                    face: f,
                    cause: SsiError::Uncertified { at },
                });
            }
            let (on_blend, on_face) = match piece.traced {
                Some([on_blend, on_face]) => (on_blend, on_face),
                None => (
                    self.pcurve(&piece.curve, surface, over)?,
                    self.pcurve(&piece.curve, fs, over)?,
                ),
            };
            // a traced cut is a fitted curve: its edge records its certificate's bound from
            // both surfaces (row PF1568; recording none would claim it exact), Certified, or
            // Sampled owing the tracing's own retry where it took one (PF1216), or Decided
            // where the march's sampled arm took its spans (MarchCert, PF3784; a Decided basis
            // dominates the join). A closed form off its surfaces records what was enclosed of it, and
            // on its uses the gaps of these pcurves, whose own chart it need not run along
            let sampled = match piece.traced_bound {
                None => piece.walls.map(on_walls).transpose()?,
                Some((bound, owed)) => Some(Arc::new(Recorded {
                    acc: Accuracy::new(bound.to_surfaces()).ok_or(GeomError::Tolerance)?,
                    basis: {
                        let proved = || Basis::Certified(bound.cert(Reads::NONE));
                        let basis = owed.basis().unwrap_or_else(proved);
                        piece.decided.map_or(basis, |d| d.join(basis))
                    },
                })),
            };
            let stands = if piece.walls.is_none() {
                piece.stands
            } else {
                let on = self.use_gap(surface, &on_blend, &piece.curve, over, f, budget)?;
                let end = self.use_gap(fs, &on_face, &piece.curve, over, f, budget)?;
                Some(on.max(end))
            };
            return Ok(Rib {
                curve: piece.curve,
                over,
                on_blend,
                on_face: Some(on_face),
                sampled,
                grown,
                stands,
                standoff: None,
                corner: None,
            });
        }
        Err(general)
    }

    /// An estimate of where the rails of the round `surface` (over `re`) that end at `p` meet the bounded
    /// end surface `fs`: each run on along its own tangent to the tangent plane of `fs` at its foot. On a
    /// curved `fs` it does not show that the rail crosses the surface there, or at all, so it only sizes
    /// the box the cut is looked for in, and the cut must still pass both rail ends. A rail end stands off
    /// `fs` by what its trace is held to, and the net's cut by `fs` leaves the net at the rail there, not
    /// at `p`, which may be past the side `fs` ends on (row `PF9123`: a rail end 8.4e-7 off a flat crosses
    /// it 1.4e-7 past its side, and the cut stopped 3.3e-4 short). `p` itself for an unbounded `fs`, whose
    /// cut runs on, and for a rail that crosses it further off than the rib's reach.
    ///
    /// `p` itself, too, where it is within [`zero_at`] of that tangent plane. That is a heuristic: it
    /// takes such a step for rounding (a later round of a set-back corner ends on the net to 2e-13, at five
    /// degrees to it, and a step of 2e-12 there was past the face's box and ran the patch on to a corner
    /// with no normal). It measures to the tangent plane, not to `fs`, and grows with the coordinates, to
    /// 1e-6 at 1e6, so far from the origin it also leaves out steps that are no rounding.
    ///
    /// perf: PF9123: up to four inversions for each rib on a net or procedural end surface, and two more in
    /// [`Self::end_box`] where an estimate is not the rail end
    fn rails_meet(
        &self,
        surface: &Surface,
        re: &Extent2d,
        fs: &Surface,
        p: [Point3; 2],
        budget: &mut Budget,
    ) -> Result<[Point3; 2], GeomError> {
        if !matches!(fs, Surface::Nurbs(_) | Surface::Procedural(_)) {
            return Ok(p);
        }
        let feet = match self.rib_feet(surface, re, fs, p, budget) {
            Ok(feet) => feet,
            Err(e @ (GeomError::Exhausted(_) | GeomError::Stopped)) => return Err(e),
            Err(_) => None,
        };
        let Some((_, [(_, [a, ea]), (_, [b, eb])])) = feet else {
            return Ok(p);
        };
        let b = crate::rib_march::turned_to(surface, a, b);
        let Some(section) = crate::rib_march::section_of(surface, re, a, b) else {
            return Ok(p);
        };
        let reach = self.rib_reach();
        let mut met = p;
        for (q, (at, on)) in met.iter_mut().zip([(a, ea), (b, eb)]) {
            let sides = [Approach::Above; 2];
            let jet = surface.jet::<1>(at, sides);
            let rail = if section == 0 {
                jet.get(0, 1)
            } else {
                jet.get(1, 0)
            };
            let (Some(rail), Some(n)) = (rail, fs.normal(on, sides)) else {
                continue;
            };
            let n = n.as_vec();
            let off = (fs.point(on) - *q).dot(n);
            if off.abs() <= zero_at(*q) {
                continue;
            }
            let step = rail * (off / rail.dot(n));
            if step.length() <= reach {
                *q += step;
            }
        }
        Ok(met)
    }

    /// The box end face `f`'s cut is traced over where a rail end `p` lies past the face's
    /// uv box `raw` (row `PT10c`): the box grown over both rail ends' feet and padded, with
    /// a NURBS or procedural surface continued over it ([`scx_surface::extend`], the same
    /// surface bit for bit on its domain), as the pin cuts a round by its end face's
    /// extended surface (`fillet_corner/topology/nx1_end.rs`). `None` where both feet lie in
    /// `raw` (the cut is the face's), or where a rail end is off the surface even so.
    ///
    /// A net that all but closes on itself (a log under a block, its two ends the block's walls) holds
    /// a rail end past one end nearer its other end, or on it. The rib leaves the blend's end vertex
    /// `at` toward the rail end, so there its foot is the one a walk that way comes to, and the net is
    /// carried on once, as far as that foot ([`walked`], rows PF8900 and PF9053). Where no such walk is shown,
    /// the foot on the net stands.
    ///
    /// `met`: where the rails are estimated to meet the surface ([`Self::rails_meet`]). One past the box takes
    /// the cut there too, with both rail ends in it.
    #[allow(clippy::too_many_arguments)]
    fn end_box(
        &self,
        f: FaceId,
        fs: &Surface,
        raw: Extent2d,
        [p, met]: [[Point3; 2]; 2],
        at: Option<VertexId>,
        reach: f64,
        budget: &mut Budget,
    ) -> Result<Option<EndBox>, GeomError> {
        let off = |cause: SurfaceError| match cause {
            SurfaceError::Exhausted(x) => Err(GeomError::Exhausted(x)),
            SurfaceError::Stopped => Err(GeomError::Stopped),
            _ => Ok(None),
        };
        let bounded = matches!(fs, Surface::Nurbs(_) | Surface::Procedural(_));
        let mut feet = [Point2::new(0.0, 0.0); 2];
        let mut to = raw;
        let mut far = false;
        // which feet a walk came to
        let mut walks = [false; 2];
        for ((slot, walk_to), &q) in feet.iter_mut().zip(&mut walks).zip(&p) {
            let mut foot = match fs.invert(q, None, None, budget, self.stop) {
                Ok(i) => i.into_foot(),
                Err(cause) => return off(cause),
            };
            let from = at.and_then(|v| self.body.vertex(v));
            let ends = || self.body.face(f)?.uv_enclosure();
            let walk = match from {
                Some(v) if bounded => {
                    match walked(fs, ends, v.point(), q, reach, budget, self.stop) {
                        Ok(x) => x,
                        Err(cause) => return off(cause),
                    }
                }
                _ => None,
            };
            if let Some([start, end]) = walk {
                // on the net's own domain too: there it is the other way round
                if foot.distance <= reach
                    && let Some(v) = at
                {
                    self.closes_round(f, v, q, reach)?;
                }
                let Some(b) = Extent2d::hull([start, end]).and_then(|b| padded(&b)) else {
                    return Ok(None);
                };
                *slot = end;
                *walk_to = true;
                to = to.union(b);
                far = true;
                continue;
            }
            let past = past_side(fs, foot.at, q);
            foot.at = nearest_turn(fs, foot.at, raw.mid());
            *slot = foot.at;
            if foot.distance > reach {
                // off a bounded surface's domain: past it by the distance over its
                // slower partial there, twice over
                if !bounded {
                    return Ok(None);
                }
                let jet = fs.jet::<1>(foot.at, [Approach::Above; 2]);
                let len = |d: Option<Vec3>| d.map_or(0.0, Vec3::length);
                let slow = len(jet.get(1, 0)).min(len(jet.get(0, 1)));
                if !(slow > 0.0) {
                    return Ok(None);
                }
                let by = 2.0 * foot.distance / slow;
                let Some(b) = Extent2d::from_bounds(
                    foot.at.x - by,
                    foot.at.y - by,
                    foot.at.x + by,
                    foot.at.y + by,
                ) else {
                    return Ok(None);
                };
                to = to.union(b);
                far = true;
            } else if bounded {
                // the foot on a bounded surface stops at its domain's side, where an unbounded
                // one's runs past it: read past it by the rail end's own step
                slot.x += past.x;
                slot.y += past.y;
            }
        }
        let inside = |a: Point2| {
            let (x, y) = (raw.x_interval(), raw.y_interval());
            x.min() <= a.x && a.x <= x.max() && y.min() <= a.y && a.y <= y.max()
        };
        if !far && feet.iter().all(|&a| inside(a)) {
            for (slot, (&q, on)) in feet.iter_mut().zip(p.iter().zip(met)) {
                if q == on {
                    continue;
                }
                let foot = match fs.invert(on, Some(*slot), None, budget, self.stop) {
                    Ok(i) => i.into_foot().at,
                    Err(cause) => return off(cause),
                };
                let past = past_side(fs, foot, on);
                let foot = nearest_turn(fs, foot, raw.mid());
                *slot = Point2::new(foot.x + past.x, foot.y + past.y);
            }
            if feet.iter().all(|&a| inside(a)) {
                return Ok(None);
            }
        }
        // the feet on the continued surface, where a rail end was off the domain
        if far {
            let to = scx_surface::short_of_poles(fs, to);
            let wide = match scx_surface::extend_ruling(fs, to) {
                Ok((x, _)) => x,
                Err(cause) => return off(cause),
            };
            for ((slot, walked), &q) in feet.iter_mut().zip(walks).zip(&p) {
                // the walked place itself: a net carried on past both its ends may go round more
                // than once and hold `q` twice, as near on either sheet, and an inversion says one
                // of them by rounding (rows PF8900 and PF7972)
                if walked {
                    if !((wide.point(*slot) - q).length() <= reach) {
                        return Ok(None);
                    }
                    *slot = nearest_turn(&wide, *slot, raw.mid());
                    continue;
                }
                let foot = match wide.invert(q, None, Some(&to), budget, self.stop) {
                    Ok(i) => i.into_foot(),
                    Err(cause) => return off(cause),
                };
                if !(foot.distance <= reach) {
                    return Ok(None);
                }
                *slot = nearest_turn(&wide, foot.at, raw.mid());
            }
        }
        let Some(over) = Extent2d::hull([feet[0], feet[1]])
            .map(|b| b.union(raw))
            .and_then(|b| padded(&b))
            .map(|b| scx_surface::short_of_poles(fs, b))
        else {
            return Ok(None);
        };
        // the continued surface over the cut's whole box, its closed forms' padding too, a ruled
        // net's rulings kept whole (row PF7972): the net's old end is often the plane the blend's
        // other rail runs on, which the blend is tangent to, so a knot left there is a line that
        // grazes the blend for tenths of a millimetre, and the certified cut, which splits at
        // knots, could not settle it. The face takes the same net ([`Insert::grow`]).
        // A net stops at its pole, which would else be left inside the face's surface (row PF9540)
        let Some(grown) = padded(&over).map(|b| scx_surface::short_of_poles(fs, b)) else {
            return Ok(None);
        };
        let (over, grown) = if far {
            (over, grown)
        } else {
            let held = |b| held_by_period(fs.domain(), b, feet);
            (held(over), held(grown))
        };
        let on = if bounded {
            match scx_surface::extend_ruling(fs, grown) {
                Ok((x, _)) => Some(x),
                Err(cause) => return off(cause),
            }
        } else {
            None
        };
        Ok(Some(EndBox {
            surface: on,
            over,
            grown: Some(Grown {
                over: grown,
                on_own: false,
                run_on: false,
                straight: false,
            }),
            off: far,
        }))
    }

    /// Refuses, naming the size that fits ([`GeomError::PastSideEdge`]), a rail end `q` that comes the
    /// long way round, over end face `f`'s net carried on past the blend's end vertex `v`, to the far
    /// end of `f`'s side edge there: the face would close on itself at that vertex, which a net with
    /// two ends does not (row PF8900: a log under a block of 20, a chamfer 1e-5 short of 20 wide).
    ///
    /// The rail end stands off the blended edge in proportion to the size, so the size named is the
    /// one whose rail stops the fit margin short of that vertex, in the ball's radius as the other
    /// fits of an end are; it is built before it is named to anyone (`insert::blend_with`).
    fn closes_round(&self, f: FaceId, v: VertexId, q: Point3, reach: f64) -> Result<(), GeomError> {
        let edge = self.run.at_vertex(self.body, v);
        let (Some(vertex), Some(e)) = (self.body.vertex(v), self.body.edge(edge)) else {
            return Ok(());
        };
        let closes = vertex
            .edges()
            .filter(|x| !self.covers(x.id()) && x.fins().any(|n| n.face == f))
            .flat_map(scx_brep::Edge::ends)
            .filter(|&w| w != v)
            .filter_map(|w| self.body.vertex(w))
            .any(|w| (w.point() - q).length() <= reach);
        let (true, scx_brep::EdgeShape::Curve { curve, interval }) = (closes, e.shape()) else {
            return Ok(());
        };
        let t = if e.ends()[0] == v {
            interval.min()
        } else {
            interval.max()
        };
        let Some(way) = curve.tangent_dir(t, Approach::Above).map(Vec3::from) else {
            return Ok(());
        };
        let chord = q - vertex.point();
        let wide = (chord - way * chord.dot(way)).length();
        let margin = crate::plan::FIT_MARGIN * crate::chain::accuracy(self.body, e);
        // of a pair (row PF7118) the end on the parameter its spine runs in, not its last edge's
        let outer = |link: crate::link_edge::LinkEdge<'_>| {
            let ([a, _], (_, [t0, t1])) = (link.ends(self.body)?, link.curve(self.body)?);
            Ok(if a == v { t0 } else { t1 })
        };
        let t = self.run.along(self.body).and_then(outer).unwrap_or(t);
        let supports = self.run.blend().supports();
        let radius = self
            .run
            .blend()
            .station_from(t, supports.each_ref().map(|s| s.rail().point(t)))
            .map_or(0.0, |st| st.radius());
        Err(GeomError::PastSideEdge {
            edge,
            face: f,
            fits: (radius * (1.0 - margin / wide)).max(0.0),
            end: v,
        })
    }

    /// Whether the blend uncovers more of end face `f` at its end vertex `v` (row PF6102): the
    /// blend is convex and both side edges there, `f`'s with the blend's two faces, are
    /// concave, so the material it takes stood on `f` (a post's upright edge ending on the
    /// surface the post stands on). `p`, the rail ends, whose distance the bends are read at.
    /// Never on a plane: its rib, a line or an arc bulging toward the vertex, stays in the box
    /// that holds the rail ends and the vertex. An edge not read or not found, or a smooth
    /// one, is no such end, and the face's own box holds.
    fn uncovers(
        &self,
        f: FaceId,
        v: VertexId,
        p: [Point3; 2],
        budget: &mut Budget,
    ) -> Result<bool, GeomError> {
        let flat = |s: &Surface| matches!(s, Surface::Plane(_));
        let (Some(face), Some(vertex)) = (self.body.face(f), self.body.vertex(v)) else {
            return Ok(false);
        };
        if self.fills || flat(face.surface()) {
            return Ok(false);
        }
        let size = (p[1] - p[0]).length();
        for g in self.run.faces() {
            let Some(side) = vertex.edges().find(|x| {
                !self.covers(x.id())
                    && x.fins().any(|h| h.face == g)
                    && x.fins().any(|h| h.face == f)
            }) else {
                return Ok(false);
            };
            match crate::plan::character(self.body, side.id(), size, budget, self.stop) {
                Ok(crate::plan::Character::Sharp(crate::Bend::Concave)) => {}
                Err(crate::PlanError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
                Err(crate::PlanError::Stopped) => return Err(GeomError::Stopped),
                Ok(_) | Err(_) => return Ok(false),
            }
        }
        Ok(true)
    }

    /// The box an end face's cut runs in where the blend uncovers more of the face
    /// ([`Self::uncovers`], row PF6102): the face's uv box `raw` and every point of `fs` the
    /// blend itself can meet. On a curved end face the rib bows out of `raw` between two feet
    /// inside it, but it lies on the blend `surface` over `re`, so in that piece's certified
    /// box: the parameters of `fs` start at its whole bounded domain, one turn about `raw`, or
    /// (a cylinder's or cone's ruling, whose speed is constant) as far as the blend is from the
    /// feet of the rail ends `p`, and each side is brought in while the strip it gives up is
    /// certified clear of the blend's box. A net that may end short of the rib (a cone's twin
    /// stops at its face's edge) is run on past that side as far as its continuation is proved
    /// regular ([`run_on::run_on`]), the whole held to one sheet where the face takes it. It never
    /// passes a pole nor takes in a second turn:
    /// a rib that runs over a pole is cut there, no piece holds both
    /// its ends, and the end is refused. `None` where a box or a foot is not read.
    fn uncovered_box(
        &self,
        (surface, re): (&Surface, &Extent2d),
        (fs, with): (&Surface, Option<Extent2d>),
        raw: Extent2d,
        p: [Point3; 2],
        budget: &mut Budget,
    ) -> Result<Option<(Extent2d, Option<Continued>)>, GeomError> {
        let Some(blend) = surface.box_over(*re) else {
            return Ok(None);
        };
        let d = fs.domain();
        let own = match fs {
            Surface::Nurbs(n) => n.domain(),
            _ => raw,
        };
        let open = |d: &ParamDomain| !matches!(d, ParamDomain::Bounded(_)) && d.period().is_none();
        // along a cylinder's or cone's ruling, the only open parameter of a curved kind, a
        // point `s` away in space is at most `s` over the speed away in the parameter
        let mut along = [raw.x_interval(), raw.y_interval()];
        if open(&d.u) || open(&d.v) {
            let reach = |q: Point3| {
                let (lo, hi) = (blend.min(), blend.max());
                let far = |x: f64, lo: f64, hi: f64| (x - lo).abs().max((hi - x).abs());
                Vec3::new(
                    far(q.x, lo.x, hi.x),
                    far(q.y, lo.y, hi.y),
                    far(q.z, lo.z, hi.z),
                )
                .length()
            };
            for q in p {
                let foot = match fs.invert(q, None, None, budget, self.stop) {
                    Ok(i) => i.into_foot(),
                    Err(SurfaceError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
                    Err(SurfaceError::Stopped) => return Err(GeomError::Stopped),
                    Err(_) => return Ok(None),
                };
                let jet = fs.jet::<1>(foot.at, [Approach::Above; 2]);
                let far = reach(q) + foot.distance;
                for (slot, x, s) in [(0, foot.at.x, jet.get(1, 0)), (1, foot.at.y, jet.get(0, 1))] {
                    let by = far / s.map_or(0.0, Vec3::length);
                    let (Some(slot), Some(e)) =
                        (along.get_mut(slot), Extent1d::new(x - by, x + by))
                    else {
                        return Ok(None);
                    };
                    *slot = slot.union(e);
                }
            }
        }
        let most = |d: &ParamDomain, raw: Extent1d, along: Extent1d| match d {
            ParamDomain::Bounded(x) => x.union(raw),
            ParamDomain::AtLeast { from, .. } => {
                Extent1d::new(along.min().max(*from), along.max()).unwrap_or(raw)
            }
            ParamDomain::AtMost { to, .. } => {
                Extent1d::new(along.min(), along.max().min(*to)).unwrap_or(raw)
            }
            _ => match d.period() {
                Some(turn) if raw.length() < turn => {
                    let half = 0.5 * (turn - raw.length());
                    Extent1d::new(raw.min() - half, raw.max() + half).unwrap_or(raw)
                }
                Some(_) => raw,
                None => along,
            },
        };
        let [au, av] = along;
        let (u, v) = (
            most(&d.u, raw.x_interval(), au),
            most(&d.v, raw.y_interval(), av),
        );
        // a net run on past its own domain where the blend may leave it there
        let on = match fs {
            Surface::Nurbs(n) => run_on::run_on(n, with, blend, (p, self.tol), budget, self.stop)?,
            _ => None,
        };
        let (fs, u, v) = match &on {
            Some(c) => {
                // along a direction the net repeats, the turn about `raw` still
                let to = run_on::along(&c.surface, c.to, Extent2d::from_intervals(u, v));
                (&c.surface, to.x_interval(), to.y_interval())
            }
            None => (fs, u, v),
        };
        let mut sides = [u.min(), v.min(), u.max(), v.max()];
        // each side in by a half, a quarter, ... of the box: within 1/64 of its width
        for k in 0..4_usize {
            let width = if k % 2 == 0 { u.length() } else { v.length() };
            let mut step = 0.5 * width;
            for _ in 0..6 {
                budget.charge(1)?;
                let mut strip = sides;
                let (Some(&at), Some(&held)) = (
                    sides.get(k),
                    [raw.x_min(), raw.y_min(), raw.x_max(), raw.y_max()].get(k),
                ) else {
                    return Ok(None);
                };
                // never past `raw`'s own side
                let to = if k < 2 {
                    (at + step).min(held)
                } else {
                    (at - step).max(held)
                };
                if let Some(far) = strip.get_mut((k + 2) % 4) {
                    *far = to;
                }
                let [x0, y0, x1, y1] = strip;
                let clear = Extent2d::from_bounds(x0, y0, x1, y1)
                    .and_then(|s| fs.box_over(s))
                    .is_some_and(|b| b.intersect(blend).is_none());
                if clear && let Some(side) = sides.get_mut(k) {
                    *side = to;
                }
                step *= 0.5;
            }
        }
        let [x0, y0, x1, y1] = sides;
        let Some(over) = Extent2d::from_bounds(x0, y0, x1, y1) else {
            return Ok(None);
        };
        // run on for nothing: the box stays in the net's own domain
        let own = run_on::along(fs, own, over);
        let stays = over.union(own) == own;
        Ok(Some((over, on.filter(|_| !stays))))
    }

    /// Whether `curve` ends where it starts, to the tolerance, over a bounded domain.
    fn closes(&self, curve: &Curve) -> bool {
        let ParamDomain::Bounded(dom) = curve.domain() else {
            return false;
        };
        (curve.point(dom.min()) - curve.point(dom.max())).length() <= self.tol
    }

    /// Whether the arc of a cut over `over` leaves each of its feet toward the other across the
    /// round, in the round's section parameter ([`crate::rib_march::section_of`]); `None` where
    /// the round has none.
    ///
    /// # Errors
    ///
    /// [`GeomError::RibNeedsGeneral`] where the feet disagree, or neither says.
    fn leaves_toward(
        &self,
        curve: &Curve,
        over: Extent1d,
        surface: &Surface,
        re: &Extent2d,
        f: FaceId,
        budget: &mut Budget,
    ) -> Result<Option<bool>, GeomError> {
        let general = GeomError::RibNeedsGeneral {
            edge: self.lead(),
            face: f,
        };
        let refused = |cause| match cause {
            SurfaceError::Exhausted(x) => GeomError::Exhausted(x),
            SurfaceError::Stopped => GeomError::Stopped,
            _ => general,
        };
        let ends = [over.min(), over.max()];
        let mut uv = [Point2::new(0.0, 0.0); 2];
        for (slot, t) in uv.iter_mut().zip(ends) {
            *slot = surface
                .invert(curve.point(t), None, None, budget, self.stop)
                .map_err(refused)?
                .foot()
                .at;
        }
        let [a, b] = uv;
        let b = crate::rib_march::turned_to(surface, a, b);
        let Some(section) = crate::rib_march::section_of(surface, re, a, b) else {
            return Ok(None);
        };
        let across = |uv: Point2| if section == 0 { uv.x } else { uv.y };
        let toward = (across(b) - across(a)).signum();
        // the share of the curve's direction that runs across the round at each foot, along
        // `over`, positive from the first foot's rail to the second's
        let mut share = [0.0_f64; 2];
        for ((slot, t), (at, side)) in share
            .iter_mut()
            .zip(ends)
            .zip([(a, Approach::Above), (b, Approach::Below)])
        {
            let d = curve.jet::<1>(t, side).d[0];
            let j = surface.jet::<1>(at, [Approach::Above; 2]);
            let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
                return Err(general);
            };
            let (s, along) = if section == 0 { (su, sv) } else { (sv, su) };
            // square to the rail in the tangent plane
            let w = s - along * (s.dot(along) / along.dot(along));
            *slot = toward * d.dot(w) / (d.length() * w.length());
        }
        let clear = |x: f64| x.abs() > TOUCH;
        match share {
            [x, y] if clear(x) && clear(y) && (x > 0.0) != (y > 0.0) => Err(general),
            [x, _] if clear(x) => Ok(Some(x > 0.0)),
            [_, y] if clear(y) => Ok(Some(y > 0.0)),
            _ => Err(general),
        }
    }

    /// The arc of a cut piece between its feet `over` that runs over the round (row `BL41`).
    /// A cut may be a whole closed curve over a bounded domain (two cylinders crossing, by the
    /// closed form or traced): two arcs of it join the feet, the one between them in its
    /// parameter and the one past the point where its domain closes ([`Arc::Past`]).
    ///
    /// The one wanted runs between the rails, so it leaves each rail toward the other: read from
    /// the curve's direction at the feet, in the round's section parameter
    /// ([`crate::rib_march::section_of`]), exact but for rounding (row `PF9039`: the middles of
    /// the arcs do not tell them apart, as the long arc runs out over a rail and back onto the
    /// round's far side). A foot where the curve runs along the rail to [`TOUCH`] says nothing;
    /// feet that disagree are a cut that is not one arc, refused. Where the round has no such
    /// parameter the arcs' middles answer: the arc whose middle falls in the round's box `re`,
    /// where both do the one whose middle falls in the end face's box `fb` (row `BL7n-b`).
    #[allow(clippy::too_many_arguments)]
    fn inner_arc(
        &self,
        curve: &Curve,
        over: Extent1d,
        [surface, fs]: [&Surface; 2],
        [re, fb]: [&Extent2d; 2],
        f: FaceId,
        budget: &mut Budget,
    ) -> Result<CutArc, GeomError> {
        let ParamDomain::Bounded(dom) = curve.domain() else {
            return Ok(CutArc::Between(over));
        };
        let (lo, hi) = (dom.min(), dom.max());
        if !self.closes(curve) {
            return Ok(CutArc::Between(over));
        }
        // a foot at an end of the domain lies on the curve's closing point to the tolerance
        // (its inversion answers a few parameter ulps in; row `BL7n-b`)
        let at_end = |t: f64, end: f64| (curve.point(t) - curve.point(end)).length() <= self.tol;
        let other = match (at_end(over.min(), lo), at_end(over.max(), hi)) {
            (true, true) => None,
            (true, false) => Extent1d::new(over.max(), hi).map(CutArc::Between),
            (false, true) => Extent1d::new(lo, over.min()).map(CutArc::Between),
            (false, false) => Some(CutArc::Past(over)),
        };
        let Some(other) = other.filter(|x| x.length(dom) > 0.0) else {
            return Ok(CutArc::Between(over));
        };
        match self.leaves_toward(curve, over, surface, re, f, budget)? {
            Some(true) => return Ok(CutArc::Between(over)),
            Some(false) => return Ok(other),
            None => {}
        }
        let general = GeomError::RibNeedsGeneral {
            edge: self.lead(),
            face: f,
        };
        let refused = |cause| match cause {
            SurfaceError::Exhausted(x) => GeomError::Exhausted(x),
            SurfaceError::Stopped => GeomError::Stopped,
            _ => general,
        };
        let mut on = |s: &Surface, b: &Extent2d, t: f64| -> Result<bool, GeomError> {
            let d = s.domain();
            let periods = [d.u.period(), d.v.period()];
            let foot = s
                .invert(curve.point(t), None, None, budget, self.stop)
                .map_err(refused)?;
            Ok(in_box(foot.foot().at, b, periods))
        };
        let far = other.middle(dom);
        let round = [on(surface, re, over.mid())?, on(surface, re, far)?];
        let take = match round {
            [true, true] => !on(fs, fb, over.mid())? && on(fs, fb, far)?,
            [over_on, other_on] => !over_on && other_on,
        };
        Ok(if take { other } else { CutArc::Between(over) })
    }

    /// The pieces of the round `surface` over `re` cut by end face `f` (surface `fs`): the
    /// closed forms over the face's padded box where they answer, else the general
    /// intersector's branches over its own box (row `BL14h`; a padded box can wrap a
    /// periodic surface onto itself), each certified to the resolution's approximation
    /// tolerance on its intersection and on both surfaces, as the Boolean holds its traced
    /// edges; under [`Proofs::Sample`] (the run's proofs) the branches' spans are taken by the
    /// pin's span test instead (the decision site `MarchCert`, row PF3784), each piece marked.
    fn cut_pieces(
        &self,
        surface: &Surface,
        re: &Extent2d,
        f: FaceId,
        fs: &Surface,
        [fe, raw]: [&Extent2d; 2],
        traced: bool,
        budget: &mut Budget,
    ) -> Result<Vec<CutPiece>, GeomError> {
        let e = self.lead();
        let general = GeomError::RibNeedsGeneral { edge: e, face: f };
        // the closed forms read at the approximation tolerance the pieces are certified to: a
        // plane within the zone of square to a cylinder's axis cuts it in an ellipse, not the
        // circle the zone would read, which lies off the plane by more (row `PF1006`); half a
        // resolution is always one, so `self.res` is never taken
        let fine = Resolution::new(self.res.approx()).unwrap_or(self.res);
        match analytic::intersect(surface, re, fs, fe, [Accuracy::ZERO; 2], fine) {
            // A near pair's curve ([`IntersectionCurve::near`]) is the general one's to cut, but
            // where the closed form proves how far it stands from the two surfaces: that is what
            // a rib records, as a traced one's (two rounds of one radius, their axes a rounding
            // apart, meet in ellipses on both to that rounding; a trace stands further off).
            Closed::Solved(Intersection::Pieces { curves, .. })
                if curves
                    .iter()
                    .all(|c| c.near == Length::ZERO || c.on_surfaces.is_some()) =>
            {
                Ok(curves
                    .into_iter()
                    .map(|p| CutPiece {
                        curve: p.curve,
                        traced: None,
                        loose: false,
                        traced_bound: None,
                        decided: None,
                        stands: None,
                        walls: p.on_surfaces,
                    })
                    .collect())
            }
            Closed::Solved(
                Intersection::Empty | Intersection::Coincident(_) | Intersection::Mixed { .. },
            ) => Err(general),
            // the closed forms only (a tangent end's cut, row PF4272): the march is tried
            // before the general intersector
            _ if !traced => Err(general),
            _ => {
                let within = self.res.approx();
                // a loose piece is refused below, so its runs are not refitted (SD293). The
                // decision site MarchCert's fork at the rib cut (row PF3784): under
                // Proofs::Sample the march takes its spans by the pin's span test, and the mark
                // is recorded on the rib (`CutPiece::decided`). A sampled arm's refusal refuses
                // the cut as the Prove arm's does.
                let mut decided = None;
                let traced = scx_ssi::general::intersect_within_under(
                    surface,
                    re,
                    fs,
                    raw,
                    [Accuracy::ZERO; 2],
                    self.res,
                    within,
                    self.proofs,
                    budget,
                    self.stop,
                )
                .map(|d| d.settle_with(|m| decided = Some(m.site().basis())))
                .map_err(|r| match r.error {
                    SsiError::Budget(x) => GeomError::Exhausted(x),
                    SsiError::Stopped => GeomError::Stopped,
                    cause => GeomError::RibTrace {
                        edge: e,
                        face: f,
                        cause,
                    },
                })?;
                let mut out = Vec::with_capacity(traced.branches.len());
                let owed = crate::retried::trace_owes(&traced);
                for b in traced.branches {
                    let c = &b.certificate;
                    // judged by what the pin's span test read where the sampled arm took the
                    // spans, unless the recorded bounds pass the zone (ruling 12-13 (A), row
                    // PF3824): the body is the pin's, its edge records the bounds
                    let (to, on) = c.judged(self.res.zone());
                    let loose = !(to <= within)
                        || on
                            .iter()
                            .any(|o| matches!(o, TracedOn::Within(w) if !(*w <= within)));
                    let stands = traced_stands([surface, fs], c);
                    out.push(CutPiece {
                        curve: Curve::Nurbs(b.curve),
                        traced: Some(b.pcurves),
                        loose,
                        traced_bound: Some((c.curve, owed)),
                        decided,
                        stands: Some(stands),
                        walls: None,
                    });
                }
                Ok(out)
            }
        }
    }

    /// The blend's net over `along`, run on over the run's closing pieces (research 80
    /// `BL52d`): built over the spans, then closed. With it, the basis its bounds are recorded
    /// with where they are not certified: the pin's sampled fit as parity debt
    /// ([`Self::sampled_net`], chosen before the net is built, [`Basis::Sampled`]), or under
    /// [`Proofs::Defer`] the same sampled fit in place of the certified net at the caller's
    /// choice ([`Blend::to_nurbs_deferred`], research 99 §9.1a option (b), row PF2482):
    /// [`Basis::Deferred`] naming the span certificates skipped, unless the net built is an
    /// exact one (a revolved or walled round), which proves nothing by refinement.
    ///
    /// Row PF5338: a net over a valley's change-over its run passed ([`Run::valleys`]) is
    /// refused ([`GeomError::Valley`]): here, where the net is built, so the chain's assembly
    /// and its cap cuts have run first and a valley they cut off does not refuse it. A face's
    /// net is split at each ([`build_face`], s4c), so only a net across one is refused (one
    /// that ends on one is a piece's).
    fn closing_net(
        &self,
        along: Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(BlendNet, Option<Basis>), GeomError> {
        let ts = self.run.valleys().iter().map(|v| v.t);
        let inside = ts.filter(|t| along.min() < *t && *t < along.max());
        if let Some(refused) = valley_refusal(self.lead(), inside) {
            return Err(refused);
        }
        self.open_net(along, budget, stop)
            .map_err(|cause| GeomError::Net {
                edge: self.lead(),
                cause,
            })
    }

    /// [`Ctx::closing_net`]'s net, the run's valleys passed.
    fn open_net(
        &self,
        along: Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(BlendNet, Option<Basis>), NetError> {
        let closes: Vec<_> = self.run.closes().into_iter().flatten().collect();
        let open = closes.iter().try_fold(along, |a, c| {
            let [t0, t1] = c.t();
            if t1 > t0 {
                Extent1d::new(a.min(), t0)
            } else {
                Extent1d::new(t0, a.max())
            }
        });
        let open = open.ok_or(NetError::Refused)?;
        let owed = self.sampled_net();
        let (joints, stations) = (self.run.joints(), self.run.stations());
        let (tol, fit) = (self.tol, self.fit);
        let mut decided = None;
        let net = match owed {
            Some(_) => self
                .blend
                .to_nurbs_sampled(open, joints, stations, tol, fit, budget, stop)?,
            // a turn mitre's solve (rows PF2539, PF3747) or a crease ring's choice of loops
            // (row PF3782) decides on this net: certified, or
            // under Proofs::Sample the pin's sampled fit, the decisions then the pin's
            None if self.net == NetBy::Turn => {
                let ask = NetAsk {
                    blend: self.blend,
                    along: open,
                    joints,
                    stations,
                    tol,
                    fit,
                };
                self.proofs
                    .fork_decision(
                        DecisionSite::TurnNet,
                        &mut (&mut *budget, stop),
                        ask,
                        |run, ask| ask.certified(run.0, run.1).map_err(NetRefusal::from),
                        |run, lic, ask| sampled::turn_net(lic, &ask, run.0, run.1),
                    )
                    // a refused net refuses the chain (`GeomError::Net`) as the certified
                    // net's would: nothing is built to carry the mark, and no caller reads a
                    // net's refusal as a route to another build
                    .map_err(NetRefusal::cause)?
                    .settle_with(|mark| decided = Some(mark.site().basis()))
            }
            None if self.proofs.defers() => self
                .blend
                .to_nurbs_deferred(open, joints, stations, tol, fit, budget, stop)?,
            None => self
                .blend
                .to_nurbs_across(open, joints, stations, tol, fit, budget, stop)?,
        };
        let net = if closes.is_empty() {
            net
        } else {
            net.closed(&closes)?
        };
        // a debt kind's net is Sampled; the decision site SampledTrace's (row PF3742) is
        // Decided, the basis its site's mark records
        let basis = match owed {
            Some(owed) => Some(owed.site().map_or(Basis::Sampled { owed }, Site::basis)),
            // the sampled arm's net decided the mitre or the ring, unless it is the exact net (a revolved
            // or walled round), which both arms build alike (`Blend::to_nurbs_deferred`)
            None => net.deferred().map(|(_, basis)| decided.unwrap_or(basis)),
        };
        Ok((net, basis))
    }

    /// Where the net is the pin's sampled fit whatever its proof would give, the proof it
    /// owes: across a face's own seam (research 80 `SE1j`, [`Owed::TraceAtSeam`]), on a
    /// trace its box test held under the rails' steps (row `BB1b`,
    /// [`Owed::TraceContraction`]), from a first station on a knot line its rails do not
    /// cross to first order (row PF5537, [`Owed::TraceAlongKnot`]), traced sampled because the caller samples (row PF3742,
    /// [`Owed::SampledTrace`]), up to a closing piece on a net support (row PF840,
    /// [`Self::vanishes_on_a_net`], [`Owed::VanishingNet`]), or a chamfer held along a face's
    /// sections ([`Blend::held_along`], rows `PF5145`, `PF5550`, ruling D59: each foot stands its
    /// distance along its face's section, a length read by quadrature with no enclosure;
    /// [`Owed::ChamferAlong`], which its rails owe too, row `PF6732`; turned about the spine's
    /// axis, [`held_revolution`], [`Owed::HeldRevolutionFit`]), or a law read along its edge's
    /// arc length by the sampled map (row PF5833, [`Owed::LawArcLength`]). Each is read from the run and
    /// its supports, before any net is built.
    fn sampled_net(&self) -> Option<Owed> {
        // each kind spelled out, so the sampled ledger finds its site
        match self.run.sampled() {
            // a decision site's kind (only the fork's sampled arm writes one on a run): its
            // mark is the net's, so a re-run under Prove still rebuilds it
            Some(owed) if owed.site().is_some() => Some(owed),
            // a held chamfer turned about its spine's axis owes its exact revolution net,
            // which would read its feet in closed form and trace nothing (row PF6261): the
            // trace's own debts go with it
            _ if self.blend.held_along() && held_revolution(self.blend, self.tol) => {
                Some(Owed::HeldRevolutionFit)
            }
            Some(Owed::TraceContraction) => Some(Owed::TraceContraction),
            Some(Owed::TraceAlongKnot) => Some(Owed::TraceAlongKnot),
            Some(Owed::ChamferAlong) => Some(Owed::ChamferAlong),
            Some(_) => Some(Owed::TraceAtSeam),
            None if self.blend.law_along() => Some(Owed::LawArcLength),
            None => self.vanishes_on_a_net().then_some(Owed::VanishingNet),
        }
    }

    /// Whether the run ends in a closing piece (research 80 `BL52d`), crosses no rail joint,
    /// and runs on a support with no closed form (a NURBS or procedural face): the round of a
    /// round (row PF840). Nothing bounds such a net near its vanishing end. There the supports
    /// turn tangent and the station system singular, so a span's series widen faster than its
    /// length narrows and the certified net stops at the bisection floor over hundreds of
    /// spans (383 of 4139, about 2 s, on the concave-first peg at r 2); and on a net support
    /// no rail has a closed form to stand in for the net's bound. So the net is the pin's
    /// sampled fit from the start ([`Owed::VanishingNet`]), read off the run and its supports
    /// before anything is built. On analytic supports the rails' closed forms hold whatever
    /// the net's proof gives, and the net stays the certified one.
    fn vanishes_on_a_net(&self) -> bool {
        self.run.closes().iter().any(Option::is_some)
            && self.run.joints().is_empty()
            && self
                .blend
                .supports()
                .iter()
                .any(|s| matches!(s.surface(), Surface::Nurbs(_) | Surface::Procedural(_)))
    }

    /// Row `PF997` (the pin's `leaves_past_an_end`): the end of this run (the run before a
    /// link past the chain's end) at their join, where both rails left onto end face `f`
    /// before it, on the net `surface` whose `section` at the join still dips below the face.
    /// The section crosses the face at `q0` (rail 0's side) and `q1`; the face cuts the net
    /// from rail 0's end to `q0` and from `q1` to rail 1's end, and the section runs between
    /// them. The lens is the end link's net (`link`, its rails on their supports continued),
    /// cut by the face from `q0` round its tip to `q1`. Refused as [`GeomError::PastEnd`]
    /// where the section does not cross the face at two points, or the link's net is the
    /// pin's sampled fit; the cuts as any end face's ([`Self::cut_between`]).
    #[allow(clippy::too_many_arguments)]
    fn lens(
        &self,
        surface: &Surface,
        rails: &[FaceRail; 2],
        end: usize,
        section: Rib,
        f: FaceId,
        (link, gone): (&Run, VertexId),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<([Rib; 3], Lens), GeomError> {
        let refused = GeomError::PastEnd {
            edge: link.lead(),
            face: f,
        };
        let general = GeomError::RibNeedsGeneral {
            edge: self.lead(),
            face: f,
        };
        let face = self.body.face(f).ok_or(general)?;
        let fe = face.uv_box().as_ref().and_then(padded).ok_or(general)?;
        let hits = match scx_surface::intersect_curve(
            section.curve(),
            &section.over(),
            face.surface(),
            &fe,
            self.res,
            budget,
            stop,
        ) {
            Ok(hits) => hits,
            Err(SurfaceError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(GeomError::Stopped),
            Err(_) => return Err(refused),
        };
        let crossings: Vec<(f64, Point3)> = hits
            .into_iter()
            .filter_map(|h| match h {
                CurveSurfaceHit::Point { t, point, .. } => Some((t, point)),
                CurveSurfaceHit::Overlap { .. } => None,
            })
            .collect();
        let &[a, b] = crossings.as_slice() else {
            return Err(refused);
        };
        // q0 is the crossing on rail 0's side of the section
        let [r0, r1] = rails;
        let v0 = r0.on_blend().point(r0.over().mid()).y;
        let ((v_0, q0), (v_1, q1)) = if (a.0 - v0).abs() <= (b.0 - v0).abs() {
            (a, b)
        } else {
            (b, a)
        };
        let (net, re) = exact_net(surface).ok_or(general)?;
        let (p0, p1) = (r0.end_point(end), r1.end_point(end));
        let march = self.march();
        let cut0 = self.cut_between(&net, &re, f, [p0, q0], OnFace::Within, None, march, budget)?;
        let cut1 = self.cut_between(&net, &re, f, [q1, p1], OnFace::Within, None, march, budget)?;
        let over = Extent1d::new(v_0.min(v_1), v_0.max(v_1))
            .filter(|x| x.length() > 0.0)
            .ok_or(refused)?;
        let section = Rib { over, ..section };
        // the lens: the end link's net over its run, cut round its tip
        // the lens's net is cut to decide the end, so it is proved (research 99 §3)
        let on = Ctx {
            run: link,
            blend: link.blend(),
            crossed: [false; 2],
            mixed: [false; 2],
            gone: [None; 2],
            proofs: Proofs::Prove,
            ..*self
        };
        let (Some(first), Some(last)) = (link.spans().first(), link.spans().last()) else {
            return Err(refused);
        };
        let span = Extent1d::new(first.t()[0], last.t()[1]).ok_or(refused)?;
        let (lnet, owed) = on.closing_net(span, budget, stop)?;
        if owed.is_some() || lnet.sampled().is_some() {
            return Err(refused);
        }
        let lens = Surface::Procedural(Arc::new(on.oriented(lnet, span, span.mid())?));
        let (lexact, lre) = exact_net(&lens).ok_or(refused)?;
        let cut = on.cut_between(
            &lexact,
            &lre,
            f,
            [q0, q1],
            OnFace::Within,
            None,
            march,
            budget,
        )?;
        Ok((
            [cut0, section, cut1],
            Lens {
                edge: link.lead(),
                end: gone,
                surface: lens,
                blend: link.blend().clone(),
                cut,
            },
        ))
    }

    /// The net as a procedural blend surface turned so its normal agrees with support 0's
    /// at its rail at spine parameter `t` ([`facing`]).
    fn oriented(&self, net: BlendNet, along: Extent1d, t: f64) -> Result<Procedural, GeomError> {
        let e = self.lead();
        let orient = GeomError::Orient { edge: e };
        let [s0, _] = self.blend.supports();
        let want = s0
            .surface()
            .normal(s0.rail().point(t), ABOVE)
            .ok_or(orient)?;
        let u = net.leader().u(along.mid());
        facing(net, u, want.into()).map_err(|f| match f {
            Some(cause) => GeomError::Surface { edge: e, cause },
            None => orient,
        })
    }

    /// The short rails of a net's ends ([`Ctx::short`], row `PF823`): an end on two faces
    /// whose shared edge does not meet the net between its rails, met and cut on the net's
    /// exact form (`exact_net`; the procedural surface has no intersector). A rail found short
    /// is cut back to its crossing; its bound and pcurves, kept over its whole run, hold over
    /// the part. `None` at an end that is not so, or where the net has no exact form.
    fn net_shorts(
        &self,
        surface: &Surface,
        rails: &mut [FaceRail; 2],
        ends: &[EndAt; 2],
        budget: &mut Budget,
    ) -> Result<[Option<ShortRail>; 2], GeomError> {
        let mut shorts = [None, None];
        let two = |at: &EndAt| matches!(at, EndAt::Cuts(_, c) if c.faces.len() == 2);
        if !ends.iter().any(two) {
            return Ok(shorts);
        }
        let Some((net, re)) = exact_net(surface) else {
            return Ok(shorts);
        };
        for (end, (at, slot)) in ends.iter().zip(&mut shorts).enumerate() {
            if let EndAt::Cuts(_, chain) = at
                && chain.faces.len() == 2
            {
                let shared = match self.met(&net, &re, rails, end, chain, budget)? {
                    Met::Between => continue,
                    Met::AtRail(k) => Some(k),
                    Met::Off => None,
                };
                *slot = self.short(&net, &re, rails, end, chain, shared, budget)?;
            }
        }
        for (end, s) in shorts.iter().enumerate() {
            if let Some(s) = s
                && let Some(r) = rails.get_mut(s.rail)
            {
                let o = r.over;
                let (a, b) = if end == 0 {
                    (s.t, o.max())
                } else {
                    (o.min(), s.t)
                };
                r.over = Extent1d::new(a, b)
                    .filter(|x| x.length() > 0.0)
                    .ok_or_else(|| GeomError::Empty { edge: self.lead() })?;
            }
        }
        Ok(shorts)
    }

    /// The net over `wide` (the run's span `along`, or more where the trace ran on past an
    /// end, row `PF1008`), with its rails over `overs` and its ends at `along`'s.
    #[allow(clippy::too_many_arguments)]
    fn on_net(
        &self,
        wide: Extent1d,
        along: Extent1d,
        overs: [Extent1d; 2],
        (ends, caps): ([EndAt; 2], [Option<CrestAt>; 2]),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BlendFace, GeomError> {
        let [o0, _] = overs;
        let n = self.shared_net(wide, along, o0.mid(), budget, stop)?;
        self.on_shared(&n, along, overs, (ends, caps), None, budget)
    }

    /// The net over `wide` that faces keep over `along` (the run's span, or the hull of a
    /// group's members', row `PF2489`), certified as [`Ctx::on_net`] reads it and turned to
    /// face support 0's side at spine parameter `t`: one surface, which every face built on
    /// it ([`Ctx::on_shared`]) holds by the same `Arc`.
    fn shared_net(
        &self,
        wide: Extent1d,
        along: Extent1d,
        t: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<SharedNet, GeomError> {
        let (net, owed) = self.closing_net(wide, budget, stop)?;
        // a held chamfer's net run on past its faces may lose its walls there (row PF1992): it ends
        // before its first span over the tolerance beyond them, which no face may state for its own.
        // A cut that needs the net there finds none and is refused
        let clear = net.clear_about(along).filter(|_| self.blend.held_along());
        let (net, wide) = match clear {
            Some(part) => {
                let edge = self.lead();
                let net = net.edited(part, budget, stop);
                (net.map_err(|cause| GeomError::Net { edge, cause })?, part)
            }
            None => (net, wide),
        };
        // where the march read the rails' exits by samples (the decision site ExitSamples,
        // row PF4301), the faces built from the run are Decided as its mark records
        let owed = match self.run.exits().and_then(Owed::site).map(Site::basis) {
            Some(exits) => Some(owed.map_or(exits, |b| exits.join(b))),
            None => owed,
        };
        // where it read a span past the edge's end as holding no exit, that end station not
        // proved (the decision site ExitPastEnd, row PF4311), likewise
        let owed = match self
            .run
            .exit_past_end()
            .and_then(Owed::site)
            .map(Site::basis)
        {
            Some(past) => Some(owed.map_or(past, |b| past.join(b))),
            None => owed,
        };
        // where its spine runs on a curve two faces meet in, measured between its places (row
        // PF5548), likewise
        let owed = match self.run.rim() {
            Some(rim) => {
                let rim = Basis::Sampled { owed: rim };
                Some(owed.map_or(rim, |b| rim.join(b)))
            }
            None => owed,
        };
        // what a run joined over several links owes beside its first link's own (row PF9143)
        let owed = match self.run.joined_debts().basis() {
            Some(joined) => Some(owed.map_or(joined, |b| b.join(joined))),
            None => owed,
        };
        // over closing pieces (research 80 `BL52d`) the net and rails are certified forward
        // only before them; insert records the pieces' backward bound. Where the trace ran
        // on past an end (row PF1008), the rails are bounded over the run's own span, the
        // cuts over theirs (below)
        let net_bound = kept_bound(&net, wide, along, None);
        // far out a net whose certificate stops at the bisection floor is kept with its
        // sampled distance, the rails' bounds then sampled (row `MR1z`, `Owed::FarNetSpan`)
        // a deferred net (row PF2482) is kept with its sampled distance as the sampled one is,
        // the rails' bounds then deferred
        let stated = net.sampled().or_else(|| net.deferred().map(|(s, _)| s));
        let (net_bound, sampled) = match (stated.zip(owed), net_bound) {
            // one with a span no halving brought under its tolerance owes that beside what its
            // run owes (row PF7425); under a decision the rail's own record states the gap too
            // ([`BlendFace::net_overrun`])
            (Some((s, basis)), _) if net.is_over_tolerance() => {
                (Some(s), Some(with_overrun(basis)))
            }
            (Some((s, basis)), _) => (Some(s), Some(basis)),
            // a certified net's bound on a run whose exits were sampled (ExitSamples) keeps
            // the run's mark; otherwise there is none
            (None, Some(b)) => (Some(b), owed),
            (None, None) => net.far_sampled().map_or((None, None), |s| {
                let far = Basis::Sampled {
                    owed: Owed::FarNetSpan,
                };
                (Some(s), Some(owed.map_or(far, |b| b.join(far))))
            }),
        };
        // in place, a net whose certificate stops at the bisection floor with sampled
        // distances within the fit tolerance: a rail no other reading bounds is kept with
        // that distance, the face then sampled (the pin's #2406 r 1.9, near a focal offset,
        // `Owed::NetSpanFloor`)
        let floor = if net_bound.is_none() {
            kept_floor(&net, wide, along, self.tol)
        } else {
            None
        };
        // the net's `u` at a spine parameter: itself, or on a revolution net the arcs map's
        // (ruled 12-06, "exact rational rounds, amended")
        let leader = net.leader();
        let foot = net.walled_foot().cloned();
        let p = self.oriented(net, along, t)?;
        let proof = p.proof();
        let grid = p.net().clone();
        let surface = Surface::Procedural(Arc::new(p));
        Ok(SharedNet {
            surface,
            wide,
            lost: clear.is_some(),
            grid,
            leader,
            proof,
            net_bound,
            sampled,
            floor,
            foot,
        })
    }

    /// The two rails of a face on the shared net `n`, over `overs`, and the one basis both
    /// their bounds are read under ([`BlendFace::sampled`]).
    fn net_rails(
        &self,
        n: &SharedNet,
        overs: [Extent1d; 2],
        budget: &mut Budget,
    ) -> Result<NetRails, GeomError> {
        let orient = GeomError::Orient { edge: self.lead() };
        let (surface, grid, leader) = (&n.surface, &n.grid, n.leader);
        let d = grid.domain();
        let (vmin, vmax) = (d.y_interval().min(), d.y_interval().max());
        let mut read = Vec::with_capacity(2);
        let mut rail_vs = Vec::with_capacity(2);
        let sides = self
            .blend
            .supports()
            .iter()
            .zip(self.run.faces())
            .zip(overs);
        let extrusion = self.blend.extrusion_round();
        let closes: Vec<[f64; 2]> = self
            .run
            .closes()
            .iter()
            .flatten()
            .map(scx_surface::blend::TangentClose::t)
            .collect();
        let mut feet = NetFeet::new(grid, leader, overs, &closes);
        for (i, ((s, face), over)) in sides.enumerate() {
            budget.charge(1)?;
            let t = over.mid();
            let foot = s.surface().point(s.rail().point(t));
            let near = |v: f64| (surface.point(Point2::new(leader.u(t), v)) - foot).length();
            let v = if near(vmin) <= near(vmax) { vmin } else { vmax };
            rail_vs.push(v);
            let (curve, copied, on_blend) = if let Leader::Arcs(arcs) = leader {
                // on a revolution net the rail is its foot on the net turned about the axis:
                // the spine's coaxial copy by the spine's own parameter, exactly (the net's
                // row at `v` is the same circle by the arcs parameter), and its pcurve the
                // line at `v` seen through the arcs map
                let on = surface.point(Point2::new(leader.u(t), v));
                let curve = (self.blend.spine().single())
                    .and_then(|s| crate::closed::rigid(s, on, t))
                    .ok_or(orient)?;
                let line = AngleLine2::new(arcs, AngleAxis::U, 0.0, Sense::Forward, v, 0.0)
                    .map_err(|_| orient)?;
                (curve, 0.0, Curve2::AngleLine(line))
            } else {
                let row = grid.iso(ParamAxis::V, v).map_err(|_| orient)?;
                // On an extruded wall the rail is the spine moved: its exact copy, the
                // net's row within `copied` of it (row PF1126)
                let copy = extrusion.filter(|x| x.wall() == i).and_then(|x| {
                    // an extruded wall's round has a single spine ([`Blend::extrusion_round`])
                    wall_copy(
                        self.blend.spine().own(),
                        &row,
                        over,
                        x.normal(),
                        x.radius(),
                        self.tol,
                    )
                });
                // On the plane of a walled net the rail is the plane foot as the fit gave it,
                // its knots once: the pin's plane rail (`wall_and_plane_round`, row PF4609),
                // the net's row (the same curve in Bézier form) within `copied` of it
                let copy = copy.or_else(|| {
                    extrusion
                        .filter(|x| x.wall() != i)
                        .and(n.foot.as_ref())
                        .and_then(|f| foot_copy(f, &row, over, self.tol))
                });
                let line =
                    Line2::new(Point2::new(0.0, v), Vec2::new(1.0, 0.0)).map_err(|_| orient)?;
                let line = Curve2::Line(line);
                let (curve, copied) = if let Some(copy) = copy {
                    copy
                } else {
                    let row = Curve::Nurbs(Arc::new(row));
                    // Along a line of the support's own net the rail is that line: nothing is
                    // copied, and its gap to the support is read off the line itself below
                    let own = if self.swap(face).is_none() {
                        self.support_line(s, surface, (&row, &line), over, budget)?
                    } else {
                        None
                    };
                    (own.unwrap_or(row), 0.0)
                };
                (curve, copied, line)
            };
            read.push((s, face, over, curve, copied, on_blend));
        }
        // the face's one basis is settled before either rail's gap is read: a net kept at the
        // floor is sampled for both its rails if one of them needs its bound, whichever is
        // read first. Settled at the second rail, the first's closed form had been stated 0 as
        // on a certified net (row PF6788)
        // perf: a closed form looked for twice a rail, only on a net kept at the floor
        let (net_bound, sampled) = match (n.net_bound, n.floor) {
            (None, Some(f))
                if read
                    .iter()
                    .any(|(s, face, over, curve, ..)| !self.closes_on(s, *face, curve, *over)) =>
            {
                let at_floor = Basis::Sampled {
                    owed: Owed::NetSpanFloor,
                };
                (Some(f), Some(at_floor))
            }
            _ => (n.net_bound, n.sampled),
        };
        let traced = net_bound.map(|b| b + self.run.bound());
        let mut rails = Vec::with_capacity(2);
        for (s, face, over, curve, copied, on_blend) in read {
            let placed = self.on_support(
                s,
                face,
                &curve,
                over,
                traced,
                sampled.is_some(),
                &mut feet,
                budget,
            )?;
            let (on_support, closed_form, bound) =
                self.on_copies(s, face, placed, (&curve, over), budget)?;
            rails.push(FaceRail {
                face,
                curve,
                over,
                on_blend,
                on_support,
                closed_form,
                bound: bound.map(|b| b + copied),
                pole: false,
            });
        }
        Ok(NetRails {
            rails: rails.try_into().map_err(|_| orient)?,
            rail_vs,
            sampled,
        })
    }

    /// A face on the shared net `n` (built over its `wide`), its rails over `overs` and its ends
    /// at `along`'s: [`Ctx::on_net`]'s face, on a net another face may hold too (row
    /// `PF2489`). `group`, the span of the group's members' own parts where the face is one of
    /// a group's faces, the net over the group (`wide`, which runs on past the group's own ends
    /// where a member's run does, row PF1008).
    #[allow(clippy::too_many_arguments)]
    fn on_shared(
        &self,
        n: &SharedNet,
        along: Extent1d,
        overs: [Extent1d; 2],
        (ends, caps): ([EndAt; 2], [Option<CrestAt>; 2]),
        group: Option<Extent1d>,
        budget: &mut Budget,
    ) -> Result<BlendFace, GeomError> {
        let e = self.lead();
        let orient = GeomError::Orient { edge: e };
        let (leader, proof, wide) = (n.leader, n.proof, n.wide);
        let surface = n.surface.clone();
        let grid = &n.grid;
        let d = grid.domain();
        let (vmin, vmax) = (d.y_interval().min(), d.y_interval().max());
        let NetRails {
            mut rails,
            rail_vs,
            sampled,
        } = self.net_rails(n, overs, budget)?;
        // a cut across a seam of its end face is two cuts, as on an exact round (`on_round`)
        // perf: a walk of the edges at each cut end, and a foot search there only where the
        // walk meets a seam of the end face; not measured (row PF6613)
        let ends = self.across_end_seams(ends, &rails, &|| exact_net(&surface), budget)?;
        // an end whose one face's surface cuts a rail before the other face is reached, as on
        // a round (row PF823, PF820's on a net): judged on the net's exact form, that rail
        // then ends there
        let shorts = self.net_shorts(&surface, &mut rails, &ends, budget)?;
        let section = |t: f64, budget: &mut Budget| -> Result<Rib, GeomError> {
            budget.charge(1)?;
            let u = leader.u(t);
            let row = grid.iso(ParamAxis::U, u).map_err(|_| orient)?;
            let over = Extent1d::new(vmin, vmax).ok_or(orient)?;
            Ok(Rib {
                grown: None,
                curve: Curve::Nurbs(Arc::new(row)),
                over,
                on_blend: Curve2::Line(
                    Line2::new(Point2::new(u, 0.0), Vec2::new(0.0, 1.0)).map_err(|_| orient)?,
                ),
                on_face: None,
                sampled: None,
                stands: None,
                standoff: None,
                corner: None,
            })
        };
        // a group member's (`group`): the shared net's box cut back to this face's own part
        // on the sides it meets the group's other faces, so an end face cut over the whole net
        // does not also meet it over another member's part. A side at the group's own end is
        // left whole: the net runs on there past the members' parts where a run does (row
        // PF1008), and the end face's cut runs on over it (row PF2544)
        let own_part = |re: Extent2d| -> Extent2d {
            let Some(group) = group else {
                return re;
            };
            let x = re.x_interval();
            let (u0, u1) = (leader.u(along.min()), leader.u(along.max()));
            let (lo, hi) = (u0.min(u1), u0.max(u1));
            let up = u1 >= u0;
            // the group's lower and upper spine ends, as `u` runs
            let (low_inner, high_inner) = if up {
                (along.min() > group.min(), along.max() < group.max())
            } else {
                (along.max() < group.max(), along.min() > group.min())
            };
            let min = if low_inner { lo.max(x.min()) } else { x.min() };
            let max = if high_inner { hi.min(x.max()) } else { x.max() };
            Extent1d::new(min, max).map_or(re, |x| re.with_x_interval(x))
        };
        // row PF8844: a run along part of a closed curve runs on past both its ends, and where the
        // net is then longer than one turn of that curve it holds the stretch it overlaps in twice,
        // a turn apart. An end face met there cuts both copies, and the rails end on one: the net
        // is cut within half a turn of the middle of the rails' two ends, one turn in all. Rails
        // that end a turn or more apart have no such window that holds both, and keep the net
        let own_turn = |re: Extent2d, rails: &[FaceRail; 2], end: usize| -> Extent2d {
            let Some(turn) = (self.blend.spine().single()).and_then(|c| c.domain().period()) else {
                return re;
            };
            if wide.length() <= turn {
                return re;
            }
            let [a, b] = rails
                .each_ref()
                .map(|r| if end == 0 { r.over.min() } else { r.over.max() });
            if (a - b).abs() >= turn {
                return re;
            }
            let t = 0.5 * (a + b);
            let [p, q] =
                [t - 0.5 * turn, t + 0.5 * turn].map(|t| leader.u(t.clamp(wide.min(), wide.max())));
            let x = re.x_interval();
            Extent1d::new(p.min(q).max(x.min()), p.max(q).min(x.max()))
                .map_or(re, |x| re.with_x_interval(x))
        };
        let mut out = Vec::with_capacity(2);
        let mut crests = caps.into_iter();
        for (end, (at, short)) in ends.into_iter().zip(shorts).enumerate() {
            let pre = crests.next().flatten();
            let (at, under) = at.whole_cut();
            let made = match at {
                EndAt::Cuts(vertex, _) if let Some(s) = short => FaceEnd::Cut {
                    vertex,
                    face: s.face,
                    rib: s.rib,
                },
                EndAt::Join(vertex, t) => FaceEnd::Join {
                    vertex,
                    rib: section(t, budget)?,
                },
                EndAt::JoinCut(vertex, frame) => {
                    let f = rails[0].face;
                    let general = GeomError::RibNeedsGeneral { edge: e, face: f };
                    let (net, re) = exact_net(&surface).ok_or(general)?;
                    // the cut on the net continued past its `u` side (row PF1671): the same
                    // surface on the net's domain, its end pieces run on over the box widened
                    // by the rails' spread, so the intersector meets a cut that grazes that side
                    // on a surface, not on the net read past its knots
                    let wide = join_box(re, &rails, end).ok_or(general)?;
                    let net = scx_surface::extend(&net, wide)
                        .map_err(|_| general)?
                        .surface;
                    let rib = self.square_cut(&net, Some(wide), &rails, end, (f, frame), budget)?;
                    FaceEnd::Join { vertex, rib }
                }
                EndAt::Seam(vertex, t) => FaceEnd::Seam {
                    vertex,
                    rib: section(t, budget)?,
                },
                EndAt::Valley(t, own, lune) => FaceEnd::Valley {
                    lune,
                    t,
                    rib: section(own, budget)?,
                    cap: None,
                },
                EndAt::Cut(vertex, f) => {
                    let general = GeomError::RibNeedsGeneral { edge: e, face: f };
                    let fs = self.body.face(f).ok_or(general)?.surface();
                    // the net's end section is the cut where the end face is a plane that
                    // holds it: on a plane any curve has the closed form, and only a curve
                    // on it does
                    let t = if end == 0 { along.min() } else { along.max() };
                    let held = match fs {
                        Surface::Plane(_) => {
                            let mut rib = section(t, budget)?;
                            let on_face = pcurve_of(rib.curve(), fs, rib.over(), self.res).ok();
                            on_face.map(|pc| {
                                rib.on_face = Some(pc);
                                rib
                            })
                        }
                        _ => None,
                    };
                    let rib = if let Some(rib) = held {
                        rib
                    } else {
                        // else the net cut by the face, through both rails' ends (row BL7p)
                        let (net, re) = exact_net(&surface).ok_or(general)?;
                        let re = own_turn(own_part(re), &rails, end);
                        self.round_cut(&net, Some(&re), &rails, end, Some(vertex), f, budget)?
                    };
                    let rib = self.rails_meet_rib(&mut rails, end, rib, budget)?;
                    FaceEnd::Cut {
                        vertex,
                        face: f,
                        rib,
                    }
                }
                // Use the fitted section for both the cap and the cut,
                // including a partial section ending on the stop plane.
                EndAt::Crest(vertex, f, k) => {
                    let general = GeomError::RibNeedsGeneral { edge: e, face: f };
                    let pre = pre.ok_or(GeomError::RunOut {
                        edge: e,
                        face: f,
                        end: Some(vertex),
                    })?;
                    let (net, _) = exact_net(&surface).ok_or(general)?;
                    let (pre, rib) = self.net_crest(&rails, end, (f, k), pre, &section, budget)?;
                    self.round_crest(&net, &rails, end, (vertex, f, k), pre, rib, budget)?
                }
                // a spoke end on a net is no exact section by two faces
                EndAt::Spoke(_, f, _) => {
                    return Err(GeomError::RibNeedsGeneral { edge: e, face: f });
                }
                EndAt::Cuts(vertex, chain) => {
                    let general = GeomError::RibNeedsGeneral {
                        edge: e,
                        face: chain.head.0,
                    };
                    let (net, re) = exact_net(&surface).ok_or(general)?;
                    let re = own_turn(own_part(re), &rails, end);
                    let (cuts, chain) =
                        self.round_cuts(&net, Some(&re), &rails, end, &chain, budget)?;
                    FaceEnd::Cuts {
                        vertex,
                        edges: chain.edges().into(),
                        faces: chain.faces().into(),
                        cuts: cuts.into_boxed_slice(),
                        spoke: None,
                    }
                }
                EndAt::Lens(vertex, f, link) => {
                    let t = if end == 0 { along.min() } else { along.max() };
                    let sec = section(t, budget)?;
                    let (link, gone) = *link;
                    let (ribs, lens) = self.lens(
                        &surface,
                        &rails,
                        end,
                        sec,
                        f,
                        (&link, gone),
                        budget,
                        self.stop,
                    )?;
                    FaceEnd::Lens {
                        vertex,
                        face: f,
                        ribs: Box::new(ribs),
                        lens: Box::new(lens),
                    }
                }
                EndAt::Corner(vertex) => FaceEnd::Corner { vertex },
                EndAt::Capped(vertex, t, wall) => FaceEnd::Capped {
                    vertex,
                    rib: section(t, budget)?,
                    wall,
                },
                EndAt::Open(vertex, t) => FaceEnd::Open {
                    vertex,
                    rib: section(t, budget)?,
                },
                EndAt::OpenCut(vertex, frame) => {
                    let f = rails[0].face;
                    let general = GeomError::RibNeedsGeneral { edge: e, face: f };
                    let (net, re) = exact_net(&surface).ok_or(general)?;
                    FaceEnd::Open {
                        vertex,
                        rib: self.square_cut(&net, Some(re), &rails, end, (f, frame), budget)?,
                    }
                }
                EndAt::OpenHermite(vertex, toward) => FaceEnd::Open {
                    vertex,
                    rib: self.open_hermite(&surface, &rails, (end, vertex), toward, budget)?,
                },
                EndAt::OnPlane(vertex, f) => {
                    let general = GeomError::RibNeedsGeneral { edge: e, face: f };
                    let (net, re) = exact_net(&surface).ok_or(general)?;
                    FaceEnd::Capped {
                        vertex,
                        rib: self.plane_cut(&net, Some(re), &rails, end, f, budget)?,
                        wall: Some(f),
                    }
                }
                EndAt::Square(vertex, f, frame) => {
                    let general = GeomError::RibNeedsGeneral { edge: e, face: f };
                    let (net, re) = exact_net(&surface).ok_or(general)?;
                    FaceEnd::Capped {
                        vertex,
                        rib: self.square_cut(&net, Some(re), &rails, end, (f, frame), budget)?,
                        wall: None,
                    }
                }
                EndAt::Swept(vertex, f, on) => {
                    let general = GeomError::RibNeedsGeneral { edge: e, face: f };
                    let (net, re) = exact_net(&surface).ok_or(general)?;
                    FaceEnd::Capped {
                        vertex,
                        rib: self.swept_cut(&net, Some(re), &rails, end, (f, &on), budget)?,
                        wall: None,
                    }
                }
            };
            out.push(over_seam(made, under));
        }
        let ends: [FaceEnd; 2] = out.try_into().map_err(|_| orient)?;
        // nearing the stretch where the run-on lost its walls the net may turn back on itself, so
        // the face's own surface goes no farther than its cuts reach (row PF1992). A group's faces
        // share one net, which stays whole
        let surface = if n.lost && group.is_none() && leader == Leader::Spine {
            let reach = kept(wide, along, Some(cut_span(&ends, wide, self.tol, leader)));
            let base = match &surface {
                Surface::Procedural(p) => match p.definition() {
                    Definition::Blend(b) => Some(b.base()),
                    _ => None,
                },
                _ => None,
            };
            match base.zip(reach).and_then(|(net, r)| net.spans_about(r)) {
                Some(part) => self.piece_over(&surface, part, budget)?,
                None => surface,
            }
        } else {
            surface
        };
        // row PF6113 (ruling D59): a held chamfer's section at each spine joint the face runs
        // on past, strictly inside its span (a joint at an end is that end's section already)
        let mut joints = Vec::new();
        let mut cuts = Vec::new();
        let mut later = Vec::new();
        // the joints no rib is built at: the face must run on across each unturned
        let mut unsplit = Vec::new();
        if self.blend.size().from_edge() {
            let corners = self.run.along(self.body).ok().and_then(|x| {
                let ([a, b], (_, [ta, tb])) = (x.ends(self.body).ok()?, x.curve(self.body).ok()?);
                Some([(ta, a), (tb, b)])
            });
            // t2 1221zzOZ: each foot is matched to its own rail's corners. A joint is the face's
            // end section already, and splits nothing, only where both feet lie within
            // `COINCIDE` tolerances of their rails' corners at the same end; where neither does
            // it is split; where one does and its mate is apart the section is neither, refused
            // (`JointAtOneFoot`), as a rib from that corner's vertex is not built. Not where the
            // face runs on across it unturned, as past the edge's end along its tangent line
            // (row PF1992, `trace::straight_past`): no rib is needed there, which the
            // pieces' normals tell below.
            for t in self.blend.spine().joints() {
                if t <= along.min() || t >= along.max() {
                    continue;
                }
                let rib = section(t, budget)?;
                let feet = [rib.over.min(), rib.over.max()].map(|v| rib.curve.point(v));
                // each foot's own rail: the one at the section's `v` there (t2 1221zzQH)
                let own = [rib.over.min(), rib.over.max()].map(|v| {
                    let at: Vec<usize> = (rail_vs.iter().enumerate())
                        .filter(|&(_, &r)| r == v)
                        .map(|(k, _)| k)
                        .collect();
                    match at.as_slice() {
                        &[k] => Some(k),
                        _ => None,
                    }
                });
                let at_one_foot = match joint_at_corner(feet, &rails, own, COINCIDE * self.tol) {
                    JointAtCorner::Apart => false,
                    JointAtCorner::AtEnd => continue,
                    JointAtCorner::OneFoot | JointAtCorner::Ambiguous => true,
                };
                // read over the whole section first: where the face does not turn there it needs no
                // rib, wherever an end cut leaves the joint off the face
                if self.unturned_at(&surface, t, &rib, leader, budget)? {
                    continue;
                }
                let rib = if at_one_foot {
                    unsplit.push(t);
                    rib
                } else {
                    match self.joint_on_face(rib, (t, own), &rails, &ends, budget)? {
                        JointCut::Cuts(rib) => *rib,
                        JointCut::Off => continue,
                        JointCut::Later => {
                            later.push(t);
                            continue;
                        }
                    }
                };
                cuts.push(t);
                let vertex = corners
                    .iter()
                    .flatten()
                    .find(|(at, _)| *at == t)
                    .map(|&(_, v)| v);
                joints.push((vertex, rib));
            }
        }
        let mut pieces = if joints.is_empty() {
            Vec::new()
        } else {
            self.joint_pieces(&surface, &cuts, budget)?
        };
        // t2 1221zzOZ, 1221zzQH: a joint whose two pieces meet with one normal across its
        // whole section to within the tolerance (their turn over the section's length) is a
        // representation joint only, the surface not turning there: it splits nothing. Proved
        // over the whole ruling ([`ruled_normals`], [`turn_within`]); on any doubt the rib
        // stays.
        if !pieces.is_empty() {
            let mut kept = Vec::with_capacity(joints.len());
            for (k, ((vertex, rib), &t)) in joints.into_iter().zip(&cuts).enumerate() {
                let (Some(near), Some(far)) = (pieces.get(k), pieces.get(k + 1)) else {
                    return Err(GeomError::Orient { edge: e });
                };
                let smooth = self.unturned([near, far], t, &rib, leader, budget)?;
                if !smooth {
                    if unsplit.contains(&t) {
                        return Err(GeomError::JointAtOneFoot { edge: e, at: t });
                    }
                    kept.push(((vertex, rib), t));
                }
            }
            let (kept_joints, kept_cuts): (Vec<_>, Vec<_>) = kept.into_iter().unzip();
            if kept_cuts.len() != cuts.len() {
                pieces = if kept_cuts.is_empty() {
                    Vec::new()
                } else {
                    self.joint_pieces(&surface, &kept_cuts, budget)?
                };
            }
            joints = kept_joints;
        }
        // the cuts past the run's own span lie on the net run on there (row PF1008): it is
        // bounded there too, or the face is not, as a net not certified where a face keeps it
        let mut rails = rails;
        if sampled.is_none() && n.net_bound.is_some() && wide != along {
            let cut = cut_span(&ends, wide, self.tol, leader);
            let base = match &surface {
                Surface::Procedural(p) => match p.definition() {
                    Definition::Blend(b) => Some(b.base()),
                    _ => None,
                },
                _ => None,
            };
            if base.is_none_or(|net| kept_bound(net, wide, along, Some(cut)).is_none()) {
                for r in rails.iter_mut().filter(|r| !r.closed_form) {
                    r.bound = None;
                }
            }
        }
        Ok(BlendFace {
            edges: self.run.pieces().clone(),
            surface,
            exact: None,
            ball: crate::turn::circle_of(self.blend),
            proof: Some(proof),
            sampled,
            rails,
            ends,
            turned: [None, None],
            ends_owed: EndSlots::default(),
            meet: [[None; 2]; 2],
            against: false,
            surface_group: [None; 2],
            moved: 0.0,
            joints,
            pieces,
            later,
        })
    }

    /// Whether the face's net does not turn at the spine joint `t`, across its whole section
    /// `rib` there ([`Self::unturned`]); `false` where the net is not cut there.
    ///
    /// # Errors
    ///
    /// A spent budget.
    fn unturned_at(
        &self,
        surface: &Surface,
        t: f64,
        rib: &Rib,
        leader: Leader,
        budget: &mut Budget,
    ) -> Result<bool, GeomError> {
        let Ok(pieces) = self.joint_pieces(surface, &[t], budget) else {
            return Ok(false);
        };
        let [near, far] = pieces.as_slice() else {
            return Ok(false);
        };
        self.unturned([near, far], t, rib, leader, budget)
    }

    /// Whether the two pieces of a face that meet at the spine joint `t` have one normal across
    /// the section `rib` to within the tolerance (their turn over the section's length), proved
    /// over the whole ruling ([`ruled_normals`], [`turn_within`]); `false` on any doubt.
    ///
    /// # Errors
    ///
    /// A spent budget.
    fn unturned(
        &self,
        [near, far]: [&Surface; 2],
        t: f64,
        rib: &Rib,
        leader: Leader,
        budget: &mut Budget,
    ) -> Result<bool, GeomError> {
        let u = leader.u(t);
        let v = [rib.over.min(), rib.over.max()];
        Ok(
            match (
                ruled_normals(near, u, v, Approach::Below),
                ruled_normals(far, u, v, Approach::Above),
            ) {
                (Some(n), Some(f)) if n.len > 0.0 && f.len > 0.0 => {
                    // the turn over the ruling's longest length: allowed rounded down
                    let allowed = self.tol / n.len.max(f.len) * (1.0 - 4.0 * f64::EPSILON);
                    turn_within(n, f, allowed, budget)?
                }
                _ => false,
            },
        )
    }

    /// Row `PF1992`: the part of the held chamfer's joint section `rib` (at spine parameter
    /// `t`, `own` each foot's rail) that lies on the face. Where an end cut leans across the
    /// joint, one rail ends before it reaches the joint and the other runs on past it: the
    /// section's foot on the short rail's line is trimmed away with the corner, and the
    /// section runs from the end cut instead. It is clipped there, at its crossing with the
    /// end face's surface, which lies on the cut. [`JointCut::Off`] where both rails end short of
    /// the joint at one end and the section does not meet the cut: it is wholly trimmed away.
    /// [`JointCut::Later`] where a rail ends short of it at an end the corner solve makes: there
    /// is no cut yet to read it against (row `PF8804`).
    ///
    /// # Errors
    ///
    /// [`GeomError::JointPastRail`] where the rail ends on no end face's cut, or the crossing
    /// is not the only one.
    fn joint_on_face(
        &self,
        mut rib: Rib,
        (t, own): (f64, [Option<usize>; 2]),
        rails: &[FaceRail; 2],
        ends: &[FaceEnd; 2],
        budget: &mut Budget,
    ) -> Result<JointCut, GeomError> {
        let refused = || GeomError::JointPastRail {
            edge: self.lead(),
            at: t,
        };
        // the end each foot's rail stops short of the joint at
        let mut past = [None; 2];
        for (slot, r) in past.iter_mut().zip(own) {
            let over = r.and_then(|r| rails.get(r)).ok_or_else(refused)?.over;
            *slot = if t < over.min() {
                Some(0)
            } else if t > over.max() {
                Some(1)
            } else {
                None
            };
        }
        if (past.iter().flatten()).any(|&k| matches!(ends.get(k), Some(FaceEnd::Corner { .. }))) {
            return Ok(JointCut::Later);
        }
        let mut over = [rib.over.min(), rib.over.max()];
        if let [Some(a), Some(b)] = past
            && a == b
        {
            let end = ends.get(a).ok_or_else(refused)?;
            return if self
                .on_end_cut(&rib, end, budget)?
                .ok_or_else(refused)?
                .is_empty()
            {
                Ok(JointCut::Off)
            } else {
                Err(refused())
            };
        }
        for (slot, end) in over.iter_mut().zip(past) {
            let Some(end) = end.and_then(|k| ends.get(k)) else {
                continue;
            };
            let hits = self.on_end_cut(&rib, end, budget)?.ok_or_else(refused)?;
            let &[v] = hits.as_slice() else {
                return Err(refused());
            };
            *slot = v;
        }
        let [lo, hi] = over;
        rib.over = Extent1d::new(lo, hi)
            .filter(|x| x.length() > 0.0)
            .ok_or_else(refused)?;
        Ok(JointCut::Cuts(Box::new(rib)))
    }

    /// Where the joint section `rib` crosses the cuts of the face's `end`: its parameters at
    /// the crossings with each end face's surface that lie on that face's cut, one for each
    /// point (two cuts meet at one). `None` where the end is no end face's cut.
    fn on_end_cut(
        &self,
        rib: &Rib,
        end: &FaceEnd,
        budget: &mut Budget,
    ) -> Result<Option<Vec<f64>>, GeomError> {
        let cuts: Vec<(FaceId, &Rib)> = match end {
            FaceEnd::Cut { face, rib, .. }
            | FaceEnd::Capped {
                wall: Some(face),
                rib,
                ..
            } => vec![(*face, rib)],
            FaceEnd::Cuts { cuts, .. } => cuts.iter().map(|(f, rib)| (*f, rib)).collect(),
            _ => return Ok(None),
        };
        let reach = self.rib_reach();
        let mut out: Vec<f64> = Vec::new();
        for (f, cut) in cuts {
            let Some(face) = self.body.face(f) else {
                return Ok(None);
            };
            let Some(within) = cut
                .grown
                .map(|g| g.over)
                .or_else(|| face.uv_box().as_ref().and_then(padded))
            else {
                return Ok(None);
            };
            let hits = match scx_surface::intersect_curve(
                &rib.curve,
                &rib.over,
                face.surface(),
                &within,
                self.res,
                budget,
                self.stop,
            ) {
                Ok(hits) => hits,
                Err(SurfaceError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
                Err(SurfaceError::Stopped) => return Err(GeomError::Stopped),
                Err(_) => return Ok(None),
            };
            for hit in hits {
                let CurveSurfaceHit::Point { t: v, point, .. } = hit else {
                    return Ok(None);
                };
                let on_cut =
                    match cut
                        .curve
                        .invert_within(point, Some(&cut.over), budget, self.stop)
                    {
                        Ok(scx_curve::Inversion::Inside(at)) => at.distance <= reach,
                        Ok(_) => false,
                        Err(CurveError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
                        Err(CurveError::Stopped) => return Err(GeomError::Stopped),
                        Err(_) => return Ok(None),
                    };
                let same = |&w: &f64| (rib.curve.point(w) - point).length() <= reach;
                if on_cut && !out.iter().any(same) {
                    out.push(v);
                }
            }
        }
        Ok(Some(out))
    }

    /// Row `PF6113`: the surfaces of the pieces a held chamfer's face is split into at its
    /// spine's joints ([`BlendFace`]'s `joints`, `pieces`): the face's net cut at each joint
    /// ([`BlendNet::edited`] over each piece's run, its spans kept with their proofs), placed
    /// and flipped as the face's own. Refused ([`GeomError::Net`]) where the net is not led by
    /// the spine or runs past the section's feet, a joint lies off its run, or a piece's net is
    /// refused.
    fn joint_pieces(
        &self,
        surface: &Surface,
        joints: &[f64],
        budget: &mut Budget,
    ) -> Result<Vec<Surface>, GeomError> {
        let e = self.lead();
        let refused = |cause| GeomError::Net { edge: e, cause };
        let Surface::Procedural(p) = surface else {
            return Err(refused(NetError::Refused));
        };
        let Definition::Blend(b) = p.definition() else {
            return Err(refused(NetError::Refused));
        };
        let base = b.base();
        if base.leader() != Leader::Spine || b.across().is_some() {
            return Err(refused(NetError::Refused));
        }
        let wide = base.along();
        let mut cuts = vec![wide.min()];
        cuts.extend(joints.iter().filter(|&&t| t > wide.min() && t < wide.max()));
        cuts.push(wide.max());
        if cuts.len() != joints.len() + 2 {
            return Err(refused(NetError::Refused));
        }
        let mut out = Vec::with_capacity(cuts.len() - 1);
        for w in cuts.windows(2) {
            let &[lo, hi] = w else {
                return Err(refused(NetError::Refused));
            };
            let along = Extent1d::new(lo, hi).ok_or(GeomError::Empty { edge: e })?;
            out.push(self.piece_over(surface, along, budget)?);
        }
        Ok(out)
    }

    /// The net `surface` over `along` alone ([`BlendNet::edited`]), placed and flipped as it is.
    /// Refused ([`GeomError::Net`]) where it is no net led by its spine.
    fn piece_over(
        &self,
        surface: &Surface,
        along: Extent1d,
        budget: &mut Budget,
    ) -> Result<Surface, GeomError> {
        let e = self.lead();
        let refused = |cause| GeomError::Net { edge: e, cause };
        let Surface::Procedural(p) = surface else {
            return Err(refused(NetError::Refused));
        };
        let Definition::Blend(b) = p.definition() else {
            return Err(refused(NetError::Refused));
        };
        if b.base().leader() != Leader::Spine || b.across().is_some() {
            return Err(refused(NetError::Refused));
        }
        let net = (b.base().edited(along, budget, self.stop)).map_err(refused)?;
        let placed = BlendSurface::placed(net, b.place(), b.flip())
            .map_err(|_| GeomError::Orient { edge: e })?;
        let piece = Procedural::new(Definition::Blend(placed))
            .map_err(|cause| GeomError::Surface { edge: e, cause })?;
        Ok(Surface::Procedural(Arc::new(piece)))
    }
}

/// Where the round of `run` stands on its support `s` at `t`: a marched round's ball's own contact
/// there (row PF7932: the trace's foot, up to 1e-6 off, would tilt the round along the whole rail),
/// where available and within `reach` of the traced foot; else the traced foot.
pub(crate) fn foot(run: &Run, s: &Support, t: f64, reach: f64) -> Point3 {
    let traced = s.surface().point(s.rail().point(t));
    if run.closed().is_some() {
        return traced;
    }
    run.exact()
        .and_then(|round| crate::closed::contact(run.blend(), round, s.surface(), traced))
        .filter(|p| p.distance(traced) <= reach)
        .unwrap_or(traced)
}

/// Whether `blend` runs along a line between supports written as planes or nets: no net is read.
fn may_be_between_flats(blend: &Blend) -> bool {
    blend.spine().single().and_then(Curve::as_line).is_some()
        && (blend.supports().iter())
            .all(|s| matches!(s.surface(), Surface::Plane(_) | Surface::Nurbs(_)))
}

/// Whether the supports of `blend` are planes within `tol`, however they are written: as `told`, else read and told.
fn told_flat(
    told: &mut Option<bool>,
    blend: &Blend,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, GeomError> {
    if let Some(flat) = *told {
        return Ok(flat);
    }
    let mut flat = true;
    for s in blend.supports() {
        flat = flat && crate::flat_end::is_flat_paid(s.surface(), tol, budget, stop)?;
    }
    *told = Some(flat);
    Ok(flat)
}

/// The rail on support `s` of an analytic round over `over`: the spine moved rigidly through the traced foot
/// at the run's middle (a line along a line, a coaxial circle along a circle), where it
/// stands within the traced rail's bound plus `tol` of the traced rail at [`CHECKS`]
/// stations. For a rolling ball of varying radius on a straight spine the line through the
/// run's two end feet is asked first, to the same reach.
pub(crate) fn analytic_rail(run: &Run, s: &Support, over: Extent1d, tol: f64) -> Option<Curve> {
    let at = |t: f64| s.surface().point(s.rail().point(t));
    let t0 = over.mid();
    let reach = run.bound() + tol;
    // a plane chamfer's rail on a plane support lies where the two planes meet (row PF3825):
    // the traced foot is taken onto that line, so the rail lies on both planes to rounding
    // whatever the trace's own accuracy (a sampled trace's foot stands ~1e-10 off, which a
    // mitre at a corner a ten-thousandth of a degree off straight reads 1 / sin of the turn
    // times larger along the rails)
    let foot = match (run.exact(), s.surface()) {
        (Some(ExactRound::Plane(p)), Surface::Plane(q)) => groups::meet(&p, q).map_or_else(
            || at(t0),
            |line| line.point(line.direction().dot(at(t0) - line.origin())),
        ),
        _ => foot(run, s, t0, reach),
    };
    let holds = |curve: &Curve| {
        (0..CHECKS).all(|k| {
            let t = over.min() + over.length() * k as f64 / (CHECKS - 1) as f64;
            (curve.point(t) - at(t)).length() <= reach
        })
    };
    // a closed form reads a single spine's own curve (row `PF2406`)
    let single = run.blend().spine().single();
    // a rolling ball of varying radius on a straight spine (row BL56c). Where the round is
    // the cone of a linear law between two planes, centre and radius are affine in the spine's
    // parameter, and so is each foot: the line through the run's end feet at the spine's rate
    // is the cone's ruling. The guard alone establishes no cone (another law or support passes
    // it, too): there this is a line within the reach at the stations, as the spine's copy
    // is. Asked before that copy, which a radius that varies by less than the reach also
    // holds (row PF11268), but which leaves the cone toward both ends
    if law_varies(run.blend()) && matches!(single, Some(Curve::Line(_))) {
        let (a, b) = (at(over.min()), at(over.max()));
        let d = (b - a) * (1.0 / over.length());
        if let Ok(line) = Line::new(a - d * over.min(), d)
            && let curve = Curve::Line(line)
            && holds(&curve)
        {
            return Some(curve);
        }
    }
    if let Some(curve) = single.and_then(|s| crate::closed::rigid(s, foot, t0))
        && holds(&curve)
    {
        return Some(curve);
    }
    // a still ball's lune between two cylinders (pin #26424): the rail on support 1 is the
    // great-circle spine's mirror image ([`crate::closed::mirrored`])
    if run.closed().is_some_and(|c| c.still.is_some())
        && let Some(curve) = single.and_then(|s| crate::closed::mirrored(s, foot, t0))
        && holds(&curve)
    {
        return Some(curve);
    }
    // a torus, cone or cylinder round whose spine is a NURBS circle about the round's axis
    // (rows PF1631 and PF4182, a rim's arcs stored as rational splines: the pin classes the
    // round `Circle` whatever its spine is stored as): the spine's coaxial copy through the
    // foot, chosen from the spine's kind; not for a run of a roll-on to an End
    // (the pin's #2406), whose rails leave the support's circle for the face they roll onto
    let about = match run.exact() {
        Some(ExactRound::Torus(k)) => Some(*k.frame()),
        Some(ExactRound::Cone(k)) => Some(*k.frame()),
        Some(ExactRound::Cylinder(k)) => Some(*k.frame()),
        _ => None,
    };
    // a run on its fitted centre curve at the edge's own angle (row PF7073): the rail is the
    // circle about the round's axis itself, not a copy of the fit, so it is one circle with
    // the rail of the round's next piece
    if let (Some(f), Some(spine @ Curve::Nurbs(_))) = (about, single)
        && !(run.rolls_on(0) || run.rolls_on(1))
        && let Some(curve) = crate::closed::arc_about(
            (f.origin(), f.z().as_vec()),
            foot,
            t0,
            spine.point(over.max()) - spine.point(over.min()),
        )
        && holds(&curve)
    {
        return Some(curve);
    }
    if let Some(f) = about
        && !(run.rolls_on(0) || run.rolls_on(1))
        && let Some(curve) = single.and_then(|s| {
            crate::closed::coaxial(s, (f.origin(), f.z().as_vec()), foot, (over, tol))
        })
        && holds(&curve)
    {
        return Some(curve);
    }
    None
}

/// What [`projected`] is asked: the resolution, the tolerance under which no bound need be
/// recorded, and the reach the rail must lie within.
#[derive(Debug, Clone, Copy)]
struct Projected {
    res: Resolution,
    tol: f64,
    reach: f64,
}

/// Why [`projected`] gives no pcurve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Off {
    /// The gap is not proved within the reach: the certified lower bound reached, where
    /// the search gave one (`None` where the projection itself refused).
    Gap(Option<f64>),
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The search was stopped.
    Stopped,
}

/// The record of a closed form enclosed within `off` of both its surfaces
/// ([`scx_ssi::analytic::IntersectionCurve::on_surfaces`]).
fn on_walls(off: Length) -> Result<Arc<Recorded>, GeomError> {
    Ok(Arc::new(Recorded {
        acc: Accuracy::new(off).ok_or(GeomError::Tolerance)?,
        basis: Basis::Certified(Cert {
            claim: Claim::CurveOnSurfaces,
            bound: off,
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    }))
}

/// The record of a rib marched from a tangent end, `(curve, over, gap)` with its pcurves on both
/// surfaces, at the bound site [`BoundSite::RibOnSurfaces`] (row `PF1081`): under Prove
/// [`on_surfaces`]'s proof, `None` where it falls short of `tol`; under Defer and Sample the march's own
/// gap, recorded with the site's basis. Nothing reads the record to choose a route.
pub(crate) fn rib_on_both(
    proofs: Proofs,
    on: &[(&Surface, &Curve2)],
    (curve, over, gap): (&Curve, Extent1d, f64),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Arc<Recorded>>, GeomError> {
    let Ok(est) = proofs.fork_bound(
        BoundSite::RibOnSurfaces,
        budget,
        (),
        |budget, ()| Ok(on_surfaces(on, curve, over, tol, budget, stop)),
        |_, lic, ()| sampled::rib_on_surfaces(lic, gap),
    );
    // the stamp's basis is the record's own (Deferred where the arm ran)
    est.into_parts().0
}

/// The record of a `curve` over `over` proved within `tol` of each surface at its pcurve
/// there ([`pcurve_edge_gap`]): [`Claim::CurveOnSurfaces`], the claim a tangent section
/// makes, bounded by the largest gap (row `PF1001`, a tangent end's rib; row `PF101`, a
/// crease sheet's section shared by two pieces). `None` where a gap is not proved within
/// `tol`.
pub(crate) fn on_surfaces(
    on: &[(&Surface, &Curve2)],
    curve: &Curve,
    over: Extent1d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Arc<Recorded>>, GeomError> {
    let mut most = 0.0_f64;
    for &(s, pc) in on {
        // a straddle within [`scx_surface::NEAR`] of `tol` is not proved (PF1895)
        match pcurve_edge_gap(s, pc, curve, &over, Aim::near(tol), budget, stop) {
            Ok(b) if b.exceeds(tol) == Some(false) => most = most.max(b.upper()),
            Err(GapError::Undecided {
                why: Short::Exhausted(e),
                ..
            }) => return Err(GeomError::Exhausted(e)),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => return Err(GeomError::Stopped),
            _ => return Ok(None),
        }
    }
    let bound = Length::from_mm(most);
    let Some(acc) = Accuracy::new(bound) else {
        return Ok(None);
    };
    Ok(Some(Arc::new(Recorded {
        acc,
        basis: Basis::Certified(Cert {
            claim: Claim::CurveOnSurfaces,
            bound,
            method: Method::Bernstein,
            reads: Reads::NONE,
        }),
    })))
}

/// The pcurve of `curve`'s closest-point projection onto `surface` over `over`
/// ([`pcurve_of_projection`]; the pin drops the rail onto its face the same way,
/// `SmSurface::DropCurve`) and a certified upper bound on its same-parameter gap
/// `|S(p(t)) - C(t)|` ([`pcurve_edge_gap`]), proved within `ask.reach`. The gap is first
/// asked against `ask.tol`, so a rail on its support within the tolerance records no more
/// than the tolerance; only past it is it asked against the reach.
fn projected(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    ask: Projected,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Curve2, f64), Off> {
    let Projected { res, tol, reach } = ask;
    let pc = match pcurve_of_projection(curve, surface, over, res, Length::from_mm(reach)) {
        Ok(pc) => pc,
        // a NURBS or procedural support has no closed form: the row's pcurve is fitted by
        // inversion on the support within the tolerance, as the pin drops its row onto its
        // support (row `PF2527`: a twisted sweep's rail, on the sweep within `1e-13`, is
        // parametrised `8.6e-6` apart from the net's row)
        Err(PcurveError::NoClosedForm { .. }) => {
            match spline_pcurve(
                curve,
                surface,
                over,
                PcurveAim::within(tol),
                res,
                budget,
                stop,
            ) {
                Ok(f) => f.curve(),
                Err(PcurveFitError::Exhausted(x)) => return Err(Off::Exhausted(x)),
                Err(PcurveFitError::Stopped) => return Err(Off::Stopped),
                Err(_) => return Err(Off::Gap(None)),
            }
        }
        Err(_) => return Err(Off::Gap(None)),
    };
    let gap = within(surface, &pc, curve, over, &[tol, reach], budget, stop)?.1;
    Ok((pc, gap))
}

/// A certified upper bound on `pc`'s same-parameter gap to `curve` on `surface` over `over`
/// ([`pcurve_edge_gap`]), enclosed to [`scx_surface::NEAR`] of `reach`, or to the width the
/// search resolves at the curve's coordinates where that is larger ([`Aim::finest`]): the gap
/// of a rail whose net is sampled, past the reach its trace gave it (row PF5231), recorded as
/// it is.
/// `reach` sets how finely the gap is measured and is no limit on it: any finite bound is
/// given, one above `reach` too, and only a gap that cannot be enclosed is an error.
// perf: one certified gap search to a width of NEAR * reach, only where the rail's gap was
// proved past its reach (row PF5231)
pub(crate) fn enclosed(
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    over: Extent1d,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, Off> {
    // no finer than the search resolves at the curve's coordinates: far from the origin a share
    // of the reach is under the rounding each end of the bracket is padded by, and the search
    // would halve its pieces until the budget is spent
    let held = curve.enclose_over(over.min(), over.max());
    let size = held.x.mag().max(held.y.mag()).max(held.z.mag());
    let share = scx_surface::NEAR * reach;
    let aim = match Aim::finest(size) {
        Aim::Width(least) => Aim::Width(share.max(least)),
        aim => aim,
    };
    match pcurve_edge_gap(surface, pc, curve, &over, aim, budget, stop) {
        Ok(b) if b.upper().is_finite() => Ok(b.upper()),
        Ok(b) => Err(Off::Gap(Some(b.lower()))),
        Err(GapError::Undecided {
            why: Short::Exhausted(e),
            ..
        }) => Err(Off::Exhausted(e)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(Off::Stopped),
        Err(_) => Err(Off::Gap(None)),
    }
}

/// The bound of a rail's use with `more` added, rounded up; as it was, bit for bit, where there
/// is no `more`. `pc` and `curve` over `over` are the rail on `surface` and in space.
///
/// A closed form's bound of `0` is no measure: its gap is left to be read where the use is
/// inserted, and only while the use has no record (`Insert::owe_between`). A use with `more` on
/// it has one, so the form's own gap is enclosed here first ([`enclosed`], to
/// [`scx_surface::NEAR`] of `reach`), and `more` goes on top (row `PF7289`, t2 1235M: a net's
/// row 1e-6 off its support was recorded within the `more` alone).
///
/// # Errors
///
/// [`Off::Gap`] where that gap is not enclosed; a spent budget or a stop.
// perf: one certified gap search, in every mode, only for a closed form with more to add
pub(crate) fn charged(
    surface: &Surface,
    (pc, closed_form, bound): (&Curve2, bool, Option<f64>),
    (curve, over): (&Curve, Extent1d),
    more: f64,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Off> {
    if more <= 0.0 {
        return Ok(bound);
    }
    let own = match bound {
        None => return Ok(None),
        Some(b) if closed_form && b == 0.0 => {
            enclosed(surface, pc, curve, over, reach, budget, stop)?
        }
        Some(b) => b,
    };
    Ok(Some(round_up(own + more)))
}

/// How far rail `r` stands off `surface`, its support as another writes it (continued to hold
/// the rail, its control points rounded anew: row PF6026), read as the rail's own bound is: at
/// stations with the pin's gain where the net is `sampled` under Sample, else enclosed.
///
/// # Errors
///
/// [`Off::Gap`] where the gap is not enclosed; a spent budget or a stop.
// perf: one gap search per rail on a net a cone-wall region continues
pub(crate) fn rail_gap(
    surface: &Surface,
    r: &FaceRail,
    sampled: bool,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, Off> {
    let reach = r.bound.unwrap_or(0.0) + tol;
    if sampled && let Some(gap) = sampled_gap(surface, &r.on_support, &r.curve, r.over, reach) {
        return Ok(TOL_GAP_GAIN * gap);
    }
    enclosed(
        surface,
        &r.on_support,
        &r.curve,
        r.over,
        reach,
        budget,
        stop,
    )
}

/// [`projected`] for a corner's rib: the pcurve of `curve`'s projection onto `surface` and
/// its certified gap, within `reach`.
///
/// # Errors
///
/// [`CornerError::Apart`] where the gap is not proved within `reach`;
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`].
pub(crate) fn dropped(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Curve2, f64), CornerError> {
    let tol = res.approx().mm();
    projected(
        curve,
        surface,
        over,
        Projected { res, tol, reach },
        budget,
        stop,
    )
    .map_err(|e| match e {
        Off::Gap(gap) => CornerError::Apart {
            gap: gap.unwrap_or(f64::INFINITY),
        },
        Off::Exhausted(x) => CornerError::Exhausted(x),
        Off::Stopped => CornerError::Stopped,
    })
}

/// How many stations [`sampled_gap`] reads along a rail.
const GAP_STATIONS: u32 = 64;

/// How many times [`sampled_gap`] takes a third off the stretch a bulge peaks in: `(2/3)^6` of
/// it is left, a twelfth.
const PEAK_STEPS: u32 = 6;

/// The largest same-parameter distance between `pc` on `surface` and `curve`, read at
/// [`GAP_STATIONS`] even stations over `over` and at the ends and centre of every knot span of
/// either curve there, though not at the knots of `surface` (the pin's sampled check, research 80 `SE1j`, read at the stations of
/// its edge-face gap, [`knot_span_sample_params`]: row PF5231, where two traced Hermites
/// bulge apart between nodes 3e-7 apart, their gap zero at the nodes), each bulge at least half
/// as high as the highest followed to its peak between the stations beside it (row PF7096: a rail
/// read 1.02e-5 at a span's middle and 1.31e-5 off it); `None` past `reach` or
/// where a station cannot be read, so the caller proves or refuses.
///
/// This proves nothing. A bulge narrower than the stations beside it is not seen, one read under
/// half the highest is not followed, and where two peaks stand between the same stations one of
/// them is found. The read is a distance the rail does reach, so at most the gap and never a
/// bound on it: every caller records it with its sampled basis.
// perf: one point pair per knot span half of the rail and its pcurve (row PF5231), besides
// the even stations, and twice PEAK_STEPS for each bulge at least half as high as the highest
// (row PF7096)
pub(crate) fn sampled_gap(
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    over: Extent1d,
    reach: f64,
) -> Option<f64> {
    let knots: Vec<&[f64]> = [
        match pc {
            Curve2::Nurbs(n) => Some(n.knots()),
            _ => None,
        },
        match curve {
            Curve::Nurbs(n) => Some(n.knots()),
            _ => None,
        },
    ]
    .into_iter()
    .flatten()
    .collect();
    let spans = if knots.is_empty() {
        Vec::new()
    } else {
        knot_span_sample_params(&knots, &over)
    };
    let even = (0..=GAP_STATIONS)
        .map(|i| over.min() + over.length() * f64::from(i) / f64::from(GAP_STATIONS));
    let gap = |t: f64| (surface.point(pc.point(t)) - curve.point(t)).length();
    let mut read: Vec<(f64, f64)> = even.chain(spans).map(|t| (t, gap(t))).collect();
    read.sort_by(|a, b| a.0.total_cmp(&b.0));
    read.dedup_by(|a, b| a.0.total_cmp(&b.0).is_eq());
    let most = read.iter().fold(0.0_f64, |m, r| m.max(r.1));
    let mut peak = most;
    for (k, &(t, d)) in read.iter().enumerate() {
        if !d.is_finite() || d > reach {
            return None;
        }
        // a bulge read off its middle stands higher than either station beside it (row PF7096)
        let before = k.checked_sub(1).and_then(|j| read.get(j));
        let after = read.get(k + 1);
        let top = before.is_none_or(|b| b.1 <= d) && after.is_none_or(|a| a.1 <= d);
        if !top || 2.0 * d < most {
            continue;
        }
        let (mut lo, mut hi) = (before.map_or(t, |b| b.0), after.map_or(t, |a| a.0));
        for _ in 0..PEAK_STEPS {
            let third = (hi - lo) / 3.0;
            let (a, b) = (lo + third, hi - third);
            let (da, db) = (gap(a), gap(b));
            if !(da.is_finite() && db.is_finite()) {
                return None;
            }
            peak = peak.max(da).max(db);
            if da < db {
                lo = a;
            } else {
                hi = b;
            }
        }
    }
    (peak <= reach).then_some(peak)
}

/// A certified upper bound on `pc`'s same-parameter gap to `curve` on `surface`
/// ([`pcurve_edge_gap`]), asked against each allowance in turn (ascending): the first proved
/// within one records that allowance (a gap proved within it is within it, whatever the
/// bracket's upper end), the last the bracket's upper end.
///
/// Each allowance is asked as an [`Aim::Decide`] whose width is the step to the next
/// allowance (the last's, the step from the one before; a lone allowance's, itself): a
/// bracket that straddles the allowance within that width leaves the gap to the next
/// allowance's ask, as a straddle the search could not cut finer always did. Asked as
/// [`Aim::Against`], a gap equal to an allowance to within the bracket's floor (twice a
/// procedural net's bound) is never decided, and the search ran on until the budget, which
/// the blend's caller may leave unlimited (row PF1878: a chamfer on a wrapped pocket's floor
/// ran past 30 minutes on its 5e-6 ask, its bracket held at `[0, 6.5e-6]`).
fn within<'a>(
    surface: &Surface,
    pc: &'a Curve2,
    curve: &Curve,
    over: Extent1d,
    allowances: &[f64],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(&'a Curve2, f64), Off> {
    let mut lower = None;
    let last = allowances.len().saturating_sub(1);
    for (k, &allowance) in allowances.iter().enumerate() {
        let next = allowances.get(k + 1).map(|&a| a - allowance);
        let before = k
            .checked_sub(1)
            .and_then(|j| allowances.get(j))
            .map(|&a| allowance - a);
        let step = next.or(before).unwrap_or(allowance);
        let aim = Aim::Decide {
            allowance,
            width: if step > 0.0 { step } else { allowance },
        };
        match pcurve_edge_gap(surface, pc, curve, &over, aim, budget, stop) {
            Ok(b) if b.exceeds(allowance) == Some(false) => {
                return Ok((pc, if k < last { allowance } else { b.upper() }));
            }
            Ok(b)
            | Err(GapError::Undecided {
                reached: b,
                why: Short::Precision | Short::Defect(_),
            }) => lower = Some(b.lower()),
            Err(GapError::Undecided {
                why: Short::Exhausted(e),
                ..
            }) => return Err(Off::Exhausted(e)),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => return Err(Off::Stopped),
            Err(_) => return Err(Off::Gap(None)),
        }
    }
    Err(Off::Gap(lower))
}

/// The ball's section at the crest of a plane-side rail ([`rim_crest`]).
#[derive(Clone, Copy)]
struct RimCrest {
    c: Point3,
    r: f64,
    /// Its foot on the plane, the rail's crest.
    tp: Point3,
    /// Its foot on the cylinder.
    far: Point3,
}

/// The crest of plane-side rail `k` towards `stop`, near the run's station `t`, from the
/// supports alone. The ball's centre runs on the ellipse where the cylinder offset by the radius
/// meets the plane offset by it, and the rail is that ellipse moved on to the plane: it crests
/// where the centre is farthest along the stop's normal. The traced rail can't give the place:
/// its distance to the stop is stationary there, so an error of the rail's direction, within its
/// tolerance, moves its own crest along the rim by far more than the rail is off.
fn rim_crest(blend: &Blend, k: usize, stop: &Plane, t: f64) -> Option<RimCrest> {
    let sides = blend.supports();
    let (Surface::Plane(base), Surface::Cylinder(wall)) =
        (sides.get(k)?.surface(), sides.get(1 - k)?.surface())
    else {
        return None;
    };
    // the traced ball tells which side of each support the round lies on
    let near = blend
        .station_from(t, sides.each_ref().map(|s| s.rail().point(t)))
        .ok()?;
    let (near, r) = (near.centre(), near.radius());
    let (n, o) = (base.frame().z().as_vec(), base.frame().origin());
    let (a, q) = (wall.frame().z().as_vec(), wall.frame().origin());
    let radial = |p: Point3| (p - q) - a * a.dot(p - q);
    let full = wall.radius().mm();
    let lift = r.copysign(n.dot(near - o));
    let rho = if radial(near).length() < full {
        full - r
    } else {
        full + r
    };
    let an = a.dot(n);
    if an == 0. || !(rho > 0.) {
        return None;
    }
    // in the offset plane, about its point `x0` on the axis, the ellipse is
    // `|y|^2 - (a.y)^2 = rho^2`; `g` is its matrix's inverse on the stop's normal `m`
    let x0 = q + a * ((lift - n.dot(q - o)) / an);
    let m = stop.frame().z().as_vec();
    let m = m - n * n.dot(m);
    let flat = a - n * an;
    let g = m + flat * (flat.dot(m) / (an * an));
    let w = m.dot(g).sqrt();
    if !(w > 0.) {
        return None;
    }
    let c = x0 + g * (rho.copysign(m.dot(near - x0)) / w);
    let out = radial(c);
    Some(RimCrest {
        c,
        r,
        tp: c - n * lift,
        far: c + out * ((full - rho) / rho),
    })
}

/// The station of `s`'s traced rail nearest `at`, a point of its plane within `tol` of the rail,
/// from the station `t` nearby and inside the trace.
fn station_at(s: &Support, at: Point3, t: f64, [a, b]: [f64; 2], tol: f64) -> Option<f64> {
    let Surface::Plane(base) = s.surface() else {
        return None;
    };
    let (frame, d) = (base.frame(), at - base.frame().origin());
    let p = Point2::new(frame.x().dot(d), frame.y().dot(d));
    let mut x = t;
    // Newton on the foot: from a trace within tolerance, three steps settle it
    for _ in 0..3 {
        let [first, second] = s.rail().jet::<2>(x, Approach::Above).d;
        let off = s.rail().point(x) - p;
        let slope = first.dot(first) + off.dot(second);
        if !(slope > 0.) {
            return None;
        }
        x = (x - off.dot(first) / slope).clamp(a.min(b), a.max(b));
    }
    ((s.rail().point(x) - p).length() <= tol).then_some(x)
}

/// A constant ball on an oblique rim still has a planar section at
/// the crest of the plane-side rail. The rail itself need not be a
/// circle. Keep the two original supports throughout this run.
fn rim_section(blend: &Blend, k: usize) -> bool {
    let sides = blend.supports();
    blend.section() == Section::Circle
        && matches!(blend.size(), scx_surface::blend::Size::Constant(_))
        && matches!(sides.get(k).map(Support::surface), Some(Surface::Plane(_)))
        && matches!(
            sides.get(1 - k).map(Support::surface),
            Some(Surface::Cylinder(_))
        )
        && sides.iter().all(|s| s.leads().is_empty())
}

/// Whether `blend` is a held chamfer turned about its spine's axis (row PF1992 R2, ruled
/// 1221zzOP (a)): a chord section held by fixed setbacks or chords on a circle spine, each
/// support turned about the circle's axis (a plane square to it, a coaxial cylinder, cone or
/// torus, a sphere centred on it, each to `tol` as far out as the chamfer reaches), and every face a
/// support was rolled off with it, whose stretch is part of the length held (t2 1245C). The held feet then stand the same way off
/// the edge at every station, so every section is the meridian's one chord turned about the
/// axis, whatever the net that is fitted through them (PF5146: the held chamfer is built as
/// its net, never as the class's surface).
fn held_revolution(blend: &Blend, tol: f64) -> bool {
    use scx_surface::blend::Size as DefSize;
    if blend.section() != Section::Chord
        || !matches!(blend.size(), DefSize::Chords(_) | DefSize::Setbacks(_))
    {
        return false;
    }
    let Some(Curve::Circle(spine)) = blend.spine().single() else {
        return false;
    };
    let (o, a) = (spine.frame().origin(), Vec3::from(spine.frame().z()));
    let on_axis = |p: Point3| {
        let d = p - o;
        (d - a * d.dot(a)).length() <= tol
    };
    // how far a leaning axis carries the farthest point the sections reach
    let asked = match blend.size() {
        DefSize::Chords(d) | DefSize::Setbacks(d) => d.iter().map(|d| d.mm().abs()).sum::<f64>(),
        _ => return false,
    };
    let reach = spine.radius().mm() + asked;
    let straight = |s: &Surface| {
        let z = match s {
            Surface::Plane(p) => Vec3::from(p.frame().z()),
            Surface::Cylinder(c) => Vec3::from(c.frame().z()),
            Surface::Cone(c) => Vec3::from(c.frame().z()),
            Surface::Torus(t) => Vec3::from(t.frame().z()),
            _ => return true,
        };
        z.cross(a).length() * reach <= tol
    };
    let turned = |s: &Surface| match s {
        Surface::Sphere(b) => on_axis(b.frame().origin()),
        Surface::Torus(t) => {
            Vec3::from(t.frame().z()).cross(a).length() <= EFF_ZERO && on_axis(t.frame().origin())
        }
        other => crate::meridian::coaxial(other, o, a, tol),
    };
    blend.supports().iter().all(|s| {
        let mut faces = vec![s.surface()];
        for lead in s.leads() {
            let mut lead = Some(lead);
            while let Some(l) = lead {
                faces.push(&*l.surface);
                lead = l.before.as_deref();
            }
        }
        faces.into_iter().all(|f| straight(f) && turned(f))
    })
}

/// Whether `blend` is a rolling ball whose radius varies (row `BL56c`).
fn law_varies(blend: &Blend) -> bool {
    matches!(blend.size(), scx_surface::blend::Size::Law(law)
        if law.round() == scx_surface::blend::LawRound::RollingBall && law.varies())
}

/// Whether the rolling-ball law of the two rounds at the plain join `v` has a corner there:
/// their radii's slopes along the edges, each away from `v`, do not cancel (the pin's
/// `corner_parameters` test, a share of their size), or they cancel but the ball's centre
/// runs at another speed on either side. A touch circle's plane is square to the centre's
/// velocity, so a changing radius has two circles where the edge's curvature jumps (a line
/// into an arc: the centre runs at `1` and at `1 - r / R` of the edge's speed), read off the
/// runs ([`crate::law_corner::net_kind`]). Unread: a corner.
fn law_corner_at(body: &Brep, plan: &Plan, v: VertexId, res: Resolution) -> bool {
    let slope = |e: EdgeId| -> Option<f64> {
        let (run, _) = plan.chains().iter().find_map(|c| c.run_ending(e, v))?;
        let edge = body.edge(e)?;
        let scx_brep::EdgeShape::Curve { interval, .. } = edge.shape() else {
            return None;
        };
        let scx_surface::blend::Size::Law(law) = run.blend().size() else {
            return None;
        };
        let start = edge.start().id() == v;
        let (t, side) = if start {
            (interval.min(), Approach::Above)
        } else {
            (interval.max(), Approach::Below)
        };
        let speed = run.blend().spine().jet::<1>(t, side).d[0].length();
        let s = law.rate(t) / speed;
        s.is_finite().then_some(if start { s } else { -s })
    };
    match plan.corner(v).map(crate::Corner::blended) {
        Some(&[a, b]) => match (slope(a), slope(b)) {
            (Some(x), Some(y)) => slopes_corner(x, y).unwrap_or_else(|| {
                crate::law_corner::net_kind(body, plan, v, res)
                    != Some(crate::law_corner::Kind::Matching)
            }),
            _ => true,
        },
        _ => true,
    }
}

/// Whether two slopes of a law at a break, each away from it, make a corner there, the same
/// either way round: they do where they do not cancel, and do not where neither moves the
/// radius. `None` where they cancel and the radius moves: the touch circles decide.
fn slopes_corner(x: f64, y: f64) -> Option<bool> {
    let share = LAW_SLOPE_SHARE * (1.0 + x.abs() + y.abs());
    if (x + y).abs() > share {
        Some(true)
    } else if x.abs().max(y.abs()) > share {
        None
    } else {
        Some(false)
    }
}

/// Two slopes of a law at a break cancel within this share of their size: the law's
/// pieces, placed on the cut edges, read back to rounding.
const LAW_SLOPE_SHARE: f64 = 1e-9;

/// Sub-boxes of a spoke end's lower piece in its room check (row `BL35s`).
const SPOKE_BOXES: usize = 16;

/// The refusal of run-out rail `k` of `run` (on blended edge `e`, end face `f`, vertex `v`)
/// whose end `m` was not found, its trace from `inner` past the vertex at `t_v` to
/// `reached`: a rail that crosses no point of its side edge (or a crest that is not capped)
/// is refused as the pin refuses it, naming the radius that fits ([`end_fit`]). Neither
/// found: [`GeomError::RunOut`]. A search that did not finish says neither: [`GeomError::EndUnread`].
#[allow(clippy::too_many_arguments)]
fn missed_end(
    body: &Brep,
    run: &Run,
    at: (EdgeId, usize, FaceId, VertexId),
    end: usize,
    trace: [f64; 3],
    m: crate::runout::Missed,
    budget: &mut Budget,
    stop: &Stop,
) -> GeomError {
    use crate::runout::Missed;
    let (e, _, f, v) = at;
    let refused = GeomError::RunOut {
        edge: e,
        face: f,
        end: Some(v),
    };
    match m {
        Missed::NoCrossing | Missed::SecondFar | Missed::PastFar(_) | Missed::Crest(_) => {}
        Missed::Unread => {
            return GeomError::EndUnread {
                edge: e,
                face: f,
                end: v,
            };
        }
        Missed::Exhausted(_) | Missed::Stopped => return fit_missed(m, refused),
    }
    // only a rail that crossed nothing may have missed the end face's surface; a crossing
    // past the side edge's far end, or a crest, is on it (the pin's edges failing)
    let crossed_nothing = matches!(m, Missed::NoCrossing);
    let [t_v, reached, inner] = trace;
    let meets = |budget: &mut Budget| {
        if crossed_nothing {
            crate::runout::meets_end_surface(run, at.1, body, f, [inner, reached], budget, stop)
        } else {
            Ok(true)
        }
    };
    let judged = end_fit(body, run, at, (t_v, end), meets, budget, stop);
    match judged {
        Ok(found) => found.unwrap_or(refused),
        Err(m) => fit_missed(m, refused),
    }
}

/// A run-out end's failure `m` while the size that fits was looked for, its end already known to
/// fail: running out of budget or stopped stands as itself, any other `refused`. A search for the
/// end itself is not for this one where it did not finish ([`GeomError::EndUnread`]).
fn fit_missed(m: crate::runout::Missed, refused: GeomError) -> GeomError {
    match m {
        crate::runout::Missed::Exhausted(x) => GeomError::Exhausted(x),
        crate::runout::Missed::Stopped => GeomError::Stopped,
        _ => refused,
    }
}

/// The pin's refusal of a run-out end that failed (`end_passing_over_end_face`, asked only
/// after the end failed, so it never refuses an end that builds): of rail `k` of `run` (on
/// blended edge `e`, end face `f`, vertex `v` at spine parameter `t_v`). A concave round
/// whose side edge is convex is refused first, naming the radius whose rail still ends on
/// that edge ([`GeomError::OverflowsSideEdge`], the pin's End of mixed convexity). Where `meets`
/// finds the rail does not meet the end face's surface at all (the pin's vertices failing),
/// the largest round whose rail still ends on the face ([`GeomError::PassesOverEndFace`]); where it does
/// (the pin's edges failing), the radius whose rail reaches the side edge's far end
/// ([`GeomError::PastSideEdge`]), then that largest round. `None` where neither fits.
///
/// The side-edge radius is the least over both rails (the pin's `fit_of_end_past_side_edges`,
/// which sizes the round before it is built): the other rail's counts where it also runs out
/// at this end (end `end`, at spine parameter `t_v`) past its side edge's far end. A rail that
/// runs on or rolls on past its side edge instead is not sized, as the pin skips it.
fn end_fit(
    body: &Brep,
    run: &Run,
    (e, k, f, v): (EdgeId, usize, FaceId, VertexId),
    (t_v, end): (f64, usize),
    meets: impl FnOnce(&mut Budget) -> Result<bool, crate::runout::Missed>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<GeomError>, crate::runout::Missed> {
    let tol = body.edge(e).map_or_else(
        || body.resolution().zone().mm(),
        |x| crate::chain::accuracy(body, x),
    );
    // a concave round over a convex side edge first (the pin's End of mixed convexity,
    // refused before the rest of its edges are computed)
    if let Some(fits) = crate::runout::overflow_fit(body, run, k, f, v, t_v, budget, stop)? {
        return Ok(Some(GeomError::OverflowsSideEdge {
            edge: e,
            face: f,
            fits,
        }));
    }
    // the side-edge radius first: the search for the rail's crossing with the end face's
    // surface (the pin's vertices) is asked only where that radius is named, as it decides
    // only whether the radius stands
    if let Some(fits) = crate::runout::past_side_fit(body, run, k, f, v, t_v, tol, budget, stop)?
        && meets(budget)?
    {
        let other = 1 - k;
        let runs_out = run
            .ends()
            .get(other)
            .and_then(|r| r.get(end))
            .is_some_and(|x| matches!(x, TraceEnd::RunsOut { .. }));
        let fits = if runs_out {
            crate::runout::past_side_fit(body, run, other, f, v, t_v, tol, budget, stop)?
                .map_or(fits, |o| o.min(fits))
        } else {
            fits
        };
        return Ok(Some(GeomError::PastSideEdge {
            edge: e,
            face: f,
            fits,
            end: v,
        }));
    }
    Ok(
        crate::runout::over_end_fit(body, run, e, k, f, v, t_v, tol, budget, stop)?.map(|fits| {
            GeomError::PassesOverEndFace {
                edge: e,
                face: f,
                fits,
            }
        }),
    )
}

/// Row `PF8781`: refuses a fill along an arc whose two ends, at spine parameters `tv`, cross before
/// its outer foot ([`crate::own_turn::ends_cross`]); every other run passes. Only where the ends
/// are the blend's own, each cut by a side face's plane or square at a smooth vertex: at a corner
/// with another blended edge that one bounds it.
fn ends_apart(
    body: &Brep,
    run: &Run,
    kinds: [Option<CornerKind>; 2],
    tv: [f64; 2],
) -> Result<(), GeomError> {
    // a pair a seam parts ends at two corners with other blended edges
    let Some(e) = run.pieces().single() else {
        return Ok(());
    };
    let Some(edge) = body.edge(e) else {
        return Ok(());
    };
    let ends = [edge.start().id(), edge.end().id()];
    let tol = body.resolution().approx().mm();
    // an edge no longer than the zone is none; the size named leaves the length at which a rail
    // on an arc is surely resolved ([`crate::meridian::rail_below_resolution`])
    let room = scx_brep::least_pole_reach(body.resolution())
        .max(crate::insert::vertex_reach(tol, crate::closed::SHARE * tol));
    let lengths = [body.resolution().zone().mm(), room];
    for k in 0..2 {
        let own = |end: usize| -> Option<Option<OwnTurn>> {
            let (v, t) = (*ends.get(end)?, *tv.get(end)?);
            match kinds.get(end).copied().flatten()? {
                CornerKind::End(EndKind::RunsOut) => {
                    crate::runout::own_turn(body, run, k, v, t).map(Some)
                }
                CornerKind::End(EndKind::AtSmooth { .. }) => Some(None),
                _ => None,
            }
        };
        if let (Some(a), Some(b)) = (own(0), own(1))
            && let Some(cross) = crate::own_turn::ends_cross((tv[1] - tv[0]).abs(), [a, b], lengths)
        {
            let size = run.blend().size().length().mm();
            return Err(GeomError::EndsCross {
                edge: e,
                left: cross.left,
                size,
                fits: cross.share * size,
            });
        }
    }
    Ok(())
}

/// Rail `k`'s end at run-out vertex `v` on end face `f` from its crossing: a crossing past
/// its support edge's far end is a spoke end (row `BL35s`, recorded in `slot`) where
/// [`crate::runout::spoke`] holds and no other rail of the end is one, else refused: a second
/// one as itself ([`crate::runout::Missed::SecondFar`]).
fn spoke_or(
    body: &Brep,
    run: &Run,
    (k, f, v): (usize, FaceId, VertexId),
    reach: f64,
    crossed: Result<f64, crate::runout::Missed>,
    slot: Option<&mut Option<crate::runout::SpokeAt>>,
) -> Result<f64, crate::runout::Missed> {
    let Err(crate::runout::Missed::PastFar(t)) = crossed else {
        return crossed;
    };
    let Some(slot) = slot.filter(|s| s.is_none()) else {
        return Err(crate::runout::Missed::SecondFar);
    };
    let at = crate::runout::spoke(body, run, k, f, v, t, reach)
        .ok_or(crate::runout::Missed::PastFar(t))?;
    *slot = Some(at);
    Ok(t)
}

/// At an end on end face `f` at vertex `v` (end `end` of `run`), a rail that stopped on its
/// own face's boundary past the vertex without leaving it ([`crate::runout::stops_past`]):
/// #2843's chamfer clear of the seam, whose rail on the flat runs on past the end disc to
/// the seam. It ends where it crosses the end face's surface, as a run-out rail does
/// ([`crate::runout::crossing`]): its run's end there, whether past the face (row `TB16`),
/// and the proof a tangent seam's test owes. Where it crosses none, the stop is read as
/// before; a crossing that could not be read refuses the end, never read as none.
#[allow(clippy::too_many_arguments)]
fn stopped_past(
    body: &Brep,
    run: &Run,
    (v, f, end): (VertexId, FaceId, usize),
    runs: &mut [[f64; 2]; 2],
    (crossed_past, mixed): (&mut [bool; 2], &mut [bool; 2]),
    owed: &mut [[Option<Owed>; 2]; 2],
    left: impl Fn(usize) -> bool,
    (tv, tol): ([f64; 2], f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), GeomError> {
    let reach = run.one_point(tol);
    let Some(&t_v) = tv.get(end) else {
        return Ok(());
    };
    for (k, traced) in run.ends().iter().enumerate() {
        let Some(at @ TraceEnd::Boundary { bracket: [a, b] }) = traced.get(end) else {
            continue;
        };
        let Some(&inner) = runs.get(k).and_then(|r| r.get(1 - end)) else {
            continue;
        };
        if !crate::runout::stops_past(at, end, t_v, left(k)) {
            continue;
        }
        let crossed = crate::runout::crossing(
            body,
            run,
            k,
            f,
            v,
            [t_v, 0.5 * (a + b), inner],
            reach,
            false,
            budget,
            stop,
        );
        // a crossing short of the vertex, by more than the trace's bracket, is not this end's
        // (an upright round's rail stopped past its end face's edge crosses the face's
        // surface back inside the run): the stop is read as before
        let (t, beyond) = match crossed.value {
            Ok(got) => got,
            Err(crate::runout::Missed::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
            Err(crate::runout::Missed::Stopped) => return Err(GeomError::Stopped),
            Err(crate::runout::Missed::Unread) => {
                return Err(GeomError::EndUnread {
                    edge: run.lead(),
                    face: f,
                    end: v,
                });
            }
            // the pin's vertices failing: the rail misses the end face's surface, so the
            // End is judged as one that failed (row PF1990): where a ball whose rail still
            // ends on the face is below the blend's, it passes over the face and is refused
            // so, a chamfer as a round; otherwise the stop is read as before. Asked of a blend
            // that adds material only: its fill would hang past the end face. One whose edge is
            // convex at all 17 readings is taken to cut material away: it passes over a narrow
            // end face and is cut by the faces beyond it (row PF9007: a chamfer wider than the
            // small round it ends at), and is judged only if it fails to build
            // ([`passes_over`], as the pin asks it)
            Err(crate::runout::Missed::NoCrossing) => {
                if crate::runout::takes_away(body, run, t_v, budget, stop).map_err(|m| {
                    let edge = run.lead();
                    fit_missed(
                        m,
                        GeomError::RunOut {
                            edge,
                            face: f,
                            end: Some(v),
                        },
                    )
                })? {
                    continue;
                }
                // Boundary brackets are ordered along the march. The rail ends
                // at b. Stopping the surface test at the midpoint can miss a
                // crossing in the last half of the bracket.
                match passes_over_stopped(
                    body,
                    run,
                    (k, f, v),
                    [t_v, inner, *b],
                    tol,
                    budget,
                    stop,
                )? {
                    Some(refused) => return Err(refused),
                    None => continue,
                }
            }
            Err(_) => continue,
        };
        // the rail whose side edge bends as the round does, at an End of mixed convexity,
        // ends where it crosses the end face's surface wherever that is, short of the
        // vertex too (the pin's `RailXExtendedEdgeuse`, row PF5770): on the side edge
        // continued back past the vertex, off the face, which the pin extends over the
        // round ([`Ready::mixed`])
        let short = if end == 0 { t - t_v } else { t_v - t };
        if short > (b - a).abs() {
            if !extends(body, run, (v, f), k, t_v, budget, stop)? {
                continue;
            }
            if let Some(slot) = mixed.get_mut(end) {
                *slot = true;
            }
        }
        if let Some(slot) = runs.get_mut(k).and_then(|r| r.get_mut(end)) {
            *slot = t;
        }
        if beyond && let Some(slot) = crossed_past.get_mut(end) {
            *slot = true;
        }
        if let (Some(o), Some(slot)) = (
            crossed.retried,
            owed.get_mut(k).and_then(|e| e.get_mut(end)),
        ) {
            *slot = Some(o);
        }
    }
    Ok(())
}

/// Whether rail `k` of `run` ends on end face `f`'s surface continued at vertex `v`: the
/// pin's End of mixed convexity (`make_nx1_corner_topology`, `mixed`), whose rail on the side
/// of the round's convexity is `RailXExtendedEdgeuse`, its end the crossing with the end face
/// extended. A side edge is of the round's convexity where it is sharp and bends as the
/// blended edge does, or where its faces meet tangentially at `v` (the pin's
/// `same_convexity_edges` and `tangent_sides_same_convexity`), read at the size of the
/// round's section at the vertex (`t_v`). The End is mixed where the other rail's side edge
/// is not. A tangency or bend not read, one that fell back (RD18), or a side edge not
/// found, is no extension.
fn extends(
    body: &Brep,
    run: &Run,
    (v, f): (VertexId, FaceId),
    k: usize,
    t_v: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, GeomError> {
    let Some(vertex) = body.vertex(v) else {
        return Ok(false);
    };
    let e = run.at_vertex(body, v);
    let points: Vec<Point3> = run
        .blend()
        .supports()
        .iter()
        .map(|s| s.surface().point(s.rail().point(t_v)))
        .collect();
    let size = match points[..] {
        [a, b] => (a - b).length(),
        _ => return Ok(false),
    };
    let read = |x: EdgeId, budget: &mut Budget| match crate::plan::character(
        body, x, size, budget, stop,
    ) {
        Ok(c) => Ok(Some(c)),
        Err(crate::PlanError::Exhausted(x)) => Err(GeomError::Exhausted(x)),
        Err(crate::PlanError::Stopped) => Err(GeomError::Stopped),
        Err(_) => Ok(None),
    };
    let Some(own) = read(e, budget)? else {
        return Ok(false);
    };
    let mut same = [false; 2];
    for (g, slot) in run.faces().into_iter().zip(&mut same) {
        let Some(side) = vertex.edges().find(|x| {
            x.id() != e && x.fins().any(|h| h.face == g) && x.fins().any(|h| h.face == f)
        }) else {
            return Ok(false);
        };
        let tangent = match crate::corner::tangent_at(body, side.id(), v, budget, stop) {
            Ok(got) if got.retried.is_none() => got,
            Err(crate::TraceError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
            Err(crate::TraceError::Stopped) => return Err(GeomError::Stopped),
            _ => return Ok(false),
        };
        *slot = tangent.value || read(side.id(), budget)? == Some(own);
    }
    Ok(same.get(k) == Some(&true) && same.contains(&false))
}

/// [`stopped_past`]'s rail `k` that crossed no end face surface (`f`, at vertex `v`; `[t_v,
/// inner, reached]` its spine parameters at the vertex, at its other end and where it
/// stopped): the pin's End whose vertices failed (`rail_crossing_nearest` finding no end on
/// the end face's surface), judged by `end_passing_over_end_face`. The refusal naming the
/// largest ball whose rail still ends on the face, where the rail misses the surface and that
/// ball is below the blend's; `None` otherwise, or where the judgement fails (the pin's
/// `Err(_) => None`: nothing is built from it).
///
/// # Errors
///
/// [`GeomError::Exhausted`] and [`GeomError::Stopped`].
fn passes_over_stopped(
    body: &Brep,
    run: &Run,
    (k, f, v): (usize, FaceId, VertexId),
    [t_v, inner, reached]: [f64; 3],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<GeomError>, GeomError> {
    let missed = |m| match m {
        crate::runout::Missed::Exhausted(x) => Err(GeomError::Exhausted(x)),
        crate::runout::Missed::Stopped => Err(GeomError::Stopped),
        _ => Ok(None),
    };
    match crate::runout::meets_end_surface(run, k, body, f, [inner, reached], budget, stop) {
        Ok(false) => {}
        Ok(true) => return Ok(None),
        Err(m) => return missed(m),
    }
    let e = run.at_vertex(body, v);
    match crate::runout::over_end_fit(body, run, e, k, f, v, t_v, tol, budget, stop) {
        Ok(Some(fits)) => Ok(Some(GeomError::PassesOverEndFace {
            edge: e,
            face: f,
            fits,
        })),
        Ok(None) => Ok(None),
        Err(m) => missed(m),
    }
}

/// Row `PF2332`, scx's cause where the pin's trim leaks (`TrimLoopDoesNotSeparate`, the
/// #10876 ledge's convex chain after its concave round): for a convex round, at each [`EndKind::OnEndFace`] end
/// of `run` on a plane end face `E`, each rail must reach `E` from the side of `E` the edge
/// lies on (read at the middle of the link, among `runs`, whose middle lies farthest from
/// `E` of those on the same two faces as `run`'s joined to it through vertices, the edge split at seams' vertices; for a lone edge whose middle's feet are off their faces, at its first station,
/// `lone`, where they are on: row `PF2602`). The rail's stored point at the span end nearest
/// that middle (or `lone`), more than the span's certified bound and `tol` on `E`'s far side,
/// is a rail that runs past the end face before the cut ends it, where the span's uv cell on
/// its support also lies wholly outside the support's region (the rail is off the body there,
/// as in a roll-over or a lens past the end it is not): the region the rails bound on the
/// support reaches past the end, and the round would cut into the faces beyond. Refused
/// [`GeomError::RailPastEndFace`]; decided before any face is built, from the trace, not a
/// retry. An edge within `tol` of `E` at every such middle, or an end face that is not a
/// plane, is not judged.
///
/// Read on the split edge, not on the ending link alone (row PF5464): a link cut short by a
/// seam's vertex near the end face (a screw blade's helical edge, split by the bore's seam 0.56 mm
/// below the cap) has its middle so near `E` that the rail an oblique run-out carries past
/// `E` there, as every station near an oblique end has one, was read as the round running
/// past its end face; the same edge with no seam on it, or the seam elsewhere, builds. Links
/// on other faces are not read for it (the #10876 ledge's arc link, whose rail lies wholly
/// behind its end face, is judged at its own middle beside the line it runs on into).
///
/// Work: per End on a plane, one point per link and two rail points, each with a plane
/// distance.
fn rail_past_end_face(
    body: &Brep,
    plan: &Plan,
    run: &Run,
    runs: &[Run],
    lone: Option<f64>,
    tol: f64,
) -> Result<(), GeomError> {
    let e = run.lead();
    let Some(verts) = run.pieces().ends(body) else {
        return Ok(());
    };
    // only a convex round cuts into what lies past its end; a concave round past its end face
    // adds material there, which the run-out and roll-over rules judge
    if crate::corner::bend_of(plan, e) != Some(crate::Bend::Convex) {
        return Ok(());
    }
    // each middle (or `lone`) of the links of one edge split on its own faces (the same two
    // faces as `run`'s): its run and spine parameter there, and the point
    let faces = |x: EdgeId| {
        let mut f: Vec<FaceId> = body
            .edge(x)
            .map_or_default(|y| y.fins().map(|g| g.face).collect());
        f.sort_unstable();
        f
    };
    let own = faces(e);
    // only the links joined to `e` through vertices by links on the same two faces (review
    // 1218zc): a chain that leaves the pair and comes back to it holds a link of another
    // stretch, whose middle says nothing of this end
    let ends = |x: EdgeId| body.edge(x).map(|y| [y.start().id(), y.end().id()]);
    let mut split: Vec<EdgeId> = run.pieces().iter().collect();
    let mut grew = true;
    while grew {
        grew = false;
        for r in runs {
            let x = r.lead();
            if split.contains(&x) || faces(x) != own {
                continue;
            }
            let Some(xe) = r.pieces().ends(body) else {
                continue;
            };
            if split
                .iter()
                .filter_map(|&y| ends(y))
                .any(|ye| ye.iter().any(|v| xe.contains(v)))
            {
                split.extend(r.pieces().iter());
                grew = true;
            }
        }
    }
    let middles: Vec<(&Run, f64, Point3)> = runs
        .iter()
        .filter(|r| split.contains(&r.lead()))
        .filter_map(|r| {
            let (curve, [a, b]) = r.along(body).ok()?.curve(body).ok()?;
            let t = lone.unwrap_or(a + 0.5 * (b - a));
            Some((r, t, curve.point(t)))
        })
        .collect();
    for (end, v) in verts.into_iter().enumerate() {
        // an end a roll-on to an End settles (`Run::rolls_on`) runs past its face by design
        if run.rolls_on(end)
            || plan.corner(v).map(crate::Corner::kind) != Some(CornerKind::End(EndKind::OnEndFace))
        {
            continue;
        }
        let Some(f) = end_face(body, plan, v, run.faces()) else {
            continue;
        };
        let Some(Surface::Plane(plane)) = body.face(f).map(scx_brep::Face::surface) else {
            continue;
        };
        let (o, n) = (plane.frame().origin(), plane.frame().z().as_vec());
        // the link whose middle lies farthest from the end face
        let Some((read, t_m, side)) = middles
            .iter()
            .map(|(r, t, p)| (*r, *t, (*p - o).dot(n)))
            .max_by(|a, b| a.2.abs().total_cmp(&b.2.abs()))
        else {
            continue;
        };
        if side.abs() <= tol {
            continue;
        }
        if rail_past(body, read, t_m, (o, n, side), tol) {
            return Err(GeomError::RailPastEndFace { edge: e, face: f });
        }
    }
    Ok(())
}

/// Whether a rail of `run`, at its stored point at the span end nearest spine parameter
/// `t_m`, lies more than the span's bound and `tol` on the far side of the plane through `o`
/// square to `n` from `side` (the reading point's signed distance), off its support's region
/// ([`rail_past_end_face`]).
fn rail_past(
    body: &Brep,
    run: &Run,
    t_m: f64,
    (o, n, side): (Point3, Vec3, f64),
    tol: f64,
) -> bool {
    // the rail's stored point at the span end nearest the reading point: inside the edge,
    // never on a stretch the march ran past the vertex
    let Some((span, at_end)) = run
        .spans()
        .iter()
        .flat_map(|s| [(s, 0_usize), (s, 1)])
        .min_by(|a, b| {
            let d = |(s, i): &(&RailSpan, usize)| {
                (s.t().get(*i).copied().unwrap_or(f64::INFINITY) - t_m).abs()
            };
            d(a).total_cmp(&d(b))
        })
    else {
        return false;
    };
    let inner = 3 * at_end;
    run.faces().into_iter().enumerate().any(|(k, face)| {
        let (Some(support), Some(c), Some(&bound)) = (
            body.face(face),
            span.controls().get(k).and_then(|c| c.get(inner)).copied(),
            span.bound().get(k),
        ) else {
            return false;
        };
        let at = (support.surface().point(c) - o).dot(n);
        // and the rail is off its support there: the span's cell, which holds both the
        // exact foot and the stored rail, lies wholly outside the support's region
        // a rail traced on past its face on purpose (`Run::past`: a roll-over, a lens past
        // the end) is not judged
        let off = !run.past().get(k).copied().unwrap_or(false)
            && span
                .cells()
                .get(k)
                .is_some_and(|cell| support.side_of_cell(*cell) == Some(scx_brep::UvSide::Outside));
        off && at * side.signum() < -(bound + tol)
    })
}

/// The side edge each turned-back end takes off ([`Ctx::gone`]): none where the rail rolled,
/// whose side edge is not the end's.
fn gone_at(turned: [Option<crate::turned_back::TurnedBack>; 2]) -> [Option<EdgeId>; 2] {
    turned.map(|t| t.filter(|t| t.along.is_none()).map(|t| t.side))
}

/// The rail of `run` that turns back past its side edge at the end `v` on `f`
/// ([`crate::turned_back::turned_back`]), its faces' nets read against their proved planes.
fn turned_end(
    body: &Brep,
    plan: &Plan,
    run: &Run,
    (v, f): (VertexId, FaceId),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<crate::turned_back::TurnedBack>, GeomError> {
    use crate::flat::Halt;
    let Some(c) = plan.corner(v) else {
        return Ok(None);
    };
    let halted = |h| match h {
        Halt::Exhausted(x) => GeomError::Exhausted(x),
        Halt::Stopped => GeomError::Stopped,
    };
    let planes = crate::turned_back::planes_at(body, run, f, tol, budget, stop).map_err(halted)?;
    crate::turned_back::turned_back(body, run, v, f, c.others(), &planes, tol, budget, stop)
        .map_err(halted)
}

/// Whether the blend of `e` runs on past the turned-back end `tb` onto the face its end face runs
/// on into ([`crate::turned_back::end_face_runs_on`]).
fn end_runs_on(
    body: &Brep,
    plan: &Plan,
    e: EdgeId,
    tb: &crate::turned_back::TurnedBack,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<crate::retried::Retried<bool>, GeomError> {
    let convex = crate::corner::bend_of(plan, e) == Some(crate::Bend::Convex);
    crate::turned_back::end_face_runs_on(body, tb, convex, budget, stop).map_err(tangency_halt)
}

/// What a tangency read halts with ([`crate::turned_back::end_face_runs_on`]'s two errors).
fn tangency_halt(x: crate::TraceError) -> GeomError {
    match x {
        crate::TraceError::Exhausted(x) => GeomError::Exhausted(x),
        _ => GeomError::Stopped,
    }
}

/// The end face at an [`EndKind::OnEndFace`] vertex `v`: the one face every edge of the
/// corner not blended bounds, other than the supports.
fn end_face(body: &Brep, plan: &Plan, v: VertexId, supports: [FaceId; 2]) -> Option<FaceId> {
    let others = plan.corner(v)?.others();
    let faces_of = |e: EdgeId| -> Vec<FaceId> {
        body.edge(e)
            .map_or_default(|x| x.fins().map(|f| f.face).collect())
    };
    let (first, rest) = others.split_first()?;
    let mut common: Vec<FaceId> = faces_of(*first)
        .into_iter()
        .filter(|f| !supports.contains(f))
        .collect();
    for e in rest {
        let fs = faces_of(*e);
        common.retain(|f| fs.contains(f));
    }
    common.sort_unstable();
    common.dedup();
    match common.as_slice() {
        [f] => Some(*f),
        _ => None,
    }
}

/// The face rail end `q` crosses onto from its support `face` (row `BL7n-b`): across the
/// one boundary edge of `face`, other than the round's own edge `own`, whose foot from `q`
/// lies on it within `reach`. `None` where no such edge holds `q`, or more than one face
/// does (a rail ending at a vertex of its face).
///
/// # Errors
///
/// [`GeomError::Exhausted`] and [`GeomError::Stopped`].
fn crossed_onto(
    body: &Brep,
    own: &EdgePieces,
    face: FaceId,
    q: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, GeomError> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let mut found: Option<FaceId> = None;
    for lp in f.loops() {
        for u in lp.uses() {
            let edge = u.edge();
            if own.covers(edge.id()) {
                continue;
            }
            let Some(onto) = edge.fins().map(|fin| fin.face).find(|g| *g != face) else {
                continue;
            };
            let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            let d = match curve.invert_within(q, Some(interval), budget, stop) {
                Ok(scx_curve::Inversion::Inside(x)) => x.distance,
                Err(CurveError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(GeomError::Stopped),
                _ => continue,
            };
            if d > reach {
                continue;
            }
            if found.is_some_and(|g| g != onto) {
                return Ok(None);
            }
            found = Some(onto);
        }
    }
    Ok(found)
}

/// The end of a run whose leaves were not certified at an end face `f` (an
/// [`EndKind::OnEndFace`] vertex `v`, whose other edges are `others`): the face's cut, unless
/// one rail's end lies on its support's edge with another face `g` (row `BL7n-b`). That rail
/// runs past `f` onto `g`: the round is cut by both, as the material is ([`EndAt::Cuts`], the
/// end faces' chain [`crate::corner::end_chain`], as for a certified leave past `f`).
#[allow(clippy::too_many_arguments)]
fn uncertified_end(
    body: &Brep,
    run: &Run,
    (v, others): (VertexId, &[EdgeId]),
    f: FaceId,
    ends: [f64; 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EndAt, GeomError> {
    let mut onto = [None; 2];
    for (j, ((slot, s), face)) in onto
        .iter_mut()
        .zip(run.blend().supports())
        .zip(run.faces())
        .enumerate()
    {
        let Some(&t) = ends.get(j) else { continue };
        let q = s.surface().point(s.rail().point(t));
        *slot = crossed_onto(body, run.pieces(), face, q, reach, budget, stop)?;
    }
    let past = |g: Option<FaceId>| g.filter(|&g| g != f);
    let onto = match onto.map(past) {
        [Some(g), None] => [g, f],
        [None, Some(g)] => [f, g],
        _ => return Ok(EndAt::Cut(v, f)),
    };
    Ok(
        match crate::corner::end_chain(body, others, run.faces(), onto)
            .and_then(|(faces, edges)| Chain::of(&faces, &edges))
        {
            Some(chain) => EndAt::Cuts(v, chain),
            None => EndAt::Cut(v, f),
        },
    )
}

/// The cliff at a [`JoinKind::Cliff`] vertex `v` for the round on `supports`: the face across
/// the one edge of the corner not blended that bounds exactly one support (its pinched face).
fn cliff_face(body: &Brep, plan: &Plan, v: VertexId, supports: [FaceId; 2]) -> Option<FaceId> {
    let mut found = None;
    for e in plan.corner(v)?.others() {
        let faces: Vec<FaceId> = body.edge(*e)?.fins().map(|f| f.face).collect();
        let [f0, f1] = faces[..] else {
            continue;
        };
        let cliff = match (supports.contains(&f0), supports.contains(&f1)) {
            (true, false) => f1,
            (false, true) => f0,
            _ => continue,
        };
        if found.is_some_and(|f| f != cliff) {
            return None;
        }
        found = Some(cliff);
    }
    found
}

/// The net's box `re` (its `u` the spine parameter) for the cut of a Join on another link's
/// section across a sharp side edge (rows `PF1613`, `PF1671`, [`EndAt::JoinCut`]): widened at
/// its end `end` by the spread of the rails' ends along the spine. One rail ends at the box's
/// side, where the section's plane holds the side edge; the cut leaves that rail tangent to the
/// side edge, so it grazes the box's side there. The net is continued over the widened box
/// ([`scx_surface::extend`], unchanged on its domain): over the net alone, read past its knots,
/// the plane cut of the window rims (`pt-5a69`, `pt-a07a`) is unresolved.
fn join_box(re: Extent2d, rails: &[FaceRail; 2], end: usize) -> Option<Extent2d> {
    let at = |r: &FaceRail| {
        let o = r.over();
        if end == 0 { o.min() } else { o.max() }
    };
    let [a, b] = rails.each_ref().map(at);
    let spread = (a - b).abs();
    let (x, y) = (re.x_interval(), re.y_interval());
    let (lo, hi) = if end == 0 {
        (x.min() - spread, x.max())
    } else {
        (x.min(), x.max() + spread)
    };
    Extent2d::from_bounds(lo, y.min(), hi, y.max())
}

/// The parameters on the bounded surface `fs`, carried on by its end pieces, that a walk from the
/// place `from` on it (a blend's end vertex) straight toward `q` comes to: `[start, foot]`, where the walk
/// is shown to be the way to `q` past the net's own end there, else `None`. `face` gives the box
/// the face on it that ends at `from` reaches in uv ([`scx_brep::Face::uv_enclosure`]: its loops' own box
/// may pass its end far), read only where a walk comes to `q`.
///
/// Each step goes along the surface toward `q` by the distance left, taken into the parameters at the
/// speed there, so where the speed grows a step may pass a foot and land on a further one, and the
/// net's own domain may hold `q` on the way. So what the walk comes to is only a place to try:
///
/// - It is a place the net does not hold itself, not over a seam or a pole: there the surface goes on as
///   another part of the net.
/// - `from` stands on each side of `face` it lies past. The way there is then off the face from the
///   first: over what the net has left past the face's end, if any, and on the end piece carried on.
/// - All that way the surface goes toward `q` ([`nears`]), so it does not pass `q` before.
///
/// It says which end of a net that all but closes on itself is carried on (row PF8900: a log under a
/// block, its two ends the block's walls), and how far, however much its end piece slows there (row
/// PF9053). A parameter past the domain is read on the end piece carried on ([`Surface::jet`]), so
/// nothing is built here.
// perf: PF8900, PF9053: one inversion and a few derivatives for each rail end on a net end face, and
// the derivatives' boxes along the way where one is carried on
fn walked(
    fs: &Surface,
    face: impl FnOnce() -> Option<Extent2d>,
    from: Point3,
    q: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Point2; 2]>, SurfaceError> {
    let start = fs.invert(from, None, None, budget, stop)?.into_foot();
    if !(start.distance <= reach) {
        return Ok(None);
    }
    let d = fs.domain();
    let clamp = |dom: ParamDomain, x: f64| match dom {
        ParamDomain::Bounded(b) => x.clamp(b.min(), b.max()),
        _ => x,
    };
    // whether `end` is a place only the net carried on has: past a side of its domain that is
    // no single point (a pole) and does not meet the opposite side (a seam)
    let past_own = |end: Point2| {
        let near = Point2::new(clamp(d.u, end.x), clamp(d.v, end.y));
        let here = fs.point(near);
        if (here - q).length() <= reach {
            return false;
        }
        let jet = fs.jet::<1>(near, [Approach::Above; 2]);
        let meets =
            |past: ParamDomain, x: f64, cross: Option<Vec3>, across: ParamDomain, u: bool| {
                let ParamDomain::Bounded(b) = past else {
                    return false;
                };
                if b.contains_value(x, 0.0) {
                    return false;
                }
                let other = if x < b.min() { b.max() } else { b.min() };
                let other = if u {
                    Point2::new(other, near.y)
                } else {
                    Point2::new(near.x, other)
                };
                let wide = match across {
                    ParamDomain::Bounded(b) => b.length(),
                    ParamDomain::Periodic { period, .. } => period,
                    _ => f64::INFINITY,
                };
                (fs.point(other) - here).length() <= reach
                    || cross.is_none_or(|t| t.length() * wide <= reach)
            };
        !meets(d.u, end.x, jet.get(0, 1), d.v, true)
            && !meets(d.v, end.y, jet.get(1, 0), d.u, false)
    };
    let mut at = start.at;
    let mut left = f64::INFINITY;
    let mut best = at;
    loop {
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        let jet = fs.jet::<1>(at, [Approach::Above; 2]);
        let (Some(p), Some(su), Some(sv)) = (jet.get(0, 0), jet.get(1, 0), jet.get(0, 1)) else {
            return Ok(None);
        };
        let w = q - Point3::new(p.x, p.y, p.z);
        let far = w.length();
        // gaining less than a tenth: down at rounding, or no way to `q`
        if !(far < 0.9 * left) {
            break;
        }
        (left, best) = (far, at);
        if far == 0.0 {
            break;
        }
        // the direction along the surface toward `q`, in the parameters
        let (uu, uv, vv) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let (cu, cv) = (w.dot(su), w.dot(sv));
        let det = uu * vv - uv * uv;
        let (du, dv) = ((cu * vv - cv * uv) / det, (cv * uu - cu * uv) / det);
        let along = (su * du + sv * dv).length();
        let by = far / along;
        let next = Point2::new(at.x + by * du, at.y + by * dv);
        if !(det > 0.0 && along > 0.0 && next.x.is_finite() && next.y.is_finite()) {
            break;
        }
        at = next;
    }
    let in_turn = |dom: ParamDomain, x: f64| match dom {
        ParamDomain::Periodic { period, base, .. } => base <= x && x <= base + period,
        _ => true,
    };
    if !(in_turn(d.u, best.x) && in_turn(d.v, best.y) && left <= reach && past_own(best)) {
        return Ok(None);
    }
    let Some(face) = face() else {
        return Ok(None);
    };
    // the face's sides the walk ends past, where the vertex has to be
    let side = |u: bool, x: f64| {
        let b = if u {
            face.x_interval()
        } else {
            face.y_interval()
        };
        let on = x.clamp(b.min(), b.max());
        let at = if u {
            Point2::new(on, best.y)
        } else {
            Point2::new(best.x, on)
        };
        ((fs.point(best) - fs.point(at)).length() > reach).then_some(on)
    };
    let (u, v) = (side(true, best.x), side(false, best.y));
    let out = Point2::new(u.unwrap_or(start.at.x), v.unwrap_or(start.at.y));
    let stands = (u.is_some() || v.is_some()) && (fs.point(out) - from).length() <= reach;
    if !stands || !nears(fs, [out, best], q - from, budget)? {
        return Ok(None);
    }
    Ok(Some([start.at, best]))
}

/// Whether `fs`, carried on by its end pieces, goes toward `way` all along the straight line `[a, b]` in
/// its parameters: its derivative along the line has a part along `way` above zero over boxes that cover
/// the line, so no plane square to `way` is met twice. `false` where the boxes do not show it.
///
/// The line is the exact one from `a` to `b`. Its extent and its points are enclosed outward and its ends
/// are `a` and `b` themselves: with `a` far larger than the last knot span, `a + (b - a)` rounds to
/// a place short of `b`, and a whole span would go unread (t2 1302W).
fn nears(
    fs: &Surface,
    [a, b]: [Point2; 2],
    way: Vec3,
    budget: &mut Budget,
) -> Result<bool, SurfaceError> {
    /// The most halvings of the line: an arc of a third of a turn takes four.
    const HALVINGS: u32 = 8;
    let d = [Ivl::difference(b.x, a.x), Ivl::difference(b.y, a.y)];
    // the line's coordinate from `a` to `b` over `lo..hi` of it: monotone, and never past its ends
    let over = |[a, b]: [f64; 2], d: Ivl, lo: f64, hi: f64| {
        let at = |k: f64| {
            if k <= 0.0 {
                Ivl::from(a)
            } else if k >= 1.0 {
                Ivl::from(b)
            } else {
                Ivl::from(a) + d.times_point(k)
            }
        };
        let on = at(lo).hull(at(hi));
        [on.lo.max(a.min(b)), on.hi.min(a.max(b))]
    };
    let along =
        |s: Vec3<Ivl>| s.x.times_point(way.x) + s.y.times_point(way.y) + s.z.times_point(way.z);
    let mut left = vec![(0.0, 1.0, 0)];
    while let Some((lo, hi, cut)) = left.pop() {
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        // none over a box so wide that a weight carried on is not shown above zero: halved too
        let [u, v] = [
            over([a.x, b.x], d[0], lo, hi),
            over([a.y, b.y], d[1], lo, hi),
        ];
        let gain = Extent2d::from_bounds(u[0], v[0], u[1], v[1])
            .and_then(|b| fs.jet1_over(b))
            .map(|jet| along(jet.su) * d[0] + along(jet.sv) * d[1]);
        if gain.is_some_and(|g| g.lo > 0.0) {
            continue;
        }
        if gain.is_some_and(|g| g.hi <= 0.0) || cut == HALVINGS {
            return Ok(false);
        }
        let mid = 0.5 * (lo + hi);
        left.extend([(lo, mid, cut + 1), (mid, hi, cut + 1)]);
    }
    Ok(true)
}

/// `b` widened by [`PAD`] of each side (and a little where a side has no width).
pub(crate) fn padded(b: &Extent2d) -> Option<Extent2d> {
    b.expanded_vec(Vec2::new(
        PAD * b.x_length() + 1e-6,
        PAD * b.y_length() + 1e-6,
    ))
}

/// The round's uv over its rails: the rails' pcurves at their ends and middles, padded
/// within a period ([`padded_in_period`]).
fn round_box(surface: &Surface, rails: &[FaceRail; 2]) -> Option<Extent2d> {
    let mut uv = Vec::with_capacity(6);
    for r in rails {
        let o = r.over();
        for t in [o.min(), o.mid(), o.max()] {
            uv.push(r.on_blend().point(t));
        }
    }
    Extent2d::hull(uv).and_then(|b| padded_in_period(surface, &b))
}

/// A net round's box `re` ([`round_box`]) at a crest of rail `k`, cut back to what the round's
/// face keeps there, with a thousandth to spare: across, the rails; along, the farther of the
/// two rails' ends. An end face leaning over the round crosses it in a loop that closes past
/// both, and two arcs of that loop join `D` to the other rail's end. `D` lies on no rail, so
/// [`Ctx::inner_arc`] tells them apart by this box alone.
fn crest_box(re: &Extent2d, rails: &[FaceRail; 2], (end, k): (usize, usize)) -> Option<Extent2d> {
    let ends = |r: &FaceRail| {
        let o = r.over();
        let (near, far) = if end == 0 {
            (o.min(), o.max())
        } else {
            (o.max(), o.min())
        };
        [near, far].map(|t| r.on_blend().point(t))
    };
    let ([a, inner], [b, _]) = (ends(rails.get(k)?), ends(rails.get(1 - k)?));
    let (x, y) = (re.x_interval(), re.y_interval());
    let (du, dv) = (1e-3 * x.length(), 1e-3 * y.length());
    let (u0, u1) = if inner.x < a.x {
        (x.min(), x.max().min(a.x.max(b.x) + du))
    } else {
        (x.min().max(a.x.min(b.x) - du), x.max())
    };
    let (v0, v1) = (a.y.min(b.y) - dv, a.y.max(b.y) + dv);
    Extent2d::from_bounds(u0, y.min().max(v0), u1, y.max().min(v1))
}

/// `b` [`padded`], a periodic direction of `surface` no further than one period, the pad
/// shared evenly each side (PF1556). A box past a turn covers points of the surface twice and
/// has no NURBS image, which the general intersector's bounds read: a rim round run nearly
/// about its drum, its rails' box padded past the turn, had the cut at its far end refused
/// `Unresolved` and marched. A direction already a period or longer is left as padded.
pub(crate) fn padded_in_period(surface: &Surface, b: &Extent2d) -> Option<Extent2d> {
    let p = padded(b)?;
    let d = surface.domain();
    let within = |period: Option<f64>, raw: Extent1d, pad: Extent1d| match period {
        Some(per) if pad.length() > per && raw.length() < per => {
            let half = 0.5 * (per - raw.length());
            Extent1d::new(raw.min() - half, raw.max() + half)
        }
        _ => Some(pad),
    };
    let u = within(d.u.period(), b.x_interval(), p.x_interval())?;
    let v = within(d.v.period(), b.y_interval(), p.y_interval())?;
    Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max())
}

/// Moves rail 1's pcurve on the round by whole periods to the turn of rail 0's (row
/// `BL41`): each closed form reads its own turn of a periodic round (a rail on the seam
/// reads either side, by a rounding), while the round between them spans less than half a
/// turn (its section's sweep). Unmoved where the round has no period.
fn same_turn(surface: &Surface, rails: &mut [FaceRail; 2]) -> Result<(), PcurveError> {
    let d = surface.domain();
    let periods = [d.u.period(), d.v.period()];
    if periods == [None, None] {
        return Ok(());
    }
    let [r0, r1] = rails;
    let (a, b) = (
        r0.on_blend.point(r0.over.mid()),
        r1.on_blend.point(r1.over.mid()),
    );
    let turns = |p: Option<f64>, g: f64| p.map_or(0.0, |p| (g / p).round());
    let m = [turns(periods[0], a.x - b.x), turns(periods[1], a.y - b.y)];
    if m == [0.0, 0.0] {
        return Ok(());
    }
    r1.on_blend = scx_brep::pcurve::shifted(&r1.on_blend, m, periods).ok_or_else(|| {
        PcurveError::NoClosedForm {
            curve: CurveKind::of(&r1.curve),
            surface: SurfaceKind::of(surface),
        }
    })?;
    Ok(())
}

/// `at` moved by whole periods of `surface` to the turn nearest `to`.
fn nearest_turn(surface: &Surface, at: Point2, to: Point2) -> Point2 {
    let d = surface.domain();
    let near = |p: Option<f64>, a: f64, to: f64| p.map_or(a, |p| a + p * ((to - a) / p).round());
    Point2::new(
        near(d.u.period(), at.x, to.x),
        near(d.v.period(), at.y, to.y),
    )
}

/// The step in uv from foot `at` of `q` on a bounded `surface` to `q`, out past each side of
/// the domain the foot stops at (row PF6348); zero in a direction the foot is not stopped in,
/// or past whose side `q` lies by no more than the rounding of its coordinates. A cut that
/// meets the side at a tangent (a round's cut by a cylinder, tangent to its rim at a run-out
/// rail's end) and is traced only to the side stops short of `q` by the root of that step:
/// 3.2e-10 past the side, 2.0e-5 along the cut.
fn past_side(surface: &Surface, at: Point2, q: Point3) -> Point2 {
    let d = surface.domain();
    let r = q - surface.point(at);
    let size = q.x.abs().max(q.y.abs()).max(q.z.abs());
    let noise = scx_num::tol::rounding_of_copies(size).mm();
    let jet = surface.jet::<1>(at, [Approach::Above; 2]);
    let step = |along: Option<Vec3>, t: f64, dom: ParamDomain| {
        let (ParamDomain::Bounded(e), Some(along)) = (dom, along) else {
            return 0.0;
        };
        let speed = along.length();
        let by = r.dot(along) / speed;
        let out = (t <= e.min() && by < -noise) || (t >= e.max() && by > noise);
        if out { by / speed } else { 0.0 }
    };
    Point2::new(
        step(jet.get(1, 0), at.x, d.u),
        step(jet.get(0, 1), at.y, d.v),
    )
}

/// Whether `at` falls in `b`, up to whole periods of a periodic direction.
fn in_box(at: Point2, b: &Extent2d, periods: [Option<f64>; 2]) -> bool {
    let fits = |t: f64, e: Extent1d, p: Option<f64>| match p {
        Some(p) => e.length() >= p || (e.min() + (t - e.min()).rem_euclid(p)) <= e.max(),
        None => e.min() <= t && t <= e.max(),
    };
    fits(at.x, b.x_interval(), periods[0]) && fits(at.y, b.y_interval(), periods[1])
}

/// How a rib is marched where it has no closed form: the tolerance, mm, and the debt its
/// record owes (`None`: the march's own, [`Owed::RibTrace`] or [`Owed::RibTangentEnd`]).
#[derive(Debug, Clone, Copy)]
struct March {
    tol: f64,
    owed: Option<Owed>,
}

/// `net` as a procedural blend surface turned so its normal at `u` on its first `v` side
/// points along `want` (flipped in `v` where it points against it): one rule for every face
/// made on a net. `Err(Some(_))` where the procedural surface is refused, `Err(None)` where
/// it has no normal there or will not flip.
pub(crate) fn facing(
    net: BlendNet,
    u: f64,
    want: Vec3,
) -> Result<Procedural, Option<ProceduralError>> {
    let probe = Procedural::new(Definition::Blend(BlendSurface::from(net.clone())))?;
    let d = probe.net().domain();
    let at = Point2::new(u, d.y_interval().min());
    let toward = Surface::Procedural(Arc::new(probe.clone()))
        .normal(at, ABOVE)
        .ok_or(None)?;
    if Vec3::from(toward).dot(want) < 0.0 {
        let s = BlendSurface::placed(net, &scx_num::math::Affine::IDENTITY, [false, true])
            .map_err(|_: SurfaceError| None)?;
        return Ok(Procedural::new(Definition::Blend(s))?);
    }
    Ok(probe)
}

/// Row PF5338 s4e3c (t2 1218zu, 1218zz6, 1218zz13): whether the traced cut `cut` on a
/// piece's net is the arc [`plane_side::along_u`] proved on its trim: its pcurve's `u`,
/// ends and every point between, stays within the trim's band
/// ([`plane_side::trace_band`], [`plane_side::within_trim`]), `None` (no band) failing. The
/// band is the proof's alone: a segment of the plane's cut elsewhere on the net, whose ends
/// happen to lie within reach of the boundary hits, a trace leaving the trim between valid
/// ends, or one in a neighbouring span inside the ends' rounding, fails.
fn bound_to_trim(cut: &Rib, band: Option<Extent1d>) -> bool {
    band.is_some_and(|band| plane_side::within_trim(&cut.on_blend, cut.over(), band))
}

/// The NURBS net a procedural round's points are exactly ([`Procedural::exact_net`]), as a
/// surface the intersectors read, over its domain: the same points at the same `uv`, so a
/// cut traced on it and its pcurve there are the cut and pcurve on the round (row `BL7p`).
pub(crate) fn exact_net(round: &Surface) -> Option<(Surface, Extent2d)> {
    let Surface::Procedural(p) = round else {
        return None;
    };
    let net = p.exact_net()?;
    let d = net.domain();
    Some((Surface::Nurbs(Arc::new(net.clone())), d))
}

/// Row PF4831 (the pin's #32020 `facing_end`, set in `calc_rail_int_edgeuse_with_solvers`
/// once its walk across seams' vertices finds no crossing): whether the side edge at end
/// vertex `v` between support `sk` and end face `f`, continued across seams' vertices
/// ([`crate::runout::side_pieces`]), runs to the other end of blended edge `e`'s open chain.
/// Only a walk that crosses at least one seam's vertex counts: a side edge that is one edge
/// between the two ends is paired at insert ([`crate::insert`]'s `facing_crests`).
fn faces_chain_end(
    body: &Brep,
    plan: &Plan,
    e: EdgeId,
    v: VertexId,
    sk: FaceId,
    f: FaceId,
) -> bool {
    let Some(ek) = body.vertex(v).and_then(|x| {
        x.edges()
            .find(|x| x.fins().any(|g| g.face == sk) && x.fins().any(|g| g.face == f))
    }) else {
        return false;
    };
    let Some((pieces, far)) = crate::runout::side_pieces(body, ek.id(), v) else {
        return false;
    };
    pieces.len() > 1
        && far != v
        && chain_ends(body, plan, e).is_some_and(|ends| ends.contains(&far))
}

/// Whether a chain of `plan` holds edge `x`.
fn holds(plan: &Plan, x: EdgeId) -> bool {
    plan.chains()
        .iter()
        .any(|c| c.chain().links().iter().any(|l| l.covers(x)))
}

/// Where chain `off` of `plan`, whose ball is off its face, is a piece of another chain's rim
/// that an opening cut loose ([`crate::past_opening::cut_loose`]), and that chain's rail passes
/// over the opening's wall: the refusal that chain's End gets blended alone, with its chain. The
/// blend that passes over the opening is then the blend of both (row PF8693: two bites crossing
/// just inside a disc's rim). `None` where no chain is so tied to `off`, whatever else on the
/// part passes over an opening, and where a rail's end is not read.
///
/// # Errors
///
/// [`GeomError::Exhausted`] and [`GeomError::Stopped`].
pub(crate) fn passes_over_beside(
    body: &Brep,
    plan: &Plan,
    off: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(usize, GeomError)>, GeomError> {
    let convex = |c: &crate::Planned| c.bend() == crate::Bend::Convex;
    let Some(piece) = plan.chains().get(off) else {
        return Ok(None);
    };
    if !plan.chains().iter().all(convex) || piece.chain().is_closed() {
        return Ok(None);
    }
    let links = piece.chain().links();
    let loose: Vec<EdgeId> = (links.iter().flat_map(|l| l.pieces().iter())).collect();
    let (Some(first), Some(last)) = (links.first(), links.last()) else {
        return Ok(None);
    };
    let end_of = |l: &crate::chain::Link, last: bool| {
        Some((l.end_piece(last), l.end_vertex(body, last).ok()?))
    };
    let (Some(from), Some(to)) = (end_of(first, false), end_of(last, true)) else {
        return Ok(None);
    };
    for (i, planned) in plan.chains().iter().enumerate() {
        if i == off || planned.chain().is_closed() {
            continue;
        }
        for run in planned.trace().map_or(&[][..], crate::trace::Trace::runs) {
            let run_ends = run.ends();
            let Ok(along) = run.along(body) else {
                continue;
            };
            let (Ok((_, over)), Ok(vs)) = (along.curve(body), along.ends(body)) else {
                continue;
            };
            for (end, (v, t_v)) in vs.into_iter().zip(over).enumerate() {
                let e = along.at_end(end);
                let Some(edge) = body.edge(e) else {
                    continue;
                };
                let reach = run.one_point(crate::chain::accuracy(body, edge));
                let Some(face) = end_face(body, plan, v, run.faces()) else {
                    continue;
                };
                for (k, &on) in run.faces().iter().enumerate() {
                    let (Some(TraceEnd::RunsOut { t: reached }), Some(&inner)) = (
                        run_ends.get(k).and_then(|x| x.get(end)),
                        run.rails().get(k).and_then(|x| x.get(1 - end)),
                    ) else {
                        continue;
                    };
                    if !crate::past_opening::cut_loose(
                        body,
                        |x| holds(plan, x),
                        (e, v),
                        on,
                        (&loose, [from, to]),
                    ) {
                        continue;
                    }
                    // read as this end is where the chain is blended alone ([`ready`]): a rail
                    // seen nearest the wall short of it passes over; any other answer, an end
                    // not read among them, does not
                    let crossed = crate::runout::crossing(
                        body,
                        run,
                        k,
                        face,
                        v,
                        [t_v, *reached, inner],
                        reach,
                        false,
                        budget,
                        stop,
                    );
                    match crossed.value {
                        Err(crate::runout::Missed::Crest(_)) if crossed.retried.is_none() => {
                            let cause = GeomError::PassesOverEndFace {
                                edge: e,
                                face,
                                fits: 0.0,
                            };
                            return Ok(Some((i, cause)));
                        }
                        Err(crate::runout::Missed::Exhausted(x)) => {
                            return Err(GeomError::Exhausted(x));
                        }
                        Err(crate::runout::Missed::Stopped) => return Err(GeomError::Stopped),
                        Ok(_) | Err(_) => {}
                    }
                }
            }
        }
    }
    Ok(None)
}

/// The two end vertices of the open chain blended edge `e` is a link of; `None` for a closed
/// chain or an edge no chain holds.
fn chain_ends(body: &Brep, plan: &Plan, e: EdgeId) -> Option<[VertexId; 2]> {
    let chain = plan
        .chains()
        .iter()
        .map(crate::plan::Planned::chain)
        .find(|c| c.links().iter().any(|l| l.covers(e)))?;
    if chain.is_closed() {
        return None;
    }
    let end_of = |l: &crate::chain::Link, last: bool| {
        let [a, b] = l.pieces().ends(body)?;
        Some(if l.is_forward() == last { b } else { a })
    };
    Some([
        end_of(chain.links().first()?, false)?,
        end_of(chain.links().last()?, true)?,
    ])
}

/// What a crest's cap is measured against ([`crest_at`]).
#[derive(Clone, Copy)]
struct CrestOn<'a> {
    body: &'a Brep,
    run: &'a Run,
    tol: f64,
    res: Resolution,
    stop: &'a Stop,
    /// The ball's own section at the crest of an oblique rim's rail, whose trace and whose
    /// stations stand off it along the rim ([`rim_crest`]).
    rim: Option<RimCrest>,
}

/// A crest end's cap measured from rail `k` evaluated by `point` over `over` on support `sk`
/// ([`Ctx::round_crest`]): `T`, `Q`, `D`, the section's plane, and the refusals made
/// in [`ready`], where the rail is found to crest, before the other rail runs on.
#[allow(clippy::too_many_arguments)]
fn crest_at(
    on: CrestOn<'_>,
    point: &dyn Fn(f64) -> Point3,
    over: Extent1d,
    sk: FaceId,
    end: usize,
    vertex: VertexId,
    f: FaceId,
    k: usize,
    (fills, facing): (bool, bool),
    budget: &mut Budget,
) -> Result<CrestAt, GeomError> {
    budget.charge(1)?;
    let CrestOn {
        body,
        run,
        tol,
        res,
        stop,
        rim,
    } = on;
    let e = run.at_vertex(body, vertex);
    let refused = GeomError::RunOut {
        edge: e,
        face: f,
        end: Some(vertex),
    };
    let hit_err = |cause: SurfaceError| match cause {
        SurfaceError::Exhausted(x) => GeomError::Exhausted(x),
        SurfaceError::Stopped => GeomError::Stopped,
        _ => refused,
    };
    // the pin's cap takes any section (its `fillet_surface` crossed by `E ∩ P`): an arc's or
    // a chord's here, each crossed in closed form near `Q` below (row PF4802)
    if !matches!(run.blend().section(), Section::Circle | Section::Chord) {
        return Err(refused);
    }
    // the rib reach at the crest's station: the run's bound there, not over the whole run
    // (row PF1599: a loose span far along the run does not blur the cap at its end)
    let at_end = if end == 0 { over.min() } else { over.max() };
    let reach = crate::insert::vertex_reach(tol, run.reaching(tol, run.bound_at(at_end)));
    let ek = body
        .vertex(vertex)
        .ok_or(refused)?
        .edges()
        .find(|x| x.fins().any(|g| g.face == sk) && x.fins().any(|g| g.face == f))
        .ok_or(refused)?;
    // the side edge's pieces across seams' vertices and the vertex the last ends at: the pin
    // takes `Q` over all of them where the End faces another (#32020's `side_edge_pieces`,
    // row PF4831); a chamfer's crest whose side edge runs on across a seam's vertex to no
    // facing end refuses here, as every chord section did before (row PF4802)
    let (pieces, far_vertex) = match crate::runout::side_pieces(body, ek.id(), vertex) {
        Some(walk) if facing || walk.0.len() == 1 => walk,
        Some(_) if run.blend().section() == Section::Chord => return Err(refused),
        _ => {
            let [a, b] = ek.ends();
            (vec![ek.id()], if a == vertex { b } else { a })
        }
    };
    // the section at the rail's end, from it to the other rail's foot there
    let o = over;
    let t = if end == 0 { o.min() } else { o.max() };
    let RimCrest { c, r, tp, far } = if let Some(rim) = rim {
        rim
    } else {
        let [s0, s1] = run.blend().supports();
        let st = run
            .blend()
            .station_from(t, [s0.rail().point(t), s1.rail().point(t)])
            .map_err(|cause| GeomError::Station { edge: e, cause })?;
        RimCrest {
            c: st.centre(),
            r: st.radius(),
            tp: point(t),
            far: *st.feet().get(1 - k).ok_or(refused)?,
        }
    };
    // in space alone: only the section from D, below, is the round's rib
    let (arc, arc_over) = arc_between(run.blend(), e, [tp, far], c, r)?;
    // the plane's normal, toward the round's inside along the rail, then its empty side
    let n = *(tp - c).cross(far - c).normalized().ok_or(refused)?;
    let inside = point(if end == 0 {
        o.min() + 0.01 * o.length()
    } else {
        o.max() - 0.01 * o.length()
    });
    let inward = if n.dot(inside - tp) >= 0.0 { n } else { -n };
    let air = if fills { -inward } else { inward };
    let plane = Surface::Plane(Plane::new(Frame::new(tp, air, far - tp).ok_or(refused)?));
    // Q, e_k's crossing of the plane nearest T
    let span = 4.0 * ((far - tp).length() + r);
    let square = Extent2d::from_bounds(-span, -span, span, span).ok_or(refused)?;
    let nearest = |hits: Vec<CurveSurfaceHit>, to: Point3| {
        hits.into_iter()
            .filter_map(|h| match h {
                CurveSurfaceHit::Point { point, .. } => Some(point),
                CurveSurfaceHit::Overlap { .. } => None,
            })
            .min_by(|a, b| (*a - to).length().total_cmp(&(*b - to).length()))
    };
    let mut hits = Vec::new();
    for x in &pieces {
        let Some(scx_brep::EdgeShape::Curve { curve, interval }) =
            body.edge(*x).map(scx_brep::Edge::shape)
        else {
            return Err(refused);
        };
        hits.extend(
            scx_surface::intersect_curve(curve, interval, &plane, &square, res, budget, stop)
                .map_err(hit_err)?,
        );
    }
    let q = nearest(hits, tp).ok_or(refused)?;
    let width = (q - tp).length();
    // a radius less by `x` brings `T` nearer `Q` by `x tan(w / 2)`, `w` the angle between the
    // section's two feet seen from its centre: `x` itself only where the supports are square
    let (a, b) = ((tp - c) / r, (far - c) / r);
    let per = match run.blend().section() {
        Section::Circle => a.cross(b).length() / (1.0 + a.dot(b)),
        _ => 1.0,
    };
    let fits = r - width / per;
    let grazes = GeomError::Grazes {
        edge: e,
        face: f,
        gap: width,
        fits,
    };
    // a cap with no width refuses before `D` is sought
    if !(width > reach) {
        return Err(grazes);
    }
    // D, the section's crossing of the end face's surface nearest Q
    let face = body.face(f).ok_or(refused)?;
    let fb = face.uv_box().ok_or(refused)?;
    // a crossing within the reach of `Q` refuses the cap, so the section's stretch there is
    // searched first; where `Q` is farther than that from the section there is none
    let near = match arc {
        Curve::Line(_) => chord_within([tp, far], q, reach),
        _ => circle_within(c, r, [tp - c, n.cross(tp - c)], q, reach),
    };
    if let Some(near) = near
        .and_then(|w| w.intersect(arc_over))
        .filter(|w| w.length() > 0.0)
    {
        match scx_surface::intersect_curve(&arc, &near, face.surface(), &fb, res, budget, stop) {
            Ok(hits) => {
                if nearest(hits, q).is_some_and(|d| !((d - q).length() > reach)) {
                    return Err(grazes);
                }
            }
            Err(cause @ (SurfaceError::Exhausted(_) | SurfaceError::Stopped)) => {
                return Err(hit_err(cause));
            }
            // not decided there: the whole section decides
            Err(_) => {}
        }
    }
    let hits =
        scx_surface::intersect_curve(&arc, &arc_over, face.surface(), &fb, res, budget, stop)
            .map_err(hit_err)?;
    let d = nearest(hits, q).ok_or(refused)?;
    if !((d - q).length() > reach) {
        return Err(grazes);
    }
    Ok(CrestAt {
        support: sk,
        edge: ek.id(),
        pieces,
        far: far_vertex,
        c,
        r,
        fits,
        tp,
        q,
        d,
        plane,
        square,
        reach,
    })
}

/// The angles, from axis `x` towards `y` (both of length `r`), at which the circle about `c`
/// is within `reach` of `q`, a point of its plane: `None` where it is nowhere, or everywhere.
fn circle_within(c: Point3, r: f64, [x, y]: [Vec3; 2], q: Point3, reach: f64) -> Option<Extent1d> {
    let v = q - c;
    let rho = v.length();
    // |circle(a) - q|^2 = (rho - r)^2 + 4 r rho sin^2(half the angle between them)
    let sin2 = (reach * reach - (rho - r) * (rho - r)) / (4.0 * r * rho);
    if !(sin2 > 0.0 && sin2 < 1.0) {
        return None;
    }
    let half = 2.0 * fmath::atan2(sin2.sqrt(), (1.0 - sin2).sqrt());
    let at = fmath::atan2(v.dot(y), v.dot(x));
    Extent1d::new(at - half, at + half)
}

/// The parameters, `0` at `a` to `1` at `b`, at which the chord from `a` to `b` is within
/// `reach` of `q` ([`circle_within`]'s for a chamfer's section, row PF4802): `None` where it
/// is nowhere.
fn chord_within([a, b]: [Point3; 2], q: Point3, reach: f64) -> Option<Extent1d> {
    let d = b - a;
    let dd = d.dot(d);
    if !(dd > 0.0) {
        return None;
    }
    // |a + s d - q|^2 = reach^2: s = s0 -+ sqrt(h / dd), s0 the foot of q
    let s0 = (q - a).dot(d) / dd;
    let off = a + d * s0 - q;
    let h = reach * reach - off.dot(off);
    if !(h > 0.0) {
        return None;
    }
    let half = (h / dd).sqrt();
    Extent1d::new(s0 - half, s0 + half)
}

/// The section of `blend` along edge `e` from `f0` to `f1` around centre `c`, radius `r`, in
/// space alone ([`Ctx::rib_between`]'s and a crest's curve).
fn arc_between(
    blend: &Blend,
    e: EdgeId,
    [f0, f1]: [Point3; 2],
    c: Point3,
    r: f64,
) -> Result<(Curve, Extent1d), GeomError> {
    let (curve, over) = match blend.section() {
        Section::Circle => {
            let (a, b) = (f0 - c, f1 - c);
            let angle = fmath::atan2(a.cross(b).length(), a.dot(b));
            let frame = Frame::new(c, a.cross(b), a).ok_or(GeomError::Orient { edge: e })?;
            let circle = Circle::new(frame, Length::from_mm(r), Sense::Forward)
                .map_err(|_| GeomError::Orient { edge: e })?;
            (Curve::Circle(circle), Extent1d::new(0.0, angle))
        }
        _ => (
            Curve::Line(Line::through(f0, f1).map_err(|_| GeomError::Orient { edge: e })?),
            Extent1d::new(0.0, 1.0),
        ),
    };
    let over = over.ok_or(GeomError::Empty { edge: e })?;
    Ok((curve, over))
}

/// A crest end's cap as measured in [`ready`] ([`crest_at`]): the
/// run-out rail's support and its edge on the end face, the section's centre and radius,
/// `T`, `Q` and `D`, and the section's plane with the square its side is traced over.
#[derive(Clone)]
struct CrestAt {
    support: FaceId,
    edge: EdgeId,
    /// `edge` and the pieces continuing it across seams' vertices that `Q` was sought on
    /// (row PF4831), and the vertex the last ends at.
    pieces: Vec<EdgeId>,
    far: VertexId,
    c: Point3,
    r: f64,
    /// The radius whose rail reaches the side edge ([`GeomError::Grazes`]).
    fits: f64,
    tp: Point3,
    q: Point3,
    d: Point3,
    plane: Surface,
    square: Extent2d,
    reach: f64,
}

/// The box an end face's cut is traced over past the face (row `PT10c`, [`Ctx::end_box`]).
struct EndBox {
    /// The face's surface continued over `grown`; `None` for a surface unbounded there.
    surface: Option<Surface>,
    /// The box the cut is traced over: the face's, grown over both rail ends' feet, padded.
    over: Extent2d,
    /// The box the face's surface was continued over (an analytic one is its own
    /// continuation), which the face takes on with its rib.
    grown: Option<Grown>,
    /// A rail end lies off the face's bounded surface's domain.
    off: bool,
}

/// Where a net round's marched end rib may run on its end face (row `BL62`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum OnFace {
    /// In the face's uv box (row `BL7s`).
    Within,
    /// Anywhere on the face's surface between the rail ends: the one cut of a two-end-face
    /// end, whose face the pin's Nx1 end extends to cover the round
    /// (`fillet_corner/topology/nx1_end.rs`).
    Extended,
}

/// The sine of the angle between the round's and the end surface's normals at a rail end up to
/// which [`Ctx::at_tangent_end`] reads a touch (row PF4272): surfaces tangent by construction
/// agree there to about `1e-10` over the fillet corpus, a deliberate near miss is `1e-4` off.
const TOUCH: f64 = 1e-5;

/// A rib's bounded domains on the round and its end surface, and its rail ends with their
/// feet on each ([`Ctx::rib_feet`]).
type RibFeet = ([Option<Extent2d>; 2], [(Point3, [Point2; 2]); 2]);

/// `end` with its cut traced over `over` too ([`Ctx::uncovered_box`]), on the net `on` where the
/// face's was run on for it, which the face takes with its rib ([`EndBox::grown`]). `on` holds
/// the box a rail end already took the face to.
fn widened(over: Extent2d, on: Option<Continued>, end: Option<EndBox>) -> EndBox {
    let off = end.as_ref().is_some_and(|e| e.off);
    let wide = end.as_ref().map_or(over, |e| e.over.union(over));
    if let Some(on) = on {
        return EndBox {
            surface: Some(on.surface),
            over: wide,
            grown: Some(Grown {
                over: on.to,
                on_own: false,
                run_on: true,
                straight: false,
            }),
            off,
        };
    }
    match end {
        Some(e) => EndBox { over: wide, ..e },
        None => EndBox {
            surface: None,
            over,
            grown: None,
            off,
        },
    }
}

/// The box `b` taken to the points `feet` on `s`, each periodic parameter taken to its turn
/// nearest the box's middle (row PF3215).
fn to_feet(b: Extent2d, feet: [Point2; 2], s: &Surface) -> Extent2d {
    let d = s.domain();
    let (pu, pv) = (d.u.period().unwrap_or(0.0), d.v.period().unwrap_or(0.0));
    let mid = b.mid();
    let near = |x: f64, per: f64, m: f64| {
        if per > 0.0 {
            x + per * ((m - x) / per).round()
        } else {
            x
        }
    };
    feet.into_iter()
        .filter_map(|q| {
            Extent2d::from_point(Point2::new(near(q.x, pu, mid.x), near(q.y, pv, mid.y)))
        })
        .fold(b, Extent2d::union)
}

/// Whether the marched pcurve `on` lies in the face's uv box `b`, read at its knots and at
/// the eighths of each span between (its points, not its poles: a cubic's poles stand off
/// it, and at a rib end on the box's edge they stand past it, PF6100), a periodic parameter
/// taken to the box's period (row `BL7s`), or off it by no more than `reach` in space: the
/// point on `s` within `reach` of the point of the box's
/// nearest uv to it (row PF2559). The caller's `reach` is the plan's tolerance plus the
/// run's recorded bound, both carried from the trace, no factor: a rail end on the face's
/// edge lies off it by that much at most, so its foot may sit just past the box, and the
/// rib starts there (the cone wall's single ruling round r 1.1, 1.2 and 1.3: the rail on
/// the cone ends 2.7e-8..9.4e-8 in v short of the torus face's box, its first vertex
/// 5.2e-7..1.8e-6 mm off the box against a reach of 9.8e-6..1.0e-5). A rib that follows
/// the surface on past the face (row `BL7q`) leaves the box by far more. A point off a
/// bounded surface's domain is never taken as near.
fn in_face_box(on: &Curve2, b: &Extent2d, s: &Surface, reach: f64) -> bool {
    let Curve2::Nurbs(c) = on else {
        return false;
    };
    let d = s.domain();
    let (pu, pv) = (d.u.period().unwrap_or(0.0), d.v.period().unwrap_or(0.0));
    let slack = 1e-9 * (b.x_max() - b.x_min()).max(b.y_max() - b.y_min()).max(1.0);
    // a periodic parameter taken to its turn nearest the box's middle, then onto the box
    let near = |x: f64, per: f64, mid: f64| {
        if per > 0.0 {
            x + per * ((mid - x) / per).round()
        } else {
            x
        }
    };
    let mid = b.mid();
    let mut knots: Vec<f64> = c.knots().to_vec();
    knots.dedup();
    let reads = knots
        .windows(2)
        .filter_map(|w| match w {
            [a, z] => Some((*a, *z)),
            _ => None,
        })
        .flat_map(|(a, z)| (0..8).map(move |i| a + (z - a) * f64::from(i) / 8.0))
        .chain(knots.last().copied());
    reads.map(|t| on.point(t)).all(|q| {
        if b.contains_periodic_point(q, pu, pv, slack).0 {
            return true;
        }
        let q = Point2::new(near(q.x, pu, mid.x), near(q.y, pv, mid.y));
        // off a bounded surface's own domain the point is not the surface's: never near
        let on = |x: f64, p: &ParamDomain| match p {
            ParamDomain::Bounded(e) => e.contains_value(x, 0.0),
            _ => true,
        };
        on(q.x, &d.u) && on(q.y, &d.v) && (s.point(q) - s.point(b.clamp_point(q))).length() <= reach
    })
}

/// The wall rail of an extrusion round (row PF1126, [`Blend::extrusion_round`]) as the exact
/// copy of the spine it is: the spine's own NURBS curve, its degree, knots and weights kept,
/// moved by `r` along the plane's normal `n` the way the net's wall row `row` lies. With it
/// the certified distance between the two over the rail's run `over`: the copy and the row
/// trimmed to where both are defined, the copy's knots raised to the row's (each of the
/// net's span ends a knot of multiplicity 3), the two polynomial curves on one knot vector
/// are within their control points' largest distance.
///
/// The copy is the rail only over the spine's own domain: past a corner the round runs on
/// (row PF1008) the rail is no copy of the profile, so a run `over` reaching past the
/// spine's ends keeps the row. The run-on part of the row past the spine's ends (the net
/// built wider than the rail's run) is outside `over` and is compared nowhere.
///
/// `None` where the spine is no NURBS curve, the row is rational or off a moved spine's
/// knots, `over` leaves the spine's domain, or the copy is farther from the row than the
/// round's fit tolerance `tol`: the gap is certified either way, and is added to the rail's
/// bound.
fn wall_copy(
    spine: &Curve,
    row: &NurbsCurve<3>,
    over: Extent1d,
    n: Vec3,
    r: f64,
    tol: f64,
) -> Option<(Curve, f64)> {
    let Curve::Nurbs(c) = spine else {
        return None;
    };
    if row.weights().is_some_and(|w| w.iter().any(|&w| w != 1.0)) {
        return None;
    }
    let dom = c.domain();
    if !(over.min() >= dom.min() && over.max() <= dom.max()) {
        return None;
    }
    let along = row.domain().intersect(dom)?;
    let row_laid = if along == row.domain() {
        row.clone()
    } else {
        row.trimmed(along).ok()?
    };
    let mid = 0.5 * (along.min() + along.max());
    let [x, y, z] = row_laid.point(mid, Approach::Above).ok()?;
    let p = spine.point(mid);
    let side = (Vec3::new(x - p.x, y - p.y, z - p.z)).dot(n);
    if !(side != 0.0 && side.is_finite()) {
        return None;
    }
    let by = n * (side.signum() * r);
    let moved: Vec<[f64; 3]> = c
        .points()
        .iter()
        .map(|&[x, y, z]| [x + by.x, y + by.y, z + by.z])
        .collect();
    let weights = c.weights().map(<[f64]>::to_vec);
    let copy = NurbsCurve::new(c.knot_vector().clone(), moved, weights).ok()?;
    // the row's knots on the copy: trimmed to the run, each inner span end raised to its
    // multiplicity there
    let mut laid = copy.trimmed(along).ok()?;
    let mut ends: Vec<f64> = row_laid.knots().to_vec();
    ends.dedup();
    for &k in ends.iter().filter(|&&k| k > along.min() && k < along.max()) {
        let want = row_laid.knot_vector().multiplicity(k);
        let have = laid.knot_vector().multiplicity(k);
        if want > have {
            laid = laid.insert_knot(k, want - have).ok()?;
        }
    }
    if laid.knots() != row_laid.knots()
        || laid.weights().is_some_and(|w| w.iter().any(|&w| w != 1.0))
    {
        return None;
    }
    let gap = laid
        .points()
        .iter()
        .zip(row_laid.points())
        .map(|(a, b)| fmath::hypot(fmath::hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2]))
        .fold(0.0_f64, f64::max);
    (gap <= tol).then(|| (Curve::Nurbs(Arc::new(copy)), gap))
}

/// The plane rail of a walled net (row PF4609, [`BlendNet::walled_foot`]) as the fit gave it:
/// the plane foot `foot`, one compact quintic, its knots as the fit holds them. With it the
/// certified distance between it and the net's plane row `row` over the rail's run `over`,
/// as [`wall_copy`] reads its copy: the foot trimmed to where both are defined, its knots
/// raised to the row's (each of the net's span ends a knot `degree` times), the two
/// polynomial curves on one knot vector within their control points' largest distance.
///
/// `None` where the row is rational or off the foot's knots (a net turned or cut), `over`
/// leaves the foot's domain, or the foot is farther from the row than the round's fit
/// tolerance `tol`: the gap is certified either way, and is added to the rail's bound.
fn foot_copy(
    foot: &Arc<NurbsCurve<3>>,
    row: &NurbsCurve<3>,
    over: Extent1d,
    tol: f64,
) -> Option<(Curve, f64)> {
    if row.weights().is_some_and(|w| w.iter().any(|&w| w != 1.0)) || foot.weights().is_some() {
        return None;
    }
    let dom = foot.domain();
    if !(over.min() >= dom.min() && over.max() <= dom.max()) {
        return None;
    }
    let along = row.domain().intersect(dom)?;
    let row_laid = if along == row.domain() {
        row.clone()
    } else {
        row.trimmed(along).ok()?
    };
    let mut laid = if along == dom {
        (**foot).clone()
    } else {
        foot.trimmed(along).ok()?
    };
    let mut ends: Vec<f64> = row_laid.knots().to_vec();
    ends.dedup();
    for &k in ends.iter().filter(|&&k| k > along.min() && k < along.max()) {
        let want = row_laid.knot_vector().multiplicity(k);
        let have = laid.knot_vector().multiplicity(k);
        if want > have {
            laid = laid.insert_knot(k, want - have).ok()?;
        }
    }
    if laid.knots() != row_laid.knots() {
        return None;
    }
    let gap = laid
        .points()
        .iter()
        .zip(row_laid.points())
        .map(|(a, b)| fmath::hypot(fmath::hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2]))
        .fold(0.0_f64, f64::max);
    (gap <= tol).then(|| (Curve::Nurbs(foot.clone()), gap))
}

/// The nearest to `p` of `runs` (each a curve over its domain, with a key), by its distance to
/// the run itself, not to the curve run on past it ([`Curve::foot_within`], row `PF1507`): a
/// run whose curve passes near `p` only beyond its ends is as far as its nearer end. One
/// budget unit per run, and `stop` polled before each: an analytic curve's inversion looks at
/// neither. A run whose inversion is refused for a cause other than the budget
/// or the stop is left out, and the answer says so (`skipped`), for the caller to record.
///
/// # Errors
///
/// [`Halt`](crate::flat::Halt) where the budget runs out or the call is stopped.
pub(crate) fn nearest_run<'c, T>(
    runs: impl IntoIterator<Item = (&'c Curve, Option<Extent1d>, T)>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NearestRun<T>, crate::flat::Halt> {
    use crate::flat::Halt;
    let mut out = NearestRun {
        nearest: None,
        skipped: false,
    };
    for (curve, domain, key) in runs {
        stop.check().map_err(|_| Halt::Stopped)?;
        budget.charge(1).map_err(Halt::Exhausted)?;
        let d = match curve.invert_within(p, domain.as_ref(), budget, stop) {
            Ok(inv) => match domain {
                Some(d) => curve.foot_within(&d, p, inv).distance,
                None => inv.foot().distance,
            },
            Err(CurveError::Exhausted(x)) => return Err(Halt::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(Halt::Stopped),
            Err(_) => {
                out.skipped = true;
                continue;
            }
        };
        if out.nearest.as_ref().is_none_or(|(m, _)| d < *m) {
            out.nearest = Some((d, key));
        }
    }
    Ok(out)
}

/// What [`nearest_run`] found.
#[derive(Debug)]
pub(crate) struct NearestRun<T> {
    /// The nearest run's distance and key; `None` where no run was read.
    pub(crate) nearest: Option<(f64, T)>,
    /// Whether a run's inversion was refused and the run left out.
    pub(crate) skipped: bool,
}

impl scx_brep::Located for GeomError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NeedsFitter { face } => face.loci(),
            Self::RibNeedsGeneral { edge, face }
            | Self::CapShort { edge, face }
            | Self::EndPlane { edge, face }
            | Self::AtSeam { edge, face }
            | Self::PastEnd { edge, face }
            | Self::RunOut { edge, face, .. }
            | Self::EndUnread { edge, face, .. }
            | Self::Grazes { edge, face, .. }
            | Self::MidRun { edge, face }
            | Self::RailPastEndFace { edge, face }
            | Self::PastSideEdge { edge, face, .. }
            | Self::OverflowsSideEdge { edge, face, .. }
            | Self::PassesOverEndFace { edge, face, .. }
            | Self::HandOff { edge, face }
            | Self::RailOff { edge, face, .. } => [edge.loci(), face.loci()].concat(),
            Self::PastFace { edge, face, other } => {
                [edge.loci(), face.loci(), other.loci()].concat()
            }
            Self::Crossing { edge, other } => [edge.loci(), other.loci()].concat(),
            Self::HoldUndecided { face, edge } => [face.loci(), edge.loci()].concat(),
            Self::RibTrace { edge, face, cause } => {
                [edge.loci(), face.loci(), cause.at().loci()].concat()
            }
            Self::OpenOffSection { edge, vertex }
            | Self::PoleEnd { edge, vertex }
            | Self::HandedShort { edge, vertex } => [edge.loci(), vertex.loci()].concat(),
            Self::RollOn { cause } => cause.loci(),
            Self::RollingBallLaw { edge }
            | Self::Empty { edge }
            | Self::Net { edge, .. }
            | Self::Surface { edge, .. }
            | Self::Orient { edge }
            | Self::Station { edge, .. }
            | Self::TurnsBack { edge }
            | Self::Valley { edge, .. }
            | Self::ValleyInCap { edge, .. }
            | Self::DebtLost { edge }
            | Self::JointAtOneFoot { edge, .. }
            | Self::JointPastRail { edge, .. }
            | Self::EndsCross { edge, .. }
            | Self::Pcurve { edge, .. } => edge.loci(),
            Self::NoChain { .. }
            | Self::NoTrace { .. }
            | Self::Tolerance
            | Self::Exhausted(..)
            | Self::Stopped
            | Self::Foot(..) => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{
        FaceRail, Grown, Leg, Lift, Off, Projected, ends_meet, grown_box, held_to_net, in_face_box,
        kept_side, leaves_at, lift_over, nearest_run, on_own_turn, padded, padded_in_period,
        pcurve_of, pcurves_meet, projected, slopes_corner, to_feet, within_reach,
    };
    use scx_curve::{Circle, Curve, Curve2, Line, Line2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::interval::round_up;
    use scx_num::units::{Length, Resolution};
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{Approach, KnotVector, NurbsCurve};
    use scx_surface::{Cylinder, Surface};

    const TOL: f64 = 1e-5;
    const REACH: f64 = 1e-4;

    /// Row `PF11635`: a foot on an arc over its circle's seam is on the arc, one past either end is
    /// not, in both senses, and a closed edge has no point off it. Turns out, where the moved
    /// parameter is rounded, no point past an end is ever said to be on the arc, also where it
    /// rounds to the end or inside it, and one said to be on it is there.
    #[test]
    fn a_foot_on_an_arc_over_its_seam_is_on_the_arc() {
        use core::f64::consts::TAU;
        let reach = 1e-5;
        for sense in [Sense::Forward, Sense::Reversed] {
            let circle = Circle::new(Frame::WORLD, Length::from_mm(5.0), sense).unwrap();
            let circle = Curve::Circle(circle);
            // the point `off` radians on from the curve's point at `end`
            let from = |end: f64, off: f64| {
                let home = circle
                    .invert(circle.point(end), None)
                    .unwrap()
                    .into_foot()
                    .at;
                circle.point(home + off)
            };
            let on = |over: &Extent1d, q: Point3| {
                let foot = circle.invert(q, None).unwrap().into_foot();
                assert!(foot.distance < 1e-12);
                let mut budget = Budget::unlimited();
                let (at, held) = on_own_turn(&circle, over, q, &foot, reach, &mut budget).unwrap();
                assert!(!held || (circle.point(at) - q).length() <= reach);
                held
            };
            for turn in [-1.0, 0.0, 1.0] {
                let over = Extent1d::new(TAU * turn - 0.5, TAU * turn + 1.0).unwrap();
                for inside in [0.0, 0.0001, 0.5, 1.4] {
                    assert!(
                        on(&over, from(over.min(), inside + 1e-9)),
                        "{turn} {inside}"
                    );
                }
                for past in [0.0001, 0.01, 1.5] {
                    assert!(!on(&over, from(over.min(), -past)), "{turn} {past}");
                    assert!(!on(&over, from(over.max(), past)), "{turn} {past}");
                }
            }
            for closed in [Extent1d::new(0.0, TAU), Extent1d::new(1.0, 1.0 + TAU)] {
                for angle in [0.1, 2.0, 3.5, 6.0] {
                    assert!(on(&closed.unwrap(), circle.point(angle)));
                }
            }
            // 1, 2^40 and 2^44
            for far in [1.0, 1_099_511_627_776.0, 17_592_186_044_416.0] {
                for over in [
                    Extent1d::new(far - 1.0, far).unwrap(),
                    Extent1d::new(-far, 1.0 - far).unwrap(),
                ] {
                    for past in [0.0001, 0.0005, 0.01, 0.5] {
                        assert!(!on(&over, from(over.max(), past)), "{far} {past}");
                        assert!(!on(&over, from(over.min(), -past)), "{far} {past}");
                    }
                    if far == 1.0 {
                        assert!(on(&over, from(over.max(), -0.01)));
                        assert!(on(&over, from(over.min(), 0.01)));
                    }
                }
            }
        }
    }

    /// Row `PF7972`: the column (10 x 10, to z 30) on the front of a 20 mm cube whose top front
    /// edge is rounded 9. A round of the column's upright edge runs on down its side, past the
    /// side's foot, to the cube's round, at every size to 10. Its rail does not end along the
    /// cube's top, which is all the judgement of the size reads: on planes a failure within the
    /// fit margin of 10 was reported as a size over 9.99, on exact NURBS faces one at any size
    /// as a size over 0.99. It keeps its own cause.
    #[test]
    fn a_failure_of_a_round_that_runs_on_past_its_end_face_is_not_a_size() {
        use crate::{BlendAsk, GeomError, Size};
        use scx_brep::op::PlainCx;
        use scx_brep::{Brep, Document, EdgeId, EdgeShape};
        let doc = Document::default();
        let mm = Length::from_mm;
        let block = |z: f64, size: [f64; 3]| {
            let at = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            let made = scx_make::block(&at, size.map(mm), &mut PlainCx::new().cx(&doc));
            made.unwrap().body
        };
        let edge_at = |b: &Brep, p: Point3| -> EdgeId {
            let middle = |e: &scx_brep::Edge<'_>| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                (curve.point(interval.mid()) - p).length() < 1e-6
            };
            b.edges().find(middle).unwrap().id()
        };
        let ask = |e: EdgeId, r: f64| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: scx_surface::blend::Section::Circle,
        };
        let cube = block(0.0, [20.0; 3]);
        let front = ask(edge_at(&cube, Point3::new(10.0, 0.0, 20.0)), 9.0);
        let cube = crate::blend(&cube, &[front], &mut PlainCx::new().cx(&doc)).unwrap();
        let body = scx_boolean::boolean(
            &cube.done.body,
            &block(10.0, [10.0, 10.0, 20.0]),
            scx_boolean::BooleanOp::Union,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let nets = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        for (b, sizes) in [(&body, [2.0, 9.0, 9.9999]), (&nets, [2.0, 5.0, 9.0])] {
            let edge = edge_at(b, Point3::new(10.0, 10.0, 25.0));
            let face = b.edge(edge).unwrap().fins().next().unwrap().face;
            let tol = b.resolution().approx();
            for r in sizes {
                let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
                let plan = crate::plan::plan(b, &[ask(edge, r)], tol, budget, &stop).unwrap();
                let failed = GeomError::RibNeedsGeneral { edge, face };
                let told = super::passes_over(b, &plan, 0, failed, budget, &stop);
                assert_eq!(told, failed, "round {r}");
            }
        }
    }

    /// Row `PF8754` (RD18): whether the end face runs on past a blend as wide as its face is read by the
    /// faces' normals at the side edge's far vertex. A column on a square step whose wall has none at its top
    /// edge (a net with one more span past it, of no extent, where the normal is read): no far end is found,
    /// and each of the three readers records the refused read. On the step as it is none owes anything.
    #[test]
    fn a_refused_normal_past_a_blend_as_wide_as_its_face_is_recorded() {
        use crate::{BlendAsk, Size};
        use scx_brep::op::{PlainCx, record_owed};
        use scx_brep::{Brep, Document};
        use scx_num::cert::Owed;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let doc = Document::default();
        let mm = Length::from_mm;
        let block = |x: [f64; 3], size: [f64; 3]| {
            let at = Frame::new(Point3::new(x[0], x[1], x[2]), Vec3::Z, Vec3::X).unwrap();
            let made = scx_make::block(&at, size.map(mm), &mut PlainCx::new().cx(&doc));
            made.unwrap().body
        };
        let join = |a: &Brep, b: &Brep| {
            let union = scx_boolean::BooleanOp::Union;
            let made = scx_boolean::boolean(a, b, union, &mut PlainCx::new().cx(&doc));
            made.unwrap().body
        };
        // the column 15 by 10: the blend is as wide as one of its faces, not both (row `PF9125`)
        let low = block([-5.0, 0.0, 0.0], [25.0, 20.0, 11.0]);
        let step = join(&low, &block([-5.0, 9.0, 10.0], [25.0, 11.0, 10.0]));
        let step = join(&step, &block([-5.0, 0.0, 10.0], [15.0, 10.0, 20.0]));
        // the wall below the top's front edge, beside the column
        let dead = |b: &Brep| -> Brep {
            let at = |p: Point3| (p.y - 9.0).abs() < 1e-9 && p.x > 9.0 && p.z > 10.0 && p.z < 21.0;
            let wall = b.faces().find(|f| f.uses().all(|u| at(u.start().point())));
            let wall = wall.unwrap();
            let p = Point3::new(15.0, 9.0, 15.0);
            let side = |s: &Surface| {
                let foot = s.invert(p, None, None, &mut Budget::unlimited(), &Stop::new());
                let n = s.normal(foot.unwrap().foot().at, [Approach::Above; 2]);
                n.unwrap().as_vec().y
            };
            let net = |from: f64, to: f64| {
                let points = [from, to]
                    .into_iter()
                    .flat_map(|x| [11.0, 20.0, 20.0].map(|z| [x, 9.0, z]));
                let net = Net::new(2, 3, points.collect()).unwrap();
                let knots = |k: &[f64]| KnotVector::new(1, k.to_vec()).unwrap();
                let u = knots(&[0.0, 0.0, 1.0, 1.0]);
                let v = knots(&[0.0, 0.0, 1.0, 2.0, 2.0]);
                let s = NurbsSurface::new(u, v, net, None).unwrap();
                Surface::Nurbs(std::sync::Arc::new(s))
            };
            let (one, other) = (net(10.0, 20.0), net(20.0, 10.0));
            let same = side(&one) * side(wall.surface()) > 0.0;
            let mut d = b.edit();
            d.face_mut(wall.id()).unwrap().surface = if same { one } else { other };
            let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
            d.write_pcurves_fitting(wall.id(), &doc, scx_num::cert::Proofs::Prove, budget, &stop)
                .unwrap();
            d.finish(&doc).unwrap().0
        };
        let nets = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
        let retry = Some(Owed::PinRetry);
        for (case, b, want) in [
            ("a normal", nets(&step), None),
            ("none", dead(&nets(&step)), retry),
        ] {
            let edge = |b: &Brep| {
                let at = |p: Point3| (p.x - 10.0).abs() < 1e-9 && (p.y - 10.0).abs() < 1e-9;
                let e = b.edges().find(|e| {
                    let [p, q] = [e.start().point(), e.end().point()];
                    at(p) && at(q) && p.z.min(q.z) > 19.0
                });
                e.unwrap().id()
            };
            let ask = |b: &Brep| BlendAsk {
                edges: vec![edge(b)],
                size: Size::Radius(mm(10.0 - 4e-6)),
                section: scx_surface::blend::Section::Circle,
            };
            // the nets the asks are read on, on the operation
            let mut plain = PlainCx::new();
            let mut cx = plain.cx(&doc);
            let mark = cx.scratch.owed_mark();
            let budget = &mut Budget::unlimited();
            let put = crate::flat_corner::nets(&b, &[ask(&b)], budget, &mut cx);
            assert!(put.unwrap().planes.is_empty(), "{case}: no far end");
            let mut noted = b.clone();
            let _ = record_owed(&mut noted, cx.scratch, mark);
            let owes = (noted.noted().iter().copied())
                .chain(noted.edges().filter_map(|e| Some(e.accuracy()?.basis)))
                .find_map(|b| b.owed());
            assert_eq!(owes, want, "{case}: on the operation");
            // the trace, on its run
            let tol = b.resolution().approx();
            let stop = Stop::new();
            let asks = [ask(&b)];
            let plan = crate::plan::plan(&b, &asks, tol, budget, &stop).unwrap();
            let chain = &plan.chains()[0];
            let run = &chain.trace().unwrap().runs()[0];
            assert_eq!(run.retried(), want, "{case}: on the run");
            // the run's face, on its ends
            let leaves = chain.leaves().first().map_or(&[][..], Vec::as_slice);
            let res = b.resolution();
            let seams = chain.seam_ends(0);
            let made = super::ready(
                &b,
                &plan,
                run,
                leaves,
                seams,
                &[],
                tol.mm(),
                res,
                budget,
                &stop,
            );
            let owed = made.unwrap().owed.into_iter().flatten().flatten().next();
            assert_eq!(owed, want, "{case}: on the ends");
        }
    }

    /// Row `PF6613`: an edge that is the upper half of a net quarter circle of radius 50 lies
    /// within 35.36 of its axis, whatever the curve does below the edge; the whole quarter does
    /// not.
    #[test]
    fn an_edge_is_past_a_plane_by_its_own_stretch_of_its_curve() {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[50.0, 0.0, 0.0], [50.0, 0.0, 50.0], [0.0, 0.0, 50.0]];
        let half = core::f64::consts::FRAC_1_SQRT_2;
        let arc = NurbsCurve::new(knots, points, Some(vec![1.0, half, 1.0])).unwrap();
        let arc = Curve::Nurbs(std::sync::Arc::new(arc));
        let within = |lo: f64, x: f64| {
            super::edge_past(&arc, Extent1d::new(lo, 1.0).unwrap(), |p: Point3| p.x < x)
        };
        assert!(within(0.5, 35.36));
        assert!(!within(0.5, 35.35));
        assert!(!within(0.0, 35.36));
    }

    /// Row `PF7096`: a rail that leaves its face by `h 3 s^2 (1 - s)` along one short span stands
    /// `4 h / 9` off it at its peak and `3 h / 8` at the span's middle, more than the pin's gain
    /// below. The read is the peak's.
    #[test]
    fn a_bulge_that_peaks_off_its_spans_middle_is_read_at_its_peak() {
        let (a, b, end, h) = (501.0, 502.0, 1000.0, 1e-5);
        let mut knots = vec![0.0];
        for k in [0.0, a, b, end] {
            knots.extend([k; 3]);
        }
        knots.push(end);
        let mut points = vec![[0.0, 0.0, 0.0]];
        for [from, to] in [[0.0, a], [a, b], [b, end]] {
            let third = (to - from) / 3.0;
            let up = if from == a { h } else { 0.0 };
            points.push([from + third, 0.0, 0.0]);
            points.push([to - third, 0.0, up]);
            points.push([to, 0.0, 0.0]);
        }
        let rail = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
        let rail = Curve::Nurbs(std::sync::Arc::new(rail));
        let plane = Surface::Plane(scx_surface::Plane::new(
            Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        ));
        let on = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
        let over = Extent1d::new(0.0, end).unwrap();
        let read = super::sampled_gap(&plane, &Curve2::Line(on), &rail, over, REACH).unwrap();
        let peak = 4.0 * h / 9.0;
        assert!(read <= peak * (1.0 + 1e-6), "{read}");
        assert!(read >= 0.99 * peak, "{read} at a peak of {peak}");
    }

    /// Slopes about the share's size, 0.75 and 1.25 of it, that cancel to half of it: one is
    /// inside the share and one is not, and the circles are read whichever comes first.
    #[test]
    fn a_law_corners_slopes_are_read_the_same_either_way_round() {
        let k = super::LAW_SLOPE_SHARE;
        for (x, y, want) in [
            (0.75 * k, -1.25 * k, None),
            (0.25 * k, -0.5 * k, Some(false)),
            (0.75 * k, 1.25 * k, Some(true)),
            (0.02, -0.02, None),
            (0.02, 0.01, Some(true)),
        ] {
            assert_eq!(slopes_corner(x, y), want, "{x} {y}");
            assert_eq!(slopes_corner(y, x), want, "{y} {x}");
        }
    }

    /// A cylinder of radius 2 standing on the cylinder of radius 40 about z, wound round it at
    /// height `z`, its net over a quarter of its turn and the heights `v`: a wrapped pocket's
    /// wall.
    fn wrapped(z: f64, v: [f64; 2]) -> Surface {
        let at = Frame::new(Point3::new(0.0, 40.0, z), Vec3::Y, Vec3::X).unwrap();
        let base = Cylinder::new(at, Length::from_mm(2.0), Sense::Forward).unwrap();
        let about = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::Y).unwrap();
        let bend = scx_surface::Bend::new(about, Length::from_mm(40.0)).unwrap();
        let wall = scx_surface::InVolume::new(
            Surface::Cylinder(base),
            scx_surface::VolumeMap::Bend(bend),
            Extent2d::from_bounds(0.0, v[0], 1.0, v[1]).unwrap(),
            1e-6,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        Surface::from(scx_surface::Procedural::new(wall.unwrap()).unwrap())
    }

    /// PF5098, PF5044: a rail that runs to its support's side, its end traced past the net by
    /// rounding or by less than the zone, is held to the side with what that moved it by; one
    /// that runs on past the side by more is left as it is, and so is one inside it. At the
    /// origin and 1000 up, and on a net whose side is at 200 and not at 0.2.
    #[test]
    fn a_rail_that_ends_on_its_supports_side_is_held_to_the_net() {
        let zone = 1e-5;
        for (z, v) in [
            (0.0, [0.0, 0.2]),
            (1000.0, [0.0, 0.2]),
            (0.0, [199.0, 200.0]),
        ] {
            let wall = wrapped(z, v);
            let side = v[1];
            let rail = |past: f64| {
                let points = vec![
                    [0.2, side - 0.03],
                    [0.4, side - 0.01],
                    [0.6, side + 0.5 * past],
                    [0.8, side + past],
                ];
                let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
                let knots = KnotVector::new(3, knots).unwrap();
                Curve2::Nurbs(std::sync::Arc::new(
                    NurbsCurve::new(knots, points, None).unwrap(),
                ))
            };
            let whole = Extent1d::new(0.0, 1.0).unwrap();
            let held = |rail: &Curve2, over: Extent1d| {
                held_to_net(
                    rail,
                    &over,
                    &wall,
                    zone,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
            };
            let hold = |past: f64| held(&rail(past), whole);
            for past in [6e-15 * (1.0 + side), 1e-9, 0.5 * zone] {
                let (on_net, moved) = hold(past).unwrap_or_else(|| panic!("{z} {v:?} {past}"));
                let was = rail(past);
                let mut far = 0.0_f64;
                for k in 0..=64 {
                    let t = f64::from(k) / 64.0;
                    let q = on_net.point(t);
                    assert!(q.y <= side, "{z} {v:?} {past}: {q:?}");
                    far = far.max((wall.point(q) - wall.point(was.point(t))).length());
                }
                assert_eq!(on_net.point(1.0), Point2::new(0.8, side));
                // the end moves by the whole overrun, the farthest of any point; the wall's
                // `v` is a length, and the points read a rounding of their size off
                let rounding = 1e-14 * (1.0 + z + side);
                assert!(far <= moved + rounding, "{z} {v:?} {past}: {far} {moved}");
                assert!(moved >= 0.9 * past, "{z} {v:?} {past}: {moved}");
                assert!(moved <= 8.0 * past, "{z} {v:?} {past}: {moved}");
            }
            assert_eq!(hold(100.0 * zone), None, "{z} {v:?}");
            assert_eq!(hold(-1e-9), None, "{z} {v:?}");
            // used past its own domain, where its points are no mean of its control points
            let on = Extent1d::new(0.0, 1.0 + 1e-9).unwrap();
            assert_eq!(held(&rail(1e-9), on), None, "{z} {v:?}");
            // used short of the overrun: the use is clear of the side
            let short = Extent1d::new(0.0, 0.5).unwrap();
            assert_eq!(held(&rail(1e-9), short), None, "{z} {v:?}");
            // a control point past the side between two ends inside it: the rail, a quadratic,
            // tops out half a unit short of the side, and is left as traced
            let d = 1e-7;
            let points = vec![
                [0.2, side - 2.0 * d],
                [0.5, side + d],
                [0.8, side - 2.0 * d],
            ];
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let arch = NurbsCurve::new(knots, points, None).unwrap();
            let arch = Curve2::Nurbs(std::sync::Arc::new(arch));
            assert!(arch.point(0.5).y < side);
            assert_eq!(held(&arch, whole), None, "{z} {v:?}");
            // one that touches the side between its ends, or passes it by a hair, is held:
            // [-d, d + 2 e, -d] from the side tops out e past it
            for e in [0.0, 1e-12 * (1.0 + side), 1e-9] {
                let points = vec![[0.2, side - d], [0.5, side + d + 2.0 * e], [0.8, side - d]];
                let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
                let arch = NurbsCurve::new(knots, points, None).unwrap();
                let arch = Curve2::Nurbs(std::sync::Arc::new(arch));
                let (on_net, moved) = held(&arch, whole).unwrap_or_else(|| panic!("{z} {v:?} {e}"));
                for k in 0..=64 {
                    let t = f64::from(k) / 64.0;
                    let q = on_net.point(t);
                    assert!(q.y <= side, "{z} {v:?} {e}: {q:?}");
                    let by = (wall.point(q) - wall.point(arch.point(t))).length();
                    assert!(
                        by <= moved + 1e-14 * (1.0 + z + side),
                        "{z} {v:?} {e}: {by} {moved}"
                    );
                }
            }
        }
    }

    /// PF5098: a rail with a weight other than 1 is left as traced, whichever way its points were
    /// rounded: rebuilt from them its numerators move even in `u`, where nothing is held (49
    /// times the stored 1/49 is not 1). With every weight 1 the same rail is held. The search
    /// for the sides it reaches is charged, and stops when asked.
    #[test]
    fn a_rational_rail_past_its_supports_side_is_left_as_traced() {
        let rebuilt = |w: f64| 1.0 / w * w;
        assert!(rebuilt(49.0) < 1.0);
        let (side, over) = (0.2, Extent1d::new(0.0, 1.0).unwrap());
        let wall = wrapped(3.0, [0.0, side]);
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let rail = |w: f64| {
            let to = [1.0 / 49.0, side + 1e-9];
            // numerators whose quotients are the ends, stored rounded
            let ends = vec![[0.0, 0.1 * w], to.map(|x| x * w)];
            let c = NurbsCurve::from_homogeneous(knots(), ends, vec![w, w]).unwrap();
            Curve2::Nurbs(std::sync::Arc::new(c))
        };
        let zone = Resolution::default().zone().mm();
        let held = |rail: &Curve2, budget: &mut Budget, stop: &Stop| {
            held_to_net(rail, &over, &wall, zone, budget, stop)
        };
        for w in [3.0, 49.0] {
            let got = held(&rail(w), &mut Budget::unlimited(), &Stop::new());
            assert_eq!(got.unwrap(), None, "{w}");
            let points = vec![[0.0, 0.1], [1.0 / 49.0, side + 1e-9]];
            let new = NurbsCurve::new(knots(), points, Some(vec![w, w])).unwrap();
            let new = Curve2::Nurbs(std::sync::Arc::new(new));
            let got = held(&new, &mut Budget::unlimited(), &Stop::new());
            assert_eq!(got.unwrap(), None, "{w}");
        }
        let mut budget = Budget::unlimited();
        let got = held(&rail(1.0), &mut budget, &Stop::new()).unwrap();
        let (on, _) = got.unwrap();
        assert_eq!(on.point(1.0), Point2::new(1.0 / 49.0, side));
        assert!(budget.used() > 0);
        assert!(matches!(
            held(&rail(1.0), &mut Budget::new(0), &Stop::new()),
            Err(super::GeomError::Exhausted(..))
        ));
        let stop = Stop::new();
        stop.set();
        assert!(matches!(
            held(&rail(1.0), &mut Budget::unlimited(), &stop),
            Err(super::GeomError::Stopped)
        ));
    }

    /// Row PF6407 (t2 1222aQ): a round's section at its high parameter is read from below and
    /// at its low one from above, wherever its rails end beside each other, so whichever of
    /// its ends the chain names first.
    #[test]
    fn a_rounds_end_sections_are_read_from_its_own_side() {
        for overs in [
            [[-3.0, 5.0], [-3.1, 5.2]],
            [[-3.1, 5.2], [-3.0, 5.0]],
            [[5.0, -3.0], [5.2, -3.1]],
        ] {
            for (t, side) in [
                (5.2, Approach::Below),
                (5.0, Approach::Below),
                (-3.0, Approach::Above),
                (-3.1, Approach::Above),
            ] {
                assert_eq!(kept_side(t, overs), side, "{t}");
            }
        }
    }

    /// Row PF5970: a rail's pcurve on the round (the row `v = 1`) and a cut's crossing it at
    /// one degree, the shallow meeting at `case_32`'s groove tip, meet at their one common point
    /// from starts a tenth of a unit off it along either, both parameters to rounding: the
    /// rail's end and the cut's are then one point by construction. Two parallel pcurves
    /// never meet.
    #[test]
    fn a_rail_and_a_cut_crossing_it_at_a_shallow_angle_meet_at_their_common_point() {
        let row = Curve2::Line(Line2::new(Point2::new(0.0, 1.0), Vec2::new(1.0, 0.0)).unwrap());
        // through (3, 1), its parameter 0 there, rising 0.017455 (one degree) a unit along
        let cut =
            Curve2::Line(Line2::new(Point2::new(3.0, 1.0), Vec2::new(1.0, 0.017455)).unwrap());
        let (t, u) = pcurves_meet([&row, &cut], [3.1, -0.1]).unwrap();
        assert!((t - 3.0).abs() <= 1e-12, "{t}");
        assert!(u.abs() <= 1e-12, "{u}");
        assert!((row.point(t) - cut.point(u)).length() <= 1e-12);
        let beside = Curve2::Line(Line2::new(Point2::new(0.0, 2.0), Vec2::new(1.0, 0.0)).unwrap());
        assert_eq!(pcurves_meet([&row, &beside], [0.0, 0.0]), None);
    }

    /// A one-span clamped polynomial over `[0, to]` with control points `points` in the plane
    /// z = 0, as a curve and as its pcurve on that plane's identity chart.
    fn planar_span(points: &[[f64; 2]], to: f64) -> (Curve, Curve2) {
        let n = points.len() - 1;
        let knots = || KnotVector::new(n, [vec![0.0; n + 1], vec![to; n + 1]].concat()).unwrap();
        let space = points.iter().map(|p| [p[0], p[1], 0.0]).collect();
        (
            Curve::Nurbs(std::sync::Arc::new(
                NurbsCurve::new(knots(), space, None).unwrap(),
            )),
            Curve2::Nurbs(std::sync::Arc::new(
                NurbsCurve::new(knots(), points.to_vec(), None).unwrap(),
            )),
        )
    }

    /// The end of `c` at parameter `from`, on no face but the plane.
    fn leg(c: &(Curve, Curve2), from: f64) -> Leg<'_> {
        Leg {
            curve: &c.0,
            on_blend: &c.1,
            lifts: &[],
            from,
        }
    }

    /// t2's probes' rail: `A(t) = (t, 0)` over `[0, 1]`.
    fn probe_rail() -> (Curve, Curve2) {
        planar_span(&[[0.0, 0.0], [1.0, 0.0]], 1.0)
    }

    /// t2's probes' reach (mm) and scale `k`.
    const PROBE_REACH: f64 = 2e-5;
    const K: f64 = 4e-6;

    /// Row PF5970: a rail and a cut crossing it at one degree, as curves on the plane, meet
    /// where [`ends_meet`] says, each end's run there within reach.
    #[test]
    fn a_rail_and_a_cut_crossing_within_reach_meet_on_both_curves() {
        let row = (
            Curve::Line(Line::new(Point3::new(0.0, 1.0, 0.0), Vec3::X).unwrap()),
            Curve2::Line(Line2::new(Point2::new(0.0, 1.0), Vec2::new(1.0, 0.0)).unwrap()),
        );
        let cut = (
            Curve::Line(
                Line::new(Point3::new(3.0, 1.0, 0.0), Vec3::new(1.0, 0.017455, 0.0)).unwrap(),
            ),
            Curve2::Line(Line2::new(Point2::new(3.0, 1.0), Vec2::new(1.0, 0.017455)).unwrap()),
        );
        let (t, u) = ends_meet(&leg(&row, 3.1), &leg(&cut, -0.1), 0.2, 1e-12).unwrap();
        assert!((t - 3.0).abs() <= 1e-12 && u.abs() <= 1e-12, "{t} {u}");
        // the same crossing past a reach of either end's run is not taken
        assert_eq!(
            ends_meet(&leg(&row, 3.1), &leg(&cut, -0.1), 0.05, 1e-12),
            None
        );
    }

    /// t2's probe 1 (review 1220zzJO Q1): the quadratic `B(u) = k (2.5 + u, (u - 1)^2 +
    /// 0.25)` over `[0, 2]` stays at least `k / 4 = 1e-6` above the rail and never meets it.
    /// Newton's residual falls from both starts to 1.085e-6 and stalls there: no crossing,
    /// so neither end moves (the method this replaced took the fall as a meeting).
    #[test]
    fn a_cut_that_never_reaches_the_rail_is_no_meeting() {
        let rib = planar_span(
            &[
                [2.5 * K, 1.25 * K],
                [3.5 * K, -0.75 * K],
                [4.5 * K, 1.25 * K],
            ],
            2.0,
        );
        let rail = probe_rail();
        assert_eq!(pcurves_meet([&rail.1, &rib.1], [0.0, 0.0]), None);
        assert_eq!(
            ends_meet(&leg(&rail, 0.0), &leg(&rib, 0.0), PROBE_REACH, 1e-12),
            None
        );
    }

    /// t2's probe 2 (review 1220zzJO Q1): the cubic `B(u) = (k (1 + u) + 0.001 u^2 (1 - u),
    /// k (1 - u))` over `[0, 2]` crosses the rail at `u = 1`, `t = 2k`, resolved, but runs
    /// out and back on the way: `B(0.5)` alone is 1.27e-4 from `B(0)`, six reaches, though
    /// its first-order run is 5.66e-6. The certified length refuses it; a reach wider than
    /// the run takes it.
    #[test]
    fn a_meeting_past_a_reachs_run_along_the_cut_is_refused() {
        let (c0, c1, c2, c3) = ([K, K], [2.0 * K, -2.0 * K], [0.004, 0.0], [-0.008, 0.0]);
        let at =
            |f: [f64; 4]| [0, 1].map(|i| f[0] * c0[i] + f[1] * c1[i] + f[2] * c2[i] + f[3] * c3[i]);
        // the monomial form in v = u / 2 to Bezier points
        let rib = planar_span(
            &[
                at([1.0, 0.0, 0.0, 0.0]),
                at([1.0, 1.0 / 3.0, 0.0, 0.0]),
                at([1.0, 2.0 / 3.0, 1.0 / 3.0, 0.0]),
                at([1.0, 1.0, 1.0, 1.0]),
            ],
            2.0,
        );
        assert!((rib.1.point(1.0) - Point2::new(2.0 * K, 0.0)).length() <= 1e-18);
        let rail = probe_rail();
        let (t, u) = pcurves_meet([&rail.1, &rib.1], [0.0, 0.0]).unwrap();
        assert!(
            (t - 2.0 * K).abs() <= 1e-15 && (u - 1.0).abs() <= 1e-9,
            "{t} {u}"
        );
        assert!((rib.1.point(0.5) - rib.1.point(0.0)).length() > 6.0 * PROBE_REACH);
        assert_eq!(
            ends_meet(&leg(&rail, 0.0), &leg(&rib, 0.0), PROBE_REACH, 1e-12),
            None
        );
        assert!(ends_meet(&leg(&rail, 0.0), &leg(&rib, 0.0), 1e-2, 1e-12).is_some());
    }

    /// t2's case (review 1220zzJZ §1): on the blend chart `S(u, v) = (0.8u, v, 0.6u)` the
    /// rail `S(t, 0)`, proved over `[-1e-5, 1e-5]` 6e-6 off its support `z = 0` (the
    /// largest `0.6 t` there), and the cut `S(x + s, s)` from its foot of the rail's end,
    /// `x = 2.45e-5`, either way along, meet at `t = x`, `s = 0`, each end's run within
    /// reach. The rail grown to `x` stands `0.6 x = 1.47e-5` off its support, past what the
    /// old bound covers: its line pcurve holds every `t`, but the bound was proved over the
    /// old span only. Dropped again over the grown span the gap is past the drop's reach
    /// (`max(6e-6, tol) + tol`): the drop is unproved and the rail keeps its end, at either
    /// end of its span. A span within the old keeps its lift; a rail that drops within reach
    /// over the grown span records the new gap.
    ///
    /// t2's short trim (review 1220zzKJ): the same rail over `[-8e-6, 8e-6]` leans at most
    /// 4.8e-6 off the plane there, within the resolution, so the producer's [`pcurve_of`]
    /// gives it the closed form `(0.8t, 0)`, recorded closed form with bound zero. Grown to
    /// `x` at either end the closed form no longer holds (1.47e-5 off), nor does the drop:
    /// the rail keeps its end. A line that lies in the plane is a closed form over any
    /// span and is lifted again as one.
    #[test]
    fn a_rail_grown_past_its_proved_span_drops_again_or_keeps_its_end() {
        let x = 2.45e-5;
        let chart = |u: f64, v: f64| [0.8 * u, v, 0.6 * u];
        let rail_curve = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(0.8, 0.0, 0.6)).unwrap());
        let rail_blend =
            Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        for (half, sign) in [(1e-5, 1.0), (1e-5, -1.0), (8e-6, 1.0), (8e-6, -1.0)] {
            let foot = (half - x) / 2.0;
            let (a, b) = if sign > 0.0 {
                (foot, 0.1)
            } else {
                (-0.1, -foot)
            };
            let knots = || KnotVector::new(1, vec![a, a, b, b]).unwrap();
            let at = |q: f64| chart(x + sign * q, sign * q);
            let uv = |q: f64| [x + sign * q, sign * q];
            let cut = (
                Curve::Nurbs(std::sync::Arc::new(
                    NurbsCurve::new(knots(), vec![at(a), at(b)], None).unwrap(),
                )),
                Curve2::Nurbs(std::sync::Arc::new(
                    NurbsCurve::new(knots(), vec![uv(a), uv(b)], None).unwrap(),
                )),
            );
            let from = if sign > 0.0 { a } else { b };
            let rail = Leg {
                curve: &rail_curve,
                on_blend: &rail_blend,
                lifts: &[],
                from: half,
            };
            let (t, s) = ends_meet(&rail, &leg(&cut, from), 2.5e-5, 1e-12).unwrap();
            assert!(
                (t - x).abs() <= 1e-15 && s.abs() <= 1e-15,
                "{sign}: {t} {s}"
            );
        }
        let plane = Surface::Plane(scx_surface::Plane::new(
            Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        ));
        let span = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        let rail = |curve: Curve, closed_form: bool, bound: Option<f64>| FaceRail {
            face: scx_brep::FaceId::from_raw(0),
            curve,
            over: span(-1e-5, 1e-5),
            on_blend: rail_blend.clone(),
            on_support: Curve2::Line(
                Line2::new(Point2::new(0.0, 0.0), Vec2::new(0.8, 0.0)).unwrap(),
            ),
            closed_form,
            bound,
            pole: false,
        };
        // the producers' read of a rail's lift over its span: the closed form where it holds
        let produced = |curve: Curve, over: Extent1d| {
            let pc = pcurve_of(&curve, &plane, over, Resolution::DEFAULT).unwrap();
            FaceRail {
                over,
                on_support: pc,
                ..rail(curve, true, Some(0.0))
            }
        };
        let lift = |r: &FaceRail, over: Extent1d| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            lift_over(
                r,
                over,
                &plane,
                (Resolution::DEFAULT, 5e-6),
                &mut budget,
                &stop,
            )
            .unwrap()
        };
        let leaning = rail(rail_curve.clone(), false, Some(6e-6));
        assert!(matches!(lift(&leaning, span(-1e-5, x)), Lift::Unproved));
        assert!(matches!(lift(&leaning, span(-x, 1e-5)), Lift::Unproved));
        assert!(matches!(lift(&leaning, span(-1e-5, 5e-6)), Lift::Kept));
        let short = produced(rail_curve.clone(), span(-8e-6, 8e-6));
        assert!(matches!(lift(&short, span(-8e-6, x)), Lift::Unproved));
        assert!(matches!(lift(&short, span(-x, 8e-6)), Lift::Unproved));
        assert!(matches!(lift(&short, span(-8e-6, 4e-6)), Lift::Kept));
        let flat = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let flat = produced(flat, span(-1e-5, 1e-5));
        let Lift::Dropped(pc, bound, true) = lift(&flat, span(-1e-5, x)) else {
            panic!("a line in the plane is a closed form over the grown span");
        };
        assert!(bound <= 1e-9 && pc.domain().holds(x));
        // 2e-6 above its support all along: dropped again over the grown span, its gap
        let level = Curve::Line(Line::new(Point3::new(0.0, 0.0, 2e-6), Vec3::X).unwrap());
        let level = rail(level, false, Some(2e-6));
        let Lift::Dropped(pc, bound, false) = lift(&level, span(-1e-5, x)) else {
            panic!("the level rail drops within reach");
        };
        assert!((2e-6..=7e-6).contains(&bound), "{bound}");
        assert!(pc.domain().holds(x));
    }

    /// t2's knot-span probe (review 1220zzKP): a degree-4 rail on the plane z = 0 over
    /// `[-0.1, 0]`, flat there and read a closed form by the producer's [`pcurve_of`], whose
    /// knot span past it, `[0, L]`, `L = 12e-6`, rises off the plane by its z controls
    /// (0, 28, 0, 0) e-6, 10.5e-6 at `L / 2`. The cut `(L, s, 0)` meets it at `t = L` within
    /// reach. Over the grown span `pcurve_of` still reads a closed form (its samples fall on
    /// the flat span or at `L`), but its gap is not certified within the lift's reach, nor
    /// is a projection's: the rail keeps its end.
    #[test]
    fn a_closed_form_grown_over_a_span_its_samples_miss_is_not_taken() {
        let l = 12e-6;
        let knots = [vec![-0.1; 5], vec![0.0; 4], vec![l; 5]].concat();
        let mut points: Vec<[f64; 3]> = [-0.1, -0.075, -0.05, -0.025, 0.0]
            .into_iter()
            .map(|x| [x, 0.0, 0.0])
            .collect();
        points.extend([
            [3e-6, 0.0, 0.0],
            [6e-6, 0.0, 28e-6],
            [9e-6, 0.0, 0.0],
            [l, 0.0, 0.0],
        ]);
        let curve = Curve::Nurbs(std::sync::Arc::new(
            NurbsCurve::new(KnotVector::new(4, knots).unwrap(), points, None).unwrap(),
        ));
        // the blend chart is the row extruded along y: the rail reads (t, 0), the cut (L, s)
        let on_blend =
            Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        let cut = (
            Curve::Line(Line::new(Point3::new(l, 0.0, 0.0), Vec3::Y).unwrap()),
            Curve2::Line(Line2::new(Point2::new(l, 0.0), Vec2::new(0.0, 1.0)).unwrap()),
        );
        for from in [1e-6, -1e-6] {
            let rail = Leg {
                curve: &curve,
                on_blend: &on_blend,
                lifts: &[],
                from: 0.0,
            };
            let (t, s) = ends_meet(&rail, &leg(&cut, from), 3e-5, 1e-12).unwrap();
            assert!((t - l).abs() <= 1e-15 && s.abs() <= 1e-15, "{t} {s}");
        }
        let plane = Surface::Plane(scx_surface::Plane::new(
            Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        ));
        let span = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        let old = span(-0.1, 0.0);
        let rail = FaceRail {
            face: scx_brep::FaceId::from_raw(0),
            curve: curve.clone(),
            over: old,
            on_blend,
            on_support: pcurve_of(&curve, &plane, old, Resolution::DEFAULT).unwrap(),
            closed_form: true,
            bound: Some(0.0),
            pole: false,
        };
        let grown = span(-0.1, l);
        // the candidate the samples read exact over the grown span
        assert!(pcurve_of(&curve, &plane, grown, Resolution::DEFAULT).is_ok());
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let got = lift_over(
            &rail,
            grown,
            &plane,
            (Resolution::DEFAULT, 5e-6),
            &mut budget,
            &stop,
        );
        assert!(matches!(got, Ok(Lift::Unproved)), "{got:?}");
    }

    /// t2's probe 3 (review 1220zzJO Q3): a clamped quadratic over `[0, 1]` with x controls
    /// (-2.15, -0.75, 0) e-6 crosses a rail at x = 0.85e-6 only on its continuation, at
    /// `u = 2`, where the added span's controls (0, 0.75, 0.85) e-6 all lie within the
    /// inner-pole zone of its start. No curve is run on past its domain: the crossing is
    /// resolved but not taken.
    #[test]
    fn a_meeting_past_the_cuts_domain_is_not_taken() {
        let rib = planar_span(&[[-2.15e-6, 0.0], [-0.75e-6, 0.0], [0.0, 0.0]], 1.0);
        let rail = planar_span(&[[0.85e-6, -1.0], [0.85e-6, 1.0]], 1.0);
        let (t, u) = pcurves_meet([&rail.1, &rib.1], [0.5, 1.0]).unwrap();
        assert!(
            (t - 0.5).abs() <= 1e-12 && (u - 2.0).abs() <= 1e-6,
            "{t} {u}"
        );
        assert_eq!(
            ends_meet(&leg(&rail, 0.5), &leg(&rib, 1.0), PROBE_REACH, 1e-12),
            None
        );
    }

    /// A point just past an edge's end, within reach of it, is on the edge (the BL33 rule,
    /// row PF3169: its foot is the nearer end's); one beyond reach, or past the other end, is
    /// not. The inside-the-interval test this replaced read the first as off the edge.
    /// Row PF5642 (t2 zzDC): an end the march handed over at the boundary hit has its Join
    /// rail end at the march's last knot, short of the join. It is the join only where the
    /// rail that left its face rolls on past its exit across a smooth seam. With no roll-on
    /// (no leave of that rail, or one across a sharp edge) nothing carries the run on: refused.
    /// A smooth leave of the Join rail itself carries nothing; nor does one of a rail that ran
    /// out (`RunsOut`) rather than left its face.
    #[test]
    fn a_handed_end_is_a_join_only_where_its_rail_rolls_on_past_its_exit() {
        use super::handed_join_carried;
        use crate::TraceEnd;
        let join = TraceEnd::Join {
            vertex: scx_brep::VertexId::from_raw(3),
        };
        let left = TraceEnd::Boundary {
            bracket: [4.0, 4.5],
        };
        let out = TraceEnd::RunsOut { t: 5.0 };
        // the rail that left its face rolls on past its exit: carried
        assert!(handed_join_carried([join, left], [false, true]));
        assert!(handed_join_carried([left, join], [true, false]));
        // no roll-on available: refused
        assert!(!handed_join_carried([join, left], [false, false]));
        assert!(!handed_join_carried([left, join], [false, false]));
        // the Join rail's own smooth leave is no continuation of the one that left its face
        assert!(!handed_join_carried([join, left], [true, false]));
        assert!(!handed_join_carried([join, join], [true, true]));
        assert!(!handed_join_carried([join, out], [false, true]));
    }

    #[test]
    fn a_point_past_an_edges_end_within_reach_is_on_the_edge() {
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let on = |x: f64| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            within_reach(
                &line,
                &over,
                Point3::new(x, 0.0, 0.0),
                REACH,
                &mut budget,
                &stop,
            )
        };
        assert!(on(0.5).unwrap());
        assert!(on(1.0 + 0.5 * REACH).unwrap());
        assert!(on(-0.5 * REACH).unwrap());
        assert!(!on(1.0 + 2.0 * REACH).unwrap());
        assert!(!on(-2.0 * REACH).unwrap());
    }

    /// A rim round's rails box padded past a turn of its torus is padded only to the turn,
    /// evenly each side, so the box keeps a NURBS image (PF1556: 16654#12's long round, u
    /// -0.038..1.326 before). A box with room in its period, and a direction with no period,
    /// pad as before; a direction already past the period is left as padded.
    #[test]
    fn a_round_box_is_padded_within_its_period() {
        use scx_num::extent2d::Extent2d;
        use scx_surface::Torus;
        let frame = Frame::new(Point3::new(0.0, 0.0, 39.5), Vec3::X, Vec3::Z).unwrap();
        let torus = Surface::Torus(
            Torus::new(
                frame,
                Length::from_mm(49.5),
                Length::from_mm(0.5),
                Sense::Forward,
            )
            .unwrap(),
        );
        let long = Extent2d::from_bounds(0.19, 0.0, 1.13, 0.25).unwrap();
        let got = padded_in_period(&torus, &long).unwrap();
        assert!(padded(&long).unwrap().x_interval().length() > 1.0);
        assert!((got.x_interval().length() - 1.0).abs() < 1e-15, "{got:?}");
        assert!((got.x_min() - 0.16).abs() < 1e-12 && (got.x_max() - 1.16).abs() < 1e-12);
        assert!(torus.to_nurbs(&got).is_ok());
        assert_eq!(got.y_interval(), padded(&long).unwrap().y_interval());
        let short = Extent2d::from_bounds(0.1, 0.0, 0.3, 0.25).unwrap();
        assert_eq!(padded_in_period(&torus, &short), padded(&short));
        let whole = Extent2d::from_bounds(-0.1, 0.0, 1.1, 0.25).unwrap();
        assert_eq!(padded_in_period(&torus, &whole), padded(&whole));
        let plane = Surface::Plane(scx_surface::Plane::new(frame));
        let wide = Extent2d::from_bounds(0.0, 0.0, 5.0, 3.0).unwrap();
        assert_eq!(padded_in_period(&plane, &wide), padded(&wide));
    }

    /// A rail whose certified window holds the edge's end on a knot of its spine ends on that
    /// knot (row PF766). A window that holds the edge's end off a knot, or no knot of the
    /// edge's end, keeps its middle to the bit, as does one on a spine with no knots.
    #[test]
    fn a_rail_leaving_at_its_spines_end_knot_ends_on_it() {
        let end = 16.389607926718973;
        let p = |x: f64| [x, x * x, 0.0];
        let curve = NurbsCurve::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 5.0, end, end, end, end]).unwrap(),
            [0.0, 1.0, 2.0, 3.0, 4.0].map(p).to_vec(),
            None,
        )
        .unwrap();
        let spine = Curve::Nurbs(std::sync::Arc::new(curve));
        let held = [16.389607926717684, 16.38960792672027];
        assert_ne!(0.5 * (held[0] + held[1]), end);
        assert_eq!(
            leaves_at(
                &scx_surface::blend::Spine::from(spine.clone()),
                end,
                held,
                &[]
            ),
            end
        );
        assert_eq!(
            leaves_at(
                &scx_surface::blend::Spine::from(spine.clone()),
                0.0,
                [-1.2685e-12, 1.2643e-12],
                &[]
            ),
            0.0
        );
        // the window's own bounds are held, what is a step outside them is not
        assert_eq!(
            leaves_at(
                &scx_surface::blend::Spine::from(spine.clone()),
                end,
                [end, end + 1e-12],
                &[]
            ),
            end
        );
        let middle = |[a, b]: [f64; 2]| 0.5 * (a + b);
        for (own, w) in [
            (end, [end.next_up(), end + 3e-12]),
            (end, [end - 3e-12, end.next_down()]),
            (end, [15.1, 15.3]),
            // the edge ends inside the spine, or the window is about another knot
            (12.0, [12.0 - 1e-12, 12.0 + 3e-12]),
            (end, [5.0 - 1e-12, 5.0 + 3e-12]),
        ] {
            assert_eq!(
                leaves_at(&scx_surface::blend::Spine::from(spine.clone()), own, w, &[]).to_bits(),
                middle(w).to_bits()
            );
        }
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        assert_eq!(
            leaves_at(
                &scx_surface::blend::Spine::from(line.clone()),
                end,
                held,
                &[]
            )
            .to_bits(),
            middle(held).to_bits()
        );
        // row PF5592: a window holding a joint of the rail's own is read at the joint, the
        // rail's turn, not at its middle; a joint outside the window is not read
        let at_turn = [8.803_485_505_978_463, 8.803_485_518_872_025];
        let turn = 8.803_485_512_346_139;
        assert_eq!(
            leaves_at(
                &scx_surface::blend::Spine::from(line.clone()),
                end,
                at_turn,
                &[turn]
            ),
            turn
        );
        assert_eq!(
            leaves_at(
                &scx_surface::blend::Spine::from(line.clone()),
                end,
                at_turn,
                &[9.0]
            )
            .to_bits(),
            middle(at_turn).to_bits()
        );
    }

    /// A concave round's end face grows by its section, which runs between the rail ends: the
    /// face's box taken to the rail ends' feet (periodic u taken to the box's turn) holds a
    /// rib that bulges between the feet, and not one that runs on past them (row PF3215).
    #[test]
    fn a_ribs_box_taken_to_the_rail_feet_holds_the_rib_between_them() {
        use scx_curve::Curve2;
        use scx_num::extent2d::Extent2d;
        use scx_num::vector2d::Point2;
        let tau = std::f64::consts::TAU * 5.0; // the cylinder's u period, its arc length
        let surface = cylinder();
        let face = Extent2d::from_bounds(0.1, 0.0, 0.4, 1.0).unwrap();
        // one foot a turn away in u, off the face in v on each side
        let feet = [Point2::new(0.05 + tau, 1.5), Point2::new(0.45, -0.5)];
        let grown = to_feet(face, feet, &surface);
        for (got, want) in [
            (grown.x_min(), 0.05),
            (grown.x_max(), 0.45),
            (grown.y_min(), -0.5),
            (grown.y_max(), 1.5),
        ] {
            assert!((got - want).abs() < 1e-12, "{grown:?}");
        }
        let rib = |from: [f64; 2], to: [f64; 2]| {
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            Curve2::Nurbs(std::sync::Arc::new(
                NurbsCurve::new(knots, vec![from, to], None).unwrap(),
            ))
        };
        let between = rib([0.2, -0.4], [0.3, 1.4]);
        assert!(!in_face_box(&between, &face, &surface, TOL));
        assert!(in_face_box(&between, &grown, &surface, TOL));
        let past = rib([0.2, -0.4], [0.3, 2.5]);
        assert!(!in_face_box(&past, &grown, &surface, TOL));
        // the box already holding both feet is unchanged
        let held = [Point2::new(0.2, 0.5), Point2::new(0.3 - tau, 0.6)];
        assert_eq!(to_feet(face, held, &surface), face);
    }

    fn cylinder() -> Surface {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        Surface::Cylinder(Cylinder::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap())
    }

    /// A circle of radius `r` at height 2 about an axis parallel to the cylinder's, moved
    /// `shift` along x.
    fn rail(r: f64, shift: f64) -> Curve {
        let frame = Frame::new(Point3::new(shift, 0.0, 2.0), Vec3::Z, Vec3::X).unwrap();
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
    }

    fn ask(rail: &Curve) -> Result<f64, Off> {
        let over = Extent1d::new(0.0, 3.0).unwrap();
        let ask = Projected {
            res: Resolution::DEFAULT,
            tol: TOL,
            reach: REACH,
        };
        let mut budget = Budget::new(10_000_000);
        projected(rail, &cylinder(), over, ask, &mut budget, &Stop::new()).map(|(_, gap)| gap)
    }

    #[test]
    fn a_rail_off_its_cylinder_within_the_reach_records_its_certified_gap() {
        // a parallel 3e-5 outside the cylinder: no closed form at the approximation
        // tolerance, and the projection's gap is the 3e-5 exactly
        let gap = ask(&rail(5.0 + 3e-5, 0.0)).unwrap();
        assert!((3e-5..=REACH).contains(&gap), "{gap}");
        // within the tolerance it records no more than the tolerance
        let gap = ask(&rail(5.0 + 1e-6, 0.0)).unwrap();
        assert!((1e-6..=TOL).contains(&gap), "{gap}");
    }

    #[test]
    fn a_rail_past_its_reach_is_refused() {
        // radially 1e-3 off: the projection's own samples refuse it
        assert_eq!(ask(&rail(5.0 + 1e-3, 0.0)), Err(Off::Gap(None)));
        // moved 2e-4 off the axis the circle stands off the cylinder by up to 2e-4: refused,
        // by the samples or with a certified gap past the reach
        let refused = ask(&rail(5.0, 2e-4));
        assert!(
            matches!(refused, Err(Off::Gap(g)) if g.is_none_or(|g| g > REACH)),
            "{refused:?}"
        );
    }

    /// Row `PF1507`: the nearest run is judged by the run itself. A line run 10 to 20 along a
    /// line through `p` is 10 away, and a quarter arc of a unit circle through `p` (its
    /// circle's foot half a turn from the arc) is about 1.41 away; a run 1 away beside `p`
    /// is nearer than both, though both curves pass through `p`.
    /// A stop set while the runs are gone through ends the search there, before the next run is
    /// read, on lines too, whose own inversion polls nothing.
    #[test]
    fn a_search_over_many_lines_ends_at_the_stop() {
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        for last in [0, 1, 7] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let runs = (0..100).map(|k| {
                if k == last {
                    stop.set();
                }
                (&line, None, k)
            });
            let got = nearest_run(runs, Point3::ORIGIN, &mut budget, &stop);
            assert!(matches!(got, Err(crate::flat::Halt::Stopped)));
            assert_eq!(budget.used(), last);
        }
    }

    #[test]
    fn the_nearest_run_is_judged_over_its_domain() {
        let ivl = |a: f64, b: f64| Extent1d::new(a, b);
        let far = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let arc = Curve::Circle(
            Circle::new(
                Frame::new(Point3::new(1.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let beside = Curve::Line(Line::new(Point3::new(0.0, 1.0, 0.0), Vec3::X).unwrap());
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let got = nearest_run(
            [
                (&far, ivl(10.0, 20.0), 0),
                (&arc, ivl(0.0, core::f64::consts::FRAC_PI_2), 1),
                (&beside, ivl(-1.0, 1.0), 2),
            ],
            Point3::ORIGIN,
            &mut budget,
            &stop,
        )
        .unwrap();
        let (d, key) = got.nearest.unwrap();
        assert_eq!(key, 2);
        assert!((d - 1.0).abs() < 1e-12, "{d}");
        assert!(!got.skipped);
        // without the beside run, the arc's nearer end (1, 1, 0) is the nearest point
        let got = nearest_run(
            [
                (&far, ivl(10.0, 20.0), 0),
                (&arc, ivl(0.0, core::f64::consts::FRAC_PI_2), 1),
            ],
            Point3::ORIGIN,
            &mut budget,
            &stop,
        )
        .unwrap();
        let (d, key) = got.nearest.unwrap();
        assert_eq!(key, 1);
        assert!((d - core::f64::consts::SQRT_2).abs() < 1e-12, "{d}");
    }

    /// Rows PF2539, PF3747: a run whose net a turn mitre's solve reads goes through the
    /// `TurnNet` fork under the caller's proofs (proved under Prove and Defer, the pin's
    /// sampled fit under Sample: [`Ctx::closing_net`]); any other run takes the caller's
    /// proofs.
    #[test]
    fn a_turn_mitre_s_nets_are_proved_under_defer() {
        use super::{NetBy, NetPlan};
        use scx_brep::EdgeId;
        use scx_num::cert::Proofs;
        let (turn, other) = (EdgeId::from_raw(2), EdgeId::from_raw(3));
        for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
            let nets = NetPlan {
                stations: &[],
                turned: &[turn],
                proofs,
                balls: &[],
                small_turns: crate::SmallTurns::Bend,
            };
            assert_eq!(nets.of(&turn.into()), (NetBy::Turn, proofs));
            assert_eq!(nets.of(&other.into()), (NetBy::Fit, proofs));
        }
        assert_eq!(
            NetPlan::PROVED.of(&other.into()),
            (NetBy::Fit, Proofs::Prove)
        );
    }

    /// A rail's pcurve on a net's stations keeps one node per place (row PF2940): a traced
    /// knot a rounding past the edge's end, or within the zone of the knot before it, is
    /// that node, so no span of the Hermite is a hairpin (`pt-859a93d35e74df8c`'s
    /// `TrimShape` Sharp at a 6.5e-12 span); knots apart past the zone all stay. A node that
    /// stands for several knots reads its derivative before it at the first and after it at
    /// the last, never on the hair-wide span between them (row PF3142).
    #[test]
    fn a_rails_nodes_a_hair_apart_are_one() {
        use super::RailBreak;
        let place = |t: f64| Point2::new(t, 0.0);
        let same = |p: Point2, q: Point2| (p - q).length() <= 1e-5;
        let over = Extent1d::new(0.0, 10.0).unwrap();
        let knots = [
            -1.0,
            -1.0,
            6.5e-12,
            3.0,
            3.0 + 1e-9,
            5.0,
            10.0 - 1e-11,
            11.0,
        ];
        let at = RailBreak::at;
        let node = |t: f64, below: f64, above: f64| RailBreak { t, below, above };
        assert_eq!(
            super::rail_breaks(&knots, over, place, same),
            [
                node(0.0, 0.0, 6.5e-12),
                node(3.0, 3.0, 3.0 + 1e-9),
                at(5.0),
                node(10.0, 10.0 - 1e-11, 10.0)
            ]
        );
        let apart = [1.0, 2.0];
        assert_eq!(
            super::rail_breaks(&apart, over, place, same),
            [at(0.0), at(1.0), at(2.0), at(10.0)]
        );
    }

    /// Row PF5338 s4e2: the cap rule's three outcomes on the folded block's lune (fold at `x =
    /// 20`, 0.36 degrees, radius 6.1: apex `w` and the left foot at `x = 20 - a`, the fallen
    /// foot at `x = 20 - a + r sin theta`, past 20), the kept side the run's whichever way the
    /// plane's normal points: `x = 20` keeping the left (E10's cap) cuts it in part, and
    /// keeping the right (E7's mirror) too; `x = 20.1`, which still crosses the ball, removes
    /// it whole from a run on the right; `x = 30`, which misses the ball, keeps it whole for a
    /// run on the left and removes it for one on the right.
    #[test]
    fn a_cap_keeps_cuts_or_removes_a_valleys_lune_on_the_run_s_side() {
        use super::{CapCut, cap_cut};
        use scx_nurbs_surface::ParamAxis;
        use scx_surface::blend::{KnotLine, ValleyLune};
        let (r, theta) = (6.1, 0.36_f64.to_radians());
        let (s, c) = scx_num::fmath::sin_cos(theta);
        let a = r * scx_num::fmath::tan(0.5 * theta);
        let pa = Point3::new(20.0 - a, r, 20.0);
        let lune = ValleyLune {
            centre: Point3::new(20.0 - a, r, 20.0 - r),
            radius: r,
            other: Point3::new(20.0 - a, 0.0, 20.0 - r),
            feet: [pa, pa + Vec3::new(s, 0.0, c - 1.0) * r],
            line: KnotLine {
                support: 1,
                axis: ParamAxis::U,
                knot: 20.0,
            },
        };
        let (left, right) = (Point3::new(10.0, 3.0, 17.0), Point3::new(35.0, 3.0, 17.0));
        let plane = |x: f64, sign: f64| (Point3::new(x, 0.0, 0.0), Vec3::new(sign, 0.0, 0.0));
        let at = |x: f64, inner: Point3| {
            let got = [1.0, -1.0].map(|sign| cap_cut(&lune, plane(x, sign), inner, 5e-6).unwrap());
            let [a, b] = got;
            assert_eq!(a, b, "x {x}: the normal's sign decides nothing");
            a
        };
        assert!(matches!(at(20.0, left), CapCut::Partial(..)));
        assert!(matches!(at(20.0, right), CapCut::Partial(..)));
        assert_eq!(at(20.1, right), CapCut::Removed);
        assert_eq!(at(20.1, left), CapCut::Untouched);
        assert_eq!(at(30.0, left), CapCut::Untouched);
        assert_eq!(at(30.0, right), CapCut::Removed);
    }

    /// Row PF5338 cause 2 (t2 1218zzDO): a degree-1 sheet in `u` (`v` across, `0..1`) run out
    /// along `x` to 10 and folded back over itself `1e-6` above, its control points at `x`
    /// 0, 10, 5, 0: knot lines at `u = 1` (the fold) and `u = 2` (on the upper branch). A foot
    /// on the lower branch `1e-8` short of the fold is near it, in space and along the sheet;
    /// one at `x = 5` on the lower branch stands `1e-6` under the upper branch's line in
    /// space but `15` from it along the sheet: a remote branch, not near. And a flat degree-2
    /// sheet, even in `u`, its knot at `u = 1` held twice (smooth there): listed once.
    #[test]
    fn a_knot_line_is_near_along_the_surface_once_per_line() {
        use super::{kink_lines, near_kink};
        use scx_num::vector2d::Point2;
        use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
        let sheet = || {
            let mut rows = [0.0, 10.0, 5.0, 0.0].map(|x| [[x, 0.0, 0.0], [x, 1.0, 0.0]]);
            for r in rows.iter_mut().skip(2) {
                for p in r.iter_mut() {
                    p[2] = 1e-6;
                }
            }
            let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let net = Net::new(rows.len(), 2, rows.concat()).unwrap();
            Surface::Nurbs(std::sync::Arc::new(
                NurbsSurface::new(u, v, net, None).unwrap(),
            ))
        };
        let zone = TOL;
        let s = sheet();
        let lines = kink_lines(&s);
        assert_eq!(lines, vec![(ParamAxis::U, 1.0), (ParamAxis::U, 2.0)]);
        assert!(near_kink(&s, &lines, Point2::new(1.0 - 1e-8, 0.5), zone));
        assert!(!near_kink(&s, &lines, Point2::new(0.9, 0.5), zone));
        let p = Point2::new(0.5, 0.5);
        let gap = (s.point(Point2::new(2.0, 0.5)) - s.point(p)).length();
        assert!(
            gap <= zone,
            "the upper branch's line {gap} from the foot in space"
        );
        assert!(
            !near_kink(&s, &lines, p, zone),
            "a remote branch read as near"
        );
        let rows = [0.0, 0.5, 1.0, 1.5, 2.0].map(|x| [[x, 0.0, 0.0], [x, 1.0, 0.0]]);
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(5, 2, rows.concat()).unwrap();
        let flat = Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(u, v, net, None).unwrap(),
        ));
        assert_eq!(
            kink_lines(&flat),
            vec![(ParamAxis::U, 1.0)],
            "a line held twice listed once"
        );
    }
    /// A cubic-in-`u` sheet extruded along `y` over `0..1` (unit weights), its `u` knots
    /// `0⁴ 1³ 2³ 3⁴` and its `x` controls `xs`, the first four at `z = 0` and the last six
    /// `1e-6` above: knot lines at `u = 1` and `u = 2`, each held three times.
    fn cubic_extrusion(xs: [f64; 10]) -> Surface {
        use scx_nurbs_surface::{Net, NurbsSurface};
        let mut rows = xs.map(|x| [[x, 0.0, 0.0], [x, 1.0, 0.0]]);
        for r in rows.iter_mut().skip(4) {
            for p in r.iter_mut() {
                p[2] = 1e-6;
            }
        }
        let mut knots = vec![0.0; 4];
        knots.extend([1.0, 1.0, 1.0, 2.0, 2.0, 2.0]);
        knots.extend([3.0; 4]);
        let u = KnotVector::new(3, knots).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(rows.len(), 2, rows.concat()).unwrap();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(u, v, net, None).unwrap(),
        ))
    }

    /// The first-order reach `|k - u| |S_u|` from `p` to the `u` knot line `k`, on its side:
    /// the reading [`super::near_kink`] no longer takes.
    fn first_order(s: &Surface, p: Point2, k: f64) -> f64 {
        use scx_nurbs::Approach;
        let side = if k < p.x {
            Approach::Below
        } else {
            Approach::Above
        };
        let d = s.jet::<1>(p, [side; 2]).get(1, 0).unwrap();
        (k - p.x).abs() * d.length()
    }

    /// Row PF5772 (t2 1218zzED): one sheet under two regular parameterizations of its first
    /// span, `x` controls `0, 10 - d, d, 10, 8, 7, 5, 4, 3, 0`. At `p = (0.5, 0.5)`, the point
    /// `(5, 0.5, 0)` under both, the line `u = 2` stands `1e-6` above in space, but the way to
    /// it along the sheet runs out through `x = 10` (the control at `u = 1`, held three times,
    /// is a point of the sheet): no neighbour, under `d = 2e-6` (speed `3e-6` at `p`, so the
    /// first-order reach `4.5e-6` is inside the zone) and under the uniform `d = 20/3` (speed
    /// `10`, reach `15`) alike. A foot `1e-9` short of `u = 2` is near under both.
    #[test]
    fn a_knot_line_is_near_or_not_whatever_the_parameterization() {
        use super::{kink_lines, near_kink};
        use scx_num::vector2d::Point2;
        use scx_nurbs_surface::ParamAxis;
        let zone = TOL;
        let p = Point2::new(0.5, 0.5);
        let mut read = Vec::new();
        for (d, first_near) in [(2e-6, true), (20.0 / 3.0, false)] {
            let s = cubic_extrusion([0.0, 10.0 - d, d, 10.0, 8.0, 7.0, 5.0, 4.0, 3.0, 0.0]);
            let lines = kink_lines(&s);
            assert_eq!(lines, vec![(ParamAxis::U, 1.0), (ParamAxis::U, 2.0)]);
            let at = s.point(p);
            assert!(
                (at - Point3::new(5.0, 0.5, 0.0)).length() < 1e-12,
                "d {d}: {at:?}"
            );
            let gap = (s.point(Point2::new(2.0, 0.5)) - at).length();
            assert!(gap <= zone, "d {d}: the line {gap} from the foot in space");
            let reach = first_order(&s, p, 2.0);
            assert_eq!(
                reach <= zone,
                first_near,
                "d {d}: first-order reach {reach}"
            );
            let near = near_kink(&s, &lines, p, zone);
            assert!(!near, "d {d}: a line 10 along the sheet read as near");
            read.push(near);
            assert!(
                near_kink(&s, &lines, Point2::new(2.0 - 1e-9, 0.5), zone),
                "d {d}: a foot 1e-9 short of the line"
            );
        }
        assert_eq!(read.first(), read.last(), "one sheet, one answer");
    }

    /// Row PF5772 (t2 1218zzED): a single span folded back on itself. The first span's `x`
    /// controls `0, 2e-6, 20, 0` start slowly (speed `6e-6` at `u = 0`) and run out to
    /// `x ≈ 8.9` and back to its start's point at the knot line `u = 1`. No knot lies between
    /// `u = 0` and the line and the first-order reach `6e-6` is inside the zone, but the span
    /// itself leaves it: not near. The enclosure is the span's own, not its ends'.
    #[test]
    fn a_folded_span_keeps_its_knot_line_remote() {
        use super::{kink_lines, near_kink};
        use scx_num::vector2d::Point2;
        use scx_nurbs_surface::ParamAxis;
        let zone = TOL;
        let s = cubic_extrusion([0.0, 2e-6, 20.0, 0.0, -1.0, -2.0, -3.0, -4.0, -5.0, -6.0]);
        let lines = kink_lines(&s);
        assert_eq!(lines, vec![(ParamAxis::U, 1.0), (ParamAxis::U, 2.0)]);
        let p = Point2::new(0.0, 0.5);
        let gap = (s.point(Point2::new(1.0, 0.5)) - s.point(p)).length();
        assert!(gap <= zone, "the line {gap} from the foot in space");
        let reach = first_order(&s, p, 1.0);
        assert!(reach <= zone, "first-order reach {reach}");
        let far = s.point(Point2::new(2.0 / 3.0, 0.5));
        assert!(far.x > 8.0, "the span runs out to {far:?}");
        assert!(
            !near_kink(&s, &lines, p, zone),
            "a folded span read as near"
        );
        assert!(near_kink(&s, &lines, Point2::new(1.0 - 1e-9, 0.5), zone));
    }

    /// t2 1218zzGG's net: bilinear, unit weights, `u` knots `0 0 1 2 2`, `v` knots
    /// `0 0 1 2 3 3`, row `i` (0, 1, 2) of `v` controls `(i 1e-6, 0, 0), (2i, f, 0), (2i, 0, f),
    /// (i 1e-6, 0, 0)` with `f` 1, 1, 1.5: closed in `v` (its first and last controls one),
    /// with that period where `periodic`. At `v` 0 (and 3) the rows meet within `2e-6` of the
    /// origin; at `v = 1.5` the foot `u = 0.5` is `(1, 0.5, 0.5)`, 1 from the line `u = 1`.
    fn lifted_net(periodic: bool) -> Surface {
        use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
        let rows: Vec<[[f64; 3]; 4]> = [1.0, 1.0, 1.5]
            .iter()
            .enumerate()
            .map(|(i, &f)| {
                let i = f64::from(u8::try_from(i).unwrap());
                let (x, e) = (2.0 * i, i * 1e-6);
                [[e, 0.0, 0.0], [x, f, 0.0], [x, 0.0, f], [e, 0.0, 0.0]]
            })
            .collect();
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
        let net = Net::new(3, 4, rows.concat()).unwrap();
        let mut s = NurbsSurface::new(u, v, net, None).unwrap();
        if periodic {
            s = s.with_period(ParamAxis::V).unwrap();
        }
        Surface::Nurbs(std::sync::Arc::new(s))
    }

    /// Row PF5772 (t2 1218zzGG): a foot past the domain is read where the surface reads it. On
    /// the net periodic in `v`, `v` 4.5 and -1.5 are `v` 1.5, the foot `(1, 0.5, 0.5)` 1 from
    /// the line `u = 1`: not near, as at 1.5 (a clamp onto the seam read near there, the rows
    /// `5e-7` from the line); a foot `1e-9` short of the line, lifted, is near. On the bounded
    /// net a foot half a span past `v = 3` is on the end piece's continuation: not near, though
    /// at the end itself it is; a foot past the end by rounding only (`4 ε`, as the shallow
    /// ellipse boss's `0.30000000000000016` on 0.3) is read at the end: near.
    #[test]
    fn a_foot_off_the_domain_is_read_where_the_surface_reads_it() {
        use super::{kink_lines, near_kink};
        use scx_num::vector2d::Point2;
        use scx_nurbs_surface::ParamAxis;
        let zone = TOL;
        let s = lifted_net(true);
        let lines = kink_lines(&s);
        assert!(lines.contains(&(ParamAxis::U, 1.0)), "{lines:?}");
        for v in [1.5, 4.5, -1.5] {
            let p = Point2::new(0.5, v);
            let at = s.point(p);
            assert!(
                (at - Point3::new(1.0, 0.5, 0.5)).length() < 1e-12,
                "v {v}: {at:?}"
            );
            assert!(
                !near_kink(&s, &lines, p, zone),
                "v {v}: a foot 1 from the line read as near"
            );
            assert!(
                near_kink(&s, &lines, Point2::new(1.0 - 1e-9, v), zone),
                "v {v}: a foot 1e-9 short of the line"
            );
        }
        let s = lifted_net(false);
        let lines = kink_lines(&s);
        assert!(
            near_kink(&s, &lines, Point2::new(0.5, 3.0), zone),
            "at the end"
        );
        let past = Point2::new(0.5, 3.5);
        let gap = (s.point(Point2::new(1.0, 3.5)) - s.point(past)).length();
        assert!(gap > 0.1, "the continuation's foot {gap} from the line's");
        assert!(
            !near_kink(&s, &lines, past, zone),
            "an extrapolated foot read as near"
        );
        let rounding = Point2::new(0.5, 3.0 + 4.0 * f64::EPSILON);
        assert!(rounding.y > 3.0);
        assert!(
            near_kink(&s, &lines, rounding, zone),
            "a rounding excursion"
        );
    }

    /// t2 1218zzHP's bounded net: bilinear, unit weights, `u` knots `0 0 1 2 2`, `v` knots
    /// `a a a+h a+h`, control `(i, j)` (`i` 0, 1, 2 along `u`, `j` 0, 1 along `v`) at
    /// `(i 1e-6, j 1e-6, 2 (i - 0.5) (j - 1) + [i = 2])`. At `v = a + h` the iso-line is flat
    /// from `u = 0` to the line `u = 1`, within `1.5e-6` of the origin; continued half a span
    /// past it (`(v - a) / h = 1.5`) its `z` is `-0.5, 0.5, 2.5` at `u` 0, 1, 2: the foot
    /// `u = 0.5` at `z = 0`, the line 0.5 above it.
    fn bounded_net(a: f64, h: f64) -> Surface {
        use scx_nurbs_surface::{Net, NurbsSurface};
        let points: Vec<[f64; 3]> = (0..3u8)
            .flat_map(|i| {
                (0..2u8).map(move |j| {
                    let (x, y) = (f64::from(i), f64::from(j));
                    let lift = if i == 2 { 1.0 } else { 0.0 };
                    [x * 1e-6, y * 1e-6, 2.0 * (x - 0.5) * (y - 1.0) + lift]
                })
            })
            .collect();
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let v = KnotVector::new(1, vec![a, a, a + h, a + h]).unwrap();
        let net = Net::new(3, 2, points).unwrap();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(u, v, net, None).unwrap(),
        ))
    }

    /// Row PF5772 (t2 1218zzHP): a foot half a span past a bounded end is not near, whatever the
    /// end's magnitude or the span's length. At `(a, h)` = `(0, 1)`, `(1e9, 1)` and `(0, 1e-9)`
    /// the foot `(0.5, a + 1.5 h)` is 0.5 from the line `u = 1` along its continued iso-line; the
    /// kernel's on-range slack, `1e-9` of the range's magnitude, admitted the excursion at the
    /// second and third and read the end's flat iso-line: near. At the end itself the foot is
    /// near. One rounding step past the end is near at `(0, 1)` and `(0, 1e-9)`, the excursion's
    /// shift (at most its length times the rate `2 / h` across) far inside the zone; at
    /// `(1e9, 1)` the step is `1.19e-7`, more than the on-range slack of the unit span: not near,
    /// the solved rates kept.
    #[test]
    fn a_foot_past_a_bounded_end_is_read_on_its_continued_iso_line() {
        use super::{kink_lines, near_kink};
        use scx_num::vector2d::Point2;
        use scx_nurbs_surface::ParamAxis;
        let zone = TOL;
        for (a, h, step_near) in [(0.0, 1.0, true), (1e9, 1.0, false), (0.0, 1e-9, true)] {
            let s = bounded_net(a, h);
            let lines = kink_lines(&s);
            assert_eq!(lines, vec![(ParamAxis::U, 1.0)], "a {a}, h {h}");
            let past = Point2::new(0.5, a + 1.5 * h);
            let gap = (s.point(Point2::new(1.0, past.y)) - s.point(past)).length();
            assert!(
                (gap - 0.5).abs() < 1e-6,
                "a {a}, h {h}: the line {gap} away"
            );
            assert!(
                !near_kink(&s, &lines, past, zone),
                "a {a}, h {h}: a foot half a span past read as near"
            );
            let end = a + h;
            assert!(
                near_kink(&s, &lines, Point2::new(0.5, end), zone),
                "a {a}, h {h}: at the end"
            );
            let step = Point2::new(0.5, end.next_up());
            assert_eq!(
                near_kink(&s, &lines, step, zone),
                step_near,
                "a {a}, h {h}: one rounding step past the end"
            );
        }
    }

    /// Row PF6113 (t2 1221zzOZ): a held chamfer's joint section against its face's corners.
    /// Two rails along x, 0.2 apart in y, over [0, 10]; each foot is matched to its own rail.
    #[test]
    fn a_joint_section_is_the_ends_only_where_both_feet_meet_their_rails_corners() {
        use super::{FaceRail, JointAtCorner, joint_at_corner};
        use scx_brep::FaceId;
        use scx_curve::{Curve2, Line2};
        use scx_num::vector2d::{Point2, Vec2};
        let rail = |y: f64| FaceRail {
            face: FaceId::from_raw(0),
            curve: Curve::Line(Line::new(Point3::new(0.0, y, 0.0), Vec3::X).unwrap()),
            over: Extent1d::new(0.0, 10.0).unwrap(),
            on_blend: Curve2::Line(Line2::new(Point2::new(0.0, y), Vec2::new(1.0, 0.0)).unwrap()),
            on_support: Curve2::Line(
                Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
            ),
            closed_form: true,
            bound: None,
            pole: false,
        };
        let rails = [rail(0.0), rail(0.2)];
        let near = 10.0 * TOL;
        let at = |x0: f64, x1: f64| {
            joint_at_corner(
                [Point3::new(x0, 0.0, 0.0), Point3::new(x1, 0.2, 0.0)],
                &rails,
                [Some(0), Some(1)],
                near,
            )
        };
        // true coincidence, at either end, and each foot just inside the cutoff
        assert_eq!(at(0.0, 0.0), JointAtCorner::AtEnd);
        assert_eq!(at(10.0, 10.0), JointAtCorner::AtEnd);
        assert_eq!(at(0.99 * near, 0.99 * near), JointAtCorner::AtEnd);
        // both feet just past the cutoff, and well inside the span: split there
        assert_eq!(at(1.01 * near, 1.01 * near), JointAtCorner::Apart);
        assert_eq!(at(5.0, 5.0), JointAtCorner::Apart);
        // one foot at its corner, its mate apart (either rail, either side of the cutoff)
        assert_eq!(at(0.0, 0.015), JointAtCorner::OneFoot);
        assert_eq!(at(0.015, 0.0), JointAtCorner::OneFoot);
        assert_eq!(at(0.99 * near, 1.01 * near), JointAtCorner::OneFoot);
        assert_eq!(at(10.0, 9.0), JointAtCorner::OneFoot);
        // each foot at a corner of a different end: neither section
        assert_eq!(at(0.0, 10.0), JointAtCorner::OneFoot);
        // the mate near the first rail's corner, not its own: neither
        assert_eq!(
            joint_at_corner(
                [Point3::ORIGIN, Point3::new(0.0, 1e-5, 0.0)],
                &rails,
                [Some(0), Some(1)],
                near
            ),
            JointAtCorner::OneFoot
        );
        // a foot's own rail not told, or the two feet on one rail: ambiguous
        let feet = [Point3::ORIGIN, Point3::new(0.0, 0.2, 0.0)];
        assert_eq!(
            joint_at_corner(feet, &rails, [Some(0), None], near),
            JointAtCorner::Ambiguous
        );
        assert_eq!(
            joint_at_corner(feet, &rails, [Some(1), Some(1)], near),
            JointAtCorner::Ambiguous
        );
        // a rail whose corners' reaches overlap: which end is not told
        let mut short = [rail(0.0), rail(0.2)];
        short[0].over = Extent1d::new(0.0, 1.5 * near).unwrap();
        assert_eq!(
            joint_at_corner(feet, &short, [Some(0), Some(1)], near),
            JointAtCorner::Ambiguous
        );
    }

    /// Row PF6113 (t2 1221zzQH, 1221zzQT): the turn between two pieces' affine normal fields
    /// along a ruling is bounded over the whole ruling, not read at stations, from normals built
    /// from the rows' data ([`ruling_normals`]). On a 1 mm ruling `D = z` a row's `S_u` of
    /// `(-n_y, n_x, 0)` has the normal `(n_x, n_y, 0)`. t2's narrow peak: the fields `(1, k w)`
    /// and `(a + (1 - a) w, k w)` (a = 1/1024, k = 5.5e-6) turn by at most 4.775e-6 at the
    /// ninths' stations `w = i/8` but by 5.167e-6 at `w = 1/33`, past a 5e-6 tolerance: the rib
    /// stays. A smooth join, and a turn of 1e-6 everywhere, clear it; a turn of 1e-5 does not.
    #[test]
    fn a_joints_turn_is_bounded_over_its_whole_ruling() {
        use super::{ruling_normals, turn_within};
        let (a, k) = (1.0 / 1024.0, 5.5e-6);
        let rows = [Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)];
        let su = |n: Vec3| Vec3::new(-n.y, n.x, n.z);
        let near_n = [Vec3::new(1.0, 0.0, 0.0), Vec3::new(1.0, k, 0.0)];
        let far_n = [Vec3::new(a, 0.0, 0.0), Vec3::new(1.0, k, 0.0)];
        let build = |n: [Vec3; 2]| ruling_normals(rows, n.map(su)).unwrap();
        let (near, far) = (build(near_n), build(far_n));
        assert_eq!(near.n, near_n);
        let allowed = 5e-6 / near.len;
        // the stations alone would clear it
        let at = |w: f64| {
            let (p, q) = (
                Vec3::new(1.0, k * w, 0.0),
                Vec3::new(a + (1.0 - a) * w, k * w, 0.0),
            );
            p.angle_between(q).unwrap()
        };
        assert!((0..=8).all(|i| at(f64::from(i) / 8.0) < allowed));
        assert!(at(1.0 / 33.0) > allowed);
        let mut budget = Budget::unlimited();
        assert!(!turn_within(near, far, allowed, &mut budget).unwrap());
        // a smooth join, and each field turned rigidly about the ruling
        assert!(turn_within(near, near, allowed, &mut budget).unwrap());
        let turned = |angle: f64| {
            let (c, s) = (scx_num::fmath::cos(angle), scx_num::fmath::sin(angle));
            build(near_n.map(|n| Vec3::new(c * n.x - s * n.y, s * n.x + c * n.y, n.z)))
        };
        assert!(turn_within(near, turned(1e-6), allowed, &mut budget).unwrap());
        assert!(!turn_within(near, turned(1e-5), allowed, &mut budget).unwrap());
        // opposed normals are no smooth join
        assert!(!turn_within(near, build(near_n.map(|n| n * -1.0)), allowed, &mut budget).unwrap());
    }

    /// Row PF6113 (t2 1221zzQT): a normal built from a ruling `D` and two pieces' `S_u` (`U`
    /// and `V`, the same at both rows) whose cross product cancels: the rounded normals turn
    /// within a 5e-6 mm tolerance over the ruling, or not at all, while the exact ones on the
    /// same data do not. The enclosures keep the rib; with no reach (the rounded normals taken
    /// as exact) the turn would be cleared.
    #[test]
    fn a_joints_turn_counts_the_rounding_of_its_normals() {
        use super::{RulingNormals, ruling_normals, turn_within};
        let mut budget = Budget::unlimited();
        let examples = [
            // exact turn times length 5.00000006938894e-6 mm, rounded 4.99999993061106e-6
            (
                Vec3::new(0.6, 0.8, 0.0),
                Vec3::new(0.6, 0.8, 0.000_159_999_993_253_111_56),
                Vec3::new(0.599_999_999, 0.8, 0.000_159_999_993_253_111_56),
            ),
            // the determinant 6.66133814775094e-17 lost: turn times length 1.33226762953e-5 mm
            (
                Vec3::new(1.2, 1.5, 0.0),
                Vec3::new(1.2, 1.5, 5e-12),
                Vec3::new(1.200_000_000_000_000_2, 1.500_000_000_000_000_2, 5e-12),
            ),
        ];
        for (d, u, v) in examples {
            let rows = [Vec3::new(0.0, 0.0, 0.0), d];
            let near = ruling_normals(rows, [u, u]).unwrap();
            let far = ruling_normals(rows, [v, v]).unwrap();
            let allowed = 5e-6 / near.len.max(far.len);
            assert!(!turn_within(near, far, allowed, &mut budget).unwrap());
            let bare = |e: RulingNormals| RulingNormals { r: 0.0, ..e };
            assert!(turn_within(bare(near), bare(far), allowed, &mut budget).unwrap());
        }
        // t2 1221zzRB: `U = (0, s, 0)`, `V = (-1e-5 s, s, 0)` on a 1 mm ruling turn by
        // atan(1e-5), twice the tolerance, at every scale `s`: kept at 1, and at 2^-266, where
        // the cross's square underflows, too
        let rows = [Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)];
        for (s, resolved) in [(1.0, true), (f64::from_bits((1023 - 266) << 52), false)] {
            let (u, v) = (Vec3::new(0.0, s, 0.0), Vec3::new(-1e-5 * s, s, 0.0));
            let near = ruling_normals(rows, [u, u]).unwrap();
            let far = ruling_normals(rows, [v, v]).unwrap();
            let allowed = 5e-6 / near.len.max(far.len) * (1.0 - 4.0 * f64::EPSILON);
            assert!(
                !turn_within(near, far, allowed, &mut budget).unwrap(),
                "s = {s:e}"
            );
            // a turn of half the tolerance clears where the scale is resolved, and only there
            let w = Vec3::new(-2.5e-6 * s, s, 0.0);
            let half = ruling_normals(rows, [w, w]).unwrap();
            let cleared = turn_within(near, half, allowed, &mut budget).unwrap();
            assert_eq!(cleared, resolved, "s = {s:e}");
        }
        // t2 1221zzRH: near `[U, V]`, far `[0.9 U, V]` (`V = (-0.01 s, s, 0)`) agree at the
        // ends but turn by 2.63e-4 midway, 52 times the tolerance: kept at every scale, at 8e153
        // where only a halving's sums overflow, and at 1e154 where the first middle one does
        for s in [1.0, 8e153, 1e154] {
            let (u, v) = (Vec3::new(0.0, s, 0.0), Vec3::new(-0.01 * s, s, 0.0));
            let near = ruling_normals(rows, [u, v]).unwrap();
            let far = ruling_normals(rows, [u * 0.9, v]).unwrap();
            let allowed = 5e-6 / near.len.max(far.len) * (1.0 - 4.0 * f64::EPSILON);
            assert!(
                !turn_within(near, far, allowed, &mut budget).unwrap(),
                "s = {s:e}"
            );
        }
    }

    /// Row PF6788: a net kept at the bisection floor has one basis for both its rails. A post
    /// of 5 and an arm of 3 crossing it, rounded 1, whose rails' closed forms stand 1.2e-7 and
    /// 2.0e-7 off under Sample and near 1e-10 under Prove; one rail is read on its face's offset, which needs the net's bound, so the
    /// face is sampled. The other's record holds its gap whether it is read first or second:
    /// read first, it had been stated 0.
    #[test]
    fn a_floor_net_s_closed_form_rail_records_its_gap_in_either_order() {
        use super::{Ctx, NetBy, NetFit};
        use scx_brep::Document;
        use scx_brep::op::PlainCx;
        use scx_num::cert::{Basis, Owed, Proofs};
        use scx_num::units::Length;
        use scx_surface::blend::Section;

        let mm = Length::from_mm;
        let doc = Document::default();
        let make = |at: Frame, r: f64, h: f64| {
            scx_make::cylinder(&at, mm(r), mm(h), &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        let low = Point3::new(0.0, 0.0, -10.0);
        let post = make(Frame::new(low, Vec3::Z, Vec3::X).unwrap(), 5.0, 20.0);
        let arm = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap();
        let body = scx_boolean::boolean(
            &post,
            &make(arm, 3.0, 14.0),
            scx_boolean::BooleanOp::Union,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let q = Point3::new(4.0, 3.0, 0.0);
        let edge = body
            .edges()
            .find(|e| {
                let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                (0..=64)
                    .map(|i| interval.min() + interval.length() * f64::from(i) / 64.0)
                    .any(|t| (curve.point(t) - q).length() < 0.2)
            })
            .unwrap()
            .id();
        let res = doc.resolution();
        let tol = res.approx().mm();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let ask = crate::BlendAsk {
                edges: vec![edge],
                size: crate::Size::Radius(mm(1.0)),
                section: Section::Circle,
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let plan =
                crate::plan::plan_under(&body, &[ask], mm(tol), &mut budget, &stop, proofs.into())
                    .unwrap();
            let traced = &plan.chains()[0].trace().unwrap().runs()[0];
            for bounded in 0..2_usize {
                let mut swapped = [None; 2];
                swapped[bounded] = Some(0.0);
                let run = traced.clone().with_swapped(swapped);
                let ts = run.spans().iter().flat_map(scx_surface::blend::RailSpan::t);
                let (lo, hi) = ts.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), t| {
                    (a.min(t), b.max(t))
                });
                let along = Extent1d::new(lo, hi).unwrap();
                let ctx = Ctx {
                    body: &body,
                    run: &run,
                    busy: &[],
                    crossed: [false; 2],
                    mixed: [false; 2],
                    gone: [None; 2],
                    fills: true,
                    blend: run.blend(),
                    tol,
                    fit: NetFit::Exact,
                    net: NetBy::Fit,
                    proofs,
                    res,
                    stop: &stop,
                };
                let mut n = ctx
                    .shared_net(along, along, along.mid(), &mut budget, &stop)
                    .unwrap();
                (n.net_bound, n.sampled, n.floor) = (None, None, Some(tol));
                let got = ctx.net_rails(&n, [along; 2], &mut budget).unwrap();
                let floor = Basis::Sampled {
                    owed: Owed::NetSpanFloor,
                };
                assert_eq!(got.sampled, Some(floor), "{proofs:?}, {bounded}");
                let rail = &got.rails[1 - bounded];
                assert!(rail.closed_form(), "{proofs:?}, {bounded}");
                let surface = body.face(rail.face()).unwrap().surface();
                let far = (0..=997_u32)
                    .map(|i| lo + (hi - lo) * f64::from(i) / 997.0)
                    .map(|t| {
                        let on = surface.point(rail.on_support().point(t));
                        (on - rail.curve().point(t)).length()
                    })
                    .fold(0.0, f64::max);
                let b = rail.bound().unwrap();
                // a proved net is the finer: 1e-10 off, where rounding is under 1e-13
                let shows = if matches!(proofs, Proofs::Prove) {
                    1e-11
                } else {
                    1e-8
                };
                assert!(
                    far > shows,
                    "{proofs:?}, {bounded}: {far:e} off tests nothing"
                );
                assert!(
                    far <= b,
                    "{proofs:?}, {bounded}: {far:e} off, {b:e} recorded"
                );
                // no rail needs the net's bound: both closed forms, on a net not sampled
                let run = traced.clone().with_swapped([None; 2]);
                let free = Ctx { run: &run, ..ctx };
                let got = free.net_rails(&n, [along; 2], &mut budget).unwrap();
                assert_eq!(got.sampled, None);
                assert_eq!(got.rails.map(|r| r.bound()), [Some(0.0); 2]);
            }
        }
    }

    /// Row PF6348: one face cut past its low `u` side by one rib and past its high `v` side by
    /// another, each cut outside the other rib's box, in either order. The face's box holds
    /// both cuts (the later box alone, the pin's, leaves the first out), and each cut, made on
    /// the surface continued to its own rib's box, is within what its rib owes of the surface
    /// the face takes on.
    #[test]
    fn a_face_grown_past_two_sides_holds_the_cuts_of_both() {
        let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for i in 0..3_u8 {
            for j in 0..3_u8 {
                let (x, y) = (f64::from(i), f64::from(j));
                points.push([7.0 * x, 5.0 * y + 0.3 * x, 0.7 * x * x - 0.9 * y * y]);
                weights.push([1.0, 0.9, 1.1][usize::from(i)] * [1.0, 0.95, 1.05][usize::from(j)]);
            }
        }
        let own = Surface::Nurbs(std::sync::Arc::new(
            scx_nurbs_surface::NurbsSurface::new(
                knots(),
                knots(),
                scx_nurbs_surface::Net::new(3, 3, points).unwrap(),
                Some(scx_nurbs_surface::Net::new(3, 3, weights).unwrap()),
            )
            .unwrap(),
        ));
        let holds = |e: Extent2d, p: Point2| {
            e.x_interval().contains_value(p.x, 0.0) && e.y_interval().contains_value(p.y, 0.0)
        };
        let ribs = [
            (
                Extent2d::from_bounds(-0.3, 0.0, 1.0, 1.0).unwrap(),
                Point2::new(-0.2, 0.4),
            ),
            (
                Extent2d::from_bounds(0.0, 0.0, 1.0, 1.35).unwrap(),
                Point2::new(0.6, 1.3),
            ),
        ];
        for order in [[0, 1], [1, 0]] {
            let mut had = None;
            for k in order {
                had = grown_box(ribs[k].0, had).or(had);
            }
            let to = had.unwrap();
            assert_eq!(to, Extent2d::from_bounds(-0.3, 0.0, 1.0, 1.35).unwrap());
            assert!(!holds(ribs[order[1]].0, ribs[order[0]].1));
            let installed = scx_surface::extend_ruling(&own, to).unwrap().0;
            for (over, at) in ribs {
                assert!(holds(to, at), "{at:?}");
                let made = scx_surface::extend_ruling(&own, over).unwrap().0;
                let grown = Grown {
                    over,
                    on_own: false,
                    run_on: false,
                    straight: false,
                };
                let owed = grown.owed(&own, to, None);
                // the two continuations' own bounds, neither of them 0 or missing
                let parts = [over, to].map(|b| scx_surface::extended_within(&own, b).unwrap());
                assert!(parts.iter().all(|&p| p > 0.0), "{parts:?}");
                assert_eq!(owed, round_up(parts[0] + parts[1]));
                let gap = made.point(at).distance(installed.point(at));
                assert!(gap <= owed, "{at:?}: {gap:e} over {owed:e}");
                // over the cut alone it owes less, and holds the gap there (row PF9615)
                let there = Extent2d::from_bounds(at.x, at.y, at.x, at.y).unwrap();
                let less = grown.owed(&own, to, Some(there));
                assert!(gap <= less && less < owed, "{gap:e} {less:e} {owed:e}");
                assert_eq!(grown_box(over, had), None);
            }
        }
    }

    /// A net with straight rulings is run on along them as itself (row PF7972), so it is off its
    /// own by rounding on the old domain too, where [`scx_surface::extend`] keeps its points. What a cut
    /// owes over its own part holds that rounding, and lets go only of what the net is off by
    /// farther out across the rulings.
    /// A cut made on a wall run on by its own end pieces has no bound on a face that went on along its
    /// tangents, nor the other way round, where it runs past the old face; within it, it has (#4193).
    #[test]
    fn a_cut_made_on_the_other_run_on_is_held_on_the_old_face_alone() {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [0.0, 1.0, 2.0].map(|x: f64| [[x, x * x, 0.0], [x, x * x, 3.0]]);
        let net = scx_nurbs_surface::Net::new(3, 2, points.concat()).unwrap();
        let own = scx_nurbs_surface::NurbsSurface::new(knots, line, net, None).unwrap();
        let own = Surface::Nurbs(std::sync::Arc::new(own));
        let at = |x0, y0, x1, y1| Extent2d::from_bounds(x0, y0, x1, y1).unwrap();
        for straight in [false, true] {
            let cut = Grown {
                over: at(0.0, 0.0, 1.5, 1.0),
                on_own: false,
                run_on: false,
                straight,
            };
            let (past, inside) = (at(0.9, 0.2, 1.2, 0.4), at(0.9, 0.2, 1.0, 0.4));
            assert!(cut.parts(&own, !straight, past));
            assert!(!cut.parts(&own, !straight, inside));
            assert!(!cut.parts(&own, straight, past));
        }
    }

    #[test]
    fn a_net_run_on_along_its_rulings_owes_their_rounding_everywhere() {
        let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let bow = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![
            [0.1, 0.2, 0.3],
            [5.3, 0.7, 1.1],
            [10.7, 0.4, 0.9],
            [0.3, 7.1, 0.6],
            [5.9, 7.7, 1.3],
            [11.1, 7.3, 0.2],
        ];
        let net = scx_nurbs_surface::Net::new(2, 3, points).unwrap();
        let own = scx_nurbs_surface::NurbsSurface::new(line, bow, net, None).unwrap();
        assert!(own.ruling_pairs().is_some());
        let own = Surface::Nurbs(std::sync::Arc::new(own));
        let at = |x0, y0, x1, y1| Extent2d::from_bounds(x0, y0, x1, y1).unwrap();
        let old = at(0.0, 0.0, 1.0, 1.0);
        let grown = |over| Grown {
            over,
            on_own: false,
            run_on: false,
            straight: false,
        };
        // along the rulings alone: the same everywhere
        let (over, to) = (at(-0.3, 0.0, 1.0, 1.0), at(-0.3, 0.0, 1.7, 1.0));
        let owed = grown(over).owed(&own, to, None);
        assert!(owed > 0.0 && owed < 1e-12, "{owed:e}");
        assert_eq!(grown(over).owed(&own, to, Some(old)), owed);
        // across them too, far: less over the part, still something on the old domain, and the gap
        // of the two continuations held
        let (over, to) = (at(-0.3, 0.0, 1.0, 9.0), at(-0.3, 0.0, 1.7, 14.0));
        let owed = grown(over).owed(&own, to, None);
        assert!(grown(over).owed(&own, to, Some(old)) > 0.0);
        let [made, installed] = [over, to].map(|b| scx_surface::extend_ruling(&own, b).unwrap().0);
        for p in [[0.5, 0.5], [-0.2, 0.3], [0.7, 1.01], [-0.3, 1.2]] {
            let there = at(p[0], p[1], p[0], p[1]);
            let less = grown(over).owed(&own, to, Some(there));
            let p = Point2::new(p[0], p[1]);
            let gap = made.point(p).distance(installed.point(p));
            assert!(
                gap <= less && less < owed,
                "{p:?}: {gap:e} {less:e} {owed:e}"
            );
        }
    }
}

#[cfg(test)]
mod far_tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;

    const R: f64 = 3.0;

    /// A 40 x 10 x 20 block with one 20 x 2 x 20 on it, every face a net: the riser's side edge
    /// on the front face is 2 long, so a round of 3 along the top front edge runs past it. The
    /// plan of that round, its edge's end on the riser and the riser.
    fn step() -> (Brep, Plan, VertexId, FaceId) {
        let doc = Document::default();
        let mm = Length::from_mm;
        let block = |y: f64, size: [f64; 3]| {
            let at = Frame::new(Point3::new(0.0, y, 0.0), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, size.map(mm), &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        let b = scx_boolean::boolean(
            &block(0.0, [40.0, 10.0, 20.0]),
            &block(10.0, [20.0, 2.0, 20.0]),
            scx_boolean::BooleanOp::Union,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let mut faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        faces.sort_unstable();
        let b = scx_bodyq::nurbs_twin_of(&b, &faces).unwrap().body;
        let v = |p: Point3| {
            b.vertices()
                .find(|v| (v.point() - p).length() < 1e-8)
                .unwrap()
                .id()
        };
        let ends = [
            v(Point3::new(0.0, 12.0, 0.0)),
            v(Point3::new(20.0, 12.0, 0.0)),
        ];
        let edge = b
            .edges()
            .find(|e| ends.iter().all(|v| e.ends().contains(v)));
        let ask = crate::BlendAsk {
            edges: vec![edge.unwrap().id()],
            size: crate::Size::Radius(mm(R)),
            section: Section::Circle,
        };
        let tol = mm(doc.resolution().approx().mm());
        let plan = crate::plan(&b, &[ask], tol, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let run = &plan.chains()[0].trace().unwrap().runs()[0];
        let riser = end_face(&b, &plan, ends[1], run.faces()).unwrap();
        (b, plan, ends[1], riser)
    }

    /// Two rails of one end past their side edges' far ends: only one can be a spoke (row
    /// `BL35s`), and the second is told as itself, never as a rail that crosses nothing, which
    /// may turn back (row `PF7332`).
    #[test]
    fn a_second_far_crossing_at_one_end_is_not_told_as_no_crossing() {
        let (b, plan, v, f) = step();
        let run = &plan.chains()[0].trace().unwrap().runs()[0];
        let first = crate::runout::SpokeAt {
            rail: 1,
            edge: run.lead(),
            far: v,
            across: run.lead(),
            along: run.lead(),
            beyond: f,
            end: Point3::ORIGIN,
        };
        let far = || Err(crate::runout::Missed::PastFar(0.0));
        let got = spoke_or(&b, run, (0, f, v), 1e-5, far(), Some(&mut Some(first)));
        assert!(
            !matches!(got, Err(crate::runout::Missed::NoCrossing)),
            "{got:?}"
        );
    }

    /// The turned-back rail's foot on its net is searched on the caller's budget: none left is
    /// told as itself, not as an end that does not turn back.
    #[test]
    fn a_turned_back_rail_s_foot_is_charged_to_the_caller() {
        let (b, plan, v, f) = step();
        let run = &plan.chains()[0].trace().unwrap().runs()[0];
        let tol = Document::default().resolution().approx().mm();
        let (mut all, stop) = (Budget::unlimited(), Stop::new());
        let planes = crate::turned_back::planes_at(&b, run, f, tol, &mut all, &stop).unwrap();
        let others = plan.corner(v).unwrap().others();
        let read = |budget: &mut Budget| {
            crate::turned_back::turned_back(&b, run, v, f, others, &planes, tol, budget, &stop)
        };
        assert!(read(&mut all).unwrap().is_some());
        let short = read(&mut Budget::new(0));
        assert!(matches!(short, Err(crate::flat::Halt::Exhausted(_))));
    }

    /// t2 1245C: a held chamfer about a hole's rim is one section turned about the hole's axis only
    /// where every face its length runs over is: the plate rolled off a coaxial ring is, one rolled
    /// off a cylinder beside the axis is not, first or earlier in the chain, nor one whose axis leans.
    #[test]
    fn a_chamfer_off_a_face_beside_the_axis_is_no_revolution() {
        use scx_surface::blend::{Blend, RolledOff, Section, Side, Size, Support};
        use scx_surface::{Cylinder, Plane};
        use std::sync::Arc;
        let mm = Length::from_mm;
        let bar = |x: f64, lean: f64, r: f64| {
            let axis = Vec3::new(lean, 0.0, 1.0);
            let at = Frame::new(Point3::new(x, 0.0, 0.0), axis, Vec3::Y).unwrap();
            Surface::Cylinder(Cylinder::new(at, mm(r), Sense::Forward).unwrap())
        };
        let rim = Circle::new(Frame::WORLD, mm(5.0), Sense::Forward).unwrap();
        let off = |face: Surface, before: Option<RolledOff>| RolledOff {
            surface: Arc::new(face),
            seam: Curve::Circle(Circle::new(Frame::WORLD, mm(5.2), Sense::Forward).unwrap()),
            span: [0.0, 1.0],
            seed: Point2::new(0.0, 0.0),
            on: [None; 2],
            fin: Sense::Forward,
            vertex: None,
            before: before.map(Arc::new),
        };
        let revolves = |lead: Option<RolledOff>, wall: Surface| {
            let rail =
                Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
            let plate = Surface::Plane(Plane::new(Frame::WORLD));
            let plate = Support::new(Arc::new(plate), Side::Front, rail.clone());
            let plate = match lead {
                Some(lead) => plate.led_by(lead),
                None => plate,
            };
            let blend = Blend::new(
                [plate, Support::new(Arc::new(wall), Side::Front, rail)],
                Curve::Circle(rim),
                Size::Chords([mm(1.0); 2]),
                Section::Chord,
            );
            held_revolution(&blend.unwrap(), 1e-5)
        };
        let hole = || bar(0.0, 0.0, 5.0);
        let (ring, beside) = (off(bar(0.0, 0.0, 5.2), None), off(bar(0.5, 0.0, 5.2), None));
        assert!(revolves(None, hole()));
        assert!(revolves(Some(ring.clone()), hole()));
        assert!(!revolves(Some(beside.clone()), hole()));
        assert!(!revolves(
            Some(off(bar(0.0, 0.0, 5.2), Some(beside))),
            hole()
        ));
        assert!(revolves(Some(off(bar(0.0, 0.0, 5.2), Some(ring))), hole()));
        assert!(!revolves(None, bar(0.0, 1e-4, 5.0)));
    }
}

#[cfg(test)]
mod walk_tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    const T: f64 = 0.54;
    const REACH: f64 = 1e-5;

    /// The sheet `(x(t), v, z(t))`, `x = t + a t^2 (1 - 2t/3)` with `x(0.54) = 1.5` and
    /// `z = 5 t^2 (t - 0.54) (t - 1.5)` (t2 1299C), over `t` in `on`, one Bezier piece on `[0, 1]`,
    /// its axes exchanged where `swap`. `x(1.5) = 1.5` too: carried on, it comes to `(1.5, v, 0)` twice.
    fn sheet(on: [f64; 2], swap: bool) -> Surface {
        let a = 1.5 / (T * T);
        let x = [0.0, 1.0, a, -2.0 * a / 3.0, 0.0];
        let z = [0.0, 0.0, 7.5 * T, -5.0 * (T + 1.5), 5.0];
        let mut rows = Vec::new();
        for i in 0..5_usize {
            // the blossom of each power at `4 - i` times one end and `i` times the other
            let mut e = [1.0, 0.0, 0.0, 0.0, 0.0];
            for k in 0..4 {
                let s = if k < 4 - i { on[0] } else { on[1] };
                for m in (1..5).rev() {
                    e[m] += s * e[m - 1];
                }
            }
            let at = |c: [f64; 5]| -> f64 {
                (0..5)
                    .map(|k| c[k] * e[k] / [1.0, 4.0, 6.0, 4.0, 1.0][k])
                    .sum()
            };
            rows.push([at(x), at(z)]);
        }
        let ends = |p: usize| {
            let t = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
            KnotVector::new(p, t).unwrap()
        };
        let p = |i: usize, v: usize| [rows[i][0], [0.0, 1.0][v], rows[i][1]];
        let net = if swap {
            let points = (0..2).flat_map(|v| (0..5).map(move |i| (i, v)));
            let net = Net::new(2, 5, points.map(|(i, v)| p(i, v)).collect()).unwrap();
            NurbsSurface::new(ends(1), ends(4), net, None)
        } else {
            let points = (0..5).flat_map(|i| (0..2).map(move |v| (i, v)));
            let net = Net::new(5, 2, points.map(|(i, v)| p(i, v)).collect()).unwrap();
            NurbsSurface::new(ends(4), ends(1), net, None)
        };
        Surface::Nurbs(Arc::new(net.unwrap()))
    }

    /// The walk from the end of the face over the whole sheet.
    fn walk(fs: &Surface, from: Point3, q: Point3) -> Option<[Point2; 2]> {
        walk_off(fs, [0.0, 1.0], from, q)
    }

    /// The walk from the end of the face over `on` of the sheet, along both axes.
    fn walk_off(fs: &Surface, on: [f64; 2], from: Point3, q: Point3) -> Option<[Point2; 2]> {
        let face = Extent2d::from_bounds(on[0], on[0], on[1], on[1]).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        walked(fs, || Some(face), from, q, REACH, &mut budget, &stop).unwrap()
    }

    /// A net often runs on a little past its face. The way out over that is the way where the face ends at
    /// the vertex, and is not where the face goes on past it.
    #[test]
    fn a_walk_off_the_face_goes_over_what_the_net_has_left() {
        let h = 0.05;
        let far = |t: f64| (t + h) / h;
        let fs = sheet([-h, 0.0], false);
        let end = far(-0.2 * h);
        let from = fs.point(Point2::new(end, 0.0));
        let q = fs.point(Point2::new(far(0.05), 0.0));
        let [_, foot] = walk_off(&fs, [0.0, end], from, q).unwrap();
        assert!((foot.x - far(0.05)).abs() < 1e-3, "{foot:?}");
        assert_eq!(walk(&fs, from, q), None);
    }

    /// t2 1299C: `(1.5, 0, 0)` is on the sheet at `t = 0.54`, and on the sheet carried on past its far end at
    /// `t = 1.5`, where one step of the walk from `(0, 0, 0)` lands. The walk starts into the sheet and
    /// leaves it over the end across, so the foot on the sheet stands, whichever axis the sheet runs along.
    #[test]
    fn a_walk_over_the_sheet_and_out_across_it_is_no_way() {
        let q = Point3::new(1.5, 0.0, 0.0);
        for swap in [false, true] {
            let fs = sheet([0.0, 1.0], swap);
            let far = if swap {
                Point2::new(0.0, 1.5)
            } else {
                Point2::new(1.5, 0.0)
            };
            assert!((fs.point(far) - q).length() < 1e-12);
            assert_eq!(walk(&fs, Point3::ORIGIN, q), None, "swap {swap}");
        }
    }

    /// The same curve, the sheet's end at the start of it: the way to `(1.5, 0, 0)` is past the sheet's own
    /// end there, but the step lands on the second foot, the first passed. It is not taken. A place
    /// before the curve turns back is.
    #[test]
    fn a_walk_that_passes_a_foot_carried_on_is_no_way() {
        let h = 0.05;
        let far = |t: f64| (t + h) / h;
        for swap in [false, true] {
            let fs = sheet([-h, 0.0], swap);
            let on = |t: f64| {
                if swap {
                    Point2::new(0.0, far(t))
                } else {
                    Point2::new(far(t), 0.0)
                }
            };
            let q = Point3::new(1.5, 0.0, 0.0);
            for t in [T, 1.5] {
                assert!((fs.point(on(t)) - q).length() < 1e-9, "{t}");
            }
            if let Some([_, end]) = walk(&fs, Point3::ORIGIN, q) {
                assert!((fs.point(end) - q).length() <= REACH);
                assert!((end - on(T)).length() < 1e-3, "swap {swap}: {end:?}");
            }
            let q = fs.point(on(0.1));
            let [_, end] = walk(&fs, Point3::ORIGIN, q).unwrap();
            assert!((end - on(0.1)).length() < 1e-3, "swap {swap}: {end:?}");
        }
    }

    /// t2 1302W: `(x(u), v, z(u))` on the knots `-2`, `0` and `h / 2`, `h = 2^-56`, the face over `[-2, -1]`.
    /// Carried on, it holds `(6, 0, 0)` at `h` and at `4 h`, and is at `(9, 0, -1)` between. The walk
    /// lands on the second, and `4 h + 1` rounds to 1: the way from `-1` has to be read to `4 h` itself.
    #[test]
    fn a_way_is_read_to_its_end_past_a_short_last_span() {
        let h = f64::EPSILON / 16.0;
        let first = (0..5).map(|i| {
            let i = f64::from(i);
            [-8.0 + 5.0 * i - 8.0 * i * (i - 1.0) / 12.0, 0.0]
        });
        let last = (1..5).map(|j| {
            let j = f64::from(j);
            let a = j * (j - 1.0) / 12.0;
            let b = a * (j - 2.0) / 2.0;
            let c = b * (j - 3.0);
            [
                4.0 + j / 16.0 + a / 2.0 - b / 16.0,
                (a - 0.625 * b + c / 16.0) / 8.0,
            ]
        });
        let rows: Vec<[f64; 2]> = first.chain(last).collect();
        let along = [vec![-2.0; 5], vec![0.0; 4], vec![h / 2.0; 5]].concat();
        let along = || KnotVector::new(4, along.clone()).unwrap();
        let across = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let p = |i: usize, v: usize| [rows[i][0], [0.0, 1.0][v], rows[i][1]];
        let q = Point3::new(6.0, 0.0, 0.0);
        let mut ways = Vec::new();
        for swap in [false, true] {
            let at = |u: f64, v: f64| {
                if swap {
                    Point2::new(v, u)
                } else {
                    Point2::new(u, v)
                }
            };
            let net = if swap {
                let points = (0..2).flat_map(|v| (0..9).map(move |i| (i, v)));
                let net = Net::new(2, 9, points.map(|(i, v)| p(i, v)).collect()).unwrap();
                NurbsSurface::new(across(), along(), net, None)
            } else {
                let points = (0..9).flat_map(|i| (0..2).map(move |v| (i, v)));
                let net = Net::new(9, 2, points.map(|(i, v)| p(i, v)).collect()).unwrap();
                NurbsSurface::new(along(), across(), net, None)
            };
            let fs = Surface::Nurbs(Arc::new(net.unwrap()));
            for (u, to) in [
                (-1.0, Point3::ORIGIN),
                (h, q),
                (2.0 * h, Point3::new(9.0, 0.0, -1.0)),
                (4.0 * h, q),
            ] {
                assert!((fs.point(at(u, 0.0)) - to).length() < 1e-9, "{u}");
            }
            let face = Extent2d::hull([at(-2.0, 0.0), at(-1.0, 1.0)]);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let way = walked(&fs, || face, Point3::ORIGIN, q, REACH, &mut budget, &stop);
            ways.push(way.unwrap());
        }
        assert_eq!(ways, [None, None], "along u, along v");
    }
}

/// [`CutPiece::closed_at`] alone (row PF9039).
#[cfg(test)]
mod closed_at_tests {
    use super::CutPiece;
    use scx_curve::{Curve, Curve2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Basis, Debts, Owed};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Length, Resolution};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{Approach, KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    use scx_ssi::general::CurveBound;
    use scx_surface::{Cylinder, Extrusion, Plane, Procedural, Surface};
    use std::sync::Arc;

    const TOL: f64 = 1e-5;

    /// A traced cut: `flat`, on the plane z = 0 itself, and its image on the wall.
    fn traced(flat: &NurbsCurve<2>, on_wall: NurbsCurve<2>, bound: f64) -> CutPiece {
        let points = flat.points().iter().map(|[x, y]| [*x, *y, 0.0]).collect();
        let curve = NurbsCurve::new(flat.knot_vector().clone(), points, None).unwrap();
        let owed = Basis::Sampled {
            owed: Owed::ScxRetry,
        };
        CutPiece {
            curve: Curve::Nurbs(Arc::new(curve)),
            traced: Some([
                Curve2::Nurbs(Arc::new(on_wall)),
                Curve2::Nurbs(Arc::new(flat.clone())),
            ]),
            loose: false,
            traced_bound: Some((
                CurveBound::ToIntersection(Length::from_mm(bound)),
                Debts::of(owed),
            )),
            decided: Some(Basis::Decided {
                owed: Owed::MarchCert,
            }),
            stands: Some(Length::from_mm(bound)),
            walls: None,
        }
    }

    fn ground() -> Surface {
        Surface::Plane(Plane::new(
            Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        ))
    }

    fn moved(piece: CutPiece, over: [f64; 2], wall: &Surface) -> Option<(CutPiece, Extent1d)> {
        let over = Extent1d::new(over[0], over[1]).unwrap();
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let surfaces = [wall, &ground()];
        let made = piece.closed_at(over, surfaces, TOL, Resolution::DEFAULT, budget, &stop);
        made.unwrap_or_else(|_| panic!("spent"))
    }

    /// How far, at most, the pcurves of `piece` read off its curve over `arc`, both feet and the
    /// joint `at` among the places.
    fn reads_off(piece: &CutPiece, arc: Extent1d, at: f64, wall: &Surface) -> f64 {
        let [on_wall, on_plane] = piece.traced.as_ref().unwrap();
        let steps = (0..=4000).map(|k| arc.min() + arc.length() * f64::from(k) / 4000.0);
        steps
            .chain([arc.max(), at])
            .flat_map(|t| {
                let p = piece.curve.point(t);
                [
                    p.distance(wall.point(on_wall.point(t))),
                    p.distance(ground().point(on_plane.point(t))),
                ]
            })
            .fold(0.0, f64::max)
    }

    /// The cut of the unit cylinder by z = 0 over one turn and `past` more of the cylinder's `u`,
    /// as a trace stores it: cubics on 256 spans, whose last point is their first where `past` is
    /// zero, the cylinder's image one line. Its bounds are what its images read off it.
    fn circle_cut(past: f64) -> (CutPiece, Surface) {
        let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let wall = Cylinder::new(up, Length::from_mm(1.0), Sense::Forward).unwrap();
        let wall = Surface::Cylinder(wall);
        let end = wall.domain().u.period().unwrap() + past;
        let at = |k: i32, side: Approach| {
            let uv = Point2::new(end * f64::from(k) / 256.0, 0.0);
            let (p, d) = (
                wall.point(uv),
                wall.jet::<1>(uv, [side; 2]).get(1, 0).unwrap(),
            );
            let third = d * (end / 768.0);
            ([p.x, p.y], [third.x, third.y])
        };
        let (mut points, mut knots) = (vec![at(0, Approach::Above).0], vec![0.0; 4]);
        for k in 0..256 {
            let (a, da) = at(k, Approach::Above);
            let (b, db) = at(k + 1, Approach::Below);
            points.push([a[0] + da[0], a[1] + da[1]]);
            points.push([b[0] - db[0], b[1] - db[1]]);
            points.push(b);
            knots.extend([end * f64::from(k + 1) / 256.0; 3]);
        }
        knots.push(end);
        if past == 0.0 {
            *points.last_mut().unwrap() = points[0];
        }
        let flat = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
        let line = KnotVector::new(1, vec![0.0, 0.0, end, end]).unwrap();
        let line = NurbsCurve::new(line, vec![[0.0, 0.0], [end, 0.0]], None).unwrap();
        let piece = traced(&flat, line.clone(), 0.0);
        let bound = 1.1 * reads_off(&piece, Extent1d::new(0.0, end).unwrap(), end, &wall);
        assert!(bound < 1e-7, "{bound}");
        (traced(&flat, line, bound), wall)
    }

    /// Row `PF9039`: a cut round a cylinder that closes on one point is moved past its closing
    /// point by the wall's period, on both images, its bounds enclosed anew and as near.
    #[test]
    fn a_cut_round_a_periodic_wall_closes_elsewhere_with_bounds_that_hold() {
        let (piece, wall) = circle_cut(0.0);
        let turn = wall.domain().u.period().unwrap();
        let (_, owed) = piece.traced_bound.unwrap();
        let (piece, arc) = moved(piece, [1.0, 5.0], &wall).unwrap();
        assert_eq!((arc.min(), arc.max()), (5.0, 1.0 + turn));
        let feet = [(arc.min(), 5.0), (arc.max(), 1.0)];
        for (t, u) in feet {
            let foot = wall.point(Point2::new(u, 0.0));
            assert!(piece.curve.point(t).distance(foot) < 1e-7);
        }
        let (off, stands) = (reads_off(&piece, arc, turn, &wall), piece.stands.unwrap());
        assert!(
            off <= stands.mm() && stands.mm() <= off + 1e-7,
            "{off} {stands:?}"
        );
        let bound = CurveBound::ToSurfaces(stands);
        assert_eq!(piece.traced_bound, Some((bound, owed)));
    }

    /// Row `PF9039`: ends 8e-6 of the turn apart are joined in their middle, the curve over its
    /// last span and the wall's image over all of it, so the two part by more than the trace's
    /// bound: the bounds recorded hold of what was joined, and what the trace owes stays. Ends
    /// further apart than the tolerance are not joined.
    #[test]
    fn a_cut_whose_ends_are_moved_together_records_bounds_that_hold() {
        let (piece, wall) = circle_cut(8e-6);
        let ((_, owed), decided) = (piece.traced_bound.unwrap(), piece.decided);
        let (piece, arc) = moved(piece, [1.0, 5.0], &wall).unwrap();
        let joint = wall.domain().u.period().unwrap() + 8e-6;
        let off = reads_off(&piece, arc, joint, &wall);
        assert!(off > 1e-6, "{off}");
        let stands = piece.stands.unwrap().mm();
        assert!(off <= stands && stands <= off + 1e-7, "{off} {stands}");
        let (bound, still) = piece.traced_bound.unwrap();
        assert_eq!(bound, CurveBound::ToSurfaces(piece.stands.unwrap()));
        assert_eq!((still, piece.decided), (owed, decided));

        let (piece, wall) = circle_cut(3e-5);
        assert!(moved(piece, [1.0, 5.0], &wall).is_none());
    }

    /// Row `PF9039`, t2's control: a wall whose chart is bounded, closed in space along a seam.
    /// Its two ends of the cut are one point and a whole chart apart: joined in their middle, the
    /// wall's image ran 0.75 off the cut. The cut is not joined there.
    #[test]
    fn a_cut_is_not_joined_across_a_seam_that_is_no_period() {
        let knots = KnotVector::new(4, [[0.0; 5], [1.0; 5]].concat()).unwrap();
        let points = vec![[0.0, 0.0], [1.0, 0.0], [0.0, 2.0], [-1.0, 0.0], [0.0, 0.0]];
        let flat = NurbsCurve::new(knots, points, None).unwrap();
        let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let line = NurbsCurve::new(line, vec![[0.0, 0.0], [1.0, 0.0]], None).unwrap();
        let piece = traced(&flat, line, 1e-9);
        let over = |a, b| Extent1d::new(a, b).unwrap();
        let wall = Extrusion::new(&piece.curve, over(0.0, 1.0), Vec3::Z, over(-1.0, 1.0)).unwrap();
        let wall = Surface::Procedural(Arc::new(Procedural::new(wall).unwrap()));
        assert_eq!(wall.domain().u.period(), None);
        assert!(reads_off(&piece, over(0.0, 1.0), 0.5, &wall) < 1e-12);
        assert!(moved(piece, [0.125, 0.875], &wall).is_none());
    }

    /// The degree one curve through `points` at the parameters `at`.
    fn line_through<const N: usize>(at: &[f64], points: &[[f64; N]]) -> NurbsCurve<N> {
        NurbsCurve::new(clamped(at), points.to_vec(), None).unwrap()
    }

    fn clamped(at: &[f64]) -> KnotVector {
        let (first, last) = (at[0], at[at.len() - 1]);
        KnotVector::new(1, [&[first], at, &[last]].concat()).unwrap()
    }

    /// The wall over the closed profile `points` at the parameters `at`, z from -1 to 1 over
    /// [0, 1], periodic round the profile.
    fn round_wall(at: &[f64], points: &[[f64; 2]]) -> Surface {
        let net = points
            .iter()
            .flat_map(|[x, y]| [[*x, *y, -1.0], [*x, *y, 1.0]]);
        let net = Net::new(points.len(), 2, net.collect()).unwrap();
        let wall = NurbsSurface::new(clamped(at), clamped(&[0.0, 1.0]), net, None).unwrap();
        Surface::Nurbs(Arc::new(wall.with_period(ParamAxis::U).unwrap()))
    }

    /// Row `PF9039`, t2's controls: a wall with a span of 2^-42 in its chart, across which it goes
    /// 1 on, and a cut whose ends are one point. A turn on, the span is a rounding shorter: in the
    /// first cut a control point of the wall's image, in the second a knot of the curve, so the
    /// two part by 4.9e-4 though no end moved. Neither is taken with the bound it had.
    #[test]
    fn a_cut_a_rounding_of_the_turn_takes_off_the_wall_is_not_joined() {
        let v = 0.125 + fmath::powi(2.0, -42) + fmath::powi(2.0, -53);
        let at = |v: f64| [0.0, 0.125, v, 0.5, 0.75, 0.875, 1.0];
        let points = [
            [0.0, 0.0],
            [1.0, 0.0],
            [2.0, 0.0],
            [2.0, 1.0],
            [-1.0, 1.0],
            [-1.0, 0.0],
            [0.0, 0.0],
        ];
        let wall = round_wall(&at(v), &points);
        let on = line_through(&at(0.25), &at(v).map(|u| [u, 0.5]));
        let control = traced(&line_through(&at(0.25), &points), on, 1e-9);
        let on = line_through(&[0.0, 1.0], &[[0.0, 0.5], [1.0, 0.5]]);
        let knot = traced(&line_through(&at(v), &points), on, 1e-9);
        for (piece, over, place) in [(control, [0.25, 0.75], 0.25), (knot, [0.375, 0.625], v)] {
            let read = |piece: &CutPiece, t: f64| {
                let [on_wall, _] = piece.traced.as_ref().unwrap();
                piece.curve.point(t).distance(wall.point(on_wall.point(t)))
            };
            assert_eq!(read(&piece, place), 0.0);
            assert_eq!(piece.curve.point(0.0), piece.curve.point(1.0));
            let made = moved(piece, over, &wall);
            let off = made.map(|(p, _)| (read(&p, 1.0 + place), p.stands));
            assert_eq!(off, None);
        }
    }

    /// Row `PF9039`: ends one rounding apart have no middle: the joint is one of them, and the
    /// other goes the whole way, off a wall whose corner there has both. No bound recorded is less
    /// than that way, of a traced cut or of a closed form; at 2^30, where a rounding is 2.4e-7,
    /// the cut may be declined.
    #[test]
    fn a_cut_whose_ends_have_no_middle_never_records_less_than_one_goes() {
        let mut short = Vec::new();
        for far in [1024.0_f64, 1_073_741_824.0] {
            let next = far.next_up();
            let last = 1.0 - fmath::powi(2.0, -30);
            let round = [
                [far, 0.0],
                [far - 1.0, 1.0],
                [far - 1.0, -1.0],
                [next, -1.0],
                [next, 0.0],
                [far, 0.0],
            ];
            let wall = round_wall(&[0.0, 0.25, 0.5, 0.75, last, 1.0], &round);
            let at = [0.0, 0.25, 0.5, 0.75, 1.0];
            let on = [0.0, 0.25, 0.5, 0.75, last].map(|u| [u, 0.5]);
            for closed_form in [false, true] {
                let flat = line_through(&at, &round[..5]);
                let mut piece = traced(&flat, line_through(&at, &on), 0.0);
                if closed_form {
                    (piece.traced, piece.traced_bound, piece.stands) = (None, None, None);
                }
                let made = moved(piece, [0.3, 0.6], &wall);
                assert!(made.is_some() || closed_form || far > 1024.0);
                let Some((piece, _)) = made else { continue };
                assert_eq!(piece.curve.point(1.0).x, far);
                let traced = piece.traced_bound.map(|(b, _)| b.to_surfaces());
                let bound = traced.or(piece.walls).unwrap().mm();
                if bound < next - far {
                    short.push((far, closed_form, bound));
                }
            }
        }
        assert_eq!(short, []);
    }

    /// Row PF4051: a cut's end moves onto a knot a zone along the curve from it, and not onto
    /// one near in space whose stretch of curve runs out and back.
    #[test]
    fn an_end_moves_onto_a_knot_only_along_a_short_way() {
        use super::onto_knots;
        let far = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 5e-7, 0.0],
            [0.0, -1.0, 1.0],
            [0.0, -2.0, 2.0],
            [0.0, -3.0, 3.0],
        ];
        let mut short = far;
        short[1] = [0.0, 1e-7, 0.0];
        short[2] = [0.0, 3e-7, 0.0];
        let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0];
        let curve = |c: Vec<[f64; 3]>| {
            let kv = KnotVector::new(3, knots.to_vec()).unwrap();
            let n = NurbsCurve::new(kv, c, None).unwrap();
            Curve::Nurbs(Arc::new(n))
        };
        let back = |c: [[f64; 3]; 7]| c.into_iter().rev().collect::<Vec<_>>();
        let whole = Extent1d::new(0.0, 2.0).unwrap();
        let ends = |c: &Curve, ok: bool| {
            let rails = [c.point(0.0), c.point(2.0)];
            let x = onto_knots(c, whole, (rails, 1e-5), &|_| ok);
            (x.min(), x.max())
        };
        assert_eq!(ends(&curve(far.to_vec()), true), (0.0, 2.0));
        assert_eq!(ends(&curve(back(far)), true), (0.0, 2.0));
        assert_eq!(ends(&curve(short.to_vec()), true), (1.0, 2.0));
        assert_eq!(ends(&curve(back(short)), true), (0.0, 1.0));
        assert_eq!(ends(&curve(short.to_vec()), false), (0.0, 2.0));
    }

    /// Row PF4051: an end keeps to the rail whose foot it is. A cut 16 micrometres long whose
    /// first knot is 0.8 along, a rail 19.8 before its start and one at its end, reach 20: the
    /// knot is 20.6 from the first rail, so the end stays, though the other rail is nearer to
    /// both. With the first rail 19 off it moves. Both ways round, and by the arc taken.
    #[test]
    fn an_end_moves_only_within_reach_of_its_own_rail() {
        use super::{CutArc, onto_knots};
        let um = |x: f64| [x * 1e-6, 0.0, 0.0];
        let at = |x: f64| Point3::new(x * 1e-6, 0.0, 0.0);
        let there = [0.0, 0.2, 0.5, 0.8, 5.0, 10.0, 16.0].map(um);
        let back = {
            let mut c = there;
            c.reverse();
            c
        };
        let curve = |c: [[f64; 3]; 7]| {
            let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0];
            let kv = KnotVector::new(3, knots).unwrap();
            Curve::Nurbs(Arc::new(NurbsCurve::new(kv, c.to_vec(), None).unwrap()))
        };
        let whole = Extent1d::new(0.0, 2.0).unwrap();
        let ends = |c: [[f64; 3]; 7], rails: [Point3; 2]| {
            let x = onto_knots(&curve(c), whole, (rails, 2e-5), &|_| true);
            (x.min(), x.max())
        };
        let (far, near, other) = (at(-19.8), at(-19.0), at(16.0));
        assert_eq!(ends(there, [far, other]), (0.0, 2.0));
        assert_eq!(ends(back, [other, far]), (0.0, 2.0));
        assert_eq!(ends(there, [near, other]), (1.0, 2.0));
        assert_eq!(ends(back, [other, near]), (0.0, 1.0));

        // the stretch between the feet keeps their order, every other arc turns it
        let over = Extent1d::new(0.5, 1.5).unwrap();
        let rest = Extent1d::new(1.5, 2.0).unwrap();
        assert_eq!(
            CutArc::Between(over).rails(over, [far, other]),
            [far, other]
        );
        assert_eq!(
            CutArc::Between(rest).rails(over, [far, other]),
            [other, far]
        );
        assert_eq!(CutArc::Past(over).rails(over, [far, other]), [other, far]);
    }
}
