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
use scx_curve::{AngleAxis, AngleLine2, Circle, Curve, Curve2, CurveError, Line, Line2};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Proofs, Reads, Recorded};
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_ssi::SsiError;
use scx_ssi::analytic::{self, Intersection};
use scx_ssi::general::{CurveBound, Implicit, OnSurface as TracedOn};
use scx_surface::blend::{
    Blend, BlendNet, ExactRound, Leader, NetError, NetFit, Section, Spine, StationError, Support,
};
use scx_surface::{
    Aim, BlendSurface, Closed, Contact, CurveKind, CurveSurfaceHit, Definition, GapError, NetProof,
    PcurveAim, PcurveError, PcurveFitError, Plane, Procedural, ProceduralError, Short, Surface,
    SurfaceError, SurfaceKind, pcurve_edge_gap, pcurve_of, pcurve_of_projection, pcurve_through,
    spline_pcurve,
};

use crate::closed::{Pole, constant2, constant3};
use crate::cone_join::Conic;
use crate::corner::{CornerError, OpenEnd};
use crate::plan::Seam;
use crate::rib_march::Miss;
use crate::{CornerKind, EndKind, JoinKind, Leave, Plan, Run, TraceEnd};

/// The stations an analytic rail is checked at against the traced one.
const CHECKS: usize = 9;

/// The share of each side an extent is widened by before a closed-form cut.
const PAD: f64 = 0.25;

mod groups;

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// One run's blend face: its surface, the two rails it meets its supports along, and how it
/// ends at each end of the run.
#[derive(Debug, Clone, PartialEq)]
pub struct BlendFace {
    pub(crate) edge: EdgeId,
    pub(crate) surface: Surface,
    pub(crate) exact: Option<ExactRound>,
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
    /// vertex records it.
    pub(crate) ends_owed: [[Option<(Owed, f64)>; 2]; 2],
    /// Whether the face's parameter runs against its edge's own (row `PF2489`): a group's
    /// member read backwards on the joined spine its shared net is built on, its ends then in
    /// the spine's order, not its edge's. Insert turns the rails' uses that take its edge's
    /// place (or a far edge's read along its edge) the other way.
    pub(crate) against: bool,
    /// The planar group the face is a member of (row `PF2540`): `(chain, group)`, where
    /// [`Blend::exact`](scx_surface::blend::Blend::exact) proves every member of a group
    /// of a chain's faces on one pair of plane supports ([`groups`]) lies on one plane. Each
    /// member is built on that one plane, and insert merges the faces across their Join ribs
    /// by this key (keyed by construction, as a shared net is by its `Arc`).
    pub(crate) plane_group: Option<(usize, usize)>,
}

impl BlendFace {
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

    /// The edge the face rounds (its run's spine).
    #[must_use]
    pub const fn edge(&self) -> EdgeId {
        self.edge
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

    /// What the rails' bounds owe where they are sampled rather than certified: a net far
    /// out whose certificate stopped at the bisection floor (row `MR1z`,
    /// `Owed::FarNetSpan`), or one in place that stopped there with its sampled distance within
    /// the fit tolerance (the pin's #2406, `Owed::NetSpanFloor`), a run across its face's seam built by the pin's sampled fit
    /// (research 80 `SE1j`, `Owed::TraceAtSeam`) or traced sampled where its box test held
    /// the march (row `BB1b`, `Owed::TraceContraction`), or a run beside a mitre of two net rounds
    /// built so (row `BL61b`, `Owed::MitreNet`), as the [`Basis::Sampled`] the rails' uses
    /// record. `None` where certified.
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

    /// A certified upper bound on the distance from the curve to the lift of the support's
    /// pcurve at the same parameter: `0` for a closed form, the traced rail's bound plus the
    /// net's for a traced one on a net, the certified gap of a projection (row `EC2c`),
    /// `None` where the net is not certified.
    #[must_use]
    pub const fn bound(&self) -> Option<f64> {
        self.bound
    }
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
    pub(crate) grown: Option<Extent2d>,
    /// A traced cut's pcurves' certified distance from its curve, the larger of the two
    /// (row `PF1562`): the general intersector's residual of each pcurve on its surface
    /// ([`scx_ssi::general::Certificate::on_surface`]), or for a chart's inverse the chart's
    /// gap of the curve's distance from the surface ([`scx_brep::chart_gap`]), as a
    /// Boolean's section records them (`QK3c`). Both of the rib's uses record it (01 §2.1:
    /// a form not exact on its surface carries a bound, even inside the resolution, so the
    /// volume closes the gap between the two faces). `None` for a closed-form or marched
    /// rib.
    pub(crate) stands: Option<Length>,
    /// A tangent end's rib solved at the end surface's standoff `lambda0` from that end
    /// (`rib_march::Standoff`, the pin's `TangentEndRib::standoff`): its pcurve on the end
    /// face is up to `|lambda0|` off its curve, past the body's resolution where the standoff
    /// is, so both uses record the rib's sampled accuracy, which holds it. `None` otherwise.
    pub(crate) standoff: Option<f64>,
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
    /// built (research 80, `BL45c`).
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
    /// A run-out rail crosses no point of its support's edge on end face `face`: it runs
    /// past that side edge's far end onto the faces beyond, as only a radius below `fits`
    /// does not (the pin's `refuse_end_past_side_edge`, [`crate::runout`]).
    PastSideEdge {
        /// The traced edge.
        edge: EdgeId,
        /// The end face.
        face: FaceId,
        /// The size below which the rail reaches the side edge, mm: a round's radius, an
        /// equal chamfer's distance (named so by [`crate::insert`]).
        fits: f64,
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
        /// The radius below which the rail ends on the side edge, mm.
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
        /// The radius below which the rail ends on the face, mm.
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
    /// link's supports.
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
    /// The tolerance is not finite and above zero, or a march's gap from its surfaces is
    /// not an accuracy (not finite and at least zero).
    Tolerance,
    /// A rolling ball of varying radius closed on itself, or not cut by end faces at each
    /// end (research 80 rows `BL56c`, `BL7n-b`, `PF1092`): the envelope's joins and corners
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
    /// The kind (07 §6).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NoChain { .. }
            | Self::NoTrace { .. }
            | Self::Tolerance
            | Self::Empty { .. }
            | Self::Grazes { .. }
            | Self::MidRun { .. }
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
            | Self::CapShort { .. }
            | Self::EndPlane { .. }
            | Self::AtSeam { .. }
            | Self::PastEnd { .. }
            | Self::RunOut { .. }
            | Self::PoleEnd { .. }
            | Self::HandOff { .. }
            | Self::RollingBallLaw { .. }
            | Self::Net { .. }
            | Self::Surface { .. }
            | Self::Orient { .. }
            | Self::Station { .. }
            | Self::RailOff { .. }
            | Self::Pcurve { .. } => ErrorKind::Unsupported,
            Self::RollOn { cause } => cause.kind(),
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
            Self::NeedsFitter { .. } => "geom_needs_fitter",
            Self::RibNeedsGeneral { .. } => "geom_rib_needs_general",
            Self::RibTrace { .. } => "geom_rib_trace",
            Self::PastFace { .. } => "geom_past_face",
            Self::MidRun { .. } => "geom_mid_run",
            Self::OpenOffSection { .. } => "geom_open_off_section",
            Self::Crossing { .. } => "geom_crossing",
            Self::CapShort { .. } => "geom_cap_short",
            Self::EndPlane { .. } => "geom_end_plane",
            Self::AtSeam { .. } => "geom_rail_at_seam",
            Self::PastEnd { .. } => "geom_past_end",
            Self::RunOut { .. } => "geom_run_out",
            Self::Grazes { .. } => "geom_grazes",
            Self::PastSideEdge { .. } => "geom_past_side_edge",
            Self::RailPastEndFace { .. } => "geom_rail_past_end_face",
            Self::OverflowsSideEdge { .. } => "geom_overflows_side_edge",
            Self::PassesOverEndFace { .. } => "geom_passes_over_end_face",
            Self::PoleEnd { .. } => "geom_pole_end",
            Self::HandOff { .. } => "geom_hand_off",
            Self::RollingBallLaw { .. } => "geom_rolling_ball_law",
            Self::Tolerance => "geom_tolerance",
            Self::Empty { .. } => "geom_empty",
            Self::Net { .. } => "geom_net",
            Self::Surface { .. } => "geom_surface",
            Self::Orient { .. } => "geom_orient",
            Self::Station { .. } => "geom_station",
            Self::RailOff { .. } => "geom_rail_off",
            Self::Pcurve { .. } => "geom_pcurve",
            Self::RollOn { cause } => cause.name(),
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
            Self::NeedsFitter { .. } => write!(
                f,
                "the support face is procedural: row BL8n's pcurves by the fitter"
            ),
            Self::RibNeedsGeneral { .. } => write!(
                f,
                "the round along the edge has no closed-form cut by the end face: \
                 row BL7n's intersector"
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
                "the rail along the closed edge stops at the face's seam instead of \
                 running on across it"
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
            Self::Grazes { gap, fits, .. } => write!(
                f,
                "the end face's edge comes within {gap:e} mm of the rail along the edge \
                 without reaching it, too close for the round's end cap to have any \
                 thickness: a radius below {fits:e} mm reaches it"
            ),
            Self::RailPastEndFace { .. } => f.write_str(
                "a rail of the round reaches the end face from its far side: the round runs \
                 past the end face before it ends there, into the faces beyond",
            ),
            Self::PastSideEdge { fits, .. } => write!(
                f,
                "the rail along the edge runs past the end of its side edge on the end face, \
                 onto the faces beyond: a size below {fits:e} mm fits"
            ),
            Self::OverflowsSideEdge { fits, .. } => write!(
                f,
                "the rail along the edge passes over its side edge on the end face, an edge \
                 of the other convexity, and the round would run on past that face: a radius \
                 below {fits:e} mm fits"
            ),
            Self::PassesOverEndFace { fits, .. } => write!(
                f,
                "the rail along the edge passes over the end face, which falls away under the \
                 round: a radius below {fits:e} mm fits"
            ),
            Self::RollOn { cause } => write!(f, "{cause}"),
            Self::HandOff { .. } => write!(
                f,
                "the round along the edge is not proved to run on in the face to its join"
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
    ) {
        return failed;
    }
    let Some(own) = plan.chains().get(chain).and_then(|c| c.trace()) else {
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
        let Some(trace) = other.trace().filter(|_| i != chain) else {
            continue;
        };
        match least_over_end(body, plan, trace, budget, stop) {
            Ok(Some(found)) if found.0 < least.0 => least = found,
            Ok(_) => {}
            Err(e) => return e,
        }
    }
    let (fits, edge, face) = least;
    GeomError::PassesOverEndFace { edge, face, fits }
}

/// The least fit over the Ends of `trace` whose run-out rail passes over its end face
/// ([`passes_over`]), with that End's edge and end face; `None` where no End's does.
///
/// # Errors
///
/// [`GeomError::Exhausted`] and [`GeomError::Stopped`]. A judgement that fails otherwise
/// establishes no fit, as the pin's.
fn least_over_end(
    body: &Brep,
    plan: &Plan,
    trace: &crate::trace::Trace,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, EdgeId, FaceId)>, GeomError> {
    let mut least: Option<(f64, EdgeId, FaceId)> = None;
    for run in trace.runs() {
        let e = run.edge();
        let Some(edge) = body.edge(e) else {
            continue;
        };
        let scx_brep::EdgeShape::Curve { interval, .. } = edge.shape() else {
            continue;
        };
        let tol = crate::chain::accuracy(body, edge);
        let ends = [
            (edge.start().id(), interval.min()),
            (edge.end().id(), interval.max()),
        ];
        for (v, t_v) in ends {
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
    /// The runs at a mitre of two net rounds (`turn::round_mitre`, row `BL61b`): their nets
    /// are the pin's sampled fit.
    pub(crate) mitred: &'a [EdgeId],
    /// The runs at a turn mitre whose solve reads their nets as surfaces (`corner::mitre`:
    /// the nets' general intersection and its certificate, the rails' feet on a shared
    /// support against the zone): their nets are proved under any proofs (row PF2539), as
    /// that solve decides on the net itself, and a sampled net (within the allowance but
    /// not as near as a certified one) has turned its decisions (`blend_mitre`,
    /// `blend_corner_solve`, a marched rib in place of the intersector's).
    pub(crate) turned: &'a [EdgeId],
    /// The caller's proofs, for every other run.
    pub(crate) proofs: Proofs,
}

impl NetPlan<'_> {
    /// Every net proved and fitted to the allowance: for callers that read the faces'
    /// bounds to decide.
    pub(crate) const PROVED: NetPlan<'static> = NetPlan {
        mitred: &[],
        turned: &[],
        proofs: Proofs::Prove,
    };

    /// How the net of the run of `edge` is fitted, and under which proofs.
    fn of(&self, edge: EdgeId) -> (NetBy, Proofs) {
        if self.mitred.contains(&edge) {
            (NetBy::MitreSampled, self.proofs)
        } else if self.turned.contains(&edge) {
            (NetBy::Fit, Proofs::Prove)
        } else {
            (NetBy::Fit, self.proofs)
        }
    }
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
        rail_past_end_face(body, plan, run, lone, tol)?;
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
        let mut r = ready(body, plan, run, leaves, seams, tol, res, budget, stop)?;
        if let Some(p) = past.as_ref().filter(|p| p.before == i) {
            r.lens(p, runs)?;
        }
        let (net, proofs) = nets.of(run.edge());
        let stations = turn_stations(body, plan, run, budget)?;
        let run = if stations.is_empty() {
            std::borrow::Cow::Borrowed(run)
        } else {
            std::borrow::Cow::Owned(run.clone().at_stations(stations))
        };
        items.push(groups::Item {
            run,
            ready: r,
            leaves,
            net,
            proofs,
            owes: true,
        });
    }
    // the roll-on pieces, made ready once every run's face is; nothing is built before all
    // are ready, so the faces on one pair of supports can share one net (row PF2489)
    for s in planned.seams() {
        stop.check()?;
        budget.charge(1)?;
        let piece = roll_on_run(body, runs, planned.rolled(), s, tol, budget, stop)?;
        let seams = planned.seam_ends(s.piece);
        // a piece to a free end is cut there as the run would have been (row PF953)
        let leaves = s.traced.map_or(&[][..], |i| planned.rolled_leaves(i));
        let r = ready(body, plan, &piece, leaves, seams, tol, res, budget, stop)?;
        items.push(groups::Item {
            run: std::borrow::Cow::Owned(piece),
            ready: r,
            leaves,
            net: NetBy::Fit,
            proofs: Proofs::Prove,
            owes: false,
        });
    }
    let mut built = groups::shared(body, chain, &mut items, tol, fit, res, budget, stop)?;
    for (item, slot) in items.into_iter().zip(&mut built) {
        let groups::Item {
            run,
            ready,
            leaves,
            net,
            proofs,
            owes,
        } = item;
        let face = if let Some(f) = slot.take() {
            f
        } else {
            let mut face = build(body, &run, ready, tol, fit, net, proofs, res, budget, stop)?;
            if owes {
                groups::owe_leaves(&mut face, leaves, false, false);
            }
            face
        };
        out.push(face);
        blends.push(run.blend().clone());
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
    let Some(edge) = body.edge(run.edge()) else {
        return Ok(Vec::new());
    };
    let ends = [edge.start().id(), edge.end().id()];
    let mut out = Vec::new();
    for (end, &v) in ends.iter().enumerate() {
        let Some(corner) = plan.corner(v).filter(|c| c.kind() == CornerKind::Turn) else {
            continue;
        };
        for &o in corner.blended().iter().filter(|&&o| o != run.edge()) {
            let other = plan
                .chains()
                .iter()
                .filter_map(|c| c.trace())
                .flat_map(crate::Trace::runs)
                .find(|r| r.edge() == o);
            let (Some(other), Some(oe)) = (other, body.edge(o)) else {
                continue;
            };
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
    let link = runs.iter().position(|r| r.edge() == at.link);
    let before = runs.iter().enumerate().find_map(|(i, r)| {
        let e = body.edge(r.edge())?;
        let ends = [e.start().id(), e.end().id()];
        (r.edge() != at.link && ends.contains(&at.join))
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
/// to the run's own end (row `PF1002`).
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
    piece.map_err(typed)?.ok_or_else(|| {
        typed(crate::TraceError::RollOn {
            edge: run.edge(),
            boundary: s.boundary,
            face: s.at.onto,
        })
    })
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
    /// the vertex's spine parameter (row `PF973`): the round cut by that plane is the rib. The
    /// face is the cap's first support, named in a refusal.
    Square(VertexId, FaceId, Frame),
    /// A roll-on's section at a smooth seam (row `BL47b`): the join and the crossing.
    Seam(VertexId, f64),
    /// A Join on another link's section across a sharp side edge (row `PF1613`,
    /// [`Run::join_cut`]): the round cut by the section's plane between both rails' ends is
    /// the rib.
    JoinCut(VertexId, Frame),
    /// The run before a link past the chain's end (row `PF997`): the join, the end face, and
    /// the link's run, its rails on their supports continued, with the chain's end vertex.
    Lens(VertexId, FaceId, Box<(Run, VertexId)>),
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
}

impl Chain {
    /// Two end faces meeting along `x`.
    fn two(faces: [FaceId; 2], x: EdgeId) -> Self {
        Self {
            faces: faces.into(),
            edges: vec![x],
            head: (faces[0], x),
        }
    }

    /// The end faces of [`crate::corner::end_chain`].
    fn of(faces: &[FaceId], edges: &[EdgeId]) -> Option<Self> {
        let head = (*faces.first()?, *edges.first()?);
        (edges.len() + 1 == faces.len()).then(|| Self {
            faces: faces.into(),
            edges: edges.into(),
            head,
        })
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
    /// How far past an end an away edge's crossing may lie: the round's width.
    slack: f64,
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
    /// edge before one past it, and its parameter on the edge's curve; `None` for none.
    fn nearest(
        &self,
        cx: &Ctx<'_>,
        surface: &Surface,
        on: &Extent2d,
        mid: Point3,
        budget: &mut Budget,
    ) -> Result<Option<(f64, Point3)>, GeomError> {
        let crossing = GeomError::Crossing {
            edge: cx.edge(),
            other: self.x,
        };
        let hits = scx_surface::intersect_curve(
            &self.curve,
            &self.wide,
            surface,
            on,
            cx.res,
            budget,
            cx.stop,
        )
        .map_err(|cause| match cause {
            SurfaceError::Exhausted(x) => GeomError::Exhausted(x),
            SurfaceError::Stopped => GeomError::Stopped,
            _ => crossing,
        })?;
        let mut best: Option<(bool, f64, f64, Point3)> = None;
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
                    &self.wide,
                    surface,
                    on,
                    t,
                    cx.res,
                    budget,
                    cx.stop,
                )
                .map_err(|_| GeomError::Stopped)?;
            }
            if at.is_empty() {
                at.push((t, point));
            }
            for (t, point) in at {
                let past = self.away && !self.interval.contains_value(t, 0.0);
                if past
                    && !self
                        .tips
                        .iter()
                        .any(|w| (point - *w).length() <= self.slack)
                {
                    continue;
                }
                let d = (point - mid).length();
                if best.is_none_or(|b| (past, d) < (b.0, b.1)) {
                    best = Some((past, d, t, point));
                }
            }
        }
        Ok(best.map(|b| (b.2, b.3)))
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
    fn through(
        &self,
        cx: &Ctx<'_>,
        q: Point3,
        reach: f64,
        budget: &mut Budget,
    ) -> Result<Option<(f64, Point3)>, GeomError> {
        let i = crate::foot::on_curve(self.curve.invert_within(q, None, budget, cx.stop))?;
        let f = i.foot();
        Ok((f.distance <= reach).then_some((f.at, q)))
    }

    /// Whether crossing `hit` (`None`: none in reach) of this edge, at the round's end
    /// vertex, lies past its end `far` (0 its start) by more than `reach`: the cuts meet beyond
    /// that vertex (row `PF1003`).
    fn passed(&self, hit: Option<(f64, Point3)>, far: usize, reach: f64) -> bool {
        let Some((t, p)) = hit else {
            return true;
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
    /// Per end, the rail that ends past its side edge's far end (the pin's #15767).
    turned: [Option<crate::turned_back::TurnedBack>; 2],
    along: Extent1d,
    overs: [Extent1d; 2],
    exact: Option<(ExactRound, [Curve; 2])>,
    /// Which ends the trace is run on past before the net is built, so the net holds the end
    /// face's cut where it bulges past the rails' leaves (the pin's `extend_before` and
    /// `extend_after` at a corner that is no blend of several rounds): an End cut by one end
    /// face or on its plane (row `BL7n-a`, every such end, row `PF1008`), and an End cut by
    /// a chain of end faces that holds a face a rail ran past its end face onto (row
    /// `PF953`), whose cut crosses the edge between them past where the rails leave, or
    /// whose shared edges all lie past the rails' common end station (row `PF2359`).
    ahead: [bool; 2],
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
            *a = true;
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
        .ok_or_else(|| GeomError::Empty { edge: run.edge() })?;
    let r = Ready {
        ends: ends.map(|(v, f, frame)| EndAt::Square(v, f, frame)),
        caps: [None, None],
        crossed: [false, false],
        turned: [None, None],
        along,
        overs,
        exact: None,
        ahead: [true, true],
        owed: [[None; 2]; 2],
        busy: Vec::new(),
    };
    build(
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
    )
}

/// The spine parameter a rail's run ends at where it leaves its face in the certified window
/// `[a, b]`: the edge's `own` end where the window holds it and the spine has a knot there,
/// else the window's middle. A run that ended within rounding of the knot would put the knot
/// in its net (row PF766); the pin's surface is skinned through the traced sections and has
/// no knot of the spine's.
fn leaves_at(spine: &Spine, own: f64, [a, b]: [f64; 2]) -> f64 {
    // a joined spine (row `PF2406`): its joints and pieces' knots, and its ends
    let knot = match spine.single() {
        Some(Curve::Nurbs(n)) => n.knots().contains(&own),
        Some(_) => false,
        None => {
            spine.ends().contains(&Some(own))
                || spine.breaks(own.next_down(), own.next_up()).contains(&own)
        }
    };
    if a <= own && own <= b && knot {
        own
    } else {
        0.5 * (a + b)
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

/// A run's face made ready: its ends, rails and exact round, if any.
#[allow(clippy::too_many_arguments)]
fn ready(
    body: &Brep,
    plan: &Plan,
    run: &Run,
    leaves: &[Leave],
    seams: [Option<crate::plan::SeamEnd>; 2],
    tol: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Ready, GeomError> {
    let e = run.edge();
    let blend = run.blend();
    for (s, face) in blend.supports().iter().zip(run.faces()) {
        if Implicit::of(s.surface()).is_none()
            && !matches!(s.surface(), Surface::Nurbs(_) | Surface::Procedural(_))
        {
            return Err(GeomError::NeedsFitter { face });
        }
    }
    let edge = body.edge(e).ok_or(GeomError::Empty { edge: e })?;
    let verts = (edge.start().id(), edge.end().id());
    let leave = |j: usize, end: usize| leaves.iter().find(|l| l.rail() == j && l.end() == end);
    // row PF2402: at an end where a rail crossed a split of its own surface, the end faces
    // are read round from the face across it, which the rail ends on
    let split_faces = |end: usize| {
        let mut faces = run.faces();
        let planned = crate::corner::planned_of(plan, e);
        for (j, slot) in faces.iter_mut().enumerate() {
            if let Some(c) = planned.and_then(|p| p.split_cross(e, j))
                && c.end == end
            {
                *slot = c.onto;
            }
        }
        faces
    };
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
    let tv = match edge.shape() {
        scx_brep::EdgeShape::Curve { interval, .. } => [interval.min(), interval.max()],
        scx_brep::EdgeShape::Collapsed => return Err(GeomError::Empty { edge: e }),
    };
    for ((j, r), traced) in runs.iter_mut().enumerate().zip(run.ends()) {
        for (((end, t), at), own) in r.iter_mut().enumerate().zip(traced).zip(tv) {
            if let Some(l) = leave(j, end) {
                *t = leaves_at(blend.spine(), own, l.t());
            } else if let TraceEnd::Boundary { bracket: [a, b] } = at {
                *t = 0.5 * (a + b);
            }
        }
    }
    // at a smooth vertex's cap (row BL10) both rails stop at the vertex's spine parameter,
    // once each rail is on its face up to it: its trace left the face no earlier (a bracket
    // holding the vertex is the face's own edge in the cap plane)
    let kinds = [verts.0, verts.1].map(|v| plan.corner(v).map(crate::Corner::kind));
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
    let at = capped
        .iter_mut()
        .zip(&mut on_plane)
        .zip(&mut square)
        .zip(&mut cliff);
    for ((((slot, plane), sq), wall), (end, v)) in at.zip([(0, verts.0), (1, verts.1)]) {
        *slot = match plan.corner(v).map(crate::Corner::kind) {
            Some(CornerKind::End(EndKind::AtSmooth { .. })) => {
                let at_v = tv.get(end).copied();
                if let Some(cap) = crate::corner::smooth_cap(body, plan, v, e)
                    && let Surface::Plane(p) = &cap.plane
                    && cap.spokes.iter().any(|s| Some(s.t) != at_v)
                {
                    *plane = Some((cap.spokes[0].face, cap.spokes.map(|s| s.t)));
                    *sq = Some(*p.frame());
                }
                true
            }
            // a run-out end no end face cuts, capped at the vertex (row PT6)
            Some(CornerKind::End(EndKind::RunsOut)) => {
                crate::corner::runout_cap(body, plan, v, e).is_some()
            }
            // an open end (#24959): the rails stop at the vertex's section, on the free edges
            Some(CornerKind::End(EndKind::Open)) => true,
            Some(CornerKind::End(EndKind::OnEndFace)) => {
                let cap = crate::free_cap::free_cap(body, plan, v, e)
                    .map_err(|face| GeomError::EndPlane { edge: e, face })?;
                *plane = cap
                    .as_ref()
                    .and_then(|c| Some((c.on?, c.spokes.map(|s| s.t))));
                match cap {
                    // the cap on a cliff's end face comes before the cut (row PF923)
                    Some(cap) if cap.on.is_none() && chained(v, end) => {
                        *wall = crate::corner::cliff_face(body, plan, &cap);
                        wall.is_some()
                    }
                    cap => cap.is_some(),
                }
            }
            // two rounds ending apart (row BL38b)
            // each round's cap is built into its wall where it has one (rows PF993, PF1018)
            Some(CornerKind::Turn) => {
                crate::free_cap::two_caps(body, plan, v).is_some_and(|caps| {
                    *wall = caps.iter().find(|c| c.edge == e).and_then(|c| c.wall);
                    true
                })
            }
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
        if cap
            && kind == Some(CornerKind::End(EndKind::Open))
            && open_on_free_edges(body, run, e, v, t, 4.0 * tol + run.bound()).is_err()
        {
            *slot = crate::corner::open_end(body, run, (e, v, end), tol, budget, stop)?;
        }
    }
    // the spine's length per unit of its parameter, a straight one's where a cap is on an end face
    let rate = match edge.shape() {
        scx_brep::EdgeShape::Curve { curve, interval } => {
            crate::corner::straight_rate(curve, *interval, tol).map_or(1.0, Vec3::length)
        }
        scx_brep::EdgeShape::Collapsed => 1.0,
    };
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
                    Some((face, _)) if !(past * rate >= -(4.0 * tol + run.bound())) => {
                        return Err(GeomError::EndPlane { edge: e, face });
                    }
                    // an open end's rail crosses the free edges' plane where it leaves its
                    // face across its free edge: the two agree to the rail's own bound
                    None if cut.is_some() => {
                        if !(past * rate >= -(4.0 * tol + run.bound())) {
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
    // only an exact round of fixed radius, open and with no pole, builds a crest's cap
    // ([`Ctx::on_round`]): a net's, a pole's or a varying ball's end refuses one, so there
    // the rail runs out as before, at its cost
    let crestable = run.exact().is_some()
        && !law_varies(blend)
        && !run.closes().iter().any(Option::is_some)
        && run.closed().and_then(|c| c.pole).is_none();
    // an end whose rail crossed the end face's surface beyond the face (row TB16)
    let mut crossed_past = [false; 2];
    // the ends whose rail ends past its side edge's far end ([`crate::turned_back`])
    let mut turned = [None, None];
    let mut owed: [[Option<Owed>; 2]; 2] = [[None; 2]; 2];
    for (end, (v, kind)) in [verts.0, verts.1].into_iter().zip(kinds).enumerate() {
        if kind != Some(CornerKind::End(EndKind::RunsOut))
            || seams.get(end).is_some_and(Option::is_some)
        {
            continue;
        }
        let Some(f) = crate::runout::end_face(body, plan, v, e) else {
            continue;
        };
        let reach = 4.0 * tol + run.bound();
        for (k, (r, traced)) in runs.iter_mut().zip(run.ends()).enumerate() {
            // a rail stopped on a real edge past its side edge's far end: not continued across
            // it, the End of mixed convexity refused naming its fit (row PF1095)
            if let Some(&t_v) = tv.get(end)
                && crate::runout::overflows_real_edge(body, plan, v, e, k, f)
            {
                let refused = GeomError::RunOut { edge: e, face: f };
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
            let crossed = crate::runout::crossing(
                body,
                run,
                k,
                f,
                v,
                [t_v, *reached, inner],
                reach,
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
            let crossed = crossed.value.map(|(t, beyond)| {
                if beyond && let Some(slot) = crossed_past.get_mut(end) {
                    *slot = true;
                }
                t
            });
            // a rail nearest its dipping edge short of it ends there, capped (row NG4); one
            // per end
            let free = crestable && crests.get(end).is_some_and(Option::is_none);
            let found = match spoke_or(body, run, (k, f, v), reach, crossed, spokes.get_mut(end)) {
                Err(crate::runout::Missed::Crest(t)) if free => {
                    if let Some(slot) = crests.get_mut(end) {
                        *slot = Some(k);
                    }
                    Ok(t)
                }
                found => found,
            };
            let t = match found {
                Ok(t) => t,
                // a rail that crossed its side edge's line past the far end W, where the end
                // face stops, ends there, on the end face's surface beyond the face (the pin's
                // `rail_passes_side_edge_end`, #17590, #22188, row PF1596): the end is cut as
                // at an end face ([`crate::turned_back`])
                Err(crate::runout::Missed::PastFar(_))
                    if let Some(tb) = plan.corner(v).and_then(|c| {
                        crate::turned_back::turned_back(body, run, v, f, c.others(), tol)
                    }) && tb.rail == k =>
                {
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
                let refused = GeomError::RunOut { edge: e, face: f };
                let [a, b] = *r;
                let over = Extent1d::new(a, b).ok_or(refused)?;
                let (Some(s), Some(sk)) = (blend.supports().get(k), run.faces().get(k).copied())
                else {
                    return Err(refused);
                };
                let curve = analytic_rail(run, s, over, tol).ok_or(refused)?;
                let fills = crate::corner::bend_of(plan, e) == Some(crate::Bend::Concave);
                let on = CrestOn {
                    body,
                    run,
                    tol,
                    res,
                    stop,
                };
                // a cap that fails is refused as the pin refuses a failed end, naming the
                // radius that fits where one does
                let cap = match crest_at(on, &curve, over, sk, end, v, f, k, fills, budget) {
                    Err(refused @ GeomError::RunOut { .. }) => {
                        let at = (e, k, f, v);
                        Err(
                            // a crest's rail turned back short of its side edge: the pin's
                            // edges failing, its vertices found
                            match end_fit(body, run, at, (t_v, end), |_| Ok(true), budget, stop) {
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
    crate::handoff::extend(
        body,
        plan,
        run,
        [verts.0, verts.1],
        &mut runs,
        4.0 * tol + run.bound(),
        budget,
    )?;
    seam_runs(&mut runs, seams);
    // a rail that ends past its side edge's far end, where the end face stops (the pin's
    // #15767): it ends where it crosses that edge's line, on the end face's surface beyond
    // the face, and the end face cuts the round there ([`crate::turned_back`])
    // A rail rolled onto the face beyond its support whose end face's edge there turns back
    // (the pin's `rolled_rail_turns_back`, #15767 case 1) ends where it crosses the end
    // face's surface, inside the face it rolled onto, read first: its end face is the
    // rolled-off face's neighbour, which [`end_face`] does not name
    for (slot, (end, v)) in turned.iter_mut().zip([(0, verts.0), (1, verts.1)]) {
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
            .map_err(|m| fit_missed(m, GeomError::EndPlane { edge: e, face }))?;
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
        let Some(c) = plan.corner(v) else {
            continue;
        };
        let tb = crate::turned_back::turned_back(body, run, v, f, c.others(), tol);
        // a convex round whose end face runs on smoothly past W into the face beyond does
        // not turn back: its rail ends on that face's edge, the plan's leave, and the cut
        // crosses both faces (row PF1863, the pin's #23834)
        // perf: the cut across the face beyond is enclosed and trimmed as a chain end
        // (`EndAt::Cuts`): #23834's rib top round at r 2.5 costs 787.1M instructions against
        // the plane end's 67.9M (11.6x) and the pin's 197.7M (4.0x), #3462 at r 1 61.7M
        // against 47.5M (1.30x); the plane end built a wrong volume (PF1863, SD159)
        if let Some(t) = &tb {
            let convex_round = crate::corner::bend_of(plan, e) == Some(crate::Bend::Convex)
                && blend.section() != Section::Chord;
            let runs_on = crate::turned_back::end_face_runs_on(body, t, convex_round, budget, stop)
                .map_err(|x| match x {
                    crate::TraceError::Exhausted(x) => GeomError::Exhausted(x),
                    _ => GeomError::Stopped,
                })?;
            if let (Some(o), Some(slot)) = (
                runs_on.retried,
                owed.get_mut(t.rail).and_then(|r| r.get_mut(end)),
            ) {
                *slot = Some(o);
            }
            if runs_on.value && leave(t.rail, end).is_some() {
                continue;
            }
        }
        *slot = tb;
    }
    // an end on its end face that no rail turned back at, whose rail stopped past the vertex
    for (end, v) in [(0, verts.0), (1, verts.1)] {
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
                &mut crossed_past,
                &mut owed,
                |k| leave(k, end).is_some(),
                (tv, tol),
                budget,
                stop,
            )?;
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
        let kind = kinds.get(end).copied().flatten();
        // a plain join shares its section; the rail on a face that runs on smoothly into
        // the next edge's face crosses that seam (a boundary), the other runs on (a join)
        let plain = kind == Some(CornerKind::Join(JoinKind::Plain));
        if capped.get(end).copied().unwrap_or(false) {
            if let Some((f, _)) = on_plane.get(end).copied().flatten() {
                if let Some(frame) = square.get(end).copied().flatten() {
                    return Ok(EndAt::Square(v, f, frame));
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
                open_on_free_edges(body, run, e, v, t, 4.0 * tol + run.bound())?;
                return Ok(EndAt::Open(v, t));
            }
            return Ok(EndAt::Capped(v, t, cliff.get(end).copied().flatten()));
        }
        if let Some(Some(f)) = run_out.get(end) {
            return match (
                spokes.get(end).copied().flatten(),
                crests.get(end).copied().flatten(),
            ) {
                (Some(_), Some(_)) => Err(GeomError::RunOut { edge: e, face: *f }),
                (Some(at), None) => Ok(EndAt::Spoke(v, *f, at)),
                (None, Some(k)) => Ok(EndAt::Crest(v, *f, k)),
                (None, None) => Ok(EndAt::Cut(v, *f)),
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
            return Ok(match cliff_face(body, plan, v, run.faces()) {
                Some(f) if runs_on && onto.iter().flatten().all(|&o| o == f) => EndAt::Cut(v, f),
                _ => EndAt::Corner(v),
            });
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
        if plain && law_varies(blend) && law_corner_at(body, plan, v) {
            return match crate::law_corner::net_kind(body, plan, v, res) {
                Some(_) => Ok(EndAt::Corner(v)),
                None => Err(GeomError::RollingBallLaw { edge: e }),
            };
        }
        if plain && let Some(frame) = run.join_cut(end) {
            return Ok(EndAt::JoinCut(v, frame));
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
            (Some(a), Some(b), ..) if on_end && a.onto() == b.onto() => EndAt::Cut(v, a.onto()),
            (Some(a), Some(b), ..) if on_end => match two() {
                Some((x, fg)) if fg == [a.onto(), b.onto()] => EndAt::Cuts(v, Chain::two(fg, x)),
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
                        let reach = 4.0 * tol + run.bound();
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
    // a crest end with no exact rails (row NG4): no cap is built on a net, so the rail runs
    // out as before
    if exact.is_none()
        && let Some(f) = ends.iter().find_map(|at| match at {
            EndAt::Crest(_, f, ..) => Some(*f),
            _ => None,
        })
    {
        return Err(GeomError::RunOut { edge: e, face: f });
    }
    // a rolling ball of varying radius is its exact cone (row BL56c), or elsewhere the net
    // of its touch circles (row PF1092), and each end cut by an end face (or two, row
    // `BL7n-b`), not a section of the cross-section round, or a law corner's (row PT200)
    if law_varies(blend)
        && (run.closed().is_some()
            || !ends.iter().zip(kinds).all(|(at, kind)| {
                matches!(at, EndAt::Cut(..) | EndAt::Cuts(..) | EndAt::OnPlane(..))
                    || kind == Some(CornerKind::End(EndKind::Vanishes))
                    || (matches!(at, EndAt::Corner(..))
                        && kind == Some(CornerKind::Join(JoinKind::Plain))
                        && match at {
                            EndAt::Corner(v) => {
                                run.exact().is_some() || law_corner_at(body, plan, *v)
                            }
                            _ => false,
                        })
                    || (matches!(at, EndAt::Join(..))
                        && kind == Some(CornerKind::Join(JoinKind::Plain)))
                    // a turn's mitre (row PF712) meets the exact cone as an analytic round,
                    // and three cones ending on one ball meet its sphere (row PF1244,
                    // [`crate::law_ball`]; the corner's route decided which)
                    || (matches!(at, EndAt::Corner(..))
                        && matches!(
                            kind,
                            Some(CornerKind::Turn | CornerKind::Meet {
                                bend: Some(crate::plan::Bend::Convex)
                            })
                        )
                        && run.exact().is_some())
            }))
    {
        return Err(GeomError::RollingBallLaw { edge: e });
    }
    // every End cut by one end face or on its plane, and a chain's cut where a rail leaves
    // onto a face beyond the faces round the vertex
    let ahead = [0, 1].map(|end| {
        let kind = kinds.get(end).copied().flatten();
        let v = match ends.get(end) {
            Some(EndAt::Cut(..) | EndAt::OnPlane(..) | EndAt::Square(..)) => {
                return matches!(kind, Some(CornerKind::End(_)));
            }
            Some(EndAt::Cuts(v, chain)) => {
                // the rails end at one station and the end faces' shared edges all lie past
                // it along the spine (row PF2359): their crossing with the round is on its
                // continuation, which the pin's trace runs on to past the end, so the net is
                // built over it. Rails that end apart (a skew end face) already hold the
                // chain's crossing between their ends, on the net over the run
                let (ta, tb) = if end == 0 { (r00, r10) } else { (r01, r11) };
                let spine = blend.spine();
                let one_station = spine.point(ta).distance(spine.point(tb)) <= tol;
                let t = if end == 0 { along.min() } else { along.max() };
                if matches!(kind, Some(CornerKind::End(_)))
                    && one_station
                    && chain_past(body, spine, t, end, chain)
                {
                    return true;
                }
                *v
            }
            _ => return false,
        };
        let round = plan
            .end_others(v)
            .and_then(|c| crate::corner::faces_round(body, &c, split_faces(end)));
        matches!(kind, Some(CornerKind::End(_)))
            && round.is_some_and(|(round, _)| {
                (0..2).any(|j| leave(j, end).is_some_and(|l| !round.contains(&l.onto())))
            })
    });
    Ok(Ready {
        ends,
        caps,
        crossed: crossed_past,
        turned,
        along,
        overs: [o0, o1],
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
    /// The pin's sampled fit: the run ends at a mitre of two net rounds, whose rib is
    /// sampled already (`turn::round_mitre`, row `BL61b`, `Owed::MitreNet`).
    MitreSampled,
}

/// A ready run's face built ([`build_face`]), with its turned-back ends.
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
) -> Result<BlendFace, GeomError> {
    let (turned, owed) = (r.turned, r.owed);
    let mut face = build_face(body, run, r, tol, fit, net, proofs, res, budget, stop)?;
    face.turned = turned;
    for (slots, owed) in face.ends_owed.iter_mut().zip(owed) {
        for (slot, owed) in slots.iter_mut().zip(owed) {
            if slot.is_none() {
                *slot = owed.map(|o| (o, 0.0));
            }
        }
    }
    Ok(face)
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
) -> Result<BlendFace, GeomError> {
    let Ready {
        ends,
        caps,
        crossed,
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
        blend: run.blend(),
        tol,
        fit,
        net,
        proofs,
        res,
        stop,
    };
    if let (Some(pole), Some(round)) = (run.closed().and_then(|c| c.pole), run.exact()) {
        return ctx.on_pole(round, pole, overs, ends, budget);
    }
    // a spindle band (row `PF1080b`) keeps its procedural blend face on the exact
    // revolution net (ruled 12-06, R1): its run is closed form, its face the net's
    if let Some((round, curves)) = exact
        && !matches!(round, ExactRound::Spindle(_))
    {
        return ctx.on_round(round, &curves, overs, ends, caps, budget);
    }
    // the ends decided to run on past before the net (rows PF953, PF1008): the net is
    // built once, over the run as far as the pin's trace reaches
    let (mut run_ahead, mut wide) = (run.clone(), along);
    for (end, on) in ahead.into_iter().enumerate() {
        if !on {
            continue;
        }
        if let Some((r, over)) = run_on(&ctx, &run_ahead, wide, end, budget, stop)? {
            (run_ahead, wide) = (r, over);
        } else {
            // the run's spans already run on past the rails' ends: a smooth vertex's cap
            // whose rails cross its plane apart (row `PF973`; its cut bows past the rails'
            // ends, a run on the centre curve, row `PF1087`), or an end whose trace reached
            // the run's own limit there before `run_on` (row PF1906: a slot wall's round on
            // a spindle, its end face the slot's ceiling, which cuts the net past the rails'
            // span). The net covers them as far as the pin's extension, half the run's
            // span, as `run_on` would march it; spans that end at the rails' ends leave it
            // as it is
            wide = spans_on(run, wide, along, end);
        }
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
    on.on_net(wide, keep, overs, ends, budget, stop)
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

/// Whether every shared edge of the end faces' `chain` at end `end` lies wholly past the
/// rails' ends along the spine (row `PF2359`): strictly ahead of the plane square to `spine`
/// at `t` (the rails' farthest end there) on the end's side, by a segment's ends, a NURBS
/// curve's control points (its hull), else its box's corners over its own interval. The
/// round then crosses the chain only on its continuation past the end (the octahedron's upper chamfer `x + z = 8`, ending on the equator chamfers' ridge
/// `x = 8, y = 0`, which runs from `sqrt 2` to `3 sqrt 2` past its rails' ends). `false`
/// where an edge has no curve or the spine no direction at `t`.
fn chain_past(body: &Brep, spine: &Spine, t: f64, end: usize, chain: &Chain) -> bool {
    let (side, sign) = if end == 0 {
        (Approach::Above, -1.0)
    } else {
        (Approach::Below, 1.0)
    };
    let Some(d) = spine.tangent_dir(t, side) else {
        return false;
    };
    let (p, out) = (spine.point(t), d.as_vec() * sign);
    let past = |q: Point3| (q - p).dot(out) > 0.0;
    chain.edges().iter().all(|&x| {
        let Some(scx_brep::EdgeShape::Curve { curve, interval }) =
            body.edge(x).map(scx_brep::Edge::shape)
        else {
            return false;
        };
        match curve {
            // a segment lies past the plane where both its ends do
            Curve::Line(_) => [interval.min(), interval.max()]
                .into_iter()
                .all(|t| past(curve.point(t))),
            // a NURBS curve with positive weights lies in its control points' hull
            Curve::Nurbs(n) if n.weights().is_none_or(|w| w.iter().all(|&w| w > 0.0)) => n
                .points()
                .iter()
                .all(|&[x, y, z]| past(Point3::new(x, y, z))),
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
    })
}

/// `run` traced on past its `end` ([`crate::trace::past_end`]), and the net's span `wide`
/// grown to where it reached. `None` where it does not run on.
fn run_on(
    ctx: &Ctx<'_>,
    run: &Run,
    wide: Extent1d,
    end: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Run, Extent1d)>, GeomError> {
    let on = crate::trace::past_end(ctx.body, run, ctx.run, end, ctx.tol, budget, stop).map_err(
        |cause| match cause {
            crate::TraceError::Exhausted(x) => GeomError::Exhausted(x),
            _ => GeomError::Stopped,
        },
    )?;
    Ok(on.and_then(|on| {
        let (first, last) = (on.spans().first()?, on.spans().last()?);
        let over = if end == 0 {
            Extent1d::new(first.t()[0].min(wide.min()), wide.max())
        } else {
            Extent1d::new(wide.min(), last.t()[1].max(wide.max()))
        };
        Some((on, over.unwrap_or(wide)))
    }))
}

/// `wide` run on at `end` over `run`'s own spans past it, by at most half of `along` (the
/// pin's `surface_extension_factor`, as [`crate::trace::past_end`] marches it).
fn spans_on(run: &Run, wide: Extent1d, along: Extent1d, end: usize) -> Extent1d {
    let (Some(first), Some(last)) = (run.spans().first(), run.spans().last()) else {
        return wide;
    };
    let most = 0.5 * along.length();
    let over = if end == 0 {
        Extent1d::new(
            first.t()[0].max(along.min() - most).min(wide.min()),
            wide.max(),
        )
    } else {
        Extent1d::new(
            wide.min(),
            last.t()[1].min(along.max() + most).max(wide.max()),
        )
    };
    over.unwrap_or(wide)
}

/// A net built once over a run's span, with what its faces read off it ([`Ctx::shared_net`]).
struct SharedNet {
    surface: Surface,
    grid: scx_nurbs_surface::NurbsSurface<3>,
    leader: Leader,
    proof: NetProof,
    net_bound: Option<f64>,
    sampled: Option<Basis>,
    floor: Option<f64>,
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
            // traced rail's piece there is the close's straight feet, which the pcurve keeps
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
    /// the feet there and their derivative ([`Blend::feet_jet`], seeded on the traced rails),
    /// less any whose foot is within the zone of a trace node's; the cubic Hermite through the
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
        if j > 1 || !self.at.iter().any(|&t| over.min() < t && t < over.max()) {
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
                };
                let p = rail.point(b.t);
                put(&mut n.x, Vec2::new(p.x, p.y));
                put(&mut n.below, rail.jet::<1>(b.below, Approach::Below).d[0]);
                put(&mut n.above, rail.jet::<1>(b.above, Approach::Above).d[0]);
                n
            })
            .collect();
        // a net knot whose foot is within the zone of a trace node's is that node, the one
        // station solved twice (a seam's or a knot line's crossing, solved by the trace and
        // reached again by the net's bisection, lands a hair apart): the operation holds
        // places within its resolution's zone to be one, and a span between them would be a
        // hairpin no control point could shape
        let one_place = |n: &FootNode, b: f64| {
            let p = Point2::new(
                n.x.get(iu).copied().unwrap_or(0.0),
                n.x.get(iv).copied().unwrap_or(0.0),
            );
            same(p, place(b))
        };
        nodes.extend(
            solved
                .iter()
                .filter(|n| {
                    over.min() < n.t
                        && n.t < over.max()
                        && !breaks.iter().any(|b| one_place(n, b.t))
                })
                .copied(),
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
            points.extend([
                ctl(&a.x, &a.above, 1.0),
                ctl(&b.x, &b.below, -1.0),
                [at(&b.x, iu), at(&b.x, iv)],
            ]);
            knots.extend([b.t; 3]);
        }
        knots.push(nodes.last().map_or(first.t, |n| n.t));
        let curve = scx_nurbs::KnotVector::new(3, knots)
            .ok()
            .and_then(|kv| NurbsCurve::new(kv, points, None).ok());
        Ok(curve.map(|c| Curve2::Nurbs(Arc::new(c))))
    }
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

struct Ctx<'a> {
    body: &'a Brep,
    run: &'a Run,
    /// [`Ready::busy`].
    busy: &'a [VertexId],
    /// [`Ready`]'s ends whose rails crossed past their end faces (row `TB16`).
    crossed: [bool; 2],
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
    /// edge records, [`Rib::sampled`]; row PF1568) and, where the tracing took a retry
    /// (PF1216: [`Owed::ScxRetry`], the branch written by the dense cubic after the march's
    /// proof of it refused, [`scx_ssi::general::Traced::owed`]), what the rib owes. `None`
    /// for a closed form's piece, which is exact.
    traced_bound: Option<(CurveBound, Option<Owed>)>,
    /// A traced piece's pcurves' certified distance from its curve ([`Rib::stands`]).
    stands: Option<Length>,
}

impl Ctx<'_> {
    fn edge(&self) -> EdgeId {
        self.run.edge()
    }

    fn pcurve(&self, c: &Curve, s: &Surface, over: Extent1d) -> Result<Curve2, GeomError> {
        pcurve_of(c, s, over, self.res).map_err(|cause| GeomError::Pcurve {
            edge: self.edge(),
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
        if let Some(swap) = k.and_then(|k| self.run.swapped().get(k).copied().flatten()) {
            return self.on_offset(s.rail(), face, curve, over, traced, swap);
        }
        if let Ok(pc) = pcurve_of(curve, s.surface(), over, self.res) {
            return Ok((pc, true, Some(0.0)));
        }
        // the pin's uv curve under a net (`FilletSection::build` with `replace_rails`): the
        // Hermite of the stations' feet on the net's own knots, so the pcurve and the net's
        // row share their stations (row PF2940)
        let on_knots = match k {
            Some(j) => feet.rail(self, j, s.rail(), over, budget)?,
            None => None,
        };
        let rail = on_knots.as_ref().unwrap_or_else(|| s.rail());
        let Some(traced) = traced else {
            return Ok((rail.clone(), false, None));
        };
        let reach = traced + self.tol;
        let first = traced.max(self.tol);
        // on a sampled net the rail's bound is owed, not proved (research 80 `SE1j`): its
        // gap is read at stations, as the pin reads it, and no interval proof is paid
        if sampled && let Some(gap) = sampled_gap(s.surface(), rail, curve, over, reach) {
            return Ok((rail.clone(), false, Some(gap.max(first))));
        }
        // perf: a rail traced past the tolerance is asked against the tolerance first, so a
        // rail that lies on its support within it records the tolerance, not the net's
        // bound: a use bound past the edge's reach sends scx_check to the face-level gap
        // through the support's net (SD132: about 20 s per flank use on a twisted sweep's
        // round). The ask costs one gap search per such rail (0.2-0.4 s on that round's flanks).
        let asks: &[f64] = if traced > self.tol {
            &[self.tol, traced, reach]
        } else {
            &[first, reach]
        };
        let got = match within(s.surface(), rail, curve, over, asks, budget, self.stop) {
            Ok((pc, gap)) => Ok((pc.clone(), gap)),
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
            edge: self.edge(),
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
        Ok(FootNode { t, x, below, above })
    }

    /// The rail `rail`, traced on a closed chamfer's support net (unrolled) whose certified
    /// distance from the face's exact offset is `swap`, as its pcurve on the face: its
    /// same-parameter gap to `curve` read on the face's own offset at the pin's stations, each
    /// taken home across the face's period ([`crate::unroll::home`]), within the traced bound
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
            edge: self.edge(),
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
        let mut most = 0.0_f64;
        for i in 0..=GAP_STATIONS {
            let t = over.min() + over.length() * f64::from(i) / f64::from(GAP_STATIONS);
            let (uv, _) = crate::unroll::home(&surface, rail.point(t));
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
        match got {
            Ok((pc, gap)) => Ok((pc, false, Some(gap))),
            Err(Off::Gap(at_least)) => Err(GeomError::RailOff {
                edge: self.edge(),
                face,
                reach,
                at_least,
            }),
            Err(Off::Exhausted(e)) => Err(GeomError::Exhausted(e)),
            Err(Off::Stopped) => Err(GeomError::Stopped),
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
        if let Ok(pc) = pcurve_of(curve, s.surface(), over, self.res) {
            return Ok((pc, true, Some(0.0)));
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
            let (on_support, closed_form, bound) =
                self.on_support_exact(s, face, curve, over, budget)?;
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
            .map_err(|_| GeomError::Empty { edge: self.edge() })?;
        same_turn(surface, &mut rails).map_err(|cause| GeomError::Pcurve {
            edge: self.edge(),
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
            .and_then(|x| x.nearest(self, surface, re, mid, budget));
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
                .zip(bounds(&feet))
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
    ///
    /// # Errors
    ///
    /// [`GeomError::Exhausted`] and [`GeomError::Stopped`] from the feet.
    fn across_end_seams(
        &self,
        ends: [EndAt; 2],
        rails: &[FaceRail; 2],
        budget: &mut Budget,
    ) -> Result<[EndAt; 2], GeomError> {
        let [a, b] = ends;
        Ok([
            self.across_end_seam(a, rails, 0, budget)?,
            self.across_end_seam(b, rails, 1, budget)?,
        ])
    }

    /// [`Ctx::across_end_seams`] of one end.
    fn across_end_seam(
        &self,
        at: EndAt,
        rails: &[FaceRail; 2],
        end: usize,
        budget: &mut Budget,
    ) -> Result<EndAt, GeomError> {
        let EndAt::Cut(v, f) = at else {
            return Ok(at);
        };
        let Some(vx) = self.body.vertex(v) else {
            return Ok(at);
        };
        let reach = 4.0 * self.tol + self.run.bound();
        let seam_of_f = |x: EdgeId| {
            self.body
                .edge(x)
                .is_some_and(|e| e.fins().len() == 2 && e.fins().all(|fin| fin.face == f))
        };
        for x in vx.edges() {
            if x.id() == self.edge() || !x.fins().any(|fin| fin.face == f) {
                continue;
            }
            // the rail on the side edge's other face
            let Some(rail) = rails
                .iter()
                .find(|r| r.face() != f && x.fins().any(|fin| fin.face == r.face()))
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
            let mut past = false;
            for s in steps.iter().skip(k) {
                if self.foot_within(s.next, q, reach, budget)? {
                    past = true;
                    break;
                }
            }
            if let (true, Some(seam)) = (past, steps.get(k).and_then(|s| s.seam)) {
                return Ok(EndAt::Cuts(v, Chain::two([f, f], seam)));
            }
        }
        Ok(at)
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
        let ends = self.across_end_seams(ends, &rails, budget)?;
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
                        .ok_or_else(|| GeomError::Empty { edge: self.edge() })?;
                }
            }
            rails = self.round_rails(&surface, curves, overs, budget)?;
        }
        let mut out = Vec::with_capacity(2);
        let mut crests = caps.into_iter();
        for (end, (at, short)) in ends.into_iter().zip(shorts).enumerate() {
            let pre = crests.next().flatten();
            out.push(match at {
                EndAt::Cuts(vertex, _) if let Some(s) = short => FaceEnd::Cut {
                    vertex,
                    face: s.face,
                    rib: s.rib,
                },
                EndAt::Join(vertex, t) => FaceEnd::Join {
                    vertex,
                    rib: self.round_section(&surface, t, budget)?,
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
                    rib: self.round_section(&surface, t, budget)?,
                },
                EndAt::Cut(vertex, f) => FaceEnd::Cut {
                    vertex,
                    face: f,
                    rib: self.round_cut(
                        &surface,
                        round_box(&surface, &rails).as_ref(),
                        &rails,
                        end,
                        Some(vertex),
                        f,
                        budget,
                    )?,
                },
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
                        edge: self.edge(),
                        face: f,
                    })?;
                    self.round_crest(&surface, &rails, end, vertex, f, k, pre, budget)?
                }
                // the lens past the end is a net's (row PF997): an exact round's run before
                // it is not built
                EndAt::Lens(_, f, link) => {
                    return Err(GeomError::PastEnd {
                        edge: link.0.edge(),
                        face: f,
                    });
                }
                EndAt::Corner(vertex) => FaceEnd::Corner { vertex },
                EndAt::Capped(vertex, t, wall) => FaceEnd::Capped {
                    vertex,
                    rib: self.round_section(&surface, t, budget)?,
                    wall,
                },
                EndAt::Open(vertex, t) => FaceEnd::Open {
                    vertex,
                    rib: self.round_section(&surface, t, budget)?,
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
            });
        }
        let ends: [FaceEnd; 2] = out
            .try_into()
            .map_err(|_| GeomError::Empty { edge: self.edge() })?;
        Ok(BlendFace {
            edge: self.edge(),
            surface,
            exact: Some(round),
            proof: None,
            sampled: None,
            rails,
            ends,
            turned: [None, None],
            ends_owed: [[None; 2]; 2],
            against: false,
            plane_group: None,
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
        let e = self.edge();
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
            let (on_support, closed_form, bound) =
                self.on_support_exact(s, face, &curve, over, budget)?;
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
                | EndAt::Spoke(vertex, ..)
                | EndAt::Crest(vertex, ..)
                | EndAt::JoinCut(vertex, _)
                | EndAt::Lens(vertex, ..) => {
                    return Err(GeomError::PoleEnd { edge: e, vertex });
                }
            });
        }
        let ends: [FaceEnd; 2] = out.try_into().map_err(|_| orient)?;
        Ok(BlendFace {
            edge: e,
            surface,
            exact: Some(round),
            proof: None,
            sampled: None,
            rails,
            ends,
            turned: [None, None],
            ends_owed: [[None; 2]; 2],
            against: false,
            plane_group: None,
        })
    }

    /// The section of a round at `t`: the ball's arc (or the chord) between the feet.
    fn round_section(
        &self,
        surface: &Surface,
        t: f64,
        budget: &mut Budget,
    ) -> Result<Rib, GeomError> {
        budget.charge(1)?;
        let e = self.edge();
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
            .section_circle(&st)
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
        let (curve, over) = arc_between(self.blend, self.edge(), [f0, f1], c, r)?;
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
            edge: self.edge(),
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
                budget,
            )? {
                return Ok(rib);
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
        self.cut_between(
            surface,
            re,
            f,
            p,
            OnFace::Within,
            vertex,
            self.march(),
            budget,
        )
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
            edge: self.edge(),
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
        budget.charge(1)?;
        let general = GeomError::RibNeedsGeneral {
            edge: self.edge(),
            face: f,
        };
        let re = re.ok_or(general)?;
        let [r0, r1] = rails;
        let p = [r0.end_point(end), r1.end_point(end)];
        let (o, x, y) = (frame.origin(), Vec3::from(frame.x()), Vec3::from(frame.y()));
        let [a, b] = p.map(|q| ((q - o).dot(x), (q - o).dot(y)));
        // the cut between rail ends that cross the plane far apart bows out of the box the
        // two ends span (row `PF1087`: a round on the centre curve whose rail on a convex
        // round crosses the End's plane well back): the box reaches the chord's length past
        // them, which holds the cut of a section no wider than its chord
        let [p0, p1] = p;
        let reach = self.rib_reach().max((p1 - p0).length());
        let raw = Extent2d::from_bounds(
            a.0.min(b.0) - reach,
            a.1.min(b.1) - reach,
            a.0.max(b.0) + reach,
            a.1.max(b.1) + reach,
        )
        .ok_or(general)?;
        let plane = Surface::Plane(Plane::new(frame));
        self.cut_through_on(surface, &re, f, (&plane, raw), p, None, budget)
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
            edge: self.edge(),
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
            edge: self.edge(),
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
        })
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
    /// [`GeomError::RunOut`] where the section is no arc, or `e_k` or `f` does not cross it.
    #[allow(clippy::too_many_arguments)]
    fn round_crest(
        &self,
        surface: &Surface,
        rails: &[FaceRail; 2],
        end: usize,
        vertex: VertexId,
        f: FaceId,
        k: usize,
        at: CrestAt,
        budget: &mut Budget,
    ) -> Result<FaceEnd, GeomError> {
        let e = self.edge();
        let refused = GeomError::RunOut { edge: e, face: f };
        let CrestAt {
            support: sk,
            edge: ek,
            c,
            r,
            tp,
            q,
            d,
            plane,
            square,
            reach,
        } = at;
        let other = rails.get(1 - k).ok_or(refused)?;
        let section = self.rib_between(surface, [d, tp], c, r)?;
        let re =
            round_box(surface, rails).ok_or(GeomError::RibNeedsGeneral { edge: e, face: f })?;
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
        let e = self.edge();
        let refused = GeomError::RunOut { edge: e, face: f };
        let reach = 4.0 * self.tol + self.run.bound();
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
        let [CurveSurfaceHit::Point { point: p, .. }] = hits[..] else {
            return Err(refused);
        };
        // inside N, clear of its ends, and on the cut, clear of its ends
        let ends_n = [interval.min(), interval.max()].map(|t| curve.point(t));
        let on_n = match curve.invert_within(p, Some(interval), budget, self.stop) {
            Ok(scx_curve::Inversion::Inside(x)) => x.distance,
            Err(CurveError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(GeomError::Stopped),
            _ => return Err(refused),
        };
        let o = full.over();
        let tq = match full.curve().invert_within(p, Some(&o), budget, self.stop) {
            Ok(scx_curve::Inversion::Inside(x)) if x.distance <= reach => x.at,
            Err(CurveError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(GeomError::Stopped),
            _ => return Err(refused),
        };
        let away = |a: Point3| (a - p).length() > reach;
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
        let e = self.edge();
        let faces = chain.faces();
        let general = GeomError::RibNeedsGeneral {
            edge: e,
            face: chain.head.0,
        };
        let re = *re.ok_or(general)?;
        let [r0, r1] = rails;
        let q = [r0.end_point(end), r1.end_point(end)];
        let mid = q[0] + (q[1] - q[0]) * 0.5;
        let along = chain
            .edges()
            .iter()
            .map(|&x| self.crossed(x, q))
            .collect::<Result<Vec<_>, _>>()?;
        // with no crossing on the round, the cuts meet on its continuation past a rail
        // (row `PT11g`): the pin's end patch takes the round over its extended domain, so
        // the search and the cuts run across it by its own width again each side. A kind
        // with a chart continues as itself; a NURBS round runs on as its end pieces (row
        // `PT11h`; the pin extends a NURBS round for its end patch too), so both are searched
        let mut re = re;
        let continued;
        let mut surface = surface;
        let reach = 4.0 * self.tol + self.run.bound();
        let mut best = Vec::with_capacity(along.len());
        for a in &along {
            best.push(a.nearest(self, surface, &re, mid, budget)?);
        }
        // where the search finds none, an end edge whose curve passes through its rail's end
        // (row `PF2040`, `Crossed::through`) meets the round there: the rail's face is left
        // whole (row `BL14j` below). Only the first edge can meet rail 0's end and the last
        // rail 1's; an edge through both is no chain, and is left as it was
        let n = along.len();
        for (j, (b, a)) in best.iter_mut().zip(&along).enumerate() {
            if b.is_some() {
                continue;
            }
            let mut on = Vec::with_capacity(2);
            for (tip, side) in q.iter().zip([j == 0, j + 1 == n]) {
                if side && let Some(hit) = a.through(self, *tip, reach, budget)? {
                    on.push(hit);
                }
            }
            if let [hit] = on[..] {
                *b = Some(hit);
            }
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
            if let Some(u) = Self::toward_chain(surface, rails, end, &along) {
                let x = grown.x_interval();
                let x = Extent1d::new(x.min().min(u), x.max().max(u)).ok_or(general)?;
                grown = grown.with_x_interval(x);
            }
            let ext = scx_surface::extend(surface, grown);
            continued = ext
                .map_err(|_| GeomError::Crossing {
                    edge: e,
                    other: chain.head.1,
                })?
                .surface;
            surface = &continued;
            re = grown;
            for (b, a) in best.iter_mut().zip(&along) {
                if b.is_none() {
                    *b = a.nearest(self, surface, &re, mid, budget)?;
                }
            }
        }
        // the cuts meet past the far vertex of a shared edge at the round's end vertex, or
        // nowhere in reach of it (row `PF1003`): the edge lies inside the round, and the cut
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

    /// The `u` to which [`Ctx::round_cuts`]'s grown search runs on along the spine past the
    /// rails' end `end`, toward the end chain `along` (row `PF2359`), for a plane round (a
    /// chamfer between planes; its chart is affine and its `u` runs along the spine, its
    /// rails the lines `v = const`). The search box ends a pad past the rails' ends, so where
    /// the chain's shared edges lie farther along the spine, their crossing with the plane is
    /// outside the box however wide it grows across: the octahedron's upper chamfer
    /// `x + z = 8` ends on the equator chamfers `x ± y = 8` and crosses their ridge at
    /// `(8, 0, 0)`, `2 sqrt 2` past its rails' ends along the spine. The reach is the chain's
    /// own: the `u` of the corners of the edges' boxes (each edge over its own interval), the
    /// farthest toward the end. `None` where none lies past the rails' ends, and for a round
    /// of another kind: a net is run on past such an end before it is built ([`ready`]'s
    /// `ahead`, the pin's trace past the end), so its own domain holds the crossing.
    fn toward_chain(
        surface: &Surface,
        rails: &[FaceRail; 2],
        end: usize,
        along: &[Crossed],
    ) -> Option<f64> {
        let Surface::Plane(pl) = surface else {
            return None;
        };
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
        let (o, x) = (pl.frame().origin(), *pl.frame().x());
        let mut far: Option<f64> = None;
        for a in along {
            let b = a.curve.enclose_over(a.interval.min(), a.interval.max());
            for cx in [b.x.lo, b.x.hi] {
                for cy in [b.y.lo, b.y.hi] {
                    for cz in [b.z.lo, b.z.hi] {
                        let u = (Point3::new(cx, cy, cz) - o).dot(x);
                        far = Some(far.map_or(u, |m| if high { m.max(u) } else { m.min(u) }));
                    }
                }
            }
        }
        far.filter(|&u| if high { u > e0.max(e1) } else { u < e0.min(e1) })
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
    /// it has moved within its vertex's tolerance. Else, and where the surfaces have no
    /// implicit form or the solve does not settle, `p` as it was (the pin's too). Decided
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
        let [f0, f1] = faces.map(|f| self.body.face(f).and_then(|f| Implicit::of(f.surface())));
        let (Some(round), Some(f0), Some(f1)) = (Implicit::of(surface), f0, f1) else {
            return Ok(p);
        };
        let Some(c) = Implicit::common_point([&round, &f0, &f1], p) else {
            return Ok(p);
        };
        if c == p {
            return Ok(p);
        }
        let within = self
            .body
            .edge(a.x)
            .and_then(scx_brep::Edge::accuracy)
            .map_or(reach, |r| r.acc.length().mm().max(reach));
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
        let ours = self.body.edge(self.edge())?.ends();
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
                    let CurveSurfaceHit::Point { point, .. } = h else {
                        return Ok(false);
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
        let e = self.edge();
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
        let smooth = |v: VertexId| {
            self.body.edge(e).is_some_and(|y| y.ends().contains(&v))
                && matches!(crate::chain::runs_on(self.body, e, x, v), Ok(true))
        };
        let back = if smooth(s) { 0.0 } else { reach };
        let on = if smooth(t) { 0.0 } else { reach };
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
        // where `x` is not at the corner (a rail run past its end face onto the face
        // beyond, row `BL7n-b`) the crossing is on `x` itself, which bounds both faces
        // there, or past its far end by less than the round's width: beside a concave round
        // the face beyond runs on over the round's end (row `BL16-cove`)
        let away = self.body.edge(e).is_some_and(|edge| {
            let ends = [edge.start().id(), edge.end().id()];
            !shared.ends().iter().any(|w| ends.contains(w))
        });
        let tips = [shared.start().point(), shared.end().point()];
        Ok(Crossed {
            x,
            curve,
            wide,
            interval,
            away,
            tips,
            slack: (q[1] - q[0]).length(),
        })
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
            edge: self.edge(),
            face: f,
        };
        let face = self.body.face(f).ok_or(general)?;
        let raw = face.uv_box().ok_or(general)?;
        let end = self.end_box(face.surface(), raw, p, self.rib_reach(), budget)?;
        // a face the cut runs past takes on its continued surface: an edge of it at the
        // round's end vertex that a rail end lies past the far end of cannot be re-ended
        // there, which is known before the cut
        if let Some(v) = at
            && end.as_ref().is_some_and(|b| b.grown.is_some())
        {
            self.reaches_past(f, v, p, budget)?;
        }
        // a rail end off a bounded end surface's domain, the face taken on its continued
        // surface: the rib is marched on that continuation, the pin's route
        // (`calc_end_edge_geom` marches the rib), decided here before any cut, and owes the
        // march's certificate ([`Owed::RibTrace`]). The general intersector's certificate
        // there is its march's, four coincidences, looser than the part's accuracy the rib
        // needs (row PF1256; a march certified to the caller's bound is PF1505). A round on
        // a net keeps its marched rib in the face's box (row `BL7s`), so it is not marched
        // there; a NURBS wall standing for a plane is blended on its plane
        let past = end
            .as_ref()
            .filter(|b| b.off)
            .map(|b| (b.surface.clone(), b.grown));
        let net = matches!(surface, Surface::Nurbs(_));
        if let Some((s, g)) = past.as_ref().filter(|_| !net) {
            let (edge, face) = (self.edge(), f);
            return self
                .marched_rib(surface, re, f, p, on, march, Some((s.as_ref(), *g)), budget)?
                .ok_or(GeomError::RibTrace {
                    edge,
                    face,
                    cause: SsiError::Untraced { at: p[0] },
                });
        }
        match self.cut_through(surface, re, f, p, end, budget) {
            // perf: SD293 (PF2559): the general intersector's trace that comes back loose
            // (the cone wall's single ruling round ending on the tangent torus) is paid
            // before the march replaces it, 66 ms of the op's 0.27 s at r 1.1 (its refit no
            // longer, `intersect_within`); the op is 2.6-3.3x the pin's at r 1.0-1.3
            Err(refused @ (GeomError::RibNeedsGeneral { .. } | GeomError::RibTrace { .. }))
                if past.is_none() =>
            {
                self.marched_rib(surface, re, f, p, on, march, None, budget)?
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

    /// How far a rib's end may lie from a rail's end.
    fn rib_reach(&self) -> f64 {
        crate::insert::vertex_reach(self.tol, self.run.bound())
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
            if x.id() == self.edge() || !x.fins().any(|fin| fin.face == f) {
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
                let past = !(foot.distance <= reach && interval.contains_value(foot.at, 0.0));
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
            let far = if k == 0 { x.end() } else { x.start() }.point();
            let at_far = p.iter().any(|q| (*q - far).length() <= reach);
            let past = GeomError::PastFace {
                edge: self.edge(),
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
                    Ok(false) => return Err(past),
                    Err(m) => return Err(fit_missed(m, past)),
                }
            }
        }
        Ok(())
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
        past: Option<(Option<&Surface>, Option<Extent2d>)>,
        budget: &mut Budget,
    ) -> Result<Option<Rib>, GeomError> {
        let Some(face) = self.body.face(f) else {
            return Ok(None);
        };
        // On a net (row `BL7s`) the marched rib must lie in the end face's uv box: one off
        // it follows the face's surface beyond the face, and the pieces after it do not hold
        // (row `BL7q`'s held finding: `blend_rib` and `blend_too_large` downstream), so
        // there the certified cut's refusal stands. The one cut of a two-end-face end is
        // the exception ([`OnFace::Extended`], row `BL62`).
        let in_box = if on == OnFace::Within && matches!(surface, Surface::Nurbs(_)) {
            let Some(b) = face.uv_box() else {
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
        let bounded = |s: &Surface, e: Option<&Extent2d>| match s {
            Surface::Nurbs(n) => e.copied().or_else(|| Some(n.domain())),
            _ => None,
        };
        let dom = [bounded(surface, Some(re)), bounded(fs, None)];
        let mut ends = [(p[0], [Point2::new(0.0, 0.0); 2]); 2];
        for (end, q) in ends.iter_mut().zip(p) {
            end.0 = q;
            for (k, s) in [surface, fs].into_iter().enumerate() {
                // an undecided foot is none, any other failure the step's refusal (row `PF1555`)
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
        let reach = 4.0 * self.tol + self.run.bound();
        let tol = march.tol;
        // a tangent end's rib is solved from that end outward (row `PT11d`), else marched
        let order = crate::rib_march::contact_order(self.run.blend());
        let allow = self.seam_allowance(face);
        let solved = order.map_or(Err(Miss::Declined), |k| {
            crate::rib_march::from_tangent_end(
                surface, fs, dom, re, k, ends, tol, reach, allow, budget, self.stop,
            )
        });
        let got = match solved {
            Err(Miss::Declined) => {
                crate::rib_march::between(surface, fs, dom, ends, tol, reach, budget, self.stop)
            }
            got => got,
        };
        match got {
            Ok(m) => {
                // off the box by the plan's tolerance and the run's recorded bound at most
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
                let on_both = if m.tangent_end && march.owed.is_none() && m.standoff.is_none() {
                    on_surfaces(
                        &[(surface, &on_blend), (fs, &on_face)],
                        &m.curve,
                        m.over,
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
                }))
            }
            Err(Miss::Exhausted(x)) => Err(GeomError::Exhausted(x)),
            Err(Miss::Stopped) => Err(GeomError::Stopped),
            Err(Miss::Declined) => Ok(None),
        }
    }

    /// [`Self::cut_between`] by the certified cut: the closed forms, then the general
    /// intersector, over the face's box or `end`, the box past it ([`Self::end_box`]).
    fn cut_through(
        &self,
        surface: &Surface,
        re: &Extent2d,
        f: FaceId,
        p: [Point3; 2],
        end: Option<EndBox>,
        budget: &mut Budget,
    ) -> Result<Rib, GeomError> {
        let general = GeomError::RibNeedsGeneral {
            edge: self.edge(),
            face: f,
        };
        let face = self.body.face(f).ok_or(general)?;
        let raw = face.uv_box().ok_or(general)?;
        self.cut_through_on(surface, re, f, (face.surface(), raw), p, end, budget)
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
        end: Option<EndBox>,
        budget: &mut Budget,
    ) -> Result<Rib, GeomError> {
        let e = self.edge();
        let general = GeomError::RibNeedsGeneral { edge: e, face: f };
        let reach = self.rib_reach();
        // a rail end past the face's box: the cut runs on over the surface's continuation
        // (row `PT10c`)
        let ext;
        let (fs, raw, grown) = match end {
            Some(EndBox {
                surface,
                over,
                grown,
                ..
            }) => {
                ext = surface;
                (ext.as_ref().unwrap_or(fs), over, grown)
            }
            None => (fs, raw, None),
        };
        let fe = padded(&raw).ok_or(general)?;
        let pieces = self.cut_pieces(surface, re, f, fs, [&fe, &raw], budget)?;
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
            let over = self.inner_arc(&piece.curve, over, [surface, fs], [re, &raw], f, budget)?;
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
            // Sampled owing the tracing's own retry where it took one (PF1216)
            let sampled = match piece.traced_bound {
                Some((bound, owed)) => Some(Arc::new(Recorded {
                    acc: Accuracy::new(bound.to_surfaces()).ok_or(GeomError::Tolerance)?,
                    basis: match owed {
                        Some(owed) => Basis::Sampled { owed },
                        None => Basis::Certified(bound.cert(Reads::NONE)),
                    },
                })),
                None => None,
            };
            return Ok(Rib {
                curve: piece.curve,
                over,
                on_blend,
                on_face: Some(on_face),
                sampled,
                grown,
                stands: piece.stands,
                standoff: None,
            });
        }
        Err(general)
    }

    /// The box end face `f`'s cut is traced over where a rail end `p` lies past the face's
    /// uv box `raw` (row `PT10c`): the box grown over both rail ends' feet and padded, with
    /// a NURBS or procedural surface continued over it ([`scx_surface::extend`], the same
    /// surface bit for bit on its domain), as the pin cuts a round by its end face's
    /// extended surface (`fillet_corner/topology/nx1_end.rs`). `None` where both feet lie in
    /// `raw` (the cut is the face's), or where a rail end is off the surface even so.
    fn end_box(
        &self,
        fs: &Surface,
        raw: Extent2d,
        p: [Point3; 2],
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
        for (slot, &q) in feet.iter_mut().zip(&p) {
            let mut foot = match fs.invert(q, None, None, budget, self.stop) {
                Ok(i) => i.into_foot(),
                Err(cause) => return off(cause),
            };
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
            }
        }
        let inside = |a: Point2| {
            let (x, y) = (raw.x_interval(), raw.y_interval());
            x.min() <= a.x && a.x <= x.max() && y.min() <= a.y && a.y <= y.max()
        };
        if !far && feet.iter().all(|&a| inside(a)) {
            return Ok(None);
        }
        // the feet on the continued surface, where a rail end was off the domain
        let mut on = None;
        if far {
            let wide = match scx_surface::extend(fs, to) {
                Ok(x) => x.surface,
                Err(cause) => return off(cause),
            };
            for (slot, &q) in feet.iter_mut().zip(&p) {
                let foot = match wide.invert(q, None, Some(&to), budget, self.stop) {
                    Ok(i) => i.into_foot(),
                    Err(cause) => return off(cause),
                };
                if !(foot.distance <= reach) {
                    return Ok(None);
                }
                *slot = nearest_turn(&wide, foot.at, raw.mid());
            }
            on = Some(wide);
        }
        let Some(over) = bounds(&[feet[0], feet[1]])
            .map(|b| b.union(raw))
            .and_then(|b| padded(&b))
        else {
            return Ok(None);
        };
        // the continued surface over the cut's whole box, its closed forms' padding too
        let Some(grown) = padded(&over) else {
            return Ok(None);
        };
        if bounded {
            match scx_surface::extend(fs, grown) {
                Ok(x) => on = Some(x.surface),
                Err(cause) => return off(cause),
            }
        }
        Ok(Some(EndBox {
            surface: on,
            over,
            grown: Some(grown),
            off: far,
        }))
    }

    /// The arc of a cut piece between its feet `over` that runs over the round (row `BL41`).
    /// A closed form may give the whole closed cut over a bounded domain (two cylinders
    /// crossing): a foot on its seam reads either end, so `over` may be the arc round the
    /// far side of the round. Where the piece is closed, a foot is at an end of its domain
    /// and `over`'s middle falls outside the round's box `re`, the arc to the other end is
    /// the one between the rails; where both middles fall in it, the arc whose middle falls
    /// in the end face's box (row `BL7n-b`: the cut of a round over a cylinder end face
    /// closes round the cylinder, inside the round's box both ways).
    fn inner_arc(
        &self,
        curve: &Curve,
        over: Extent1d,
        [surface, fs]: [&Surface; 2],
        [re, fb]: [&Extent2d; 2],
        f: FaceId,
        budget: &mut Budget,
    ) -> Result<Extent1d, GeomError> {
        let ParamDomain::Bounded(dom) = curve.domain() else {
            return Ok(over);
        };
        let (lo, hi) = (dom.min(), dom.max());
        if !((curve.point(lo) - curve.point(hi)).length() <= self.tol) {
            return Ok(over);
        }
        // a foot at an end of the domain lies on the curve's closing point to the tolerance
        // (its inversion answers a few parameter ulps in; row `BL7n-b`)
        let at_end = |t: f64, end: f64| (curve.point(t) - curve.point(end)).length() <= self.tol;
        let other = if at_end(over.min(), lo) {
            Extent1d::new(over.max(), hi)
        } else if at_end(over.max(), hi) {
            Extent1d::new(lo, over.min())
        } else {
            None
        };
        let Some(other) = other.filter(|x| x.length() > 0.0) else {
            return Ok(over);
        };
        let mut on = |s: &Surface, b: &Extent2d, t: f64| -> Result<bool, GeomError> {
            let d = s.domain();
            let periods = [d.u.period(), d.v.period()];
            let foot = s
                .invert(curve.point(t), None, None, budget, self.stop)
                .map_err(|cause| match cause {
                    SurfaceError::Exhausted(x) => GeomError::Exhausted(x),
                    SurfaceError::Stopped => GeomError::Stopped,
                    _ => GeomError::RibNeedsGeneral {
                        edge: self.edge(),
                        face: f,
                    },
                })?;
            Ok(in_box(foot.foot().at, b, periods))
        };
        let round = [on(surface, re, over.mid())?, on(surface, re, other.mid())?];
        let take = match round {
            [true, true] => !on(fs, fb, over.mid())? && on(fs, fb, other.mid())?,
            [over_on, other_on] => !over_on && other_on,
        };
        Ok(if take { other } else { over })
    }

    /// The pieces of the round `surface` over `re` cut by end face `f` (surface `fs`): the
    /// closed forms over the face's padded box where they answer, else the general
    /// intersector's branches over its own box (row `BL14h`; a padded box can wrap a
    /// periodic surface onto itself), each certified to the resolution's approximation
    /// tolerance on its intersection and on both surfaces, as the Boolean holds its traced
    /// edges.
    fn cut_pieces(
        &self,
        surface: &Surface,
        re: &Extent2d,
        f: FaceId,
        fs: &Surface,
        [fe, raw]: [&Extent2d; 2],
        budget: &mut Budget,
    ) -> Result<Vec<CutPiece>, GeomError> {
        let e = self.edge();
        let general = GeomError::RibNeedsGeneral { edge: e, face: f };
        // the closed forms read at the approximation tolerance the pieces are certified to: a
        // plane within the zone of square to a cylinder's axis cuts it in an ellipse, not the
        // circle the zone would read, which lies off the plane by more (row `PF1006`); half a
        // resolution is always one, so `self.res` is never taken
        let fine = Resolution::new(self.res.approx()).unwrap_or(self.res);
        match analytic::intersect(surface, re, fs, fe, [Accuracy::ZERO; 2], fine) {
            // A near pair's curve ([`IntersectionCurve::near`]) is the general one's to cut: a
            // rib records no distance from the section.
            Closed::Solved(Intersection::Pieces { curves, .. })
                if curves.iter().all(|c| c.near == Length::ZERO) =>
            {
                Ok(curves
                    .into_iter()
                    .map(|p| CutPiece {
                        curve: p.curve,
                        traced: None,
                        loose: false,
                        traced_bound: None,
                        stands: None,
                    })
                    .collect())
            }
            Closed::Solved(
                Intersection::Empty | Intersection::Coincident(_) | Intersection::Mixed { .. },
            ) => Err(general),
            _ => {
                let within = self.res.approx();
                // a loose piece is refused below, so its runs are not refitted (SD293)
                let traced = scx_ssi::general::intersect_within(
                    surface,
                    re,
                    fs,
                    raw,
                    [Accuracy::ZERO; 2],
                    self.res,
                    within,
                    budget,
                    self.stop,
                )
                .map_err(|cause| match cause {
                    SsiError::Budget(x) => GeomError::Exhausted(x),
                    SsiError::Stopped => GeomError::Stopped,
                    cause => GeomError::RibTrace {
                        edge: e,
                        face: f,
                        cause,
                    },
                })?;
                let mut out = Vec::with_capacity(traced.branches.len());
                let retried = traced.owed;
                for b in traced.branches {
                    let c = &b.certificate;
                    let loose = !(c.curve.to_surfaces() <= within)
                        || c.on_surface
                            .iter()
                            .any(|o| matches!(o, TracedOn::Within(w) if !(*w <= within)));
                    let stands = [surface, fs]
                        .into_iter()
                        .zip(c.on_surface)
                        .map(|(s, o)| {
                            let on = match o {
                                TracedOn::Within(w) => w.mm(),
                                TracedOn::Exact => 0.0,
                            };
                            let chart = scx_brep::chart_gap(s, c.curve.to_surfaces())
                                .map_or(0.0, Length::mm);
                            on.max(chart)
                        })
                        .fold(0.0, f64::max);
                    out.push(CutPiece {
                        curve: Curve::Nurbs(b.curve),
                        traced: Some(b.pcurves),
                        loose,
                        traced_bound: Some((c.curve, retried)),
                        stands: Some(Length::from_mm(stands)),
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
    fn closing_net(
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
        let build = match (owed, self.proofs) {
            (Some(_), _) => Blend::to_nurbs_sampled,
            (None, Proofs::Prove) => Blend::to_nurbs_across,
            (None, Proofs::Defer) => Blend::to_nurbs_deferred,
        };
        let net = build(
            self.blend,
            open,
            self.run.joints(),
            self.run.stations(),
            self.tol,
            self.fit,
            budget,
            stop,
        )?;
        let net = if closes.is_empty() {
            net
        } else {
            net.closed(&closes)?
        };
        let basis = match owed {
            Some(owed) => Some(Basis::Sampled { owed }),
            None => net.deferred().map(|(_, basis)| basis),
        };
        Ok((net, basis))
    }

    /// Where the net is the pin's sampled fit whatever its proof would give, the proof it
    /// owes: across a face's own seam (research 80 `SE1j`, [`Owed::TraceAtSeam`]), on a
    /// trace its box test held under the rails' steps (row `BB1b`,
    /// [`Owed::TraceContraction`]), beside a mitre of two net rounds (row `BL61b`,
    /// [`Owed::MitreNet`]), or up to a closing piece on a net support (row PF840,
    /// [`Self::vanishes_on_a_net`], [`Owed::VanishingNet`]). Each is read from the run and
    /// its supports, before any net is built.
    fn sampled_net(&self) -> Option<Owed> {
        // each kind spelled out, so the sampled ledger finds its site
        match self.run.sampled() {
            Some(Owed::TraceContraction) => Some(Owed::TraceContraction),
            Some(_) => Some(Owed::TraceAtSeam),
            None if self.net == NetBy::MitreSampled => Some(Owed::MitreNet),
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
            edge: link.edge(),
            face: f,
        };
        let general = GeomError::RibNeedsGeneral {
            edge: self.edge(),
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
            proofs: Proofs::Prove,
            ..*self
        };
        let (Some(first), Some(last)) = (link.spans().first(), link.spans().last()) else {
            return Err(refused);
        };
        let span = Extent1d::new(first.t()[0], last.t()[1]).ok_or(refused)?;
        let (lnet, owed) = on
            .closing_net(span, budget, stop)
            .map_err(|cause| GeomError::Net {
                edge: link.edge(),
                cause,
            })?;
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
                edge: link.edge(),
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
        let e = self.edge();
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
                    .ok_or_else(|| GeomError::Empty { edge: self.edge() })?;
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
        ends: [EndAt; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BlendFace, GeomError> {
        let [o0, _] = overs;
        let n = self.shared_net(wide, along, o0.mid(), budget, stop)?;
        self.on_shared(&n, wide, along, overs, ends, None, budget)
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
        let e = self.edge();
        let (net, owed) = self
            .closing_net(wide, budget, stop)
            .map_err(|cause| GeomError::Net { edge: e, cause })?;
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
            (Some((s, basis)), _) => (Some(s), Some(basis)),
            (None, Some(b)) => (Some(b), None),
            (None, None) => net.far_sampled().map_or((None, None), |s| {
                (
                    Some(s),
                    Some(Basis::Sampled {
                        owed: Owed::FarNetSpan,
                    }),
                )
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
        let p = self.oriented(net, along, t)?;
        let proof = p.proof();
        let grid = p.net().clone();
        let surface = Surface::Procedural(Arc::new(p));
        Ok(SharedNet {
            surface,
            grid,
            leader,
            proof,
            net_bound,
            sampled,
            floor,
        })
    }

    /// A face on the shared net `n` (built over `wide`), its rails over `overs` and its ends
    /// at `along`'s: [`Ctx::on_net`]'s face, on a net another face may hold too (row
    /// `PF2489`). `group`, the span of the group's members' own parts where the face is one of
    /// a group's faces, the net over the group (`wide`, which runs on past the group's own ends
    /// where a member's run does, row PF1008).
    #[allow(clippy::too_many_arguments)]
    fn on_shared(
        &self,
        n: &SharedNet,
        wide: Extent1d,
        along: Extent1d,
        overs: [Extent1d; 2],
        ends: [EndAt; 2],
        group: Option<Extent1d>,
        budget: &mut Budget,
    ) -> Result<BlendFace, GeomError> {
        let e = self.edge();
        let orient = GeomError::Orient { edge: e };
        let (net_bound, floor, leader, proof) = (n.net_bound, n.floor, n.leader, n.proof);
        let mut sampled = n.sampled;
        let surface = n.surface.clone();
        let grid = &n.grid;
        let d = grid.domain();
        let (vmin, vmax) = (d.y_interval().min(), d.y_interval().max());
        let traced = net_bound.map(|b| b + self.run.bound());
        let mut rails = Vec::with_capacity(2);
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
                let (curve, copied) = match copy {
                    Some((c, gap)) => (c, gap),
                    None => (Curve::Nurbs(Arc::new(row)), 0.0),
                };
                let line =
                    Line2::new(Point2::new(0.0, v), Vec2::new(1.0, 0.0)).map_err(|_| orient)?;
                (curve, copied, Curve2::Line(line))
            };
            let (mut on_support, mut closed_form, mut bound) = self.on_support(
                s,
                face,
                &curve,
                over,
                traced,
                sampled.is_some(),
                &mut feet,
                budget,
            )?;
            if bound.is_none()
                && let Some(f) = floor
            {
                let at = Some(f + self.run.bound());
                (on_support, closed_form, bound) =
                    self.on_support(s, face, &curve, over, at, true, &mut feet, budget)?;
                if bound.is_some() {
                    sampled = Some(Basis::Sampled {
                        owed: Owed::NetSpanFloor,
                    });
                }
            }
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
        let mut rails: [FaceRail; 2] = rails.try_into().map_err(|_| orient)?;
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
        let mut out = Vec::with_capacity(2);
        for (end, (at, short)) in ends.into_iter().zip(shorts).enumerate() {
            out.push(match at {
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
                        let re = own_part(re);
                        self.round_cut(&net, Some(&re), &rails, end, Some(vertex), f, budget)?
                    };
                    FaceEnd::Cut {
                        vertex,
                        face: f,
                        rib,
                    }
                }
                // a spoke or crest end on a net is no exact section by two faces
                EndAt::Spoke(_, f, _) | EndAt::Crest(_, f, ..) => {
                    return Err(GeomError::RibNeedsGeneral { edge: e, face: f });
                }
                EndAt::Cuts(vertex, chain) => {
                    let general = GeomError::RibNeedsGeneral {
                        edge: e,
                        face: chain.head.0,
                    };
                    let (net, re) = exact_net(&surface).ok_or(general)?;
                    let re = own_part(re);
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
            });
        }
        let ends: [FaceEnd; 2] = out.try_into().map_err(|_| orient)?;
        // the cuts past the run's own span lie on the net run on there (row PF1008): it is
        // bounded there too, or the face is not, as a net not certified where a face keeps it
        let mut rails = rails;
        if sampled.is_none() && net_bound.is_some() && wide != along {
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
            edge: e,
            surface,
            exact: None,
            proof: Some(proof),
            sampled,
            rails,
            ends,
            turned: [None, None],
            ends_owed: [[None; 2]; 2],
            against: false,
            plane_group: None,
        })
    }
}

/// The rail on support `s` of an analytic round over `over`: the spine moved rigidly through the traced foot
/// at the run's middle (a line along a line, a coaxial circle along a circle), where it
/// stands within the traced rail's bound plus `tol` of the traced rail at [`CHECKS`]
/// stations.
pub(crate) fn analytic_rail(run: &Run, s: &Support, over: Extent1d, tol: f64) -> Option<Curve> {
    let at = |t: f64| s.surface().point(s.rail().point(t));
    let t0 = over.mid();
    let foot = at(t0);
    let reach = run.bound() + tol;
    let holds = |curve: &Curve| {
        (0..CHECKS).all(|k| {
            let t = over.min() + over.length() * k as f64 / (CHECKS - 1) as f64;
            (curve.point(t) - at(t)).length() <= reach
        })
    };
    // a closed form reads a single spine's own curve (row `PF2406`)
    let single = run.blend().spine().single();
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
    // a torus round whose spine is a NURBS circle about the torus's axis (row PF1631: the
    // pin classes the round `Circle` whatever its spine is stored as): the spine's coaxial
    // copy through the foot, chosen from the spine's kind; not for a run of a roll-on to an End
    // (the pin's #2406), whose rails leave the support's circle for the face they roll onto
    if let Some(ExactRound::Torus(torus)) = run.exact()
        && !(run.rolls_on(0) || run.rolls_on(1))
    {
        let f = torus.frame();
        if let Some(curve) = single.and_then(|s| {
            crate::closed::coaxial(s, (f.origin(), f.z().as_vec()), foot, (over, tol))
        }) && holds(&curve)
        {
            return Some(curve);
        }
    }
    // a rolling ball of varying radius on a straight spine (row BL56c): the rail is the
    // cone's ruling, the line through the run's end feet at the spine's rate
    if !law_varies(run.blend()) || !matches!(single, Some(Curve::Line(_))) {
        return None;
    }
    let (a, b) = (at(over.min()), at(over.max()));
    let d = (b - a) * (1.0 / over.length());
    let curve = Curve::Line(Line::new(a - d * over.min(), d).ok()?);
    holds(&curve).then_some(curve)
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
enum Off {
    /// The gap is not proved within the reach: the certified lower bound reached, where
    /// the search gave one (`None` where the projection itself refused).
    Gap(Option<f64>),
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The search was stopped.
    Stopped,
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

/// The largest same-parameter distance between `pc` on `surface` and `curve`, read at
/// [`GAP_STATIONS`] stations over `over` (the pin's sampled check, research 80 `SE1j`);
/// `None` past `reach` or where a station cannot be read, so the caller proves or refuses.
pub(crate) fn sampled_gap(
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    over: Extent1d,
    reach: f64,
) -> Option<f64> {
    let mut most = 0.0_f64;
    for i in 0..=GAP_STATIONS {
        let t = over.min() + over.length() * f64::from(i) / f64::from(GAP_STATIONS);
        let d = (surface.point(pc.point(t)) - curve.point(t)).length();
        if !d.is_finite() || d > reach {
            return None;
        }
        most = most.max(d);
    }
    Some(most)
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

/// Whether `blend` is a rolling ball whose radius varies (row `BL56c`).
fn law_varies(blend: &Blend) -> bool {
    matches!(blend.size(), scx_surface::blend::Size::Law(law)
        if law.round() == scx_surface::blend::LawRound::RollingBall && law.varies())
}

/// Whether the rolling-ball law of the two rounds at the plain join `v` has a corner there:
/// their radii's slopes along the edges, each away from `v`, do not cancel (the pin's
/// `corner_parameters` test, a share of their size). A touch circle reads the radius and its
/// slope alone, so where they cancel the two pieces' circles are one. Unread: a corner.
fn law_corner_at(body: &Brep, plan: &Plan, v: VertexId) -> bool {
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
            (Some(x), Some(y)) => (x + y).abs() > LAW_SLOPE_SHARE * (1.0 + x.abs() + y.abs()),
            _ => true,
        },
        _ => true,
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
/// found, or a cause other than a miss: [`GeomError::RunOut`].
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
    let (e, _, f, _) = at;
    let refused = GeomError::RunOut { edge: e, face: f };
    if !matches!(
        m,
        Missed::NoCrossing | Missed::PastFar(_) | Missed::Crest(_)
    ) {
        return fit_missed(m, refused);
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

/// A run-out end's failure `m` while it was judged: running out of budget or stopped stands
/// as itself, any other `refused`.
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

/// Rail `k`'s end at run-out vertex `v` on end face `f` from its crossing: a crossing past
/// its support edge's far end is a spoke end (row `BL35s`, recorded in `slot`) where
/// [`crate::runout::spoke`] holds and no other rail of the end is one, else refused.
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
        return Err(crate::runout::Missed::NoCrossing);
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
    crossed_past: &mut [bool; 2],
    owed: &mut [[Option<Owed>; 2]; 2],
    left: impl Fn(usize) -> bool,
    (tv, tol): ([f64; 2], f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), GeomError> {
    let reach = 4.0 * tol + run.bound();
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
                return Err(GeomError::RunOut {
                    edge: run.edge(),
                    face: f,
                });
            }
            // the pin's vertices failing: the rail misses the end face's surface, so the
            // End is judged as one that failed (row PF1990): where a ball whose rail still
            // ends on the face is below the blend's, it passes over the face and is refused
            // so, a chamfer as a round; otherwise the stop is read as before
            Err(crate::runout::Missed::NoCrossing) => {
                match passes_over_stopped(
                    body,
                    run,
                    (k, f, v),
                    [t_v, inner, 0.5 * (a + b)],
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
        let short = if end == 0 { t - t_v } else { t_v - t };
        if short > (b - a).abs() {
            continue;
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
    let e = run.edge();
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
/// of `run` on a plane end face `E`, each rail must reach `E` from the side of `E` the run's
/// edge lies on (read at the edge's middle; for a lone edge whose middle's feet are off
/// their faces, at its first station, `lone`, where they are on: row `PF2602`). The rail's
/// stored point at the span end nearest the edge's middle (or `lone`), more than the span's certified bound and `tol` on `E`'s far side, is a
/// rail that runs past the end face before the cut ends it, where the span's uv cell on its
/// support also lies wholly outside the support's region (the rail is off the body there, as
/// in a roll-over or a lens past the end it is not): the region the rails bound
/// on the support reaches past the end, and the round would cut into the faces beyond.
/// Refused [`GeomError::RailPastEndFace`]; decided before any face is built, from the trace,
/// not a retry. An edge within `tol` of `E` at its middle, or an end face that is not a
/// plane, is not judged.
///
/// Work: per End on a plane, one edge point and two rail points, each with a plane distance.
fn rail_past_end_face(
    body: &Brep,
    plan: &Plan,
    run: &Run,
    lone: Option<f64>,
    tol: f64,
) -> Result<(), GeomError> {
    let e = run.edge();
    let Some(edge) = body.edge(e) else {
        return Ok(());
    };
    let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(());
    };
    // only a convex round cuts into what lies past its end; a concave round past its end face
    // adds material there, which the run-out and roll-over rules judge
    if crate::corner::bend_of(plan, e) != Some(crate::Bend::Convex) {
        return Ok(());
    }
    let spans = run.spans();
    let t_m = lone.unwrap_or_else(|| interval.min() + 0.5 * interval.length());
    let mid = curve.point(t_m);
    for (end, v) in [edge.start().id(), edge.end().id()].into_iter().enumerate() {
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
        let side = (mid - o).dot(n);
        if side.abs() <= tol {
            continue;
        }
        // the rail's stored point at the span end nearest the edge's middle: inside the edge,
        // never on a stretch the march ran past the vertex
        let Some((span, at_end)) =
            spans
                .iter()
                .flat_map(|s| [(s, 0_usize), (s, 1)])
                .min_by(|a, b| {
                    let d = |(s, i): &(&scx_surface::blend::RailSpan, usize)| {
                        (s.t().get(*i).copied().unwrap_or(f64::INFINITY) - t_m).abs()
                    };
                    d(a).total_cmp(&d(b))
                })
        else {
            continue;
        };
        let inner = 3 * at_end;
        for (k, face) in run.faces().into_iter().enumerate() {
            let (Some(support), Some(c), Some(&bound)) = (
                body.face(face),
                span.controls().get(k).and_then(|c| c.get(inner)).copied(),
                span.bound().get(k),
            ) else {
                continue;
            };
            let at = (support.surface().point(c) - o).dot(n);
            // and the rail is off its support there: the span's cell, which holds both the
            // exact foot and the stored rail, lies wholly outside the support's region
            // a rail traced on past its face on purpose (`Run::past`: a roll-over, a lens past
            // the end) is not judged
            let off = !run.past().get(k).copied().unwrap_or(false)
                && span.cells().get(k).is_some_and(|cell| {
                    support.side_of_cell(*cell) == Some(scx_brep::UvSide::Outside)
                });
            if off && at * side.signum() < -(bound + tol) {
                return Err(GeomError::RailPastEndFace { edge: e, face: f });
            }
        }
    }
    Ok(())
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
    own: EdgeId,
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
            if edge.id() == own {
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
        *slot = crossed_onto(body, run.edge(), face, q, reach, budget, stop)?;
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

/// The box of `points`.
pub(crate) fn bounds(points: &[Point2]) -> Option<Extent2d> {
    let (mut lo, mut hi) = (
        Point2::new(f64::INFINITY, f64::INFINITY),
        Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for p in points {
        lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
        hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
    }
    Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y)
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

/// `b` widened by [`PAD`] of each side (and a little where a side has no width).
pub(crate) fn padded(b: &Extent2d) -> Option<Extent2d> {
    let (x, y) = (b.x_interval(), b.y_interval());
    let px = PAD * x.length() + 1e-6;
    let py = PAD * y.length() + 1e-6;
    Extent2d::from_bounds(x.min() - px, y.min() - py, x.max() + px, y.max() + py)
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
    bounds(&uv).and_then(|b| padded_in_period(surface, &b))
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

/// What a crest's cap is measured against ([`crest_at`]).
#[derive(Clone, Copy)]
struct CrestOn<'a> {
    body: &'a Brep,
    run: &'a Run,
    tol: f64,
    res: Resolution,
    stop: &'a Stop,
}

/// A crest end's cap measured from rail `k`'s `curve` over `over` on support `sk`
/// ([`Ctx::round_crest`]): `T`, `Q`, `D`, the section's plane, and the refusals made
/// in [`ready`], where the rail is found to crest, before the other rail runs on.
#[allow(clippy::too_many_arguments)]
fn crest_at(
    on: CrestOn<'_>,
    curve: &Curve,
    over: Extent1d,
    sk: FaceId,
    end: usize,
    vertex: VertexId,
    f: FaceId,
    k: usize,
    fills: bool,
    budget: &mut Budget,
) -> Result<CrestAt, GeomError> {
    budget.charge(1)?;
    let CrestOn {
        body,
        run,
        tol,
        res,
        stop,
    } = on;
    let e = run.edge();
    let refused = GeomError::RunOut { edge: e, face: f };
    let hit_err = |cause: SurfaceError| match cause {
        SurfaceError::Exhausted(x) => GeomError::Exhausted(x),
        SurfaceError::Stopped => GeomError::Stopped,
        _ => refused,
    };
    if run.blend().section() != Section::Circle {
        return Err(refused);
    }
    // the rib reach at the crest's station: the run's bound there, not over the whole run
    // (row PF1599: a loose span far along the run does not blur the cap at its end)
    let at_end = if end == 0 { over.min() } else { over.max() };
    let reach = 4.0 * tol + run.bound_at(at_end);
    let ek = body
        .vertex(vertex)
        .ok_or(refused)?
        .edges()
        .find(|x| x.fins().any(|g| g.face == sk) && x.fins().any(|g| g.face == f))
        .ok_or(refused)?;
    let scx_brep::EdgeShape::Curve {
        curve: ek_curve,
        interval,
    } = ek.shape()
    else {
        return Err(refused);
    };
    // the section at the rail's end, from it to the other rail's foot there
    let o = over;
    let t = if end == 0 { o.min() } else { o.max() };
    let [s0, s1] = run.blend().supports();
    let st = run
        .blend()
        .station_from(t, [s0.rail().point(t), s1.rail().point(t)])
        .map_err(|cause| GeomError::Station { edge: e, cause })?;
    let (c, r) = (st.centre(), st.radius());
    let tp = curve.point(t);
    let far = *st.feet().get(1 - k).ok_or(refused)?;
    // in space alone: only the section from D, below, is the round's rib
    let (arc, arc_over) = arc_between(run.blend(), e, [tp, far], c, r)?;
    // the plane's normal, toward the round's inside along the rail, then its empty side
    let n = *(tp - c).cross(far - c).normalized().ok_or(refused)?;
    let inside = curve.point(if end == 0 {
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
    let hits = scx_surface::intersect_curve(ek_curve, interval, &plane, &square, res, budget, stop)
        .map_err(hit_err)?;
    let q = nearest(hits, tp).ok_or(refused)?;
    let width = (q - tp).length();
    let grazes = GeomError::Grazes {
        edge: e,
        face: f,
        gap: width,
        fits: r - width,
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
    if let Some(near) = circle_within(c, r, [tp - c, n.cross(tp - c)], q, reach)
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
        c,
        r,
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
struct CrestAt {
    support: FaceId,
    edge: EdgeId,
    c: Point3,
    r: f64,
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
    grown: Option<Extent2d>,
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

/// Whether every vertex of the marched pcurve `on` lies in the face's uv box `b`, a
/// periodic parameter taken to the box's period (row `BL7s`), or off it by no more than
/// `reach` in space: the vertex's point on `s` within `reach` of the point of the box's
/// nearest uv to it (row PF2559). The caller's `reach` is the plan's tolerance plus the
/// run's recorded bound, both carried from the trace, no factor: a rail end on the face's
/// edge lies off it by that much at most, so its foot may sit just past the box, and the
/// rib starts there (the cone wall's single ruling round r 1.1, 1.2 and 1.3: the rail on
/// the cone ends 2.7e-8..9.4e-8 in v short of the torus face's box, its first vertex
/// 5.2e-7..1.8e-6 mm off the box against a reach of 9.8e-6..1.0e-5). A rib that follows
/// the surface on past the face (row `BL7q`) leaves the box by far more. A vertex off a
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
    c.points().iter().all(|q| {
        let q = Point2::new(q[0], q[1]);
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

/// The nearest to `p` of `runs` (each a curve over its domain, with a key), by its distance to
/// the run itself, not to the curve run on past it ([`Curve::foot_within`], row `PF1507`): a
/// run whose curve passes near `p` only beyond its ends is as far as its nearer end. One
/// budget unit per run. A run whose inversion is refused for a cause other than the budget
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

#[cfg(test)]
mod tests {
    use super::{
        Off, Projected, leaves_at, nearest_run, padded, padded_in_period, projected, within_reach,
    };
    use scx_curve::{Circle, Curve, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Length, Resolution};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::{Cylinder, Surface};

    const TOL: f64 = 1e-5;
    const REACH: f64 = 1e-4;

    /// A point just past an edge's end, within reach of it, is on the edge (the BL33 rule,
    /// row PF3169: its foot is the nearer end's); one beyond reach, or past the other end, is
    /// not. The inside-the-interval test this replaced read the first as off the edge.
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
            leaves_at(&scx_surface::blend::Spine::from(spine.clone()), end, held),
            end
        );
        assert_eq!(
            leaves_at(
                &scx_surface::blend::Spine::from(spine.clone()),
                0.0,
                [-1.2685e-12, 1.2643e-12]
            ),
            0.0
        );
        // the window's own bounds are held, what is a step outside them is not
        assert_eq!(
            leaves_at(
                &scx_surface::blend::Spine::from(spine.clone()),
                end,
                [end, end + 1e-12]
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
                leaves_at(&scx_surface::blend::Spine::from(spine.clone()), own, w).to_bits(),
                middle(w).to_bits()
            );
        }
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        assert_eq!(
            leaves_at(&scx_surface::blend::Spine::from(line.clone()), end, held).to_bits(),
            middle(held).to_bits()
        );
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

    /// Row PF2539: under [`Proofs::Defer`] a run whose net a turn mitre's solve reads is
    /// proved and fitted to the allowance; a run at a mitre of two net rounds keeps the pin's
    /// sampled fit under the caller's proofs; any other run takes the caller's proofs. Under
    /// Prove nothing is deferred.
    #[test]
    fn a_turn_mitre_s_nets_are_proved_under_defer() {
        use super::{NetBy, NetPlan};
        use scx_brep::EdgeId;
        use scx_num::cert::Proofs;
        let (round, turn, other) = (
            EdgeId::from_raw(1),
            EdgeId::from_raw(2),
            EdgeId::from_raw(3),
        );
        for proofs in [Proofs::Prove, Proofs::Defer] {
            let nets = NetPlan {
                mitred: &[round],
                turned: &[turn],
                proofs,
            };
            assert_eq!(nets.of(round), (NetBy::MitreSampled, proofs));
            assert_eq!(nets.of(turn), (NetBy::Fit, Proofs::Prove));
            assert_eq!(nets.of(other), (NetBy::Fit, proofs));
        }
        assert_eq!(NetPlan::PROVED.of(other), (NetBy::Fit, Proofs::Prove));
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
        let place = |t: f64| super::Point2::new(t, 0.0);
        let same = |p: super::Point2, q: super::Point2| (p - q).length() <= 1e-5;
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
}
