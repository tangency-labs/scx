// Written for solidcorex. Apache-2.0.
//! The closed-form run (OF4f): a ball of one radius rolled along a line between supports it
//! keeps a fixed wedge to (its round a cylinder), or about a circle's axis (its round a
//! torus coaxial with the spine), is a rigid motion of one section. Its centre is the round's
//! axis point (a cylinder's) or its centre circle's point (a torus's) at the spine's
//! parameter, and each rail is the spine's rigid copy through one foot: a line along the
//! spine, or a circle coaxial with it. Nothing is marched.
//!
//! 1. **Class.** The seed blend's [`Blend::exact`] is a cylinder along a line spine, or a
//!    torus coaxial with a circle spine, of the asked constant radius; the section is a
//!    circle. A chord about a circle spine (row `BL53`) is closed form too where its round is
//!    a coaxial cone or cylinder, or a plane square to the axis: its feet and centre are the
//!    meridian section's in closed form where both supports' meridians are lines
//!    ([`crate::meridian`]), else one certified station's at the edge's middle, and every
//!    rail is a coaxial circle. So is a conic section about a circle spine whose section
//!    turns about the spine's axis (row `SD32`), its face the revolution net. So is a chord
//!    along a line spine whose round is a plane holding the spine's direction (row `SD20`, a
//!    chamfer between planes): one certified station's feet and centre at the middle, every
//!    rail a line along the spine. Anything else is the general trace's ([`crate::trace`]).
//! 2. **Feet.** At the edge's middle the centre is inverted on each support (a closed form
//!    on every analytic surface). On a spindle's coaxial cylinder the spine supplies the
//!    radial direction before the centre is rounded. The foot must be the radius off the
//!    centre and inside its face. A ball whose feet are off its faces there is read at a joined end instead
//!    ([`Ask::from`]), where a foot is on its face's boundary, on the edge out of the join.
//!    A foot within the tolerance of a smooth seam of its face is on the face (row `PF4293`,
//!    [`on_smooth_seam`]).
//! 3. **Bound.** The rail is the spine's copy through the foot, so its distance to the
//!    exact foot curve is affine along a line and constant about a circle: the largest
//!    residual at the reach's ends and middle (the distance from the rail's point to the
//!    centre's foot, and how far that foot is off the radius) bounds it everywhere, to
//!    rounding. Twice that plus a rounding term is the run's bound. It is a closed-form
//!    claim at the rounding level, not an interval certificate; a bound past a thousandth of
//!    the tolerance is the general trace's (far from the origin, past three times the rounding
//!    term: [`most_bound`]).
//! 4. **Ends.** Each boundary edge of the rail's face (as [`crate::leaves`] takes them) is
//!    cut by the rail in closed form ([`intersect_curve`]): a crossing counts where its
//!    point is on the edge as [`crate::leaves`] judges it, and the first along each way from
//!    the middle ends the rail there, with its [`Leave`] made at once. A tangent contact or
//!    an overlap is the general trace's, but for a rail riding a smooth seam of its face
//!    ([`rides_smooth_seam`]), which crosses nothing there, and a circle rail touching a
//!    coplanar circle edge of its face while keeping to one side of it within the tolerance
//!    ([`grazes`], row PF4860: a round's rail just reaching a hole's rim) where the face
//!    across falls away from the ball ([`falls_away`]), which leaves nowhere there. A crossing read at a limit that joins nothing is
//!    sought again past it ([`inside_limit`]): a face across at a small angle has it farther
//!    in. With no crossing the rail joins the next edge or runs out at the march's limit.
//! 5. **Rails.** Each rail's pcurve on its support is [`pcurve_of`]'s closed form.
//!
//! **Poles (row `BL31b`).** Two rims close the round to a point, where no station has a
//! regular root:
//!
//! - a ball whose centre stands still on a circle spine's axis (the sphere class: a round
//!   as large as a cylinder's top, a floor round as tight as a pocket's corners) is the
//!   sphere about that centre, its foot on one support the axis point;
//! - a chord whose foot on one support is on the axis (a chamfer as large as the top) is
//!   the class's cone, its apex that foot.
//!
//! That rail is a pole: one point, its curves constant, its edge on the round collapsed.
//! The feet are the seeds' points (a centre on the axis of a support of revolution has a
//! circle of feet, so it is not inverted). A pole run is closed form only where exactly one
//! rail is a pole and the other leaves its face nowhere; a sphere or chord class without a
//! pole is the general trace's, as before, after two surface points. A grazing hit read as
//! a crossing at a join (a corner arc's rail meeting the straight wall it runs on into) is
//! passed over as a tangent one is.
//!
//! Every work unit is one inversion, one curve-surface cut or one pcurve.
//!
//! **A face's edges, listed once ([`Rims`]).** Runs share their faces (a rim of many
//! edges rounds every one on the same cap), so each face's boundary edges are listed once
//! for all the chains planned on a body, with a box tree over the surfaces across them,
//! each over its padded uv box. A rail is cut only with the surfaces whose box comes within
//! [`FAR_ZONES`] zones of the rail's: the cut's hits lie within the zone of its surface
//! over that uv box, so a surface boxed farther off has none, and passing it over changes
//! nothing but the work (a rim's far edges). Where an edge's face across has no uv box,
//! every edge of the face is cut, as the cut of that one gives the run up; on a face of
//! [`FEW_EDGES`] or fewer every edge is cut, unboxed. For a run with a pole, a
//! non-analytic neighbour is considered only via its boundary edge: the other rail
//! must be proved clear of it ([`clears_boundary`]), or the run gives way.
//! Such an edge is always sent to that test, outside the surface box tree.

// `!(x < bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_algo::box_tree::BoxTree;
use scx_brep::{Brep, EdgeId, FaceId, UvSide, VertexId};
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Deref;
use std::sync::{Arc, OnceLock};

use scx_curve::{Circle, Curve, Curve2, Inversion, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::blend::{Blend, ExactRound, Section, Size as DefSize, StationCache, Support};
use scx_surface::{
    Aim, Closest, Contact, CurveSurfaceHit, GapError, PcurveAim, PcurveFitError, Short, Sphere,
    StandIn, Surface, SurfaceError, curve_curve_gap, intersect_curve, pcurve_edge_gap, pcurve_of,
    pcurve_through, spline_pcurve,
};

use crate::graze::{Wall, breaks_wall};
use crate::leave::{self, Candidate};
use crate::link_edge::LinkEdge;
use crate::meridian::point_zero;
use crate::{Leave, TraceEnd, TraceError};

pub(crate) mod mitre;
pub(crate) mod past_end;
pub(crate) mod still;

use still::Turned;

/// The share of the tolerance a closed-form run's bound may reach near the origin
/// ([`most_bound`]).
pub(crate) const SHARE: f64 = 1e-3;

/// The share of the tolerance a closed-form run's bound, less its closing piece's fit
/// ([`Closed::fit`]), adds at most to the reach within which two new vertices are one
/// ([`crate::Run::reaching`]). Half of [`SHARE`], which
/// [`crate::meridian::rail_below_resolution`] refuses a short rail by: the other half is for the
/// rounding of the vertices' coordinates (1.5e-11 at 1e5 mm), so a rail it passes keeps its two
/// ends beside closed-form runs at any distance from the origin.
pub(crate) const REACH_SHARE: f64 = 0.5 * SHARE;

/// The share of the tolerance a closed-form run's bound may reach with a net's own distance
/// from the still ball in it ([`Closed::fit`]). It is asked of the rails' bound, before a
/// mitre's closing piece adds its own fit ([`mitre::close`]).
const NET_SHARE: f64 = 0.5;

/// How far off the radius (relative to it) the middle's foot may be.
const ON_RADIUS: f64 = 1e-9;

/// The least sine of the angle a rail crosses the surface across an edge at.
const LEAST_SINE: f64 = 1e-6;

/// The rounding term of the bound, relative to the model's scale.
const ROUNDING: f64 = 1e-12;

/// The rounding term of a bound at `scale`, the largest distance of its points from the origin.
pub(crate) fn rounding(scale: f64) -> f64 {
    ROUNDING * (1.0 + scale)
}

/// The largest bound a closed-form run at `scale` keeps: [`SHARE`] of the tolerance, or three times
/// the rounding term at that scale where that is more, past about 1.7e3 mm from the origin. The
/// term grows with the distance from the origin and says nothing about the form: 7e4 mm out it
/// is 7e-8, and held to the share's 5e-9 it left every closed form that far out to the march
/// (row PF7476: a ball that stands still in an equal corner round has no march, and was
/// refused). A bound counts the residuals twice, so three times the term lets a residual be as
/// large as it: what the round's class is decided to ([`Blend::rounding`]), and so how far a
/// pole's rail may be from the point it is taken for ([`point_zero`]). Never more than the tolerance: from
/// about 1.7e6 mm (1.7 km) out the residuals' room shrinks, and from 5e6 mm the rounding alone
/// is past it and no run is kept.
pub(crate) fn most_bound(tol: f64, scale: f64) -> f64 {
    (SHARE * tol).max((3.0 * rounding(scale)).min(tol))
}

/// A closed-form run's proof: its bound and where its rails leave their faces.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Closed {
    pub(crate) bound: f64,
    /// What of `bound` is geometry, not rounding, and not held to [`most_bound`]: a closing
    /// piece's fit to the rails ([`mitre::close`]), how far a net read as wide as a still
    /// ball stands off it ([`still::Turned::fit`]), or how far an edge stored as a spline and the
    /// rails, its copies, stray from their circles, enclosed ([`strayed`]). Naught without any.
    pub(crate) fit: f64,
    pub(crate) leaves: Vec<Leave>,
    /// The rail that is one point, where one is (row `BL31b`).
    pub(crate) pole: Option<Pole>,
    /// The centre of a ball that stands still along its edge, its blend's spine the ball's
    /// great circle ([`still`]).
    pub(crate) still: Option<Point3>,
    /// The faces across the edges a chamfer's rails were taken to touch ([`Run::held`]).
    ///
    /// [`Run::held`]: crate::Run::held
    pub(crate) held: Vec<FaceId>,
}

/// A rail that stays at one point on the spine's axis: the ball's foot there while its
/// centre stands on the axis (a sphere's pole), or a chamfer's apex.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Pole {
    /// Which rail.
    pub(crate) rail: usize,
    /// The point.
    pub(crate) point: Point3,
    /// Its parameters on the rail's support.
    pub(crate) uv: Point2,
}

/// Each face's boundary edges for the chains of one body ([`leave::candidates_of`]),
/// listed on first read (module docs, "A face's edges, listed once").
#[allow(clippy::struct_excessive_bools)] // independent readings of one body
pub(crate) struct Rims<'a> {
    body: &'a Brep,
    faces: BTreeMap<FaceId, OnceLock<Rim<'a>>>,
    /// The plan's asked edges, where it has given them ([`Rims::asked`]): a still ball's
    /// zone runs on at an end another of them leaves ([`still::open_zone`]).
    asked: Vec<EdgeId>,
    /// The sides of asked edges that roll over onto the face beyond (row `PF80`).
    rolled: Vec<crate::tangent_roll::RolledOver>,
    /// The ends of asked edges the plan settles by its roll-on to an End (row `PF1002`): an
    /// End at a smooth vertex, each edge with the vertex ([`Rims::to_ends`]).
    to_ends: Vec<(EdgeId, VertexId)>,
    /// The ends of asked edges that meet a chamfer of another pass of the same blend, each
    /// edge with the vertex ([`crate::plan::Earlier::ends`], row `PF7768`).
    meets: Vec<(EdgeId, VertexId)>,
    /// The ends of asked edges cut beside a bend tighter than the round, each edge with the vertex
    /// ([`Rims::held_at`]).
    held: BTreeSet<(EdgeId, VertexId)>,
    /// Whether the plan reads every run's stall ([`crate::trace::Run::stall`]) and settles
    /// it by a roll-on past the rail's crossing, else refuses it (row `PF1602`,
    /// [`Rims::settling_stalls`]).
    settles: bool,
    /// The analytic surfaces the plan's NURBS and offset faces stand for
    /// ([`crate::stand_in`]).
    analytic: BTreeMap<FaceId, StandIn>,
    /// Each edge's first still ball read by a face's curvature, with its question and walk,
    /// for the stations after to take where theirs walk alike ([`still::Shared`], row
    /// `PF2412`).
    still: BTreeMap<EdgeId, OnceLock<still::Shared>>,
    /// The caller's proofs, for the plan's traces (row PF3742, the decision site
    /// `SampledTrace`'s fork in `trace::run`); [`Proofs::Prove`] for rims made outside a plan.
    proofs: Proofs,
    /// [`Rims::stops`].
    stops: bool,
    /// [`Rims::cut`].
    cut: crate::earlier_cut::CutEdges,
    /// Whether a trace past its faces takes the `SampledTrace` fork too ([`Rims::whole_round`]).
    whole_round: bool,
    /// Whether the plan's operation promotes geometry ([`Rims::promoting`]).
    promotes: bool,
    /// Each asked edge's chain as the plan built it, with that chain's own ask, where the
    /// plan has given them ([`Rims::asked_chains`]), and the edge's link in it.
    chains: BTreeMap<EdgeId, (Arc<AskedChain>, usize)>,
}

/// An asked chain as the plan built it and the ask it was given (row `PF5799`): where a
/// trace reads a neighbouring chain's own offsets (`trace::concave_crossing`).
#[derive(Debug)]
pub(crate) struct AskedChain {
    /// The chain.
    pub(crate) chain: crate::Chain,
    /// Its ask's size.
    pub(crate) size: crate::Size,
    /// Its ask's section.
    pub(crate) section: Section,
}

/// A face's [`Rim`]: the shared one, or one listed for a face not in the body's list.
enum RimOf<'s, 'a> {
    Shared(&'s Rim<'a>),
    Own(Box<Rim<'a>>),
}

impl<'a> Deref for RimOf<'_, 'a> {
    type Target = Rim<'a>;

    fn deref(&self) -> &Rim<'a> {
        match self {
            Self::Shared(r) => r,
            Self::Own(r) => r,
        }
    }
}

/// One face's boundary edges (`None` where listing them failed), those whose face across
/// is NURBS, and the box tree over the surfaces across, made when a rail is first cut.
struct Rim<'a> {
    cands: Option<Vec<Candidate<'a>>>,
    nurbs: Vec<EdgeId>,
    boxes: OnceLock<Option<Boxes>>,
    /// The cylinder or torus a NURBS face is, with the proved distance ([`still`]).
    round: OnceLock<Option<(Surface, f64)>>,
}

/// The surfaces across a face's edges, each over its padded uv box: the tree over those
/// that have a box, and those that have none (cut always). `None` in [`Rim`] where some
/// face across has no uv box.
struct Boxes {
    tree: BoxTree<Extent3d>,
    items: Vec<usize>,
    unboxed: Vec<usize>,
}

impl<'a> Rims<'a> {
    /// The rims of the body's faces, each listed when first read.
    pub(crate) fn new(body: &'a Brep) -> Self {
        Self {
            body,
            faces: body.faces().map(|f| (f.id(), OnceLock::new())).collect(),
            asked: Vec::new(),
            rolled: Vec::new(),
            to_ends: Vec::new(),
            meets: Vec::new(),
            held: BTreeSet::new(),
            settles: false,
            analytic: BTreeMap::new(),
            still: body.edges().map(|e| (e.id(), OnceLock::new())).collect(),
            proofs: Proofs::Prove,
            stops: false,
            cut: crate::earlier_cut::CutEdges::default(),
            whole_round: false,
            promotes: false,
            chains: BTreeMap::new(),
        }
    }

    /// These rims with the plan's asked chains and their asks ([`AskedChain`]). Every
    /// edge of a link finds it: a neighbour's corner may stand at any of them (row `PF7118`).
    pub(crate) fn asked_chains(mut self, chains: Vec<AskedChain>) -> Self {
        for c in chains {
            let c = Arc::new(c);
            for (k, link) in c.chain.links().iter().enumerate() {
                for e in link.pieces().iter() {
                    self.chains.insert(e, (Arc::clone(&c), k));
                }
            }
        }
        self
    }

    /// The plan's chain that holds asked edge `e`, with `e`'s link in it; `None` where the
    /// plan has not given its chains.
    pub(crate) fn asked_chain(&self, e: EdgeId) -> Option<(&AskedChain, usize)> {
        self.chains.get(&e).map(|(c, k)| (&**c, *k))
    }

    /// These rims for a plan run under the caller's `proofs` (row PF3742): its traces take
    /// the decision site `SampledTrace`'s fork under them.
    pub(crate) const fn under(mut self, proofs: Proofs) -> Self {
        self.proofs = proofs;
        self
    }

    /// These rims for a plan of closed edges' rounds, each traced whole on its supports past
    /// their faces for a caller that decides on the trace as it is made (row PF7140,
    /// [`crate::crease_ring`]): its trace takes the `SampledTrace` fork, which one run past an
    /// open end does not (`trace::ChainSamples`).
    pub(crate) const fn whole_round(mut self, whole: bool) -> Self {
        self.whole_round = whole;
        self
    }

    /// Whether these are such a plan's ([`Rims::whole_round`]).
    pub(crate) const fn is_whole_round(&self) -> bool {
        self.whole_round
    }

    /// These rims for a plan whose operation promotes geometry or not
    /// ([`scx_brep::op::Cx::promotes`]): only a plan that does reads a wall revolved from an arc
    /// as the spindle torus it is (row `PF7124`).
    pub(crate) const fn promoting(mut self, promotes: bool) -> Self {
        self.promotes = promotes;
        self
    }

    /// Whether the plan's operation promotes geometry ([`Rims::promoting`]).
    pub(crate) const fn promotes(&self) -> bool {
        self.promotes
    }

    /// The proofs the plan's traces run under ([`Rims::under`]).
    pub(crate) const fn proofs(&self) -> Proofs {
        self.proofs
    }

    /// These rims with the ends of asked edges a round is traced to and no further (row
    /// `PF11513`): beside a bend tighter than it the round turns over just past them.
    pub(crate) fn held_at(mut self, held: BTreeSet<(EdgeId, VertexId)>) -> Self {
        self.held = held;
        self
    }

    /// Whether the round of `e` is traced to its end `v` and no further ([`Rims::held_at`]).
    pub(crate) fn holds(&self, e: &LinkEdge<'_>, v: VertexId) -> bool {
        !self.held.is_empty() && e.edges().iter().any(|&x| self.held.contains(&(x, v)))
    }

    /// These rims for a blend that stops at the ends of the edges picked, or not
    /// ([`crate::EndStyle`]).
    pub(crate) const fn stopping(mut self, stops: bool) -> Self {
        self.stops = stops;
        self
    }

    /// These rims for a pass of a blend whose passes before cut the edges `cut` short.
    pub(crate) fn cutting(mut self, cut: &crate::earlier_cut::CutEdges) -> Self {
        self.cut = cut.clone();
        self
    }

    /// The edges the passes before cut short ([`crate::plan::Earlier::cut`]).
    pub(crate) const fn cut(&self) -> &crate::earlier_cut::CutEdges {
        &self.cut
    }

    /// Whether the plan's blend stops at the ends of the edges picked ([`Rims::stopping`]).
    pub(crate) const fn stops(&self) -> bool {
        self.stops
    }

    /// Edge `e`'s still ball read by a face's curvature, where one was kept
    /// ([`still::Shared`]).
    pub(crate) fn still_read(&self, e: EdgeId) -> Option<&still::Shared> {
        self.still.get(&e)?.get()
    }

    /// Keeps edge `e`'s still ball read by a face's curvature for the stations after, where
    /// none is kept for the edge yet.
    pub(crate) fn keep_still(&self, e: EdgeId, read: still::Shared) {
        if let Some(slot) = self.still.get(&e) {
            slot.set(read).ok();
        }
    }

    /// These rims with the analytic surfaces the plan's faces stand for
    /// ([`crate::stand_in`]).
    pub(crate) fn standing(mut self, analytic: BTreeMap<FaceId, StandIn>) -> Self {
        self.analytic = analytic;
        self
    }

    /// The analytic surface `face` stands for, where it is a NURBS or offset face the plan
    /// read as one ([`crate::stand_in`]).
    pub(crate) fn analytic(&self, face: FaceId) -> Option<&StandIn> {
        self.analytic.get(&face)
    }

    /// These rims with the sides that roll over (row `PF80`).
    pub(crate) fn rolled(mut self, rolled: Vec<crate::tangent_roll::RolledOver>) -> Self {
        self.rolled = rolled;
        self
    }

    /// The face edge `e`'s side on `face` rolls over onto, where it does (row `PF80`).
    pub(crate) fn onto(&self, e: EdgeId, face: FaceId) -> Option<FaceId> {
        self.rolled_off(e, face).map(|r| r.onto)
    }

    /// Edge `e`'s side on `face` that rolls over its whole length, where it does (row `PF80`).
    pub(crate) fn rolled_off(
        &self,
        e: EdgeId,
        face: FaceId,
    ) -> Option<&crate::tangent_roll::RolledOver> {
        self.rolled.iter().find(|r| r.edge == e && r.off == face)
    }

    /// [`Self::rolled_off`] for a link.
    ///
    /// # Errors
    ///
    /// [`TraceError::SeveralEdges`] for a pair with an edge rolled off `face`: what it rolls
    /// onto is known for that edge alone.
    pub(crate) fn rolled_link(
        &self,
        e: &LinkEdge<'_>,
        face: FaceId,
    ) -> Result<Option<&crate::tangent_roll::RolledOver>, TraceError> {
        if let LinkEdge::One(e) = *e {
            return Ok(self.rolled_off(e, face));
        }
        for part in e.edges() {
            if self.rolled_off(part, face).is_some() {
                e.single()?;
            }
        }
        Ok(None)
    }

    /// These rims with the ends of asked edges the plan settles by its roll-on to an End.
    pub(crate) fn rolling_to(mut self, ends: Vec<(EdgeId, VertexId)>) -> Self {
        self.to_ends = ends;
        self
    }

    /// At `e`'s start and end, whether the plan settles the end by its roll-on to an End
    /// (the pin's `end_past_tangent_edge`): a march toward it that stalls after a rail left
    /// its face runs out there (the pin's #2406). Neither for an edge not asked.
    pub(crate) fn to_ends(&self, e: &LinkEdge<'_>) -> [bool; 2] {
        let Ok([a, b]) = e.ends(self.body) else {
            return [false; 2];
        };
        [(e.at_end(0), a), (e.at_end(1), b)].map(|end| self.to_ends.contains(&end))
    }

    /// These rims for the plan's traces, whose every run's stall the plan reads (row
    /// `PF1602`): a march that stalls after a rail left its face, toward any end, runs out
    /// there ([`crate::trace::Run::stall`]), and the plan settles the stall by the roll-on
    /// past that rail's crossing (`trace::roll_on`) or refuses it as before.
    pub(crate) fn settling_stalls(mut self) -> Self {
        self.settles = true;
        self
    }

    /// Whether a march that stalls after a rail left its face runs out there for the plan to
    /// settle ([`Rims::settling_stalls`]).
    pub(crate) const fn settles_stalls(&self) -> bool {
        self.settles
    }

    /// Whether the plan settles `e`'s end at `v` by its roll-on to an End.
    pub(crate) fn rolls_to_end(&self, e: EdgeId, v: VertexId) -> bool {
        self.to_ends.contains(&(e, v))
    }

    /// These rims with the ends of asked edges that meet a chamfer of another pass.
    pub(crate) fn meeting(mut self, ends: &[(EdgeId, VertexId)]) -> Self {
        self.meets = ends.to_vec();
        self
    }

    /// Whether `e`'s end at `v` meets a chamfer of another pass ([`Rims::meeting`]): it is cut
    /// on its end face, whatever edge continues `e` there.
    pub(crate) fn meets(&self, e: EdgeId, v: VertexId) -> bool {
        self.meets.contains(&(e, v))
    }

    /// These rims with the plan's asked edges.
    pub(crate) fn asked(mut self, edges: &[EdgeId]) -> Self {
        self.asked = edges.to_vec();
        self
    }

    /// Whether `e` is one of the plan's asked edges.
    pub(crate) fn is_asked(&self, e: EdgeId) -> bool {
        self.asked.contains(&e)
    }

    /// The plan's asked edges ([`Rims::asked`]).
    pub(crate) fn asked_edges(&self) -> &[EdgeId] {
        &self.asked
    }

    /// Whether an asked edge other than `own` ends at `v`: the chain runs on there into
    /// another blended edge's round (the pin's `end_runs_on`).
    pub(crate) fn runs_on(&self, v: VertexId, own: &LinkEdge<'_>) -> bool {
        self.body.vertex(v).is_some_and(|vx| {
            vx.edges()
                .any(|e| !own.covers(e.id()) && self.asked.contains(&e.id()))
        })
    }

    fn rim(&self, face: FaceId) -> RimOf<'_, 'a> {
        match self.faces.get(&face) {
            Some(cell) => RimOf::Shared(cell.get_or_init(|| Rim::of(self.body, face))),
            None => RimOf::Own(Box::new(Rim::of(self.body, face))),
        }
    }
}

impl<'a> Rim<'a> {
    fn of(body: &'a Brep, face: FaceId) -> Self {
        let Ok(cands) = leave::candidates_of(body, None, face) else {
            return Self {
                cands: None,
                nurbs: Vec::new(),
                boxes: OnceLock::new(),
                round: OnceLock::new(),
            };
        };
        let nurbs = cands
            .iter()
            .filter(|c| !c.across.is_analytic())
            .map(|c| c.edge)
            .collect();
        Self {
            cands: Some(cands),
            nurbs,
            boxes: OnceLock::new(),
            round: OnceLock::new(),
        }
    }

    /// Whether an edge of `face` other than `own` has a NURBS or a procedural face across;
    /// `None` where the face's edges other than `own` fail to list (a missing face across).
    /// A face whose every edge failed to list is listed without `own`, as it may be the
    /// one that failed. The edges `beside` are passed over ([`Ask::passed_over`]).
    fn nurbs_of(
        &self,
        body: &Brep,
        own: &LinkEdge<'_>,
        beside: [Option<EdgeId>; 2],
        face: FaceId,
    ) -> Option<bool> {
        let other = |e: EdgeId| !own.covers(e) && !beside.contains(&Some(e));
        match &self.cands {
            Some(_) => Some(self.nurbs.iter().any(|e| other(*e))),
            None => leave::candidates_beside(body, own, face)
                .ok()
                .map(|cs| (cs.iter()).any(|c| other(c.edge) && !c.across.is_analytic())),
        }
    }

    /// Whether the closed-form run gives way on `face` for a NURBS or procedural face across
    /// another edge (row `BL7n`): `true` too where the edges fail to list, as the run then does.
    fn nurbs(
        &self,
        body: &Brep,
        own: &LinkEdge<'_>,
        beside: [Option<EdgeId>; 2],
        face: FaceId,
    ) -> bool {
        self.nurbs_of(body, own, beside, face) != Some(false)
    }

    /// The face's edges other than `own` a rail boxed `rail` may cut (module docs), in the
    /// face's order; every one on a face of [`FEW_EDGES`] or fewer, or where the rail or a
    /// face across has no box.
    fn near(
        &self,
        body: &Brep,
        own: &LinkEdge<'_>,
        rail: Option<&Extent3d>,
        near: f64,
    ) -> Vec<&Candidate<'a>> {
        let Some(cands) = &self.cands else {
            return Vec::new();
        };
        if cands.len() <= FEW_EDGES {
            return cands.iter().filter(|c| !own.covers(c.edge)).collect();
        }
        let boxes = self.boxes.get_or_init(|| Boxes::of(body, cands));
        let picked = match (boxes, rail) {
            (Some(b), Some(rail)) => {
                let mut at: Vec<usize> = b
                    .tree
                    .overlapping(rail, near)
                    .into_iter()
                    .filter_map(|i| b.items.get(i).copied())
                    .chain(b.unboxed.iter().copied())
                    .collect();
                at.sort_unstable();
                at
            }
            _ => (0..cands.len()).collect(),
        };
        picked
            .into_iter()
            .filter_map(|k| cands.get(k))
            .filter(|c| !own.covers(c.edge))
            .collect()
    }
}

impl Boxes {
    fn of(body: &Brep, cands: &[Candidate<'_>]) -> Option<Self> {
        let mut boxes = Vec::with_capacity(cands.len());
        let mut items = Vec::with_capacity(cands.len());
        let mut unboxed = Vec::new();
        for (k, c) in cands.iter().enumerate() {
            // A non-analytic neighbour is tested against its boundary
            // curve and edge accuracy, not its surface box.
            if !c.across.is_analytic() {
                unboxed.push(k);
                continue;
            }
            let across = body.face(c.onto)?;
            let se = across.uv_box().and_then(|b| padded(&b))?;
            match across.surface().box_over(se) {
                Some(b) => {
                    boxes.push(b);
                    items.push(k);
                }
                None => unboxed.push(k),
            }
        }
        Some(Self {
            tree: BoxTree::new(&boxes),
            items,
            unboxed,
        })
    }
}

/// What the closed-form run is asked over: the trace's own reading of the edge.
pub(crate) struct Ask<'a, 'r> {
    pub(crate) body: &'a Brep,
    /// The body's faces' boundary edges, listed once for all its chains.
    pub(crate) rims: &'a Rims<'r>,
    pub(crate) edge: LinkEdge<'a>,
    pub(crate) faces: [FaceId; 2],
    pub(crate) lims: [f64; 2],
    pub(crate) tm: f64,
    /// The joined end's vertex, where the run starts there and not inside the edge (`tm` is
    /// that end's limit; row `PF901` group 14).
    pub(crate) from: Option<VertexId>,
    pub(crate) joins: [Option<VertexId>; 2],
    /// The chain's links across the joins, each end's.
    pub(crate) beside: [Option<EdgeId>; 2],
    pub(crate) seeds: [Point2; 2],
    pub(crate) blend: &'a Blend,
    pub(crate) tol: f64,
}

impl Ask<'_, '_> {
    /// The links' edges across the joins, where a support is a spindle's band (row `PF11237`):
    /// each arc of a rim in several has the band across its neighbour's edge too. That alone does
    /// not turn the closed run away; [`crossings`] still proves the rail clear of those edges.
    fn passed_over(&self) -> [Option<EdgeId>; 2] {
        if self.blend.supports().iter().any(|s| s.spindle().is_some()) {
            self.beside
        } else {
            [None; 2]
        }
    }
}

/// A closed-form run, ready for [`crate::Run`].
pub(crate) struct Made {
    /// The run's limits on its blend's spine: the asked ones, or a still ball's ([`still`]).
    pub(crate) lims: [f64; 2],
    pub(crate) rails: [[f64; 2]; 2],
    pub(crate) ends: [[TraceEnd; 2]; 2],
    pub(crate) blend: Blend,
    /// The round's analytic surface; `None` on a mitre seam ([`mitre`]), whose round is the
    /// net over its exact rails.
    pub(crate) exact: Option<ExactRound>,
    pub(crate) closed: Closed,
    /// The proof owed where the run's ball was read by its face's curvature (a still ball
    /// on a NURBS face, [`still`]).
    pub(crate) sampled: Option<scx_num::cert::Owed>,
    /// A mitre seam's closing piece at its tip ([`mitre::close`]), with the end it closes.
    pub(crate) close: Option<(usize, scx_surface::blend::TangentClose)>,
}

/// The ball's centre along the spine.
#[derive(Clone, Copy)]
enum Centre {
    Axis { o: Point3, z: Vec3 },
    Ring { o: Point3, z: Vec3, major: f64 },
    Fixed { c: Point3 },
}

impl Centre {
    fn at(&self, p: Point3) -> Option<Point3> {
        match *self {
            Self::Axis { o, z } => Some(o + z * (p - o).dot(z)),
            Self::Ring { o, z, major } => {
                let w = p - o;
                let radial = (w - z * w.dot(z)).normalized()?.as_vec();
                Some(o + radial * major)
            }
            Self::Fixed { c } => Some(c),
        }
    }

    /// The ball centre and, on a spindle's cylindrical wall, its exact contact in the same
    /// meridian. Inverting the centre on the cylinder would recover the angle from a vector
    /// of length `major` after adding and subtracting the axis origin. That magnifies each
    /// coordinate's rounding by wall radius / major (2e8 in #798). Both points have the
    /// same height and azimuth, so form them from the spine's radial direction instead.
    fn ball_at(&self, p: Point3, wall: &Surface, r: f64) -> Option<(Point3, Option<Point3>)> {
        if let (Self::Ring { o, z, major }, Surface::Cylinder(c)) = (*self, wall)
            && major < r
        {
            let w = p - o;
            let radial = (w - z * w.dot(z)).normalized()?.as_vec();
            return Some((o + radial * major, Some(o + radial * c.radius().mm())));
        }
        Some((self.at(p)?, None))
    }

    /// How far [`Self::ball_at`]'s contact stands off a spindle's wall at most, at any azimuth,
    /// by the wall's own axis: its distance from the ring's centre, and its tilt over the wall's
    /// radius. Three stations do not show it: a wall moved square to all three (a closed ring's
    /// lie on one line) meets their contacts and is off everywhere between. Zero for any other
    /// support, whose foot is read from the centre.
    fn off_wall(&self, wall: &Surface, r: f64) -> f64 {
        let (Self::Ring { o, z, major }, Surface::Cylinder(c)) = (*self, wall) else {
            return 0.0;
        };
        if !(major < r) {
            return 0.0;
        }
        let axis = c.frame().z().as_vec();
        let w = o - c.frame().origin();
        (w - axis * w.dot(axis)).length() + axis.cross(z).length() * c.radius().mm()
    }
}

/// One rail's crossing of a boundary edge.
struct Crossing {
    t: f64,
    k: usize,
    /// The candidate's vertex the crossing is at, within its window's reach.
    vertex: Option<VertexId>,
    at: f64,
    on_edge: Point3,
    gap: f64,
    delta: f64,
}

pub(crate) fn surface_err(e: SurfaceError) -> Option<TraceError> {
    match e {
        SurfaceError::Exhausted(x) => Some(TraceError::Exhausted(x)),
        SurfaceError::Stopped => Some(TraceError::Stopped),
        _ => None,
    }
}

/// The closed-form run (the module docs), or `None` where it does not apply and the
/// general trace takes the edge. `side` tells a support's uv against its face.
///
/// # Errors
///
/// The budget's and the stop's; a blend not made from the closed rails.
pub(crate) fn run(
    ask: &Ask<'_, '_>,
    side: impl Fn(usize, Point2) -> Result<UvSide, TraceError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Made>, TraceError> {
    // a rail the part cannot resolve is refused before any shape is built (the pin's
    // `refuse_rails_below_resolution`, #2546); one past the axis is told after the ball's
    // regularity, by the march ([`crate::trace`])
    if let Some(rail) = crate::meridian::rail_below_resolution(
        ask.body, &ask.edge, ask.blend, ask.tm, ask.tol, budget, stop,
    )? && !rail.past_axis
    {
        return Err(TraceError::RailBelowResolution {
            edge: ask.edge.named(),
            chord: rail.chord,
            resolution: rail.resolution,
            fits: rail.fits,
            point_size: rail.point_size,
        });
    }
    let mut shape = match ask.blend.section() {
        Section::Chord => match apex(ask, &side, budget, stop)? {
            Some(shape) => Some(shape),
            None => chord(ask, &side, budget, stop)?,
        },
        // a conic about a circle spine coaxial with its supports (row `SD32`): the chord's
        // feet and swept point, its face the revolution net between them
        Section::Conic(_) => chord(ask, &side, budget, stop)?,
        _ => ball(ask, &side, budget, stop)?,
    };
    // a ball that stands still is run along its own great circle; where its zone is open at
    // an end, refused before the march, naming the size below which it rolls (row `PF952`)
    // or, between two cylinders of its radius whose axes meet, along one of the two great
    // circles of its lune, the round vanishing at the lune's tip (`tip`, pin #26424)
    let mut tip = None;
    let still = match shape {
        Some(_) => None,
        None => match still::turned(ask, &side, budget, stop)? {
            Some(t) => Some(t),
            None => match still::lune(ask, &side, budget, stop)? {
                Some((t, end)) => {
                    tip = Some(end);
                    Some(t)
                }
                // a mitre seam between two cylinders of one radius: exact ellipse rails on
                // the centre's ellipse, vanishing at the seam's tip (row `PF1862`)
                None => mitre::seam(ask, &side, budget, stop)?.map(|(t, end)| {
                    tip = Some(end);
                    t
                }),
            },
        },
    };
    let margin = (ask.edge.accuracy(ask.body)).map_or(0.0, |a| crate::plan::FIT_MARGIN * a);
    if shape.is_none()
        && still.is_none()
        && let Some(still::Open {
            face,
            fits,
            partial,
            ..
        }) = still::open_where_touching(ask, budget, stop)?
    {
        // just below the face's radius the ball rolls, but its round may still have no
        // section between the edge's ends: then the size named is the one at which it first
        // has one (#14846); not read for a face as wide along part of the edge only (#2652)
        let past = if partial {
            None
        } else {
            past_end::past_an_end(ask, Some(fits + margin), budget, stop)?
                .filter(|p| p.radius < fits + margin)
        };
        let fits = match past {
            Some(p) => past_end::fit(ask, p.radius, margin, budget, stop)?.unwrap_or(fits),
            None => fits,
        };
        return Err(TraceError::OffsetCollapses {
            edge: ask.edge.named(),
            face,
            fits,
        });
    }
    // after the collapsed offsets, a ball every one of whose positions on the faces lies
    // past an end: refused before the march, naming the size whose round has a section
    // between the ends less the fit margin (the pin's `refuse_balls_past_an_end`, #14846)
    if let Some(past) = past_end::past_an_end(ask, None, budget, stop)? {
        return Err(TraceError::RollsPastEnd {
            edge: ask.edge.named(),
            at: past.at,
            fits: past_end::fit(ask, past.radius, margin, budget, stop)?,
        });
    }
    let mut centre = None;
    let mut sampled = None;
    let mut fit = 0.0;
    let own;
    let ask = match still {
        Some(Turned {
            centre: c,
            blend,
            lims,
            tm,
            shape: turned,
            sampled: owed,
            fit: apart,
        }) => {
            fit = apart;
            shape = Some(turned);
            centre = c;
            sampled = owed;
            own = blend;
            &Ask {
                lims,
                tm,
                blend: &own,
                ..*ask
            }
        }
        None => ask,
    };
    let blend = ask.blend;
    let Some(spine) = blend.spine().single() else {
        return Ok(None);
    };
    let res = ask.body.resolution();
    let Some(reach) = Extent1d::new(ask.lims[0], ask.lims[1]) else {
        return Ok(None);
    };
    let supports = blend.supports();
    let Some(Shape {
        rails: rails3,
        bound,
        strays,
        scale,
        round,
        pole,
        rim: ridden,
    }) = shape
    else {
        return Ok(None);
    };
    // a pole stands for the old edge only where the run is joined at both ends to links on
    // the pole's support (a closed rim, a pocket floor's walls): their rails there carry the
    // pole on, since a join's section is shared. At an unjoined end, or a join onto another
    // pair of faces, the support's other edges still meet the old end, which the pole does
    // not reach, so the general trace decides
    if let Some(p) = &pole
        && !held_on(ask, p.rail)
    {
        return Ok(None);
    }
    // a net read as wide as the ball stands off it by its own fit, which the bound counts: under
    // Prove a side's round is a net to 6e-8 of the canal it stands for (row PF7913)
    fit += strays;
    let held = fit == 0.0 || bound <= NET_SHARE * ask.tol;
    if !(held && bound - fit <= most_bound(ask.tol, scale)) {
        return Ok(None);
    }

    // each rail's ends: the first crossing of a boundary edge each way, else the limits
    let mut rails = [ask.lims; 2];
    let mut ends = [[TraceEnd::RunsOut { t: ask.tm }; 2]; 2];
    let mut leaves = Vec::new();
    let mut held = Vec::new();
    let unmet = |end: usize| {
        let lim = ask.lims.get(end).copied().unwrap_or(ask.tm);
        match ask.joins.get(end).copied().flatten() {
            Some(vertex) => (lim, TraceEnd::Join { vertex }),
            None => (lim, TraceEnd::RunsOut { t: lim }),
        }
    };
    // a lune's rails run from the joined end's section to the tip on their faces, met there
    // by the faces' own edges, which they touch: no crossing is cut
    let tip_vertex = tip.and_then(|end| {
        let [start, stop] = ask.edge.ends(ask.body).ok()?;
        Some((end, if end == 0 { start } else { stop }))
    });
    if tip.is_some() && tip_vertex.is_none() {
        return Ok(None);
    }
    for (j, rail) in rails3.iter().enumerate() {
        if let Some((tip_end, vertex)) = tip_vertex {
            for end in 0..2 {
                let (t_end, how) = if end == tip_end {
                    let lim = ask.lims.get(end).copied().unwrap_or(ask.tm);
                    (lim, TraceEnd::Vanishes { vertex })
                } else {
                    unmet(end)
                };
                if let (Some(run), Some(e)) = (rails.get_mut(j), ends.get_mut(j))
                    && let (Some(x), Some(y)) = (run.get_mut(end), e.get_mut(end))
                {
                    *x = t_end;
                    *y = how;
                }
            }
            continue;
        }
        let Rail3::Curve(rail) = rail else {
            // a pole crosses no edge: it holds to the limits, as the other rail's run
            for end in 0..2 {
                let (t_end, how) = unmet(end);
                if let (Some(run), Some(e)) = (rails.get_mut(j), ends.get_mut(j))
                    && let (Some(x), Some(y)) = (run.get_mut(end), e.get_mut(end))
                {
                    *x = t_end;
                    *y = how;
                }
            }
            continue;
        };
        let face = ask
            .faces
            .get(j)
            .copied()
            .ok_or_else(|| TraceError::NotTwoFaces {
                edge: ask.edge.named(),
            })?;
        let rim = ask.rims.rim(face);
        // A hit with a NURBS or procedural face needs the general trace's
        // certified system (row `BL7n`). With a pole there may be no march.
        // Let `crossings` prove the remaining rail clear of such edges.
        if pole.is_none() && rim.nurbs(ask.body, &ask.edge, ask.passed_over(), face) {
            return Ok(None);
        }
        let own;
        let cands: Vec<&Candidate<'_>> = if rim.cands.is_some() {
            let near = FAR_ZONES * ask.body.resolution().zone().mm();
            rim.near(ask.body, &ask.edge, rail_box(rail, &reach).as_ref(), near)
        } else {
            // the face's list failed on the run's own edge only: listed without it
            let Ok(cs) = leave::candidates_beside(ask.body, &ask.edge, face) else {
                return Ok(None);
            };
            own = cs;
            own.iter().collect()
        };
        let Some(hits) = crossings(
            ask,
            face,
            (rail, (&rails3, j)),
            &mut held,
            &reach,
            &cands,
            bound,
            &ridden,
            budget,
            stop,
        )?
        else {
            return Ok(None);
        };
        let mut starts = hits
            .iter()
            .filter(|h| (h.t - ask.tm).abs() <= 2.0 * h.delta);
        let at_start = starts.next();
        // crossings at the start onto two faces (through a vertex of the face's boundary):
        // which one the rail leaves onto is not decided here, only by the order the face
        // lists its edges in; the general trace takes the edge (review 1218zz35, row PF5564)
        if let Some(s) = at_start {
            let onto = |h: &Crossing| cands.get(h.k).map(|c| c.onto);
            if starts.any(|h| onto(h) != onto(s)) {
                return Ok(None);
            }
        }
        // the rail crosses an edge where it starts: at a join, which way it leaves is not
        // decided here; elsewhere it leaves there the way it is off its face past the
        // crossing ([`start_leaves`], row PF5564)
        let leaves_at_start = match at_start {
            Some(_) if ask.from.is_some() => return Ok(None),
            Some(h) => match start_leaves(ask, &side, j, face, rail, &hits, h, budget, stop)? {
                Some(ways) => ways,
                None => return Ok(None),
            },
            None => [false; 2],
        };
        let edge_ends = ask.edge.ends(ask.body).ok();
        for end in 0..2 {
            let dir = if end == 0 { -1.0 } else { 1.0 };
            let v = edge_ends.and_then(|e| e.get(end).copied());
            let onto = |h: &Crossing| cands.get(h.k).map(|c| c.onto);
            let first = hits
                .iter()
                .filter(|h| match at_start {
                    // a crossing at the start leaves this way, or is passed
                    Some(s) if core::ptr::eq(*h, s) => leaves_at_start.get(end) == Some(&true),
                    Some(s) => dir * (h.t - ask.tm) > s.delta + h.delta,
                    None => dir * (h.t - ask.tm) > 0.0,
                })
                .min_by(|a, b| match (onto(a), onto(b)) {
                    // through a vertex: which edge comes first is not decided by the bounds
                    (Some(fa), Some(fb))
                        if a.vertex.is_some()
                            && a.vertex == b.vertex
                            && (a.t - b.t).abs() <= a.delta + b.delta =>
                    {
                        leave::through_vertex(ask.body, v, (fa, a.k), (fb, b.k))
                    }
                    _ => (dir * a.t).total_cmp(&(dir * b.t)),
                });
            let lim = ask.lims.get(end).copied().unwrap_or(ask.tm);
            let (t_end, how) = match first {
                Some(h) => {
                    if !left_past_tolerance(
                        ask,
                        (&rails3, j),
                        &hits,
                        h,
                        dir,
                        &cands,
                        bound,
                        budget,
                        stop,
                    )? {
                        // a dip within the tolerance may be a touch (the grazing rule, row
                        // `PF2434`): the general trace decides it, holding its feet there
                        return Ok(None);
                    }
                    if pole.is_some() {
                        // a rail that leaves its face while the other stands at a pole:
                        // the face's end there is not built in closed form
                        return Ok(None);
                    }
                    if (lim - h.t).abs() <= 2.0 * h.delta {
                        // a crossing at the join itself: the general trace decides it. So
                        // does one at a limit no link joins (row `SD20`): the march stops
                        // there with the rail's foot on the boundary edge, held on its face
                        // (the grazing rule), and runs out where this would leave
                        return Ok(None);
                    }
                    let Some(c) = cands.get(h.k) else {
                        return Ok(None);
                    };
                    let point = rail.point(h.t);
                    let speed = rail.jet::<1>(h.t, Approach::Above).d[0].length();
                    let lb = up(bound + speed * h.delta);
                    let vertex = leave::near_vertex(c, point, lb + c.accuracy);
                    leaves.push(Leave {
                        rail: j,
                        end,
                        t: [h.t - h.delta, h.t + h.delta],
                        point,
                        bound: lb,
                        edge: c.edge,
                        at: h.at,
                        on_edge: h.on_edge,
                        gap: h.gap,
                        onto: c.onto,
                        vertex,
                        smooth: false,
                        slight: false,
                        owed: None,
                        contact: None,
                        beside: None,
                    });
                    let bracket = [h.t - dir * h.delta, h.t + dir * h.delta];
                    (bracket[1], TraceEnd::Boundary { bracket })
                }
                None => unmet(end),
            };
            if let (Some(run), Some(e)) = (rails.get_mut(j), ends.get_mut(j))
                && let (Some(x), Some(y)) = (run.get_mut(end), e.get_mut(end))
            {
                *x = t_end;
                *y = how;
            }
        }
    }
    // leaves in rail order, then start before end (as `crate::leaves`)
    leaves.sort_by_key(|l: &Leave| (l.rail, l.end));

    // the pcurves, closed form; a pole's is its one point
    let mut made = Vec::with_capacity(2);
    for (j, (s, rail)) in supports.iter().zip(&rails3).enumerate() {
        let pc = match rail {
            Rail3::Curve(rail) => {
                let [a, b] = rails.get(j).copied().unwrap_or(ask.lims);
                let Some(over) = Extent1d::new(a.min(b), a.max(b)) else {
                    return Ok(None);
                };
                budget.charge(1)?;
                match pcurve_of(rail, s.surface(), over, res) {
                    Ok(pc) => pc,
                    // a coaxial circle on a round's net that is a spindle's band: its rows are
                    // rational arcs, whose parameter runs unevenly along the circle
                    Err(_) if s.spindle().is_some() => {
                        let Some(pc) = fitted_on(rail, s.surface(), over, res, budget, stop)?
                        else {
                            return Ok(None);
                        };
                        pc
                    }
                    // a still ball's circle inside a NURBS round's domain
                    Err(_) if matches!(s.surface(), Surface::Nurbs(_)) => {
                        let mid = rail.point(over.mid());
                        let through = foot_on(s.surface(), mid, None, budget, stop)?
                            .and_then(|(uv, _)| pcurve_through(rail, s.surface(), uv, over, res));
                        let pc = match through {
                            Some(pc) => Some(pc),
                            None => traced_on(rail, s.surface(), over, res, budget, stop)?,
                        };
                        let Some(pc) = pc else {
                            return Ok(None);
                        };
                        pc
                    }
                    Err(_) => return Ok(None),
                }
            }
            Rail3::Point(_) => {
                let Some(pc) = pole.and_then(|p| constant2(p.uv)) else {
                    return Ok(None);
                };
                pc
            }
        };
        made.push(s.with_rail(pc));
    }
    let Ok(pair) = <[Support; 2]>::try_from(made) else {
        return Ok(None);
    };
    let out = Blend::new(pair, spine.clone(), blend.size().clone(), blend.section())
        .map_err(|cause| TraceError::Blend { cause })?
        .narrowing_as(blend);
    // a run with no analytic round is closed form only on a mitre seam's exact rails, or a
    // conic section turning about its circle spine's axis (row `SD32`): its face is the net
    // over them (row `PF1862`), the revolution net for the conic
    let exact = round.or_else(|| out.exact());
    let revolves = matches!(out.section(), Section::Conic(_))
        && Extent1d::new(ask.lims[0], ask.lims[1]).is_some_and(|reach| out.revolves(reach));
    let mut bound = bound;
    let mut close = None;
    if exact.is_none() && !revolves {
        // a mitre seam's net closes on its tip by the pin's tangent piece, from a knot
        // placed from the closed form (ruled 12-07, option (a))
        let (Some(end), None) = (tip, centre) else {
            return Ok(None);
        };
        let (Some(&t_tip), Some(&t_far)) = (ask.lims.get(end), ask.lims.get(1 - end)) else {
            return Ok(None);
        };
        let room = ask.tol - bound;
        let Some((piece, gap)) = mitre::close(ask, &out, &rails3, (t_tip, t_far), room)? else {
            return Ok(None);
        };
        bound = up(bound + gap);
        fit = up(fit + gap);
        close = Some((end, piece));
    }
    Ok(Some(Made {
        lims: ask.lims,
        rails,
        ends,
        blend: out,
        exact,
        closed: Closed {
            bound,
            fit,
            leaves,
            pole,
            still: centre,
            held,
        },
        sampled,
        close,
    }))
}

/// The sections [`traced_on`] takes along the circle.
const TRACED: usize = 65;

/// The pcurve of a still ball's circle `rail` on a NURBS round whose iso it is across a span
/// break (row `PF1021`), where no one span's arc carries it ([`pcurve_through`]). The pin
/// traces the round there (#2652, `fillet_exact.rs` `ball_on_face_along_arc`): the ball's
/// sections at the still centre, its feet on the round along the contact arc, give the
/// pcurve. Here the feet are the circle's own points, found on the round section by section
/// (each from the last), and the pcurve is the cubic through their parameters, held to the
/// tolerance by a certified bound on its same-parameter gap ([`pcurve_edge_gap`]). `None`
/// where a foot is not on the round within the tolerance or the bound is not proved within
/// it: the run then is not closed form.
fn traced_on(
    rail: &Curve,
    surface: &Surface,
    over: Extent1d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Curve2>, TraceError> {
    let tol = res.approx().mm();
    let (lo, hi) = (over.min(), over.max());
    let mut ts = Vec::with_capacity(TRACED);
    let mut uvs = Vec::with_capacity(TRACED);
    let mut near = None;
    for i in 0..TRACED {
        let t = match i {
            0 => lo,
            i if i == TRACED - 1 => hi,
            i => lo + (hi - lo) * (i as f64 / (TRACED - 1) as f64),
        };
        let p = rail.point(t);
        let Some((uv, foot)) = foot_on(surface, p, near, budget, stop)? else {
            return Ok(None);
        };
        if !((foot - p).length() <= tol) {
            return Ok(None);
        }
        near = Some(uv);
        ts.push(t);
        uvs.push([uv.x, uv.y]);
    }
    let end = scx_nurbs::fit::End::Point;
    let Ok(fit) = scx_nurbs::fit::interpolate(&uvs, &ts, 3, &end, &end) else {
        return Ok(None);
    };
    let Ok(fit) = fit.into_curve() else {
        return Ok(None);
    };
    let pc = Curve2::Nurbs(Arc::new(fit));
    // a straddle within [`scx_surface::NEAR`] of `tol` is not proved (PF1895)
    match pcurve_edge_gap(surface, &pc, rail, &over, Aim::near(tol), budget, stop) {
        Ok(b) if b.exceeds(tol) == Some(false) => Ok(Some(pc)),
        Err(GapError::Undecided {
            why: Short::Exhausted(e),
            ..
        }) => Err(TraceError::Exhausted(e)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(TraceError::Stopped),
        _ => Ok(None),
    }
}

/// The pcurve of the coaxial circle `rail` on a spindle's band (row `PF11237`), fitted within the
/// tolerance with a certified bound ([`spline_pcurve`]), as the rail writer fits it on such a net.
/// `None` where no fit is certified: the run then is not closed form.
fn fitted_on(
    rail: &Curve,
    surface: &Surface,
    over: Extent1d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Curve2>, TraceError> {
    let aim = PcurveAim::within(res.approx().mm());
    match spline_pcurve(rail, surface, over, aim, res, budget, stop) {
        Ok(fit) => Ok(Some(fit.curve())),
        Err(PcurveFitError::Exhausted(e)) => Err(TraceError::Exhausted(e)),
        Err(PcurveFitError::Stopped) => Err(TraceError::Stopped),
        Err(_) => Ok(None),
    }
}

/// One rail of a closed-form run: the spine's rigid copy through its foot, or the one point
/// its foot stays at (a pole of the round).
enum Rail3 {
    Curve(Curve),
    Point(Point3),
}

/// The rails, the bound and (where a rail is a pole) the round with its pole there.
struct Shape {
    rails: Vec<Rail3>,
    bound: f64,
    /// What of `bound` is how far the spine, a spline, and the rails, its copies, stray from their
    /// circles, enclosed ([`strayed`]): geometry, not rounding ([`Closed::fit`]). Naught for any
    /// other.
    strays: f64,
    /// The largest distance of the rails' points from the origin, at least: the bound's
    /// rounding term is read at it ([`rounding`]).
    scale: f64,
    round: Option<ExactRound>,
    pole: Option<Pole>,
    /// The edges a rail whose foot is not inside its face runs on ([`onto_rim`]): one closed
    /// edge, or open arcs that end to end are the rail's whole reach.
    rim: Vec<EdgeId>,
}

/// The rolling ball's rails (steps 1 to 3): about a line or a circle's axis, or, a ball
/// whose centre stays on a circle spine's axis, with one rail the pole its foot stays at on
/// that axis (row `BL31b`).
fn ball(
    ask: &Ask<'_, '_>,
    side: &impl Fn(usize, Point2) -> Result<UvSide, TraceError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Shape>, TraceError> {
    let blend = ask.blend;
    // a constant radius, or a constant chord width whose wedge the class holds fixed (its
    // radius the round's)
    let asked = match (blend.size(), blend.section()) {
        (DefSize::Constant(r), Section::Circle) => Some(r.mm()),
        (DefSize::ChordWidth(_), Section::Circle) => None,
        _ => return Ok(None),
    };
    let Some(spine) = blend.spine().single() else {
        return Ok(None);
    };
    let exact = blend.exact();
    let Some((centre, r)) = centre_of(spine, exact, asked) else {
        return Ok(None);
    };
    if let Centre::Fixed { c } = centre {
        return dome(ask, side, c, r, budget, stop);
    }
    let [lo, hi] = ask.lims;
    let mut rails3 = Vec::with_capacity(2);
    let mut bound = 0.0_f64;
    let mut scale = r;
    for (j, s) in blend.supports().iter().enumerate() {
        let Some((c, contact)) = centre.ball_at(spine.point(ask.tm), s.surface(), r) else {
            return Ok(None);
        };
        let seed = ask.seeds.get(j).copied();
        let Some(foot) = foot_on(s.surface(), contact.unwrap_or(c), seed, budget, stop)? else {
            return Ok(None);
        };
        if !(((foot.1 - c).length() - r).abs() <= ON_RADIUS * (1.0 + r)) {
            return Ok(None);
        }
        let Some(rail) = rigid(spine, foot.1, ask.tm) else {
            return Ok(None);
        };
        if side(j, foot.0)? != UvSide::Inside {
            let Some(&face) = ask.faces.get(j) else {
                return Ok(None);
            };
            if !on_join_edge(ask.rims, &ask.edge, ask.from, face, foot.1, budget, stop)?
                && !on_smooth_seam(ask, face, foot.1, r, budget, stop)?
                && !on_grazed_rim(ask, face, &rail, foot.1, budget)?
            {
                return Ok(None);
            }
        }
        let off_wall = centre.off_wall(s.surface(), r);
        for t in [lo, ask.tm, hi] {
            let p = rail.point(t);
            let Some((c, contact)) = centre.ball_at(spine.point(t), s.surface(), r) else {
                return Ok(None);
            };
            let Some(f) = foot_on(s.surface(), contact.unwrap_or(c), None, budget, stop)? else {
                return Ok(None);
            };
            // Count any discrepancy between the meridian and the actual support, too.
            if let Some(q) = contact {
                bound = bound.max(q.distance(f.1));
            }
            bound = bound.max(off_wall);
            let off = ((f.1 - c).length() - r).abs();
            bound = bound.max((p - f.1).length()).max(off);
            scale = scale.max(p.to_vec().length());
        }
        rails3.push(Rail3::Curve(rail));
    }
    Ok(Some(Shape {
        rails: rails3,
        bound: up(2.0 * bound + rounding(scale)),
        strays: 0.0,
        scale,
        round: None,
        pole: None,
        rim: Vec::new(),
    }))
}

/// Whether the first foot `p` on `face`, of a run along `own` that starts at the joined end
/// `from`, is on the face's boundary there: on an edge of the face out of that vertex, within
/// the edge's recorded bound (at least the zone). The round's section at a join is square to
/// the edge, so its foot on a wall is on the edge the wall ends at. A run started inside its
/// edge (`from` none) has its feet proved inside their faces, and a free end is no start.
#[allow(clippy::too_many_arguments)]
fn on_join_edge(
    rims: &Rims<'_>,
    own: &LinkEdge<'_>,
    from: Option<VertexId>,
    face: FaceId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let Some(v) = from else {
        return Ok(false);
    };
    let rim = rims.rim(face);
    let beside = rim.cands.iter().flatten();
    for c in beside.filter(|c| !own.covers(c.edge) && c.ends.iter().any(|(x, _)| *x == v)) {
        let [a, b] = c.interval;
        let Some(domain) = Extent1d::new(a, b) else {
            continue;
        };
        budget.charge(1)?;
        match c.curve.invert_within(p, Some(&domain), budget, stop) {
            Ok(i) if up(c.curve.foot_within(&domain, p, i).distance) <= c.accuracy => {
                return Ok(true);
            }
            Err(scx_curve::CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(scx_curve::CurveError::Stopped) => return Err(TraceError::Stopped),
            _ => {}
        }
    }
    Ok(false)
}

/// Row `PF4293`: whether the foot `p` on `face`, which the face's region does not tell inside,
/// lies within the tolerance of an edge of the face across which the face runs on smoothly
/// (the knife-edge rule reads the edge `Smooth` for a ball of radius `r`): the ball touches
/// the face beyond at the same point with the same normal, so the foot is on its face. The
/// trace's first station reads its feet so (row `PF3798`, `trace::on_smooth_seam`), after the
/// pin's `tangent_rollover_supports`, which rolls a side over a smooth far edge only where its
/// contact lies past it by more than the body's tolerance. The #3553 plate's crease round at
/// 0.4 has every foot on the strip on the strip's smooth edge with the side wall.
/// perf: one nearest-edge read per foot not read inside, and the knife-edge rule on that edge
/// only where it lies within the tolerance (row PF4293)
fn on_smooth_seam(
    ask: &Ask<'_, '_>,
    face: FaceId,
    p: Point3,
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let Some(seam) = crate::trace::edge_within(ask.body, face, p, ask.tol, budget, stop)? else {
        return Ok(false);
    };
    smooth_seam(ask, seam, r, budget, stop)
}

/// Row PF4860: whether the face across `edge`, a circle edge of the rolled edge's face that
/// its rail grazes, leaves the face on the side away from the ball, so the ball touching the
/// face there meets nothing of it: proved bends of opposite sense, the rolled edge's and
/// `edge`'s. A concave round's ball stands outside the material, and a convex rim's face
/// turns into it (a hole's wall below a plate's top); a convex round's ball stands inside,
/// and a concave rim's face turns out of it. A rim turning toward the ball (a boss's wall
/// standing up from the top a concave round rolls on) is no graze: the ball runs into that
/// face, and the run is not closed form there. Any bend not proved is read as not falling
/// away.
fn falls_away(ask: &Ask<'_, '_>, edge: EdgeId) -> bool {
    use scx_bodyq::Convexity::{Concave, Convex};
    let bend = |e| scx_bodyq::convex_mid(ask.body, e, GRAZE_SMOOTH).ok();
    // both edges of a pair bend one way, or its bend is not proved
    let [first, last] = ask.edge.edges();
    let own = bend(first).filter(|b| first == last || bend(last).as_ref() == Some(b));
    matches!(
        (own, bend(edge)),
        (Some(Concave), Some(Convex)) | (Some(Convex), Some(Concave))
    )
}

/// The smooth angle the bends [`falls_away`] reads are proved past: any sharp edge's.
const GRAZE_SMOOTH: f64 = 1e-6;

/// Row PF4860: whether the first foot `p` on `face`, read on the face's boundary, is where
/// the circle `rail` through it touches a circle edge of the face that it grazes ([`grazes`]):
/// `p` within the tolerance (and the edge's accuracy) of that edge's circle, and the rail on
/// one side of it within the same. The rail then keeps to the face there (the grazing rule,
/// as step 4 reads the touch), and the foot is on the face as the edge's own points are. A
/// round whose rail just reaches a hole's rim, with the middle of its edge square to the
/// touch, has its first foot there.
fn on_grazed_rim(
    ask: &Ask<'_, '_>,
    face: FaceId,
    rail: &Curve,
    p: Point3,
    budget: &mut Budget,
) -> Result<bool, TraceError> {
    let rim = ask.rims.rim(face);
    for c in rim
        .cands
        .iter()
        .flatten()
        .filter(|c| !ask.edge.covers(c.edge))
    {
        let Curve::Circle(e) = c.curve else {
            continue;
        };
        budget.charge(1)?;
        let within = up(ask.tol + c.accuracy);
        if up(circle_distance(e, p)) <= within
            && grazes(rail, c.curve, within)
            && falls_away(ask, c.edge)
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// How far `p` is from the circle `e`, in closed form (to rounding): the hypotenuse of its
/// height over `e`'s plane and its distance from `e`'s axis less the radius.
fn circle_distance(e: &Circle, p: Point3) -> f64 {
    let d = p - e.frame().origin();
    let n = e.frame().z().as_vec();
    let along = d.dot(n);
    let radial = (d - n * along).length();
    fmath::hypot(along, radial - e.radius().mm())
}

/// Whether `edge`, a boundary edge of a support's face, is a smooth seam other than the run's
/// own edge: the knife-edge rule reads it `Smooth` for a ball of radius `r`.
fn smooth_seam(
    ask: &Ask<'_, '_>,
    edge: EdgeId,
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    if ask.edge.covers(edge) {
        return Ok(false);
    }
    match crate::sides(ask.body, edge, r, budget, stop) {
        Err(TraceError::Smooth { .. }) => Ok(true),
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => Err(e),
        _ => Ok(false),
    }
}

/// Row `PF4293`: whether `rail`, found lying on the surface across the candidate's edge over
/// `t` (an overlap, step 4), rides that edge: a smooth seam of its face ([`smooth_seam`]) for
/// the run's constant radius, the rail's point in the middle of the overlap within the
/// tolerance (and the edge's accuracy) of the edge over its interval. The rail is on both
/// the face's surface and the surface across, which meet along the seam, so it runs on the
/// seam and leaves the face nowhere there: on the face, as its first foot was read
/// ([`on_smooth_seam`]). A crossing of another edge where it leaves the seam is still cut,
/// and a tangent contact is still the general trace's.
fn rides_smooth_seam(
    ask: &Ask<'_, '_>,
    rail: &Curve,
    t: &Extent1d,
    c: &Candidate<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let (DefSize::Constant(r), Section::Circle) = (ask.blend.size(), ask.blend.section()) else {
        return Ok(false);
    };
    let Some(domain) = Extent1d::new(c.interval[0], c.interval[1]) else {
        return Ok(false);
    };
    let p = rail.point(t.mid());
    budget.charge(1)?;
    let near = match c.curve.invert_within(p, Some(&domain), budget, stop) {
        Ok(Inversion::Inside(f)) => up(f.distance) <= ask.tol + c.accuracy,
        Err(scx_curve::CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
        Err(scx_curve::CurveError::Stopped) => return Err(TraceError::Stopped),
        Ok(Inversion::Outside(_)) | Err(_) => false,
    };
    Ok(near && smooth_seam(ask, c.edge, r.mm(), budget, stop)?)
}

/// The ball that stands still on a circle spine's axis (row `BL31b`): the round is the
/// sphere about its centre `c`, closed form only where one foot is on the axis (the pole,
/// where the round closes to a point). The feet are the seeds' points (the centre's foot on
/// a support of revolution about the same axis is any point of a circle, so it is not
/// inverted for): each must be `r` from the centre with the support's normal along the
/// radius there. The other rail is the spine's rigid copy through its foot; the bound is
/// how far it is off its support and off the sphere at the reach's ends and middle.
fn dome(
    ask: &Ask<'_, '_>,
    side: &impl Fn(usize, Point2) -> Result<UvSide, TraceError>,
    c: Point3,
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Shape>, TraceError> {
    let blend = ask.blend;
    let Some(spine) = blend.spine().single() else {
        return Ok(None);
    };
    let (Some(ExactRound::Sphere(k)), [s0, s1]) = (blend.exact(), blend.supports()) else {
        return Ok(None);
    };
    let supports = [s0, s1];
    let feet = [(0, s0), (1, s1)].map(|(j, s)| {
        let uv = ask.seeds.get(j).copied().unwrap_or(Point2::ORIGIN);
        (uv, s.surface().point(uv))
    });
    let scale = r + c.to_vec().length();
    // the pole first: a sphere-class rim without one is the general trace's, at two points'
    // cost
    let Some((pk, off)) = pole_of(ask, spine, feet.map(|f| f.1), budget, stop)? else {
        return Ok(None);
    };
    let both = [Approach::Above, Approach::Above];
    // a foot just off its face, on its boundary (the rim rounded by the cylinder's radius and
    // height: the rail on the side is the base's rim, PF1937), is closed form only where the
    // rail runs on a whole closed edge of the face ([`onto_rim`])
    let mut rim = None;
    for (j, (s, f)) in supports.iter().zip(&feet).enumerate() {
        let d = f.1 - c;
        if !((d.length() - r).abs() <= ON_RADIUS * (1.0 + r)) {
            return Ok(None);
        }
        let Some(n) = s.surface().normal(f.0, both) else {
            return Ok(None);
        };
        if !(n.as_vec().cross(d).length() <= ON_RADIUS * (1.0 + r)) {
            return Ok(None);
        }
        match side(j, f.0)? {
            UvSide::Inside => {}
            UvSide::Near | UvSide::Outside if j != pk => rim = Some(j),
            UvSide::Near | UvSide::Outside => return Ok(None),
        }
    }
    let Some(&tip) = feet.get(pk) else {
        return Ok(None);
    };
    let Some(round) = pole_sphere(c, r, tip.1, k.sense()) else {
        return Ok(None);
    };
    let [lo, hi] = ask.lims;
    // how far the point is from the rail it stands for and from the sphere
    let mut bound = off.max(((tip.1 - c).length() - r).abs());
    let mut scale = scale;
    let mut rails3 = Vec::with_capacity(2);
    for (j, (s, f)) in supports.iter().zip(&feet).enumerate() {
        if j == pk {
            rails3.push(Rail3::Point(tip.1));
            continue;
        }
        let Some(rail) = rigid(spine, f.1, ask.tm) else {
            return Ok(None);
        };
        for t in [lo, ask.tm, hi] {
            let p = rail.point(t);
            let Some(g) = foot_on(s.surface(), p, None, budget, stop)? else {
                return Ok(None);
            };
            bound = bound
                .max((p - g.1).length())
                .max(((p - c).length() - r).abs());
            scale = scale.max(p.to_vec().length());
        }
        rails3.push(Rail3::Curve(rail));
    }
    let mut bound = up(2.0 * bound + rounding(scale));
    let mut ridden = Vec::new();
    if let Some(j) = rim {
        let Some((on, edges)) = onto_rim(ask, j, &mut rails3, bound, budget, stop)? else {
            return Ok(None);
        };
        bound = on;
        ridden = edges;
    }
    Ok(Some(Shape {
        rails: rails3,
        bound,
        strays: 0.0,
        scale,
        round: Some(round),
        pole: Some(Pole {
            rail: pk,
            point: tip.1,
            uv: tip.0,
        }),
        rim: ridden,
    }))
}

/// The chamfer to an apex (row `BL31b`): a chord section on a circle spine whose foot on one
/// support is on the spine's axis at the middle is the cone the class gives, its apex that
/// foot. The other rail is the spine's rigid copy through its foot; the bound is how far
/// that rail is off its support and off the cone at the reach's ends and middle.
fn apex(
    ask: &Ask<'_, '_>,
    side: &impl Fn(usize, Point2) -> Result<UvSide, TraceError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Shape>, TraceError> {
    let blend = ask.blend;
    let Some(spine) = blend.spine().single() else {
        return Ok(None);
    };
    if !matches!(spine, Curve::Circle(_)) {
        return Ok(None);
    }
    let supports = blend.supports();
    let feet = [0, 1].map(|j| {
        let uv = ask.seeds.get(j).copied().unwrap_or(Point2::ORIGIN);
        supports.get(j).map(|s| (uv, s.surface().point(uv)))
    });
    let [Some(f0), Some(f1)] = feet else {
        return Ok(None);
    };
    let feet = [f0, f1];
    let scale = f0.1.to_vec().length().max(f1.1.to_vec().length());
    let Some((k, off)) = pole_of(ask, spine, feet.map(|f| f.1), budget, stop)? else {
        return Ok(None);
    };
    let Some(ExactRound::Cone(cone)) = blend.exact() else {
        return Ok(None);
    };
    let tip = feet.get(k).copied().unwrap_or(f0);
    // how far the point is from the rail it stands for and from the cone's own pole
    let mut bound = off.max((cone.pole().point - tip.1).length());
    // a foot just off its face, on its boundary (a cylinder's rim chamfered by its height: the
    // rail on the side is the base's rim, PF1937), is closed form only where the rail runs on
    // a whole closed edge of the face ([`onto_rim`])
    let mut rim = None;
    for (j, f) in feet.iter().enumerate() {
        match side(j, f.0)? {
            UvSide::Inside => {}
            UvSide::Near | UvSide::Outside if j != k => rim = Some(j),
            UvSide::Near | UvSide::Outside => return Ok(None),
        }
    }
    let round = Surface::Cone(cone);
    let [lo, hi] = ask.lims;
    let mut scale = scale;
    let mut rails3 = Vec::with_capacity(2);
    for (j, (s, f)) in supports.iter().zip(feet).enumerate() {
        if j == k {
            rails3.push(Rail3::Point(tip.1));
            continue;
        }
        let Some(rail) = rigid(spine, f.1, ask.tm) else {
            return Ok(None);
        };
        for t in [lo, ask.tm, hi] {
            let p = rail.point(t);
            for on in [s.surface(), &round] {
                let Some(g) = foot_on(on, p, None, budget, stop)? else {
                    return Ok(None);
                };
                bound = bound.max((p - g.1).length());
            }
            scale = scale.max(p.to_vec().length());
        }
        rails3.push(Rail3::Curve(rail));
    }
    let mut bound = up(2.0 * bound + rounding(scale));
    let mut ridden = Vec::new();
    if let Some(j) = rim {
        let Some((on, edges)) = onto_rim(ask, j, &mut rails3, bound, budget, stop)? else {
            return Ok(None);
        };
        bound = on;
        ridden = edges;
    }
    Ok(Some(Shape {
        rails: rails3,
        bound,
        strays: 0.0,
        scale,
        round: Some(ExactRound::Cone(cone)),
        pole: Some(Pole {
            rail: k,
            point: tip.1,
            uv: tip.0,
        }),
        rim: ridden,
    }))
}

/// A chamfer about a circle's axis with no pole (row `BL53`): a chord section of the circle
/// class (both supports of revolution about the spine's axis) is the [`Cone`], [`Cylinder`]
/// or [`Plane`] the chord between the feet sweeps ([`Blend::exact`]), and the point the feet
/// are its offsets from (the ball's centre for a constant size) sweeps a circle coaxial with
/// the spine. Where both supports' meridians are lines, the meridian section gives that
/// point, its offsets and the feet in closed form ([`crate::meridian`], the pin's #2546
/// reading: a station's certified box widens as a rail nears the axis, which left a chamfer
/// nearly as wide as its round to the march). Otherwise one certified station at the middle
/// gives them (the same station a march would start from). Each foot must be its offset
/// from the point and inside its face, and its rail is the spine's rigid copy through it.
/// The bound is the station's where one was read, and how far each
/// rail is off its support, off the swept point's inversion there (or its normal, [`off_contact`]), and off the round, and
/// how far that inversion is off the offset, at the reach's ends and middle.
///
/// A chord along a line spine (row `SD20`) whose round is a [`Plane`] holding the spine's
/// direction (the line class's chord, a chamfer between planes) is the same with the swept
/// point on the line through the station's centre along the spine, and each rail the
/// spine's parallel copy through its foot: both rails and the swept point are lines along
/// the spine, so the residuals are affine in `t` and the reach's ends and middle bound them,
/// as for the round along a line ([`ball`]). The march pays a certified station per span
/// and the rails' cell tests against the faces; this pays one station and the closed-form
/// cuts of the rails with the faces' edges (the arc-top tube's open-end chamfer, op only:
/// 59.3M instructions marched, 14.0M here; the pin 41.1M).
///
/// A conic section about a circle spine (row `SD32`, the pin's exact revolved conic of
/// `fillet_exact`) takes the same feet and swept point where its section turns about the
/// spine's axis ([`Blend::revolves`]): its face is the revolution net between the feet, so
/// there is no round to check the rails on; the residuals to the supports bound them.
///
/// [`Cone`]: scx_surface::Cone
/// [`Cylinder`]: scx_surface::Cylinder
/// [`Plane`]: scx_surface::Plane
fn chord(
    ask: &Ask<'_, '_>,
    side: &impl Fn(usize, Point2) -> Result<UvSide, TraceError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Shape>, TraceError> {
    let blend = ask.blend;
    let Some(spine) = blend.spine().single() else {
        return Ok(None);
    };
    // a circle spine's axis (and its reach), or a line spine's unit direction (row `SD20`)
    let (axis, along) = match spine {
        Curve::Circle(s) => {
            let f = s.frame();
            (
                Some((f.origin(), f.z().as_vec(), 1.0 + s.radius().mm())),
                None,
            )
        }
        Curve::Line(l) => match l.direction().normalized() {
            Some(d) => (None, Some(d.as_vec())),
            None => return Ok(None),
        },
        // a NURBS spine on a circle about the round's axis (a rim stored as a rational
        // spline, row PF4182; the pin classes the chord `Circle` from its supports whatever
        // the spine is stored as, #17875): the round's axis, the rails the spine's coaxial
        // copies ([`coaxial`], as row PF1631's torus rails)
        Curve::Nurbs(_) => {
            let f = match blend.exact() {
                Some(ExactRound::Cone(k)) => *k.frame(),
                Some(ExactRound::Cylinder(k)) => *k.frame(),
                _ => return Ok(None),
            };
            let (o, z) = (f.origin(), f.z().as_vec());
            let w = spine.point(ask.tm) - o;
            let rho = (w - z * w.dot(z)).length();
            (Some((o, z, 1.0 + rho)), None)
        }
        _ => return Ok(None),
    };
    // the round is about the spine's axis (a plane square to it): the class's axis is the
    // spine's, so the swept point's circle and the rigid rails are coaxial with the round.
    // Along a line spine the chord across the line class's wedge sweeps a plane holding the
    // spine's direction, the swept point a line along it, and the rails the spine's copies
    let about = |g: &Frame| {
        axis.is_some_and(|(o, z, reach)| {
            let w = g.origin() - o;
            z.cross(g.z().as_vec()).length() <= ON_RADIUS
                && (w - z * w.dot(z)).length() <= ON_RADIUS * reach
        })
    };
    // a conic section (row `SD32`) has no analytic round: it is closed form where its
    // section turns about the spine's axis, its net the revolution net
    // ([`Blend::revolves`]), so the rails are coaxial circles through the feet as a chord's
    let round = match (blend.section(), blend.exact(), axis, along) {
        (Section::Conic(_), _, Some(_), _) => {
            let Some(reach) = Extent1d::new(ask.lims[0], ask.lims[1]) else {
                return Ok(None);
            };
            if !blend.revolves(reach) {
                return Ok(None);
            }
            None
        }
        (Section::Conic(_), ..) => return Ok(None),
        (_, Some(ExactRound::Cone(k)), _, _) if about(k.frame()) => Some(Surface::Cone(k)),
        (_, Some(ExactRound::Cylinder(k)), _, _) if about(k.frame()) => Some(Surface::Cylinder(k)),
        (_, Some(ExactRound::Plane(k)), Some((_, z, _)), _)
            if z.cross(k.frame().z().as_vec()).length() <= ON_RADIUS =>
        {
            Some(Surface::Plane(k))
        }
        (_, Some(ExactRound::Plane(k)), _, Some(d))
            if d.dot(k.frame().z().as_vec()).abs() <= ON_RADIUS =>
        {
            Some(Surface::Plane(k))
        }
        _ => return Ok(None),
    };
    // a NURBS face across a support turns the run back to the general trace (below), so
    // that is known before any work is spent on the shape
    let nurbs = |face: FaceId| {
        let rim = ask.rims.rim(face);
        rim.nurbs_of(ask.body, &ask.edge, ask.passed_over(), face) == Some(true)
    };
    if ask.faces.iter().any(|&face| nurbs(face)) {
        return Ok(None);
    }
    // the swept point at the middle with its offsets off each support and its feet: in
    // closed form where both supports' meridians are lines ([`crate::meridian`], a claim at
    // the rounding level that the residuals below check), else the certified station, whose
    // box widens as a rail nears the axis
    let (c0, offsets, feet, mut bound) =
        if let Some(sec) = crate::meridian::section(blend, ask.tm, ask.tol, budget, stop)? {
            // a rail at or past the axis is the apex's or the march's
            let zero = match spine {
                Curve::Circle(c) => point_zero(blend, c, ask.tol),
                _ => 0.0,
            };
            if !sec.rho.iter().all(|r| *r > zero) {
                return Ok(None);
            }
            let mut feet = [(Point2::ORIGIN, Point3::ORIGIN); 2];
            for ((s, p), slot) in blend.supports().iter().zip(sec.feet).zip(&mut feet) {
                let Some(f) = foot_on(s.surface(), p, None, budget, stop)? else {
                    return Ok(None);
                };
                *slot = f;
            }
            (sec.centre, sec.offsets, feet, 0.0_f64)
        } else {
            budget.charge(1)?;
            let Ok(station) = blend.station_in(ask.tm, &mut StationCache::new()) else {
                return Ok(None);
            };
            let [u0, u1] = station.uv();
            let [p0, p1] = station.feet();
            (
                station.centre(),
                station.offsets(),
                [(u0, p0), (u1, p1)],
                station.bound(),
            )
        };
    let centre = match (axis, along) {
        (Some((o, z, _)), _) => {
            let h = (c0 - o).dot(z);
            let w = c0 - o - z * h;
            Centre::Ring {
                o: o + z * h,
                z,
                major: w.length(),
            }
        }
        (None, Some(d)) => Centre::Axis { o: c0, z: d },
        (None, None) => return Ok(None),
    };
    let [lo, hi] = ask.lims;
    let mut strays = 0.0_f64;
    let mut rails3 = Vec::with_capacity(2);
    let mut scale = offsets[0]
        .abs()
        .max(offsets[1].abs())
        .max(c0.to_vec().length());
    for (j, s) in blend.supports().iter().enumerate() {
        // a chord's offset may be signed (row `PF1864`): the point stands past a support
        // by its size, so its foot lies the offset's size from it
        let Some(r) = offsets.get(j).map(|r| r.abs()) else {
            return Ok(None);
        };
        let Some(c) = centre.at(spine.point(ask.tm)) else {
            return Ok(None);
        };
        let Some(&foot) = feet.get(j) else {
            return Ok(None);
        };
        if !(((foot.1 - c).length() - r).abs() <= ON_RADIUS * (1.0 + r)) {
            return Ok(None);
        }
        // a foot on its face's boundary at the start (a wall's foot through the edge's middle,
        // row PF5564) is on the face: the run reads which way the rail leaves there from its
        // crossings ([`start_leaves`]). Not at a join, where the next link decides
        match side(j, foot.0)? {
            UvSide::Inside => {}
            UvSide::Near if ask.from.is_none() => {}
            UvSide::Near | UvSide::Outside => return Ok(None),
        }
        let copy = match (spine, axis) {
            (Curve::Nurbs(_), Some((o, z, _))) => {
                // the copy is checked on the circle over the run's middle part round `tm`,
                // and held to the feet at the run's ends and middle below
                let h = (ask.tm - lo).min(hi - ask.tm);
                Extent1d::new(ask.tm - h, ask.tm + h)
                    .and_then(|over| coaxial(spine, (o, z), foot.1, (over, ask.tol)))
            }
            _ => rigid(spine, foot.1, ask.tm),
        };
        let Some(rail) = copy else {
            return Ok(None);
        };
        for t in [lo, ask.tm, hi] {
            let p = rail.point(t);
            let Some(c) = centre.at(spine.point(t)) else {
                return Ok(None);
            };
            let Some(g) = foot_on(s.surface(), c, None, budget, stop)? else {
                return Ok(None);
            };
            // the rail on the round, where the round is a surface
            let on_round = match &round {
                Some(round) => {
                    let Some(k) = foot_on(round, p, None, budget, stop)? else {
                        return Ok(None);
                    };
                    (p - k.1).length()
                }
                None => 0.0,
            };
            let off = ((g.1 - c).length() - r).abs();
            let mut at_foot = (p - g.1).length();
            // perf: one more inversion, only for a miss past the rounding
            if at_foot > rounding(p.to_vec().length())
                && let Some(miss) = off_contact(s.surface(), p, c, budget, stop)?
            {
                at_foot = at_foot.min(miss);
            }
            bound = bound.max(at_foot).max(on_round).max(off);
            scale = scale.max(p.to_vec().length());
        }
        rails3.push(Rail3::Curve(rail));
    }
    // beside a spindle's band the edge is a spline 5e-8 off its circle, and each rail, its copy, is
    // as much off at its own radius (row PF11237). A rail and the foot it stands for, moved with the
    // edge, are apart by no more than both: twice the most of the three, as `bound` counts it
    if blend.supports().iter().any(|s| s.spindle().is_some())
        && let Some((o, z, _)) = axis
        && let Some(reach) = Extent1d::new(lo, hi)
    {
        let rails = rails3.iter().filter_map(|r| match r {
            Rail3::Curve(c) => Some(c),
            Rail3::Point(_) => None,
        });
        for c in core::iter::once(spine).chain(rails) {
            let Some(off) = strayed(c, (o, z), (reach, ask.tm), budget, stop)? else {
                return Ok(None);
            };
            strays = strays.max(off);
        }
    }
    bound = bound.max(strays);
    Ok(Some(Shape {
        rails: rails3,
        bound: up(2.0 * bound + rounding(scale)),
        strays: 2.0 * strays,
        scale,
        round: None,
        pole: None,
        rim: Vec::new(),
    }))
}

/// How far `p` is from being a point of `s` with the point `c` on its normal: the larger of
/// its distance from `s` and `c`'s from the normal's line there. These are the residuals of the
/// contact, to `s` and to its normal, and no distance from `p` to the exact foot of `c`. The two
/// are alike where `c` is well off the axis of `s`; near the axis the residuals can be much the
/// smaller, for there the foot turns about the axis with the rounding of `c`, by the radius over `c`'s distance from the axis times as much
/// (row PF7476: 2e-7 for a centre 1e-4 from the axis, its coordinates 2e5), while the normal
/// at `p` does not. `None` where the inversion has no closed answer.
fn off_contact(
    s: &Surface,
    p: Point3,
    c: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, TraceError> {
    let Some((uv, on)) = foot_on(s, p, None, budget, stop)? else {
        return Ok(None);
    };
    Ok(s.normal(uv, [Approach::Above; 2])
        .map(|n| (p - on).length().max(n.as_vec().cross(p - c).length())))
}

/// How far `p` is from the axis of `c`.
fn off_axis(c: &Circle, p: Point3) -> f64 {
    let f = c.frame();
    let z = f.z().as_vec();
    let w = p - f.origin();
    (w - z * w.dot(z)).length()
}

/// Which rail of a round about a circle spine is a point on its axis, where one alone is, and
/// how far that rail or its foot of `feet` is from the axis at most. The rule is
/// [`point_zero`], read on the meridian section's own distance where there is one
/// ([`crate::meridian::section`]) and on the foot's elsewhere, the same as the refusal of a
/// rail below the resolution reads: what that took for a circle is never a point here.
fn pole_of(
    ask: &Ask<'_, '_>,
    spine: &Curve,
    feet: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(usize, f64)>, TraceError> {
    let Curve::Circle(c) = spine else {
        return Ok(None);
    };
    let off = feet.map(|p| off_axis(c, p));
    // perf: no foot within the tolerance of the axis, no point by the rule: no section made
    if !off.iter().any(|d| *d <= ask.tol) {
        return Ok(None);
    }
    let zero = point_zero(ask.blend, c, ask.tol);
    let rho = crate::meridian::section(ask.blend, ask.tm, ask.tol, budget, stop)?
        .map_or(off, |s| s.rho.map(f64::abs));
    let k = match rho.map(|r| r <= zero) {
        [true, false] => 0,
        [false, true] => 1,
        _ => return Ok(None),
    };
    let far = |d: [f64; 2]| d.get(k).copied().unwrap_or(f64::INFINITY);
    Ok(Some((k, far(rho).max(far(off)))))
}

/// The sphere about `c` of radius `r` framed so its pole `v = 1` is at `pole`: its frame's z
/// points away from there where its sense is reversed (D14).
fn pole_sphere(c: Point3, r: f64, pole: Point3, sense: Sense) -> Option<ExactRound> {
    let z = (pole - c).normalized()?.as_vec() * sense.sign();
    let hint = if z.x.abs() <= z.y.abs() && z.x.abs() <= z.z.abs() {
        Vec3::new(1.0, 0.0, 0.0)
    } else if z.y.abs() <= z.z.abs() {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let frame = Frame::new(c, z, hint)?;
    Sphere::new(frame, Length::from_mm(r), sense)
        .ok()
        .map(ExactRound::Sphere)
}

/// The constant curve at `p` in a support's parameters: a pole's rail.
pub(crate) fn constant2(p: Point2) -> Option<Curve2> {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).ok()?;
    let c = NurbsCurve::new(knots, vec![[p.x, p.y]; 2], None).ok()?;
    Some(Curve2::Nurbs(Arc::new(c)))
}

/// The constant curve at `p`: a pole's rail in space.
pub(crate) fn constant3(p: Point3) -> Option<Curve> {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).ok()?;
    let c = NurbsCurve::new(knots, vec![[p.x, p.y, p.z]; 2], None).ok()?;
    Some(Curve::Nurbs(Arc::new(c)))
}

/// The centre's path and the ball's radius where the class holds (step 1), the radius the
/// asked one where one is asked.
fn centre_of(
    spine: &Curve,
    exact: Option<ExactRound>,
    asked: Option<f64>,
) -> Option<(Centre, f64)> {
    let near =
        |a: f64| asked.is_none_or(|b| (a - b).abs() <= ON_RADIUS * (1.0 + a.abs().max(b.abs())));
    match (spine, exact?) {
        (Curve::Line(l), ExactRound::Cylinder(c)) => {
            let f = c.frame();
            let z = f.z().as_vec();
            let d = l.direction().normalized()?.as_vec();
            let r = c.radius().mm();
            (z.cross(d).length() <= ON_RADIUS && near(r))
                .then_some((Centre::Axis { o: f.origin(), z }, r))
        }
        (Curve::Circle(s), ExactRound::Torus(t)) => {
            ring(s, t.frame(), t.major().mm(), t.minor().mm()).filter(|(_, r)| near(*r))
        }
        // a spindle band (row `PF1080b`): its centre circle, as a ring torus's
        (Curve::Circle(s), ExactRound::Spindle(k)) => {
            ring(s, k.frame(), k.major().mm(), k.minor().mm()).filter(|(_, r)| near(*r))
        }
        (Curve::Circle(s), ExactRound::Sphere(k)) => {
            // the ball's centre stands on the spine's axis (a sphere-class rim, BL31b)
            let c = k.frame().origin();
            let r = k.radius().mm();
            (off_axis(s, c) <= ON_RADIUS * (1.0 + s.radius().mm().max(r)) && near(r))
                .then_some((Centre::Fixed { c }, r))
        }
        _ => None,
    }
}

/// Where the ball of the circular round `round`, at the station of `foot`, touches `on`: the
/// closed form's own contact beside a marched foot. `None` where the round is not one ball's
/// path, `on` has no closed-form nearest point, or the nearest is not one point.
pub(crate) fn contact(
    blend: &Blend,
    round: ExactRound,
    on: &Surface,
    foot: Point3,
) -> Option<Point3> {
    if blend.section() != Section::Circle {
        return None;
    }
    let (centre, _) = centre_of(blend.spine().single()?, Some(round), None)?;
    let c = centre.at(foot)?;
    let near = match on {
        Surface::Plane(s) => s.closest(c),
        Surface::Cylinder(s) => s.closest(c),
        Surface::Cone(s) => s.closest(c),
        Surface::Sphere(s) => s.closest(c),
        Surface::Torus(s) => s.closest(c),
        _ => return None,
    };
    match near {
        Closest::One(f) => Some(f.point),
        _ => None,
    }
}

/// The centre circle of a round about `f`'s axis (centres `major` from it, ball `minor`) where
/// the spine circle `s` is coaxial with it, and the ball's radius.
fn ring(s: &Circle, f: &Frame, major: f64, minor: f64) -> Option<(Centre, f64)> {
    let z = f.z().as_vec();
    let sf = s.frame();
    let w = sf.origin() - f.origin();
    let coaxial = z.cross(sf.z().as_vec()).length() <= ON_RADIUS
        && (w - z * w.dot(z)).length() <= ON_RADIUS * (1.0 + s.radius().mm());
    coaxial.then_some((
        Centre::Ring {
            o: f.origin(),
            z,
            major,
        },
        minor,
    ))
}

/// The nearest point of `s` to `c`: its parameters and point; `None` where the inversion has
/// no closed answer.
fn foot_on(
    s: &Surface,
    c: Point3,
    near: Option<Point2>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point2, Point3)>, TraceError> {
    budget.charge(1)?;
    match s.invert(c, near, None, budget, stop) {
        Ok(inv) => {
            let f = inv.foot();
            Ok(Some((f.at, f.point)))
        }
        Err(e) => surface_err(e).map_or(Ok(None), Err),
    }
}

/// The spine's rigid copy through `foot` at `t0`: a line along a line spine, a circle
/// coaxial with a circle spine, each by the spine's own parameter.
pub(crate) fn rigid(spine: &Curve, foot: Point3, t0: f64) -> Option<Curve> {
    Some(match spine {
        Curve::Line(l) => {
            let offset = foot - l.origin() - l.direction() * t0;
            Curve::Line(Line::new(l.origin() + offset, l.direction()).ok()?)
        }
        Curve::Circle(c) => {
            let f = c.frame();
            let (o, z) = (f.origin(), f.z().as_vec());
            let h = (foot - o).dot(z);
            let w = foot - o - z * h;
            let rho = w.length();
            let u = w.normalized()?.as_vec();
            let v = z.cross(u);
            let sg = c.sense().sign();
            let x = u * fmath::cos(t0) - v * (sg * fmath::sin(t0));
            let frame = Frame::new(o + z * h, z, x)?;
            Curve::Circle(Circle::new(frame, Length::from_mm(rho), c.sense()).ok()?)
        }
        _ => return None,
    })
}

/// The circle about the axis `(o, z)` through `foot` at `t0`, its parameter the angle, run the
/// way `ahead` points at `foot`. `None` for a foot on the axis or no way ahead.
pub(crate) fn arc_about(
    (o, z): (Point3, Vec3),
    foot: Point3,
    t0: f64,
    ahead: Vec3,
) -> Option<Curve> {
    let h = (foot - o).dot(z);
    let w = foot - o - z * h;
    let along = z.cross(w).dot(ahead);
    if along == 0.0 || !along.is_finite() {
        return None;
    }
    let sense = if along > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let frame = Frame::new(o + z * h, z, w)?;
    let about = Circle::new(frame, Length::from_mm(w.length()), sense).ok()?;
    // turned so that `foot` is at `t0`
    rigid(&Curve::Circle(about), foot, t0)
}

/// The mirror image of a circle spine in the plane that takes its point at `t0` to `foot`,
/// point for point by the spine's own parameter: a still ball's lune's second rail
/// ([`still::lune`], pin #26424). A reflection turns the frame's handedness, so the image's
/// z is the reflected z reversed. `None` for another spine, or `foot` at the spine's point.
pub(crate) fn mirrored(spine: &Curve, foot: Point3, t0: f64) -> Option<Curve> {
    let Curve::Circle(c) = spine else {
        return None;
    };
    let p = spine.point(t0);
    let m = (p - foot).normalized()?.as_vec();
    let mid = p + (foot - p) * 0.5;
    let turn = |v: Vec3| v - m * (2.0 * v.dot(m));
    let f = c.frame();
    let o = f.origin();
    let image = mid + turn(o - mid);
    let frame = Frame::new(image, -turn(f.z().as_vec()), turn(f.x().as_vec()))?;
    Some(Curve::Circle(
        Circle::new(frame, c.radius(), c.sense()).ok()?,
    ))
}

/// The intervals over which [`coaxial`] checks its spine lies on one circle about the axis.
const COAXIAL_CHECKS: u32 = 16;

/// Row `PF1631`: the coaxial copy through `foot` at `t0` of a NURBS spine `spine` that lies
/// on a circle about the axis through `o` along the unit `z` (a circle-class round's spine
/// stored as a rational spline, as a revolved rib's root on a frustum is): the spine scaled
/// square to the axis about it and moved along it, so its point at `t0` lands where `foot`
/// stands from the axis, by the spine's own parameter (its control points mapped and its
/// weights kept, a NURBS curve's exact image under an affine map). The coaxial circle of
/// [`rigid`], for the spine kind it does not read. `None` for any other spine, or one whose
/// point at `t0` lies on the axis, or that strays more than `tol` from its circle about the
/// axis (in height or radius) at [`COAXIAL_CHECKS`] + 1 stations over `over`, whose middle is
/// `t0`. The caller still holds the copy to the traced rail, as it holds [`rigid`]'s.
pub(crate) fn coaxial(
    spine: &Curve,
    (o, z): (Point3, Vec3),
    foot: Point3,
    (over, tol): (Extent1d, f64),
) -> Option<Curve> {
    let Curve::Nurbs(_) = spine else {
        return None;
    };
    let split = |q: Point3| {
        let h = (q - o).dot(z);
        (h, (q - o - z * h).length())
    };
    let t0 = over.mid();
    let ((hp, rp), (hf, rf)) = (split(spine.point(t0)), split(foot));
    if !(rp > 0.0 && rf.is_finite()) {
        return None;
    }
    // the spine lies on its circle about the axis over the run, or it is not this class's
    let on_circle = (0..=COAXIAL_CHECKS).all(|i| {
        let t = over.min() + over.length() * f64::from(i) / f64::from(COAXIAL_CHECKS);
        let (h, r) = split(spine.point(t));
        (h - hp).abs() <= tol && (r - rp).abs() <= tol
    });
    if !on_circle {
        return None;
    }
    // p' = o + L (p - o) + (hf - hp) z, L = k I + (1 - k) z z^T scaling square to the axis
    let k = rf / rp;
    let col = |e: Vec3| e * k + z * ((1.0 - k) * z.dot(e));
    let [x, y, w] = [Vec3::X, Vec3::Y, Vec3::Z].map(col);
    let lo = x * o.x + y * o.y + w * o.z;
    let origin = o + z * (hf - hp) - lo;
    let map = scx_num::math::Affine::from_axes(x, y, w, origin);
    spine.transformed(&map).ok().map(|(c, _)| c)
}

/// The most a piece of a curve is halved for [`strayed`].
const STRAY_HALVINGS: u32 = 6;

/// How many times the departure seen at its pieces' ends [`strayed`]'s bound may be before a piece is
/// halved: a piece's hull holds more than the piece, by a share that falls with its length.
const STRAY_SLACK: f64 = 1.5;

/// How far `curve`, a spline on a circle about the axis through `o` along the unit `z` or a coaxial
/// copy of one ([`coaxial`]), is at most from its circle through its point at `tm` over `over`, height
/// and radius together: an upper bound, but for the rounding of that one point, which [`rounding`]
/// is over. Naught for any other curve; `None` where a piece of it is not enclosed.
///
/// Each piece between two knots is read by the Bernstein form of its own stored poles
/// ([`NurbsCurve::axis_sq_range`]), so a copy's rounding is in it, and nothing rests on stations: those
/// at the pieces' ends only say when a hull is close enough. The knots are read as they are come to:
/// each piece's end is paid for, and so is each piece, and the stop is read before each. A budget or
/// a stop that ends it is an error, never `None`.
fn strayed(
    curve: &Curve,
    (o, z): (Point3, Vec3),
    (over, tm): (Extent1d, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, TraceError> {
    let Curve::Nurbs(n) = curve else {
        return Ok(Some(0.0));
    };
    stop.check()?;
    let split = |t: f64| {
        let q = curve.point(t) - o;
        let h = q.dot(z);
        (h, (q - z * h).length())
    };
    let (h0, r0) = split(tm);
    let at = o + z * h0;
    let seen_at = |t: f64| {
        let (h, r) = split(t);
        fmath::hypot(h - h0, r - r0)
    };
    // the pieces' ends, read off the knots as they are asked for
    let breaks = n.knot_vector().breakpoints_from(over.min());
    let ends = core::iter::once(over.min())
        .chain(
            (breaks.map(|(k, _)| k).skip_while(|&k| k <= over.min()))
                .take_while(|&k| k < over.max()),
        )
        .chain([over.max()]);
    let mut seen = most_seen(ends, seen_at, budget, stop)?;
    let price = (n.degree() as u64 + 1).pow(2);
    let mut most = 0.0_f64;
    // from the last piece to the first: a half's point raises `seen`, which says how close the next
    // piece's hull must come, so the bound is the one of this order
    let breaks = n.knot_vector().breakpoints_down_from(over.max());
    let starts = (breaks.map(|(k, _)| k).skip_while(|&k| k >= over.max()))
        .take_while(|&k| k > over.min())
        .chain([over.min()]);
    let mut to = over.max();
    // the halves of one piece still to be read: no more than `STRAY_HALVINGS` and one
    let mut halves: Vec<(f64, f64, u32)> = Vec::new();
    for from in starts {
        halves.push((from, to, 0));
        to = from;
        while let Some((a, b, depth)) = halves.pop() {
            budget.charge(price)?;
            stop.check()?;
            let (Some(radius), Some(height)) = (
                n.axis_sq_range(a, b, at, z),
                // the height alone: nothing is read along the second direction
                n.radial_sq_range(a, b, at, z, Vec3::ZERO),
            ) else {
                return Ok(None);
            };
            let (near, far) = (radius.lo.max(0.0).sqrt(), radius.hi.sqrt());
            let off = up(fmath::hypot(height.hi.sqrt(), (far - r0).max(r0 - near)));
            if !off.is_finite() {
                return Ok(None);
            }
            let mid = 0.5 * (a + b);
            let close = STRAY_SLACK * seen + rounding(r0 + at.to_vec().length());
            if off <= close || depth >= STRAY_HALVINGS || !(a < mid && mid < b) {
                most = most.max(off);
                continue;
            }
            seen = seen.max(seen_at(mid));
            halves.extend([(a, mid, depth + 1), (mid, b, depth + 1)]);
        }
    }
    Ok(Some(most))
}

/// The most of `seen_at` over `at`, each paid for and the stop read before it.
fn most_seen(
    at: impl Iterator<Item = f64>,
    mut seen_at: impl FnMut(f64) -> f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, TraceError> {
    let mut most = 0.0_f64;
    for t in at {
        budget.charge(1)?;
        stop.check()?;
        most = most.max(seen_at(t));
    }
    Ok(most)
}

/// The most edges a face may have for its rails to be cut with every one, unboxed: boxing
/// a surface costs about what cutting it does, so the tree pays only on a face of many.
const FEW_EDGES: usize = 16;

/// How many zones apart a surface across's box and the rail's must be for it to be passed
/// over uncut: its hits lie within the zone of it, so the rest is margin.
const FAR_ZONES: f64 = 16.0;

/// `hits` of a conic `rail` over `reach`, each point hit on every turn of the reach.
/// [`intersect_curve`] answers a reach of a turn or more on the one turn from its start, but
/// a small arc's rails run on past each of its ends by the trace's reach, which can be more
/// than a turn in all (the pin's #25576 notch round: a rail of radius 0.41 run on 0.66 past
/// each end). A crossing past the run's far end then comes back a turn early, before the
/// trace's start, and that end runs out a turn on instead of leaving its face (PF1889).
/// Listed on every turn within `reach`, the crossing nearest each way from the start is the
/// end, as on a reach under a turn.
fn every_lap(rail: &Curve, reach: &Extent1d, hits: Vec<CurveSurfaceHit>) -> Vec<CurveSurfaceHit> {
    use core::f64::consts::TAU;
    if !matches!(rail, Curve::Circle(_) | Curve::Ellipse(_)) || !(reach.length() >= TAU) {
        return hits;
    }
    let mut out = Vec::with_capacity(2 * hits.len());
    for h in hits {
        let CurveSurfaceHit::Point {
            t,
            uv,
            point,
            contact,
        } = h
        else {
            out.push(h);
            continue;
        };
        let last = ((reach.max() - t) / TAU).floor().max(0.0);
        let mut k = ((reach.min() - t) / TAU).ceil().min(0.0);
        while k <= last {
            out.push(CurveSurfaceHit::Point {
                t: t + k * TAU,
                uv,
                point,
                contact,
            });
            k += 1.0;
        }
    }
    out
}

/// Row PF5564: which ways (toward the edge's start, toward its end) rail `j` (on `face`) leaves
/// its face at `h`, a crossing of its face's boundary where the run starts (the first foot on
/// that boundary: a wall's foot through the edge's middle). Each way is read at the rail's
/// point halfway from `h` to the next crossing that way (or to the run's limit): off the face
/// there, it leaves at `h` that way. The rail is on its face on one side of a crossing and off
/// it on the other; `None` (the general trace decides) where that is not what is read: off
/// or on both ways, or a point not decided.
#[allow(clippy::too_many_arguments)]
fn start_leaves(
    ask: &Ask<'_, '_>,
    side: &impl Fn(usize, Point2) -> Result<UvSide, TraceError>,
    j: usize,
    face: FaceId,
    rail: &Curve,
    hits: &[Crossing],
    h: &Crossing,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[bool; 2]>, TraceError> {
    let Some(f) = ask.body.face(face) else {
        return Ok(None);
    };
    let mut off = [false; 2];
    for ((lim, dir), off) in ask.lims.iter().zip([-1.0, 1.0]).zip(&mut off) {
        let next = hits
            .iter()
            .filter(|x| dir * (x.t - h.t) > x.delta + h.delta)
            .map(|x| x.t)
            .min_by(|a, b| (dir * a).total_cmp(&(dir * b)))
            .unwrap_or(*lim);
        let Some(g) = foot_on(
            f.surface(),
            rail.point(0.5 * (h.t + next)),
            None,
            budget,
            stop,
        )?
        else {
            return Ok(None);
        };
        match side(j, g.0)? {
            UvSide::Inside => {}
            UvSide::Outside => *off = true,
            UvSide::Near => return Ok(None),
        }
    }
    Ok((off[0] != off[1]).then_some(off))
}

/// The rail's crossings of its face's boundary edges over `reach` (step 4), passing over
/// `ridden`, the edges the rail runs on whole ([`onto_rim`]); `None` where a contact
/// is tangent, another overlap or not decided.
#[allow(clippy::too_many_arguments)]
fn crossings(
    ask: &Ask<'_, '_>,
    face: FaceId,
    (rail, rails): (&Curve, (&[Rail3], usize)),
    held: &mut Vec<FaceId>,
    reach: &Extent1d,
    cands: &[&Candidate<'_>],
    bound: f64,
    ridden: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Crossing>>, TraceError> {
    let res = ask.body.resolution();
    let mut out = Vec::new();
    let ridden_across: Vec<FaceId> = cands
        .iter()
        .filter(|c| ridden.contains(&c.edge))
        .map(|c| c.onto)
        .collect();
    for (k, c) in cands.iter().enumerate() {
        if !c.across.is_analytic() {
            let joined = accounts_for(ask.body, ask.joins, ask.beside, c);
            if clear_but_at_joins(rail, reach, joined, c, ask.tol, bound, budget, stop)? {
                continue;
            }
            return Ok(None);
        }
        let Some(across) = ask.body.face(c.onto) else {
            return Ok(None);
        };
        let Some(se) = across.uv_box().and_then(|b| padded(&b)) else {
            return Ok(None);
        };
        budget.charge(1)?;
        let hits = match intersect_curve(rail, reach, across.surface(), &se, res, budget, stop) {
            Ok(h) => h,
            Err(e) => return surface_err(e).map_or(Ok(None), Err),
        };
        let Some(hits) = told_apart(
            ask,
            rails,
            (rail, reach),
            (across.surface(), &se),
            c,
            hits,
            bound,
            budget,
            stop,
        )?
        else {
            return Ok(None);
        };
        for h in every_lap(rail, reach, hits) {
            let h = inside_limit(ask, rail, reach, across.surface(), &se, h, budget, stop)?;
            if at_join(ask, rail, &h) {
                // the chain runs on there: the trace stops at the join before it
                continue;
            }
            if matches!(h, CurveSurfaceHit::Overlap { .. }) && seam_at_end(ask, face, rail, c) {
                // a seam out of the edge's own corner, splitting the face (row `BL14e`)
                continue;
            }
            if let CurveSurfaceHit::Overlap { t } = &h
                && rides_smooth_seam(ask, rail, t, c, budget, stop)?
            {
                // the rail runs along a smooth seam of its face, on the face beyond too (row
                // PF4293, [`on_smooth_seam`]): it crosses nothing there
                continue;
            }
            if matches!(h, CurveSurfaceHit::Overlap { .. }) && ridden_across.contains(&c.onto) {
                // the rail runs on a whole closed edge of its face ([`onto_rim`], PF1937), or
                // on arcs that are its whole reach (PF4803): it crosses nothing there, and the
                // face between it and those edges is a ring of no width (row `BL57`). Its
                // overlap with the face across those edges is theirs, read with any other
                // edge of the face onto that one
                continue;
            }
            if matches!(h, CurveSurfaceHit::Overlap { .. })
                && clear_but_at_joins(
                    rail,
                    reach,
                    accounts_for(ask.body, ask.joins, ask.beside, c),
                    c,
                    ask.tol,
                    bound,
                    budget,
                    stop,
                )?
            {
                // an overlap with the surface across, clear of the boundary edge except at accounted
                // joins (row PF11237: a chamfer that ends 0.001 short of a round's far rim, the
                // surface across within the resolution there): it crosses nothing there
                continue;
            }
            if let CurveSurfaceHit::Point {
                contact: Contact::Tangent,
                ..
            } = h
                && grazes(rail, c.curve, up(ask.tol + bound + c.accuracy))
                && falls_away(ask, c.edge)
            {
                // the rail touches its face's boundary circle and stays on one side of it
                // within the tolerance (row PF4860, the grazing rule): it leaves nowhere there
                if ask.blend.section() == Section::Chord {
                    held.push(c.onto);
                }
                continue;
            }
            let CurveSurfaceHit::Point {
                t,
                uv,
                point,
                contact: Contact::Crossing,
            } = h
            else {
                return Ok(None);
            };
            // the crossing's window: the rail is within `bound` of the exact one, which
            // crosses within `bound / (speed sin a)` of `t`
            let vel = rail.jet::<1>(t, Approach::Above).d[0];
            let Some(n) = across.surface().normal(uv, [Approach::Above; 2]) else {
                return Ok(None);
            };
            let speed = vel.length();
            let sine = n.as_vec().dot(vel).abs() / speed;
            if !(sine >= LEAST_SINE) {
                if near_join(ask, rail, [t, t]) {
                    // a grazing hit at a join, read as a crossing: the face across is the
                    // next link's, met tangentially where the chain runs on (row `BL31b`)
                    continue;
                }
                return Ok(None);
            }
            let delta = up(2.0 * bound / (speed * sine) + 4.0 * f64::EPSILON * (1.0 + t.abs()));
            let lb = up(bound + speed * delta);
            budget.charge(1)?;
            let Some(domain) = Extent1d::new(c.interval[0], c.interval[1]) else {
                return Ok(None);
            };
            // a failed inversion is the step's refusal, not no foot (row `PF1555`)
            let inv =
                crate::foot::on_curve(c.curve.invert_within(point, Some(&domain), budget, stop))?;
            let foot = *inv.foot();
            let gap = up(foot.distance);
            let vertex = leave::near_vertex(c, point, lb + c.accuracy);
            let near_end = vertex.is_some();
            let on = match inv {
                Inversion::Inside(_) => gap <= lb + c.accuracy,
                Inversion::Outside(_) => near_end,
            };
            if on {
                out.push(Crossing {
                    t,
                    k,
                    vertex,
                    at: foot.at,
                    on_edge: foot.point,
                    gap,
                    delta,
                });
            }
        }
    }
    Ok(Some(out))
}

/// Whether rail `rail`, crossing out of its face at `h` (along `dir`), is certified past the
/// tolerance of the face's boundary before it comes back (ruling 12-09 on grazing touches,
/// row `PF2434`): an exit counts only where a foot is past the tolerance. Where a later hit
/// along `dir` brings the rail back, the rail's point halfway between is read against every
/// candidate edge `cands`: within the tolerance, the run's `bound` and the edge's accuracy of
/// one of them (the foot of its curve, inside its interval or not), the dip is not certified
/// past it, unless the chamfer goes through the wall past that edge there ([`breaks_wall`], row
/// PF11295). A rail with no later hit leaves for good. `rails` are both rails, `j` the one read.
#[allow(clippy::too_many_arguments)]
fn left_past_tolerance(
    ask: &Ask<'_, '_>,
    (rails, j): (&[Rail3], usize),
    hits: &[Crossing],
    h: &Crossing,
    dir: f64,
    cands: &[&Candidate<'_>],
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let back = hits
        .iter()
        .filter(|x| dir * (x.t - h.t) > x.delta + h.delta)
        .min_by(|a, b| (dir * a.t).total_cmp(&(dir * b.t)));
    let Some(back) = back else {
        return Ok(true);
    };
    let t = 0.5 * (h.t + back.t);
    let mut past = true;
    for c in cands {
        match stands_past(ask, (rails, j), t, c, bound, budget, stop)? {
            Stands::Broken(_) => return Ok(true),
            // one place tells of no other: the dip is left to the general trace
            Stands::Within | Stands::NotTold(_) => past = false,
            Stands::Past(_) | Stands::Beyond => {}
        }
    }
    Ok(past)
}

/// How the point of a rail stands to an edge of its face; a distance is the point's from it.
enum Stands {
    /// Within the tolerance of it, the grazing rule's reach, its section clear of the wall there.
    Within,
    /// Farther than that.
    Past(f64),
    /// Farther than that from the end of the edge nearest it: the edge does not pass there.
    Beyond,
    /// Within the tolerance, but the chamfer goes through the wall past the edge there
    /// ([`breaks_wall`], row PF11295).
    Broken(f64),
    /// Within the tolerance, and not told whether the chamfer goes through that wall.
    NotTold(f64),
}

/// How rail `j` of `rails` at `t` stands to the edge of `c`: the tolerance, the run's `bound` and
/// the edge's accuracy of its nearest point (inside its interval or not).
fn stands_past(
    ask: &Ask<'_, '_>,
    (rails, j): (&[Rail3], usize),
    t: f64,
    c: &Candidate<'_>,
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Stands, TraceError> {
    let foot = |k: usize| match rails.get(k) {
        Some(Rail3::Curve(c)) => Some(c.point(t)),
        Some(Rail3::Point(p)) => Some(*p),
        None => None,
    };
    let (Some(p), Some(domain)) = (foot(j), Extent1d::new(c.interval[0], c.interval[1])) else {
        return Ok(Stands::Within);
    };
    budget.charge(1)?;
    let inv = crate::foot::on_curve(c.curve.invert_within(p, Some(&domain), budget, stop))?;
    let d = inv.foot().distance;
    if d > ask.tol + bound + c.accuracy {
        return Ok(match inv {
            Inversion::Inside(_) => Stands::Past(d),
            Inversion::Outside(_) => Stands::Beyond,
        });
    }
    if ask.edge.covers(c.edge) || ask.blend.section() != Section::Chord {
        return Ok(Stands::Within);
    }
    let Some(q) = foot(1 - j) else {
        return Ok(Stands::NotTold(d));
    };
    Ok(
        match breaks_wall(ask.body, ask.blend, c, [p, q], bound, budget, stop)? {
            Wall::Broken => Stands::Broken(d),
            Wall::NotTold => Stands::NotTold(d),
            Wall::Clear => Stands::Within,
        },
    )
}

/// `hits` of a chamfer's rail `j` with the surface across `c`'s edge, each that stands for a dip
/// that is none (row PF11295) read again at a finer resolution: two crossings nearer than the
/// resolution allows read as one touch between them, and a crossing that close to the run's end
/// reads as at the end. Where the rail there is past the edge, or not told to be held at it
/// ([`stands_past`]), the crossings about it, half way to the hits beside it, are told apart
/// at a quarter of its distance, never more than a quarter of the resolution. The other hits stand
/// as they were read. `None` where that reads no crossing there, or a touch again: the dip is
/// not told, and the general trace decides it.
///
/// perf: an inversion for each touch and each hit at an end; a second closed-form intersection
/// only where one is past the edge.
#[allow(clippy::too_many_arguments)]
fn told_apart(
    ask: &Ask<'_, '_>,
    rails: (&[Rail3], usize),
    (rail, reach): (&Curve, &Extent1d),
    (across, se): (&Surface, &Extent2d),
    c: &Candidate<'_>,
    hits: Vec<CurveSurfaceHit>,
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<CurveSurfaceHit>>, TraceError> {
    if ask.blend.section() != Section::Chord {
        return Ok(Some(hits));
    }
    // at a join the chain runs on: the face across is the next link's, whose rail goes on. A closed
    // edge's own vertex is no such join, and a dip may lie about it
    let runs_on = !(ask.edge.ends(ask.body)).is_ok_and(|[v, w]| v == w);
    let mut suspect: Vec<(usize, f64)> = Vec::new();
    for (i, h) in hits.iter().enumerate() {
        let CurveSurfaceHit::Point { t, contact, .. } = *h else {
            return Ok(Some(hits));
        };
        let inside = t != reach.min() && t != reach.max();
        if (contact == Contact::Crossing && inside) || (runs_on && near_join(ask, rail, [t, t])) {
            continue;
        }
        if let Stands::Past(d) | Stands::Broken(d) | Stands::NotTold(d) =
            stands_past(ask, rails, t, c, bound, budget, stop)?
        {
            suspect.push((i, d));
        }
    }
    let Some(least) = suspect.iter().map(|s| s.1).min_by(f64::total_cmp) else {
        return Ok(Some(hits));
    };
    let zone = ask.body.resolution().zone().mm();
    let Some(fine) = Resolution::new(Length::from_mm(0.25 * least.min(zone))) else {
        return Ok(None);
    };
    budget.charge(1)?;
    let told = match intersect_curve(rail, reach, across, se, fine, budget, stop) {
        Ok(told) => told,
        Err(e) => return surface_err(e).map_or(Ok(None), Err),
    };
    Ok(refined(&hits, &suspect, &told, reach))
}

/// `hits` with each of `suspect` (its index first) replaced by the crossings `told` holds
/// between the places half way to the hits beside it; `None` where it holds none there or
/// something other than a crossing.
fn refined(
    hits: &[CurveSurfaceHit],
    suspect: &[(usize, f64)],
    told: &[CurveSurfaceHit],
    reach: &Extent1d,
) -> Option<Vec<CurveSurfaceHit>> {
    let at = |h: &CurveSurfaceHit| match h {
        CurveSurfaceHit::Point { t, .. } => *t,
        CurveSurfaceHit::Overlap { t } => t.min(),
    };
    let mut out = Vec::with_capacity(hits.len() + suspect.len());
    for (i, h) in hits.iter().enumerate() {
        if !suspect.iter().any(|s| s.0 == i) {
            out.push(*h);
            continue;
        }
        let half = |k: Option<usize>, end: f64| {
            k.and_then(|k| hits.get(k))
                .map_or(end, |x| 0.5 * (at(h) + at(x)))
        };
        let from = half(i.checked_sub(1), reach.min());
        let to = half(i.checked_add(1), reach.max());
        let here = out.len();
        for x in told.iter().filter(|x| from <= at(x) && at(x) <= to) {
            let CurveSurfaceHit::Point {
                contact: Contact::Crossing,
                ..
            } = x
            else {
                return None;
            };
            out.push(*x);
        }
        if out.len() == here {
            return None;
        }
    }
    Some(out)
}

/// The crossing a hit at an open limit of `reach` stands for, where that lies inside it.
///
/// [`intersect_curve`] places a crossing at the curve's end where the curve keeps within
/// the zone of the surface from the one to the other. A limit no link joins is only how
/// far the rail is searched: on a face across at a small angle the crossing may lie several
/// section widths before it, on the edge where the limit's point is off it. The rail is
/// cut again, run on past the limit until it is clear of the surface.
#[allow(clippy::too_many_arguments)]
fn inside_limit(
    ask: &Ask<'_, '_>,
    rail: &Curve,
    reach: &Extent1d,
    across: &Surface,
    se: &Extent2d,
    h: CurveSurfaceHit,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CurveSurfaceHit, TraceError> {
    let CurveSurfaceHit::Point {
        t,
        uv,
        contact: Contact::Crossing,
        ..
    } = h
    else {
        return Ok(h);
    };
    let open = ask
        .lims
        .iter()
        .zip(ask.joins)
        .any(|(lim, join)| *lim == t && join.is_none());
    let Some(n) = across.normal(uv, [Approach::Above; 2]).filter(|_| open) else {
        return Ok(h);
    };
    let vel = rail.jet::<1>(t, Approach::Above).d[0];
    let off = n.as_vec().dot(vel).abs();
    if !(off >= LEAST_SINE * vel.length()) {
        return Ok(h);
    }
    let res = ask.body.resolution();
    let on = 2.0 * res.zone().mm() / off;
    let (lo, hi) = (reach.min(), reach.max());
    let Some(past) = Extent1d::new(
        if t == lo { lo - on } else { lo },
        if t == hi { hi + on } else { hi },
    ) else {
        return Ok(h);
    };
    budget.charge(1)?;
    let hits = match intersect_curve(rail, &past, across, se, res, budget, stop) {
        Ok(hits) => hits,
        Err(e) => return surface_err(e).map_or(Ok(h), Err),
    };
    Ok(hits
        .into_iter()
        .filter(|x| {
            matches!(x, CurveSurfaceHit::Point { t, contact: Contact::Crossing, .. }
                if lo < *t && *t < hi)
        })
        .min_by(|a, b| away(a, t).total_cmp(&away(b, t)))
        .unwrap_or(h))
}

/// How far a point hit is from parameter `t`.
fn away(h: &CurveSurfaceHit, t: f64) -> f64 {
    match h {
        CurveSurfaceHit::Point { t: at, .. } => (at - t).abs(),
        CurveSurfaceHit::Overlap { .. } => f64::INFINITY,
    }
}

/// At which ends of the run the boundary edge of `c` is the one the rail ends on at the join:
/// it leaves the join's vertex, and the chain's next link (`beside`) bounds the face across it,
/// so the rail runs on there over this edge. Any other edge near a join is no part of it.
fn accounts_for(
    body: &Brep,
    joins: [Option<VertexId>; 2],
    beside: [Option<EdgeId>; 2],
    c: &Candidate<'_>,
) -> [bool; 2] {
    let at = |k: usize| {
        let (Some(&Some(v)), Some(&Some(next))) = (joins.get(k), beside.get(k)) else {
            return false;
        };
        c.edge != next
            && c.ends.iter().any(|(x, _)| *x == v)
            && (body.edge(next)).is_some_and(|e| e.fins().any(|fin| fin.face == c.onto))
    };
    [at(0), at(1)]
}

/// How far from a join, in rooms ([`clears_boundary`]'s), the rail is read against its own
/// edge there by [`leaves_once`] and not by boxes: at [`LEAST_LEAN`] it stands two rooms off
/// the edge there, and boxes hold apart what is `sqrt 3` rooms apart.
const JOIN_ROOMS: f64 = 4.0;

/// How far along the edge, in rooms, [`leaves_once`] reads it: past that it is held off by
/// boxes, two rooms off the rail's piece at [`LEAST_LEAN`] and more.
const EDGE_ROOMS: f64 = 8.0;

/// The least angle between every tangent of a rail and every tangent of the edge it ends on, by
/// which [`leaves_once`] takes it to leave that edge: 30 degrees.
const LEAST_LEAN: f64 = core::f64::consts::FRAC_PI_6;

/// Whether the rail over `reach`, limit to limit, is proved clear of the boundary edge of `c`
/// ([`clears_boundary`]), but for where it ends on that edge at a join (`joined`,
/// [`accounts_for`]; row `PF7913`).
///
/// A still ball's great circle ends on its face's own edge at a join, where the chain runs on
/// ([`at_join`] passes over its touch with an analytic face across). There the rail's last
/// [`JOIN_ROOMS`] are proved to meet that edge once at most, and by the limit ([`leaves_once`]), and the
/// rest is held off the whole edge. At any other end, and off any other edge, all of it is.
#[allow(clippy::too_many_arguments)]
fn clear_but_at_joins(
    rail: &Curve,
    reach: &Extent1d,
    joined: [bool; 2],
    c: &Candidate<'_>,
    tol: f64,
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let room = up(up(tol + bound) + c.accuracy);
    let mut rest = [reach.min(), reach.max()];
    for (at, (slot, dir)) in joined.into_iter().zip(rest.iter_mut().zip([1.0, -1.0])) {
        if at {
            let speed = rail.jet::<1>(*slot, Approach::Above).d[0].length();
            *slot += dir * up(JOIN_ROOMS * room / speed);
        }
    }
    let [lo, hi] = rest;
    let Some(over) = Extent1d::new(lo, hi).filter(|e| e.min() < e.max()) else {
        return Ok(false);
    };
    if !clears_boundary(rail, &over, c, tol, bound, budget, stop)? {
        return Ok(false);
    }
    let pieces = [(reach.min(), lo), (hi, reach.max())];
    for (end, (at, (a, b))) in joined.into_iter().zip(pieces).enumerate() {
        if at {
            let (Some(piece), lim) = (Extent1d::new(a, b), if end == 0 { a } else { b }) else {
                return Ok(false);
            };
            if !leaves_once(rail, &piece, lim, c, tol, bound, budget, stop)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Whether the rail's `piece` out of its limit `lim` is proved to meet the boundary edge of `c`
/// once at most, and that by the limit, so that the run does not cross the edge farther in nor
/// come back to it: within the tolerance along the rail (what [`near_join`] takes for the
/// join's own) where both curves are exact, and more only by what they are off, `bound` and the
/// edge's accuracy, which are also counted into where they meet: the curves as given then meet
/// within the tolerance.
///
/// Every tangent of the piece and every tangent of the edge within [`EDGE_ROOMS`] of the
/// limit's foot on it are at least [`LEAST_LEAN`] apart ([`Curve::tangent_cone`]). A chord of a
/// curve lies in the cone of its tangents, so the two meet once at most. That does not say where:
/// the edge may pass ahead of the limit, though its foot is near (review 1262K). [`meets_within`]
/// bounds how far along the rail they can. The rest of the edge, and its other vertex, are
/// held off the piece by boxes. `false` where any of it is not proved.
#[allow(clippy::too_many_arguments)]
fn leaves_once(
    rail: &Curve,
    piece: &Extent1d,
    lim: f64,
    c: &Candidate<'_>,
    tol: f64,
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let slack = up(bound + c.accuracy);
    let room = up(up(tol + bound) + c.accuracy);
    let [lo, hi] = c.interval;
    let Some(domain) = Extent1d::new(lo, hi) else {
        return Ok(false);
    };
    let p = rail.point(lim);
    budget.charge(1)?;
    let inv = crate::foot::on_curve(c.curve.invert_within(p, Some(&domain), budget, stop))?;
    let foot = c.curve.foot_within(&domain, p, inv);
    if !(foot.distance <= room) {
        return Ok(false);
    }
    let speed = c.curve.jet::<1>(foot.at, Approach::Above).d[0].length();
    let half = up(EDGE_ROOMS * room / speed);
    let [from, to] = [(foot.at - half).max(lo), (foot.at + half).min(hi)];
    let cones = [
        rail.tangent_cone(piece.min(), piece.max()),
        c.curve.tangent_cone(from, to),
    ];
    let [Some(r), Some(e)] = cones else {
        return Ok(false);
    };
    let inward = if lim == piece.min() { r.axis } else { -r.axis };
    let gap = p - c.curve.point(foot.at);
    let rounding = 2.0 * rounding(p.to_vec().length());
    let within = meets_within(
        (inward, r.half_angle),
        (e.axis, e.half_angle),
        gap,
        up(slack + rounding),
    );
    if !within.is_some_and(|x| x <= room) {
        return Ok(false);
    }
    // the edge past the stretch read, and a vertex the stretch does not reach
    let rest = [(lo, from), (to, hi)].map(|(a, b)| Extent1d::new(a, b).filter(|e| a < e.max()));
    let [(_, start), (_, end)] = c.ends;
    let far = [(from > lo, start), (to < hi, end)];
    let vertices = far.iter().filter(|x| x.0).map(|x| x.1);
    let edges = rest.into_iter().flatten();
    clears_pieces(rail, piece, c.curve, edges, vertices, room, budget, stop)
}

/// How far along itself a rail can meet an edge, at most (negative where only behind its limit):
/// the rail leaves its limit within the half angle of the axis `rail`, the edge runs within its own
/// of the line `edge`, and `gap` is from a point of the edge to the limit, each read to `slack`.
/// `None` where a tangent of one is under [`LEAST_LEAN`] from one of the other.
///
/// Where they meet, `s u = w - gap` for the rail's chord `s u` from the limit and the edge's `w`
/// from its point, `u` and `w` in their cones. The three make a triangle whose angle there is at
/// least the cones' separation, so `|w|` is at most the gap over that angle's sine. Along `n`, the
/// part of the rail's axis square to the edge's, `u` has at least the sine of the axes' angle less
/// the rail's half angle and `w` at most `|w|` by the sine of the edge's. The chord is at least
/// the travel by the cosine of the rail's half angle.
fn meets_within(
    (rail, rail_half): (Vec3, f64),
    (edge, edge_half): (Vec3, f64),
    gap: Vec3,
    slack: f64,
) -> Option<f64> {
    let between = fmath::atan2(rail.cross(edge).length(), rail.dot(edge).abs());
    if !(between > up(up(rail_half + edge_half) + LEAST_LEAN)) {
        return None;
    }
    let along = edge.normalized()?.as_vec();
    let n = (rail - along * rail.dot(along)).normalized()?.as_vec();
    // the sines and the two directions are rounded: a millionth of a part is over all of it
    let more = 1.0 + 1e-6;
    let apart = fmath::sin(between - rail_half - edge_half);
    let edge_chord = more * (gap.length() + slack) / apart;
    let ahead = edge_chord * fmath::sin(edge_half) + slack - gap.dot(n) + 1e-6 * gap.length();
    let chord = ahead / fmath::sin(between - rail_half);
    let travel = chord / fmath::cos(rail_half);
    Some(if ahead > 0.0 { more * travel } else { ahead })
}

/// Whether the rail over `reach` is proved clear of the boundary edge of `c`.
///
/// With a pole the opposite end of the cylinder may already have a
/// round. Its surface need not have a box. A crossing must reach the
/// boundary edge itself, within the rail bound and the edge's accuracy.
/// Include the vertices too, which need not lie exactly on the curve.
///
/// The certified boxes of the two curves are held apart, each pair that is not halved along
/// its longer curve and read again (row `PF7662`): the rail across a round beside a narrow
/// strip runs along the round's own end edge, an arc of the same radius a little way along
/// the axis, and on an axis that leans to the coordinates the whole curves' boxes overlap
/// however wide the strip is against the tolerance. `false` where the pairs run out
/// ([`CLEAR_PAIRS`]) or a curve has no box: the edge is then not proved clear.
///
/// # Errors
///
/// [`TraceError::Exhausted`] when `budget` (one unit per pair) runs out,
/// [`TraceError::Stopped`] when `stop` is set.
fn clears_boundary(
    rail: &Curve,
    reach: &Extent1d,
    c: &Candidate<'_>,
    tol: f64,
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let room = up(up(tol + bound) + c.accuracy);
    let [lo, hi] = c.interval;
    let Some(over) = Extent1d::new(lo, hi) else {
        return Ok(false);
    };
    let vertices = c.ends.iter().map(|x| x.1);
    clears_pieces(rail, reach, c.curve, [over], vertices, room, budget, stop)
}

/// [`clears_boundary`]'s test: whether the rail over `reach` is proved farther than `room` from
/// every one of `pieces` of `edge` and of `vertices`.
#[allow(clippy::too_many_arguments)]
fn clears_pieces(
    rail: &Curve,
    reach: &Extent1d,
    edge: &Curve,
    pieces: impl IntoIterator<Item = Extent1d>,
    vertices: impl IntoIterator<Item = Point3>,
    room: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let apart = |p: &Extent3d, q: &Extent3d| {
        let below = |p: &Extent3d, q: &Extent3d| {
            up(p.x_max() + room) < q.x_min()
                || up(p.y_max() + room) < q.y_min()
                || up(p.z_max() + room) < q.z_min()
        };
        below(p, q) || below(q, p)
    };
    let boxed = |curve: &Curve, over: Extent1d| rail_box(curve, &over).map(|b| (Some(over), b));
    let Some(a) = boxed(rail, *reach) else {
        return Ok(false);
    };
    let mut pairs = Vec::new();
    for over in pieces {
        let Some(b) = boxed(edge, over) else {
            return Ok(false);
        };
        pairs.push((a, b));
    }
    // a piece with no interval is a vertex, which is not halved
    for v in vertices {
        let Some(b) = Extent3d::spanning(v, v) else {
            return Ok(false);
        };
        pairs.push((a, (None, b)));
    }
    let mut read = 0;
    while let Some((a, b)) = pairs.pop() {
        if read == CLEAR_PAIRS {
            return Ok(false);
        }
        stop.check()?;
        budget.charge(1)?;
        read += 1;
        if apart(&a.1, &b.1) {
            continue;
        }
        let long = |x: &(Option<Extent1d>, Extent3d)| match x.0 {
            Some(_) => x.1.size().length(),
            None => 0.0,
        };
        let halves = |curve: &Curve, x: &(Option<Extent1d>, Extent3d)| {
            let over = x.0?;
            let mid = over.mid();
            let low = boxed(curve, Extent1d::new(over.min(), mid)?)?;
            Some([low, boxed(curve, Extent1d::new(mid, over.max())?)?])
        };
        let split = if long(&a) >= long(&b) {
            halves(rail, &a).map(|h| h.map(|a| (a, b)))
        } else {
            halves(edge, &b).map(|h| h.map(|b| (a, b)))
        };
        let Some(split) = split else {
            return Ok(false);
        };
        pairs.extend(split);
    }
    Ok(true)
}

/// The most pairs of pieces [`clears_boundary`] reads for one edge. An edge not proved clear
/// within them is read as near, and the run gives way as it does beside an edge it meets: a
/// refusal at worst, never a wrong answer.
const CLEAR_PAIRS: usize = 4096;

/// The rail's certified box over `reach`; `None` where it cannot be enclosed.
fn rail_box(rail: &Curve, reach: &Extent1d) -> Option<Extent3d> {
    let p = rail.enclose_over(reach.min(), reach.max());
    Extent3d::from_corners(
        Point3::new(p.x.lo, p.y.lo, p.z.lo),
        Point3::new(p.x.hi, p.y.hi, p.z.hi),
    )
}

/// Whether a hit that is not a plain crossing lies at a limit where the chain runs on: within
/// the tolerance (by the rail's speed) of a joined end. A tangent edge into the next face
/// of a smooth chain is met there tangentially.
fn at_join(ask: &Ask<'_, '_>, rail: &Curve, h: &CurveSurfaceHit) -> bool {
    let ts: [f64; 2] = match h {
        CurveSurfaceHit::Point {
            contact: Contact::Crossing,
            ..
        } => return false,
        CurveSurfaceHit::Point { t, .. } => [*t, *t],
        CurveSurfaceHit::Overlap { t } => [t.min(), t.max()],
    };
    near_join(ask, rail, ts)
}

/// Whether every parameter in `ts` is within the tolerance (by the rail's speed) of a
/// joined limit.
/// Whether both ends of the run join links that bound the face of rail `j` too.
fn held_on(ask: &Ask<'_, '_>, j: usize) -> bool {
    let Some(&face) = ask.faces.get(j) else {
        return false;
    };
    ask.beside.iter().all(|b| {
        b.and_then(|e| ask.body.edge(e))
            .is_some_and(|e| e.fins().any(|fin| fin.face == face))
    })
}

fn near_join(ask: &Ask<'_, '_>, rail: &Curve, ts: [f64; 2]) -> bool {
    ask.joins.iter().zip(ask.lims).any(|(join, lim)| {
        let speed = rail.jet::<1>(lim, Approach::Above).d[0].length();
        join.is_some() && speed > 0.0 && ts.iter().all(|t| (t - lim).abs() * speed <= ask.tol)
    })
}

/// Whether the candidate is a straight seam out of the asked edge's own end vertex, between
/// the rail's plane and a coplanar one: the rail runs in the plane the seam splits, so it
/// overlaps the face across, and it meets the seam only at the corner the setback cuts back
/// from (row `BL14e`). A seam elsewhere, or one the rail meets off its segment, is not one.
fn seam_at_end(ask: &Ask<'_, '_>, face: FaceId, rail: &Curve, c: &Candidate<'_>) -> bool {
    let (Curve::Line(_), Curve::Line(_)) = (rail, c.curve) else {
        return false;
    };
    let Ok(ends) = ask.edge.ends(ask.body) else {
        return false;
    };
    if !c.ends.iter().any(|(v, _)| ends.contains(v)) {
        return false;
    }
    let normal = |f: FaceId| match ask.body.face(f).map(scx_brep::Face::surface) {
        Some(Surface::Plane(p)) => Some(p.normal(Point2::new(0.0, 0.0)).as_vec()),
        _ => None,
    };
    let (Some(n0), Some(n1)) = (normal(face), normal(c.onto)) else {
        return false;
    };
    if n0.cross(n1).length() > 1e-12 {
        return false;
    }
    // the rail's line `o + t v` and the seam's `a + s d` meet where the 2 x 2 normal
    // equations put them
    let (a, b) = (c.ends[0].1, c.ends[1].1);
    let d = b - a;
    let o = rail.point(ask.tm);
    let v = rail.jet::<1>(ask.tm, Approach::Above).d[0];
    let w = o - a;
    let (vv, vd, dd) = (v.dot(v), v.dot(d), d.dot(d));
    let det = vd * vd - vv * dd;
    if !(det.abs() > LEAST_SINE * vv * dd) {
        return false;
    }
    let t = (dd * w.dot(v) - vd * w.dot(d)) / det;
    let s = (vd * w.dot(v) - vv * w.dot(d)) / det;
    let gap = (o + v * t - (a + d * s)).length();
    let len = dd.sqrt();
    let reach = ask.tol / len;
    let tt = ask.tm + t;
    let [l0, l1] = ask.lims;
    gap <= ask.tol && (-reach..=1.0 + reach).contains(&s) && l0.min(l1) <= tt && tt <= l0.max(l1)
}

/// Where rail `j` (a [`Rail3::Curve`]) runs on a whole closed edge of its face other than
/// the asked one ([`on_closed_edge`]) over the run's limits, the rail moved onto that edge:
/// the spine's rigid copy through the edge's point nearest the rail's at the middle, and the
/// run's bound grown by twice that move (both rails are copies of the spine, so they are that
/// far apart all along), with the edge. `None` where it runs on none. A rail whose foot is not inside its
/// face is closed form only so (PF1937, the pin's #17875 rim chamfered, or rounded, by its
/// cylinder's radius and height: the rail on the side is the base's rim). The face between
/// the rail and that edge is then a ring of no width, which the insert takes out (row
/// `BL57`).
///
/// A circle rail may instead run on open arcs of its face that end to end are its whole reach
/// ([`on_arcs`], PF4803, the pin's #26082 rod end rounded by the rod's radius: the rail on the
/// rod's side is the rod's foot, split into the arcs the rod's faces leave). The rail is then
/// left where it is, the arcs on it within the bound.
fn onto_rim(
    ask: &Ask<'_, '_>,
    j: usize,
    rails: &mut [Rail3],
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, Vec<EdgeId>)>, TraceError> {
    let (Some(Rail3::Curve(rail)), Some(&face)) = (rails.get(j), ask.faces.get(j)) else {
        return Ok(None);
    };
    let Some(reach) = Extent1d::new(ask.lims[0], ask.lims[1]) else {
        return Ok(None);
    };
    let rim = ask.rims.rim(face);
    let Some(cands) = &rim.cands else {
        return Ok(None);
    };
    let mut on = None;
    for c in cands.iter().filter(|c| !ask.edge.covers(c.edge)) {
        if on_closed_edge(rail, &reach, c, bound, budget, stop)? {
            on = Some(c);
            break;
        }
    }
    let Some(c) = on else {
        let Curve::Circle(circle) = rail else {
            return Ok(None);
        };
        budget.charge(1)?;
        return Ok(on_arcs(circle, &reach, cands, &ask.edge, bound).map(|edges| (bound, edges)));
    };
    let Some(domain) = Extent1d::new(c.interval[0], c.interval[1]) else {
        return Ok(None);
    };
    let p = rail.point(ask.tm);
    budget.charge(1)?;
    let inv = crate::foot::on_curve(c.curve.invert_within(p, Some(&domain), budget, stop))?;
    let q = inv.foot().point;
    let Some(moved) = ask.blend.spine().single().and_then(|s| rigid(s, q, ask.tm)) else {
        return Ok(None);
    };
    if let Some(r) = rails.get_mut(j) {
        *r = Rail3::Curve(moved);
    }
    Ok(Some((up(bound + 2.0 * (p - q).length()), vec![c.edge])))
}

/// The open arcs of a face (`cands`, not `own`) that lie on the circle `rail` and end to end
/// cover its `reach` once, in order along it, where there are such: each arc on the rail's
/// circle by [`circle_gap`]'s closed form, its ends on the rail's parameter, and each arc's
/// start the last one's end (the first's the reach's start, the last's its end) within the
/// bound over the radius. `None` where the arcs on the circle leave a gap or overlap.
fn on_arcs(
    rail: &Circle,
    reach: &Extent1d,
    cands: &[Candidate<'_>],
    own: &LinkEdge<'_>,
    bound: f64,
) -> Option<Vec<EdgeId>> {
    let r = rail.radius().mm();
    let frame = rail.frame();
    let (o, x, z) = (frame.origin(), frame.x().as_vec(), frame.z().as_vec());
    let y = z.cross(x);
    let scale = 1.0 + r + o.to_vec().length();
    // the rail's parameter of a point on its circle, turned into the reach
    let tau = core::f64::consts::TAU;
    let at = |p: Point3| {
        let d = p - o;
        let mut t = fmath::atan2(d.dot(y), d.dot(x));
        while t < reach.min() - 0.5 * tau {
            t += tau;
        }
        while t > reach.max() + 0.5 * tau {
            t -= tau;
        }
        t
    };
    let mut arcs = Vec::new();
    for c in cands.iter().filter(|c| !own.covers(c.edge)) {
        let [(a, pa), (b, pb)] = c.ends;
        let Curve::Circle(e) = c.curve else {
            continue;
        };
        if a == b {
            continue;
        }
        let within = up(bound + c.accuracy);
        if !(up(circle_gap(e, rail) + ROUNDING * scale) <= within) {
            continue;
        }
        let eps = within / r;
        let (ta, tb) = (at(pa), at(pb));
        let inside = |t: f64| reach.min() - eps <= t && t <= reach.max() + eps;
        if !(inside(ta) && inside(tb)) {
            continue;
        }
        // the arc's own run from its start to its end, along the rail or against it
        let mid = c.curve.point(0.5 * (c.interval[0] + c.interval[1]));
        let tm = at(mid);
        let (lo, hi) = (ta.min(tb), ta.max(tb));
        if !(lo - eps <= tm && tm <= hi + eps) {
            continue;
        }
        arcs.push((lo, hi, c.edge, eps));
    }
    arcs.sort_by(|p, q| p.0.total_cmp(&q.0));
    let mut end = reach.min();
    for &(lo, hi, _, eps) in &arcs {
        if !((lo - end).abs() <= eps) {
            return None;
        }
        end = hi;
    }
    let last = arcs.last()?;
    ((end - reach.max()).abs() <= last.3).then(|| arcs.iter().map(|a| a.2).collect())
}

/// Whether `rail` over `reach` lies on the candidate's edge, a closed edge (one vertex at
/// both ends), within the run's `bound` and the edge's accuracy: the one-sided distance of
/// each from the other, both ways, so the rail runs along the whole edge and no farther. Two
/// circles take [`circle_gap`]'s closed form at the rounding level (as the run's own bound,
/// module docs step 3); other curves the certified [`curve_curve_gap`]. Not decided is not
/// on it.
fn on_closed_edge(
    rail: &Curve,
    reach: &Extent1d,
    c: &Candidate<'_>,
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let [(a, _), (b, _)] = c.ends;
    if a != b {
        return Ok(false);
    }
    let Some(over) = Extent1d::new(c.interval[0], c.interval[1]) else {
        return Ok(false);
    };
    let within = up(bound + c.accuracy);
    if let (Curve::Circle(r), Curve::Circle(e)) = (rail, c.curve) {
        budget.charge(1)?;
        let scale =
            1.0 + r.radius().mm().max(e.radius().mm()) + r.frame().origin().to_vec().length();
        let gaps = [
            circle_gap(r, e) + e.radius().mm() * short_of_turn(&over),
            circle_gap(e, r) + r.radius().mm() * short_of_turn(reach),
        ];
        return Ok(gaps.iter().all(|g| up(g + ROUNDING * scale) <= within));
    }
    for (x, xo, y, yo) in [(rail, reach, c.curve, &over), (c.curve, &over, rail, reach)] {
        budget.charge(1)?;
        match curve_curve_gap(x, xo, y, yo, Aim::near(within), budget, stop) {
            Ok(g) => {
                if g.exceeds(within) != Some(false) {
                    return Ok(false);
                }
            }
            Err(GapError::Undecided {
                why: Short::Exhausted(e),
                ..
            }) => return Err(TraceError::Exhausted(e)),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => return Err(TraceError::Stopped),
            Err(_) => return Ok(false),
        }
    }
    Ok(true)
}

/// How far every point of circle `a` is from circle `b` at most, in closed form: with `d` the
/// centres' offset, `n` the normals and `c = |n_a . n_b|`, a point of `a` is
/// `|d . n_b| + r_a sqrt(1 - c^2)` at most off `b`'s plane, and its distance from `b`'s axis
/// is between `r_a c - |d_perp|` and `r_a + |d_perp|` (`d_perp` the offset square to `n_b`),
/// so it is off `b` by at most the hypotenuse of the first and the larger of those two's
/// differences from `r_b`. Exact for coaxial circles; to rounding, not an interval bound.
fn circle_gap(a: &Circle, b: &Circle) -> f64 {
    let (ra, rb) = (a.radius().mm(), b.radius().mm());
    let (na, nb) = (a.frame().z().as_vec(), b.frame().z().as_vec());
    let d = a.frame().origin() - b.frame().origin();
    let along = d.dot(nb);
    let square = (d - nb * along).length();
    let c = na.dot(nb).abs().min(1.0);
    let off_plane = along.abs() + ra * (1.0 - c * c).max(0.0).sqrt();
    let near = (ra * c - square).max(0.0);
    let off_axis = (ra + square - rb).abs().max((rb - near).abs());
    fmath::hypot(off_plane, off_axis)
}

/// Whether the circle `rail` keeps to one side of the circle `edge` (a face's boundary) within
/// `within`, in their common plane (row PF4860): the grazing rule (ruling 12-09, row
/// `PF2434`; the trace's `held_on_face`), an exit counts only where a foot is past the
/// tolerance, read in closed form for a rail tangent to a coplanar circle (a round's rail
/// touching a hole's rim on the face it rolls on). The rail's points lie between `|d - r_a|` and `d + r_a` from the
/// edge circle's centre (`d` the centres' distance), so it dips at most `r_b - |d - r_a|`
/// into the edge's disc from outside, and at most `d + r_a - r_b` out of it from inside; the
/// rail is on one side where either is within `within`. The whole circle is read, so a rail
/// that grazes an arc of it grazes the arc too. The circles are coplanar where each one's
/// plane holds the other's centre and their normals agree, within `within` over the larger
/// radius. To rounding, as [`circle_gap`]; anything else (another curve, a tilted circle) is
/// not read here and goes to the general trace as before.
fn grazes(rail: &Curve, edge: &Curve, within: f64) -> bool {
    let (Curve::Circle(a), Curve::Circle(b)) = (rail, edge) else {
        return false;
    };
    let (ra, rb) = (a.radius().mm(), b.radius().mm());
    let (na, nb) = (a.frame().z().as_vec(), b.frame().z().as_vec());
    let off = a.frame().origin() - b.frame().origin();
    let scale = 1.0 + ra.max(rb) + a.frame().origin().to_vec().length();
    let slop = ROUNDING * scale;
    let tilt = na.cross(nb).length() * ra.max(rb);
    if !(up(off.dot(nb).abs() + tilt + slop) <= within && up(off.dot(na).abs() + slop) <= within) {
        return false;
    }
    let d = off.length();
    let outside = rb - (d - ra).abs();
    let inside = d + ra - rb;
    up(outside.min(inside) + slop) <= within
}

/// How much of a turn `over` falls short of: a circle over it reaches every point of the
/// whole circle within its radius times this.
fn short_of_turn(over: &Extent1d) -> f64 {
    (core::f64::consts::TAU - over.length()).max(0.0)
}

/// `b` widened by a quarter of each side (and a little where a side has no width).
pub(crate) fn padded(b: &Extent2d) -> Option<Extent2d> {
    let (x, y) = (b.x_interval(), b.y_interval());
    let px = 0.25 * x.length() + 1e-6;
    let py = 0.25 * y.length() + 1e-6;
    Extent2d::from_bounds(x.min() - px, y.min() - py, x.max() + px, y.max() + py)
}

fn up(x: f64) -> f64 {
    scx_num::interval::round_up(x)
}

/// Row PF4468 (the pin's #20026, `fillet_solver::p4::another_on_vertex_tip_shares_a_rail_end`):
/// the ends `(edge, vertex)` of `asked` edges other than `own` at a vertex other than `tip`
/// that shares a far end with `tip` (the other vertex of an edge at each, the pin's
/// `rail_far_ends`): the tangent bore seam's two chamfered edges, each ending at its own
/// vertex on the seam, their rails starting at the same pair of vertices. Decided on the
/// vertices, not on distances, as the pin's; the caller asks which of them are tangent
/// ends (the pin's on-vertex tips).
pub(crate) fn tips_sharing_rail_ends(
    body: &Brep,
    asked: &[EdgeId],
    tip: VertexId,
    own: EdgeId,
) -> Vec<(EdgeId, VertexId)> {
    let far = |v: VertexId| -> Vec<VertexId> {
        body.vertex(v).map_or_else(Vec::new, |vx| {
            vx.edges()
                .flat_map(|e| [e.start().id(), e.end().id()])
                .filter(|w| *w != v)
                .collect()
        })
    };
    let ends = far(tip);
    let mut out = Vec::new();
    for &e in asked.iter().filter(|&&e| e != own) {
        let Some(edge) = body.edge(e) else {
            continue;
        };
        for w in [edge.start().id(), edge.end().id()] {
            if w != tip && far(w).iter().any(|x| ends.contains(x)) {
                out.push((e, w));
            }
        }
    }
    out
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_testkit::bodies::made;

    /// Row PF11295: the touch at 5 is read as its two crossings; the crossings at 2 and 9, one on
    /// the far side of the finer list's own, stand as they were. No crossing about the touch, or
    /// a touch again, tells nothing.
    #[test]
    fn a_touch_told_apart_leaves_the_other_hits_as_they_were() {
        let hit = |t: f64, contact| CurveSurfaceHit::Point {
            t,
            uv: Point2::new(0.0, 0.0),
            point: Point3::new(t, 0.0, 0.0),
            contact,
        };
        let (x, o) = (Contact::Crossing, Contact::Tangent);
        let reach = Extent1d::new(0.0, 10.0).unwrap();
        let old = [hit(2.0, x), hit(5.0, o), hit(9.0, x)];
        let read = |told: &[CurveSurfaceHit]| refined(&old, &[(1, 1e-5)], told, &reach);
        let told = [hit(2.001, x), hit(4.99, x), hit(5.01, x), hit(8.999, x)];
        assert_eq!(
            read(&told).unwrap(),
            [hit(2.0, x), hit(4.99, x), hit(5.01, x), hit(9.0, x)]
        );
        // a crossing elsewhere is none of the touch's
        assert!(read(&[hit(2.001, x), hit(8.999, x)]).is_none());
        assert!(read(&[hit(2.001, x), hit(5.0, o), hit(8.999, x)]).is_none());
        // the rail's far end, read as a hit there: only what lies about it takes its place
        let old = [hit(2.0, x), hit(10.0, x)];
        let told = [hit(2.001, x), hit(9.98, x)];
        assert_eq!(
            refined(&old, &[(1, 1e-5)], &told, &reach).unwrap(),
            [hit(2.0, x), hit(9.98, x)]
        );
    }

    /// #798: a spindle's contacts are read at three stations, on one line where the ring is
    /// closed. A wall moved square to that line meets all three, and stands off between them by
    /// as much as it was moved: the bound says so at every azimuth.
    #[test]
    fn a_wall_off_a_spindles_axis_is_bounded_between_the_stations() {
        let (r, major, moved) = (4000.0, 2e-5, 1e-6);
        let o = Point3::new(0.0, 0.0, 0.0);
        let z = Vec3::Z;
        let centre = Centre::Ring { o, z, major };
        let wall = |by: Vec3| {
            let frame = Frame::new(o + by, z, Vec3::X).unwrap();
            let radius = Length::from_mm(r + major);
            Surface::Cylinder(scx_surface::Cylinder::new(frame, radius, Sense::Forward).unwrap())
        };
        assert_eq!(centre.off_wall(&wall(Vec3::ZERO), r), 0.0);
        let off = wall(Vec3::Y * moved);
        let stands_off = |turn: f64| {
            let at = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
            let (c, q) = centre.ball_at(o + at * r, &off, r).unwrap();
            let q = q.unwrap();
            assert!((q.distance(c) - r).abs() < 1e-11);
            ((q - (o + Vec3::Y * moved)).length() - (r + major)).abs()
        };
        let bound = centre.off_wall(&off, r);
        assert!(stands_off(0.0) < 1e-11 && stands_off(core::f64::consts::PI) < 1e-11);
        assert!((stands_off(core::f64::consts::FRAC_PI_2) - moved).abs() < 1e-11);
        for k in 0..64 {
            assert!(stands_off(f64::from(k) * 0.1) <= bound + 1e-11);
        }
        // no spindle, or no wall: the foot is read from the centre and nothing is owed
        assert_eq!(centre.off_wall(&off, 0.5 * major), 0.0);
    }

    /// A rail must be proved clear of a NURBS neighbour's boundary even
    /// if its surface box is far away. Test the box partition directly,
    /// so the block need not have enough edges to trigger the tree.
    #[test]
    fn a_nurbs_neighbour_goes_to_the_boundary_test_unboxed() {
        let doc = Document::default();
        let body = made::block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let edge = body.edges().next().unwrap();
        let mut fins = edge.fins();
        let cap = fins.next().unwrap().face;
        let wall = fins.next().unwrap().face;
        let f = body.face(wall).unwrap();
        let domain = padded(&padded(&f.uv_box().unwrap()).unwrap()).unwrap();
        let net = f.surface().to_nurbs(&domain).unwrap();
        let mut draft = body.edit();
        draft.face_mut(wall).unwrap().surface = Surface::Nurbs(Arc::new(net));
        let changed = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let rim = Rim::of(&changed, cap);
        let cands = rim.cands.unwrap();
        let boxes = Boxes::of(&changed, &cands).unwrap();
        let index = cands.iter().position(|c| c.edge == edge.id()).unwrap();
        assert_eq!(boxes.unboxed, [index]);
        assert_eq!(boxes.items.len(), cands.len() - 1);
    }

    /// Row PF7662: a rail beside an edge that leans to the coordinates is clear of it though
    /// their boxes overlap; one that lies on it is read as near after [`CLEAR_PAIRS`] pairs and
    /// no more; and the caller's budget and stop end the search.
    #[test]
    fn a_rail_is_held_off_a_leaning_edge_within_a_hard_count() {
        let doc = Document::default();
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(s, s, 0.0)).unwrap();
        let body = made::block(&frame, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let face = body.faces().next().unwrap();
        let cands = Rim::of(&body, face.id()).cands.unwrap();
        let c = cands
            .iter()
            .find(|c| {
                let d = c.ends[1].1 - c.ends[0].1;
                d.x.abs() > 1.0 && d.y.abs() > 1.0
            })
            .unwrap();
        let along = (c.ends[1].1 - c.ends[0].1).normalized().unwrap().as_vec();
        let side = Vec3::Z.cross(along);
        let reach = Extent1d::new(0.0, 10.0).unwrap();
        let read = |off: f64, budget: &mut Budget, stop: &Stop| {
            let rail = Curve::Line(Line::new(c.ends[0].1 + side * off, along).unwrap());
            clears_boundary(&rail, &reach, c, 1e-6, 0.0, budget, stop)
        };
        let go = Stop::new();
        for off in [0.5, -0.5] {
            let mut budget = Budget::unlimited();
            assert!(read(off, &mut budget, &go).unwrap(), "{off}");
            assert!(budget.used() > 3, "{off}: their boxes overlap");
        }
        let mut budget = Budget::unlimited();
        assert!(!read(0.0, &mut budget, &go).unwrap());
        assert_eq!(budget.used(), CLEAR_PAIRS as u64);
        let short = read(0.0, &mut Budget::new(100), &go);
        assert!(matches!(short, Err(TraceError::Exhausted(_))), "{short:?}");
        let stop = Stop::new();
        stop.set();
        let stopped = read(0.5, &mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(TraceError::Stopped)), "{stopped:?}");
    }

    /// An edge of `body` read as a candidate over the whole of `curve` instead of its own.
    fn read_as<'a>(body: &'a Brep, curve: &'a Curve) -> Candidate<'a> {
        let edge = body.edges().next().unwrap();
        let face = body.faces().next().unwrap();
        let [a, b] = edge.ends();
        Candidate {
            edge: edge.id(),
            onto: face.id(),
            across: leave::Across::Nurbs(face.surface()),
            curve,
            interval: [0.0, 1.0],
            accuracy: 0.0,
            ends: [(a, curve.point(0.0)), (b, curve.point(1.0))],
        }
    }

    /// The Bezier curve of `poles`.
    fn bezier(poles: &[[f64; 3]]) -> Curve {
        let n = poles.len();
        let knots = [vec![0.0; n], vec![1.0; n]].concat();
        let kv = KnotVector::new(n - 1, knots).unwrap();
        let curve = NurbsCurve::<3>::new(kv, poles.to_vec(), None).unwrap();
        Curve::Nurbs(Arc::new(curve))
    }

    /// Row PF7913: a rail that ends square on the edge it joins at is clear of it but there; where
    /// the edge is not the join's own, it is held off all of the rail. So the join's own edge is
    /// near where it bends back over the rail, close to the join or far in, and where the rail
    /// leaves it at under [`LEAST_LEAN`].
    #[test]
    fn a_rail_leaves_its_join_s_edge_once() {
        let doc = Document::default();
        let body = made::block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let tol = 1e-6;
        let rail = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let reach = Extent1d::new(0.0, 5.0).unwrap();
        let read = |edge: &Curve, joined: [bool; 2]| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let c = read_as(&body, edge);
            clear_but_at_joins(&rail, &reach, joined, &c, tol, 0.0, &mut budget, &stop).unwrap()
        };
        let (start, none) = ([true, false], [false; 2]);
        // the join's edge, through the rail's start and from it
        let through = bezier(&[[0.0, -4.0, 0.0], [0.0, 4.0, 0.0]]);
        let from = bezier(&[[0.0, 0.0, 0.0], [0.5, 4.0, 0.0]]);
        for edge in [&through, &from] {
            assert!(read(edge, start));
            assert!(!read(edge, none), "no join's edge");
            assert!(!read(edge, [false, true]), "the other join's edge");
        }
        // it comes back over the rail: 2.7 in, and within the stretch at the join
        for x in [3.0, 2.0 * tol] {
            let back = bezier(&[
                [0.0, 0.0, 0.0],
                [0.0, 2.0 * x, 0.0],
                [2.0 * x, -2.0 * x, 0.0],
            ]);
            assert!(!read(&back, start), "back at {x}");
        }
        for (degrees, clear) in [
            (25.0_f64, false),
            (35.0, true),
            (145.0, true),
            (155.0, false),
        ] {
            let a = degrees.to_radians();
            let edge = bezier(&[[0.0; 3], [4.0 * fmath::cos(a), 4.0 * fmath::sin(a), 0.0]]);
            assert_eq!(read(&edge, start), clear, "{degrees} degrees");
        }
    }

    /// Row PF7913 (review 1262K): the join's edge leans 45 degrees and lies off the limit, its foot
    /// within the tolerance. Ahead of the rail the two cross 1.25 tolerances into the run, and it
    /// is near; behind it, or 0.9 in, it is clear. On a line and on a circle of radius 2, at either
    /// end of the run.
    #[test]
    fn a_rail_crosses_its_join_s_edge_no_farther_in_than_the_tolerance() {
        let doc = Document::default();
        let body = made::block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let (r, tol) = (2.0, 1e-6);
        let turning = circle(Point3::new(0.0, r, 0.0), Vec3::Z, r);
        let [x, y] = [turning.frame().x(), turning.frame().y()].map(|d| -d.as_vec().y);
        let at = fmath::atan2(y, x);
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let back = Curve::Line(Line::new(Point3::ORIGIN, -Vec3::X).unwrap());
        let ext = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        for (rail, reach, joined) in [
            (line, ext(0.0, 1.0), [true, false]),
            (back, ext(-1.0, 0.0), [false, true]),
            (Curve::Circle(turning), ext(at, at + 0.5), [true, false]),
        ] {
            for (ahead, clear) in [(1.25, false), (0.9, true), (-1.25, true)] {
                let x = ahead * tol;
                let edge = bezier(&[[x - 4.0, -4.0, 0.0], [x + 4.0, 4.0, 0.0]]);
                let c = read_as(&body, &edge);
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let got =
                    clear_but_at_joins(&rail, &reach, joined, &c, tol, 0.0, &mut budget, &stop);
                assert_eq!(got.unwrap(), clear, "{ahead} ahead of {rail:?}");
            }
        }
    }

    /// Row PF7913 (review 1259Y): a second trim 0.8 rooms along a great circle from its join,
    /// square to it, crosses it there. It is 1.2 rooms clear of the circle two rooms in, so what
    /// is left past those says nothing of it: the whole rail is read against it, and it is near.
    #[test]
    fn a_second_trim_near_a_join_is_read_over_the_whole_rail() {
        let doc = Document::default();
        let body = made::block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let (r, tol) = (2.0, 1e-6);
        // from the origin along x
        let turning = circle(Point3::new(0.0, r, 0.0), Vec3::Z, r);
        let [x, y] = [turning.frame().x(), turning.frame().y()].map(|d| -d.as_vec().y);
        let at = fmath::atan2(y, x);
        let rail = Curve::Circle(turning);
        assert!((rail.point(at) - Point3::ORIGIN).length() < 1e-12);
        let trim = bezier(&[[0.8 * tol, -4.0, 0.0], [0.8 * tol, 4.0, 0.0]]);
        let c = read_as(&body, &trim);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let two_in = Extent1d::new(at + 2.0 * tol / r, at + 1.0).unwrap();
        assert!(clears_boundary(&rail, &two_in, &c, tol, 0.0, &mut budget, &stop).unwrap());
        let whole = Extent1d::new(at, at + 1.0).unwrap();
        let near = clear_but_at_joins(&rail, &whole, [false; 2], &c, tol, 0.0, &mut budget, &stop);
        assert!(!near.unwrap());
    }

    /// Row PF7913: only the edge a join is made over is read as ending the rail there: out of the
    /// join's vertex, the chain's next link beside the face across it.
    #[test]
    fn a_join_is_its_own_edge_s() {
        let doc = Document::default();
        let body = made::block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let face = body.faces().next().unwrap();
        let cands = Rim::of(&body, face.id()).cands.unwrap();
        let own = cands.first().unwrap();
        let v = own.ends[0].0;
        // the link on from `v`, off this face: it bounds the face across `own`
        let next = body
            .vertex(v)
            .unwrap()
            .edges()
            .find(|e| e.fins().all(|f| f.face != face.id()))
            .unwrap()
            .id();
        let (joins, beside) = ([Some(v), None], [Some(next), None]);
        for c in &cands {
            // `own`, and the face's other edge out of `v`, whose face across has `next` too
            let at = c.ends.iter().any(|x| x.0 == v);
            assert_eq!(accounts_for(&body, joins, beside, c), [at, false]);
            let alone = accounts_for(&body, joins, [None; 2], c);
            assert_eq!(alone, [false; 2], "no link beside");
        }
        // a link that runs on along the face's own edge ends no rail there
        let along = cands
            .iter()
            .find(|c| c.edge != own.edge && c.ends.iter().any(|x| x.0 == v))
            .unwrap();
        for c in &cands {
            let got = accounts_for(&body, joins, [Some(along.edge), None], c);
            assert_eq!(got, [false; 2], "{:?}", c.edge);
        }
    }

    /// Row PF1631: a rational quadratic quarter circle of radius 28.5 about the x axis at
    /// x = 18 (a revolved rib's root stored as a spline), copied through a foot at radius 30
    /// and x = 19 at the arc's middle, lies on that coaxial circle at the spine's own
    /// parameter: each point at the spine's angle, radius 30 and x = 19, to rounding. A line
    /// spine is not this copy's ([`rigid`]'s), a spine off any circle about the axis (the arc
    /// about a parallel axis 1 away) gets none, and a spine point on the axis has none.
    #[test]
    fn a_nurbs_circle_spine_is_copied_coaxially_through_the_foot() {
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let r = 28.5;
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let spine = Curve::Nurbs(Arc::new(
            NurbsCurve::<3>::new(
                kv,
                vec![[18.0, r, 0.0], [18.0, r, r], [18.0, 0.0, r]],
                Some(vec![1.0, s, 1.0]),
            )
            .unwrap(),
        ));
        let axis = (Point3::ORIGIN, Vec3::X);
        let mid = spine.point(0.5);
        let foot = Point3::new(19.0, mid.y * 30.0 / r, mid.z * 30.0 / r);
        let whole = (Extent1d::new(0.0, 1.0).unwrap(), 1e-9);
        let copy = coaxial(&spine, axis, foot, whole).unwrap();
        for k in 0..=16 {
            let t = f64::from(k) / 16.0;
            let (p, q) = (spine.point(t), copy.point(t));
            assert!((q.x - 19.0).abs() < 1e-12, "{t}: x {}", q.x);
            assert!((fmath::hypot(q.y, q.z) - 30.0).abs() < 1e-12, "{t}: radius");
            let turn = q.y * p.z - q.z * p.y;
            assert!(
                turn.abs() < 1e-9 && q.y * p.y + q.z * p.z > 0.0,
                "{t}: turned {turn}"
            );
        }
        assert!((copy.point(0.5) - foot).length() < 1e-12);
        let line = Curve::Line(Line::new(Point3::new(0.0, 1.0, 0.0), Vec3::X).unwrap());
        assert!(coaxial(&line, axis, foot, whole).is_none());
        let off = (Point3::new(0.0, 1.0, 0.0), Vec3::X);
        assert!(coaxial(&spine, off, foot, whole).is_none());
        let on_axis = Curve::Nurbs(Arc::new(
            NurbsCurve::<3>::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
                None,
            )
            .unwrap(),
        ));
        assert!(coaxial(&on_axis, axis, foot, whole).is_none());
    }

    /// Row PF11237: how far a spline and its coaxial copies stray from their circles is enclosed, not
    /// read at stations. A rational quarter circle is cut twice between two of 17 stations and the
    /// pole between the cuts moved out, its ends held: every station reads as before, and the
    /// bound holds the piece. So it does for the copies at a smaller and a larger radius, each by
    /// its own, and for a pole moved along the axis.
    #[test]
    fn what_a_spline_strays_from_its_circle_between_stations_is_enclosed() {
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let r = 1.5;
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let poles = vec![[r, 0.0, 7.0], [r, r, 7.0], [0.0, r, 7.0]];
        let whole = NurbsCurve::<3>::new(kv, poles, Some(vec![1.0, s, 1.0])).unwrap();
        let (a, b) = (5.2 / 16.0, 5.8 / 16.0);
        let cut = whole.insert_knot(a, 2).unwrap().insert_knot(b, 2).unwrap();
        assert_eq!(cut.points().len(), 7);
        let moved = |by: [f64; 3]| {
            let mut poles = cut.points().to_vec();
            for (x, d) in poles[3].iter_mut().zip(by) {
                *x += d;
            }
            let weights = cut.weights().map(<[f64]>::to_vec);
            let n = NurbsCurve::<3>::new(cut.knot_vector().clone(), poles, weights).unwrap();
            Curve::Nurbs(Arc::new(n))
        };
        let axis = (Point3::ORIGIN, Vec3::Z);
        let (over, tm) = (Extent1d::new(0.0, 1.0).unwrap(), 0.5);
        let read = |c: &Curve| {
            let mut budget = Budget::unlimited();
            let off = strayed(c, axis, (over, tm), &mut budget, &Stop::new());
            (off.unwrap().unwrap(), budget.used())
        };
        // the most of `n + 1` even stations
        let seen = |c: &Curve, n: u32| {
            let at = |t: f64| {
                let p = c.point(t);
                (p.z, fmath::hypot(p.x, p.y))
            };
            let (h0, r0) = at(tm);
            (0..=n)
                .map(|i| at(f64::from(i) / f64::from(n)))
                .map(|(h, r)| fmath::hypot(h - h0, r - r0))
                .fold(0.0, f64::max)
        };
        let still = Curve::Nurbs(Arc::new(cut.clone()));
        assert!(read(&still).0 < 1e-13, "{}", read(&still).0);
        let turn = 0.5 * (a + b) * core::f64::consts::FRAC_PI_2;
        let (sin, cos) = fmath::sin_cos(turn);
        for (by, out) in [
            ([4e-7 * cos, 4e-7 * sin, 0.0], true),
            ([0.0, 0.0, 4e-7], false),
        ] {
            let spine = moved(by);
            let mut offs = Vec::new();
            for radius in [0.9, r, 4.0] {
                let mid = spine.point(tm);
                let k = radius / r;
                let foot = Point3::new(mid.x * k, mid.y * k, 6.0);
                let held = coaxial(&spine, axis, foot, (over, 1e-5)).unwrap();
                let plain = coaxial(&still, axis, foot, (over, 1e-5)).unwrap();
                for i in 0..=16 {
                    let t = f64::from(i) / 16.0;
                    assert_eq!(held.point(t), plain.point(t), "station {i}");
                }
                let (off, _) = read(&held);
                let (few, many) = (seen(&held, 16), seen(&held, 4000));
                assert!(few < 1e-13 && many > 1e-7, "{few:e}, {many:e}");
                assert!(off >= many && off <= 2.0 * many, "{off:e}, {many:e}");
                offs.push(off);
            }
            // out by the radius, and along the axis alike
            assert_eq!(offs[2] > 2.0 * offs[1], out, "{offs:?}");
            assert_eq!(offs[1] > 1.5 * offs[0], out, "{offs:?}");
            let (_, spent) = read(&spine);
            let got = strayed(
                &spine,
                axis,
                (over, tm),
                &mut Budget::new(spent - 1),
                &Stop::new(),
            );
            assert!(matches!(got, Err(TraceError::Exhausted(_))));
            let stop = Stop::new();
            stop.set();
            let got = strayed(&spine, axis, (over, tm), &mut Budget::unlimited(), &stop);
            assert!(matches!(got, Err(TraceError::Stopped)));
        }
    }

    /// Row PF11237: the work of [`strayed`] on an arc in many spans is paid for by span, twice the
    /// spans twice the work, and a short run late on it costs as much on the longer arc; a stop set
    /// before the call is read before any point, and one set while the ends are read ends it there.
    #[test]
    fn the_stray_of_an_arc_in_many_spans_is_paid_for_and_stops() {
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let poles = vec![[1.5, 0.0, 7.0], [1.5, 1.5, 7.0], [0.0, 1.5, 7.0]];
        let whole = NurbsCurve::<3>::new(kv, poles, Some(vec![1.0, s, 1.0])).unwrap();
        let axis = (Point3::ORIGIN, Vec3::Z);
        let cut = |n: u32| {
            let mut c = whole.clone();
            for k in 1..n {
                c = c.insert_knot(f64::from(k) / f64::from(n), 1).unwrap();
            }
            Curve::Nurbs(Arc::new(c))
        };
        let spent = |c: &Curve, [lo, hi]: [f64; 2]| {
            let over = Extent1d::new(lo, hi).unwrap();
            let mut budget = Budget::unlimited();
            let off = strayed(c, axis, (over, over.mid()), &mut budget, &Stop::new());
            assert!(off.unwrap().unwrap() < 1e-12);
            budget.used()
        };
        let (few, many) = (cut(256), cut(512));
        // no piece is halved: its two ends (each shared) and its nine
        assert_eq!(spent(&few, [0.0, 1.0]), 1 + 256 * 10);
        assert_eq!(spent(&many, [0.0, 1.0]), 1 + 512 * 10);
        let late = |n: f64| [1.0 - 4.5 / n, 1.0 - 2.5 / n];
        assert_eq!(spent(&few, late(256.0)), 1 + 3 * 10);
        assert_eq!(spent(&many, late(512.0)), 1 + 3 * 10);

        let over = Extent1d::new(0.0, 1.0).unwrap();
        let (mut some, stop) = (Budget::unlimited(), Stop::new());
        stop.set();
        let got = strayed(&many, axis, (over, 0.5), &mut some, &stop);
        assert!(matches!(got, Err(TraceError::Stopped)));
        assert_eq!(some.used(), 0);
        let (stop, mut read) = (Stop::new(), 0);
        let ends = (0..512).inspect(|&k| {
            if k == 7 {
                stop.set();
            }
        });
        let seen_at = |t: f64| {
            read += 1;
            t
        };
        let got = most_seen(ends.map(f64::from), seen_at, &mut some, &stop);
        assert!(matches!(got, Err(TraceError::Stopped)));
        assert_eq!((read, some.used()), (7, 8));
    }

    /// Row PF11237, t2's case (1370Q): two quarter turns of radius 1, their middle poles `a` and
    /// `b` high, the rest flat. A quarter's hull is `H / sqrt 2` high, and `H s / (1 + s)` once halved
    /// (`s = sqrt 1/2`). The last is read first: the lower one last, both are halved; the higher one
    /// last, its middle's point lets the other's whole hull stand.
    #[test]
    fn the_stray_reads_its_pieces_from_the_last() {
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let high = 5e-6;
        let off = |[a, b]: [f64; 2]| {
            let knots = vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
            let poles = vec![
                [1.0, 0.0, 0.0],
                [1.0, 1.0, a],
                [0.0, 1.0, 0.0],
                [-1.0, 1.0, b],
                [-1.0, 0.0, 0.0],
            ];
            let kv = KnotVector::new(2, knots).unwrap();
            let c = NurbsCurve::<3>::new(kv, poles, Some(vec![1.0, s, 1.0, s, 1.0])).unwrap();
            let c = Curve::Nurbs(Arc::new(c));
            let over = Extent1d::new(0.0, 1.0).unwrap();
            let axis = (Point3::ORIGIN, Vec3::Z);
            strayed(
                &c,
                axis,
                (over, 0.5),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .unwrap()
        };
        let halved = high * s / (1.0 + s);
        let whole = 0.8 * high * s;
        for (heights, want) in [([high, 0.8 * high], halved), ([0.8 * high, high], whole)] {
            let got = off(heights);
            assert!(
                (got - want).abs() < 1e-6 * want,
                "{heights:?}: {got}, not {want}"
            );
        }
    }

    /// A foot on the edge out of a join is on the face; one a little more than the edge's
    /// bound off it is not, on either side; and at a free end, or of a run started inside
    /// its edge, no foot is taken by this.
    #[test]
    fn a_first_foot_on_the_boundary_is_taken_at_a_join_only() {
        let body = made::block(
            &Frame::WORLD,
            [Length::from_mm(10.0); 3],
            &Document::default(),
        )
        .unwrap()
        .body;
        let zone = body.resolution().zone().mm();
        // an upright edge, one of its faces and the face's other edge at the upright's end
        let upright = body
            .edges()
            .find(|e| {
                let d = e.end().point() - e.start().point();
                d.x.abs() + d.y.abs() < 1e-9
            })
            .unwrap();
        let v = upright.end();
        let face = upright.fins().next().unwrap().face;
        let own = v
            .edges()
            .find(|e| e.id() != upright.id() && e.fins().any(|f| f.face == face))
            .unwrap();
        let far = [own.start(), own.end()]
            .into_iter()
            .find(|x| x.id() != v.id())
            .unwrap();
        let along = (far.point() - v.point()).normalized().unwrap().as_vec();
        let foot = v.point() + (upright.start().point() - v.point()) * 0.2;
        let rims = Rims::new(&body);
        let on = |from: Option<VertexId>, off: f64| {
            on_join_edge(
                &rims,
                &own.id().into(),
                from,
                face,
                foot + along * off,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        for side in [1.0, -1.0] {
            assert!(on(Some(v.id()), side * 0.9 * zone));
            assert!(!on(Some(v.id()), side * 1.1 * zone));
        }
        assert!(on(Some(v.id()), 0.0));
        assert!(!on(None, 0.0), "a free end, or a start inside the edge");
        assert!(!on(Some(far.id()), 0.0), "the edge's other end");
    }

    fn circle(o: Point3, z: Vec3, r: f64) -> Circle {
        let frame = Frame::new(
            o,
            z,
            z.cross(Vec3::Z)
                .normalized()
                .map_or(Vec3::X, scx_num::vector3d::UnitVec3::as_vec),
        )
        .or_else(|| Frame::new(o, z, Vec3::X))
        .unwrap();
        Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()
    }

    /// PF1937: two coaxial circles are `hypot(dz, dr)` apart both ways, exactly as
    /// [`circle_gap`] gives; for a circle tilted and moved off another, every one of 720
    /// points around it is no farther from the other than the bound, and the bound is within
    /// a few times the largest of them.
    #[test]
    fn a_circle_gap_bounds_every_point() {
        let a = circle(Point3::ORIGIN, Vec3::Z, 10.0);
        let b = circle(Point3::new(0.0, 0.0, 2.0), Vec3::Z, 10.5);
        let want = fmath::hypot(2.0, 0.5);
        assert!((circle_gap(&a, &b) - want).abs() < 1e-12);
        assert!((circle_gap(&b, &a) - want).abs() < 1e-12);
        let tilted = Vec3::new(0.01, 0.0, 1.0).normalized().unwrap().as_vec();
        let c = circle(Point3::new(0.03, -0.02, 0.05), tilted, 10.02);
        for (x, y) in [(&c, &a), (&a, &c)] {
            let bound = circle_gap(x, y);
            let worst = (0..720)
                .map(|k| circle_distance(y, x.point(f64::from(k) * core::f64::consts::TAU / 720.0)))
                .fold(0.0_f64, f64::max);
            assert!(worst <= bound, "{worst} past {bound}");
            assert!(bound <= 4.0 * worst, "{bound} far past {worst}");
        }
    }

    /// PF4860: a rail circle tangent to a coplanar circle edge from outside (a round's rail
    /// reaching a hole's rim) or from inside (around an island) grazes it, at the touch and
    /// within the allowance past it; one pushed past by twice the allowance, one crossing it,
    /// one lifted off its plane or tilted out of it does not.
    #[test]
    fn a_rail_touching_a_coplanar_circle_grazes_it() {
        let w = 1e-5;
        let rail = |x: f64, z: f64, tilt: f64| {
            Curve::Circle(circle(
                Point3::new(40.0, 25.0, z),
                Vec3::new(tilt, 0.0, 1.0),
                x,
            ))
        };
        let hole = Curve::Circle(circle(Point3::new(12.0, 25.0, 8.0), Vec3::Z, 4.0));
        let island = Curve::Circle(circle(Point3::new(34.0, 25.0, 8.0), Vec3::Z, 30.0));
        // the rail of radius 24 about (40, 25) touches the hole's rim at (16, 25)
        assert!(grazes(&rail(24.0, 8.0, 0.0), &hole, w));
        assert!(grazes(&rail(24.0 + 0.9 * w, 8.0, 0.0), &hole, w));
        assert!(grazes(&rail(23.0, 8.0, 0.0), &hole, w), "clear of it");
        assert!(!grazes(&rail(24.0 + 2.0 * w, 8.0, 0.0), &hole, w));
        assert!(!grazes(&rail(25.0, 8.0, 0.0), &hole, w), "crossing it");
        assert!(
            !grazes(&rail(24.0, 8.0 + 2.0 * w, 0.0), &hole, w),
            "off its plane"
        );
        assert!(!grazes(&rail(24.0, 8.0, 1e-3), &hole, w), "tilted");
        // inside a circle of radius 30 about (34, 25), touching it from inside at (64, 25)
        assert!(grazes(&rail(24.0, 8.0, 0.0), &island, w));
        assert!(!grazes(&rail(24.0 + 2.0 * w, 8.0, 0.0), &island, w));
        let line = Curve::Line(Line::new(Point3::new(16.0, 0.0, 8.0), Vec3::Y).unwrap());
        assert!(!grazes(&rail(24.0, 8.0, 0.0), &line, w), "a circle only");
        assert!(
            circle_distance(
                &circle(Point3::new(12.0, 25.0, 8.0), Vec3::Z, 4.0),
                Point3::new(16.0, 25.0, 8.0)
            ) < 1e-12
        );
    }
}
