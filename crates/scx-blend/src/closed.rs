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
//!    on every analytic surface); the foot must be the radius off the centre and inside its
//!    face. A ball whose feet are off its faces there is read at a joined end instead
//!    ([`Ask::from`]), where a foot is on its face's boundary, on the edge out of the join.
//! 3. **Bound.** The rail is the spine's copy through the foot, so its distance to the
//!    exact foot curve is affine along a line and constant about a circle: the largest
//!    residual at the reach's ends and middle (the distance from the rail's point to the
//!    centre's foot, and how far that foot is off the radius) bounds it everywhere, to
//!    rounding. Twice that plus a rounding term is the run's bound. It is a closed-form
//!    claim at the rounding level, not an interval certificate; a bound past a thousandth of
//!    the tolerance is the general trace's.
//! 4. **Ends.** Each boundary edge of the rail's face (as [`crate::leaves`] takes them) is
//!    cut by the rail in closed form ([`intersect_curve`]): a crossing counts where its
//!    point is on the edge as [`crate::leaves`] judges it, and the first along each way from
//!    the middle ends the rail there, with its [`Leave`] made at once. A tangent contact or
//!    an overlap is the general trace's. A crossing read at a limit that joins nothing is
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
//! [`FEW_EDGES`] or fewer every edge is cut, unboxed.

// `!(x < bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_algo::box_tree::BoxTree;
use scx_brep::{Brep, EdgeId, FaceId, UvSide, VertexId};
use std::collections::BTreeMap;
use std::ops::Deref;
use std::sync::{Arc, OnceLock};

use scx_curve::{Circle, Curve, Curve2, Inversion, Line};
use scx_num::budget::{Budget, Stop};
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
    Aim, Contact, CurveSurfaceHit, GapError, Short, Sphere, Surface, SurfaceError, curve_curve_gap,
    intersect_curve, pcurve_edge_gap, pcurve_of, pcurve_through,
};

use crate::leave::{self, Candidate};
use crate::{Leave, TraceEnd, TraceError};

pub(crate) mod mitre;
pub(crate) mod past_end;
pub(crate) mod still;

use still::Turned;

/// The share of the tolerance a closed-form run's bound may reach.
const SHARE: f64 = 1e-3;

/// How far off the radius (relative to it) the middle's foot may be.
const ON_RADIUS: f64 = 1e-9;

/// The least sine of the angle a rail crosses the surface across an edge at.
const LEAST_SINE: f64 = 1e-6;

/// The rounding term of the bound, relative to the model's scale.
const ROUNDING: f64 = 1e-12;

/// A closed-form run's proof: its bound and where its rails leave their faces.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Closed {
    pub(crate) bound: f64,
    pub(crate) leaves: Vec<Leave>,
    /// The rail that is one point, where one is (row `BL31b`).
    pub(crate) pole: Option<Pole>,
    /// The centre of a ball that stands still along its edge, its blend's spine the ball's
    /// great circle ([`still`]).
    pub(crate) still: Option<Point3>,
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
    /// Whether the plan reads every run's stall ([`crate::trace::Run::stall`]) and settles
    /// it by a roll-on past the rail's crossing, else refuses it (row `PF1602`,
    /// [`Rims::settling_stalls`]).
    settles: bool,
    /// The analytic surfaces the plan's NURBS and offset faces stand for
    /// ([`crate::stand_in`]).
    analytic: BTreeMap<FaceId, Arc<Surface>>,
    /// Each edge's first still ball read by a face's curvature, with its question and walk,
    /// for the stations after to take where theirs walk alike ([`still::Shared`], row
    /// `PF2412`).
    still: BTreeMap<EdgeId, OnceLock<still::Shared>>,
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
            settles: false,
            analytic: BTreeMap::new(),
            still: body.edges().map(|e| (e.id(), OnceLock::new())).collect(),
        }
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
            let _ = slot.set(read);
        }
    }

    /// These rims with the analytic surfaces the plan's faces stand for
    /// ([`crate::stand_in`]).
    pub(crate) fn standing(mut self, analytic: BTreeMap<FaceId, Arc<Surface>>) -> Self {
        self.analytic = analytic;
        self
    }

    /// The analytic surface `face` stands for, where it is a NURBS or offset face the plan
    /// read as one ([`crate::stand_in`]).
    pub(crate) fn analytic(&self, face: FaceId) -> Option<&Arc<Surface>> {
        self.analytic.get(&face)
    }

    /// These rims with the sides that roll over (row `PF80`).
    pub(crate) fn rolled(mut self, rolled: Vec<crate::tangent_roll::RolledOver>) -> Self {
        self.rolled = rolled;
        self
    }

    /// The face edge `e`'s side on `face` rolls over onto, where it does (row `PF80`).
    pub(crate) fn onto(&self, e: EdgeId, face: FaceId) -> Option<FaceId> {
        self.rolled
            .iter()
            .find(|r| r.edge == e && r.off == face)
            .map(|r| r.onto)
    }

    /// These rims with the ends of asked edges the plan settles by its roll-on to an End.
    pub(crate) fn rolling_to(mut self, ends: Vec<(EdgeId, VertexId)>) -> Self {
        self.to_ends = ends;
        self
    }

    /// At `e`'s start and end, whether the plan settles the end by its roll-on to an End
    /// (the pin's `end_past_tangent_edge`): a march toward it that stalls after a rail left
    /// its face runs out there (the pin's #2406). Neither for an edge not asked.
    pub(crate) fn to_ends(&self, e: EdgeId) -> [bool; 2] {
        let Some(edge) = self.body.edge(e) else {
            return [false; 2];
        };
        [edge.start().id(), edge.end().id()].map(|v| self.to_ends.contains(&(e, v)))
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

    /// These rims with the plan's asked edges.
    pub(crate) fn asked(mut self, edges: &[EdgeId]) -> Self {
        self.asked = edges.to_vec();
        self
    }

    /// Whether `e` is one of the plan's asked edges.
    pub(crate) fn is_asked(&self, e: EdgeId) -> bool {
        self.asked.contains(&e)
    }

    /// Whether an asked edge other than `own` ends at `v`: the chain runs on there into
    /// another blended edge's round (the pin's `end_runs_on`).
    fn runs_on(&self, v: VertexId, own: EdgeId) -> bool {
        self.body.vertex(v).is_some_and(|vx| {
            vx.edges()
                .any(|e| e.id() != own && self.asked.contains(&e.id()))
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
    /// one that failed.
    fn nurbs_of(&self, body: &Brep, own: EdgeId, face: FaceId) -> Option<bool> {
        match &self.cands {
            Some(_) => Some(self.nurbs.iter().any(|e| *e != own)),
            None => leave::candidates(body, own, face)
                .ok()
                .map(|cs| cs.iter().any(|c| !c.across.is_analytic())),
        }
    }

    /// Whether the closed-form run gives way on `face` for a NURBS or procedural face across
    /// another edge (row `BL7n`): `true` too where the edges fail to list, as the run then does.
    fn nurbs(&self, body: &Brep, own: EdgeId, face: FaceId) -> bool {
        self.nurbs_of(body, own, face) != Some(false)
    }

    /// The face's edges other than `own` a rail boxed `rail` may cut (module docs), in the
    /// face's order; every one on a face of [`FEW_EDGES`] or fewer, or where the rail or a
    /// face across has no box.
    fn near(
        &self,
        body: &Brep,
        own: EdgeId,
        rail: Option<&Extent3d>,
        near: f64,
    ) -> Vec<&Candidate<'a>> {
        let Some(cands) = &self.cands else {
            return Vec::new();
        };
        if cands.len() <= FEW_EDGES {
            return cands.iter().filter(|c| c.edge != own).collect();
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
            .filter(|c| c.edge != own)
            .collect()
    }
}

impl Boxes {
    fn of(body: &Brep, cands: &[Candidate<'_>]) -> Option<Self> {
        let mut boxes = Vec::with_capacity(cands.len());
        let mut items = Vec::with_capacity(cands.len());
        let mut unboxed = Vec::new();
        for (k, c) in cands.iter().enumerate() {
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
    pub(crate) edge: EdgeId,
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
        ask.body, ask.edge, ask.blend, ask.tm, ask.tol, budget, stop,
    )? && !rail.past_axis
    {
        return Err(TraceError::RailBelowResolution {
            edge: ask.edge,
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
    let margin = ask.body.edge(ask.edge).map_or(0.0, |e| {
        crate::plan::FIT_MARGIN * crate::chain::accuracy(ask.body, e)
    });
    if shape.is_none()
        && still.is_none()
        && let Some(still::Open {
            face,
            fits,
            partial,
        }) = still::open_zone(ask, budget, stop)?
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
            edge: ask.edge,
            face,
            fits,
        });
    }
    // after the collapsed offsets, a ball every one of whose positions on the faces lies
    // past an end: refused before the march, naming the size whose round has a section
    // between the ends less the fit margin (the pin's `refuse_balls_past_an_end`, #14846)
    if let Some(past) = past_end::past_an_end(ask, None, budget, stop)? {
        return Err(TraceError::RollsPastEnd {
            edge: ask.edge,
            at: past.at,
            fits: past_end::fit(ask, past.radius, margin, budget, stop)?,
        });
    }
    let mut centre = None;
    let mut sampled = None;
    let own;
    let ask = match still {
        Some(Turned {
            centre: c,
            blend,
            lims,
            tm,
            shape: turned,
            sampled: owed,
        }) => {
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
    if !(bound <= SHARE * ask.tol) {
        return Ok(None);
    }

    // each rail's ends: the first crossing of a boundary edge each way, else the limits
    let mut rails = [ask.lims; 2];
    let mut ends = [[TraceEnd::RunsOut { t: ask.tm }; 2]; 2];
    let mut leaves = Vec::new();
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
        let e = ask.body.edge(ask.edge)?;
        let v = if end == 0 { e.start() } else { e.end() };
        Some((end, v.id()))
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
            .ok_or(TraceError::NotTwoFaces { edge: ask.edge })?;
        let rim = ask.rims.rim(face);
        // a NURBS face across: its hit with the rail is not certified to the window's
        // rule here, so the general trace's certified system decides it (row `BL7n`)
        if rim.nurbs(ask.body, ask.edge, face) {
            return Ok(None);
        }
        let own;
        let cands: Vec<&Candidate<'_>> = if rim.cands.is_some() {
            let near = FAR_ZONES * ask.body.resolution().zone().mm();
            rim.near(ask.body, ask.edge, rail_box(rail, &reach).as_ref(), near)
        } else {
            // the face's list failed on the run's own edge only: listed without it
            let Ok(cs) = leave::candidates(ask.body, ask.edge, face) else {
                return Ok(None);
            };
            own = cs;
            own.iter().collect()
        };
        let Some(hits) = crossings(ask, face, rail, &reach, &cands, bound, ridden, budget, stop)?
        else {
            return Ok(None);
        };
        if ask.from.is_some() && hits.iter().any(|h| (h.t - ask.tm).abs() <= 2.0 * h.delta) {
            // the rail crosses an edge where it starts: which way it leaves is not decided
            return Ok(None);
        }
        let edge_ends = ask
            .body
            .edge(ask.edge)
            .map(|x| [x.start().id(), x.end().id()]);
        for end in 0..2 {
            let dir = if end == 0 { -1.0 } else { 1.0 };
            let v = edge_ends.and_then(|e| e.get(end).copied());
            let onto = |h: &Crossing| cands.get(h.k).map(|c| c.onto);
            let first = hits
                .iter()
                .filter(|h| dir * (h.t - ask.tm) > 0.0)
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
                    if !left_past_tolerance(ask, rail, &hits, h, dir, &cands, bound, budget, stop)?
                    {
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
            Rail3::Point => {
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
    let out = Blend::new(pair, spine.clone(), blend.size(), blend.section())
        .map_err(|cause| TraceError::Blend { cause })?;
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
            leaves,
            pole,
            still: centre,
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

/// One rail of a closed-form run: the spine's rigid copy through its foot, or the one point
/// its foot stays at (a pole of the round).
enum Rail3 {
    Curve(Curve),
    Point,
}

/// The rails, the bound and (where a rail is a pole) the round with its pole there.
struct Shape {
    rails: Vec<Rail3>,
    bound: f64,
    round: Option<ExactRound>,
    pole: Option<Pole>,
    /// The closed edge a rail whose foot is not inside its face runs on ([`onto_rim`]).
    rim: Option<EdgeId>,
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
        let Some(c) = centre.at(spine.point(ask.tm)) else {
            return Ok(None);
        };
        let seed = ask.seeds.get(j).copied();
        let Some(foot) = foot_on(s.surface(), c, seed, budget, stop)? else {
            return Ok(None);
        };
        if !(((foot.1 - c).length() - r).abs() <= ON_RADIUS * (1.0 + r)) {
            return Ok(None);
        }
        if side(j, foot.0)? != UvSide::Inside {
            let Some(&face) = ask.faces.get(j) else {
                return Ok(None);
            };
            if !on_join_edge(ask.rims, ask.edge, ask.from, face, foot.1, budget, stop)? {
                return Ok(None);
            }
        }
        let Some(rail) = rigid(spine, foot.1, ask.tm) else {
            return Ok(None);
        };
        for t in [lo, ask.tm, hi] {
            let p = rail.point(t);
            let Some(c) = centre.at(spine.point(t)) else {
                return Ok(None);
            };
            let Some(f) = foot_on(s.surface(), c, None, budget, stop)? else {
                return Ok(None);
            };
            let off = ((f.1 - c).length() - r).abs();
            bound = bound.max((p - f.1).length()).max(off);
            scale = scale.max(p.to_vec().length());
        }
        rails3.push(Rail3::Curve(rail));
    }
    Ok(Some(Shape {
        rails: rails3,
        bound: up(2.0 * bound + ROUNDING * (1.0 + scale)),
        round: None,
        pole: None,
        rim: None,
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
    own: EdgeId,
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
    for c in beside.filter(|c| c.edge != own && c.ends.iter().any(|(x, _)| *x == v)) {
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
    let pk = match feet.map(|f| on_axis(spine, f.1, scale)) {
        [true, false] => 0,
        [false, true] => 1,
        _ => return Ok(None),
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
    let mut bound = 0.0_f64;
    let mut scale = scale;
    let mut rails3 = Vec::with_capacity(2);
    for (j, (s, f)) in supports.iter().zip(&feet).enumerate() {
        if j == pk {
            rails3.push(Rail3::Point);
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
    let mut bound = up(2.0 * bound + ROUNDING * (1.0 + scale));
    let mut ridden = None;
    if let Some(j) = rim {
        let Some((on, edge)) = onto_rim(ask, j, &mut rails3, bound, budget, stop)? else {
            return Ok(None);
        };
        bound = on;
        ridden = Some(edge);
    }
    Ok(Some(Shape {
        rails: rails3,
        bound,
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
    let on = feet.map(|f| on_axis(spine, f.1, scale));
    let k = match on {
        [true, false] => 0,
        [false, true] => 1,
        _ => return Ok(None),
    };
    let Some(ExactRound::Cone(cone)) = blend.exact() else {
        return Ok(None);
    };
    let tip = feet.get(k).copied().unwrap_or(f0);
    if !((cone.pole().point - tip.1).length() <= ON_RADIUS * (1.0 + scale)) {
        return Ok(None);
    }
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
    let mut bound = 0.0_f64;
    let mut scale = scale;
    let mut rails3 = Vec::with_capacity(2);
    for (j, (s, f)) in supports.iter().zip(feet).enumerate() {
        if j == k {
            rails3.push(Rail3::Point);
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
    let mut bound = up(2.0 * bound + ROUNDING * (1.0 + scale));
    let mut ridden = None;
    if let Some(j) = rim {
        let Some((on, edge)) = onto_rim(ask, j, &mut rails3, bound, budget, stop)? else {
            return Ok(None);
        };
        bound = on;
        ridden = Some(edge);
    }
    Ok(Some(Shape {
        rails: rails3,
        bound,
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
/// rail is off its support, off the swept point's inversion there, and off the round, and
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
    let nurbs = |face: FaceId| ask.rims.rim(face).nurbs_of(ask.body, ask.edge, face) == Some(true);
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
            if !sec.rho.iter().all(|r| *r > 0.0) {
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
        if side(j, foot.0)? != UvSide::Inside {
            return Ok(None);
        }
        let Some(rail) = rigid(spine, foot.1, ask.tm) else {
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
            bound = bound.max((p - g.1).length()).max(on_round).max(off);
            scale = scale.max(p.to_vec().length());
        }
        rails3.push(Rail3::Curve(rail));
    }
    Ok(Some(Shape {
        rails: rails3,
        bound: up(2.0 * bound + ROUNDING * (1.0 + scale)),
        round: None,
        pole: None,
        rim: None,
    }))
}

/// Whether `p` is on a circle spine's axis, to the radius rule at `scale`.
fn on_axis(spine: &Curve, p: Point3, scale: f64) -> bool {
    let Curve::Circle(c) = spine else {
        return false;
    };
    let f = c.frame();
    let z = f.z().as_vec();
    let w = p - f.origin();
    (w - z * w.dot(z)).length() <= ON_RADIUS * (1.0 + scale)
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
            (on_axis(spine, c, s.radius().mm().max(r)) && near(r))
                .then_some((Centre::Fixed { c }, r))
        }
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

/// The rail's crossings of its face's boundary edges over `reach` (step 4), passing over
/// `ridden`, the whole closed edge the rail runs on ([`onto_rim`]); `None` where a contact
/// is tangent, another overlap or not decided.
#[allow(clippy::too_many_arguments)]
fn crossings(
    ask: &Ask<'_, '_>,
    face: FaceId,
    rail: &Curve,
    reach: &Extent1d,
    cands: &[&Candidate<'_>],
    bound: f64,
    ridden: Option<EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Crossing>>, TraceError> {
    let res = ask.body.resolution();
    let mut out = Vec::new();
    for (k, c) in cands.iter().enumerate() {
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
            if matches!(h, CurveSurfaceHit::Overlap { .. }) && ridden == Some(c.edge) {
                // the rail runs on a whole closed edge of its face ([`rides_rim`], PF1937): it
                // crosses nothing there, and the face between it and that edge is a ring of
                // no width (row `BL57`)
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
/// past it. A rail with no later hit leaves for good.
#[allow(clippy::too_many_arguments)]
fn left_past_tolerance(
    ask: &Ask<'_, '_>,
    rail: &Curve,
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
    let p = rail.point(0.5 * (h.t + back.t));
    for c in cands {
        budget.charge(1)?;
        let Some(domain) = Extent1d::new(c.interval[0], c.interval[1]) else {
            return Ok(false);
        };
        let inv = crate::foot::on_curve(c.curve.invert_within(p, Some(&domain), budget, stop))?;
        if !(inv.foot().distance > ask.tol + bound + c.accuracy) {
            return Ok(false);
        }
    }
    Ok(true)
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
    let Some(edge) = ask.body.edge(ask.edge) else {
        return false;
    };
    let ends = edge.ends();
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
fn onto_rim(
    ask: &Ask<'_, '_>,
    j: usize,
    rails: &mut [Rail3],
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, EdgeId)>, TraceError> {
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
    for c in cands.iter().filter(|c| c.edge != ask.edge) {
        if on_closed_edge(rail, &reach, c, bound, budget, stop)? {
            on = Some(c);
            break;
        }
    }
    let Some(c) = on else {
        return Ok(None);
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
    Ok(Some((up(bound + 2.0 * (p - q).length()), c.edge)))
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

/// How much of a turn `over` falls short of: a circle over it reaches every point of the
/// whole circle within its radius times this.
fn short_of_turn(over: &Extent1d) -> f64 {
    (core::f64::consts::TAU - over.length()).max(0.0)
}

/// `b` widened by a quarter of each side (and a little where a side has no width).
fn padded(b: &Extent2d) -> Option<Extent2d> {
    let (x, y) = (b.x_interval(), b.y_interval());
    let px = 0.25 * x.length() + 1e-6;
    let py = 0.25 * y.length() + 1e-6;
    Extent2d::from_bounds(x.min() - px, y.min() - py, x.max() + px, y.max() + py)
}

fn up(x: f64) -> f64 {
    scx_num::interval::round_up(x)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_testkit::bodies::made;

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
                own.id(),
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

    /// The distance of `p` from circle `b`, exactly: the hypotenuse of its height over
    /// `b`'s plane and its distance from `b`'s axis less the radius.
    fn off_circle(p: Point3, b: &Circle) -> f64 {
        let n = b.frame().z().as_vec();
        let w = p - b.frame().origin();
        let h = w.dot(n);
        fmath::hypot(h, (w - n * h).length() - b.radius().mm())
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
                .map(|k| off_circle(x.point(f64::from(k) * core::f64::consts::TAU / 720.0), y))
                .fold(0.0_f64, f64::max);
            assert!(worst <= bound, "{worst} past {bound}");
            assert!(bound <= 4.0 * worst, "{bound} far past {worst}");
        }
    }
}
