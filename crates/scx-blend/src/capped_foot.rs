// Written for solidcorex. Apache-2.0.
//! The foot round of a boss on a net, taller than the boss (row `PF6388`): the rails on the
//! boss's walls run past the walls' top edge, and the round is capped by the top.
//!
//! **The pin's method** (`rails_fit::concave_blend_walls_past`, then
//! `FilletSession::trim_at_creases`): the rounds are traced on the walls continued, and their
//! sheet is cut where the walls end and sewn in.
//!
//! **Here** the fill is one solid `W`, given to the Boolean: every chain is traced with its
//! wall continued ([`crate::plan::plan_walls`]), the rounds are mitred at the boss's uprights
//! as the insert mitres them, and `W` is written ([`fronted_region`]) between the rounds, the
//! walls continued and the ball's own surface. `W` is split by the top's own surface continued,
//! the part under it is united with the body. The Boolean makes the top's new faces and the history.
//!
//! The route is read from the body and the plan ([`read`]) before anything is traced. `W` is
//! united only where its box is proved clear of everything else the body holds ([`clear`]).
//! Nothing is tried twice: once `read` has taken the plan, a step that gives nothing is the
//! blend's refusal, [`InsertError::CappedFoot`] with the step's own cause
//! ([`CappedFootError`]).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, Fact, Incidences, Tool, boolean_given, split};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UseGeom, VertexId};
use scx_curve::{Curve, Curve2, Line};
use scx_num::budget::Budget;
use scx_num::cert::Recorded;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::balance::{nested, on_balance};
use crate::crease_trim::Creased;
use crate::region_writer::{RegionEdge, RegionFace, RegionUse, fronted_region};
use crate::unroll::Moves;
use crate::{
    Bend, BlendAsk, BlendFace, BlendOptions, CornerKind, FaceEnd, FaceRail, InsertError, JoinKind,
    MadeFace, Overflow, Plan, Rib,
};

/// The steps a rail's crossing of an upright is bisected in: past the last bit of a double.
const HALVINGS: usize = 80;

/// The pieces a pcurve is enclosed in for its uv box.
const BOX_PIECES: usize = 16;

/// Why the foot of a boss, once [`read`] has taken it, was not filled up to its top.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CappedFootError {
    /// The rounds were not traced on the walls continued.
    Plan(crate::PlanError),
    /// The walls continued give another number of rounds than the boss has walls.
    Rounds,
    /// A round's surface was not made.
    Round(crate::GeomError),
    /// Two rounds were not mitred at an upright.
    Mitre {
        /// The upright's foot.
        vertex: VertexId,
        /// Why.
        cause: crate::CornerError,
    },
    /// Something else of the body stands where the fill goes, or is not proved clear of it.
    Occupied,
    /// The fill's faces were not laid out.
    Shape {
        /// The part of the fill.
        part: FootPart,
    },
    /// The fill was not written as a solid.
    Region(crate::RegionError),
    /// The fill was not split by the top.
    Split(BooleanError),
    /// The top, continued, does not divide the fill in two.
    NotCut,
    /// The part of the fill under the top was not taken ([`Brep::part`]), by the kind of its
    /// failure.
    Under(ErrorKind),
    /// The base's seam was not split where the fill ends on it.
    Seam(scx_local::LocalError),
    /// The fill was not united with the body.
    Union(BooleanError),
    /// The union has no face on a round.
    NoRound,
}

/// The parts of the fill of a capped foot, in the order they are laid out
/// ([`CappedFootError::Shape`]).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum FootPart {
    /// The foot's edges and the ribs the rounds share.
    #[default]
    Ribs,
    /// The boss's uprights and the cuts of the longer rounds beside them.
    Uprights,
    /// The rails.
    Rails,
    /// The rounds.
    Rounds,
    /// The walls, up to their rails.
    Walls,
    /// The base under the fill.
    Base,
    /// The top, continued over the fill.
    Top,
}

impl CappedFootError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Plan(e) => e.kind(),
            Self::Round(e) => e.kind(),
            Self::Mitre { .. }
            | Self::Rounds
            | Self::Occupied
            | Self::Shape { .. }
            | Self::NotCut => ErrorKind::Unsupported,
            Self::Region(e) => e.kind(),
            Self::Split(e) | Self::Union(e) => e.kind(),
            Self::Seam(e) => e.kind(),
            Self::Under(kind) => *kind,
            Self::NoRound => ErrorKind::Defect,
        }
    }
}

impl core::fmt::Display for FootPart {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::Ribs => "the ribs between its rounds",
            Self::Uprights => "its uprights",
            Self::Rails => "its rails",
            Self::Rounds => "its rounds",
            Self::Walls => "its walls",
            Self::Base => "the face under it",
            Self::Top => "the top over it",
        })
    }
}

impl core::fmt::Display for CappedFootError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Plan(e) => write!(f, "the rounds are not traced past the walls' tops: {e}"),
            Self::Rounds => write!(f, "the walls continued do not carry one round each"),
            Self::Round(e) => write!(f, "a round past its wall's top is not made: {e}"),
            Self::Mitre { cause, .. } => {
                write!(f, "two rounds do not meet at the boss's upright: {cause}")
            }
            Self::Occupied => write!(f, "something else of the body stands in the fill"),
            Self::Shape { part } => write!(f, "the fill is not laid out: {part}"),
            Self::Region(e) => write!(f, "the fill is not written: {e}"),
            Self::Split(e) => write!(f, "the fill is not split by the top: {e}"),
            Self::NotCut => write!(f, "the top, continued, does not divide the fill"),
            Self::Under(_) => write!(f, "the fill under the top is not taken"),
            Self::Seam(e) => write!(f, "the seam under the fill is not split: {e}"),
            Self::Union(e) => write!(f, "the fill is not united with the body: {e}"),
            Self::NoRound => write!(f, "the union has no face on a round"),
        }
    }
}

impl scx_brep::Located for CappedFootError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Plan(c0) => c0.loci(),
            Self::Round(c0) => c0.loci(),
            Self::Mitre { vertex, cause } => [vertex.loci(), cause.loci()].concat(),
            Self::Region(c0) => c0.loci(),
            Self::Split(c0) | Self::Union(c0) => c0.loci(),
            Self::Seam(c0) => c0.loci(),
            Self::Rounds
            | Self::Occupied
            | Self::Shape { .. }
            | Self::NotCut
            | Self::Under(_)
            | Self::NoRound => Vec::new(),
        }
    }
}

/// The boss read from the body ([`read`]).
struct Foot {
    /// The face every round's other rail lies on.
    base: FaceId,
    /// Each chain's wall.
    walls: Vec<FaceId>,
    /// The face past every wall's top edge.
    top: FaceId,
    /// Per turn of the foot, the wall's own side edge there.
    uprights: BTreeMap<VertexId, EdgeId>,
}

/// The boss whose foot `plan` rounds, where a round stands past its wall from the start:
/// concave circle rounds on one face `base`, each chain along one wall, the walls (one of them
/// a net; analytic walls are the crease trim's) meeting two and two along one edge each, their
/// uprights, and every wall's other edges bordering one face, the top, a plane or a net. `None`
/// on any other plan. Read from what the body stores: no net or curve is asked for the plane
/// or the line it may be (row `PF6194`).
fn read(body: &Brep, plan: &Plan, asks: &[BlendAsk]) -> Option<Foot> {
    if !plan
        .overflows()
        .iter()
        .any(|o| matches!(o, Overflow::Off { .. }))
    {
        return None;
    }
    let mut foot: BTreeSet<EdgeId> = BTreeSet::new();
    let mut pairs = Vec::new();
    for c in plan.chains() {
        let ask = asks.get(c.ask())?;
        if c.bend() != Bend::Concave
            || c.chain().is_closed()
            || !matches!(ask.size, crate::Size::Radius(_))
            || ask.section != scx_surface::blend::Section::Circle
        {
            return None;
        }
        let mut pair: Option<BTreeSet<FaceId>> = None;
        for l in c.chain().links() {
            let edge = l.pieces().single()?;
            foot.insert(edge);
            let on: BTreeSet<FaceId> = body.edge(edge)?.fins().map(|f| f.face).collect();
            if on.len() != 2 || pair.as_ref().is_some_and(|p| *p != on) {
                return None;
            }
            pair = Some(on);
        }
        pairs.push(pair?);
    }
    let common = pairs
        .iter()
        .skip(1)
        .fold(pairs.first()?.clone(), |a, b| &a & b);
    let mut common = common.into_iter();
    let (Some(base), None) = (common.next(), common.next()) else {
        return None;
    };
    let walls: Vec<FaceId> = pairs
        .iter()
        .filter_map(|p| p.iter().copied().find(|f| *f != base))
        .collect();
    let net = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
    };
    if !net(base) || !walls.iter().any(|w| net(*w)) {
        return None;
    }
    let ring: BTreeSet<FaceId> = walls.iter().copied().collect();
    let mut uprights = BTreeMap::new();
    for c in plan.corners() {
        match c.kind() {
            CornerKind::Join(JoinKind::Plain) => {}
            CornerKind::Turn => {
                let v = c.vertex();
                let mut sides = body.vertex(v)?.edges().filter(|e| {
                    let mut f = e.fins().map(|f| f.face);
                    !foot.contains(&e.id()) && f.all(|f| ring.contains(&f))
                });
                let (Some(e), None) = (sides.next(), sides.next()) else {
                    return None;
                };
                if !matches!(e.shape(), EdgeShape::Curve { .. }) || e.ends()[0] == e.ends()[1] {
                    return None;
                }
                uprights.insert(v, e.id());
            }
            _ => return None,
        }
    }
    let sides: BTreeSet<EdgeId> = uprights.values().copied().collect();
    let mut tops = BTreeSet::new();
    for w in &walls {
        for u in body.face(*w)?.uses() {
            let e = u.record().edge;
            if !foot.contains(&e) && !sides.contains(&e) {
                tops.extend(body.edge(e)?.fins().map(|f| f.face).filter(|f| f != w));
            }
        }
    }
    let mut tops = tops.into_iter();
    let (Some(top), None) = (tops.next(), tops.next()) else {
        return None;
    };
    let kind = matches!(
        body.face(top)?.surface(),
        Surface::Plane(_) | Surface::Nurbs(_)
    );
    (kind && top != base && !ring.contains(&top)).then_some(Foot {
        base,
        walls,
        top,
        uprights,
    })
}

/// Why a step gave nothing: the call must end, or the step has no answer, for a cause or in
/// the part being laid out.
enum Halt {
    End(InsertError),
    No(CappedFootError),
    Not,
}

impl<E: Into<InsertError>> From<E> for Halt {
    fn from(e: E) -> Self {
        Self::End(e.into())
    }
}

impl Halt {
    /// The blend's refusal on the boss standing on `base`.
    fn refusal(self, base: FaceId) -> InsertError {
        let cause = match self {
            Self::End(e) => return e,
            Self::No(cause) => cause,
            Self::Not => CappedFootError::Shape {
                part: FootPart::default(),
            },
        };
        InsertError::CappedFoot {
            face: base,
            cause: Box::new(cause),
        }
    }

    /// A step with no answer while `part` was laid out.
    fn laid(self, part: FootPart) -> Self {
        match self {
            Self::Not => Self::No(CappedFootError::Shape { part }),
            h => h,
        }
    }
}

type Step<T> = Result<T, Halt>;

fn some<T>(x: Option<T>) -> Step<T> {
    x.ok_or(Halt::Not)
}

/// The vertices, edges and faces of `W` as they are written.
#[derive(Default)]
struct Draft {
    vertices: Vec<Point3>,
    edges: Vec<RegionEdge>,
    faces: Vec<RegionFace>,
    fronts: Vec<Sense>,
    /// The blended edge each face that is a round is made along.
    rounds: Vec<Option<EdgeId>>,
    /// The part being laid out.
    part: FootPart,
}

/// An edge of a face's ring, not yet turned: its index, its pcurve and the use's record.
type Side = (usize, Curve2, Option<Arc<Recorded>>);

impl Draft {
    fn vertex(&mut self, p: Point3) -> usize {
        self.vertices.push(p);
        self.vertices.len() - 1
    }

    fn edge(
        &mut self,
        curve: Curve,
        over: Extent1d,
        ends: [usize; 2],
        accuracy: Option<Arc<Recorded>>,
    ) -> usize {
        self.edges.push(RegionEdge {
            curve,
            over,
            ends,
            accuracy,
        });
        self.edges.len() - 1
    }

    /// `sides` put in order round their ring from vertex `from` back to it, each turned to run
    /// along it. `None` where they are not one ring through it.
    fn ring(&self, mut sides: Vec<Side>, from: usize) -> Option<Vec<RegionUse>> {
        let mut out = Vec::with_capacity(sides.len());
        let mut at = from;
        while !sides.is_empty() {
            let k = sides
                .iter()
                .position(|(e, ..)| self.edges.get(*e).is_some_and(|e| e.ends.contains(&at)))?;
            let (edge, pcurve, bound) = sides.remove(k);
            let [a, b] = self.edges.get(edge)?.ends;
            let sense = if a == at {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            at = if a == at { b } else { a };
            out.push(RegionUse {
                edge,
                sense,
                pcurve: Some(pcurve),
                bound,
            });
        }
        (at == from).then_some(out)
    }

    fn face(
        &mut self,
        surface: Surface,
        sides: Vec<Side>,
        front: Sense,
        round: Option<EdgeId>,
    ) -> Option<()> {
        let from = self.edges.get(sides.first()?.0)?.ends[0];
        let uses = self.ring(sides, from)?;
        self.faces.push(RegionFace { surface, uses });
        self.fronts.push(front);
        self.rounds.push(round);
        Some(())
    }
}

/// An end of a round: its vertex, the rib it shares there, and its cut by a wall with that wall.
type Ended<'a> = (VertexId, &'a Rib, Option<(&'a Rib, FaceId)>);

/// The rib a round shares with its neighbour at an end, and its cut by the shorter round's
/// wall there, if any, with that wall.
fn ribs(end: &FaceEnd) -> Option<Ended<'_>> {
    match end {
        FaceEnd::Join { vertex, rib } | FaceEnd::Rounded { vertex, rib, .. } => {
            Some((*vertex, rib, None))
        }
        FaceEnd::SideCut {
            vertex,
            ribs,
            face,
            gap: None,
            ..
        } => {
            let [mitre, cut] = &**ribs;
            Some((*vertex, mitre, Some((cut, *face))))
        }
        _ => None,
    }
}

/// The side of its wall's normal the body lies outside of: the way the face looks out.
fn outward(body: &Brep, f: FaceId) -> Option<Sense> {
    let f = body.face(f)?;
    let [front, back] = f.record().sides;
    let solid = |s| {
        body.shell(s)
            .and_then(|s| body.region(s.record().region))
            .is_some_and(scx_brep::Region::is_solid)
    };
    match (solid(front), solid(back)) {
        (false, true) => Some(Sense::Forward),
        (true, false) => Some(Sense::Reversed),
        _ => None,
    }
}

/// `s` over a domain that holds every pcurve of `on` too, by its own continuation; `None`
/// where that is not proved within `tol`.
fn held(s: &Surface, on: &[(Curve2, Extent1d)], tol: f64) -> Option<Surface> {
    let Surface::Nurbs(n) = s else {
        return Some(s.clone());
    };
    let mut box2 = n.domain();
    for (c, o) in on {
        box2 = box2.union(uv_box(c, *o)?);
    }
    if box2 == n.domain() {
        return Some(s.clone());
    }
    let box2 = box2.expanded(box2.max_dimension())?;
    let (grown, bound) = n.extended_ruled_bounded(box2).ok()?;
    (bound <= tol).then(|| Surface::Nurbs(Arc::new(grown)))
}

/// A box that holds `c` over `o`: the union of its enclosures over [`BOX_PIECES`] pieces.
fn uv_box(c: &Curve2, o: Extent1d) -> Option<Extent2d> {
    let at = |k: usize| {
        if k == BOX_PIECES {
            o.max()
        } else {
            o.min() + o.length() * k as f64 / BOX_PIECES as f64
        }
    };
    let piece = |k: usize| {
        let e = c.enclose_over(at(k), at(k + 1));
        Extent2d::from_bounds(e.x.lo, e.y.lo, e.x.hi, e.y.hi)
    };
    (1..BOX_PIECES).try_fold(piece(0)?, |b, k| Some(b.union(piece(k)?)))
}

/// A rail's record: certified, or what the round's rails owe.
fn record(f: &BlendFace, r: &FaceRail) -> Step<Option<Arc<Recorded>>> {
    let got = match f.sampled() {
        Some(b) => crate::insert::sampled_bound(r.bound, b),
        None => crate::insert::use_bound(r.bound),
    };
    got.map_err(|_| Halt::Not)
}

/// A rail in `W`: its edges, in order, split where it crosses an upright or the base's seam.
struct Railed {
    pieces: Vec<Piece>,
    bound: Option<Arc<Recorded>>,
}

/// An edge of a rail, with its pcurve on the support in the support's own domain.
struct Piece {
    edge: usize,
    over: Extent1d,
    on: Curve2,
    /// The whole periods the pcurve was moved by to lie there, for a support that closes and a
    /// rail that runs on past where it does.
    moved: Option<Moves>,
}

impl Railed {
    fn sides(&self) -> impl Iterator<Item = Side> + '_ {
        self.pieces
            .iter()
            .map(|p| (p.edge, p.on.clone(), self.bound.clone()))
    }
}

/// The base's own seam, where it ends on the foot.
struct Seam {
    edge: EdgeId,
    at: VertexId,
    curve: Curve,
    over: Extent1d,
    /// The curve's parameter at the foot.
    from: f64,
    bound: Option<Arc<Recorded>>,
    /// Its two pcurves on the base.
    uses: [Curve2; 2],
}

/// The one seam of the base that ends on the foot, at one of `ends`: the base closes round the
/// boss, so its loops meet across it. `None` where there is not one.
fn base_seam(body: &Brep, base: FaceId, ends: &BTreeMap<VertexId, usize>) -> Option<Seam> {
    let mut found: Option<Seam> = None;
    let mut uses: BTreeMap<EdgeId, Vec<Curve2>> = BTreeMap::new();
    for u in body.face(base)?.uses() {
        if let UseGeom::Pcurve { curve, .. } = u.geom() {
            uses.entry(u.record().edge).or_default().push(curve.clone());
        }
    }
    for (edge, uses) in uses {
        let (Ok(uses), Some(e)) = (<[Curve2; 2]>::try_from(uses), body.edge(edge)) else {
            continue;
        };
        let [a, b] = e.ends();
        let (at, start) = match (ends.contains_key(&a), ends.contains_key(&b)) {
            (true, false) => (a, true),
            (false, true) => (b, false),
            _ => continue,
        };
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let seam = Seam {
            edge,
            at,
            curve: curve.clone(),
            over: *interval,
            from: if start {
                interval.min()
            } else {
                interval.max()
            },
            bound: e.accuracy().map(|r| Arc::new(*r)),
            uses,
        };
        if found.replace(seam).is_some() {
            return None;
        }
    }
    found
}

/// The filled foot of the boss `plan` rounds (the module docs); `None` where the plan is no
/// such foot.
///
/// # Errors
///
/// Once [`read`] has taken the plan, [`InsertError::CappedFoot`] with the cause of the step
/// that has no answer; a spent budget or a stop.
pub(crate) fn capped_foot(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let Some(foot) = read(body, plan, asks) else {
        return Ok(None);
    };
    match fill(body, asks, &foot, opts, budget, cx) {
        Ok(made) => Ok(Some(made)),
        Err(h) => {
            cx.stop.check()?;
            Err(h.refusal(foot.base))
        }
    }
}

#[allow(clippy::too_many_lines)]
fn fill(
    body: &Brep,
    asks: &[BlendAsk],
    foot: &Foot,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Step<Creased> {
    let tolerance = cx.doc.resolution().approx();
    let tol = tolerance.mm();
    let res = Resolution::new(tolerance * 2.0).ok_or(InsertError::Full)?;
    let proofs = cx.settings.proofs;
    // perf: the foot is traced a second time, every wall continued, once `read` has taken it: a foot
    // refused past here (a hole in the fill) costs 6.4 G instructions in Sample and 23.7 G in
    // Prove, where it was refused at 1.1 G and 1.6 G before
    let past = crate::plan::plan_walls(
        body,
        asks,
        foot.base,
        tolerance,
        budget,
        cx.stop,
        opts.reads(proofs),
        cx.promotes(),
    )
    .map_err(|e| match e {
        crate::PlanError::Exhausted(_) | crate::PlanError::Stopped => {
            Halt::End(InsertError::Plan(e))
        }
        e => Halt::No(CappedFootError::Plan(e)),
    })?;
    if past.chains().len() != foot.walls.len() {
        return Err(Halt::No(CappedFootError::Rounds));
    }
    let turns: Vec<_> = past
        .corners()
        .iter()
        .filter(|c| c.kind() == CornerKind::Turn)
        .collect();
    let turned: Vec<EdgeId> = turns
        .iter()
        .flat_map(|c| c.blended().iter().copied())
        .collect();
    let nets = crate::geom::NetPlan {
        stations: &[],
        turned: &turned,
        proofs,
        balls: &[],
        small_turns: opts.small_turns,
    };
    let (mut all, mut blends) = (Vec::new(), Vec::new());
    for k in 0..past.chains().len() {
        let (f, b) =
            crate::geom::chain_faces(body, &past, k, tolerance, opts.fit, nets, budget, cx.stop)
                .map_err(|e| match e {
                    crate::GeomError::Exhausted(x) => Halt::End(InsertError::Exhausted(x)),
                    crate::GeomError::Stopped => Halt::End(InsertError::Stopped),
                    e => Halt::No(CappedFootError::Round(e)),
                })?;
        all.push(f);
        blends.push(b);
    }
    let bound = past
        .chains()
        .iter()
        .filter_map(|c| c.trace())
        .flat_map(crate::Trace::runs)
        .map(|run| run.reaching(tol, run.bound()))
        .fold(0.0, f64::max);
    let reach = crate::insert::vertex_reach(tol, bound);
    to_uprights(body, foot, &mut all, reach, res)?;
    for c in &turns {
        budget.charge(1)?;
        let owed = crate::corner::mitre(
            body,
            &past,
            &mut all,
            c.vertex(),
            reach,
            res,
            budget,
            cx.stop,
            proofs,
        )
        .map_err(|e| match e {
            crate::CornerError::Exhausted(x) => Halt::End(InsertError::Exhausted(x)),
            crate::CornerError::Stopped => Halt::End(InsertError::Stopped),
            cause => Halt::No(CappedFootError::Mitre {
                vertex: c.vertex(),
                cause,
            }),
        })?;
        for owed in owed {
            cx.scratch.owe(owed, None);
        }
    }
    let mut draft = Draft::default();
    let (reaches, Under { seam, at, middle }) =
        write(&mut draft, body, foot, &all, reach, budget, cx).map_err(|h| h.laid(draft.part))?;
    if !clear(body, foot, &reaches, tol) {
        return Err(Halt::No(CappedFootError::Occupied));
    }
    let rounds = draft.rounds;
    let (w, ids) = fronted_region(
        &draft.vertices,
        draft.edges,
        draft.faces,
        &draft.fronts,
        *cx.doc,
    )
    .map_err(|e| Halt::No(CappedFootError::Region(e)))?;
    // the part of `W` under the top: behind its surface, continued over all of `W`, where the
    // face looks out of the body along its normal. A surface that ends inside `W` divides
    // nothing, and leaves one side empty
    let by = some(cap(body, foot, &reaches)).map_err(|h| h.laid(FootPart::Top))?;
    let up = some(outward(body, foot.top)).map_err(|h| h.laid(FootPart::Top))? == Sense::Forward;
    let halves = on_balance(
        budget,
        cx,
        |cx| split(&w, &Tool::Surface(&by), cx),
        |r| r.as_ref().map_or(0, |h| h.done.report.work),
    )?
    .map_err(|e| Halt::No(CappedFootError::Split(e)))?;
    halves
        .all_on_a_side()
        .map_err(|e| Halt::No(CappedFootError::Split(e)))?;
    if halves.front.is_empty() || halves.back.is_empty() {
        return Err(Halt::No(CappedFootError::NotCut));
    }
    let under = if up { &halves.back } else { &halves.front };
    let kept = |f: FaceId| halves.done.changes.faces.kept(f);
    let mut owner: BTreeMap<FaceId, EdgeId> = BTreeMap::new();
    for (f, e) in ids.iter().zip(&rounds) {
        if let Some(e) = e {
            owner.extend(kept(*f).into_iter().map(|g| (g, *e)));
        }
    }
    let (part, _) = halves
        .done
        .body
        .part(under, cx.doc)
        .map_err(|e| Halt::No(CappedFootError::Under(e.kind())))?;
    owner.retain(|f, _| part.face(*f).is_some());
    // every other face of the part goes to the round beside it
    let mut others = BTreeMap::new();
    for e in part.edges() {
        let on: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        for f in &on {
            if let Some(o) = on.iter().filter_map(|g| owner.get(g)).min()
                && !owner.contains_key(f)
            {
                let slot = others.entry(*f).or_insert(*o);
                *slot = (*slot).min(*o);
            }
        }
    }
    budget.charge(1)?;
    cx.stop.check()?;
    // the base's seam is split where the fill's part of it ends, on the rail, so that the
    // body's piece and the fill's own seam are one edge: one curve over one interval. A sampled
    // round stands off the base by its bound at the rail, so its surface touches the seam again
    // beside it (5e-4 mm in for 1.5e-7 on the 2 by 8 box); stated one, the Boolean reads that
    // touch as the rail's end, where the fill's seam meets the round
    let Some(EdgeShape::Curve { curve: over, .. }) = body.edge(seam).map(scx_brep::Edge::shape)
    else {
        return Err(Halt::Not.laid(FootPart::Base));
    };
    let cut = on_balance(
        budget,
        cx,
        |cx| scx_local::split_edge(body, seam, at, cx),
        |r| r.as_ref().map_or(0, |c| c.done.report.work),
    )?
    .map_err(|e| Halt::No(CappedFootError::Seam(e)))?;
    // a fill that ends within the vertex at the seam's end cuts nothing: the two are near, not
    // one, and are not stated so
    let made = matches!(cut.at, scx_local::SplitAt::Made { .. });
    let cut = cut.done;
    let facts: Incidences = match (along(&cut.body, over, middle), along(&part, over, middle)) {
        (Some(a), Some(b)) if made => [Fact::SameEdge { a, b }].into_iter().collect(),
        _ => Incidences::NONE,
    };
    let done = nested(budget, cx, |cx| {
        boolean_given(&cut.body, &part, BooleanOp::Union, &facts, cx)
    })
    .map_err(|e| Halt::No(CappedFootError::Union(e)))?;
    let (changes, rounds) = crate::crease::own_region(
        done.changes,
        owner.iter().map(|(f, e)| (*f, *e)).collect(),
        others,
    );
    let mut made = Vec::new();
    for (f, origins) in &changes.faces.created {
        if !rounds.contains(f) {
            continue;
        }
        let edge = origins.iter().find_map(|o| match o {
            scx_brep::Origin::Edge(e) => Some(*e),
            _ => None,
        });
        let edge = edge.ok_or(Halt::No(CappedFootError::NoRound))?;
        let at = all.iter().enumerate().find_map(|(k, c)| {
            c.iter()
                .position(|b| b.covers(edge))
                .and_then(|j| Some((k, blends.get(k)?.get(j)?)))
        });
        let (chain, blend) = at.ok_or(Halt::No(CappedFootError::NoRound))?;
        made.push(MadeFace {
            wedge: None,
            face: *f,
            edge,
            chain,
            ask: past
                .chains()
                .get(chain)
                .ok_or(Halt::No(CappedFootError::NoRound))?
                .ask(),
            blend: crate::MadeBlend::Rolled(blend.clone()),
        });
    }
    if made.is_empty() {
        return Err(Halt::No(CappedFootError::NoRound));
    }
    let changes = cut.changes.then(changes, &done.body, |o| o);
    Ok((done.body, changes, made, Vec::new()))
}

/// The edge of `body` on the curve `on` over an interval that holds `at`; `None` where there is
/// not one.
fn along(body: &Brep, on: &Curve, at: f64) -> Option<EdgeId> {
    let mut held = body.edges().filter(|e| {
        matches!(e.shape(), EdgeShape::Curve { curve, interval }
            if interval.min() < at && at < interval.max() && curve == on)
    });
    match (held.next(), held.next()) {
        (Some(e), None) => Some(e.id()),
        _ => None,
    }
}

/// The surface of the boss's top over all of the fill, which `boxes` hold: a plane as it is, a
/// net continued past its face by the fill's own size. The cap follows the top's surface past
/// the top's rim, as the walls' continuations do theirs, flat or not.
fn cap(body: &Brep, foot: &Foot, boxes: &[Extent3d]) -> Option<Surface> {
    let top = body.face(foot.top)?;
    let s = top.surface();
    if matches!(s, Surface::Plane(_)) {
        return Some(s.clone());
    }
    let held = boxes.iter().copied().reduce(Extent3d::union)?;
    let to = scx_surface::grown_by(s, top.uv_box()?, held.max_dimension());
    Some(scx_surface::extend(s, to).ok()?.surface)
}

/// The direction of the upright at `v`, up from the foot: from its foot to its top. The fill's
/// edges beside it run along this line, and each is laid on the wall continued within the
/// resolution or the fill is refused, so an upright that is not straight is never taken for
/// one.
fn rise(body: &Brep, foot: &Foot, v: VertexId) -> Option<Vec3> {
    let e = body.edge(*foot.uprights.get(&v)?)?;
    let [a, b] = e.ends();
    let far = if a == v { b } else { a };
    Some(body.vertex(far)?.point() - body.vertex(v)?.point())
}

/// Where wall rail `r`, run on past an upright through `p` along `up` to its end `end`, crosses
/// the upright's line, whatever its height on it: the parameter, on the wall's side. `None`
/// where it does not cross it, or passes farther than `reach` from it.
fn crossing(p: Point3, up: Vec3, r: &FaceRail, end: usize, reach: f64) -> Option<f64> {
    let across = |x: Point3| (x - p) - up * ((x - p).dot(up) / up.dot(up));
    let o = r.over();
    // from the rail's other end, which stands on the wall's side of the upright: the middle of
    // a round split by the base's seam can lie past it
    let (mut out, mut inn) = if end == 0 {
        (o.min(), o.max())
    } else {
        (o.max(), o.min())
    };
    let n = across(r.curve().point(inn));
    let g = |t: f64| (r.curve().point(t) - p).dot(n);
    if !(g(out) < 0.0 && g(inn) > 0.0) {
        return None;
    }
    for _ in 0..HALVINGS {
        let m = 0.5 * (out + inn);
        if g(m) < 0.0 { out = m } else { inn = m }
    }
    (across(r.curve().point(inn)).length() <= reach).then_some(inn)
}

/// The two wall rails of each upright that cross its line at one point, both run on past it,
/// ended there: rails that pass over the upright's top (the rounds wholly past the walls) have
/// no edge there to end on, and meet on its line continued. Rails that cross the line apart are
/// a stepped turn, whose mitre reads the crossings itself and needs the shorter round's rail
/// past the upright.
fn to_uprights(
    body: &Brep,
    foot: &Foot,
    all: &mut [Vec<BlendFace>],
    reach: f64,
    res: Resolution,
) -> Step<()> {
    let laid = || Halt::Not.laid(FootPart::Uprights);
    for v in foot.uprights.keys() {
        let up = rise(body, foot, *v).ok_or_else(laid)?;
        let p = body.vertex(*v).ok_or_else(laid)?.point();
        let mut met = Vec::new();
        for at in crate::corner::ends_at(all, *v) {
            let f = all.get(at.0).and_then(|c| c.get(at.1)).ok_or_else(laid)?;
            for (i, r) in f.rails().iter().enumerate() {
                if r.face() == foot.base {
                    continue;
                }
                let near = reach + r.bound.filter(|b| b.is_finite()).unwrap_or(0.0);
                if let Some(t) = crossing(p, up, r, at.2, near) {
                    met.push((at, i, t, r.curve().point(t), near));
                }
            }
        }
        let [a, b] = met.as_slice() else {
            continue;
        };
        // not a number is apart
        if (a.3 - b.3).length().total_cmp(&(a.4 + b.4)).is_gt() {
            continue;
        }
        for (at, i, t, ..) in met {
            let f = all
                .get_mut(at.0)
                .and_then(|c| c.get_mut(at.1))
                .ok_or_else(laid)?;
            let edge = f.lead();
            let r = f.rails.get_mut(i).ok_or_else(laid)?;
            crate::turn::trim(body, r, at.2, t, res, edge)
                .map_err(|cause| Halt::No(CappedFootError::Mitre { vertex: *v, cause }))?;
        }
    }
    Ok(())
}

/// The base's seam under the fill.
struct Under {
    /// The seam.
    seam: EdgeId,
    /// Its parameter where `W`'s part of it ends, and one inside that part.
    at: f64,
    middle: f64,
}

/// `W` drafted from the mitred rounds `all`: per round a box that holds its part of `W`, and
/// the base's seam under it.
#[allow(clippy::too_many_lines)]
fn write(
    d: &mut Draft,
    body: &Brep,
    foot: &Foot,
    all: &[Vec<BlendFace>],
    reach: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Step<(Vec<Extent3d>, Under)> {
    let tol = cx.doc.resolution().approx().mm();
    let base = some(body.face(foot.base))?;
    let mut at_foot: BTreeMap<VertexId, usize> = BTreeMap::new();
    let mut on_base: BTreeMap<VertexId, usize> = BTreeMap::new();
    let mut on_wall: BTreeMap<VertexId, usize> = BTreeMap::new();
    let mut rib_edges: BTreeMap<VertexId, usize> = BTreeMap::new();
    let mut feet: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for f in all.iter().flatten() {
        for (end, high) in f.ends().iter().zip([false, true]) {
            let (v, rib, _) = some(ribs(end))?;
            let p = some(body.vertex(v))?.point();
            at_foot.entry(v).or_insert_with(|| d.vertex(p));
            if rib_edges.contains_key(&v) {
                continue;
            }
            let r = some(f.rails().iter().find(|r| r.face() == foot.base))?;
            let o = r.over();
            let q = r.curve().point(if high { o.max() } else { o.min() });
            let [a, b] = [rib.over().min(), rib.over().max()].map(|t| rib.curve().point(t));
            let from_base = (a - q).length() <= (b - q).length();
            let (qb, qw) = if from_base { (a, b) } else { (b, a) };
            let (nb, nw) = (d.vertex(qb), d.vertex(qw));
            on_base.insert(v, nb);
            on_wall.insert(v, nw);
            let ends = if from_base { [nb, nw] } else { [nw, nb] };
            let e = d.edge(rib.curve().clone(), rib.over(), ends, rib.sampled.clone());
            rib_edges.insert(v, e);
        }
        let e = some(body.edge(f.lead()))?;
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Err(Halt::Not);
        };
        let [a, b] = e.ends();
        let ends = [*some(at_foot.get(&a))?, *some(at_foot.get(&b))?];
        let acc = e.accuracy().map(|r| Arc::new(*r));
        feet.insert(f.lead(), d.edge(curve.clone(), *interval, ends, acc));
    }
    // the body's own pcurve of a foot edge
    let own = |edge: EdgeId, face: FaceId| -> Step<Side> {
        let f = some(body.face(face))?;
        let u = some(f.uses().find(|u| u.record().edge == edge))?;
        let UseGeom::Pcurve { curve, .. } = u.geom() else {
            return Err(Halt::Not);
        };
        Ok((
            *some(feet.get(&edge))?,
            curve.clone(),
            u.bound().map(|r| Arc::new(*r)),
        ))
    };
    d.part = FootPart::Uprights;
    // the uprights' direction, up from the foot
    let mut rises: BTreeMap<VertexId, Vec3> = BTreeMap::new();
    for v in foot.uprights.keys() {
        rises.insert(*v, some(rise(body, foot, *v))?);
    }
    // per turn, the vertices its upright runs through, up from the foot: each wall's side of
    // it up to its own rail, and the piece between the two rails
    let mut lower: BTreeMap<VertexId, usize> = BTreeMap::new();
    let mut gaps: BTreeMap<VertexId, usize> = BTreeMap::new();
    let mut side_cuts: BTreeMap<VertexId, usize> = BTreeMap::new();
    let mut crossings: BTreeMap<VertexId, usize> = BTreeMap::new();
    let mut tips: BTreeMap<VertexId, usize> = BTreeMap::new();
    for f in all.iter().flatten() {
        for end in f.ends() {
            let (v, _, Some((cut, _))) = some(ribs(end))? else {
                continue;
            };
            // the longer round's rail ends on the upright, at the cut's far end
            let m = *some(d.vertices.get(*some(on_wall.get(&v))?))?;
            let [a, b] = [cut.over().min(), cut.over().max()].map(|t| cut.curve().point(t));
            let from_m = (a - m).length() <= (b - m).length();
            let tip = d.vertex(if from_m { b } else { a });
            let w = *some(on_wall.get(&v))?;
            let ends = if from_m { [w, tip] } else { [tip, w] };
            let e = d.edge(cut.curve().clone(), cut.over(), ends, cut.sampled.clone());
            side_cuts.insert(v, e);
            tips.insert(v, tip);
        }
    }
    d.part = FootPart::Rails;
    let seam = some(base_seam(body, foot.base, &at_foot))?;
    // where the seam meets the rails: at their crossing over the foot's vertex it ends at, or
    // short of it on one of them (a stepped or oblong corner), which is split there
    let mut seam_to: Option<usize> = None;
    // the shorter rounds' rails split at the uprights
    let mut railed: BTreeMap<(EdgeId, FaceId), Railed> = BTreeMap::new();
    let mut slivers: BTreeMap<VertexId, (EdgeId, FaceId, usize)> = BTreeMap::new();
    for f in all.iter().flatten() {
        for r in f.rails() {
            let o = r.over();
            let mut stops: Vec<(f64, usize)> = Vec::new();
            let mut cut_at: Vec<(VertexId, bool)> = Vec::new();
            for (end, high) in f.ends().iter().zip([false, true]) {
                let (v, _, cut) = some(ribs(end))?;
                let t = if high { o.max() } else { o.min() };
                if r.face() == foot.base {
                    stops.push((t, *some(on_base.get(&v))?));
                } else if cut.is_some() {
                    stops.push((t, *some(tips.get(&v))?));
                } else {
                    stops.push((t, *some(on_wall.get(&v))?));
                    // the shorter round of a stepped turn runs past the upright to the mitre
                    if tips.contains_key(&v) {
                        let p = some(body.vertex(v))?.point();
                        let up = *some(rises.get(&v))?;
                        let inn = some(crossing(p, up, r, usize::from(high), reach))?;
                        let x = r.curve().point(inn);
                        let x = d.vertex(x);
                        crossings.insert(v, x);
                        stops.push((inn, x));
                        cut_at.push((v, high));
                    }
                }
            }
            let support = some(body.face(r.face()))?.surface();
            let homing = crate::unroll::Homing::of(support, budget, cx.stop)?;
            if r.face() == foot.base
                && let Some((t, _)) = crate::insert::crossing(
                    &seam.curve,
                    &seam.over,
                    r,
                    support,
                    reach,
                    Some(seam.from),
                    budget,
                    cx.stop,
                )?
                && stops
                    .iter()
                    .all(|(e, _)| (r.curve().point(*e) - r.curve().point(t)).length() > reach)
            {
                // on the line the base is cut along, so that neither piece runs past its domain
                let t = some(crate::unroll::at_cut(&homing, r.on_support(), o, t))?;
                let x = d.vertex(r.curve().point(t));
                if seam_to.replace(x).is_some() {
                    return Err(Halt::Not);
                }
                stops.push((t, x));
            }
            stops.sort_by(|a, b| a.0.total_cmp(&b.0));
            let acc = record(f, r)?;
            let mut pieces = Vec::new();
            for (a, b) in stops.iter().zip(stops.iter().skip(1)) {
                let over = some(Extent1d::new(a.0, b.0))?;
                let on = r.on_support();
                let (_, moved) = some(homing.home(on.point(over.mid())))?;
                let on = match moved {
                    Some((m, periods)) => some(scx_brep::pcurve::shifted(on, m, periods))?,
                    None => on.clone(),
                };
                pieces.push(Piece {
                    edge: d.edge(r.curve().clone(), over, [a.1, b.1], acc.clone()),
                    over,
                    on,
                    moved,
                });
            }
            for (v, high) in cut_at {
                let e = if high { pieces.last() } else { pieces.first() };
                slivers.insert(v, (f.lead(), r.face(), some(e)?.edge));
            }
            railed.insert((f.lead(), r.face()), Railed { pieces, bound: acc });
        }
    }
    for v in foot.uprights.keys() {
        let line = |d: &mut Draft, a: usize, b: usize| -> Step<usize> {
            let (p, q) = (*some(d.vertices.get(a))?, *some(d.vertices.get(b))?);
            let l = Line::through(p, q).map_err(|_| Halt::Not)?;
            Ok(d.edge(Curve::Line(l), some(Extent1d::new(0.0, 1.0))?, [a, b], None))
        };
        let from = *some(at_foot.get(v))?;
        if let (Some(x), Some(tip)) = (crossings.get(v), tips.get(v)) {
            let e = line(d, from, *x)?;
            lower.insert(*v, e);
            let e = line(d, *x, *tip)?;
            gaps.insert(*v, e);
        } else {
            let e = line(d, from, *some(on_wall.get(v))?)?;
            lower.insert(*v, e);
        }
    }
    d.part = FootPart::Rounds;
    // the rounds
    let mut boxes = Vec::new();
    for f in all.iter().flatten() {
        let mut sides: Vec<Side> = Vec::new();
        for r in f.rails() {
            let bound = record(f, r)?;
            for p in &some(railed.get(&(f.lead(), r.face())))?.pieces {
                sides.push((p.edge, r.on_blend().clone(), bound.clone()));
            }
        }
        for end in f.ends() {
            let (v, rib, cut) = some(ribs(end))?;
            sides.push((
                *some(rib_edges.get(&v))?,
                rib.on_blend.clone(),
                rib.sampled.clone(),
            ));
            if let Some((cut, _)) = cut {
                let e = *some(side_cuts.get(&v))?;
                sides.push((e, cut.on_blend.clone(), cut.sampled.clone()));
            }
        }
        // the round's front looks away from the fill: from its middle, away from the edge
        let mid = f.rails()[0].over().mid();
        let across = f.rails().each_ref().map(|r| r.on_blend().point(mid));
        let uv = across[0] + (across[1] - across[0]) * 0.5;
        let above = [scx_nurbs::Approach::Above; 2];
        let n = Vec3::from(some(f.surface().normal(uv, above))?);
        let e = some(body.edge(f.lead()))?;
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Err(Halt::Not);
        };
        let into = curve.point(interval.mid()) - f.surface().point(uv);
        let front = if n.dot(into) < 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        some(d.face(f.surface().clone(), sides, front, Some(f.lead())))?;
        // the box of this round's part of the fill
        let rail = some(railed.get(&(f.lead(), foot.base)))?;
        let own_foot = own(f.lead(), foot.base)?.1;
        let mut held = some(f.surface().box_over(some(round_box(f))?))?;
        for p in &rail.pieces {
            let uv = some(uv_box(&p.on, p.over))?;
            // a piece past the seam lies between its rail and the seam from the foot's vertex
            // there; every other one between its rail and the foot's edge
            let uv = if let Some((m, [pu, pv])) = p.moved {
                let k = some(e.ends().iter().position(|v| *v == seam.at))?;
                let t = if k == 0 {
                    interval.min()
                } else {
                    interval.max()
                };
                let q = own_foot.point(t);
                let (x, y) = (
                    q.x + m[0] * pu.unwrap_or(0.0),
                    q.y + m[1] * pv.unwrap_or(0.0),
                );
                uv.union(some(Extent2d::from_bounds(x, y, x, y))?)
            } else {
                uv.union(some(uv_box(&own_foot, *interval))?)
            };
            let uv = match base.surface() {
                Surface::Nurbs(n) => some(uv.intersect(n.domain()))?,
                _ => uv,
            };
            held = held.union(some(base.surface().box_over(uv))?);
        }
        boxes.push(held);
    }
    let aim = scx_surface::PcurveAim::within(tol);
    let mut fitted = |d: &Draft, e: usize, s: &Surface| -> Step<Side> {
        let g = some(d.edges.get(e))?;
        match scx_surface::fit_pcurve(
            &g.curve,
            s,
            g.over,
            aim,
            cx.doc.resolution(),
            budget,
            cx.stop,
        ) {
            Ok(f) => Ok((e, f.curve(), None)),
            Err(scx_surface::PcurveFitError::Exhausted(x)) => Err(x.into()),
            Err(scx_surface::PcurveFitError::Stopped) => Err(Halt::End(InsertError::Stopped)),
            Err(_) => Err(Halt::Not),
        }
    };
    d.part = FootPart::Walls;
    // the walls, up to their rails, and the slivers beside them
    for (chain, wall) in all.iter().zip(&foot.walls) {
        let w = some(body.face(*wall))?;
        let mut on = Vec::new();
        for f in chain {
            let r = some(f.rails().iter().find(|r| r.face() == *wall))?;
            on.push((r.on_support().clone(), r.over()));
        }
        let surface = some(held(w.surface(), &on, tol))?;
        let out = some(outward(body, *wall))?;
        let mut sides = Vec::new();
        for f in chain {
            sides.push(own(f.lead(), *wall)?);
            let rail = some(railed.get(&(f.lead(), *wall)))?;
            let sliver = |e: usize| slivers.values().any(|(.., s)| *s == e);
            sides.extend(rail.sides().filter(|(e, ..)| !sliver(*e)));
        }
        let (first, last) = (some(chain.first())?, some(chain.last())?);
        for (f, end) in chain
            .iter()
            .flat_map(|f| f.ends().iter().map(move |e| (f, e)))
        {
            let (v, ..) = some(ribs(end))?;
            if foot.uprights.contains_key(&v)
                && (first.edges().same(f.edges()) || last.edges().same(f.edges()))
            {
                sides.push(fitted(d, *some(lower.get(&v))?, &surface)?);
                // the longer round's wall runs on up to its own rail
                if ribs(end).is_some_and(|(.., cut)| cut.is_some()) {
                    sides.push(fitted(d, *some(gaps.get(&v))?, &surface)?);
                }
            }
        }
        some(d.face(surface.clone(), sides, out.reversed(), None))?;
        for (v, (edge, face, piece)) in &slivers {
            if face != wall {
                continue;
            }
            let rail = some(railed.get(&(*edge, *face)))?;
            let cut = all
                .iter()
                .flatten()
                .flat_map(BlendFace::ends)
                .find_map(|e| {
                    let (u, _, cut) = ribs(e)?;
                    let (cut, on) = cut?;
                    (u == *v && on == *wall).then_some(cut)
                });
            let cut = some(cut)?;
            let sides = vec![
                some(rail.sides().find(|(e, ..)| e == piece))?,
                (
                    *some(side_cuts.get(v))?,
                    some(cut.on_face.clone())?,
                    cut.sampled.clone(),
                ),
                fitted(d, *some(gaps.get(v))?, &surface)?,
            ];
            some(d.face(surface.clone(), sides, out, None))?;
        }
    }
    d.part = FootPart::Base;
    // the ball under the fill: the foot, the rails, and the base's own seam where the foot
    // crosses it
    let mut sides: Vec<RegionUse> = Vec::new();
    let seam_to = match seam_to {
        Some(x) => x,
        None => *some(on_base.get(&seam.at))?,
    };
    let (seam_edge, seam_ends) = {
        let q = *some(d.vertices.get(seam_to))?;
        let t = match seam
            .curve
            .invert_within(q, Some(&seam.over), budget, cx.stop)
        {
            Ok(f) if f.foot().distance <= reach => f.foot().at,
            Err(scx_curve::CurveError::Exhausted(x)) => return Err(x.into()),
            Err(scx_curve::CurveError::Stopped) => return Err(Halt::End(InsertError::Stopped)),
            _ => return Err(Halt::Not),
        };
        let from = *some(at_foot.get(&seam.at))?;
        let over = some(Extent1d::new(seam.from.min(t), seam.from.max(t)))?;
        let ends = if seam.from < t {
            [from, seam_to]
        } else {
            [seam_to, from]
        };
        (
            d.edge(seam.curve.clone(), over, ends, seam.bound.clone()),
            t,
        )
    };
    let mut turn: Vec<Side> = Vec::new();
    for f in all.iter().flatten() {
        turn.push(own(f.lead(), foot.base)?);
    }
    let inner = some(d.ring(turn, *some(at_foot.get(&seam.at))?))?;
    let mut turn: Vec<Side> = Vec::new();
    for f in all.iter().flatten() {
        turn.extend(some(railed.get(&(f.lead(), foot.base)))?.sides());
    }
    let outer = some(d.ring(turn, seam_to))?;
    // the seam's two uses, each where its pcurve goes on from the foot's end
    let tip = |u: &RegionUse, end: bool| -> Option<Point2> {
        let o = d.edges.get(u.edge)?.over;
        let forward = (u.sense == Sense::Forward) == end;
        Some(
            u.pcurve
                .as_ref()?
                .point(if forward { o.max() } else { o.min() }),
        )
    };
    let leaves = some(inner.last().and_then(|u| tip(u, true)))?;
    let up = if some(d.edges.get(seam_edge))?.ends[0] == *some(at_foot.get(&seam.at))? {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let used = |sense: Sense, c: &Curve2| RegionUse {
        edge: seam_edge,
        sense,
        pcurve: Some(c.clone()),
        bound: None,
    };
    let [a, b] = &seam.uses;
    let gap = |c: &Curve2| tip(&used(up, c), false).map(|q| (q - leaves).length());
    let (out_by, back_by) = if some(gap(a))? <= some(gap(b))? {
        (a, b)
    } else {
        (b, a)
    };
    let gone = some(tip(&used(up, out_by), true))?;
    sides.extend(inner);
    sides.push(used(up, out_by));
    // the rails run back the other way round
    let starts = some(outer.first().and_then(|u| tip(u, false)))?;
    let ends = some(outer.last().and_then(|u| tip(u, true)))?;
    if (starts - gone).length() <= (ends - gone).length() {
        sides.extend(outer);
    } else {
        sides.extend(outer.into_iter().rev().map(|mut u| {
            u.sense = u.sense.reversed();
            u
        }));
    }
    sides.push(used(up.reversed(), back_by));
    d.faces.push(RegionFace {
        surface: base.surface().clone(),
        uses: sides,
    });
    d.fronts.push(some(outward(body, foot.base))?.reversed());
    d.rounds.push(None);
    let under = Under {
        seam: seam.edge,
        at: seam_ends,
        middle: 0.5 * (seam.from + seam_ends),
    };
    Ok((boxes, under))
}

/// The uv box of a round: its rails' and its ends' pcurves.
fn round_box(f: &BlendFace) -> Option<Extent2d> {
    let [a, b] = f.rails();
    let mut held = uv_box(a.on_blend(), a.over())?.union(uv_box(b.on_blend(), b.over())?);
    for end in f.ends() {
        let (_, rib, cut) = ribs(end)?;
        held = held.union(uv_box(&rib.on_blend, rib.over())?);
        if let Some((cut, _)) = cut {
            held = held.union(uv_box(&cut.on_blend, cut.over())?);
        }
    }
    // the enclosures stand off the net's own ends by their rounding: the face does not
    let net = match f.surface() {
        Surface::Nurbs(n) => Some(&**n),
        Surface::Procedural(p) => p.exact_net(),
        _ => None,
    };
    net.map_or(Some(held), |n| held.intersect(n.domain()))
}

/// Whether everything the body holds but the boss's own foot, uprights and top edges, and the
/// faces they bound, is clear of `boxes`, which hold the fill: every other edge, and every
/// other face, by its box.
fn clear(body: &Brep, foot: &Foot, boxes: &[Extent3d], tol: f64) -> bool {
    let ring: BTreeSet<FaceId> = foot.walls.iter().copied().collect();
    let own = |f: FaceId| f == foot.base || f == foot.top || ring.contains(&f);
    let apart =
        |b: Option<Extent3d>| b.is_some_and(|b| boxes.iter().all(|w| w.are_disjoint(&b, tol)));
    let edges = body.edges().all(|e| {
        let on: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        // the boss's own edges, and the base's seam, which crosses nothing the base bounds
        let its = on.len() == 2
            && on.iter().all(|f| own(*f))
            && (on.iter().any(|f| ring.contains(f)) || on == [foot.base; 2]);
        its || apart(e.bounding_box())
    });
    edges && body.faces().all(|f| own(f.id()) || apart(f.bounding_box()))
}
