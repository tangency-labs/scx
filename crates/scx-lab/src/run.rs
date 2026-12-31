// Written for solidcorex. Apache-2.0.
//! One point of a case: the recipe built under one proof mode, the shown shape checked,
//! measured and counted, the script's expectations judged, and an outcome ranked.
//!
//! What a point *should* build is not decided here: a person looks at it in the viewer and
//! approves it, and the body is then pinned ([`crate::pin`]); later runs are compared with
//! that body. The volume, counts and findings here are information for that look.
//!
//! **Ranks**: 4 clean; 3 built with a warning (a sampled, deferred or decided bound the
//! kernel names with an `Owed` kind, its sampling debt, or any other warning, such as a
//! feature removed, a pick not honoured or an accuracy raised, kept apart by name); 2 differs
//! (built and clean, a count the script expects not met); 1 invalid (the full check finds a
//! defect or leaves something undecided); 0 not made (a refusal, a failure or a stop, by the
//! kernel's own error name; a case with no shape is `lab_no_shape`).
//!
//! **Modes agree** when their outcomes do and their bodies do. Outcomes: the same rank, where
//! a mode warned only of sampling debt (`Owed` kinds, no other warning) counts as clean; the
//! same other warnings; and a shape not made by both at the same node with the same error
//! kind and name. Bodies: the two shown bodies compared as a pin is ([`crate::pin::compare`],
//! no allowance). The volumes' difference is reported beside it, a diagnostic only: equal
//! counts and volumes can hide a moved feature.
//!
//! **Edges by origin.** Each primitive's faces carry its node number and, for a box or a
//! cylinder, the face's name ([`crate::case::FaceName`]); every operation carries these to the
//! faces it makes from them ([`scx_brep::carry`]: a piece keeps its parent's, a merge takes all
//! of them). A blend's `between(a, b)` takes the edges with a face `a` picks on one side and a
//! face `b` picks on the other (a shape picks every face descended from its primitives,
//! `face(p, name)` those descended from that face of `p`); a blend of several selections takes
//! the edges of each, once. The two sides of a `between` must not pick the same face: where
//! they can, which side a face stands for is not defined, and the blend is not made
//! (`lab_between_overlaps`). A selection with no edge is not made either (`lab_no_edges`): a
//! blend of nothing is a script's mistake.
//!
//! No clock: a run reports the work its context charged, the same on every machine; the
//! command line times a run around it.

mod seams;
mod smooth;

use std::collections::{BTreeMap, BTreeSet};

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, ChamfersMeet, CornerChoice, EdgeLaw, EdgeOverflow,
    MixedChamfers, SetBack, Size, SpatialPolicy, WallFoot, blend_tier3, blend_with,
};
use scx_boolean::{BooleanOp, boolean_marked};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Carry, Changes, EdgeId, Entity, FaceId, VertexId, carry};
pub use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_offset::Join;
use scx_surface::blend::{Fullness, LawRound, Measure, Section, SmoothOrder};
use scx_surface::{Plane, Surface};

use crate::case::{
    Bend, BlendKind, Case, Edges, FaceName, Foot, Node, Op, Origin, Overflow, Pick, Place, Value,
};
use crate::json::Json;
use crate::nurbs::{Conversion, Converted};
use crate::pin::{Allowance, Verdict, compare};

/// The warning a run names where the NURBS switch's conversion was not exact ([`crate::nurbs`]).
pub const NURBS_INEXACT: &str = "nurbs_inexact";

/// The relative accuracy volumes and areas are integrated to.
pub const VOLUME_ACCURACY: f64 = 1e-10;

/// A proof mode a point is built under.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Mode {
    /// Every bound proved.
    Prove,
    /// The pin's sampled decision at the named sites.
    Sample,
}

impl Mode {
    /// Both, Prove first.
    pub const BOTH: [Self; 2] = [Self::Prove, Self::Sample];

    /// Its name in reports and pinned cases.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Prove => "prove",
            Self::Sample => "sample",
        }
    }

    /// The mode a name gives.
    #[must_use]
    pub fn named(name: &str) -> Option<Self> {
        Self::BOTH.into_iter().find(|m| m.name() == name)
    }

    /// The proof mode its operations and checks run under.
    #[must_use]
    pub const fn proofs(self) -> Proofs {
        match self {
            Self::Prove => Proofs::Prove,
            Self::Sample => Proofs::Sample,
        }
    }
}

/// Why a shape was not made: the kernel's error kind and stable name, or the lab's own
/// (`lab_*`) for a placement it cannot pass on.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NotMade {
    /// The node that failed.
    pub node: usize,
    /// The error's kind ("refused", "failed", ...).
    pub kind: String,
    /// The error's name.
    pub name: String,
    /// The entities of the failed node's inputs the kernel's error names (where the operation
    /// was asked to work or where it failed), each with the input node whose body holds it:
    /// a blend's input body, by [`scx_blend::InsertError::input_entities`]; a Boolean's `a`
    /// (operand 0) or `b` (operand 1), by [`scx_boolean::boolean_marked`]. Only entities live
    /// in that input: the input counterparts of what the error names, not ids of bodies built
    /// on the way. Empty for the lab's own refusals and a primitive's (row `PF5779`). Not part
    /// of the modes' agreement (t2 1218zzHC).
    pub entities: Vec<(usize, Entity)>,
}

/// An outcome's rank and name.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Outcome {
    /// 0 (not made) to 4 (clean).
    pub rank: u8,
    /// "clean", "warned", "differs", `stands_otherwise` ([`crate::apart::CONTRARY`]), "invalid" or
    /// the error's name.
    pub name: String,
}

/// One mode's result at a point.
#[derive(Debug, Clone, PartialEq)]
pub struct ModeReport {
    /// The mode.
    pub mode: Mode,
    /// The outcome.
    pub outcome: Outcome,
    /// The first shape not made, if any.
    pub not_made: Option<NotMade>,
    /// The shown shape's check findings, by kind name.
    pub findings: Vec<String>,
    /// What the check left undecided.
    pub undecided: usize,
    /// The shown shape's volume and its estimated error (information, not a verdict).
    pub volume: Option<(f64, f64)>,
    /// The shown shape's boundary area and its estimated error (information, as the volume).
    pub area: Option<(f64, f64)>,
    /// The shown shape's face, edge and vertex counts.
    pub counts: Option<[usize; 3]>,
    /// The shown shape's faces by surface kind.
    pub surfaces: BTreeMap<String, usize>,
    /// The `Owed` kinds the operations' warnings named (sampling debt), sorted, each once.
    pub owed: Vec<String>,
    /// The operations' other warnings, by kind name, sorted, each once.
    pub warnings: Vec<String>,
    /// The expectations not met, each as `node: what`.
    pub unmet: Vec<String>,
    /// Whether the shown shape's tangency gate ([`crate::case::SmoothNear`], PF7097) held;
    /// `None` where the script states none for it.
    pub smooth: Option<bool>,
    /// The work the operations and checks charged.
    pub work: u64,
    /// What the NURBS switch converted before the final operation (PF5895): `None` with the
    /// switch off, or no final operation. A conversion that is not exact also names the
    /// warning `nurbs_inexact`.
    pub nurbs: Option<Conversion>,
}

/// How the later modes run at a point compare with the first (module docs).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Agreement {
    /// Whether every mode's outcome agrees with the first's.
    pub outcomes: bool,
    /// The least verdict of the shown bodies compared with the first mode's (`None` where
    /// a mode made none, or one mode ran).
    pub bodies: Option<Verdict>,
    /// The largest difference of a mode's volume from the first's, in mm³ (a diagnostic).
    pub volume_gap: Option<f64>,
}

/// A point's result: every mode run.
#[derive(Debug, Clone, PartialEq)]
pub struct PointReport {
    /// The case, as the script declared it at this point.
    pub case: Case,
    /// One report per mode run.
    pub modes: Vec<ModeReport>,
    /// How the modes compare.
    pub agreement: Agreement,
}

/// A mode's standing as modes are compared: its rank, its warnings and the failed node by
/// node, kind and name.
type Standing<'a> = (u8, &'a [String], Option<(usize, &'a str, &'a str)>);

/// A mode's outcome as modes are compared: sampling debt alone counts as clean.
fn standing(m: &ModeReport) -> Standing<'_> {
    let rank = if m.outcome.rank == 3 && m.warnings.is_empty() {
        4
    } else {
        m.outcome.rank
    };
    // the failure by node, kind and name: the entities it marks are for the viewer, not a
    // verdict (t2 1218zzHC)
    let failed = m
        .not_made
        .as_ref()
        .map(|n| (n.node, n.kind.as_str(), n.name.as_str()));
    (rank, &m.warnings, failed)
}

impl PointReport {
    /// Whether the modes agree (module docs): their outcomes, and their bodies compared as
    /// a pin is.
    #[must_use]
    pub fn modes_agree(&self) -> bool {
        self.agreement.outcomes && self.agreement.bodies.is_none_or(|v| v == Verdict::Holds)
    }

    /// The least rank of the modes run (0 with none).
    #[must_use]
    pub fn rank(&self) -> u8 {
        self.modes.iter().map(|m| m.outcome.rank).min().unwrap_or(0)
    }

    /// The report as one stable JSON object: keys sorted, no clock.
    #[must_use]
    pub fn json(&self) -> Json {
        let modes = self.modes.iter().map(mode_json).collect::<Vec<_>>();
        let mut j = Json::obj()
            .with("case", self.case.name.as_str())
            .with("params", point_json(&self.case.point))
            .with("modes", modes)
            .with("modes_agree", self.modes_agree())
            .with("outcomes_agree", self.agreement.outcomes)
            .with("bodies_agree", self.agreement.bodies.map(Verdict::name))
            .with("volume_gap", self.agreement.volume_gap)
            .with("rank", u64::from(self.rank()));
        let reduced = self.case.reduced();
        if !reduced.is_empty() {
            j = j.with("reduced", reduced);
        }
        j
    }
}

/// A point's values as a JSON object.
#[must_use]
pub fn point_json(point: &crate::case::Point) -> Json {
    Json::Obj(
        point
            .iter()
            .map(|(k, v)| {
                let v = match v {
                    Value::Num(x) => Json::Num(*x),
                    Value::Text(s) => Json::Str(s.clone()),
                };
                (k.clone(), v)
            })
            .collect(),
    )
}

impl ModeReport {
    /// The mode's report as one stable JSON object (as in [`PointReport::json`]'s `modes`).
    #[must_use]
    pub fn json(&self) -> Json {
        mode_json(self)
    }
}

fn mode_json(m: &ModeReport) -> Json {
    let surfaces = m
        .surfaces
        .iter()
        .map(|(k, v)| (k.clone(), Json::from(*v)))
        .collect::<BTreeMap<_, _>>();
    let mut j = Json::obj()
        .with("mode", m.mode.name())
        .with("outcome", m.outcome.name.as_str())
        .with("rank", u64::from(m.outcome.rank))
        .with("findings", m.findings.clone())
        .with("undecided", m.undecided)
        .with("owed", m.owed.clone())
        .with("warnings", m.warnings.clone())
        .with("unmet", m.unmet.clone())
        .with("surfaces", surfaces)
        .with("work", m.work)
        .with("volume", m.volume.map(|v| v.0))
        .with("volume_error", m.volume.map(|v| v.1))
        .with("area", m.area.map(|a| a.0))
        .with("area_error", m.area.map(|a| a.1));
    if let Some(held) = m.smooth {
        j = j.with("smooth", held);
    }
    if let Some(c) = &m.nurbs {
        j = j.with("nurbs", c.json());
    }
    if let Some([f, e, v]) = m.counts {
        j = j.with("faces", f).with("edges", e).with("vertices", v);
    }
    if let Some(n) = &m.not_made {
        j = j.with(
            "not_made",
            Json::obj()
                .with("node", n.node)
                .with("kind", n.kind.as_str())
                .with("name", n.name.as_str()),
        );
    }
    j
}

/// The face tags' rule: a piece keeps its parent's primitives, a merge or a coincidence
/// takes all of them.
struct Origins;

type Tags = BTreeSet<Origin>;

/// What a side of a selection picks ([`Case::picked`]).
type Picked = BTreeSet<(usize, Option<FaceName>)>;

impl Carry<Tags> for Origins {
    fn split(&self, from: &Tags) -> Option<Tags> {
        Some(from.clone())
    }

    fn merge(&self, values: &[&Tags]) -> Option<Tags> {
        Some(values.iter().flat_map(|t| t.iter().copied()).collect())
    }

    fn coincident(&self, onto: Option<&Tags>, from: &Tags) -> Option<Tags> {
        Some(
            onto.into_iter()
                .chain([from])
                .flat_map(|t| t.iter().copied())
                .collect(),
        )
    }

    fn offset(&self, from: &Tags) -> Option<Tags> {
        Some(from.clone())
    }
}

/// A shape made: its body, the primitives each face descends from, and its operation's
/// warnings: the `Owed` kinds they named, and the others by kind name.
#[derive(Debug, Clone)]
struct Made {
    body: Brep,
    tags: BTreeMap<FaceId, Tags>,
    owed: BTreeSet<String>,
    warnings: BTreeSet<String>,
    /// A blend's own faces (none carries an input face's origin), for its rails gate.
    rounds: BTreeSet<FaceId>,
    /// A blend's set-back corners: the input's vertex and the faces of its patch.
    set_back: Vec<(VertexId, BTreeSet<FaceId>)>,
}

impl Made {
    /// A primitive's body, each face tagged with the node and its name in `names` (a face
    /// not named there: the node alone).
    fn new(body: Brep, node: usize, names: &[(FaceId, FaceName)]) -> Self {
        let tags = body
            .faces()
            .map(|f| {
                let face = names.iter().find(|(id, _)| *id == f.id()).map(|(_, n)| *n);
                (f.id(), Tags::from([Origin { node, face }]))
            })
            .collect();
        Self {
            body,
            tags,
            owed: BTreeSet::new(),
            warnings: BTreeSet::new(),
            rounds: BTreeSet::new(),
            set_back: Vec::new(),
        }
    }

    /// What an operation made of `a` (operand 0) and the tool `b` (operand 1).
    fn cut(done: Done<scx_boolean::NoItems>, a: &Self, b: &Self) -> Self {
        let tags = carry(&done.changes.faces, &a.tags, &[&a.tags, &b.tags], &Origins);
        let (owed, warnings) = debt_of(&done.report.warnings);
        Self {
            owed,
            warnings,
            body: done.body,
            tags,
            rounds: BTreeSet::new(),
            set_back: Vec::new(),
        }
        .live()
    }

    /// What an operation on `of` alone (a shell, a draft) made: `body`, by its `changes`.
    fn edited(body: Brep, changes: &Changes, said: &[Warning], of: &Self) -> Self {
        let (owed, warnings) = debt_of(said);
        Self {
            tags: carry(&changes.faces, &of.tags, &[], &Origins),
            body,
            owed,
            warnings,
            rounds: BTreeSet::new(),
            set_back: Vec::new(),
        }
        .live()
    }

    fn live(mut self) -> Self {
        let body = &self.body;
        self.tags.retain(|id, _| body.face(*id).is_some());
        self
    }
}

macro_rules! not_made {
    ($node:expr, $e:expr, $entities:expr) => {{
        let e = &$e;
        NotMade {
            node: $node,
            kind: e.kind().name().to_string(),
            name: e.name().to_string(),
            entities: $entities(e),
        }
    }};
}

/// None: what a primitive's error names is in no input body.
fn no_entities<E>(_: &E) -> Vec<(usize, Entity)> {
    Vec::new()
}

/// Whether `x` is a live entity of `body`.
fn live(body: &Brep, x: Entity) -> bool {
    match x {
        Entity::Region(id) => body.region(id).is_some(),
        Entity::Shell(id) => body.shell(id).is_some(),
        Entity::Face(id) => body.face(id).is_some(),
        Entity::Edge(id) => body.edge(id).is_some(),
        Entity::Vertex(id) => body.vertex(id).is_some(),
    }
}

/// `named`, each with its input node, kept where it is a live entity of that node's body
/// (`bodies`), once each in its order: an id of a body built on the way that the input does
/// not hold is not drawn on it (t2 1218zzHC).
fn on_inputs(
    named: impl IntoIterator<Item = (usize, Entity)>,
    bodies: &[(usize, &Brep)],
) -> Vec<(usize, Entity)> {
    let mut out = Vec::new();
    for (n, x) in named {
        let held = bodies.iter().any(|&(m, b)| m == n && live(b, x));
        if held && !out.contains(&(n, x)) {
            out.push((n, x));
        }
    }
    out
}

/// The `Owed` kinds `warnings` name (sampling debt), and every other warning by its kind's
/// name.
fn debt_of(warnings: &[Warning]) -> (BTreeSet<String>, BTreeSet<String>) {
    let mut owed = BTreeSet::new();
    let mut other = BTreeSet::new();
    for w in warnings {
        match w.kind {
            WarningKind::Sampled { owed: o }
            | WarningKind::Deferred { owed: o }
            | WarningKind::Decided { owed: o } => {
                owed.insert(format!("{o:?}"));
            }
            k => {
                other.insert(variant_name(&format!("{k:?}")));
            }
        }
    }
    (owed, other)
}

/// A variant's name from its debug text.
fn variant_name(debug: &str) -> String {
    debug
        .split(|c: char| !c.is_alphanumeric() && c != '_')
        .next()
        .unwrap_or("")
        .to_string()
}

fn lab_refusal(node: usize, name: &str) -> NotMade {
    NotMade {
        node,
        kind: "refused".to_string(),
        name: name.to_string(),
        entities: Vec::new(),
    }
}

/// The kernel's frame for a placement.
#[must_use]
pub fn frame(at: &Place) -> Option<Frame> {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(
        Point3::new(at.origin[0], at.origin[1], at.origin[2]),
        v(at.z),
        v(at.x),
    )
}

/// Whether the face `f` of `made` descends from a face `set` picks.
fn picked_face(made: &Made, f: FaceId, set: &Picked) -> bool {
    made.tags
        .get(&f)
        .is_some_and(|t| t.iter().any(|&o| Case::picks(set, o)))
}

/// The faces of `made` that `picks` take, in id order; `None` where one takes none.
fn pushed_faces(case: &Case, made: &Made, picks: &[Pick]) -> Option<Vec<FaceId>> {
    let mut all = BTreeSet::new();
    for &p in picks {
        let set = case.picked(p);
        let ids = made.body.faces().map(scx_brep::Face::id);
        let taken: Vec<FaceId> = ids.filter(|&f| picked_face(made, f, &set)).collect();
        if taken.is_empty() {
            return None;
        }
        all.extend(taken);
    }
    Some(all.into_iter().collect())
}

/// The edges of `made` between a face `a` picks and another face `b` picks, in id order.
fn joint(made: &Made, a: &Picked, b: &Picked) -> Vec<EdgeId> {
    let from = |f: FaceId, set: &Picked| picked_face(made, f, set);
    made.body
        .edges()
        .filter(|e| {
            let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            faces
                .iter()
                .any(|&fa| from(fa, a) && faces.iter().any(|&fb| fb != fa && from(fb, b)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

type Built = Vec<Option<Result<Made, NotMade>>>;

/// The edges of `made` bounding a plane face descended from a primitive of `of` that lies in
/// the plane through `point` square to `normal` ([`crate::case::same_plane`]), or a NURBS
/// face whose net lies in it ([`crate::case::net_in_plane`]), in id order.
fn in_plane(made: &Made, of: &Picked, point: [f64; 3], normal: [f64; 3]) -> Vec<EdgeId> {
    let on = |f: FaceId| {
        picked_face(made, f, of)
            && made.body.face(f).is_some_and(|face| match face.surface() {
                Surface::Plane(p) => crate::case::same_plane(
                    p.frame().origin().to_array(),
                    p.frame().z().as_vec().to_array(),
                    point,
                    normal,
                ),
                // the NURBS switch's image of a plane face
                Surface::Nurbs(n) => crate::case::net_in_plane(n.points().points(), point, normal),
                _ => false,
            })
    };
    made.body
        .edges()
        .filter(|e| e.fins().any(|f| on(f.face)))
        .map(scx_brep::Edge::id)
        .collect()
}

/// The edges of `made` bounding a face descended from a primitive of `of` whose bend
/// ([`crate::case::bend_of`]) is `bend`, in id order; `Err` where an edge's bend is not proved.
fn bent(made: &Made, of: &Picked, bend: Bend) -> Result<Vec<EdgeId>, crate::case::BendUndecided> {
    let mut out = Vec::new();
    for e in made.body.edges() {
        if !e.fins().any(|f| picked_face(made, f.face, of)) {
            continue;
        }
        if crate::case::bend_of(&made.body, e.id())? == Some(bend) {
            out.push(e.id());
        }
    }
    Ok(out)
}

/// The edges of `made` between two faces descended from one loft of `of`'s primitives, at a
/// corner of its first section ([`crate::loft::Loft::is_seam`]), in id order.
fn loft_seams(case: &Case, made: &Made, of: usize) -> Vec<EdgeId> {
    let mut out = BTreeSet::new();
    for n in case.primitives(of) {
        let Some(Node::Loft(l)) = case.nodes.get(n) else {
            continue;
        };
        let set = case.picked(Pick::Shape(n));
        let corners = l.corners();
        out.extend(
            made.body
                .edges()
                .filter(|e| {
                    e.fins().all(|f| picked_face(made, f.face, &set))
                        && l.is_seam(
                            &corners,
                            [e.start().point().to_array(), e.end().point().to_array()],
                        )
                })
                .map(scx_brep::Edge::id),
        );
    }
    out.into_iter().collect()
}

/// The edges of `made` bounding only faces descended from one sweep of `of`'s primitives
/// that the [`Edges::Swept`] selection takes ([`crate::swept::pick`]), in id order.
fn swept_edges(
    case: &Case,
    made: &Made,
    of: usize,
    part: crate::swept::Part,
    at: crate::swept::Where,
) -> Result<Vec<EdgeId>, &'static str> {
    let mut out = BTreeSet::new();
    for n in case.primitives(of) {
        let Some(Node::Swept(s)) = case.nodes.get(n) else {
            continue;
        };
        let set = case.picked(Pick::Shape(n));
        out.extend(
            crate::swept::pick(s, &made.body, part, at)?
                .into_iter()
                .filter(|&e| {
                    made.body
                        .edge(e)
                        .is_some_and(|e| e.fins().all(|f| picked_face(made, f.face, &set)))
                }),
        );
    }
    Ok(out.into_iter().collect())
}

/// The edges the blend node `i` takes from its input `m`, over every selection in `from`, in
/// id order and once each: those between the faces the two sides of a `between` pick
/// ([`joint`]), refused where the two overlap, or those of the faces in a plane
/// ([`in_plane`]), or those of one bend ([`bent`]), refused where one is not proved, or those of
/// another selection on one side of a plane ([`crate::case::on_side`]); refused where a
/// selection finds none.
fn blend_edges(case: &Case, i: usize, m: &Made, from: &[Edges]) -> Result<Vec<EdgeId>, NotMade> {
    let mut all = BTreeSet::new();
    for sel in from {
        let edges = selected(case, i, m, sel)?;
        if edges.is_empty() {
            return Err(lab_refusal(i, "lab_no_edges"));
        }
        all.extend(edges);
    }
    Ok(all.into_iter().collect())
}

/// The edges of `m` one selection `sel` of the blend node `i` picks ([`blend_edges`]).
fn selected(case: &Case, i: usize, m: &Made, sel: &Edges) -> Result<Vec<EdgeId>, NotMade> {
    Ok(match *sel {
        Edges::Between(a, b) => {
            if case.overlaps(a, b) {
                return Err(lab_refusal(i, "lab_between_overlaps"));
            }
            joint(m, &case.picked(a), &case.picked(b))
        }
        Edges::InPlane { of, point, normal } => {
            in_plane(m, &case.picked(Pick::Shape(of)), point, normal)
        }
        Edges::Meeting {
            of,
            planes: [(pa, na), (pb, nb)],
        } => {
            let of = case.picked(Pick::Shape(of));
            let b = in_plane(m, &of, pb, nb);
            in_plane(m, &of, pa, na)
                .into_iter()
                .filter(|e| b.contains(e))
                .collect()
        }
        Edges::Bent { of, bend } => bent(m, &case.picked(Pick::Shape(of)), bend)
            .map_err(|_| lab_refusal(i, "lab_bend_undecided"))?,
        Edges::At { ref points } => {
            crate::hollow::edges_at(&m.body, points).map_err(|name| lab_refusal(i, name))?
        }
        Edges::Outline { ref points } => {
            crate::hollow::outline_at(&m.body, points).map_err(|name| lab_refusal(i, name))?
        }
        Edges::LoftSeams { of } => loft_seams(case, m, of),
        Edges::Swept { of, part, at } => {
            swept_edges(case, m, of, part, at).map_err(|name| lab_refusal(i, name))?
        }
        Edges::Side {
            ref of,
            point,
            normal,
        } => selected(case, i, m, of)?
            .into_iter()
            .filter(|&e| crate::case::on_side(&m.body, e, point, normal) == Some(true))
            .collect(),
    })
}

/// The blend node `node`'s input body under `mode` and the edges of it the blend takes, by
/// the build's own selection: what the viewer highlights when the blend is not made. With the
/// NURBS switch on and `node` the final operation, the input is converted as the build
/// converts it.
///
/// # Errors
///
/// The input not made, the selection refused (`lab_between_overlaps`, `lab_no_edges`,
/// `lab_bend_undecided`),
/// `lab_nurbs_unconverted` for a conversion that fails, or `lab_not_a_blend` for a node that
/// is not a blend.
pub fn blend_targets(case: &Case, node: usize, mode: Mode) -> Result<(Brep, Vec<EdgeId>), NotMade> {
    let Some(Node::Blend { body, from, .. }) = case.nodes.get(node) else {
        return Err(lab_refusal(node, "lab_not_a_blend"));
    };
    let mut input = case.clone();
    input.show = Some(*body);
    input.expects.clear();
    // the input as built, converted below where the build converts it
    input.point.insert(
        crate::case::NURBS.to_string(),
        Value::Text("off".to_string()),
    );
    let (mut built, _) = build_all(
        &input,
        mode,
        SpatialPolicy::LegacyOnly,
        &mut Scratch::new(),
        &Stop::new(),
    );
    let mut m = match built.get_mut(*body).and_then(Option::take) {
        Some(Ok(m)) => m,
        Some(Err(e)) => return Err(e),
        None => return Err(lab_refusal(*body, "lab_operand_unbuilt")),
    };
    if case.nurbs() && case.final_operation().is_some_and(|(n, _)| n == node) {
        m = to_nurbs(&m, *body)
            .map_err(|_| lab_refusal(node, "lab_nurbs_unconverted"))?
            .0;
    }
    let edges = blend_edges(case, node, &m, from)?;
    Ok((m.body, edges))
}

/// The final operation's inputs as the NURBS switch hands them to it ([`Case::final_operation`],
/// [`crate::nurbs`]): each input's node, its body converted under `mode` and the conversion's
/// report, whether the switch is on or not. Empty where the case has no final operation.
///
/// # Errors
///
/// The first input not made, or `lab_nurbs_unconverted` (at the final node) for a conversion
/// that fails.
pub fn final_inputs(case: &Case, mode: Mode) -> Result<Vec<(usize, Brep, Converted)>, NotMade> {
    let Some((node, inputs)) = case.final_operation() else {
        return Ok(Vec::new());
    };
    let mut plain = case.clone();
    plain.expects.clear();
    plain.point.insert(
        crate::case::NURBS.to_string(),
        Value::Text("off".to_string()),
    );
    // the inputs alone: the final operation itself is not built
    plain.show = None;
    plain.nodes.truncate(node);
    let mut out = Vec::new();
    for j in inputs {
        plain.show = Some(j);
        let (mut built, _) = build_all(
            &plain,
            mode,
            SpatialPolicy::LegacyOnly,
            &mut Scratch::new(),
            &Stop::new(),
        );
        let m = match built.get_mut(j).and_then(Option::take) {
            Some(Ok(m)) => m,
            Some(Err(e)) => return Err(e),
            None => return Err(lab_refusal(j, "lab_operand_unbuilt")),
        };
        let (twin, c) = to_nurbs(&m, j).map_err(|_| lab_refusal(node, "lab_nurbs_unconverted"))?;
        out.push((j, twin.body, c));
    }
    Ok(out)
}

fn build(
    case: &Case,
    i: usize,
    built: &Built,
    policy: SpatialPolicy,
    cx: &mut Cx<'_>,
) -> Result<Made, NotMade> {
    let get = |j: usize| -> Result<&Made, NotMade> {
        match built.get(j) {
            Some(Some(Ok(m))) => Ok(m),
            Some(Some(Err(e))) => Err(e.clone()),
            _ => Err(lab_refusal(i, "lab_operand_unbuilt")),
        }
    };
    let mm = Length::from_mm;
    match case.nodes.get(i) {
        Some(Node::Cylinder { at, radius, height }) => {
            let f = frame(at).ok_or_else(|| lab_refusal(i, "lab_frame_degenerate"))?;
            scx_make::cylinder(&f, mm(*radius), mm(*height), cx)
                .map(|m| {
                    let c = m.faces;
                    let names = [
                        (c.bottom, FaceName::MinusZ),
                        (c.top, FaceName::PlusZ),
                        (c.wall, FaceName::Side),
                    ];
                    Made::new(m.body, i, &names)
                })
                .map_err(|e| not_made!(i, e, no_entities))
        }
        Some(Node::Sphere { at, radius }) => {
            let f = frame(at).ok_or_else(|| lab_refusal(i, "lab_frame_degenerate"))?;
            scx_make::sphere(&f, mm(*radius), cx)
                .map(|m| Made::new(m.body, i, &[]))
                .map_err(|e| not_made!(i, e, no_entities))
        }
        Some(Node::Torus { at, major, minor }) => {
            let f = frame(at).ok_or_else(|| lab_refusal(i, "lab_frame_degenerate"))?;
            scx_make::torus(&f, mm(*major), mm(*minor), cx)
                .map(|m| Made::new(m.body, i, &[]))
                .map_err(|e| not_made!(i, e, no_entities))
        }
        Some(Node::Block { at, size }) => {
            let f = frame(at).ok_or_else(|| lab_refusal(i, "lab_frame_degenerate"))?;
            scx_make::block(&f, size.map(mm), cx)
                .map(|m| {
                    let b = m.faces;
                    let [s0, s1, s2, s3] = b.sides;
                    let names = [
                        (b.bottom, FaceName::MinusZ),
                        (b.top, FaceName::PlusZ),
                        (s0, FaceName::MinusY),
                        (s1, FaceName::PlusX),
                        (s2, FaceName::PlusY),
                        (s3, FaceName::MinusX),
                    ];
                    Made::new(m.body, i, &names)
                })
                .map_err(|e| not_made!(i, e, no_entities))
        }
        Some(Node::Tapered(t)) => {
            let f = frame(&t.at).ok_or_else(|| lab_refusal(i, "lab_frame_degenerate"))?;
            let body = crate::taper::build(t, i, &f, cx)?;
            // what the maker sampled is kept on its body
            let (owed, warnings) = debt_of(&scx_brep::op::sampled_warnings(&body));
            Ok(Made {
                owed,
                warnings,
                ..Made::new(body, i, &[])
            })
        }
        Some(Node::Extruded(x)) => {
            let o = x
                .outline()
                .ok_or_else(|| lab_refusal(i, "lab_profile_degenerate"))?;
            crate::extruded::build(&o, x.height, i, cx).map(|b| Made::new(b, i, &[]))
        }
        Some(Node::Raised(r)) => {
            let o = crate::extruded::outline(&get(r.body)?.body, r, cx)
                .map_err(|name| lab_refusal(i, name))?;
            crate::extruded::build(&o, r.height, i, cx).map(|b| Made::new(b, i, &[]))
        }
        Some(Node::Loft(l)) => crate::loft::build(l, i, cx).map(|b| Made::new(b, i, &[])),
        Some(Node::Railed(l)) => crate::railed::build(l, i, cx).map(|b| Made::new(b, i, &[])),
        Some(Node::Swept(s)) => crate::swept::build(s, i, cx).map(|b| Made::new(b, i, &[])),
        Some(Node::Revolved(r)) => crate::revolved::build(r, i, cx).map(|b| Made::new(b, i, &[])),
        Some(Node::Turned(t)) => {
            let from = get(t.body)?;
            // every id is kept, so the faces' origins hold
            crate::revolved::turned(&from.body, t, i, cx).map(|body| Made {
                body,
                ..from.clone()
            })
        }
        Some(Node::Moved(m)) => {
            let from = get(m.body)?;
            // every id is kept, so the faces' origins hold
            crate::moved::moved(&from.body, m, i, cx).map(|body| Made {
                body,
                ..from.clone()
            })
        }
        Some(Node::Threaded(t)) => {
            let body = crate::moved::screw(t, i, cx)?;
            // what the maker sampled is kept on its body
            let (owed, warnings) = debt_of(&scx_brep::op::sampled_warnings(&body));
            Ok(Made {
                owed,
                warnings,
                ..Made::new(body, i, &[])
            })
        }
        Some(Node::Bodies(all)) => {
            let parts = all.iter().map(|&j| get(j)).collect::<Result<Vec<_>, _>>()?;
            let breps: Vec<&Brep> = parts.iter().map(|m| &m.body).collect();
            let (body, maps) = crate::moved::bodies(&breps, i, cx)?;
            let tags = parts
                .iter()
                .zip(&maps)
                .flat_map(|(m, map)| {
                    m.tags
                        .iter()
                        .filter_map(|(&f, t)| Some((map.face(f)?, t.clone())))
                })
                .collect();
            Ok(Made {
                body,
                tags,
                owed: BTreeSet::new(),
                warnings: BTreeSet::new(),
                rounds: BTreeSet::new(),
                set_back: Vec::new(),
            })
        }
        Some(Node::Pushed(p)) => {
            let m = get(p.body)?;
            let faces =
                pushed_faces(case, m, &p.faces).ok_or_else(|| lab_refusal(i, "lab_no_faces"))?;
            let done = crate::push::build(p, &m.body, &faces, cx)
                .map_err(|e| not_made!(i, e, no_entities))?;
            let tags = carry(&done.changes.faces, &m.tags, &[], &Origins);
            let (owed, warnings) = debt_of(&done.report.warnings);
            Ok(Made {
                owed,
                warnings,
                body: done.body,
                tags,
                rounds: BTreeSet::new(),
                set_back: Vec::new(),
            }
            .live())
        }
        Some(Node::Sheet(s)) => crate::sheet::build(s, i, cx).map(|b| Made::new(b, i, &[])),
        Some(Node::Stitched(all)) => {
            let parts = all.iter().map(|&j| get(j)).collect::<Result<Vec<_>, _>>()?;
            let breps: Vec<&Brep> = parts.iter().map(|m| &m.body).collect();
            let done = crate::sheet::stitched(&breps, i, cx)?;
            let (owed, warnings) = debt_of(&done.report.warnings);
            Ok(Made {
                owed,
                warnings,
                ..Made::new(done.body, i, &[])
            })
        }
        Some(Node::Thickened(t)) => {
            let m = get(t.body)?;
            let done = crate::sheet::thickened(t, &m.body, cx)
                .map_err(|e| not_made!(i, e, no_entities))?;
            Ok(Made::edited(
                done.body,
                &done.changes,
                &done.report.warnings,
                m,
            ))
        }
        Some(Node::Trim { body, tool, keep }) => {
            let (a, b) = (get(*body)?, get(*tool)?);
            crate::sheet::trim(&a.body, &b.body, keep, i, cx).map(|done| Made::cut(done, a, b))
        }
        Some(Node::Split { body, tool, at }) => {
            let (a, b) = (get(*body)?, get(*tool)?);
            crate::sheet::split(&a.body, &b.body, *at, i, cx).map(|done| Made::cut(done, a, b))
        }
        Some(Node::Boolean {
            op: Op::Imprint,
            a,
            b,
        }) => {
            let (a, b) = (get(*a)?, get(*b)?);
            let done = scx_boolean::imprint(&a.body, &b.body, scx_boolean::Imprint::Edges, cx)
                .map_err(|e| not_made!(i, e, no_entities))?;
            Ok(Made::cut(done, a, b))
        }
        Some(Node::Boolean { op, a, b }) => {
            let nodes = [*a, *b];
            let (a, b) = (get(*a)?, get(*b)?);
            let op = match op {
                Op::Union => BooleanOp::Union,
                Op::Subtract => BooleanOp::Subtract,
                Op::Intersect | Op::Imprint => BooleanOp::Intersect,
            };
            // the operands' entities, each in the node of its operand (0: `a`, 1: `b`), where
            // the error is known to name them (`boolean_marked`)
            let [na, nb] = nodes;
            let bodies = [(na, &a.body), (nb, &b.body)];
            let done = boolean_marked(&a.body, &b.body, op, cx).map_err(|f| {
                let named = |_: &scx_boolean::BooleanError| {
                    let of = f
                        .entities
                        .iter()
                        .filter_map(|&(o, x)| nodes.get(o.index()).map(|&n| (n, x)));
                    on_inputs(of, &bodies)
                };
                not_made!(i, f.error, named)
            })?;
            Ok(Made::cut(done, a, b))
        }
        Some(Node::Blend {
            body,
            from,
            kind,
            size,
            sizes,
            overflow,
            wall_foot,
            extension,
            one_plane,
            law,
            setback,
            turns_set_back,
        }) => {
            let m = get(*body)?;
            let edges = blend_edges(case, i, m, from)?;
            let options = BlendOptions {
                edge_overflow: match overflow {
                    None => EdgeOverflow::default(),
                    Some(Overflow::KeepEdges) => EdgeOverflow::KeepEdges,
                    Some(Overflow::RollPast) => EdgeOverflow::RollPast,
                },
                wall_foot: match wall_foot {
                    None => WallFoot::default(),
                    Some(Foot::Stop) => WallFoot::Stop,
                    Some(Foot::CutUnder) => WallFoot::CutUnder,
                },
                surface_extension: match extension {
                    None => scx_blend::SurfaceExtension::default(),
                    Some(crate::case::Extension::Tangent) => scx_blend::SurfaceExtension::Tangent,
                    Some(crate::case::Extension::Follow) => scx_blend::SurfaceExtension::Follow,
                },
                setbacks: setback.map_or_else(Vec::new, |d| set_back(&m.body, &edges, d)),
                corner: if *turns_set_back {
                    CornerChoice::Setback
                } else {
                    CornerChoice::default()
                },
                // as a new design asks it, and as solidcore builds it (row PF7424)
                mixed_chamfers: MixedChamfers::Flat,
                chamfers_meet: if *one_plane {
                    ChamfersMeet::OnePlane
                } else {
                    ChamfersMeet::Ridge
                },
                ..BlendOptions::default()
            };
            if !sizes.is_empty() {
                let mut asks: Vec<BlendAsk> = Vec::with_capacity(sizes.len());
                for (sel, &r) in from.iter().zip(sizes) {
                    let mut own = selected(case, i, m, sel)?;
                    own.retain(|e| !asks.iter().any(|a| a.edges.contains(e)));
                    if !own.is_empty() {
                        asks.push(BlendAsk {
                            edges: own,
                            size: Size::Radius(mm(r)),
                            section: Section::Circle,
                        });
                    }
                }
                return blended(i, *body, m, &edges, &asks, &options, policy, cx);
            }
            let (size, section, asked) = match (kind, law) {
                (BlendKind::Round, Some(law)) if law.along => {
                    let asks = along_asks(i, &m.body, &edges, law, cx.stop)?;
                    return blended(i, *body, m, &edges, &asks, &options, policy, cx);
                }
                (BlendKind::Round, Some(law)) if law.each => {
                    let picks = from
                        .iter()
                        .map(|sel| selected(case, i, m, sel))
                        .collect::<Result<Vec<_>, NotMade>>()?;
                    let asks = each_asks(i, &m.body, &edges, &picks, law)?;
                    return blended(i, *body, m, &edges, &asks, &options, policy, cx);
                }
                (BlendKind::Round, Some(law)) => {
                    let (start, run) = law_run(&m.body, &edges, law.start)
                        .ok_or_else(|| lab_refusal(i, "lab_law_edge_not_in_body"))?;
                    let spline = law.spline();
                    let values: Vec<Length> = spline.radii.iter().map(|&r| mm(r)).collect();
                    let law = EdgeLaw::bspline(
                        Measure::Radius,
                        LawRound::RollingBall,
                        spline.degree,
                        &spline.knots,
                        &values,
                        start,
                    )
                    .map_err(|e| not_made!(i, e, no_entities))?;
                    (Size::law(law), Section::Circle, run)
                }
                (BlendKind::Round, None) => {
                    (Size::Radius(mm(*size)), Section::Circle, edges.clone())
                }
                (BlendKind::Chord, _) => {
                    (Size::ChordWidth(mm(*size)), Section::Circle, edges.clone())
                }
                (BlendKind::Curvature, _) => (
                    Size::Radius(mm(*size)),
                    Section::Smooth {
                        order: SmoothOrder::G2,
                        fullness: Fullness::EqualArea,
                    },
                    edges.clone(),
                ),
                (BlendKind::Chamfer, _) => (
                    Size::Chamfer(Chamfer::Equal(mm(*size))),
                    Section::Chord,
                    edges.clone(),
                ),
                (BlendKind::ChamferByRadius, _) => {
                    (Size::Radius(mm(*size)), Section::Chord, edges.clone())
                }
            };
            let ask = BlendAsk {
                edges: asked,
                size,
                section,
            };
            blended(i, *body, m, &edges, &[ask], &options, policy, cx)
        }
        Some(Node::Shell(s)) => {
            let m = get(s.body)?;
            let open =
                crate::hollow::faces_at(&m.body, &s.open).map_err(|name| lab_refusal(i, name))?;
            // the wall inward: scx's negative thickness
            let done = scx_offset::shell(&m.body, &open, mm(-s.wall), Join::Extend, cx)
                .map_err(|e| not_made!(i, e, no_entities))?;
            Ok(Made::edited(
                done.body,
                &done.changes,
                &done.report.warnings,
                m,
            ))
        }
        Some(Node::Draft(d)) => {
            let m = get(d.body)?;
            let faces =
                crate::hollow::faces_at(&m.body, &d.faces).map_err(|name| lab_refusal(i, name))?;
            let f = frame(&d.at).ok_or_else(|| lab_refusal(i, "lab_frame_degenerate"))?;
            // From where each face stands, as the draft it is held against reads it.
            let angle = scx_local::DraftAngle::FromFace(d.angle.to_radians());
            let done = scx_offset::draft_faces(&m.body, &faces, &Plane::new(f), f.z(), angle, cx)
                .map_err(|e| not_made!(i, e, no_entities))?;
            Ok(Made::edited(
                done.body,
                &done.changes,
                &done.report.warnings,
                m,
            ))
        }
        None => Err(lab_refusal(i, "lab_no_node")),
    }
}

/// Node `i`: the shape `of` (node `on`) with the blend `asks` of its `edges`, in one blend
/// with `options` under `policy`.
fn blended(
    i: usize,
    on: usize,
    of: &Made,
    edges: &[EdgeId],
    asks: &[BlendAsk],
    options: &BlendOptions,
    policy: SpatialPolicy,
    cx: &mut Cx<'_>,
) -> Result<Made, NotMade> {
    let res = match policy {
        SpatialPolicy::LegacyOnly => blend_with(&of.body, asks, options, cx),
        SpatialPolicy::AutoTwoGear | SpatialPolicy::Tier3First => {
            blend_tier3(&of.body, asks, options, policy, cx)
        }
    };
    let blended = res.map_err(|e| {
        let named = |e: &scx_blend::InsertError| {
            let inputs = e.input_entities().into_iter().map(|x| (on, x));
            on_inputs(inputs, &[(on, &of.body)])
        };
        not_made!(i, e, named)
    })?;
    let set_back = (blended.corners.iter())
        .filter(|c| c.shape() == scx_blend::CornerShape::Setback)
        .map(|c| (c.vertex(), c.faces().iter().copied().collect()))
        .collect();
    let done = blended.done;
    let mut tags = carry(&done.changes.faces, &of.tags, &[], &Origins);
    let rounds = done
        .body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !tags.contains_key(f))
        .collect();
    joined_origins(&of.body, &of.tags, edges, &done.body, &mut tags);
    let (owed, warnings) = debt_of(&done.report.warnings);
    Ok(Made {
        owed,
        warnings,
        body: done.body,
        tags,
        rounds,
        set_back,
    }
    .live())
}

/// How exactly an edge's length is measured for its share of a law's run.
const RUN_LENGTH: f64 = 1e-12;

/// The asks of a round whose one law runs along `edges` joined end to end, sharp corners
/// included ([`crate::law::Law::along`], SolidCraft's decision 103): one ask per edge, the
/// law's part over the edge's own span of the run's length, so two edges take the same radius
/// at the corner they share. (SolidCraft puts edges that join smoothly in one ask; a case
/// gives those as a tangent chain instead.)
fn along_asks(
    i: usize,
    body: &Brep,
    edges: &[EdgeId],
    law: &crate::law::Law,
    stop: &Stop,
) -> Result<Vec<BlendAsk>, NotMade> {
    let steps =
        law_steps(body, edges, law.start).ok_or_else(|| lab_refusal(i, "lab_law_run_branches"))?;
    let accuracy =
        RelAccuracy::new(RUN_LENGTH).map_err(|_| lab_refusal(i, "lab_law_edge_length"))?;
    let lengths = steps
        .iter()
        .map(|(e, _)| {
            body.edge(*e)
                .and_then(|e| {
                    scx_mass::edge_length(e, accuracy, &mut Budget::unlimited(), stop).ok()
                })
                .map(|l| l.value)
                .filter(|l| *l > 0.0)
                .ok_or_else(|| lab_refusal(i, "lab_law_edge_length"))
        })
        .collect::<Result<Vec<f64>, NotMade>>()?;
    let total: f64 = lengths.iter().sum();
    let mut before = 0.0;
    let mut asks = Vec::with_capacity(steps.len());
    for (k, ((e, from), length)) in steps.iter().zip(&lengths).enumerate() {
        let a = before / total;
        before += length;
        let b = if k + 1 == steps.len() {
            1.0
        } else {
            before / total
        };
        let part = law
            .part(a, b)
            .ok_or_else(|| lab_refusal(i, "lab_law_part"))?;
        let values: Vec<Length> = part.radii.iter().map(|&r| Length::from_mm(r)).collect();
        let part = EdgeLaw::bspline(
            Measure::Radius,
            LawRound::RollingBall,
            part.degree,
            &part.knots,
            &values,
            *from,
        )
        .map_err(|e| not_made!(i, e, no_entities))?;
        asks.push(BlendAsk {
            edges: vec![*e],
            size: Size::law(part),
            section: Section::Circle,
        });
    }
    Ok(asks)
}

/// The tangent chains of a round's `edges`, in their order, each with the law it takes
/// ([`crate::law::Law::each`], PF8126). `picks` are the edges of each selection: with a law per
/// selection ([`crate::law::Law::laws`]) a chain takes that of the one selection holding its
/// edges. The pin's side parts its edges by this rule too, on its body opened into scx.
///
/// # Errors
///
/// `lab_law_chain_in_two_picks`: a chain holds edges of two selections, each with its own law.
pub fn law_chains<'a>(
    body: &Brep,
    edges: &[EdgeId],
    picks: &[Vec<EdgeId>],
    law: &'a crate::law::Law,
) -> Result<Vec<(Vec<EdgeId>, &'a crate::law::Law)>, &'static str> {
    let of_chain = |chain: &[EdgeId]| {
        if law.laws.is_empty() {
            return Ok(law);
        }
        let mut held = picks
            .iter()
            .zip(&law.laws)
            .filter(|(pick, _)| chain.iter().any(|e| pick.contains(e)));
        match (held.next(), held.next()) {
            (Some((_, law)), None) => Ok(law),
            _ => Err("lab_law_chain_in_two_picks"),
        }
    };
    tangent_chains(body, edges)
        .into_iter()
        .map(|chain| of_chain(&chain).map(|law| (chain, law)))
        .collect()
}

/// The asks of a round that gives every tangent chain of its `edges` a law of its own
/// ([`law_chains`], PF7169, PF8126): one ask per chain, from the chain's own end nearest its
/// law's start.
fn each_asks(
    i: usize,
    body: &Brep,
    edges: &[EdgeId],
    picks: &[Vec<EdgeId>],
    law: &crate::law::Law,
) -> Result<Vec<BlendAsk>, NotMade> {
    law_chains(body, edges, picks, law)
        .map_err(|name| lab_refusal(i, name))?
        .iter()
        .map(|(chain, law)| {
            let (from, run) = law_run(body, chain, law.start)
                .ok_or_else(|| lab_refusal(i, "lab_law_edge_not_in_body"))?;
            let spline = law.spline();
            let values: Vec<Length> = spline.radii.iter().map(|&r| Length::from_mm(r)).collect();
            let law = EdgeLaw::bspline(
                Measure::Radius,
                LawRound::RollingBall,
                spline.degree,
                &spline.knots,
                &values,
                from,
            )
            .map_err(|e| not_made!(i, e, no_entities))?;
            Ok(BlendAsk {
                edges: run,
                size: Size::law(law),
                section: Section::Circle,
            })
        })
        .collect()
}

/// The largest sine of the angle two edges may turn by at a vertex and still run on into each
/// other ([`tangent_chains`]): a case's corners turn by whole degrees or not at all.
const RUNS_ON: f64 = 1e-6;

/// `edges` parted into tangent chains: two of them are in one where they alone of `edges` share
/// a vertex and each runs on into the other there (where more meet, as at the pole of three
/// crossed cylinders, every chain ends). Each chain, and the chains, in the order of `edges`.
fn tangent_chains(body: &Brep, edges: &[EdgeId]) -> Vec<Vec<EdgeId>> {
    let leaves = |e: EdgeId| -> Leaves<VertexId> {
        let Some(edge) = body.edge(e) else {
            return Vec::new();
        };
        let [a, b] = edge.ends();
        let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
            return vec![(a, None), (b, None)];
        };
        let away = |t: f64, side: Approach, sign: f64| {
            let [d] = curve.jet::<1>(t, side).d;
            d.normalized().map(|d| Vec3::from(d) * sign)
        };
        vec![
            (a, away(interval.min(), Approach::Above, 1.0)),
            (b, away(interval.max(), Approach::Below, -1.0)),
        ]
    };
    let ends: Vec<Leaves<VertexId>> = edges.iter().map(|&e| leaves(e)).collect();
    chains_of(&ends)
        .iter()
        .map(|chain| {
            chain
                .iter()
                .filter_map(|&k| edges.get(k).copied())
                .collect()
        })
        .collect()
}

/// An edge's ends, each with the unit direction the edge leaves it in: none where the edge has
/// no tangent there.
type Leaves<V> = Vec<(V, Option<Vec3>)>;

/// The rule of [`tangent_chains`] on the edges' ends: positions in `ends`. Every end at a vertex
/// counts, one with no tangent too: it leaves open which of the others runs on.
fn chains_of<V: PartialEq>(ends: &[Leaves<V>]) -> Vec<Vec<usize>> {
    let two_meet = |v: &V| ends.iter().flatten().filter(|(w, _)| w == v).count() == 2;
    let runs_on = |a: &Leaves<V>, b: &Leaves<V>| {
        a.iter().any(|(v, d)| {
            b.iter().any(|(w, f)| match (d, f) {
                (Some(d), Some(f)) => {
                    v == w && two_meet(v) && d.dot(*f) < 0.0 && d.cross(*f).length() <= RUNS_ON
                }
                _ => false,
            })
        })
    };
    // each edge joins the chains so far that it runs on into, made one
    let mut chains: Vec<Vec<usize>> = Vec::new();
    for (j, own) in ends.iter().enumerate() {
        let (joined, apart): (Vec<_>, Vec<_>) = chains.into_iter().partition(|chain| {
            (chain.iter().filter_map(|&k| ends.get(k))).any(|other| runs_on(own, other))
        });
        chains = apart;
        chains.push(joined.into_iter().flatten().chain([j]).collect());
    }
    for chain in &mut chains {
        chain.sort_unstable();
    }
    chains.sort_unstable();
    chains
}

/// `edges` in the order one law runs along them, each with the vertex it is entered at: as
/// [`law_run`], a closed loop running anticlockwise about +z (else +y, else +x) by its area,
/// so that the order of the picks does not set the way round (SolidCraft's decision 103).
/// None where they do not make one run (a branch, or a part apart).
fn law_steps(body: &Brep, edges: &[EdgeId], start: [f64; 3]) -> Option<Vec<(EdgeId, VertexId)>> {
    let (from, run) = law_run(body, edges, start)?;
    let mut steps: Vec<(EdgeId, VertexId)> = Vec::with_capacity(run.len());
    let mut at = from;
    for e in run {
        let [a, b] = body.edge(e)?.ends();
        if steps.iter().any(|(_, v)| *v == at) || (a != at && b != at) {
            return None;
        }
        steps.push((e, at));
        at = if a == at { b } else { a };
    }
    if at != from || steps.len() < 2 {
        return Some(steps);
    }
    let mut ring = Vec::with_capacity(2 * steps.len());
    for (e, v) in &steps {
        ring.push(body.vertex(*v)?.point());
        if let scx_brep::EdgeShape::Curve { curve, interval } = body.edge(*e)?.shape() {
            ring.push(curve.point(0.5 * (interval.min() + interval.max())));
        }
    }
    let n = scx_num::polygon::vector_area(&ring);
    let size = n.x.abs().max(n.y.abs()).max(n.z.abs());
    let turn = [n.z, n.y, n.x]
        .into_iter()
        .find(|c| c.abs() > 1e-9 * size)
        .unwrap_or(0.0);
    if turn < 0.0 {
        // the same loop the other way: each edge entered at the end it was left by
        let entered: Vec<VertexId> = steps.iter().map(|(_, v)| *v).collect();
        let left = entered.iter().cycle().skip(1);
        let mut back: Vec<(EdgeId, VertexId)> =
            steps.iter().zip(left).map(|((e, _), v)| (*e, *v)).collect();
        back.reverse();
        return Some(back);
    }
    Some(steps)
}

/// Every corner where three or more of `edges` meet, set `d` back along each of them there
/// (PF6565; the pin takes the corner's vertex and one distance).
fn set_back(body: &Brep, edges: &[EdgeId], d: f64) -> Vec<SetBack> {
    let ends = |e: EdgeId| body.edge(e).map(scx_brep::Edge::ends);
    let met = |v: VertexId| {
        let at = |e: &&EdgeId| ends(**e).is_some_and(|x| x.contains(&v));
        edges.iter().filter(at).count()
    };
    edges
        .iter()
        .flat_map(|&edge| {
            let ends: BTreeSet<VertexId> = ends(edge).into_iter().flatten().collect();
            ends.into_iter().map(move |v| (edge, v))
        })
        .filter(|&(_, v)| met(v) >= 3)
        .map(|(edge, v)| SetBack {
            edge,
            vertex: Some(v),
            distance: Length::from_mm(d),
        })
        .collect()
}

/// Where a round's law starts and its edges in order from there (PF6354), as SolidCraft's
/// variable fillet hands them to scx: one edge from its end nearest `start` (the first end on
/// a tie); several, one open chain from its end (a vertex only one of them has) nearest
/// `start`, each edge after the one it joins, any left over last for the blend to refuse. A
/// closed chain runs from its vertex nearest `start`, along the first listed edge there. None
/// for an edge not in the body.
fn law_run(body: &Brep, edges: &[EdgeId], start: [f64; 3]) -> Option<(VertexId, Vec<EdgeId>)> {
    let far = |v: VertexId| {
        body.vertex(v).map_or(f64::INFINITY, |x| {
            let p = x.point();
            let d = [p.x - start[0], p.y - start[1], p.z - start[2]];
            (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
        })
    };
    let ends = |e: EdgeId| body.edge(e).map(scx_brep::Edge::ends);
    if let [e] = edges {
        let [a, b] = ends(*e)?;
        return Some((if far(a) <= far(b) { a } else { b }, vec![*e]));
    }
    let mut uses: Vec<(VertexId, usize)> = Vec::new();
    for &e in edges {
        for v in ends(e)? {
            match uses.iter_mut().find(|(w, _)| *w == v) {
                Some((_, n)) => *n += 1,
                None => uses.push((v, 1)),
            }
        }
    }
    let from = uses
        .iter()
        .filter(|(_, n)| *n == 1)
        .map(|(v, _)| *v)
        .min_by(|a, b| far(*a).total_cmp(&far(*b)))
        .or_else(|| {
            // closed: from its vertex nearest `start`
            uses.iter()
                .map(|(v, _)| *v)
                .min_by(|a, b| far(*a).total_cmp(&far(*b)))
        })?;
    let mut run: Vec<EdgeId> = Vec::with_capacity(edges.len());
    let mut at = from;
    while let Some((e, [a, b])) = edges.iter().filter(|e| !run.contains(e)).find_map(|&e| {
        ends(e)
            .filter(|[a, b]| *a == at || *b == at)
            .map(|x| (e, x))
    }) {
        run.push(e);
        at = if a == at { b } else { a };
    }
    let rest: Vec<EdgeId> = edges.iter().filter(|e| !run.contains(e)).copied().collect();
    run.extend(rest);
    Some((from, run))
}

/// The samples a rails gate takes along each rail edge.
const RAIL_SAMPLES: usize = 32;

/// A variable round's rails gate ([`crate::law`]) on `body`, `rounds` the faces the round
/// made: each edge between one of them and a face it did not make, sampled, its samples away
/// from the path's ends measured against the law. Why it fails, or none. It measures the rail
/// edges there are and fails when no sample was taken at all; it does not prove that they
/// cover the whole path on both faces.
fn rails_unmet(
    body: &Brep,
    rounds: &BTreeSet<FaceId>,
    law: &crate::law::Law,
    rails: &crate::law::Rails,
) -> Option<String> {
    // (beyond the allowance, the miss, its share, the allowance)
    let mut worst: Option<(f64, f64, f64, f64)> = None;
    let mut taken = 0_usize;
    for e in body.edges() {
        let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        let made = faces.iter().filter(|f| rounds.contains(f)).count();
        if made == 0 || made == faces.len() {
            continue;
        }
        let allow = rails.tol + e.accuracy().map_or(0.0, |r| r.acc.length().mm());
        let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        for k in 0..RAIL_SAMPLES {
            let t = interval.min()
                + (k as f64 + 0.5) / RAIL_SAMPLES as f64 * (interval.max() - interval.min());
            let p = curve.point(t);
            let Some((miss, s)) = rails.miss(law, [p.x, p.y, p.z]) else {
                continue;
            };
            taken += 1;
            let over = miss.abs() - allow;
            if worst.is_none_or(|w| over > w.0) {
                worst = Some((over, miss, s, allow));
            }
        }
    }
    match worst {
        None => Some("rails: no rail sample (no edge between the round and its faces)".to_string()),
        Some((over, miss, s, allow)) if over > 0.0 => Some(format!(
            "rails off the law by {miss:.3e} mm at share {s:.4} (allowed {allow:.1e}, {taken} samples)"
        )),
        Some(_) => None,
    }
}

/// The faces of `body` next to each face, across its edges.
fn neighbours(body: &Brep) -> BTreeMap<FaceId, BTreeSet<FaceId>> {
    let mut out: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    for e in body.edges() {
        let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        for &a in &faces {
            for &b in &faces {
                if a != b {
                    out.entry(a).or_default().insert(b);
                }
            }
        }
    }
    out
}

/// The origins of a face a blend made (PF5977): the faces it joins. A face of the result
/// that carries no origin (a round's, a chamfer's) takes, for each blended edge of `input`,
/// the origins of that edge's two faces where it lies next to a face carrying each (the two
/// faces the edge's blend joins, kept or cut back); next to no such pair, those of each pair
/// one of whose faces it lies next to (a round that took the whole of a face). A corner patch
/// between blends only, next to no face of a pair, keeps none. The pin's side applies the same rule, so both pick alike: a later
/// `between` reaches the edges a blend face carries on (a hole's rim over an earlier round).
fn joined_origins(
    input: &Brep,
    input_tags: &BTreeMap<FaceId, Tags>,
    blended: &[EdgeId],
    out: &Brep,
    tags: &mut BTreeMap<FaceId, Tags>,
) {
    let mut pairs: Vec<(&Tags, &Tags)> = Vec::new();
    for &e in blended {
        let Some(edge) = input.edge(e) else { continue };
        let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        if let [a, b] = faces.as_slice()
            && let (Some(ta), Some(tb)) = (input_tags.get(a), input_tags.get(b))
        {
            pairs.push((ta, tb));
        }
    }
    let next = neighbours(out);
    let mut made = Vec::new();
    for f in out.faces() {
        let id = f.id();
        if tags.get(&id).is_some_and(|t| !t.is_empty()) {
            continue;
        }
        let near: Vec<&Tags> = next
            .get(&id)
            .into_iter()
            .flatten()
            .filter_map(|n| tags.get(n))
            .collect();
        let both = pairs
            .iter()
            .any(|(ta, tb)| near.contains(ta) && near.contains(tb));
        let mut joined = Tags::new();
        for (ta, tb) in &pairs {
            let (na, nb) = (near.contains(ta), near.contains(tb));
            if (na && nb) || (!both && (na || nb)) {
                joined.extend(ta.iter().copied());
                joined.extend(tb.iter().copied());
            }
        }
        if !joined.is_empty() {
            made.push((id, joined));
        }
    }
    tags.extend(made);
}

/// A surface's kind, as reports and the viewer's colours name it.
#[must_use]
pub fn surface_kind(s: &Surface) -> &'static str {
    match s {
        Surface::Plane(_) => "plane",
        Surface::Cylinder(_) => "cylinder",
        Surface::Cone(_) => "cone",
        Surface::Sphere(_) => "sphere",
        Surface::Torus(_) => "torus",
        Surface::Nurbs(_) => "nurbs",
        Surface::Procedural(_) => "procedural",
        _ => "other",
    }
}

/// A body's faces by surface kind.
#[must_use]
pub fn surfaces(body: &Brep) -> BTreeMap<String, usize> {
    let mut out = BTreeMap::new();
    for f in body.faces() {
        *out.entry(surface_kind(f.surface()).to_string())
            .or_default() += 1;
    }
    out
}

/// A body's face, edge and vertex counts.
#[must_use]
pub fn counts(body: &Brep) -> [usize; 3] {
    [
        body.faces().len(),
        body.edges().len(),
        body.vertices().len(),
    ]
}

/// A body's volume and its estimated error, where it can be measured.
fn volume(body: &Brep, scratch: &mut Scratch, stop: &Stop) -> Option<(f64, f64)> {
    let acc = RelAccuracy::new(VOLUME_ACCURACY).ok()?;
    let e = scx_mass::volume(body, acc, scratch, &mut Budget::unlimited(), stop).ok()?;
    Some((e.value, e.error))
}

/// Why a body's measured volume does not meet `want` within `tol`, its measure's own error
/// counted against it.
fn volume_unmet(got: Option<(f64, f64)>, want: f64, tol: f64) -> Option<String> {
    match got {
        None => Some(format!("volume not measured, expected {want} within {tol}")),
        Some((v, error)) if (v - want).abs() + error <= tol => None,
        Some((v, _)) => Some(format!("volume {v:.6}, expected {want} within {tol}")),
    }
}

/// The nodes a mode must build: the shown one and every expectation's, with their operands.
fn needed(case: &Case) -> BTreeSet<usize> {
    let mut todo: Vec<usize> = case.expected().chain(case.shown()).collect();
    let mut out = BTreeSet::new();
    while let Some(n) = todo.pop() {
        if !out.insert(n) {
            continue;
        }
        match case.nodes.get(n) {
            Some(Node::Boolean { a, b, .. }) => todo.extend([*a, *b]),
            Some(Node::Trim { body, tool, .. } | Node::Split { body, tool, .. }) => {
                todo.extend([*body, *tool]);
            }
            Some(Node::Blend { body, .. }) => todo.push(*body),
            Some(Node::Turned(t)) => todo.push(t.body),
            Some(Node::Moved(m)) => todo.push(m.body),
            Some(Node::Bodies(all) | Node::Stitched(all)) => todo.extend(all),
            Some(Node::Thickened(t)) => todo.push(t.body),
            Some(Node::Raised(r)) => todo.push(r.body),
            Some(Node::Shell(s)) => todo.push(s.body),
            Some(Node::Draft(d)) => todo.push(d.body),
            Some(Node::Pushed(p)) => todo.push(p.body),
            _ => {}
        }
    }
    out
}

/// `m`'s body converted to its NURBS form by scx's own conversion ([`scx_bodyq::nurbs_twin`],
/// [`crate::nurbs`]): the twin keeps every id, so the faces' origins still hold.
///
/// # Errors
///
/// The twin's refusal, by its text.
fn to_nurbs(m: &Made, node: usize) -> Result<(Made, Converted), String> {
    let twin = scx_bodyq::nurbs_twin(&m.body, &[]).map_err(|e| e.to_string())?;
    let mut c = Converted {
        node,
        faces: twin.body.faces().len(),
        exact: twin.rewritten.len(),
        edges: twin.body.edges().len(),
        ..Converted::default()
    };
    for (f, why) in &twin.kept {
        match why {
            scx_bodyq::Kept::Nurbs => c.already += 1,
            scx_bodyq::Kept::Asked => c.inexact.push((f.to_string(), "kept".to_string())),
            scx_bodyq::Kept::Inexact => c.inexact.push((
                f.to_string(),
                "kept: a procedural surface with no exact NURBS net".to_string(),
            )),
            scx_bodyq::Kept::NoBox => c.inexact.push((
                f.to_string(),
                "kept: the face has no bounded uv box".to_string(),
            )),
        }
    }
    // scx's twin rewrites surfaces only: the edges keep their curves
    c.curves_left = twin
        .body
        .edges()
        .filter(|e| {
            !matches!(
                &e.geometry().shape,
                scx_brep::EdgeShape::Curve {
                    curve: scx_curve::Curve::Nurbs(_),
                    ..
                } | scx_brep::EdgeShape::Collapsed
            )
        })
        .count();
    let made = Made {
        body: twin.body,
        tags: m.tags.clone(),
        owed: m.owed.clone(),
        warnings: m.warnings.clone(),
        rounds: m.rounds.clone(),
        set_back: m.set_back.clone(),
    };
    Ok((made, c))
}

/// Every node `case` needs, built under `mode` in one context, the work polling `stop` (a
/// stopped node is not made). With the NURBS switch on ([`Case::nurbs`]) the final
/// operation's inputs are converted just before it ([`to_nurbs`]) and the conversion
/// reported; the inputs' own nodes keep their bodies as built (their expectations are judged
/// on them).
fn build_all(
    case: &Case,
    mode: Mode,
    policy: SpatialPolicy,
    scratch: &mut Scratch,
    stop: &Stop,
) -> (Built, Option<Conversion>) {
    let doc = scx_brep::Document::default();
    let settings = Settings::new().with_proofs(mode.proofs());
    // the NURBS twin's final operation runs with geometry promotion disabled (PF6194), so it
    // takes the NURBS routes rather than proving its converted faces analytic again
    let twin = settings.with_geometry_promotion_disabled(true);
    let need = needed(case);
    let last = case.nurbs().then(|| case.final_operation()).flatten();
    let mut conversion = None;
    let mut built: Built = Vec::new();
    for i in 0..case.nodes.len() {
        let r = need.contains(&i).then(|| match &last {
            Some((n, inputs)) if *n == i => {
                let mut cx = Cx::new(&doc, &twin, scratch, stop, &NoTrace);
                let (r, c) = build_converted(case, i, inputs, &mut built, policy, &mut cx);
                conversion = Some(c);
                r
            }
            _ => build(
                case,
                i,
                &built,
                policy,
                &mut Cx::new(&doc, &settings, scratch, stop, &NoTrace),
            ),
        });
        built.push(r);
    }
    (built, conversion)
}

/// The final operation `i` built on its `inputs` converted to NURBS ([`to_nurbs`]), the
/// inputs' own bodies put back after; a conversion that fails leaves the operation not made
/// (`lab_nurbs_unconverted`).
fn build_converted(
    case: &Case,
    i: usize,
    inputs: &[usize],
    built: &mut Built,
    policy: SpatialPolicy,
    cx: &mut Cx<'_>,
) -> (Result<Made, NotMade>, Conversion) {
    let mut c = Conversion {
        node: i,
        promotion: cx.promotes(),
        ..Conversion::default()
    };
    let mut kept = Vec::new();
    for &j in inputs {
        let Some(Some(Ok(m))) = built.get(j) else {
            // an input not made: the operation reports it as it would without the switch
            continue;
        };
        match to_nurbs(m, j) {
            Ok((twin, report)) => {
                c.inputs.push(report);
                if let Some(slot) = built.get_mut(j) {
                    kept.push((j, slot.replace(Ok(twin))));
                }
            }
            Err(e) => {
                c.error = Some(format!("node {j}: {e}"));
                break;
            }
        }
    }
    let r = if c.error.is_some() {
        Err(lab_refusal(i, "lab_nurbs_unconverted"))
    } else {
        build(case, i, built, policy, cx)
    };
    for (j, own) in kept {
        if let Some(slot) = built.get_mut(j) {
            *slot = own;
        }
    }
    (r, c)
}

/// The shown shape's body built under `mode`: what a pinned case records and compares.
///
/// # Errors
///
/// The first shape not made.
pub fn shown_body(case: &Case, mode: Mode) -> Result<Brep, NotMade> {
    shown_body_until(case, mode, &Stop::new())
}

/// [`shown_body`], the build polling `stop` through the kernel's own checks: once it is set
/// the build ends early, the shape not made. The viewer's builds while a parameter is dragged
/// (row PF5901): a build for a value already passed is cancelled this way.
///
/// # Errors
///
/// The first shape not made (a stopped build: the node it stopped in).
pub fn shown_body_until(case: &Case, mode: Mode, stop: &Stop) -> Result<Brep, NotMade> {
    shown_made_until(case, mode, stop).map(|(body, _)| body)
}

/// [`shown_body_until`] with each face's origins: the case's primitives (node indices) it
/// descends from, as blend selections read them (a piece keeps its parent's, a merge takes
/// all); a face made by an operation (a blend's) has none. The viewer's details name them
/// (row PF5985).
///
/// # Errors
///
/// As [`shown_body_until`].
pub fn shown_made_until(
    case: &Case,
    mode: Mode,
    stop: &Stop,
) -> Result<(Brep, BTreeMap<FaceId, BTreeSet<usize>>), NotMade> {
    let shown = case.shown().ok_or_else(|| lab_refusal(0, "lab_no_shape"))?;
    let (mut built, _) = build_all(
        case,
        mode,
        SpatialPolicy::LegacyOnly,
        &mut Scratch::new(),
        stop,
    );
    if let Some(Some(Err(e))) = built.iter().find(|b| matches!(b, Some(Err(_)))) {
        return Err(e.clone());
    }
    match built.get_mut(shown).and_then(Option::take) {
        Some(Ok(m)) => {
            let tags = m
                .tags
                .into_iter()
                .map(|(f, o)| (f, o.into_iter().map(|o| o.node).collect()))
                .collect();
            Ok((m.body, tags))
        }
        Some(Err(e)) => Err(e),
        None => Err(lab_refusal(shown, "lab_operand_unbuilt")),
    }
}

/// Builds `case` under `mode` and reports on it.
#[must_use]
pub fn run_mode(case: &Case, mode: Mode) -> ModeReport {
    run_mode_body(case, mode).0
}

/// [`run_mode`], with the shown body where it was made: one build for both, so a caller
/// that shows the body (the viewer) need not build it again with [`shown_body`].
///
/// The body is `None` whenever the report is not made (`report.not_made`), even where the
/// shown shape itself was built and only another needed shape (an expectation's) failed; an
/// unmet expectation still returns the body. To draw what did build, build the shown shape
/// alone ([`shown_body`] of the case with its expectations cleared).
#[must_use]
pub fn run_mode_body(case: &Case, mode: Mode) -> (ModeReport, Option<Brep>) {
    run_mode_check(case, mode, Scope::Full, &Stop::new())
}

/// [`run_mode_body`], its check asked at `scope` and the work polling `stop`. The viewer
/// checks each edit at [`Scope::Feature`] (D77: everything but the face pairs) and asks
/// [`Scope::Full`] on a button; the sweep and the pin comparison ask [`Scope::Full`]. Once
/// `stop` is set the report is incomplete (the build, the check or the volume ends
/// `stopped`): a caller that sets it drops the report.
#[must_use]
pub fn run_mode_check(
    case: &Case,
    mode: Mode,
    scope: Scope,
    stop: &Stop,
) -> (ModeReport, Option<Brep>) {
    let (report, body, _) = run_mode_timed(case, mode, scope, stop, &|| 0.0);
    (report, body)
}

/// How long each part of a mode's run took, in the seconds of the caller's clock (row
/// PF5877): for display only, never part of a report.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Timing {
    /// The nodes built.
    pub build: f64,
    /// The shown body's counts, surface kinds, volume and area.
    pub measure: f64,
    /// The shown body's check at the run's scope and the expectations' checks and counts.
    pub check: f64,
}

/// [`run_mode_check`], its parts timed by `clock` (seconds from any origin, read four times):
/// the lab's own runs pass none (time never reaches a result), a viewer or the pin comparison
/// one that reads the wall clock.
#[must_use]
pub fn run_mode_timed(
    case: &Case,
    mode: Mode,
    scope: Scope,
    stop: &Stop,
    clock: &dyn Fn() -> f64,
) -> (ModeReport, Option<Brep>, Timing) {
    Build::new(case, mode, stop, clock).report(case, scope, stop, clock)
}

/// [`run_mode_timed`] executing blend nodes under an explicit [`SpatialPolicy`]
/// (`LegacyOnly`, `AutoTwoGear`, or `Tier3First`).
#[must_use]
pub fn run_mode_timed_with_policy(
    case: &Case,
    mode: Mode,
    policy: SpatialPolicy,
    scope: Scope,
    stop: &Stop,
    clock: &dyn Fn() -> f64,
) -> (ModeReport, Option<Brep>, Timing) {
    Build::new_with_policy(case, mode, policy, stop, clock).report(case, scope, stop, clock)
}

/// A case's nodes built under one mode, once (lab-one-build-1, Brett 12-20): the viewer shows
/// the shown body from it at once ([`Build::shown`]), then reports on the same build at any
/// scope ([`Build::report`]: Feature after each edit, Full on the button), and the pin
/// comparison takes that report and body rather than building again. [`run_mode_timed`] is
/// the two in a row, so a report made this way is the one it gives.
pub struct Build {
    mode: Mode,
    built: Built,
    conversion: Option<Conversion>,
    /// The build's scratch, kept for the reports: their work is charged on top of the build's,
    /// as one run charges it (a memo hit charges as the recompute, so a second report's work
    /// is the first's).
    scratch: Scratch,
    /// The build's seconds on the caller's clock.
    seconds: f64,
    /// The work the build charged.
    charged: u64,
}

impl std::fmt::Debug for Build {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Build")
            .field("mode", &self.mode)
            .field("nodes", &self.built.len())
            .field("seconds", &self.seconds)
            .finish_non_exhaustive()
    }
}

/// The builds ([`Build::new`]) this process has made: a test's count of how often a case was
/// built (the viewer builds scx once per input, its comparison none).
static BUILDS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// How many builds ([`Build::new`], and so [`run_mode_timed`]) this process has made.
#[must_use]
pub fn builds_made() -> u64 {
    BUILDS.load(std::sync::atomic::Ordering::Relaxed)
}

impl Build {
    /// Builds every node `case`'s shown shape and expectations need under `mode`, polling
    /// `stop`, timed by `clock`.
    #[must_use]
    pub fn new(case: &Case, mode: Mode, stop: &Stop, clock: &dyn Fn() -> f64) -> Self {
        Self::new_with_policy(case, mode, SpatialPolicy::LegacyOnly, stop, clock)
    }

    /// [`Build::new`] executing blend nodes under an explicit [`SpatialPolicy`].
    #[must_use]
    pub fn new_with_policy(
        case: &Case,
        mode: Mode,
        policy: SpatialPolicy,
        stop: &Stop,
        clock: &dyn Fn() -> f64,
    ) -> Self {
        BUILDS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let t0 = clock();
        let mut scratch = Scratch::new();
        let (built, conversion) = build_all(case, mode, policy, &mut scratch, stop);
        Self {
            mode,
            built,
            conversion,
            charged: scratch.charged(),
            scratch,
            seconds: clock() - t0,
        }
    }

    /// The mode it was built under.
    #[must_use]
    pub const fn mode(&self) -> Mode {
        self.mode
    }

    /// The build's seconds on the clock it was given.
    #[must_use]
    pub const fn seconds(&self) -> f64 {
        self.seconds
    }

    /// The shown shape's body and its faces' origins, as [`shown_made_until`] gives them for
    /// `case` with its expectations set aside: the first failure among the nodes the shown
    /// shape needs, else its body (an expectation's own failure does not hide it).
    ///
    /// # Errors
    ///
    /// The first shape the shown one needs that was not made.
    pub fn shown(
        &self,
        case: &Case,
    ) -> Result<(&Brep, BTreeMap<FaceId, BTreeSet<usize>>), NotMade> {
        let shown = case.shown().ok_or_else(|| lab_refusal(0, "lab_no_shape"))?;
        let mut alone = case.clone();
        alone.expects.clear();
        let need = needed(&alone);
        if let Some(Some(Err(e))) = self
            .built
            .iter()
            .enumerate()
            .filter(|(i, _)| need.contains(i))
            .map(|(_, b)| b)
            .find(|b| matches!(b, Some(Err(_))))
        {
            return Err(e.clone());
        }
        match self.built.get(shown) {
            Some(Some(Ok(m))) => {
                let tags = m
                    .tags
                    .iter()
                    .map(|(f, o)| (*f, o.iter().map(|o| o.node).collect()))
                    .collect();
                Ok((&m.body, tags))
            }
            Some(Some(Err(e))) => Err(e.clone()),
            _ => Err(lab_refusal(shown, "lab_operand_unbuilt")),
        }
    }

    /// The lab's report of `case` (the one built) at `scope`: the shown body's counts, kinds,
    /// volume and area, its check and the expectations', polling `stop`; with the shown body
    /// where the report is made, and the parts timed by `clock` (the build's own seconds as
    /// [`Timing::build`]).
    #[must_use]
    pub fn report(
        &mut self,
        case: &Case,
        scope: Scope,
        stop: &Stop,
        clock: &dyn Fn() -> f64,
    ) -> (ModeReport, Option<Brep>, Timing) {
        report_on(self, case, scope, stop, clock)
    }
}

fn report_on(
    b: &mut Build,
    case: &Case,
    scope: Scope,
    stop: &Stop,
    clock: &dyn Fn() -> f64,
) -> (ModeReport, Option<Brep>, Timing) {
    let mode = b.mode;
    let built = &b.built;
    let conversion = b.conversion.clone();
    let scratch = &mut b.scratch;
    // this report's own work on top of the build's, whatever reports ran before it
    let before = scratch.charged();
    let t1 = clock();
    let mut t2 = t1;
    let doc = scx_brep::Document::default();
    let settings = Settings::new().with_proofs(mode.proofs());
    let made = |j: usize| match built.get(j) {
        Some(Some(Ok(m))) => Some(m),
        _ => None,
    };
    let mut report = ModeReport {
        mode,
        outcome: Outcome {
            rank: 4,
            name: "clean".to_string(),
        },
        // The first failure among the nodes needed, by node order.
        not_made: built
            .iter()
            .find_map(|b| match b {
                Some(Err(e)) => Some(e.clone()),
                _ => None,
            })
            .or_else(|| {
                case.shown()
                    .is_none()
                    .then(|| lab_refusal(0, "lab_no_shape"))
            }),
        findings: Vec::new(),
        undecided: 0,
        volume: None,
        area: None,
        counts: None,
        surfaces: BTreeMap::new(),
        owed: built
            .iter()
            .flatten()
            .flatten()
            .flat_map(|m| m.owed.iter().cloned())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect(),
        warnings: built
            .iter()
            .flatten()
            .flatten()
            .flat_map(|m| m.warnings.iter().cloned())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect(),
        unmet: Vec::new(),
        smooth: None,
        work: 0,
        nurbs: None,
    };
    if let Some(c) = conversion {
        if !c.exact() {
            report.warnings.push(NURBS_INEXACT.to_string());
            report.warnings.sort();
            report.warnings.dedup();
        }
        report.nurbs = Some(c);
    }
    let mut checked: BTreeMap<usize, (Vec<String>, usize)> = BTreeMap::new();
    let mut check = |j: usize, scratch: &mut Scratch| -> Option<(Vec<String>, usize)> {
        if let Some(c) = checked.get(&j) {
            return Some(c.clone());
        }
        made(j)?;
        // bodies side by side are checked one by one: two that touch are no fault of either
        let own = [j];
        let mut c = (Vec::new(), 0);
        for &k in case.parts(j).unwrap_or(&own) {
            let m = made(k)?;
            let mut cx = Cx::new(&doc, &settings, scratch, stop, &NoTrace);
            match scx_check::check(&m.body, &mut cx, scope) {
                Ok(f) => {
                    c.0.extend(f.list.iter().map(finding_name));
                    c.1 += f.undecided.len();
                }
                Err(e) => c.0.push(format!("check_{}", e.name())),
            }
        }
        checked.insert(j, c.clone());
        Some(c)
    };
    if let Some(m) = case.shown().and_then(made) {
        report.counts = Some(counts(&m.body));
        report.surfaces = surfaces(&m.body);
        report.volume = volume(&m.body, scratch, stop);
        report.area = RelAccuracy::new(VOLUME_ACCURACY).ok().and_then(|acc| {
            scx_mass::area(&m.body, acc, scratch, &mut Budget::unlimited(), stop)
                .ok()
                .map(|e| (e.value, e.error))
        });
        t2 = clock();
        if let Some((f, u)) = case.shown().and_then(|s| check(s, scratch)) {
            report.findings = f;
            report.undecided = u;
        }
    }
    let mut invalid = !report.findings.is_empty() || report.undecided > 0;
    let mut contrary = false;
    for e in &case.expects {
        let n = e.node;
        let Some(m) = made(n) else { continue };
        if e.clean
            && let Some((f, u)) = check(n, scratch)
            && (!f.is_empty() || u > 0)
        {
            invalid = true;
            report.unmet.push(format!(
                "{n}: check found {} and left {u} undecided",
                f.join(" ")
            ));
        }
        let c = counts(&m.body);
        for (want, got, what) in [
            (e.faces, c[0], "faces"),
            (e.edges, c[1], "edges"),
            (e.vertices, c[2], "vertices"),
            (e.solids, m.body.lumps().count(), "solids"),
        ] {
            if let Some(w) = want.filter(|w| *w != got) {
                report
                    .unmet
                    .push(format!("{n}: {got} {what}, expected {w}"));
            }
        }
        if let Some((want, tol)) = e.volume {
            let got = if case.shown() == Some(n) {
                report.volume
            } else {
                volume(&m.body, scratch, stop)
            };
            if let Some(why) = volume_unmet(got, want, tol) {
                report.unmet.push(format!("{n}: {why}"));
            }
        }
        if let Some(a) = &e.apart
            && let Some(other) = made(a.to)
        {
            let seen = crate::apart::seen(&m.body, &other.body, &a.stand, stop);
            contrary |= crate::apart::contrary(&a.stand, &seen);
            if let Some(why) = crate::apart::unmet(&a.stand, &seen) {
                report.unmet.push(format!("{n} and {}: {why}", a.to));
            }
        }
        if let Some(why) = e.seams.and_then(|w| seams::unmet(&m.body, w, stop)) {
            report.unmet.push(format!("{n}: {why}"));
        }
        if let Some(rails) = &e.rails
            && let Some(Node::Blend { law: Some(law), .. }) = case.nodes.get(n)
            && let Some(why) = rails_unmet(&m.body, &m.rounds, law, rails)
        {
            report.unmet.push(format!("{n}: {why}"));
        }
        if let Some(s) = &e.smooth {
            let input = match case.nodes.get(n) {
                Some(Node::Blend { body, .. }) => made(*body),
                _ => None,
            };
            let unmet = smooth::unmet(case, n, input, m, s, stop);
            if case.shown() == Some(n) {
                report.smooth = Some(unmet.is_empty() && report.smooth != Some(false));
            }
            report
                .unmet
                .extend(unmet.into_iter().map(|w| format!("{n}: {w}")));
        }
    }
    let t3 = clock();
    report.work = b.charged + (scratch.charged() - before);
    report.outcome = if let Some(n) = &report.not_made {
        Outcome {
            rank: 0,
            name: n.name.clone(),
        }
    } else if invalid {
        Outcome {
            rank: 1,
            name: "invalid".to_string(),
        }
    } else if !report.unmet.is_empty() {
        Outcome {
            rank: 2,
            name: if contrary {
                crate::apart::CONTRARY
            } else {
                "differs"
            }
            .to_string(),
        }
    } else if !report.owed.is_empty() || !report.warnings.is_empty() {
        Outcome {
            rank: 3,
            name: "warned".to_string(),
        }
    } else {
        Outcome {
            rank: 4,
            name: "clean".to_string(),
        }
    };
    let body = case
        .shown()
        .and_then(made)
        .map(|m| m.body.clone())
        .filter(|_| report.not_made.is_none());
    let timing = Timing {
        build: b.seconds,
        measure: t2 - t1,
        check: t3 - t2,
    };
    (report, body, timing)
}

/// A finding's kind: its variant's name.
fn finding_name(f: &scx_check::Finding) -> String {
    variant_name(&format!("{f:?}"))
}

/// How every mode compares with the first (module docs).
fn agreement(runs: &[(ModeReport, Option<Brep>)]) -> Agreement {
    let Some((first, first_body)) = runs.first() else {
        return Agreement {
            outcomes: true,
            ..Agreement::default()
        };
    };
    let rest = runs.get(1..).unwrap_or(&[]);
    let outcomes = rest.iter().all(|(m, _)| standing(m) == standing(first));
    let mut bodies = None;
    for (_, b) in rest {
        let v = match (first_body, b) {
            (Some(x), Some(y)) => {
                compare(x, y, Allowance::NONE).map_or(Verdict::Inconclusive, |c| c.verdict)
            }
            _ => continue,
        };
        // the least: fails below inconclusive below holds
        bodies = Some(match (bodies, v) {
            (Some(Verdict::Fails), _) | (_, Verdict::Fails) => Verdict::Fails,
            (Some(Verdict::Inconclusive), _) | (_, Verdict::Inconclusive) => Verdict::Inconclusive,
            _ => Verdict::Holds,
        });
    }
    let volume_gap = rest
        .iter()
        .filter_map(|(m, _)| Some((m.volume?.0 - first.volume?.0).abs()))
        .reduce(f64::max);
    Agreement {
        outcomes,
        bodies,
        volume_gap,
    }
}

/// Builds `case` under each of `modes`.
#[must_use]
pub fn run(case: &Case, modes: &[Mode]) -> PointReport {
    let runs: Vec<(ModeReport, Option<Brep>)> =
        modes.iter().map(|&m| run_mode_body(case, m)).collect();
    let agreement = agreement(&runs);
    PointReport {
        case: case.clone(),
        modes: runs.into_iter().map(|(m, _)| m).collect(),
        agreement,
    }
}

#[cfg(test)]
mod tests {
    use super::{Agreement, ModeReport, NotMade, Outcome, Vec3, agreement, chains_of};
    use crate::pin::Verdict;
    use crate::run::Mode;
    use scx_brep::{EdgeId, Entity, FaceId};
    use std::collections::BTreeMap;

    /// PF8126: two edges that run on into each other at a vertex are one chain while they are
    /// the only two of the round there. A third edge ends the chains, also one with no tangent
    /// at that end.
    #[test]
    fn a_third_end_with_no_tangent_still_ends_the_chains() {
        let x = |s: f64| Some(Vec3::new(s, 0.0, 0.0));
        // 0 to 1 and 1 to 2, straight on through vertex 1
        let first = vec![(0, x(1.0)), (1, x(-1.0))];
        let next = vec![(1, x(1.0)), (2, x(-1.0))];
        let third = |d| vec![(1, d), (3, Some(Vec3::new(0.0, -1.0, 0.0)))];
        let apart = vec![vec![0], vec![1], vec![2]];
        assert_eq!(chains_of(&[first.clone(), next.clone()]), [[0, 1]]);
        for d in [None, Some(Vec3::new(0.0, 1.0, 0.0))] {
            assert_eq!(
                chains_of(&[first.clone(), next.clone(), third(d)]),
                apart,
                "{d:?}"
            );
        }
    }

    fn report(mode: Mode, rank: u8, owed: &[&str], warnings: &[&str]) -> ModeReport {
        ModeReport {
            mode,
            outcome: Outcome {
                rank,
                name: String::new(),
            },
            not_made: None,
            findings: Vec::new(),
            undecided: 0,
            volume: None,
            area: None,
            counts: None,
            surfaces: BTreeMap::new(),
            owed: owed.iter().map(|s| (*s).to_string()).collect(),
            warnings: warnings.iter().map(|s| (*s).to_string()).collect(),
            unmet: Vec::new(),
            smooth: None,
            work: 0,
            nurbs: None,
        }
    }

    fn outcomes(a: ModeReport, b: ModeReport) -> bool {
        let Agreement {
            outcomes, bodies, ..
        } = agreement(&[(a, None), (b, None)]);
        assert_eq!(bodies, None::<Verdict>);
        outcomes
    }

    #[test]
    fn sampling_debt_alone_counts_as_clean() {
        let clean = || report(Mode::Prove, 4, &[], &[]);
        assert!(outcomes(
            clean(),
            report(Mode::Sample, 3, &["MarchCert"], &[])
        ));
        // any other warning is a different outcome
        assert!(!outcomes(
            clean(),
            report(Mode::Sample, 3, &[], &["FeatureRemoved"])
        ));
        assert!(!outcomes(
            clean(),
            report(Mode::Sample, 3, &["MarchCert"], &["PickNotHonoured"])
        ));
    }

    #[test]
    fn refusals_agree_only_by_kind_and_name() {
        let marked = |mode, node, kind: &str, name: &str, entities: &[(usize, Entity)]| {
            let mut r = report(mode, 0, &[], &[]);
            r.not_made = Some(NotMade {
                node,
                kind: kind.to_string(),
                name: name.to_string(),
                entities: entities.to_vec(),
            });
            r
        };
        let refused = |mode, kind: &str, name: &str| marked(mode, 3, kind, name, &[]);
        // the entities marked do not decide agreement: different, missing or reordered
        let (e, f) = (
            (2, Entity::Edge(EdgeId::from_raw(17))),
            (2, Entity::Face(FaceId::from_raw(0))),
        );
        for (x, y) in [
            (vec![e], vec![f]),
            (vec![e, f], vec![]),
            (vec![e, f], vec![f, e]),
        ] {
            assert!(outcomes(
                marked(Mode::Prove, 3, "refused", "blend_trim", &x),
                marked(Mode::Sample, 3, "refused", "blend_trim", &y)
            ));
        }
        // the node does
        assert!(!outcomes(
            marked(Mode::Prove, 3, "refused", "blend_trim", &[e]),
            marked(Mode::Sample, 2, "refused", "blend_trim", &[e])
        ));
        assert!(outcomes(
            refused(Mode::Prove, "refused", "blend_trim"),
            refused(Mode::Sample, "refused", "blend_trim")
        ));
        assert!(!outcomes(
            refused(Mode::Prove, "refused", "blend_trim"),
            refused(Mode::Sample, "refused", "NotMirror")
        ));
        assert!(!outcomes(
            refused(Mode::Prove, "refused", "blend_trim"),
            refused(Mode::Sample, "failed", "blend_trim")
        ));
    }
}
