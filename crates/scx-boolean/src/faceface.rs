// Written for solidcorex. Apache-2.0.
//! Stage 4: face against face (72 §5.4 stage 3; BO2, 72 §14.24).
//!
//! For each face pair of stage 1, [`analytic::intersect`] gives where the two surfaces meet
//! over the faces' uv boxes: curve pieces and isolated points, a coincident overlap, or
//! nothing. Nothing here searches: an answer without a closed form is
//! [`BooleanUnsupported::SsiPair`], never a grid or a marcher, unless the two faces are
//! proved apart (an enclosure of each surface's distance over boxes holding both faces,
//! bisected a bounded number of times): such a pair has nothing to answer and is dropped.
//!
//! - **Curves.** Each piece is cut at the merged points of stage 3 that pass through both
//!   faces (an edge or vertex of the face, or the face itself) and lie on the curve, found
//!   by the curve's inversion. Between two cuts the curve crosses neither face's boundary
//!   where it is inside the other face, so one place decides each sub-span: it is kept as a
//!   [`Section`] when its sample lies inside both faces, dropped when outside either, and
//!   dropped as well when it runs along a boundary edge of either face: that stretch is an
//!   operand edge lying on the other face, a [`Lying`] piece. A sample near a boundary that
//!   decides nothing is refined by halving, at most [`REFINE`] levels, then it is
//!   [`BooleanDefect::UndecidedSpan`].
//!   Where stage 2 read that edge as crossing the face at a small angle, with no span, the
//!   edge's stretch between the piece's ends is the lying piece ([`stretch`]).
//! - **Edges on faces.** The spans of stage 2 (an edge within coincidence of the other
//!   operand's surface over the surface's uv box) are cut the same way, at the merged points
//!   on the edge, and each sub-span is kept as a [`Lying`] piece when inside the face or
//!   along one of its boundary edges (`along`), dropped when outside it.
//! - **Coincident faces** (SS4). The overlap's pieces as `analytic::intersect` gives them,
//!   without the pieces of no width (patches that only touch along a line), and whether the
//!   two faces' normals agree: the same-or-opposite rule BO4 classifies by. The region the
//!   faces share is bounded by their [`Lying`] pieces; the overlap is of their uv boxes.
//! - **Touch points.** An isolated point of the answer on both faces and inside at least
//!   one is a [`Touch`], the merged point there named when there is one (BO7's). A point
//!   on both boundaries is where their edges meet: stage 3 has it.
//!
//! Every kept piece ends at merged points, by index into the stage-3 list, except a closed
//! curve no merged point lies on, which is kept whole. A kept piece with an end at no merged
//! point is a defect: a face's region reaches its uv box only along its boundary, and every
//! place the boundary crosses the other face is a stage-2 contact.

use core::f64::consts::{PI, TAU};
use std::borrow::Cow;
use std::cell::OnceCell;
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, Mutex, OnceLock, PoisonError};

use scx_algo::box_tree::BoxTree;
use scx_algo::geom::line::segment_point_distance;
use scx_brep::{Edge, EdgeId, EdgeShape, Face, FaceId, Use, UseGeom, UvSide, VertexId};
use scx_curve::circle_gap::circle_on_arc;
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::certified::gamma;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::invert::Inversion;
use scx_num::tol::coincidence_reach_3d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_ssi::SsiError;
use scx_ssi::analytic::{self, Contact, Intersection, IntersectionCurve, Overlap};
use scx_ssi::general::{
    self, Certificate, CurveBound, Definitions, End, Ends, NodeKind, OnSurface, SharedRegion,
    Taken, Traced, refit,
};
use scx_surface::{
    Aim, Closed, GapError, Short, Surface, SurfaceKind, curve_surface_gap, one_period, read_as,
};

use crate::boolean::Interference;
use crate::contact::{On, Span, Touched};
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::geom::{
    EdgeFoot, Operands, Side, accuracy_near, edge_foot, face_foot, recorded, surface_foot,
};
use crate::imprint::unbounded;
use crate::points::Point;
use crate::reading::{Answer, Touching};

/// The most halvings a sub-span's sample is refined by: `2^REFINE - 1` samples at most.
pub(crate) const REFINE: u32 = 3;

/// How many periods away from an edge's interval a span on a closed edge is looked for.
const PERIODS: i32 = 2;

/// A closed conic's span is a whole turn when this long: the closed forms give `[0, 2 pi]`.
const FULL_TURN: f64 = TAU - 1e-9;

/// A kept piece of an intersection curve: inside both faces, a new edge for BO3.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Section {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// The curve, an exact kind; it runs along `n_a x n_b`.
    pub(crate) curve: Curve,
    /// The curve's parameters over the piece (a closed conic's may pass `2 pi`).
    pub(crate) t: Extent1d,
    /// How the surfaces meet along it.
    pub(crate) contact: Contact,
    /// The merged points at the start and the end, by index into the merged points (stage
    /// 3's, then the branch points stage 4 adds); `None`
    /// for a closed curve no merged point lies on, kept whole.
    pub(crate) ends: Option<[usize; 2]>,
    /// The curve's pcurve on `a`'s face's surface, then on `b`'s, on the curve's own
    /// parameter, where the general intersector traced and certified one that still holds
    /// after the joins and turns of this stage (`BO23c`): stage 5 writes it where the surface
    /// has no exact pcurve, in place of a fit. `None` for the closed forms' curves (whose
    /// pcurves are exact) and for a side whose pcurve jumps (a seam crossed).
    pub(crate) pcurves: [Option<Curve2>; 2],
    /// What the general intersector's certificate states of the curve (`QK3c`): carried to
    /// the edge as its recorded accuracy and to the uses as their bounds. `None` for the
    /// closed forms' curves, which are exact but for `near`.
    pub(crate) stated: Option<Stated>,
    /// Each side's pcurve gap where a closed form gave the pcurve with its curve
    /// ([`scx_ssi::analytic::GivenPcurve::gap`]): the use's bound, as `stated`'s is for a
    /// traced one. `None` elsewhere.
    pub(crate) gaps: [Option<Length>; 2],
    /// How far the section may stand from a closed form's curve where that is an exact pair's
    /// answer to a near one ([`IntersectionCurve::near`]): the edge's recorded accuracy. Zero
    /// for every other curve.
    pub(crate) near: Length,
    /// The record of a curve taken by the pin's sampled span test (BO40): its sampled
    /// deviation, [`Basis::Sampled`] owing what the test names (`Owed::TracedSpan`, or
    /// `Owed::TangentContact` where the surfaces touch on it, `PT13f`); `None` for a certified or
    /// closed-form curve. Stage 5 writes it as the section's edge's accuracy, in place of what
    /// `stated` would give.
    pub(crate) sampled: Option<Arc<Recorded>>,
}

/// A branch the pin's sampled span test took ([`Taken`]): its sampled deviation, checked to
/// be an accuracy (finite, at least 0), and the proof its record owes. A deviation that is
/// not one has no record to give, and never a zero (exact) claim in its place: the branch is
/// refused as one the samples did not pass ([`Measured::of`], PF1570).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Measured {
    acc: Accuracy,
    owed: Owed,
}

impl Measured {
    /// `t` as a record's accuracy and owed proof, or `None` where its deviation is NaN,
    /// infinite or negative.
    fn of(t: Taken) -> Option<Self> {
        let Taken { dev, owed } = t;
        Some(Self {
            acc: Accuracy::new(Length::from_mm(dev))?,
            owed,
        })
    }

    /// The deviation, in mm.
    fn mm(self) -> f64 {
        self.acc.length().mm()
    }

    /// The deviation of the curve moved by at most `d` mm: grown by `d` (rounded up).
    fn grown(self, d: f64) -> Self {
        if d == 0.0 {
            return self;
        }
        let acc = Accuracy::new(Length::from_mm(scx_num::interval::round_up(self.mm() + d)))
            .unwrap_or(self.acc);
        Self { acc, ..self }
    }
}

/// The refusal of a traced branch the samples did not pass, at its start.
fn uncertified(curve: &NurbsCurve<3>) -> SsiError {
    let d = curve.domain();
    let at = curve
        .point(d.min(), Approach::Above)
        .map_or(Point3::ORIGIN, |[x, y, z]| Point3::new(x, y, z));
    SsiError::Uncertified { at }
}

/// The record of a branch the sampled span test took.
fn sampled_record(m: Measured) -> Arc<Recorded> {
    Arc::new(Recorded {
        acc: m.acc,
        basis: Basis::Sampled { owed: m.owed },
    })
}

/// What a traced branch's certificate (73 §4.8) states, in mm, carried from the
/// intersector to the edge and its uses (`QK3c`): what holds of the 3D curve, and each side's traced pcurve within `on_surface` of the curve
/// on its surface (0 for the surface's chart inverse, whose gap the chart's own rule
/// bounds from the curve's distance from it, [`scx_brep::chart_gap`]). Joined arcs state the larger
/// of each ([`CurveBound::join`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Stated {
    /// The 3D curve's bound: of the intersection, or of each surface along a contact.
    pub(crate) curve: CurveBound,
    /// Each traced pcurve's residual on its surface, at most: the first surface's, then
    /// the second's.
    pub(crate) on_surface: [f64; 2],
    /// A crossing's distance from the faces' own surfaces' crossing, where the sides were
    /// read through nets ([`Certificate::definitions`], row PF2656).
    pub(crate) definitions: Option<f64>,
}

impl Stated {
    /// The certificate's bounds.
    fn of(c: &Certificate) -> Self {
        Self {
            curve: c.curve,
            on_surface: c.on_surface.map(|o| match o {
                OnSurface::Within(w) => w.mm(),
                OnSurface::Exact => 0.0,
            }),
            definitions: c.definitions.as_ref().map(|d| d.within.mm()),
        }
    }

    /// The larger of each bound: what a curve joined from two arcs states.
    fn max(self, o: Self) -> Self {
        let [a0, a1] = self.on_surface;
        let [b0, b1] = o.on_surface;
        Self {
            curve: self.curve.join(o.curve),
            on_surface: [a0.max(b0), a1.max(b1)],
            definitions: self.definitions.zip(o.definitions).map(|(x, y)| x.max(y)),
        }
    }

    /// The bounds of the curve moved by at most `d` (mm) anywhere, its pcurves left where
    /// they were: each grows by `d` (rounded up), the claim kept. The pcurves' residuals grow
    /// too: a point of the moved curve is within `d` of the curve's point at the same
    /// parameter, which was within the residual of the pcurve's image (PF2118's moved end
    /// control point, PF3055's shut and joined loops). Unchanged for `d` zero.
    fn moved(self, d: f64) -> Self {
        if d == 0.0 {
            return self;
        }
        let up = |x: f64| scx_num::interval::round_up(x + d);
        let l = |x: Length| Length::from_mm(up(x.mm()));
        Self {
            curve: match self.curve {
                CurveBound::ToIntersection(x) => CurveBound::ToIntersection(l(x)),
                CurveBound::ToSurfaces(x) => CurveBound::ToSurfaces(l(x)),
            },
            on_surface: self.on_surface.map(up),
            definitions: self.definitions.map(up),
        }
    }
}

/// An operand edge lying on a face of the other operand over a piece inside that face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Lying {
    /// The edge's side.
    pub(crate) side: Side,
    /// The edge.
    pub(crate) edge: EdgeId,
    /// The face, of the other side.
    pub(crate) face: FaceId,
    /// The edge's parameters over the piece.
    pub(crate) t: Extent1d,
    /// The face's boundary edge it runs along, when it does (collinear edges); `None`
    /// inside the face.
    pub(crate) along: Option<EdgeId>,
    /// The merged points at the piece's start and end.
    pub(crate) ends: [usize; 2],
}

/// Two faces on one surface, within coincidence, over pieces of their uv boxes' overlap.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Coincidence {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// Whether the faces' normals agree there (else they are opposite).
    pub(crate) same: bool,
    /// What the faces share, as the intersector gives it, the polygons of some width alone.
    pub(crate) shared: Vec<SharedRegion>,
    /// Where a face of the pair was read ([`crate::reading`]), the sum of both faces' proved
    /// distances from the surfaces read, in mm; 0 for surfaces compared as they are. A film
    /// between the two no thicker is the nets' own distance from what they were read as, not
    /// a solid ([`crate::guard`]).
    pub(crate) film: f64,
}

/// An isolated point where the surfaces touch, on both faces and inside one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Touch {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// The point.
    pub(crate) at: Point3,
    /// The merged point there, if any.
    pub(crate) point: Option<usize>,
}

/// What stage 4 found, each list in pair order (then the order of construction).
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct FaceFace {
    /// The kept curve pieces.
    pub(crate) sections: Vec<Section>,
    /// The operand edges lying on faces of the other, by side, edge, face, start.
    pub(crate) lying: Vec<Lying>,
    /// The coincident pairs.
    pub(crate) coincident: Vec<Coincidence>,
    /// The touch points.
    pub(crate) touches: Vec<Touch>,
    /// The touches of a union welded at the resolution in their place ([`crate::weld`]):
    /// each pair's sections are its weld's curve.
    pub(crate) welds: Vec<crate::weld::Weld>,
    /// The curved NURBS edges a sample or a contact was placed on through its foot, by
    /// side: what builds from them owes
    /// [`Owed::NurbsEdgeFoot`](scx_num::cert::Owed::NurbsEdgeFoot) (80 `BO23k` as built).
    pub(crate) feet: BTreeSet<(Side, EdgeId)>,
    /// The curved NURBS edges of [`FaceFace::feet`] a stretch of which lies on a face of the
    /// other side by the pin's coincident drop, sampled: what builds from them owes
    /// [`Owed::CoincidentRange`](scx_num::cert::Owed::CoincidentRange) (80 `BO23m`).
    pub(crate) ranged: BTreeSet<(Side, EdgeId)>,
    /// The boundary edges a piece was read as running along where the certificate
    /// ([`runs_along`]) did not close: the samples alone put it there, as the pin's midpoint
    /// face classification does, so what builds from them owes
    /// [`Owed::RunAlongSampled`](scx_num::cert::Owed::RunAlongSampled).
    pub(crate) runs: BTreeSet<(Side, EdgeId)>,
    /// The boundary edges a piece was proved to run along only by the pin's second try,
    /// within its end vertex's ball after the coincidence failed ([`RunProof::Retried`]): what
    /// builds from them owes [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry) (RD1).
    pub(crate) retried: BTreeSet<(Side, EdgeId)>,
    /// The boundary edges whose small-angle window ([`crossing_runs`]) was left undecided
    /// (the gap search's budget ran out or lost precision, or read a value that is not
    /// finite), so stage 2's reading of the crossing stood in its place: scx's own fallback
    /// (PF1223), so what builds from them owes
    /// [`Owed::ScxRetry`](scx_num::cert::Owed::ScxRetry).
    pub(crate) undecided: BTreeSet<(Side, EdgeId)>,
    /// The face pairs whose answer is sampled ([`general::intersect_sampled`]), with the proof
    /// it owes, in the pairs' order: the result owes it wherever it is built from the answer,
    /// which may be that the faces do not cross, so each pair is recorded even where no section
    /// of it is left (PF693).
    pub(crate) sampled: Vec<([FaceId; 2], Owed)>,
    /// The face pairs the general intersector traced with a procedural side read through its
    /// net ([`read_as`](scx_surface::read_as)), with each side's gap from its face's surface
    /// at the same uv ([`NetGap`]; 0 for a side read as itself). Stage 5 records a section
    /// against the faces' surfaces: where both gaps are certified bounds, a crossing by the
    /// certificate's [`definitions`](scx_ssi::general::Certificate::definitions) where every
    /// piece it meets has one, a contact and each pcurve with its side's gap added; any other
    /// section's edge is [`Basis::Sampled`](scx_num::cert::Basis::Sampled) owing
    /// [`Owed::NetGap`](scx_num::cert::Owed::NetGap), widened by the gaps' sampled shift of
    /// the crossing (row PF2656).
    pub(crate) nets: BTreeMap<[FaceId; 2], [NetGap; 2]>,
    /// The face pairs whose tangent contact pinched a wall between two voids, answered by
    /// their opened mouth instead (PF2786, [`crate::mouth`]): an edge of one lying on the
    /// other there lies inside the mouth and is no contact.
    pub(crate) opened: BTreeSet<[FaceId; 2]>,
    /// The face pairs at an exact line touch whose wall the mouth would open, kept at their
    /// tangent answer for the touch to be read (PF3057, [`crate::mouth::sole_links`]).
    pub(crate) touching: BTreeSet<[FaceId; 2]>,
    /// The slivers thinner than the resolution a traced section along a face's side stands in
    /// for, with the face pair it was traced on (PF3006, [`general::Strip`]): the build
    /// records each it leaves out as removed.
    pub(crate) strips: Vec<([FaceId; 2], general::Strip)>,
    /// Where an edge or a vertex of one side touches the inside of a face of the other at a
    /// merged point no pair's touch names ([`edge_touches`], PF3336): for the build alone to
    /// hold as a lone vertex in that face where both sides keep a piece there.
    pub(crate) edge_touches: Vec<Touch>,
}

impl FaceFace {
    /// `e` from a later stage, refused as [`BooleanUnsupported::Nurbs`] at the first of
    /// [`FaceFace::feet`] where it is a defect: imprint and the build do not yet read every
    /// point placed on a curved NURBS edge, so a failure after one is that edge's, as
    /// `BO23h` refuses a failed trace or loop bounded by a NURBS edge (80 `BO23k` as built).
    pub(crate) fn after_feet(&self, e: BooleanError) -> BooleanError {
        match (e, self.feet.first()) {
            (BooleanError::Defect(_), Some(&(side, edge))) => {
                crate::geom::nurbs_at(edge, side, crate::error::NurbsSite::AfterFoot)
            }
            // the work past a sampled range is not bounded by what the stages read of it:
            // the call is refused at that edge, as it was before the range answered
            (BooleanError::Exhausted { .. }, _) if !self.ranged.is_empty() => {
                self.ranged.first().map_or(e, |&(side, edge)| {
                    crate::geom::nurbs_at(edge, side, crate::error::NurbsSite::Ranged)
                })
            }
            (e, _) => e,
        }
    }
}

/// The touched faces of one side each vertex bounds, and each edge.
type Bounds = (
    BTreeMap<VertexId, Vec<FaceId>>,
    BTreeMap<EdgeId, Vec<FaceId>>,
);

/// Which merged points pass through which faces and edges, per side: read once, and the
/// points stage 4 adds as it makes them.
struct Index {
    /// The points through each face (its interior, an edge or a vertex of it), ascending.
    faces: [BTreeMap<FaceId, Vec<usize>>; 2],
    /// The points on each edge inside it, with the edge's parameter there.
    edges: [BTreeMap<EdgeId, Vec<(f64, usize)>>; 2],
    /// The point at each vertex.
    vertices: [BTreeMap<VertexId, usize>; 2],
    /// The touched faces each vertex and each edge bounds.
    bounds: [Bounds; 2],
    /// Each touched face's boundary edges with their boxes, in a tree.
    rims: [BTreeMap<FaceId, Rim>; 2],
    /// The curved NURBS edges a sample was placed on through its foot, by side
    /// ([`FaceFace::feet`]): gathered as the read-only stage tests place samples.
    feet: Mutex<BTreeSet<(Side, EdgeId)>>,
    /// The boundary edges a piece was read as running along by its samples alone
    /// ([`FaceFace::runs`]).
    runs: Mutex<BTreeSet<(Side, EdgeId)>>,
    /// The boundary edges a piece was proved along by the pin's retry
    /// ([`FaceFace::retried`]).
    retried: Mutex<BTreeSet<(Side, EdgeId)>>,
    /// The boundary edges whose small-angle window was left undecided
    /// ([`FaceFace::undecided`]).
    undecided: Mutex<BTreeSet<(Side, EdgeId)>>,
    /// The operands' capture distance ([`Operands::capture`]), read on first need.
    capture: OnceLock<f64>,
}

impl Index {
    /// Records `side`'s edge `e` as one a piece was read along by its samples alone
    /// ([`FaceFace::runs`]).
    fn owe_run(&self, side: Side, e: EdgeId) {
        self.runs
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .insert((side, e));
    }
}

/// A face's boundary edges with their boxes and accuracies (each derived once per edge),
/// in a box tree: a sample's boundary test reads only the edges whose box it is in.
struct Rim {
    edges: Vec<(EdgeId, Option<Accuracy>)>,
    tree: BoxTree<Extent3d>,
    /// The least accurate edge's accuracy: the tree query's reach.
    worst: Option<Accuracy>,
}

impl Rim {
    /// The boundary edges whose box holds `p` within coincidence of `acc`, ascending.
    fn near(&self, ops: Operands<'_>, p: Point3, acc: Option<Accuracy>) -> Vec<(EdgeId, f64)> {
        let Some(q) = Extent3d::from_point(p) else {
            return Vec::new();
        };
        self.tree
            .overlapping(&q, ops.coincidence(self.worst, acc))
            .into_iter()
            .filter_map(|i| {
                let &(e, ea) = self.edges.get(i)?;
                Some((e, ops.coincidence(ea, acc)))
            })
            .collect()
    }
}

/// The rims of the touched faces of `side`, each edge's box derived once.
fn rims(ops: Operands<'_>, touched: &Touched, side: Side) -> BTreeMap<FaceId, Rim> {
    let body = ops.of(side);
    let mut boxes: BTreeMap<EdgeId, Option<(Extent3d, Option<Accuracy>)>> = BTreeMap::new();
    let mut out = BTreeMap::new();
    for (&f, parts) in touched.faces(side) {
        let mut edges = Vec::new();
        let mut at = Vec::new();
        for &e in &parts.edges {
            let b = *boxes.entry(e).or_insert_with(|| {
                let ed = body.edge(e)?;
                Some((ed.bounding_box()?, recorded(ed.accuracy())))
            });
            if let Some((bx, acc)) = b {
                edges.push((e, acc));
                at.push(bx);
            }
        }
        let worst = edges
            .iter()
            .map(|&(_, a)| a)
            .fold(None, |w, a| if a > w { a } else { w });
        out.insert(
            f,
            Rim {
                tree: BoxTree::new(&at),
                edges,
                worst,
            },
        );
    }
    out
}

impl Index {
    /// The operands' capture distance ([`Operands::capture`]): the farthest a merged point
    /// holds a place off its own reach.
    fn capture(&self, ops: Operands<'_>) -> f64 {
        *self.capture.get_or_init(|| ops.capture())
    }

    fn of(ops: Operands<'_>, touched: &Touched, points: &[Point]) -> Self {
        let mut ix = Self {
            faces: [BTreeMap::new(), BTreeMap::new()],
            edges: [BTreeMap::new(), BTreeMap::new()],
            vertices: [BTreeMap::new(), BTreeMap::new()],
            bounds: [
                (BTreeMap::new(), BTreeMap::new()),
                (BTreeMap::new(), BTreeMap::new()),
            ],
            rims: Side::BOTH.map(|side| rims(ops, touched, side)),
            feet: Mutex::new(BTreeSet::new()),
            runs: Mutex::new(BTreeSet::new()),
            retried: Mutex::new(BTreeSet::new()),
            undecided: Mutex::new(BTreeSet::new()),
            capture: OnceLock::new(),
        };
        // The faces each vertex and edge bounds, among the touched.
        for (side, (of_vertex, of_edge)) in Side::BOTH.into_iter().zip(&mut ix.bounds) {
            for (&f, parts) in touched.faces(side) {
                for &v in &parts.vertices {
                    of_vertex.entry(v).or_default().push(f);
                }
                for &e in &parts.edges {
                    of_edge.entry(e).or_default().push(f);
                }
            }
        }
        for (i, p) in points.iter().enumerate() {
            ix.add(i, p);
        }
        ix
    }

    /// Indexes the merged point `p`, numbered `i`: in order, after every point before it.
    fn add(&mut self, i: usize, p: &Point) {
        for (k, on) in p.on.iter().enumerate() {
            let (Some(faces), Some(edges), Some(vertices), Some((of_vertex, of_edge))) = (
                self.faces.get_mut(k),
                self.edges.get_mut(k),
                self.vertices.get_mut(k),
                self.bounds.get(k),
            ) else {
                continue;
            };
            let mut through: Vec<FaceId> = Vec::new();
            for o in on {
                match *o {
                    On::Vertex(v) => {
                        vertices.insert(v, i);
                        through.extend(of_vertex.get(&v).into_iter().flatten());
                    }
                    On::Edge { edge, t } => {
                        edges.entry(edge).or_default().push((t, i));
                        through.extend(of_edge.get(&edge).into_iter().flatten());
                    }
                    On::Face { face, .. } => through.push(face),
                }
            }
            through.sort_unstable();
            through.dedup();
            for f in through {
                faces.entry(f).or_default().push(i);
            }
        }
    }

    /// The points on the edge `ed` of `side`, each with its parameter: inside it, then at its
    /// ends.
    fn along(&self, side: Side, ed: Edge<'_>, interval: &Extent1d) -> Vec<(f64, usize)> {
        let k = usize::from(side == Side::B);
        let mut cuts: Vec<(f64, usize)> = self
            .edges
            .get(k)
            .and_then(|m| m.get(&ed.id()))
            .into_iter()
            .flatten()
            .copied()
            .collect();
        for (v, t) in ed.ends().into_iter().zip([interval.min(), interval.max()]) {
            if let Some(&i) = self.vertices.get(k).and_then(|m| m.get(&v)) {
                cuts.push((t, i));
            }
        }
        cuts
    }

    /// The points through both `fa` and `fb`, ascending.
    fn through(&self, fa: FaceId, fb: FaceId) -> Vec<usize> {
        let [ma, mb] = &self.faces;
        let (Some(pa), Some(pb)) = (ma.get(&fa), mb.get(&fb)) else {
            return Vec::new();
        };
        // The shorter list looked up in the longer: a cap face of an N-gon prism is in N
        // pairs with N points, each wall in one with a few.
        let (short, long) = if pa.len() <= pb.len() {
            (pa, pb)
        } else {
            (pb, pa)
        };
        short
            .iter()
            .copied()
            .filter(|i| long.binary_search(i).is_ok())
            .collect()
    }
}

/// The edges a lying piece's boundary samples share so far: their side, each edge with its
/// largest distance, and the first sample's first edge.
type Along = (Side, Vec<(EdgeId, f64)>, EdgeId);

/// Where a sample lies against a face.
#[derive(Debug, Clone, PartialEq)]
enum Place {
    /// Inside, away from the boundary.
    Inside,
    /// Outside.
    Outside,
    /// Within coincidence of these boundary edges (at least one), inside them, each with
    /// its distance, in the order the rim gives them.
    Boundary(Vec<(EdgeId, f64)>),
    /// Near the boundary to the boundary test, with no edge within coincidence.
    Near,
}

/// Which boundary edges a sample's place has to report.
#[derive(Clone, Copy)]
enum Want<'a> {
    /// The first within coincidence: only whether the sample is on the boundary is read.
    First,
    /// Every one within coincidence: the first boundary sample of a piece.
    All,
    /// Which of these are within coincidence (each edge a piece's earlier samples were all
    /// within it of); the others are tested, up to the first hit, only when none of these is.
    Among(&'a [(EdgeId, f64)]),
}

/// A face of one side, with what the tests read of it.
#[derive(Clone, Copy)]
struct Of<'a> {
    side: Side,
    face: Face<'a>,
}

/// Whether every one of `edges` is a seam of `of`'s face (an edge it uses twice, the face on
/// both sides of it).
fn seams_only(ops: Operands<'_>, of: Of<'_>, edges: &[(EdgeId, f64)]) -> bool {
    let id = of.face.id();
    edges.iter().all(|&(e, _)| {
        ops.of(of.side)
            .edge(e)
            .is_some_and(|edge| edge.fins().filter(|f| f.face == id).count() >= 2)
    })
}

/// Where `p` (on an entity of accuracy `acc` of the other side) lies against `of`.
fn place(
    ops: Operands<'_>,
    ix: &Index,
    of: Of<'_>,
    p: Point3,
    acc: Option<Accuracy>,
    want: Want<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Place, BooleanError> {
    let id = of.face.id();
    // Along the boundary first: a curve within coincidence of an edge runs on it, whatever
    // the rounding of the uv test says.
    let k = usize::from(of.side == Side::B);
    if let Some(rim) = ix.rims.get(k).and_then(|m| m.get(&id)) {
        let body = ops.of(of.side);
        let held = |e: EdgeId| match want {
            Want::Among(h) => h.iter().any(|&(f, _)| f == e),
            Want::First | Want::All => false,
        };
        let near = rim.near(ops, p, acc);
        // The held edges first; then the rest, all of them or up to the first hit.
        let (first, rest): (Vec<_>, Vec<_>) = near.into_iter().partition(|&(e, _)| held(e));
        let mut on = Vec::new();
        for (pass, edges) in [first, rest].into_iter().enumerate() {
            if pass == 1 && !on.is_empty() {
                break;
            }
            for (e, reach) in edges {
                let Some(ed) = body.edge(e) else {
                    continue;
                };
                if let Some(f) = edge_foot(ed, of.side, p, reach, budget, stop)?
                    && f.distance <= reach
                {
                    if f.owed.is_some() {
                        ix.feet
                            .lock()
                            .unwrap_or_else(PoisonError::into_inner)
                            .insert((of.side, e));
                    }
                    on.push((e, f.distance));
                    if pass == 1 && !matches!(want, Want::All) {
                        break;
                    }
                }
            }
        }
        if !on.is_empty() {
            return Ok(Place::Boundary(on));
        }
    }
    let foot = face_foot(of.face, of.side, p, budget, stop)?;
    // A net ends at its rim, where a plane or cylinder it was read as ([`crate::reading`])
    // runs on: a point past it has its foot on the rim, and no uv there is its own.
    // The face's own accuracy, with the records of its rim entities at `p` only: a record
    // counts where it is (research 98, PF2329 S3), so a sample in a vertex's ball or by a
    // recorded edge reads that record, and one off the net's middle the face's own.
    if matches!(of.face.surface(), Surface::Nurbs(_))
        && foot.distance
            > ops.coincidence(
                Extent3d::from_point(p).and_then(|b| accuracy_near(of.face, &b)),
                acc,
            )
    {
        return Ok(Place::Outside);
    }
    match foot.side {
        Some(UvSide::Inside) => Ok(Place::Inside),
        Some(UvSide::Outside) => Ok(Place::Outside),
        Some(UvSide::Near) => {
            // Near the boundary to the uv test, with no edge's foot within coincidence: a
            // point within coincidence of an edge's end (the end vertex's own ball, where the
            // foot is outside the edge's interval) is on that edge all the same, as
            // [`on_rim`] reads it. The pin classifies such a point to the vertex, and a piece
            // with an end there against the face's edges at that vertex
            // (`classify_edge_interval`'s vertex candidates). `PF1217`, rig 23057 tilted
            // 1e-10: a section piece running into a revolve's pole, every sample within the
            // pole vertex's ball, where the uv's angle is undefined. Only a sample the uv test
            // cannot place is read so: one it places keeps its place.
            let at_ends: Vec<(EdgeId, f64)> =
                ix.rims
                    .get(k)
                    .and_then(|m| m.get(&id))
                    .map_or_else(Vec::new, |rim| {
                        let body = ops.of(of.side);
                        rim.near(ops, p, acc)
                            .into_iter()
                            .filter_map(|(e, reach)| {
                                Some((e, end_within(body.edge(e)?, p, reach)?))
                            })
                            .collect()
                    });
            if at_ends.is_empty() {
                Ok(Place::Near)
            } else {
                Ok(Place::Boundary(at_ends))
            }
        }
        None => Err(BooleanError::Defect(BooleanDefect::UvUndecided {
            operand: of.side.operand(),
            face: id,
        })),
    }
}

/// What a sub-span is, from its samples.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Verdict {
    /// Inside every face.
    Keep,
    /// Outside one.
    Drop,
    /// Along this boundary edge of a face of this side, inside or along the others.
    Along(Side, EdgeId),
    /// Read along this boundary edge of a face of this side by its samples, inside or along
    /// the other side's face, while proved to leave the edge ([`RunProof::Apart`]): decided
    /// once every pair's coincidence is known ([`OffEdge`]). Where the edge is a crease the
    /// other face lies on neither face of, it would stand beside the edge as a section of its
    /// own, bounding with the crease a strip thinner than the resolution, so the op refuses
    /// it (`ThinnerThanResolution`, PF2954); else it is read along the edge as the samples
    /// read it.
    Beside(Side, EdgeId),
}

/// The fractions of a sub-span sampled, in order: the middle, then each halving.
fn fractions() -> impl Iterator<Item = f64> {
    (1..=REFINE).flat_map(|level| {
        let n = 1_u32 << level;
        (1..n).step_by(2).map(move |k| f64::from(k) / f64::from(n))
    })
}

/// The verdict on the piece of `curve` over `t` against `faces`; `ends` are the points cut at
/// its two ends, `None` at an open one. `read` is the distance a stage-2 span was read at
/// ([`Span::read`]), by which its open ends are judged ([`left_at_rim`]); `None` for a section.
/// `from` is what `curve` is a stretch of where it is a screw wall's row ([`Source`]).
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn judge(
    ops: Operands<'_>,
    ix: &Index,
    faces: &[Of<'_>],
    curve: &Curve,
    t: Extent1d,
    ends: [Option<&Point>; 2],
    read: Option<f64>,
    from: Option<Source<'_>>,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Verdict, BooleanError> {
    if let Some((i, side, e)) = line_on_line(ops, faces, curve, ends) {
        // Along `e` against its own face; the others judge the piece as before (inside or
        // along one of theirs: along `e`; outside one: dropped).
        let others: Vec<Of<'_>> = faces
            .iter()
            .enumerate()
            .filter(|&(j, _)| j != i)
            .map(|(_, of)| *of)
            .collect();
        if others.is_empty() {
            return Ok(Verdict::Along(side, e));
        }
        return Ok(
            match judge(
                ops, ix, &others, curve, t, ends, read, from, acc, budget, stop,
            )? {
                Verdict::Drop => Verdict::Drop,
                Verdict::Keep | Verdict::Along(..) | Verdict::Beside(..) => Verdict::Along(side, e),
            },
        );
    }
    // The edges every boundary sample so far was within coincidence of, of the first
    // boundary sample's side, each with its largest distance; and that sample's first edge.
    let mut along: Option<Along> = None;
    let mut near = None;
    for f in fractions() {
        stop.check()?;
        let p = curve.point(t.min() + f * t.length());
        let mut verdict = Some(Verdict::Keep);
        let mut sample_along = None;
        for of in faces {
            // Only the first boundary face of a sample gives edges, and only those of the
            // side held: all of them at the piece's first boundary sample, after it only
            // which of the held ones the sample is within coincidence of.
            let want = match (&sample_along, &along) {
                (None, None) => Want::All,
                (None, Some((side, held, _))) if *side == of.side => Want::Among(held),
                _ => Want::First,
            };
            let at = on_face(*of, p, read, budget, stop)?;
            match place(ops, ix, *of, at, acc, want, budget, stop)? {
                Place::Inside => {}
                Place::Outside => return Ok(Verdict::Drop),
                Place::Boundary(edges) => {
                    if sample_along.is_none() {
                        sample_along = Some((of.side, edges));
                    }
                    verdict = None;
                }
                Place::Near => {
                    near.get_or_insert(*of);
                    verdict = None;
                }
            }
        }
        if let Some(v) = verdict {
            return Ok(v);
        }
        match (&mut along, sample_along) {
            (None, Some((side, edges))) => {
                let first = edges.first().map(|&(e, _)| e);
                along = first.map(|e| (side, edges, e));
            }
            (Some((side, held, _)), Some((s, edges))) if *side == s => {
                held.retain_mut(|(e, d)| {
                    edges.iter().find(|(f, _)| f == e).is_some_and(|&(_, df)| {
                        *d = d.max(df);
                        true
                    })
                });
            }
            _ => {}
        }
    }
    // Every sample on a boundary or near it: along an edge if one was found everywhere
    // nothing was only near. The edge is the nearest of those every sample is within
    // coincidence of, by its largest distance: a piece no longer than the coincidence at a
    // corner is within it of both the edge it runs along and the one across its end, and
    // runs along the first (one place or two, decided by the whole piece). With none in
    // common, the first sample's first.
    match (near, along) {
        (None, Some((side, held, first))) => {
            // A held edge the merge holds both ends on comes first: a piece runs along an
            // edge only with both ends on it (the pin's `curve_piece_runs_along_edge`). A piece
            // no longer than the coincidence near a corner is within it of the edge across
            // the corner too, and may be nearer that one (`PF983`: an arc 1e-3 long beside a
            // line's end and the arc it meets there).
            let both = |e: EdgeId| matches!(ends, [Some(p), Some(q)] if held_on(ops, p, side, e) && held_on(ops, q, side, e));
            let nearest = held
                .iter()
                .min_by(|p, q| both(q.0).cmp(&both(p.0)).then(p.1.total_cmp(&q.1)))
                .map_or(first, |&(e, _)| e);
            // The samples stop short of the piece's ends: a piece from a point beyond
            // coincidence of the edge to one on it (a stub the merge kept apart from the
            // edge) has every sample within it. Such a piece does not run along the edge;
            // its far end, placed against the faces, decides it (no cut lies inside it). An
            // end at a point the merge holds on the edge is on it, with no foot to take.
            // Where that end is itself on a boundary, see `across`.
            let mut off = false;
            let one_point = matches!(ends, [Some(p), Some(q)] if core::ptr::eq(p, q));
            for (end, at) in [t.min(), t.max()].into_iter().zip(ends) {
                if at.is_some_and(|q| held_on(ops, q, side, nearest)) {
                    continue;
                }
                // the merged point the end is cut at, where there is one: the merge kept it
                // apart from the points within its reach, so its own place decides
                let p = at.map_or_else(|| curve.point(end), |q| q.at);
                // A lying span closed at one point is read on the face at its end as its
                // samples are ([`on_face`]): the loop has no second place to stand at. Between
                // two points the merge kept apart, each end's own place in space decides
                // (`seam_vertex_ball` 1.3e-5: a seam's piece 1.3e-5 long on a step face, its
                // feet by the face's edge, joins the seam vertex to its crossing and is a cut).
                let on = match faces.iter().find(|o| o.side == side) {
                    Some(of) if one_point => on_face(*of, p, read, budget, stop)?,
                    _ => p,
                };
                if !on_rim(ops, ix, side, nearest, on, acc, budget, stop)? {
                    if at.is_none()
                        && let Some(read) = read
                        && let Some(of) = faces.iter().find(|o| o.side == side)
                        && left_at_rim(
                            ops, ix, *of, nearest, curve, t, end, read, acc, budget, stop,
                        )?
                    {
                        continue;
                    }
                    if let Some(v) = settled(ops, ix, faces, p, acc, budget, stop)? {
                        return Ok(v);
                    }
                    off = true;
                }
            }
            // An end neither held on the edge nor within coincidence of it: the piece does not
            // run along it (the pin's `curve_piece_runs_along_edge`, `PF1109`), whatever another
            // edge holds; `across` decides it.
            let (side, nearest) = if off {
                match across(ops, ix, faces, curve, t, ends, acc, budget, stop)? {
                    Verdict::Along(s, e) => (s, e),
                    v => return Ok(v),
                }
            } else {
                (side, nearest)
            };
            // The samples read the piece along the edge; the certificate proves it (the pin's
            // `classify_edge_interval`). Where it does not close, the pin classifies the
            // piece by its midpoint against the face, which reads it on the boundary too: the
            // verdict stands, owing the proof. A stage-2 span placed by its feet on a revolved
            // face is proved by its feet, where the kinds give the closed form (PF2549,
            // [`foot_runs_along`]); the route is chosen from the kinds and the placement before
            // either proof is tried, so neither stands in for the other.
            let proof = match read
                .and_then(|_| foot_runs_along(ops, faces, side, nearest, curve, t, acc))
            {
                Some(proof) => proof,
                None => runs_along(ops, side, nearest, curve, t, ends, from, acc, budget, stop)?,
            };
            // A piece proved to leave the edge, of a pair with a face of the other side: where
            // it stands is decided once every pair's coincidence is known (PF2911). It owes
            // nothing yet; it owes the run's proof only where it is placed along the edge.
            if proof == RunProof::Apart && faces.iter().any(|o| o.side != side) {
                return Ok(Verdict::Beside(side, nearest));
            }
            let owing = match proof {
                RunProof::Proved => None,
                RunProof::Retried => Some(&ix.retried),
                RunProof::Unproved | RunProof::Apart => Some(&ix.runs),
            };
            if let Some(set) = owing {
                set.lock()
                    .unwrap_or_else(PoisonError::into_inner)
                    .insert((side, nearest));
            }
            Ok(Verdict::Along(side, nearest))
        }
        (Some(of), _) => Err(undecided(of)),
        (None, None) => faces
            .first()
            .map_or(Ok(Verdict::Drop), |of| Err(undecided(*of))),
    }
}

/// The point a sample `p` of a piece is placed at against `of`: for a stage-2 span (`read`
/// given: the edge is proved to lie within coincidence of the face), its foot on an analytic
/// face's surface, where the piece lies, so the face's rim edges are measured on the face; a
/// section's sample, or one on a NURBS face (whose foot is not a closed form), as it is.
///
/// PF2239 (ruled 12-09 (a)): a bore's bottom rim 8.1e-6 off a clipped sphere lies on the
/// sphere's face; read in space it stood 1.01e-5 from the face's own rim, past the reach, and
/// was kept as a cut 6e-6 from that rim along the surface, a sliver band no point classifies.
/// Its foot on the sphere is 6.06e-6 from the rim: it runs along the rim, as the exact
/// geometry has it (the bore's rim never meets the sphere) and the pin builds it.
// perf: one closed-form surface foot per sample of a lying span.
fn on_face(
    of: Of<'_>,
    p: Point3,
    read: Option<f64>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Point3, BooleanError> {
    if read.is_none() || matches!(of.face.surface(), Surface::Nurbs(_)) {
        return Ok(p);
    }
    // the surface only: the face's boundary is not read here
    Ok(surface_foot(of.face, of.side, p, budget, stop)?.1)
}

/// Whether the feet of a stage-2 span lying on `side`'s face (the first of `faces` of that side,
/// which `on_face` placed its samples on) that holds the rim edge `e` run along `e` within the
/// edge's coincidence ([`crate::foot_along`]): the verdict the feet gave, proved in closed form
/// for a line or circle piece against a parallel circle of a cylinder, cone, sphere or ring
/// torus. `None` where the kinds or the placement are not that proof's (the face, the edge or
/// the piece; an edge that is no parallel of the face's surface), decided before the bound is
/// read: [`runs_along`] proves those in space.
///
/// PF2549: pt-25c28c24 (a bore's rim 1.25e-5 inside a clipped sphere's rim, its foot 7.5e-6
/// along the sphere from it) and pt-668ff33a (a line tangent to a fillet's rim arc, its end
/// 2.5e-5 off the cylinder, its foot on the rim) stand farther than the coincidence from the
/// rim in space, so the paired path did not close, though their feet are on the rim.
fn foot_runs_along(
    ops: Operands<'_>,
    faces: &[Of<'_>],
    side: Side,
    e: EdgeId,
    curve: &Curve,
    t: Extent1d,
    acc: Option<Accuracy>,
) -> Option<RunProof> {
    let of = faces.iter().find(|o| o.side == side)?;
    if !of
        .face
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .any(|u| u.edge().id() == e)
    {
        return None;
    }
    let ed = ops.of(side).edge(e)?;
    let EdgeShape::Curve {
        curve: edge,
        interval,
    } = ed.shape()
    else {
        return None;
    };
    let [v, w] = ed.ends();
    let reach = ops.coincidence(recorded(ed.accuracy()), acc);
    crate::foot_along::foot_along(of.face.surface(), curve, t, edge, *interval, v == w, reach)
        .map(along)
}

/// A straight piece with both ends at points the merge holds on one straight boundary edge `e`
/// of one of its faces runs along `e` (`PF990`), with no sampling: the index of that face in
/// `faces`, its side and `e`. This is exact, not a wider test: the distance from a point
/// moving along one segment to the line of another is the absolute value of an affine
/// function of its parameter, so it is convex and greatest at one of the segment's ends; and
/// so is the distance between the two segments' points taken at the same fraction. At both
/// ends the merge has put the piece and `e` on the same point, so the two are one segment at
/// the merge's own resolution, whatever their middles' distance reads after rounding. (The
/// 1e-5 basin: a front edge and a crease whose middles stand 1.0000000000065e-5 apart, read
/// one unit in the last place past coincidence, cut the face twice between one pair of
/// vertices. `PF1159`: the strip cubes at offset 9.99e-6, where the line on which B's side
/// face crosses A's face y = 20 stands 1.004e-5 from B's corner edge, which lies on A's face,
/// between that edge's two vertices: the crossing is that edge, not a second cut of A's
/// face.) Line against line only (a line or a degree-1 NURBS curve, `Curve::as_line`, as
/// recorded bodies write straight edges): a curve may bow away between its ends and is
/// judged by its samples. Against a pair of faces the piece must also lie inside the other, which the
/// caller's samples decide.
fn line_on_line(
    ops: Operands<'_>,
    faces: &[Of<'_>],
    curve: &Curve,
    ends: [Option<&Point>; 2],
) -> Option<(usize, Side, EdgeId)> {
    let (Some(_), [Some(p), Some(q)]) = (curve.as_line(), ends) else {
        return None;
    };
    faces.iter().enumerate().find_map(|(i, of)| {
        of.face
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .map(Use::edge)
            .find(|e| {
                matches!(e.shape(), EdgeShape::Curve { curve, .. } if curve.as_line().is_some())
                    && held_on(ops, p, of.side, e.id())
                    && held_on(ops, q, of.side, e.id())
            })
            .map(|e| (i, of.side, e.id()))
    })
}

/// What a piece judged along an edge is a stretch of, where it is a row of a screw wall
/// ([`phased_rows`], PF1730).
#[derive(Debug, Clone, Copy)]
pub(crate) enum Source<'a> {
    /// A stage-2 span's own edge: its curve is the piece's, its uses give the rows.
    Edge(Side, EdgeId),
    /// A section's rows a closed form gave with it, on each face of the pair where it gave
    /// one ([`IntersectionCurve::pcurves`]).
    Rows([Option<Row<'a>>; 2]),
}

/// A row of a screw wall a piece's curve stands on: the pcurve (an iso line of the net on
/// the curve's parameter), the wall, and the curve's certified gap from the wall's points on
/// it.
pub(crate) type Row<'a> = (&'a Curve2, &'a scx_surface::Procedural, f64);

/// A closed form's given pcurve as an iso row of a net ([`Row`]): a degree-1 line of two
/// points at one `v`, written as the line it is. `None` for any other pcurve.
fn iso_line(pc: &NurbsCurve<2>) -> Option<Curve2> {
    let (&[p0, p1], None, 1) = (pc.points(), pc.weights(), pc.degree()) else {
        return None;
    };
    let d = pc.domain();
    let su = (p1[0] - p0[0]) / (d.max() - d.min());
    if p0[1] != p1[1] || !(su.is_finite() && su != 0.0) {
        return None;
    }
    let origin = Point2::new(p0[0] - su * d.min(), p0[1]);
    Some(Curve2::Line(
        scx_curve::Line2::new(origin, scx_num::vector2d::Vec2::new(su, 0.0)).ok()?,
    ))
}

/// The distance proved between the piece of `curve` over `t`, a row of a screw wall `from`
/// names, and the edge `ed`, along the path of parameter pairs the screws' exact phased map
/// gives, where both are rows of screw walls of one helix up to a phase (PF1684, two threads
/// on one helix; PF1730): `None` where they are not of that kind, decided from the kinds and
/// the records before any bound is read, and [`runs_along`] then proves them on their curves.
///
/// The kind: both curves NURBS and neither the other (nor its reversal: a copy is proved on
/// its control points); the piece a row of a screw wall (an iso line of the net, `u` affine
/// in the curve's parameter, `v` fixed) with a certified gap: a stage-2 span's edge by a use
/// ([`screw_row`]), a section by the pcurve its closed form gave; `ed` the same by a use; and
/// `ed`'s wall written from the piece's by [`scx_surface::phased_row`] (one axis line and
/// pitch, no law, the angles inside the turn by `reach`). A procedural wall is its definition
/// ([`scx_surface::Procedural`]), so at each `t` the piece stands within its gap of its
/// wall's helix at the angle its row reads; that helix is `ed`'s wall's one a phase on within
/// [`scx_surface::PhasedRow::apart`] at the angle the phased pcurve gives it; and `ed`'s
/// curve stands within its use's bound of that point at the parameter `s` its row reads
/// there. The pcurve's `u` is monotone in `t` (a rational line between breaks, positive
/// weights), and so is `s`, so the pairs `(t, s)` are a paired path and the gap along it is
/// the sum, with its rounding: one point of the helix's path is paired with the other's at
/// the angle to the rounding of the map, which moves a point by the angles' rounding at the
/// curves' size (`phased_map`'s own allowance). No sampling and no inversion: the pin proves
/// the two nets along a paired path (`curves_stay_within`); this proves them on the
/// definitions they are rows of, the same answer (the nets are two approximations of one
/// helix half a span apart, so no span-by-span bound holds).
fn phased_rows(
    ops: Operands<'_>,
    ed: Edge<'_>,
    curve: &Curve,
    from: Source<'_>,
    t: Extent1d,
    reach: f64,
) -> Option<f64> {
    let EdgeShape::Curve {
        curve: a @ Curve::Nurbs(na),
        interval,
    } = ed.shape()
    else {
        return None;
    };
    if !matches!(curve, Curve::Nurbs(_)) || a == curve || a.reversed() == *curve {
        return None;
    }
    let rows: Vec<Row<'_>> = match from {
        Source::Edge(side, e) => ops.of(side).edge(e)?.uses().filter_map(screw_row).collect(),
        Source::Rows(rows) => rows.into_iter().flatten().collect(),
    };
    rows.into_iter().find_map(|(rb, wb, gb)| {
        ed.uses().filter_map(screw_row).find_map(|(ra, wa, ga)| {
            let Curve2::Line(l) = ra else {
                return None;
            };
            let (u0, su) = (l.origin().x, l.direction().x);
            let phased = scx_surface::phased_row(wb, rb, wa, ra, t, reach)?;
            let Curve2::Nurbs(pc) = &phased.pcurve else {
                return None;
            };
            // The ends' `u` on `ed`'s wall, read off the pcurve's end points (a rational
            // line's ends are its first and last control points). A piece cut at points the
            // merge holds within reach of `ed`'s ends may map a little past them (a quarter
            // turn's vertex cut on the net): there the path stays at `ed`'s end, which stands
            // from the helix's point the piece is paired with by the helix's length between
            // them ([`scx_surface::row_path`]).
            let (first, last) = (pc.points().first()?, pc.points().last()?);
            let v = l.origin().y;
            let past = |u: f64| {
                let s = (u - u0) / su;
                let end = s.clamp(interval.min(), interval.max());
                if s == end {
                    Some(0.0)
                } else {
                    scx_surface::row_path(wa, v, u, u0 + su * end)
                }
            };
            let over = past(first[0])?.max(past(last[0])?);
            let size = na
                .points()
                .iter()
                .map(|p| p.iter().map(|x| x.abs()).fold(0.0, f64::max))
                .fold(0.0, f64::max);
            let rounding = 64.0 * f64::EPSILON * size;
            let gap = (ga + gb + phased.apart + over) * (1.0 + gamma(4)) + rounding;
            gap.is_finite().then_some(gap)
        })
    })
}

/// A use's pcurve on a procedural wall with its bound ([`phased_rows`]), certified only: a
/// sampled one bounds nothing, and none states no bound here.
fn screw_row(u: Use<'_>) -> Option<Row<'_>> {
    let bound = u
        .bound()
        .filter(|r| matches!(r.basis, Basis::Certified(_)))?
        .acc
        .length()
        .mm();
    match (u.geom(), u.face().surface()) {
        (UseGeom::Pcurve { curve, .. }, Surface::Procedural(wall)) => Some((curve, wall, bound)),
        _ => None,
    }
}

/// What [`runs_along`] proved of a piece read along a boundary edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum RunProof {
    /// Within the edge's coincidence, or the gap the merge holds an end at.
    Proved,
    /// Only by the pin's second try (`tail_gap_within_vertex_ball` after
    /// `curve_piece_runs_along_edge` in `classify_edge_interval`): within the ball of an end
    /// vertex of the edge, after the coincidence failed. A retry with a wider tolerance,
    /// declared as [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry) (RD1).
    Retried,
    /// Not proved: the samples alone put it there.
    Unproved,
    /// Not proved, and proved to leave the edge: some point of the piece stands farther than
    /// the allowance from every point of the edge's stretch (the one-sided gap's lower bound
    /// is past it, [`proved_apart`]). Owed as [`RunProof::Unproved`] where the other face lies
    /// on a face of the edge, else refused as a strip thinner than the resolution
    /// ([`Verdict::Beside`], [`beside_its_edge`], PF2954).
    Apart,
}

/// [`RunProof::Apart`] where the piece of `curve` over `t` is proved to stand farther than
/// `allowance` somewhere from every point of `edge` over `interval`, else
/// [`RunProof::Unproved`]: the gap's bracket ([`Aim::near`] of the allowance) straddling it,
/// or the search ending on the budget or the geometry, proves nothing either way.
// perf: one curve-curve gap search per piece the paired path left unproved, to `Aim::near`
// of the allowance (measured on the thread ops of PF2895 in docs/88).
fn proved_apart(
    curve: &Curve,
    t: Extent1d,
    edge: &Curve,
    interval: &Extent1d,
    allowance: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<RunProof, BooleanError> {
    let reached = match scx_surface::curve_curve_gap(
        curve,
        &t,
        edge,
        interval,
        Aim::near(allowance),
        budget,
        stop,
    ) {
        Ok(gap) => Some(gap),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => return Err(BooleanError::Cancelled),
        Err(GapError::Undecided { reached, .. }) => Some(reached),
        Err(_) => None,
    };
    Ok(
        if reached.is_some_and(|gap| gap.exceeds(allowance) == Some(true)) {
            RunProof::Apart
        } else {
            RunProof::Unproved
        },
    )
}

/// A piece of a section read along `side`'s boundary edge `edge` by its samples while proved
/// to leave it ([`Verdict::Beside`]), the other side's `face` of its pair, of the section of
/// `faces`: the stretches of the edge it would stand on read along it ([`stretch`]). Whether
/// it is read along the edge or refused waits for every pair's coincidence
/// ([`beside_its_edge`]). The stretches are taken for every piece, though a refused piece
/// leaves them unused: [`stretch`] only reads the index and charges the budget.
#[derive(Debug, Clone)]
pub(crate) struct OffEdge {
    side: Side,
    edge: EdgeId,
    face: FaceId,
    faces: [FaceId; 2],
    spans: Vec<Span>,
}

/// Whether a piece proved off `side`'s edge `e` (an [`OffEdge`] of the other side's face `x`)
/// would stand beside the edge as a section of its own: the edge is a crease of two faces of
/// its operand and `x` lies on neither by stage 3's coincidences (`coincident`). Such a piece
/// refuses the op (`ThinnerThanResolution`, PF2954). Else it is read along the edge as its
/// samples read it, owed as before.
///
/// Where `x` crosses both faces of the crease, the piece is `x`'s crossing with one of them,
/// a curve of its own that leaves the edge's coincidence: read along the edge, two faces of
/// the result would meet along it while their own crossing stands past their accuracy from
/// it (the both-hands thread's end plane over a fitted flank-flank edge, a `FacesCross` at
/// `Full`, PF2895). Beside it (PF2911), the crossing and the crease bound a strip of the
/// crease's face whose exact width is under the resolution (2.74e-6 at the thread's foot
/// 1.37e-6; it reads wider only by the fitted crease's own error), a region the 12-10
/// sub-resolution ruling (a) calls absent, and one the full check cannot decide. No bound on
/// the strip's exact width is certified, so every such piece refuses, with no width test.
///
/// Where `x` is coincident with a face of the edge, the piece is `x`'s crossing with the
/// edge's other face, the edge itself in exact geometry: its gap from the edge is the
/// section's own error (a cone's coincident wall in `18252-draft-cone#5`, the coincident
/// cylinders of the fillet1019 defeature cases), and it is read along the edge. A sheet's
/// open edge (one face) is not decided here either: the fillet1019 defeature cases read two
/// such pieces 4.9e-3 off a sheet's open edge, on a face of the other side 0.7 degrees from
/// the sheet's own; main refuses both later by name (`GapDoesNotClose`), as the pin refuses
/// them.
///
/// A seam (both fins on one face) counts as a crease here on purpose: the piece is `x`'s own
/// crossing with that face, which runs on across the seam, so beside the seam is where it
/// is; it refuses as any crease does.
pub(crate) fn beside_its_edge(
    ops: Operands<'_>,
    side: Side,
    e: EdgeId,
    x: FaceId,
    coincident: &[Coincidence],
) -> bool {
    let on = |f: FaceId| {
        let pair = match side {
            Side::A => [f, x],
            Side::B => [x, f],
        };
        coincident.iter().any(|c| c.faces == pair)
    };
    ops.of(side)
        .edge(e)
        .is_some_and(|ed| ed.fins().len() == 2 && !ed.fins().any(|fin| on(fin.face)))
}

/// [`RunProof::Proved`] where `proved`, else [`RunProof::Unproved`].
const fn along(proved: bool) -> RunProof {
    if proved {
        RunProof::Proved
    } else {
        RunProof::Unproved
    }
}

/// Whether the piece of `curve` over `t` is proved to run along `side`'s boundary edge `e`
/// within the edge's coincidence (the pin's `classify_edge_interval`, WR-305, #15718), never
/// on samples. [`RunProof::Unproved`] proves nothing.
///
/// - **Both straight** (the pin's `straight_run_on_line`): the distance from a point moving
///   along the piece to the edge's line is convex, so the piece's two ends bound it.
/// - **Otherwise** (the pin's `curve_piece_runs_along_edge`): the piece and the edge's
///   stretch between the feet of the piece's two ends stay within the coincidence along a
///   paired path ([`Curve::proved_along`], the pin's `curves_stay_within`; the pin's own
///   `curve_runs_along` bounds the two as sets, which the paired path implies). The feet only
///   choose the stretch: their gaps to the piece's ends are part of the bound. A piece whose
///   two ends are one point runs along a closed edge all the way round, and no other. On a
///   closed edge a piece may run through its seam, where the feet fall on either side of the
///   edge's parameter seam: a foot at one end of the edge's interval is taken at the other,
///   else the piece is cut at the seam's foot on it and each part proved against the edge up
///   to its end of the interval (the pin's `runs_through_seam`).
///
/// The distance proved is the edge's coincidence, or more where the merge holds an end of
/// the piece on the edge farther off: `ends` are the points cut at the piece's ends, and one
/// the merge holds on `e` at its gap is that far from it, the piece's end a little farther
/// (the pin's `tail_gap_within_vertex_ball`, which raises the edge's tolerance to the gap a
/// piece's tail keeps inside a vertex's ball).
///
/// - **Rows of one helix** ([`phased_rows`], PF1730): where the piece is a screw wall's row
///   (`from`: a stage-2 span's edge, or a section a closed form gave as a row) and the edge
///   is a row of a screw wall of the same helix up to a phase, neither a copy of the other,
///   the screws' exact phased map pairs them; chosen from the kinds and the records before
///   any proof is tried.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
pub(crate) fn runs_along(
    ops: Operands<'_>,
    side: Side,
    e: EdgeId,
    curve: &Curve,
    t: Extent1d,
    ends: [Option<&Point>; 2],
    from: Option<Source<'_>>,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<RunProof, BooleanError> {
    let Some(ed) = ops.of(side).edge(e) else {
        return Ok(RunProof::Unproved);
    };
    let EdgeShape::Curve {
        curve: edge,
        interval,
    } = ed.shape()
    else {
        return Ok(RunProof::Unproved);
    };
    let (t0, t1) = (t.min(), t.max());
    let (p, q) = (curve.point(t0), curve.point(t1));
    let held = [p, q]
        .into_iter()
        .zip(ends)
        .filter_map(|(x, at)| at.filter(|m| held_on(ops, m, side, e)).map(|m| (x, m)))
        .map(|(x, m)| (m.gap + x.distance(m.at)) * (1.0 + gamma(2)))
        .fold(0.0_f64, f64::max);
    let reach = ops.coincidence(recorded(ed.accuracy()), acc).max(held);
    if let Some(gap) = from.and_then(|f| phased_rows(ops, ed, curve, f, t, reach)) {
        return Ok(along(gap <= reach));
    }
    let (e0, e1) = (interval.min(), interval.max());
    let [v, w] = ed.ends();
    let closed = v == w;
    // the proof by the pair's kinds: closed forms for lines and for circles; otherwise the
    // paired path, whose steering drops fall on an analytic side where there is one
    let drops_on_piece = match (curve, edge) {
        (Curve::Line(a), Curve::Line(b)) => {
            return Ok(along(straight_run_on_line(a, [t0, t1], b, reach)));
        }
        // two circles one within half the coincidence of the other: the closed form; two
        // farther apart (a run along a stretch only) take the paired path
        (Curve::Circle(a), Curve::Circle(b))
            if 2.0 * circles_apart(a, b) * (1.0 + gamma(2)) <= reach =>
        {
            return circles_run_along(
                a,
                [p, q],
                (b, 0.0),
                edge,
                interval,
                closed,
                reach,
                budget,
                stop,
            )
            .map(along)
            .map_err(|err| curve_failed(err, e, side));
        }
        // A circle along a NURBS edge proved a circle (a rational quadratic, `as_arc_within`:
        // the seam of a whole NURBS torus, SD13): the same closed form through that circle,
        // the edge's proved distance from it added. Where the edge is no circle within the
        // reach, or the two circles are not within half of it, the paired path below.
        // perf: SD13 the edge's arc proof (a few Bernstein bounds per span) is paid by every
        // circle against a degree 2 rational edge, also where it then takes the paired path.
        (Curve::Circle(a), Curve::Nurbs(_))
            if let Some((b, _, h)) = edge.as_arc_within(*interval, reach)
                && 2.0 * (circles_apart(a, &b) + h) * (1.0 + gamma(2)) <= reach =>
        {
            return circles_run_along(
                a,
                [p, q],
                (&b, h),
                edge,
                interval,
                closed,
                reach,
                budget,
                stop,
            )
            .map(along)
            .map_err(|err| curve_failed(err, e, side));
        }
        (Curve::Nurbs(_), Curve::Nurbs(_)) => false,
        (_, Curve::Nurbs(_)) => true,
        _ => false,
    };
    let proved_within = |from: [f64; 2], to: [f64; 2], within: f64, budget: &mut Budget| {
        let [a, b] = from;
        let [c, d] = to;
        if drops_on_piece {
            edge.proved_along(curve, [b, a], [d, c], within, budget, stop)
        } else {
            curve.proved_along(edge, from, to, within, budget, stop)
        }
        .map_err(|err| curve_failed(err, e, side))
    };
    let proved =
        |from: [f64; 2], to: [f64; 2], budget: &mut Budget| proved_within(from, to, reach, budget);
    let apart = p.distance(q);
    if apart.is_nan() {
        return Ok(RunProof::Unproved);
    }
    if apart <= reach {
        // one point: all the way round a closed edge, either way
        return Ok(along(
            closed && (proved([t0, e0], [t1, e1], budget)? || proved([t0, e1], [t1, e0], budget)?),
        ));
    }
    let mut feet = [0.0; 2];
    for (x, s) in [p, q].into_iter().zip(&mut feet) {
        *s = match foot_within(edge, interval, x, budget, stop) {
            Ok(at) => at,
            Err(err) => return Err(curve_failed(err, e, side)),
        };
    }
    let [s0, s1] = feet;
    // written so that a NaN parameter refuses
    if !(s0 < s1 || s1 < s0) {
        return Ok(RunProof::Unproved);
    }
    if proved([t0, s0], [t1, s1], budget)? {
        return Ok(RunProof::Proved);
    }
    if !closed {
        // A curved piece leaving the edge tangentially at its end, as a round's arc leaves a
        // straight edge, departs from it quadratically and leaves the coincidence only inside
        // the ball its end vertex already has (the pin's `tail_gap_within_vertex_ball`,
        // #18065). Proved within the widest recorded accuracy of the edge's end vertices whose
        // ball holds an end of the piece, it runs along the edge: the edge is not taken past
        // what its end already allows. The pin then raises the edge's tolerance to the gap;
        // here the pcurve writer records the edge's measured gap (`imprint`'s `record_gap`).
        // RETRY (declared, RD1, PF1206): this proves the same paired path again with a wider
        // tolerance after it failed at the coincidence, as the pin's `classify_edge_interval`
        // calls `tail_gap_within_vertex_ball` after `curve_piece_runs_along_edge`. The edge is
        // recorded owing `Owed::PinRetry` (`imprint`'s `record_sampled`). It changes no verdict
        // (the piece is read along the edge either way) and only certifies more pieces.
        // perf: a second paired path, only where the first failed and a vertex ball holds an
        // end; no corpus case reaches it (not measured: none to measure).
        let ball = vertex_ball(ops, side, [v, w], [p, q]);
        if ball > reach && proved_within([t0, s0], [t1, s1], ball, budget)? {
            return Ok(RunProof::Retried);
        }
        return proved_apart(curve, t, edge, interval, reach.max(ball), budget, stop);
    }
    // Through the seam: a foot on the seam is at either end of the edge's interval. A foot
    // within the coincidence of the seam's point is taken as on it (a foot of the seam's
    // point reads a hair past the interval's start by rounding); it only chooses the stretch,
    // whose gaps to the piece's ends the certificate bounds.
    let seam = edge.point(e0);
    let other_end = |s: f64| {
        (edge.point(s).distance(seam) <= reach).then_some(if s - e0 < e1 - s { e1 } else { e0 })
    };
    for [u0, u1] in [
        other_end(s0).map(|f| [f, s1]),
        other_end(s1).map(|f| [s0, f]),
    ]
    .into_iter()
    .flatten()
    {
        if (u0 < u1 || u1 < u0) && proved([t0, u0], [t1, u1], budget)? {
            return Ok(RunProof::Proved);
        }
    }
    let tm = match curve.invert_within(seam, Some(&t), budget, stop) {
        Ok(inv) => inv.foot().at,
        Err(err) => return Err(curve_failed(err, e, side)),
    };
    if !(t0 < tm && tm < t1) {
        return Ok(RunProof::Unproved);
    }
    // the piece's start runs to the seam's end of the edge's interval past its own foot, its
    // end from the interval's other end
    let (first, second) = if s1 < s0 { (e1, e0) } else { (e0, e1) };
    Ok(along(
        proved([t0, s0], [tm, first], budget)? && proved([tm, second], [t1, s1], budget)?,
    ))
}

/// The widest coincidence of the vertices `ends` of `side`'s edge that record an accuracy and
/// whose ball holds one of `points` (the pin's vertex ball in `tail_gap_within_vertex_ball`);
/// zero where none does.
fn vertex_ball(ops: Operands<'_>, side: Side, ends: [VertexId; 2], points: [Point3; 2]) -> f64 {
    ends.into_iter()
        .filter_map(|id| ops.of(side).vertex(id))
        .filter_map(|v| {
            let r = ops.coincidence(Some(recorded(v.accuracy())?), None);
            points
                .iter()
                .any(|x| x.distance(v.point()) <= r)
                .then_some(r)
        })
        .fold(0.0, f64::max)
}

/// The foot of `x` on `edge` over `interval`, which only chooses the edge's stretch. A foot
/// outside the interval is the interval's end nearer `x`: on a closed edge a foot a rounding
/// before the start is read a turn on, past the far end.
fn foot_within(
    edge: &Curve,
    interval: &Extent1d,
    x: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, scx_curve::CurveError> {
    let inv = edge.invert_within(x, Some(interval), budget, stop)?;
    let at = inv.foot().at;
    Ok(if interval.clamp_value(at) == at {
        at
    } else {
        let (e0, e1) = (interval.min(), interval.max());
        if x.distance(edge.point(e0)) <= x.distance(edge.point(e1)) {
            e0
        } else {
            e1
        }
    })
}

/// The Boolean's error for a failed foot, inversion or certificate on `side`'s edge `e`, as
/// the pin's `curve_piece_runs_along_edge` passes its curve errors on (`?`): the budget's and
/// the stop's pass on, any other is the edge's NURBS refusal, as [`crate::geom`]'s edge foot
/// reads the same inversion (PF1223: no longer read as "does not run along").
pub(crate) fn curve_failed(err: scx_curve::CurveError, e: EdgeId, side: Side) -> BooleanError {
    match err {
        scx_curve::CurveError::Exhausted(x) => BooleanError::of_budget(x),
        scx_curve::CurveError::Stopped => BooleanError::Cancelled,
        _ => crate::geom::nurbs_at(e, side, crate::error::NurbsSite::CurveSearch),
    }
}

/// Whether the piece of the line `piece` over `[t0, t1]` lies within `tol` of the line
/// `edge` (the pin's `straight_run_on_line`, #15718). The distance from a point to a line is
/// the norm of an affine function of the point, so it is convex along the segment and the
/// segment's two ends bound it. Each end is tested exactly: `|(o + t d - e) × f|² <= tol² |f|²`
/// for the piece's origin `o` and velocity `d` and the edge's `e` and `f`, in expansions,
/// with no rounding (a piece laid at the coincidence itself is on the edge, as the reading
/// that took it along held it). `false` for a parameter or tolerance not finite.
fn straight_run_on_line(
    piece: &scx_curve::Line,
    [t0, t1]: [f64; 2],
    edge: &scx_curve::Line,
    tol: f64,
) -> bool {
    use scx_num::expansion::Expansion as X;
    if !([t0, t1, tol].iter().all(|v| v.is_finite()) && tol >= 0.0) {
        return false;
    }
    let (o, d) = (piece.origin().to_array(), piece.direction().to_array());
    let (e, f) = (edge.origin().to_array(), edge.direction().to_array());
    let f = f.map(X::of);
    let ff = f.iter().fold(X::of(0.0), |s, c| s.add(&c.mul(c)));
    let rhs = X::of(tol).mul(&X::of(tol)).mul(&ff);
    [t0, t1].into_iter().all(|t| {
        let at =
            |oi: f64, di: f64, ei: f64| X::of(oi).add(&X::of(t).mul(&X::of(di))).sub(&X::of(ei));
        let w = [
            at(o[0], d[0], e[0]),
            at(o[1], d[1], e[1]),
            at(o[2], d[2], e[2]),
        ];
        let c = [
            w[1].mul(&f[2]).sub(&w[2].mul(&f[1])),
            w[2].mul(&f[0]).sub(&w[0].mul(&f[2])),
            w[0].mul(&f[1]).sub(&w[1].mul(&f[0])),
        ];
        let lhs = c.iter().fold(X::of(0.0), |s, x| s.add(&x.mul(x)));
        rhs.sub(&lhs).sign() >= 0
    })
}

/// Whether the arc of the circle `a` between `ends` runs along the circle `b` (the edge
/// `edge` over `interval`, within `h` of `b` in order round it: 0 where the edge is `b`)
/// within `reach`: the pin's coplanar-circle certificate (`CoplanarCircles::arcs_within`), in
/// closed form. A point `cA + rA u` of `a` (`u` a unit vector of its plane) is within
/// `D = |cA - cB| + |rA - rB| + √2 rB |nA × nB|` of the point `cB + rB u'` of `b`, `u'` the
/// unit projection of `u` onto `b`'s plane (`|u·nB| ≤ |nA × nB|` and `|u - u'|² ≤ 2 (u·nB)²`),
/// a map that keeps the order round the circle. So the arc is within `D` of its image, and the
/// image's ends lie within `2D + g` of the feet of the arc's ends on the edge (`g` their
/// gaps): the arc and the edge's stretch between the feet are within `2D + 2g` of each other,
/// and `2D + 2g + 2h` through `b` for an edge `h` off it. A whole circle (its ends one point)
/// runs round a closed edge within `D + h`.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn circles_run_along(
    a: &scx_curve::Circle,
    [p, q]: [Point3; 2],
    (b, h): (&scx_curve::Circle, f64),
    edge: &Curve,
    interval: &Extent1d,
    closed: bool,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, scx_curve::CurveError> {
    // the edge's distance from `b` added, rounded up; nothing added for the edge `b` itself
    let d = match circles_apart(a, b) {
        apart if h > 0.0 => scx_num::interval::round_up(apart + h),
        apart => apart,
    };
    if !d.is_finite() {
        return Ok(false);
    }
    if p.distance(q) <= reach {
        return Ok(closed && d <= reach);
    }
    let mut gap = 0.0_f64;
    for x in [p, q] {
        let inv = edge.invert_within(x, Some(interval), budget, stop)?;
        gap = gap.max(x.distance(edge.point(inv.foot().at)));
    }
    Ok((2.0 * d + 2.0 * gap) * (1.0 + gamma(2)) <= reach)
}

/// The bound `D` of [`circles_run_along`] with its rounding: every point of `a` is within it
/// of `b`, along a map that keeps the order round the circle.
fn circles_apart(a: &scx_curve::Circle, b: &scx_curve::Circle) -> f64 {
    let (fa, fb) = (a.frame(), b.frame());
    let (ca, cb) = (fa.origin(), fb.origin());
    let (ra, rb) = (a.radius().mm(), b.radius().mm());
    let tilt = fa.z().as_vec().cross(fb.z().as_vec()).length();
    let size = ca.to_vec().length() + cb.to_vec().length() + ra + rb;
    (ca.distance(cb) + (ra - rb).abs() + core::f64::consts::SQRT_2 * rb * tilt) * (1.0 + gamma(8))
        + gamma(8) * size
}

/// Whether the merge holds `q` on `side`'s edge `e`: inside it, or at a vertex it ends at.
fn held_on(ops: Operands<'_>, q: &Point, side: Side, e: EdgeId) -> bool {
    let [a, b] = &q.on;
    let on = match side {
        Side::A => a,
        Side::B => b,
    };
    on.iter().any(|o| match *o {
        On::Edge { edge, .. } => edge == e,
        On::Vertex(v) => ops
            .of(side)
            .edge(e)
            .is_some_and(|ed| ed.ends().into_iter().any(|w| w == v)),
        On::Face { .. } => false,
    })
}

/// The distance from `p` to the nearer end of the edge `ed` where that is within `reach`:
/// the foot there is outside the edge's interval, the end vertex's own coincidence, so
/// [`edge_foot`] does not give it; `p` is on the edge all the same. `None` for a collapsed
/// edge or with neither end within `reach`.
fn end_within(ed: Edge<'_>, p: Point3, reach: f64) -> Option<f64> {
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return None;
    };
    [interval.min(), interval.max()]
        .into_iter()
        .map(|t| (curve.point(t) - p).length())
        .filter(|&d| d <= reach)
        .min_by(f64::total_cmp)
}

/// Whether `p` is within coincidence of `side`'s edge `e` (as [`place`] reads a boundary).
fn on_rim(
    ops: Operands<'_>,
    ix: &Index,
    side: Side,
    e: EdgeId,
    p: Point3,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(ed) = ops.of(side).edge(e) else {
        return Ok(false);
    };
    let reach = ops.coincidence(recorded(ed.accuracy()), acc);
    on_rim_within(ix, side, ed, p, reach, budget, stop)
}

/// [`on_rim`] for the edge `ed` at the distance `reach`.
fn on_rim_within(
    ix: &Index,
    side: Side,
    ed: Edge<'_>,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    if end_within(ed, p, reach).is_some() {
        return Ok(true);
    }
    let Some(f) = edge_foot(ed, side, p, reach, budget, stop)? else {
        return Ok(false);
    };
    if f.owed.is_some() {
        ix.feet
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .insert((side, ed.id()));
    }
    Ok(f.distance <= reach)
}

/// Whether the open end `end` of the piece of `curve` over `t`, a piece with every sample along
/// the boundary edge `e` of `of`, is only where stage 2's window closed beside that edge.
///
/// Stage 2 reads a span at `read` and gives its ends by an outer bound, so an open end can
/// stand past `read`, by rounding or by how loose the bound is. It is brought back along the
/// piece to the last place, by bisection, that is within `read` of the edge and of the face:
/// what is cut off is farther from the face than stage 2 looked, and no cut lies in a piece, so
/// no contact is lost. That holds only where the piece leaves the face and the edge at one
/// place (within coincidence): a piece that leaves the edge onto the face is not at an end
/// there. `false` then, and where the end itself is within `read` of the face or no place of
/// the piece beside it is within `read` of the edge.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn left_at_rim(
    ops: Operands<'_>,
    ix: &Index,
    of: Of<'_>,
    e: EdgeId,
    curve: &Curve,
    t: Extent1d,
    end: f64,
    read: f64,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(ed) = ops.of(of.side).edge(e) else {
        return Ok(false);
    };
    let one = ops.coincidence(recorded(ed.accuracy()), acc);
    let read = read.max(one);
    let on_face = |t: f64, budget: &mut Budget| -> Result<bool, BooleanError> {
        Ok(surface_foot(of.face, of.side, curve.point(t), budget, stop)?.2 <= read)
    };
    let beside = |t: f64, budget: &mut Budget| -> Result<bool, BooleanError> {
        Ok(
            on_rim_within(ix, of.side, ed, curve.point(t), read, budget, stop)?
                && on_face(t, budget)?,
        )
    };
    ends_beside(curve, t, end, one, budget, beside, on_face)
}

/// [`left_at_rim`] on its two tests: `beside`, whether the curve's point is within the distance
/// read of the edge and the face, and `on_face`, of the face alone. `one` is the length two
/// places are one within.
pub(crate) fn ends_beside<E>(
    curve: &Curve,
    t: Extent1d,
    end: f64,
    one: f64,
    budget: &mut Budget,
    beside: impl Fn(f64, &mut Budget) -> Result<bool, E>,
    on_face: impl Fn(f64, &mut Budget) -> Result<bool, E>,
) -> Result<bool, E> {
    if beside(end, budget)? {
        return Ok(true);
    }
    if on_face(end, budget)? {
        return Ok(false);
    }
    // The last of `judge`'s samples before the end.
    let step = t.length() / f64::from(1_u32 << REFINE);
    let from = if end > t.mid() {
        end - step
    } else {
        end + step
    };
    if !beside(from, budget)? {
        return Ok(false);
    }
    let rim = last(from, end, |t| beside(t, budget))?;
    let face = last(rim, end, |t| on_face(t, budget))?;
    Ok(curve.point(rim).distance(curve.point(face)) <= one)
}

/// The last parameter from `from`, where `holds` does, towards `end`, where it does not, by
/// bisection: one where it holds.
fn last<E>(from: f64, end: f64, mut holds: impl FnMut(f64) -> Result<bool, E>) -> Result<f64, E> {
    let (mut on, mut off) = (from, end);
    for _ in 0..f64::MANTISSA_DIGITS {
        let mid = 0.5 * (on + off);
        if mid == on || mid == off {
            break;
        }
        if holds(mid)? {
            on = mid;
        } else {
            off = mid;
        }
    }
    Ok(on)
}

/// The verdict `p` alone gives against `faces`: `Keep` inside every face, `Drop` outside
/// one; `None` on or near a boundary.
fn settled(
    ops: Operands<'_>,
    ix: &Index,
    faces: &[Of<'_>],
    p: Point3,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Verdict>, BooleanError> {
    for of in faces {
        match place(ops, ix, *of, p, acc, Want::First, budget, stop)? {
            Place::Inside => {}
            Place::Outside => return Ok(Some(Verdict::Drop)),
            Place::Boundary(_) | Place::Near => return Ok(None),
        }
    }
    Ok(Some(Verdict::Keep))
}

/// The verdict on a piece from one boundary edge to another, so short that every sample is
/// within coincidence of one of them: two walls crossing in a sliver from a rim of one to a
/// rim of the other. A piece runs along an edge only with both ends on it
/// (the pin's `curve_piece_runs_along_edge`); with no edge holding both it runs along none,
/// and as no cut lies inside it, the uv of its middle against each face decides the whole of
/// it. Along an edge of a face where that edge holds one end and the other is within
/// coincidence of it.
///
/// # Errors
///
/// [`BooleanDefect::UndecidedSpan`] where the middle is on a boundary to the uv test too.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn across(
    ops: Operands<'_>,
    ix: &Index,
    faces: &[Of<'_>],
    curve: &Curve,
    t: Extent1d,
    ends: [Option<&Point>; 2],
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Verdict, BooleanError> {
    // From each end: the merge may hold a point on an edge it is beyond coincidence of.
    // (each end at its merged point where it has one, as `judge` reads it)
    let [p, q] = [(t.min(), ends[0]), (t.max(), ends[1])]
        .map(|(end, at)| at.map_or_else(|| curve.point(end), |m| m.at));
    for (from, to, at) in [(p, q, ends[1]), (q, p, ends[0])] {
        for of in faces {
            let place = place(ops, ix, *of, from, acc, Want::All, budget, stop)?;
            let Place::Boundary(edges) = place else {
                continue;
            };
            for (e, _) in edges {
                if at.is_some_and(|m| held_on(ops, m, of.side, e))
                    || on_rim(ops, ix, of.side, e, to, acc, budget, stop)?
                {
                    return Ok(Verdict::Along(of.side, e));
                }
            }
        }
    }
    let middle = curve.point(t.mid());
    if let Some(v) = collapsed(ops, faces, curve, t, ends, middle, acc) {
        return Ok(v);
    }
    let mut on = None;
    for of in faces {
        match face_foot(of.face, of.side, middle, budget, stop)?.side {
            Some(UvSide::Inside) => {}
            Some(UvSide::Outside) => return Ok(Verdict::Drop),
            Some(UvSide::Near) | None => {
                on.get_or_insert(*of);
            }
        }
    }
    on.map_or(Ok(Verdict::Keep), |of| Err(undecided(of)))
}

/// The verdict on a piece that collapses onto a vertex of one of `faces`: [`Verdict::Drop`]
/// where the curve's two ends are within coincidence of each other, one of the piece's ends
/// is cut at a point the merge holds at a vertex `v` of that face's side, and the piece's
/// middle is within coincidence of `v`. Such a piece has no span inside the face: it is `v`.
///
/// The pin reads a piece whose two ends are within the tolerance of each other as one point
/// (`curve_piece_runs_along_edge`, "Ends apart": it runs along no stretch of an edge), and
/// classifies it by its midpoint, which lands on the vertex whose ball holds it; an interval
/// whose ends then both classify to one vertex is removed
/// (`change_edge_point_class_to_near_vertex`, and `cleanup_and_validate`'s degenerate
/// interval). `PF2239`: a sphere's meridian piece 6.1e-6 long from the sphere's rim vertex to
/// a bore's seam vertex 1.01e-5 away, lying on the bore's wall with its middle 8.6e-6 from
/// the seam vertex; the pin's body has neither vertex, only the meridian's crossing of the
/// wall 1.35e-5 above. `None` for any other piece.
fn collapsed(
    ops: Operands<'_>,
    faces: &[Of<'_>],
    curve: &Curve,
    t: Extent1d,
    ends: [Option<&Point>; 2],
    middle: Point3,
    acc: Option<Accuracy>,
) -> Option<Verdict> {
    let length = curve.point(t.min()).distance(curve.point(t.max()));
    faces.iter().find_map(|of| {
        let body = ops.of(of.side);
        ends.iter().flatten().find_map(|q| {
            let [a, b] = &q.on;
            let on = if of.side == Side::A { a } else { b };
            on.iter().find_map(|o| {
                let On::Vertex(v) = *o else {
                    return None;
                };
                let vx = body.vertex(v)?;
                let reach = ops.coincidence(recorded(vx.accuracy()), acc);
                (length <= reach && middle.distance(vx.point()) <= reach).then_some(Verdict::Drop)
            })
        })
    })
}

/// The defect of a sub-span no sample decides against `of`.
fn undecided(of: Of<'_>) -> BooleanError {
    BooleanError::Defect(BooleanDefect::UndecidedSpan {
        operand: of.side.operand(),
        face: of.face.id(),
    })
}

/// What [`loop_of`] reads an open curve as.
#[derive(Debug)]
enum Loop {
    /// Its ends do not meet: an open curve.
    Open,
    /// Its ends meet: the loop, closed to the bit.
    Closed(Box<IntersectionCurve>),
    /// Its ends meet, but its curve could not be closed.
    Unclosed,
}

/// The open curve `c` read as a loop where its two ends meet within `reach` (PF1741), as the
/// pin's `plane_section_regions` joins a run whose end lies within `tol` of its start.
///
/// A circle's or an ellipse's span is taken round the whole turn: the arc added is on the
/// curve, shorter than the gap. A NURBS curve is cut to its span and clamped, so its ends are
/// its first and last control points, and the last is moved onto the first. That moves the
/// curve by at most the gap (a point of the curve is a convex combination of its control
/// points), which is recorded as the section's `near`, a bound on its distance from the
/// true section; its pcurves are dropped, for stage 5 to fit on the closed curve. A curve
/// that never leaves its start's reach (proved on its hull), and a line, a parabola or a
/// hyperbola whose ends meet, is a speck, left to [`speck`] (a thread's tangent corner,
/// `a_block_grown_from_the_start_face_owes_no_edge_foot`).
fn loop_of(c: &IntersectionCurve, reach: f64) -> Loop {
    let t = c.span;
    let start = c.curve.point(t.min());
    let gap = start.distance(c.curve.point(t.max()));
    if gap.is_nan() || gap > reach {
        return Loop::Open;
    }
    // A curve that never leaves its start's reach is a speck, no loop ([`speck`] reads it).
    if c.curve.stays_within(t.min(), t.max(), start, reach) {
        return Loop::Open;
    }
    match &c.curve {
        Curve::Circle(_) | Curve::Ellipse(_) => match Extent1d::new(t.min(), t.min() + TAU) {
            Some(span) => Loop::Closed(Box::new(IntersectionCurve {
                span,
                pcurves: [None, None],
                ..c.clone()
            })),
            None => Loop::Unclosed,
        },
        Curve::Nurbs(n) => closed_up(n, t).map_or(Loop::Unclosed, |(n, moved)| {
            Loop::Closed(Box::new(IntersectionCurve {
                curve: Curve::Nurbs(Arc::new(n)),
                near: c.near + Length::from_mm(moved),
                pcurves: [None, None],
                ..c.clone()
            }))
        }),
        _ => Loop::Open,
    }
}

/// `n` over `span`, clamped, its last control point moved onto its first (its weight kept:
/// the curve's end is that point whatever its weight, and [`joined`] scales the piece after
/// the joint to the weight before it), with the distance moved; `None` where the cut or the
/// clamp fails.
fn closed_up(n: &NurbsCurve<3>, span: Extent1d) -> Option<(NurbsCurve<3>, f64)> {
    let n = n.trimmed(span).ok()?.clamped().ok()?;
    let mut pts = n.points().to_vec();
    let moved = match pts.as_mut_slice() {
        [first, .., last] => {
            let d = Point3::from(*first).distance(Point3::from(*last));
            *last = *first;
            d
        }
        _ => return None,
    };
    let weights = n.weights().map(<[f64]>::to_vec);
    let kv = KnotVector::new(n.degree(), n.knots().to_vec()).ok()?;
    Some((NurbsCurve::new(kv, pts, weights).ok()?, moved))
}

/// The pieces of the curve over `span` between the cuts (parameter, point index), each
/// with its end points; `closed` for a closed curve whose parameter runs on by `period`
/// past its start (a conic's whole turn, or a closed B-spline [`turned`] to its first cut).
/// A stub at an open end that is within `reach` of the next cut is dropped (the cut is the
/// end): a span's `reach` is the distance it was read at ([`Span::read`]), past which the
/// window's end says nothing.
fn pieces(
    curve: &Curve,
    span: Extent1d,
    closed: bool,
    period: f64,
    cuts: &[(f64, usize)],
    reach: f64,
) -> Vec<(Extent1d, [Option<usize>; 2])> {
    let mut out = Vec::new();
    let piece = |a: f64, b: f64| Extent1d::new(a, b);
    if closed {
        match (cuts.first(), cuts.last()) {
            (Some(&(t0, i0)), Some(&(tn, i_n))) => {
                for w in cuts.windows(2) {
                    if let [(a, i), (b, j)] = *w
                        && let Some(e) = piece(a, b)
                    {
                        out.push((e, [Some(i), Some(j)]));
                    }
                }
                // A closed B-spline's last piece ends at its turned curve's end, at most: the
                // sum `t0 + period` is a few ulps off it either way, and an edge's interval
                // past a NURBS curve's knot range is refused (PF1769).
                let end = match curve.domain() {
                    ParamDomain::Bounded(d) => (t0 + period).min(d.max()),
                    _ => t0 + period,
                };
                if let Some(e) = piece(tn, end) {
                    out.push((e, [Some(i_n), Some(i0)]));
                }
            }
            _ => out.push((span, [None, None])),
        }
        return out;
    }
    let mut at = (span.min(), None);
    for &(t, i) in cuts {
        let stub = at.1.is_none() && curve.point(at.0).distance(curve.point(t)) <= reach;
        if !stub && let Some(e) = piece(at.0, t) {
            out.push((e, [at.1, Some(i)]));
        }
        at = (t, Some(i));
    }
    let end = span.max();
    let stub = at.1.is_some() && curve.point(at.0).distance(curve.point(end)) <= reach;
    if !stub && let Some(e) = piece(at.0, end) {
        out.push((e, [at.1, None]));
    }
    out
}

/// Where points are cut on a curve over a span ([`Cuts::at`]). A B-spline's windows between
/// its knots and their hull balls are read once, at the first cut a call asks for, and
/// shared by every later point along the same curve (SO1): a field path's curve has up to
/// some 574k spans, and each point read them all afresh before.
struct Cuts<'a> {
    curve: &'a Curve,
    span: &'a Extent1d,
    windows: OnceCell<Windows>,
}

impl<'a> Cuts<'a> {
    fn new(curve: &'a Curve, span: &'a Extent1d) -> Self {
        Self {
            curve,
            span,
            windows: OnceCell::new(),
        }
    }

    /// How far `p` stands past the span's end at `t` along the curve's outward tangent there;
    /// zero at a parameter inside the span, or where the curve has no direction.
    fn past_end(&self, t: f64, p: Point3) -> f64 {
        let (c, span) = (self.curve, self.span);
        let (side, way) = if t <= span.min() {
            (Approach::Above, -1.0)
        } else if t >= span.max() {
            (Approach::Below, 1.0)
        } else {
            return 0.0;
        };
        c.tangent_dir(t, side)
            .map_or(0.0, |u| (way * (p - c.point(t)).dot(u.as_vec())).max(0.0))
    }

    /// The parameter on the curve over the span of a point within `reach` of `p`, or
    /// `None`: the inversion's foot inside the span, or an end of the span the point is at.
    fn at(&self, p: Point3, reach: f64) -> Option<f64> {
        let (c, span) = (self.curve, self.span);
        if let Curve::Nurbs(n) = c {
            let w = self.windows.get_or_init(|| Windows::new(n, span));
            return nurbs_foot(n, w, p, reach);
        }
        let inv = c.invert(p, Some(span)).ok()?;
        let f = inv.foot();
        if inv.is_inside() {
            return (f.distance <= reach).then_some(f.at);
        }
        [span.min(), span.max()]
            .into_iter()
            .find(|&t| c.point(t).distance(p) <= reach)
    }
}

/// Whether `p` is a vertex of one side on an edge of the other that `q` lies on too: an
/// edge's end beside where `q` meets that edge.
fn end_on_one_edge(p: &Point, q: &Point) -> bool {
    let [pa, pb] = &p.on;
    let [qa, qb] = &q.on;
    [(pa, pb, qb), (pb, pa, qa)]
        .into_iter()
        .any(|(own, ps, qs)| {
            own.iter().any(|a| matches!(*a, On::Vertex(_)))
                && ps.iter().any(|a| {
                    let On::Edge { edge, .. } = *a else {
                        return false;
                    };
                    qs.iter()
                        .any(|b| matches!(*b, On::Edge { edge: e, .. } if e == edge))
                })
        })
}

/// Whether `p` stands beside `q`'s cut: [`end_on_one_edge`], or `p` lies on an edge `q` lies
/// on, as an end of it, or (where `line`) as any point of it: beside where `q` meets that
/// edge, `p` bounds the strip there. On a line where two
/// planes cross, every point within the reach of both lies in the band about the line an
/// oblique cut reads, and an edge crossing the band meets the line once, so a point of it in
/// the band is that meeting as an edge's end is.
///
/// Only where `q` crosses a face of the other side inside it and `p` is a contact of that
/// face too ([`touches`]): the edge's stretch between the two then lies on that face, which
/// imprints it ([`crossing_runs`]), and `p` stands beside `q`'s cut. Where `q` is on an edge
/// of the other side, the section ends there on that edge for its own reason, and a vertex
/// `p` past it on the face is a corner of its own that the section must reach
/// (booleans/21687-insert-intersect-chamfered-block-corner#7: a corner 1.5e-4 along the
/// edge from where the section meets both sides' edges).
fn on_edge_of(ops: Operands<'_>, p: &Point, q: &Point, line: bool) -> bool {
    end_on_one_edge(p, q)
        || [Side::A, Side::B]
            .into_iter()
            .zip(p.on.iter().zip(&q.on))
            .any(|(side, (ps, qs))| {
                // q crosses a face of the other side inside it, and p is a contact of that face
                let other = side.other();
                let k = usize::from(other == Side::B);
                let on_one_face = q.on.get(k).into_iter().flatten().any(|o| {
                    let On::Face { face, .. } = *o else {
                        return false;
                    };
                    ops.of(other)
                        .face(face)
                        .is_some_and(|face| touches(Of { side: other, face }, &p.on))
                });
                on_one_face
                    && qs.iter().any(|b| match *b {
                        On::Edge { edge, .. } => {
                            let ends = ops.of(side).edge(edge).map(Edge::ends);
                            ps.iter().any(|a| match *a {
                                On::Vertex(v) => ends.is_some_and(|ends| ends.contains(&v)),
                                On::Edge { edge: e, .. } => line && e == edge,
                                On::Face { .. } => false,
                            })
                        }
                        // PF2435: q at an end vertex of p's edge (the edge's own end, where
                        // the curve meets it)
                        On::Vertex(v) => ps.iter().any(|a| match *a {
                            On::Edge { edge: e, .. } => ops
                                .of(side)
                                .edge(e)
                                .is_some_and(|ed| ed.ends().contains(&v)),
                            On::Vertex(_) | On::Face { .. } => false,
                        }),
                        On::Face { .. } => false,
                    })
            })
}

/// How far off a curve, in units of a point's distance from both surfaces, a cut is looked
/// for where the surfaces cross at an angle ([`oblique_cut`]): to surfaces meeting at about
/// 7 degrees.
const OBLIQUE: f64 = 16.0;

/// The cut on the curve of `cuts` at `p`, a point within `d` of both faces' surfaces that stands more than
/// `d` off the curve: where the surfaces cross at an angle, a point within `d` of both lies
/// within `d / s` of their curve, `s` the sine of half the narrower angle between them
/// (`sqrt((1 - |cos|) / 2)`, the normals read at the curve's nearest point). `None` past
/// that, past [`OBLIQUE`] times `d`, or where a surface has no normal there.
///
/// The bound is about the curve's nearest point, a foot. An end of the span that `p` lies
/// beyond along the curve's way on is not one: the intersection runs on past it (another
/// traced curve of the pair, or a piece the span leaves), so an end stands for `p` only
/// when `p` is no further past it than `d` along the tangent, as [`Cuts::at`] takes an end
/// within `d` (PF943: a seam's crossing 1.24e-5 past a curve's end, given that end, left
/// the other seam's crossing there without its section).
fn oblique_cut(
    of: &[Of<'_>; 2],
    cuts: &Cuts<'_>,
    p: Point3,
    d: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BooleanError> {
    let Some(t) = cuts.at(p, OBLIQUE * d) else {
        return Ok(None);
    };
    let q = cuts.curve.point(t);
    if cuts.past_end(t, p) > d {
        return Ok(None);
    }
    let mut normals = [Vec3::ZERO; 2];
    for (n, o) in normals.iter_mut().zip(of) {
        let foot = face_foot(o.face, o.side, q, budget, stop)?;
        let Some(u) = o.face.surface().normal(foot.uv, [Approach::Above; 2]) else {
            return Ok(None);
        };
        *n = u.as_vec();
    }
    let [na, nb] = normals;
    let s = ((1.0 - na.dot(nb).abs()) * 0.5).max(0.0).sqrt();
    Ok((q.distance(p) * s <= d).then_some(t))
}

/// The closed B-spline `c` (its end at its start) run from `t` round to `t` again: the part
/// over `[t, end]`, then the part over `[start, t]` moved on by the domain's length
/// ([`joined`]). The parameter of every point past `t` is unchanged. `None` where the split
/// fails; a `t` at (or within rounding of) either end gives the curve itself, and one within
/// rounding of a knot is cut at that knot.
fn turned<const D: usize>(c: &NurbsCurve<D>, t: f64) -> Option<NurbsCurve<D>> {
    let d = c.domain();
    // A cut within rounding of the closing point is that point: the curve as it is.
    let near = 1e-12 * d.length();
    if t <= d.min() + near || t >= d.max() - near {
        return Some(c.clone());
    }
    // A cut within rounding of a knot is that knot (QK3c): split a few units of rounding
    // past one, the piece between kept a span the move by the domain's length rounds away,
    // and the joined knots ran together past the degree (a closed section a vertex from
    // its start, cut there).
    let t = c
        .knots()
        .iter()
        .copied()
        .filter(|k| (k - t).abs() <= near)
        .min_by(|a, b| (a - t).abs().total_cmp(&(b - t).abs()))
        .unwrap_or(t);
    let (head, tail) = c.split(t).ok()?;
    joined(&tail, &head)
}

/// `a` then `b`, which starts where `a` ends: `b`'s parameter moved on to start at `a`'s
/// end, joined there by a knot of multiplicity `p` (the curve is continuous there, as both
/// pass through the joint). `b`'s first control point is dropped for `a`'s last; they are
/// the one point the two meet at. `None` for unlike degrees or rational forms, or knots
/// that do not form a vector.
fn joined<const D: usize>(a: &NurbsCurve<D>, b: &NurbsCurve<D>) -> Option<NurbsCurve<D>> {
    let p = a.degree();
    if b.degree() != p || a.is_rational() != b.is_rational() {
        return None;
    }
    let (da, db) = (a.domain(), b.domain());
    let shift = da.max() - db.min();
    let (ak, bk) = (a.knots(), b.knots());
    // `a`'s knots but its last `p + 1`, the joint `p` times, `b`'s past its first `p + 1`,
    // moved on.
    let mut knots: Vec<f64> = ak.get(..ak.len().checked_sub(p + 1)?)?.to_vec();
    knots.extend(core::iter::repeat_n(da.max(), p));
    knots.extend(bk.get(p + 1..)?.iter().map(|k| k + shift));
    let kv = KnotVector::new(p, knots).ok()?;
    let mut points: Vec<[f64; D]> = a.points().to_vec();
    points.extend(b.points().get(1..)?.iter().copied());
    if a.is_rational() {
        // `b`'s weights scaled so its first is `a`'s last, the joint's one weight: a rational
        // curve's weights scaled all alike are the same curve, so `b` is kept as it is where
        // its own first weight differs (a loop closed by [`closed_up`], PF1741). The scale is
        // one, and the weights unchanged to the bit, where the two weights agree.
        let mut w: Vec<f64> = a.weights()?.to_vec();
        let wb = b.weights()?;
        let k = w.last()? / wb.first()?;
        w.extend(wb.get(1..)?.iter().map(|x| x * k));
        return NurbsCurve::new(kv, points, Some(w)).ok();
    }
    NurbsCurve::new(kv, points, None).ok()
}

/// How far apart in uv (relative to the coordinates' size) two pcurve ends may stand and
/// still be one point: the general intersector gives an arc's end at a node the node's uv,
/// so ends that meet are the same bits but for rounding.
const UV_MEET: f64 = 1e-12;

/// Whether the uv points `p` and `q` are one point, within [`UV_MEET`].
fn uv_meet(p: [f64; 2], q: [f64; 2]) -> bool {
    let size = 1.0 + p[0].abs().max(p[1].abs());
    (p[0] - q[0]).abs().max((p[1] - q[1]).abs()) <= UV_MEET * size
}

/// A branch's pcurve as a B-spline, where it is one (an exact chart inverse is not, and
/// is carried no further: the surface it lies on has its exact pcurve).
fn nurbs2(pc: Curve2) -> Option<NurbsCurve<2>> {
    match pc {
        Curve2::Nurbs(n) => Some(Arc::unwrap_or_clone(n)),
        _ => None,
    }
}

/// `a` then `b` as [`joined`] joins two arcs' 3D curves, where `b` starts where `a` ends in
/// uv: across a seam of the surface the two jump by a period, and no pcurve is kept.
fn joined_on(a: &NurbsCurve<2>, b: &NurbsCurve<2>) -> Option<NurbsCurve<2>> {
    let (da, db) = (a.domain(), b.domain());
    let end = a.point(da.max(), Approach::Below).ok()?;
    let start = b.point(db.min(), Approach::Above).ok()?;
    uv_meet(end, start).then(|| joined(a, b)).flatten()
}

/// Whether the pcurve `n` ends in uv where it starts.
fn closes(n: &NurbsCurve<2>) -> bool {
    let d = n.domain();
    match (
        n.point(d.min(), Approach::Above),
        n.point(d.max(), Approach::Below),
    ) {
        (Ok(p), Ok(q)) => uv_meet(p, q),
        _ => false,
    }
}

/// The parameter of the point of the B-spline `n` over its windows `w` nearest `p`, where
/// it is within `reach` of `p`; `None` otherwise. Each knot span is searched apart: a line
/// segment (degree 1, the field path's chords) by its exact foot, any other from each
/// least of `SAMPLES` samples by Newton's method on `(C - p) . C'`, kept inside the span.
fn nurbs_foot(n: &NurbsCurve<3>, w: &Windows, p: Point3, reach: f64) -> Option<f64> {
    const SAMPLES: usize = 16;
    let at = |t: f64| {
        n.point(t, Approach::Above)
            .ok()
            .map(|[x, y, z]| Point3::new(x, y, z))
    };
    let breaks = &w.breaks;
    let mut best: Option<(f64, f64)> = None;
    let offer = |t: f64, best: &mut Option<(f64, f64)>| {
        if let Some(q) = at(t) {
            let d = q.distance(p);
            if best.is_none_or(|(_, e)| d < e) {
                *best = Some((t, d));
            }
        }
    };
    let order = w.order(p);
    for (lb, j) in order {
        if lb > best.map_or(reach, |(_, e)| e.min(reach)) {
            break;
        }
        let (Some(&a), Some(&b)) = (breaks.get(j), breaks.get(j + 1)) else {
            continue;
        };
        if n.degree() == 1 {
            let (Some(qa), Some(qb)) = (at(a), at(b)) else {
                continue;
            };
            let ab = qb - qa;
            let l2 = ab.dot(ab);
            let s = if l2 > 0.0 {
                ((p - qa).dot(ab) / l2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            offer(a + (b - a) * s, &mut best);
            continue;
        }
        let ts: Vec<f64> = (0..=SAMPLES)
            .map(|k| a + (b - a) * (k as f64 / SAMPLES as f64))
            .collect();
        let ds: Vec<f64> = ts
            .iter()
            .map(|&t| at(t).map_or(f64::INFINITY, |q| q.distance(p)))
            .collect();
        for (k, (&t0, &d0)) in ts.iter().zip(&ds).enumerate() {
            let left = k.checked_sub(1).and_then(|i| ds.get(i)).copied();
            let right = ds.get(k + 1).copied();
            if left.is_some_and(|l| l < d0) || right.is_some_and(|r| r < d0) {
                continue;
            }
            let mut t = t0;
            for _ in 0..32 {
                let Ok([c, d1, d2]) = n.derivs::<3>(t, Approach::Above) else {
                    break;
                };
                let r = [c[0] - p.x, c[1] - p.y, c[2] - p.z];
                let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
                let f = dot(r, d1);
                let df = dot(d1, d1) + dot(r, d2);
                if df.is_nan() || df <= 0.0 {
                    break;
                }
                let next = (t - f / df).clamp(a, b);
                let done = (next - t).abs() <= 1e-15 * (b - a).max(1.0);
                t = next;
                if done {
                    break;
                }
            }
            offer(t, &mut best);
        }
    }
    best.filter(|&(_, d)| d <= reach).map(|(t, _)| t)
}

/// A B-spline's windows over a span: the breaks (the span's ends and the distinct knots
/// inside it) and, for each window between two, the ball about the centroid of its knot
/// span's `degree + 1` control points through the farthest of them. A polynomial span lies
/// in their hull, so in that ball. A rational span has no such hull read here and gets no
/// ball (its bound is 0).
struct Windows {
    breaks: Vec<f64>,
    balls: Vec<Option<(Point3, f64)>>,
}

impl Windows {
    fn new(n: &NurbsCurve<3>, span: &Extent1d) -> Self {
        let (lo, hi) = (span.min(), span.max());
        let mut breaks = vec![lo];
        for &k in n.knots() {
            if k > lo && k < hi && breaks.last().is_some_and(|&l| k > l) {
                breaks.push(k);
            }
        }
        breaks.push(hi);
        let knots = n.knots();
        let points = n.points();
        let deg = n.degree();
        let ball = |a: f64| -> Option<(Point3, f64)> {
            if n.is_rational() {
                return None;
            }
            let i = knots.partition_point(|&k| k <= a).saturating_sub(1);
            let i = i.clamp(deg, points.len().saturating_sub(1));
            let cps = points.get(i.saturating_sub(deg)..=i)?;
            let mut c = [0.0; 3];
            for q in cps {
                for (ck, qk) in c.iter_mut().zip(q.iter()) {
                    *ck += qk;
                }
            }
            let m = cps.len() as f64;
            let c = Point3::new(c[0] / m, c[1] / m, c[2] / m);
            let r = cps
                .iter()
                .map(|q| c.distance(Point3::new(q[0], q[1], q[2])))
                .fold(0.0, f64::max);
            Some((c, r))
        };
        let balls = breaks
            .windows(2)
            .map(|w| w.first().and_then(|&a| ball(a)))
            .collect();
        Self { breaks, balls }
    }

    /// The windows in the order of a lower bound of their distance from `p`, each with that
    /// bound: no point of a window's ball is nearer `p` than its centre's distance less its
    /// radius (less a rounding margin). Searching the nearest first lets `nurbs_foot` stop
    /// at the first window whose bound passes the best distance found: the answer is the
    /// same, as no point of that window or a later one can be nearer.
    ///
    /// The order is lazy: the windows wait in a heap keyed by `(bound, index)`, the bound
    /// keyed as [`f64::total_cmp`] orders it, and come out least first, so a search that
    /// stops after a few windows never sorts the rest (SO1). The keys are distinct (the
    /// index), so the sequence is the one a sort by that pair gives.
    fn order(&self, p: Point3) -> SpanOrder {
        let bound = |ball: &Option<(Point3, f64)>| -> f64 {
            let Some((c, r)) = *ball else {
                return 0.0;
            };
            let lb = c.distance(p) - r;
            // Rounding of the centroid, radius and distance stays far inside this margin.
            let lb = lb - 1e-12 * (c.distance(p) + r + 1.0);
            if lb.is_finite() { lb.max(0.0) } else { 0.0 }
        };
        let keys: Vec<Reverse<(i64, usize)>> = self
            .balls
            .iter()
            .enumerate()
            .map(|(j, b)| Reverse((total_key(bound(b)), j)))
            .collect();
        SpanOrder(BinaryHeap::from(keys))
    }
}

/// [`Windows::order`]'s windows still to visit, least `(bound, index)` on top.
struct SpanOrder(BinaryHeap<Reverse<(i64, usize)>>);

impl Iterator for SpanOrder {
    type Item = (f64, usize);

    fn next(&mut self) -> Option<(f64, usize)> {
        self.0.pop().map(|Reverse((k, j))| (from_total_key(k), j))
    }
}

/// `x` as an integer ordered as [`f64::total_cmp`] orders the floats (the same mapping):
/// its bits, with every bit but the sign flipped on a negative.
fn total_key(x: f64) -> i64 {
    let b = x.to_bits().cast_signed();
    b ^ ((b >> 63).cast_unsigned() >> 1).cast_signed()
}

/// The float [`total_key`] maps to `k`: the flip keeps the sign, so it is its own inverse.
fn from_total_key(k: i64) -> f64 {
    let k = (k ^ ((k >> 63).cast_unsigned() >> 1).cast_signed()).cast_unsigned();
    f64::from_bits(k)
}

/// The lattice over a face's uv box [`same_sphere`] tries for a point inside both faces:
/// `SAME_SPHERE_LATTICE` squared cell middles.
pub(crate) const SAME_SPHERE_LATTICE: u32 = 8;

/// The most points beside the region [`same_sphere`] names.
const SAME_SPHERE_POINTS: usize = 4;

/// Two faces on one sphere made in frames whose axes differ (brep-bench's half-balls: the
/// upper half of a ball united with its half at `x > 0` made about the `x` axis), which the
/// closed forms leave `General` (their uv map into each other by a rotation, and the overlap
/// of two latitude and longitude patches is no rectangle of either's): the region they share,
/// as points inside both faces, each on `a` and on `b`.
///
/// **One sphere is decided.** The centres `d` apart and the radii differing by `dr`, the two
/// are one surface within the coincidence where `d + dr <= reach`, as the closed forms read
/// two spheres whose axes agree; their deviation is at most that everywhere. The region's
/// outline is the faces' own edges, each lying on the other surface (stage 2 finds them
/// as it does for any coincident pair); the points place the region for the readers that ask
/// at points (the faces' sense, the guard) and decide nothing else, as the general
/// intersector's `InBothFaces` answer is read. They are the middles of a lattice's cells over
/// each face's uv box, `a`'s first, whose point is proved inside that face
/// ([`Face::contains_uv`]) and whose foot on the other sphere (its closed form) is inside the
/// other face's box and proved inside it. `None` for any other pair, or where no lattice
/// point is in both (a region too small for the lattice, or none): the pair goes on to the
/// general intersector as before.
///
/// # Errors
///
/// [`BooleanError::Exhausted`]: one unit per lattice point tried.
fn same_sphere(
    [sa, sb]: [&Surface; 2],
    faces: [Face<'_>; 2],
    [ua, ub]: [&Extent2d; 2],
    reach: f64,
    budget: &mut Budget,
) -> Result<Option<SharedRegion>, BooleanError> {
    let (Surface::Sphere(ka), Surface::Sphere(kb)) = (sa, sb) else {
        return Ok(None);
    };
    let d = (ka.frame().origin() - kb.frame().origin()).length();
    let dr = (ka.radius().mm() - kb.radius().mm()).abs();
    if d + dr > reach || (d + dr).is_nan() {
        return Ok(None);
    }
    in_both(faces, [ua, ub], budget, |_, turned, uv| {
        let (kf, kt, bt) = if turned { (kb, ka, ua) } else { (ka, kb, ub) };
        Ok(match kt.invert(kf.point(uv), Some(bt)) {
            Inversion::Inside(foot) => Some(foot.at),
            Inversion::Outside(_) => None,
        })
    })
}

/// The region two faces on one surface share, as [`SharedRegion::InBothFaces`]: the middles
/// of a [`SAME_SPHERE_LATTICE`] lattice's cells over each face's uv box `[ua, ub]`, `a`'s
/// first, whose point is proved inside that face ([`Face::contains_uv`]) and whose image on
/// the other face (`to_other(budget, turned, uv)`, `turned` where the point is `b`'s; `None` where it
/// has none there) is proved inside that face too; at most [`SAME_SPHERE_POINTS`]. `None`
/// where no lattice point is in both. The caller has proved the surfaces one within the
/// coincidence, so a point inside both faces is in the region they share; the points place
/// it for the readers that ask at points ([`same_sense`], the guard), the faces' own edges
/// lying on each other outline it ([`same_sphere`], `reading::own_uv`).
///
/// # Errors
///
/// [`BooleanError::Exhausted`]: one unit per lattice point tried; `to_other`'s.
pub(crate) fn in_both(
    faces: [Face<'_>; 2],
    [ua, ub]: [&Extent2d; 2],
    budget: &mut Budget,
    mut to_other: impl FnMut(&mut Budget, bool, Point2) -> Result<Option<Point2>, BooleanError>,
) -> Result<Option<SharedRegion>, BooleanError> {
    let [fa, fb] = faces;
    let mut at: Vec<[Point2; 2]> = Vec::new();
    let n = SAME_SPHERE_LATTICE;
    for (from, bf, to, turned) in [(fa, ua, fb, false), (fb, ub, fa, true)] {
        let (lo, hi) = (bf.min(), bf.max());
        for i in 0..n * n {
            if at.len() >= SAME_SPHERE_POINTS {
                break;
            }
            budget.charge(1)?;
            let (s, t) = (
                (f64::from(i % n) + 0.5) / f64::from(n),
                (f64::from(i / n) + 0.5) / f64::from(n),
            );
            let uv = Point2::new(lo.x + s * (hi.x - lo.x), lo.y + t * (hi.y - lo.y));
            if from.contains_uv(uv) != Some(UvSide::Inside) {
                continue;
            }
            let Some(foot) = to_other(budget, turned, uv)? else {
                continue;
            };
            if to.contains_uv(foot) != Some(UvSide::Inside) {
                continue;
            }
            at.push(if turned { [foot, uv] } else { [uv, foot] });
        }
    }
    Ok((!at.is_empty()).then_some(SharedRegion::InBothFaces(at)))
}

/// Whether the faces' normals agree over `o`: at the first of a polygon's centroid and vertices
/// where both have one (the polygons are matched vertex for vertex, so their centroids are
/// one point too), or of the points beside a region the faces bound.
fn same_sense(sa: &Surface, sb: &Surface, o: &SharedRegion) -> bool {
    let at: Vec<[Point2; 2]> = match o {
        SharedRegion::Polygon(Overlap { on_a, on_b }) => analytic::centroid(on_a)
            .into_iter()
            .zip(analytic::centroid(on_b))
            .chain(on_a.iter().copied().zip(on_b.iter().copied()))
            .map(|(a, b)| [a, b])
            .collect(),
        SharedRegion::InBothFaces(at) => at.clone(),
    };
    for [ua, ub] in at {
        let normal = |s: &Surface, uv| s.normal(uv, [Approach::Above; 2]);
        if let (Some(na), Some(nb)) = (normal(sa, ua), normal(sb, ub)) {
            return na.as_vec().dot(nb.as_vec()) > 0.0;
        }
    }
    true
}

/// The deepest bisection of a pair's shared box in [`apart`]: at most
/// `2^(APART_DEPTH + 1) - 1` boxes, one work unit each.
const APART_DEPTH: u32 = 8;

/// The least and greatest `|t|` over `[lo, hi]`.
fn abs_range(lo: f64, hi: f64) -> [f64; 2] {
    let near = if lo <= 0.0 && 0.0 <= hi {
        0.0
    } else {
        lo.abs().min(hi.abs())
    };
    [near, lo.abs().max(hi.abs())]
}

/// The box `x` in `f`'s coordinates, `[lo, hi]` per axis: the box of its corners'
/// coordinates, which holds every point of `x` (a box is the hull of its corners and the
/// map is affine). With a bound on the coordinates' size, for the rounding slack.
fn local(f: &Frame, x: &Extent3d) -> ([[f64; 2]; 3], f64) {
    let o = f.origin();
    let axes = [f.x().as_vec(), f.y().as_vec(), f.z().as_vec()];
    let mut out = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    let mut size: f64 = 0.0;
    for c in x.corners() {
        let d = c - o;
        size = size.max(c.x.abs() + o.x.abs() + c.y.abs() + o.y.abs() + c.z.abs() + o.z.abs());
        for (r, a) in out.iter_mut().zip(axes) {
            let t = d.dot(a);
            r[0] = r[0].min(t);
            r[1] = r[1].max(t);
        }
    }
    (out, size)
}

/// An enclosure `[lo, hi]` of `g` over the box `x`, where `g` is a function zero exactly on
/// the surface `s` and 1-Lipschitz (so `|g(p)|` is at most `p`'s distance from `s`), with
/// the size of the numbers it is computed from; `None` for a NURBS surface.
///
/// In the kind's frame, with `rho` the distance from the z axis and `h` the height (along the
/// frame's z times the sense, as the kind's point is): a plane
/// `h`; a cylinder `rho - r`; a sphere `|p| - r`; a cone `rho cos(a) - h sin(a) - r cos(a)`
/// (the signed distance in the half-plane of `(rho, h)` from the line `rho = r + h tan(a)`,
/// whose part at `rho >= 0` is the one nappe the cone has); a torus
/// `hypot(rho - R, h) - r` (a ring torus, `r < R`, which the kind enforces: a spindle's
/// inner part is not this zero set). Each is monotone in `|x|`, `|y|`, `rho`, `h` or `|rho - R|`,
/// so the ends of those ranges over the box give its range.
fn level_range(s: &Surface, x: &Extent3d) -> Option<([f64; 2], f64)> {
    let frame = match s {
        Surface::Plane(k) => k.frame(),
        Surface::Cylinder(k) => k.frame(),
        Surface::Cone(k) => k.frame(),
        Surface::Sphere(k) => k.frame(),
        Surface::Torus(k) => k.frame(),
        _ => return None,
    };
    let ([lx, ly, lz], size) = local(frame, x);
    let [ax, bx] = abs_range(lx[0], lx[1]);
    let [ay, by] = abs_range(ly[0], ly[1]);
    let rho = [fmath::hypot(ax, ay), fmath::hypot(bx, by)];
    Some(match s {
        Surface::Plane(_) => (lz, size),
        Surface::Cylinder(k) => {
            let r = k.radius().mm();
            ([rho[0] - r, rho[1] - r], size + r)
        }
        Surface::Sphere(k) => {
            let r = k.radius().mm();
            let [az, bz] = abs_range(lz[0], lz[1]);
            let d = [fmath::hypot(rho[0], az), fmath::hypot(rho[1], bz)];
            ([d[0] - r, d[1] - r], size + r)
        }
        Surface::Cone(k) => {
            let r = k.radius().mm();
            let (sin, cos) = fmath::sin_cos(k.half_angle());
            // The height runs along the frame's z times the sense (a reversed cone's `v`
            // runs down its frame's z, so its nappe is the mirror of the forward one's).
            let sign = k.sense().sign();
            let [hs0, hs1] = [sign * lz[0] * sin, sign * lz[1] * sin];
            let (hs_lo, hs_hi) = (hs0.min(hs1), hs0.max(hs1));
            (
                [
                    rho[0] * cos - hs_hi - r * cos,
                    rho[1] * cos - hs_lo - r * cos,
                ],
                size + r,
            )
        }
        Surface::Torus(k) => {
            let (big, r) = (k.major().mm(), k.minor().mm());
            let [ar, br] = abs_range(rho[0] - big, rho[1] - big);
            let [az, bz] = abs_range(lz[0], lz[1]);
            (
                [fmath::hypot(ar, az) - r, fmath::hypot(br, bz) - r],
                size + big + r,
            )
        }
        _ => return None,
    })
}

/// Whether `s` has no point within `reach` of the box `x`, by [`level_range`] outside
/// `[-reach, reach]` with a slack for the rounding of the frame's coordinates.
fn clear_of(s: &Surface, x: &Extent3d, reach: f64) -> bool {
    level_range(s, x).is_some_and(|([lo, hi], size)| {
        let slack = 64.0 * f64::EPSILON * (1.0 + size);
        lo > reach + slack || hi < -(reach + slack)
    })
}

/// The two halves of `x` across its longest side.
fn halves(x: Extent3d) -> Option<[Extent3d; 2]> {
    let (lo, hi) = (x.min(), x.max());
    let s = x.size();
    let (mut a, mut b) = (hi, lo);
    if s.x >= s.y && s.x >= s.z {
        let m = 0.5 * (lo.x + hi.x);
        a.x = m;
        b.x = m;
    } else if s.y >= s.z {
        let m = 0.5 * (lo.y + hi.y);
        a.y = m;
        b.y = m;
    } else {
        let m = 0.5 * (lo.z + hi.z);
        a.z = m;
        b.z = m;
    }
    Some([
        Extent3d::from_corners(lo, a)?,
        Extent3d::from_corners(b, hi)?,
    ])
}

/// Whether two faces provably have no points within `reach` of each other (72
/// §14.30): asked of a pair with no closed form before refusing it, so a pair whose
/// boxes meet but whose faces do not is dropped instead.
///
/// The faces lie in their boxes `xa` and `xb`. Two points `p` of `a` and `q` of `b` within
/// `reach` both lie in the boxes each grown by `reach`, and there `p` is on `sa` and within
/// `reach` of `sb`. So if every piece of a cover of the grown boxes' overlap is clear of one
/// of the surfaces by more than `reach` ([`clear_of`]), there are no such points. The
/// overlap is bisected across its longest side, depth first, down to [`APART_DEPTH`]; the
/// first piece at that depth clear of neither is the answer (it may touch). `None` is the
/// proof that the faces do not touch; a piece is only "not proved", the region the refusal
/// names.
fn apart(
    sa: &Surface,
    xa: Extent3d,
    sb: &Surface,
    xb: Extent3d,
    reach: f64,
    budget: &mut Budget,
) -> Result<Option<Extent3d>, BooleanError> {
    let (Some(ga), Some(gb)) = (xa.expanded(reach), xb.expanded(reach)) else {
        return Ok(Some(xa.intersect(xb).unwrap_or_else(|| xa.union(xb))));
    };
    let Some(shared) = ga.intersect(gb) else {
        return Ok(None);
    };
    let mut stack = vec![(shared, 0)];
    while let Some((x, depth)) = stack.pop() {
        budget.charge(1)?;
        if clear_of(sa, &x, reach) || clear_of(sb, &x, reach) {
            continue;
        }
        if depth >= APART_DEPTH {
            return Ok(Some(x));
        }
        let Some([lo, hi]) = halves(x) else {
            return Ok(Some(x));
        };
        stack.push((hi, depth + 1));
        stack.push((lo, depth + 1));
    }
    Ok(None)
}

/// A pair's answer as this stage reads it, from the closed forms or the general
/// intersector: curves (each with whether it is closed), isolated points and coincident
/// pieces.
struct Found {
    curves: Vec<(IntersectionCurve, bool)>,
    /// Each curve's B-spline pcurves as [`Section::pcurves`] holds them, in `curves`'
    /// order.
    given: Vec<[Option<NurbsCurve<2>>; 2]>,
    /// Each curve's sampled deviation where its branch was taken by the pin's sampled span
    /// test ([`general::sampled_deviation`], `Owed::TracedSpan`), in `curves`' order; `None` where
    /// its certificate holds.
    sampled: Vec<Option<Measured>>,
    /// Each curve's [`Stated`] bounds, in `curves`' order; `None` for a closed form.
    stated: Vec<Option<Stated>>,
    /// Each curve's bounds on its distance from the faces' own surfaces' crossing piece by
    /// piece, where its sides were read through nets ([`Certificate::definitions`], row
    /// PF2656), in `curves`' order: [`sections`] takes each section's from the pieces it
    /// meets. `None` elsewhere.
    defs: Vec<Option<Definitions>>,
    points: Vec<Point3>,
    /// Where curves cross, the surfaces tangent there (two equal cylinders whose axes
    /// meet): the curves are cut there, and the point is a vertex of each piece.
    branches: Vec<Point3>,
    coincident: Vec<SharedRegion>,
}

/// Each closed form's curve with whether it is closed: a whole circle or ellipse, or a
/// nodal pair's lobe over its whole domain, its ends one point to the bit.
fn closed_curves(curves: Vec<IntersectionCurve>) -> Vec<(IntersectionCurve, bool)> {
    curves
        .into_iter()
        .map(|c| {
            let closed = match &c.curve {
                Curve::Circle(_) | Curve::Ellipse(_) => c.span.length() >= FULL_TURN,
                // A loop through a node (a nodal pair's lobe): over its whole
                // domain, its ends the same point to the bit.
                Curve::Nurbs(n) => {
                    let d = n.domain();
                    c.span == d
                        && matches!(
                            (n.point(d.min(), Approach::Above), n.point(d.max(), Approach::Below)),
                            (Ok(p), Ok(q)) if p == q
                        )
                }
                _ => false,
            };
            (c, closed)
        })
        .collect()
}

/// The points where the surfaces are tangent: a branch point the curves are cut at.
fn tangent_points(points: &[analytic::IntersectionPoint]) -> Vec<Point3> {
    points
        .iter()
        .filter(|p| p.contact == Contact::Tangent)
        .map(|p| p.point)
        .collect()
}

impl Found {
    /// The closed forms' answer; `None` for a kind of answer this stage does not read.
    fn closed(answer: Intersection) -> Option<Self> {
        let (curves, points, branches, coincident) = match answer {
            Intersection::Empty => (Vec::new(), Vec::new(), Vec::new(), Vec::new()),
            Intersection::Coincident(pieces) => {
                let shared = pieces.into_iter().map(SharedRegion::Polygon).collect();
                (Vec::new(), Vec::new(), Vec::new(), shared)
            }
            Intersection::Pieces { curves, points } => (
                closed_curves(curves),
                points.iter().map(|p| p.point).collect(),
                tangent_points(&points),
                Vec::new(),
            ),
            // An extrusion partly in a plane (the pin's `plane_patch`, PT64c): the pieces
            // where the surfaces are one are coincident regions, as for
            // `Intersection::Coincident`, and the curves and points elsewhere sections and
            // touches, as for `Intersection::Pieces`; stage 4 reads both of one pair.
            Intersection::Mixed {
                overlaps,
                curves,
                points,
            } => (
                closed_curves(curves),
                points.iter().map(|p| p.point).collect(),
                tangent_points(&points),
                overlaps.into_iter().map(SharedRegion::Polygon).collect(),
            ),
            _ => return None,
        };
        Some(Self {
            // The pcurves a closed form knows exactly (a plane against a screwed line wall,
            // PF1577); stage 5 fits the rest.
            given: curves
                .iter()
                .map(|(c, _)| c.pcurves.clone().map(|p| p.map(|p| p.curve)))
                .collect(),
            sampled: vec![None; curves.len()],
            stated: vec![None; curves.len()],
            defs: vec![None; curves.len()],
            curves,
            points,
            branches,
            coincident,
        })
    }

    /// One region the faces share and nothing else: two faces on one surface.
    fn shared(region: SharedRegion) -> Self {
        Self {
            curves: Vec::new(),
            given: Vec::new(),
            sampled: Vec::new(),
            stated: Vec::new(),
            defs: Vec::new(),
            points: Vec::new(),
            branches: Vec::new(),
            coincident: vec![region],
        }
    }

    /// The closed forms' answer to a pair with a NURBS face read as the plane or cylinder it
    /// is: each curve states the readings' bound ([`Answer::bound`]), and has no pcurve in a
    /// net's uv (stage 5 fits one).
    fn read(answer: &Answer) -> Option<Self> {
        let mut found = Self::closed(answer.met.clone())?;
        // A twisted net's coincidence, placed by points inside both faces (PF2538).
        found.coincident.extend(answer.in_both.clone());
        // A pcurve in the reading's uv is none in the net's.
        found.given.fill([None, None]);
        for (c, _) in &mut found.curves {
            c.pcurves = [None, None];
        }
        let stated = answer.bound().map(|curve| Stated {
            curve,
            on_surface: [0.0; 2],
            definitions: None,
        });
        found.stated.fill(stated);
        Some(found)
    }

    /// The general intersector's answer: each 3D B-spline over its knots' domain, with the
    /// pcurves traced beside it (stage 5 writes them where a surface has no exact pcurve;
    /// a join keeps a side's only where both arcs' run on in uv, and a closed curve's only
    /// where it closes in uv), its touches and coincident pieces. A seam or pole node splits a branch only because one surface's
    /// uv is not continuous there; the 3D curve is, so the two arcs at such a node are
    /// joined into one curve, and an arc that comes back to its own start is a closed loop.
    /// Ends at crossings (and at any node not joined) are cut there by the merged points as
    /// any curve's are, or the piece is loose. The intersector is asked for
    /// `Resolution::approx` (half the zone). A branch whose certificate is still looser
    /// (the march's, beside a node) is taken by the pin's own test instead, its spans
    /// sampled against the same bar ([`general::sampled_deviation`], BO40), and kept Sampled
    /// (`Owed::TracedSpan`); one that fails the samples too is refused `Uncertified`: with
    /// the whole zone as the bar the later stages built wrong or undecided bodies (73
    /// §25.2, §27). `surfaces` are the two the branches were traced on. With `owed`, the answer
    /// is sampled ([`general::intersect_sampled`]): every branch is kept Sampled at what its
    /// certificate bounds.
    fn traced(
        t: Traced,
        res: Resolution,
        seams: [[Option<f64>; 2]; 2],
        surfaces: [&Surface; 2],
        owed: Option<Owed>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, SsiError> {
        let tol = res.approx();
        let mut arcs: Vec<Arc3> = Vec::with_capacity(t.branches.len());
        for mut b in t.branches {
            let contact = b.contact();
            let c = &b.certificate;
            let loose = c.curve.to_surfaces() > tol
                || c.on_surface
                    .iter()
                    .any(|o| matches!(o, OnSurface::Within(w) if *w > tol));
            // A speck (every control point within `tol` of its first, PF2728) whose pcurves
            // both hold within `tol`, only its curve's bound loose: no span of a section at the
            // resolution, nothing a refit could carry. It goes on as traced, stating its
            // certificate: one met at a node or across a rim is dropped there (PF2118), and the
            // sections drop one lying at a merged point. A speck with a pcurve off its surface
            // is not known to lie on it, and goes to the refit as before (a blend's crease
            // past a round's end, `bands_past_end`, has one 3.7 off).
            let pcurves_hold = c.on_surface.iter().all(|o| match o {
                OnSurface::Exact => true,
                OnSurface::Within(w) => *w <= tol,
            });
            let speck = loose && pcurves_hold && is_speck(&b.curve, tol.mm());
            let sampled = if loose && !speck {
                let Some((curve, pcurves, dev)) = refit(
                    &b.curve,
                    &b.pcurves,
                    b.contact(),
                    surfaces,
                    tol.mm(),
                    budget,
                    stop,
                )?
                else {
                    return Err(uncertified(&b.curve));
                };
                b.curve = Arc::new(curve);
                b.pcurves = pcurves;
                Some(dev)
            } else {
                owed.map(|owed| {
                    let Stated {
                        curve, on_surface, ..
                    } = Stated::of(c);
                    let [p, q] = on_surface;
                    // A NaN side is kept as NaN (refused below), never dropped by `max`.
                    let dev = [p, q].into_iter().fold(curve.to_surfaces().mm(), |m, d| {
                        if m.is_nan() || d.is_nan() {
                            f64::NAN
                        } else {
                            m.max(d)
                        }
                    });
                    Taken { dev, owed }
                })
            };
            // A deviation that is no accuracy (NaN, infinite) is a branch the samples did
            // not pass: refused as the refit's failure is, never recorded exact (PF1570).
            let sampled = sampled
                .map(|t| Measured::of(t).ok_or_else(|| uncertified(&b.curve)))
                .transpose()?;
            let node = |e: End| match e {
                End::Node(k) => t.nodes.get(k).filter(|n| joins(n.kind)).map(|_| k),
                End::Rim(_) => None,
            };
            let d = b.curve.domain();
            let at = |t: f64| b.curve.point(t, Approach::Above).ok();
            // Both ends on the boxes' rims at one point: the rim there is a periodic box's
            // seam (the box is one period), which the curve crosses; in space it is a loop.
            let rims = match b.ends {
                Ends::Open { start, end } => [start, end].map(|e| matches!(e, End::Rim(_))),
                Ends::Closed => [false, false],
            };
            let (ends, closed) = match b.ends {
                Ends::Open {
                    start: End::Rim(_),
                    end: End::Rim(_),
                } => match (at(d.min()), at(d.max())) {
                    (Some(p), Some(q)) if dist(p, q) <= tol.mm() => ([None, None], true),
                    _ => ([None, None], false),
                },
                Ends::Open { start, end } => ([node(start), node(end)], false),
                Ends::Closed => ([None, None], true),
            };
            let [pa, pb] = b.pcurves;
            let defs = if sampled.is_some() {
                None
            } else {
                b.certificate.definitions.clone()
            };
            arcs.push(Arc3 {
                curve: Arc::unwrap_or_clone(b.curve),
                pcurves: [pa, pb].map(|p| nurbs2(p).filter(|n| n.domain() == d)),
                // A refitted branch states its sampled deviation (read as Sampled where the
                // edge and its uses are written), a certified one its certificate.
                stated: sampled.map_or_else(
                    || Stated::of(&b.certificate),
                    |m| Stated {
                        curve: CurveBound::ToSurfaces(m.acc.length()),
                        on_surface: [m.mm(), m.mm()],
                        definitions: None,
                    },
                ),
                defs,
                contact,
                ends,
                rims,
                closed,
                sampled,
            });
        }
        // Join at each seam or pole node met by exactly one arc's end and another's (or
        // the same arc's) start, in node order. Each node scans the arcs: a unit and a stop
        // poll a node (PF1443).
        for k in 0..t.nodes.len() {
            budget.charge(1)?;
            stop.check()?;
            let at_end: Vec<usize> = (0..arcs.len())
                .filter(|&i| arcs.get(i).is_some_and(|a| a.ends[1] == Some(k)))
                .collect();
            let at_start: Vec<usize> = (0..arcs.len())
                .filter(|&i| arcs.get(i).is_some_and(|a| a.ends[0] == Some(k)))
                .collect();
            let (&[i], &[j]) = (at_end.as_slice(), at_start.as_slice()) else {
                continue;
            };
            if i == j {
                if let Some(a) = arcs.get_mut(i) {
                    a.ends = [None, None];
                    a.closed = true;
                }
                continue;
            }
            let (Some(a), Some(b)) = (arcs.get(i), arcs.get(j)) else {
                continue;
            };
            // Arcs of different contact are never one curve (the pin's `join_arcs`, row
            // PF2262): each keeps its own kind, and the node ends both.
            if a.contact != b.contact {
                continue;
            }
            // A speck at the node is dropped, not joined (PF2118).
            if let Some(a_is) = speck_of(&a.curve, &b.curve, tol.mm()) {
                past_speck(&mut arcs, i, j, a_is)?;
                continue;
            }
            let g = joint_gap(&a.curve, &b.curve);
            let Some(curve) = joined(&a.curve, &b.curve) else {
                continue;
            };
            let [pa, pb] = &a.pcurves;
            let [qa, qb] = &b.pcurves;
            let pcurves = [(pa, qa), (pb, qb)].map(|pq| match pq {
                (Some(p), Some(q)) => joined_on(p, q),
                _ => None,
            });
            // Both ends at one point: a nodal pair's lobe, from its crossing node round
            // through the seam and back to it (PF1256), is a loop in space, closed as at a
            // rim join; the crossing's merged point then cuts it ([`branches`]).
            let d = curve.domain();
            let at = |t: f64| curve.point(t, Approach::Above).ok();
            let closed =
                matches!((at(d.min()), at(d.max())), (Some(p), Some(q)) if dist(p, q) <= tol.mm());
            let merged = Arc3 {
                curve,
                pcurves,
                stated: a.stated.max(b.stated).moved(g),
                defs: joined_defs(a.defs.as_ref(), b.defs.as_ref()).map(|x| moved_defs(&x, g)),
                contact: a.contact,
                ends: if closed {
                    [None, None]
                } else {
                    [a.ends[0], b.ends[1]]
                },
                rims: if closed {
                    [false, false]
                } else {
                    [a.rims[0], b.rims[1]]
                },
                closed,
                sampled: worse(a.sampled, b.sampled).map(|m| m.grown(g)),
            };
            let (lo, hi) = (i.min(j), i.max(j));
            arcs.remove(hi);
            arcs.remove(lo);
            arcs.insert(lo, merged);
        }
        // An arc leaving across a rim where another comes back in: the rim is a periodic
        // box's seam (the box is one period), which the curve crosses, on a face whose own
        // boundary has no edge there (a seam a Boolean dropped). In space it is one curve,
        // joined as at a seam node; its pcurves join where they meet in uv a whole number
        // of periods apart (75 §13.85d).
        // Each search for a pair scans the arcs twice over: a unit and a stop poll a search
        // (PF1443).
        loop {
            budget.charge(1)?;
            stop.check()?;
            let Some((i, j, shift)) = rim_join(&arcs, seams, tol.mm()) else {
                break;
            };
            let (Some(a), Some(b)) = (arcs.get(i), arcs.get(j)) else {
                break;
            };
            // A speck across the rim is dropped, not joined (PF2118).
            if let Some(a_is) = speck_of(&a.curve, &b.curve, tol.mm()) {
                past_speck(&mut arcs, i, j, a_is)?;
                continue;
            }
            let g = joint_gap(&a.curve, &b.curve);
            let Some(curve) = joined(&a.curve, &b.curve) else {
                break;
            };
            let [pa, pb] = &a.pcurves;
            let [qa, qb] = &b.pcurves;
            let [sa, sb] = shift;
            let pcurves = [(pa, qa, sa), (pb, qb, sb)].map(|pq| match pq {
                (Some(p), Some(q), d) => joined_on(p, &moved(q, d)?),
                _ => None,
            });
            let d = curve.domain();
            let at = |t: f64| curve.point(t, Approach::Above).ok();
            let closed =
                matches!((at(d.min()), at(d.max())), (Some(p), Some(q)) if dist(p, q) <= tol.mm());
            let merged = Arc3 {
                curve,
                pcurves,
                stated: a.stated.max(b.stated).moved(g),
                defs: joined_defs(a.defs.as_ref(), b.defs.as_ref()).map(|x| moved_defs(&x, g)),
                contact: a.contact,
                ends: if closed {
                    [None, None]
                } else {
                    [a.ends[0], b.ends[1]]
                },
                rims: if closed {
                    [false, false]
                } else {
                    [a.rims[0], b.rims[1]]
                },
                closed,
                sampled: worse(a.sampled, b.sampled).map(|m| m.grown(g)),
            };
            let (lo, hi) = (i.min(j), i.max(j));
            arcs.remove(hi);
            arcs.remove(lo);
            arcs.insert(lo, merged);
        }
        // An arc from a seam or pole node to a rim at the same point: the node is on the
        // other box's seam too, where the curve crosses both seams at once (crossed
        // cylinders whose seams meet on the curve). In space it is a loop, closed as two
        // rim ends that meet are (73 §27). So is an arc joined at nodes whose two ends are
        // rims at one point: a loop that crosses one box's seam twice and the other's once,
        // away from those (a radial hole whose seam lies across the drum's, BO30).
        for a in &mut arcs {
            let both = a.ends.iter().zip(a.rims).all(|(e, r)| e.is_some() || r);
            if a.closed || !both {
                continue;
            }
            let d = a.curve.domain();
            let at = |t: f64| a.curve.point(t, Approach::Above).ok();
            if let (Some(p), Some(q)) = (at(d.min()), at(d.max()))
                && dist(p, q) <= tol.mm()
            {
                a.ends = [None, None];
                a.closed = true;
            }
        }
        // A loop closed by its ends meeting within `tol` (at a node, across rims, or both) is
        // closed to the bit, as [`loop_of`] closes one, and states the move (PF3055).
        for a in &mut arcs {
            if a.closed {
                shut(a);
            }
        }
        // A closed curve's pcurve is kept only where it closes in uv too: on a NURBS face
        // whose `u` is bounded, a loop round the surface leaves across one rim and comes
        // back across the other.
        for a in &mut arcs {
            if a.closed {
                for p in &mut a.pcurves {
                    if p.as_ref().is_some_and(|n| !closes(n)) {
                        *p = None;
                    }
                }
            }
        }
        let given = arcs.iter().map(|a| a.pcurves.clone()).collect();
        let sampled = arcs.iter().map(|a| a.sampled).collect();
        let stated = arcs.iter().map(|a| Some(a.stated)).collect();
        let defs = arcs.iter().map(|a| a.defs.clone()).collect();
        let curves = arcs
            .into_iter()
            .map(|a| {
                let span = a.curve.domain();
                let c = IntersectionCurve::new(Curve::Nurbs(Arc::new(a.curve)), span, a.contact);
                (c, a.closed)
            })
            .collect();
        Ok(Self {
            curves,
            given,
            sampled,
            stated,
            defs,
            points: t.touches.into_iter().map(|p| p.point).collect(),
            branches: t
                .nodes
                .iter()
                .filter(|n| n.kind.meets())
                .map(|n| n.point)
                .collect(),
            coincident: t.coincident,
        })
    }
}

/// The distance between two points given as coordinates.
fn dist(p: [f64; 3], q: [f64; 3]) -> f64 {
    Point3::new(p[0], p[1], p[2]).distance(Point3::new(q[0], q[1], q[2]))
}

/// The [`Definitions`] of an arc joined from two (row PF2656): both arcs' pieces where both
/// have them, else none.
fn joined_defs(a: Option<&Definitions>, b: Option<&Definitions>) -> Option<Definitions> {
    a.zip(b).map(|(a, b)| a.joined(b))
}

/// The [`Definitions`] of an arc whose curve moved by at most `d` (mm), its pcurves left
/// where they were ([`Definitions::moved`]); unchanged for `d` zero, as [`Stated::moved`].
fn moved_defs(x: &Definitions, d: f64) -> Definitions {
    if d == 0.0 { x.clone() } else { x.moved(d) }
}

/// A traced arc while seam and pole splits are joined: its curve, contact, the seam or
/// pole node at each end (`None` for a rim, a crossing or a closed loop) and whether it
/// is a closed loop.
struct Arc3 {
    curve: NurbsCurve<3>,
    /// Its B-spline pcurves on the first and second surface, on its parameter; `None` for
    /// one that is not a B-spline over the curve's domain, or that a join dropped.
    pcurves: [Option<NurbsCurve<2>>; 2],
    /// What its certificate states.
    stated: Stated,
    /// Its certificate's [`Definitions`] (row PF2656): `None` for a refitted arc.
    defs: Option<Definitions>,
    contact: Contact,
    ends: [Option<usize>; 2],
    /// Whether it starts, and ends, across a rim.
    rims: [bool; 2],
    closed: bool,
    /// Its sampled deviation where it was taken by the sampled span test (`Found::sampled`).
    sampled: Option<Measured>,
}

/// How far [`joined`] moves `b`'s start onto `a`'s end, in mm, rounded up: the joint is `a`'s
/// last control point, and `b`'s first is dropped for it, so `b` moves by at most this (a
/// point of the curve is a convex combination of its control points). Zero where they are
/// one point (a node's ends are its point to the bit, but for a refit's solved ends, row
/// PF3055).
fn joint_gap(a: &NurbsCurve<3>, b: &NurbsCurve<3>) -> f64 {
    match (a.points().last(), b.points().first()) {
        (Some(&p), Some(&q)) if p != q => scx_num::interval::round_up(dist(p, q)),
        _ => 0.0,
    }
}

/// The loop `a` (its ends within `tol`, not to the bit) closed to the bit: one end control
/// point moved onto the other, the one whose leg (to its neighbour) is the longer, so the
/// move turns the curve's end tangent least (it turns a leg of length `l` by at most
/// `gap / l`). Moved at its first, the last span of a loop closed past a refit's solved end
/// turned 4 degrees over a 1.3e-5 piece once the loop was turned to start at a vertex there
/// ([`turned`] keeps the head's start at the tail's end), and the check read a kink
/// (row PF3055, a ball 2e-4 inside a roll's face). The curve moves by at most the gap, which
/// its bounds state. Left as it is where its points are too few or the curve cannot be
/// rebuilt.
fn shut(a: &mut Arc3) {
    let pts = a.curve.points();
    let (Some(&first), Some(&last), Some(&second), Some(&before)) = (
        pts.first(),
        pts.last(),
        pts.get(1),
        pts.len().checked_sub(2).and_then(|i| pts.get(i)),
    ) else {
        return;
    };
    let gap = dist(first, last);
    if first == last || gap.is_nan() {
        return;
    }
    let mut moved = pts.to_vec();
    let at_end = dist(before, last) >= dist(first, second);
    let slot = if at_end {
        moved.last_mut()
    } else {
        moved.first_mut()
    };
    if let Some(x) = slot {
        *x = if at_end { first } else { last };
    }
    let weights = a.curve.weights().map(<[f64]>::to_vec);
    let Some(curve) = KnotVector::new(a.curve.degree(), a.curve.knots().to_vec())
        .ok()
        .and_then(|kv| NurbsCurve::new(kv, moved, weights).ok())
    else {
        return;
    };
    let gap = scx_num::interval::round_up(gap);
    a.curve = curve;
    a.stated = a.stated.moved(gap);
    a.defs = a.defs.take().map(|x| moved_defs(&x, gap));
    a.sampled = a.sampled.map(|m| m.grown(gap));
}

/// Where one of two arcs met end to start (`a`'s end at `b`'s start, at a seam node or
/// across a rim) is a speck, whether it is `a` (PF2118). A speck is an arc whose control
/// points all lie within `tol` of the joint (the arc lies in their hull, its weights all
/// positive): no span of the section at the resolution, but a window cut a rounding past a
/// periodic face's seam (the trace there starts within a rounding before the seam it then
/// crosses). Joined, it would leave the edge a first or last span of no length, its two end
/// control points one point, which the curve's shape check fails (`StartPoles`) as its
/// trim's does (`TrimShape:Sharp`). `None` where neither is one, or both are.
fn speck_of(a: &NurbsCurve<3>, b: &NurbsCurve<3>, tol: f64) -> Option<bool> {
    let joint = a.points().last()?;
    match (speck_at(a, joint, tol), speck_at(b, joint, tol)) {
        (true, false) => Some(true),
        (false, true) => Some(false),
        _ => None,
    }
}

/// Whether every control point of `c` lies within `tol` of its first: a speck (PF2728). As
/// [`speck_at`] that point.
fn is_speck(c: &NurbsCurve<3>, tol: f64) -> bool {
    c.points()
        .first()
        .is_some_and(|first| speck_at(c, first, tol))
}

/// Whether `c` is a speck at `at`: its weights all positive and every control point within
/// `tol` of `at`. A NURBS curve with positive weights is a convex combination of its control
/// points at every parameter, so it lies in their hull, and the hull lies in the ball of
/// radius `tol` about `at` (a ball is convex). A weight of zero or below breaks the hull
/// property, so such a curve is never a speck.
fn speck_at(c: &NurbsCurve<3>, at: &[f64; 3], tol: f64) -> bool {
    c.weights().is_none_or(|w| w.iter().all(|&w| w > 0.0))
        && c.points().iter().all(|p| {
            let d: f64 = p.iter().zip(at).map(|(u, v)| (u - v) * (u - v)).sum();
            d.sqrt() <= tol
        })
}

/// Arcs `i` (ending at the joint) and `j` (starting there) as the one that is not a speck
/// ([`speck_of`]; `a_is` says it is arc `i`), which takes the speck's far end. Its own end
/// control point at the joint moves to the speck's far end (within `tol`): the arc then ends
/// at the node it is said to end at, not the speck's length short of it, where the edge it
/// makes would otherwise be stretched back to its vertex. A control point moved by `d` moves
/// the curve by at most `d` (its rational basis function is at most one where the weights
/// are positive), so the kept arc states the worse of the two bounds widened by `d`, and its
/// sampled deviation likewise (a curve's weights are positive by construction). A move
/// [`with_end`] cannot make (no point, a point not finite) refuses the branch as
/// uncertified: keeping the unmoved curve would leave the gap at the joint.
fn past_speck(arcs: &mut Vec<Arc3>, i: usize, j: usize, a_is: bool) -> Result<(), SsiError> {
    let (lo, hi) = (i.min(j), i.max(j));
    let x = arcs.remove(hi);
    let y = arcs.remove(lo);
    let (a, b) = if i == hi { (x, y) } else { (y, x) };
    let (ends, rims) = ([a.ends[0], b.ends[1]], [a.rims[0], b.rims[1]]);
    let (stated, sampled) = (a.stated.max(b.stated), worse(a.sampled, b.sampled));
    let defs = joined_defs(a.defs.as_ref(), b.defs.as_ref());
    let (kept, far, last) = if a_is {
        (b, a.curve.points().first().copied(), false)
    } else {
        (a, b.curve.points().last().copied(), true)
    };
    let pts = kept.curve.points();
    let old = if last { pts.last() } else { pts.first() }.copied();
    let (Some(p), Some(old)) = (far, old) else {
        return Err(uncertified(&kept.curve));
    };
    let Some(curve) = with_end(&kept.curve, last, p) else {
        return Err(uncertified(&kept.curve));
    };
    let d = p
        .iter()
        .zip(&old)
        .map(|(u, v)| (u - v) * (u - v))
        .sum::<f64>()
        .sqrt();
    let sampled = match sampled {
        Some(m) => Some(Measured {
            acc: Accuracy::new(m.acc.length() + Length::from_mm(d))
                .ok_or_else(|| uncertified(&kept.curve))?,
            ..m
        }),
        None => None,
    };
    let kept = Arc3 {
        curve,
        stated: stated.moved(d),
        defs: defs.map(|x| x.moved(d)),
        ends,
        rims,
        sampled,
        ..kept
    };
    arcs.insert(lo, kept);
    Ok(())
}

/// `c` with its last (or first) control point moved to `p`: within the distance moved of
/// `c` everywhere (the point's basis function is at most one), through `p` at that end.
/// `None` where `c` cannot be rebuilt so (`p` not finite).
fn with_end<const D: usize>(c: &NurbsCurve<D>, last: bool, p: [f64; D]) -> Option<NurbsCurve<D>> {
    let mut points = c.points().to_vec();
    let i = if last {
        points.len().checked_sub(1)?
    } else {
        0
    };
    *points.get_mut(i)? = p;
    let kv = KnotVector::new(c.degree(), c.knots().to_vec()).ok()?;
    NurbsCurve::new(kv, points, c.weights().map(<[f64]>::to_vec)).ok()
}

/// The larger of two sampled deviations, where either is one, owing the lesser kind of
/// the two (as [`Basis::join`] picks, for determinism).
fn worse(a: Option<Measured>, b: Option<Measured>) -> Option<Measured> {
    match (a, b) {
        (Some(x), Some(y)) => Some(Measured {
            acc: if x.acc >= y.acc { x.acc } else { y.acc },
            owed: x.owed.min(y.owed),
        }),
        (x, y) => x.or(y),
    }
}

/// The first arc `i` ending across a rim where arc `j` of the same contact starts across one at the same point
/// (within `tol` in space), with each side's pcurve of `j` to be moved by the whole periods
/// of `seams` (each side's periods, where its box spans one and its face keeps no seam
/// edge) that bring its start to `i`'s end. `None` when no two arcs meet so, or a side's
/// pcurves stand apart by other than whole periods (a bounded NURBS face's rims, which its
/// kept seam edge cuts at instead).
fn rim_join(
    arcs: &[Arc3],
    seams: [[Option<f64>; 2]; 2],
    tol: f64,
) -> Option<(usize, usize, [Point2; 2])> {
    let end = |a: &Arc3, last: bool| {
        let d = a.curve.domain();
        a.curve
            .point(if last { d.max() } else { d.min() }, Approach::Above)
            .ok()
    };
    let uv = |n: &NurbsCurve<2>, last: bool| {
        let d = n.domain();
        n.point(if last { d.max() } else { d.min() }, Approach::Above)
            .ok()
    };
    for (i, a) in arcs.iter().enumerate() {
        if a.closed || !a.rims[1] {
            continue;
        }
        let Some(p) = end(a, true) else { continue };
        for (j, b) in arcs.iter().enumerate() {
            // Only arcs of one contact join (the pin's `join_arcs`, row PF2262).
            if i == j || b.closed || !b.rims[0] || b.contact != a.contact {
                continue;
            }
            if !end(b, false).is_some_and(|q| dist(p, q) <= tol) {
                continue;
            }
            let mut shift = [Point2::new(0.0, 0.0); 2];
            let mut whole = true;
            for ((sh, [pu, pv]), (pc, qc)) in shift
                .iter_mut()
                .zip(seams)
                .zip(a.pcurves.iter().zip(&b.pcurves))
            {
                let (Some(pc), Some(qc)) = (pc, qc) else {
                    continue;
                };
                let (Some([eu, ev]), Some([su, sv])) = (uv(pc, true), uv(qc, false)) else {
                    whole = false;
                    break;
                };
                let k = |g: f64, per: Option<f64>| per.map_or(0.0, |per| (g / per).round() * per);
                *sh = Point2::new(k(eu - su, pu), k(ev - sv, pv));
                whole &= uv_meet([eu, ev], [su + sh.x, sv + sh.y]);
            }
            if whole {
                return Some((i, j, shift));
            }
        }
    }
    None
}

/// The pcurve `n` moved by `d` in uv.
fn moved(n: &NurbsCurve<2>, d: Point2) -> Option<NurbsCurve<2>> {
    if d.x == 0.0 && d.y == 0.0 {
        return Some(n.clone());
    }
    let kv = KnotVector::new(n.degree(), n.knots().to_vec()).ok()?;
    let points = n
        .points()
        .iter()
        .map(|&[u, v]| [u + d.x, v + d.y])
        .collect();
    NurbsCurve::new(kv, points, n.weights().map(<[f64]>::to_vec)).ok()
}

/// Whether a node splits a branch only for one surface's uv (a seam, a pole), so the arcs
/// at it are one curve in space; a crossing is a vertex of the curves through it.
const fn joins(kind: NodeKind) -> bool {
    matches!(kind, NodeKind::Seam | NodeKind::Pole)
}

/// Each direction's period where the box `uv` spans one whole period of `face`'s surface
/// and the face keeps no seam edge (an edge it uses twice) along that box's rim, so the
/// curve crosses the rim at no point of the face's boundary: a face a Boolean made, whose
/// seam was dropped, or one whose seam edge lies elsewhere than where the box starts (a
/// torus band with its seam on the inner side). None for a seam edge on the rim, which cuts
/// the curve there as any edge does.
pub(crate) fn seams(face: Face<'_>, uv: Extent2d) -> [Option<f64>; 2] {
    let mut uses: Vec<_> = face
        .loops()
        .flat_map(|l| l.uses().map(Use::record))
        .collect();
    uses.sort_unstable_by_key(|u| u.edge);
    let kept: Vec<_> = uses
        .array_windows::<2>()
        .filter(|[a, b]| a.edge == b.edge)
        .flatten()
        .collect();
    let d = face.surface().domain();
    let axis = |dom: ParamDomain, e: Extent1d, at: fn(Point2) -> f64| match dom {
        ParamDomain::Periodic { period, .. } if e.length() >= period => {
            let on_rim = |p: Point2| {
                let turns = (at(p) - e.min()) / period;
                (turns - turns.round()).abs() <= SEAM_ON_RIM
            };
            let along = kept.iter().any(|u| match &u.geom {
                UseGeom::Pcurve { curve, interval } => {
                    [interval.min(), interval.mid(), interval.max()]
                        .into_iter()
                        .all(|t| on_rim(curve.point(t)))
                }
                UseGeom::Point(p) => on_rim(*p),
            });
            (!along).then_some(period)
        }
        _ => None,
    };
    [
        axis(d.u, uv.x_interval(), |p| p.x),
        axis(d.v, uv.y_interval(), |p| p.y),
    ]
}

/// How near, in turns, a kept seam edge stands to the rim of the box a pair was worked in
/// to be that rim: far over an angle's rounding, far under any seam placed elsewhere.
const SEAM_ON_RIM: f64 = 1e-6;

/// Stage 4 over the stages before it. A branch point of a pair (where its curves cross, the
/// surfaces tangent there: two equal cylinders whose axes meet) that is inside both faces
/// and at no merged point is a merged point too, added to `found`'s: the pieces of the
/// curves end there ([`branches`]).
///
/// # Errors
///
/// [`BooleanUnsupported::SsiPair`] for a pair of analytic faces whose intersection has no
/// closed form here (72 §5.2); [`BooleanUnsupported::Nurbs`] for a procedural face in a
/// pair whose net cannot stand for it (`traced_as`; a NURBS face and a procedural face's
/// net go to the general intersector, BO23, BO32);
/// [`BooleanDefect::UndecidedSpan`], [`BooleanDefect::LooseSection`] and
/// [`BooleanDefect::LooseSpan`] for the method's own failures; [`BooleanError::Exhausted`]
/// and [`BooleanError::Cancelled`].
pub(crate) fn face_face(
    ops: Operands<'_>,
    found: &mut Interference,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FaceFace, BooleanError> {
    stage(ops, found, false, budget, stop)
}

/// [`face_face`], with the sampled answer of a pair that has no proved one
/// ([`general::intersect_sampled`]): for a caller that records [`FaceFace::sampled`] in what it
/// builds.
///
/// # Errors
///
/// As [`face_face`].
pub(crate) fn face_face_sampled(
    ops: Operands<'_>,
    found: &mut Interference,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FaceFace, BooleanError> {
    stage(ops, found, true, budget, stop)
}

/// [`face_face`], or [`face_face_sampled`] when `sampled`.
fn stage(
    ops: Operands<'_>,
    found: &mut Interference,
    sampled: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FaceFace, BooleanError> {
    // The points made at sections' open ends (`edge_end`, `PF1124`) are seeds of a second
    // pass, where every pair sees them from the start: in one pass a pair read before the
    // point was made would miss it, and the answer would hang on the pairs' order. A pass
    // that makes no point is the answer; only cases that reach `edge_end` pay the second.
    let mut seeds: Vec<EdgeEnd> = Vec::new();
    // The second pass asks the general intersector what the first asked (SD361 slice 3).
    let mut asked = Asked::default();
    let (mut out, added, spreads) = loop {
        let (mut added, mut spreads) = (Vec::new(), Vec::new());
        let (out, made) = pairs(
            ops,
            found,
            (&mut added, &mut spreads),
            &seeds,
            sampled,
            &mut asked,
            budget,
            stop,
        )?;
        let Some(first) = made.first() else {
            break (out, added, spreads);
        };
        // A seeded pass cuts every open end the first pass saw at its seed: one that makes
        // another point found an end the first did not, which no order explains.
        if !seeds.is_empty() {
            return Err(BooleanError::Defect(BooleanDefect::LooseSection {
                faces: first.faces,
            }));
        }
        seeds.extend(made);
    };
    crate::weld::apart(&out.welds, ops.a.resolution().zone().mm())?;
    found.points.extend(added);
    // A tangent point a proved dip ends a piece at records the spread to the piece's end
    // (`spread_end`), as the vertex made there records its gap.
    for (i, by) in spreads {
        if let Some(q) = found.points.get_mut(i) {
            q.gap = q.gap.max(by);
        }
    }
    crate::seam_strip::seam_strips(ops, &mut found.points, &mut out, budget, stop)?;
    out.edge_touches = edge_touches(ops, &found.points, &out.touches);
    out.feet.extend(found.feet.iter().copied());
    out.ranged.extend(found.ranged.iter().copied());
    out.feet.extend(found.ranged.iter().copied());
    Ok(out)
}

/// The merged points where an edge or a vertex of one side touches the other side inside a
/// face, and no pair's touch names the point (PF3336): stage 3 holds the point on one side
/// as a face alone, on the other as an edge or a vertex. A cylinder's end circle resting on
/// a block's top at one point, tilted up from it, is one: no pair's section passes there
/// (the cap's plane meets the top along a line that leaves the disc at the point, the
/// side wall's section ends there), so the point is held by stage 3 alone. One touch for
/// each face of the other side at its edge or vertex, so the build finds the one it keeps;
/// the face side holds it as the pin's isolated vertex (a lone vertex, D5, BO25), the other
/// side's boundary passes through it already.
// perf: one pass over the merged points, a face list per edge or vertex point; no geometry.
fn edge_touches(ops: Operands<'_>, points: &[Point], touches: &[Touch]) -> Vec<Touch> {
    let mut out = Vec::new();
    for (i, p) in points.iter().enumerate() {
        if touches.iter().any(|t| t.point == Some(i)) {
            continue;
        }
        for side in Side::BOTH {
            let (mine, theirs) = match side {
                Side::A => (&p.on[0], &p.on[1]),
                Side::B => (&p.on[1], &p.on[0]),
            };
            let [On::Face { face, .. }] = mine.as_slice() else {
                continue;
            };
            let body = ops.of(side.other());
            let mut walls: Vec<FaceId> = theirs
                .iter()
                .flat_map(|o| match *o {
                    On::Edge { edge, .. } => body
                        .edge(edge)
                        .into_iter()
                        .flat_map(|e| e.fins().map(|fin| fin.face))
                        .collect::<Vec<_>>(),
                    On::Vertex(v) => body
                        .vertex(v)
                        .into_iter()
                        .flat_map(scx_brep::Vertex::edges)
                        .flat_map(|e| e.fins().map(|fin| fin.face))
                        .collect(),
                    On::Face { .. } => Vec::new(),
                })
                .collect();
            walls.sort_unstable();
            walls.dedup();
            for g in walls {
                out.push(Touch {
                    faces: match side {
                        Side::A => [*face, g],
                        Side::B => [g, *face],
                    },
                    at: p.at,
                    point: Some(i),
                });
            }
        }
    }
    out
}

/// The general intersector's answers in one [`stage`], each with what it was asked and the
/// units it charged (SD361 slice 3). A seeded second pass asks every pair it reaches what the
/// first pass asked (the seeds change how the curves are cut, not the question), so it reads
/// the answer kept: the same answer, bit for bit, with the same units charged. Where the
/// budget left is short of those units the pair is asked afresh, so a budget that runs out
/// runs out where it did; an error is never kept (it ends the stage). Nothing iterates the
/// answers but the lookup; a stage holds one per pair traced.
#[derive(Default)]
struct Asked {
    kept: Vec<(Ask, u64, (Traced, Option<Owed>))>,
}

/// The arguments of one general intersection: the face pair, the surfaces and windows it
/// reads, and the rest of the call ([`Route`]).
#[derive(Clone, PartialEq)]
struct Ask {
    faces: [FaceId; 2],
    surfaces: [Surface; 2],
    windows: [Extent2d; 2],
    acc: [Accuracy; 2],
    route: Route,
    res: Resolution,
    within: Length,
    sampled: bool,
}

/// Which general intersection a pair is asked.
#[derive(Clone, Copy, PartialEq)]
enum Route {
    /// [`general::intersect_read`], through nets standing off their faces by these gaps.
    Read([Length; 2]),
    /// [`general::intersect_sampled`].
    Sampled,
    /// [`general::intersect`].
    Proved,
}

impl Asked {
    /// The answer to `ask`: the one kept when the same was asked before in this stage (its
    /// units charged again), else `call`'s, kept.
    fn answer(
        &mut self,
        ask: Ask,
        budget: &mut Budget,
        stop: &Stop,
        call: impl FnOnce(&mut Budget) -> Result<(Traced, Option<Owed>), SsiError>,
    ) -> Result<(Traced, Option<Owed>), SsiError> {
        if let Some((_, used, answer)) = self
            .kept
            .iter()
            .find(|(k, used, _)| *k == ask && *used <= budget.remaining())
        {
            budget.charge(*used)?;
            stop.check()?;
            return Ok(answer.clone());
        }
        let before = budget.used();
        let answer = call(budget)?;
        self.kept
            .push((ask, budget.used().saturating_sub(before), answer.clone()));
        Ok(answer)
    }
}

/// What the general intersector reads for `o` over its uv box `uv`, and the gap that adds
/// ([`read_as`]; the pair's accuracy then holds it).
///
/// # Errors
///
/// [`BooleanUnsupported::Nurbs`] for a procedural face whose net cannot stand for it (its
/// knots' box short of `uv`, or its bound past the zone).
fn traced_as<'s>(
    o: &Of<'s>,
    uv: &Extent2d,
    res: Resolution,
) -> Result<(Cow<'s, Surface>, f64), BooleanError> {
    let read = read_as(o.face.surface(), uv, res.zone().mm());
    if matches!(*read.0, Surface::Procedural(_)) {
        return Err(BooleanError::Unsupported(BooleanUnsupported::Nurbs {
            operand: o.side.operand(),
            at: scx_brep::Entity::Face(o.face.id()),
            site: crate::error::NurbsSite::Traced,
        }));
    }
    Ok(read)
}

/// A side's gap from its face's surface at the same uv, where the face was read through a
/// net standing for it (row PF2656, [`FaceFace::nets`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct NetGap {
    /// The gap, in mm: the net's stated bound (0 for a surface read as itself).
    pub(crate) gap: f64,
    /// Whether `gap` is a certified bound: the surface read as itself, or a net whose proof
    /// is [`NetProof::Certified`](scx_surface::NetProof::Certified). An unproven fit's bound
    /// or a deferred net's estimate is not one, and no record may state it as proved.
    pub(crate) certified: bool,
}

/// The [`NetGap`] of `read` ([`traced_as`] of a face on `surface`).
fn gap_of(surface: &Surface, read: &(Cow<'_, Surface>, f64)) -> NetGap {
    let certified = match (&read.0, surface) {
        (Cow::Borrowed(_), _) => true,
        (Cow::Owned(_), Surface::Procedural(p)) => {
            matches!(p.proof(), scx_surface::NetProof::Certified { .. })
        }
        (Cow::Owned(_), _) => false,
    };
    let gap = if matches!(read.0, Cow::Borrowed(_)) {
        0.0
    } else {
        read.1
    };
    NetGap { gap, certified }
}

/// `acc` widened by `bound` (a bound of 0 leaves it as it is); `None` is exact.
///
/// # Errors
///
/// [`BooleanUnsupported::Unbounded`] where `bound` or the sum is no accuracy (NaN or
/// infinite): never `acc` left as it was, or exact, in its place (PF1570).
pub(crate) fn widened(acc: Option<Accuracy>, bound: f64) -> Result<Option<Accuracy>, BooleanError> {
    if bound <= 0.0 {
        return Ok(acc);
    }
    let extra = Accuracy::new(Length::from_mm(bound)).ok_or_else(unbounded)?;
    match acc {
        Some(a) => Accuracy::new(a.sum(extra)).ok_or_else(unbounded).map(Some),
        None => Ok(Some(extra)),
    }
}

/// [`stage`], the branch points made merged points into `added` (numbered after
/// `found`'s).
#[expect(clippy::too_many_lines, reason = "one pass over the pairs")]
fn pairs(
    ops: Operands<'_>,
    found: &Interference,
    (added, spreads): (&mut Vec<Point>, &mut Vec<(usize, f64)>),
    seeds: &[EdgeEnd],
    sampled: bool,
    asked: &mut Asked,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(FaceFace, Vec<EdgeEnd>), BooleanError> {
    let touched = &found.touched;
    let mut ix = Index::of(ops, touched, &found.points);
    let res = ops.a.resolution();
    let mut out = FaceFace::default();
    let mut beside = Vec::new();
    let mut off = Vec::new();
    let mut fresh = Vec::new();
    let mut made = Vec::new();
    let mut touching: Vec<Touching> = Vec::new();
    // The seeds first: merged points from the start, their stretches lying spans.
    for seed in seeds {
        let i = found.points.len() + added.len();
        ix.add(i, &seed.point);
        added.push(seed.point.clone());
        beside.extend(seed.spans.iter().copied());
    }
    let mut readings = found.readings.clone();
    for &(fa, fb) in &found.pairs {
        stop.check()?;
        let (Some(face_a), Some(face_b), Some(pa), Some(pb)) = (
            ops.a.face(fa),
            ops.b.face(fb),
            touched.parts(Side::A, fa),
            touched.parts(Side::B, fb),
        ) else {
            continue;
        };
        let of = [
            Of {
                side: Side::A,
                face: face_a,
            },
            Of {
                side: Side::B,
                face: face_b,
            },
        ];
        let uv = |o: &Of<'_>| {
            o.face.uv_box().ok_or_else(|| {
                BooleanError::Defect(BooleanDefect::NoUvBox {
                    operand: o.side.operand(),
                    face: o.face.id(),
                })
            })
        };
        let [oa, ob] = of;
        let (ua, ub) = (uv(&oa)?, uv(&ob)?);
        let (sa, sb) = (face_a.surface(), face_b.surface());
        let (ta, tb) = (traced_as(&oa, &ua, res)?, traced_as(&ob, &ub, res)?);
        budget.charge(1)?;
        // A procedural face is worked through its net: the intersectors read the net as
        // the exact surface it is, and the side's accuracy then holds the net's bound too,
        // so the curves found and their reach keep it (BO32).
        // The faces' accuracies where they meet: a wider vertex only where it lies on the
        // other face (PF1745).
        // PF2435: two planar faces proved to part past the band of their own accuracies
        // are two planes, read at that band: a wider rim record holding one face near the
        // other's edge does not make them one surface (the pin's `planes_part`).
        let [pa_acc, pb_acc] = {
            let pair =
                crate::contact::pair_accuracy(ops, [(face_a, pa), (face_b, pb)], budget, stop)?;
            if crate::planes::parted(ops, [face_a, face_b], [&ua, &ub], pair)? {
                [face_a.accuracy(), face_b.accuracy()]
            } else {
                pair
            }
        };
        let acc = [
            pa_acc.unwrap_or(Accuracy::ZERO),
            pb_acc.unwrap_or(Accuracy::ZERO),
        ];
        let (mut acc_a, mut acc_b) = (widened(pa_acc, ta.1)?, widened(pb_acc, tb.1)?);
        let mut reach = ops.coincidence(acc_a, acc_b);
        // A pair stated tangent along an edge (row AR-24), or crossing along it (SD7):
        // proved to meet only along the net's rim, whose edges stage 2 answers, and skipped;
        // a fact not proved is refused, never traced (`tangent_along`).
        if let Some(&(_, _, side, fact)) = found.tangent.iter().find(|t| (t.0, t.1) == (fa, fb)) {
            budget.charge(1)?;
            let (plane, net, uv) = match side {
                Side::A => (sb, &*ta.0, &ua),
                Side::B => (sa, &*tb.0, &ub),
            };
            let contact = match fact {
                crate::Fact::CrossesAlong { .. } => crate::tangent_along::Contact::Crossing,
                _ => crate::tangent_along::Contact::Tangent,
            };
            match crate::tangent_along::meets_along(plane, net, uv, reach, contact) {
                crate::tangent_along::Tangent::Proved { .. } => continue,
                crate::tangent_along::Tangent::Not => {
                    return Err(crate::given::false_fact(fact));
                }
                crate::tangent_along::Tangent::NoProof | crate::tangent_along::Tangent::Unread => {
                    return Err(BooleanError::Unsupported(BooleanUnsupported::TangentFact {
                        fact,
                    }));
                }
            }
        }
        let mut film = 0.0;
        let kinds = [SurfaceKind::of(sa), SurfaceKind::of(sb)];
        // No closed form here: the pair is dropped when its faces provably cannot touch
        // (`apart`, a few hundred box tests). Else a NURBS face is read as the plane or
        // cylinder it is, where that is proved and gives a closed form
        // ([`Readings`](crate::reading::Readings), read on from stage 2's). Else
        // the general intersector (73 row SM9) answers it, or refuses with its own cause.
        // This is the tangent contact's third tier too (BO22: stated facts, then the closed
        // forms, then tracing): a valley the intersector cannot trace is its `Untraced` or
        // `Singular`.
        let undecided =
            |budget: &mut Budget| -> Result<Option<Extent3d>, BooleanError> {
                let xa = face_a.bounding_box().ok_or(BooleanError::Defect(
                    BooleanDefect::NoFaceBox {
                        operand: Side::A.operand(),
                        face: fa,
                    },
                ))?;
                let xb = face_b.bounding_box().ok_or(BooleanError::Defect(
                    BooleanDefect::NoFaceBox {
                        operand: Side::B.operand(),
                        face: fb,
                    },
                ))?;
                apart(sa, xa, sb, xb, reach, budget)
            };
        let mut closed = ops.closed_form([sa, sb], [&ua, &ub], pa_acc, pb_acc)?;
        // A wall the selection pinches at the pair's tangent contact: its mouth instead
        // (PF2786, [`crate::mouth`]).
        let mut welded = false;
        if let Some(pinch) = found.pinch {
            let reach = Accuracy::new(Length::from_mm(ops.coincidence(pa_acc, pb_acc)))
                .ok_or_else(unbounded)?;
            let (answer, mouth) = crate::mouth::open(
                ops,
                pinch,
                found.links.as_ref(),
                [face_a, face_b],
                [&ua, &ub],
                reach,
                closed,
                budget,
                stop,
            )?;
            closed = answer;
            if mouth == crate::mouth::Answer::Opened {
                out.opened.insert([fa, fb]);
            } else if mouth == crate::mouth::Answer::Touching {
                out.touching.insert([fa, fb]);
            } else if pinch.unites()
                && let Closed::Solved(answer) = closed
            {
                // PF2785: a union's touch where the solids overlap is its weld's curve.
                let (answer, weld) =
                    crate::weld::weld(ops, [face_a, face_b], [&ua, &ub], [pa_acc, pb_acc], answer)?;
                welded = weld.is_some();
                out.welds.extend(weld);
                closed = Closed::Solved(answer);
            }
        }
        let found_here = if let Closed::Solved(answer) = closed {
            match Found::closed(answer) {
                Some(f) => f,
                // A kind of answer this stage does not read yet: refused at the first
                // region `apart` could not clear.
                None => match undecided(budget)? {
                    Some(x) => {
                        let cause = SsiError::Unresolved {
                            at: x.mid(),
                            size: Length::from_mm(x.max_length()),
                        };
                        return Err(BooleanError::of_ssi(cause, fa, fb, kinds));
                    }
                    None => continue,
                },
            }
        } else if let Some(region) =
            same_sphere([sa, sb], [face_a, face_b], [&ua, &ub], reach, budget)?
        {
            Found::shared(region)
        } else {
            if undecided(budget)?.is_none() {
                continue;
            }
            // A NURBS face standing on the plane of its own rim with the other face wholly
            // on the plane's far side meets it only along that rim, which stage 2's
            // edge-face tests answer (PF2714, `tangent_along::stands_clear`): nothing to
            // trace. A loft's wall leaving a cylinder's end rim is such a pair.
            if crate::tangent_along::stands_clear(sa, &ua, sb, ub, reach).is_some()
                || crate::tangent_along::stands_clear(sb, &ub, sa, ua, reach).is_some()
            {
                continue;
            }
            let answer = readings.intersect(
                ops,
                [face_a, face_b],
                [&ua, &ub],
                [pa_acc, pb_acc],
                budget,
                stop,
            )?;
            touching.extend(answer.as_ref().and_then(|r| r.touch));
            let read = answer.and_then(|r| Some((Found::read(&r)?, r.gaps)));
            if let Some((f, [ga, gb])) = read {
                (acc_a, acc_b) = (widened(pa_acc, ga)?, widened(pb_acc, gb)?);
                reach = ops.coincidence(acc_a, acc_b);
                film = ga + gb;
                f
            } else {
                // Each window is cut to what the intersector reads: a procedural face
                // read through its net is cut to the net's knots (`read_as` holds the
                // strip past them in the gap).
                // Each cut on the face's own surface first: a procedural face's window a
                // rounding past its seam is cut back to it there (PF1280, 23057).
                let (wa, wb) = (
                    one_period(&ta.0, one_period(sa, ua)),
                    one_period(&tb.0, one_period(sb, ub)),
                );
                let seams = [seams(face_a, wa), seams(face_b, wb)];
                let within = res.approx();
                let (na, nb) = (&*ta.0, &*tb.0);
                // A side read through its net (an owned read; PF2656): the curves stand off the
                // net by what the tracing states, and off the face's definition by the net's
                // gap too, where that is a bound.
                let read = matches!(ta.0, Cow::Owned(_)) || matches!(tb.0, Cow::Owned(_));
                let gaps = [gap_of(sa, &ta), gap_of(sb, &tb)];
                let route = match gaps {
                    [ga, gb] if read && ga.certified && gb.certified => {
                        Route::Read([Length::from_mm(ga.gap), Length::from_mm(gb.gap)])
                    }
                    _ if sampled => Route::Sampled,
                    _ => Route::Proved,
                };
                let ask = Ask {
                    faces: [fa, fb],
                    surfaces: [na.clone(), nb.clone()],
                    windows: [wa, wb],
                    acc,
                    route,
                    res,
                    within,
                    sampled,
                };
                let (traced, owed) = asked
                    .answer(ask, budget, stop, |budget| match route {
                        Route::Read(gaps) => general::intersect_read(
                            na, &wa, nb, &wb, acc, gaps, res, within, sampled, budget, stop,
                        ),
                        Route::Sampled => general::intersect_sampled(
                            na, &wa, nb, &wb, acc, res, within, budget, stop,
                        ),
                        Route::Proved => {
                            general::intersect(na, &wa, nb, &wb, acc, res, within, budget, stop)
                                .map(|t| (t, None))
                        }
                    })
                    .map_err(|e| BooleanError::of_ssi(e, fa, fb, kinds))?;
                out.sampled.extend(owed.map(|owed| ([fa, fb], owed)));
                // The tracing's own retry (PF1216, `Owed::ScxRetry`), owed by the result
                // built from the answer as a sampled answer's proof is.
                out.sampled.extend(traced.owed.map(|owed| ([fa, fb], owed)));
                // PF3006: a sliver left out is read at stations (`Owed::RimStripWidth`), owed
                // by the result built from the answer.
                if !traced.strips.is_empty() {
                    out.sampled.push(([fa, fb], Owed::RimStripWidth));
                }
                out.strips
                    .extend(traced.strips.iter().map(|&t| ([fa, fb], t)));
                if read {
                    out.nets.insert([fa, fb], gaps);
                }
                Found::traced(traced, res, seams, [na, nb], owed, budget, stop)
                    .map_err(|e| BooleanError::of_ssi(e, fa, fb, kinds))?
            }
        };
        let worst = if acc_a >= acc_b { acc_a } else { acc_b };
        // Two cylinders answered partly coincident: the closed form's bands (PF670), whose
        // rulings' ends [`edge_end`] takes from the band.
        let banded = !found_here.coincident.is_empty()
            && matches!((sa, sb), (Surface::Cylinder(_), Surface::Cylinder(_)));
        // The ends of the bands' rulings (a band's ruling: a line the closed form placed off
        // both walls), from which [`edge_end`] takes the stretch of a rim inside a band.
        let rulings: Vec<Point3> = found_here
            .curves
            .iter()
            .filter(|(c, _)| banded && is_ruling(c))
            .flat_map(|(c, _)| [c.curve.point(c.span.min()), c.curve.point(c.span.max())])
            .collect();
        let shared: Vec<SharedRegion> = found_here
            .coincident
            .into_iter()
            .filter(|o| match o {
                SharedRegion::Polygon(o) => o.has_width(sa, reach),
                SharedRegion::InBothFaces(_) => true,
            })
            .collect();
        if let Some(first) = shared.first() {
            out.coincident.push(Coincidence {
                faces: [fa, fb],
                same: same_sense(sa, sb, first),
                shared,
                film,
            });
        }
        if found_here.curves.is_empty() && found_here.points.is_empty() {
            continue;
        }
        let mut near = ix.through(fa, fb);
        branches(
            ops,
            &ix,
            &of,
            (&found_here.curves, &found_here.branches),
            (reach, worst),
            (&found.points, added),
            &mut near,
            budget,
            stop,
        )?;
        pole_points(
            &of,
            &found_here.curves,
            res.zone().mm() + reach,
            (&found.points, added),
            &mut near,
            budget,
            stop,
        )?;
        // An opened mouth's edge from the pole runs inside the mouth to the mouth's edge
        // (PF2787, [`mouth_ends`]): opened with the plane's piece there, no contact.
        if !out.opened.contains(&[fa, fb]) {
            pole_edge_along(
                ops,
                &of,
                (res.zone().mm() + reach, reach),
                [found.points.as_slice(), added.as_slice()],
                &near,
                budget,
                stop,
            )?;
        }
        if welded {
            for p in weld_seams(ops, &of, &found_here.curves, reach, budget, stop)? {
                let i = found.points.len() + added.len();
                ix.add(i, &p);
                near.push(i);
                added.push(p);
            }
        }
        for (((((c, closed), given), sampled), stated), defs) in found_here
            .curves
            .iter()
            .zip(&found_here.given)
            .zip(&found_here.sampled)
            .zip(&found_here.stated)
            .zip(&found_here.defs)
        {
            sections(
                ops,
                &ix,
                [&found.points, added],
                &near,
                &of,
                c,
                (given, *sampled),
                (*stated, defs.as_ref()),
                *closed,
                reach,
                worst,
                budget,
                stop,
                (&mut out.sections, &mut off),
                (&found.spans, &mut beside, spreads),
                (&mut fresh, &rulings, out.opened.contains(&[fa, fb]), welded),
            )?;
            // The open ends made points (`PF1124`): merged points from here on, for this
            // pair's later curves, and the next pass's seeds.
            for end in fresh.drain(..) {
                let i = found.points.len() + added.len();
                ix.add(i, &end.point);
                near.push(i);
                added.push(end.point.clone());
                made.push(end);
            }
        }
        crossing_runs(
            ops,
            &ix,
            [&found.points, added],
            &near,
            &of,
            &found.spans,
            worst,
            budget,
            stop,
            &mut beside,
        )?;

        for &p in &found_here.points {
            // A touch within reach of a merged point is that point: the build places it at
            // the point's vertex (`cells::touches`), which stage 3 placed, so a foot the tests
            // below take on a curved NURBS edge there is not built on and owes nothing (row
            // PF2522: an SSI touch at a corner clip, PF2114 Q1, on a thread's rim where its
            // edge already crosses the cap).
            let point = near.iter().copied().find(|&i| {
                merged([&found.points, added], i).is_some_and(|q| q.at.distance(p) <= reach + q.gap)
            });
            let feet = point.map(|_| {
                ix.feet
                    .lock()
                    .unwrap_or_else(PoisonError::into_inner)
                    .clone()
            });
            // Kept when on both faces and inside one: a point on both boundaries is where
            // their edges meet, a stage-3 point already. Where both are seams the faces run on
            // across them, and the touch is inside both (row PF2875: a ball dipping into a
            // torus's inner equator, its seam over the torus's seam meridian, was dropped and
            // the lens there lost unread).
            let (mut outside, mut boundary, mut edge) = (false, 0, false);
            for o in &of {
                match place(ops, &ix, *o, p, worst, Want::First, budget, stop)? {
                    Place::Outside => outside = true,
                    Place::Boundary(first) => {
                        boundary += 1;
                        // Every edge there is asked only past a seam first found.
                        edge |= !seams_only(ops, *o, &first)
                            || match place(ops, &ix, *o, p, worst, Want::All, budget, stop)? {
                                Place::Boundary(all) => !seams_only(ops, *o, &all),
                                _ => true,
                            };
                    }
                    Place::Inside | Place::Near => {}
                }
            }
            if let Some(feet) = feet {
                *ix.feet.lock().unwrap_or_else(PoisonError::into_inner) = feet;
            }
            if !outside && (boundary < of.len() || !edge) {
                out.touches.push(Touch {
                    faces: [fa, fb],
                    at: p,
                    point,
                });
            }
        }
    }
    // The pieces proved off the edge their samples read them along, now that every pair's
    // coincidence is known: one that would stand beside a crease as a section of its own
    // bounds with it a strip thinner than the resolution, and refuses (PF2954); else it is
    // read along the edge, owed.
    for o in off {
        if beside_its_edge(ops, o.side, o.edge, o.face, &out.coincident) {
            return Err(BooleanError::Refused(
                BooleanRefusal::ThinnerThanResolution { faces: o.faces },
            ));
        }
        ix.owe_run(o.side, o.edge);
        beside.extend(o.spans);
    }
    // Stage 2's spans, then the stretches it read as crossings ([`stretch`]), each once: the
    // pairs of both faces beside an edge may name one.
    beside.sort_by(|p: &Span, q| {
        (p.side, p.edge, p.face)
            .cmp(&(q.side, q.edge, q.face))
            .then(p.t.min().total_cmp(&q.t.min()))
    });
    beside.dedup();
    for span in found.spans.iter().chain(&beside) {
        lying(
            ops,
            touched,
            &ix,
            [&found.points, added],
            span,
            budget,
            stop,
            &mut out.lying,
        )?;
    }
    out.lying.sort_by(|p, q| {
        (p.side, p.edge, p.face)
            .cmp(&(q.side, q.edge, q.face))
            .then(p.t.min().total_cmp(&q.t.min()))
    });
    out.lying.dedup();
    // A coincident pair read as touching along edges only (PF2984) shares a region after all
    // where an edge of either face runs inside the other: refused as before, by name.
    for t in &touching {
        if out
            .lying
            .iter()
            .any(|l| t.shares(l.side, l.edge, l.face, l.along, ops))
        {
            return Err(t.refused());
        }
    }
    out.feet = ix.feet.into_inner().unwrap_or_else(PoisonError::into_inner);
    out.runs = ix.runs.into_inner().unwrap_or_else(PoisonError::into_inner);
    out.retried = ix
        .retried
        .into_inner()
        .unwrap_or_else(PoisonError::into_inner);
    out.undecided = ix
        .undecided
        .into_inner()
        .unwrap_or_else(PoisonError::into_inner);
    Ok((out, made))
}

/// The merged point `i`: stage 3's, then the branch points stage 4 adds.
fn merged([found, added]: [&[Point]; 2], i: usize) -> Option<&Point> {
    found
        .get(i)
        .or_else(|| i.checked_sub(found.len()).and_then(|k| added.get(k)))
}

/// The points where a pair's curves pass a pole of either face's surface within `zone`
/// (the pole zone of the body's check, the use's reach plus the edge's) at no merged point
/// `near` lists: each the curve's point nearest the pole, a new merged point (no anchor,
/// on both faces) pushed to `added` and to `near` when inside both faces (`BO33b`). A use
/// lifting that near a pole is at the pole there, so the body's check holds an edge that
/// passes it to end there (`PoleNotVertex`): the sections cut each curve at the point, and
/// the pieces end at a vertex beside the pole as a seam crossing there already ends them.
/// A pole within coincidence of the other face is a merged point already, and its curve
/// is cut there.
fn pole_points(
    of: &[Of<'_>; 2],
    curves: &[(IntersectionCurve, bool)],
    zone: f64,
    (found, added): (&[Point], &mut Vec<Point>),
    near: &mut Vec<usize>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let poles: Vec<Point3> = of.iter().flat_map(|o| poles(o.face.surface())).collect();
    for (c, _) in curves {
        let cuts = Cuts::new(&c.curve, &c.span);
        for &pole in &poles {
            let taken = near.iter().any(|&i| {
                merged([found, added.as_slice()], i)
                    .is_some_and(|q| q.at.distance(pole) <= zone + q.gap)
            });
            if taken {
                continue;
            }
            // A conic's nearest point is closed form, as `branches`' distances are; a
            // B-spline's is a foot search.
            if matches!(c.curve, Curve::Nurbs(_)) {
                budget.charge(1)?;
            }
            let Some(t) = cuts.at(pole, zone) else {
                continue;
            };
            let p = c.curve.point(t);
            let mut on: [Vec<On>; 2] = Default::default();
            let mut gap = 0.0_f64;
            for (o, slot) in of.iter().zip(&mut on) {
                let foot = face_foot(o.face, o.side, p, budget, stop)?;
                if foot.side != Some(UvSide::Inside) {
                    break;
                }
                gap = gap.max(foot.distance);
                slot.push(On::Face {
                    face: o.face.id(),
                    uv: foot.uv,
                });
            }
            if on.iter().any(Vec::is_empty) {
                continue;
            }
            near.push(found.len() + added.len());
            added.push(Point {
                at: p,
                anchor: None,
                gap,
                on,
                tangent: false,
            });
        }
    }
    Ok(())
}

/// The points where a weld's curve ([`crate::weld`]) passes a seam of either face, each a new
/// merged point on the seam's edge and inside the other face. The curve stands off both
/// surfaces by half the reach, so no stage-3 point marks where it crosses a seam, as one
/// marks where a section on the surfaces themselves does; a weld about a pole (a ball's
/// bottom on a plate) crosses its seam once, and its loop winds without the cut there.
///
/// A weld's faces are a plane's (no seam) and a ball's, and a ball's seam is a meridian: the
/// crossings are the circle's against the seam's half-plane, in closed form
/// ([`crate::weld::seam_crossings`]), each proved on the edge by its foot within `reach`. A
/// seam is an edge both of whose uses are the face's. A weld does no seam work outside welds.
///
/// Two crossings within `reach` of each other:
/// - on the two faces' seams at one place, within the feet's rounding (two balls' poles
///   under the touch, their seams in one half-plane, PF2915): one point, at the circle's
///   middle between them, its foot on each seam taken there and proved within `reach`;
/// - on the two faces' seams farther apart (one ball's seam turned less than `reach / r`
///   from the other's): the piece of the circle between them is an edge shorter than the
///   resolution, which no body of it holds; at one vertex, the circle's piece beside it
///   would run across the other face's seam in its uv;
/// - on one face's seam (the circle grazes the seam's half-plane): the circle runs across the
///   seam for less than the resolution, an edge as short.
///
/// # Errors
///
/// [`BooleanRefusal::ShorterThanResolution`] for two crossings within `reach` that are not
/// one place; [`BooleanRefusal::ThinnerThanResolution`] on the pair where a crossing lies
/// outside the other face or a merged point's feet are not within `reach` of both seams;
/// [`BooleanUnsupported::Nurbs`] where a seam's foot owes a proof; the feet's errors.
fn weld_seams(
    ops: Operands<'_>,
    of: &[Of<'_>; 2],
    curves: &[(IntersectionCurve, bool)],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Point>, BooleanError> {
    let thin = || {
        BooleanError::Refused(BooleanRefusal::ThinnerThanResolution {
            faces: [of[0].face.id(), of[1].face.id()],
        })
    };
    let short = || BooleanError::Refused(BooleanRefusal::ShorterThanResolution);
    let faces = [of[0].face, of[1].face];
    let mut out = Vec::new();
    for (c, _) in curves {
        let Curve::Circle(circle) = &c.curve else {
            continue;
        };
        // Every crossing: the face's index, its seam, the circle's parameter and the point.
        let mut crossings: Vec<(usize, Edge<'_>, f64, Point3)> = Vec::new();
        for (k, o) in of.iter().enumerate() {
            let Surface::Sphere(sphere) = o.face.surface() else {
                continue;
            };
            let mut uses: Vec<EdgeId> = o
                .face
                .loops()
                .flat_map(|l| l.uses().map(|u| u.record().edge))
                .collect();
            uses.sort_unstable();
            let seams: Vec<EdgeId> = uses
                .array_windows::<2>()
                .filter(|[a, b]| a == b)
                .map(|[a, _]| *a)
                .collect();
            for &e in &seams {
                let Some(edge) = ops.of(o.side).edge(e) else {
                    continue;
                };
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    continue;
                };
                let mid = curve.point(interval.mid());
                let Some(ts) = crate::weld::seam_crossings(circle, c.span, sphere, mid) else {
                    continue;
                };
                for t in ts {
                    let p = c.curve.point(t);
                    let Some(foot) = edge_foot(edge, o.side, p, reach, budget, stop)? else {
                        continue;
                    };
                    if foot.distance <= reach {
                        foot.certified(e, o.side)?;
                        crossings.push((k, edge, t, p));
                    }
                }
            }
        }
        // The circle's parameters `t` and `s` apart round the turn.
        let apart = |t: f64, s: f64| {
            let d = (t - s).rem_euclid(TAU);
            d.min(TAU - d)
        };
        let mut done = vec![false; crossings.len()];
        for (i, &(k, edge, t, p)) in crossings.iter().enumerate() {
            if done.get(i).copied().unwrap_or(true) {
                continue;
            }
            let with =
                crossings.iter().enumerate().skip(i + 1).find(|(j, q)| {
                    !done.get(*j).copied().unwrap_or(true) && q.3.distance(p) <= reach
                });
            let mut on: [Vec<On>; 2] = Default::default();
            let (at, gap) = if let Some((j, &(l, other_edge, s, q))) = with {
                if l == k || q.distance(p) > crate::guard::feet_rounding(faces, p) {
                    return Err(short());
                }
                if let Some(slot) = done.get_mut(j) {
                    *slot = true;
                }
                // One point for both seams, at the circle's middle between the crossings,
                // each seam's foot taken there (not the crossing's own) and proved within
                // reach.
                let half = 0.5 * apart(t, s);
                let m = if (s - t).rem_euclid(TAU) <= PI {
                    t + half
                } else {
                    t - half
                };
                let at = c.curve.point(m);
                let mut gap = 0.0_f64;
                for (side_k, e) in [(k, edge), (l, other_edge)] {
                    let Some(o) = of.get(side_k) else {
                        continue;
                    };
                    let foot = edge_foot(e, o.side, at, reach, budget, stop)?
                        .filter(|f| f.distance <= reach)
                        .ok_or_else(thin)?
                        .certified(e.id(), o.side)?;
                    if let Some(slot) = on.get_mut(side_k) {
                        slot.push(On::Edge {
                            edge: e.id(),
                            t: foot.t,
                        });
                    }
                    gap = gap.max(foot.distance);
                }
                (at, gap)
            } else {
                let (Some(o), Some(other)) = (of.get(k), of.get(1 - k)) else {
                    continue;
                };
                let foot = edge_foot(edge, o.side, p, reach, budget, stop)?
                    .ok_or_else(thin)?
                    .certified(edge.id(), o.side)?;
                let theirs = face_foot(other.face, other.side, p, budget, stop)?;
                if theirs.side != Some(UvSide::Inside) || theirs.distance > reach {
                    return Err(thin());
                }
                if let Some(slot) = on.get_mut(k) {
                    slot.push(On::Edge {
                        edge: edge.id(),
                        t: foot.t,
                    });
                }
                if let Some(slot) = on.get_mut(1 - k) {
                    slot.push(On::Face {
                        face: other.face.id(),
                        uv: theirs.uv,
                    });
                }
                (p, foot.distance.max(theirs.distance))
            };
            out.push(Point {
                at,
                anchor: None,
                gap,
                on,
                tangent: false,
            });
        }
    }
    Ok(out)
}

/// Refuses a pair where an edge of one face runs from a pole vertex along the other face
/// (`BO32d`): the vertex is a merged point at the pole (within `zone` of it, the vertex within
/// coincidence of the other face), the same edge meets the other face again at a merged
/// point beyond the zone, and the edge's point halfway between the two, by parameter, lies
/// inside the other face within `reach`. The stages read such a contact as two points and a
/// section crossing between them, where the edge lies along the face; the imprint then
/// leaves the pole's loops open or the seeds in disagreement. Refused by name
/// ([`BooleanUnsupported::PoleEdgeAlong`]) until the lying piece is read through the pole's
/// star. One foot per such edge point; a pair with no merged vertex at a pole does no work.
fn pole_edge_along(
    ops: Operands<'_>,
    of: &[Of<'_>; 2],
    (zone, reach): (f64, f64),
    points: [&[Point]; 2],
    near: &[usize],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    for (k, (o, other)) in of.iter().zip(of.iter().rev()).enumerate() {
        let body = ops.of(o.side);
        for pole in poles(o.face.surface()) {
            let at_pole = |q: &Point| q.at.distance(pole) <= zone + q.gap;
            let vertices: Vec<VertexId> = near
                .iter()
                .filter_map(|&i| merged(points, i))
                .filter(|q| at_pole(q))
                .flat_map(|q| q.on.get(k).into_iter().flatten())
                .filter_map(|on| match on {
                    On::Vertex(v) => Some(*v),
                    _ => None,
                })
                .collect();
            if vertices.is_empty() {
                continue;
            }
            for q in near.iter().filter_map(|&i| merged(points, i)) {
                if at_pole(q) {
                    continue;
                }
                // Only a crossing inside the other face: where the far point is on one of its
                // edges or vertices, the lying stretch ends at that boundary, which the stages
                // build.
                if q.on
                    .get(1 - k)
                    .into_iter()
                    .flatten()
                    .any(|on| !matches!(on, On::Face { .. }))
                {
                    continue;
                }
                for on in q.on.get(k).into_iter().flatten() {
                    let On::Edge { edge, t } = *on else {
                        continue;
                    };
                    let Some(ed) = body.edge(edge) else {
                        continue;
                    };
                    let EdgeShape::Curve { curve, interval } = ed.shape() else {
                        continue;
                    };
                    for (v, tv) in ed.ends().into_iter().zip([interval.min(), interval.max()]) {
                        if !vertices.contains(&v) {
                            continue;
                        }
                        let mid = curve.point(0.5 * (t + tv));
                        let foot = face_foot(other.face, other.side, mid, budget, stop)?;
                        if foot.side == Some(UvSide::Inside) && foot.distance <= reach {
                            return Err(BooleanError::Unsupported(
                                BooleanUnsupported::PoleEdgeAlong {
                                    operand: o.side.operand(),
                                    edge,
                                },
                            ));
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

/// The branch points of a pair's answer (the closed forms' tangent points, the general
/// intersector's crossings) that end a curve, lie inside both faces and at no merged
/// point `near` lists: each a new merged point (no anchor, on both faces), pushed to
/// `added` and to `near`. A branch point is where the curves cross, the surfaces tangent:
/// four pieces end there and the faces get a vertex inside. A closed curve counts too: a
/// nodal pair's lobes (the tangent tee, Viviani's figure eight) each start and end at the
/// node, and without the point there the two lobes met at no vertex, so the cells read the
/// node as a contact of two pieces and refused it `non_manifold` (research 74 §85.1); with
/// it the sections cut each lobe at the node like any other. One on a face's boundary is a
/// stage-3 point already (an edge touching the other face there) or is made where a section
/// ends open there ([`edge_end`], PF2981); one outside a face ends no kept piece.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn branches(
    ops: Operands<'_>,
    ix: &Index,
    of: &[Of<'_>; 2],
    (curves, points): (&[(IntersectionCurve, bool)], &[Point3]),
    (reach, acc): (f64, Option<Accuracy>),
    (found, added): (&[Point], &mut Vec<Point>),
    near: &mut Vec<usize>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    'points: for &p in points {
        let ends = |(c, _): &(IntersectionCurve, bool)| {
            [c.span.min(), c.span.max()]
                .into_iter()
                .any(|t| c.curve.point(t).distance(p) <= reach)
        };
        if !curves.iter().any(ends) {
            continue;
        }
        let at_merged = near.iter().any(|&i| {
            merged([found, added.as_slice()], i).is_some_and(|q| q.at.distance(p) <= reach + q.gap)
        });
        if at_merged {
            continue;
        }
        // On a face's rim (within coincidence of a boundary edge) the point is the rim's, not
        // the face's inside, whichever side of the rim its foot reads by rounding (PF2981): a
        // node a march starts at a rim touch from stood inside the face or 1e-14 past it as
        // the root search's last bit fell. Made here with the face alone, it was on no pair
        // through the rim, whose sections then ran past it; left, it is made where a section
        // ends open on the rim ([`edge_end`]), on the rims of both faces and a seed of the
        // next pass, so every pair through them is cut there.
        for o in of {
            if !rim_edges(ops, ix, *o, p, acc, budget, stop)?.0.is_empty() {
                continue 'points;
            }
        }
        let mut on: [Vec<On>; 2] = Default::default();
        let mut gap = 0.0_f64;
        for (o, slot) in of.iter().zip(&mut on) {
            let foot = face_foot(o.face, o.side, p, budget, stop)?;
            if foot.side != Some(UvSide::Inside) {
                break;
            }
            gap = gap.max(foot.distance);
            slot.push(On::Face {
                face: o.face.id(),
                uv: foot.uv,
            });
        }
        if on.iter().any(Vec::is_empty) {
            continue;
        }
        near.push(found.len() + added.len());
        added.push(Point {
            at: p,
            anchor: None,
            gap,
            on,
            tangent: false,
        });
    }
    Ok(())
}

/// What a curve called closed is when its ends are one place within the bar it was traced to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Speck {
    /// A loop: not proved to stay at its start.
    Not,
    /// A speck proved within coincidence of one merged point over its whole length (the
    /// distance a stub is dropped at, [`pieces`]): the point stands for it.
    AtPoint,
    /// A speck at no merged point.
    Loose,
}

/// Whether the traced curve `c` over `span`, `closed` because its two ends are within `tol`,
/// never leaves them: an arc shorter than `tol` has both ends within it too, and is no loop
/// (`PF872`, two walls' corners on one plane, 1e-10 apart). Proved on the whole curve
/// ([`Curve::stays_within`]), never on its ends; a conic's loop is exact and is not asked.
///
/// The pin skips such a definition at imprint (`collapsed_beside_sibling`), where another
/// definition of its edge is kept. Here the point is merged already, so none is needed.
pub(crate) fn speck<'a>(
    c: &Curve,
    span: &Extent1d,
    closed: bool,
    tol: f64,
    reach: f64,
    points: impl IntoIterator<Item = &'a Point>,
) -> Speck {
    let (a, b) = (span.min(), span.max());
    if !closed || !matches!(c, Curve::Nurbs(_)) || !c.stays_within(a, b, c.point(a), tol) {
        return Speck::Not;
    }
    if points
        .into_iter()
        .any(|p| c.stays_within(a, b, p.at, reach))
    {
        Speck::AtPoint
    } else {
        Speck::Loose
    }
}

/// The kept pieces of one curve of a pair, into `out`. An open end made a merged point of its
/// own ([`edge_end`]) goes to `fresh`, numbered after `points` in order.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn sections(
    ops: Operands<'_>,
    ix: &Index,
    points: [&[Point]; 2],
    near: &[usize],
    of: &[Of<'_>; 2],
    c: &IntersectionCurve,
    (given, sampled): (&[Option<NurbsCurve<2>>; 2], Option<Measured>),
    (stated, defs): (Option<Stated>, Option<&Definitions>),
    closed: bool,
    reach: f64,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
    (out, off): (&mut Vec<Section>, &mut Vec<OffEdge>),
    (spans, beside, spreads): (&[Span], &mut Vec<Span>, &mut Vec<(usize, f64)>),
    (fresh, rulings, opened, welded): (&mut Vec<EdgeEnd>, &[Point3], bool, bool),
) -> Result<(), BooleanError> {
    let [oa, ob] = *of;
    // A band's ruling (PF670): a line the closed form placed off both walls, beside the
    // band's coincident piece of two cylinders.
    let band = (!rulings.is_empty() && is_ruling(c)).then_some(rulings);
    let faces = [oa.face.id(), ob.face.id()];
    // An open curve whose two ends meet within the reach is a loop (PF1741): read open, both
    // its ends fell on the one cut at the joint and [`pieces`] dropped the whole loop as two
    // stubs, a silent empty section (a NURBS wall's carried section, PF1735). It is closed
    // here, for every route that reaches this stage, or refused typed.
    // perf: two curve points per open curve; a trim and a clamp only where the ends meet.
    let looped;
    let no_pcurves = [None, None];
    let (c, given, closed) = match (closed, loop_of(c, reach)) {
        (true, _) | (false, Loop::Open) => (c, given, closed),
        (false, Loop::Closed(l)) => {
            looped = *l;
            (&looped, &no_pcurves, true)
        }
        (false, Loop::Unclosed) => {
            return Err(BooleanError::Unsupported(
                BooleanUnsupported::LoopNotClosed { faces },
            ));
        }
    };
    // Two planar faces crossing inside a coincident pair: the crossing is no feature.
    if matches!(c.curve, Curve::Line(_))
        && crate::strip_crossing::inside_coincident_pair(oa.face, ob.face, reach)
    {
        return Ok(());
    }
    let mut cuts: Vec<(f64, usize)> = Vec::new();
    let on_curve = Cuts::new(&c.curve, &c.span);
    let at_points = near.iter().filter_map(|&i| merged(points, i));
    let tol = ops.a.resolution().approx().mm();
    let speck = match speck(&c.curve, &c.span, closed, tol, reach, at_points) {
        Speck::AtPoint => return Ok(()),
        s => s == Speck::Loose,
    };
    // A speck at no merged point is no loop: it stays one open piece, refused if kept.
    let closed = closed && !speck;
    let mut oblique: Vec<(f64, usize)> = Vec::new();
    let mut widened: Vec<(f64, usize)> = Vec::new();
    for &i in near.iter().filter(|_| !speck) {
        let Some(p) = merged(points, i) else {
            continue;
        };
        budget.charge(1)?;
        let d = reach + p.gap;
        // An oblique cut is the pin's crossing region (`crossing_region`: a shallow crossing
        // known along the curve to the tolerance over the sine of its angle), and like it
        // reaches no farther than the capture distance ([`Operands::capture`]; the pin's proto
        // vertex holds nothing past it, `proto_vertex_contains_point`). Past it the curve's
        // crossing there is a place of its own (PF2530: a corner face's section 3.1e-3 off the
        // slab wall at the corner meets the corner's edge 0.137 from the corner, and the pin
        // makes a vertex there; held at the corner, the end 0.137 off it was dropped). A point
        // made at a section's end ([`edge_end`]) holds the next face's section no farther either
        // (PF2532: the corner's next face meets the edge 0.057 on, its own point, the edge
        // between the two lying on the wall).
        // A weld's curve ([`crate::weld`]) is cut at no oblique point: it stands half the
        // reach off both surfaces, where they part by the reach, and the edges that cross it
        // are its seams, crossed in closed form ([`weld_seams`]) on the curve. A point inside
        // its band (an edge's dip within the reach of the other face, the lens's own
        // contacts) lies under the resolution of both faces, not on the curve, and the band
        // goes with the other operand: cut onto the curve it would join the band's inside to
        // its rim (a seam's dip 2.2e-4 inside a weld 7.4e-3 across, the seam grazing it).
        // Nor is an opened mouth's curve: each of its lines ends where it crosses an edge, on
        // the curve, and a narrow mouth's lines pass within the capture distance of each
        // other's ends, where an oblique cut ran both into one edge (PF2957: the mouth 2e-4
        // wide).
        if let Some(t) = on_curve.at(p.at, d) {
            if c.curve.point(t).distance(p.at) > reach {
                widened.push((t, i));
            } else {
                cuts.push((t, i));
            }
        } else if !welded
            && !opened
            && let Some(t) = oblique_cut(of, &on_curve, p.at, d, budget, stop)?
            && c.curve.point(t).distance(p.at) <= d.max(ix.capture(ops))
        {
            oblique.push((t, i));
        }
    }
    // A point cut only obliquely, on an edge where a point on the curve cuts it already
    // ([`on_edge_of`]), stands beside that cut: the curve meets the edge once there, the
    // piece between the two is no longer than the reach and would end the curve at either.
    // The one on the curve is where curve and edge meet, so it is the cut (the pin's strip
    // contact at a crossing's end: the crossing's end and the ends of the edges bounding the
    // strip there are one place).
    let line = matches!(c.curve, Curve::Line(_));
    let stands_beside = |(t, i): (f64, usize), cuts: &[(f64, usize)]| {
        let at = c.curve.point(t);
        merged(points, i).is_some_and(|p| {
            cuts.iter().any(|&(u, j)| {
                merged(points, j).is_some_and(|q| {
                    c.curve.point(u).distance(at) <= reach + q.gap && on_edge_of(ops, p, q, line)
                })
            })
        })
    };
    let all: Vec<(f64, usize)> = cuts.iter().chain(&widened).copied().collect();
    oblique.retain(|&cut| !stands_beside(cut, &all));
    // A tangent point cut only obliquely where another point lies on the curve within the
    // reach is not that crossing: the curve's place there is the other point's (PF2234: the
    // graze's edge touch, 2.1e-5 below the cap's top on the sphere's seam, read the top as its
    // oblique cut beside the seam's own point there).
    oblique.retain(|&(t, i)| {
        let at = c.curve.point(t);
        !merged(points, i).is_some_and(|p| p.tangent && p.at.distance(at) > reach + p.gap)
            || !cuts.iter().any(|&(u, j)| {
                j != i
                    && merged(points, j).is_some_and(|q| {
                        let on = c.curve.point(u);
                        q.at.distance(on) <= reach && on.distance(at) <= reach + q.gap
                    })
            })
    });
    // So is a point that cuts the curve only through its gap (its own place farther than the
    // reach off the curve, its members spread), beside a cut of a point within the reach on
    // that edge (PF2239: a bore's seam vertex 1.35e-5 below where the sphere's meridian
    // crosses the seam, held with the meridian's foot 8.1e-6 from it, cut the section circle
    // at the crossing too, and the closed circle ran from the crossing's point to the vertex's).
    // perf: one curve point per near merged point, and the beside test per widened cut.
    widened.retain(|&cut| !stands_beside(cut, &cuts));
    cuts.extend(widened);
    cuts.extend(oblique);
    // A closed section no merged point cuts, beside a tangent point whose dip it crosses: cut at
    // the dip's crossings (PF2250, [`dip_crossings`]).
    if closed && cuts.is_empty() {
        let crossed = dip_crossings(
            ops, ix, points, near, of, &on_curve, reach, acc, budget, stop,
        )?;
        for (t, end) in crossed {
            let [found, added] = points;
            cuts.push((t, found.len() + added.len() + fresh.len()));
            beside.extend(end.spans.iter().copied());
            fresh.push(end);
        }
    }
    // An opened mouth's circle no merged point cuts: cut where the quadric face's boundary
    // edges cross it (PF2787, [`mouth_ends`]).
    if opened && closed && cuts.is_empty() {
        for (t, end) in mouth_ends(ops, of, c, &on_curve, reach, budget, stop)? {
            let [found, added] = points;
            cuts.push((t, found.len() + added.len() + fresh.len()));
            fresh.push(end);
        }
    }
    // A closed B-spline's end is its start: a cut found at (or within rounding of) the
    // end is the cut at the start, else the piece across the closing point would run on
    // past the domain (73 §27). So is a cut within rounding of the start: [`turned`] keeps
    // the curve as it is there, and the piece `[t0, t0 + length]` from a cut a few ulps on
    // ran past the domain's end by as many (PF1754: a NURBS wall's section closed by
    // [`loop_of`], cut 2e-14 past its start, an edge its reader cannot restrict).
    // On a closed B-spline the domain's ends are one knot inside the loop, at the start: a
    // cut whose piece to them is a pole (its control points within check test 15's pole
    // tolerance) is the cut at the start, as the pin's edge trim lands an end
    // (`knot_within_pole`, `NurbsCurve::pole_free_cut`). A cut a few thousandths of a micron
    // short of the closing point began the turned curve with a span the check refuses as an
    // inner pole (PF2054: a radial bore's rim closed 2.3e-9 short of the bore's seam). An
    // interior knot never moves a cut: the cut is the vertex's foot, where the section may
    // cross a face's seam, and a cut moved past it left a piece across the seam whose
    // pcurve jumps (two NURBS spheres, the knot 5.7e-13 before the crossing); nor does a
    // piece end short of its cut, which leaves the edge off its vertex (blends, shells and
    // seam turns then refused the trim).
    if let (Curve::Nurbs(n), true) = (&c.curve, closed) {
        let zone = ops.a.resolution().zone().mm();
        let d = n.domain();
        let near = 1e-12 * d.length();
        for cut in &mut cuts {
            // the cut lies in the domain (the curve's own foot), so the pole test's cut holds
            let to = n
                .pole_free_cut(cut.0, zone, true)
                .map_err(|_| BooleanError::Defect(BooleanDefect::LooseSection { faces }))?;
            // only the domain's ends (or rounding of them) move it, to the start
            if [to, cut.0]
                .into_iter()
                .any(|x| x >= d.max() - near || x <= d.min() + near)
            {
                cut.0 = d.min();
            }
        }
    }
    cuts.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
    // No dedup: `near` lists each point once (a face's points are pushed once per point), and
    // a point gives one cut, so two cuts at one point cannot arise here (§14.43).
    // A closed B-spline is turned to start at its first cut, so the piece across its
    // closing point is one span, `[t_n, t_0 + length]`, as a conic's is `[t_n, t_0 + 2 pi]`.
    let (curve, period) = match (&c.curve, closed, cuts.first()) {
        (Curve::Nurbs(n), true, Some(&(t0, _))) => (
            Curve::Nurbs(Arc::new(turned(n, t0).ok_or(BooleanError::Defect(
                BooleanDefect::LooseSection { faces },
            ))?)),
            c.span.length(),
        ),
        _ => (c.curve.clone(), TAU),
    };
    // Each pcurve turned with its curve, on the same parameter.
    let pcurves = given.clone().map(|p| {
        let p = match (closed, cuts.first()) {
            (true, Some(&(t0, _))) => turned(&p?, t0)?,
            _ => p?,
        };
        Some(Curve2::Nurbs(Arc::new(p)))
    });
    // The rows a closed form gave the curve on a screw wall, as iso lines ([`Source::Rows`]).
    let lines: [Option<(Curve2, f64)>; 2] = [0, 1].map(|k| {
        let g = c.pcurves.get(k)?.as_ref()?;
        Some((iso_line(&g.curve)?, g.gap.mm()))
    });
    let rows = (!closed).then(|| {
        Source::Rows([0, 1].map(|k| {
            let (line, gap) = lines.get(k)?.as_ref()?;
            match of.get(k)?.face.surface() {
                Surface::Procedural(wall) => Some((line, &**wall, *gap)),
                _ => None,
            }
        }))
    });
    for (t, ends) in pieces(&curve, c.span, closed, period, &cuts, reach) {
        let at = ends.map(|i| i.and_then(|i| merged(points, i)));
        // From a merged point back to it and never past its reach: the point itself, not a
        // curve (`PF770`; the edge's spans drop theirs in `lying`, `PF854`). Where a curve of
        // the pair touches a rim the intersector cuts it twice there, and the scrap between
        // the cuts has every sample on the rim or beside it. So is a piece between two
        // merged points that never leaves one end's reach: both points cut the curve within
        // that reach of the one, and the piece is that point (`PF983`: a point a zone off a
        // wall cuts a section across it where the point beside it does).
        // But a piece whose far end lies at its own point, which the merge kept farther than
        // the reach from the near one, joins the two and is a curve, though it stays within
        // the near one's reach (`PF1109`: a piece 1.0000000075e-5 long from one seam's point
        // to the other's, 1.0000000001e-5 apart, at a 1e-5 reach). In `PF983` the far end
        // is a zone off its point. The two points are apart by the reach alone, not by the
        // near one's gap too: the gap is the spread of the near point's members and says
        // nothing of the far point, and `at` is the first operand's vertex, so a gap-widened
        // test read a 0.0128 edge between two points as a scrap with one operand first and
        // kept it (0.02 from the other operand's vertex) with the other (`PF1770`: the
        // edge's two copies were then left unmerged, 30 edges where 29 close the shell).
        let [e0, e1] = [t.min(), t.max()].map(|end| curve.point(end));
        if let ([Some(i), Some(j)], [Some(p0), Some(p1)]) = (ends, at)
            && [(p0, p1, e1), (p1, p0, e0)].into_iter().any(|(p, q, far)| {
                let joins =
                    i != j && p.at.distance(q.at) > reach && far.distance(q.at) <= reach + q.gap;
                !joins && curve.stays_within(t.min(), t.max(), p.at, reach + p.gap)
            })
        {
            continue;
        }
        match judge(ops, ix, of, &curve, t, at, None, rows, acc, budget, stop)? {
            Verdict::Drop => {}
            Verdict::Along(side, e) => {
                if let [Some(i), Some(j)] = ends {
                    let mid = curve.point(t.mid());
                    beside.extend(stretch(
                        ops,
                        ix,
                        of,
                        spans,
                        (side, e),
                        [i, j],
                        mid,
                        acc,
                        budget,
                        stop,
                    )?);
                }
            }
            Verdict::Beside(side, e) => {
                let [Some(i), Some(j)] = ends else {
                    ix.owe_run(side, e);
                    continue;
                };
                let mid = curve.point(t.mid());
                let stretched: Vec<Span> = stretch(
                    ops,
                    ix,
                    of,
                    spans,
                    (side, e),
                    [i, j],
                    mid,
                    acc,
                    budget,
                    stop,
                )?
                .into_iter()
                .collect();
                // Put to the crease test ([`beside_its_edge`], which refuses it) only where it
                // would stand beside the edge as stage 4 keeps a section between two merged
                // points as it is (PF2911's placement): no tangent end to cut short of
                // (`hook_cut`, which cuts only at a tangent end), no pole beside it. Else it is
                // read along the edge, as its samples read it.
                let tangent = [i, j]
                    .into_iter()
                    .any(|k| merged(points, k).is_some_and(|q| q.tangent));
                let pole = beside_pole(of, &curve, &t, ops.a.resolution().zone().mm() + reach);
                let face = of.iter().find(|o| o.side != side).map(|o| o.face.id());
                match face {
                    Some(face) if !tangent && !pole => off.push(OffEdge {
                        side,
                        edge: e,
                        face,
                        faces,
                        spans: stretched,
                    }),
                    _ => {
                        ix.owe_run(side, e);
                        beside.extend(stretched);
                    }
                }
            }
            Verdict::Keep => {
                if beside_pole(of, &curve, &t, ops.a.resolution().zone().mm() + reach) {
                    return Err(BooleanError::Unsupported(
                        BooleanUnsupported::SectionBesidePole { faces },
                    ));
                }
                // The piece's extent, its open ends brought back onto the faces (`back_on`).
                let mut cut = [t.min(), t.max()];
                let ends = match ends {
                    [Some(i), Some(j)] => Some([i, j]),
                    [None, None] if closed => None,
                    // An opened mouth's line ends on a rim where the rim stands the zone off
                    // the other face: a point of its own (`edge_end`, PF2887), never the
                    // rim's tangent point the mouth replaces, however near it (PF2957: a gap
                    // a hair under the resolution, the lines within the capture distance of
                    // that point, ran both lines into it).
                    _ => match if opened {
                        None
                    } else {
                        spread_end(
                            ops,
                            points,
                            near,
                            of,
                            &curve,
                            t,
                            ends,
                            (reach, ix.capture(ops)),
                            budget,
                            stop,
                        )?
                    } {
                        // The dip is proved a touch: the piece ends at its tangent point,
                        // which records the spread to the piece's open end.
                        Some(Spread {
                            point,
                            by,
                            proved: true,
                            rim,
                        }) => match ends {
                            [Some(i), None] if i != point => {
                                spreads.push((point, by));
                                Some([i, point])
                            }
                            [None, Some(j)] if j != point => {
                                spreads.push((point, by));
                                Some([point, j])
                            }
                            // The piece runs from the tangent point itself into the proved
                            // dip and ends on the other face's rim: all of it is the touch, which the point stands for with the
                            // spread recorded (the depth rule, 04 11-30; the pin's tangency
                            // witness takes such a range for the one contact at the point).
                            // PF2453, brep-bench utah-teapot: the handle's rim, tangent to the
                            // body's z = 0.9 ring edge at (-2, 0, 0.9), is cut by PF1818's
                            // margin clip 6.6e-5 along the dip.
                            [Some(i), None] | [None, Some(i)] if i == point && rim => {
                                spreads.push((point, by));
                                continue;
                            }
                            _ => {
                                return Err(BooleanError::Unsupported(
                                    BooleanUnsupported::TouchSpread { faces },
                                ));
                            }
                        },
                        Some(_) => {
                            return Err(BooleanError::Unsupported(
                                BooleanUnsupported::TouchSpread { faces },
                            ));
                        }
                        None if seam_sliver(
                            ops, points, near, of, &curve, t, ends, reach, budget, stop,
                        )? =>
                        {
                            return Err(BooleanError::Refused(
                                BooleanRefusal::ThinnerThanResolution { faces },
                            ));
                        }
                        // An open end on a boundary edge that runs along the other face
                        // from its next point: a point of its own (`PF1124`).
                        None => {
                            let mut got = ends;
                            for (slot, at) in got.iter_mut().zip(cut.iter_mut()) {
                                if slot.is_some() {
                                    continue;
                                }
                                *at = back_on(ops, ix, of, &curve, t, *at, acc, budget, stop)?;
                                let p = curve.point(*at);
                                let Some(end) = edge_end(
                                    ops,
                                    ix,
                                    points,
                                    of,
                                    (p, band, if opened { c.near.mm() } else { 0.0 }),
                                    acc,
                                    budget,
                                    stop,
                                )?
                                else {
                                    return Err(BooleanError::Defect(
                                        BooleanDefect::LooseSection { faces },
                                    ));
                                };
                                let [found, added] = points;
                                *slot = Some(found.len() + added.len() + fresh.len());
                                beside.extend(end.spans.iter().copied());
                                fresh.push(end);
                            }
                            match got {
                                [Some(i), Some(j)] => Some([i, j]),
                                _ => {
                                    return Err(BooleanError::Defect(
                                        BooleanDefect::LooseSection { faces },
                                    ));
                                }
                            }
                        }
                    },
                };
                // An end moves only inward, no farther than `judge`'s last sample before it, so
                // the extent is never empty; `t` itself where no end moved.
                let t = Extent1d::new(cut[0], cut[1]).unwrap_or(t);
                let kept = match ends {
                    Some(at) => hook_cut(
                        ops, points, of, &curve, t, at, reach, faces, spreads, budget, stop,
                    )?,
                    None => t,
                };
                // A cut tail is gone from the curve and its pcurves too (the check reads each
                // curve over its own domain): cut exactly, on the same parameter.
                let (curve, pcurves, t) = if kept == t {
                    (curve.clone(), pcurves.clone(), t)
                } else {
                    let Curve::Nurbs(n) = &curve else {
                        return Err(BooleanError::Defect(BooleanDefect::LooseSection { faces }));
                    };
                    let cut = n
                        .trimmed(kept)
                        .map_err(|_| BooleanError::Defect(BooleanDefect::LooseSection { faces }))?;
                    let mut pcs = pcurves.clone();
                    for pc in &mut pcs {
                        if let Some(Curve2::Nurbs(q)) = pc {
                            let q = q.trimmed(kept).map_err(|_| {
                                BooleanError::Defect(BooleanDefect::LooseSection { faces })
                            })?;
                            *pc = Some(Curve2::Nurbs(Arc::new(q)));
                        }
                    }
                    (Curve::Nurbs(Arc::new(cut)), pcs, kept)
                };
                let stated = local_definitions(stated, defs, &curve, t);
                out.push(Section {
                    faces,
                    curve,
                    t,
                    contact: c.contact,
                    ends,
                    pcurves,
                    sampled: sampled.map(sampled_record),
                    stated,
                    gaps: c.pcurves.each_ref().map(|p| p.as_ref().map(|p| p.gap)),
                    near: c.near,
                });
            }
        }
    }
    Ok(())
}

/// `stated` for the piece of `curve` over `t` (row PF2656): its distance from the faces' own
/// surfaces' crossing the largest bound of the [`Definitions`] pieces whose boxes meet the
/// piece's (its control points' box, which holds it where the weights are positive; the
/// whole curve's bound elsewhere). A section along a steep crease so keeps its own spans'
/// bound, not a shallow flank's on the same branch.
fn local_definitions(
    stated: Option<Stated>,
    defs: Option<&Definitions>,
    curve: &Curve,
    t: Extent1d,
) -> Option<Stated> {
    let (Some(mut st), Some(defs)) = (stated, defs) else {
        return stated;
    };
    let piece = match curve {
        Curve::Nurbs(n) if n.domain() == t => Some(Arc::clone(n)),
        Curve::Nurbs(n) => n.trimmed(t).ok().map(Arc::new),
        _ => None,
    };
    let held = piece.filter(|n| n.weights().is_none_or(|w| w.iter().all(|&w| w > 0.0)));
    let bound = held
        .and_then(|n| {
            let (first, rest) = n.points().split_first()?;
            let (lo, hi) = rest.iter().fold((*first, *first), |(l, h), q| {
                (
                    [l[0].min(q[0]), l[1].min(q[1]), l[2].min(q[2])],
                    [h[0].max(q[0]), h[1].max(q[1]), h[2].max(q[2])],
                )
            });
            // The trim's rounding: the box grown by 64 roundings of its largest coordinate.
            let size = lo.iter().chain(&hi).fold(0.0_f64, |m, x| m.max(x.abs()));
            let g = 64.0 * f64::EPSILON * size;
            let corner = |p: [f64; 3], g: f64| Point3::new(p[0] + g, p[1] + g, p[2] + g);
            Some(defs.over(corner(lo, -g), corner(hi, g)))
        })
        .unwrap_or(defs.within);
    st.definitions = Some(bound.mm());
    Some(st)
}

/// The stretch of the edge `e` of `side` that a dropped piece of a section between the points
/// `ends`, its middle `mid`, runs along: the edge's piece between the same two points, next to
/// each other on it. It lies on the other face within coincidence, so it stands for the
/// section there.
///
/// Stage 2 reads an edge that crosses a surface at a small angle as a crossing, not as a
/// span, though it stays within coincidence of the surface for a while on either side. Where
/// another point falls in that while (a screw's seam, its axis 4e-4 off its hole's: #24064),
/// the section ends there and the crossing is a second point: without the stretch between
/// them the cut is left open.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn stretch(
    ops: Operands<'_>,
    ix: &Index,
    of: &[Of<'_>; 2],
    spans: &[Span],
    (side, e): (Side, EdgeId),
    ends: [usize; 2],
    mid: Point3,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Span>, BooleanError> {
    let (Some(ed), Some(other)) = (
        ops.of(side).edge(e),
        of.iter().find(|o| o.side == side.other()),
    ) else {
        return Ok(None);
    };
    let EdgeShape::Curve {
        curve: line,
        interval,
    } = ed.shape()
    else {
        return Ok(None);
    };
    // Stage 2's spans are in (side, edge, face) order: one there answers for the edge.
    let face = other.face.id();
    if spans
        .binary_search_by_key(&(side, e, face), |s| (s.side, s.edge, s.face))
        .is_ok()
    {
        return Ok(None);
    }
    let mut cuts = ix.along(side, ed, interval);
    if !ends.iter().all(|i| cuts.iter().any(|(_, k)| k == i)) {
        return Ok(None);
    }
    let reach = ops.coincidence(recorded(ed.accuracy()), acc);
    let Some(foot) = edge_foot(ed, side, mid, reach, budget, stop)? else {
        return Ok(None);
    };
    cuts.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
    let t = cuts.windows(2).find_map(|w| match *w {
        [(a, i), (b, j)] if (a..=b).contains(&foot.t) && ([i, j] == ends || [j, i] == ends) => {
            Extent1d::new(a, b)
        }
        _ => None,
    });
    // Between two crossings the edge is proved to make with the other surface, the edge is
    // inside it, not along it: the piece is dropped with no stretch (PF2234).
    if t.is_some_and(|t| inside_between_crossings(line, t, other.face.surface(), reach)) {
        return Ok(None);
    }
    Ok(t.map(|t| Span {
        side,
        edge: e,
        face,
        t,
        ranged: false,
        // Both of its ends are points: nothing is read by a window's end.
        read: reach,
        bridged: None,
    }))
}

/// The stretches beside a small-angle crossing (`PF1074`): where a merged point `near` lists
/// is an edge of one face of `of` crossing the other face at under about 7 degrees (the
/// sine of the angle at most `2 / OBLIQUE`, the angle an oblique cut reads), and the edge
/// stays within the
/// coincidence of that face's surface from the crossing to the next point on the edge, either
/// way, the window between the two lies on the face as a span does.
///
/// Stage 2 reads an edge that crosses a surface at a small angle as a crossing, not as a span,
/// though it stays within coincidence of the surface for a while on either side. A section
/// piece dropped along the edge gives one side its stretch ([`stretch`]); the other side, a
/// gap where no section runs (WR-614: a box's edge crossing the other box's face at 0.1 rad up
/// to the edge of a hole 5e-5 on), is left with nothing imprinted, and the face across the
/// gap never forms. The window is proved, never sampled: the next point is within the
/// coincidence of the face (a point on it, or on one of its edges or vertices: a contact of
/// the face), and the edge's whole stretch between the two is within the coincidence and the
/// larger of the two points' gaps of the face's surface ([`curve_surface_gap`]). Stage 2's spans answer for the edge where
/// there is one; [`lying`] judges each window's pieces against the face.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn crossing_runs(
    ops: Operands<'_>,
    ix: &Index,
    points: [&[Point]; 2],
    near: &[usize],
    of: &[Of<'_>; 2],
    spans: &[Span],
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Vec<Span>,
) -> Result<(), BooleanError> {
    for &i in near {
        let Some(q) = merged(points, i) else {
            continue;
        };
        let [oa, ob] = *of;
        for (mine, other) in [(oa, ob), (ob, oa)] {
            let side = mine.side;
            let crossing =
                q.on.get(usize::from(other.side == Side::B))
                    .into_iter()
                    .flatten()
                    .find_map(|o| match *o {
                        On::Face { face, uv } if face == other.face.id() => Some(uv),
                        _ => None,
                    });
            let Some(uv) = crossing else {
                continue;
            };
            let edges = q.on.get(usize::from(side == Side::B)).into_iter().flatten();
            for &on in edges {
                let On::Edge { edge: e, t: tq } = on else {
                    continue;
                };
                let face = other.face.id();
                if spans
                    .binary_search_by_key(&(side, e, face), |s| (s.side, s.edge, s.face))
                    .is_ok()
                {
                    continue;
                }
                let Some(ed) = ops.of(side).edge(e) else {
                    continue;
                };
                let EdgeShape::Curve { curve, interval } = ed.shape() else {
                    continue;
                };
                let reach = ops.coincidence(recorded(ed.accuracy()), acc);
                let mut cuts = ix.along(side, ed, interval);
                cuts.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
                let Some(at) = cuts.iter().position(|&(_, j)| j == i) else {
                    continue;
                };
                // A small angle only, as an oblique cut reads one ([`OBLIQUE`]: about 7
                // degrees); at a steeper crossing a window within reach is a speck by the
                // crossing, which the touch rules read.
                let (Some(dir), Some(normal)) = (
                    curve.tangent_dir(tq, Approach::Above),
                    other.face.surface().normal(uv, [Approach::Above; 2]),
                ) else {
                    continue;
                };
                if dir.as_vec().dot(normal.as_vec()).abs() * OBLIQUE > 2.0 {
                    continue;
                }
                let before = at.checked_sub(1).and_then(|b| cuts.get(b));
                for &(tn, j) in before.into_iter().chain(cuts.get(at + 1)) {
                    let Some(n) = merged(points, j) else {
                        continue;
                    };
                    if !touches(other, &n.on) {
                        continue;
                    }
                    // The ends' slack is the gap each end's vertex will record, which the
                    // loop writer holds the piece to ([`crate::imprint::ends_gap`]): a point
                    // at an operand vertex keeps that vertex's own record, not its gap
                    // (PF2749: a bore's seam vertex 6e-6 off its hole stretched a window
                    // round the far side of its rim, 1.2e-5 off the hole, and the writer
                    // refused the lying piece).
                    let within = reach + held_gap(ops, q).max(held_gap(ops, n));
                    let Some(over) = Extent1d::new(tq.min(tn), tq.max(tn)) else {
                        continue;
                    };
                    // the window's middle first: one foot turns away an edge that leaves the
                    // surface between two crossings. The middle is within the reach itself,
                    // the one allowance (PF1179), with no slack for the ends' gaps, as a band's
                    // stretch is read ([`edge_end`]): a window from one band's ruling end to the
                    // other's, across the walls' parting, would tie with that slack at a
                    // parting of one and a half zones (a shank 1.5e-5 off its hole).
                    // A window between two crossings the edge is proved to make with the
                    // surface is inside it, not on it (PF2234).
                    if inside_between_crossings(curve, over, other.face.surface(), reach) {
                        continue;
                    }
                    let mid = curve.point(over.mid());
                    if face_foot(other.face, other.side, mid, budget, stop)?.distance > reach {
                        continue;
                    }
                    let proved = match curve_surface_gap(
                        curve,
                        &over,
                        other.face.surface(),
                        Aim::Against(within),
                        budget,
                        stop,
                    ) {
                        Ok(gap) => gap.exceeds(within) == Some(false),
                        Err(GapError::Undecided {
                            why: Short::Stopped,
                            ..
                        }) => return Err(BooleanError::Cancelled),
                        // Owed::ScxRetry (PF1223, kept; no pin twin): a gap search left
                        // undecided (budget Exhausted, Precision) or not finite reads as an
                        // unproved window, and stage 2's reading of the crossing stands, as
                        // before PF1074. The edge is noted ([`FaceFace::undecided`]) and the
                        // result built from it owes ScxRetry (For/Against in docs/88
                        // ops-misc1 slice 2).
                        Err(_) => {
                            ix.undecided
                                .lock()
                                .unwrap_or_else(PoisonError::into_inner)
                                .insert((side, e));
                            false
                        }
                    };
                    if proved {
                        out.push(Span {
                            side,
                            edge: e,
                            face,
                            t: over,
                            ranged: false,
                            read: reach,
                            bridged: None,
                        });
                    }
                }
            }
        }
    }
    Ok(())
}

/// The gap the vertex made at merged point `p` records: an operand vertex's own record where
/// the point is one ([`Imprint`](crate::imprint::Imprint) keeps it), else the point's gap.
fn held_gap(ops: Operands<'_>, p: &Point) -> f64 {
    match p.anchor {
        Some((side, v)) => ops
            .of(side)
            .vertex(v)
            .and_then(|v| recorded(v.accuracy()))
            .map_or(0.0, |a| a.length().mm()),
        None => p.gap,
    }
}

/// Whether a merged point's entities `on` (both sides') name the face `of`, an edge of its
/// loops or a vertex of one: a contact of that face.
fn touches(of: Of<'_>, on: &[Vec<On>; 2]) -> bool {
    let Some(on) = on.get(usize::from(of.side == Side::B)) else {
        return false;
    };
    let id = of.face.id();
    let edges = || {
        of.face
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .map(Use::edge)
    };
    on.iter().any(|o| match *o {
        On::Face { face, .. } => face == id,
        On::Edge { edge, .. } => edges().any(|e| e.id() == edge),
        On::Vertex(v) => edges().any(|e| e.ends().contains(&v)),
    })
}

/// The poles of `s` the body's check holds pcurves to: a sphere's two, a cone's apex, a
/// closed torus's.
pub(crate) fn poles(s: &Surface) -> Vec<Point3> {
    match s {
        Surface::Sphere(k) => k.poles().iter().map(|p| p.point).collect(),
        Surface::Cone(k) => vec![k.pole().point],
        Surface::Torus(k) => k.pole().map(|p| p.point).into_iter().collect(),
        _ => Vec::new(),
    }
}

/// Whether the kept piece `t` of `curve` passes within `zone` of a pole of either face's
/// surface while neither of its ends is that near (`BO33b`). `zone` is the pole zone of the
/// body's check, the use's reach plus the edge's: a pcurve point lifting that near a pole
/// is at the pole there, so a use passing it must end at it. A piece cut at the pole (a
/// pole vertex within coincidence of the other face is a merged point) ends there and
/// passes. The nearest point is the curve's inversion (closed form for conics), as for the
/// cuts.
fn beside_pole(of: &[Of<'_>; 2], curve: &Curve, t: &Extent1d, zone: f64) -> bool {
    let cuts = Cuts::new(curve, t);
    of.iter().flat_map(|o| poles(o.face.surface())).any(|p| {
        let near = |s: f64| curve.point(s).distance(p) <= zone;
        !near(t.min()) && !near(t.max()) && cuts.at(p, zone).is_some()
    })
}

/// A kept piece's open end in the dip beside a tangent merged point ([`spread_end`]).
struct Spread {
    /// The tangent merged point.
    point: usize,
    /// The distance from the point to the piece's open end.
    by: f64,
    /// Whether the edge's whole stretch from the point to the foot of the open end is proved
    /// within the coincidence (and the point's gap) of the other side's surface: the dip is
    /// then a touch (the depth rule), and the point stands for it.
    proved: bool,
    /// Whether the open end lies within the coincidence of a boundary edge of the other
    /// side's face too: a piece cut at that face's rim (PF1818's margin clip), not at a
    /// crossing with a third surface. Read only for a proved dip along an edge that is not a
    /// line or a circle, where the pin's tangency witness keeps the classifier's range.
    rim: bool,
}

/// Whether a kept piece of a section ends open on an edge that dips across the other side's
/// face by less than the coincidence, beside the dip's tangent merged point.
///
/// Stage 3 collapses such a dip to one tangent point, but a third surface (another face of
/// the edge's body) meets the face in a curve that crosses the edge inside the dip, a chord
/// up to `sqrt(2 r reach)` from the point. The piece's open end is that crossing: within
/// `reach` of an edge through the point, farther than `reach` plus the point's gap from the
/// point (nearer, the cut was missed, a different failure), and with the edge between the two
/// (its point halfway along, in parameter) still within `reach` plus the gap of the other
/// side's surface, so the dip runs unbroken from the point to the end. The dip is then
/// proved: the edge's whole stretch from the point to the end's foot within `reach` plus the
/// gap of that surface ([`curve_surface_gap`]). A proved dip is a touch by the depth rule
/// (04 11-30), so the piece ends at the point, which records the spread to the end as its gap
/// (60 §3.1 T1; the pin's tangency witness, WR-647 part A, #18064, takes such a range for the
/// one contact at the point). An unproved one is [`BooleanUnsupported::TouchSpread`], not a
/// defect. `None` where the end is no such crossing.
///
/// The edge through the point may end there: a tangent point at an operand vertex names the
/// vertex, and the edges of the piece's face ending at it are read the same way ([`through`],
/// `PF1731`). #23204's revolve cut: the slot's side edges touch the tool's cylinder at their top
/// vertices, and the walls' sections end on them 3e-5 below; the pin holds such an end at the
/// edge's crossing vertex (`find_proto_vertex_holding`, the edge piece within the face's band).
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn spread_end(
    ops: Operands<'_>,
    points: [&[Point]; 2],
    near: &[usize],
    of: &[Of<'_>; 2],
    curve: &Curve,
    t: Extent1d,
    ends: [Option<usize>; 2],
    (reach, capture): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Spread>, BooleanError> {
    let at = match ends {
        [Some(_), None] => t.max(),
        [None, Some(_)] => t.min(),
        _ => return Ok(None),
    };
    let p = curve.point(at);
    for &i in near {
        let Some(q) = merged(points, i).filter(|q| q.tangent) else {
            continue;
        };
        let within = reach + q.gap;
        // Past the capture distance the end is a place of its own, never the point's
        // ([`Operands::capture`]).
        let off = (p - q.at).length();
        if off <= within || off > capture.max(within) {
            continue;
        }
        for (side, on) in [Side::A, Side::B].into_iter().zip(&q.on) {
            let [oa, ob] = *of;
            let (mine, other) = if side == Side::A { (oa, ob) } else { (ob, oa) };
            for (edge, tq) in through(mine, on) {
                let Some(ed) = ops.of(side).edge(edge) else {
                    continue;
                };
                let EdgeShape::Curve { curve: e, .. } = ed.shape() else {
                    continue;
                };
                // A curved NURBS edge's foot is read as any curve's (PF2453): it is certified
                // ([`edge_foot`]), it only ends the stretch the dip is proved over (below), and
                // nothing is built on it: the piece ends at the tangent point. Its `owed`
                // names what a builder on the foot would owe, which this reading does not
                // build. The pin's witness decides lines and circles only and keeps the
                // classifier's range on any other edge (the curve on the edge over the
                // stretch); the proof here holds for any curve and gives the same body
                // (brep-bench utah-teapot: the handle's rim tangent to the body's z = 0.9 ring
                // edge, a cubic, at the touch (-2, 0, 0.9); PF1818's margin clip ends the
                // section 6.6e-5 along it).
                let Some(EdgeFoot {
                    t: tp, distance: d, ..
                }) = edge_foot(ed, side, p, reach, budget, stop)?
                else {
                    continue;
                };
                if d > reach {
                    continue;
                }
                let mid = e.point(0.5 * (tq + tp));
                if face_foot(other.face, other.side, mid, budget, stop)?.distance > within {
                    continue;
                }
                // An end on an edge of each side through the point is where the two edges
                // meet again, not the dip's crossing with a third surface: a point of its own
                // (`edge_end`), as the meet at the point is (PF1892: a round's rail line
                // crossing the far rim circle of its body's top twice, 0.028 apart, the
                // circle within the coincidence of the round between them; stage 2 reads
                // each operand's edge against the other's face as one touch, and spread to
                // either, the section's end there stood 0.014 or 0.028 off its vertex).
                if meets_again(ops, q, p, reach, budget, stop)? {
                    return Ok(None);
                }
                let proved = match Extent1d::new(tq.min(tp), tq.max(tp)) {
                    Some(over) => match curve_surface_gap(
                        e,
                        &over,
                        other.face.surface(),
                        Aim::Against(within),
                        budget,
                        stop,
                    ) {
                        Ok(gap) => gap.exceeds(within) == Some(false),
                        Err(GapError::Undecided {
                            why: Short::Stopped,
                            ..
                        }) => return Err(BooleanError::Cancelled),
                        Err(_) => false,
                    },
                    None => false,
                };
                // The pin's witness takes the range only on an edge it does not decide (not a
                // line or a circle); on those it keeps the refusal (brep-bench 3437's ring and
                // extruded profile: the cap's rim circle).
                let rim = proved
                    && !matches!(e, Curve::Line(_) | Curve::Circle(_))
                    && ends_on_rim(ops, other, p, reach, budget, stop)?;
                return Ok(Some(Spread {
                    point: i,
                    by: (p - q.at).length(),
                    proved,
                    rim,
                }));
            }
        }
    }
    Ok(None)
}

/// Whether the stretch `t` of the edge `e` lies between two crossings the edge is proved to
/// make with the surface `s`: `e` a line and `s` a sphere, the two roots of
/// [`line_sphere_roots`] apart by more than `reach` (two places, not one point), and each end
/// of `t` between them or within `reach` of one. Between its two crossings a line is inside
/// the ball, so the stretch does not lie on the sphere, however near it passes (PF2234: a
/// box's bottom edge 4.2e-6 inside a 0.68e-3 sphere between crossings 1.49e-4 apart; the
/// pin makes a vertex at each crossing and leaves the edge between them off the sphere).
///
/// For `s` a cylinder, where a chord within the reach is the touch strip the walls make
/// along it (`strip_plane_cylinder`, the pin's #24064), the stretch is inside only where it
/// also passes deeper than `reach` into the bar: its point nearest the chord's middle stands
/// provably farther than `reach` inside the cylinder (PF2938: a wall's top edge 1.00000125e-5
/// inside a tilted hole between crossings 1.79e-2 apart, beside which the hole's section with
/// the wall's top runs; lying on the hole, it left the hole's loops off its face). Such a
/// stretch is no span at any reading. Anything else is `false`, and the stretch is read as
/// before.
// perf: one closed-form root pair per line edge read against a sphere or a cylinder, and one
// interval distance for a cylinder; nothing for other kinds.
fn inside_between_crossings(e: &Curve, t: Extent1d, s: &Surface, reach: f64) -> bool {
    let Curve::Line(l) = e else {
        return false;
    };
    let (o, d) = (l.origin(), l.direction());
    let (roots, deep) = match s {
        Surface::Sphere(k) => (
            line_sphere_roots(o, d, k.frame().origin(), k.radius().mm()),
            None,
        ),
        Surface::Cylinder(k) => {
            let (c, z, r) = (k.frame().origin(), k.frame().z().as_vec(), k.radius().mm());
            (line_cylinder_roots(o, d, c, z, r), Some((c, z, r)))
        }
        _ => (None, None),
    };
    let Some([lo, hi]) = roots else {
        return false;
    };
    let speed = d.length();
    let slack = reach / speed;
    let between =
        (hi.lo - lo.hi) * speed > reach && lo.lo - slack <= t.min() && t.max() <= hi.hi + slack;
    let Some((c, z, r)) = deep else {
        return between;
    };
    let mid = (0.5 * (lo.mid() + hi.mid())).clamp(t.min(), t.max());
    between && depth_in_cylinder(o + d * mid, c, z, r).lo > reach
}

/// How far `p` stands inside the cylinder of axis point `c`, axis direction `z` and radius
/// `r` (negative outside), enclosed: `r` less its distance from the axis, taken square to the
/// axis in intervals as [`line_cylinder_roots`] takes it.
fn depth_in_cylinder(p: Point3, c: Point3, z: Vec3, r: f64) -> Ivl {
    let dot = |p: Vec3<Ivl>, q: Vec3<Ivl>| p.x * q.x + p.y * q.y + p.z * q.z;
    let zi = z.map(Ivl::from);
    let w = p.map(Ivl::from) - c.map(Ivl::from);
    let k = dot(zi, w) / dot(zi, zi);
    let flat = w - zi.map(|x| x * k);
    Ivl::from(r) - dot(flat, flat).sqrt()
}

/// Whether the line edge `e` at `t` is inside the ball of the sphere `s`, between its two
/// crossings and farther than `reach` from each, the crossings' enclosures (closed form)
/// farther apart than the reach. `false` for any other curve or surface.
pub(crate) fn deep_between_crossings(e: &Curve, t: f64, s: &Surface, reach: f64) -> bool {
    let (Curve::Line(l), Surface::Sphere(k)) = (e, s) else {
        return false;
    };
    let Some([lo, hi]) = line_sphere_roots(
        l.origin(),
        l.direction(),
        k.frame().origin(),
        k.radius().mm(),
    ) else {
        return false;
    };
    let slack = reach / l.direction().length();
    lo.hi + slack < t && t < hi.lo - slack
}

/// The crossings of the line edge `e` over `interval` with the sphere `s` where the edge's
/// point at `at` lies between them and they are farther apart than `reach`
/// ([`inside_between_crossings`]): the middles of the closed-form roots' enclosures, both
/// inside `interval`. `None` for any other curve or surface, or where either root is not.
// perf: one closed-form root pair per tangent hit of a line on a sphere.
pub(crate) fn proved_crossings(
    e: &Curve,
    interval: Extent1d,
    s: &Surface,
    at: f64,
    reach: f64,
) -> Option<[f64; 2]> {
    let (Curve::Line(l), Surface::Sphere(k)) = (e, s) else {
        return None;
    };
    let [lo, hi] = line_sphere_roots(
        l.origin(),
        l.direction(),
        k.frame().origin(),
        k.radius().mm(),
    )?;
    let ts = [lo.mid(), hi.mid()];
    let inside = Extent1d::new(at, at).is_some_and(|x| inside_between_crossings(e, x, s, reach))
        && ts.iter().all(|&t| interval.min() < t && t < interval.max());
    inside.then_some(ts)
}

/// The crossings of the line edge `e` over `interval` with the cylinder `k` where the edge's
/// point at `at` lies between them and they are farther apart than `reach`: the middles of the
/// closed-form roots' enclosures ([`line_cylinder_roots`]), both inside `interval`. `None`
/// where the roots do not part by more than the reach, or either is not inside. The caller
/// decides whether a shallow dip is a crossing pair or the touch strip (PF3258).
// perf: one closed-form root pair per tangent hit of a line on a cylinder.
pub(crate) fn proved_cylinder_crossings(
    l: &scx_curve::Line,
    interval: Extent1d,
    k: &scx_surface::Cylinder,
    at: f64,
    reach: f64,
) -> Option<[f64; 2]> {
    let (c, z, r) = (k.frame().origin(), k.frame().z().as_vec(), k.radius().mm());
    let [lo, hi] = line_cylinder_roots(l.origin(), l.direction(), c, z, r)?;
    let ts = [lo.mid(), hi.mid()];
    let apart = (hi.lo - lo.hi) * l.direction().length() > reach;
    let inside =
        lo.hi < at && at < hi.lo && ts.iter().all(|&t| interval.min() < t && t < interval.max());
    (apart && inside).then_some(ts)
}

/// The two roots of a line `o + t d` crossing the sphere of centre `c` and radius `r`, each
/// enclosed with outward rounding, in order; `None` where the enclosures are not finite or do
/// not part (a tangent line, or one too near tangent for the rounding to tell its crossings
/// apart), or where the line misses the sphere.
///
/// The roots of `|o + t d - c|^2 = r^2` are solved about the line's nearest point to the
/// centre `t0`, where the quadratic's middle coefficient is a few roundings:
/// `t = t0 + (-b' +- sqrt(b'^2 - a c')) / a`, `a = d.d`, `b' = d.(o + t0 d - c)`,
/// `c' = |o + t0 d - c|^2 - r^2`. Callers never merge two crossings by tolerance: where the
/// enclosures do not part, or lie within the reach of each other, the caller keeps its
/// refusal (PF2234).
fn line_sphere_roots(o: Point3, d: Vec3, c: Point3, r: f64) -> Option<[Ivl; 2]> {
    // the nearest point's parameter, as a float: any value keeps the roots exact, a near one
    // keeps `b'` small
    let t0 = -(d.dot(o - c)) / d.dot(d);
    chord_roots(o.map(Ivl::from) - c.map(Ivl::from), d.map(Ivl::from), t0, r)
}

/// The two roots of a line `o + t d` crossing the cylinder of axis point `c`, axis direction
/// `z` and radius `r`, each enclosed with outward rounding, in order; `None` as for
/// [`line_sphere_roots`] (a line along the axis has no two). The line and its offset from `c`
/// are taken square to the axis, `v - z (z . v) / (z . z)` in intervals, so the axis need
/// not be unit to the bit; the roots are then the sphere's of the flattened line in the
/// plane square to the axis.
fn line_cylinder_roots(o: Point3, d: Vec3, c: Point3, z: Vec3, r: f64) -> Option<[Ivl; 2]> {
    let dot = |p: Vec3<Ivl>, q: Vec3<Ivl>| p.x * q.x + p.y * q.y + p.z * q.z;
    let zi = z.map(Ivl::from);
    let zz = dot(zi, zi);
    let square = |v: Vec3<Ivl>| {
        let k = dot(zi, v) / zz;
        v - zi.map(|x| x * k)
    };
    let flat = |v: Vec3| v - z * (z.dot(v) / z.dot(z));
    let (df, wf) = (flat(d), flat(o - c));
    let t0 = -df.dot(wf) / df.dot(df);
    chord_roots(
        square(o.map(Ivl::from) - c.map(Ivl::from)),
        square(d.map(Ivl::from)),
        t0,
        r,
    )
}

/// The two roots of `|w + t d|^2 = r^2`, solved about `t0` ([`line_sphere_roots`]).
fn chord_roots(w: Vec3<Ivl>, di: Vec3<Ivl>, t0: f64, r: f64) -> Option<[Ivl; 2]> {
    let dot = |p: Vec3<Ivl>, q: Vec3<Ivl>| p.x * q.x + p.y * q.y + p.z * q.z;
    if !t0.is_finite() {
        return None;
    }
    let a = dot(di, di);
    let w0 = w + di.map(|x| x * Ivl::from(t0));
    let b = dot(di, w0);
    let ri = Ivl::from(r);
    let cc = dot(w0, w0) - ri * ri;
    let disc = b * b - a * cc;
    if !disc.is_positive() || !a.is_positive() {
        return None;
    }
    let h = disc.sqrt();
    let t0 = Ivl::from(t0);
    let lo = t0 + (Ivl::from(0.0) - b - h) / a;
    let hi = t0 + (Ivl::from(0.0) - b + h) / a;
    (lo.is_finite() && hi.is_finite() && lo.hi < hi.lo).then_some([lo, hi])
}

/// A kept piece over `t` whose end is held at a tangent merged point off the curve's end (a
/// proved dip's [`spread_end`], or a cut at a tangent point whose gap is the spread), cut short
/// of the turn the section makes there (PF2422).
///
/// Two surfaces that touch at the point and cross a little beside it meet in a hyperbola whose
/// centre is the point and whose tip is the piece's end, its radius about a sixth of the
/// spread: the section turns from its asymptote through the point to its tip sharper than
/// curve check test 14 allows (#23204's revolve cut: radius 5.2e-6, the asymptote 1.18 rad
/// off the tip). The pin's edge fits loosely through the tip (5.7e-5) and its vertex holds
/// 1.13e-4. Here the piece ends where the rest passes test 14 with its own geometry
/// ([`scx_curve::sharp_end_cut`], the test's own tolerance), and the tail beyond, certified
/// within its ball's far side from the point ([`Curve::piece_ball`]), is that end's gap: the
/// point records it as it records the spread. The tail is dropped only inside the touch the
/// point proves ([`in_dip`]). The trigger is the held tangent end alone; the cut place is the
/// check's.
///
/// # Errors
///
/// [`BooleanUnsupported::TouchSpread`] where the tail has no certified ball, or reaches past
/// the touch [`in_dip`] proves; the budget and the stop.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn hook_cut(
    ops: Operands<'_>,
    points: [&[Point]; 2],
    of: &[Of<'_>; 2],
    curve: &Curve,
    t: Extent1d,
    ends: [usize; 2],
    reach: f64,
    faces: [FaceId; 2],
    spreads: &mut Vec<(usize, f64)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Extent1d, BooleanError> {
    let Curve::Nurbs(n) = curve else {
        return Ok(t);
    };
    let mut kept = t;
    for (end, i) in ends.into_iter().enumerate() {
        let Some(q) = merged(points, i).filter(|q| q.tangent) else {
            continue;
        };
        let at = if end == 0 { kept.min() } else { kept.max() };
        if curve.point(at).distance(q.at) <= reach {
            continue;
        }
        let Ok(piece) = n.trimmed(kept) else {
            continue;
        };
        let res = ops.a.resolution();
        let cut =
            scx_curve::sharp_end_cut(&piece, end, res, budget, stop).map_err(|e| match e {
                scx_curve::PropertyError::Stopped => BooleanError::Cancelled,
                scx_curve::PropertyError::Exhausted(x) => BooleanError::of_budget(x),
                _ => BooleanError::Unsupported(BooleanUnsupported::TouchSpread { faces }),
            })?;
        let Some(cut) = cut else {
            continue;
        };
        // the tail's certified ball (its hull, rounding included): its far side from `q`
        let Some(by) = curve
            .piece_ball(cut.min(at), cut.max(at))
            .map(|(c, r)| c.distance(q.at) + r)
            .filter(|by| by.is_finite())
        else {
            return Err(BooleanError::Unsupported(BooleanUnsupported::TouchSpread {
                faces,
            }));
        };
        if !in_dip(ops, q, of, by, reach, budget, stop)? {
            return Err(BooleanError::Unsupported(BooleanUnsupported::TouchSpread {
                faces,
            }));
        }
        spreads.push((i, by));
        kept = match if end == 0 {
            Extent1d::new(cut, kept.max())
        } else {
            Extent1d::new(kept.min(), cut)
        } {
            Some(k) => k,
            None => return Ok(t),
        };
    }
    Ok(kept)
}

/// Whether the touch at the tangent merged point `q` is proved to reach `by` from it: an edge
/// of either side through `q` ([`through`]) runs, on one side of `q` and out to `by` from it,
/// proved within `reach` plus `q`'s gap of the other side's surface ([`curve_surface_gap`]),
/// as [`spread_end`] proves its dip (the depth rule's chord, `sqrt(2 r reach)` from the point).
/// [`hook_cut`] drops a section's tail only inside that region. Where along the edge `by` is
/// reached is found from the edge's speed at `q`, the step doubled while the edge falls short
/// (a choice of the stretch, which the gap then certifies).
fn in_dip(
    ops: Operands<'_>,
    q: &Point,
    of: &[Of<'_>; 2],
    by: f64,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let within = reach + q.gap;
    for (side, on) in Side::BOTH.into_iter().zip(&q.on) {
        let [oa, ob] = *of;
        let (mine, other) = if side == Side::A { (oa, ob) } else { (ob, oa) };
        for (edge, tq) in through(mine, on) {
            let Some(ed) = ops.of(side).edge(edge) else {
                continue;
            };
            let EdgeShape::Curve { curve: e, interval } = ed.shape() else {
                continue;
            };
            for dir in [-1.0, 1.0] {
                // from the step that reaches `by` at `q`'s speed, doubled while the edge
                // turns back short of it
                let [d1, _] = e.jet::<2>(tq, Approach::Above).d;
                let mut step = by / d1.length();
                let mut far = None;
                while step.is_finite() && step <= interval.length() {
                    let u = tq + dir * step;
                    if u < interval.min() || u > interval.max() {
                        break;
                    }
                    if e.point(u).distance(q.at) >= by {
                        far = Some(u);
                        break;
                    }
                    step *= 2.0;
                }
                let Some(over) = far.and_then(|u| Extent1d::new(tq.min(u), tq.max(u))) else {
                    continue;
                };
                budget.charge(1)?;
                match curve_surface_gap(
                    e,
                    &over,
                    other.face.surface(),
                    Aim::Against(within),
                    budget,
                    stop,
                ) {
                    Ok(gap) if gap.exceeds(within) == Some(false) => return Ok(true),
                    Err(GapError::Undecided {
                        why: Short::Stopped,
                        ..
                    }) => return Err(BooleanError::Cancelled),
                    _ => {}
                }
            }
        }
    }
    Ok(false)
}

/// Whether `p` lies within `reach` of a boundary edge of `of`'s face, inside it or at an end
/// ([`end_within`]), as [`on_rim_within`] reads a boundary. Only a distance is read: no point
/// is placed on the edge, so a curved NURBS edge's foot (certified, [`edge_foot`]) is not
/// recorded in [`FaceFace::feet`] (PF2453).
fn ends_on_rim(
    ops: Operands<'_>,
    of: Of<'_>,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for edge in of
        .face
        .loops()
        .flat_map(|l| l.uses().map(|u| u.record().edge))
    {
        let Some(ed) = ops.of(of.side).edge(edge) else {
            continue;
        };
        if end_within(ed, p, reach).is_some()
            || edge_foot(ed, of.side, p, reach, budget, stop)?.is_some_and(|f| f.distance <= reach)
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `p` lies within `reach` of an edge of each side that the merged point `q` is on:
/// those two edges, which meet at `q`, meet again at `p` ([`spread_end`]).
fn meets_again(
    ops: Operands<'_>,
    q: &Point,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for (side, on) in Side::BOTH.into_iter().zip(&q.on) {
        let mut found = false;
        for o in on {
            let On::Edge { edge, .. } = *o else {
                continue;
            };
            let Some(ed) = ops.of(side).edge(edge) else {
                continue;
            };
            if edge_foot(ed, side, p, reach, budget, stop)?.is_some_and(|f| f.distance <= reach) {
                found = true;
                break;
            }
        }
        if !found {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The edges of `mine`'s side a merged point's members `on` put it on, each with the edge's
/// parameter there: an edge member at its own parameter, and a vertex member on each of
/// `mine`'s open boundary edges that ends at the vertex, at that end (`PF1731`). Stage 3 keeps
/// a vertex in place of the edges it ends, so a tangent point at an edge's end vertex names the
/// vertex alone. A closed edge (a seam through the vertex) runs on past it: its dip is not the
/// edge's tail, and a cut beside it stays the seam-sliver test's (#25023).
fn through(mine: Of<'_>, on: &[On]) -> Vec<(EdgeId, f64)> {
    let mut out: Vec<(EdgeId, f64)> = Vec::new();
    for on in on {
        match *on {
            On::Edge { edge, t } => out.push((edge, t)),
            On::Vertex(v) => {
                for ed in mine
                    .face
                    .loops()
                    .flat_map(scx_brep::Loop::uses)
                    .map(Use::edge)
                {
                    let EdgeShape::Curve { interval, .. } = ed.shape() else {
                        continue;
                    };
                    let (start, end) = (ed.start().id(), ed.end().id());
                    let t = match (start == v, end == v) {
                        (true, false) => interval.min(),
                        (false, true) => interval.max(),
                        _ => continue,
                    };
                    if !out.contains(&(ed.id(), t)) {
                        out.push((ed.id(), t));
                    }
                }
            }
            On::Face { .. } => {}
        }
    }
    out
}

/// A kept piece's open end made a merged point of its own on a boundary edge ([`edge_end`]).
#[derive(Debug, Clone)]
struct EdgeEnd {
    /// The new merged point.
    point: Point,
    /// The edge's stretch from the point next to it on the edge to the new one, lying on the
    /// other face: two pieces where it runs past the ends of a closed edge.
    spans: Vec<Span>,
    /// The pair of faces whose section ended there.
    faces: [FaceId; 2],
}

/// The crossings a tangent merged point stands for on a closed section that no merged point
/// cuts (PF2250): each a new merged point on the boundary edge through the point and on the
/// other face ([`edge_end`]), with the section's parameter there.
///
/// Stage 2 reads an edge that dips into the other face's surface by no more than the reach as
/// one touch at the dip's middle, a true reading where the edge runs within the reach of the
/// surface across the whole dip. But the two faces' section crosses the edge at the dip's two
/// ends, and a closed section no merged point lies on is kept whole, so it crossed the edge's
/// face's boundary there (`pin_tests` `a_hole_whose_axis_misses_an_equal_crossing_hole_by_a_hair`,
/// 1e-5: a seam line 1e-5 inside the other hole's wall, its crossings 8.5e-3 apart, left a
/// closed section across the seam, `LoopsCross`). The pin intersects the section with the
/// face's boundary edges and cuts it there; here the edge's crossings with the other surface
/// are found at the rounding's resolution, where the dip's two ends are apart, and each one is
/// kept only where it is certified on the section (its foot within the reach), on the edge
/// (a certified foot) and joined to the tangent point by a stretch of the edge proved within
/// the reach and the point's gap of the other surface ([`edge_end`]); the edge's stretch is
/// that end's span, lying on the other face. Nothing is snapped: the points are the
/// crossings, not the tangent point.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn dip_crossings(
    ops: Operands<'_>,
    ix: &Index,
    points: [&[Point]; 2],
    near: &[usize],
    of: &[Of<'_>; 2],
    on_curve: &Cuts<'_>,
    reach: f64,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, EdgeEnd)>, BooleanError> {
    let mut out: Vec<(f64, EdgeEnd)> = Vec::new();
    // The rounding's resolution: a dip deeper than it has two crossings apart.
    let Some(fine) = Resolution::new(ops.a.resolution().zone() * (1.0 / 1024.0)) else {
        return Ok(out);
    };
    for &i in near {
        let Some(q) = merged(points, i).filter(|q| q.tangent) else {
            continue;
        };
        let within = reach + q.gap;
        for (side, on) in Side::BOTH.into_iter().zip(&q.on) {
            let [oa, ob] = *of;
            let (mine, other) = if side == Side::A { (oa, ob) } else { (ob, oa) };
            for (edge, _) in through(mine, on) {
                let Some(ed) = ops.of(side).edge(edge) else {
                    continue;
                };
                let EdgeShape::Curve { curve: e, interval } = ed.shape() else {
                    continue;
                };
                let Some(uv) = other.face.uv_box() else {
                    continue;
                };
                budget.charge(1)?;
                let hits = scx_surface::intersect_curve(
                    e,
                    interval,
                    other.face.surface(),
                    &uv,
                    fine,
                    budget,
                    stop,
                )
                .map_err(|x| crate::given::of_edge_face(x, side, edge, e, other.face.id()))?;
                for h in hits {
                    let scx_surface::CurveSurfaceHit::Point {
                        point: p,
                        contact: scx_surface::Contact::Crossing,
                        ..
                    } = h
                    else {
                        continue;
                    };
                    if p.distance(q.at) <= within
                        || out.iter().any(|(_, x)| x.point.at.distance(p) <= reach)
                    {
                        continue;
                    }
                    let Some(t) = on_curve.at(p, reach) else {
                        continue;
                    };
                    if let Some(end) =
                        edge_end(ops, ix, points, of, (p, None, 0.0), acc, budget, stop)?
                    {
                        out.push((t, end));
                    }
                }
            }
        }
    }
    Ok(out)
}

/// The points where the boundary edges of the quadric face of an opened pair (PF2787,
/// [`crate::mouth`]) cross its mouth's circle `c`, each with the circle's parameter: a new
/// merged point on the edge at its foot and on the plane's face at its foot there, the zone
/// off it as the circle stands ([`IntersectionCurve::near`]).
///
/// Stage 2 cuts a plane's section of a sphere where the sphere's edges cross the plane; the
/// mouth stands the zone off the plane, where stage 2 looked for no crossing, so a ball's
/// seam meeting the mouth around its pole is found here (a loop around a pole is no face's
/// boundary until the seam is cut where it crosses it). The edge's stretch inside the mouth
/// is opened with the mouth's piece of the plane, so no span lies on the plane.
///
/// perf: one curve-plane intersection per boundary edge of the quadric face, for opened
/// mouths' circles alone.
fn mouth_ends(
    ops: Operands<'_>,
    of: &[Of<'_>; 2],
    c: &IntersectionCurve,
    on_curve: &Cuts<'_>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, EdgeEnd)>, BooleanError> {
    let mut out: Vec<(f64, EdgeEnd)> = Vec::new();
    let Curve::Circle(circle) = &c.curve else {
        return Ok(out);
    };
    let [oa, ob] = *of;
    let (mine, plane) = match (oa.face.surface(), ob.face.surface()) {
        (Surface::Plane(_), _) => (ob, oa),
        (_, Surface::Plane(_)) => (oa, ob),
        _ => return Ok(out),
    };
    let side = mine.side;
    let k = usize::from(side == Side::B);
    let flat = Surface::Plane(scx_surface::Plane::new(*circle.frame()));
    let r = circle.radius().mm() + reach;
    let Some(uv) = Extent2d::from_bounds(-r, -r, r, r) else {
        return Ok(out);
    };
    let Some(fine) = Resolution::new(ops.a.resolution().zone() * (1.0 / 1024.0)) else {
        return Ok(out);
    };
    let mut edges: Vec<EdgeId> = mine
        .face
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .map(|u| u.record().edge)
        .collect();
    edges.sort_unstable();
    edges.dedup();
    for e in edges {
        let Some(ed) = ops.of(side).edge(e) else {
            continue;
        };
        let EdgeShape::Curve { curve, interval } = ed.shape() else {
            continue;
        };
        budget.charge(1)?;
        let hits = scx_surface::intersect_curve(curve, interval, &flat, &uv, fine, budget, stop)
            .map_err(|x| crate::given::of_edge_face(x, side, e, curve, plane.face.id()))?;
        for h in hits {
            let scx_surface::CurveSurfaceHit::Point {
                t: te, point: p, ..
            } = h
            else {
                continue;
            };
            if out.iter().any(|(_, x)| x.point.at.distance(p) <= reach) {
                continue;
            }
            let Some(t) = on_curve.at(p, reach) else {
                continue;
            };
            let at = face_foot(plane.face, plane.side, p, budget, stop)?;
            let mut on: [Vec<On>; 2] = [Vec::new(), Vec::new()];
            if let Some(slot) = on.get_mut(k) {
                slot.push(On::Edge { edge: e, t: te });
            }
            if let Some(slot) = on.get_mut(1 - k) {
                slot.push(On::Face {
                    face: plane.face.id(),
                    uv: at.uv,
                });
            }
            let faces = if side == Side::A {
                [mine.face.id(), plane.face.id()]
            } else {
                [plane.face.id(), mine.face.id()]
            };
            out.push((
                t,
                EdgeEnd {
                    faces,
                    point: Point {
                        at: p,
                        anchor: None,
                        gap: at.distance,
                        on,
                        tangent: false,
                    },
                    spans: Vec::new(),
                },
            ));
        }
    }
    Ok(out)
}

/// Whether `c` is a band's ruling (PF670): a line the closed form placed off both walls,
/// beside the band's coincident piece of two cylinders.
fn is_ruling(c: &IntersectionCurve) -> bool {
    matches!(c.curve, Curve::Line(_)) && c.near > Length::ZERO
}

/// The open end `end` of the kept piece of `curve` over `t`, brought back onto both faces: where
/// the end stands outside a face (farther than coincidence from it, [`Place::Outside`]), the
/// last place, by bisection from `judge`'s last sample before the end, that is not outside it
/// (PF2858). `end` itself where it is outside neither face, or where that sample is outside too.
///
/// A closed form clips its curves to the faces' uv boxes ([`analytic::intersect`]), and a
/// boundary edge that is no iso line of its face leaves the box loose by as much as the edge
/// leans across the iso lines: a bore's wall tilted `a` from its plane floor has its floor rim
/// run `r a` across the wall's height, so the section of the wall with a pilot hole's wall
/// (two lines where the walls cross) was clipped `r a` past the rim, 1.2e-5 under the floor at
/// `a = 8e-6`. Stage 2 cuts such a piece where it crosses the rim, at the rim's contact with
/// the other face; a rim lying within coincidence of the other face (stage 2's span, the
/// floor's inner edge on the hole's wall) gives no such contact, and the end, past the rim by
/// more than coincidence, was then no point of [`edge_end`]: `Defect(LooseSection)`. What is cut
/// off lies outside the face, no section of the pair; the end brought back is the curve's
/// crossing of the face's boundary, which [`edge_end`] then reads as any open end on a rim.
///
/// An end on the other face's boundary is brought back too (PF2942): a shank drilled across
/// the end of its crevice with the plate's hole wall (lsr3) has the crevice's end ruling end
/// on the plate's floor or top rim inside the drill's hole, off the shank's face; the piece
/// ends at the drill's mouth, where [`edge_end`] reads it. Left on the rim (PF2920), the
/// shank's wall was split along a ruling that runs on into the drill's hole, an edge of one
/// face (`Defect(Build)`, refused `Unsupported(Nurbs)` at the mouth). Read at the mouth, the
/// crevice's far side is the mouth, pinched within the zone of the hole's wall, and the union
/// is refused as thinner than the resolution ([`crate::build`] lens, PF2894), as the pin
/// refuses it. Before PF2894 that reading went on to build bodies whose faces cross by
/// 1.2-2.3 mm, which PF2920 stopped by leaving the end on the rim.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn back_on(
    ops: Operands<'_>,
    ix: &Index,
    of: &[Of<'_>; 2],
    curve: &Curve,
    t: Extent1d,
    end: f64,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, BooleanError> {
    // `judge`'s last sample before the end (as [`ends_beside`] reads it).
    let step = t.length() / f64::from(1_u32 << REFINE);
    let from = if end > t.mid() {
        end - step
    } else {
        end + step
    };
    let mut at = end;
    let [a, b] = *of;
    for o in [a, b] {
        let outside = |x: f64, budget: &mut Budget| -> Result<bool, BooleanError> {
            Ok(matches!(
                place(ops, ix, o, curve.point(x), acc, Want::First, budget, stop)?,
                Place::Outside
            ))
        };
        if !outside(at, budget)? || outside(from, budget)? {
            continue;
        }
        at = last(from, at, |x| Ok::<_, BooleanError>(!outside(x, budget)?))?;
    }
    Ok(at)
}

/// The boundary edges of `o`'s face that `p` is on, each within its coincidence by a certified
/// foot ([`edge_foot`]), as stage 3 merges an edge's contact: an [`On::Edge`] at the foot for
/// each, with the farthest foot's distance, and the edges whose foot owes `NurbsEdgeFoot` (a
/// curved NURBS edge), for a caller that builds on the point to record with the stage's other
/// feet.
fn rim_edges(
    ops: Operands<'_>,
    ix: &Index,
    o: Of<'_>,
    p: Point3,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<On>, f64, Vec<EdgeId>), BooleanError> {
    let k = usize::from(o.side == Side::B);
    let rim = ix.rims.get(k).and_then(|r| r.get(&o.face.id()));
    let near = rim.map_or_else(Vec::new, |r| r.near(ops, p, acc));
    let (mut on, mut gap, mut owed) = (Vec::new(), 0.0_f64, Vec::new());
    for (e, reach) in near {
        let Some(ed) = ops.of(o.side).edge(e) else {
            continue;
        };
        let Some(f) =
            edge_foot(ed, o.side, p, reach, budget, stop)?.filter(|f| f.distance <= reach)
        else {
            continue;
        };
        if f.owed.is_some() {
            owed.push(e);
        }
        gap = gap.max(f.distance);
        on.push(On::Edge { edge: e, t: f.t });
    }
    Ok((on, gap, owed))
}

/// Whether a kept piece of a section ends open on a boundary edge `E` of one face, where `E`
/// runs within the coincidence of the other face's surface from the merged point next to the
/// end on `E` to the end (`PF1124`, WR-580).
///
/// Stage 2 reads an edge that crosses a surface at a very small angle as one crossing: the
/// seat tube's end circle crosses the top tube's wall at about 1e-4 rad, within 3e-9 of it for
/// 0.018 mm either way, and the two true crossings 2.8e-4 apart are read as one point `q`. The
/// section of the two walls ends at the other crossing, `p0`, which then has no point: the
/// piece is left open. Here `p0` becomes a merged point on `E` at its foot and on the other
/// face, and `E`'s stretch from `q` to `p0` lies on the other face (pushed as a span, which
/// [`lying`] judges): `E` is cut at both, a short edge between them, as the pin builds it (12
/// edges, 8 vertices). The end is within the edge's coincidence of `E` (a certified foot), farther
/// than `q`'s reach from `q` (nearer, the cut was missed: a different failure), `q` is a
/// contact of the other face, and the stretch between them is proved within `reach` and
/// `q`'s gap of the other face's surface ([`curve_surface_gap`]), never sampled. Read only on
/// the way to a refusal. `None` where the end is no such crossing.
///
/// With `band`, the end is a ruling of a band the closed form answered (two parallel
/// cylinders crossing at a small angle: `scx_ssi::analytic` band, PF670): the band is where
/// the walls stay within the coincidence, so `E`'s stretch from a contact of the other face
/// inside it, or from the foot of another of the pair's ruling ends (`band` holds them all),
/// to the ruling's end lies within it by the closed form, and is not proved again by the gap
/// search, which reads the ruling's end, where the gap is the coincidence itself, as a tie.
/// The stretch's middle is still checked, so a stretch through the walls' parting (to the
/// other band's ruling or contact) is no such end.
///
/// `stand` is how far the end may stand off the other face by construction: an opened
/// mouth's line ([`crate::mouth`]) ends where the edge stands the zone off it (its `near`),
/// so the stretch is proved within that beyond the reach, not the next point's gap alone,
/// which at an exact touch is rounding and read the end's own stand-off as a tie (PF2957: a
/// cylinder of radius 100 touching a block's face). 0 for any other end.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn edge_end(
    ops: Operands<'_>,
    ix: &Index,
    points: [&[Point]; 2],
    of: &[Of<'_>; 2],
    (p, band, stand): (Point3, Option<&[Point3]>, f64),
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeEnd>, BooleanError> {
    let [oa, ob] = *of;
    for (mine, other) in [(oa, ob), (ob, oa)] {
        let side = mine.side;
        let k = usize::from(side == Side::B);
        let Some(rim) = ix.rims.get(k).and_then(|r| r.get(&mine.face.id())) else {
            continue;
        };
        for (e, reach) in rim.near(ops, p, acc) {
            let Some(ed) = ops.of(side).edge(e) else {
                continue;
            };
            let EdgeShape::Curve { curve, interval } = ed.shape() else {
                continue;
            };
            // A foot on a curved NURBS edge owes `NurbsEdgeFoot` (the pin drops the end on the
            // curve and builds on it), recorded with the stage's other feet once the end is
            // made (PF1685: a rod's section ending on a round thread's start rim).
            let Some(foot) =
                edge_foot(ed, side, p, reach, budget, stop)?.filter(|f| f.distance <= reach)
            else {
                continue;
            };
            let mut cuts = ix.along(side, ed, interval);
            cuts.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
            let after = cuts.partition_point(|&(t, _)| t < foot.t);
            let next = after
                .checked_sub(1)
                .and_then(|b| cuts.get(b))
                .into_iter()
                .chain(cuts.get(after));
            // The stretch's other end: the merged point next to the foot on `E` that touches
            // the other face; or, for a band's ruling, the foot on `E` of another ruling's
            // end inside the same band (PF670 edge-level R2: `E` crosses the other wall
            // inside the band at no determined place, so no point is made there, and the
            // band's two ruling ends bound `E`'s stretch in it). Both ends of one band read
            // the same stretch, whichever comes first.
            let mut far: Vec<(f64, f64)> = Vec::new();
            for &(tn, j) in next {
                let Some(n) = merged(points, j) else {
                    continue;
                };
                let within = reach + n.gap.max(stand);
                if n.at.distance(p) <= within || !touches(other, &n.on) {
                    continue;
                }
                far.push((tn, within));
            }
            // The feet on `E` of the pair's ruling ends: where `E` enters or leaves a band.
            let mut ruled: Vec<f64> = Vec::new();
            for &q in band.unwrap_or(&[]) {
                if let Some(f) = edge_foot(ed, side, q, reach, budget, stop)?
                    .map(|f| f.certified(e, side))
                    .transpose()?
                    .filter(|f| f.distance <= reach)
                {
                    ruled.push(f.t);
                }
            }
            far.extend(
                ruled
                    .iter()
                    .filter(|&&t| curve.point(t).distance(p) > reach)
                    .map(|&t| (t, reach)),
            );
            // A closed `E` (a rim circle) reaches the other end either way round: in a band,
            // the way that stays inside it.
            let (i0, i1) = (interval.min(), interval.max());
            let closed = band.is_some() && curve.point(i0).distance(curve.point(i1)) <= reach;
            for (tn, within) in far {
                let (lo, hi) = (tn.min(foot.t), tn.max(foot.t));
                let mut ways: Vec<(Vec<Extent1d>, f64)> = Vec::with_capacity(2);
                if let Some(over) = Extent1d::new(lo, hi) {
                    ways.push((vec![over], over.mid()));
                }
                if closed {
                    let pieces: Vec<Extent1d> = [Extent1d::new(hi, i1), Extent1d::new(i0, lo)]
                        .into_iter()
                        .flatten()
                        .filter(|x| x.length() > 0.0)
                        .collect();
                    let m = 0.5 * (hi + lo + (i1 - i0));
                    let m = if m > i1 { m - (i1 - i0) } else { m };
                    if !pieces.is_empty() {
                        ways.push((pieces, m));
                    }
                }
                let (end_p, end_q) = (curve.point(foot.t), curve.point(tn));
                let mut chosen = None;
                for (pieces, m) in ways {
                    // A band's stretch holds no ruling end's foot but its own two: past one,
                    // it would leave the band (the walls part there by more than the zone).
                    let leaves = ruled.iter().any(|&t| {
                        let x = curve.point(t);
                        pieces.iter().any(|w| w.contains_value(t, 0.0))
                            && x.distance(end_p) > reach
                            && x.distance(end_q) > reach
                    });
                    if leaves {
                        continue;
                    }
                    // A band's stretch runs inside the band, where the walls part by less
                    // than the zone: its middle is within the reach itself, with no slack for
                    // `n`'s gap (a stretch to the band's other ruling end, across the walls'
                    // parting, would tie with that slack at a parting of one and a half
                    // zones).
                    let mid = curve.point(m);
                    let mid_within = if band.is_some() { reach } else { within };
                    if face_foot(other.face, other.side, mid, budget, stop)?.distance > mid_within {
                        continue;
                    }
                    let proved = band.is_some()
                        || match pieces.first().map(|over| {
                            curve_surface_gap(
                                curve,
                                over,
                                other.face.surface(),
                                Aim::Against(within),
                                budget,
                                stop,
                            )
                        }) {
                            Some(Ok(gap)) => gap.exceeds(within) == Some(false),
                            Some(Err(GapError::Undecided {
                                why: Short::Stopped,
                                ..
                            })) => return Err(BooleanError::Cancelled),
                            _ => false,
                        };
                    if proved {
                        chosen = Some(pieces);
                        break;
                    }
                }
                let Some(pieces) = chosen else {
                    continue;
                };
                let at = face_foot(other.face, other.side, p, budget, stop)?;
                let mut on: [Vec<On>; 2] = [Vec::new(), Vec::new()];
                let mut gap = foot.distance.max(at.distance);
                if let Some(slot) = on.get_mut(k) {
                    slot.push(On::Edge { edge: e, t: foot.t });
                }
                if let Some(slot) = on.get_mut(1 - k) {
                    // The other face's boundary edges may pass there too: a band's ruling
                    // end (a screw's shank meeting its head flush on the plate, beside the
                    // plate's rim), or an end on a rim the two faces share (PF1685: a rod's
                    // end circle on a round thread's start rim, where the rod's wall touches
                    // the screw wall). The point is on each within its coincidence, a
                    // certified foot, as stage 3 merges an edge-edge contact; one on a curved
                    // NURBS edge owes `NurbsEdgeFoot`, as `E`'s does.
                    let (rim, by, owed) = rim_edges(ops, ix, other, p, acc, budget, stop)?;
                    let mut feet = ix.feet.lock().unwrap_or_else(PoisonError::into_inner);
                    feet.extend(owed.into_iter().map(|oe| (other.side, oe)));
                    drop(feet);
                    gap = gap.max(by);
                    slot.extend(rim);
                    slot.push(On::Face {
                        face: other.face.id(),
                        uv: at.uv,
                    });
                }
                let faces = if side == Side::A {
                    [mine.face.id(), other.face.id()]
                } else {
                    [other.face.id(), mine.face.id()]
                };
                if foot.owed.is_some() {
                    ix.feet
                        .lock()
                        .unwrap_or_else(PoisonError::into_inner)
                        .insert((side, e));
                }
                return Ok(Some(EdgeEnd {
                    faces,
                    point: Point {
                        at: p,
                        anchor: None,
                        gap,
                        on,
                        tangent: false,
                    },
                    spans: pieces
                        .into_iter()
                        .map(|t| Span {
                            side,
                            edge: e,
                            face: other.face.id(),
                            t,
                            ranged: false,
                            read: reach,
                            bridged: None,
                        })
                        .collect(),
                }));
            }
        }
    }
    Ok(None)
}

/// Whether a kept piece of a section ends open on a seam edge of one face that runs within
/// the coincidence of the other face's surface all the way from a tangent merged point to
/// the end (PF1115, #25023 at 1e-6 and 5e-6: a notch's wall crossing a torus's seam
/// meridian at 1.3e-3 rad, the meridian 8.93e-6 off the wall between its two crossings).
///
/// Stage 2 reads such a run as one touch at the point, so the section's crossing of the seam
/// has no point of its own. The section then crosses the seam and comes back beside it: the
/// face between the seam and the other surface is a sliver no wider than the coincidence,
/// which no body of the resolution represents (docs/12 `thin-lens-intersection-empty`, the
/// class WR-537 is refused in). The run is proved, never sampled: the seam's stretch from
/// the point (where the point is on the seam or on its vertex) to the foot of the open end
/// is within `reach` plus the point's gap of the other surface ([`curve_surface_gap`]).
/// Read only on the way to a refusal.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn seam_sliver(
    ops: Operands<'_>,
    points: [&[Point]; 2],
    near: &[usize],
    of: &[Of<'_>; 2],
    curve: &Curve,
    t: Extent1d,
    ends: [Option<usize>; 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let at = match ends {
        [Some(_), None] => t.max(),
        [None, Some(_)] => t.min(),
        _ => return Ok(false),
    };
    let p = curve.point(at);
    let [oa, ob] = *of;
    for (k, (mine, other)) in [(oa, ob), (ob, oa)].into_iter().enumerate() {
        // The face's seam edges: those its loops use twice.
        let mut used: Vec<EdgeId> = mine
            .face
            .loops()
            .flat_map(|l| l.uses().map(|u| u.record().edge))
            .collect();
        used.sort_unstable();
        let seams: Vec<EdgeId> = used
            .array_windows::<2>()
            .filter(|[x, y]| x == y)
            .map(|[x, _]| *x)
            .collect();
        for &edge in &seams {
            let Some(ed) = ops.of(mine.side).edge(edge) else {
                continue;
            };
            let EdgeShape::Curve { curve: e, interval } = ed.shape() else {
                continue;
            };
            let Some(EdgeFoot {
                t: tp, distance, ..
            }) = edge_foot(ed, mine.side, p, reach, budget, stop)?
                .map(|f| f.certified(edge, mine.side))
                .transpose()?
            else {
                continue;
            };
            if distance > reach {
                continue;
            }
            for &i in near {
                let Some(q) = merged(points, i).filter(|q| q.tangent) else {
                    continue;
                };
                let Some(members) = q.on.get(k) else {
                    continue;
                };
                // The point's place on the seam: on it, or at the end of it nearer the foot.
                let tq = members.iter().find_map(|on| match *on {
                    On::Edge { edge: x, t } if x == edge => Some(t),
                    On::Vertex(v) => ed
                        .ends()
                        .into_iter()
                        .zip([interval.min(), interval.max()])
                        .filter(|&(w, _)| w == v)
                        .map(|(_, tv)| tv)
                        .min_by(|x, y| (x - tp).abs().total_cmp(&(y - tp).abs())),
                    _ => None,
                });
                let Some(over) = tq.and_then(|tq| Extent1d::new(tq.min(tp), tq.max(tp))) else {
                    continue;
                };
                let within = reach + q.gap;
                match curve_surface_gap(
                    e,
                    &over,
                    other.face.surface(),
                    Aim::Against(within),
                    budget,
                    stop,
                ) {
                    Ok(gap) if gap.exceeds(within) == Some(false) => return Ok(true),
                    Err(GapError::Undecided {
                        why: Short::Stopped,
                        ..
                    }) => return Err(BooleanError::Cancelled),
                    _ => {}
                }
            }
        }
    }
    Ok(false)
}

/// Whether one end of a piece is open and the other is a merged point where an edge touches
/// a surface without crossing it (stage 3's tangent point).
///
/// A piece of an edge along a boundary edge of the other side's face (every sample within
/// coincidence of that edge) that ends open on one side and at such a point on the other is
/// the lens of a crossing no deeper than the coincidence: the span's end is where the edge
/// dips, by less than the coincidence, across the face's boundary. By the depth rule (04
/// 11-30, SS4 thin lens) that lens is a touch, and the tangent point stands for it, so the
/// piece adds nothing. Its length is `sqrt(2 r depth)`, which grows with the size, so judging
/// it by its length (the stub rule of [`pieces`]) made the answer change with the scale.
fn touch_end(points: [&[Point]; 2], ends: [Option<usize>; 2]) -> bool {
    match ends {
        [Some(i), None] | [None, Some(i)] => merged(points, i).is_some_and(|p| p.tangent),
        _ => false,
    }
}

/// Whether both ends of the piece of `curve` over `t`, judged along the boundary edge `e` of
/// `of`, are on the boundary, as the pin's `ends_on_edge` reads an interval's ends against the
/// edge it is judged along: an end at a point the merge holds on `e` (on it, or at one of its
/// end vertices: the pin's end classified to the edge's vertex) is on it with no foot to take;
/// another end is on the boundary where it is within coincidence of an edge of `of` (a
/// [`Place::Boundary`]); and an open end, where stage 2's window closed beside `e` at the
/// distance `read` the span was read at, is on it as [`left_at_rim`] reads it (the pin's
/// unclassified end within the band of the edge, `xsect_tol_3d`). `PF1281`: a block's top
/// edge tangent to a law round's end arc at the arc's corner vertex, within coincidence of the
/// arc for 0.012 mm by the quadratic departure, from the vertex to an open end 1.03e-5 off the
/// arc: the edge the pin marks the interval on.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn along_ends(
    ops: Operands<'_>,
    ix: &Index,
    of: Of<'_>,
    curve: &Curve,
    t: Extent1d,
    e: EdgeId,
    ends: [Option<&Point>; 2],
    read: f64,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for (at, held) in [t.min(), t.max()].into_iter().zip(ends) {
        if held.is_some_and(|q| held_on(ops, q, of.side, e)) {
            continue;
        }
        if matches!(
            place(ops, ix, of, curve.point(at), acc, Want::First, budget, stop)?,
            Place::Boundary(_)
        ) {
            continue;
        }
        if held.is_none() && left_at_rim(ops, ix, of, e, curve, t, at, read, acc, budget, stop)? {
            continue;
        }
        return Ok(false);
    }
    Ok(true)
}

/// Whether the piece of `curve` over `t`, judged along the boundary edge `e` of `of`, lies
/// within `reach` of that edge over its whole length (a touch the edge stands for). A circle
/// along a circular edge is decided by a certificate (`MR1e`: the coaxial sweeps' rims lying on
/// a prism's coplanar cap): [`circle_on_arc`], a bound over the whole piece. Any other pair by
/// its two ends ([`along_ends`]).
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn on_edge(
    ops: Operands<'_>,
    ix: &Index,
    of: Of<'_>,
    curve: &Curve,
    t: Extent1d,
    e: EdgeId,
    ends: [Option<&Point>; 2],
    (reach, read): (f64, f64),
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    if let Curve::Circle(a) = curve
        && let Some(ed) = ops.of(of.side).edge(e)
        && let EdgeShape::Curve {
            curve: Curve::Circle(b),
            interval,
        } = ed.shape()
    {
        return Ok(circle_on_arc(a, t, b, *interval, reach));
    }
    along_ends(ops, ix, of, curve, t, e, ends, read, acc, budget, stop)
}

/// The piece of `curve` over `t` with its one open end carried to the nearest
/// point on the edge beyond it (in `cuts`), when the gap between them lies on one straight
/// boundary edge of `of`: both gap ends within coincidence of that edge, inside it. A segment's
/// distance to a line is convex along it and its foot runs between the ends' feet, so the whole
/// gap is within coincidence of the edge and on the face's closure (`MR1o`: a far
/// `cube-turned-a-hair`, where the window and the crossing differ by the input's rounding over
/// the angle). A circle or ellipse holds when its ends' farthest distance from the
/// edge's segment plus the gap arc's sagitta (radius, or the larger semi-axis, times
/// `1 - cos(sweep / 2)`, a sweep of at most a half turn) is within that edge's coincidence:
/// the arc is within its sagitta of its chord (`PT18b`: a cap circle grazing a box side a
/// hair inside its tangent, where the window opens past the corner the merge holds). A circle
/// also holds on a circular boundary edge whose arc it stays within coincidence of over the
/// whole gap ([`circle_on_arc`], `PF2233`). On a closed curve the point beyond may be a period
/// on or back. `None` for any other edge, or no such point.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn bridged(
    ops: Operands<'_>,
    ix: &Index,
    of: Of<'_>,
    curve: &Curve,
    t: Extent1d,
    ends: [Option<usize>; 2],
    cuts: &[(f64, usize)],
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Extent1d, [usize; 2])>, BooleanError> {
    // The open end, and the nearest point beyond it: on a closed curve, also a period on or
    // back (the piece may be read a period past the edge's interval).
    let period = curve.domain().period();
    let cuts: Vec<(f64, usize)> = cuts
        .iter()
        .flat_map(|&(c, i)| {
            let turns = period.map_or(&[0.0][..], |_| &[-1.0, 0.0, 1.0][..]);
            turns
                .iter()
                .map(move |k| (c + k * period.unwrap_or(0.0), i))
        })
        .collect();
    let (open, beyond) = match ends {
        [Some(_), None] => (
            t.max(),
            cuts.iter()
                .filter(|c| c.0 > t.max())
                .min_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1))),
        ),
        [None, Some(_)] => (
            t.min(),
            cuts.iter()
                .filter(|c| c.0 < t.min())
                .max_by(|p, q| p.0.total_cmp(&q.0).then(q.1.cmp(&p.1))),
        ),
        _ => return Ok(None),
    };
    let Some(&(at, i)) = beyond else {
        return Ok(None);
    };
    let on = |p: Point3, budget: &mut Budget| -> Result<Vec<EdgeId>, BooleanError> {
        Ok(match place(ops, ix, of, p, acc, Want::All, budget, stop)? {
            Place::Boundary(edges) => edges.into_iter().map(|(e, _)| e).collect(),
            _ => Vec::new(),
        })
    };
    let first = on(curve.point(open), budget)?;
    if first.is_empty() {
        return Ok(None);
    }
    let second = on(curve.point(at), budget)?;
    let body = ops.of(of.side);
    // The merge holds the point on the edge, inside it or at an end: its own place, where
    // the curve's point at the cut may stand a hair off the edge's ends.
    let k = usize::from(of.side == Side::B);
    let holds = |e: EdgeId| {
        ix.edges
            .get(k)
            .and_then(|m| m.get(&e))
            .is_some_and(|on| on.iter().any(|&(_, j)| j == i))
            || body.edge(e).is_some_and(|ed| {
                ed.ends()
                    .into_iter()
                    .any(|v| ix.vertices.get(k).and_then(|m| m.get(&v)) == Some(&i))
            })
    };
    let gap = Extent1d::new(open.min(at), open.max(at));
    // A circle whose gap lies on a circular boundary edge (a boss's top circle overhanging a
    // flat face's rim by up to the coincidence, the two touching at the point the merge
    // holds, `PF2233`): [`circle_on_arc`], a certified bound over the gap's whole arc, at
    // the edge's coincidence as below.
    if let (Curve::Circle(c), Some(gap)) = (curve, gap) {
        let size = |x: Point3| x.x.abs().max(x.y.abs()).max(x.z.abs());
        let arc = first.iter().any(|&e| {
            (second.contains(&e) || holds(e))
                && body.edge(e).is_some_and(|ed| {
                    let EdgeShape::Curve {
                        curve: Curve::Circle(rim),
                        interval,
                    } = ed.shape()
                    else {
                        return false;
                    };
                    let far = size(curve.point(open))
                        .max(size(curve.point(at)))
                        .max(size(rim.frame().origin()) + rim.radius().mm());
                    let reach = coincidence_reach_3d(
                        ops.a.resolution(),
                        recorded(ed.accuracy()).unwrap_or(Accuracy::ZERO),
                        acc.unwrap_or(Accuracy::ZERO),
                        far,
                    )
                    .mm();
                    circle_on_arc(c, gap, rim, *interval, reach)
                })
        });
        if arc {
            return Ok(match ends {
                [Some(j), None] => Extent1d::new(t.min(), at).map(|t| (t, [j, i])),
                [None, Some(j)] => Extent1d::new(at, t.max()).map(|t| (t, [i, j])),
                _ => None,
            });
        }
    }
    let straight: Vec<EdgeId> = first
        .iter()
        .copied()
        .filter(|e| {
            (second.contains(e) || holds(*e))
                && body.edge(*e).is_some_and(|ed| {
                    matches!(
                        ed.shape(),
                        EdgeShape::Curve {
                            curve: Curve::Line(_),
                            ..
                        }
                    )
                })
        })
        .collect();
    if straight.is_empty() {
        return Ok(None);
    }
    // A circle or ellipse: where the edge's line lies in the conic's plane, the gap's
    // distance from that line is a sinusoid of the angle, so its farthest is at an end or at
    // a turn inside the gap, read exactly ([`conic_off_line`], with its feet's overshoot past
    // the segment); also the gap's arc stays within its sagitta of its chord, and the chord
    // within its ends' farthest distance of the edge's segment (convex along it). Both are
    // bounds on the gap's distance from the segment, so the smaller holds. Within the edge's
    // coincidence, read as every contact is (the rounding of the copies past it, the one
    // contact rule), holds the whole gap on that edge. Any other curve is not bridged.
    if !matches!(curve, Curve::Line(_)) {
        let sweep = (at - open).abs();
        let (frame, sx, sy) = match curve {
            Curve::Circle(c) => (c.frame(), c.radius().mm(), c.radius().mm()),
            Curve::Ellipse(e) => (e.frame(), e.semi_x().mm(), e.semi_y().mm()),
            _ => return Ok(None),
        };
        if sweep > PI {
            return Ok(None);
        }
        let sagitta = sx.max(sy) * (1.0 - fmath::cos(sweep / 2.0));
        let (p, q) = (curve.point(open), curve.point(at));
        let big = |x: Point3| x.x.abs().max(x.y.abs()).max(x.z.abs());
        let held = straight.iter().any(|&e| {
            body.edge(e).is_some_and(|ed| {
                let EdgeShape::Curve {
                    curve: line,
                    interval,
                } = ed.shape()
                else {
                    return false;
                };
                let (a, b) = (line.point(interval.min()), line.point(interval.max()));
                let ends = segment_point_distance(a, b, p)
                    .0
                    .max(segment_point_distance(a, b, q).0);
                let far = gap
                    .and_then(|g| conic_off_line(frame, sx, sy, g, a, b))
                    .map_or(ends + sagitta, |arc| arc.max(ends).min(ends + sagitta));
                let size = big(a).max(big(b)).max(big(p)).max(big(q));
                far <= coincidence_reach_3d(
                    ops.a.resolution(),
                    recorded(ed.accuracy()).unwrap_or(Accuracy::ZERO),
                    acc.unwrap_or(Accuracy::ZERO),
                    size,
                )
                .mm()
            })
        });
        if !held {
            return Ok(None);
        }
    }
    Ok(match ends {
        [Some(j), None] => Extent1d::new(t.min(), at).map(|t| (t, [j, i])),
        [None, Some(j)] => Extent1d::new(at, t.max()).map(|t| (t, [i, j])),
        _ => None,
    })
}

/// A bound on how far the conic `o + sx cos t x + sy sin t y` (`frame`'s axes) strays over
/// `gap` from the segment from `a` to `b`, where its line lies in the conic's plane (its
/// direction square to the plane's normal to the rounding of a unit vector); `None`
/// otherwise. In the plane the distance from the line is `|n . (p - a)|` with `n` the
/// in-plane normal, a sinusoid of `t`, so its farthest over `gap` is at an end or at a turn
/// inside it; across the plane it is the constant height `z . (o - a)`. The foot along the
/// line, `d . (p - a)`, is a sinusoid too, its extremes read the same way: a point whose foot
/// falls past an end of the segment by `e` is `sqrt(r^2 + e^2)` from it, `r` its distance
/// from the line, so the farthest overshoot of the feet adds in quadrature (`PF1654`: a
/// cylinder's rim grazing a block's side a hair inside its tangent, the gap running to the
/// block's corner, where `cos(3 pi / 2)` puts the foot a rounding before the segment's start
/// and the sagitta bound read the gap 1.1e-5 off an edge it never leaves by more than 9e-6).
/// Closed forms: nothing is sampled.
fn conic_off_line(
    frame: &Frame,
    sx: f64,
    sy: f64,
    gap: Extent1d,
    a: Point3,
    b: Point3,
) -> Option<f64> {
    let ab = b - a;
    let len = ab.length();
    if len.is_nan() || len <= 0.0 {
        return None;
    }
    let d = ab * (1.0 / len);
    let (x, y, z) = (frame.x().as_vec(), frame.y().as_vec(), frame.z().as_vec());
    if z.dot(d).abs() > 64.0 * f64::EPSILON {
        return None;
    }
    let n = z.cross(d);
    let w = frame.origin() - a;
    // `k . (p(t) - a) = k . w + (k . x) sx cos t + (k . y) sy sin t`, its extremes over `gap`.
    let extremes = |k: Vec3| -> (f64, f64) {
        let (c0, cc, cs) = (k.dot(w), k.dot(x) * sx, k.dot(y) * sy);
        let at = |t: f64| c0 + cc * fmath::cos(t) + cs * fmath::sin(t);
        let mut lo = at(gap.min()).min(at(gap.max()));
        let mut hi = at(gap.min()).max(at(gap.max()));
        let turn = fmath::atan2(cs, cc);
        for j in -4..=4 {
            let t = turn + f64::from(j) * PI;
            if t > gap.min() && t < gap.max() {
                lo = lo.min(at(t));
                hi = hi.max(at(t));
            }
        }
        (lo, hi)
    };
    let (f_lo, f_hi) = extremes(d);
    let over = (-f_lo).max(f_hi - len).max(0.0);
    let (n_lo, n_hi) = extremes(n);
    let h = z.dot(w);
    let inplane = n_lo.abs().max(n_hi.abs());
    Some((inplane * inplane + h * h + over * over).sqrt())
}

/// The kept pieces of one stage-2 span, into `out`.
fn lying(
    ops: Operands<'_>,
    touched: &Touched,
    ix: &Index,
    points: [&[Point]; 2],
    span: &Span,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Vec<Lying>,
) -> Result<(), BooleanError> {
    let side = span.side;
    let fside = side.other();
    let (Some(ed), Some(face), Some(parts)) = (
        ops.of(side).edge(span.edge),
        ops.of(fside).face(span.face),
        touched.parts(fside, span.face),
    ) else {
        return Ok(());
    };
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return Ok(());
    };
    let acc = recorded(ed.accuracy());
    // The face's accuracy for this edge, as stage 2 read it (PF1745).
    let face_acc =
        crate::contact::face_accuracy_for_edge(ops, parts, fside, span.edge, budget, stop)?;
    let reach = ops.coincidence(acc, face_acc);
    let lo = span.t.min();
    let hi = span.t.max();
    // The points on the edge: inside it by parameter, and at its ends.
    let edge_points = || ix.along(side, ed, interval);
    let mut cuts = edge_points();
    // A closed curve's span may be read a period away from the edge's interval (stage 2
    // takes it in the face's surface box): each point is also a cut a whole number of
    // periods away, where that falls in the span or at one of its ends (`at_end` below
    // decides): a point an ulp past `pi` copied to `3 pi`, the end of a span read from
    // `2 pi`, falls a rounding past it (PF2677: a stake's dome rim on its torus's base).
    if let Some(period) = curve.domain().period() {
        let shifted: Vec<(f64, usize)> = cuts
            .iter()
            .flat_map(|&(t, i)| {
                let first = ((lo - t) / period).ceil() - 1.0;
                let last = ((hi - t) / period).floor() + 1.0;
                (-PERIODS..=PERIODS)
                    .map(f64::from)
                    .filter(move |&n| n != 0.0 && n >= first && n <= last)
                    .map(move |n| (t + n * period, i))
            })
            .collect();
        cuts.extend(shifted);
    }
    let slack = |t: f64| curve.point(t);
    // A cut past an end of the span is that end only if the curve stays within reach of it
    // between them, proved on its hull: a closed curve's point a period away is at the same
    // place but not the same end, and its copy inside the span stands for it.
    let tips = [lo, hi].map(|t| (t, slack(t)));
    let at_end = |t: f64| {
        let p = slack(t);
        tips.iter()
            .any(|&(end, q)| p.distance(q) <= reach && curve.stays_within(t, end, q, reach))
    };
    cuts.retain(|&(t, _)| (lo..=hi).contains(&t) || at_end(t));
    cuts.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
    // One point named twice (inside the edge and at its end) is one cut; the two ends of a
    // closed edge at one vertex are two, a curve's length apart. Same point only if the
    // curve is proved within reach of it from one cut to the other (`PF854`, the pin's
    // `speck_on_vertex`): eight samples would lose a small loop of the edge between them.
    cuts.dedup_by(|q, p| q.1 == p.1 && curve.stays_within(p.0, q.0, slack(p.0), reach));
    let of = [Of { side: fside, face }];
    let worst = if acc >= face_acc { acc } else { face_acc };
    // Each piece read back into the edge's interval, where its pieces in the draft are,
    // whole periods away when the span was read beyond it.
    let period = curve.domain().period();
    let home = |t: Extent1d| -> Extent1d {
        let Some(period) = period else { return t };
        let k = ((interval.min() - t.mid()) / period).ceil();
        if k == 0.0 || t.mid() + k * period > interval.max() {
            return t;
        }
        t.translated(k * period).unwrap_or(t)
    };
    for (t, ends) in pieces(curve, span.t, false, TAU, &cuts, span.read) {
        let t = home(t);
        let at = ends.map(|i| i.and_then(|i| merged(points, i)));
        let verdict = judge(
            ops,
            ix,
            &of,
            curve,
            t,
            at,
            Some(span.read),
            Some(Source::Edge(span.side, span.edge)),
            worst,
            budget,
            stop,
        )?;
        let along = match verdict {
            Verdict::Drop => continue,
            Verdict::Keep => None,
            Verdict::Along(_, e) => Some(e),
            // Not given for a span's one face; read along, owed, as `judge` reads it there.
            Verdict::Beside(side, e) => {
                ix.owe_run(side, e);
                Some(e)
            }
        };
        // A loop from one point back to it along a boundary edge of the face that the merge
        // does not hold the point on: a touch on that boundary, which stands for it, as for an
        // open end below (04 SS4's depth rule). It shares no piece of the edge (the edge is not
        // cut there), so it imprints nothing (PF2239: a bore's bottom rim along a clipped
        // sphere's rim, read on the sphere ([`on_face`]), closed at the bore's seam vertex,
        // which the merge keeps 1.01e-5 from the sphere's rim vertex).
        if let (Some(e), [Some(i), Some(j)], [Some(p), _]) = (along, ends, at)
            && i == j
            && !held_on(ops, p, fside, e)
        {
            continue;
        }
        let [Some(i), Some(j)] = ends else {
            if touch_end(points, ends) {
                continue;
            }
            // An open end is where the uv-box window cut the curve, not a point of the
            // boundary. A piece within coincidence of a boundary edge over its whole length,
            // its ends included, is a touch on that boundary (the pin's rule for a curve on a
            // coplanar face; 04 SS4's depth rule): the boundary edge stands for it.
            if let Some(e) = along
                && on_edge(
                    ops,
                    ix,
                    of[0],
                    curve,
                    t,
                    e,
                    at,
                    (reach, span.read),
                    worst,
                    budget,
                    stop,
                )?
            {
                continue;
            }
            // An open end where the window cut a curve crossing or grazing a straight
            // boundary edge at a small angle: the crossing the merge holds may lie beyond it
            // by rounding over the angle. The gap to it on that edge bridges the piece to it.
            if let Some((t, ends)) = bridged(
                ops,
                ix,
                of[0],
                curve,
                t,
                ends,
                &edge_points(),
                worst,
                budget,
                stop,
            )? {
                out.push(Lying {
                    side,
                    edge: span.edge,
                    face: span.face,
                    t,
                    along,
                    ends,
                });
                continue;
            }
            return Err(BooleanError::Defect(BooleanDefect::LooseSpan {
                operand: side.operand(),
                edge: span.edge,
            }));
        };
        out.push(Lying {
            side,
            edge: span.edge,
            face: span.face,
            t,
            along,
            ends: [i, j],
        });
    }
    Ok(())
}

#[cfg(test)]
mod past_end_tests {
    #![allow(clippy::unwrap_used)]

    use scx_curve::{Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::vector3d::{Point3, Vec3};

    use super::Cuts;

    /// A point past a span's end along the curve's way on stands that far past it; one
    /// beside the end, or beside the span inside it, stands nowhere past (PF943).
    #[test]
    fn a_point_past_a_span_end_is_measured_along_the_curve() {
        let curve = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let span = Extent1d::new(0.0, 1.0).unwrap();
        let cuts = Cuts::new(&curve, &span);
        let past = cuts.past_end(1.0, Point3::new(1.0 + 1.2e-5, 1e-6, 0.0));
        assert!((past - 1.2e-5).abs() < 1e-15, "{past}");
        let before = cuts.past_end(0.0, Point3::new(-3e-5, 0.0, 0.0));
        assert!((before - 3e-5).abs() < 1e-15, "{before}");
        assert_eq!(cuts.past_end(1.0, Point3::new(1.0, 2e-5, 0.0)), 0.0);
        assert_eq!(cuts.past_end(1.0, Point3::new(1.0 - 1e-3, 2e-5, 0.0)), 0.0);
        assert_eq!(cuts.past_end(0.5, Point3::new(5.0, 0.0, 0.0)), 0.0);
    }
}

#[cfg(test)]
mod mixed_tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use std::sync::Arc;

    use scx_num::extent2d::Extent2d;
    use scx_num::frame::Frame;
    use scx_num::units::{Accuracy, Length, Resolution};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_ssi::analytic::{Intersection, intersect};
    use scx_ssi::general::SharedRegion;
    use scx_surface::{Closed, Plane, Surface};

    use super::Found;

    /// The surface ports' partly coincident net (PF1071): the polyline (0, 0), (1, 0),
    /// (1, 1), (2, -1) in `x, z` swept 10 along `y`, against the plane `z = 0`. Its first
    /// stretch lies in the plane and its last crosses it at `x = 1.5`: stage 4 reads the
    /// strip as one coincident region and the two directrices, the crossing and the strip's
    /// end at the crease `x = 1` (PF1075), as open sections.
    #[test]
    fn a_partly_coincident_answer_is_a_region_and_a_section() {
        let pts = [
            [0.0, -5.0, 0.0],
            [1.0, -5.0, 0.0],
            [1.0, -5.0, 1.0],
            [2.0, -5.0, -1.0],
        ];
        let net: Vec<[f64; 3]> = pts
            .iter()
            .flat_map(|p| [*p, [p[0], p[1] + 10.0, p[2]]])
            .collect();
        let s = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap(),
            KnotVector::new(1, vec![2.0, 2.0, 3.0, 3.0]).unwrap(),
            Net::new(4, 2, net).unwrap(),
            None,
        )
        .unwrap();
        let s = Surface::Nurbs(Arc::new(s));
        let ground = Surface::Plane(Plane::new(
            Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        ));
        let tol = Accuracy::new(Length::from_mm(1e-9)).unwrap();
        let got = intersect(
            &s,
            &Extent2d::from_bounds(0.0, 2.0, 3.0, 3.0).unwrap(),
            &ground,
            &Extent2d::from_bounds(-5.0, -5.0, 5.0, 5.0).unwrap(),
            [tol, tol],
            Resolution::new(Length::from_mm(1e-9)).unwrap(),
        );
        let Closed::Solved(answer @ Intersection::Mixed { .. }) = got else {
            panic!("{got:?}");
        };
        let found = Found::closed(answer).unwrap();
        assert_eq!(found.curves.len(), 2);
        assert!(
            found.curves.iter().all(|c| !c.1),
            "the directrices are open"
        );
        assert!(found.branches.is_empty());
        assert!(!found.coincident.is_empty());
        assert!(
            found
                .coincident
                .iter()
                .all(|c| matches!(c, SharedRegion::Polygon(_)))
        );
    }
}

#[cfg(test)]
mod run_along_tests {
    use scx_curve::Line;
    use scx_num::vector3d::{Point3, Vec3};

    use super::straight_run_on_line;

    fn edge() -> Line {
        Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(10.0, 0.0, 0.0)).unwrap()
    }

    fn piece(p: Point3, q: Point3) -> Line {
        Line::new(p, q - p).unwrap()
    }

    #[test]
    fn a_segment_with_both_ends_within_the_tolerance_of_the_line_runs_along_it() {
        // the far end past the edge's end: the line, not the segment, bounds it
        let l = piece(Point3::new(1.0, 9e-6, 0.0), Point3::new(12.0, 0.0, -9e-6));
        assert!(straight_run_on_line(&l, [0.0, 1.0], &edge(), 1e-5));
    }

    #[test]
    fn a_segment_with_an_end_past_the_tolerance_does_not_run_along_it() {
        let l = piece(Point3::new(1.0, 0.0, 0.0), Point3::new(9.0, 1.01e-5, 0.0));
        assert!(!straight_run_on_line(&l, [0.0, 1.0], &edge(), 1e-5));
    }

    #[test]
    fn a_segment_at_the_tolerance_itself_runs_along_it() {
        // a rail laid 1e-5 off a 31 mm edge: no rounding allowance is taken
        let e = Line::new(Point3::new(0.69, 1.38, 11.37), Vec3::new(31.0, 0.0, 0.0)).unwrap();
        let l = piece(
            Point3::new(6.89, 1.37999, 11.37),
            Point3::new(25.49, 1.37999, 11.37),
        );
        let gap = 1.38 - 1.37999;
        assert!(straight_run_on_line(&l, [0.0, 1.0], &e, gap));
        assert!(!straight_run_on_line(
            &l,
            [0.0, 1.0],
            &e,
            gap * (1.0 - 1e-12)
        ));
    }
}

#[cfg(test)]
mod unbounded_tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::cert::Owed;
    use scx_num::units::{Accuracy, Length};
    use scx_ssi::general::Taken;

    use super::{Measured, sampled_record, widened, worse};
    use crate::error::{BooleanError, BooleanUnsupported};

    fn acc(mm: f64) -> Accuracy {
        Accuracy::new(Length::from_mm(mm)).unwrap()
    }

    /// PF1570: a sampled branch whose deviation is no accuracy has no record, never an
    /// exact one; a finite one records exactly its deviation.
    #[test]
    fn a_non_finite_sampled_deviation_records_nothing_rather_than_exact() {
        for dev in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1.0] {
            let t = Taken {
                dev,
                owed: Owed::TracedSpan,
            };
            assert!(Measured::of(t).is_none(), "{dev}");
        }
        let m = Measured::of(Taken {
            dev: 0.25,
            owed: Owed::TracedSpan,
        })
        .unwrap();
        let r = sampled_record(m);
        assert_eq!(r.acc, acc(0.25));
        assert!(matches!(
            r.basis,
            scx_num::cert::Basis::Sampled {
                owed: Owed::TracedSpan
            }
        ));
    }

    /// Two joined arcs keep the larger deviation and the lesser owed kind.
    #[test]
    fn a_join_keeps_the_larger_deviation() {
        let [a, b] = [(0.5, Owed::TracedSpan), (0.75, Owed::TangentContact)]
            .map(|(d, owed)| Some(Measured { acc: acc(d), owed }));
        let w = worse(a, b).unwrap();
        assert_eq!(w.acc, acc(0.75));
        assert_eq!(w.owed, Owed::TracedSpan.min(Owed::TangentContact));
        assert_eq!(worse(a, None), a);
        assert_eq!(worse(None, None), None);
    }

    /// PF1570: widening by a bound that is no accuracy refuses typed; it never leaves the
    /// side's accuracy as it was or exact.
    #[test]
    fn widening_by_a_non_finite_bound_is_refused_typed() {
        for bound in [f64::NAN, f64::INFINITY] {
            for side in [None, Some(acc(1e-6))] {
                assert_eq!(
                    widened(side, bound),
                    Err(BooleanError::Unsupported(BooleanUnsupported::Unbounded)),
                    "{bound} {side:?}"
                );
            }
        }
        assert_eq!(
            widened(Some(acc(f64::MAX)), f64::MAX),
            Err(BooleanError::Unsupported(BooleanUnsupported::Unbounded))
        );
        assert_eq!(widened(Some(acc(0.5)), 0.0), Ok(Some(acc(0.5))));
        assert_eq!(widened(None, 0.0), Ok(None));
        assert_eq!(widened(None, 0.25), Ok(Some(acc(0.25))));
        assert_eq!(widened(Some(acc(0.5)), 0.25), Ok(Some(acc(0.75))));
    }
}

#[cfg(test)]
mod loop_tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use core::f64::consts::{FRAC_1_SQRT_2, TAU};
    use std::sync::Arc;

    use scx_curve::{Circle, Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_ssi::analytic::{Contact, IntersectionCurve};

    use super::{Loop, joined, loop_of, pieces, turned};

    const REACH: f64 = 1e-5;

    /// The unit circle as the nine-point rational quadratic, its last control point moved by
    /// `gap` along `y`: open by `gap` at `(1, 0, 0)`.
    fn circle(gap: f64) -> NurbsCurve<3> {
        let w = FRAC_1_SQRT_2;
        let pts = [
            [1.0, 0.0],
            [1.0, 1.0],
            [0.0, 1.0],
            [-1.0, 1.0],
            [-1.0, 0.0],
            [-1.0, -1.0],
            [0.0, -1.0],
            [1.0, -1.0],
            [1.0, gap],
        ]
        .map(|[x, y]| [x, y, 0.0]);
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        NurbsCurve::new(
            KnotVector::new(2, knots).unwrap(),
            pts.to_vec(),
            Some(vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0]),
        )
        .unwrap()
    }

    fn section(curve: Curve, span: [f64; 2]) -> IntersectionCurve {
        IntersectionCurve::new(
            curve,
            Extent1d::new(span[0], span[1]).unwrap(),
            Contact::Transversal,
        )
    }

    /// PF1741: a NURBS section open by less than the reach, cut once at its joint, is read
    /// open as two stubs and nothing kept; read as the loop it is, it closes to the bit, owes
    /// the move as its `near`, and is one piece from the cut round to the cut.
    #[test]
    fn an_open_section_whose_ends_meet_is_a_loop() {
        let gap = 1e-9;
        let n = circle(gap);
        let c = section(Curve::Nurbs(Arc::new(n.clone())), [0.0, 4.0]);
        let cuts = [(0.0, 7)];
        // The drop the guard stands before: both stubs, no piece.
        assert!(pieces(&c.curve, c.span, false, TAU, &cuts, REACH).is_empty());
        let Loop::Closed(l) = loop_of(&c, REACH) else {
            panic!("a loop");
        };
        let Curve::Nurbs(m) = &l.curve else {
            panic!("a NURBS loop");
        };
        assert_eq!(m.points().first(), m.points().last());
        assert_eq!(m.weights(), n.weights());
        assert!((l.near.mm() - gap).abs() <= 1e-24, "{:?}", l.near);
        assert_eq!(l.pcurves, [None, None]);
        let round = Curve::Nurbs(Arc::new(turned(m, 0.0).unwrap()));
        let got = pieces(&round, l.span, true, l.span.length(), &cuts, REACH);
        assert_eq!(got.len(), 1);
        assert_eq!(got[0].1, [Some(7), Some(7)]);
        assert_eq!(got[0].0.length(), 4.0);
        // Cut away from the joint, it turns to start at the cut and is still one loop.
        let round = Curve::Nurbs(Arc::new(turned(m, 1.5).unwrap()));
        let got = pieces(
            &round,
            Extent1d::new(1.5, 5.5).unwrap(),
            true,
            4.0,
            &[(1.5, 3)],
            REACH,
        );
        assert_eq!(got.len(), 1);
        assert_eq!(got[0].1, [Some(3), Some(3)]);
    }

    /// PF1769: a closed B-spline's last piece, `[t_n, t_0 + length]`, ends within its turned
    /// curve's knot range wherever the cut falls: the sum is a few ulps off the range's end
    /// (the turned curve's knots are moved by differences), and an edge past the range is
    /// refused.
    #[test]
    fn the_piece_across_a_closed_curves_joint_stays_within_its_knot_range() {
        let n = circle(1e-9);
        let c = section(Curve::Nurbs(Arc::new(n)), [0.0, 4.0]);
        let Loop::Closed(l) = loop_of(&c, REACH) else {
            panic!("a loop");
        };
        let Curve::Nurbs(m) = &l.curve else {
            panic!("a NURBS loop");
        };
        for k in 1..40 {
            let t0 = 0.1 * f64::from(k) + 1e-3;
            let round = Curve::Nurbs(Arc::new(turned(m, t0).unwrap()));
            let scx_num::domain::ParamDomain::Bounded(d) = round.domain() else {
                panic!("bounded");
            };
            let span = Extent1d::new(d.min(), d.max()).unwrap();
            let got = pieces(&round, span, true, 4.0, &[(t0, 3)], REACH);
            assert!(
                got.iter().all(|(e, _)| e.max() <= d.max()),
                "{t0}: {got:?} {d:?}"
            );
        }
    }

    /// Ends farther apart than the reach are an open curve; so are a line's, and a speck's
    /// (a loop that never leaves its start's reach).
    #[test]
    fn ends_apart_a_line_or_a_speck_stay_open() {
        let tiny = circle(0.0);
        let pts: Vec<[f64; 3]> = tiny.points().iter().map(|p| p.map(|x| 1e-7 * x)).collect();
        let kv = KnotVector::new(2, tiny.knots().to_vec()).unwrap();
        let tiny = NurbsCurve::new(kv, pts, tiny.weights().map(<[f64]>::to_vec)).unwrap();
        let c = section(Curve::Nurbs(Arc::new(tiny)), [0.0, 4.0]);
        assert!(matches!(loop_of(&c, REACH), Loop::Open));
        let c = section(Curve::Nurbs(Arc::new(circle(2.0 * REACH))), [0.0, 4.0]);
        assert!(matches!(loop_of(&c, REACH), Loop::Open));
        let line = Line::new(Point3::ORIGIN, Vec3::X).unwrap();
        let c = section(Curve::Line(line), [0.0, 1.0]);
        assert!(matches!(loop_of(&c, REACH), Loop::Open));
    }

    /// A circle's arc short of its turn by less than the reach is the whole turn: the added
    /// arc is on the circle.
    #[test]
    fn a_circle_short_of_its_turn_by_a_hair_is_the_whole_turn() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let circle = Circle::new(frame, Length::from_mm(3.0), Sense::Forward).unwrap();
        let c = section(Curve::Circle(circle), [0.25, 0.25 + TAU - 1e-9]);
        let Loop::Closed(l) = loop_of(&c, REACH) else {
            panic!("a loop");
        };
        assert_eq!(l.span, Extent1d::new(0.25, 0.25 + TAU).unwrap());
        assert_eq!(l.near, Length::ZERO);
    }

    /// [`joined`] keeps a rational piece after the joint as it is when its first weight is
    /// not the joint's: its weights are scaled to it.
    #[test]
    fn a_join_scales_the_second_pieces_weights_to_the_joint() {
        let n = circle(0.0);
        let (head, tail) = n.split(2.5).unwrap();
        let w: Vec<f64> = tail.weights().unwrap().iter().map(|w| 3.0 * w).collect();
        let kv = KnotVector::new(2, tail.knots().to_vec()).unwrap();
        let tail3 = NurbsCurve::new(kv, tail.points().to_vec(), Some(w)).unwrap();
        let back = joined(&head, &tail3).unwrap();
        for i in 0..=40 {
            let t = 4.0 * f64::from(i) / 40.0;
            let [p, q] = [&back, &n].map(|c| c.point(t, scx_nurbs::Approach::Above).unwrap());
            let d = Point3::from(p).distance(Point3::from(q));
            assert!(d <= 1e-14, "{t}: {d}");
        }
    }
}

#[cfg(test)]
mod rim_join_tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::units::Length;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_ssi::analytic::Contact;
    use scx_ssi::general::CurveBound;

    use super::{Arc3, Stated, rim_join};

    /// The straight arc from `x0` to `x0 + 1` along `x`, of `contact`, across a rim at its
    /// end (`ends_on_rim`) or at its start.
    fn arc(x0: f64, contact: Contact, ends_on_rim: bool) -> Arc3 {
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let curve = NurbsCurve::new(kv, vec![[x0, 0.0, 0.0], [x0 + 1.0, 0.0, 0.0]], None).unwrap();
        Arc3 {
            curve,
            pcurves: [None, None],
            stated: Stated {
                curve: CurveBound::ToSurfaces(Length::from_mm(0.0)),
                on_surface: [0.0, 0.0],
                definitions: None,
            },
            defs: None,
            contact,
            ends: [None, None],
            rims: [!ends_on_rim, ends_on_rim],
            closed: false,
            sampled: None,
        }
    }

    /// Arcs of one contact meeting across a rim join; a crossing arc and a tangent one
    /// meeting there are never one curve (row PF2262, the pin's `join_arcs`, #27159).
    #[test]
    fn arcs_join_across_a_rim_only_of_one_contact() {
        let seams = [[None, None], [None, None]];
        let same = [
            arc(0.0, Contact::Transversal, true),
            arc(1.0, Contact::Transversal, false),
        ];
        assert_eq!(
            rim_join(&same, seams, 1e-9).map(|(i, j, _)| (i, j)),
            Some((0, 1))
        );
        let kinds = [
            arc(0.0, Contact::Transversal, true),
            arc(1.0, Contact::Tangent, false),
        ];
        assert!(rim_join(&kinds, seams, 1e-9).is_none());
    }
}

#[cfg(test)]
mod speck_tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::units::Length;
    use scx_nurbs::{Approach, KnotVector, NurbsCurve};
    use scx_ssi::analytic::Contact;
    use scx_ssi::general::CurveBound;

    use scx_num::vector3d::Point3;
    use scx_ssi::general::Definitions;

    use super::{Arc3, Stated, past_speck, shut, speck_of, with_end};

    const TOL: f64 = 1e-6;

    /// The degree-1 segment from `p` to `q`.
    fn segment(p: [f64; 3], q: [f64; 3]) -> NurbsCurve<3> {
        NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            vec![p, q],
            None,
        )
        .unwrap()
    }

    /// The cubic Bézier through `pts`.
    fn cubic(pts: [[f64; 3]; 4]) -> NurbsCurve<3> {
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), pts.to_vec(), None).unwrap()
    }

    /// PF2118's threads: a window cut a rounding past the chamfer cone's seam leaves an arc
    /// 4.8e-13 long beside the trace across it. Either side of the joint, the speck is the
    /// one dropped; two arcs of length are joined, and two specks are left to the join.
    #[test]
    fn a_speck_beside_an_arc_of_length_is_the_one_dropped() {
        let o = [0.0, 0.0, 0.0];
        let long = cubic([o, [0.3, 0.1, 0.0], [0.7, 0.1, 0.0], [1.0, 0.0, 0.0]]);
        let before = segment([-4.8e-13, 0.0, 0.0], o);
        assert_eq!(speck_of(&before, &long, TOL), Some(true));
        let end = [1.0, 0.0, 0.0];
        let after = cubic([
            end,
            [1.0 + 1e-13, 0.0, 0.0],
            [1.0 + 3e-13, 0.0, 0.0],
            [1.0 + 4.8e-13, 0.0, 0.0],
        ]);
        assert_eq!(speck_of(&long, &after, TOL), Some(false));
        let next = segment(end, [2.0, 0.0, 0.0]);
        assert_eq!(speck_of(&long, &next, TOL), None);
        assert_eq!(
            speck_of(&before, &segment(o, [4.8e-13, 0.0, 0.0]), TOL),
            None
        );
    }

    /// An arc whose control points reach past the tolerance from the joint is not a speck,
    /// however short its chord: its hull, not its end points, bounds it.
    #[test]
    fn a_short_arc_bulging_past_the_tolerance_is_not_a_speck() {
        let o = [0.0, 0.0, 0.0];
        let loop_ish = cubic([o, [0.0, 1e-3, 0.0], [1e-12, 1e-3, 0.0], [1e-12, 0.0, 0.0]]);
        let long = segment([1e-12, 0.0, 0.0], [1.0, 0.0, 0.0]);
        assert_eq!(
            speck_of(&segment([-1.0, 0.0, 0.0], o), &loop_ish, TOL),
            None
        );
        assert_eq!(speck_of(&loop_ish, &long, TOL), None);
    }

    /// The arc of `curve` between nodes `ends`, crossing, stating `bound` (mm).
    fn arc(curve: NurbsCurve<3>, ends: [usize; 2], bound: f64) -> Arc3 {
        Arc3 {
            curve,
            pcurves: [None, None],
            stated: Stated {
                curve: CurveBound::ToIntersection(Length::from_mm(bound)),
                on_surface: [bound, bound],
                definitions: None,
            },
            defs: None,
            contact: Contact::Transversal,
            ends: ends.map(Some),
            rims: [false, false],
            closed: false,
            sampled: None,
        }
    }

    /// The arc kept past a speck ends at the speck's far node, and states a bound that
    /// covers the move: no point of the moved curve lies farther from the unmoved one than
    /// the bound grew by, and the bound grew by the move (PF2118).
    #[test]
    fn the_arc_kept_past_a_speck_ends_at_its_far_node_and_states_the_move() {
        let end = [1.0, 0.0, 0.0];
        let long = cubic([[0.0, 0.0, 0.0], [0.3, 0.1, 0.0], [0.7, 0.1, 0.0], end]);
        let far = [1.0 + 3e-7, 4e-7, 0.0];
        let speck = segment(end, far);
        assert_eq!(speck_of(&long, &speck, TOL), Some(false));
        let mut arcs = vec![arc(long.clone(), [0, 1], 1e-9), arc(speck, [1, 2], 1e-9)];
        past_speck(&mut arcs, 0, 1, false).unwrap();
        let [kept] = arcs.as_slice() else {
            panic!("one arc, got {}", arcs.len());
        };
        assert_eq!(kept.ends, [Some(0), Some(2)]);
        assert_eq!(kept.curve.points().last(), Some(&far));
        let moved = 5e-7;
        let grew = kept.stated.curve.to_surfaces().mm() - 1e-9;
        assert!((grew - moved).abs() <= 1e-15, "{grew}");
        assert!(
            kept.stated
                .on_surface
                .iter()
                .all(|&o| (o - 1e-9 - moved).abs() <= 1e-15)
        );
        let d = long.domain();
        let worst = (0..=200)
            .map(|k| d.min() + (d.max() - d.min()) * f64::from(k) / 200.0)
            .map(|t| {
                let p = long.point(t, Approach::Above).unwrap();
                let q = kept.curve.point(t, Approach::Above).unwrap();
                p.iter()
                    .zip(&q)
                    .map(|(u, v)| (u - v) * (u - v))
                    .sum::<f64>()
                    .sqrt()
            })
            .fold(0.0, f64::max);
        assert!(worst <= grew + 1e-15, "{worst} past {grew}");
        assert!(worst >= moved * (1.0 - 1e-9), "the end moved {worst}");
    }

    /// A certified loop closed by [`shut`] across a real gap (5e-6, as `seam_hair`'s loop once
    /// shut) moves its 3D curve and leaves its pcurves where they were, so every record of the
    /// curve grows by the move: the pcurve residual `|S(p(t)) - C(t)|` (the edge's
    /// `PcurveOnSurface`, here on the plane z = 0, `S(u, v) = (u, v, 0)`), the PF2656
    /// definitions and the distance bound. Before this fix the residuals stayed
    /// at 1e-9 while the moved curve stood 5e-6 off its pcurves' images (PF3055).
    #[test]
    fn a_loop_shut_across_a_gap_states_the_move_in_its_pcurve_records() {
        let gap = 5e-6;
        let pts = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.5, 0.0],
            [gap, 0.0, 0.0],
        ];
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0, 1.0, 1.0, 1.0];
        let kv = || KnotVector::new(3, knots.clone()).unwrap();
        let curve = NurbsCurve::new(kv(), pts.to_vec(), None).unwrap();
        let flat = NurbsCurve::new(kv(), pts.iter().map(|p| [p[0], p[1]]).collect(), None);
        let flat = flat.unwrap();
        let before = curve.clone();
        let mut a = arc(curve, [0, 0], 1e-9);
        a.pcurves = [Some(flat.clone()), Some(flat.clone())];
        a.stated.definitions = Some(1e-9);
        let lo = Point3::new(-1e-9, -1e-9, -1e-9);
        let hi = Point3::new(1.0 + 1e-9, 1.0 + 1e-9, 1e-9);
        a.defs = Definitions::of(vec![(lo, hi, Length::from_mm(1e-9))]);
        a.closed = true;
        shut(&mut a);
        // Closed to the bit, at its first point (the longer leg, 1 against 0.5).
        assert_eq!(a.curve.points().first(), a.curve.points().last());
        assert_eq!(a.curve.points().first(), Some(&[gap, 0.0, 0.0]));
        let d = before.domain();
        let ts = (0..=400).map(|k| d.min() + (d.max() - d.min()) * f64::from(k) / 400.0);
        let (mut worst, mut moved) = (0.0_f64, 0.0_f64);
        for t in ts {
            let c = a.curve.point(t, Approach::Above).unwrap();
            let [u, v] = flat.point(t, Approach::Above).unwrap();
            let off = Point3::new(u, v, 0.0).distance(Point3::new(c[0], c[1], c[2]));
            worst = worst.max(off);
            let b = before.point(t, Approach::Above).unwrap();
            moved =
                moved.max(Point3::new(b[0], b[1], b[2]).distance(Point3::new(c[0], c[1], c[2])));
            let defs = a.defs.as_ref().unwrap();
            let inside = defs.pieces.iter().any(|(l, h, _)| {
                (l.x..=h.x).contains(&c[0])
                    && (l.y..=h.y).contains(&c[1])
                    && (l.z..=h.z).contains(&c[2])
            });
            assert!(inside, "{c:?} outside every definitions box");
        }
        assert!(
            worst > 1e-9 * 100.0,
            "the move left the pcurve images: {worst}"
        );
        for o in a.stated.on_surface {
            assert!(worst <= o, "residual {worst} past the record {o}");
        }
        let grown = 1e-9 + gap;
        assert!(moved <= gap && a.stated.curve.to_surfaces().mm() >= grown);
        assert!(a.stated.definitions.is_some_and(|x| x >= grown));
        assert!(a.defs.as_ref().is_some_and(|x| x.within.mm() >= grown));
    }

    /// A move [`with_end`] cannot make answers `None`, which [`past_speck`] refuses
    /// (uncertified) rather than keep the unmoved curve and its gap at the joint.
    #[test]
    fn an_end_that_cannot_be_moved_is_none() {
        let long = segment([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
        assert!(with_end(&long, true, [f64::NAN, 0.0, 0.0]).is_none());
        let moved = with_end(&long, false, [0.0, 1e-7, 0.0]).unwrap();
        assert_eq!(moved.points(), &[[0.0, 1e-7, 0.0], [1.0, 0.0, 0.0]]);
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod place_tests {
    use std::collections::{BTreeMap, BTreeSet};
    use std::sync::{Arc, Mutex};

    use scx_brep::{Brep, Document};
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Basis, Recorded};
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::Frame;
    use scx_num::units::{Accuracy, Length};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::Surface;
    use scx_testkit::bodies::made::block;

    use super::{Index, Of, Place, Want, on_face, place};
    use crate::geom::{Operands, Side};

    /// The unit block with its top written as its NURBS image, and the top's id; the top edge
    /// on y = 1 carries a record of `rim` mm where given.
    fn netted_top(rim: Option<f64>, doc: Document) -> (Brep, scx_brep::FaceId) {
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let made = block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap();
        let top = made.faces.top;
        let face = made.body.face(top).unwrap();
        let far = face
            .uses()
            .find(|u| {
                let e = u.edge();
                (e.start().point().y - 1.0).abs() + (e.end().point().y - 1.0).abs() < 1e-9
            })
            .unwrap()
            .edge()
            .id();
        let b = face.uv_box().unwrap();
        let over = Extent2d::from_bounds(
            b.x_interval().min(),
            b.y_interval().min(),
            b.x_interval().max(),
            b.y_interval().max(),
        )
        .unwrap();
        let image = face.surface().to_nurbs(&over).unwrap();
        let mut d = made.body.edit();
        d.face_mut(top).unwrap().surface = Surface::Nurbs(Arc::new(image));
        if let Some(rim) = rim {
            d.edge_mut(far).unwrap().accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(rim)).unwrap(),
                basis: Basis::Measured,
            }));
        }
        let body: Brep = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        (body, top)
    }

    /// An index with nothing in it: `place` reads the face alone.
    fn bare_index() -> Index {
        Index {
            faces: [BTreeMap::new(), BTreeMap::new()],
            edges: [BTreeMap::new(), BTreeMap::new()],
            vertices: [BTreeMap::new(), BTreeMap::new()],
            bounds: [
                (BTreeMap::new(), BTreeMap::new()),
                (BTreeMap::new(), BTreeMap::new()),
            ],
            rims: [BTreeMap::new(), BTreeMap::new()],
            feet: Mutex::new(BTreeSet::new()),
            runs: Mutex::new(BTreeSet::new()),
            retried: Mutex::new(BTreeSet::new()),
            undecided: Mutex::new(BTreeSet::new()),
            capture: std::sync::OnceLock::new(),
        }
    }

    /// Where each of `at` (x, y, z) lies against the net face `top` of `body`.
    fn places(body: &Brep, top: scx_brep::FaceId, at: &[[f64; 3]]) -> Vec<Place> {
        let ops = Operands { a: body, b: body };
        let ix = bare_index();
        let of = Of {
            side: Side::A,
            face: body.face(top).unwrap(),
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        at.iter()
            .map(|&[x, y, z]| {
                place(
                    ops,
                    &ix,
                    of,
                    Point3::new(x, y, z),
                    None,
                    Want::First,
                    &mut budget,
                    &stop,
                )
                .unwrap()
            })
            .collect()
    }

    /// Research 98 (PF2329 S3, `place` on a net): a sample off a NURBS face by more than the
    /// face's own coincidence is outside it, unless it is by a rim entity whose record reaches
    /// it. The unit block with its top written as its NURBS image and its top edge on y = 1
    /// recorded 1e-3: a sample 5e-4 over the top's middle is outside (the whole rim's record
    /// read it inside); one 5e-4 over the top by the recorded edge is not.
    #[test]
    fn a_sample_off_a_net_reads_rim_records_only_near_them() {
        let doc = Document::default();
        let (body, top) = netted_top(Some(1e-3), doc);
        let at = places(
            &body,
            top,
            &[[0.5, 0.5, 1.0 + 5e-4], [0.5, 0.9995, 1.0 + 5e-4]],
        );
        assert_eq!(at[0], Place::Outside);
        assert_ne!(at[1], Place::Outside);
    }

    /// `PF907`, TG74: a net ends at its rim, where the plane it was read as runs on. A sample
    /// in that plane but past the rim is outside the face, past any side and past a corner, near
    /// the rim or far; one inside is inside. (The rule in `place` that a foot farther than the
    /// coincidence is outside holds the samples off the net: the tests that fail without it are
    /// `nurbs::walls_that_share_their_sides_are_united_and_owe_the_boundary_curve`,
    /// `nurbs::a_film_as_thick_as_a_net_is_proved_is_no_solid`, the two `split_nurbs` ones on
    /// crossing sheets and `a_sample_off_a_net_reads_rim_records_only_near_them` above; the
    /// uv test alone places a sample past a plain net's rim, as here.)
    #[test]
    fn a_sample_past_a_nets_rim_is_outside_it() {
        let doc = Document::default();
        let (body, top) = netted_top(None, doc);
        let at = places(
            &body,
            top,
            &[
                [0.5, 0.5, 1.0],
                // past each of the four sides, in the top's plane
                [1.5, 0.5, 1.0],
                [-0.5, 0.5, 1.0],
                [0.5, 1.5, 1.0],
                [0.5, -0.5, 1.0],
                // past a corner, and a long way past a side
                [1.25, 1.25, 1.0],
                [40.0, 0.5, 1.0],
            ],
        );
        assert_eq!(at[0], Place::Inside);
        for (k, p) in at[1..].iter().enumerate() {
            assert_eq!(*p, Place::Outside, "sample {}", k + 1);
        }
    }
    /// PF2239 (ruled 12-09 (a)): a stage-2 span's sample (`read` given: proved to lie on the
    /// face) is placed at its foot on an analytic face, so the face's rim edges are measured on
    /// the face; a section's sample (no `read`) stays where it is. On the unit block's top, a
    /// sample 8e-6 over the top and 1.01e-5 in space from its edge on y = 1 (6e-6 inside it):
    /// as a span its foot is 6e-6 from that edge, within the reach; as a section it stays 1.01e-5
    /// off it.
    #[test]
    fn a_lying_span_is_placed_on_the_face_a_section_in_space() {
        let doc = Document::default();
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let made = block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap();
        let top = made.faces.top;
        let body = made.body;
        let of = Of {
            side: Side::A,
            face: body.face(top).unwrap(),
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let dy = (1.01e-5_f64 * 1.01e-5 - 8e-6 * 8e-6).sqrt();
        let p = Point3::new(0.5, 1.0 - dy, 1.0 + 8e-6);
        let span = on_face(of, p, Some(1e-5), &mut budget, &stop).unwrap();
        assert!((span.z - 1.0).abs() < 1e-15 && (span.y - p.y).abs() < 1e-15);
        assert_eq!(on_face(of, p, None, &mut budget, &stop).unwrap(), p);
        // the foot is within the reach of the edge on y = 1, the sample in space is not
        assert!(1.0 - span.y < 1e-5 && p.distance(Point3::new(0.5, 1.0, 1.0)) > 1e-5);
    }
}

#[cfg(test)]
mod line_sphere_tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use scx_num::vector3d::{Point3, Vec3};

    use super::{depth_in_cylinder, line_cylinder_roots, line_sphere_roots};

    /// PF2234's graze: the box's bottom edge (x = 1.287089475107672e-3, z = 1.9712446318509934e-4,
    /// along y) dips 4.2e-6 into the 0.68e-3 sphere and crosses it twice. The enclosures part
    /// and hold the pin's vertices there (pin ba1011fe0d probe: y = -5.349598472342295e-4 and
    /// -3.856490121692153e-4), each a few ulps wide.
    #[test]
    fn a_line_dipping_into_a_sphere_crosses_it_at_two_proved_places() {
        let c = Point3::new(
            0.000_620_018_136_026_583_4,
            -0.000_460_304_429_701_722_37,
            0.000_076_983_630_377_661_13,
        );
        let r = 0.000_681_902_795_490_716_8_f64;
        let o = Point3::new(
            0.000_510_378_840_547_897 + 0.000_776_710_634_559_774_7,
            -0.000_598_367_716_621_174,
            0.000_197_124_463_185_099_34,
        );
        let d = Vec3::new(0.0, 0.000_535_188_654_593_634_2, 0.0);
        let [lo, hi] = line_sphere_roots(o, d, c, r).unwrap();
        assert!(lo.hi < hi.lo, "{lo:?} {hi:?}");
        for (root, pin) in [
            (lo, -5.349_598_472_342_295e-4),
            (hi, -3.856_490_121_692_153e-4),
        ] {
            let y = |t: f64| o.y + t * d.y;
            assert!(root.hi - root.lo <= 1e-12, "{root:?}");
            assert!(
                (y(root.mid()) - pin).abs() <= 1e-18,
                "{} against {pin}",
                y(root.mid())
            );
            assert!(root.lo > 0.0 && root.hi < 1.0, "{root:?}");
        }
    }

    /// PF2938: a 2 thick wall's top edge (x = 20, z = 1, along y over 40) against a radius 4
    /// hole at (16, 20, -3) tilted 2.5e-6 about y, which it passes 1.00000125e-5 inside: two
    /// proved crossings 1.79e-2 apart, where stage 2 places them (2.2360679e-4 of the edge
    /// either side of its middle, `sqrt(2 r depth)` over its length 40).
    #[test]
    fn a_line_dipping_into_a_tilted_cylinder_crosses_it_at_two_proved_places() {
        let t = 2.5e-6;
        let (o, d) = (Point3::new(20.0, 0.0, 1.0), Vec3::new(0.0, 40.0, 0.0));
        let c = Point3::new(16.0, 20.0, -3.0);
        let z = Vec3::new(t, 0.0, 1.0);
        let [lo, hi] = line_cylinder_roots(o, d, c, z, 4.0).unwrap();
        assert!(lo.hi < hi.lo, "{lo:?} {hi:?}");
        for (root, at) in [(lo, 0.499_776_393_202_256_7), (hi, 0.500_223_606_797_743_2)] {
            assert!(root.hi - root.lo <= 1e-12, "{root:?}");
            assert!((root.mid() - at).abs() <= 1e-9, "{root:?} against {at}");
        }
        // Its middle 1.00000125e-5 inside: past the 1e-5 reach, so no touch strip.
        let deep = depth_in_cylinder(Point3::new(20.0, 20.0, 1.0), c, z, 4.0);
        assert!(
            deep.lo > 1.000_001_2e-5 && deep.hi < 1.000_001_3e-5,
            "{deep:?}"
        );
        // Along the axis: no two crossings; a line beside the bar: none.
        assert!(line_cylinder_roots(Point3::new(19.0, 20.0, -3.0), z, c, z, 4.0).is_none());
        assert!(line_cylinder_roots(Point3::new(20.1, 0.0, 1.0), d, c, z, 4.0).is_none());
    }

    /// A line tangent to the sphere, or one passing it, has no two proved crossings.
    #[test]
    fn a_tangent_or_missing_line_has_no_proved_crossings() {
        let c = Point3::new(0.0, 0.0, 0.0);
        let tangent = line_sphere_roots(Point3::new(-2.0, 0.0, 1.0), Vec3::X, c, 1.0);
        assert!(tangent.is_none(), "{tangent:?}");
        let past = line_sphere_roots(Point3::new(-2.0, 0.0, 1.0 + 1e-9), Vec3::X, c, 1.0);
        assert!(past.is_none(), "{past:?}");
        // a hair inside: the chord 2 sqrt(2e-9) is far wider than the rounding
        let [lo, hi] =
            line_sphere_roots(Point3::new(-2.0, 0.0, 1.0 - 1e-9), Vec3::X, c, 1.0).unwrap();
        let half = (1.0_f64 - (1.0 - 1e-9) * (1.0 - 1e-9)).sqrt();
        assert!((lo.mid() - (2.0 - half)).abs() < 1e-12 && (hi.mid() - (2.0 + half)).abs() < 1e-12);
    }
}

#[cfg(test)]
mod asked_tests {
    #![allow(clippy::unwrap_used)]

    use scx_brep::FaceId;
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::Frame;
    use scx_num::units::{Accuracy, Length, Resolution};
    use scx_num::vector2d::Point2;
    use scx_ssi::SsiError;
    use scx_ssi::general::Traced;
    use scx_surface::{Plane, Surface};

    use super::{Ask, Asked, Route};

    fn ask(within: f64) -> Ask {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let window = Extent2d::from_corners(Point2::new(0.0, 0.0), Point2::new(1.0, 1.0)).unwrap();
        Ask {
            faces: [FaceId::from_raw(0), FaceId::from_raw(1)],
            surfaces: [plane.clone(), plane],
            windows: [window, window],
            acc: [Accuracy::ZERO; 2],
            route: Route::Proved,
            res: Resolution::new(Length::from_mm(1e-5)).unwrap(),
            within: Length::from_mm(within),
            sampled: false,
        }
    }

    /// An answer that charges `units` and counts its calls.
    fn traced(
        calls: &mut u32,
        units: u64,
        budget: &mut Budget,
    ) -> Result<(Traced, Option<scx_num::cert::Owed>), SsiError> {
        *calls += 1;
        budget.charge(units)?;
        Ok((Traced::default(), None))
    }

    /// SD361 slice 3: the same question asked twice in one stage is answered once; the
    /// second ask reads the kept answer and charges the units the first charged. Another
    /// question, or a budget short of those units, is asked afresh.
    #[test]
    fn a_question_asked_again_reads_the_kept_answer_at_the_same_charge() {
        let (stop, mut asked, mut calls) = (Stop::new(), Asked::default(), 0);
        let mut budget = Budget::new(100);
        let first = asked
            .answer(ask(1e-5), &mut budget, &stop, |b| traced(&mut calls, 30, b))
            .unwrap();
        assert_eq!((calls, budget.used()), (1, 30));
        let again = asked
            .answer(ask(1e-5), &mut budget, &stop, |b| traced(&mut calls, 30, b))
            .unwrap();
        assert_eq!(again, first);
        assert_eq!((calls, budget.used()), (1, 60));
        // Another question: asked.
        asked
            .answer(ask(2e-5), &mut budget, &stop, |b| traced(&mut calls, 30, b))
            .unwrap();
        assert_eq!((calls, budget.used()), (2, 90));
        // 10 units left, 30 kept: asked afresh, and it runs out where it would have.
        let short = asked.answer(ask(1e-5), &mut budget, &stop, |b| traced(&mut calls, 30, b));
        assert!(matches!(short, Err(SsiError::Budget(_))), "{short:?}");
        assert_eq!(calls, 3);
        // A stop set before a kept answer is read: stopped.
        let mut budget = Budget::new(100);
        stop.set();
        let stopped = asked.answer(ask(1e-5), &mut budget, &stop, |b| traced(&mut calls, 30, b));
        assert!(matches!(stopped, Err(SsiError::Stopped)), "{stopped:?}");
    }
}
