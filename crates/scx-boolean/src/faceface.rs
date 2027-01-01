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
use core::ops::ControlFlow;
use std::borrow::Cow;
use std::cell::OnceCell;
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, Mutex, OnceLock, PoisonError};

use scx_algo::box_tree::BoxTree;
use scx_algo::geom::line::segment_point_distance;
use scx_bodyq::BodyqError;
use scx_brep::{
    Edge, EdgeId, EdgeShape, Entity, Face, FaceId, FaceSide, Use, UseGeom, UvSide, VertexId,
};
use scx_curve::circle_gap::{arc_gap, circle_on_arc, ellipse_on_arc, piece_on_arc};
use scx_curve::{Curve, Curve2, CurveError, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Claim, DecisionSite, Mark as SiteMark, Owed, Proofs, Recorded};
use scx_num::certified::gamma;
use scx_num::consts::{MAX_ACCURACY_RATIO, PARALLEL_ANGLE_RAD};
use scx_num::domain::{ParamDomain, cut_rounding};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::tol::{are_parallel, coincidence_reach_3d};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_ssi::SsiError;
use scx_ssi::analytic::{
    self, Contact, Intersection, IntersectionCurve, Overlap, SharedCrescent, SharedGenerator,
};
use scx_ssi::general::{
    self, Certificate, CurveBound, Definitions, End, Ends, NodeKind, OnSurface, SharedRegion,
    Taken, Traced, refit_keeping,
};
use scx_surface::corner_touch::touches_at;
use scx_surface::one_to_one::Halted;
use scx_surface::{
    Aim, Closed, GapError, Short, Surface, SurfaceError, SurfaceKind, curve_point_past,
    curve_surface_end_gaps, curve_surface_gap, one_period, read_as,
};

use crate::ball_ring::{Ring, SeamAtPlane, passes_by, seam_at_plane, seam_dip, seam_surface};
use crate::boolean::Interference;
use crate::build::line_gap;
use crate::contact::{
    ByPlace, On, Refusal, Span, Touched, lies_all_along, near_face, pole_of, vertex_on_edge,
};
use crate::coplanar_circles;
use crate::enclosed;
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::geom::{
    EdgeFoot, Operands, Side, accuracy_near, edge_foot, edge_foot_by_span, face_foot, recorded,
    surface_foot,
};
use crate::imprint::{planes_shift, unbounded};
use crate::node_runs::{self, NodeRun};
use crate::one_sphere::{one_sphere, sphere_region};
use crate::own_crossing::{OwnCrossings, SeamPast};
use crate::points::{Point, SharedWall, VertexTouch};
use crate::pole_join;
use crate::reading::{Answer, Readings, Touching};
use crate::rim_section::follows_rim;
use crate::rim_touch;
use crate::sampled;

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
    /// Whether `near` is proved only of the curve's distance from each face, not from their
    /// crossing ([`IntersectionCurve::on_surfaces`], PF8537).
    pub(crate) near_faces: bool,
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
    /// [`Basis::Sampled`] owing what the test names, or the decision's basis where the march's
    /// sampled arm took the branch ([`Measured::decided`]).
    basis: Basis,
}

impl Measured {
    /// `t` as a record's accuracy and owed proof, or `None` where its deviation is NaN,
    /// infinite or negative.
    fn of(t: Taken) -> Option<Self> {
        let Taken { dev, owed, .. } = t;
        Some(Self {
            acc: Accuracy::new(Length::from_mm(dev))?,
            basis: Basis::Sampled { owed },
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
        basis: m.basis,
    })
}

/// The largest bound a branch's certificate `c` states, of the curve or a pcurve, in mm: what
/// a sampled answer's record takes as its deviation. A NaN side is kept as NaN (refused by
/// [`Measured::of`]), never dropped by `max`.
fn stated_dev(c: &Certificate) -> f64 {
    let Stated {
        curve, on_surface, ..
    } = Stated::of(c);
    let [p, q] = on_surface;
    [p, q].into_iter().fold(curve.to_surfaces().mm(), |m, d| {
        if m.is_nan() || d.is_nan() {
            f64::NAN
        } else {
            m.max(d)
        }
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
    /// Whether a side the faces cross along is part of it ([`Certificate::stretch`]).
    pub(crate) side: bool,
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
            side: c.stretch.is_some(),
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
            side: self.side || o.side,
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
            side: self.side,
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
    /// What touches there, `a`'s entity, then `b`'s: the two faces, or an edge or a vertex of
    /// the one side and the other's face.
    pub(crate) on: [Entity; 2],
    /// Whether the touch is one point: a corner not proved to leave the face
    /// ([`corner_on`]) is refused where the result keeps both sides of it.
    pub(crate) alone: bool,
}

/// What stage 4 found, each list in pair order (then the order of construction).
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct FaceFace {
    /// The kept curve pieces.
    pub(crate) sections: Vec<Section>,
    /// The proved runs beside a crossing of cylinder walls, before a refit replaces the
    /// branch. Only a section end of that pair can take the run (PF2491).
    pub(crate) node_runs: BTreeMap<[FaceId; 2], Vec<NodeRun>>,
    /// The pairs left untraced as one cut made the rims of both ([`crate::Fact::OneCut`]).
    pub(crate) by_cut: Vec<[FaceId; 2]>,
    /// What a pair owes whose section was not cut at a corner it passes by, where that rests on a search not
    /// proved to be complete ([`passed_by`]).
    pub(crate) passed: Vec<(Owed, [FaceId; 2])>,
    /// Whether a crossing was left out as inside a strip at a corner ([`crate::corner_strip`]).
    pub(crate) folded: bool,
    /// The operand edges lying on faces of the other, by side, edge, face, start.
    pub(crate) lying: Vec<Lying>,
    /// The faces beside an edge that was given a place of the edge it runs along, or that lost a piece to
    /// another edge ([`crate::shared_cuts`], `PF13477`): only there are two pieces of one body made one edge, or
    /// a corner between curved edges taken out.
    pub(crate) helped: BTreeSet<(Side, FaceId)>,
    /// The coincident pairs.
    pub(crate) coincident: Vec<Coincidence>,
    /// The touch points.
    pub(crate) touches: Vec<Touch>,
    /// The touches of a union welded at the resolution in their place ([`crate::weld`]):
    /// each pair's sections are its weld's curve.
    pub(crate) welds: Vec<crate::weld::Weld>,
    /// The touches of a union overlapping under the resolution whose weld's band these faces
    /// cannot hold, kept as touches with the neck removed ([`crate::weld::Welded::Held`],
    /// PF3421): the build names the pieces about each and records its band.
    pub(crate) held: Vec<crate::weld::Weld>,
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
    /// The boundary edges a piece was read along at the pin's samples under
    /// [`Proofs::Sample`] (the decision site
    /// [`DecisionSite::EdgeCoincidenceSampled`], [`RunProof::Coincided`], row PF4447), with
    /// the basis its mark records: what builds from them is recorded `Basis::Decided`.
    pub(crate) coincided: BTreeMap<(Side, EdgeId), Basis>,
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
    /// The face pairs whose general intersection took the march's sampled arm (the decision
    /// site [`DecisionSite::MarchCert`](scx_num::cert::DecisionSite::MarchCert), under
    /// [`Proofs::Sample`] only, row PF3302), in the pairs' order: the result records
    /// `Basis::Decided` owing [`Owed::MarchCert`] on each section traced from it and on one
    /// edge near the pair, which may be that the faces do not cross (research 105 §3.2).
    pub(crate) decided: Vec<([FaceId; 2], Basis)>,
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
    /// The surfaces [`FaceFace::nets`]' pairs were traced on (each side's net, or its face's
    /// surface where read as itself), by the same key: what the section's walls are, where
    /// stage 5 bounds the gaps' shift of their crossing (row PF3006, `Imprint::net_shift`).
    pub(crate) net_reads: BTreeMap<[FaceId; 2], [Surface; 2]>,
    /// The face pairs the closed forms answered with a net read as the plane, cylinder or torus
    /// it is ([`crate::reading`]): the surfaces they were asked of, and each side's bound from
    /// its reading, in mm. A crossing of two planes is recorded within what the two bounds move
    /// it (row PF8316, `Build::read_shift`).
    pub(crate) readings: BTreeMap<[FaceId; 2], ([Surface; 2], [f64; 2])>,
    /// The face pairs whose tangent contact pinched a wall between two voids, answered by
    /// their opened mouth instead (PF2786, [`crate::mouth`]): an edge of one lying on the
    /// other there lies inside the mouth and is no contact.
    pub(crate) opened: BTreeSet<[FaceId; 2]>,
    /// The pairs of [`FaceFace::opened`] whose mouth closes a union's crevice, a void between
    /// two solids (PF2957), rather than opening a wall: their pieces between the mouth's lines
    /// go as one place ([`crate::classify`]).
    pub(crate) crevices: BTreeSet<[FaceId; 2]>,
    /// The face pairs at an exact line touch whose wall the mouth would open, kept at their
    /// tangent answer for the touch to be read (PF3057, [`crate::mouth::sole_links`]).
    pub(crate) touching: BTreeSet<[FaceId; 2]>,
    /// The pairs of [`FaceFace::touching`] whose line is a union's crevice (two cylinders,
    /// PF3356) rather than a wall's.
    pub(crate) held_crevices: BTreeSet<[FaceId; 2]>,
    /// The pairs whose touch was read on an edge of one of the faces, and so was not held: the
    /// same touch may run on into a held pair ([`crate::mouth::sole_links`], #4718).
    pub(crate) at_edge: BTreeSet<[FaceId; 2]>,
    /// The pairs of leaning cylinders a union keeps the lens of as their crossing
    /// (`analytic::ThinLens::Cross`, PF4035): they meet only along its two crossings, as an
    /// opened pair meets only along its mouth's, which stage 5 reads the same way (PF4183,
    /// `Build::crevice_walls`).
    pub(crate) crossed: BTreeSet<[FaceId; 2]>,
    /// The cones and cylinders answered as one touch along the generator they share, a
    /// crescent under the resolution beside it ([`crate::crescent::read`], PF3410), with
    /// the coincidence each was read at.
    pub(crate) crescents: BTreeMap<[FaceId; 2], (SharedGenerator, f64)>,
    /// The slivers thinner than the resolution a traced section along a face's side stands in
    /// for, with the face pair it was traced on (PF3006, [`general::Strip`]): the build
    /// records each it leaves out as removed.
    pub(crate) strips: Vec<([FaceId; 2], general::Strip)>,
    /// The pairs a side of one stands for the section of past half the coincidence off the
    /// other ([`is_far_side`]): stage 5 proves the fits on these faces whole.
    pub(crate) far_sides: Vec<[FaceId; 2]>,
    /// Where an edge or a vertex of one side touches the inside of a face of the other at a
    /// merged point no pair's touch names ([`edge_touches`], PF3336): for the build alone to
    /// hold as a lone vertex in that face where both sides keep a piece there.
    pub(crate) edge_touches: Vec<Touch>,
    /// The crossings of an edge with a face stage 2 read as an end vertex's touch and left
    /// out (PF3279, [`crate::points::face_touch_of_vertex`]): the sliver each would have cut
    /// is removed, recorded by the build.
    pub(crate) vertex_touches: Vec<VertexTouch>,
    /// The corners among them read by a flat wall the operands share, each with the merged point
    /// it is at ([`shared_corners`], PF8764).
    pub(crate) shared_corners: Vec<(SharedWall, usize)>,
    /// The edges stage 3 shortened ([`crate::points::Shortened`], PF3679), for the build to
    /// name and record what each removed.
    pub(crate) shortened: Vec<crate::points::Shortened>,
    /// The lenses under the resolution, past what the operands cannot tell apart, that a
    /// tangent point stands for (PF3435, [`Dip::Under`]): the build names the pieces beside
    /// each and records it as removed.
    pub(crate) dips: Vec<DipLens>,
    /// The points taken out with a seam inside a held touch (PF8231, [`crate::seam_strip`]): no
    /// contact of the touch kept, and the ends of its mouth's closing arcs where it is opened.
    pub(crate) left_over: Vec<Point>,
    /// The deepest points of plane-torus pairs overlapping under the resolution whose touch
    /// the plane face's extent clipped out while its lens still reaches into the face
    /// ([`crate::weld::clipped_torus_lens`], PF3553): the build names and records each lens
    /// the selection leaves out, as a touch's (`removed::lenses`).
    pub(crate) clipped: Vec<([FaceId; 2], Point3)>,
    /// The pairs, `a`'s face then `b`'s, of a ring torus and a cylinder with a thin lens read as one touch
    /// by five places of it (PF5039): the result owes [`Owed::RingRodSide`], whatever the operation keeps.
    pub(crate) ring_rod: BTreeSet<[FaceId; 2]>,
    /// Whether a union shares a touch of two nets read as a ring torus and a rod that the nets' slopes at two
    /// places put there (`net_contact`, PF5039): the result owes [`Owed::RingRodNet`].
    pub(crate) ring_rod_net: bool,
    /// A union's face pairs whose crossing line, read whole across a lying hole's crossings
    /// ([`lying_crossings`]), had a piece across them dropped (PF3631): the build refuses
    /// the union unless the pair's film is recorded closed there, the dropped piece then the
    /// gap the film closes.
    pub(crate) dropped_across: BTreeSet<[FaceId; 2]>,
    /// The walls decided to cross in two lines, as stage 2 decided them (PF6253): the build
    /// reads no crevice between the two ([`crate::build`]'s lenses).
    pub(crate) crossings: OwnCrossings,
    /// The contacts along a wall's rulings no section, lying edge or point here holds
    /// ([`crate::near_touch`], PF7300), read once every pair is known: the build says each.
    pub(crate) near: Vec<crate::near_touch::NearTouch>,
}

impl FaceFace {
    /// The runs at the crossing nodes of the trace `t` of `faces` ([`node_runs::at_nodes`]), a unit
    /// for each branch and each end of an open one.
    fn keep_node_runs(
        &mut self,
        faces: [FaceId; 2],
        t: &Traced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        let runs = node_runs::at_nodes(t, &mut || {
            stop.check()?;
            Ok(budget.charge(1)?)
        })?;
        if !runs.is_empty() {
            self.node_runs.entry(faces).or_default().extend(runs);
        }
        Ok(())
    }

    /// `e` from a later stage, refused as [`BooleanUnsupported::Nurbs`] at the first of
    /// [`FaceFace::feet`] where it is a defect: imprint and the build do not yet read every
    /// point placed on a curved NURBS edge, so a failure after one is that edge's, as
    /// `BO23h` refuses a failed trace or loop bounded by a NURBS edge (80 `BO23k` as built).
    pub(crate) fn after_feet(&self, e: BooleanError) -> BooleanError {
        match (e, self.feet.first()) {
            (BooleanError::Defect(d), Some(&(side, edge))) => {
                crate::geom::nurbs_at(edge, side, crate::error::NurbsSite::AfterFoot(d))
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
    /// The edges of the other side that cross each face off its side's edges
    /// ([`Point::inside`]), in the points' order.
    inside: [BTreeMap<FaceId, Vec<EdgeId>>; 2],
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
    /// The boundary edges a piece was read along at the pin's samples
    /// ([`FaceFace::coincided`]).
    coincided: Mutex<BTreeMap<(Side, EdgeId), Basis>>,
    /// The boundary edges whose small-angle window was left undecided
    /// ([`FaceFace::undecided`]).
    undecided: Mutex<BTreeSet<(Side, EdgeId)>>,
    /// The operands' capture distance ([`Operands::capture`]), read on first need.
    capture: OnceLock<f64>,
    /// The caller's proofs: under [`Proofs::Sample`] a piece's run along an edge with no
    /// closed form is read at the pin's samples ([`runs_along`]).
    proofs: Proofs,
    /// The circles the NURBS boundary edges were proved to be, read once per edge
    /// ([`EdgeArcs`], SD13).
    arcs: EdgeArcs,
    /// Stage 2's proved spans by edge and face of the other side (a stretch read at the
    /// pin's samples, [`Span::ranged`], is not one): where a boundary edge lies on the other
    /// face, its coincident edges related up front, as the pin's
    /// `relate_edges_with_vertices` ([`edge_end`]). Each with how far from the face it can stand
    /// ([`Span::read`]).
    lain: BTreeMap<(Side, EdgeId, FaceId), Vec<(Extent1d, f64)>>,
    /// Stage 2's seams on neither wall ([`crate::contact::Apart`]), by seam and wall, with the
    /// distance each was decided at.
    apart: BTreeMap<(Side, EdgeId, FaceId), f64>,
    /// The seams apart from the other side's walls, as stage 2 decided them (PF6253).
    crossings: OwnCrossings,
    /// The faces clear of each other ([`crate::clear`]).
    clear: crate::clear::Clear,
    /// The points where a line of a closed crevice's mouth ends ([`FaceFace::crevices`]), with the
    /// crevice's two walls (PF8128, [`shuts_a_crevice`]).
    mouths: BTreeMap<usize, [FaceId; 2]>,
}

impl Index {
    /// Whether the two points stand for a vertex of `a` and one of `b` proved clear of each other.
    /// The faces at each are read and compared as paid for.
    fn parted(
        &self,
        ops: Operands<'_>,
        [p, q]: [Option<&Point>; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        if self.clear.is_empty() {
            return Ok(false);
        }
        let at = |p: Option<&Point>, on: Side| match p?.anchor {
            Some((side, v)) if side == on => Some(v),
            _ => None,
        };
        let (Some(v), Some(w)) = (at(p, Side::A), at(q, Side::B)) else {
            return Ok(false);
        };
        let charge = &mut |n| crate::geom::pay(n, budget, stop);
        let a = crate::clear::walls_within(ops, Side::A, v, charge)?;
        let b = crate::clear::walls_within(ops, Side::B, w, charge)?;
        self.clear.part(Side::A, &a, &b, charge)
    }

    /// What the stage's tests owe so far, for [`Self::restore`].
    fn owing(&self) -> Owing {
        fn copy<T: Clone>(m: &Mutex<T>) -> T {
            m.lock().unwrap_or_else(PoisonError::into_inner).clone()
        }
        Owing {
            feet: copy(&self.feet),
            runs: copy(&self.runs),
            retried: copy(&self.retried),
            coincided: copy(&self.coincided),
            undecided: copy(&self.undecided),
        }
    }

    /// Puts back what was owed at `owing`: the tests asked since decided nothing the stage keeps.
    fn restore(&self, owing: Owing) {
        fn put<T>(m: &Mutex<T>, x: T) {
            *m.lock().unwrap_or_else(PoisonError::into_inner) = x;
        }
        put(&self.feet, owing.feet);
        put(&self.runs, owing.runs);
        put(&self.retried, owing.retried);
        put(&self.coincided, owing.coincided);
        put(&self.undecided, owing.undecided);
    }

    /// Records `side`'s edge `e` as one a piece was read along by its samples alone
    /// ([`FaceFace::runs`]).
    fn owe_run(&self, side: Side, e: EdgeId) {
        self.runs
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .insert((side, e));
    }
}

/// What an [`Index`]'s tests owe, by its fields.
struct Owing {
    feet: BTreeSet<(Side, EdgeId)>,
    runs: BTreeSet<(Side, EdgeId)>,
    retried: BTreeSet<(Side, EdgeId)>,
    coincided: BTreeMap<(Side, EdgeId), Basis>,
    undecided: BTreeSet<(Side, EdgeId)>,
}

/// A face's boundary edges with their boxes and accuracies (each derived once per edge),
/// in a box tree: a sample's boundary test reads only the edges whose box it is in.
struct Rim {
    edges: Vec<(EdgeId, Option<Accuracy>)>,
    /// Those along a strip exactly the resolution wide, with the reach each is read at
    /// ([`crate::clear::Clear::level`]).
    level: BTreeMap<EdgeId, f64>,
    tree: BoxTree<Extent3d>,
    /// The least accurate edge's accuracy: the tree query's reach.
    worst: Option<Accuracy>,
}

impl Rim {
    /// The boundary edges whose box holds `p` within coincidence of `acc`, ascending.
    fn near(&self, ops: Operands<'_>, p: Point3, acc: Option<Accuracy>) -> Vec<(EdgeId, f64)> {
        self.near_by(ops, p, acc, 0.0)
    }

    /// [`Rim::near`] for a point standing up to `stand` off the face by construction (an
    /// opened mouth's curve, a weld's: [`edge_end`]): the lookup widened by it, each edge's
    /// reach its own.
    fn near_by(
        &self,
        ops: Operands<'_>,
        p: Point3,
        acc: Option<Accuracy>,
        stand: f64,
    ) -> Vec<(EdgeId, f64)> {
        let Some(q) = Extent3d::from_point(p) else {
            return Vec::new();
        };
        self.tree
            .overlapping(&q, ops.coincidence(self.worst, acc) + stand)
            .into_iter()
            .filter_map(|i| {
                let &(e, ea) = self.edges.get(i)?;
                let reach = ops.coincidence(ea, acc);
                let level = (self.level.get(&e)).filter(|_| reach <= ops.coincidence(None, None));
                // under the least distance of two places, not at it
                Some((e, level.map_or(reach, |l| l.next_down())))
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
                level: (edges.iter())
                    .filter_map(|&(e, _)| Some((e, touched.clear().level(side, e)?)))
                    .collect(),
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

    /// [`Self::capture`], the sweep behind it paid for and stopped when asked to
    /// ([`Operands::paid_capture`]). Only a finished one is kept.
    fn paid_capture(
        &self,
        ops: Operands<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, BooleanError> {
        if let Some(&c) = self.capture.get() {
            return Ok(c);
        }
        let c = ops.paid_capture(budget, stop)?;
        Ok(*self.capture.get_or_init(|| c))
    }

    fn of(
        ops: Operands<'_>,
        touched: &Touched,
        (points, spans, apart): (&[Point], &[Span], &[crate::contact::Apart]),
        proofs: Proofs,
    ) -> Self {
        let mut lain: BTreeMap<(Side, EdgeId, FaceId), Vec<(Extent1d, f64)>> = BTreeMap::new();
        for sp in spans.iter().filter(|sp| !sp.ranged) {
            lain.entry((sp.side, sp.edge, sp.face))
                .or_default()
                .push((sp.t, sp.read));
        }
        let mut ix = Self {
            faces: [BTreeMap::new(), BTreeMap::new()],
            edges: [BTreeMap::new(), BTreeMap::new()],
            vertices: [BTreeMap::new(), BTreeMap::new()],
            inside: [BTreeMap::new(), BTreeMap::new()],
            bounds: [
                (BTreeMap::new(), BTreeMap::new()),
                (BTreeMap::new(), BTreeMap::new()),
            ],
            rims: Side::BOTH.map(|side| rims(ops, touched, side)),
            feet: Mutex::new(BTreeSet::new()),
            runs: Mutex::new(BTreeSet::new()),
            retried: Mutex::new(BTreeSet::new()),
            coincided: Mutex::new(BTreeMap::new()),
            undecided: Mutex::new(BTreeSet::new()),
            capture: OnceLock::new(),
            mouths: BTreeMap::new(),
            proofs,
            arcs: EdgeArcs::default(),
            lain,
            apart: apart
                .iter()
                .map(|a| ((a.side, a.edge, a.face), a.reach))
                .collect(),
            crossings: touched.apart().clone(),
            clear: touched.clear().clone(),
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
        for x in &p.inside {
            let [a, b] = &mut self.inside;
            let of = if x.side == Side::A { a } else { b };
            of.entry(x.face).or_default().push(x.edge);
        }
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

    /// Indexes the merged point numbered `i`, already indexed, on `side`'s edge `edge` at `t`
    /// too, and on the faces that edge bounds that it was not on.
    fn add_edge(&mut self, i: usize, side: Side, edge: EdgeId, t: f64) {
        let k = usize::from(side == Side::B);
        let (Some(faces), Some(edges), Some((_, of_edge))) = (
            self.faces.get_mut(k),
            self.edges.get_mut(k),
            self.bounds.get(k),
        ) else {
            return;
        };
        edges.entry(edge).or_default().push((t, i));
        for &f in of_edge.get(&edge).into_iter().flatten() {
            let held = faces.entry(f).or_default();
            if held.binary_search(&i).is_err() {
                let at = held.partition_point(|&x| x < i);
                held.insert(at, i);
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

    /// Whether an edge of the other side's `wall` crosses `face`, of `side`, off all of that side's
    /// edges. A unit for each edge that crosses the face, and for each wall it bounds, before it is
    /// read; the first found ends it.
    ///
    /// # Errors
    ///
    /// The budget spent or a stop asked.
    fn crossed_by(
        &self,
        (side, face): (Side, FaceId),
        wall: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let k = usize::from(side == Side::B);
        let edges = self.inside.get(k).and_then(|m| m.get(&face));
        let Some((_, of_edge)) = self.bounds.get(1 - k) else {
            return Ok(false);
        };
        for e in edges.into_iter().flatten() {
            stop.check()?;
            budget.charge(1).map_err(BooleanError::of_budget)?;
            for f in of_edge.get(e).into_iter().flatten() {
                budget.charge(1).map_err(BooleanError::of_budget)?;
                if *f == wall {
                    return Ok(true);
                }
            }
        }
        Ok(false)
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

/// What the samples of a piece that decide nothing leave: the face one was near the boundary of, with
/// no edge within coincidence, and the edges every boundary sample was within coincidence of.
type Sampled<'f> = (Option<Of<'f>>, Option<Along>);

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

/// Where `p` (on an entity of accuracy `acc` of the other side) lies against `of`. An edge
/// placed by a sampled foot is recorded as owed ([`Index::feet`]).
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
    let mut owed = Vec::new();
    let place = place_owing(ops, ix, of, p, acc, want, &mut owed, budget, stop);
    ix.feet
        .lock()
        .unwrap_or_else(PoisonError::into_inner)
        .extend(owed);
    place
}

/// [`place`], with each edge placed by a sampled foot pushed to `owed` instead of recorded:
/// for a caller that records them only where it acts on the place.
#[allow(clippy::too_many_arguments)]
fn place_owing(
    ops: Operands<'_>,
    ix: &Index,
    of: Of<'_>,
    p: Point3,
    acc: Option<Accuracy>,
    want: Want<'_>,
    owed: &mut Vec<(Side, EdgeId)>,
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
                        owed.push((of.side, e));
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

/// PF3269: the boundary edges of the ruled face `of` (a cylinder's or a cone's) that a
/// section's sample `p`, placed inside it by the uv test, lies on all the same, each with the
/// height that places it there: the edge's foot on the ruling through `p` (the stretch
/// between them a straight line on the face's surface), where that stretch lies within the
/// edge's coincidence of the pair's other face, a plane. A height over a plane is affine
/// along a line, so the stretch's largest is at an end: the foot's, `p`'s (on the plane, at
/// rounding), with rounding. The face and the plane are then one place from `p` to the edge,
/// and the crossing at `p` is the edge's place, as the edge's own stage-2 span reads it on
/// the plane (where it lies): the lens between them is classed by its depth past the plane,
/// not by its lean (the coordinator's 12-12 dip rulings, [`dip_depth`]). A pin cap tilted
/// `1e-4`, its centre `3e-6` into a block's bottom: the cap's rim stands `9.99999998833e-6`
/// over the block's face at its highest, within the coincidence, but the face's section of
/// the wall `1.0000000038e-5` from it along the leaning wall, past it, so the section was
/// kept as a closed curve `7e-10` beside the rim's lying piece on the block's face, two loops
/// no loop test tells apart (`LoopSense`, `Trace`); read on the rim, the common part is the
/// lens the guard removes, as at `2.9e-6`. `None` for any other pair, a sample past every
/// edge's reach along its ruling, or a NURBS edge's foot (a sampled one).
///
/// Its work is nothing unless the pair is a ruled face and a plane and some boundary edge's
/// box lies within the reach of `p`; then one foot per such edge.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn ruled_to_rim(
    ops: Operands<'_>,
    ix: &Index,
    of: Of<'_>,
    faces: &[Of<'_>],
    p: Point3,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<(EdgeId, f64)>>, BooleanError> {
    let Some(Surface::Plane(plane)) = faces
        .iter()
        .find(|o| o.side != of.side)
        .map(|o| o.face.surface())
    else {
        return Ok(None);
    };
    let ruling = match of.face.surface() {
        Surface::Cylinder(c) => c.frame().z().as_vec(),
        Surface::Cone(c) => p - c.pole().point,
        _ => return Ok(None),
    };
    let Some(ruling) = ruling.normalized() else {
        return Ok(None);
    };
    let k = usize::from(of.side == Side::B);
    let Some(rim) = ix.rims.get(k).and_then(|m| m.get(&of.face.id())) else {
        return Ok(None);
    };
    let (o, n) = (plane.frame().origin(), plane.frame().z().as_vec());
    let rounding = scx_num::tol::rounding_of_copies(ops.size()).mm();
    let height = |x: Point3| (x - o).dot(n).abs();
    let body = ops.of(of.side);
    // The rims lying whole within the coincidence of the plane (a rim lying on it), read
    // exactly and before any foot: where a rim crosses the plane, the wall's section parts
    // from it at the crossings and is read as it runs (a frustum's rim dipping `1e-6` under a
    // top, PF3458).
    let lying: Vec<_> = rim
        .near(ops, p, acc)
        .into_iter()
        .filter_map(|(e, reach)| {
            let ed = body.edge(e)?;
            crate::guard::plane_heights(o, n, None, std::iter::once(Some(ed.shape())))
                .is_some_and(|h| h.lo.abs().max(h.hi.abs()) + h.rounding() <= reach)
                .then_some((e, ed, reach))
        })
        .collect();
    if lying.is_empty() {
        return Ok(None);
    }
    // The sample's foot on the face's surface: a section's curve may stand off it by its
    // `near` (a circle standing for a leaning wall's ellipse).
    let (_, q, off) = surface_foot(of.face, of.side, p, budget, stop)?;
    let mut on = Vec::new();
    for (e, ed, reach) in lying {
        let Some(foot) = edge_foot(ed, of.side, q, reach, budget, stop)? else {
            continue;
        };
        if foot.owed.is_some() || (foot.point - q).cross(ruling.as_vec()).length() > rounding {
            continue;
        }
        let within = height(q).max(height(foot.point)) + rounding;
        if within <= reach {
            on.push((e, within + off));
        }
    }
    Ok((!on.is_empty()).then_some(on))
}

/// Whether the stretch of the edge `e` of `side` between the points `ends` of a section's
/// piece (`curve` over `t`) is proved to leave the other side's face's surface: past the
/// edge's reach of it, each end's held gap ([`held_gap`]) given only to the stretch next to
/// that end ([`window_within`], as a window between two crossings is read). The stretch is the
/// edge's piece between the ends' feet that holds the foot of the piece's middle (the way
/// round a closed edge). `false` where a foot is missing or owed, or the search leaves the gap
/// undecided: the samples' reading then stands, owed as before ([`RunProof::Unproved`]).
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn stretch_leaves(
    ops: Operands<'_>,
    faces: &[Of<'_>],
    side: Side,
    e: EdgeId,
    curve: &Curve,
    t: Extent1d,
    ends: [&Point; 2],
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(ed) = ops.of(side).edge(e) else {
        return Ok(false);
    };
    let reach = ops.coincidence(recorded(ed.accuracy()), acc);
    let (Some((over, gaps)), Some(other), EdgeShape::Curve { curve: edge, .. }) = (
        stretch_between(ops, side, e, curve, t, ends, reach, budget, stop)?,
        faces.iter().find(|o| o.side != side),
        ed.shape(),
    ) else {
        return Ok(false);
    };
    match window_within(edge, over, gaps, other.face.surface(), reach, budget, stop) {
        Ok(within) => Ok(!within),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(BooleanError::Cancelled),
        Err(_) => Ok(false),
    }
}

/// The stretch of the edge `e` of `side` between the feet of a piece's `ends` that holds the foot of its
/// middle (the way round a closed edge), and what is held at the stretch's two ends ([`held_gap`]). `None` where a
/// foot is missing within `reach`, or owed.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn stretch_between(
    ops: Operands<'_>,
    side: Side,
    e: EdgeId,
    curve: &Curve,
    t: Extent1d,
    ends: [&Point; 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Extent1d, [f64; 2])>, BooleanError> {
    let Some(ed) = ops.of(side).edge(e) else {
        return Ok(None);
    };
    let EdgeShape::Curve {
        curve: edge,
        interval,
    } = ed.shape()
    else {
        return Ok(None);
    };
    let mut at = [0.0; 3];
    for (slot, p) in at
        .iter_mut()
        .zip([ends[0].at, ends[1].at, curve.point(t.mid())])
    {
        match edge_foot_by_span(ed, side, p, reach, budget, stop)? {
            Some(f) if f.owed.is_none() => *slot = f.t,
            _ => return Ok(None),
        }
    }
    let [t0, t1, tm] = at;
    let gaps = [held_gap(ops, ends[0]), held_gap(ops, ends[1])];
    let (lo, hi) = (t0.min(t1), t0.max(t1));
    let (over, gaps) = if (lo..=hi).contains(&tm) {
        (
            Extent1d::new(lo, hi),
            if t0 <= t1 { gaps } else { [gaps[1], gaps[0]] },
        )
    } else if let Some(period) = edge.domain().period()
        && (interval.length() - period).abs() <= f64::EPSILON * period
    {
        // round the closed edge's seam: from the larger foot on to the smaller a turn later
        (
            Extent1d::new(hi, lo + period),
            if t0 <= t1 { [gaps[1], gaps[0]] } else { gaps },
        )
    } else {
        return Ok(None);
    };
    Ok(over.map(|over| (over, gaps)))
}

/// PF12366: the edge of one of the pair's faces that a section's kept piece is, though the piece as
/// it was traced stands past the reach of it by less than its own error `off`.
///
/// Where a wall comes back to touch the plane of a cap, the wall's section with the capped wall leaves the
/// cap's rim as slowly as the wall leaves the plane: by `d^2 / 2r` at `d` from the touch. Up to a merged point
/// that stands less than the coincidence from the rim the two are one place, and the rim's stretch is imprinted on the wall
/// ([`crossing_runs`]). A curve in closed form says so itself: [`judge`] reads it along the rim. A traced one
/// is known to its error alone. Read as if it had none it stood a hair past the reach at the far end of that stretch
/// (9.8e-6 off the rim, traced 2.3e-6 farther) and was kept beside the rim: one place twice, which no walk round
/// the face can order.
///
/// So the edge decides, which is known better, but only where the crossing itself is proved to go with it: both
/// ends of the piece are merged points on it, the piece is proved within the reach and `off` of the stretch between them,
/// and the walls' crossing met on connected parts of the lines through the stretch, in the tube about it, is one
/// curve within the reach of the edge, with which the piece goes ([`follows_rim`]), the edge's own distance from its
/// face taken off ([`off_own_face`]). Of any other crossing in the tube nothing is said. That the edge lies near the
/// other wall would not do: at a shallow crossing the walls cross far from an edge both all but hold.
///
/// Only where a sample of the piece does stand past the reach: a piece within it was kept for another reason
/// ([`judge`]: walls that cross there), which stands. And never a seam, which is no rim: a section beside one that
/// passes it is read by rules of its own ([`passes_seam`], [`crate::contact::Apart`]).
// perf: nothing for a curve with no error of its own; else a unit an edge of the two faces and a place its two ends are
// held on, for an edge that holds both
// ends up to seven feet, and where one is past the reach three more, a curve-curve gap search and `follows_rim`.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn along_a_lying_edge(
    ops: Operands<'_>,
    of: &[Of<'_>; 2],
    curve: &Curve,
    t: Extent1d,
    ends: [&Point; 2],
    (off, traced): (f64, bool),
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Side, EdgeId)>, BooleanError> {
    if off.is_nan() || off <= 0.0 || core::ptr::eq(ends[0], ends[1]) {
        return Ok(None);
    }
    for (o, other) in [(&of[0], &of[1]), (&of[1], &of[0])] {
        let mut held = [HeldAt::default(), HeldAt::default()];
        for (h, q) in held.iter_mut().zip(ends) {
            *h = HeldAt::of(q, o.side, budget, stop)?;
        }
        let mut asked = BTreeSet::new();
        for u in o.face.uses() {
            stop.check()?;
            budget.charge(1)?;
            let ed = u.edge();
            let e = ed.id();
            if !held.iter().all(|h| h.on(ed))
                || !asked.insert(e)
                || rim_touch::seam_of(ed).is_some()
            {
                continue;
            }
            let reach = ops.coincidence(recorded(ed.accuracy()), acc);
            let mut past = false;
            for f in fractions() {
                let p = curve.point(t.min() + f * t.length());
                let foot = edge_foot_by_span(ed, o.side, p, reach + off, budget, stop)?;
                past = foot.is_some_and(|x| x.distance > reach);
                if past {
                    break;
                }
            }
            if !past {
                continue;
            }
            let (Some((over, _)), EdgeShape::Curve { curve: edge, .. }) = (
                stretch_between(ops, o.side, e, curve, t, ends, reach + off, budget, stop)?,
                ed.shape(),
            ) else {
                continue;
            };
            let within = reach + off;
            match scx_surface::curve_curve_gap(
                curve,
                &t,
                edge,
                &over,
                Aim::near(within),
                budget,
                stop,
            ) {
                Ok(gap) if gap.exceeds(within) == Some(false) => {}
                // not proved beside it: the piece stands as it was traced
                Ok(_) => continue,
                Err(x) => {
                    crate::returning::unproved(&x)?;
                    continue;
                }
            }
            let Some(slack) = off_own_face(u) else {
                continue;
            };
            let walls = [o, other].map(|o| o.face.surface());
            if follows_rim((edge, over), walls, (reach, off, slack), budget, stop)?
                || (traced
                    && !walls.iter().all(|s| crate::rim_section::reads(s))
                    && crosses_steeply((edge, over), [o, other], reach, budget, stop)?)
            {
                return Ok(Some((o.side, e)));
            }
        }
    }
    Ok(None)
}

/// The sampled arm of [`along_a_lying_edge`], for a piece whose trace is itself known by samples alone
/// (its record owes the proof) and a wall [`follows_rim`] has no closed distance of: whether at the
/// samples of the rim's stretch `over` the other wall is within `reach` and stands at 30 degrees or more to
/// the rim's own. Nothing is said between the samples; the run is owed.
// perf: two surface feet a sample, seven samples.
fn crosses_steeply(
    (rim, over): (&Curve, Extent1d),
    of: [&Of<'_>; 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for f in fractions() {
        let q = rim.point(over.min() + f * over.length());
        let mut normals = [Vec3::ZERO; 2];
        for (n, o) in normals.iter_mut().zip(of) {
            stop.check()?;
            let (uv, _, far) = surface_foot(o.face, o.side, q, budget, stop)?;
            let normal = o.face.surface().normal(uv, [Approach::Above; 2]);
            let Some(u) = normal.filter(|_| far <= reach) else {
                return Ok(false);
            };
            *n = u.as_vec();
        }
        if normals[0].cross(normals[1]).length() < 0.5 {
            return Ok(false);
        }
    }
    Ok(true)
}

/// How far the edge of the use `u` is proved to stand off the use's own face: the use's bound, not the edge's
/// accuracy, which says nothing of it (review 1405T). 0 without a bound, by which the writer promises
/// that the image lifts onto the edge to rounding ([`scx_brep::EdgeUse::bound`]). `None` for a bound that is
/// not proved.
fn off_own_face(u: Use<'_>) -> Option<f64> {
    match u.bound() {
        None => Some(0.0),
        Some(r) => match r.basis {
            Basis::Certified(c) => Some(r.acc.length().mm().max(c.bound.mm())),
            Basis::Measured
            | Basis::Unproven(_)
            | Basis::Stated
            | Basis::Sampled { .. }
            | Basis::Deferred { .. }
            | Basis::Decided { .. }
            | Basis::Several(_) => None,
        },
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
    /// A section's piece `line_on_line` holds on this straight edge of a face of this side at
    /// both ends, inside the other faces, that leaves the edge's line from the end held on it
    /// ([`turns_off`], PF4202); the bool is whether the end off the line is the piece's
    /// larger. The section decides it ([`settle_turns`]): where it carries on past that end
    /// into a kept piece that leaves the edge's zone, kept on the face's side of the edge and
    /// dropped off it; else read along the edge.
    Turns(Side, EdgeId, bool),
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
/// `from` is what `curve` is a stretch of where it is a screw wall's row ([`Source`]), and `flats`
/// the planes the two faces were read as where `curve` is their crossing ([`Flats`]).
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn judge(
    ops: Operands<'_>,
    ix: &Index,
    faces: &[Of<'_>],
    curve: &Curve,
    t: Extent1d,
    ends: [Option<&Point>; 2],
    read: Option<f64>,
    (from, flats): (Option<Source<'_>>, Option<&Flats>),
    (acc, by_place): (Option<Accuracy>, Option<&ByPlace>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Verdict, BooleanError> {
    // The accuracy a point of the piece is read at: `acc`, or where `by_place` is given, the
    // face's accuracy where the point is (PF4244).
    let acc_at = |p: Point3| by_place.map_or(acc, |b| b.worst_at(ops, p));
    if let Some((i, side, e)) =
        line_on_line(ops, faces, curve, ends).or_else(|| ring_on_ring(ops, faces, curve, t, ends))
    {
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
                ops,
                ix,
                &others,
                curve,
                t,
                ends,
                read,
                (from, flats),
                (acc, by_place),
                budget,
                stop,
            )? {
                Verdict::Drop => Verdict::Drop,
                // PF4202: a section's piece inside the other face that turns off `e`: the
                // section decides whether it is `e` ([`settle_turns`]).
                Verdict::Keep if read.is_none() => others
                    .iter()
                    .filter(|o| o.side != side)
                    .find_map(|o| turns_off(ops, side, e, o.face, curve, t))
                    .map_or(Verdict::Along(side, e), |far| Verdict::Turns(side, e, far)),
                Verdict::Keep | Verdict::Along(..) | Verdict::Beside(..) | Verdict::Turns(..) => {
                    Verdict::Along(side, e)
                }
            },
        );
    }
    let (near, along) = match sample_faces(ops, ix, faces, curve, t, read, acc_at, budget, stop)? {
        ControlFlow::Continue(read) => read,
        ControlFlow::Break(v) => return Ok(v),
    };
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
            // PF6253: a slice of a wall that crosses the wall `nearest` bounds does not run along
            // it: no cut lies inside the piece, so the uv of its middle decides it (`across`).
            let mut off = walls_cross(ops, ix, faces, from, (side, nearest), both(nearest));
            let one_point = matches!(ends, [Some(p), Some(q)] if core::ptr::eq(p, q));
            for (end, at) in [t.min(), t.max()].into_iter().zip(ends) {
                if off {
                    break;
                }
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
                let pole = match at {
                    Some(q) => pole_off_edge(ops, q, (side, nearest), budget, stop)?,
                    None => false,
                };
                if pole || !on_rim(ops, ix, side, nearest, on, acc_at(on), budget, stop)? {
                    if at.is_none()
                        && let Some(read) = read
                        && let Some(of) = faces.iter().find(|o| o.side == side)
                        && left_at_rim(
                            ops,
                            ix,
                            *of,
                            nearest,
                            curve,
                            t,
                            (end, ends.iter().any(Option::is_some)),
                            read,
                            acc_at(curve.point(end)),
                            budget,
                            stop,
                        )?
                    {
                        continue;
                    }
                    if let Some(v) = settled(ops, ix, faces, p, acc_at(p), budget, stop)? {
                        return Ok(v);
                    }
                    off = true;
                }
            }
            // An end neither held on the edge nor within coincidence of it: the piece does not
            // run along it (the pin's `curve_piece_runs_along_edge`, `PF1109`), whatever another
            // edge holds; `across` decides it.
            let (side, nearest) = if off {
                match across(
                    ops,
                    ix,
                    faces,
                    curve,
                    t,
                    ends,
                    (acc, from, flats),
                    budget,
                    stop,
                )? {
                    Verdict::Along(s, e) => (s, e),
                    v => return Ok(v),
                }
            } else {
                (side, nearest)
            };
            // PF8672: a section's piece between the two crossings of a ball's or a ring's seam with a
            // plane is not that seam: the two are farther apart than the coincidence, by
            // less than the section's own accuracy where the crossings are only just told.
            if read.is_none()
                && let [Some(p), Some(q)] = ends
                && passes_seam(ops, faces, (side, nearest), [p, q])
            {
                return Ok(Verdict::Keep);
            }
            // The samples stop at eighths of the piece. Where the piece and the edge are a circle
            // and a line, or two circles, a point where the piece may bulge off the edge is one sample more,
            // placed as they are: a boss's foot circle over a block's edge by a hair more than
            // the coincidence, split by its seam vertex beside the overhang's top, was within
            // the reach at every eighth and past it between two of them. The run proof below
            // allows what the merge holds the seam vertex off by, so the sliver, a face for a
            // seam anywhere else, was dropped onto the edge (PF4810). The point only adds a
            // sample: the run proof is still what holds a piece along the edge.
            // perf: one closed-form point and its place per face, only for a circle's piece along
            // a line, a line's along a circle, or a circle's along another in a parallel plane.
            if let Some(p) = bulge_candidate(ops, side, nearest, curve, t, budget, stop)? {
                // Whether it is inside every face of `side`, and the faces of the other side whose
                // boundary it is on.
                let (mut inside, mut own_inside) = (true, true);
                let mut on_other: Vec<Of<'_>> = Vec::new();
                for of in faces {
                    let at = on_face(*of, p, read, budget, stop)?;
                    let acc = acc_at(at);
                    let placed = match place(ops, ix, *of, at, acc, Want::First, budget, stop)? {
                        Place::Inside if read.is_none() => {
                            ruled_to_rim(ops, ix, *of, faces, at, acc, budget, stop)?
                                .map_or(Place::Inside, Place::Boundary)
                        }
                        placed => placed,
                    };
                    match placed {
                        Place::Outside => return Ok(Verdict::Drop),
                        Place::Inside => {}
                        Place::Boundary(_) if of.side != side => {
                            inside = false;
                            on_other.push(*of);
                        }
                        Place::Boundary(_) | Place::Near => {
                            inside = false;
                            own_inside = own_inside && of.side != side;
                        }
                    }
                }
                if inside {
                    return Ok(Verdict::Keep);
                }
                // Inside `side`'s face there, on the other face's boundary: the piece has left `nearest`,
                // and that boundary is the edge it may run along (PF12533: the lower cap's section with
                // the upper bar's wall is the upper rim, however near the lower one its eighths are; kept
                // beside the lower rim it cut the cap a second time where the upper rim does).
                // Of two circles only: there the point is on the line of their centres, not just one more place.
                let circles = matches!(curve, Curve::Circle(_))
                    && matches!(
                        ops.of(side).edge(nearest).map(Edge::shape),
                        Some(EdgeShape::Curve {
                            curve: Curve::Circle(_),
                            ..
                        })
                    );
                if circles && own_inside && !on_other.is_empty() && on_other.len() < faces.len() {
                    return judge(
                        ops,
                        ix,
                        &on_other,
                        curve,
                        t,
                        ends,
                        read,
                        (from, flats),
                        (acc, by_place),
                        budget,
                        stop,
                    );
                }
            }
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
                None => runs_along(
                    ops, &ix.arcs, side, nearest, curve, t, ends, from, acc, ix.proofs, budget,
                    stop,
                )?,
            };
            // A piece proved to leave the edge, of a pair with a face of the other side: where
            // it stands is decided once every pair's coincidence is known (PF2911). It owes
            // nothing yet; it owes the run's proof only where it is placed along the edge.
            if proof == RunProof::Apart && faces.iter().any(|o| o.side != side) {
                return Ok(Verdict::Beside(side, nearest));
            }
            // PF3832: a section's piece (`read` none) whose samples alone put it along the
            // edge is the edge's place only where the edge's stretch between the piece's ends
            // lies on the other side's face. The samples stop at eighths of the piece and may
            // all fall where the edge is within the reach while it stands past it between them:
            // a pin's cap tilted 1e-4 into a block's bottom, its rim's top 1.01e-5 into the
            // block between two samples, the wall's section with the block's face read along
            // the rim, so the wall's sliver under the rim was dropped and the rim, past the
            // reach of the face, bounded the face's piece (a pcurve it cannot write,
            // `OffSurface`). Where the stretch is proved to leave the face the piece is kept as
            // it runs, as where a sample leaves it (the rim's top a hair higher). The midpoint
            // the pin classifies by puts it on the edge: truth over pin.
            // perf: one curve-surface gap search, only for a section's piece the run's
            // certificate left unproved with both ends at points.
            if proof == RunProof::Unproved
                && read.is_none()
                && let [Some(p), Some(q)] = ends
                && stretch_leaves(
                    ops,
                    faces,
                    side,
                    nearest,
                    curve,
                    t,
                    [p, q],
                    acc,
                    budget,
                    stop,
                )?
            {
                return Ok(Verdict::Keep);
            }
            let owing = match proof {
                RunProof::Proved => None,
                RunProof::Coincided(mark) => {
                    ix.coincided
                        .lock()
                        .unwrap_or_else(PoisonError::into_inner)
                        .insert((side, nearest), mark.site().basis());
                    None
                }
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

/// [`judge`] by the samples of the piece, each placed against `faces`: the verdict where one sample
/// decides it, inside every face or outside one. Else the face a sample was near the boundary of,
/// with no edge within coincidence, and the edges every boundary sample was within coincidence of.
/// `acc_at` is the accuracy a point of the piece is read at.
///
/// # Errors
///
/// [`place`]'s, and the stop flag's.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn sample_faces<'f>(
    ops: Operands<'_>,
    ix: &Index,
    faces: &[Of<'f>],
    curve: &Curve,
    t: Extent1d,
    read: Option<f64>,
    acc_at: impl Fn(Point3) -> Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ControlFlow<Verdict, Sampled<'f>>, BooleanError> {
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
            // PF3269: a section's sample the uv test places inside a ruled face, past the
            // reach of its rim, is on the rim where the face's stretch between them lies within
            // the coincidence of the pair's plane ([`ruled_to_rim`]).
            let acc = acc_at(at);
            let placed = match place(ops, ix, *of, at, acc, want, budget, stop)? {
                Place::Inside if read.is_none() => {
                    ruled_to_rim(ops, ix, *of, faces, at, acc, budget, stop)?
                        .map_or(Place::Inside, Place::Boundary)
                }
                placed => placed,
            };
            match placed {
                Place::Inside => {}
                Place::Outside => return Ok(ControlFlow::Break(Verdict::Drop)),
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
            return Ok(ControlFlow::Break(v));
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
    Ok(ControlFlow::Continue((near, along)))
}

/// One more point within the piece of `curve` over `t` to place, where it and `side`'s edge `e`
/// are a circle and a line, or two circles: on a circle, the farther from the line of the two points whose
/// radius is square to it; on a line, the foot of the circle's centre. Where the two are
/// coplanar that is where the piece bulges furthest off the untrimmed other. For a skew line,
/// or an edge the point lies past the end of, the farthest point may be elsewhere: this is a
/// candidate to sample, not an extremum, and bounds nothing. `None` for other kinds, a
/// circle whose plane the line is square to, and a point at or past the piece's ends, which
/// the caller has read.
///
/// Of two circles in parallel planes ([`circle_bulge`]) it is where their centres' line meets the
/// piece's: the rims of two bars end to end, 1.006e-5 off one axis, are past the coincidence over 13
/// degrees alone, and a piece whose eighths stood either side of them was read along the other rim
/// (PF12533).
fn bulge_candidate(
    ops: Operands<'_>,
    side: Side,
    e: EdgeId,
    curve: &Curve,
    t: Extent1d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, BooleanError> {
    let Some(EdgeShape::Curve { curve: edge, .. }) = ops.of(side).edge(e).map(Edge::shape) else {
        return Ok(None);
    };
    if let (Curve::Circle(piece), Curve::Circle(other)) = (curve, edge) {
        let Some((candidates, off)) = circle_bulge(piece, other) else {
            return Ok(None);
        };
        return farthest_inside(curve, t, candidates.map(Some), off, budget, stop)
            .map_err(|err| curve_failed(err, e, side));
    }
    let ((Curve::Circle(circle), Curve::Line(line)) | (Curve::Line(line), Curve::Circle(circle))) =
        (curve, edge)
    else {
        return Ok(None);
    };
    let Some(along) = line.direction().normalized() else {
        return Ok(None);
    };
    let centre = circle.frame().origin();
    let to_centre = centre - line.origin();
    let foot = line.origin() + along.as_vec() * to_centre.dot(along.as_vec());
    let candidates = if matches!(curve, Curve::Line(_)) {
        [Some(foot), None]
    } else {
        let Some(out) = along
            .as_vec()
            .cross(circle.frame().z().as_vec())
            .normalized()
        else {
            return Ok(None);
        };
        let reach = out.as_vec() * circle.radius().mm();
        [Some(centre + reach), Some(centre - reach)]
    };
    let off = |p: Point3| (p - line.origin()).cross(along.as_vec()).length();
    farthest_inside(curve, t, candidates, off, budget, stop)
        .map_err(|err| curve_failed(err, e, side))
}

/// Where the circle `piece` stands farthest inside and farthest outside the circle `other`, and how far
/// a point stands off the whole of `other`, measured in its own frame. In parallel planes the gap runs
/// steadily from the one place to the other, so an arc is farthest off at one of them or at an end. With
/// a lean `other` is an ellipse seen along `piece`'s axis, and the two are places to ask only: how far off
/// they stand is true, that no place is farther is not said. `None` for circles whose planes lean by more than
/// [`PARALLEL_ANGLE_RAD`], for two on one axis, and where the planes part by more, with their lean, than the
/// centres do in them: the centres' line then says nothing of the gap (a cap a hair over a face, its rim
/// against the face's section with its wall: `near_touch_tilt`).
fn circle_bulge(
    piece: &scx_curve::Circle,
    other: &scx_curve::Circle,
) -> Option<([Point3; 2], impl Fn(Point3) -> f64)> {
    let (c, z) = (piece.frame().origin(), piece.frame().z().as_vec());
    let lean = z.cross(other.frame().z().as_vec()).length();
    if lean > PARALLEL_ANGLE_RAD {
        return None;
    }
    let between = c - other.frame().origin();
    let across = between - z * between.dot(z);
    if between.dot(z).abs() + lean * other.radius().mm() >= across.length() {
        return None;
    }
    let out = across.normalized()?.as_vec() * piece.radius().mm();
    let (o, axis, r) = (
        other.frame().origin(),
        other.frame().z().as_vec(),
        other.radius().mm(),
    );
    let off = move |p: Point3| {
        let arm = p - o;
        fmath::hypot(arm.cross(axis).length() - r, arm.dot(axis))
    };
    Some(([c + out, c - out], off))
}

/// How far off the whole circle `other` the arc `piece` over `t` stands at the farther of [`circle_bulge`]'s
/// places between its ends; `None` where neither is between them, or the circles have no such place. Past
/// the reach there, the arc does not run along `other`; within it, nothing is said of the rest.
///
/// # Errors
///
/// The drops' ([`Curve::invert_within`]).
pub(crate) fn widest_bulge(
    piece: &scx_curve::Circle,
    other: &scx_curve::Circle,
    (curve, t): (&Curve, Extent1d),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, CurveError> {
    let Some((candidates, off)) = circle_bulge(piece, other) else {
        return Ok(None);
    };
    let far = farthest_inside(curve, t, candidates.map(Some), &off, budget, stop)?;
    Ok(far.map(off))
}

/// The one of `candidates` farthest `off` whose foot on `curve` is inside `t`, as that foot.
fn farthest_inside(
    curve: &Curve,
    t: Extent1d,
    candidates: [Option<Point3>; 2],
    off: impl Fn(Point3) -> f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, CurveError> {
    let mut far: Option<Point3> = None;
    for p in candidates.into_iter().flatten() {
        let at = curve.invert_within(p, Some(&t), budget, stop)?.foot().at;
        if at <= t.min() || t.max() <= at {
            continue;
        }
        let q = curve.point(at);
        if far.is_none_or(|f| off(q) > off(f)) {
            far = Some(q);
        }
    }
    Ok(far)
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

/// A round piece whose ends are at points the merge holds on one round edge `e` of one of its
/// faces, a cone's rim, runs along `e`, with no sampling, where every point of it is within the merge's own
/// hold of the ends of a point of `e` ([`line_on_line`] for circles, PF8382: a cone's rim beside
/// the rim of the cone it is one place with, up to `sqrt(2)` of the resolution across the flat
/// face both end at, where the strip of wall between the rims is under it). A curve may bow away
/// between its ends, so its whole distance is bounded: two circles are within [`circles_apart`]
/// of each other along the map that takes each point of the piece to its foot on `e`'s circle
/// ([`foot_map_monotone`]). `e` holds all those feet where it goes round its whole circle, or
/// where the piece's, from one end's to the other's, lie in its interval.
fn ring_on_ring(
    ops: Operands<'_>,
    faces: &[Of<'_>],
    curve: &Curve,
    t: Extent1d,
    ends: [Option<&Point>; 2],
) -> Option<(usize, Side, EdgeId)> {
    let (Curve::Circle(a), [Some(p), Some(q)]) = (curve, ends) else {
        return None;
    };
    let hold = [(p, t.min()), (q, t.max())]
        .map(|(m, at)| m.gap + a.point(at).distance(m.at))
        .into_iter()
        .fold(0.0, f64::max);
    faces.iter().enumerate().find_map(|(i, of)| {
        of.face
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .map(Use::edge)
            .find(|e| {
                let EdgeShape::Curve {
                    curve: Curve::Circle(b),
                    interval,
                } = e.shape()
                else {
                    return false;
                };
                // A cone's rim: only there are ends held past the reach by the strip between rims.
                let body = ops.of(of.side);
                e.fins()
                    .filter_map(|fin| body.face(fin.face))
                    .any(|f| matches!(f.surface(), Surface::Cone(_)))
                    && held_on(ops, p, of.side, e.id())
                    && held_on(ops, q, of.side, e.id())
                    && foot_map_monotone(a, b)
                    && circles_apart(a, b) <= hold
                    && holds_feet(a, t, b, *interval, hold)
            })
            .map(|e| (i, of.side, e.id()))
    })
}

/// Whether the edge of the circle `b` over `interval` holds the feet of the arc of `a` over `t`,
/// each end's to within `hold` along it: it goes round the whole circle, or it holds the foot of
/// the arc's start and what the arc turns from there. The circles are within `hold` of each other.
fn holds_feet(
    a: &scx_curve::Circle,
    t: Extent1d,
    b: &scx_curve::Circle,
    interval: Extent1d,
    hold: f64,
) -> bool {
    let slack = 2.0 * hold / b.radius().mm();
    if interval.length() + slack >= TAU {
        return true;
    }
    let along = a.frame().z().dot(*b.frame().z()) * a.sense().sign() * b.sense().sign();
    // The feet as `b`'s parameter climbs: from the arc's start, or from its end where they run
    // against each other.
    let from = if along > 0.0 { t.min() } else { t.max() };
    let foot = b.invert(a.point(from), None).into_foot().at;
    // The turn of it counted from a slack before the interval's start.
    let start = (foot - interval.min() + slack).rem_euclid(TAU) - slack;
    start + t.length() <= interval.length() + slack
}

/// A weld's kept piece read along a straight edge of a plane face of the pair by its feet
/// (PF4075): the weld's curve stands `gap` off both faces by construction (the crossing of
/// the two moved surfaces, `weld`), so its place on a face is its foot there, as a stage-2
/// span's is ([`on_face`]). Where every foot is within the edge's coincidence
/// ([`crate::foot_along::plane_foot_along`], in closed form), the strip of the face between
/// the piece and the edge is thinner than the resolution: the piece runs along the edge, as
/// the moved ball's arc across a block's side face beside the edge it crosses does. Else
/// kept.
// perf: added work (PF4075): per kept piece of a weld's curve (a few per weld), one closed
// form per straight edge of each plane face of the pair.
fn weld_foot_along(
    ops: Operands<'_>,
    faces: &[Of<'_>],
    curve: &Curve,
    t: Extent1d,
    acc: Option<Accuracy>,
) -> Verdict {
    faces
        .iter()
        .find_map(|of| {
            let Surface::Plane(plane) = of.face.surface() else {
                return None;
            };
            of.face
                .loops()
                .flat_map(scx_brep::Loop::uses)
                .map(Use::edge)
                .find(|ed| {
                    let EdgeShape::Curve {
                        curve: edge,
                        interval,
                    } = ed.shape()
                    else {
                        return false;
                    };
                    let reach = ops.coincidence(recorded(ed.accuracy()), acc);
                    edge.as_line().is_some_and(|line| {
                        crate::foot_along::plane_foot_along(
                            plane, curve, t, &line, *interval, reach,
                        ) == Some(true)
                    })
                })
                .map(|ed| Verdict::Along(of.side, ed.id()))
        })
        .unwrap_or(Verdict::Keep)
}

/// The straight edge of the plane face `of` that a weld curve's point `p` stands beside by
/// its foot within the edge's coincidence (PF4075, as [`weld_foot_along`] reads a piece),
/// as a place on it. `None` where there is none.
fn weld_point_along(ops: Operands<'_>, of: Of<'_>, p: Point3, acc: Option<Accuracy>) -> Option<On> {
    let Surface::Plane(plane) = of.face.surface() else {
        return None;
    };
    of.face
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .map(Use::edge)
        .find_map(|ed| {
            let EdgeShape::Curve {
                curve: edge,
                interval,
            } = ed.shape()
            else {
                return None;
            };
            let reach = ops.coincidence(recorded(ed.accuracy()), acc);
            let t =
                crate::foot_along::plane_point_along(plane, p, &edge.as_line()?, *interval, reach)?;
            Some(On::Edge { edge: ed.id(), t })
        })
}

/// Puts on the edge a weld across an edge crosses (PF4075, [`crate::weld::Beside`]) each
/// merged point inside the neighbour plane's face within the band's reach whose foot there
/// is within the coincidence of a straight edge of the face ([`weld_point_along`]): the
/// ball's seam crossing the neighbour a hair under the edge. The weld's half there runs
/// along the edge by its feet ([`weld_foot_along`]), so its crossing of the seam is that
/// point, which the edge must hold to be cut there with the seam.
// perf: added work (PF4075): only where a weld crosses an edge, per merged point one distance
// and, within the band, one closed form per straight edge of the neighbour's face.
fn hold_on_beside_edges(ops: Operands<'_>, points: &mut [Point], welds: &[crate::weld::Weld]) {
    for w in welds {
        let Some(beside) = &w.beside else {
            continue;
        };
        for (k, side) in Side::BOTH.into_iter().enumerate() {
            let Some(id) = beside.faces.get(k).copied() else {
                continue;
            };
            let Some(face) = ops.of(side).face(id) else {
                continue;
            };
            if !matches!(face.surface(), Surface::Plane(_)) {
                continue;
            }
            let of = Of { side, face };
            let within = w.radius + w.off[0].max(w.off[1]) + w.rounding;
            for p in points.iter_mut() {
                if p.at.distance(w.at) > within {
                    continue;
                }
                let Some(on) = p.on.get_mut(k) else {
                    continue;
                };
                if !matches!(on.as_slice(), [On::Face { face: f, .. }] if *f == id) {
                    continue;
                }
                if let Some(edge) = weld_point_along(ops, of, p.at, None) {
                    *on = vec![edge];
                }
            }
        }
    }
}

/// Whether the straight piece of `curve` over `t`, a section of a face of `side` with the
/// other side's face `x`, starts on `side`'s straight edge `e` and turns off it (PF4202),
/// and if so whether the end off the line is the piece's larger (`t.max()`): one end stands
/// on `e`'s line within [`crate::points::own_accuracies`] of `e` against `x`, the piece's
/// offset from the line changes between its ends by more than that, and the piece is longer
/// than the zone ball's diameter (twice the zone). Such a piece may cross `e` at that end
/// and leave it at an angle, within the zone of `e` only because it ends first; whether it
/// does is the section's to say ([`settle_turns`]), never the line's carried on.
///
/// Not caught, and still `e`: a piece parallel to `e` (PF1159: a face lying on the edge's
/// other face within the coincidence, its offset the same all along), a piece near
/// parallel and off `e` at both ends (a film or a flat corner dipping under the
/// resolution: neither end on the line), and a piece no longer than the zone ball (a
/// corner's tip dipping by the zone: a point).
// perf: two feet on a line and one accuracy reading, only for a straight section piece
// the merge holds on a straight edge at both ends.
fn turns_off(
    ops: Operands<'_>,
    side: Side,
    e: EdgeId,
    x: Face<'_>,
    curve: &Curve,
    t: Extent1d,
) -> Option<bool> {
    let ed = ops.of(side).edge(e)?;
    curve.as_line()?;
    let off = edge_line(ops, side, e)?;
    let [p, q] = [t.min(), t.max()].map(|end| curve.point(end));
    let length = p.distance(q);
    if length <= 2.0 * ops.a.resolution().zone().mm() {
        return None;
    }
    let own = crate::points::own_accuracies(ops, side, ed, None, x, p, length);
    let [op, oq] = [off(p), off(q)];
    if op.length().min(oq.length()) > own || (oq - op).length() <= own {
        return None;
    }
    Some(oq.length() > op.length())
}

/// The offset from straight edge `e`'s line of a point, as a function.
fn edge_line(ops: Operands<'_>, side: Side, e: EdgeId) -> Option<impl Fn(Point3) -> Vec3> {
    let EdgeShape::Curve { curve, .. } = ops.of(side).edge(e)?.shape() else {
        return None;
    };
    let line = curve.as_line()?;
    let d = line.direction().normalized()?.as_vec();
    let o = line.origin();
    Some(move |r: Point3| {
        let v = r - o;
        v - d * v.dot(d)
    })
}

/// Each section piece judged [`Verdict::Turns`] settled by the section (PF4202): kept where
/// the piece next along the section past its end off the line is kept and leaves `e`'s zone
/// at its far end, so the section crosses `e` there and goes on (U15 bar 400: the long
/// leg's side crosses the short leg's end plane in a line that starts on the short leg's
/// base edge, 0.00375 rad off it, and runs on past the base's vertex 1.3e-3 along, where it
/// is 4.7e-6 off the edge; read as the edge, the side left the edge in the base's own
/// direction, an edge of four fins whose radial order tied, `NonManifold`). Else read along
/// the edge: a piece that stays in the zone and stops there, at a vertex or an edge of the
/// other operand, or where the section turns away, bounds a strip thinner than the
/// resolution, and the edge is the section there (a wedge whose top runs into a box's side
/// at a slope under the zone over its length; a cylinder's ruling crossing a rim).
///
/// A section that goes on past `e` is a cut of `e`'s face only where the face lies on the
/// piece's side of `e` ([`turned_inside`], PF7494): both ends of the piece are held on `e`, so
/// its samples were never placed against that face. Off that side the piece is outside the
/// face, and dropped (a plane over the floor of a notch 0.009 deep, the notch's far corner
/// recorded to 0.0097: the plane meets the floor's line at one end and the corner's vertex at
/// the other, and runs in the notch between them). Where the side is not proved the piece is
/// kept, as every such piece was before PF7494, and the edge owes the proof
/// ([`Index::owe_run`]).
// perf: one point and one offset per piece judged `Turns`, and for one the section goes on
// past, one normal of `e`'s face (on a net, its control points' heights and one sign of its
// normals too); none else.
fn settle_turns(
    ops: Operands<'_>,
    ix: &Index,
    of: &[Of<'_>],
    curve: &Curve,
    judged: &mut [(Extent1d, Verdict)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let zone = ops.a.resolution().zone().mm();
    let settled = judged
        .iter()
        .enumerate()
        .map(|(k, &(t, v))| {
            let Verdict::Turns(side, e, far) = v else {
                return Ok(None);
            };
            let next = if far {
                judged
                    .get(k + 1)
                    .filter(|(n, _)| n.min() == t.max())
                    .map(|(n, v)| (n.max(), v))
            } else {
                k.checked_sub(1)
                    .and_then(|j| judged.get(j))
                    .filter(|(n, _)| n.max() == t.min())
                    .map(|(n, v)| (n.min(), v))
            };
            let leaves = next.is_some_and(|(end, v)| {
                *v == Verdict::Keep
                    && edge_line(ops, side, e)
                        .is_some_and(|off| off(curve.point(end)).length() > zone)
            });
            if !leaves {
                return Ok(Some(Verdict::Along(side, e)));
            }
            let inside = turned_inside(ops, of, (side, e), curve, t, far, budget, stop)?;
            if inside.is_none() {
                ix.owe_run(side, e);
            }
            Ok(Some(if inside == Some(false) {
                Verdict::Drop
            } else {
                Verdict::Keep
            }))
        })
        .collect::<Result<Vec<Option<Verdict>>, BooleanError>>()?;
    for ((_, v), s) in judged.iter_mut().zip(settled) {
        if let Some(s) = s {
            *v = s;
        }
    }
    Ok(())
}

/// Whether the straight piece of `curve` over `t`, judged [`Verdict::Turns`] off `side`'s
/// straight edge `e` with its end off the line the larger where `far`, lies on the side of `e`
/// its face lies on (PF7494). No edge of the face crosses the piece between its ends (a
/// crossing is a cut), so where it starts beside `e` is where all of it lies.
///
/// The side is read at the end off the line, the piece's farthest from `e`: its offset from
/// the line against the direction into the face, the surface's normal crossed with the edge as
/// the face's loop runs along it (the loops run about the natural normal). The offset must pass
/// what the operands cannot tell apart ([`crate::points::own_accuracies`]). That sign is the
/// side on a plane, and on a net flat within the same accuracy whose normals are proved to one
/// side. `None` for any other face (on a cylinder a straight section never turns off a ruling;
/// on a cone it does at the apex alone), or an offset within the accuracy. A seam has its face
/// on both sides.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn turned_inside(
    ops: Operands<'_>,
    of: &[Of<'_>],
    (side, e): (Side, EdgeId),
    curve: &Curve,
    t: Extent1d,
    far: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, BooleanError> {
    let own_face = |s: Side| of.iter().find(|o| o.side == s).map(|o| o.face);
    let (Some(face), Some(x), Some(ed)) =
        (own_face(side), own_face(side.other()), ops.of(side).edge(e))
    else {
        return Ok(None);
    };
    let mut uses = face
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .filter(|u| u.edge().id() == e);
    let Some(first) = uses.next() else {
        return Ok(None);
    };
    if uses.next().is_some() {
        return Ok(Some(true));
    }
    let EdgeShape::Curve { curve: line, .. } = ed.shape() else {
        return Ok(None);
    };
    let (Some(line), Some(off)) = (line.as_line(), edge_line(ops, side, e)) else {
        return Ok(None);
    };
    let Some(d) = line.direction().normalized() else {
        return Ok(None);
    };
    let run = d.as_vec() * first.sense().sign();
    let p = curve.point(if far { t.max() } else { t.min() });
    let w = off(p);
    let length = curve.point(t.min()).distance(curve.point(t.max()));
    let own = crate::points::own_accuracies(ops, side, ed, None, x, p, length);
    let s = face.surface();
    let normal = match s {
        Surface::Plane(plane) => Some(plane.frame().z().as_vec()),
        Surface::Nurbs(n) => match (scx_surface::net_normal(n), face.uv_box()) {
            (Some(m), Some(uv)) if flat_within(n, m, own) => s
                .normal_side_over(uv, m, budget, stop)
                .map_err(|err| {
                    BooleanError::of_surface(
                        err,
                        side.operand(),
                        face.id(),
                        crate::error::NurbsSite::SurfaceFoot,
                    )
                })?
                .map(|along| if along { m } else { -m }),
            _ => None,
        },
        _ => None,
    };
    Ok(normal.and_then(|n| {
        let in_face = w.dot(n.cross(run));
        (in_face.abs() > own).then_some(in_face > 0.0)
    }))
}

/// Whether the net `n` lies within `within` of the plane through its first control point
/// square to `m`: every control point does and every weight is positive, so the surface, in
/// their hull, does. A rational net is held both as its control points and as their stored
/// numerators over the weights, which differ by the rounding of the quotient, so each is asked:
/// a numerator `a` with the weight `w` stands `(a - w o) . m / w` off the plane. The distances
/// are enclosed (`m` is a unit vector only to rounding, so its length is too).
pub(crate) fn flat_within(n: &scx_nurbs_surface::NurbsSurface<3>, m: Vec3, within: f64) -> bool {
    let Some(&o) = n.points().points().first() else {
        return false;
    };
    let over = |[x, y, z]: [f64; 3], [a, b, c]: [Ivl; 3]| {
        Ivl::from(x) * a + Ivl::from(y) * b + Ivl::from(z) * c
    };
    let m = [m.x, m.y, m.z].map(Ivl::from);
    let base = over(o, m);
    let [a, b, c] = m;
    let length = (a * a + b * b + c * c).sqrt();
    let near = |height: Ivl, w: f64| {
        let room = Ivl::from(within) * length * Ivl::from(w);
        height.mag() <= room.lo
    };
    let points = n.points().points().iter();
    points.clone().all(|&p| near(over(p, m) - base, 1.0))
        && match (n.weights(), n.weighted_points()) {
            (None, _) => true,
            (Some(w), Some(a)) => a
                .points()
                .iter()
                .zip(w.points())
                .all(|(&a, &w)| w > 0.0 && near(over(a, m) - base * Ivl::from(w), w)),
            (Some(_), None) => false,
        }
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
        scx_curve::Line2::new(origin, Vec2::new(su, 0.0)).ok()?,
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
    /// Read along it at the pin's samples, not proved: the sampled arm of the decision site
    /// [`DecisionSite::EdgeCoincidenceSampled`] (under [`Proofs::Sample`], row PF4447), its
    /// mark kept for the result ([`FaceFace::coincided`]). Like [`RunProof::Proved`] it asks
    /// no further search (the pin's midpoint, already on the edge, classifies it).
    Coincided(SiteMark),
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
/// or the search ending on the geometry, proves nothing either way, and the edge owes the proof.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`] where the budget or the stop ended
/// the search.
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
        Err(e) => {
            crate::returning::unproved(&e)?;
            match e {
                GapError::Undecided { reached, .. } => Some(reached),
                _ => None,
            }
        }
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
///   two ends are one point (one merged point at both, or, with an end at none, two within
///   the reach) runs along a closed edge all the way round, and no other; a piece between
///   two merged points is never one point, however short. On a closed edge a piece may run
///   through its seam, where the feet fall on either side of the edge's parameter seam: a
///   foot at one end of the edge's interval is taken at the other, else the piece is cut at
///   the seam's foot on it and each part proved against the edge up to its end of the
///   interval (the pin's `runs_through_seam`).
/// - **A circle round a closed circular edge** ([`round_closed`]): every point of the arc
///   within the reach of the edge's circle, the arc runs along the edge, in closed form.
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
///
/// The paired path between the feet is the decision site
/// [`DecisionSite::EdgeCoincidenceSampled`] (row PF4447): under [`Proofs::Sample`] the pin's
/// coincidence check reads it at its samples instead ([`sampled::edge_coincides`],
/// [`RunProof::Coincided`]), as the pin's edge intersector marks the piece's interval before
/// `classify_edge_interval` is reached. A sampled "no" goes on to the proofs after the paired
/// path, as under Prove (a proved paired path would have read "yes" at its samples).
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
pub(crate) fn runs_along(
    ops: Operands<'_>,
    arcs: &EdgeArcs,
    side: Side,
    e: EdgeId,
    curve: &Curve,
    t: Extent1d,
    ends: [Option<&Point>; 2],
    from: Option<Source<'_>>,
    acc: Option<Accuracy>,
    proofs: Proofs,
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
    // Two circles in one plane: the pin's closed form first (`CoplanarCircles::arcs_within`
    // in its `curve_runs_along`, [`coplanar_circles`]), the arc halved until each piece is
    // decided; where it proves nothing, the kinds' proofs below as before.
    if let (Curve::Circle(a), Curve::Circle(b)) = (curve, edge)
        && p.distance(q) > reach
    {
        let mut feet = [0.0; 2];
        for (x, s) in [p, q].into_iter().zip(&mut feet) {
            *s = foot_within(edge, interval, x, budget, stop)
                .map_err(|err| curve_failed(err, e, side))?;
        }
        if coplanar_circles::arcs_run_along(a, [t0, t1], b, edge, feet, reach, budget, stop)
            .map_err(|err| curve_failed(err, e, side))?
        {
            return Ok(RunProof::Proved);
        }
    }
    let (e0, e1) = (interval.min(), interval.max());
    let [v, w] = ed.ends();
    let closed = v == w;
    // A piece is one point where its ends are one merged point; between two merged points it
    // is cut at both, however short. With an end at no point, two ends within the reach are
    // one.
    let apart = p.distance(q);
    if apart.is_nan() {
        return Ok(RunProof::Unproved);
    }
    let one_point = match ends {
        [Some(m), Some(n)] => core::ptr::eq(m, n),
        _ => apart <= reach,
    };
    // A NURBS edge's arc proof is read through `arcs`: made once per edge and reach, and read
    // again by the closed form below where this does not prove the piece.
    if closed
        && round_closed(curve, edge, interval, reach, || {
            arcs.arc_of(side, e, edge, *interval, reach)
        })
    {
        return Ok(RunProof::Proved);
    }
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
                one_point,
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
        // reach, or the two circles are not within half of it, the paired path below. The
        // edge's arc proof is made once per edge and reach and read by every circle asked
        // against it ([`EdgeArcs`], PF4518), as the pin proves a NURBS circle's band once per
        // curve pair (`CircleNurbSegments`, hoisted out of `curve_runs_along`).
        (Curve::Circle(a), Curve::Nurbs(_))
            if let Some((b, h)) = arcs.of(side, e, edge, *interval, reach)
                && 2.0 * (circles_apart(a, &b) + h) * (1.0 + gamma(2)) <= reach =>
        {
            return circles_run_along(
                a,
                [p, q],
                one_point,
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
    if one_point {
        // all the way round a closed edge, either way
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
    // The decision site's one fork (PF4447): the paired path proved, or under
    // `Proofs::Sample` the pin's coincidence check at its samples. The fork's state is its
    // own, made for the call (vet V2): the budget and stop lent.
    let mut mark = None;
    let along_feet = proofs
        .fork_decision(
            DecisionSite::EdgeCoincidenceSampled,
            &mut (&mut *budget, stop),
            ((curve, t), (edge, [s0, s1], e, side)),
            |run, _| proved([t0, s0], [t1, s1], run.0).map_err(Refusal::of),
            |run, l, (piece, at)| sampled::edge_coincides(l, piece, at, reach, run.0, run.1),
        )
        .map_err(Refusal::into_inner)?
        .settle_with(|m| mark = Some(m));
    if along_feet {
        return Ok(mark.map_or(RunProof::Proved, RunProof::Coincided));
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

/// The circle each NURBS boundary edge is over its interval within a reach, with the distance
/// proved ([`Curve::as_arc_within`]), or `None` where none is proved: the edge's arc proof
/// made once per edge and reach (row PF4518, SD13). Stage 4 asks it of every circle it reads
/// along the edge ([`runs_along`]): on the rod run into a thread, 44 sections' circles against
/// one rim, each paying the whole proof again. The proof reads only the edge, its interval
/// and the reach, so every ask gets the answer the first one did, whichever asks first.
#[derive(Default)]
pub(crate) struct EdgeArcs(Mutex<BTreeMap<ArcKey, Option<ProvedArc>>>);

/// An edge's circle, the angle range of it the edge runs over and the distance proved
/// ([`Curve::as_arc_within`]).
type ProvedArc = (scx_curve::Circle, Extent1d, f64);

/// An [`EdgeArcs`] entry's key: the side, the edge and the reach's bits.
type ArcKey = (Side, EdgeId, u64);

impl EdgeArcs {
    /// `side`'s edge `e`, whose curve is `edge` over `interval`, as a circle within `reach`
    /// ([`Curve::as_arc_within`]), proved on its first ask.
    pub(crate) fn of(
        &self,
        side: Side,
        e: EdgeId,
        edge: &Curve,
        interval: Extent1d,
        reach: f64,
    ) -> Option<(scx_curve::Circle, f64)> {
        self.arc_of(side, e, edge, interval, reach)
            .map(|(b, _, h)| (b, h))
    }

    /// The first ask of [`EdgeArcs::of`] paid for piece by piece, the stop asked at each
    /// ([`Curve::as_arc_by`]): what is asked after it is known. Nothing is kept where it ends early.
    pub(crate) fn prove(
        &self,
        (side, e): (Side, EdgeId),
        edge: &Curve,
        interval: Extent1d,
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        let key = (side, e, reach.to_bits());
        let known = |arcs: &BTreeMap<_, _>| arcs.contains_key(&key);
        if known(&self.0.lock().unwrap_or_else(PoisonError::into_inner)) {
            return Ok(());
        }
        let arc = edge.as_arc_by(interval, reach, &mut |work| {
            stop.check()?;
            budget.charge(work)?;
            Ok::<_, BooleanError>(())
        })?;
        self.0
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .insert(key, arc);
        Ok(())
    }

    /// [`EdgeArcs::of`] with the angle range of the circle the edge runs over.
    pub(crate) fn arc_of(
        &self,
        side: Side,
        e: EdgeId,
        edge: &Curve,
        interval: Extent1d,
        reach: f64,
    ) -> Option<ProvedArc> {
        let key = (side, e, reach.to_bits());
        if let Some(known) = self
            .0
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .get(&key)
        {
            return *known;
        }
        let arc = edge.as_arc_within(interval, reach);
        self.0
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .insert(key, arc);
        arc
    }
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
pub(crate) fn foot_within(
    edge: &Curve,
    interval: &Extent1d,
    x: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, CurveError> {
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
pub(crate) fn curve_failed(err: CurveError, e: EdgeId, side: Side) -> BooleanError {
    match err {
        CurveError::Exhausted(x) => BooleanError::of_budget(x),
        CurveError::Stopped => BooleanError::Cancelled,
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
/// and `2D + 2g + 2h` through `b` for an edge `h` off it. A whole circle (`one_point`: its
/// ends one point) runs round a closed edge within `D + h`.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn circles_run_along(
    a: &scx_curve::Circle,
    [p, q]: [Point3; 2],
    one_point: bool,
    (b, h): (&scx_curve::Circle, f64),
    edge: &Curve,
    interval: &Extent1d,
    closed: bool,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CurveError> {
    // the edge's distance from `b` added, rounded up; nothing added for the edge `b` itself
    let d = match circles_apart(a, b) {
        apart if h > 0.0 => scx_num::interval::round_up(apart + h),
        apart => apart,
    };
    if !d.is_finite() {
        return Ok(false);
    }
    if one_point {
        return Ok(closed && d <= reach);
    }
    let mut gap = 0.0_f64;
    for x in [p, q] {
        let inv = edge.invert_within(x, Some(interval), budget, stop)?;
        gap = gap.max(x.distance(edge.point(inv.foot().at)));
    }
    Ok((2.0 * d + 2.0 * gap) * (1.0 + gamma(2)) <= reach)
}

/// Whether the piece of the circle `curve` runs along the closed edge `edge` over `interval`
/// within `reach`, in closed form: the edge a circle `b`, or a NURBS curve proved within `h`
/// of one in order round it ([`Curve::as_arc_within`]), every point of the circle within
/// `D + h <= reach` of `b` ([`circles_apart`]), and the circle's foot map onto `b` monotone
/// ([`foot_map_monotone`]). The piece's feet on `b` are then an arc of `b`, each point of the
/// piece within `D` of its own foot and each foot within `D` of its point; a closed edge holds
/// every arc of `b` (through `h`; where the proved range falls short of a whole turn, the arc
/// of `b` it misses is within its length of the edge's vertex), so the piece runs along it
/// within `D + h`, the feet of its ends read only to their rounding's place. A circle edge
/// whose interval falls short of a whole turn (its two ends one vertex within the vertex's
/// accuracy) misses an arc of `b` the same way, added to `h`. `false` for any other kinds.
/// `nurbs_arc` gives a NURBS edge's arc proof ([`EdgeArcs::arc_of`]).
fn round_closed(
    curve: &Curve,
    edge: &Curve,
    interval: &Extent1d,
    reach: f64,
    nurbs_arc: impl FnOnce() -> Option<ProvedArc>,
) -> bool {
    let Curve::Circle(a) = curve else {
        return false;
    };
    let proved;
    let (b, h) = match edge {
        Curve::Circle(b) => {
            let short = (TAU - interval.length()).max(0.0) * b.radius().mm();
            (b, scx_num::interval::round_up(short))
        }
        Curve::Nurbs(_) => {
            let Some((b, range, h)) = nurbs_arc() else {
                return false;
            };
            let short = (TAU - range.length()).max(0.0) * b.radius().mm();
            proved = b;
            (&proved, scx_num::interval::round_up(h + short))
        }
        _ => return false,
    };
    foot_map_monotone(a, b) && scx_num::interval::round_up(circles_apart(a, b) + h) <= reach
}

/// Whether the foot map of the circle `a` onto the circle `b` (each point to its nearest point
/// of `b`) is continuous and strictly monotone round `b`. The foot of a point is `b`'s point in
/// the direction of its projection onto `b`'s plane from `cB`; `a` projects to an ellipse of
/// half axes `rA` and `rA cos θ` about the projection of `cA` (`θ` the planes' angle), which
/// winds once about `cB` where `|cA - cB| < rA cos θ` (the ellipse's inscribed circle holds
/// `cB`). `sin θ` is `|nA × nB|`, rounded as in [`circles_apart`].
fn foot_map_monotone(a: &scx_curve::Circle, b: &scx_curve::Circle) -> bool {
    let (fa, fb) = (a.frame(), b.frame());
    let sin = fa.z().as_vec().cross(fb.z().as_vec()).length() * (1.0 + gamma(3)) + gamma(4);
    if sin.is_nan() || sin >= 1.0 {
        return false;
    }
    let cos = (1.0 - sin * sin).sqrt();
    fa.origin().distance(fb.origin()) * (1.0 + gamma(5)) < a.radius().mm() * cos * (1.0 - gamma(4))
}

/// The bound `D` of [`circles_run_along`] with its rounding: every point of `a` is within it
/// of `b`, along a map that keeps the order round the circle. Each centre coordinate's
/// difference and the radii's difference round relative to themselves, the norm by `gamma(5)`
/// in all; the cross product of the two unit normals rounds by `gamma(4)` absolute (each
/// component a difference of two products of coordinates at most one) and its norm by
/// `gamma(3)`; the sum by `gamma(2)`.
fn circles_apart(a: &scx_curve::Circle, b: &scx_curve::Circle) -> f64 {
    let (fa, fb) = (a.frame(), b.frame());
    let (ca, cb) = (fa.origin(), fb.origin());
    let (ra, rb) = (a.radius().mm(), b.radius().mm());
    let tilt = fa.z().as_vec().cross(fb.z().as_vec()).length() * (1.0 + gamma(3)) + gamma(4);
    let centres = ca.distance(cb) * (1.0 + gamma(5));
    let radii = (ra - rb).abs() * (1.0 + gamma(1));
    let turn = core::f64::consts::SQRT_2 * rb * tilt * (1.0 + gamma(2));
    (centres + radii + turn) * (1.0 + gamma(2))
}

/// Whether the curve of the section `s`, over the parameters given, turns somewhere on a radius the body check faults (its test 14,
/// over the same whole spans) that the walls do not show to be their crossing's own. Equal rods far
/// out: their axes part by the coordinates' rounding, so the crossing turns by the node from
/// one branch to the other as tightly as that rounding has it, and the check passes such a turn only
/// where the section is kept far nearer the crossing than the turn's radius (`scx_check`'s true
/// knee, PF2147; the same terms here, before anything is built).
///
/// # Errors
///
/// [`BooleanError::Cancelled`] and the budget's end.
// perf: one proved curve search for each traced curve of two walls whose axes lean at a crossing
// taken up on a seam, or stand nearly on one axis, or whose branches pass each other by a node; no other
// pair is asked.
fn turns_under(
    ops: Operands<'_>,
    s: &Section,
    [lo, hi]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Curve::Nurbs(c) = &s.curve else {
        return Ok(false);
    };
    let span = |lo: f64, hi: f64| {
        let (domain, knots) = (c.domain(), c.knots());
        let below = knots.iter().copied().filter(|&k| k <= lo);
        let above = knots.iter().copied().filter(|&k| k >= hi);
        Extent1d::new(
            below.fold(domain.min(), f64::max),
            above.fold(domain.max(), f64::min),
        )
    };
    let Some(Ok(piece)) = span(lo, hi).map(|t| c.trimmed(t)) else {
        return Ok(false);
    };
    let check = scx_curve::ShapeCheck {
        curve: piece.into(),
        ends: [scx_curve::EndSupport::Free; 2],
        res: ops.a.resolution(),
    };
    let failed = match check.failures(budget, stop) {
        Ok(failed) => failed,
        Err(scx_curve::PropertyError::Stopped) => return Err(BooleanError::Cancelled),
        Err(scx_curve::PropertyError::Exhausted(x)) => return Err(BooleanError::of_budget(x)),
        Err(_) => return Ok(false),
    };
    // The accuracy the edge will record, where its basis lets the check read a knee on it: the
    // sampled record, the trace's certificate, or a closed form's distance.
    let acc = match (&s.sampled, &s.stated) {
        // as the check's `reads_knees`: of several debts the leading one speaks
        (Some(x), _) => match x.basis.lead() {
            Basis::Certified(cert) if cert.claim == Claim::CurveToIntersection => {
                Some(x.acc.length())
            }
            Basis::Decided { .. }
            | Basis::Sampled {
                owed: Owed::TracedSpan,
            } => Some(x.acc.length()),
            Basis::Measured
            | Basis::Certified(_)
            | Basis::Unproven(_)
            | Basis::Stated
            | Basis::Sampled { .. }
            | Basis::Deferred { .. }
            | Basis::Several(_) => None,
        },
        (None, Some(x)) => match x.curve {
            CurveBound::ToIntersection(d) => Some(d),
            CurveBound::ToSurfaces(_) => None,
        },
        (None, None) => (s.near > Length::ZERO).then_some(s.near),
    }
    .map(Length::mm);
    let curvature = |t: f64, side: Approach| {
        let [_, d1, d2] = c.derivs::<3>(t, side).ok()?;
        let [d1, d2] = [d1, d2].map(|d| Vec3::new(d[0], d[1], d[2]));
        let speed = d1.length();
        Some(d1.cross(d2).length() / (speed * speed * speed))
    };
    // The tightest of the check's own samples of the span `over` that holds `t` (`scx_check`'s
    // `least_radius`): a finer reading can agree with the walls where the check's does not.
    let tightest = |over: Extent1d, t: f64| {
        (0..9)
            .map(|i| {
                (
                    over.min() + over.length() * (f64::from(i) / 9.0),
                    Approach::Above,
                )
            })
            .chain([(over.max(), Approach::Below), (t, Approach::Above)])
            .filter_map(|(t, side)| Some((t, curvature(t, side)?)))
            .max_by(|p, q| p.1.total_cmp(&q.1))
    };
    let own = |(at, read): (f64, f64)| {
        let acc = acc?;
        let [fa, fb] = s.faces;
        let (fa, fb) = (ops.a.face(fa)?, ops.b.face(fb)?);
        let p = s.curve.point(at);
        let foot = |f: Face<'_>| match f.surface() {
            Surface::Cylinder(k) => Some(k.invert(p, None).foot().at),
            _ => None,
        };
        let (ua, ub) = (foot(fa)?, foot(fb)?);
        let k =
            scx_surface::meet_curvature(fa.surface(), ua, fb.surface(), ub, [Approach::Below; 2])?;
        Some(8.0 * acc * k < 1.0 && (read - k).abs() <= 8.0 * acc * k * k)
    };
    if failed.iter().any(|&(test, t)| match test {
        scx_curve::ShapeTest::Radius => {
            span(t, t.next_up())
                .and_then(|over| tightest(over, t))
                .and_then(own)
                != Some(true)
        }
        scx_curve::ShapeTest::InnerPoles => true,
        _ => false,
    }) {
        return Ok(true);
    }
    // The check asks a tight turn at one place of a run, and which one is its own choice: a knee can
    // read as the walls' own on one side and not on the other (PF8612). So every span that turns under
    // its tolerance is asked.
    let points = check.curve.points();
    let sides = [0, 1, 2].map(|i| {
        let x = points.iter().filter_map(|p| p.get(i).copied());
        let (lo, hi) = x.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
            (lo.min(x), hi.max(x))
        });
        hi - lo
    });
    let size = Vec3::new(sides[0], sides[1], sides[2]).length();
    let tol = scx_curve::bounded_radius_tol(size, check.curve.domain().length());
    Ok(check.curve.knots().windows(2).any(|w| {
        let [lo, hi] = *w else { return false };
        // the ends as they are: a long curve's knots are not searched again for each span
        let most = Extent1d::new(lo, hi).and_then(|over| tightest(over, lo + (hi - lo) * 0.5));
        lo < hi && most.is_some_and(|m| m.1 * tol > 1.0 && own(m) != Some(true))
    }))
}

/// [`turns_under`] of the curve of the section `s` over all its pieces among `sections` at once: a seam
/// cuts it in stage 4, and the edge may run on through the seam in the result.
///
/// # Errors
///
/// As [`turns_under`].
pub(crate) fn whole_turns_under(
    ops: Operands<'_>,
    sections: &[Section],
    s: &Section,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let over = (sections.iter())
        .filter(|o| o.faces == s.faces && o.curve == s.curve)
        .fold([s.t.min(), s.t.max()], |[lo, hi], o| {
            [lo.min(o.t.min()), hi.max(o.t.max())]
        });
    turns_under(ops, s, over, budget, stop)
}

/// What the merge holds a point on, on one side: [`held_on`] for a caller that asks for many edges.
#[derive(Debug, Default)]
struct HeldAt {
    edges: BTreeSet<EdgeId>,
    vertices: BTreeSet<VertexId>,
}

impl HeldAt {
    /// `q`'s places on `side`, each paid for and `stop` asked before it is read.
    fn of(q: &Point, side: Side, budget: &mut Budget, stop: &Stop) -> Result<Self, BooleanError> {
        let [a, b] = &q.on;
        let on = match side {
            Side::A => a,
            Side::B => b,
        };
        let mut held = Self::default();
        for o in on {
            stop.check()?;
            budget.charge(1)?;
            match *o {
                On::Edge { edge, .. } => _ = held.edges.insert(edge),
                On::Vertex(v) => _ = held.vertices.insert(v),
                On::Face { .. } => {}
            }
        }
        Ok(held)
    }

    /// As [`held_on`].
    fn on(&self, ed: Edge<'_>) -> bool {
        self.edges.contains(&ed.id()) || ed.ends().iter().any(|v| self.vertices.contains(v))
    }
}

/// Whether the merge holds `q` on `side`'s edge `e`: inside it, or at a vertex it ends at.
pub(crate) fn held_on(ops: Operands<'_>, q: &Point, side: Side, e: EdgeId) -> bool {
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

/// Whether a piece on `faces` (a section, or a stretch of the edge `from` names) lies on a wall
/// of the other side than `side`'s that crosses a wall `side`'s edge `e` bounds in two lines
/// (PF6253, [`OwnCrossings`]): the piece and `e` are then slices of the two walls, which meet on those
/// lines and run along each other nowhere, however near they stand. The same for a piece on a
/// chamfer past such a wall's rim at `e`'s level (PF6645, [`OwnCrossings::past_rim`]): the section of
/// `e`'s own cap with the chamfer is the chamfer's rim, not `e`.
///
/// `held`: whether the merge holds both ends of the piece on `e`. The rim `e` of a wall that leans
/// to the other ([`OwnCrossings::crossing_rim`]) is run along between two such points alone: the
/// rims' crossing and a rim's crossing of the other's end plane, 0.04 apart, leave a sliver under
/// the resolution between the rims. A piece that ends at a seam only near `e` does not run
/// along it.
fn walls_cross(
    ops: Operands<'_>,
    ix: &Index,
    faces: &[Of<'_>],
    from: Option<Source<'_>>,
    (side, e): (Side, EdgeId),
    held: bool,
) -> bool {
    let Some(rim) = ops.of(side).edge(e) else {
        return false;
    };
    let other = side.other();
    let own = match from {
        Some(Source::Edge(s, x)) if s == other => ops.of(s).edge(x),
        _ => None,
    };
    let sheets = faces
        .iter()
        .filter(|o| o.side == other)
        .map(|o| o.face.id())
        .chain(own.iter().flat_map(|x| x.fins()).map(|fin| fin.face));
    sheets.into_iter().any(|f| {
        bounds_a_crossing(ix, side, rim, f) || (!held && ix.crossings.crossing_rim(side, e, f))
    })
}

/// PF6397: the edge a section's piece runs along because the walls either side of it touch: an
/// edge through a tangent merged point, between the piece's face of that side and a wall `w` that
/// touches the piece's face of the other side, `g`, with the whole piece within `reach` of `w`.
///
/// Two walls whose lens is thinner than the resolution are one place there, and the closed form
/// reads them as one touch. A cap that ends one of them meets the other where it meets its own:
/// at its rim. Read against the rim alone, a slanted cap was cut again by the other wall, for the
/// lens's cut in the cap's plane is wider than the lens is thick by one over the cosine of the
/// slant (two rods of radius 5 sunk 8e-6, one capped at 45 degrees: 1.13e-5 inside the rim), and
/// the cut met no other. So the walls' own answer decides for the cap too. Where they cross
/// (a lens as deep as the resolution, or a union's leaning rods) the piece is a crossing's, kept.
///
/// The piece must come back to that edge, so that the two close a lens: a merged point that ends it
/// is on the edge (`ends`), and an open end, where the closed form's curve runs out past the rim,
/// has left the cap through `w` over the edge, within the piece ([`leaves_over`]). One that goes on
/// to another edge parts a sliver from the face that is as long as it is, though its wall touches `g` all along (a groove's round
/// lying a hair off a wedge's face), and is kept.
///
/// An edge the two surfaces are proved tangent all along, smooth or folded back to a knife edge, is no
/// rim ([`tangent_along`]): there the face itself runs on within `reach` of `w` for as far as the
/// root of `reach` times its radius, so a piece near `w` is not near the edge. Two rounds that
/// start from one plane and cross 2e-6 under it meet in a sharp line half a millimetre long, 2e-3
/// from both their edges (PF6453).
///
/// The walls are asked over `w`'s box grown to hold the whole piece: every point of it is within
/// `far` of the merged point, on `w`'s edge, so its foot on `w` is within `2 far + reach` of that
/// box along `w` (an arc is at most `pi / 2` chords). A wall that runs on smooth from the piece's
/// own face (a face cut in its own plane) is so read where the piece is, and crosses there.
// perf: an enclosed height over a wall for each open end, and one between. For a kept piece of a pair with a tangent merged point on an edge of either face: one
// proof of the surfaces tangent along its edge, a curve-surface gap search per wall across that edge, and one closed form where the piece is
// within the reach of it.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn along_a_touch(
    ops: Operands<'_>,
    points: [&[Point]; 2],
    near: &[usize],
    of: &[Of<'_>; 2],
    curve: &Curve,
    (t, ends): (&Extent1d, [Option<usize>; 2]),
    (reach, unites): (f64, bool),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Side, EdgeId)>, BooleanError> {
    let [oa, ob] = *of;
    let marks =
        [(ends[0], t.min()), (ends[1], t.max())].map(|(i, x)| (i.map(|i| merged(points, i)), x));
    let lens = if unites {
        analytic::ThinLens::Cross
    } else {
        analytic::ThinLens::Touch
    };
    let mut asked: Vec<(Side, FaceId)> = Vec::new();
    for &i in near {
        let Some(q) = merged(points, i).filter(|q| q.tangent) else {
            continue;
        };
        for (k, (mine, other)) in [(oa, ob), (ob, oa)].into_iter().enumerate() {
            // The point's edges round the face; a closed rim's own vertex on the contact (its
            // wall's seam there) is on that rim too.
            let on_edge = |p: &Point, ed: Edge<'_>| {
                p.on.get(k).into_iter().flatten().any(|o| match *o {
                    On::Edge { edge, .. } => edge == ed.id(),
                    On::Vertex(v) => ed.ends().contains(&v),
                    On::Face { .. } => false,
                })
            };
            let rims = (mine.face.uses().map(Use::edge))
                .filter(|&ed| on_edge(q, ed))
                .filter(|&ed| {
                    (marks.iter()).all(|(p, _)| p.is_none_or(|p| p.is_some_and(|p| on_edge(p, ed))))
                });
            for ed in rims {
                let e = ed.id();
                for fin in ed.fins().filter(|fin| fin.face != mine.face.id()) {
                    if asked.contains(&(mine.side, fin.face)) {
                        continue;
                    }
                    asked.push((mine.side, fin.face));
                    let Some(w) = ops.of(mine.side).face(fin.face) else {
                        continue;
                    };
                    let (Some(we), Some(ge)) = (w.uv_box(), other.face.uv_box()) else {
                        continue;
                    };
                    let Some(far) = farthest(curve, *t, q.at) else {
                        continue;
                    };
                    let along = 2.0 * far + reach;
                    let Some(we) = scx_surface::grown_to_hold(w.surface(), we, along) else {
                        continue;
                    };
                    if !leaves_over(w, ed, curve, (t, ends.map(|i| i.is_none())), q.at)
                        || tangent_along([mine.face, w], ed, budget, stop)?
                    {
                        continue;
                    }
                    let aim = Aim::Against(reach);
                    match curve_surface_gap(curve, t, w.surface(), aim, budget, stop) {
                        Ok(gap) if gap.exceeds(reach) == Some(false) => {}
                        Err(GapError::Undecided {
                            why: Short::Stopped,
                            ..
                        }) => return Err(BooleanError::Cancelled),
                        Ok(_) | Err(_) => continue,
                    }
                    let met = rim_touch::walls(
                        ops,
                        mine.side,
                        (w, &we),
                        (other.face, &ge),
                        lens,
                        budget,
                    )?;
                    if matches!(met, rim_touch::Walls::Touch(_)) {
                        return Ok(Some((mine.side, e)));
                    }
                }
            }
        }
    }
    Ok(None)
}

/// Whether the surfaces of two faces of the edge `ed` are proved tangent all along it, whichever way
/// the body turns there: smooth, or folded back to a knife edge ([`scx_bodyq::tangent_between`],
/// enclosed normals). `false` is "not proved".
fn tangent_along(
    faces: [Face<'_>; 2],
    ed: Edge<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return Ok(false);
    };
    let images = faces.map(|f| {
        let mut on = f.uses().filter(|u| u.edge().id() == ed.id());
        on.find_map(|u| match u.geom() {
            UseGeom::Pcurve { curve, .. } => Some((curve, u.sense())),
            UseGeom::Point(_) => None,
        })
    });
    let [a, b] = faces;
    for turned in [false, true] {
        let sides = [(a.surface(), a.id(), false), (b.surface(), b.id(), turned)];
        let angle = PARALLEL_ANGLE_RAD;
        match scx_bodyq::tangent_between(curve, *interval, sides, images, angle, budget, stop) {
            Ok(scx_bodyq::Tangency::Tangent { .. }) => return Ok(true),
            Ok(_) => {}
            Err(BodyqError::Exhausted { limit }) => return Err(BooleanError::Exhausted { limit }),
            Err(BodyqError::Cancelled) => return Err(BooleanError::Cancelled),
            Err(_) => return Ok(false),
        }
    }
    Ok(false)
}

/// PF8128: whether `at`, a section's place by the tangent point `q`, is off a face of the pair that a rim through `q`
/// bounds. The section left that face over the rim either side, and is no part of it between, however shallow the dip.
/// A flange at 85 degrees to the post it stands on: a rod sunk 5e-6 into the post meets the flange's plane 5.7e-5
/// inside the post, past the resolution, and the cut held at the rim's point there ran off the flange's face.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn off_the_rims_face(
    ops: Operands<'_>,
    ix: &Index,
    of: &[Of<'_>; 2],
    q: &Point,
    at: Point3,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for o in of {
        let k = usize::from(o.side == Side::B);
        // a closed rim, or one that starts at a wall's seam, is met at its vertex
        let on_rim = |r: Edge<'_>| {
            (q.on.get(k).into_iter().flatten()).any(|x| match *x {
                On::Edge { edge, .. } => edge == r.id(),
                On::Vertex(v) => r.ends().contains(&v),
                On::Face { .. } => false,
            })
        };
        let rims: Vec<(EdgeId, f64)> = (o.face.uses().map(Use::edge))
            .filter(|&r| on_rim(r))
            .map(|r| (r.id(), 0.0))
            .collect();
        if !rims.is_empty()
            && !seams_only(ops, *o, &rims)
            && matches!(
                place(ops, ix, *o, at, acc, Want::First, budget, stop)?,
                Place::Outside
            )
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The rims of one of the pair's faces that the point `i`, `p`, is on, where a closed crevice's mouth ends there,
/// between the wall across that rim and the pair's other face: the rim's face and side, the rim, the wall.
fn crevice_rims<'a>(
    ops: Operands<'a>,
    ix: &'a Index,
    of: &'a [Of<'a>; 2],
    i: usize,
    p: &'a Point,
) -> impl Iterator<Item = (Side, EdgeId, Face<'a>)> {
    let walls = ix.mouths.get(&i).copied();
    let [oa, ob] = *of;
    (walls.into_iter())
        .flat_map(move |[wa, wb]| [(oa, ob, wa, wb), (ob, oa, wb, wa)])
        .filter(|(_, other, _, g)| other.face.id() == *g)
        .flat_map(move |(mine, _, w, _)| {
            let k = usize::from(mine.side == Side::B);
            (p.on.get(k).into_iter().flatten())
                .filter_map(move |o| match *o {
                    On::Edge { edge, .. } => ops.of(mine.side).edge(edge),
                    On::Vertex(_) | On::Face { .. } => None,
                })
                .filter(move |r| {
                    let bounds = |f: FaceId| r.fins().any(|fin| fin.face == f);
                    w != mine.face.id() && bounds(w) && bounds(mine.face.id())
                })
                .filter_map(move |r| Some((mine.side, r.id(), ops.of(mine.side).face(w)?)))
        })
}

/// PF8128: the rim a piece between two points runs along because it lies in a crevice a union closes: both ends are on
/// the rim, one of them where the crevice's mouth ends ([`crevice_rims`]), and the whole piece is within the reach, and
/// the points' own gaps, of the wall across the rim. The crevice is closed, and the piece goes with it.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn shuts_a_crevice(
    ops: Operands<'_>,
    ix: &Index,
    points: [&[Point]; 2],
    of: &[Of<'_>; 2],
    curve: &Curve,
    (t, [i, j]): (&Extent1d, [usize; 2]),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Side, EdgeId)>, BooleanError> {
    for (i, j) in [(i, j), (j, i)] {
        let (Some(p), Some(q)) = (merged(points, i), merged(points, j)) else {
            continue;
        };
        for (side, e, w) in crevice_rims(ops, ix, of, i, p) {
            let k = usize::from(side == Side::B);
            let on = (q.on.get(k).into_iter().flatten())
                .any(|o| matches!(*o, On::Edge { edge, .. } if edge == e));
            if !on {
                continue;
            }
            // the mouth's line stands the zone off the other wall where it ends
            let bar = reach + p.gap.max(q.gap);
            match curve_surface_gap(curve, t, w.surface(), Aim::Against(bar), budget, stop) {
                Ok(gap) if gap.exceeds(bar) == Some(false) => return Ok(Some((side, e))),
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                }) => return Err(BooleanError::Cancelled),
                Ok(_) | Err(_) => {}
            }
        }
    }
    Ok(None)
}

/// Whether the piece `t` of `curve` is proved to cross the wall `w` between a place on it by `q` and
/// each of its ends that is `open`, whose own nearest point of the edge `ed` is within the edge.
/// `true` for a piece with no open end.
///
/// The place is one on the piece, the same for both ends: `q`'s foot where the piece holds it, else
/// the piece's end nearer `q`. Each side is read by an enclosure of the point's height over the wall
/// ([`crate::guard::height_over_wall`]) that is past the wall's own accuracy: the curve is
/// connected, so with the place and an end on opposite sides it crosses the wall between them, on
/// the piece; with both ends open, once either side of the place. The curve's crossings off the
/// piece say nothing of it. Where a height is not told (its rounding is that of the place's distance
/// from the wall's origin, 1e-10 at a radius of 1e6), or the wall has no such reading, the piece is
/// not known to leave there.
fn leaves_over(
    w: Face<'_>,
    ed: Edge<'_>,
    curve: &Curve,
    (t, open): (&Extent1d, [bool; 2]),
    q: Point3,
) -> bool {
    let tips = || {
        let ends = [t.min(), t.max()].into_iter().zip(open);
        ends.filter_map(|(x, open)| open.then_some(x))
    };
    if tips().next().is_none() {
        return true;
    }
    let EdgeShape::Curve {
        curve: rim,
        interval,
    } = ed.shape()
    else {
        return false;
    };
    let beside = |x: f64| {
        let foot = rim.invert(curve.point(x), Some(interval));
        foot.is_ok_and(|x| x.is_inside())
    };
    if !tips().all(beside) {
        return false;
    }
    // A closed curve's foot is given in the turn that starts at the piece's first end.
    let Ok(read) = curve.invert(q, Some(t)) else {
        return false;
    };
    let at = read.foot().at;
    let place = if (t.min()..=t.max()).contains(&at) {
        at
    } else {
        let [first, last] = [t.min(), t.max()].map(|x| curve.point(x).distance(q));
        if first <= last { t.min() } else { t.max() }
    };
    let told = w.accuracy().map_or(0.0, |a| a.length().mm());
    let outside = |x: f64| {
        let h = crate::guard::height_over_wall(w.surface(), curve, x)?;
        (h.mig() > told).then_some(h.lo > 0.0)
    };
    outside(place).is_some_and(|inner| tips().all(|x| outside(x) == Some(!inner)))
}

/// An upper bound on how far any point of `curve` over `t` is from `p`: the start's distance and
/// the length. `None` where the length has no finite bound.
pub(crate) fn farthest(curve: &Curve, t: Extent1d, p: Point3) -> Option<f64> {
    let start = curve.point(t.min()).distance(p);
    let length = curve.length_bracket(t, start).ok()?.upper;
    Some((start + length) * (1.0 + gamma(8))).filter(|x| x.is_finite())
}

/// Whether the edge `ed` of `side` bounds a wall that crosses the wall `f` of the other side in
/// two lines (PF6253, [`OwnCrossings`]): it meets `f` on those lines alone, and no stretch of it
/// lies on `f`, though between them it may stand within the coincidence of `f` all along. The same
/// for such a wall's rim and a chamfer past the other wall's rim at its level
/// ([`OwnCrossings::past_rim`]), and for an edge of that chamfer and the wall (PF6645); and for a
/// seam of a wall that leans to `f`'s (PF7793).
fn bounds_a_crossing(ix: &Index, side: Side, ed: Edge<'_>, f: FaceId) -> bool {
    ix.crossings.past_rim(side, ed.id(), f)
        || ix.crossings.edge(side, ed.id(), [f])
        || ed
            .fins()
            .any(|fin| ix.crossings.lines(side, fin.face, f).is_some())
}

/// The distance from `p` to the nearer end of the edge `ed` where that is within `reach`:
/// the foot there is outside the edge's interval, the end vertex's own coincidence, so
/// [`edge_foot`] does not give it; `p` is on the edge all the same. `None` for a collapsed
/// edge or with neither end within `reach`.
pub(crate) fn end_within(ed: Edge<'_>, p: Point3, reach: f64) -> Option<f64> {
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return None;
    };
    [interval.min(), interval.max()]
        .into_iter()
        .map(|t| (curve.point(t) - p).length())
        .filter(|&d| d <= reach)
        .min_by(f64::total_cmp)
}

/// The edge of `own`'s boundary that stands for a short cut on that face beside the edge's own end:
/// the piece of `curve` over `t`, a piece of an edge of the other operand, between the merged
/// points `ends` (row PF7587: a round's end 1.01e-5 past a crease, a plane's edge beside the
/// round's own end edge). [`edge_foot`] leaves a point within coincidence of a curved NURBS edge's
/// end to the edge's vertex, so to [`place`] the piece is inside the face, and [`judge`] keeps it as
/// a cut.
///
/// All of it is shown of the one edge it returns, or the cut is kept (`None`):
///
/// - an open curved NURBS edge, once on the face's boundary (no seam), one of whose ends the piece's
///   middle is within the edge's coincidence of, and which never turns a quarter from its chord,
///   so it comes by once;
/// - it holds the two points next to each other, with none of its own between them;
/// - the whole piece and the edge's whole stretch between those points are within twice the edge's
///   coincidence of the first point, and the two are proved within the coincidence of each other
///   all along ([`one_strip`]: just that stretch, no samples, no wider try);
/// - no other part of the face's boundary is in that ball ([`only_ends_at`]).
///
/// The edge's coincidence is of its own record and `acc`: the piece's edge's, and what bounds the
/// face all over ([`crate::contact::Parts::off_vertices`]). A wider vertex or another edge of the
/// face lends it nothing, wherever the piece is: it holds only near itself.
///
/// So the piece and the stretch bound a strip of the face with nothing in it, and the face cut
/// along the one or bounded by the other is the same.
// perf: per kept piece of an edge between two points the distance of its two points; the rest only
// for one no longer than two coincidences
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn boundary_beside(
    ops: Operands<'_>,
    ix: &Index,
    own: Of<'_>,
    (curve, t): (&Curve, Extent1d),
    [(i, a), (j, b)]: [(usize, &Point); 2],
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, BooleanError> {
    let k = usize::from(own.side == Side::B);
    let Some(rim) = ix.rims.get(k).and_then(|m| m.get(&own.face.id())) else {
        return Ok(None);
    };
    let apart = a.at.distance(b.at);
    if i == j || apart > 2.0 * ops.coincidence(rim.worst, acc) {
        return Ok(None);
    }
    let mid = curve.point(t.mid());
    for (e, reach) in rim.near(ops, mid, acc) {
        let Some(ed) = ops.of(own.side).edge(e) else {
            continue;
        };
        let EdgeShape::Curve {
            curve: edge,
            interval,
        } = ed.shape()
        else {
            continue;
        };
        let [v, w] = ed.ends();
        let ball = 2.0 * reach;
        if !matches!(edge, Curve::Nurbs(n) if n.degree() > 1)
            || v == w
            || !once_on(ed, own.face.id())
            || end_within(ed, mid, reach).is_none()
            || edge.tangent_cone(interval.min(), interval.max()).is_none()
        {
            continue;
        }
        let Some([s0, s1]) = next_on(ix, own.side, ed, interval, [i, j]) else {
            continue;
        };
        if only_ends_at(ops, ix, own, rim, (e, ball), [(i, a), (j, b)], acc)
            && one_strip((curve, t), edge, [s0, s1], (a.at, reach), budget, stop)
                .map_err(|err| curve_failed(err, e, own.side))?
        {
            return Ok(Some(e));
        }
    }
    Ok(None)
}

/// Whether the whole piece of `curve` over `t` and the whole stretch of `edge` from `s0`, beside
/// the piece's start, to `s1` are within twice `reach` of `p`, and proved within `reach` of each
/// other all along.
fn one_strip(
    (curve, t): (&Curve, Extent1d),
    edge: &Curve,
    [s0, s1]: [f64; 2],
    (p, reach): (Point3, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CurveError> {
    let ball = 2.0 * reach;
    Ok(curve.stays_within(t.min(), t.max(), p, ball)
        && edge.stays_within(s0, s1, p, ball)
        && curve.proved_along(edge, [t.min(), s0], [t.max(), s1], reach, budget, stop)?)
}

/// Whether the edge `ed` is on the boundary of `face` once: not a seam of it.
fn once_on(ed: Edge<'_>, face: FaceId) -> bool {
    ed.fins().filter(|fin| fin.face == face).count() == 1
}

/// Where the edge `ed` of `side` holds the merged points `i` and `j`, with none of its own between
/// them.
fn next_on(
    ix: &Index,
    side: Side,
    ed: Edge<'_>,
    interval: &Extent1d,
    [i, j]: [usize; 2],
) -> Option<[f64; 2]> {
    let mut cuts = ix.along(side, ed, interval);
    cuts.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
    cuts.windows(2).find_map(|w| match *w {
        [(s, p), (r, q)] if [p, q] == [i, j] => Some([s, r]),
        [(s, p), (r, q)] if [p, q] == [j, i] => Some([r, s]),
        _ => None,
    })
}

/// Whether no part of `own`'s boundary other than the edge `e` is in the ball `ball` about the
/// first of `ends`, but edges that come in to one of the two points: each once on the boundary,
/// holding one of the two points and none other there, with an end of its own outside the ball. Such
/// an edge does not run between the piece and `e`: it would cross the piece, which would be cut
/// there. An edge is taken to be in the ball where its box is.
fn only_ends_at(
    ops: Operands<'_>,
    ix: &Index,
    own: Of<'_>,
    rim: &Rim,
    (e, ball): (EdgeId, f64),
    [(i, a), (j, _)]: [(usize, &Point); 2],
    acc: Option<Accuracy>,
) -> bool {
    rim.near_by(ops, a.at, acc, ball)
        .into_iter()
        .filter(|&(x, _)| x != e)
        .all(|(x, _)| {
            let Some(ed) = ops.of(own.side).edge(x) else {
                return false;
            };
            let EdgeShape::Curve { curve, interval } = ed.shape() else {
                return false;
            };
            let far = |t: f64| curve.point(t).distance(a.at) > ball;
            let here: Vec<usize> = ix
                .along(own.side, ed, interval)
                .into_iter()
                .filter(|&(t, _)| !far(t))
                .map(|(_, p)| p)
                .collect();
            once_on(ed, own.face.id())
                && matches!(here[..], [p] if p == i || p == j)
                && (far(interval.min()) || far(interval.max()))
        })
}

/// Whether the merged point `q` is a pole of the other side's ball that the pair's one verdict
/// ([`vertex_on_edge`]) keeps apart from `side`'s edge `e`, though it may stand within the reach of it.
///
/// PF11783: a box's corner edge exactly the resolution beside a ball's pole crosses the ball `1e-14` farther
/// from it than that. The two are two points, and the box's wall cuts the ball along the arc between
/// them. Read again by its distance to the edge, the pole was on the edge and the arc ran along it.
// perf: the vertex's faces for an end the merge does not hold on the edge; for a pole one foot more
// and its closed forms.
fn pole_off_edge(
    ops: Operands<'_>,
    q: &Point,
    (side, e): (Side, EdgeId),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let other = side.other();
    let [a, b] = &q.on;
    let on = match other {
        Side::A => a,
        Side::B => b,
    };
    let pole = on.iter().find_map(|o| match *o {
        On::Vertex(v) => pole_of(ops.of(other), v).map(|_| v),
        On::Edge { .. } | On::Face { .. } => None,
    });
    let Some(v) = pole else {
        return Ok(false);
    };
    Ok(!held_on(ops, q, side, e) && vertex_on_edge(ops, other, v, e, budget, stop)?.is_none())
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
/// no contact is lost. The piece leaves the edge before the face where the face leans on it (a
/// tapered wall's foot rim is `1 / cos(lean)` as far as the wall), and whether it still ends on
/// the edge at the last place on the face is the pin's reading of an end left unclassified
/// ([`ends_along`], row PF8602): it owes [`Owed::RunAlongSampled`], as the piece between is read
/// at samples. A stub that leaves edge and face together at one of the edge's vertices ends on
/// that vertex ([`leaves_at_vertex`]). `false` where neither says so, where the end itself is on
/// the face, and where no place of the piece beside it is within `read` of the edge.
///
/// On the face is within the coincidence of it, not within `read`: stage 2's window closes
/// anywhere between the two, by the gap of the net it read the face through, and an end there
/// has left the face. Held to `read`, whether two touching walls joined hung on how closely
/// their nets were fitted.
///
/// `held` is whether the merge holds the piece's other end: the pin reads no piece so whose ends
/// are both unclassified.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn left_at_rim(
    ops: Operands<'_>,
    ix: &Index,
    of: Of<'_>,
    e: EdgeId,
    curve: &Curve,
    t: Extent1d,
    (end, held): (f64, bool),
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
    let from_face = |t: f64, budget: &mut Budget| -> Result<f64, BooleanError> {
        Ok(surface_foot(of.face, of.side, curve.point(t), budget, stop)?.2)
    };
    let beside = |t: f64, budget: &mut Budget| -> Result<bool, BooleanError> {
        Ok(
            on_rim_within(ix, of.side, ed, curve.point(t), read, budget, stop)?
                && from_face(t, budget)? <= read,
        )
    };
    let EdgeShape::Curve {
        curve: rim,
        interval,
    } = ed.shape()
    else {
        return Ok(false);
    };
    // the pin's `xsect_tol_3d_from_zones`: the sum of the two zones
    let zone = |a| crate::planes::zone(ops, a);
    let band = zone(recorded(ed.accuracy())) + zone(acc);
    let vertices = [interval.min(), interval.max()].map(|v| rim.point(v));
    let stub = |a: f64, b: f64| {
        leaves_at_vertex(vertices, [a, b].map(|t| curve.point(t)), [read, one, band])
    };
    let along = |at: f64, budget: &mut Budget| -> Result<bool, BooleanError> {
        if !held {
            return Ok(false);
        }
        let other = if end > t.mid() { t.min() } else { t.max() };
        let runs = ends_along(curve, [other, at], (rim, *interval), band, budget, stop)
            .map_err(|x| curve_failed(x, ed.id(), of.side))?;
        if runs {
            ix.owe_run(of.side, e);
        }
        Ok(runs)
    };
    ends_beside(t, end, [read, one], budget, beside, from_face, stub, along)
}

/// Whether a piece whose last place within `read` of an edge is `rim`, and whose last within
/// `read` of the face is `exit`, ends on one of the edge's `vertices`: a stub, whichever way it
/// runs. The pin has such an end classified to the vertex before it asks its other tests
/// ([`ends_along`]), and a vertex of the edge is on the edge. Both places are at the one vertex,
/// `rim` within `read` of it and `exit` within `band` (or `read`, where that is wider), and they
/// are one place, within the coincidence `one`.
///
/// `rim` is found by halving down to the last double within `read` of the edge, and the edge's nearest
/// point may be a rounding beside its vertex: a pocket's round ended at z -1.9999999999999996, its
/// edge ran on at -2, and the hole's seam was last beside the edge 4e-16 past `read` from the vertex.
/// So the vertex is read with the rounding of the copies ([`scx_num::tol::rounding_of_copies`]).
pub(crate) fn leaves_at_vertex(
    vertices: [Point3; 2],
    [rim, exit]: [Point3; 2],
    [read, one, band]: [f64; 3],
) -> bool {
    let size = |p: &Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
    rim.distance(exit) <= one
        && vertices.iter().any(|v| {
            let rounding = scx_num::tol::rounding_of_copies(size(v).max(size(&rim))).mm();
            v.distance(rim) <= read + rounding && v.distance(exit) <= band.max(read)
        })
}

/// Whether the piece of `curve` from `other`, an end on the edge, to `at` ends on the edge along
/// `rim` over `over`, though nothing placed that end there: the pin's reading of an interval end
/// its edge intersections left unclassified (`CurveClassification::ends_on_edge`, with
/// `tangent_to_edge_at_ends`). The end stands
/// - within `band` of the edge, its foot inside it;
/// - farther than `band` from both of the edge's vertices, on one of which it would be else;
/// - and the curve is parallel to the edge, either way, at both ends of the piece
///   ([`are_parallel`]). That keeps out a piece crossing the edge at its other end: one so short
///   lies within the band whatever its angle.
///
/// Each tangent is read from inside the piece, and on the edge from the foot towards the other
/// one. That the piece between stays in the band the pin proves (`piece_within_band`); here
/// [`judge`]'s samples say it, and the caller owes for it.
// perf: two feet on the edge, only for an open end past the distance it was read at.
pub(crate) fn ends_along(
    curve: &Curve,
    [other, at]: [f64; 2],
    (rim, over): (&Curve, Extent1d),
    band: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CurveError> {
    let p = curve.point(at);
    if [over.min(), over.max()]
        .into_iter()
        .any(|v| rim.point(v).distance(p) <= band)
    {
        return Ok(false);
    }
    let end = rim.invert_within(p, Some(&over), budget, stop)?;
    if !end.is_inside() || end.foot().distance >= band {
        return Ok(false);
    }
    let end = end.foot().at;
    let start = rim
        .invert_within(curve.point(other), Some(&over), budget, stop)?
        .foot()
        .at;
    if start == end {
        return Ok(false);
    }
    // The tangent at `x`, read on the side of `to`.
    let towards = |c: &Curve, x: f64, to: f64| {
        let side = if x < to {
            Approach::Above
        } else {
            Approach::Below
        };
        let [d] = c.jet::<1>(x, side).d;
        d
    };
    let parallel = |x: f64, to: f64, s: f64, s_to: f64| {
        are_parallel(
            towards(curve, x, to),
            towards(rim, s, s_to),
            PARALLEL_ANGLE_RAD,
        )
    };
    Ok(parallel(other, at, start, end) && parallel(at, other, end, start))
}

/// [`left_at_rim`] on its tests, at the distances `read` and the coincidence `one`: `beside`,
/// whether the curve's point is within `read` of the edge and the face; `from_face`, its distance
/// from the face; `stub`, whether the piece whose last places within `read` of the edge and of
/// the face are the two given ends on a vertex of the edge; and `along`, whether the piece that
/// ends at the last place on the face ends on the edge there. That place may lie before the last
/// beside the edge, which is within `read` of the face and not always on it; a piece with no
/// place on the face is not taken.
#[expect(clippy::too_many_arguments, reason = "the end's tests, one by one")]
pub(crate) fn ends_beside<E>(
    t: Extent1d,
    end: f64,
    [read, one]: [f64; 2],
    budget: &mut Budget,
    beside: impl Fn(f64, &mut Budget) -> Result<bool, E>,
    from_face: impl Fn(f64, &mut Budget) -> Result<f64, E>,
    stub: impl Fn(f64, f64) -> bool,
    along: impl Fn(f64, &mut Budget) -> Result<bool, E>,
) -> Result<bool, E> {
    if beside(end, budget)? {
        return Ok(true);
    }
    let off = from_face(end, budget)?;
    if off <= one {
        return Ok(false);
    }
    // The last of `judge`'s samples before the end.
    let step = t.length() / f64::from(1_u32 << REFINE);
    let (from, other) = if end > t.mid() {
        (end - step, t.min())
    } else {
        (end + step, t.max())
    };
    if !beside(from, budget)? {
        return Ok(false);
    }
    let rim = last(from, end, |t| beside(t, budget))?;
    if off > read {
        let exit = last(rim, end, |t| Ok(from_face(t, budget)? <= read))?;
        if stub(rim, exit) {
            return Ok(true);
        }
    }
    // Where the piece leaves the face: between the latest of these on it and the one after.
    let mut after = end;
    for on in [rim, from, other] {
        if from_face(on, budget)? <= one {
            let at = last(on, after, |t| Ok(from_face(t, budget)? <= one))?;
            return along(at, budget);
        }
        after = on;
    }
    Ok(false)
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

/// Whether `p` lies outside one of `faces`. Every face is asked: a boundary of one, as a cone's
/// seam near its apex, says nothing of the others, so the answer does not hang on their order.
fn outside_one(
    ops: Operands<'_>,
    ix: &Index,
    faces: &[Of<'_>],
    p: Point3,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for of in faces {
        if let Place::Outside = place(ops, ix, *of, p, acc, Want::First, budget, stop)? {
            return Ok(true);
        }
    }
    Ok(false)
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
    (acc, from, flats): (Option<Accuracy>, Option<Source<'_>>, Option<&Flats>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Verdict, BooleanError> {
    // From each end: the merge may hold a point on an edge it is beyond coincidence of.
    // (each end at its merged point where it has one, as `judge` reads it)
    let [p, q] = [(t.min(), ends[0]), (t.max(), ends[1])]
        .map(|(end, at)| at.map_or_else(|| curve.point(end), |m| m.at));
    for (start, to, from_at, at) in [(p, q, ends[0], ends[1]), (q, p, ends[1], ends[0])] {
        for of in faces {
            let place = place(ops, ix, *of, start, acc, Want::All, budget, stop)?;
            let Place::Boundary(edges) = place else {
                continue;
            };
            for (e, _) in edges {
                if walls_cross(ops, ix, faces, from, (of.side, e), false) {
                    continue;
                }
                let mut pole = false;
                for q in [from_at, at].into_iter().flatten() {
                    pole |= pole_off_edge(ops, q, (of.side, e), budget, stop)?;
                }
                if pole {
                    continue;
                }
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
    // A middle on a rim of one face, within the rounding of the copies (`rounding_of_copies`),
    // and within coincidence of a rim of every other: the uv test there reads which side of
    // the rim the point is on, a rounding's choice (PF3006: a thread's rim 1e-13 under a
    // piece's middle read Outside, and Inside 3e-12 along, where the march's end moved; kept,
    // the piece doubled the rod's own edge and the imprint's trace refused the rod's wall).
    // Such a piece is that rim, not a section, and is read along it. In practice that is a
    // Drop: stage 2's spans carry the rim, so the consumer's stretch of it adds nothing (on
    // every piece the rule was seen to take, wedge-review-2: 94 of 94). A stretch would
    // stand for the piece only where stage 2 left none of the rim, which no known case
    // reaches. A middle merely within coincidence of both rims (a sliver from rim to rim)
    // is a section, decided by its uv as before. The feet the rims are read by are recorded
    // as owed only where the rule takes the piece; else the piece goes to the uv test as if
    // the rule had not looked.
    // Where the middle is inside another of the faces, the piece is a rim only if the whole of it lies
    // on that rim's curve ([`lies_on`]) and neither body's edges run on past its ends
    // ([`edges_end_there`]): a wall's edge that runs over the other body's face (PF9751).
    // Two drilled parts lapped by 9e-6: their partitions are one plane within the coincidence, while
    // their edges in the bore stand 1.7e-5 apart, for the bore meets them at a slant. One end of an edge's
    // own section was merged with the other part's vertex and the other end was not, so no edge held
    // both, and the uv test read the middle on the wall's boundary: `UndecidedSpan`.
    // perf: one place per face, only for a piece no end decides that reaches its middle.
    let size = [middle.x, middle.y, middle.z]
        .into_iter()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let rounding = scx_num::tol::rounding_of_copies(size).mm();
    let mut rims: Option<(Side, EdgeId, f64)> = None;
    let mut inside = false;
    let mut owed = Vec::new();
    for of in faces {
        let placed = place_owing(
            ops,
            ix,
            *of,
            middle,
            acc,
            Want::All,
            &mut owed,
            budget,
            stop,
        );
        if placed.is_err() {
            // a refusal after a foot reads that foot's edge, as [`place`] records it
            ix.feet
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .extend(owed.drain(..));
        }
        let edges = match placed? {
            Place::Boundary(edges) => edges,
            Place::Inside => {
                inside = true;
                continue;
            }
            Place::Outside | Place::Near => {
                rims = None;
                break;
            }
        };
        for (e, d) in edges {
            if rims.is_none_or(|(_, _, n)| d < n) {
                rims = Some((of.side, e, d));
            }
        }
    }
    if let Some((side, e, d)) = rims
        && d <= rounding
        && (!inside
            || lies_on(ops, side, e, curve, t, rounding)
                && edges_end_there(ops, faces, (curve, t), ends, (side, e), budget)?)
    {
        ix.feet
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .extend(owed);
        return Ok(Verdict::Along(side, e));
    }
    let mut on = None;
    for of in faces {
        match face_foot(of.face, of.side, middle, budget, stop)?.side {
            Some(UvSide::Inside) => {}
            Some(UvSide::Outside) => return Ok(Verdict::Drop),
            side => {
                if past_net_end(side, *of, middle, flats, rounding, budget, stop)? {
                    return Ok(Verdict::Drop);
                }
                on.get_or_insert(*of);
            }
        }
    }
    on.map_or(Ok(Verdict::Keep), |of| Err(undecided(of)))
}

/// Whether the net of `of` is proved to end short of the section of two nets read as planes
/// (`flats`) at `middle`, whose foot on the face reads `side`: it has no place as near `middle` as
/// that section passes ([`Flats::off`]), by more than `rounding`.
///
/// A plane runs on past its face's edge, and a point past it reads `Outside`. A net ends there, and
/// the nearest place it has is on its own side, `Near` however far off the point is; so its distance
/// decides (PF7581: two turned cubes on nets, a piece past the face's edge by 5e-6).
///
/// `false`, and the piece undecided, wherever that is not proved: at the bound or within it, for any
/// curve whose distance from the faces' section is not known here (a traced or fitted one, a closed
/// form of other walls, a stage-2 span, which may stand its whole reach off the face), and for a foot
/// whose side the face's boundary did not tell (`None`).
// perf: one more search of the net, only for a middle read `Near` on two faces read as planes.
fn past_net_end(
    side: Option<UvSide>,
    of: Of<'_>,
    middle: Point3,
    flats: Option<&Flats>,
    rounding: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (Some(UvSide::Near), Some(off)) = (side, flats.and_then(|f| f.off(middle))) else {
        return Ok(false);
    };
    let near = net_within(middle, off, of.face.surface(), rounding, budget, stop).map_err(|e| {
        BooleanError::of_surface(
            e,
            of.side.operand(),
            of.face.id(),
            crate::error::NurbsSite::SurfaceFoot,
        )
    })?;
    Ok(near == Some(false))
}

/// The planes a pair's two faces were read as, at least one of them a net, and how far in mm each
/// face may stand from its plane: the reading's bound and the face's own accuracy.
#[derive(Debug, Clone, Copy)]
struct Flats {
    planes: [scx_surface::Plane; 2],
    gaps: [f64; 2],
}

impl Flats {
    /// The walls of a pair's reading, where both are planes.
    fn of(walls: &[Surface; 2], acc: [Option<Accuracy>; 2]) -> Option<Self> {
        let [Surface::Plane(a), Surface::Plane(b)] = walls else {
            return None;
        };
        Some(Self {
            planes: [*a, *b],
            gaps: acc.map(|a| a.map_or(0.0, |a| a.length().mm())),
        })
    }

    /// How far from `p` the faces' section may pass, at most, in the plane through `p` square to the
    /// planes' line: a place of both faces there is within its gap of each plane, so within the gap
    /// and `p`'s own distance from it of the plane through `p` ([`planes_shift`]). It is of the point
    /// asked and not of the curve it was read from, so what the curve was rounded or moved by is in it.
    /// `None` where the planes are parallel or the bound is past the doubles.
    fn off(&self, p: Point3) -> Option<f64> {
        let far = |q: &scx_surface::Plane, gap: f64| {
            let (o, n) = (q.frame().origin(), Vec3::from(q.frame().z()));
            let d = (Ivl::from(p.x) - Ivl::from(o.x)) * Ivl::from(n.x)
                + (Ivl::from(p.y) - Ivl::from(o.y)) * Ivl::from(n.y)
                + (Ivl::from(p.z) - Ivl::from(o.z)) * Ivl::from(n.z);
            (Ivl::from(gap) + Ivl::from(d.mag())).hi
        };
        let ([a, b], [ga, gb]) = (&self.planes, self.gaps);
        planes_shift(
            [a, b].map(|q| q.frame().z().into()),
            [far(a, ga), far(b, gb)],
        )
    }
}

/// Whether the edge `e` of `side` and the other body's edges end together at both `ends` of the piece
/// `curve` over `t`: the merge holds the end on `e`, or at a vertex of the other body's face, and
/// there no edge of that face, or of the faces `e` bounds, runs on the way the piece came
/// ([`runs_on_past`]). Where the merge does not hold the end on `e` itself, `e` is read at the end it
/// runs to the same way, which must stand beside the piece's ([`end_beside`]), else `e` goes on.
///
/// Where one body's rim goes on past the other's end (a whole rim beside one cut by a slot), the two
/// leave a lens under the resolution between them there, in no face; the piece stays undecided. A
/// vertex alone is no end: a whole rim may be stored as two arcs, or start at a seam.
fn edges_end_there(
    ops: Operands<'_>,
    faces: &[Of<'_>],
    (curve, t): (&Curve, Extent1d),
    ends: [Option<&Point>; 2],
    (side, e): (Side, EdgeId),
    budget: &mut Budget,
) -> Result<bool, BooleanError> {
    let Some(rim) = ops.of(side).edge(e) else {
        return Ok(false);
    };
    let reach = ops.coincidence(None, None);
    let own_faces: Vec<FaceId> = rim.fins().map(|u| u.face).collect();
    let other_faces: Vec<FaceId> = faces
        .iter()
        .filter(|f| f.side != side)
        .map(|f| f.face.id())
        .collect();
    for (q, at_min) in ends.into_iter().zip([true, false]) {
        let Some(q) = q else {
            return Ok(false);
        };
        let Some(out) = leaving(curve, t, at_min).map(|d| -d) else {
            return Ok(false);
        };
        let [a, b] = &q.on;
        let (own, others) = match side {
            Side::A => (a, b),
            Side::B => (b, a),
        };
        let mut met = held_on(ops, q, side, e);
        for o in others {
            match runs_on_past(ops.of(side.other()), &other_faces, o, out, budget)? {
                Some(true) => return Ok(false),
                Some(false) => met |= matches!(o, On::Vertex(_)),
                None => {}
            }
        }
        if !met {
            return Ok(false);
        }
        for o in own {
            if runs_on_past(ops.of(side), &own_faces, o, out, budget)? == Some(true) {
                return Ok(false);
            }
        }
        if held_on(ops, q, side, e) {
            continue;
        }
        // Another edge of the rim's faces there says nothing of where the rim itself stops.
        let EdgeShape::Curve { curve, interval } = rim.shape() else {
            return Ok(false);
        };
        let Some(end) = end_beside(curve, *interval, q.at, out, reach) else {
            return Ok(false);
        };
        let Some(&v) = rim.ends().get(end) else {
            return Ok(false);
        };
        if runs_on_past(ops.of(side), &own_faces, &On::Vertex(v), out, budget)? != Some(false) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The end (0 the start, 1 the finish) that `curve` over `t` comes to, going from beside `q` the way `out`,
/// if it stands beside `q`: within `reach` of it along the line, or along the circle's tangent. How far off
/// the curve `q` stands is not asked. For a line and a circle, else `None`.
///
/// On a circle a small offset along the tangent is had on the far side too. So the way and the offset
/// are read about the axis, and an offset of an eighth of a turn or more is refused. What `reach` bounds
/// is the offset along the tangent on the near side, the radius times the sine of the turn between the two;
/// the arc between them is a little longer.
fn end_beside(curve: &Curve, t: Extent1d, q: Point3, out: Vec3, reach: f64) -> Option<usize> {
    let at = |on: bool| if on { (1, t.max()) } else { (0, t.min()) };
    match curve {
        Curve::Line(l) => {
            let d = l.direction();
            let (end, s) = at(d.dot(out) > 0.0);
            ((q - curve.point(s)).dot(d).abs() <= reach * d.length()).then_some(end)
        }
        Curve::Circle(c) => {
            let f = c.frame();
            let flat = |v: Vec3| (v.dot(f.x().as_vec()), v.dot(f.y().as_vec()));
            let turn = |(a, b): (f64, f64), (g, h): (f64, f64)| a * h - b * g;
            let from = flat(q - f.origin());
            let (end, s) = at(turn(from, flat(out)) * c.sense().sign() > 0.0);
            let to = flat(curve.point(s) - f.origin());
            let (along, off) = (from.0 * to.0 + from.1 * to.1, turn(from, to).abs());
            (along > off && off <= reach * fmath::hypot(from.0, from.1)).then_some(end)
        }
        _ => None,
    }
}

/// Whether an edge of one of `faces`, faces of `body`, runs on in the direction `out` from the place
/// `on`: the edge the place is inside of, or one that starts at its vertex, within the angle of
/// parallel directions ([`PARALLEL_ANGLE_RAD`]). An edge that does not tell counts as one that does: a
/// closed one, one with no curve of its own or no direction there. `None` where no edge of theirs
/// is there. Reads the edges at the vertex alone, each charged.
fn runs_on_past(
    body: &scx_brep::Brep,
    faces: &[FaceId],
    on: &On,
    out: Vec3,
    budget: &mut Budget,
) -> Result<Option<bool>, BooleanError> {
    let along = |d: Vec3| are_parallel(d, out, PARALLEL_ANGLE_RAD);
    let theirs = |x: &Edge<'_>| x.fins().any(|u| faces.contains(&u.face));
    match *on {
        On::Face { .. } => Ok(None),
        On::Edge { edge, t } => {
            budget.charge(1)?;
            let Some(x) = body.edge(edge).filter(|x| theirs(x)) else {
                return Ok(None);
            };
            let [first, last] = x.ends();
            let curve = match x.shape() {
                EdgeShape::Curve { curve, .. } if first != last => curve,
                _ => return Ok(Some(true)),
            };
            let [d] = curve.jet_over::<f64, 1>(t, Approach::Above).d;
            Ok(Some(
                d.normalized()
                    .is_none_or(|d| along(scx_num::math::UnitVec3::as_vec(d))),
            ))
        }
        On::Vertex(v) => {
            let Some(vertex) = body.vertex(v) else {
                return Ok(None);
            };
            let mut found = None;
            for x in vertex.edges() {
                budget.charge(1)?;
                if !theirs(&x) {
                    continue;
                }
                let [first, last] = x.ends();
                let on = match x.shape() {
                    EdgeShape::Curve { curve, interval } if first != last => {
                        leaving(curve, *interval, first == v)
                            .is_none_or(|d| d.dot(out) > 0.0 && along(d))
                    }
                    _ => true,
                };
                if on {
                    return Ok(Some(true));
                }
                found = Some(false);
            }
            Ok(found)
        }
    }
}

/// The unit direction in which `curve` over `t` leaves its lower end, or its upper one.
fn leaving(curve: &Curve, t: Extent1d, at_min: bool) -> Option<Vec3> {
    let (t, sign, from) = if at_min {
        (t.min(), 1.0, Approach::Above)
    } else {
        (t.max(), -1.0, Approach::Below)
    };
    let [d] = curve.jet_over::<f64, 1>(t, from).d;
    (d * sign).normalized().map(scx_num::math::UnitVec3::as_vec)
}

/// Whether every point of `curve` over `t` lies within `reach` of the curve of the edge `e`, carried
/// on past its ends: a bound, for two lines ([`line_gap`]) and two circles ([`arc_gap`]). `false`
/// for any other pair.
fn lies_on(
    ops: Operands<'_>,
    side: Side,
    e: EdgeId,
    curve: &Curve,
    t: Extent1d,
    reach: f64,
) -> bool {
    let Some(EdgeShape::Curve { curve: rim, .. }) = ops.of(side).edge(e).map(Edge::shape) else {
        return false;
    };
    match (curve, rim) {
        (Curve::Line(a), Curve::Line(b)) => line_gap(a, t, b) <= reach,
        (Curve::Circle(a), Curve::Circle(b)) => arc_gap(a, t, b) <= reach,
        _ => false,
    }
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
                on_surfaces: c.on_surfaces.map(|d| d + Length::from_mm(moved)),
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
/// A stub at an open end proved to stay within `reach` of the next cut is dropped (the cut is
/// the end): a span's `reach` is [`Span::stub`]. Ends within `reach` of each other are not
/// enough: a whole turn open by less is no stub (PF2812).
fn pieces(
    curve: &Curve,
    span: Extent1d,
    closed: bool,
    period: f64,
    cuts: &[(f64, usize)],
    reach: f64,
) -> Vec<(Extent1d, [Option<usize>; 2])> {
    let mut out = Vec::new();
    // PF4071: no piece reaches past a NURBS curve's knot range, an open curve's either: its
    // span, or a cut at a vertex's foot on its end, can be an ulp past the range (the trace's
    // span summed apart from the fit's knots), and an edge past it is refused (PF1769).
    let piece = |a: f64, b: f64| match curve.domain() {
        ParamDomain::Bounded(d) => Extent1d::new(a.max(d.min()), b.min(d.max())),
        _ => Extent1d::new(a, b),
    };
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
        let stub = at.1.is_none() && curve.stays_within(t, at.0, curve.point(t), reach);
        if !stub && let Some(e) = piece(at.0, t) {
            out.push((e, [at.1, Some(i)]));
        }
        at = (t, Some(i));
    }
    let end = span.max();
    let stub = at.1.is_some() && curve.stays_within(at.0, end, curve.point(at.0), reach);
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

/// Whether the merged point `p` holds the curve's place `curve(t)`, its oblique cut: the
/// pin's lookup of the proto vertex that holds a curve's end (`find_or_create_proto_vertex`:
/// `find_proto_vertex_within_if` over the end's `crossing_region`, then
/// `find_proto_vertex_holding` with `is_same_edge_face_crossing`), read at the one place an
/// oblique cut is taken. The place `q` holds where
/// - it lies within the section tolerance of `p` ([`Resolution::xsect`](scx_num::units::Resolution::xsect),
///   the proto vertex's ball);
/// - or `q` is a crossing of an edge `e` bounding one of the curve's faces with the other
///   face (the curve's end classifies onto `e`: `q` within the edge's section tolerance, twice
///   its record or the zone, of a point inside it; a foot at an end of `e` is that end's
///   vertex, whose ball is the first case), and `p`
///   lies in that crossing's region (`crossing_region`, `DeclaredContact::of_crossing`): along
///   `e`'s tangent within the reach the tolerance over the sine of the crossing's angle gives
///   ([`Curve::crossing_reach`]; the capture distance where none is proved or it is longer),
///   across it within the tolerance and `e`'s stray from its tangent there
///   ([`Curve::stray_from_line`]; the capture ball where that is not enclosed);
/// - or `p` is itself a crossing of the same edge with the same face (`p` on `e` and in the
///   other face), and the piece of `e` between the two lies inside the band that puts a point
///   of that face on the edge (the pin's `xsect_tol_3d_from_zones` of the zone and the edge's
///   width: its record, or `p`'s gap where wider, at most `LOCAL_TOLERANCE_RATIO` zones)
///   ([`crate::points::piece_near`], the pin's `edge_piece_in_face_band`), `e` crossing the
///   face at both ends (sine at least the pin's `COINCIDENT_TANGENT_SINE`).
///
/// Anything else is a place of its own, and the curve runs on past `p` (PF5238: a notched
/// wall's corner 8.6e-6 off a drafted side 6.8 degrees from it, 7.1e-5 above the two's
/// section and on no edge the section crosses; cut there, the section ran up to the corner
/// and back, a jog whose volume, 1.5e-11 at the notch 5e-5 wide, the removal it was recorded
/// as, 1.6e-13, did not bound; the pin keeps the section straight from 2.4e-5 off). A point
/// on no edge or vertex (two faces' contact alone) has no class in the pin's lookup and keeps
/// its cut.
///
/// perf: for a point cut obliquely past the ball only, one foot per rim edge of the two faces
/// whose box comes within the band of `q`, and a crossing reach per edge `q` lies on.
fn holds_crossing(
    ops: Operands<'_>,
    p: &Point,
    of: &[Of<'_>; 2],
    curve: &Curve,
    span: Extent1d,
    t: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    /// The pin's `LOCAL_TOLERANCE_RATIO`: the most a local tolerance may be, in zones.
    const LOCAL_TOLERANCE_RATIO: f64 = 1000.0;
    /// The pin's `COINCIDENT_TANGENT_SINE`: below it an edge runs in the face, not across.
    const COINCIDENT_TANGENT_SINE: f64 = 0.017;
    let q = curve.point(t);
    let res = ops.a.resolution();
    let (zone, xsect) = (res.zone().mm(), res.xsect().mm());
    if q.distance(p.at) <= xsect {
        return Ok(true);
    }
    if p.on.iter().flatten().all(|o| matches!(o, On::Face { .. })) {
        return Ok(true);
    }
    let limit = ops.capture();
    let tol = xsect + p.gap;
    for (i, x) in of.iter().enumerate() {
        let Some(y) = of.get(1 - i) else {
            continue;
        };
        let (side, other) = (x.side, y.side);
        let on_of = |s: Side| {
            p.on.get(usize::from(s == Side::B))
                .map_or(&[][..], Vec::as_slice)
        };
        let (on_side, on_other) = (on_of(side), on_of(other));
        let in_face = on_other
            .iter()
            .any(|o| matches!(*o, On::Face { face, .. } if face == y.face.id()));
        let mut seen: Vec<EdgeId> = Vec::new();
        for lp in x.face.loops() {
            for u in lp.uses() {
                let ed = u.edge();
                if seen.contains(&ed.id()) {
                    continue;
                }
                seen.push(ed.id());
                let EdgeShape::Curve {
                    curve: ec,
                    interval,
                } = ed.shape()
                else {
                    continue;
                };
                let own = recorded(ed.accuracy()).map_or(zone, |a| a.length().mm().max(zone));
                // `q` on the edge: within the edge's section tolerance of a point inside it
                let on = 2.0 * own;
                if ed
                    .bounding_box()
                    .is_some_and(|bx| !bx.contains_point(q, on))
                {
                    continue;
                }
                budget.charge(1)?;
                let s = foot_within(ec, interval, q, budget, stop)
                    .map_err(|x| curve_failed(x, ed.id(), side))?;
                // (a foot at an end is that end's vertex: its ball, read above)
                if !(interval.min() < s && s < interval.max()) || ec.point(s).distance(q) > on {
                    continue;
                }
                let band = 2.0 * (zone + own.max(p.gap.min(LOCAL_TOLERANCE_RATIO * zone)));
                // `p` in the crossing's region
                let fail = |x| curve_failed(x, ed.id(), side);
                if let Some(along) = ec
                    .tangent_dir(s, Approach::Above)
                    .map(scx_num::math::UnitVec3::as_vec)
                {
                    let reach = curve
                        .crossing_reach(t, ec, s, q, xsect, stop)
                        .map_err(fail)?
                        .map_or(limit, |r| r.min(limit));
                    let w = p.at - q;
                    let a = w.dot(along);
                    let inside = match ec.stray_from_line(s, along, q, reach, stop).map_err(fail)? {
                        Some(stray) => {
                            a.abs() <= reach + tol && (w - along * a).length() <= tol + stray
                        }
                        None => w.length() <= limit + tol,
                    };
                    if inside {
                        return Ok(true);
                    }
                }
                // `p` the same edge's crossing of the same face
                let Some(tp) = on_side.iter().find_map(|o| match *o {
                    On::Edge { edge, t } if edge == ed.id() => Some(t),
                    _ => None,
                }) else {
                    continue;
                };
                if !in_face {
                    continue;
                }
                let crosses = |at: f64, budget: &mut Budget| -> Result<bool, BooleanError> {
                    let (uv, _, _) = surface_foot(y.face, other, ec.point(at), budget, stop)?;
                    let n = y.face.surface().normal(uv, [Approach::Above; 2]);
                    let d = ec.tangent_dir(at, Approach::Above);
                    Ok(matches!((n, d), (Some(n), Some(d))
                        if d.as_vec().dot(n.as_vec()).abs() >= COINCIDENT_TANGENT_SINE))
                };
                if !crosses(tp, budget)? || !crosses(s, budget)? {
                    continue;
                }
                let near = |at: Point3, budget: &mut Budget| -> Result<f64, BooleanError> {
                    Ok(surface_foot(y.face, other, at, budget, stop)?.2)
                };
                if crate::points::piece_near(ec, (tp, s), band, &near, budget)
                    .map_err(|x| x.into_boolean(ed.id(), side))?
                {
                    return Ok(true);
                }
            }
        }
    }
    edge_point_holds_end(ops, p, of, curve, span, tol, budget, stop)
}

/// Whether `p`, a point of an edge `e` of one side in a face of the other and on nothing else
/// there (no curve fixes it: the pin's face pair's single point), holds the curve's end on
/// `e`: the pin's `crossing_region` with no crossing, whose reach along the edge is the
/// capture distance (the edge crosses the face's surface at an angle nothing encloses), across
/// it the tolerance `tol` and `e`'s stray from its tangent within that reach
/// ([`Curve::stray_from_line`]; the capture ball where that is not enclosed). The curve's end
/// is where it leaves its face bounded by `e` across `e` (the pin classifies the end onto the
/// edge by the face's trims, and its point is the edge's): a place where the curve comes
/// within `e`'s section tolerance of `e` ([`Curve::meetings`]), read at `e`'s point. Only a
/// found meeting holds; one not found leaves the curve's place its own.
///
/// PF5238: a thread's edge grazing a cylinder (ladder/06-threads/023-external-1-2-npt#6)
/// touches it at one parameter, and the section of the cylinder with the thread's flank meets
/// the edge 2.1e-3 along it, 5.8e-5 from the touch; the pin makes one vertex of the two.
///
/// perf: only for a point cut obliquely past the ball whose other holds failed: one meeting
/// search of the curve with each such edge of `p`.
#[allow(
    clippy::too_many_arguments,
    reason = "the point, the curve's faces, the curve and its span, the tolerance, the budget"
)]
fn edge_point_holds_end(
    ops: Operands<'_>,
    p: &Point,
    of: &[Of<'_>; 2],
    curve: &Curve,
    span: Extent1d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let zone = ops.a.resolution().zone().mm();
    let limit = ops.capture();
    for x in of {
        let k = usize::from(x.side == Side::B);
        let (Some(own_on), Some(other_on)) = (p.on.get(k), p.on.get(1 - k)) else {
            continue;
        };
        let single = !other_on.is_empty()
            && other_on.iter().all(|o| matches!(o, On::Face { .. }))
            && !own_on.iter().any(|o| matches!(o, On::Vertex(_)));
        if !single {
            continue;
        }
        for o in own_on {
            let On::Edge { edge, t: sp } = *o else {
                continue;
            };
            let bounds = x
                .face
                .loops()
                .any(|lp| lp.uses().any(|u| u.edge().id() == edge));
            let Some(ed) = ops.of(x.side).edge(edge).filter(|_| bounds) else {
                continue;
            };
            let EdgeShape::Curve {
                curve: ec,
                interval,
            } = ed.shape()
            else {
                continue;
            };
            let fail = |e| curve_failed(e, edge, x.side);
            let Some(along) = ec
                .tangent_dir(sp, Approach::Above)
                .map(scx_num::math::UnitVec3::as_vec)
            else {
                continue;
            };
            let stray = ec
                .stray_from_line(sp, along, p.at, limit, stop)
                .map_err(fail)?;
            let own = recorded(ed.accuracy()).map_or(zone, |a| a.length().mm().max(zone));
            let met = match curve.meetings(span, ec, *interval, 2.0 * own, budget, stop) {
                Ok(m) => m,
                Err(CurveError::Exhausted(e)) => return Err(BooleanError::of_budget(e)),
                Err(CurveError::Stopped) => return Err(BooleanError::Cancelled),
                // A range or weight the search does not take: no end found.
                Err(_) => continue,
            };
            for m in &met.meets {
                let s = match *m {
                    Meeting::Point { t, .. } => t[1],
                    Meeting::Overlap { over, .. } => over[1].clamp_value(sp),
                };
                let w = ec.point(s) - p.at;
                let a = w.dot(along);
                let inside = match stray {
                    Some(stray) => {
                        a.abs() <= limit + tol && (w - along * a).length() <= tol + stray
                    }
                    None => w.length() <= limit + tol,
                };
                if inside {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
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
/// pass through the joint). The two end control points become one: they are the one point
/// the two meet at, or within the gap the caller states ([`joint_gap`]). Where they differ
/// the joint is the end whose leg (to its neighbour) is the shorter, as [`shut`] closes a
/// loop: the other leg turns by at most `gap / l`. Kept at `a`'s end always, a branch's
/// refitted end (solved, 2.4e-7 across the curve where the surfaces meet at a shallow angle)
/// joined at a seam node to a certified march's first leg 6.5e-6 long turned that leg 2
/// degrees, a kink (row PF4347). Rational curves keep `a`'s end, the joint's one weight.
/// `None` for unlike degrees or rational forms, or knots that do not form a vector.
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
    if !a.is_rational() {
        let leg = |p: &[f64; D], q: &[f64; D]| {
            p.iter().zip(q).map(|(x, y)| (x - y) * (x - y)).sum::<f64>()
        };
        let (n, bp) = (a.points().len(), b.points());
        if let (Some(before), Some(last), Some(first), Some(second)) = (
            n.checked_sub(2).and_then(|i| a.points().get(i)),
            a.points().last(),
            bp.first(),
            bp.get(1),
        ) && leg(before, last) > leg(first, second)
            && let Some(x) = points.get_mut(n - 1)
        {
            *x = *first;
        }
    }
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
            let (_, s) = scx_num::line::nearest_on_segment(p, qa, qb);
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

/// The lattice over a face's uv box [`in_both`] tries for a point inside both faces:
/// `IN_BOTH_LATTICE` squared cell middles.
pub(crate) const IN_BOTH_LATTICE: u32 = 8;

/// The most points beside the region [`in_both`] names.
const IN_BOTH_POINTS: usize = 4;

/// Whether two faces on parts of spindle tori are one surface within the coincidence `reach`, by
/// the one bound for the two whole parts ([`general::SpindlePair::apart_at_most`]; rows PF7135,
/// PF7136). `false` for any other pair, and for one that is traced.
fn one_spindle(pair: Option<general::SpindlePair>, reach: f64) -> bool {
    pair.is_some_and(|p| p.apart_at_most() <= reach)
}

/// The region two faces on one spindle ([`one_spindle`]) share, as [`sphere_region`]'s; `None`
/// where no place is found inside both.
///
/// # Errors
///
/// [`BooleanError::Exhausted`]: one unit per lattice point tried.
fn shared_spindle(
    faces: [Face<'_>; 2],
    boxes: [&Extent2d; 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SharedRegion>, BooleanError> {
    let [fa, fb] = faces;
    in_both(faces, boxes, budget, |budget, turned, uv| {
        let (from, to, side) = if turned {
            (fb, fa, Side::A)
        } else {
            (fa, fb, Side::B)
        };
        let (foot, _, d) = surface_foot(to, side, from.surface().point(uv), budget, stop)?;
        Ok((d <= reach).then_some(foot))
    })
}

/// The region two faces on one surface share, as [`SharedRegion::InBothFaces`]: the middles
/// of a [`IN_BOTH_LATTICE`] lattice's cells over each face's uv box `[ua, ub]`, `a`'s
/// first, whose point is proved inside that face ([`Face::contains_uv`]) and whose image on
/// the other face (`to_other(budget, turned, uv)`, `turned` where the point is `b`'s; `None` where it
/// has none there) is proved inside that face too; at most [`IN_BOTH_POINTS`]. `None`
/// where no lattice point is in both. The caller has proved the surfaces one within the
/// coincidence, so a point inside both faces is in the region they share; the points place
/// it for the readers that ask at points ([`same_sense`], the guard), the faces' own edges
/// lying on each other outline it (`reading::own_uv`).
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
    let n = IN_BOTH_LATTICE;
    for (from, bf, to, turned) in [(fa, ua, fb, false), (fb, ub, fa, true)] {
        let (lo, hi) = (bf.min(), bf.max());
        for i in 0..n * n {
            if at.len() >= IN_BOTH_POINTS {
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

/// Whether the certificate is of a side the two surfaces cross along that stands for their
/// section past half the coincidence off one of them, within the whole of it (row PF7452).
fn is_far_side(c: &Certificate, res: Resolution) -> bool {
    is_past_half(c, res) && c.is_side_within(res.zone())
}

/// Whether the certificate, as it is judged, is past half the coincidence off a surface.
fn is_past_half(c: &Certificate, res: Resolution) -> bool {
    let tol = res.approx();
    let (to, on) = c.judged(res.zone());
    to > tol
        || on
            .iter()
            .any(|o| matches!(o, OnSurface::Within(w) if *w > tol))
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
        // A curve standing `near` off the reading's section stands that and the gap off the nets.
        let bound = answer.bound();
        for ((c, _), stated) in found.curves.iter().zip(&mut found.stated) {
            *stated = bound.map(|curve| Stated {
                curve: match curve {
                    CurveBound::ToIntersection(d) => CurveBound::ToIntersection(d + c.near),
                    CurveBound::ToSurfaces(d) => CurveBound::ToSurfaces(d + c.near),
                },
                on_surface: [0.0; 2],
                definitions: None,
                side: false,
            });
        }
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
    /// certificate bounds. With `decided` (the march's sampled arm), a transversal branch
    /// within the bar is re-traced as the pin's Hermite spans too (PF4809), the march's own
    /// spans kept where those fail the pin's test; `spaced` branches are written as such spans
    /// already ([`Route::Spindles`]) and are taken as they are.
    fn traced(
        t: Traced,
        res: Resolution,
        seams: [[Option<f64>; 2]; 2],
        surfaces: [&Surface; 2],
        (owed, decided, spaced): (Option<Owed>, Option<Basis>, bool),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, SsiError> {
        let tol = res.approx();
        let mut arcs: Vec<Arc3> = Vec::with_capacity(t.branches.len());
        for mut b in t.branches {
            let contact = b.contact();
            let sampled = Self::resolve_branch(
                &mut b,
                contact,
                &t.nodes,
                res,
                surfaces,
                (owed, decided, spaced),
                budget,
                stop,
            )?;
            let node = |e: End| match e {
                End::Node(k) => t.nodes.get(k).filter(|n| joins(n.kind)).map(|_| k),
                End::Rim(_) => None,
            };
            let d = b.curve.domain();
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
                } => ([None, None], ends_meet(&b.curve, tol.mm())),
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
                        side: false,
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
        join_at_nodes(&mut arcs, t.nodes.len(), tol.mm(), budget, stop)?;
        join_across_rims(&mut arcs, seams, tol.mm(), budget, stop)?;
        Ok(Self::close_and_assemble(
            arcs,
            (&t.nodes, t.touches, t.coincident),
            surfaces,
            tol.mm(),
        ))
    }

    /// What the traced branch `b` is recorded within, where it is taken by samples: re-traced in
    /// place as the pin's Hermite spans, or kept as traced; `None` for one its certificate proves.
    /// `contact` is the branch's own and `nodes` the tracing's; the rest is as in [`Found::traced`].
    ///
    /// # Errors
    ///
    /// [`SsiError::Uncertified`] for a branch that neither its certificate nor its samples hold within
    /// the bar, and [`refit_keeping`]'s.
    fn resolve_branch(
        b: &mut general::Branch,
        contact: Contact,
        nodes: &[general::Node],
        res: Resolution,
        surfaces: [&Surface; 2],
        (owed, decided, spaced): (Option<Owed>, Option<Basis>, bool),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Measured>, SsiError> {
        let tol = res.approx();
        // The ends at a node on a side both surfaces share: a re-trace keeps them (PF7191).
        let shared = general::shared_side_ends(&b.ends, nodes, surfaces);
        let c = &b.certificate;
        // judged by what the pin's span test read where the sampled arm took the spans,
        // unless the recorded bounds pass the zone (ruling 12-13 (A), row PF3824)
        // A side the two cross along, past the bar and within the zone, is no solution of
        // the two and has none to be re-traced to: it is the curve, at the distance its
        // certificate proves (row PF7452: a loft's circle 7e-6 off a cone, `Uncertified`).
        let side = is_far_side(c, res);
        let loose = is_past_half(c, res) && !side;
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
        // Whether the branch was re-traced as the pin's marcher emits it (PF4809).
        let mut pin_form = false;
        let sampled = if loose && !speck {
            // Spans proved against the walls in a crossing strip stay as traced (PF3006,
            // ruling 12-12 option (A)); the rest is re-traced between them.
            let walls = c.walls.clone();
            match refit_keeping(
                &b.curve,
                &b.pcurves,
                b.contact(),
                walls.as_deref().unwrap_or(&[]),
                surfaces,
                tol.mm(),
                None,
                // Under the march's sampled arm (`decided`) the pcurves are held to the
                // surfaces' bounded domains, as the pin holds each point (row PF3594). The
                // crossing may itself run past a side fitted to it, so the hold may leave
                // an image as far as the zone (row PF8770).
                decided.is_some().then(|| res.zone().mm()),
                shared,
                budget,
                stop,
            )? {
                Some((curve, pcurves, mut dev)) => {
                    // not brought within the bar, it states no less than it did as traced
                    if dev.past {
                        let stated = stated_dev(c);
                        // a NaN is kept, refused below; `dev` is a number
                        dev.dev = if stated.is_nan() {
                            stated
                        } else {
                            stated.max(dev.dev)
                        };
                    }
                    b.curve = Arc::new(curve);
                    b.pcurves = pcurves;
                    Some(dev)
                }
                // The Sample arm of the refit's decision (row PF3594): a branch that ends
                // at a node where the surfaces touch, whose refit finds no Hermite spans
                // (its end there, where the walls are tangent, does not solve onto them),
                // is kept as traced and recorded at what its certificate states, owing
                // the tangent proof. The pin keeps its marched curve there: a rod moved
                // `3e-6` down along the thread's start rim, seamed at the rim's top, has
                // both rim halves labelled crossing (`compute_curve_type`, under
                // `find_boundary_start_points_under`) and builds every operation from the
                // boundary route's curves. Its pcurves are held to the surfaces' bounded
                // domains as the pin holds every marched point
                // ([`general::held_as_traced`]); one whose image that moves past the zone is
                // refused (row PF6984). Taken only where the march's sampled arm
                // took the branch (`decided`, MarchCert's fork, PF3302); otherwise
                // refused as before.
                None if decided.is_some() && general::ends_at_touch(&b.ends, nodes, surfaces) => {
                    let stated = stated_dev(c);
                    let on = Stated::of(c).on_surface;
                    let zone = res.zone().mm();
                    let Some((held, off)) =
                        general::held_as_traced(&b.curve, &b.pcurves, on, surfaces, zone)
                    else {
                        return Err(uncertified(&b.curve));
                    };
                    b.pcurves = held;
                    Some(Taken {
                        // a NaN is kept, refused below; `off` is a number
                        dev: if stated.is_nan() {
                            stated
                        } else {
                            stated.max(off)
                        },
                        owed: Owed::TangentContact,
                        past: false,
                    })
                }
                None => return Err(uncertified(&b.curve)),
            }
        } else if decided.is_some()
            && !spaced
            && contact == Contact::Transversal
            && !speck
            && !side
            && !general::runs_along_seam(&b.pcurves, surfaces, res.zone().mm())
            && !general::share_a_circle(surfaces, res)
        {
            // The march's sampled arm (MarchCert's fork, PF3302) emits the branch as the
            // pin's marcher does: Hermite cubic spans within the approximation tolerance,
            // judged by the pin's span test (`trace_curve_with`, `test_span_accuracy`; row
            // PF4809, as PF4627 for a projection), where the march's chords keep within
            // half of it (a coil's rim on a rod's end: 288 controls, now 136, the pin
            // 109). The record stays the march's decision, at the refit's sampled
            // deviation. Chosen up front from the geometry: a branch running within
            // the zone of a seam along its whole length keeps the march's spans
            // ([`general::runs_along_seam`], row PF5119), so it still reads along the
            // seam's edge as under Prove.
            // So does a crossing of two bends that share a circle
            // ([`general::share_a_circle`], PF12532), whichever method traced it: a re-trace
            // within the tolerance of both walls stood 1.06e-5 aside of it beside the circle,
            // and the two walls crossed there.
            // perf: one Hermite re-trace per branch under `Proofs::Sample` (row PF4809)
            let walls = c.walls.clone();
            match refit_keeping(
                &b.curve,
                &b.pcurves,
                contact,
                walls.as_deref().unwrap_or(&[]),
                surfaces,
                tol.mm(),
                None,
                Some(tol.mm()),
                shared,
                budget,
                stop,
            )? {
                Some((curve, pcurves, dev)) => {
                    b.curve = Arc::new(curve);
                    b.pcurves = pcurves;
                    pin_form = true;
                    Some(dev)
                }
                // fallback (declared, PF4809): where the Hermite spans do not pass the
                // pin's test, the march's own spans, as before
                None => owed.map(|owed| Taken {
                    dev: stated_dev(c),
                    owed,
                    past: false,
                }),
            }
        } else {
            owed.map(|owed| Taken {
                dev: stated_dev(c),
                owed,
                past: false,
            })
        };
        // A deviation that is no accuracy (NaN, infinite) is a branch the samples did
        // not pass: refused as the refit's failure is, never recorded exact (PF1570).
        let sampled = sampled
            .map(|t| Measured::of(t).ok_or_else(|| uncertified(&b.curve)))
            .transpose()?;
        // A branch the march's sampled arm took (PF3302) records what its certificate
        // states, read by samples, `Basis::Decided` owing `Owed::MarchCert`. Where its route
        // owes a proof besides, the section keeps that debt's name and the decision is
        // recorded beside it, never in its place (PF3627 D: `Imprint::decided`).
        Ok(match (decided, sampled) {
            (Some(basis), Some(m)) if pin_form => Some(Measured { acc: m.acc, basis }),
            (Some(_), Some(m)) => Some(m),
            (Some(basis), None) => {
                let acc = Accuracy::new(Length::from_mm(stated_dev(c)))
                    .ok_or_else(|| uncertified(&b.curve))?;
                Some(Measured { acc, basis })
            }
            (None, sampled) => sampled,
        })
    }

    /// The answer made of the joined `arcs`, with the tracing's `nodes`, `touches` and `coincident`
    /// pieces: each arc whose ends meet is closed, in space and in uv. `surfaces` are the two the
    /// branches were traced on.
    fn close_and_assemble(
        mut arcs: Vec<Arc3>,
        (nodes, touches, coincident): (&[general::Node], Vec<general::Touch>, Vec<SharedRegion>),
        surfaces: [&Surface; 2],
        tol: f64,
    ) -> Self {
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
            if ends_meet(&a.curve, tol) {
                a.ends = [None, None];
                a.closed = true;
            }
        }
        // A loop closed by its ends meeting within `tol` (at a node, across rims, or both) is
        // closed to the bit, as [`loop_of`] closes one, and states the move (PF3055).
        // Where the ends straddle a bounded seam, the loop closes on it (PF3376).
        for a in &mut arcs {
            if a.closed {
                let on = seam_between(a, surfaces);
                shut(a, on);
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
        Self {
            curves,
            given,
            sampled,
            stated,
            defs,
            points: touches.into_iter().map(|p| p.point).collect(),
            branches: nodes
                .iter()
                .filter(|n| n.kind.meets())
                .map(|n| n.point)
                .collect(),
            coincident,
        }
    }
}

/// Joins `arcs` at each of the `nodes` nodes, where it is a seam or a pole met by exactly one
/// arc's end and another's (or the same arc's) start, in node order. Each node scans the arcs: a
/// unit and a stop poll a node (PF1443).
///
/// # Errors
///
/// The budget's and the stop flag's, and [`past_speck`]'s.
fn join_at_nodes(
    arcs: &mut Vec<Arc3>,
    nodes: usize,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), SsiError> {
    for k in 0..nodes {
        budget.charge(1)?;
        stop.check()?;
        let (Some(i), Some(j)) = (
            only_index(arcs, |a| a.ends[1] == Some(k)),
            only_index(arcs, |a| a.ends[0] == Some(k)),
        ) else {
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
        merge_arcs(arcs, i, j, None, tol)?;
    }
    Ok(())
}

/// Joins each of `arcs` that leaves across a rim to the one that comes back in there: the rim is a
/// periodic box's seam (the box is one period), which the curve crosses, on a face whose own
/// boundary has no edge there (a seam a Boolean dropped). In space it is one curve, joined as at a
/// seam node; its pcurves join where they meet in uv a whole number of periods apart (75 §13.85d,
/// [`rim_join`]). Each search for a pair scans the arcs twice over: a unit and a stop poll a search
/// (PF1443).
///
/// # Errors
///
/// As [`join_at_nodes`].
fn join_across_rims(
    arcs: &mut Vec<Arc3>,
    seams: [[Option<f64>; 2]; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), SsiError> {
    loop {
        budget.charge(1)?;
        stop.check()?;
        let Some((i, j, shift)) = rim_join(arcs, seams, tol) else {
            break;
        };
        if !merge_arcs(arcs, i, j, Some(shift), tol)? {
            break;
        }
    }
    Ok(())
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
#[cfg_attr(test, derive(Clone))]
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
///
/// With `on`, the point of a face's seam the ends straddle ([`seam_between`]), both end
/// control points are moved onto it instead: closed at either end, the curve would run on
/// past the seam into the other end's side for the length of the gap, a piece under the
/// resolution that a bounded uv cannot follow and the pcurve fit reads as a jump (row
/// PF3376, a weld tack's dome whose loop on its plate closed 2e-7 either side of its seam).
/// Each end moves by at most its distance to that point, which the bounds state.
fn shut(a: &mut Arc3, on: Option<[f64; 3]>) {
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
    let gap = if let Some(p) = on {
        if let Some(x) = moved.first_mut() {
            *x = p;
        }
        if let Some(x) = moved.last_mut() {
            *x = p;
        }
        dist(first, p).max(dist(last, p))
    } else {
        let at_end = dist(before, last) >= dist(first, second);
        let slot = if at_end {
            moved.last_mut()
        } else {
            moved.first_mut()
        };
        if let Some(x) = slot {
            *x = if at_end { first } else { last };
        }
        gap
    };
    if gap.is_nan() {
        return;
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

/// The point of a face's seam that the closed loop `a`'s ends straddle, where its pcurve on
/// that face starts at one rim of a bounded direction and ends at the other (more than half
/// the width apart, while the ends are one point to `tol` in space: the face's uv meets
/// itself there, a NURBS face closed round without a period). The crossing is read on the
/// chord between the two ends' uv, the far one taken across the seam, and the face's point
/// there is the seam's point between the ends. `None` where no pcurve's ends straddle such
/// a seam; a direction with a period has no rim to run past (the uv runs on across it).
fn seam_between(a: &Arc3, surfaces: [&Surface; 2]) -> Option<[f64; 3]> {
    a.pcurves.iter().zip(surfaces).find_map(|(p, s)| {
        let p = p.as_ref()?;
        let (&[fu, fv], &[lu, lv]) = (p.points().first()?, p.points().last()?);
        let d = s.domain();
        [(d.u, fu, lu, fv, lv, true), (d.v, fv, lv, fu, lu, false)]
            .into_iter()
            .find_map(|(dom, f, l, g, h, along_u)| {
                let ParamDomain::Bounded(e) = dom else {
                    return None;
                };
                let w = e.max() - e.min();
                // NaN reads as no straddle.
                let straddles = 2.0 * (f - l).abs() > w;
                if !straddles {
                    return None;
                }
                // `l` taken across the seam: one width on from the rim `f` is near.
                let (rim, far) = if f > l {
                    (e.max(), l + w)
                } else {
                    (e.min(), l - w)
                };
                let k = ((rim - f) / (far - f)).clamp(0.0, 1.0);
                let other = g + (h - g) * k;
                let uv = if along_u {
                    Point2::new(rim, other)
                } else {
                    Point2::new(other, rim)
                };
                let q = s.point(uv);
                [q.x, q.y, q.z]
                    .iter()
                    .all(|c| c.is_finite())
                    .then_some([q.x, q.y, q.z])
            })
    })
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

/// The index of the one arc `is` holds for; `None` where it holds for none, or for several.
fn only_index(arcs: &[Arc3], is: impl Fn(&Arc3) -> bool) -> Option<usize> {
    let mut at = arcs.iter().enumerate().filter(|(_, a)| is(a));
    let (i, _) = at.next()?;
    at.next().is_none().then_some(i)
}

/// Whether `c` ends within `tol` of where it starts, in space.
fn ends_meet(c: &NurbsCurve<3>, tol: f64) -> bool {
    let d = c.domain();
    let at = |t: f64| c.point(t, Approach::Above).ok();
    matches!((at(d.min()), at(d.max())), (Some(p), Some(q)) if dist(p, q) <= tol)
}

/// Arcs `i` (ending at the joint) and `j` (starting there) as one, in the place of the first
/// of the two: joined ([`joined`]), or past a speck where one of them is one
/// ([`past_speck`]). `shift` is what each side's pcurve of `j` is moved by to start at
/// `i`'s end, across a rim ([`rim_join`]); `None` at a node, where they meet as they are.
/// Whether the two became one: `false`, with `arcs` as they were, where the curves cannot be
/// joined.
fn merge_arcs(
    arcs: &mut Vec<Arc3>,
    i: usize,
    j: usize,
    shift: Option<[Point2; 2]>,
    tol: f64,
) -> Result<bool, SsiError> {
    let (Some(a), Some(b)) = (arcs.get(i), arcs.get(j)) else {
        return Ok(false);
    };
    // A speck at the joint is dropped, not joined (PF2118).
    if let Some(a_is) = speck_of(&a.curve, &b.curve, tol) {
        past_speck(arcs, i, j, a_is)?;
        return Ok(true);
    }
    let g = joint_gap(&a.curve, &b.curve);
    let Some(curve) = joined(&a.curve, &b.curve) else {
        return Ok(false);
    };
    let [pa, pb] = &a.pcurves;
    let [qa, qb] = &b.pcurves;
    let [sa, sb] = shift.map_or([None, None], |s| s.map(Some));
    let pcurves = [(pa, qa, sa), (pb, qb, sb)].map(|pq| match pq {
        (Some(p), Some(q), None) => joined_on(p, q),
        (Some(p), Some(q), Some(d)) => joined_on(p, &moved(q, d)?),
        _ => None,
    });
    // Both ends at one point: a nodal pair's lobe, from its crossing node round
    // through the seam and back to it (PF1256), is a loop in space, closed as at a
    // rim join; the crossing's merged point then cuts it ([`branches`]).
    let closed = ends_meet(&curve, tol);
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
    Ok(true)
}

/// The larger of two sampled deviations, where either is one, owing the lesser kind of
/// the two (as [`Basis::join`] picks, for determinism).
fn worse(a: Option<Measured>, b: Option<Measured>) -> Option<Measured> {
    match (a, b) {
        (Some(x), Some(y)) => Some(Measured {
            acc: if x.acc >= y.acc { x.acc } else { y.acc },
            basis: x.basis.join(y.basis),
        }),
        (x, y) => x.or(y),
    }
}

/// The first arc `i` ending across a rim where arc `j` of the same contact starts across one at the same point
/// (within `tol` in space), with each side's pcurve of `j` to be moved by the whole periods
/// of `seams` (each side's periods, where its box spans one and its face keeps no seam
/// edge) that bring its start to `i`'s end. `None` when no two arcs meet so, or a side's
/// pcurves stand apart by other than whole periods (a bounded NURBS face's rims, which its
/// kept seam edge cuts at instead), or where they meet with no period moved and another open
/// arc's rim end lies within `tol` of the point too.
///
/// That last test (row PF8326) reads places in space alone: the other end counts whatever its
/// contact and its uv are, and so does the far end of `i` or `j` itself, so an arc that comes
/// back to within `tol` of where it starts is left apart, however short. The point is then a
/// junction of the section, and keeping it splits a curve at most where one could run on. The
/// wall of an oblique tube meets the ball about its end circle's centre in that circle and half
/// its mirror image, which leaves it at the wall's seam: the half circle joined to the arc of
/// the circle passed its own end point on the way, and a point cuts a section once. Two arcs
/// that meet a period apart are one curve cut at a seam, and join whatever else ends there.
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
            // No side moved by a period: `a` and `b` meet at one uv of each face, across no
            // seam. Another rim end there, of a third arc or of these two, makes it a junction.
            let still = shift.iter().all(|d| d.x == 0.0 && d.y == 0.0);
            let junction = || {
                arcs.iter().enumerate().any(|(k, c)| {
                    !c.closed
                        && [false, true].into_iter().zip(c.rims).any(|(last, rim)| {
                            rim && (k, last) != (i, true)
                                && (k, last) != (j, false)
                                && end(c, last).is_some_and(|q| dist(p, q) <= tol)
                        })
                })
            };
            if whole && !(still && junction()) {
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
    stage(ops, found, false, Proofs::Prove, budget, stop)
}

/// [`face_face`], with the sampled answer of a pair that has no proved one
/// ([`general::intersect_sampled`]): for a caller that records [`FaceFace::sampled`] in what it
/// builds. Under `proofs` [`Proofs::Sample`], the general intersection's march takes the pin's
/// sampled spans ([`general::intersect_crossing_under`]), and the caller records
/// [`FaceFace::decided`] too.
///
/// # Errors
///
/// As [`face_face`].
pub(crate) fn face_face_sampled(
    ops: Operands<'_>,
    found: &mut Interference,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FaceFace, BooleanError> {
    stage(ops, found, true, proofs, budget, stop)
}

/// [`face_face`], or [`face_face_sampled`] when `sampled`, under `proofs`.
fn stage(
    ops: Operands<'_>,
    found: &mut Interference,
    sampled: bool,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FaceFace, BooleanError> {
    // The points made at sections' open ends (`edge_end`, `PF1124`) are seeds of a second
    // pass, where every pair sees them from the start: in one pass a pair read before the
    // point was made would miss it, and the answer would hang on the pairs' order. A pass
    // that makes no point is the answer; only cases that reach `edge_end` pay the second.
    let mut seeds: Vec<EdgeEnd> = Vec::new();
    // The crevices closed on the pass that made the seeds, whose mouths' lines end at some of them.
    let mut shut: BTreeSet<[FaceId; 2]> = BTreeSet::new();
    // The second pass asks the general intersector what the first asked (SD361 slice 3).
    let mut asked = Asked::default();
    // Each face's cells, box tree, knotted extent and moves into a pair's frame, kept for
    // its later pairs in both passes (PF4814): the pin keeps one cache a face for the stage
    // (`solve_with_face_caches`). The same bits and units as made afresh.
    let mut kept = general::KeptCells::new();
    // Vertices of the two operands a section holds at one place ([`pole_join`], PF3559) are
    // joined into one merged point, and the stage read again from the start with it, as the
    // seeds are: only cases with such a pair pay the second pass.
    // perf: one more pass of the stage where a section joins two vertices (two balls a hair
    // apart: 2 passes in place of 1).
    let mut joined = false;
    let mut pole_joined = Vec::new();
    // The other halves of welds across a block's edge (PF4075, [`crate::weld::Beside`]):
    // each takes its pair's place from the start of a second pass, as the seeds do, so the
    // answer does not hang on the pairs' order. Only such welds pay the second pass.
    let mut besides: Vec<crate::weld::Beside> = Vec::new();
    let mut besided = false;
    // PF5141: the first pass's spreads, read again after a seeded pass.
    let mut carried: Vec<Spreading> = Vec::new();
    // Whether this pass is seeded (all its seeds may be points the spreads hold).
    let mut seeded = false;
    let (mut out, added, spreads, moved) = loop {
        let (mut added, mut spreads, mut joins) = (Vec::new(), Vec::new(), Vec::new());
        let mut moved = Vec::new();
        let (out, made) = pairs(
            ops,
            found,
            (&mut added, &mut spreads, &mut joins, &mut moved),
            (&seeds, &shut, &besides),
            (sampled, proofs),
            (&mut asked, &mut kept),
            budget,
            stop,
        )?;
        let now: Vec<crate::weld::Beside> =
            out.welds.iter().filter_map(|w| w.beside.clone()).collect();
        if now != besides {
            // A pass with the halves known makes the same welds: one that does not found a
            // weld the first did not, which no order explains.
            if besided && let Some(b) = now.first().or_else(|| besides.first()) {
                return Err(BooleanError::Defect(BooleanDefect::LooseSection {
                    faces: b.faces,
                }));
            }
            besides = now;
            besided = true;
            hold_on_beside_edges(ops, &mut found.points, &out.welds);
            let more = crate::weld::seams_crossed(ops, &found.points, &out.welds, budget, stop)?;
            found.points.extend(more);
            seeds.clear();
            seeded = false;
            continue;
        }
        if let Some(first) = joins.first() {
            // A pass after the join finds none: the joined point is one cut.
            if joined {
                return Err(BooleanError::Defect(BooleanDefect::LooseSection {
                    faces: first.faces,
                }));
            }
            pole_joined = pole_join::apply(&mut found.points, &joins)?;
            joined = true;
            seeds.clear();
            seeded = false;
            continue;
        }
        let Some(first) = made.first() else {
            break (out, added, spreads, moved);
        };
        // A seeded pass cuts every open end the first pass saw at its seed: one that makes
        // another point found an end the first did not, which no order explains.
        if seeded {
            return Err(BooleanError::Defect(BooleanDefect::LooseSection {
                faces: first.faces,
            }));
        }
        // PF5141: a tangent point a proved dip spreads to a piece's open end (`spread_end`)
        // stands for that end's place, and so for a point made at another piece's open end
        // within its spread: the section's two pieces either side of a dip under the rounding
        // end there (a column's front rim tangent to a wall, its section with the wall split
        // at the rim's extreme: one piece spread `1.84e-5` to the tangent point, the other,
        // with no point at either end, ending at points of its own `1.84e-5` the other way).
        // Kept apart, the rim's piece between the two is an edge inside its own end's
        // record (VerticesWithinCoincidence at the next boolean). The seeded pass reads the
        // point with its spread, as the vertex made there records it, and the point made
        // within it is the point: one place.
        // Only points that hold such a seed read their spread early; a seed at the spread
        // piece's own end is that end's place, which another piece ends at too (PF3383's lens
        // rim), and is kept.
        let zone = ops.a.resolution().zone().mm();
        let holder = |p: &Point| {
            spreads.iter().find_map(|&(i, by, _, end)| {
                let q = found.points.get(i)?;
                (end.is_some_and(|e| e.distance(p.at) > zone)
                    && exact_touch(ops, q)
                    && q.at.distance(p.at) <= zone + q.gap.max(by))
                .then_some((i, by))
            })
        };
        let mut kept = Vec::with_capacity(made.len());
        let mut raise = Vec::new();
        for mut end in made {
            on_twin_edges(ops, &found.spans, &mut end.point, budget, stop)?;
            if rim_touch::is_shut(&found.shut, &end.point, |w| out.crevices.contains(w), zone) {
                continue;
            }
            match holder(&end.point) {
                Some(h) => raise.push(h),
                None => kept.push(end),
            }
        }
        for &(i, by) in &raise {
            if let Some(q) = found.points.get_mut(i) {
                q.gap = q.gap.max(by);
            }
        }
        seeds.extend(kept);
        shut.clone_from(&out.crevices);
        // The seeded pass reads those ends as the point, recording no spread: the lens each
        // stood for is still removed there (`DipLens` below).
        carried.extend(
            spreads
                .into_iter()
                .filter(|s| raise.iter().any(|&(i, _)| i == s.0)),
        );
        seeded = true;
    };
    let mut spreads = spreads;
    for s in carried {
        if !spreads
            .iter()
            .any(|&(i, _, gone, _)| i == s.0 && gone == s.2)
        {
            spreads.push(s);
        }
    }
    crate::weld::apart(&out.welds, ops.a.resolution().zone().mm())?;
    found.points.extend(added);
    move_to_ends(&mut found.points, &moved)?;
    // A tangent point a proved dip ends a piece at records the spread to the piece's end
    // (`spread_end`), as the vertex made there records its gap.
    for &(i, by, _, _) in &spreads {
        if let Some(q) = found.points.get_mut(i) {
            q.gap = q.gap.max(by);
        }
    }
    // PF3435: each lens under the resolution a tangent point stands for, once per point and
    // pair, at the point with its final gap.
    for (i, _, gone, _) in spreads {
        let (Some(faces), Some(q)) = (gone, found.points.get(i)) else {
            continue;
        };
        if !out.dips.iter().any(|d| d.point == i && d.faces == faces) {
            out.dips.push(DipLens {
                point: i,
                faces,
                at: q.at,
                gap: q.gap,
            });
        }
    }
    crate::seam_strip::seam_strips(ops, &mut found.points, &mut out, budget, stop)?;
    crate::passing_edge::passing_edges(ops, &mut found.points, &mut out, budget, stop)?;
    pole_join::seams(
        ops,
        &found.points,
        &pole_joined,
        &mut out.lying,
        budget,
        stop,
    )?;
    out.edge_touches = edge_touches(ops, &found.points, &found.spans, &out);
    // One record per point: a lens held at a point a spread already removed is that lens.
    // PF4056: a selection that does not unite (a subtraction's, an intersection's) keeps no
    // vertex between the operands' solids at the lens, so a lens under the resolution is
    // removed there however far it runs along the wall.
    let apart = found.pinch.is_some_and(|p| !p.unites());
    for dip in lone_lens(ops, &mut found.points, &mut out, apart) {
        match out.dips.iter_mut().find(|d| d.point == dip.point) {
            Some(d) => d.gap = d.gap.max(dip.gap),
            None => out.dips.push(dip),
        }
    }
    let more = edge_dips(ops, &found.points, &out, budget, stop)?;
    out.dips.extend(more);
    let more = vertex_dips(ops, &found.points, &out);
    out.dips.extend(more);
    // PF6068: a circle crossing a line in its own plane under the resolution, the lens a
    // tangent point stands for where the selection unites the two (a union): only there does
    // a vertex of the result stand for it.
    if found.pinch.is_some_and(crate::mouth::Pinch::unites) {
        let more =
            crate::plane_lens::plane_lenses(ops, &mut found.points, &out.dips, budget, stop)?;
        out.dips.extend(more);
    }
    out.feet.extend(found.feet.iter().copied());
    out.ranged.extend(found.ranged.iter().copied());
    out.feet.extend(found.ranged.iter().copied());
    Ok(out)
}

/// PF3411 (the 12-12 point-touch ruling): a circle edge touching a plane face at a merged
/// point alone ([`FaceFace::edge_touches`]), its lowest point dipping past the plane inside
/// the coincidence, is an exact touch over a lens wider than the point's members: a
/// cylinder's end rim `1e-9` into a block's top crosses the top `6.3e-5` either side of the
/// point. The point records the lens's extent ([`touch_lens`]) as its gap, so
/// the lone vertex made there holds the lens (the Full check found the shells touching at the
/// dip's crossings, outside the zone the vertex held). Only where no section or lying piece
/// of this stage ends within the lens beside the point: there the dip is built as the
/// sections place it (a rim leaning `1e-3` and `1e-6` under the top: the wall's section
/// runs `1e-3` along the wall, cut at the rim), and the vertex holds only its own place.
// perf: one pass over the edge touches; per circle-on-plane touch three circle points, an
// arc cosine and one pass over the section and lying ends.
/// PF3435: a lens so held whose dip passes what the operands cannot tell apart
/// ([`crate::points::own_accuracies`]) is under the resolution and gone, so it is returned, for
/// the build to name and record ([`FaceFace::dips`]); within that it is an exact touch.
/// PF4056: `apart` when the selection does not unite: a lens under the resolution is then
/// held past the capture distance too (below).
fn lone_lens(
    ops: Operands<'_>,
    points: &mut [Point],
    out: &mut FaceFace,
    apart: bool,
) -> Vec<DipLens> {
    let mut dips = Vec::new();
    let touches = out.edge_touches.clone();
    // The points read, each once (a point's touches are one lens).
    let mut read: Vec<usize> = Vec::new();
    for t in &touches {
        let Some(i) = t.point else {
            continue;
        };
        if read.contains(&i) {
            continue;
        }
        read.push(i);
        let Some(q) = points.get(i) else {
            continue;
        };
        let mut lens: Option<f64> = None;
        let mut gone: Option<[FaceId; 2]> = None;
        let mut plane: Option<(Side, FaceId)> = None;
        // Whether every lens read here is surely under the resolution (its depth's upper
        // bound below the zone): only such a lens is the point's to remove (12-10 (e): a lens
        // at the resolution stays, as main builds it).
        let mut under = true;
        // PF4056: whether every lens read here is shared, past the plane into its face's
        // material (the circle's centre on the face's outer side): only such a lens is held
        // past the capture distance. A rod's far rim rising out of a block's top bounds a
        // bump of the rod alone, which the build keeps as it stands.
        let mut shared = true;
        // The lens's own pieces' carriers: the circles' faces (the wall and the cap the rim
        // bounds) and the edges read at the point (the circles, and the seam through a vertex).
        let mut own_faces: Vec<FaceId> = Vec::new();
        let mut own_edges: Vec<EdgeId> = Vec::new();
        let zone = ops.a.resolution().zone().mm();
        for side in Side::BOTH {
            let (mine, theirs) = match side {
                Side::A => (&q.on[0], &q.on[1]),
                Side::B => (&q.on[1], &q.on[0]),
            };
            let [On::Face { face, .. }] = mine.as_slice() else {
                continue;
            };
            let Some(fc) = ops.of(side).face(*face) else {
                continue;
            };
            let Surface::Plane(p) = fc.surface() else {
                continue;
            };
            // PF3383: a circle whose seam vertex is the touch is held there as the vertex,
            // not the edge; the circles through the vertex are read the same way.
            let body = ops.of(side.other());
            let mut edges: Vec<EdgeId> = theirs
                .iter()
                .flat_map(|o| match *o {
                    On::Edge { edge, .. } => vec![edge],
                    On::Vertex(v) => body
                        .vertex(v)
                        .into_iter()
                        .flat_map(scx_brep::Vertex::edges)
                        .map(Edge::id)
                        .collect(),
                    On::Face { .. } => Vec::new(),
                })
                .collect();
            edges.sort_unstable();
            edges.dedup();
            for &edge in &edges {
                let Some(ed) = body.edge(edge) else {
                    continue;
                };
                let EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } = ed.shape()
                else {
                    continue;
                };
                let reach = ops.coincidence(recorded(ed.accuracy()), fc.accuracy());
                if let Some((by, [d, upper])) = touch_lens(ops, side.other(), ed, c, p, reach) {
                    lens = Some(lens.map_or(by, |l| l.max(by)));
                    plane = Some((side, *face));
                    under &= upper < zone;
                    shared &= outward(fc, p)
                        .is_some_and(|o| o.dot(c.frame().origin() - p.frame().origin()) > 0.0);
                    own_faces.extend(ed.fins().map(|f| f.face));
                    own_edges.extend(edges.iter().copied());
                    let own =
                        crate::points::own_accuracies(ops, side.other(), ed, None, fc, q.at, by);
                    let wall = ed.fins().next().map(|f| f.face);
                    if d > own
                        && upper < zone
                        && let Some(wall) = wall
                    {
                        gone = Some(match side {
                            Side::A => [*face, wall],
                            Side::B => [wall, *face],
                        });
                    }
                }
            }
        }
        // A lens past the capture distance is no one place a vertex holds (a rim leaning
        // 2e-6, 1e-5 under the top: 5 mm along the wall): in a union it is left as it was
        // (the coordinator's 12-12 PF3411 item 4 ruling: removing it there leaves the vertex
        // holding it past the check's limit, `WideVertex`, or the faces crossing,
        // `FacesCross`). PF4056 (the coordinator's 12-14 ruling): a subtraction or an
        // intersection keeps no such vertex, so a lens surely under the resolution is removed
        // there all the same, each operand whole or nothing, named and recorded, as the pin
        // keeps them (a 60 degree frustum's rim leaning 1e-3, 9.9e-6 under the top: 1.9e-2
        // along the wall, a dent before).
        let Some((side, face)) = plane else {
            continue;
        };
        // A circle whose own face lies on the plane (a pin's end cap tilted under the
        // resolution against a block's face, its rim dipping past it) is the coincidence's
        // lens, which names and records it: not one this point holds past the capture
        // distance.
        let ours = usize::from(side == Side::B);
        let on_plane = out.coincident.iter().any(|c| {
            c.faces.get(ours) == Some(&face)
                && c.faces.get(1 - ours).is_some_and(|f| own_faces.contains(f))
        });
        // PF7624: nor where the wall lies along the plane from the point on, one tangent line: the
        // lens is the line's, recorded with the bound proved along it ([`crate::removed::lenses`]),
        // as [`edge_dips`] leaves it. A rod along a plate, its far end `5e-6` in and its near end
        // past the plate's side and just clear of its plane, had the line taken for the rim's
        // lens and a disc as wide as the rod is long recorded, `2.0e2` for `2.2e-2` mm^2.
        let line = out.sections.iter().any(|x| {
            x.contact == Contact::Tangent
                && x.faces.get(ours) == Some(&face)
                && x.faces.get(1 - ours).is_some_and(|f| own_faces.contains(f))
                && x.ends.is_some_and(|e| e.contains(&i))
        });
        let Some(by) = lens.filter(|&by| {
            by > q.gap && (by <= ops.capture() || apart && under && shared && !on_plane && !line)
        }) else {
            continue;
        };
        let gone = gone.filter(|_| under);
        let at = q.at;
        // The lens's own pieces of this stage on the plane inside it: a section of the plane
        // with the circle's wall or cap, or a stretch of the circle or the seam lying on the
        // plane, whose ends and middle lie within the lens. PF3383: the rim's seam vertex at
        // the touch, the seam line dipping with the wall, crosses the plane inside the lens
        // (`T` along the wall) and the rim crosses it at the chord's ends; the wall's sections
        // between those crossings, and the seam's and the rim's stretches lying on the plane,
        // are all the lens the point stands for, as the lens off the seam is (no piece there).
        // Another body's pieces within the lens are not the lens (a pin through the top beside
        // the touch, its stub kept), so they stay and keep the lens from being clear. Only a
        // lens surely under the resolution is taken so: one at it stays as main builds it.
        let within = |x: Point3| x.distance(at) <= by;
        let ends_within = |e: [usize; 2]| {
            e.iter()
                .all(|&j| points.get(j).is_some_and(|x| within(x.at)))
        };
        let section_in = |x: &Section| {
            under
                && x.faces.get(ours) == Some(&face)
                && x.faces.get(1 - ours).is_some_and(|f| own_faces.contains(f))
                && x.ends.is_some_and(ends_within)
                && within(x.curve.point(x.t.mid()))
        };
        let lying_in = |x: &Lying| {
            under
                && x.side == side.other()
                && x.face == face
                && own_edges.contains(&x.edge)
                && ends_within(x.ends)
                && ops
                    .of(x.side)
                    .edge(x.edge)
                    .and_then(|ed| match ed.shape() {
                        EdgeShape::Curve { curve, .. } => Some(within(curve.point(x.t.mid()))),
                        EdgeShape::Collapsed => None,
                    })
                    .unwrap_or(false)
        };
        let sections_in: Vec<bool> = out.sections.iter().map(section_in).collect();
        let lying_in: Vec<bool> = out.lying.iter().map(lying_in).collect();
        // A vertex of the circles resting on the plane inside the lens, all its edges on the
        // lens's own faces (the rim's seam vertex `1e-3` round from the low point, the seam
        // on the wall): the lens is one place with it, so the vertex holds the lens, its gap
        // reaching over the lens about the low point and the point's touches moved to it.
        // Two vertices within one lens are within each other's gap (the Full check's
        // `VerticesWithinCoincidence`).
        let body = ops.of(side.other());
        let home = (0..points.len()).filter(|&j| j != i).find(|&j| {
            points.get(j).is_some_and(|x| {
                within(x.at)
                    && x.on.get(ours).is_some_and(|on| {
                        on.iter()
                            .any(|o| matches!(o, On::Face { face: f, .. } if *f == face))
                    })
                    && x.on.get(1 - ours).is_some_and(|on| match on.as_slice() {
                        [On::Vertex(v)] => body.vertex(*v).is_some_and(|vx| {
                            vx.edges().any(|e| own_edges.contains(&e.id()))
                                && vx
                                    .edges()
                                    .flat_map(|e| e.fins().map(|f| f.face))
                                    .all(|f| own_faces.contains(&f))
                        }),
                        _ => false,
                    })
            })
        });
        let (hold, reach) = home
            .and_then(|j| points.get(j))
            .map_or((at, by), |x| (x.at, by + x.at.distance(at)));
        let ends = out
            .sections
            .iter()
            .zip(&sections_in)
            .filter(|&(_, &inside)| !inside)
            .filter_map(|(x, _)| x.ends)
            .chain(
                out.lying
                    .iter()
                    .zip(&lying_in)
                    .filter(|&(_, &inside)| !inside)
                    .map(|(x, _)| x.ends),
            )
            .flatten();
        let clear = ends
            .filter(|&j| j != i && Some(j) != home)
            .filter_map(|j| points.get(j))
            .all(|x| x.at.distance(at) > by && x.at.distance(hold) > reach);
        // PF4056: a lens held past the capture distance only where it is all the operands
        // meet in this stage, every section and lying piece inside it: then no vertex of the
        // result holds it. A rod whose rim dips under a block's top and whose wall then rises
        // through the top past the resolution keeps a crossing, and with it the vertex at
        // the dip, which could not hold a lens millimetres long (`WideVertex`).
        let alone =
            by <= ops.capture() || sections_in.iter().all(|&x| x) && lying_in.iter().all(|&x| x);
        let held = home.unwrap_or(i);
        if clear
            && alone
            && let Some(q) = points.get_mut(held)
        {
            q.gap = q.gap.max(reach);
            // An operand vertex at the point records the lens it stands for (PF3383).
            q.banded |= under;
            let mut inside = sections_in.iter();
            out.sections.retain(|_| inside.next() != Some(&true));
            let mut inside = lying_in.iter();
            out.lying.retain(|_| inside.next() != Some(&true));
            if held != i {
                for e in &mut out.edge_touches {
                    if e.point == Some(i) {
                        e.point = Some(held);
                        e.at = hold;
                    }
                }
                let mut kept: BTreeSet<([FaceId; 2], Option<usize>)> = BTreeSet::new();
                out.edge_touches.retain(|e| kept.insert((e.faces, e.point)));
            }
            if let Some(faces) = gone {
                dips.push(DipLens {
                    point: held,
                    faces,
                    at: hold,
                    gap: reach,
                });
            }
        }
    }
    dips
}

/// PF3384 (the 12-12 point-touch and sub-resolution rulings): an operand vertex merged into a
/// point alone on its side, the convex corner of its body, whose straight edges all leave a
/// plane face of the other side's member there (the face itself, an edge's faces, or a
/// vertex's) out of that member's material, while the vertex stands past the plane in it: a
/// cube's corner `1e-9` into a block's top, on its edge or at its corner. Stage 3 made the
/// edges' crossings with the plane one point with the vertex, so the vertex made there stands
/// for the tip of the corner past the plane, which the result leaves out. A tip deeper than
/// what the operands cannot tell apart ([`crate::points::own_accuracies`]) and under the
/// resolution is returned for the build to name and record ([`FaceFace::dips`]); one within it
/// is an exact touch, and one at the resolution or past it a crossing, neither recorded here.
///
/// The tip is the convex cone of the edges cut by the plane, so it lies within the farthest
/// crossing of its edges with the plane, `depth / sin(beta)` along each (`beta` the edge's
/// angle to the plane), the radius returned. Only where that is one place the point holds:
/// within the capture distance and short of every edge's far end (an edge in or near the
/// plane runs past the plane along it, a strip and not a tip), and where no section or lying
/// piece of this stage ends within it (there the crossings are built, nothing is left out).
/// A corner whose faces are not planes, or whose edges leave a face's plane outward (a reflex
/// corner, whose part past the plane is no cone of its edges), is not read; nor is a point a
/// vertex touch or another dip already records (PF3279, PF3435). Other surfaces and curved
/// edges are not read: no record (PF4055).
// perf: one pass over the merged points; per vertex point alone on its side, a plane distance
// and a dot per edge and plane face of the other member, and a dot per edge and face of the
// corner. Only a point with a possible tip scans the section and lying ends, once.
fn vertex_dips(ops: Operands<'_>, points: &[Point], out: &FaceFace) -> Vec<DipLens> {
    let zone = ops.a.resolution().zone().mm();
    let rounding = scx_num::tol::rounding_of_copies(ops.size()).mm();
    let mut dips = Vec::new();
    for (i, q) in points.iter().enumerate() {
        if out.dips.iter().any(|d| d.point == i) {
            continue;
        }
        let mut nearest = None;
        for side in Side::BOTH {
            let (mine, theirs) = match side {
                Side::A => (&q.on[0], &q.on[1]),
                Side::B => (&q.on[1], &q.on[0]),
            };
            let ([On::Vertex(v)], [other]) = (mine.as_slice(), theirs.as_slice()) else {
                continue;
            };
            if out
                .vertex_touches
                .iter()
                .any(|t| t.side == side && t.vertex == *v && t.removes)
            {
                continue;
            }
            let body = ops.of(side.other());
            let Some(vx) = ops.of(side).vertex(*v) else {
                continue;
            };
            let at = vx.point();
            let Some(leave) = corner_lines(vx, rounding) else {
                continue;
            };
            // The corner is convex: every face at the vertex is a plane no edge leaves
            // outward past its rounding.
            let convex = leave.iter().all(|(ed, ..)| {
                ed.fins().all(|fin| {
                    let Some(g) = ops.of(side).face(fin.face) else {
                        return false;
                    };
                    let Surface::Plane(gp) = g.surface() else {
                        return false;
                    };
                    let Some(outward) = outward(g, gp) else {
                        return false;
                    };
                    leave
                        .iter()
                        .all(|(_, d, slack, _)| d.dot(outward) <= *slack)
                })
            });
            if !convex {
                continue;
            }
            let shortest = leave.iter().map(|x| x.3).fold(f64::INFINITY, f64::min);
            let mut faces: Vec<FaceId> = match *other {
                On::Face { face, .. } => vec![face],
                On::Edge { edge, .. } => body
                    .edge(edge)
                    .map_or_else(Vec::new, |e| e.fins().map(|f| f.face).collect()),
                On::Vertex(u) => body.vertex(u).map_or_else(Vec::new, |w| {
                    w.edges()
                        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
                        .collect()
                }),
            };
            faces.sort_unstable();
            faces.dedup();
            let mut found: Option<(FaceId, f64, f64)> = None;
            for f in faces {
                let Some(fc) = body.face(f) else {
                    continue;
                };
                let Surface::Plane(p) = fc.surface() else {
                    continue;
                };
                let Some(n) = outward(fc, p) else {
                    continue;
                };
                // The vertex stands past the plane inside the member, and every edge leaves
                // it back out across the plane.
                let depth = -(at - p.frame().origin()).dot(n);
                // Under the resolution only where the depth's upper bound is (12-10 (e)): a
                // corner at the zone stays, as [`lone_lens`]'s lens does.
                if !(depth > 0.0 && depth + rounding < zone) {
                    continue;
                }
                let Some(reach) = leave
                    .iter()
                    .map(|(_, d, slack, _)| {
                        let up = d.dot(n) - slack;
                        (up > 0.0).then(|| depth / up)
                    })
                    .try_fold(depth, |m, r| r.map(|r| m.max(r)))
                else {
                    continue;
                };
                if reach > ops.capture() || reach >= shortest {
                    continue;
                }
                // Only a possible tip needs the distance to the nearest end. It is
                // the same for every face and either side at this point.
                let nearest = nearest.get_or_insert_with(|| {
                    out.sections
                        .iter()
                        .filter_map(|x| x.ends)
                        .chain(out.lying.iter().map(|x| x.ends))
                        .flatten()
                        .filter_map(|j| points.get(j))
                        .map(|x| x.at.distance(q.at))
                        .fold(f64::INFINITY, f64::min)
                });
                if *nearest <= reach {
                    continue;
                }
                let own = leave
                    .iter()
                    .map(|(ed, ..)| {
                        crate::points::own_accuracies(ops, side, *ed, Some(*v), fc, q.at, reach)
                    })
                    .fold(0.0, f64::max);
                if depth > own && found.is_none_or(|(_, d, _)| depth > d) {
                    found = Some((f, depth, reach));
                }
            }
            let Some((f, _, reach)) = found else {
                continue;
            };
            let Some(mine_face) = leave
                .first()
                .and_then(|(ed, ..)| ed.fins().next())
                .map(|fin| fin.face)
            else {
                continue;
            };
            dips.push(DipLens {
                point: i,
                faces: match side {
                    Side::A => [mine_face, f],
                    Side::B => [f, mine_face],
                },
                at: q.at,
                gap: reach.max(q.gap),
            });
            break;
        }
    }
    dips
}

/// The unit directions the edges of the vertex `vx` leave it along, each with its edge, how far
/// the direction may stand off from the rounding of its ends (`2 rounding / length`) and its
/// length: `None` unless every edge is a straight line between two vertices.
fn corner_lines(
    vx: scx_brep::Vertex<'_>,
    rounding: f64,
) -> Option<Vec<(Edge<'_>, Vec3, f64, f64)>> {
    let at = vx.point();
    vx.edges()
        .map(|ed| match ed.shape() {
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } if ed.start().id() != ed.end().id() => {
                let far = if ed.start().id() == vx.id() {
                    ed.end()
                } else {
                    ed.start()
                };
                let d = far.point() - at;
                let len = d.length();
                (len > 0.0).then(|| (ed, d / len, 2.0 * rounding / len, len))
            }
            _ => None,
        })
        .collect()
}

/// How a corner of one side meets the other side's face it lies inside ([`corner_on`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum CornerOn {
    /// At that point alone: its edges all leave the face to one side.
    Point,
    /// Not at a point alone: edges leave to both sides, or one lies along the face.
    Through,
    /// Nowhere: no side is proved, and the corner is off the face past the approximation tolerance.
    Apart,
    /// Not proved either.
    Unproved,
}

/// How the vertex `v` of `side` meets the other side's `face` at `uv`, by the side of the face
/// each of its edges leaves to, past its rounding: by its direction, and where that lies in the
/// face's tangent plane by how its curve bends against the face (a closed edge leaves both ways).
/// A corner whose edges all leave to one side touches the face at that point alone
/// ([`edge_touches`]), from outside its material (a cube's corner on a block's top, PF3384) or
/// from inside it (a cavity's corner on the skin, PF7363). An edge that leaves to neither
/// and that stage 2 found lying on the face from end to end (`spans`, no more left out than the
/// approximation tolerance: [`lies_all_along`]) is a line contact, which the pieces along it read: a cylinder on a block's top, its seam on the top. One that leaves to
/// neither and starts off the face, past the approximation tolerance, does not meet it here: a
/// cylinder over a block's narrow mouth, level with the mouth's edges and two tolerances off them
/// (a merged point holds both). Where such an edge comes onto the face farther on, stage 2 has it.
// perf: a normal, and per edge a second derivative and at most one curvature of the face, for
// each vertex held on a face's inside alone where no section or lying piece ends.
pub(crate) fn corner_on(
    ops: Operands<'_>,
    side: Side,
    v: VertexId,
    (face, uv): (FaceId, Point2),
    spans: &[Span],
) -> CornerOn {
    let rounding = scx_num::tol::rounding_of_copies(ops.size()).mm();
    let approx = ops.a.resolution().approx().mm();
    let above = [Approach::Above; 2];
    let surface = ops.of(side.other()).face(face).map(Face::surface);
    let (Some(surface), Some(vx)) = (surface, ops.of(side).vertex(v)) else {
        return CornerOn::Unproved;
    };
    let Some(n) = surface
        .normal(uv, above)
        .map(scx_num::math::UnitVec3::as_vec)
    else {
        return CornerOn::Unproved;
    };
    // The side the curve leaves to from its end at `t`, its parameter running on by `way`.
    let leaves = |curve: &Curve, t: f64, way: f64, size: f64| -> Option<bool> {
        let at = if way > 0.0 {
            Approach::Above
        } else {
            Approach::Below
        };
        let [d1, d2] = curve.jet::<2>(t, at).d;
        let (speed, u) = (d1 * way).length_and_unit()?;
        let slack = 2.0 * rounding / size;
        let up = u.as_vec().dot(n);
        if up.abs() > slack {
            return Some(up > 0.0);
        }
        let face_bend = surface.normal_curvature(uv, above, u.as_vec())?;
        let bend = d2 / (speed * speed);
        let up = bend.dot(n) - face_bend.along;
        let slack = slack * (bend.length() + face_bend.largest);
        (up.abs() > slack).then_some(up > 0.0)
    };
    let (mut to, mut unproved) = ([false; 2], false);
    for ed in vx.edges() {
        let EdgeShape::Curve { curve, interval } = ed.shape() else {
            unproved = true;
            continue;
        };
        let middle = curve.point(interval.mid());
        let size = middle.distance(vx.point());
        let lies = || {
            let on = spans
                .iter()
                .filter(|x| (x.side, x.edge, x.face) == (side, ed.id(), face))
                .map(|x| x.t);
            lies_all_along(curve, *interval, on, approx)
        };
        for (end, t, way) in [
            (ed.start(), interval.min(), 1.0),
            (ed.end(), interval.max(), -1.0),
        ] {
            if end.id() != v {
                continue;
            }
            match leaves(curve, t, way, size) {
                Some(true) => to[0] = true,
                Some(false) => to[1] = true,
                None if lies() => return CornerOn::Through,
                None => unproved = true,
            }
        }
    }
    let off = vx.point().distance(surface.point(uv));
    match (to, unproved) {
        ([true, true], _) => CornerOn::Through,
        (_, true) if off > approx => CornerOn::Apart,
        ([false, false], _) | (_, true) => CornerOn::Unproved,
        _ => CornerOn::Point,
    }
}

/// The outward unit normal of the plane face `fc` (on `p`): toward the side whose shell is not
/// solid. `None` where both sides or neither are solid (a sheet, a face inside a solid).
pub(crate) fn outward(fc: Face<'_>, p: &scx_surface::Plane) -> Option<Vec3> {
    let n = p.frame().z().as_vec();
    let front = fc.shell(FaceSide::Front).region().is_solid();
    let back = fc.shell(FaceSide::Back).region().is_solid();
    match (front, back) {
        (false, true) => Some(n),
        (true, false) => Some(-n),
        _ => None,
    }
}

/// PF3316 (the 12-12 point-touch ruling, the coordinator's 12-13 ruling on tilt-touch-3's
/// questions): an edge touching the inside of a face of the other side at a tangent merged
/// point alone ([`FaceFace::edge_touches`]) that [`lone_lens`] does not read (a circle on a
/// plane), where the edge dips past the face into the other side's material. Stage 3 made the
/// dip's two crossings one point, so the vertex made there stands for the lens between them:
/// a tilted hole leaning into a block's side from a pivot on its bottom edge, the edge dipping
/// `r t^2 / 2` (`5e-13` to `4.5e-12`) into the hole over `2 r t`. Classed by [`dip_depth`] over
/// the dip's stretch ([`dip_stretch`]): a dip past what the operands cannot tell apart and
/// under the resolution ([`Dip::Under`]) is gone, returned for the build to name and record
/// ([`FaceFace::dips`]), with the radius about the point that holds the stretch. Within
/// that the touch is exact; a dip not proved under the resolution, or one not closed within
/// the capture distance, is left as it was.
// perf: per tangent edge touch not on a plane by a circle, one normal and one normal
// curvature at the point, a surface foot per step of [`dip_stretch`]'s walk to each crossing
// (doubling, then halving), one curve-surface gap search and [`dip_depth`]'s.
fn edge_dips(
    ops: Operands<'_>,
    points: &[Point],
    out: &FaceFace,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<DipLens>, BooleanError> {
    let zone = ops.a.resolution().zone().mm();
    let mut dips: Vec<DipLens> = Vec::new();
    for t in &out.edge_touches {
        let Some(i) = t.point else {
            continue;
        };
        // An edge lying on a face from the point, or a tangent section ending there, is a
        // line contact, not a lone dip.
        if out.dips.iter().chain(&dips).any(|d| d.point == i)
            || out.lying.iter().any(|x| x.ends.contains(&i))
            || out
                .sections
                .iter()
                .any(|x| x.contact == Contact::Tangent && x.ends.is_some_and(|e| e.contains(&i)))
        {
            continue;
        }
        let Some(q) = points.get(i) else {
            continue;
        };
        'sides: for side in Side::BOTH {
            let (mine, theirs) = match side {
                Side::A => (&q.on[0], &q.on[1]),
                Side::B => (&q.on[1], &q.on[0]),
            };
            let [On::Face { face, .. }] = mine.as_slice() else {
                continue;
            };
            let Some(fc) = ops.of(side).face(*face) else {
                continue;
            };
            for o in theirs {
                let On::Edge { edge, t: tq } = *o else {
                    continue;
                };
                let Some(ed) = ops.of(side.other()).edge(edge) else {
                    continue;
                };
                let EdgeShape::Curve { curve: e, interval } = ed.shape() else {
                    continue;
                };
                // [`lone_lens`]'s: the lens a circle dips under a plane is read there.
                if matches!((fc.surface(), e), (Surface::Plane(_), Curve::Circle(_))) {
                    continue;
                }
                // PF4072 (the coordinator's 12-16 G25 ruling): a circle whose plane supports
                // the face's solid touches it at the point alone, exactly: no lens.
                let capture = ops.capture();
                if supported_dip(fc, e, q.at, capture).is_some_and(|b| {
                    b <= crate::points::own_accuracies(
                        ops,
                        side.other(),
                        ed,
                        None,
                        fc,
                        q.at,
                        capture,
                    )
                }) {
                    break 'sides;
                }
                let Some(over) =
                    dip_stretch(fc, side, e, interval, tq, ops.capture(), budget, stop)?
                else {
                    continue;
                };
                let proved = match curve_surface_gap(
                    e,
                    &over,
                    fc.surface(),
                    Aim::Against(zone),
                    budget,
                    stop,
                ) {
                    Ok(gap) if gap.exceeds(zone) == Some(false) => gap,
                    Err(GapError::Undecided {
                        why: Short::Stopped,
                        ..
                    }) => return Err(BooleanError::Cancelled),
                    Ok(_) | Err(_) => continue,
                };
                let length = [over.min(), over.max()]
                    .map(|s| e.point(s).distance(q.at))
                    .into_iter()
                    .fold(0.0, f64::max);
                let depth = dip_depth(
                    ops,
                    side.other(),
                    ed,
                    e,
                    &over,
                    fc,
                    (q.at, length),
                    proved,
                    budget,
                    stop,
                )?;
                let held = q.gap.max(length + proved.upper());
                // As [`lone_lens`]: only where no section or lying piece of this stage ends
                // within the lens beside the point; there the pieces place the dip (a crevice
                // a weld closes, a line two faces share), recorded where they are.
                let clear = out
                    .sections
                    .iter()
                    .filter_map(|x| x.ends)
                    .chain(out.lying.iter().map(|x| x.ends))
                    .flatten()
                    .filter(|&j| j != i)
                    .filter_map(|j| points.get(j))
                    .all(|x| x.at.distance(q.at) > held);
                if clear && depth.recorded() {
                    dips.push(DipLens {
                        point: i,
                        faces: t.faces,
                        at: q.at,
                        gap: held,
                    });
                }
                break 'sides;
            }
        }
    }
    Ok(dips)
}

/// PF5141: whether the tangent point `q` is a circle's touch its plane supports on the other
/// side's face ([`supported_dip`] within the operands' own accuracies, PF4072's reading): the
/// touch is exact, so a section's ends within its spread are the touch's rounding.
fn exact_touch(ops: Operands<'_>, q: &Point) -> bool {
    let capture = ops.capture();
    Side::BOTH.into_iter().any(|side| {
        let (mine, theirs) = match side {
            Side::A => (&q.on[0], &q.on[1]),
            Side::B => (&q.on[1], &q.on[0]),
        };
        let [On::Face { face, .. }] = mine.as_slice() else {
            return false;
        };
        let Some(fc) = ops.of(side).face(*face) else {
            return false;
        };
        theirs.iter().any(|o| {
            let On::Edge { edge, .. } = *o else {
                return false;
            };
            let Some(ed) = ops.of(side.other()).edge(edge) else {
                return false;
            };
            let EdgeShape::Curve { curve: e, .. } = ed.shape() else {
                return false;
            };
            supported_dip(fc, e, q.at, capture).is_some_and(|b| {
                b <= crate::points::own_accuracies(ops, side.other(), ed, None, fc, q.at, capture)
            })
        })
    })
}

/// PF4072: how far, at most, the circle `e` reaches into the solid of `face` (a cylinder or a
/// sphere whose solid is its inside) within `length` of the touch `at`, read from the
/// circle's plane alone, in mm, enclosed in intervals; `None` for other curves and surfaces,
/// or where the solid is not the inside. The inside of a cylinder or a sphere is convex: a
/// plane leaves it wholly on one side of its distance `h` from the axis (the centre), so a
/// curve in that plane reaches in at most `r - h`. Where the plane's normal leans `d` (its
/// cosine with the axis) off square to the axis, the plane comes nearer the axis by
/// `d / sqrt(1 - d^2)` for each unit along it, `d L / sqrt(1 - d^2)` within `L` of the touch
/// (`h` read at the touch moved into the plane). A countersink's rim circle in the plane
/// tangent to a r1000 cylinder's side (SolidCraft's countersunk hole on a plane tangent to a
/// cylinder at eps 0, sc-911 G25 [77]) touches the side at two points and nowhere else, its
/// bound `1.1e-13`; [`dip_stretch`] read the foot's rounding there as a dip (proved to
/// `4.8e-12` over `2.2e-5` of the rim, past the operands' own `3.2e-12`) and the build removed
/// a lens at each touch.
// perf: per tangent edge touch of a circle on a cylinder or a sphere, a few interval dot
// products and one square root, where [`dip_stretch`]'s walk and [`dip_depth`]'s gap searches
// no longer run for a supported touch.
fn supported_dip(face: Face<'_>, e: &Curve, at: Point3, length: f64) -> Option<f64> {
    let Curve::Circle(c) = e else {
        return None;
    };
    let dot = |p: Vec3<Ivl>, q: Vec3<Ivl>| p.x * q.x + p.y * q.y + p.z * q.z;
    let m = c.frame().z().as_vec().map(Ivl::from);
    let centre = c.frame().origin().map(Ivl::from);
    // the touch moved into the circle's plane
    let p = at.map(Ivl::from);
    let rise = dot(p - centre, m);
    let on = p - m.map(|x| x * rise);
    let (depth, sense) = match face.surface() {
        Surface::Cylinder(k) => {
            let a = k.frame().z().as_vec().map(Ivl::from);
            let o = k.frame().origin().map(Ivl::from);
            let lean = dot(m, a);
            let w = m - a.map(|x| x * lean);
            let wl = dot(w, w).sqrt();
            if !wl.is_positive() {
                return None;
            }
            let h = Ivl::from(dot(on - o, w).mig()) / wl;
            let slack = Ivl::from(lean.mag()) * Ivl::from(length) / wl;
            (Ivl::from(k.radius().mm()) - h + slack, k.sense())
        }
        Surface::Sphere(k) => {
            let o = k.frame().origin().map(Ivl::from);
            let h = Ivl::from(dot(on - o, m).mig());
            (Ivl::from(k.radius().mm()) - h, k.sense())
        }
        _ => return None,
    };
    // Front is along the surface's normal, outward for a forward surface.
    let (inside, outside) = match sense {
        scx_num::frame::Sense::Forward => (FaceSide::Back, FaceSide::Front),
        scx_num::frame::Sense::Reversed => (FaceSide::Front, FaceSide::Back),
    };
    let solid = |s: FaceSide| face.shell(s).region().is_solid();
    if !solid(inside) || solid(outside) {
        return None;
    }
    Some(depth.hi.max(0.0)).filter(|b| b.is_finite())
}

/// The stretch of the curve `e` (its edge's `interval`) about `tq` over which it stands past
/// `face` of `side` into that side's material, from the tangent point `tq` to just past each
/// crossing: each end stands on the face's other side by no more than the curve does at `tq`,
/// so the stretch's largest distance from the face is the dip's depth. `None` where the curve
/// at `tq` does not stand past the face (a graze outside it, or within rounding), where it
/// runs past the face farther than `capture` along it either way (no one place), or past the
/// edge's ends (the dip is the edge's end's, not a lens the point stands for).
///
/// The walk to each crossing starts at the chord the depth `d` gives against the relative
/// curvature bound `k` (the face's largest principal curvature and the curve's own), `sqrt(2 d /
/// k)` along the curve, no longer than the true one; it doubles until the curve stands on the
/// face's other side, then halves the bracket until the end there stands no farther off than
/// `d`. The halving keeps the bracket's sign change and so assumes one crossing in it: a
/// bracket holding three finds one of them, and the stretch may then end short of the far
/// crossing or hold a bump back over the face. Neither is trusted here: the caller proves the
/// whole stretch's gap to the face by a certified curve-surface search and classes the depth
/// from that ([`dip_depth`]), never from the walk's samples. A search from a stated bound, not
/// a retry: each step reads one surface foot.
#[expect(clippy::too_many_arguments, reason = "the dip's read-only context")]
fn dip_stretch(
    face: Face<'_>,
    side: Side,
    e: &Curve,
    interval: &Extent1d,
    tq: f64,
    capture: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent1d>, BooleanError> {
    // The curve's height over the face at `s`, toward the face's normal at the foot, with
    // the foot's uv. A foot the surface cannot give (no uv box, a NURBS search that fails)
    // reads nothing: the point is then left as stage 3 made it, as on main, never refused
    // here (not a fallback: no other reading is tried).
    let height = |s: f64, budget: &mut Budget| -> Result<Option<(f64, Point2)>, BooleanError> {
        let p = e.point(s);
        let (uv, foot) = match surface_foot(face, side, p, budget, stop) {
            Ok((uv, foot, _)) => (uv, foot),
            Err(e @ (BooleanError::Cancelled | BooleanError::Exhausted { .. })) => return Err(e),
            Err(_) => return Ok(None),
        };
        Ok(face
            .surface()
            .normal(uv, [Approach::Above; 2])
            .map(|n| ((p - foot).dot(n.as_vec()), uv)))
    };
    let Some((h0, uv)) = height(tq, budget)? else {
        return Ok(None);
    };
    let past = face
        .shell(if h0 > 0.0 {
            FaceSide::Front
        } else {
            FaceSide::Back
        })
        .region()
        .is_solid();
    let d = h0.abs();
    if !past || d == 0.0 || !d.is_finite() {
        return Ok(None);
    }
    let jet = e.jet::<2>(tq, Approach::Above);
    let (d1, d2) = (jet.d[0], jet.d[1]);
    let speed = d1.length();
    let bend = d1.cross(d2).length() / (speed * speed * speed);
    let Some(k) = face
        .surface()
        .normal_curvature(uv, [Approach::Above; 2], d1)
        .map(|b| b.largest + bend)
        .filter(|k| *k > 0.0 && k.is_finite())
    else {
        return Ok(None);
    };
    if !(speed > 0.0 && speed.is_finite()) {
        return Ok(None);
    }
    let first = (2.0 * d / k).sqrt() / speed;
    let mut ends = [tq; 2];
    for (end, way) in ends.iter_mut().zip([-1.0, 1.0]) {
        // doubling: the first step on the face's other side
        let mut inner = tq;
        let mut step = first;
        let outer = loop {
            let s = tq + way * step;
            if !interval.contains_value(s, 0.0) || step * speed > capture {
                return Ok(None);
            }
            let Some((h, _)) = height(s, budget)? else {
                return Ok(None);
            };
            if h * h0 <= 0.0 {
                break (s, h);
            }
            inner = s;
            step *= 2.0;
        };
        // halving: the end on the other side no farther off than the dip's depth
        let (mut s_out, mut h_out) = outer;
        while h_out.abs() > d {
            let mid = 0.5 * (inner + s_out);
            if mid == inner || mid == s_out {
                break;
            }
            let Some((h, _)) = height(mid, budget)? else {
                return Ok(None);
            };
            if h * h0 <= 0.0 {
                (s_out, h_out) = (mid, h);
            } else {
                inner = mid;
            }
        }
        *end = s_out;
    }
    Ok(Extent1d::new(ends[0], ends[1]))
}

/// The extent of the touch the end circle `c` of a cylinder or cone wall makes with the plane
/// `p` at its lowest point, dipping past it inside the coincidence `reach` ([`lone_lens`]),
/// and the dip's depth bracketed: less the rounding (a lower bound on it, PF3435) and plus it
/// (an upper bound, which [`lone_lens`] reads against the resolution):
/// the farthest any point of the lens (the part of the solid past the plane) lies from the
/// circle's lowest point, bounded above; `0` where the circle does not pass the plane. `None`
/// where it dips past `reach` (a crossing, not a touch), where no wall of the edge `ed` is the
/// cylinder or cone the circle ends, or where the wall runs on past the plane from the circle
/// (the rim does not close the lens).
///
/// The height of the circle over the plane is the sinusoid `h_c + M cos(t - phi)`, read from
/// the circle at `0`, `pi / 2` and `pi`; the dip is `d = M - |h_c|`, raised by the rounding of
/// the copies at the operands' largest coordinate. The rim passes the plane only within the half-angle
/// `w = acos(1 - d / M)` of its lowest point, a chord `2 r sin(w / 2)` from it.
///
/// Along the wall's axis `z` into the face (PF3441): the section `t` in is a disc of radius
/// `r + g t` (`g` the wall's slope along `z`, `0` for a cylinder) whose centre rises `s t`
/// (`s = z . n`, `n` the plane's normal toward the circle's centre) and whose lowest point
/// falls `g m t` (`m = M / r`, the sine of the normal's angle to the axis). So the section's
/// lowest point stands at `s' t - d`, `s' = s - g m`, and no section past `T = d / s'` meets
/// the plane; `s' <= 0`, or `T` past the wall's far end, is the wall running on past it. The section's part past the plane is a
/// segment at most `d / m` deep, its farthest point from the section's lowest point a chord
/// end, `sqrt(2 (r + g t) depth)` away: at most the rim's chord times
/// `sqrt(1 + max(g, 0) T / r)`. The section's lowest point lies `t sqrt(1 + g^2)` along the
/// generator from the circle's, so the lens lies within
/// `T sqrt(1 + g^2) + chord sqrt(1 + max(g, 0) T / r) + d` of the point (the `d` covers the
/// merged point standing off the lowest point). A cylinder's is `T + chord + d`.
// perf: three circle points, an arc cosine, a sine and two square roots per
// circle-on-plane lone touch.
fn touch_lens(
    ops: Operands<'_>,
    side: Side,
    ed: Edge<'_>,
    c: &scx_curve::Circle,
    p: &scx_surface::Plane,
    reach: f64,
) -> Option<(f64, [f64; 2])> {
    let (q, n) = (p.frame().origin(), p.frame().z().as_vec());
    let h = |t: f64| (c.point(t) - q).dot(n);
    let (h0, h1, h2) = (h(0.0), h(0.5 * PI), h(PI));
    let hc = 0.5 * (h0 + h2);
    let big_m = fmath::hypot(h0 - hc, h1 - hc);
    let r = c.radius().mm();
    let centre = c.frame().origin();
    let size = (centre - q).length() + r;
    // The rounding is read at the operands' largest coordinate (`ops.size()`), as everywhere
    // else: `size` above is a local distance, and the dip's cancellation scales with where
    // the bodies stand (a rim `1e-5` under a top at `(1e5, -1e5, 1e5)` reads its dip `1e-11`
    // off, past a bracket read at the local size, about `5e-14`).
    let rounding = scx_num::tol::rounding_of_copies(ops.size()).mm();
    let d = big_m - hc.abs() + rounding;
    if !d.is_finite() || big_m <= 0.0 || d - 2.0 * rounding > reach {
        return None;
    }
    let w = fmath::acos((1.0 - d / big_m).clamp(-1.0, 1.0));
    let chord = 2.0 * r * fmath::sin(0.5 * w);
    let axis = c.frame().z().as_vec();
    let (z, slope, uv, length) = ed.fins().find_map(|fin| {
        let g = ops.of(side).face(fin.face)?;
        // the wall's frame, its axis along `v`, and its radius and slope at `v`
        let (frame, sense, at, slope) = match g.surface() {
            Surface::Cylinder(k) => (k.frame(), k.sense(), k.radius().mm(), 0.0),
            Surface::Cone(k) => (k.frame(), k.sense(), k.radius().mm(), k.slope()),
            _ => return None,
        };
        let z = frame.z().as_vec() * sense.sign();
        let off = centre - frame.origin();
        let v_c = off.dot(z);
        let coaxial = (at + slope * v_c - r).abs() <= reach
            && z.cross(axis).length() * size <= reach
            && (off - z * v_c).length() <= reach;
        // the wall's side of the circle along the axis, from its uv box's heights
        let v = g.uv_box()?.y_interval();
        let length = (v.max() - v_c).abs().max((v.min() - v_c).abs());
        coaxial.then_some((z, slope, v.mid() - v_c, length))
    })?;
    let (into, g) = if uv >= 0.0 { (z, slope) } else { (-z, -slope) };
    let s = into.dot(n) * hc.signum();
    let rise = s - g * big_m / r;
    if rise.is_nan() || rise <= 0.0 {
        return None;
    }
    let deep = d / rise;
    // PF6507: a wall whose far end still passes the plane there runs on past it, as one that
    // rises by nothing does (a cone lying on its side along a generator, its rise the
    // rounding of nothing, held a lens 3.6e10 wide at each end).
    if deep >= length {
        return None;
    }
    let extent = deep * fmath::hypot(1.0, g) + chord * (1.0 + g.max(0.0) * deep / r).sqrt() + d;
    extent
        .is_finite()
        .then_some((extent.max(0.0), [d - 2.0 * rounding, d]))
}

/// The tangent merged points where an edge or a vertex of one side touches the other side inside a
/// face, and no pair's touch names the point (PF3336): stage 3 holds the point on one side
/// as a face alone, on the other as an edge or a vertex. A cylinder's end circle resting on
/// a block's top at one point, tilted up from it, is one: no pair's section passes there
/// (the cap's plane meets the top along a line that leaves the disc at the point, the
/// side wall's section ends there), so the point is held by stage 3 alone. One touch for
/// each face of the other side at its edge or vertex, so the build finds the one it keeps;
/// the face side holds it as the pin's isolated vertex (a lone vertex, D5, BO25), the other
/// side's boundary passes through it already.
// perf: one pass over the merged points, a face list per edge or vertex point; no geometry.
pub(crate) fn edge_touches(
    ops: Operands<'_>,
    points: &[Point],
    spans: &[Span],
    found: &FaceFace,
) -> Vec<Touch> {
    let mut out = Vec::new();
    for (i, p) in points.iter().enumerate() {
        if found.touches.iter().any(|t| t.point == Some(i)) {
            continue;
        }
        // Only where an edge touches a surface without crossing it (stage 3's tangent
        // point): an edge crossing a face makes a section through the point, which cuts
        // the face's piece there. PF3384: so does a vertex held on a face's inside alone,
        // none of its edges at the point, where no section or lying piece of this stage
        // ends: a cube's corner standing on a block's top a hair over it, which no pair's
        // section reaches (the corner's faces meet the top's plane in lines that leave
        // them at the corner). One point where its edges all leave the face to one side,
        // none where they cross it, one lies along it or the corner is off it
        // ([`corner_on`]); where none of these is proved the build refuses to keep both
        // sides unjoined there.
        let resting = Side::BOTH.into_iter().find_map(|side| {
            let (mine, theirs) = match side {
                Side::A => (&p.on[0], &p.on[1]),
                Side::B => (&p.on[1], &p.on[0]),
            };
            match (mine.as_slice(), theirs.as_slice()) {
                ([On::Vertex(v)], [On::Face { face, uv }]) => Some((side, *v, (*face, *uv))),
                _ => None,
            }
        });
        let ended = || {
            found
                .sections
                .iter()
                .filter_map(|x| x.ends)
                .chain(found.lying.iter().map(|x| x.ends))
                .any(|e| e.contains(&i))
        };
        let alone = match resting {
            _ if p.tangent => true,
            Some((side, v, at)) if !ended() => match corner_on(ops, side, v, at, spans) {
                CornerOn::Point => true,
                CornerOn::Unproved => false,
                CornerOn::Through | CornerOn::Apart => continue,
            },
            _ => continue,
        };
        for side in Side::BOTH {
            let (mine, theirs) = match side {
                Side::A => (&p.on[0], &p.on[1]),
                Side::B => (&p.on[1], &p.on[0]),
            };
            let [On::Face { face, .. }] = mine.as_slice() else {
                continue;
            };
            let body = ops.of(side.other());
            let mut walls: Vec<(FaceId, Entity)> = theirs
                .iter()
                .flat_map(|o| match *o {
                    On::Edge { edge, .. } => body
                        .edge(edge)
                        .into_iter()
                        .flat_map(|e| e.fins().map(|fin| (fin.face, Entity::Edge(edge))))
                        .collect::<Vec<_>>(),
                    On::Vertex(v) => body
                        .vertex(v)
                        .into_iter()
                        .flat_map(scx_brep::Vertex::edges)
                        .flat_map(|e| e.fins().map(|fin| (fin.face, Entity::Vertex(v))))
                        .collect(),
                    On::Face { .. } => Vec::new(),
                })
                .collect();
            walls.sort_unstable();
            walls.dedup_by_key(|w| w.0);
            for (g, theirs) in walls {
                out.push(Touch {
                    faces: match side {
                        Side::A => [*face, g],
                        Side::B => [g, *face],
                    },
                    at: p.at,
                    point: Some(i),
                    on: match side {
                        Side::A => [Entity::Face(*face), theirs],
                        Side::B => [theirs, Entity::Face(*face)],
                    },
                    alone,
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
    /// The edges' crossings read beside tangent points ([`dip_crossings`]).
    dips: Dips,
    kept: Vec<(Ask, u64, Asks)>,
}

/// One general intersection's answer: the traced answer, the proof a sampled answer owes
/// ([`general::intersect_sampled`]), and the basis the march's sampled arm records where it
/// took it ([`FaceFace::decided`]).
type Asks = (Traced, Option<Owed>, Option<Basis>);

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
    /// The caller's proofs: under [`Proofs::Sample`] the march's spans are sampled.
    proofs: Proofs,
    /// How near a rim stands for the section beside it ([`crate::mouth::Pinch::parts`]).
    sides: general::SideReach,
    /// Stage 3's proved crossings of one face's rim with the other's surface
    /// ([`rim_crossings`]).
    crossings: Vec<general::RimCrossing>,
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
    /// [`general::intersect_spindles`]: both faces are parts of spindle tori, recorded so.
    Spindles(general::SpindlePair),
}

/// The spindle torus a face on `s` over `over` is recorded on.
pub(crate) fn spindle_torus(s: &Surface, over: &Extent2d) -> Option<scx_surface::SpindleTorus> {
    match s {
        Surface::Procedural(p) => match p.definition() {
            scx_surface::Definition::Revolution(r) => r.spindle_torus(over),
            _ => None,
        },
        _ => None,
    }
}

/// The spindle tori the two faces are recorded on, read through nets standing off them by
/// `gaps`, where the pair is read by the difference of its tori's forms ([`Route::Spindles`],
/// rows PF7135, PF7136): the one place that is decided, for the faces' section and for a seam of
/// one against the other ([`read_spindles`]). It reads the surfaces' definitions and which part of
/// its torus each face is on, so two faces cut from the same two supports are the same pair.
///
/// `None` unless both are on spindle tori; and `None`, the general method's pair, where the two
/// touch ([`general::SpindlePair::touches`]) so that only that method answers it, or it answers it
/// better:
///
/// - the two are not equal parts about one centre ([`general::SpindlePair::alike`]): only those
///   have their touches put on the traced form as nodes, and a wider part that touches another
///   from outside or inside, or one of another length, is refused there;
/// - an apex of one is an apex of the other ([`general::SpindlePair::share_an_apex`]), whether or not
///   they touch elsewhere: the traced form has no branch that ends there;
/// - the crossing's branches pass each other by the touch instead of meeting: two surfaces one
///   place there by the resolution, on two curves that are not;
/// - a face's seam runs through the touch, or nearer it than the traced form tells two places
///   apart ([`general::SpindlePair::one_place`]). Through it to rounding, the general method takes
///   the node to the seam, as one place with its point there; farther off it refuses the pair by
///   name, where the traced form built a body with an edge that turns back on itself (two square to
///   each other, a seam 1e-6 mm beside). A seam farther off still is another place to both methods;
/// - the two faces' seams cross each other within the resolution of the touch
///   ([`general::SpindlePair::meridians_cross_by`]): the crossing of the seams is a point of both
///   faces, and one place with the touch. The general method takes the node there; the traced form
///   keeps it beside the point, with a piece of branch between them shorter than the resolution;
/// - a rim of a face's extent runs by it within the resolution, the face has no vertex there, and the
///   rim is an end of the surface itself, past which no window opens ([`opened`]). Any other such rim is
///   opened past the touch ([`spindle_windows`]), the node is inside the window as any other, and the
///   branches are cut where they cross the face's own edges: a tip whose rim is its valleys' lowest
///   point does not reach the touch its extent does (PF11523). At a vertex the crossing's branches
///   end on the face itself;
/// - its widest circle, where its net is cut, does so but not through it to rounding: two parts
///   whose centres stand a hair apart along an axis.
fn spindle_pair(
    faces: [Face<'_>; 2],
    boxes: [&Extent2d; 2],
    gaps: [f64; 2],
    res: Resolution,
) -> Option<general::SpindlePair> {
    let surfaces = faces.map(Face::surface);
    let ([sa, sb], [ua, ub]) = (surfaces, boxes);
    let tori = [spindle_torus(sa, ua)?, spindle_torus(sb, ub)?];
    // Decided from the definitions alone, not the nets' distances, which the two callers read
    // differently.
    let pair = general::SpindlePair::new(tori, [0.0; 2])?;
    let zone = res.zone().mm();
    // Two within the zone are one surface, and have no crossing.
    if pair.apart_at_most() > zone {
        let touches = pair.touches(zone);
        let nodes = touches.is_empty() || pair.alike(zone);
        if pair.share_an_apex(zone) || !nodes || touches.iter().any(|t| t.open) {
            return None;
        }
        let one = pair.rounding();
        let one_place = pair.one_place(zone);
        let mut seams = [None; 2];
        for (k, ((f, over), torus)) in faces.into_iter().zip(boxes).zip(&tori).enumerate() {
            let s = f.surface();
            let ends_by = |p: Point3| {
                f.loops()
                    .flat_map(scx_brep::Loop::uses)
                    .any(|u| u.start().point().distance(p) <= zone)
            };
            let at = |u: f64, v: f64| s.point(Point2::new(u, v));
            // A whole turn's seam is where the surface's period starts; a face that stops short of
            // it has none.
            let seam = match s.domain().u {
                ParamDomain::Periodic { period, base, .. } => {
                    crate::contact::lifts(period, over.x_interval(), 0.0, base)
                        .next()
                        .map(|_| at(base, over.mid().y))
                }
                _ => None,
            };
            if let Some(slot) = seams.get_mut(k) {
                *slot = seam;
            }
            let rise = |v: f64| (at(over.x_min(), v) - torus.origin).dot(torus.axis);
            let ends = [over.y_min(), over.y_max()];
            let shut = opened(s, over, [true; 2]).map_or([true; 2], |[low, high]| {
                [low >= over.y_min(), high <= over.y_max()]
            });
            let rims = (ends.into_iter().zip(shut))
                .filter(|(_, shut)| *shut)
                .map(|(v, _)| rise(v));
            let rims: Vec<f64> = rims.collect();
            let by_a_line = |p: Point3| {
                let widest = pair.off_parallel(p, k, 0.0);
                seam.is_some_and(|q| pair.off_meridian(p, k, q) <= one_place)
                    || (rims.iter().any(|h| pair.off_parallel(p, k, *h) <= zone) && !ends_by(p))
                    || (widest > one && widest <= zone)
            };
            if touches.iter().any(|t| by_a_line(t.at)) {
                return None;
            }
        }
        if let [Some(p), Some(q)] = seams
            && (touches.iter()).any(|t| pair.meridians_cross_by(t.at, [p, q]) <= zone)
        {
            return None;
        }
    }
    general::SpindlePair::new(tori, gaps)
}

/// The spindle pair the two faces, read as `reads` over their boxes, are traced as
/// ([`Route::Spindles`]): the one decision for the faces' section and for an edge of one against the
/// other ([`read_spindles`]), so that both read one form. `None` for any other pair, in any mode but
/// [`Proofs::Sample`], and where a net's distance is no bound.
fn traced_spindles(
    faces: [Face<'_>; 2],
    boxes: [&Extent2d; 2],
    reads: [&(Cow<'_, Surface>, f64); 2],
    proofs: Proofs,
    res: Resolution,
) -> Option<general::SpindlePair> {
    if !matches!(proofs, Proofs::Sample) {
        return None;
    }
    let ([fa, fb], [ra, rb]) = (faces, reads);
    let [ga, gb] = [
        gap_of(fa.surface(), ra, proofs),
        gap_of(fb.surface(), rb, proofs),
    ];
    (ga.certified && gb.certified)
        .then(|| spindle_pair(faces, boxes, [ga.gap, gb.gap], res))
        .flatten()
}

/// [`traced_spindles`] for an edge of one of the faces, `faces` in the operands' order: each net read
/// over the window its face is traced over ([`spindle_windows`]), as the faces' section reads it.
/// `None` too where a net does not stand for its face there.
///
/// # Errors
///
/// As [`read_as`].
// perf: two reads of nets already made, for an edge between two faces on spindle tori under Sample.
pub(crate) fn read_spindles(
    faces: [Face<'_>; 2],
    boxes: [&Extent2d; 2],
    proofs: Proofs,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<general::SpindlePair>, SurfaceError> {
    if !matches!(proofs, Proofs::Sample) {
        return Ok(None);
    }
    let ([fa, fb], [ua, ub]) = (faces, boxes);
    let [wa, wb] = spindle_windows(faces, [*ua, *ub], proofs, res);
    let zone = res.zone().mm();
    let ra = read_as(fa.surface(), &wa, zone, proofs, budget, stop)?;
    let rb = read_as(fb.surface(), &wb, zone, proofs, budget, stop)?;
    let own = |r: &(Cow<'_, Surface>, f64)| matches!(*r.0, Surface::Procedural(_));
    if own(&ra) || own(&rb) {
        return Ok(None);
    }
    Ok(traced_spindles(faces, boxes, [&ra, &rb], proofs, res))
}

/// `over`, the uv box of `f`, without what its rounding passes a corner of a closed net by: a side a
/// rounding past a knot line the net may turn a corner at, on any copy of it, is put on the line
/// where every use is proved on the near side ([`scx_brep::UseGeom::stays`]), so nothing of the face
/// is left out. What lies past the line is on the wall round the corner: a side of a post was
/// refused against a tool through its corner for what the tool does there (row `PF9313`). The
/// face's own box stays as it is.
///
/// perf: a closed net's knot lines near its sides, and the loops' stored numbers where one is there.
fn up_to_corners(f: Face<'_>, over: Extent2d) -> Extent2d {
    let Surface::Nurbs(n) = f.surface() else {
        return over;
    };
    let side = |axis: ParamAxis, x: f64, above: bool| {
        let Some(period) = n.period(axis) else {
            return x;
        };
        let near = cut_rounding(period, x);
        let (lo, hi) = if above { (x, x + near) } else { (x - near, x) };
        (n.knot_lines(axis, lo, hi).into_iter().flatten())
            .find(|l| l.times >= n.degree(axis))
            .map(|l| l.at)
            .filter(|&at| f.uses().all(|u| u.geom().stays(axis, at, above)))
            .unwrap_or(x)
    };
    let (u, v) = (ParamAxis::U, ParamAxis::V);
    Extent2d::from_bounds(
        side(u, over.x_min(), true),
        side(v, over.y_min(), true),
        side(u, over.x_max(), false),
        side(v, over.y_max(), false),
    )
    .unwrap_or(over)
}

/// How far past a touch on its end a face's window is opened, over the window's height: a choice of
/// work, far more than the squares that hold the node and far less than the face's other half.
const PAST: f64 = 0.125;

/// The ends of `over` along the axis of `s`, each moved out by [`PAST`] of the extent where `past` says
/// so, as far as the surface runs; `None` where that has no ends.
fn opened(s: &Surface, over: &Extent2d, past: [bool; 2]) -> Option<[f64; 2]> {
    let ParamDomain::Bounded(whole) = s.domain().v else {
        return None;
    };
    let [low, high] = past.map(|p| if p { PAST * over.y_length() } else { 0.0 });
    Some([
        (over.y_min() - low).max(whole.min()),
        (over.y_max() + high).min(whole.max()),
    ])
}

/// The windows two faces are traced over: their boxes, but for a pair read by the difference of its
/// tori's forms ([`spindle_pair`]) a face's extent along its axis is opened by [`PAST`] of itself
/// at an end of its box that runs through a place the two touch at.
///
/// A spindle cut back to its valley ends there at its widest circle, and the crossing's node with
/// the next spindle of the star is on that end. A node on the window's rim is told from a branch
/// along the rim only where a square of the net holds both, and where a square's side fell by the
/// node decided it: the same two spindles, whole, were traced, and one cut back was refused
/// (`Unresolved`, stars of leans 0, 10, 20 and 0, 60, 120, 30). Inside the window the node is one as
/// any other. What is traced past the face is cut at the vertex the face has there and left out by
/// the face's own trim, as a section past any trim is.
// perf: the pair's route is decided once more, and a face opened so is traced over an eighth more.
fn spindle_windows(
    faces: [Face<'_>; 2],
    boxes: [Extent2d; 2],
    proofs: Proofs,
    res: Resolution,
) -> [Extent2d; 2] {
    if !matches!(proofs, Proofs::Sample) {
        return boxes;
    }
    let [ba, bb] = &boxes;
    let Some(pair) = spindle_pair(faces, [ba, bb], [0.0; 2], res) else {
        return boxes;
    };
    let zone = res.zone().mm();
    let touches = pair.touches(zone);
    let mut out = boxes;
    for (k, ((f, over), torus)) in faces.iter().zip(&mut out).zip(pair.tori()).enumerate() {
        let s = f.surface();
        let by_a_touch = |v: f64| {
            let on = s.point(Point2::new(over.x_min(), v)) - torus.origin;
            let rise = on.dot(torus.axis);
            (touches.iter()).any(|t| pair.off_parallel(t.at, k, rise) <= zone)
        };
        let past = [by_a_touch(over.y_min()), by_a_touch(over.y_max())];
        if past != [false; 2]
            && let Some([low, high]) = opened(s, over, past)
            && let Some(wide) = Extent2d::from_bounds(over.x_min(), low, over.x_max(), high)
        {
            *over = wide;
        }
    }
    out
}

impl Asked {
    /// The answer to `ask`: the one kept when the same was asked before in this stage (its
    /// units charged again), else `call`'s, kept.
    fn answer(
        &mut self,
        ask: Ask,
        budget: &mut Budget,
        stop: &Stop,
        call: impl FnOnce(&mut Budget) -> Result<Asks, SsiError>,
    ) -> Result<Asks, SsiError> {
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

/// A cylinder's and a cone's `v` is a height, a length. At a tangent contact on a rim the
/// height of the section can stand past the separately placed rim by
/// the rounding of the copies. Clipping the trace there turns a closed
/// branch into one with two open ends, much farther apart than the
/// rounding. Include that rounding in the search at the contacted end
/// only, whatever the other face is. The periodic interval, real trims and contact tests stay
/// put. The rim's own height would not do: the section's end is rounded apart from it too.
///
/// Where the touch is on a rim of the other face too ([`ends_there`]), both windows move or
/// neither: the tracing reads the two rims as one line where they meet, and one moved past the
/// other parts them (a rod's foot and a thread's end in one plane were left unresolved,
/// `rod_into_thread`'s rod 3e-6 off the thread's rim). The other's moves where its `v` is a height
/// too and the touch at an end of it ([`rim_ends`]).
///
/// Unless the other's rim there is a straight edge ([`on_a_ruling`]) and its section with the wall
/// runs nearly along this rim ([`runs_along_rim`], row PF10280): the two rims cross there, tangent
/// point or not, and with the wall's left where it is stored the section ends short of the ruling (a hole's wall over the round
/// of an upright edge, at `(1e5, -2e5, 5e4)`: 1.3e-11 of height is 1.4e-6 along the round and 5e-5
/// along the hole's rim, past the reach of the point where the rims cross).
///
/// `side` is the operand of the face `window` is of, `wall` its surface; `other` and `beside` are
/// the other face's. A cone's window stops at its apex. A net ends at its knots and a sphere's or
/// a torus's `v` is an angle: their windows are left as they are, as is every window of bodies so
/// far out (2.8e9 mm at the usual resolution) that the rounding reaches the zone.
/// perf: one height per tangent point of a pair with a cylinder or a cone, two on both rims; one
/// normal per point of a pair of two such walls.
fn rim_window(
    ops: Operands<'_>,
    ix: &Index,
    points: &[Point],
    faces: [FaceId; 2],
    side: Side,
    [wall, other]: [&Surface; 2],
    [window, beside]: [Extent2d; 2],
) -> Extent2d {
    if !matches!(wall, Surface::Cylinder(_) | Surface::Cone(_)) {
        return window;
    }
    let round = scx_num::tol::rounding_of_copies(ops.size()).mm();
    let zone = ops.a.resolution().zone().mm();
    if round >= zone {
        return window;
    }
    let (mut lo, mut hi) = (window.y_min(), window.y_max());
    for i in ix.through(faces[0], faces[1]) {
        let Some(q) = points.get(i) else {
            continue;
        };
        let ([_, face], [_, on]) = match side {
            Side::A => (faces, [&q.on[0], &q.on[1]]),
            Side::B => ([faces[1], faces[0]], [&q.on[1], &q.on[0]]),
        };
        let grazing = on_a_ruling(ops, side.other(), face, on)
            && runs_along_rim(wall, other, q.at, round / zone, zone);
        if !(q.tangent || grazing) {
            continue;
        }
        if ends_there(ops, side.other(), face, on)
            && rim_ends(other, beside, q.at, round) == [false; 2]
        {
            if !grazing {
                continue;
            }
        } else if !q.tangent {
            continue;
        }
        let [low, high] = rim_ends(wall, window, q.at, round);
        if low {
            lo = window.y_min() - round;
        }
        if high {
            hi = window.y_max() + round;
        }
    }
    // Never past the apex, unless the face's own box is.
    match wall.domain().v {
        ParamDomain::AtLeast { from, .. } => lo = lo.max(from.min(window.y_min())),
        ParamDomain::AtMost { to, .. } => hi = hi.min(to.max(window.y_max())),
        _ => {}
    }
    Extent2d::from_bounds(window.x_min(), lo, window.x_max(), hi).unwrap_or(window)
}

/// Whether the section of the cylinder or cone `wall` with the cylinder or cone `other` runs at `p`
/// so nearly along `wall`'s rim, a circle about its axis, that `slope` of its way may be all it
/// climbs. A choice of where to search a little farther, read at the point, and no proof that the
/// section stays near the rim or leaves it: a window that is wider than it need be finds the same
/// section, cut by the same trims.
///
/// The section's direction is square to both normals, its climb the part of it along `wall`'s axis;
/// over a chord of `zone` the two walls turn it by about `zone (1 / rho + 1 / rho') / (2 |n x m|)`,
/// allowed past `slope`. No where a wall has no normal at `p`, or the two normals are so near
/// parallel that the walls' turn over the zone may hold any direction.
fn runs_along_rim(wall: &Surface, other: &Surface, p: Point3, slope: f64, zone: f64) -> bool {
    // the unit normal at `p`, the axis and one over the radius
    let read = |s: &Surface| {
        let (frame, grows) = match s {
            Surface::Cylinder(c) => (c.frame(), 0.0),
            Surface::Cone(c) => (c.frame(), c.slope_along_z()),
            _ => return None,
        };
        let (out, axis) = (p - frame.origin(), frame.z().as_vec());
        let radial = out - axis * out.dot(axis);
        let rho = radial.length();
        let normal = radial - axis * (grows * rho);
        Some((normal * normal.length().recip(), axis, rho.recip()))
    };
    let (Some((n, axis, bend)), Some((m, _, other_bend))) = (read(wall), read(other)) else {
        return false;
    };
    let along = n.cross(m);
    let (sine, turn) = (along.length(), zone * (bend + other_bend));
    // false for a NaN or an infinite curvature too
    sine > turn && along.dot(axis).abs() <= sine * slope + 0.5 * turn
}

/// Whether a point `on` entities of `side` is on a straight rim of its cylinder or cone `face`, a
/// ruling: a line edge the face uses once, or a vertex of one.
fn on_a_ruling(ops: Operands<'_>, side: Side, face: FaceId, on: &[On]) -> bool {
    let body = ops.of(side);
    let ruling = |e: Edge<'_>| {
        let straight = matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        );
        straight && e.fins().filter(|f| f.face == face).count() == 1
    };
    on.iter().any(|o| match *o {
        On::Vertex(v) => body.vertex(v).is_some_and(|v| v.edges().any(ruling)),
        On::Edge { edge, .. } => body.edge(edge).is_some_and(ruling),
        On::Face { .. } => false,
    })
}

/// Which ends of a cylinder's or a cone's `window`, low and high, stand within `round` of the
/// height of `p`; neither for a wall whose `v` is no height.
fn rim_ends(wall: &Surface, window: Extent2d, p: Point3, round: f64) -> [bool; 2] {
    let (frame, sense) = match wall {
        Surface::Cylinder(c) => (c.frame(), c.sense()),
        Surface::Cone(c) => (c.frame(), c.sense()),
        _ => return [false; 2],
    };
    let h = (p - frame.origin()).dot(frame.z().as_vec() * sense.sign());
    [window.y_min(), window.y_max()].map(|end| (h - end).abs() <= round)
}

/// Whether a point `on` entities of `side` is on a rim of its face `face`: an edge the face uses
/// once, or a vertex of one. A seam, which it uses twice, is inside it.
fn ends_there(ops: Operands<'_>, side: Side, face: FaceId, on: &[On]) -> bool {
    let body = ops.of(side);
    let rim = |e: Edge<'_>| e.fins().filter(|f| f.face == face).count() == 1;
    on.iter().any(|o| match *o {
        On::Vertex(v) => body.vertex(v).is_some_and(|v| v.edges().any(rim)),
        On::Edge { edge, .. } => body.edge(edge).is_some_and(rim),
        On::Face { .. } => false,
    })
}

/// Stage 3's crossings of a rim of the face pair `faces` (`a`'s, `b`'s) with the other face's
/// surface, for the general intersector (row PF3434, [`general::intersect_crossing`]): each
/// of stage 3's merged points (`found`; not the points this stage adds) through both faces,
/// not tangent, inside one face (at its `uv` there) and on an edge of the other. Such a point
/// is proved where it is: stage 2 placed it on the edge as a crossing, and two of them
/// farther apart than the reach are two places. A pair asked again with seeds added asks
/// with the same crossings, so the stage's kept answer serves it.
///
/// A cylinder's seam in another cylinder is said to part the two branches there (`parted`, row `PF9974`)
/// only where [`crate::own_crossing::OwnCrossings::seam_past`], which stage 2 split it by, reads that it cuts both and
/// that they do not meet in a node at the neck beside it. Any other is left to the intersector's own test.
fn rim_crossings(
    ops: Operands<'_>,
    ix: &Index,
    found: &[Point],
    faces: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<general::RimCrossing>, BooleanError> {
    let mut parts = |on: Side, e: EdgeId, face: FaceId| {
        let (Some(ed), Some(face)) = (ops.of(on).edge(e), ops.of(on.other()).face(face)) else {
            return Ok(false);
        };
        let (
            EdgeShape::Curve {
                curve: Curve::Line(l),
                interval,
            },
            Surface::Cylinder(_),
        ) = (ed.shape(), face.surface())
        else {
            return Ok(false);
        };
        let reach = ops.coincidence(recorded(ed.accuracy()), face.accuracy());
        let past =
            (ix.crossings).seam_past(ops, (on, ed), (l, *interval), face, reach, budget, stop)?;
        Ok::<_, BooleanError>(matches!(past, Some(SeamPast::Cuts { parted: true, .. })))
    };
    let [fa, fb] = faces;
    let mut out = Vec::new();
    for i in ix.through(fa, fb) {
        let Some(p) = found.get(i) else {
            continue;
        };
        if p.tangent {
            continue;
        }
        let [on_a, on_b] = &p.on;
        for (side, face, own, other) in [(0, fa, on_a, on_b), (1, fb, on_b, on_a)] {
            let inside = own.iter().find_map(|o| match *o {
                On::Face { face: f, uv } if f == face => Some(uv),
                _ => None,
            });
            let on_rim = other.iter().any(|o| matches!(o, On::Edge { .. }));
            if let (Some(uv), true) = (inside, on_rim) {
                let on_side = if side == 0 { Side::B } else { Side::A };
                let mut parted = false;
                for o in other {
                    if let On::Edge { edge, .. } = *o {
                        parted = parted || parts(on_side, edge, face)?;
                    }
                }
                out.push(general::RimCrossing::Through { side, uv, parted });
            }
        }
    }
    Ok(out)
}

/// The nodes of the face pair `faces` that the stated tangent contacts `stated` name (row
/// PF6586): each of stage 3's merged points on a stated edge that bounds one of the two faces, a
/// face tangent to a support along it, and on an edge that bounds the other face and that
/// support. Where the other face is tangent to the support too (the intersector proves it on the
/// two surfaces, [`general::RimCrossing::Node`]) the pair's section passes through the point.
fn stated_nodes(
    ops: Operands<'_>,
    ix: &Index,
    found: &[Point],
    stated: &[crate::given::TangentPair],
    faces: [FaceId; 2],
) -> Vec<general::RimCrossing> {
    let [fa, fb] = faces;
    let mut out = Vec::new();
    for &(_, _, side, fact) in stated {
        let crate::Fact::TangentAlong {
            edge,
            own,
            face: support,
            ..
        } = fact
        else {
            continue;
        };
        let (mine, other) = match side {
            Side::A => (fa, fb),
            Side::B => (fb, fa),
        };
        if own != mine || support == other {
            continue;
        }
        let bounds = |e: EdgeId| {
            ops.of(side.other()).edge(e).is_some_and(|e| {
                let on = |f: FaceId| e.fins().any(|fin| fin.face == f);
                on(other) && on(support)
            })
        };
        for i in ix.through(fa, fb) {
            let Some(p) = found.get(i) else {
                continue;
            };
            let [on_a, on_b] = &p.on;
            let (here, there) = match side {
                Side::A => (on_a, on_b),
                Side::B => (on_b, on_a),
            };
            if here
                .iter()
                .any(|o| matches!(*o, On::Edge { edge: e, .. } if e == edge))
                && there
                    .iter()
                    .any(|o| matches!(*o, On::Edge { edge: e, .. } if bounds(e)))
            {
                let node = general::RimCrossing::Node { at: p.at };
                if !out.contains(&node) {
                    out.push(node);
                }
            }
        }
    }
    out
}

/// What the general intersector reads for `o` over its uv box `uv`, and the gap that adds
/// ([`read_as`]; the pair's accuracy then holds it).
///
/// # Errors
///
/// [`BooleanUnsupported::Nurbs`] for a procedural face whose net cannot stand for it (its
/// knots' box short of `uv`, or its bound past the zone; under [`Proofs::Prove`] the bound
/// proved, where the net states an estimate, row PF7071). The budget and the stop, from that
/// proof.
fn traced_as<'s>(
    o: &Of<'s>,
    uv: &Extent2d,
    res: Resolution,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Cow<'s, Surface>, f64), BooleanError> {
    let read =
        read_as(o.face.surface(), uv, res.zone().mm(), proofs, budget, stop).map_err(|e| {
            let site = crate::error::NurbsSite::Traced;
            BooleanError::of_surface(e, o.side.operand(), o.face.id(), site)
        })?;
    if matches!(*read.0, Surface::Procedural(_)) {
        return Err(BooleanError::Unsupported(BooleanUnsupported::Nurbs {
            operand: o.side.operand(),
            at: Entity::Face(o.face.id()),
            site: crate::error::NurbsSite::Traced,
        }));
    }
    Ok(read)
}

/// A side's gap from its face's surface, where the face was read through a net standing for it
/// (row PF2656, [`FaceFace::nets`]): at the same uv where the net has that uv. Where the face's box
/// runs a little past the net's knots (row PF8450), the net is not carried on past them: it is the
/// distance from the face's point to the net cut at its edge, one coordinate moved back to the knots
/// and then the other, with the net's own bound there. A trace on the net stays inside its knots.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct NetGap {
    /// The gap, in mm: the net's stated bound (0 for a surface read as itself).
    pub(crate) gap: f64,
    /// Whether `gap` is a certified bound: the surface read as itself, or a net whose proof
    /// is [`NetProof::Certified`](scx_surface::NetProof::Certified), or was proved for this read
    /// ([`read_as`] under [`Proofs::Prove`]). An unproven fit's bound or a deferred net's
    /// estimate is not one, and no record may state it as proved.
    pub(crate) certified: bool,
}

/// The [`NetGap`] of `read` ([`traced_as`] of a face on `surface`, under `proofs`).
fn gap_of(surface: &Surface, read: &(Cow<'_, Surface>, f64), proofs: Proofs) -> NetGap {
    let certified = match (&read.0, surface) {
        (Cow::Borrowed(_), _) => true,
        (Cow::Owned(_), Surface::Procedural(p)) => {
            matches!(p.proof(), scx_surface::NetProof::Certified { .. })
                || (p.pad_is_estimate() && p.stated_estimate(proofs).is_none())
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

/// Whether a read of a face on `surface` through its net rests on an estimate under `proofs`
/// ([`scx_surface::Procedural::stated_estimate`]).
fn rests_on_estimate(surface: &Surface, proofs: Proofs) -> bool {
    matches!(surface, Surface::Procedural(p) if p.stated_estimate(proofs).is_some())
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

/// What `face` reaches in its surface's parameters, or `uv`, a box that holds it, where no extent
/// is found.
fn reached(
    face: Face<'_>,
    uv: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Extent2d, BooleanError> {
    match face.uv_enclosure_within(budget, stop) {
        Ok(reach) => Ok(reach.unwrap_or(uv)),
        Err(CurveError::Exhausted(x)) => Err(BooleanError::of_budget(x)),
        Err(CurveError::Stopped) => Err(BooleanError::Cancelled),
        Err(_) => Ok(uv),
    }
}

/// The stretches of each edge that stage 2 proved to lie on a face of the other side, by side, edge and
/// face. Read once for all pairs: a pair then visits its own.
pub(crate) struct LyingRuns(BTreeMap<(Side, EdgeId, FaceId), Vec<[f64; 2]>>);

impl LyingRuns {
    /// One unit a span. A span the pin's drop read ([`Span::ranged`]) is sampled, and proves nothing.
    pub(crate) fn of<'s>(
        spans: impl IntoIterator<Item = &'s Span>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BooleanError> {
        let mut runs: BTreeMap<_, Vec<[f64; 2]>> = BTreeMap::new();
        for s in spans {
            stop.check()?;
            budget.charge(1)?;
            if !s.ranged {
                let own = runs.entry((s.side, s.edge, s.face)).or_default();
                own.push([s.t.min(), s.t.max()]);
            }
        }
        Ok(Self(runs))
    }

    /// Where `side`'s `edge` lies on `face` at both ends: a bound on how far a place of it can be from a
    /// place that a stretch holds. That is nought where the stretches cover it, and else the size of the
    /// largest gap between two of them, as where the face's own seam parts them. A closed edge has its
    /// ends in one gap. `None` where no stretch reaches an end, however short the edge.
    ///
    /// perf: a few units a stretch of this edge on this face, and one a point of the curve's net for each
    /// gap.
    pub(crate) fn gap(
        &self,
        (side, edge, face): (Side, Edge<'_>, FaceId),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, BodyqError> {
        let mut spend = |units: u64| {
            stop.check().map_err(|_| BodyqError::Cancelled)?;
            budget
                .charge(units)
                .map_err(|e| BodyqError::Exhausted { limit: e.limit })
        };
        let (EdgeShape::Curve { curve, interval }, Some(held)) =
            (edge.shape(), self.0.get(&(side, edge.id(), face)))
        else {
            return Ok(None);
        };
        let closed = edge.start().id() == edge.end().id();
        // a stretch across a closed edge's vertex stands a period past its interval
        let turns: &[f64] = if closed { &[-1.0, 0.0, 1.0] } else { &[0.0] };
        let (first, last) = (interval.min(), interval.max());
        let mut runs = Vec::new();
        for [lo, hi] in held {
            for turn in turns {
                spend(1)?;
                let by = turn * interval.length();
                if hi + by >= first && lo + by <= last {
                    runs.push([lo + by, hi + by]);
                }
            }
        }
        runs.sort_by(|x, y| x[0].total_cmp(&y[0]));
        let net = match curve {
            Curve::Nurbs(n) => n.points().len() as u64,
            _ => 1,
        };
        // the size of the piece between two places, both of which it holds
        let mut size = |from: f64, to: f64| {
            if to <= from {
                return Ok::<f64, BodyqError>(0.0);
            }
            spend(net)?;
            let ball = curve.piece_ball(from, to);
            Ok(ball.map_or(f64::INFINITY, |(_, r)| 2.0 * r))
        };
        let Some(&[start, mut to]) = runs.first() else {
            return Ok(None);
        };
        let mut gap = 0.0_f64;
        for &[lo, hi] in &runs {
            gap = gap.max(size(to, lo)?);
            to = to.max(hi);
        }
        if closed {
            let over = Ivl::from(size(first, start)?) + Ivl::from(size(to, last)?);
            gap = gap.max(over.hi);
        } else if start > first || to < last {
            return Ok(None);
        }
        Ok(gap.is_finite().then_some(gap))
    }
}

/// [`stage`], the branch points made merged points into `added` (numbered after
/// `found`'s).
#[expect(clippy::too_many_lines, reason = "one pass over the pairs")]
fn pairs<'o>(
    ops: Operands<'o>,
    found: &Interference,
    (added, spreads, joins, moved): (
        &mut Vec<Point>,
        &mut Vec<Spreading>,
        &mut Vec<pole_join::Join>,
        &mut Vec<Moved>,
    ),
    (seeds, shut, besides): (&[EdgeEnd], &BTreeSet<[FaceId; 2]>, &[crate::weld::Beside]),
    (sampled, proofs): (bool, Proofs),
    (asked, kept): (&mut Asked, &mut general::KeptCells<'o>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(FaceFace, Vec<EdgeEnd>), BooleanError> {
    let touched = &found.touched;
    let mut ix = Index::of(
        ops,
        touched,
        (&found.points, &found.spans, &found.apart),
        proofs,
    );
    let res = ops.a.resolution();
    let mut out = FaceFace {
        crossings: found.touched.apart().clone(),
        vertex_touches: found.touches.clone(),
        shared_corners: shared_corners(&found.touches, &found.points),
        shortened: found.shortened.clone(),
        ..FaceFace::default()
    };
    let mut beside = Vec::new();
    // the stretches that stand only along a strip ([`bounds_a_strip`])
    let mut by_strip: Vec<Span> = Vec::new();
    let mut off = Vec::new();
    let mut pole_along: Vec<PoleAlong> = Vec::new();
    let mut fresh = Vec::new();
    let mut made = Vec::new();
    let mut touching: Vec<Touching> = Vec::new();
    // The seeds first: merged points from the start, their stretches lying spans.
    for seed in seeds {
        let i = found.points.len() + added.len();
        ix.add(i, &seed.point);
        if shut.contains(&seed.faces) {
            ix.mouths.insert(i, seed.faces);
        }
        added.push(seed.point.clone());
        beside.extend(seed.spans.iter().copied());
    }
    let mut readings = found.readings.clone();
    // made for the first pair that asks
    let mut lying_runs: Option<LyingRuns> = None;
    let twins = crate::twin_faces::TwinFaces::of(ops, &found.pairs);
    // A rim past half the coincidence off the other wall stands for their section only in a
    // selection that keeps no part of one operand cut off by the other (row PF7452: a cone
    // 7e-6 aside of a loft's round end; cut out of the loft it left the two walls crossing
    // beside the rim, `FacesCross`). A subtract, and an arrangement kept for any selection,
    // trace the section there instead.
    let sides = if found.pinch.is_some_and(|p| !p.parts()) {
        general::SideReach::Whole
    } else {
        general::SideReach::Half
    };
    for (at, &(fa, fb)) in found.pairs.iter().enumerate() {
        stop.check()?;
        let earlier = out.sections.len();
        // A pair standing for one operand's own two faces meets only where stage 2 found
        // (`TwinFaces`, row PF4180).
        // Nor does one whose faces are proved clear of each other ([`crate::clear`]).
        if twins.stand_in(fa, fb) || touched.clear().faces(fa, fb) {
            budget.charge(1)?;
            continue;
        }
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
        let (mut ua, mut ub) = (uv(&oa)?, uv(&ob)?);
        let (sa, sb) = (face_a.surface(), face_b.surface());
        // PF8508: two rounds beside one ball touch where their rims cross, and past a rim the whole
        // tori cross again. A uv box holds the pcurves' enclosures: 5e-5 mm past the rim of a
        // round already cut along a line shorter than a tenth of a millimetre. So where the two
        // meet in closed form over what the faces reach, and only there, they are asked over that.
        // perf: an extent search a torus face of a mirrored pair the box is too wide for.
        if let (Surface::Torus(_), Surface::Torus(_)) = (sa, sb) {
            let form = |a: &Extent2d, b: &Extent2d| {
                general::in_closed_form(sa, a, sb, b, res, res.approx())
            };
            if !form(&ua, &ub) {
                let (na, nb) = (
                    reached(face_a, ua, budget, stop)?,
                    reached(face_b, ub, budget, stop)?,
                );
                if form(&na, &nb) {
                    (ua, ub) = (na, nb);
                }
            }
        }
        let windows = [up_to_corners(face_a, ua), up_to_corners(face_b, ub)];
        let [va, vb] = spindle_windows([face_a, face_b], windows, proofs, ops.a.resolution());
        let (ta, tb) = (
            traced_as(&oa, &va, res, proofs, budget, stop)?,
            traced_as(&ob, &vb, res, proofs, budget, stop)?,
        );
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
            // PF8400: so are two of which one is proved clear of the other.
            if touched.clear().faces(fa, fb)
                || crate::planes::parted(
                    ops,
                    [face_a, face_b],
                    [&ua, &ub],
                    pair,
                    &mut readings,
                    budget,
                    stop,
                )?
            {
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
            let ((plane, plane_uv), own, read, uv) = match side {
                Side::A => ((sb, &ub), sa, &ta, &ua),
                Side::B => ((sa, &ua), sb, &tb, &ub),
            };
            let read = crate::tangent_along::NetRead::of(
                own,
                uv,
                (&read.0, read.1),
                rests_on_estimate(own, proofs),
            );
            let contact = match fact {
                crate::Fact::CrossesAlong { .. } => crate::tangent_along::Contact::Crossing,
                crate::Fact::TangentAlong { order, .. } => {
                    crate::tangent_along::Contact::Tangent { order }
                }
                _ => crate::tangent_along::Contact::TANGENT,
            };
            // a cone's round (row PF6586): proved from its definition, not its net's rows
            if let (Surface::Cone(cone), crate::Fact::TangentAlong { order: 1, .. }) = (plane, fact)
            {
                let met = read.map_or(crate::tangent_ball::Contact::NoProof, |read| {
                    crate::tangent_ball::meets_along(cone, own, &read, reach)
                });
                match met {
                    crate::tangent_ball::Contact::Proved => {}
                    crate::tangent_ball::Contact::Estimated => {
                        out.sampled.push(([fa, fb], Owed::TangentContact));
                    }
                    crate::tangent_ball::Contact::NoProof => {
                        return Err(BooleanError::Unsupported(BooleanUnsupported::TangentFact {
                            fact,
                        }));
                    }
                }
                continue;
            }
            let met = read.map_or(crate::tangent_along::Tangent::NoProof, |read| {
                crate::tangent_along::meets_along(plane, plane_uv, &read, reach, contact)
            });
            match met {
                crate::tangent_along::Tangent::Proved { .. } => continue,
                // No outcome of the check refutes the fact (PF2753): unsupported, not false.
                crate::tangent_along::Tangent::NoProof => {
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
        // A union keeps a lens under the tolerance between leaning cylinders as their
        // crossing, as main builds it; the other selections read it as one touch and leave
        // it out, named (PF4035; the 12-14 ruling on sub-resolution lenses by operation).
        // The lens of two walls that cross closes past their rims on this pair (PF7021, PF7022):
        // the one decision of the walls' crossing holds here too.
        let lens = if ix.crossings.close_the_lens(fa, fb) {
            analytic::ThinLens::Closing
        } else if found.pinch.is_some_and(crate::mouth::Pinch::unites) {
            analytic::ThinLens::Cross
        } else {
            analytic::ThinLens::Touch
        };
        if lens == analytic::ThinLens::Cross && crate::removed::leaning(sa, sb) {
            out.crossed.insert([fa, fb]);
        }
        // A ball or a rod that touches a rod as designed is stored a rounding off it. A join and
        // a common part take the touch's curves. A cut asks for the walls as stored, which gives
        // the touch only within the radius' own rounding: both its faces lie on one side of the
        // touch, so past that a gap the stored numbers do hold would be told as a pinch, and no
        // reading of the numbers tells it from a touch (PF10301, PF10309). A cut whose operands lie on
        // unlike sides of two rods' walls is a join or a common part there, and is read as one. So is any
        // cut in a corner of both walls, where they pinch none, within the opening its faces allow (PF12295).
        let joined = match found.pinch {
            Some(p) if p.cuts() => crate::read_touch::joined_by_a_cut(ops, [face_a, face_b])?,
            Some(p) => !p.parts(),
            None => false,
        };
        let places = if joined {
            let reach = Accuracy::new(Length::from_mm(ops.coincidence(pa_acc, pb_acc)))
                .ok_or_else(unbounded)?;
            let res = ops.a.resolution();
            let own = |budget: &mut Budget| ix.paid_capture(ops, budget, stop);
            let held = (reach, res);
            crate::read_touch::places([face_a, face_b], [&ua, &ub], held, own, budget, stop)?
        } else if found.pinch.is_some_and(crate::mouth::Pinch::cuts) {
            crate::read_touch::cut_places(ops, [face_a, face_b], [&ua, &ub], budget, stop)?
        } else {
            // A symmetric difference, an arrangement kept for any selection, an imprint.
            analytic::Places::AsStored
        };
        // perf: the pair's class once more, only for a cone and a cylinder.
        let crescent = crate::crescent::touch([face_a, face_b], reach);
        if let Some(SharedCrescent::Along(line)) = crescent {
            out.crescents.insert([fa, fb], (line, reach));
        }
        let over = touched.over_seams(ops, [face_a, face_b], reach);
        // The decision site CoincideBudget (PF4645): two nets certified one surface within the
        // pin's budget of exact work under Sample; its mark is recorded on what the pair builds.
        let mut closed = ops
            .closed_form_under(
                proofs,
                [sa, sb],
                [&ua, &ub],
                pa_acc,
                pb_acc,
                touched.rims(ops, Side::A, face_a, face_b),
                (lens, places),
                over.beyond(),
            )?
            .settle_with(|m| out.decided.push(([fa, fb], m.site().basis())));
        if matches!(closed, Closed::Solved(_))
            && ops.ring_rod_sampled([sa, sb], [&ua, &ub], [pa_acc, pb_acc], (lens, places))?
        {
            out.ring_rod.insert([fa, fb]);
        }
        // PF12536: a joint of a wall that crosses the plane beside it is no line of the two.
        closed =
            crate::flat_dip::off_the_seams(ops, touched, [face_a, face_b], closed, budget, stop)?;
        // PF6944: the pieces of the section beside a generator the faces leave out are the touch
        // of an edge in contact beside them, where one is shown to run all along each.
        if let Some(SharedCrescent::Beside(line)) = &crescent {
            closed = uncarried(
                ops,
                touched,
                &ix,
                (found, added),
                (&of, line),
                closed,
                budget,
                stop,
            )?;
        }
        // A wall the selection pinches at the pair's tangent contact: its mouth instead
        // (PF2786, [`crate::mouth`]).
        let mut welded = false;
        // The other half of a weld across a block's edge (PF4075): its arc is the pair's
        // section, as a weld's curve is.
        let half = besides.iter().find(|b| b.faces == [fa, fb]);
        if let Some(b) = half {
            closed = Closed::Solved(Intersection::Pieces {
                curves: vec![b.curve.clone()],
                points: Vec::new(),
            });
            welded = true;
        }
        if let Some(pinch) = found.pinch.filter(|_| half.is_none()) {
            let reach = Accuracy::new(Length::from_mm(ops.coincidence(pa_acc, pb_acc)))
                .ok_or_else(unbounded)?;
            let (answer, mouth) = crate::mouth::open(
                ops,
                pinch,
                found.links.as_ref(),
                [face_a, face_b],
                [&ua, &ub],
                &over,
                reach,
                closed,
                budget,
                stop,
            )?;
            closed = answer;
            if mouth == crate::mouth::Answer::AtEdge {
                out.at_edge.insert([fa, fb]);
            }
            if let crate::mouth::Answer::Opened { crevice } = mouth {
                out.opened.insert([fa, fb]);
                if crevice {
                    out.crevices.insert([fa, fb]);
                }
            } else if let crate::mouth::Answer::Touching { crevice } = mouth {
                out.touching.insert([fa, fb]);
                if crevice {
                    out.held_crevices.insert([fa, fb]);
                }
            } else if pinch.unites()
                && let Closed::Solved(answer) = closed
            {
                // PF2785: a union's touch where the solids overlap is its weld's curve.
                let (answer, weld) = crate::weld::weld(
                    ops,
                    [face_a, face_b],
                    [&ua, &ub],
                    [pa_acc, pb_acc],
                    answer,
                    (budget, stop),
                )?;
                match weld {
                    crate::weld::Welded::Weld(w) => {
                        welded = true;
                        out.welds.push(w);
                    }
                    crate::weld::Welded::Held(w) => out.held.push(w),
                    crate::weld::Welded::No => {}
                }
                closed = Closed::Solved(answer);
            }
        }
        // PF3553: a plane-torus pair answered empty whose touch the plane face's extent
        // clipped out, its lens under the resolution still reaching into the face: the touch
        // reading leaves that lens out, so the build names it (a union refused above).
        if matches!(closed, Closed::Solved(Intersection::Empty))
            && let Some(at) =
                crate::weld::clipped_torus_lens(ops, [face_a, face_b], [pa_acc, pb_acc])?
        {
            out.clipped.push(([fa, fb], at));
        }
        // A slim cone's tip past the plane by more than the coincidence, its section too narrow for
        // an edge: nothing of this resolution can cut the tip off, and with no cut the tip was
        // left on the cone and nothing said. Only where both faces have the section.
        if let Closed::Solved(Intersection::Pieces { points, .. }) = &closed {
            let acc = if pa_acc > pb_acc { pa_acc } else { pb_acc };
            for p in points.iter().filter(|p| p.narrow) {
                if !outside_one(ops, &ix, &of, p.point, acc, budget, stop)? {
                    return Err(BooleanError::Refused(BooleanRefusal::ShorterThanResolution));
                }
            }
        }
        // Two parts of spindle tori (rows PF7135, PF7136): one method for them all, chosen here
        // from the two definitions where no closed form answers. Whether they are one surface is
        // decided once, for the two whole parts; else they are traced, however near.
        // Under [`Proofs::Sample`] only: the method proves no branch that ends at a crossing node
        // yet, and the general one, which stays the proving arm's, proves some of them (two
        // spindles square to each other).
        // perf: a star of four equal spindles made one by one, sampled, in G instructions against the
        // general method's, by how far the seams stand off the touch: 13.9 and 13.6 at 10 degrees,
        // 17.0 and 14.2 at 30, 21.3 and 13.1 at 45, and 21.8 at 60, which that method refuses. Two
        // spindles 45 degrees apart cost 2.8 and 2.7, two 2 degrees apart 2.6 and 21.4.
        let spindles = traced_spindles(
            [face_a, face_b],
            [&ua, &ub],
            [&ta, &tb],
            proofs,
            ops.a.resolution(),
        );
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
        } else if let Some(spheres) = one_sphere([sa, sb], reach) {
            match sphere_region(
                ops,
                &|side, ed, over| {
                    ix.along(side, ed, over)
                        .into_iter()
                        .map(|(t, _)| t)
                        .collect()
                },
                spheres,
                [face_a, face_b],
                [&ua, &ub],
                reach,
                budget,
                stop,
            )? {
                Some(region) => Found::shared(region),
                None => continue,
            }
        } else if one_spindle(spindles, reach) {
            // One surface with no place in both faces: their edges are stage 2's.
            let Some(region) = shared_spindle([face_a, face_b], [&ua, &ub], reach, budget, stop)?
            else {
                continue;
            };
            Found::shared(region)
        } else if let Some(region) =
            readings.one_ball(ops, [face_a, face_b], [&ua, &ub], reach, budget, stop)?
        {
            Found::shared(region)
        } else {
            if undecided(budget)?.is_none() {
                continue;
            }
            // A round that runs on over the end of a curvature-continuous one touches the plane both
            // leave at one corner of its own, and only there (issue 3558, `scx_surface::corner_touch`): where
            // stage 2 has the merged point there, nothing is left to trace.
            let touches_at_a_corner =
                |read: &crate::tangent_along::NetRead<'_>,
                 (other, other_uv): (&Surface, &Extent2d),
                 faces: [Face<'_>; 2],
                 budget: &mut Budget|
                 -> Result<bool, BooleanError> {
                    let (Surface::Nurbs(net), Surface::Plane(plane), Some(gap)) =
                        (read.net(), other, read.strayed())
                    else {
                        return Ok(false);
                    };
                    // no merged point, no corner: nothing to ask the net for
                    let met = ix.through(fa, fb);
                    if met.is_empty() {
                        return Ok(false);
                    }
                    let net = (&**net, read.uv(), gap);
                    // a lone vertex in a face, or a pole: not read
                    let [Some(own), Some(others)] = faces.map(scx_bodyq::rims_as_drawn) else {
                        return Ok(false);
                    };
                    let rims = [&own[..], &others[..]];
                    budget
                        .charge((own.len() + others.len()) as u64)
                        .map_err(BooleanError::of_budget)?;
                    let at = touches_at(net, (plane, other_uv), rims, reach, budget, stop)
                        .map_err(|h| match h {
                            Halted::Exhausted(e) => BooleanError::of_budget(e),
                            Halted::Stopped => BooleanError::Cancelled,
                        })?;
                    let Some(p) = at else {
                        return Ok(false);
                    };
                    budget
                        .charge(met.len() as u64)
                        .map_err(BooleanError::of_budget)?;
                    // a merged point elsewhere is another place they meet: traced
                    Ok(met
                        .iter()
                        .all(|&i| (found.points.get(i)).is_some_and(|q| q.at.distance(p) <= reach)))
                };
            // A NURBS face standing on the plane of its own rim with the other face wholly
            // on the plane's far side meets it only along that rim, which stage 2's
            // edge-face tests answer (PF2714, `tangent_along::stands_clear`): nothing to
            // trace. A loft's wall leaving a cylinder's end rim is such a pair.
            // A procedural face, a round's, is read through its net (PF7660). A round against the
            // cylinder, cone, sphere or torus it leaves, on the other body, meets it only along its
            // rim too (PF8516, PF12602, `tangent_wall::stands_clear`): a rounded boss drawn longer, or
            // a tool the body was taken out of.
            // The proof against a wall reads the two as one place from the rim to wherever they meet
            // within the pair's coincidence. Where stage 2 has an edge of the wall crossing the net off
            // all of the net's edges, the walls part again there: a section ends at it, and
            // left out, the loop had no way on (PF11658, a bead's shaped end 4e-4 over its crown,
            // its edges recorded to 0.01).
            // perf: the edges that cross the net, only where nothing else cleared it; the pair traced,
            // where one is the wall's.
            let clear = |net: (Side, FaceId),
                         wall: FaceId,
                         (own, uv): (&Surface, &Extent2d),
                         read: &(Cow<'_, Surface>, f64),
                         (other, other_uv): (&Surface, Extent2d),
                         budget: &mut Budget|
             -> Result<bool, BooleanError> {
                let stated = rests_on_estimate(own, proofs);
                let Some(read) =
                    crate::tangent_along::NetRead::of(own, uv, (&read.0, read.1), stated)
                else {
                    return Ok(false);
                };
                if crate::tangent_along::stands_clear(&read, other, other_uv, reach).is_some() {
                    return Ok(true);
                }
                if ix.crossed_by(net, wall, budget, stop)? {
                    return Ok(false);
                }
                let faces = if net.0 == Side::A {
                    [face_a, face_b]
                } else {
                    [face_b, face_a]
                };
                if touches_at_a_corner(&read, (other, &other_uv), faces, budget)? {
                    return Ok(true);
                }
                let mut pay = |n: u64| {
                    stop.check()?;
                    budget.charge(n).map_err(BooleanError::of_budget)
                };
                crate::tangent_wall::stands_clear(&read, (other, 0.0), reach, &mut pay)
            };
            if clear((Side::A, fa), fb, (sa, &ua), &ta, (sb, ub), budget)?
                || clear((Side::B, fb), fa, (sb, &ub), &tb, (sa, ua), budget)?
            {
                continue;
            }
            // Two walls either side of a plane that the rims of both lie on, as two runs of a sweep
            // cut at a mitre are (issue 753), whose rims show every common point: stage 2 has them.
            // Their surfaces cross past the plane, where neither face is. Two walls that lap over each
            // other within the reach may cross from the one's rim to the other's: traced, unless their
            // rims lie on the other wall all the way, or the caller made both by one cut
            // ([`Fact::OneCut`](crate::Fact::OneCut)), which the result then owes.
            // perf: the cells of two faces for a pair of analytic walls about to be traced; a disc
            // swept over two arcs at a corner of 0.1 rad 6.8 s -> 0.14 s, at 0.001 rad refused after
            // 92 s -> built in 0.35 s.
            let shown = if scx_bodyq::reads_rims_on(sa) && scx_bodyq::reads_rims_on(sb) {
                let runs = match &mut lying_runs {
                    Some(runs) => &*runs,
                    none => none.insert(LyingRuns::of(&found.spans, budget, stop)?),
                };
                let known = scx_bodyq::RimsKnown {
                    cuts: &found.cuts,
                    lies: &|k, edge, budget, stop| {
                        let (side, face) = if k == 0 { (Side::A, fb) } else { (Side::B, fa) };
                        runs.gap((side, edge, face), budget, stop)
                    },
                };
                let span = |k, edge| {
                    let (side, face) = if k == 0 { (Side::A, fb) } else { (Side::B, fa) };
                    let [t] = runs.0.get(&(side, edge, face))?.as_slice() else {
                        return None;
                    };
                    Some(*t)
                };
                scx_bodyq::rims_show_with_span(face_a, face_b, reach, known, &span, budget, stop)
            } else {
                Ok(None)
            };
            match shown {
                Ok(Some(why)) => {
                    if why == scx_bodyq::RimsShow::ByCut {
                        out.by_cut.push([fa, fb]);
                    }
                    continue;
                }
                Err(BodyqError::Exhausted { limit }) => {
                    return Err(BooleanError::Exhausted { limit });
                }
                Err(BodyqError::Cancelled) => return Err(BooleanError::Cancelled),
                // what it cannot read is not proved
                Ok(None) | Err(_) => {}
            }
            let answer = if spindles.is_some() {
                None
            } else {
                let over = touched.over_seams(ops, [face_a, face_b], reach);
                readings.intersect(
                    ops,
                    ([face_a, face_b], over.beyond(), (lens, places)),
                    [&ua, &ub],
                    [pa_acc, pb_acc],
                    budget,
                    stop,
                )?
            };
            touching.extend(answer.as_ref().and_then(|r| r.touch));
            out.ring_rod_net |= answer.as_ref().is_some_and(|r| r.net_placed);
            if answer.as_ref().is_some_and(|r| r.sampled) {
                out.ring_rod.insert([fa, fb]);
            }
            let read = answer.and_then(|r| Some((Found::read(&r)?, r.surfaces, r.gaps)));
            // The same contact where the wall is a net itself (PF8611): asked where the pair would be
            // traced next.
            let mut held = |(own, uv): (&Surface, &Extent2d),
                            net: &(Cow<'_, Surface>, f64),
                            (side, other)| {
                let Some(wall) = readings.wall(ops, side, other, budget, stop)? else {
                    return Ok::<_, BooleanError>(false);
                };
                let stated = rests_on_estimate(own, proofs);
                let Some(net) = crate::tangent_along::NetRead::of(own, uv, (&net.0, net.1), stated)
                else {
                    return Ok(false);
                };
                let mut pay = |n: u64| {
                    stop.check()?;
                    budget.charge(n).map_err(BooleanError::of_budget)
                };
                crate::tangent_wall::stands_clear(&net, wall, reach, &mut pay)
            };
            if read.is_none()
                && (held((sa, &ua), &ta, (Side::B, face_b))?
                    || held((sb, &ub), &tb, (Side::A, face_a))?)
            {
                continue;
            }
            if let Some((f, walls, [ga, gb])) = read {
                out.readings.insert([fa, fb], (walls, [ga, gb]));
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
                    one_period(&ta.0, one_period(sa, va)),
                    one_period(&tb.0, one_period(sb, vb)),
                );
                let seams = [seams(face_a, wa), seams(face_b, wb)];
                let within = res.approx();
                let (na, nb) = (&*ta.0, &*tb.0);
                let moved = |side, walls, windows| {
                    rim_window(ops, &ix, &found.points, [fa, fb], side, walls, windows)
                };
                let (wa, wb) = (
                    moved(Side::A, [sa, sb], [wa, wb]),
                    moved(Side::B, [sb, sa], [wb, wa]),
                );
                // A side read through its net (an owned read; PF2656): the curves stand off the
                // net by what the tracing states, and off the face's definition by the net's
                // gap too, where that is a bound.
                let read = matches!(ta.0, Cow::Owned(_)) || matches!(tb.0, Cow::Owned(_));
                // The faces' own surfaces live as long as the operands, so what the
                // intersector makes of them is kept for their later pairs (PF4814); a net read
                // for one pair is not.
                let own = match (&ta.0, &tb.0) {
                    (Cow::Borrowed(x), Cow::Borrowed(y)) => Some([*x, *y]),
                    _ => None,
                };
                let gaps = [gap_of(sa, &ta, proofs), gap_of(sb, &tb, proofs)];
                let route = match (spindles, gaps) {
                    (Some(pair), _) => Route::Spindles(pair),
                    (None, [ga, gb]) if read && ga.certified && gb.certified => {
                        Route::Read([Length::from_mm(ga.gap), Length::from_mm(gb.gap)])
                    }
                    _ if sampled => Route::Sampled,
                    _ => Route::Proved,
                };
                let mut crossings = rim_crossings(ops, &ix, &found.points, [fa, fb], budget, stop)?;
                // A lens under the resolution that a rim cuts open: a subtraction and a common
                // part leave it out, and a union keeps it (PF11532, as `ThinLens` for the closed forms).
                if found.pinch.is_some_and(|p| !p.unites()) {
                    crossings.push(general::RimCrossing::Gone);
                }
                crossings.extend(stated_nodes(
                    ops,
                    &ix,
                    &found.points,
                    &found.tangent,
                    [fa, fb],
                ));
                let ask = Ask {
                    faces: [fa, fb],
                    surfaces: [na.clone(), nb.clone()],
                    windows: [wa, wb],
                    acc,
                    route,
                    res,
                    within,
                    sampled,
                    proofs,
                    sides,
                    crossings: crossings.clone(),
                };
                let (traced, owed, decided) = asked
                    .answer(ask, budget, stop, |budget| {
                        let (gaps, sampled) =
                            match route {
                                Route::Spindles(pair) => {
                                    let mut decided = None;
                                    let traced = general::intersect_spindles(
                                        na, &wa, nb, &wb, &pair, acc, &crossings, res, within,
                                        proofs, budget, stop,
                                    )
                                    .map_err(|r| r.error)?
                                    .settle_with(|m| decided = Some(m.site().basis()))
                                    .ok_or_else(|| SsiError::Untraced {
                                        at: na.point(wa.mid()),
                                    })?;
                                    return Ok((traced, None, decided));
                                }
                                Route::Read(gaps) => (gaps, sampled),
                                Route::Sampled => ([Length::ZERO; 2], true),
                                Route::Proved => ([Length::ZERO; 2], false),
                            };
                        // The decision site MarchCert's one fork (PF3302): its mark is taken
                        // here and recorded on what the pair builds (`FaceFace::decided`). A
                        // sampled arm's refusal refuses the operation as the Prove arm's does.
                        let mut decided = None;
                        let decision = match own {
                            Some([x, y]) => general::intersect_crossing_kept(
                                x, &wa, y, &wb, acc, gaps, &crossings, res, within, sampled,
                                proofs, sides, kept, budget, stop,
                            ),
                            None => general::intersect_crossing_under(
                                na, &wa, nb, &wb, acc, gaps, &crossings, res, within, sampled,
                                proofs, sides, budget, stop,
                            ),
                        };
                        let (traced, owed) = decision
                            .map_err(|r| r.error)?
                            .settle_with(|m| decided = Some(m.site().basis()));
                        Ok((traced, owed, decided))
                    })
                    .map_err(|e| BooleanError::of_ssi(e, fa, fb, kinds))?;
                out.sampled.extend(owed.map(|owed| ([fa, fb], owed)));
                out.decided.extend(decided.map(|basis| ([fa, fb], basis)));
                // The tracing's own debts, owed by the result built from the answer as a sampled
                // answer's proof is, each by itself: its retry (PF1216, `Owed::ScxRetry`), a start
                // its curves do not hold (PF7637), and a sliver (PF3006) or a meeting of the nets
                // (PF7882) left out as read at stations.
                out.sampled
                    .extend(traced.debts().map(|owed| ([fa, fb], owed)));
                if traced
                    .branches
                    .iter()
                    .any(|b| is_far_side(&b.certificate, res))
                {
                    out.far_sides.push([fa, fb]);
                }
                out.strips
                    .extend(traced.strips.iter().map(|&t| ([fa, fb], t)));
                if read {
                    out.nets.insert([fa, fb], gaps);
                    out.net_reads.insert([fa, fb], [na.clone(), nb.clone()]);
                }
                // A tangent cross bore (#652). The sampled march places the section as
                // before. Its samples cannot say how far the crossing runs beside the
                // node, so ask the proved march for that measurement alone. A missing
                // certificate leaves the vertex at its measured gap as before.
                // perf: one additional trace only for sampled cylinders with a crossing node.
                let read = if matches!((sa, sb), (Surface::Cylinder(_), Surface::Cylinder(_))) {
                    node_runs::read_at_crossing(&traced, &mut || {
                        stop.check()?;
                        Ok(budget.charge(1)?)
                    })?
                } else {
                    None
                };
                if let Some(read) = read {
                    if read {
                        // At most half of what is left, so that this alone never spends the
                        // grant. What it does spend is the Boolean's: a grant that would just
                        // have held the rest may not hold it after this.
                        let mut own = Budget::new(budget.remaining() / 2);
                        let proved =
                            general::intersect(na, &wa, nb, &wb, acc, res, within, &mut own, stop);
                        budget.record(own.used().min(own.limit()));
                        match proved {
                            Ok(proved) => out.keep_node_runs([fa, fb], &proved, budget, stop)?,
                            Err(e @ SsiError::Stopped) => {
                                return Err(BooleanError::of_ssi(e, fa, fb, kinds));
                            }
                            Err(_) => {}
                        }
                    } else {
                        out.keep_node_runs([fa, fb], &traced, budget, stop)?;
                    }
                }
                Found::traced(
                    traced,
                    res,
                    seams,
                    [na, nb],
                    (owed, decided, spindles.is_some()),
                    budget,
                    stop,
                )
                .map_err(|e| BooleanError::of_ssi(e, fa, fb, kinds))?
            }
        };
        let worst = if acc_a >= acc_b { acc_a } else { acc_b };
        let flats = out
            .readings
            .get(&[fa, fb])
            .and_then(|(walls, _)| Flats::of(walls, [acc_a, acc_b]));
        // Two cylinders answered partly coincident: the closed form's bands (PF670), whose
        // rulings' ends [`edge_end`] takes from the band.
        // Two planes likewise (PF3261, PF3262): the band about their shallow crossing.
        let planes = matches!((sa, sb), (Surface::Plane(_), Surface::Plane(_)));
        let banded = !found_here.coincident.is_empty()
            && (planes || matches!((sa, sb), (Surface::Cylinder(_), Surface::Cylinder(_))));
        // The ends of the bands' rulings (a band's ruling: a line the closed form placed off
        // both walls), from which [`edge_end`] takes the stretch of a rim inside a band.
        let mut rulings: Vec<Point3> = found_here
            .curves
            .iter()
            .filter(|(c, _)| banded && is_ruling(c))
            .flat_map(|(c, _)| [c.curve.point(c.span.min()), c.curve.point(c.span.max())])
            .collect();
        // A plane band's ruling ends on its faces' rims, not at their boxes' edges (a wall's
        // ruling runs the wall's whole box, a cap's band-end line crosses its rim inside the
        // box): where each rim crosses the ruling.
        // perf: one closed-form curve-plane crossing per rim edge per band-end line.
        let mut band_rims: Vec<RimCrossing> = Vec::new();
        if banded && planes {
            for (c, _) in found_here.curves.iter().filter(|(c, _)| is_ruling(c)) {
                band_rims.extend(plane_rulings([face_a, face_b], c, res, budget, stop)?);
            }
            rulings.extend(band_rims.iter().map(|r| r.at));
        }
        let shared: Vec<SharedRegion> = found_here
            .coincident
            .into_iter()
            .filter(|o| match o {
                // PF6253: the whole ends of two walls that cross share the end of their lens.
                SharedRegion::Polygon(o) => {
                    o.has_width(sa, reach) || ix.crossings.share_an_end(fa, fb)
                }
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
        let on_lying = branches(
            ops,
            &ix,
            &of,
            (&found_here.curves, &found_here.branches, &found.spans),
            (reach, worst),
            (&found.points, added),
            &mut near,
            budget,
            stop,
        )?;
        // A branch point on an edge lying on the other face (PF5245): a merged point from
        // here on, for this pair's curves, and the next pass's seed, as an open end's is.
        for end in on_lying {
            let i = found.points.len() + added.len();
            ix.add(i, &end.point);
            near.push(i);
            added.push(end.point.clone());
            made.push(end);
        }
        // A weld's circle is cut at a pole of its faces only within the resolution's zone over
        // `sqrt 2` ([`weld_seams`], as `weld`'s `passes_pole` builds it); a circle passing
        // farther off has its pole points read as before PF3997.
        let mark_within = core::f64::consts::FRAC_1_SQRT_2 * res.zone().mm();
        let marks_pole = welded
            && weld_passes_pole(
                ops,
                &of,
                &found_here.curves,
                (mark_within, reach, res.zone().mm() + reach),
            );
        if !marks_pole {
            let on_rims = pole_points(
                ops,
                &ix,
                &of,
                &found_here.curves,
                (res.zone().mm(), reach, worst),
                (&found.points, added),
                &mut near,
                budget,
                stop,
            )?;
            // One on a boundary edge cuts that edge too, for every pair through it: a merged
            // point and the next pass's seed, as a branch point on an edge is (PF8331).
            for end in on_rims {
                let i = found.points.len() + added.len();
                ix.add(i, &end.point);
                near.push(i);
                added.push(end.point.clone());
                made.push(end);
            }
        }
        // An opened mouth's edge from the pole runs inside the mouth to the mouth's edge
        // (PF2787, [`mouth_ends`]): opened with the plane's piece there, no contact.
        // A pole's edge that is the rim of a face opened with the other (PF2936) is that
        // mouth's closing arc; one whose mouth pair is still to be read waits for it.
        if !out.opened.contains(&[fa, fb]) {
            for p in pole_edge_along(
                ops,
                &of,
                (res.zone().mm() + reach, reach),
                [found.points.as_slice(), added.as_slice()],
                &near,
                budget,
                stop,
            )? {
                let later = found.pairs.get(at + 1..).unwrap_or_default();
                if p.mouths(ops).any(|m| out.opened.contains(&m)) {
                    continue;
                }
                if !p.mouths(ops).any(|[a, b]| later.contains(&(a, b))) {
                    return Err(p.refused());
                }
                pole_along.push(p);
            }
        }
        if welded {
            for (p, short) in weld_seams(
                ops,
                &of,
                &found_here.curves,
                (reach, res.zone().mm() + reach, mark_within),
                worst,
                budget,
                stop,
            )? {
                // A crossing a merged point on the same seam already holds within the reach
                // (the seam's own crossing of the neighbour face, a weld's half across an
                // edge standing `gap` off it, PF4075): that point cuts the curve there.
                let points = [found.points.as_slice(), added.as_slice()];
                if short.is_none()
                    && near.iter().any(|&j| {
                        merged(points, j).is_some_and(|m| {
                            m.at.distance(p.at) <= reach + m.gap && shares_edge(m, &p)
                        })
                    })
                {
                    continue;
                }
                let i = found.points.len() + added.len();
                // PF3421: the circle's piece between two seams' crossings, shorter than the
                // reach, is gone into the one point: named and recorded as a dip's lens.
                if let Some(gap) = short {
                    out.dips.push(DipLens {
                        point: i,
                        faces: [fa, fb],
                        at: p.at,
                        gap,
                    });
                }
                ix.add(i, &p);
                near.push(i);
                added.push(p);
            }
        }
        // A plane band's rims enter it where they cross a band-end line, at no contact of
        // stage 2's (inside the band the rim crosses the other face at no determined place,
        // [`analytic::in_band`]): each crossing is a merged point of its own, as an open end
        // on a rim is ([`edge_end`]), so the band-end line is cut there (PF3261, PF3262).
        for rc in &band_rims {
            let q = rc.at;
            let points = [found.points.as_slice(), added.as_slice()];
            if let Some(i) = near
                .iter()
                .copied()
                .find(|&i| merged(points, i).is_some_and(|m| m.at.distance(q) <= reach + m.gap))
            {
                // The point that holds the crossing stands for this rim's crossing too: a
                // point this stage made (at the other face's rim crossing, [`edge_end`]) is
                // put on this rim as well, so both rims are cut at the band's end (PF4211: a
                // crack's two walls, each rim leaving the other wall at one place, the point
                // made on one rim and the other wall's face, the other rim 7.7e-18 past the
                // reach; the piece read along that rim had no piece of the rim between its
                // ends: `UndecidedSpan` before the point was cut, `Defect(Piece)` after).
                if let Some(m) = i
                    .checked_sub(found.points.len())
                    .and_then(|j| added.get_mut(j))
                {
                    let k = usize::from(rc.side == Side::B);
                    if let Some(on) = m.on.get_mut(k)
                        && !on.iter().any(|o| match *o {
                            On::Edge { edge, .. } => edge == rc.edge,
                            On::Vertex(_) => true,
                            On::Face { .. } => false,
                        })
                    {
                        on.push(On::Edge {
                            edge: rc.edge,
                            t: rc.t,
                        });
                        on.sort_by_key(On::key);
                        m.gap = m.gap.max(m.at.distance(q));
                        ix.add_edge(i, rc.side, rc.edge, rc.t);
                    }
                }
                continue;
            }
            let Some(end) = edge_end(
                ops,
                &ix,
                points,
                &of,
                (q, Some(&rulings), 0.0),
                worst,
                budget,
                stop,
            )?
            else {
                continue;
            };
            beside.extend(end.spans.iter().copied());
            let i = found.points.len() + added.len();
            ix.add(i, &end.point);
            near.push(i);
            added.push(end.point.clone());
            made.push(end);
        }
        // The mirror plane of two rounds cuts their seams too (PF8508).
        // perf: a torus pair the mirrored form answers; closed form, two roots a seam.
        if let (Surface::Torus(_), Surface::Torus(_)) = (sa, sb)
            && !found_here.curves.is_empty()
            && general::in_closed_form(sa, &ua, sb, &ub, res, res.approx())
        {
            for at in mirrored_seams(ops, &of, reach) {
                let points = [found.points.as_slice(), added.as_slice()];
                if near.iter().any(|&i| {
                    merged(points, i).is_some_and(|m| m.at.distance(at.p) <= reach + m.gap)
                }) {
                    continue;
                }
                let end = match at.end {
                    Some(v) => vertex_end(&of, at.k, v, reach, budget, stop)?,
                    None => edge_end(
                        ops,
                        &ix,
                        points,
                        &of,
                        (at.p, None, 0.0),
                        worst,
                        budget,
                        stop,
                    )?,
                };
                let Some(end) = end else {
                    continue;
                };
                beside.extend(end.spans.iter().copied());
                let i = found.points.len() + added.len();
                ix.add(i, &end.point);
                near.push(i);
                added.push(end.point.clone());
                made.push(end);
            }
        }
        // Whether the walls are two rods with a lens under the resolution between them, each wall as
        // stage 2 read it: a net that is a cylinder is one here too, or an edge is cut for the lens and
        // the section's ends are not (PF11532). perf: both nets are read already where one is a net.
        let thin = {
            let mut walls = [Cow::Borrowed(sa), Cow::Borrowed(sb)];
            let rods = walls
                .iter()
                .all(|w| matches!(**w, Surface::Cylinder(_) | Surface::Nurbs(_)));
            let sides = [(Side::A, face_a), (Side::B, face_b)];
            for (wall, (side, face)) in walls.iter_mut().zip(sides).filter(|_| rods) {
                if let Some(r) = readings.of(ops, side, face, budget, stop)? {
                    *wall = Cow::Owned(r.surface().clone());
                }
            }
            let [a, b] = &walls;
            crate::rim_crossings::thin_lens(a, b, reach)
        };
        for (((((c, closed), given), sampled), stated), defs) in found_here
            .curves
            .iter()
            .zip(&found_here.given)
            .zip(&found_here.sampled)
            .zip(&found_here.stated)
            .zip(&found_here.defs)
        {
            let mut owes = BTreeSet::new();
            let across = sections(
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
                (worst, flats.as_ref()),
                budget,
                stop,
                (&mut out.sections, &mut off, &mut owes),
                (&found.spans, &mut beside, spreads, moved),
                joins,
                (
                    &mut fresh,
                    &mut asked.dips,
                    &rulings,
                    out.opened.contains(&[fa, fb]),
                    welded,
                    &mut by_strip,
                ),
                &found.touches,
                (
                    found.pinch.is_some_and(crate::mouth::Pinch::unites),
                    lens == analytic::ThinLens::Cross && thin,
                ),
            )?;
            if across {
                out.dropped_across.insert([fa, fb]);
            }
            out.passed.extend(owes.into_iter().map(|o| (o, [fa, fb])));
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
            out.sections.get(earlier..).unwrap_or_default(),
            &found.spans,
            worst,
            budget,
            stop,
            &mut beside,
        )?;

        for &p in &found_here.points {
            // PF8672: the intersector reads a ring's side of the pair in its uv box, and gives where
            // the seam comes within the reach of a plane as a touch.
            if off_the_seam([face_a, face_b], ops, p, reach) {
                continue;
            }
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
            // the lens there lost unread). Where only the one is a seam, that face runs on and
            // holds the touch inside it: read so for two leaning cylinders (PF11532: a rod's rim
            // on the other's seam, whose lens a common part then names).
            let (mut outside, mut boundary, mut edges) = (false, 0, 0);
            for o in &of {
                match place(ops, &ix, *o, p, worst, Want::First, budget, stop)? {
                    Place::Outside => outside = true,
                    Place::Boundary(first) => {
                        boundary += 1;
                        // Every edge there is asked only past a seam first found.
                        let edge = !seams_only(ops, *o, &first)
                            || match place(ops, &ix, *o, p, worst, Want::All, budget, stop)? {
                                Place::Boundary(all) => !seams_only(ops, *o, &all),
                                _ => true,
                            };
                        edges += usize::from(edge);
                    }
                    Place::Inside | Place::Near => {}
                }
            }
            if let Some(feet) = feet {
                *ix.feet.lock().unwrap_or_else(PoisonError::into_inner) = feet;
            }
            let inside = boundary < of.len() || edges == 0 || edges < of.len() && thin;
            if !outside && inside {
                out.touches.push(Touch {
                    faces: [fa, fb],
                    at: p,
                    point,
                    on: [Entity::Face(fa), Entity::Face(fb)],
                    alone: true,
                });
            } else if let Some(at) =
                crate::weld::clipped_torus_lens(ops, [face_a, face_b], [pa_acc, pb_acc])?
            {
                // PF3553: a plane-torus touch the place reading leaves off the faces (on or
                // just past the plane face's rim, the closed forms' clip within reach) whose
                // lens still reaches into the face: named as one clipped by the closed forms.
                out.clipped.push(([fa, fb], at));
            }
        }
    }
    // A pole's edge lying along a face that waited for its mouth pair, now read: refused by
    // name where that pair was not opened.
    if let Some(p) = pole_along
        .iter()
        .find(|p| !p.mouths(ops).any(|m| out.opened.contains(&m)))
    {
        return Err(p.refused());
    }
    // Two leaning walls' section turns from one branch to the other by a node: PF7793. So do the branches of
    // two bars of nearly one radius that pass each other there (PF10092). A curve is
    // read over all its pieces at once: a seam cuts it here, and the edge runs on through the seam in
    // the result.
    for (n, s) in out.sections.iter().enumerate() {
        let [fa, fb] = s.faces;
        let (Some(wa), Some(wb)) = (ops.a.face(fa), ops.b.face(fb)) else {
            continue;
        };
        if !ix.crossings.leant(fa, fb)
            && !ix.crossings.pass_by_a_node(fa, fb)
            && !crate::own_crossing::on_nearly_one_axis(wa.surface(), wb.surface())
        {
            continue;
        }
        let same = |o: &&Section| o.faces == s.faces && o.curve == s.curve;
        if out.sections.iter().take(n).any(|o| same(&o)) {
            continue;
        }
        if whole_turns_under(ops, &out.sections, s, budget, stop)? {
            return Err(BooleanError::Refused(
                BooleanRefusal::ThinnerThanResolution { faces: s.faces },
            ));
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
    for s in by_strip {
        if bounds_a_strip(ops, &out.coincident, &s, budget, stop)? {
            beside.push(s);
        }
    }
    // Stage 2's spans, then the stretches it read as crossings ([`stretch`]), each once: the
    // pairs of both faces beside an edge may name one.
    beside.sort_by(|p: &Span, q| {
        (p.side, p.edge, p.face)
            .cmp(&(q.side, q.edge, q.face))
            .then(p.t.min().total_cmp(&q.t.min()))
    });
    beside.dedup();
    let mut stretches = Vec::new();
    let read = found.spans.iter().map(|x| (x, true));
    for (span, by_stage_2) in read.chain(beside.iter().map(|x| (x, false))) {
        lying(
            ops,
            touched,
            &ix,
            [&found.points, added],
            span,
            budget,
            stop,
            if by_stage_2 {
                &mut out.lying
            } else {
                &mut stretches
            },
        )?;
    }
    drop_loose(
        ops,
        touched,
        &mut readings,
        &out.sections,
        &out.lying,
        &mut stretches,
        [&found.points, added],
        budget,
        stop,
    )?;
    out.lying.append(&mut stretches);
    out.lying.sort_by(|p, q| {
        (p.side, p.edge, p.face)
            .cmp(&(q.side, q.edge, q.face))
            .then(p.t.min().total_cmp(&q.t.min()))
    });
    out.lying.dedup();
    let twins = closing_twins(
        ops,
        &out.lying,
        &out.opened,
        [&found.points, added],
        budget,
        stop,
    )?;
    let mut at = 0;
    out.lying.retain(|_| {
        at += 1;
        !twins.contains(&(at - 1))
    });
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
    out.coincided = ix
        .coincided
        .into_inner()
        .unwrap_or_else(PoisonError::into_inner);
    out.undecided = ix
        .undecided
        .into_inner()
        .unwrap_or_else(PoisonError::into_inner);
    Ok((out, made))
}

/// `closed`, the answer of a cone's and a cylinder's faces whose extents leave out the generator
/// `line` they share ([`SharedCrescent::Beside`]), without the stretches of the section whose
/// contact an edge already carries (PF6944).
///
/// The walls part by no more than the coincidence over the whole crescent between the generator
/// and such a piece. A face that keeps the piece and not the generator ends between the two,
/// and an edge there lies on the other wall: the same contact, which stage 2 records as a span of
/// the edge. The section imprinted beside it would leave a sliver of both walls between them.
/// So a stretch of a piece is left out where that edge is shown to run beside it, and only there:
/// - it is an edge of one of the pair's two faces, either operand's, with a proved span of
///   stage 2 on the other (a stretch read at samples, [`Span::ranged`], shows nothing);
/// - its piece there is inside the other's trimmed face, or along its boundary ([`lying`]), and in
///   the crescent ([`crate::crescent::within`]);
/// - where a side of either face ends that piece and leans across the crescent, the side is the
///   edge beside the section from there to where the two cross, as far as it is shown to be in
///   contact itself ([`sides_across`]).
///
/// The rest of the piece ([`crate::crescent::Along::left`]) goes on as the answer, each stretch by
/// itself, but where it is proved past the faces ([`proved_placed`]), as where a wall is cut away
/// between two such edges: there it is no section of theirs. An answer no closed form gives stays none.
///
/// # Errors
///
/// The budget's and the stop flag's. An edge [`lying`] cannot place carries nothing.
// perf: only for a pair read `Beside`: the lying pieces of its edges once more than the stage reads
// them, and for a stretch left beside them its pieces' distances from the faces' boundaries.
fn uncarried(
    ops: Operands<'_>,
    touched: &Touched,
    ix: &Index,
    (found, added): (&Interference, &[Point]),
    (of, line): (&[Of<'_>; 2], &SharedGenerator),
    closed: Closed<Intersection>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Closed<Intersection>, BooleanError> {
    let Closed::Solved(Intersection::Pieces { curves, points }) = closed else {
        return Ok(closed);
    };
    let owing = ix.owing();
    let kept = uncarried_pieces(
        ops,
        touched,
        ix,
        (found, added),
        (of, line),
        curves,
        budget,
        stop,
    );
    // What is asked here is asked again of what is kept: this reading owes nothing.
    ix.restore(owing);
    let curves = kept?;
    Ok(Closed::Solved(if curves.is_empty() && points.is_empty() {
        Intersection::Empty
    } else {
        Intersection::Pieces { curves, points }
    }))
}

/// [`uncarried`] of the pair `faces` for the tests, `closed` its answer and `found` stage 2's
/// evidence as the test leaves it.
#[cfg(test)]
pub(crate) fn uncarried_of(
    ops: Operands<'_>,
    found: &Interference,
    faces: [FaceId; 2],
    line: &SharedGenerator,
    closed: Closed<Intersection>,
) -> Closed<Intersection> {
    let [fa, fb] = faces;
    let of = [
        Of {
            side: Side::A,
            face: ops.a.face(fa).unwrap(),
        },
        Of {
            side: Side::B,
            face: ops.b.face(fb).unwrap(),
        },
    ];
    let ix = Index::of(
        ops,
        &found.touched,
        (&found.points, &found.spans, &found.apart),
        Proofs::Prove,
    );
    uncarried(
        ops,
        &found.touched,
        &ix,
        (found, &[]),
        (&of, line),
        closed,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// [`uncarried`]'s pieces of `curves`.
fn uncarried_pieces(
    ops: Operands<'_>,
    touched: &Touched,
    ix: &Index,
    (found, added): (&Interference, &[Point]),
    (of, line): (&[Of<'_>; 2], &SharedGenerator),
    curves: Vec<IntersectionCurve>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<IntersectionCurve>, BooleanError> {
    let [oa, ob] = *of;
    let points = [found.points.as_slice(), added];
    let (Some(pa), Some(pb)) = (
        touched.parts(Side::A, oa.face.id()),
        touched.parts(Side::B, ob.face.id()),
    ) else {
        return Ok(curves);
    };
    let [aa, ab] =
        crate::contact::pair_accuracy(ops, [(oa.face, pa), (ob.face, pb)], budget, stop)?;
    let reach = ops.coincidence(aa, ab);
    // The edges' pieces in contact beside the generator: where each runs along it, and its ends.
    let mut held: Vec<(&Curve, Extent1d, [usize; 2])> = Vec::new();
    for (own, other) in [(oa, ob), (ob, oa)] {
        for sp in &found.spans {
            let bounds = || {
                own.face
                    .loops()
                    .flat_map(scx_brep::Loop::uses)
                    .any(|u| u.edge().id() == sp.edge)
            };
            if sp.ranged || sp.side != own.side || sp.face != other.face.id() || !bounds() {
                continue;
            }
            let Some(EdgeShape::Curve { curve, .. }) =
                ops.of(sp.side).edge(sp.edge).map(Edge::shape)
            else {
                continue;
            };
            let mut pieces = Vec::new();
            match lying(ops, touched, ix, points, sp, budget, stop, &mut pieces) {
                Err(e @ (BooleanError::Exhausted { .. } | BooleanError::Cancelled)) => {
                    return Err(e);
                }
                Err(_) => continue,
                Ok(()) => {}
            }
            for l in pieces {
                if crate::crescent::within(line, curve, l.t, reach) {
                    held.push((curve, l.t, l.ends));
                }
            }
        }
    }
    if held.is_empty() {
        return Ok(curves);
    }
    let lean = crate::crescent::lean([oa.face.surface(), ob.face.surface()]);
    let mut kept = Vec::with_capacity(curves.len());
    for c in curves {
        let piece = (c.contact == Contact::Tangent)
            .then(|| crate::crescent::Along::new(line, &c.curve, c.span))
            .flatten();
        let Some(piece) = piece else {
            kept.push(c);
            continue;
        };
        let gap = c.near.mm() + reach;
        let (mut runs, mut ends) = (Vec::new(), Vec::new());
        for &(curve, t, at) in &held {
            if piece.beside(curve, t, reach) {
                runs.push(crate::crescent::Run::of(line, curve, t).holds);
                ends.extend(at);
            }
        }
        let leaves = sides_across(
            ops,
            (of, line),
            &piece,
            (points, ends),
            (lean, reach, gap),
            &mut runs,
            budget,
            stop,
        )?;
        let Some(left) = piece.left(&runs, reach) else {
            kept.push(c);
            continue;
        };
        for span in left {
            let off = [(oa, UvSide::Outside), (ob, UvSide::Outside)];
            if !proved_placed(ops, &off, (&c.curve, span), gap, &leaves, budget, stop)? {
                kept.push(IntersectionCurve { span, ..c.clone() });
            }
        }
    }
    Ok(kept)
}

/// The runs along the generator, into `runs`, that sides of the two faces show beside `piece` of
/// the section, from the merged points `ends` of the edges in contact on; and the places where a
/// side so shown crosses the piece, where the section leaves that side's face (PF6944).
///
/// A side in the crescent lies on its own face, and so on the other wall. It is in contact where it is
/// inside the other's trimmed face too, and stage 2 need not have a span of it. So each side is
/// taken from its merged point to where it crosses the piece
/// ([`crate::crescent::Along::reached_by`]), or to the first merged point before that on a
/// boundary of the other face, where that face ends: the other's side there is asked next. It
/// shows its run where all of this is proved:
/// - it runs in the crescent, on the piece's side of the generator
///   ([`crate::crescent::Along::beside`]), and along it no farther than `lean` allows;
/// - it is inside the other face from end to end ([`proved_placed`]);
/// - no other boundary of either face comes near enough to run between it and the piece. One
///   through an end of it cannot either: it would cross the side, or the piece, where that is asked
///   by itself.
///
/// What is not shown is kept.
///
/// # Errors
///
/// [`proved_placed`]'s.
fn sides_across(
    ops: Operands<'_>,
    (of, line): (&[Of<'_>; 2], &SharedGenerator),
    piece: &crate::crescent::Along<'_>,
    (points, mut ends): ([&[Point]; 2], Vec<usize>),
    (lean, reach, gap): (f64, f64, f64),
    runs: &mut Vec<[f64; 2]>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Point3>, BooleanError> {
    let [oa, ob] = *of;
    let most = piece.widest(lean, reach);
    let mut leaves = Vec::new();
    let mut next = 0;
    while let Some(&i) = ends.get(next) {
        next += 1;
        if ends.iter().take(next - 1).any(|&j| j == i) {
            continue;
        }
        let Some(p) = merged(points, i) else {
            continue;
        };
        // perf: a side runs no farther along than `most`, and where it leaves the section counts
        // for `2 gap` more: one with nothing left open so near shows nothing.
        if !piece.open_near(p.at, runs, reach, most + 2.0 * gap) {
            continue;
        }
        for (own, other) in [(oa, ob), (ob, oa)] {
            for (edge, curve, from, to) in sides_at(own, p) {
                let Some((far, cross)) = piece.reached_by((curve, from, to), gap) else {
                    continue;
                };
                let first = other_ends(ops, (own, other), edge, (from, far), points);
                if first.is_none() && cross.is_none() {
                    continue;
                }
                let until = first.map_or(far, |f| f.1);
                let Some(t) = Extent1d::new(from.min(until), from.max(until)) else {
                    continue;
                };
                let run = crate::crescent::Run::of(line, curve, t);
                let [lo, hi] = run.spans;
                if !piece.beside(curve, t, reach) || hi - lo > most {
                    continue;
                }
                let mut at = vec![p];
                at.extend(first.and_then(|f| merged(points, f.0)));
                // No two points between the side and the piece are farther apart than this.
                let across = Length::from_mm(most + piece.widest(1.0, reach));
                let mut alone = true;
                for o in of {
                    for (e, rim, over) in boundary(ops, *o) {
                        let through = (o.side == own.side && e == edge)
                            || at.iter().any(|p| passes(ops, *o, e, p).is_some());
                        alone = alone
                            && (through
                                || curve
                                    .proved_apart(t, rim, over, across, stop)
                                    .map_err(|_| BooleanError::Cancelled)?);
                    }
                }
                let at: Vec<Point3> = at.iter().map(|p| p.at).collect();
                let inside = [(other, UvSide::Inside)];
                if !alone || !proved_placed(ops, &inside, (curve, t), gap, &at, budget, stop)? {
                    continue;
                }
                runs.push(run.holds);
                match first {
                    Some((j, _)) => ends.push(j),
                    None => leaves.extend(cross),
                }
            }
        }
    }
    Ok(leaves)
}

/// The boundary edges of the face `o` that have a curve. A seam bounds nothing, and a side of no
/// length, at a pole, ends its neighbours.
fn boundary<'a>(ops: Operands<'_>, o: Of<'a>) -> Vec<(EdgeId, &'a Curve, Extent1d)> {
    o.face
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .map(Use::edge)
        .filter(|e| !seams_only(ops, o, &[(e.id(), 0.0)]))
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => Some((e.id(), curve, *interval)),
            EdgeShape::Collapsed => None,
        })
        .collect()
}

/// The parameter at which the edge `edge` of `o`'s body passes the merged point `p`, if it does.
fn passes(ops: Operands<'_>, o: Of<'_>, edge: EdgeId, p: &Point) -> Option<f64> {
    let on = match o.side {
        Side::A => &p.on[0],
        Side::B => &p.on[1],
    };
    let ed = ops.of(o.side).edge(edge)?;
    let EdgeShape::Curve { interval, .. } = ed.shape() else {
        return None;
    };
    let [first, last] = ed.ends();
    on.iter().find_map(|x| match *x {
        On::Edge { edge: e, t } if e == edge => Some(t),
        On::Vertex(v) if v == first => Some(interval.min()),
        On::Vertex(v) if v == last => Some(interval.max()),
        _ => None,
    })
}

/// The first merged point on `own`'s edge `edge` past its parameter `from` and before `to` that
/// is on a boundary of the face `other`, and the edge's parameter there.
fn other_ends(
    ops: Operands<'_>,
    (own, other): (Of<'_>, Of<'_>),
    edge: EdgeId,
    (from, to): (f64, f64),
    points: [&[Point]; 2],
) -> Option<(usize, f64)> {
    let rims = boundary(ops, other);
    points
        .into_iter()
        .flatten()
        .enumerate()
        .filter_map(|(i, p)| Some((i, passes(ops, own, edge, p)?, p)))
        .filter(|&(_, t, p)| {
            t > from.min(to)
                && t < from.max(to)
                && rims.iter().any(|r| passes(ops, other, r.0, p).is_some())
        })
        .map(|(i, t, _)| (i, t))
        .min_by(|p, q| (p.1 - from).abs().total_cmp(&(q.1 - from).abs()))
}

/// Whether `curve` over `span` is proved to lie, piece by piece, on the side named of one of the
/// trimmed faces `of`: outside one of a pair's two, or inside one (PF6944).
///
/// The stretch is halved into pieces. A piece is placed by a face where every boundary edge of the
/// face is at least `gap` from it ([`Curve::proved_apart`]), the most the two may stand off the face's
/// surface together: it crosses no boundary there and all of it lies on the side its middle
/// does.
///
/// Next to a boundary no piece is so far from it. What is left there belongs to the place where
/// the stretch meets that boundary only as far as it is proved to: a piece no face places has to
/// lie, all of it, within `2 gap` of one of the places `at`
/// ([`Curve::stays_within`]), which the caller has shown to be such. That holds
/// where the two part at 30 degrees or more. However short a piece is, with no such place it
/// is not placed, and neither is the stretch.
///
/// # Errors
///
/// [`crate::geom::face_foot`]'s, the budget's and the stop flag's.
fn proved_placed(
    ops: Operands<'_>,
    of: &[(Of<'_>, UvSide)],
    (curve, span): (&Curve, Extent1d),
    gap: f64,
    at: &[Point3],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let rims: Vec<_> = of.iter().map(|&(o, _)| boundary(ops, o)).collect();
    let mut work = vec![span];
    while let Some(t) = work.pop() {
        budget.charge(1)?;
        let (mut placed, mut unknown) = (false, false);
        for (&(o, want), rim) in of.iter().zip(&rims) {
            let foot = face_foot(o.face, o.side, curve.point(t.mid()), budget, stop)?;
            let mut clear = matches!(foot.side, Some(UvSide::Inside | UvSide::Outside));
            for &(_, edge, over) in rim {
                clear = clear
                    && curve
                        .proved_apart(t, edge, over, Length::from_mm(gap), stop)
                        .map_err(|_| BooleanError::Cancelled)?;
            }
            placed = placed || (clear && foot.side == Some(want));
            unknown = unknown || !clear;
        }
        if placed {
            continue;
        }
        if !unknown {
            return Ok(false);
        }
        let near = |p: &Point3| curve.stays_within(t.min(), t.max(), *p, 2.0 * gap);
        if at.iter().any(near) {
            continue;
        }
        let m = t.mid();
        let long = curve.point(t.min()).distance(curve.point(t.max())) > 0.25 * gap;
        // Between two parameters next to each other there is no middle.
        let halves = long && t.min() < m && m < t.max();
        match (Extent1d::new(t.min(), m), Extent1d::new(m, t.max())) {
            (Some(first), Some(second)) if halves => work.extend([second, first]),
            _ => return Ok(false),
        }
    }
    Ok(true)
}

/// The edges of the face `o` through the merged point `p`, each from its parameter there towards
/// each of its ends.
fn sides_at<'a>(o: Of<'a>, p: &Point) -> Vec<(EdgeId, &'a Curve, f64, f64)> {
    let on = match o.side {
        Side::A => &p.on[0],
        Side::B => &p.on[1],
    };
    let mut out = Vec::new();
    for u in o.face.loops().flat_map(scx_brep::Loop::uses) {
        let e = u.edge();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let ends = [interval.min(), interval.max()];
        for x in on {
            match *x {
                On::Edge { edge, t } if edge == e.id() => {
                    out.extend(ends.map(|end| (edge, curve, t, end)));
                }
                On::Vertex(v) => {
                    let [first, last] = e.ends();
                    let [lo, hi] = ends;
                    if v == first {
                        out.push((e.id(), curve, lo, hi));
                    }
                    if v == last {
                        out.push((e.id(), curve, hi, lo));
                    }
                }
                On::Edge { .. } | On::Face { .. } => {}
            }
        }
    }
    out
}

/// The merged point `i`: stage 3's, then the branch points stage 4 adds.
fn merged([found, added]: [&[Point]; 2], i: usize) -> Option<&Point> {
    found
        .get(i)
        .or_else(|| i.checked_sub(found.len()).and_then(|k| added.get(k)))
}

/// The points where a pair's curves pass a pole of either face's surface within `zone` (the
/// resolution's, within which the body's check reads a pass; one farther off keeps its `u`
/// all along it, PF2707) with no merged point `near` lists within `zone` and `reach` of the
/// pole (the check's reach of a use's end there): each the curve's point nearest the pole, a
/// new merged point (no anchor, on both faces) pushed to `added` and to `near` when inside
/// both faces (`BO33b`). A use
/// lifting that near a pole is at the pole there, so the body's check holds an edge that
/// passes it to end there (`PoleNotVertex`): the sections cut each curve at the point, and
/// the pieces end at a vertex beside the pole as a seam crossing there already ends them.
/// A pole within coincidence of the other face is a merged point already, and its curve
/// is cut there. So is a curve within `reach` of a merged point where it passes the pole: a
/// second point there would stand beside the first with no edge between them.
///
/// A point within coincidence of a boundary edge of its face is on that edge, whichever side
/// of it its foot reads, as a branch point is ([`branches`]): returned, on the edges at their
/// certified feet ([`rim_edges`]), for the caller to make a merged point and the next pass's
/// seed. Made on the face alone it cut the section and not the edge: the section's rest runs
/// along the edge and was dropped for it, the edge had no vertex there, and the section, its
/// end reached by nothing, bounded no piece and was left out of both faces (PF8331: a cube's
/// corner on a ball `2.4e-5` from its pole, the corner's two walls passing `1.4e-5` and
/// `1.9e-5` from the pole, `1e-10` under the cube's top edges: both sections were lost, and the
/// ball was read as wholly inside the cube or wholly out of it). Not one beside a seam alone: the
/// face goes on past its seam, so the section there is inside the face, and a seam that stands
/// between two walls is on neither (PF6281).
// perf: one foot per boundary edge whose box holds the point, for each point made; a second
// pass of the stage only where one is on an edge.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn pole_points(
    ops: Operands<'_>,
    ix: &Index,
    of: &[Of<'_>; 2],
    curves: &[(IntersectionCurve, bool)],
    (zone, reach, acc): (f64, f64, Option<Accuracy>),
    (found, added): (&[Point], &mut Vec<Point>),
    near: &mut Vec<usize>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<EdgeEnd>, BooleanError> {
    let mut on_rims: Vec<EdgeEnd> = Vec::new();
    let poles: Vec<Point3> = of.iter().flat_map(|o| poles(o.face.surface())).collect();
    for (c, _) in curves {
        let cuts = Cuts::new(&c.curve, &c.span);
        for &pole in &poles {
            let taken = near.iter().any(|&i| {
                merged([found, added.as_slice()], i)
                    .is_some_and(|q| q.at.distance(pole) <= zone + reach + q.gap)
            });
            if taken {
                continue;
            }
            // A conic's nearest point is closed form, as `branches`' distances are; a
            // B-spline's is a foot search.
            if matches!(c.curve, Curve::Nurbs(_)) {
                budget.charge(1)?;
            }
            let Some(t) = cuts.at(pole, pass_zone(of, pole, zone)) else {
                continue;
            };
            let p = c.curve.point(t);
            let made = |q: &Point| q.at.distance(p) <= reach + q.gap;
            if near
                .iter()
                .filter_map(|&i| merged([found, added.as_slice()], i))
                .chain(on_rims.iter().map(|e| &e.point))
                .any(made)
            {
                continue;
            }
            let mut on: [Vec<On>; 2] = Default::default();
            let mut gap = 0.0_f64;
            let mut owed: Vec<(Side, EdgeId)> = Vec::new();
            let mut rimmed = false;
            for (o, slot) in of.iter().zip(&mut on) {
                let (rim, by, feet) = rim_edges(ops, ix, *o, p, acc, budget, stop)?;
                let edges: Vec<(EdgeId, f64)> = rim
                    .iter()
                    .filter_map(|on| match *on {
                        On::Edge { edge, .. } => Some((edge, by)),
                        _ => None,
                    })
                    .collect();
                if !seams_only(ops, *o, &edges) {
                    rimmed = true;
                    gap = gap.max(by);
                    owed.extend(feet.into_iter().map(|e| (o.side, e)));
                    *slot = rim;
                    continue;
                }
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
            let point = Point {
                at: p,
                anchor: None,
                gap,
                on,
                tangent: false,
                banded: false,
                crossed: 0.0,
                inside: Vec::new(),
            };
            if rimmed {
                ix.feet
                    .lock()
                    .unwrap_or_else(PoisonError::into_inner)
                    .extend(owed);
                on_rims.push(EdgeEnd {
                    point,
                    spans: Vec::new(),
                    faces: (*of).map(|o| o.face.id()),
                });
                continue;
            }
            near.push(found.len() + added.len());
            added.push(point);
        }
    }
    Ok(on_rims)
}

/// What a weld's circle is cut at on one face ([`weld_seams`]).
#[derive(Clone, Copy)]
enum Mark<'a> {
    /// Where it crosses this seam.
    Seam(Edge<'a>),
    /// Beside this pole: its vertex and the pole.
    Pole(VertexId, Point3),
}

/// Whether a weld's circle among `curves` passes a pole of one of the faces (the vertex of a
/// collapsed edge a ball's face uses) within `within`: [`weld_seams`] cuts it there.
fn weld_passes_pole(
    ops: Operands<'_>,
    of: &[Of<'_>; 2],
    curves: &[(IntersectionCurve, bool)],
    (within, reach, pole_zone): (f64, f64, f64),
) -> bool {
    curves.iter().any(|(c, _)| {
        let Curve::Circle(circle) = &c.curve else {
            return false;
        };
        let cuts = Cuts::new(&c.curve, &c.span);
        of.iter().any(|o| {
            let body = ops.of(o.side);
            matches!(o.face.surface(), Surface::Sphere(_))
                && o.face
                    .loops()
                    .flat_map(|l| l.uses().map(|u| u.record().edge))
                    .filter_map(|e| body.edge(e))
                    .filter(|e| matches!(e.shape(), EdgeShape::Collapsed))
                    .filter_map(|e| body.vertex(e.ends()[0]))
                    .any(|v| {
                        let within = pole_mark_within(
                            body,
                            o.face,
                            circle,
                            v.point(),
                            (within, reach, pole_zone),
                        );
                        cuts.at(v.point(), within).is_some()
                    })
        })
    })
}

/// How near a weld's `circle` must pass `pole` (a pole of `face`) to be cut at the pole's
/// vertex: within `mark_within` (the resolution's zone over `sqrt 2`, PF3997), or within
/// `pole_zone` where the circle reaches the pole along the face's seam
/// ([`crate::weld::reaches_pole_along_seam`], PF4085).
fn pole_mark_within(
    body: &scx_brep::Brep,
    face: Face<'_>,
    circle: &scx_curve::Circle,
    pole: Point3,
    (mark_within, reach, pole_zone): (f64, f64, f64),
) -> f64 {
    if crate::weld::reaches_pole_along_seam(body, face, circle, pole, (reach, pole_zone)) {
        pole_zone
    } else {
        mark_within
    }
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
/// - on the two faces' seams: one point, at the circle's middle between them, its foot on
///   each seam taken there and proved within `reach`. At one place, within the feet's
///   rounding (two balls' poles under the touch, their seams in one half-plane, PF2915),
///   nothing is lost. Farther apart (one ball's seam turned less than `reach / r` from the
///   other's) the piece of the circle between them would be an edge shorter than the
///   resolution, which no body holds: it is gone into the point (PF3421, Brett's 12-12
///   sub-resolution rule, removed with a warning, never refused), and the point is returned
///   with the crossings' distance (closed form, the circle's points at the two roots), for
///   the build to name and record as a dip's lens ([`DipLens`]);
/// - on one face's seam (the circle grazes the seam's half-plane): the circle runs across the
///   seam for less than the resolution, an edge as short. [`crate::weld::weld`] holds the
///   touch for such a circle before it is made (its `grazes_seam`), so none reaches here.
///
/// A pole of a face the circle passes within `mark_within` (the resolution's zone over
/// `sqrt 2`, the most `weld`'s `passes_pole` builds a cut at) is a mark too: the circle is
/// cut at its point nearest the pole, on the pole's vertex (PF3997); a seam crossing within
/// `pole_zone` of it is that pole's.
///
/// Each point is returned with that distance where its crossings were two places, else
/// `None`.
///
/// # Errors
///
/// [`BooleanRefusal::ShorterThanResolution`] for two crossings on one face's seam within
/// `reach`; [`BooleanRefusal::ThinnerThanResolution`] on the pair where a crossing lies
/// outside the other face or a merged point's feet are not within `reach` of both seams;
/// [`BooleanUnsupported::Nurbs`] where a seam's foot owes a proof; the feet's errors.
fn weld_seams(
    ops: Operands<'_>,
    of: &[Of<'_>; 2],
    curves: &[(IntersectionCurve, bool)],
    (reach, pole_zone, mark_within): (f64, f64, f64),
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Point, Option<f64>)>, BooleanError> {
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
        // Every mark: the face's index, what it marks (a seam's crossing, or a pole of the
        // face's ball the circle passes within `mark_within` of), the circle's parameter and
        // the circle's point there.
        let mut marks: Vec<(usize, Mark<'_>, f64, Point3)> = Vec::new();
        for (k, o) in of.iter().enumerate() {
            let Surface::Sphere(sphere) = o.face.surface() else {
                continue;
            };
            let body = ops.of(o.side);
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
            // The face's poles: the vertex of each collapsed edge it uses, at the pole (the
            // body's check holds a pole's pcurves to it, `PoleNotVertex`). The circle's point
            // nearest one is closed form ([`Cuts::at`], as [`pole_points`] reads it).
            let cuts = Cuts::new(&c.curve, &c.span);
            for e in uses.iter().filter_map(|&e| body.edge(e)) {
                if !matches!(e.shape(), EdgeShape::Collapsed) {
                    continue;
                }
                let [v, _] = e.ends();
                let Some(pole) = body.vertex(v).map(scx_brep::Vertex::point) else {
                    continue;
                };
                if marks
                    .iter()
                    .any(|m| m.0 == k && matches!(m.1, Mark::Pole(w, _) if w == v))
                {
                    continue;
                }
                let within =
                    pole_mark_within(body, o.face, circle, pole, (mark_within, reach, pole_zone));
                if let Some(t) = cuts.at(pole, within) {
                    marks.push((k, Mark::Pole(v, pole), t, c.curve.point(t)));
                }
            }
            for &e in &seams {
                let Some(edge) = body.edge(e) else {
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
                    // A crossing beside a pole the seam ends at is that pole's: the seam's
                    // stretch between them is shorter than the pole zone, and the circle is
                    // cut at the pole's vertex instead (PF3970).
                    let at_pole = marks.iter().any(|m| {
                        m.0 == k
                            && matches!(m.1, Mark::Pole(v, _) if edge.ends().contains(&v))
                            && m.3.distance(p) <= pole_zone
                    });
                    if at_pole {
                        continue;
                    }
                    let Some(foot) = edge_foot(edge, o.side, p, reach, budget, stop)? else {
                        continue;
                    };
                    if foot.distance <= reach {
                        foot.certified(e, o.side)?;
                        marks.push((k, Mark::Seam(edge), t, p));
                    }
                }
            }
        }
        // The circle's parameters `t` and `s` apart round the turn.
        let apart = |t: f64, s: f64| {
            let d = (t - s).rem_euclid(TAU);
            d.min(TAU - d)
        };
        let mut done = vec![false; marks.len()];
        for (i, &(k, mark, t, p)) in marks.iter().enumerate() {
            if done.get(i).copied().unwrap_or(true) {
                continue;
            }
            let with =
                marks.iter().enumerate().skip(i + 1).find(|(j, q)| {
                    !done.get(*j).copied().unwrap_or(true) && q.3.distance(p) <= reach
                });
            let mut on: [Vec<On>; 2] = Default::default();
            let mut short_by = None;
            let mut anchor = None;
            let (at, gap) = if let Some((j, &(l, other_mark, s, q))) = with {
                if l == k {
                    return Err(short());
                }
                if q.distance(p) > crate::guard::feet_rounding(faces, p) {
                    short_by = Some(q.distance(p));
                }
                if let Some(slot) = done.get_mut(j) {
                    *slot = true;
                }
                // One point for both marks: at a pole's vertex where one is a pole (the
                // vertex stays at its pole), else at the circle's middle between the
                // crossings; each seam's foot taken there (not the crossing's own) and
                // proved within reach, or within the pole zone at a pole.
                let pole =
                    [(k, mark), (l, other_mark)]
                        .into_iter()
                        .find_map(|(side_k, m)| match m {
                            Mark::Pole(v, x) => Some((side_k, v, x)),
                            Mark::Seam(_) => None,
                        });
                let (at, within) = if let Some((_, _, x)) = pole {
                    (x, pole_zone)
                } else {
                    let half = 0.5 * apart(t, s);
                    let m = if (s - t).rem_euclid(TAU) <= PI {
                        t + half
                    } else {
                        t - half
                    };
                    (c.curve.point(m), reach)
                };
                let mut gap = [p, q]
                    .into_iter()
                    .filter(|_| pole.is_some())
                    .map(|x| x.distance(at))
                    .fold(0.0_f64, f64::max);
                for (side_k, m) in [(k, mark), (l, other_mark)] {
                    let (Some(o), Some(slot)) = (of.get(side_k), on.get_mut(side_k)) else {
                        continue;
                    };
                    match m {
                        Mark::Seam(e) => {
                            let foot = edge_foot(e, o.side, at, within, budget, stop)?
                                .filter(|f| f.distance <= within)
                                .ok_or_else(thin)?
                                .certified(e.id(), o.side)?;
                            slot.push(On::Edge {
                                edge: e.id(),
                                t: foot.t,
                            });
                            gap = gap.max(foot.distance);
                        }
                        Mark::Pole(v, _) => {
                            slot.push(On::Vertex(v));
                            if anchor.is_none() {
                                anchor = Some((o.side, v));
                            }
                        }
                    }
                }
                (at, gap)
            } else {
                let (Some(o), Some(other)) = (of.get(k), of.get(1 - k)) else {
                    continue;
                };
                let (at, member, within) = match mark {
                    Mark::Seam(edge) => {
                        let foot = edge_foot(edge, o.side, p, reach, budget, stop)?
                            .ok_or_else(thin)?
                            .certified(edge.id(), o.side)?;
                        (
                            p,
                            (
                                On::Edge {
                                    edge: edge.id(),
                                    t: foot.t,
                                },
                                foot.distance,
                            ),
                            reach,
                        )
                    }
                    Mark::Pole(v, x) => {
                        anchor = Some((o.side, v));
                        (x, (On::Vertex(v), x.distance(p)), pole_zone)
                    }
                };
                let theirs = face_foot(other.face, other.side, at, budget, stop)?;
                // A weld's half beside a plane face's straight edge (PF4075) runs along it by
                // its feet ([`weld_foot_along`]): its crossing is on the edge too, its foot on
                // either side of it.
                let along = weld_point_along(ops, *other, at, acc);
                if along.is_none()
                    && (theirs.side != Some(UvSide::Inside) || theirs.distance > within)
                {
                    return Err(thin());
                }
                if let Some(slot) = on.get_mut(k) {
                    slot.push(member.0);
                }
                if let Some(slot) = on.get_mut(1 - k) {
                    slot.push(along.unwrap_or_else(|| On::Face {
                        face: other.face.id(),
                        uv: theirs.uv,
                    }));
                }
                (at, member.1.max(theirs.distance))
            };
            out.push((
                Point {
                    at,
                    anchor,
                    gap,
                    on,
                    tangent: false,
                    // A pole's vertex held on the other face and the circle past its own
                    // coincidence records how far, as a band's corner does.
                    banded: anchor.is_some(),
                    crossed: 0.0,
                    inside: Vec::new(),
                },
                short_by,
            ));
        }
    }
    Ok(out)
}

/// An edge of one operand's face running from a pole vertex along a face of the other
/// ([`pole_edge_along`]).
#[derive(Clone, Copy, Debug)]
struct PoleAlong {
    side: Side,
    edge: EdgeId,
    /// The face of the other operand it lies along.
    other: FaceId,
}

impl PoleAlong {
    /// The pairs (A's face, B's face) of each face the edge bounds with [`Self::other`]. Where
    /// one is opened ([`FaceFace::opened`]) the edge is that face's rim, and its lying stretch
    /// the mouth's closing arc (PF2887: the rim's arc between the mouth's lines, within the
    /// zone), built with the mouth, not a contact (PF2936: a capsule's ball whose pole sits at
    /// the touch, its edge the rod's cap rim).
    fn mouths<'a>(&self, ops: Operands<'a>) -> impl Iterator<Item = [FaceId; 2]> + 'a {
        let (side, other) = (self.side, self.other);
        ops.of(side)
            .edge(self.edge)
            .into_iter()
            .flat_map(Edge::fins)
            .map(move |fin| match side {
                Side::A => [fin.face, other],
                Side::B => [other, fin.face],
            })
    }

    /// The edge refused by name.
    const fn refused(&self) -> BooleanError {
        BooleanError::Unsupported(BooleanUnsupported::PoleEdgeAlong {
            operand: self.side.operand(),
            edge: self.edge,
        })
    }
}

/// The edges of a pair where one face runs from a pole vertex along the other face
/// (`BO32d`), refused unless the edge closes an opened mouth ([`PoleAlong::mouths`]): the vertex is a merged point at the pole (within `zone` of it, the vertex within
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
) -> Result<Vec<PoleAlong>, BooleanError> {
    let mut out = Vec::new();
    // PF12791: where a ball stands about the middle of a wall's rim and a pole of it on the rim, its seam
    // is cut where the two cross, and the stretch from the pole to there is built as any seam's.
    let [sa, sb] = of.each_ref().map(|o| o.face.surface());
    if crate::ball_wall::about_one_axis(sa, sb, reach) {
        return Ok(out);
    }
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
                            out.push(PoleAlong {
                                side: o.side,
                                edge,
                                other: other.face.id(),
                            });
                        }
                    }
                }
            }
        }
    }
    Ok(out)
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
///
/// One on a boundary edge that stage 2 read lying on the other face (a span of it there) is
/// neither: the edge crosses no surface there, so stage 3 made no point, and a closed section
/// through it ends nowhere open. The section crosses the edge there all the same, so both are
/// cut there: the point is returned, on that edge at its certified foot ([`rim_edges`]) and on
/// the other face (its rim edges there, else inside it), for the caller to make a merged
/// point and the next pass's seed, as an open end's point is (row PF5245, SolidCraft #32155:
/// a torus whose seam meridian is one contact circle of a linked torus touching it along two,
/// the other contact circle, its inner equator, crossing the seam at the branch point; left
/// uncut, that circle closed round the torus's face across its seam, which no loop can
/// bound). The pin relates the seam's and the section's definitions of the one proto vertex
/// there and combines their images into one vertex (`combine_images_of_one_vertex`).
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn branches(
    ops: Operands<'_>,
    ix: &Index,
    of: &[Of<'_>; 2],
    (curves, points, spans): (&[(IntersectionCurve, bool)], &[Point3], &[Span]),
    (reach, acc): (f64, Option<Accuracy>),
    (found, added): (&[Point], &mut Vec<Point>),
    near: &mut Vec<usize>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<EdgeEnd>, BooleanError> {
    let mut on_lying = Vec::new();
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
        let mut rims: [Vec<On>; 2] = Default::default();
        let mut owed: Vec<(Side, EdgeId)> = Vec::new();
        let mut gap = 0.0_f64;
        for ((o, other), slot) in of.iter().zip(of.iter().rev()).zip(&mut rims) {
            let (on, by, feet) = rim_edges(ops, ix, *o, p, acc, budget, stop)?;
            if on.is_empty() {
                continue;
            }
            let lies = on.iter().any(|x| {
                matches!(*x, On::Edge { edge, .. } if spans.iter().any(|s| {
                    s.side == o.side && s.edge == edge && s.face == other.face.id()
                }))
            });
            if !lies {
                continue 'points;
            }
            gap = gap.max(by);
            owed.extend(feet.into_iter().map(|e| (o.side, e)));
            *slot = on;
        }
        let rimmed = rims.iter().any(|r| !r.is_empty());
        let mut on: [Vec<On>; 2] = Default::default();
        for ((o, rim), slot) in of.iter().zip(rims).zip(&mut on) {
            if !rim.is_empty() {
                *slot = rim;
                continue;
            }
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
        let point = Point {
            at: p,
            anchor: None,
            gap,
            on,
            tangent: false,
            banded: false,
            crossed: 0.0,
            inside: Vec::new(),
        };
        if rimmed {
            ix.feet
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .extend(owed);
            on_lying.push(EdgeEnd {
                point,
                spans: Vec::new(),
                faces: (*of).map(|o| o.face.id()),
            });
            continue;
        }
        near.push(found.len() + added.len());
        added.push(point);
    }
    Ok(on_lying)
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
    (acc, flats): (Option<Accuracy>, Option<&Flats>),
    budget: &mut Budget,
    stop: &Stop,
    (out, off, owes): (&mut Vec<Section>, &mut Vec<OffEdge>, &mut BTreeSet<Owed>),
    (spans, beside, spreads, moved): (
        &[Span],
        &mut Vec<Span>,
        &mut Vec<Spreading>,
        &mut Vec<Moved>,
    ),
    joins: &mut Vec<pole_join::Join>,
    (fresh, dips, rulings, opened, welded, by_strip): (
        &mut Vec<EdgeEnd>,
        &mut Dips,
        &[Point3],
        bool,
        bool,
        &mut Vec<Span>,
    ),
    read_touches: &[VertexTouch],
    (unites, keeps_lens): (bool, bool),
) -> Result<bool, BooleanError> {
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
        return Ok(false);
    }
    let mut cuts: Vec<(f64, usize)> = Vec::new();
    let on_curve = Cuts::new(&c.curve, &c.span);
    let at_points = near.iter().filter_map(|&i| merged(points, i));
    let tol = ops.a.resolution().approx().mm();
    let speck = match speck(&c.curve, &c.span, closed, tol, reach, at_points) {
        Speck::AtPoint => return Ok(false),
        s => s == Speck::Loose,
    };
    // A speck at no merged point is no loop: it stays one open piece, refused if kept.
    let closed = closed && !speck;
    let mut oblique: Vec<(f64, usize)> = Vec::new();
    let mut widened: Vec<(f64, usize)> = Vec::new();
    // The tangent points the curve passes by, not held at them, and where.
    let mut passed: Vec<(f64, usize)> = Vec::new();
    for &i in near.iter().filter(|_| !speck) {
        let Some(p) = merged(points, i) else {
            continue;
        };
        budget.charge(1)?;
        // A point of a weld's band (an edge's dip within the reach of the other face) stands
        // at the curve's own height, half way across the faces' parting there, so its gap is
        // that half parting, not an uncertainty in where it lies along the surfaces: where it
        // lies on a seam of its face it is read against the weld's curve within the reach alone
        // (PF3969: a ball's seam whose dip stood 1.0 to 1.5 zones inside the circle was cut onto it at the circle's
        // apex, a mis-traced loop: `LoopSense`, or the block's band flooded to its edge).
        // Within the reach the circle grazes the seam and the touch is held
        // ([`crate::weld::weld`]'s `grazes_seam`, the same reach).
        // Only a point on a seam of its face (an edge the face uses twice, [`seams_only`]) is
        // the circle's own graze there; a point on any other edge of a face boundary, or
        // inside it, keeps the gap: a boundary edge crossing the circle by about a zone (a
        // ball's rim on a block's top edge) read against the reach alone left an undecided
        // `LoopsCross` (PF3969 review).
        let on_seam = welded
            && of.iter().zip(&p.on).any(|(o, on)| {
                let edges: Vec<(EdgeId, f64)> = on
                    .iter()
                    .filter_map(|x| match *x {
                        On::Edge { edge, t } => Some((edge, t)),
                        _ => None,
                    })
                    .collect();
                !edges.is_empty() && seams_only(ops, *o, &edges)
            });
        let d = if on_seam { reach } else { reach + p.gap };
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
            // PF8411: such a crossing is solved for its own place; the walls' other branch passes
            // near it, at as shallow an angle.
            && !ix.crossings.at_a_seam(&p.on, faces)
            && let Some(t) = oblique_cut(of, &on_curve, p.at, d, budget, stop)?
            && c.curve.point(t).distance(p.at) <= d.max(ix.capture(ops))
        {
            if crevice_rims(ops, ix, of, i, p).next().is_some()
                || holds_crossing(ops, p, of, &c.curve, c.span, t, budget, stop)?
            {
                oblique.push((t, i));
            } else if p.tangent {
                passed.push((t, i));
            }
        }
    }
    // PF12791: a circle a ball crosses a wall in has one cut at one place, the nearest point's.
    if let Curve::Circle(ring) = &c.curve
        && crate::ball_wall::pair(of[0].face.surface(), of[1].face.surface())
    {
        let off = |&(t, i): &(f64, usize)| {
            merged(points, i).map_or(f64::INFINITY, |p| p.at.distance(c.curve.point(t)))
        };
        let both = [&mut cuts, &mut widened];
        crate::ball_wall::nearest_cuts(ring, both, off, reach, budget, stop)?;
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
    // A point cut only obliquely where another point lies on the curve within the reach,
    // and within the reach and its own gap of the cut, is not that crossing: the curve's place
    // there is the other point's, and the cut would join the curve to a point it does not
    // pass through (PF2234: the graze's edge touch, 2.1e-5 below the cap's top on the sphere's
    // seam, read the top as its oblique cut beside the seam's own point there). Tangent or
    // not. Farther from the cut, but nearer it than the point itself, the other point is that
    // crossing only where it lies on an edge of the point ([`on_edge_from`], [`on_edge_of`],
    // [`shares_edge`]):
    // the edge runs from the point to the curve and meets it there, so the curve's place by
    // the point is where that edge crosses it. An unrelated crossing (another edge's) says
    // nothing about where the point's own edges meet the curve, and the cut stands as on main
    // (PF3434: the rim of a lens 8.9e-5 across, where a dome grazes a stem's end face, cut at
    // the stem's corner, the rim's centre, 8.9e-5 off it and held only by the capture
    // distance, 9e-6 to 1.01e-5 from the wafer corner where the stem's end-face edge from that
    // corner crosses the rim; the faces meet at 1.3e-3 degrees there, so the oblique bound
    // reaches past the whole rim).
    oblique.retain(|&(t, i)| {
        let at = c.curve.point(t);
        let Some(p) = merged(points, i) else {
            return true;
        };
        let off = p.at.distance(at);
        if off <= reach + p.gap {
            return true;
        }
        !cuts.iter().any(|&(u, j)| {
            j != i
                && merged(points, j).is_some_and(|q| {
                    let on = c.curve.point(u);
                    let near = on.distance(at);
                    q.at.distance(on) <= reach
                        && (near <= reach + q.gap
                            || near < off
                                && (on_edge_from(ops, p, q)
                                    || shares_edge(p, q)
                                    || on_edge_of(ops, p, q, line)))
                })
        })
    });
    // A corner the curve passes by is not on it ([`passed_by`]).
    let hits: Vec<(f64, usize)> = cuts.iter().chain(&widened).copied().collect();
    let two = of.map(|o| o.face);
    let known = match (sampled, stated) {
        (Some(m), _) => m.mm(),
        (None, Some(s)) => s.curve.to_surfaces().mm(),
        (None, None) => 0.0,
    };
    let loose = known >= ops.a.resolution().zone().mm() * MAX_ACCURACY_RATIO;
    let mut kept = Vec::with_capacity(oblique.len());
    for cut in oblique {
        match passed_by(
            two,
            points,
            (&c.curve, c.span, loose),
            reach,
            cut,
            &hits,
            budget,
            stop,
        )? {
            Some(rests) => owes.extend(rests),
            None => kept.push(cut),
        }
    }
    let mut oblique = kept;
    // Two points cut only obliquely at one place on the curve (their cuts within the reach of
    // each other along it) are one crossing, not two ends with nothing between them: the curve
    // ends there at the one nearest it (then the lower index), as the pin ends an interval at
    // the closest proto vertex holding its end (`find_proto_vertex_within`). The other stays a
    // point of its own, joined by the edges through it. PF5237: a drafted side 6.8 degrees off
    // a notched wall, its section 1.25e-5 under the notch's corner and 4.2e-5 under where the
    // notch's edge leaves the side's top, both oblique cuts at one parameter: ordered by index,
    // the pieces either side ended at different points, a section edge running between two
    // vertices its curve does not reach, and the side's loops did not close (`Trace`).
    // perf: one curve point and distance per oblique cut pair.
    let off_curve = |&(t, i): &(f64, usize)| {
        merged(points, i).map_or(f64::INFINITY, |p| p.at.distance(c.curve.point(t)))
    };
    let together = oblique.clone();
    oblique.retain(|cut| {
        let at = c.curve.point(cut.0);
        let own = (off_curve(cut), cut.1);
        !together.iter().any(|other| {
            other.1 != cut.1
                && c.curve.point(other.0).distance(at) <= reach
                && (off_curve(other), other.1) < own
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
    // An oblique cut at a tangent point whose dip the curve crosses is not where the curve
    // meets the point's edge: the edge dips across the other face and the curve meets it at
    // the dip's two crossings, one either side of the cut (PF3458: a frustum's rim leaning
    // 1e-3, 1e-7 under a block's top; the top's section of the wall runs 1e-4 from the rim's
    // lowest point, the crossings 6.4e-4 either side, and the cut there ended both halves of
    // the section at the point, a touch spread no vertex proves, `TouchSpread`; 1e-6 under,
    // no oblique cut, the section's ends are points of their own and the union is built
    // through them, as the pin builds both). There the curve is cut at the crossings, as a
    // closed section is ([`dip_crossings`], PF2250), each certified on the curve and on the
    // edge.
    // perf: one curve-surface intersection per edge through a tangent point cut obliquely.
    let mut crossed: Vec<(f64, EdgeEnd)> = Vec::new();
    let mut kept_oblique = Vec::with_capacity(oblique.len());
    // Whether some of the steps along the curve go on and some back. Round a closed one, the shorter way.
    let turn = c.span.length();
    let either_side = |steps: &mut dyn Iterator<Item = f64>| {
        let (mut on, mut back) = (false, false);
        for d in steps {
            let d = if closed && d.abs() > 0.5 * turn {
                d - turn.copysign(d)
            } else {
                d
            };
            on |= d > 0.0;
            back |= d < 0.0;
        }
        on && back
    };
    let holding = oblique.len();
    for (n, (t, i)) in oblique.into_iter().chain(passed).enumerate() {
        if let Some(q) = merged(points, i).filter(|q| q.tangent) {
            // The crossings made points already (a seeded pass): cuts on the curve at points
            // of an edge through the tangent point, one either side.
            let on_its_edge = |&&(_, j): &&(f64, usize)| {
                merged(points, j)
                    .is_some_and(|p| j != i && (shares_edge(p, q) || on_a_closed_rim(of, p, q)))
            };
            let made = either_side(&mut cuts.iter().filter(on_its_edge).map(|&(u, _)| u - t));
            if made {
                continue;
            }
            let leaves = off_the_rims_face(ops, ix, of, q, c.curve.point(t), acc, budget, stop)?;
            if n >= holding && !leaves {
                continue;
            }
            let mut ends = dip_crossings(
                ops,
                ix,
                points,
                &[i],
                of,
                &on_curve,
                (reach, None, leaves),
                dips,
                acc,
                budget,
                stop,
            )?;
            let across = either_side(&mut ends.iter().map(|(u, _)| u - t));
            // PF3435: the crossings are the dip's only where its depth is at the resolution or
            // past it ([`crossings_depth`]); a dip under it is a lens the tangent point stands
            // for, so the oblique cut stays and the spread removes the lens (a cylinder's rim
            // leaning 0.1, 5e-6 under a block's top, the crossings 4.5e-3 either side).
            if across
                && (leaves
                    || crossings_depth(ops, q, &ends, of, reach, budget, stop)?
                        .is_none_or(|d| d == Dip::AtZone))
            {
                let inner =
                    spans_between(ops, ix, points, of, q, &ends, (reach, spans), budget, stop)?;
                // Two tangent points of one dip have the same crossings, and a crossing may be a cut already.
                ends.retain(|(_, e)| {
                    let near = |at: Point3, gap: f64| at.distance(e.point.at) <= reach + gap;
                    let cut = |&(_, j): &(f64, usize)| {
                        merged(points, j).is_some_and(|m| !m.tangent && near(m.at, m.gap))
                    };
                    !cuts.iter().any(cut)
                        && !(crossed.iter()).any(|(_, x)| near(x.point.at, x.point.gap))
                });
                if let Some((_, end)) = ends.first_mut() {
                    end.spans.extend(inner);
                }
                crossed.extend(ends);
                continue;
            }
        }
        if n < holding {
            kept_oblique.push((t, i));
        }
    }
    cuts.extend(kept_oblique);
    // PF3083: an open section beside a tangent point that cuts it nowhere (no cut on the curve
    // at it, oblique or not) is cut where an edge ending at the point crosses the other face's
    // surface on the section, as a closed one is below ([`dip_crossings`], PF2250). Stage 2
    // reads an edge that leaves a surface within the reach at its end and crosses it further
    // on as one touch at that end, where its run holds a turn of the distance; the crossing
    // is then no contact, and the section through it kept whole ran on past the edge's face
    // (rod_into_thread `a_far_turned_rod_moved_three_microns_back...`: the thread's start rim
    // 3.0e-6 off the rod wall at its vertex crosses it 6e-3 on, where the flank's section of
    // the wall meets the rim). The crossing is found at the rounding's resolution, certified
    // on the section and on the edge, and joined to the point by a stretch of the edge
    // proved within the reach of the other surface ([`edge_end`]): a geometric cut at the
    // meeting of section and edge, not a reach rule. An edge tangent to the other surface at
    // its end (an arc ending on a cylinder 6.65e-11 off it, pt-ecf33cd2271a5893) runs within
    // the rounding's resolution of it to its crossing and reads no crossing there.
    // perf: one curve-surface intersection per edge ending at such a tangent point (not lying
    // on the other face), per open section of the pair beside it; nothing where no tangent
    // point stands uncut.
    if !closed && !speck {
        let uncut: Vec<usize> = near
            .iter()
            .copied()
            .filter(|&i| {
                merged(points, i).is_some_and(|q| q.tangent) && !cuts.iter().any(|&(_, j)| j == i)
            })
            .collect();
        if !uncut.is_empty() {
            let found = dip_crossings(
                ops,
                ix,
                points,
                &uncut,
                of,
                &on_curve,
                (reach, Some(spans), false),
                dips,
                acc,
                budget,
                stop,
            )?;
            for (t, end) in found {
                let p = end.point.at;
                let held = cuts.iter().any(|&(u, j)| {
                    merged(points, j).is_some_and(|m| c.curve.point(u).distance(p) <= reach + m.gap)
                }) || crossed
                    .iter()
                    .map(|(_, e)| e)
                    .chain(fresh.iter())
                    .any(|e| e.point.at.distance(p) <= reach + e.point.gap);
                if !held {
                    crossed.push((t, end));
                }
            }
        }
    }
    for (t, end) in crossed {
        let [found, added] = points;
        cuts.push((t, found.len() + added.len() + fresh.len()));
        beside.extend(end.spans.iter().copied());
        fresh.push(end);
    }
    // A plane pair's crossing line meets an edge of either face lying within the coincidence
    // of the other face (a stage-2 span) where that edge truly crosses the other plane: no
    // contact of stage 2 places it (the span stands for the edge's whole stretch there), so
    // no merged point cuts the line. Each such crossing is a point of its own, as an open end
    // on a lying edge is ([`edge_end`], PF1124): the line is cut there (PF3261, PF3262: a
    // cap tilted 1e-4 over a plate whose hole lies under the cap within the coincidence, the
    // crossing line through the hole, was read whole, its middle in the hole, and dropped:
    // the cap's rim lay on the plate all round and the lump below the crossing was counted
    // inverted, 3.0e-9 short of the exact 5.45e-8).
    //
    // Not cut for a union's selection (PF3631): the hole's rim on the side where the faces
    // part stands within the coincidence of the other face as well, and its span imprints
    // there, so the union kept the rim as an edge of four fins (the cap's top inside and
    // outside the hole, the hole's wall, the plate's floor): `pinch::link` refused it, or the
    // body shipped failing its Full check. The union reads the line as before the cut; a piece
    // across such a crossing that its samples drop is refused below (`holes`).
    let held = |p: Point3, cuts: &[(f64, usize)], fresh: &[EdgeEnd]| {
        near.iter()
            .chain(cuts.iter().map(|(_, i)| i))
            .any(|&i| merged(points, i).is_some_and(|m| m.at.distance(p) <= reach + m.gap))
            || fresh
                .iter()
                .any(|f| f.point.at.distance(p) <= reach + f.point.gap)
    };
    let mut holes: Vec<Point3> = Vec::new();
    let mut across = false;
    if band.is_none() && matches!(c.curve, Curve::Line(_)) {
        let crossings = lying_crossings(of, c, spans, ops.a.resolution(), reach, budget, stop)?;
        // Cut only where the line runs on both faces beyond the hole on either side, the hole
        // in the middle of the section (read at the middle of each stretch from the span's end
        // to its nearest crossing). A line that leaves a face past the hole ends in it: cut
        // there, its kept piece ended on the hole's rim, lying within the coincidence of the
        // other face, and the subtraction's seeds disagreed across it (`Defect(Seeds)`, G3 t
        // 1e-4 d 3e-6 at frame (pi/4, 1)) or the intersection built a 2.7e-11 short body
        // with nothing recorded (t 8e-5 d 2.4e-6, cap-review-8); read whole, as before the
        // cut, the line is dropped there.
        //
        // perf: two face feet on each face, only for a plane pair's line with lying-hole
        // crossings, outside unions.
        let line = [c.span.min(), c.span.max()].map(|end| c.curve.point(end));
        let through = unites
            || crossings.is_empty()
            || beyond_holes(of, line, &crossings, reach, budget, stop)?
                .is_some_and(|on| on == [true, true]);
        for p in crossings.into_iter().filter(|_| through) {
            if unites {
                holes.push(p);
                continue;
            }
            if held(p, &cuts, fresh) {
                continue;
            }
            let Some(t) = on_curve.at(p, reach) else {
                continue;
            };
            let Some(end) = edge_end(ops, ix, points, of, (p, None, 0.0), acc, budget, stop)?
            else {
                continue;
            };
            let [found, added] = points;
            cuts.push((t, found.len() + added.len() + fresh.len()));
            beside.extend(end.spans.iter().copied());
            fresh.push(end);
        }
    }
    // A face lying wholly within the zone of the other's plane is one place with it over its
    // extent, the crossing no feature of the union whichever way it is read (cap-review-7's
    // PF3631 rows: a cap tilted 1e-4 standing at most 9.9e-6 off a holed plate builds its
    // union, the gap closed and recorded): no refusal there.
    if !holes.is_empty() {
        let zone = ops.a.resolution().zone().mm();
        let [sa, sb] = [oa.face.surface(), ob.face.surface()];
        if crate::guard::within_plane(sb, oa.face, zone).is_some()
            || crate::guard::within_plane(sa, ob.face, zone).is_some()
        {
            holes.clear();
        }
    }
    // A closed section no merged point cuts, beside a tangent point whose dip it crosses: cut at
    // the dip's crossings (PF2250, [`dip_crossings`]).
    if closed && cuts.is_empty() {
        let crossed = dip_crossings(
            ops,
            ix,
            points,
            near,
            of,
            &on_curve,
            (reach, None, false),
            dips,
            acc,
            budget,
            stop,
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
    // An opened mouth's line: cut where a boundary edge of either face crosses it inside its
    // span (PF3529, [`mouth_line_ends`]).
    // A slot's arc (PF3853) runs between its corners: cut where the quadric face's boundary
    // edges cross it inside its span, as the circle (PF4843: the cylinder's seam on the
    // touch line, crossed by the arc where no merged point lies).
    if opened && !closed && matches!(c.curve, Curve::Line(_) | Curve::Circle(_)) {
        for (t, end) in mouth_ends(ops, of, c, &on_curve, reach, budget, stop)? {
            if held(end.point.at, &cuts, fresh) {
                continue;
            }
            let [found, added] = points;
            cuts.push((t, found.len() + added.len() + fresh.len()));
            fresh.push(end);
        }
    }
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
    // interior knot other than a joint (below) never moves a cut: the cut is the vertex's
    // foot, where the section may cross a face's seam, and a cut moved past it left a piece
    // across the seam whose pcurve jumps (two NURBS spheres, the knot 5.7e-13 before the
    // crossing); nor does a piece end short of its cut, which leaves the edge off its vertex
    // (blends, shells and seam turns then refused the trim).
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
    // A joint of a B-spline (a knot of multiplicity at least its degree, as [`joined`] writes
    // where a traced branch crossed a face's seam or a pole) is where the curve's two pieces
    // meet, and the node the seam cut placed. A cut whose piece to it is a pole lands on it,
    // as the pin's edge trim lands on a knot (`knot_within_pole`,
    // [`NurbsCurve::joint_free_cut`]): the vertex on the seam's edge fell an ulp to a few
    // `1e-13` past the joint, and the edge ending there kept a sliver span past its own seam
    // cut, which a net along the edge cannot hold (PF2772: the pot's handle junction ended
    // at `30.442563999054446` beside its seam knot at `...443`; PF2687's `EndSliver`). Only
    // joints move a cut: a knot inside a smooth piece never does (above).
    if let Curve::Nurbs(n) = &c.curve {
        let zone = ops.a.resolution().zone().mm();
        for cut in &mut cuts {
            cut.0 = n
                .joint_free_cut(cut.0, zone)
                .map_err(|_| BooleanError::Defect(BooleanDefect::LooseSection { faces }))?;
        }
    }
    cuts.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
    // Two vertices of the operands the curve holds at one place (PF3559).
    let before = joins.len();
    pole_join::find(points[0], &c.curve, &cuts, closed, reach, faces, joins);
    // Two corners a strip parts are two places, however near the curve passes both (PF13230).
    pole_join::drop_new(joins, before, |j| {
        ix.parted(ops, j.points.map(|i| points[0].get(i)), budget, stop)
    })?;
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
    // Every piece judged first, so a piece that turns off an edge is settled by the section
    // beside it ([`settle_turns`], PF4202).
    let mut judged = Vec::new();
    let mut held = Vec::new();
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
        judged.push((
            t,
            judge(
                ops,
                ix,
                of,
                &curve,
                t,
                at,
                None,
                (rows, flats),
                (acc, None),
                budget,
                stop,
            )?,
        ));
        held.push(ends);
    }
    // PF12366: a traced piece beside a rim that lies on the other wall is the rim's. Asked before
    // what follows, which takes a piece off an edge again for reasons of its own (a seam that is
    // apart): that stands.
    if !(opened || welded) {
        // How far the curve may stand from the section it is: what its trace states of it, proved or
        // sampled (the section's record owes the proof then). A pair of walls read as one touch is
        // left out: its curve is in closed form, and what it (or the nets read as those walls)
        // states is how far apart the walls stand, not an error by which a piece may be a rim's.
        let off = if c.near > Length::ZERO {
            0.0
        } else {
            sampled
                .map_or(0.0, Measured::mm)
                .max(stated.map_or(0.0, |s| s.curve.to_surfaces().mm()))
        };
        for ((t, verdict), &ends) in judged.iter_mut().zip(&held) {
            if *verdict == Verdict::Keep
                && let [Some(p), Some(q)] = ends.map(|i| i.and_then(|i| merged(points, i)))
                && let Some((side, e)) = along_a_lying_edge(
                    ops,
                    of,
                    &curve,
                    *t,
                    [p, q],
                    (off, sampled.is_some()),
                    acc,
                    budget,
                    stop,
                )?
            {
                // The crossing is proved to go with the edge. That the piece is a curve of the crossing at all
                // rests on its samples where the trace was not certified: its own record goes with it.
                if sampled.is_some() {
                    ix.owe_run(side, e);
                }
                *verdict = Verdict::Along(side, e);
            }
        }
    }
    settle_turns(ops, ix, of, &curve, &mut judged, budget, stop)?;
    // PF6281: a piece read along a seam stage 2 decided is on neither of the two walls it
    // stands between ([`crate::contact::Apart`]) does not run along it: the seam goes with
    // the gap, and the piece is the pair's own section, inside the seam's face, which goes on
    // past the seam on both sides (a ball's seam in a strip one zone wide each side of it:
    // each wall's circle passes the zone from the seam over its half beside it, every sample
    // on the seam's coincidence). Only at a distance within the one stage 2 decided at, and
    // not where it holds a span of the edge there (a stated fact).
    for (_, verdict) in &mut judged {
        if let Verdict::Along(s, e) | Verdict::Turns(s, e, _) = *verdict
            && let Some(o) = of.iter().find(|o| o.side == s.other())
            && let key = (s, e, o.face.id())
            && ix.apart.get(&key).is_some_and(|&at| reach <= at)
            && spans
                .binary_search_by_key(&key, |x| (x.side, x.edge, x.face))
                .is_err()
        {
            *verdict = Verdict::Keep;
        }
    }
    // PF12536: nor does a piece run along a rim that stands past the plane between the two places it
    // crosses it ([`crate::flat_dip`]): it is the chord between them, where the rim's flat end meets
    // the plane.
    for (t, verdict) in &mut judged {
        if let Verdict::Along(s, e) = *verdict
            && let Some(o) = of.iter().find(|o| o.side == s.other())
            && matches!(o.face.surface(), Surface::Plane(_))
            && let Some(ed) = ops.of(s).edge(e)
            && crate::flat_dip::may_dip(ops, (s, ed))
            && let Some(foot) = edge_foot(ed, s, curve.point(t.mid()), reach, budget, stop)?
            && let Some(at) = Extent1d::new(foot.t, foot.t)
            && crate::flat_dip::between_crossings(ops, (s, ed), at, o.face, reach, budget, stop)?
        {
            *verdict = Verdict::Keep;
        }
    }
    // PF6397: a piece kept inside a cap, though all of it lies in the lens of the cap's own wall
    // and the other body's wall, which those two read as one touch, runs along the rim
    // ([`along_a_touch`]).
    if !(opened || welded) {
        for ((t, verdict), &ends) in judged.iter_mut().zip(&held) {
            if *verdict == Verdict::Keep
                && let [Some(i), Some(j)] = ends
                && let Some((side, e)) = shuts_a_crevice(
                    ops,
                    ix,
                    points,
                    of,
                    &curve,
                    (t, [i, j]),
                    reach,
                    budget,
                    stop,
                )?
            {
                *verdict = Verdict::Along(side, e);
            }
            if *verdict == Verdict::Keep
                && let Some((side, e)) = along_a_touch(
                    ops,
                    points,
                    near,
                    of,
                    &curve,
                    (t, ends),
                    (reach, unites),
                    budget,
                    stop,
                )?
            {
                *verdict = Verdict::Along(side, e);
            }
        }
    }
    for ((t, verdict), ends) in judged.into_iter().zip(held) {
        // A weld's kept piece may run along a plane face's edge by its feet (PF4075).
        let verdict = match verdict {
            Verdict::Keep if welded => weld_foot_along(ops, of, &curve, t, acc),
            v => v,
        };
        match verdict {
            // A union's piece across a lying hole's crossings (`holes`, PF3631) read as dropped
            // drops the line where it runs on both faces beyond the hole too, unless the pair's
            // film is closed over it: the build refuses such a union where no film of the pair
            // is recorded ([`FaceFace::dropped_across`]). Cut, the union keeps the hole's rim as
            // an edge of four fins. Where the line beyond the crossings (read at the middle of
            // each stretch from the piece's end to its nearest crossing) lies off either face,
            // it is no edge there and the drop stands, as before the cut (a triangle cap whose
            // line leaves the cap past the hole).
            //
            // perf: two face feet on each face, only for a union's dropped piece across a lying
            // hole's crossings.
            Verdict::Drop => {
                let piece = [t.min(), t.max()].map(|end| curve.point(end));
                if beyond_holes(of, piece, &holes, reach, budget, stop)?
                    .is_some_and(|on| on.contains(&true))
                {
                    across = true;
                }
            }
            // settled above; never left
            Verdict::Along(side, e) | Verdict::Turns(side, e, _) => {
                if let [Some(i), Some(j)] = ends {
                    let mid = curve.point(t.mid());
                    match stretch(
                        ops,
                        ix,
                        of,
                        spans,
                        (side, e),
                        [i, j],
                        (mid, welded),
                        None,
                        acc,
                        budget,
                        stop,
                    )? {
                        Some((s, true)) => by_strip.push(s),
                        found => beside.extend(found.map(|(s, _)| s)),
                    }
                }
            }
            Verdict::Beside(side, e) => {
                let [Some(i), Some(j)] = ends else {
                    ix.owe_run(side, e);
                    continue;
                };
                let mid = curve.point(t.mid());
                // Put to the crease test ([`beside_its_edge`], which refuses it) only where it
                // would stand beside the edge as stage 4 keeps a section between two merged
                // points as it is (PF2911's placement): no tangent end to cut short of
                // (`hook_cut`, which cuts only at a tangent end), no pole beside it. Else it is
                // read along the edge, as its samples read it.
                let tangent = [i, j]
                    .into_iter()
                    .any(|k| merged(points, k).is_some_and(|q| q.tangent));
                let pole = beside_pole(of, &curve, &t, ops.a.resolution().zone().mm(), reach);
                let crease = of
                    .iter()
                    .find(|o| o.side != side)
                    .map(|o| o.face.id())
                    .filter(|_| !tangent && !pole);
                // PF5102: read along the edge though proved off it, the piece gives the edge
                // its stretch only where that is not proved to leave the face.
                let stretched = stretch(
                    ops,
                    ix,
                    of,
                    spans,
                    (side, e),
                    [i, j],
                    (mid, welded),
                    crease.is_none().then_some(points),
                    acc,
                    budget,
                    stop,
                )?;
                let stretched = match stretched {
                    Some((s, true)) => {
                        by_strip.push(s);
                        None
                    }
                    found => found.map(|(s, _)| s),
                };
                if let Some(face) = crease {
                    off.push(OffEdge {
                        side,
                        edge: e,
                        face,
                        faces,
                        spans: stretched.into_iter().collect(),
                    });
                } else {
                    ix.owe_run(side, e);
                    beside.extend(stretched);
                }
            }
            Verdict::Keep => {
                if beside_pole(of, &curve, &t, ops.a.resolution().zone().mm(), reach) {
                    return Err(BooleanError::Unsupported(
                        BooleanUnsupported::SectionBesidePole { faces },
                    ));
                }
                // Both ends at crossings a shared wall read as corners (row `PF8764`,
                // [`beside_shared_edge`]): the piece is the edge between those corners.
                if ends == [None, None]
                    && !closed
                    && beside_shared_edge(
                        points,
                        near,
                        of,
                        [t.min(), t.max()].map(|at| curve.point(at)),
                        reach,
                        read_touches,
                    )
                {
                    continue;
                }
                // The piece's extent, its open ends brought back onto the faces (`back_on`).
                let mut cut = [t.min(), t.max()];
                // An open end at a crossing stage 2 read as a vertex's touch ends at that
                // vertex's point (PF3545, [`corner_of`]), which records the spread to it.
                let open = ends;
                let mut ends = ends;
                let mut read = [None, None];
                for ((slot, at), r) in ends.iter_mut().zip([t.min(), t.max()]).zip(&mut read) {
                    if slot.is_none()
                        && !closed
                        && let Some((i, by)) =
                            corner_of(points, near, of, curve.point(at), reach, read_touches)
                    {
                        *slot = Some(i);
                        *r = Some((i, by));
                    }
                }
                spreads.extend(
                    read.into_iter()
                        .flatten()
                        .map(|(i, by)| (i, by, None, None)),
                );
                // A piece from that vertex back to it is the sliver the touch's record
                // removes, dropped only where it lies wholly within the spread just recorded
                // (or the point's gap, where wider): a longer one is kept (aj-review-1 F2).
                if open.contains(&None)
                    && let [Some(i), Some(j)] = ends
                    && i == j
                    && let Some(q) = merged(points, i)
                {
                    let spread = read
                        .iter()
                        .flatten()
                        .map(|&(_, by)| by)
                        .fold(q.gap, f64::max);
                    if sliver_within(&curve, t, q.at, spread) {
                        continue;
                    }
                }
                let ends = match ends {
                    [Some(i), Some(j)] => Some([i, j]),
                    [None, None] if closed => None,
                    // An opened mouth's line ends on a rim where the rim stands the zone off
                    // the other face: a point of its own (`edge_end`, PF2887), never the
                    // rim's tangent point the mouth replaces, however near it (PF2957: a gap
                    // a hair under the resolution, the lines within the capture distance of
                    // that point, ran both lines into it).
                    // Nor is a section of two leaning cylinders a union keeps as their crossing
                    // ([`FaceFace::crossed`]): the rim's dip past the wall is the lens itself, and the
                    // section ends where the rim crosses the wall, either side of the dip's touch
                    // (PF11532: read as the touch, both ends ran into one vertex 5.8e-3 wide).
                    _ => match if opened || keeps_lens {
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
                        // PF3435: a dip proved under the resolution but past what the
                        // operands cannot tell apart is a lens the point removes: the build
                        // names and records it ([`Dip::Under`]).
                        Some(Spread {
                            point,
                            by,
                            end,
                            proved: true,
                            rim,
                            depth,
                        }) => match (ends, depth.is_some_and(Dip::recorded).then_some(faces)) {
                            ([Some(i), None], gone) if i != point => {
                                spreads.push((point, by, gone, Some(end)));
                                Some([i, point])
                            }
                            ([None, Some(j)], gone) if j != point => {
                                spreads.push((point, by, gone, Some(end)));
                                Some([point, j])
                            }
                            // The piece runs from the tangent point itself into the proved
                            // dip and ends on the other face's rim: all of it is the touch, which the point stands for with the
                            // spread recorded (the depth rule, 04 11-30; the pin's tangency
                            // witness takes such a range for the one contact at the point).
                            // PF2453, brep-bench utah-teapot: the handle's rim, tangent to the
                            // body's z = 0.9 ring edge at (-2, 0, 0.9), is cut by PF1818's
                            // margin clip 6.6e-5 along the dip.
                            // PF3435 (the 12-12 point-touch ruling): so is such a piece
                            // on a line or a circle wherever the dip is proved under the
                            // resolution, the depth being the class, not the edge's kind (a
                            // cylinder's end rim leaning 0.1 or 0.5, 5e-6 under a block's
                            // top: the top's section of the wall runs from the rim's lowest
                            // point to the rim either side); at the resolution and past it
                            // the dip is a crossing, refused here as before.
                            ([Some(i), None] | [None, Some(i)], gone)
                                if i == point
                                    && (rim || depth.is_some_and(|d| d < Dip::AtZone)) =>
                            {
                                spreads.push((point, by, gone, Some(end)));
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
                        // An open end on a boundary edge that runs along the other face
                        // from its next point: a point of its own (`PF1124`). A seam is
                        // such an edge too (PF3419): a seam bounds no material, so a section
                        // that runs within the coincidence of one ends where it leaves it
                        // (the pin's `runs_along_seam`), and the seam's stretch stands for
                        // the run (#25023 at 1e-6 and 5e-6, rig 3437 #2).
                        None => {
                            let mut got = ends;
                            for (slot, at) in got.iter_mut().zip(cut.iter_mut()) {
                                if slot.is_some() {
                                    continue;
                                }
                                *at = back_on(ops, ix, of, &curve, t, *at, acc, budget, stop)?;
                                let p = curve.point(*at);
                                // A weld's curve stands `near` off each face by
                                // construction, as a mouth's line does (PF4146: a weld
                                // across an edge whose touch lies past it ends on the moved
                                // edge, and the ball stands up to the reach and that off
                                // the edge's stretch from there to its crossing).
                                let Some(end) = edge_end(
                                    ops,
                                    ix,
                                    points,
                                    of,
                                    (p, band, if opened || welded { c.near.mm() } else { 0.0 }),
                                    acc,
                                    budget,
                                    stop,
                                )?
                                else {
                                    if let Some(j) =
                                        missed_end(ops, ix, points, of, p, acc, budget, stop)?
                                    {
                                        moved.push(Moved {
                                            point: j,
                                            to: p,
                                            faces,
                                        });
                                        *slot = Some(j);
                                        continue;
                                    }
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
                    Some(at) => {
                        let hooked = hook_cut(
                            ops, points, of, &curve, t, at, reach, faces, spreads, budget, stop,
                        )?;
                        turn_cut(
                            ops, ix, points, of, &curve, hooked, at, reach, faces, spreads, budget,
                            stop,
                        )?
                    }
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
                // A traced pcurve ending beside a net's pole, off its collapsed side, turns
                // half a turn within the hair it passes the pole by: stage 5 fits one, which
                // holds the pole's coordinate there (PF3940).
                let mut pcurves = pcurves;
                let zone = ops.a.resolution().zone().mm() + reach;
                for (o, pc) in of.iter().zip(&mut pcurves) {
                    if pc
                        .as_ref()
                        .is_some_and(|p| ends_beside_net_pole(o.face.surface(), &curve, p, t, zone))
                    {
                        *pc = None;
                    }
                }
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
                    near_faces: c.on_surfaces.is_some_and(|d| d >= c.near),
                });
            }
        }
    }
    Ok(across)
}

/// PF3545: the merged point of the vertex whose touch stage 2 read the crossing at `p` as
/// ([`crate::points::face_touch_of_vertex`]), and how far `p` stands from it. `p` is a
/// section's open end: the section left one face's box across a seam of that face (an edge
/// both of whose uses bound it), at the crossing of that edge with the other face. Stage 2 proved the
/// edge from the crossing to its end vertex within the crossing's reach of the other face, so
/// the section of the two faces ends at that vertex, not at the crossing (the 12-12 PF3279
/// reading): the stretch past the crossing is under the resolution, and the touch's record
/// already bounds the sliver it would cut. `None` where `p` is at no such crossing, or the
/// vertex has no merged point among `near`.
// perf: one distance per crossing read as a touch, and a scan of `near` for each within
// reach; nothing where stage 2 read none.
fn corner_of(
    points: [&[Point]; 2],
    near: &[usize],
    of: &[Of<'_>; 2],
    p: Point3,
    reach: f64,
    touches: &[VertexTouch],
) -> Option<(usize, f64)> {
    touches.iter().find_map(|vt| {
        let mine = of.iter().find(|o| o.side == vt.side)?;
        let other = of.iter().find(|o| o.side != vt.side)?;
        if !vt.faces.contains(&other.face.id()) || vt.at.distance(p) > reach {
            return None;
        }
        // The edge is a seam of the section's face (both its uses in the face's loops): past
        // the crossing the section runs on in the same face, across the seam, to the vertex.
        // Across any other edge it leaves the face there, and the crossing is its end: read
        // at the vertex instead, the section would end a distance past the zone off its own
        // geometry, a spread nothing removes (PF3434: the lens rim on a stem's end face and
        // the dome's section on its side face both leave across the stem's corner edge,
        // 8.9e-5 up from the corner it lies on within 1e-9, the rim never nearer the corner
        // than that).
        let uses = mine
            .face
            .loops()
            .flat_map(|l| l.uses().map(Use::record))
            .filter(|u| u.edge == vt.edge)
            .count();
        if uses != 2 {
            return None;
        }
        let k = usize::from(vt.side == Side::B);
        near.iter().find_map(|&i| {
            let q = merged(points, i)?;
            q.on.get(k)?
                .iter()
                .any(|o| matches!(o, On::Vertex(v) if *v == vt.vertex))
                .then(|| (i, q.at.distance(p)))
        })
    })
}

/// Row `PF8764`: whether a section of the pair `of`, whose open ends are at `ends`, is an edge one
/// operand has already, by a flat wall the two share ([`crate::points::SharedWall`]). The section is
/// one operand's copy of that wall against a flat wall that leaves it along a straight edge of the
/// other operand, whose own two walls meet along that edge. Each end is a crossing read as a
/// corner on that same edge, by the same two copies, at two different merged points. The section of
/// the planes runs beside the edge, the copies' gap over the sine of the angle away from it all along,
/// so it is that edge once more. Ends read by two walls, or on two edges, say nothing of
/// what is between them.
// perf: a distance per crossing read as a touch; nothing where stage 2 read none.
fn beside_shared_edge(
    points: [&[Point]; 2],
    near: &[usize],
    of: &[Of<'_>; 2],
    ends: [Point3; 2],
    reach: f64,
    touches: &[VertexTouch],
) -> bool {
    let read = |p: Point3| {
        touches.iter().filter_map(move |vt| {
            let shared = vt.corner.as_ref()?;
            let k = usize::from(vt.side == Side::B);
            let at = |i: usize| {
                merged(points, i)
                    .and_then(|q| q.on.get(k))
                    .is_some_and(|on| on.contains(&On::Vertex(vt.vertex)))
            };
            (vt.at.distance(p) <= reach)
                .then(|| near.iter().copied().find(|&i| at(i)))
                .flatten()
                .map(|i| (shared, i))
        })
    };
    let [p, q] = ends;
    read(p).any(|(s, i)| {
        let [Some(own), Some(copy)] = [s.corner, s.corner.other()]
            .map(|side| of.iter().find(|o| o.side == side).map(|o| o.face))
        else {
            return false;
        };
        let [wall, twin] = match s.corner {
            Side::A => s.walls,
            Side::B => [s.walls[1], s.walls[0]],
        };
        copy.id() == twin
            && own.id() != wall
            && read(q).any(|(r, j)| {
                i != j
                    && r.corner == s.corner
                    && r.walls == s.walls
                    && s.edges
                        .iter()
                        .filter(|e| r.edges.contains(e))
                        .any(|&e| own.uses().any(|u| u.record().edge == e))
            })
    })
}

/// Each corner stage 2 read a crossing as by a flat wall the operands share, with the merged point
/// of the corner's vertex: what the build keeps that wall by (`caps::corner_copies`).
fn shared_corners(touches: &[VertexTouch], points: &[Point]) -> Vec<(SharedWall, usize)> {
    let at = |vt: &VertexTouch| {
        let k = usize::from(vt.side == Side::B);
        let here = On::Vertex(vt.vertex);
        points
            .iter()
            .position(|p| p.on.get(k).is_some_and(|on| on.contains(&here)))
    };
    touches
        .iter()
        .filter_map(|vt| Some((vt.corner.clone()?, at(vt)?)))
        .collect()
}

/// Whether the piece of `curve` over `t`, both of whose ends [`corner_of`] put at one merged
/// point at `at`, lies wholly within `spread` of it ([`Curve::stays_within`], its hull halved,
/// an enclosure): the sliver a corner's touch removes, which the point's recorded spread then
/// holds (PF3545, aj-review-1 F2). A piece reaching past it (a loop from the vertex out through
/// a reflex corner and back to the crossing) is no sliver.
pub(crate) fn sliver_within(curve: &Curve, t: Extent1d, at: Point3, spread: f64) -> bool {
    curve.stays_within(t.min(), t.max(), at, spread)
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
/// With it, whether it stands only where the face shares a strip with one beside the edge, which is known
/// when every pair is read ([`bounds_a_strip`]).
///
/// Stage 2 reads an edge that crosses a surface at a small angle as a crossing, not as a
/// span, though it stays within coincidence of the surface for a while on either side. Where
/// another point falls in that while (a screw's seam, its axis 4e-4 off its hole's: #24064),
/// the section ends there and the crossing is a second point: without the stretch between
/// them the cut is left open.
///
/// The piece's middle alone puts the edge on the face. Where the piece is proved off the edge
/// (`off`: the merged points), a stretch proved to leave the face's surface
/// ([`window_leaves`]) is none. A section that crosses the edge at a small angle by its middle
/// is near it there and off it on either side: a pipe's corner after an arc (PF5102), the rim
/// of the arc's end 1.4e-5 to 2.5e-5 off the next run's cylinder, was put on that cylinder
/// whole and its pcurve there refused.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn stretch(
    ops: Operands<'_>,
    ix: &Index,
    of: &[Of<'_>; 2],
    spans: &[Span],
    (side, e): (Side, EdgeId),
    ends: [usize; 2],
    (mid, weld): (Point3, bool),
    off: Option<[&[Point]; 2]>,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Span, bool)>, BooleanError> {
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
    // Stage 2's spans are in (side, edge, face) order: one there answers for the edge, unless the piece
    // goes on from that span's end: a strip that ends at a knot leaves a piece from there to a seam
    // close by, off the edge by less than the coincidence, and with neither the piece nor the
    // edge there the cut is open from the knot to the seam (PF13385). A
    // weld's half across an edge (PF4075, [`crate::weld::Beside`]) is answered only where a
    // span covers the piece's own stretch: stage 2 reads the edge's dip under the ball's
    // face between its two crossings as no span, and the half's piece there is the band's
    // boundary on the ball.
    let face = other.face.id();
    if bounds_a_crossing(ix, side, ed, face) {
        return Ok(None);
    }
    let first = spans.partition_point(|s| (s.side, s.edge, s.face) < (side, e, face));
    let mut answered = spans
        .get(first..)
        .unwrap_or_default()
        .iter()
        .take_while(|s| (s.side, s.edge, s.face) == (side, e, face));
    let mut cuts = ix.along(side, ed, interval);
    let mut by_strip = false;
    if !weld && answered.clone().next().is_some() {
        // only a strip of a spline wall ends at a knot
        if !(of.iter()).any(|o| matches!(o.face.surface(), Surface::Nurbs(_))) {
            return Ok(None);
        }
        let near = ops.coincidence(recorded(ed.accuracy()), acc);
        let over = answered.clone().map(|s| s.t);
        if !goes_on_from_a_span(over, (&cuts, ends), line, near, budget, stop)? {
            return Ok(None);
        }
        by_strip = true;
    }
    if !ends.iter().all(|i| cuts.iter().any(|(_, k)| k == i)) {
        return Ok(None);
    }
    let reach = ops.coincidence(recorded(ed.accuracy()), acc);
    let Some(foot) = edge_foot(ed, side, mid, reach, budget, stop)? else {
        return Ok(None);
    };
    if answered.any(|s| s.t.contains_value(foot.t, 0.0)) {
        return Ok(None);
    }
    cuts.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
    let found = stretch_window(&cuts, foot.t, ends);
    let t = found.map(|(w, _)| w);
    // Between two crossings the edge is proved to make with the other surface, the edge is
    // inside it, not along it: the piece is dropped with no stretch (PF2234). Not for a
    // weld's half (PF4075): the dip between them is the weld's lens, under the resolution.
    if let Some(w) = t
        && !weld
        && (inside_and_closed(ops, (side, ed), line, w, *other, reach, budget, stop)?
            || seam_inside(
                ops,
                &ix.crossings,
                (side, ed),
                line,
                w,
                other.face,
                reach,
                budget,
                stop,
            )?)
    {
        return Ok(None);
    }
    if let Some(w) = t
        && !weld
        && net_inside_between_crossings(*other, line, *interval, w, reach, budget, stop)?
    {
        if !goes_on_along_the_face(ops, ix, spans, (side, ed), face, ends, budget, stop)? {
            return Ok(None);
        }
        by_strip = true;
    }
    if let (Some(points), Some(window)) = (off, found)
        && window_leaves(
            ops,
            points,
            line,
            window,
            other.face.surface(),
            reach,
            budget,
            stop,
        )?
    {
        return Ok(None);
    }
    let span = t.map(|t| Span {
        side,
        edge: e,
        face,
        t,
        ranged: false,
        // Both of its ends are points: nothing is read by a window's end.
        read: reach,
        stub: reach,
        bridged: None,
    });
    Ok(span.map(|s| (s, by_strip)))
}

/// Whether the stretch `s` lies at a region its face shares with a face beside its edge (`coincident`, in the
/// pairs' order or any other): an end of it or its middle is at the region's outline, or inside. That the
/// two faces share one somewhere is not enough: a wall with a strip may dip a hair into the same plane
/// elsewhere, and the edges there bound nothing ([`goes_on_along_the_face`]). A region answers for no stretch
/// where it is not known by its outline, and where neither face is a plane: a side of the outline is then no
/// chord, and a chord may pass where no strip is.
// perf: for each stretch read by its strip a unit for each coincident pair, and for each region of the edge's own
// pairs one for each corner.
fn bounds_a_strip(
    ops: Operands<'_>,
    coincident: &[Coincidence],
    s: &Span,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    stop.check()?;
    let Some(edge) = ops.of(s.side).edge(s.edge) else {
        return Ok(false);
    };
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        return Ok(false);
    };
    let at = [s.t.min(), s.t.mid(), s.t.max()].map(|t| curve.point(t));
    let mine = usize::from(s.side == Side::B);
    // the stretch's place and the strip's corner are each off by as much
    let reach = s.read + ops.a.resolution().zone().mm();
    any_paid(coincident.iter(), budget, stop, |c, budget| {
        if c.faces.get(1 - mine) != Some(&s.face)
            || !edge.fins().any(|f| c.faces.get(mine) == Some(&f.face))
        {
            return Ok(false);
        }
        for region in &c.shared {
            let SharedRegion::Polygon(o) = region else {
                continue;
            };
            let on = |side: Side, f: FaceId| match ops.of(side).face(f)?.surface() {
                Surface::Plane(p) => Some(*p),
                _ => None,
            };
            let flat = (on(Side::A, c.faces[0]).map(|p| (p, &o.on_a)))
                .or_else(|| on(Side::B, c.faces[1]).map(|p| (p, &o.on_b)));
            if let Some((plane, outline)) = flat
                && at_region(&plane, outline, &at, reach, budget, stop)?
            {
                return Ok(true);
            }
        }
        Ok(false)
    })
}

/// Whether `look` holds of one of the `items`, each paid for before it is looked at, the stop asked every so many.
fn any_paid<T>(
    items: impl Iterator<Item = T>,
    budget: &mut Budget,
    stop: &Stop,
    mut look: impl FnMut(T, &mut Budget) -> Result<bool, BooleanError>,
) -> Result<bool, BooleanError> {
    const BLOCK: usize = 1024;
    for (i, item) in items.enumerate() {
        if i % BLOCK == 0 {
            stop.check()?;
        }
        budget.charge(1)?;
        if look(item, budget)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether one of the points `at` is within `reach` of the region of `plane` with the `outline`, in space: of one
/// of its sides from corner to corner, or of its inside, straight off the plane. Past a sharp corner the
/// corner is what is nearest.
// perf: a unit for each side.
fn at_region(
    plane: &scx_surface::Plane,
    outline: &[Point2],
    at: &[Point3; 3],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let f = plane.frame();
    let places = at.map(|q| {
        let d = q - f.origin();
        (Point2::new(d.dot(*f.x()), d.dot(*f.y())), d.dot(*f.z()))
    });
    // whether a ray along x from each place passes an odd number of sides
    let mut inside = [false; 3];
    let sides = outline.iter().zip(outline.iter().cycle().skip(1));
    let near = any_paid(sides, budget, stop, |(&a, &b), _| {
        let mut near = false;
        for ((q, h), odd) in places.iter().zip(&mut inside) {
            let off = scx_num::line::nearest_on_segment_2d(*q, a, b).0 - *q;
            near |= Vec3::new(off.x, off.y, *h).length() <= reach;
            if (a.y > q.y) != (b.y > q.y) && q.x < a.x + (q.y - a.y) / (b.y - a.y) * (b.x - a.x) {
                *odd = !*odd;
            }
        }
        Ok(near)
    })?;
    Ok(near || (places.iter().zip(inside)).any(|((_, h), odd)| odd && h.abs() <= reach))
}

/// Whether one of the points `ends` is within `near` of an end of a span of the edge `line`: the spans
/// are `over`, and `cuts` holds the edge's points with their parameters.
// perf: a unit for each of the edge's points, and for each span and one for each pair of its ends with a point.
fn goes_on_from_a_span(
    over: impl Iterator<Item = Extent1d>,
    (cuts, ends): (&[(f64, usize)], [usize; 2]),
    line: &Curve,
    near: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    stop.check()?;
    budget.charge(cuts.len() as u64)?;
    let places: Vec<Point3> = (cuts.iter().filter(|(_, k)| ends.contains(k)))
        .map(|&(t, _)| line.point(t))
        .collect();
    for t in over {
        stop.check()?;
        budget.charge(1 + 2 * places.len() as u64)?;
        let at = [t.min(), t.max()].map(|t| line.point(t));
        if (places.iter()).any(|p| at.iter().any(|q| p.distance(*q) <= near)) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether another edge of the operand lies on `face` from the end of the edge `ed` that is one of `ends`
/// on: stage 2 has a span of it there that reaches the vertex the two share.
///
/// Between its crossing and its end an edge may stand in the wall, by less than the resolution. Where the
/// wall's section runs beside it to nothing but the wall's own tip, both are dropped (PF3434). Where the next
/// edge goes on along the wall from the vertex, the two edges are one boundary of the strip the faces share, and
/// without this one's stretch it is open (PF13385). Only of a strip: a wall that dips a hair into the plane and
/// comes back has the same two edges, and nothing between them to bound (PF6749, [`bounds_a_strip`]).
// perf: a unit for each edge of a vertex or two, with a search of the spans, and one for each span read.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn goes_on_along_the_face(
    ops: Operands<'_>,
    ix: &Index,
    spans: &[Span],
    (side, ed): (Side, Edge<'_>),
    face: FaceId,
    ends: [usize; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let at = |e: Edge<'_>, v: VertexId, t: &Extent1d| {
        let EdgeShape::Curve { interval, .. } = e.shape() else {
            return false;
        };
        let [from, to] = e.ends();
        (from == v && t.min() <= interval.min()) || (to == v && interval.max() <= t.max())
    };
    let EdgeShape::Curve { interval, .. } = ed.shape() else {
        return Ok(false);
    };
    let held = ix.along(side, ed, interval);
    let [from, to] = ed.ends();
    for (v, t) in [(from, interval.min()), (to, interval.max())] {
        if !held.iter().any(|&(at, i)| at == t && ends.contains(&i)) {
            continue;
        }
        let Some(vx) = ops.of(side).vertex(v) else {
            continue;
        };
        for e in vx.edges().filter(|e| e.id() != ed.id()) {
            stop.check()?;
            budget.charge(1)?;
            let first = spans.partition_point(|s| (s.side, s.edge, s.face) < (side, e.id(), face));
            for s in (spans.get(first..).unwrap_or_default().iter())
                .take_while(|s| (s.side, s.edge, s.face) == (side, e.id(), face))
            {
                budget.charge(1)?;
                if at(e, v, &s.t) {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// The window of an edge between two of its `cuts` (its points, in parameter order) next to
/// each other that are the points `ends`, either way round, and hold the parameter `foot`;
/// with the points at the window's low and high end.
fn stretch_window(
    cuts: &[(f64, usize)],
    foot: f64,
    ends: [usize; 2],
) -> Option<(Extent1d, [usize; 2])> {
    cuts.windows(2).find_map(|w| match *w {
        [(a, i), (b, j)] if (a..=b).contains(&foot) && ([i, j] == ends || [j, i] == ends) => {
            Extent1d::new(a, b).map(|t| (t, [i, j]))
        }
        _ => None,
    })
}

/// Whether the edge curve `line` over a window ([`stretch_window`], the merged points at its
/// low and high end) is proved to leave `surface` past `reach`, each end's held gap given
/// only to the part next to it ([`window_within`]). `false` where the search leaves the gap
/// undecided: the stretch then stands, owed as before.
// perf: a curve-surface gap search (up to four, `window_within`), only for the stretch of a
// piece proved off its edge with a tangent end or a pole beside it.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn window_leaves(
    ops: Operands<'_>,
    points: [&[Point]; 2],
    line: &Curve,
    (over, [low, high]): (Extent1d, [usize; 2]),
    surface: &Surface,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (Some(p), Some(q)) = (merged(points, low), merged(points, high)) else {
        return Ok(false);
    };
    let gaps = [held_gap(ops, p), held_gap(ops, q)];
    match window_within(line, over, gaps, surface, reach, budget, stop) {
        Ok(within) => Ok(!within),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(BooleanError::Cancelled),
        Err(_) => Ok(false),
    }
}

/// The stretches beside a small-angle crossing (`PF1074`): where a merged point `near` lists
/// is an edge of one face of `of` crossing the other face, inside it or on an edge of its
/// boundary, at under about 7 degrees (the sine of the angle at most `2 / OBLIQUE`, the angle
/// an oblique cut reads), and the edge stays within the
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
/// larger of the two points' gaps of the face's surface ([`window_within`]). Stage 2's spans answer for the edge where
/// there is one; [`lying`] judges each window's pieces against the face.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn crossing_runs(
    ops: Operands<'_>,
    ix: &Index,
    points: [&[Point]; 2],
    near: &[usize],
    of: &[Of<'_>; 2],
    own: &[Section],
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
            // Inside the other face, or on an edge of its boundary (PF9899: a crease crosses a
            // round within the coincidence of the round's own tangent edge, and ends 2.6e-5 on,
            // 5e-10 off the round). There only a window with a middle of its own ([`held_by_ends`])
            // that a kept section of the two faces follows ([`section_follows`]) is asked: the edge
            // and the section are one place between the same two points, and the edge stands for it.
            // The window runs to a touch: an edge that goes on from the crossing without coming
            // back leaves the surface there, and the section leaves the edge (PF4202).
            // The crossing is the window's end: where the edge crosses the surface between the two
            // points it parts from the section there, and the place is where it meets the rim.
            // Any other window on the boundary is what the boundary's own edge is read to.
            let theirs = q.on.get(usize::from(other.side == Side::B));
            let uv = theirs.into_iter().flatten().find_map(|o| match *o {
                On::Face { face, uv } if face == other.face.id() => Some(uv),
                _ => None,
            });
            let on_rim = || {
                let mut rim = other.face.loops().flat_map(scx_brep::Loop::uses);
                rim.any(|u| {
                    let of = |o: &On| matches!(*o, On::Edge { edge, .. } if edge == u.edge().id());
                    theirs.into_iter().flatten().any(of)
                })
            };
            if uv.is_none() && !on_rim() {
                continue;
            }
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
                if bounds_a_crossing(ix, side, ed, face) {
                    continue;
                }
                let EdgeShape::Curve { curve, interval } = ed.shape() else {
                    continue;
                };
                let reach = ops.coincidence(recorded(ed.accuracy()), acc);
                let mut cuts = ix.along(side, ed, interval);
                cuts.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
                let Some(at) = cuts.iter().position(|&(_, j)| j == i) else {
                    continue;
                };
                let before = at.checked_sub(1).and_then(|b| cuts.get(b));
                let next = || before.into_iter().chain(cuts.get(at + 1));
                let on_other = |j: usize| {
                    let doubled = || own.iter().any(|s| between(s, [i, j]));
                    let n = merged(points, j);
                    let n = n.filter(|n| uv.is_some() || (n.tangent && doubled()));
                    n.filter(|n| touches(other, &n.on))
                };
                // perf: a crossing on the face's rim takes a foot only beside such a section
                if !next().any(|&(_, j)| on_other(j).is_some()) {
                    continue;
                }
                // A small angle only, as an oblique cut reads one ([`OBLIQUE`]: about 7
                // degrees); at a steeper crossing a window within reach is a speck by the
                // crossing, which the touch rules read.
                let rimmed = uv.is_none();
                let uv = match uv {
                    Some(uv) => uv,
                    None => face_foot(other.face, other.side, q.at, budget, stop)?.uv,
                };
                let (Some(dir), Some(normal)) = (
                    curve.tangent_dir(tq, Approach::Above),
                    other.face.surface().normal(uv, [Approach::Above; 2]),
                ) else {
                    continue;
                };
                if dir.as_vec().dot(normal.as_vec()).abs() * OBLIQUE > 2.0 {
                    continue;
                }
                for &(tn, j) in next() {
                    let Some(n) = on_other(j) else {
                        continue;
                    };
                    // The ends' slack is the gap each end's vertex will record ([`held_gap`]):
                    // a point at an operand vertex keeps that vertex's own record, not its
                    // gap (PF2749: a bore's seam vertex 6e-6 off its hole stretched a window
                    // round the far side of its rim, 1.2e-5 off the hole, and the writer
                    // refused the lying piece). Each end's slack is given only to the
                    // stretch that end's vertex answers for ([`window_within`]).
                    let Some(over) = Extent1d::new(tq.min(tn), tq.max(tn)) else {
                        continue;
                    };
                    // perf: for a window on the rim beside such a section, one curve-curve gap
                    // search and one more reading of the edge against the face's surface
                    if rimmed
                        && (held_by_ends(curve, over, reach)
                            || !section_follows(own, [i, j], curve, over, reach, budget, stop)?
                            || crosses_between(
                                &surface_crossings(
                                    ops,
                                    ix,
                                    (side, ed),
                                    other.face,
                                    false,
                                    budget,
                                    stop,
                                )?,
                                [curve.point(tq), curve.point(tn)],
                                ops,
                            ))
                    {
                        continue;
                    }
                    let (gq, gn) = (held_gap(ops, q), held_gap(ops, n));
                    let ends = if tq <= tn { [gq, gn] } else { [gn, gq] };
                    // the window's middle first: one foot turns away an edge that leaves the
                    // surface between two crossings. The middle is within the reach itself,
                    // the one allowance (PF1179), with no slack for the ends' gaps, as a band's
                    // stretch is read ([`edge_end`]): a window from one band's ruling end to the
                    // other's, across the walls' parting, would tie with that slack at a
                    // parting of one and a half zones (a shank 1.5e-5 off its hole).
                    // A window between two crossings the edge is proved to make with the
                    // surface is inside it, not on it (PF2234).
                    if inside_and_closed(ops, (side, ed), curve, over, other, reach, budget, stop)?
                        || seam_inside(
                            ops,
                            &ix.crossings,
                            (side, ed),
                            curve,
                            over,
                            other.face,
                            reach,
                            budget,
                            stop,
                        )?
                        || net_inside_between_crossings(
                            other, curve, *interval, over, reach, budget, stop,
                        )?
                    {
                        continue;
                    }
                    let mid = curve.point(over.mid());
                    if face_foot(other.face, other.side, mid, budget, stop)?.distance > reach {
                        continue;
                    }
                    let proved = match window_within(
                        curve,
                        over,
                        ends,
                        other.face.surface(),
                        reach,
                        budget,
                        stop,
                    ) {
                        Ok(proved) => proved,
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
                            stub: reach,
                            bridged: None,
                        });
                    }
                }
            }
        }
    }
    Ok(())
}

/// Whether the section runs between the two merged points `ends`, either way round.
fn between(s: &Section, [i, j]: [usize; 2]) -> bool {
    s.ends.is_some_and(|x| x == [i, j] || x == [j, i])
}

/// Whether each half of `curve` over `over` is proved within `reach` of its own end of the window: the
/// two ends' neighbourhoods cover it, and nothing between them is a place of its own. Two ends near each
/// other prove nothing of an arc between them: each half's length is bounded ([`end_stretch`]).
pub(crate) fn held_by_ends(curve: &Curve, over: Extent1d, reach: f64) -> bool {
    [(over.min(), over.mid()), (over.mid(), over.max())]
        .into_iter()
        .all(|(a, b)| {
            Extent1d::new(a, b).is_some_and(|h| end_stretch(curve, h, reach) >= h.length())
        })
}

/// Whether one of an edge's `crossings` with a surface ([`surface_crossings`]) stands between two points
/// `p` and `q` of the edge, nearer to each than they are to each other and farther from both than the
/// resolution it is read at ([`FINE`]).
fn crosses_between(crossings: &[Point3], [p, q]: [Point3; 2], ops: Operands<'_>) -> bool {
    let (long, fine) = (p.distance(q), ops.a.resolution().zone().mm() * FINE);
    crossings.iter().any(|x| {
        let (a, b) = (p.distance(*x), q.distance(*x));
        a.max(b) < long && a.min(b) > fine
    })
}

/// Whether a section of `own`, the pair's, that runs between the two merged points `ends` is proved
/// within `reach` of the edge `curve` over `over` all the way: two curves between the same points may
/// part between them.
///
/// # Errors
///
/// As [`unproved`](crate::returning::unproved).
// perf: one curve-curve gap search per such section, only for a window on the face's boundary
pub(crate) fn section_follows(
    own: &[Section],
    ends: [usize; 2],
    curve: &Curve,
    over: Extent1d,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for s in own.iter().filter(|s| between(s, ends)) {
        let aim = Aim::near(reach);
        match scx_surface::curve_curve_gap(&s.curve, &s.t, curve, &over, aim, budget, stop) {
            Ok(gap) if gap.exceeds(reach) == Some(false) => return Ok(true),
            // not proved to follow it: the section stands as it was traced
            Ok(_) => {}
            Err(e) => crate::returning::unproved(&e)?,
        }
    }
    Ok(false)
}

/// Whether `curve` over the window `over` is proved within `reach` of `surface`, each end's
/// held gap (`ends`, at `over`'s min and max: [`held_gap`]) given only to the stretch next to
/// that end ([`end_stretch`]: the curve within that gap of its point at the end, which the
/// end's vertex answers for). The rest of the window, its interior, is held to the reach
/// alone: one end's gap read over the whole window let a cap's rim, standing 1.02e-5 off a
/// base's bottom over most of a turn, lie on it between two crossings whose vertices hold
/// 4.1e-6 and 1e-5 (PF3261: an extra lens and a four-fin edge). The interior is asked first:
/// it is where a window that does not lie on the surface leaves it.
///
/// # Errors
///
/// The first [`GapError`] of a piece's search.
pub(crate) fn window_within(
    curve: &Curve,
    over: Extent1d,
    ends: [f64; 2],
    surface: &Surface,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, GapError> {
    window_stands(curve, over, ends, surface, reach, budget, stop).map(|s| s == Some(true))
}

/// As [`window_within`], a window not proved within told apart: `Some(false)` where a piece of it is
/// proved past what it is given, `None` where the pieces' distances are told neither way (a procedural
/// surface's, read off its net, is known no closer than the net's own bound).
///
/// # Errors
///
/// As [`window_within`].
pub(crate) fn window_stands(
    curve: &Curve,
    over: Extent1d,
    ends: [f64; 2],
    surface: &Surface,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, GapError> {
    // the whole window to the reach alone first: a window that lies on the surface is
    // proved in one search, with no slack wanted at either end. A search it leaves undecided
    // is no answer: the pieces are asked as before (not a retry: the pieces are the proof).
    // perf: PF3601 (SD415): one reading ([`stays_within`]) per window, the pieces' (up to
    // three) only where it is not proved within the reach
    match stays(curve, &over, surface, reach, budget, stop) {
        Ok(Some(true)) => return Ok(Some(true)),
        // told past the reach, or not told by the numbers
        Ok(_)
        | Err(GapError::Undecided {
            why: Short::Precision,
            ..
        }) => {}
        // the work spent, a stop or a fault is the caller's
        Err(e) => return Err(e),
    }
    let (lo, hi) = (over.min(), over.max());
    let [lo_end, hi_start] = end_cuts(curve, over, ends);
    let (first, last) = (lo_end > lo, hi_start < hi);
    // the interior: present unless the two ends' stretches cover the window (a window with
    // no stretch at either end is all interior, even a point)
    let middle = (hi_start > lo_end || !(first || last)).then_some((lo_end, hi_start, 0.0));
    let pieces = middle
        .into_iter()
        .chain(first.then_some((lo, lo_end, ends[0])))
        .chain(last.then_some((hi_start, hi, ends[1])));
    let mut told = Some(true);
    for (from, to, slack) in pieces {
        let Some(piece) = Extent1d::new(from, to) else {
            continue;
        };
        match stays(curve, &piece, surface, reach + slack, budget, stop)? {
            Some(true) => {}
            Some(false) => return Ok(Some(false)),
            None => told = None,
        }
    }
    Ok(told)
}

/// Whether `curve` over `piece` is proved within `within` of `surface`. Where its distance only grows
/// or only falls over the piece the two ends answer ([`curve_surface_end_gaps`]), elsewhere the gap
/// search over all of it; which of the two is the curve's own shape there, never how the other
/// ended.
///
/// An end whose bracket holds `within` is compared exactly ([`curve_point_past`], PF7023): a cut ball's
/// seam runs from its vertex, `1e-5` off a drill's wall to the last digit, to where it crosses the
/// wall, and which side of `1e-5` it starts on is a fact of the stored numbers. What stage 2 read there
/// says nothing of it: that reading rounds too, by the more the farther the bodies are from the origin.
///
/// perf: one budget unit per such comparison, on top of the reading of the ends.
///
/// # Errors
///
/// [`GapError::Undecided`] at an end that comparison leaves open, and as the search.
pub(crate) fn stays_within(
    curve: &Curve,
    piece: &Extent1d,
    surface: &Surface,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, GapError> {
    stays(curve, piece, surface, within, budget, stop).map(|s| s == Some(true))
}

/// As [`stays_within`], `None` where the search ends on a bracket that holds `within` and `Some(false)`
/// only for a piece proved past it.
fn stays(
    curve: &Curve,
    piece: &Extent1d,
    surface: &Surface,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, GapError> {
    let Some(ends) = curve_surface_end_gaps(curve, piece, surface, budget, stop)? else {
        let gap = curve_surface_gap(curve, piece, surface, Aim::Against(within), budget, stop)?;
        return Ok(gap.exceeds(within).map(|past| !past));
    };
    // An end past it settles the piece, whatever the other is.
    if ends.iter().any(|gap| gap.exceeds(within) == Some(true)) {
        return Ok(Some(false));
    }
    let mut open = None;
    for (reached, t) in ends.into_iter().zip([piece.min(), piece.max()]) {
        if reached.exceeds(within).is_some() {
            continue;
        }
        budget.charge(1).map_err(|e| GapError::Undecided {
            reached,
            why: Short::Exhausted(e),
        })?;
        match curve_point_past(curve, t, surface, within) {
            Some(true) => return Ok(Some(false)),
            Some(false) => {}
            None => open = Some(reached),
        }
    }
    open.map_or(Ok(Some(true)), |reached| {
        Err(GapError::Undecided {
            reached,
            why: Short::Precision,
        })
    })
}

/// Where the stretch each end of `over` is given stops: `curve` from `over`'s min to the first, and
/// from the second to its max, stays within that end's gap (`ends`) of its point there. The two do not
/// overlap: where they would, the first keeps what it has. An end given nothing has its own place.
///
/// A place is a parameter of the curve, so far along it the least step there may be longer than the
/// stretch: each cut is rounded towards its end, and the width it leaves, rounded up, is held to the gap at
/// the curve's largest speed. A stretch that is not proved so is given nothing.
fn end_cuts(curve: &Curve, over: Extent1d, ends: [f64; 2]) -> [f64; 2] {
    use scx_num::interval::{round_down, round_up};

    let (lo, hi) = (over.min(), over.max());
    if hi <= lo || !ends.iter().any(|&gap| gap > 0.0) {
        return [lo, hi];
    }
    let speed = top_speed(curve, over);
    let pays = |from: f64, to: f64, gap: f64| round_up(round_up(to - from) * speed) <= gap;
    // short of the gap by more than the roundings `pays` widens by
    let reach = |gap: f64| gap / speed * (1.0 - gamma(8));
    let inside = |at: f64| lo < at && at < hi;
    let first = {
        let (gap, at) = (ends[0], round_down(lo + reach(ends[0])));
        if gap > 0.0 && pays(lo, hi, gap) {
            hi
        } else if gap > 0.0 && inside(at) && pays(lo, at, gap) {
            at
        } else {
            lo
        }
    };
    let last = {
        let (gap, at) = (ends[1], round_up(hi - reach(ends[1])));
        if gap > 0.0 && pays(lo, hi, gap) {
            lo
        } else if gap > 0.0 && inside(at) && pays(at, hi, gap) {
            at
        } else {
            hi
        }
    };
    [first, last.max(first)]
}

/// The length of parameter from either end of `over` over which `curve` stays within `gap` of
/// its point at that end: `gap` over the largest speed the curve's first derivative enclosure
/// over the window allows (an arc of that length is no longer than `gap`, nor is its chord),
/// less the division's rounding; at most the window. Zero for no gap, or a speed with no
/// finite bound.
fn end_stretch(curve: &Curve, over: Extent1d, gap: f64) -> f64 {
    if gap <= 0.0 || over.length() <= 0.0 {
        return 0.0;
    }
    let speed = top_speed(curve, over);
    if speed == 0.0 {
        return over.length();
    }
    let s = gap / speed * (1.0 - gamma(1));
    if s.is_finite() {
        s.min(over.length())
    } else {
        0.0
    }
}

/// The largest speed `curve`'s first derivative enclosure over `over` allows, rounded up.
pub(crate) fn top_speed(curve: &Curve, over: Extent1d) -> f64 {
    let d = curve.enclose_jet_over(over.min(), over.max()).d[0];
    let (x, y, z) = (d.x.mag(), d.y.mag(), d.z.mag());
    (x * x + y * y + z * z).sqrt() * (1.0 + gamma(4))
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
/// surface while neither of its ends is within `zone` and `reach` of it (`BO33b`). They are the
/// body's check's own: a use's end is at the pole within the use's reach and the edge's, and a
/// use with no end there passes the pole where it comes within the resolution's zone of it
/// (PF2707), so it must end there. A piece cut at the pole (a pole vertex within coincidence
/// of the other face is a merged point) ends there and passes. The nearest point is the curve's inversion (closed form for conics), as for the
/// cuts.
fn beside_pole(of: &[Of<'_>; 2], curve: &Curve, t: &Extent1d, zone: f64, reach: f64) -> bool {
    let cuts = Cuts::new(curve, t);
    of.iter().flat_map(|o| poles(o.face.surface())).any(|p| {
        let near = |s: f64| curve.point(s).distance(p) <= zone + reach;
        !near(t.min()) && !near(t.max()) && cuts.at(p, pass_zone(of, p, zone)).is_some()
    })
}

/// How near `pole` a curve of the pair passes it: `zone`, and the rounding of a point there.
/// The body's check takes a use as passing unless its box is proved farther off than `zone`,
/// rounded toward the pole, so a curve at the zone to a rounding is one it asks a vertex of (a
/// ball less a strip whose walls stand one zone each side of its poles, PF6288).
fn pass_zone(of: &[Of<'_>; 2], pole: Point3, zone: f64) -> f64 {
    zone + crate::guard::feet_rounding((*of).map(|o| o.face), pole)
}

/// Whether a traced `pcurve` of the piece `t` of `curve` on a NURBS `surface` ends beside a
/// collapsed side of the net (a pole): the curve's end within `zone` of the pole while the
/// pcurve's end is off the side's line (PF3940). A section passing the pole a hair off has
/// its feet swing half a turn across the pole within that hair, a hairpin the body's check
/// reads as a sharp trim; one through the pole ends on the side's line and keeps its own.
// perf: two points of the curve and its pcurve per piece, on a NURBS face with a pole only.
fn ends_beside_net_pole(
    surface: &Surface,
    curve: &Curve,
    pcurve: &Curve2,
    t: Extent1d,
    zone: f64,
) -> bool {
    use scx_nurbs_surface::Boundary;
    let Surface::Nurbs(n) = surface else {
        return false;
    };
    let d = n.domain();
    // Each collapsed side: its line's coordinate, which of `u` and `v` it fixes, its point.
    let sides: Vec<(f64, bool, Point3)> = Boundary::ALL
        .into_iter()
        .filter(|&side| surface.collapsed_side(side))
        .map(|side| match side {
            Boundary::UMin => (d.x_min(), true, d.min()),
            Boundary::UMax => (d.x_max(), true, Point2::new(d.x_max(), d.y_min())),
            Boundary::VMin => (d.y_min(), false, d.min()),
            Boundary::VMax => (d.y_max(), false, Point2::new(d.x_min(), d.y_max())),
        })
        .map(|(line, along_u, at)| (line, along_u, surface.point(at)))
        .collect();
    [t.min(), t.max()].into_iter().any(|end| {
        let (p, uv) = (curve.point(end), pcurve.point(end));
        sides.iter().any(|&(line, along_u, pole)| {
            let x = if along_u { uv.x } else { uv.y };
            p.distance(pole) <= zone && (x - line).abs() > ON_SIDE * (line.abs() + 1.0)
        })
    })
}

/// How near a pcurve's end coordinate must be to a side's to stand on it, relative to the
/// coordinate: a few roundings.
const ON_SIDE: f64 = 64.0 * f64::EPSILON;

/// A lens under the resolution a tangent merged point stands for (PF3435, [`FaceFace::dips`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct DipLens {
    /// The merged point.
    pub(crate) point: usize,
    /// The pair whose section the point cut short: `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// The point.
    pub(crate) at: Point3,
    /// A radius about the point holding the lens, so the lens's area is at most `pi gap^2`:
    /// the point's gap once every spread is recorded (the vertex made there holds the lens
    /// within it), or the farthest the dip's stretch lies from the point where that is wider
    /// ([`edge_dips`], PF3316).
    pub(crate) gap: f64,
}

/// A tangent merged point that records a spread to a piece's end it stands for, by how far,
/// and the pair's faces where that collapses a lens under the resolution ([`Dip::Under`]).
/// The piece's open end the spread reaches, where read by [`spread_end`] (PF5141).
type Spreading = (usize, f64, Option<[FaceId; 2]>, Option<Point3>);

/// A merged point a section's open end stands for ([`missed_end`]): the point moves to the
/// end, `to`, as the pin's vertex is the section's end there (PF3942).
#[derive(Debug, Clone, Copy)]
struct Moved {
    /// The merged point.
    point: usize,
    /// The section's end.
    to: Point3,
    /// The section's faces.
    faces: [FaceId; 2],
}

/// Each [`Moved`] point at its section's end, its gap grown by the move: every member
/// stood within the gap of the old place, so within that and the move of the new. A point
/// two ends would move is no such point (a loose section).
fn move_to_ends(points: &mut [Point], moved: &[Moved]) -> Result<(), BooleanError> {
    for (k, m) in moved.iter().enumerate() {
        let loose = || BooleanError::Defect(BooleanDefect::LooseSection { faces: m.faces });
        if moved.iter().skip(k + 1).any(|o| o.point == m.point) {
            return Err(loose());
        }
        let q = points.get_mut(m.point).ok_or_else(loose)?;
        q.gap += q.at.distance(m.to);
        q.at = m.to;
    }
    Ok(())
}

/// A kept piece's open end in the dip beside a tangent merged point ([`spread_end`]).
struct Spread {
    /// The tangent merged point.
    point: usize,
    /// The distance from the point to the piece's open end.
    by: f64,
    /// The piece's open end.
    end: Point3,
    /// Whether the edge's whole stretch from the point to the foot of the open end is proved
    /// within the coincidence (and the point's gap) of the other side's surface: the dip is
    /// then a touch (the depth rule), and the point stands for it.
    proved: bool,
    /// Whether the open end lies within the coincidence of a boundary edge of the other
    /// side's face too: a piece cut at that face's rim (PF1818's margin clip), not at a
    /// crossing with a third surface. Read only for a proved dip along an edge that is not a
    /// line or a circle, where the pin's tangency witness keeps the classifier's range.
    rim: bool,
    /// How deep a proved dip runs past the other side's face ([`dip_depth`]); `None` where
    /// the dip is not proved.
    depth: Option<Dip>,
}

/// How deep the stretch of an edge a proved dip runs over stands past the other side's face
/// (PF3435, the coordinator's 12-12 "point touch vs crossing" and "inside the coincidence"
/// rulings: the lens is classed by its thickness, the depth `d` the edge dips past the face,
/// not by its chord or its lean).
/// Ordered by depth: `Exact < Unread < Under < AtZone`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Dip {
    /// Within what the operands cannot tell apart ([`crate::points::own_accuracies`]): an
    /// exact touch; the point stands for it and nothing is removed.
    Exact,
    /// Proved under the resolution, but neither within what the operands cannot tell apart
    /// nor past it: the two are too near for a distance's rounding to say (row PF7383). Named
    /// and recorded as [`Dip::Under`] is, as the lens is at most what the record says either
    /// way; never called an exact touch.
    Unread,
    /// Proved past that but under the resolution: a lens thinner than the resolution, gone. The
    /// point stands for it, and the result names the pieces beside it and records it
    /// ([`FaceFace::dips`]).
    Under,
    /// Not proved under the resolution: a true crossing, built as one, not as the point.
    AtZone,
}

impl Dip {
    /// Whether the point stands for a lens the result has to name and record: one there is, or
    /// one not proved to be none.
    const fn recorded(self) -> bool {
        matches!(self, Self::Unread | Self::Under)
    }
}

/// The depth class ([`Dip`]) of the dip a tangent merged point `q` stands for between the
/// crossings `ends` [`dip_crossings`] found either side of it (PF3435, PF3458's route): the
/// stretch of an edge through `q` between the two crossings on it, the deeper class where the
/// stretch runs over a closed edge's ends. `None` where no edge through `q` holds a crossing
/// either side of it or the stretch is not proved within the reach and the point's gap of the
/// other face (the crossings are then kept as found).
// perf: one curve-surface gap search per stretch (two over a closed edge's ends) plus
// [`dip_depth`]'s, for a tangent point cut obliquely between crossings only.
fn crossings_depth(
    ops: Operands<'_>,
    q: &Point,
    ends: &[(f64, EdgeEnd)],
    of: &[Of<'_>; 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Dip>, BooleanError> {
    let within = reach + q.gap;
    let [oa, ob] = *of;
    for (k, (side, on)) in Side::BOTH.into_iter().zip(&q.on).enumerate() {
        let (mine, other) = if side == Side::A { (oa, ob) } else { (ob, oa) };
        for (edge, tq) in through(mine, on) {
            let Some(ed) = ops.of(side).edge(edge) else {
                continue;
            };
            let EdgeShape::Curve { curve: e, interval } = ed.shape() else {
                continue;
            };
            // The crossings' parameters on this edge, and how far the farthest stands off q.
            let mut ts: Vec<f64> = Vec::new();
            let mut length = 0.0_f64;
            for (_, end) in ends {
                for x in end.point.on.get(k).into_iter().flatten() {
                    if let On::Edge { edge: g, t } = *x
                        && g == edge
                    {
                        ts.push(t);
                        length = length.max(end.point.at.distance(q.at));
                    }
                }
            }
            let below = ts
                .iter()
                .copied()
                .filter(|&t| t < tq)
                .fold(None, |m: Option<f64>, t| Some(m.map_or(t, |m| m.max(t))));
            let above = ts
                .iter()
                .copied()
                .filter(|&t| t > tq)
                .fold(None, |m: Option<f64>, t| Some(m.map_or(t, |m| m.min(t))));
            let stretches: Vec<Extent1d> = match (below, above) {
                (Some(lo), Some(hi)) => Extent1d::new(lo, hi).into_iter().collect(),
                // Both crossings on one side of q's parameter: on a closed edge the stretch
                // runs from the last of them round over the edge's ends to the first.
                (Some(_), None) | (None, Some(_)) if ed.start().id() == ed.end().id() => {
                    let (lo, hi) = ts
                        .iter()
                        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &t| {
                            (a.min(t), b.max(t))
                        });
                    [
                        Extent1d::new(hi, interval.max()),
                        Extent1d::new(interval.min(), lo),
                    ]
                    .into_iter()
                    .flatten()
                    .collect()
                }
                _ => Vec::new(),
            };
            if stretches.is_empty() {
                continue;
            }
            let mut class: Option<Dip> = None;
            for over in &stretches {
                let gap = match curve_surface_gap(
                    e,
                    over,
                    other.face.surface(),
                    Aim::Against(within),
                    budget,
                    stop,
                ) {
                    Ok(gap) if gap.exceeds(within) == Some(false) => gap,
                    Ok(_) => return Ok(None),
                    Err(x) => {
                        crate::returning::unproved(&x)?;
                        return Ok(None);
                    }
                };
                let d = dip_depth(
                    ops,
                    side,
                    ed,
                    e,
                    over,
                    other.face,
                    (q.at, length),
                    gap,
                    budget,
                    stop,
                )?;
                class = Some(class.map_or(d, |c| c.max(d)));
            }
            return Ok(class);
        }
    }
    Ok(None)
}

/// The depth class ([`Dip`]) of the stretch `over` of the edge `ed` of `side` (its curve
/// `e`), proved within `within` of the other side's `face` (`proved`, the bracket that
/// proved it), its points within `length` of `at`. The stretch runs from the dip's tangent
/// point to a crossing, so its largest distance from the face is the dip's depth `d`. The
/// one depth reading stage 4 makes of a proved dip: every route that collapses a dip to its
/// tangent point ([`spread_end`]) classes it here.
///
/// Each class is what a search proved of the whole stretch: its upper end for `Exact` and for
/// under the resolution, a point's lower end past `own` for `Under`. `own` may be as small as
/// a distance's rounding, where the search ends undecided ([`Dip::Unread`]).
// perf: at most two more curve-surface gap searches per proved dip, each to a smaller aim
// than the one that proved it; nothing where the proof already decides the class.
#[expect(clippy::too_many_arguments, reason = "the dip's read-only context")]
fn dip_depth(
    ops: Operands<'_>,
    side: Side,
    ed: Edge<'_>,
    e: &Curve,
    over: &Extent1d,
    face: Face<'_>,
    (at, length): (Point3, f64),
    proved: scx_surface::Bracket,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Dip, BooleanError> {
    let own = crate::points::own_accuracies(ops, side, ed, None, face, at, length);
    let zone = ops.a.resolution().zone().mm();
    // The stretch's bracket once it decides `aim`, `None` where the search could not.
    let against =
        |aim: f64, budget: &mut Budget| -> Result<Option<scx_surface::Bracket>, BooleanError> {
            match curve_surface_gap(e, over, face.surface(), Aim::Against(aim), budget, stop) {
                Ok(gap) => Ok(Some(gap)),
                Err(x) => crate::returning::unproved(&x).map(|()| None),
            }
        };
    if proved.upper() <= own {
        return Ok(Dip::Exact);
    }
    let past = if proved.lower() > own {
        Some(true)
    } else if own < zone {
        against(own, budget)?.and_then(|gap| gap.exceeds(own))
    } else {
        None
    };
    if past == Some(false) {
        Ok(Dip::Exact)
    } else if proved.upper() < zone || against(zone, budget)?.is_some_and(|g| g.upper() < zone) {
        Ok(if past == Some(true) {
            Dip::Under
        } else {
            Dip::Unread
        })
    } else {
        Ok(Dip::AtZone)
    }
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
                // A seam of the face bounds no material (the pin's docs/booleans.md, "Seams
                // and poles"): its dip across the other face is no touch, and a section
                // crossing it there crosses it at a point of its own, as the pin makes a
                // vertex at each crossing (`edge_solutions`: a seam's tolerance adds nothing
                // to a contact). PF3521: a drill's wall 1e-5 across a torus's meridian
                // crosses it twice 6.9e-3 apart; read as the dip's spread, both crossings
                // were joined into the seam's tangent point, a vertex 3.45e-3 wide.
                if ed.fins().filter(|f| f.face == mine.face.id()).count() >= 2 {
                    continue;
                }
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
                let depth = match Extent1d::new(tq.min(tp), tq.max(tp)) {
                    Some(over) => match curve_surface_gap(
                        e,
                        &over,
                        other.face.surface(),
                        Aim::Against(within),
                        budget,
                        stop,
                    ) {
                        Ok(gap) if gap.exceeds(within) == Some(false) => Some(dip_depth(
                            ops,
                            side,
                            ed,
                            e,
                            &over,
                            other.face,
                            (q.at, off + d),
                            gap,
                            budget,
                            stop,
                        )?),
                        Ok(_) => None,
                        Err(x) => {
                            crate::returning::unproved(&x)?;
                            None
                        }
                    },
                    None => None,
                };
                let proved = depth.is_some();
                // The pin's witness takes the range only on an edge it does not decide (not a
                // line or a circle); on those it keeps the refusal (brep-bench 3437's ring and
                // extruded profile: the cap's rim circle).
                let rim = proved
                    && !matches!(e, Curve::Line(_) | Curve::Circle(_))
                    && ends_on_rim(ops, other, p, reach, budget, stop)?;
                return Ok(Some(Spread {
                    point: i,
                    by: off,
                    end: p,
                    proved,
                    rim,
                    depth,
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
/// stretch is no span at any reading. Anything else is `false`, and the stretch is read as before.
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

/// [`inside_between_crossings`], and another curve closes the dip: PF7804.
///
/// The edge's two faces each meet the ball in a circle, and between the crossings the two arcs
/// bound the piece of the ball past the edge. Where one of the faces cuts off a cap no deeper
/// than the coincidence, the closed form reads the pair as one touch and makes no arc of it: the
/// other face's circle then ended at both crossings with nothing between them, and the operand's
/// inside and outside were one component (a block 1e-9 to 9e-6 short of the far point of a ball
/// of 100, its top through the centre, refused `Seeds`). The edge is within that cap, so within
/// the coincidence of the ball, and stands for the arc.
///
/// So each face of the edge is asked as stage 3 asks the pair: by the same closed form at the same
/// accuracies ([`crate::contact::pair_accuracy`]), before either way is taken. A face with no closed form there
/// is read as before.
// perf: for a line proved to dip into a ball, one pair accuracy and one closed form per face of
// the edge; nothing where it does not.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn inside_and_closed(
    ops: Operands<'_>,
    (side, ed): (Side, Edge<'_>),
    e: &Curve,
    t: Extent1d,
    other: Of<'_>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let ball = other.face;
    if !inside_between_crossings(e, t, ball.surface(), reach) {
        return Ok(false);
    }
    dip_closed(ops, (side, ed), ball, budget, stop)
}

/// Whether each face of `side`'s straight edge `ed`, which dips into `ball` between two crossings,
/// makes a curve with it that closes the dip ([`inside_and_closed`]): `false` where one of them, a
/// plane, is read as touching the ball or missing it, and the edge itself bounds the ball there.
///
/// PF7694: so it does where the plane's circle with the ball runs past the edge into that face by no
/// more than the reach ([`Ring::ends_at`]): the arc there and the edge are one place, and the edge
/// stands for both. A ball the zone deep in a block's top, over its rim, dips that little into the side.
/// Not where the circle runs that little past the edge out of the face (PF2234).
pub(crate) fn dip_closed(
    ops: Operands<'_>,
    (side, ed): (Side, Edge<'_>),
    ball: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    // A cylinder's stretch passes deeper than the reach, so no plane through it only touches.
    if !matches!(ball.surface(), Surface::Sphere(_)) {
        return Ok(true);
    }
    let theirs = crate::contact::Parts::of(ball);
    for fin in ed.fins() {
        let Some(wall) = ops.of(side).face(fin.face) else {
            continue;
        };
        let (Surface::Plane(_), Some(we), Some(be)) =
            (wall.surface(), wall.uv_box(), ball.uv_box())
        else {
            continue;
        };
        let mine = crate::contact::Parts::of(wall);
        let pair = match side {
            Side::A => [(wall, &mine), (ball, &theirs)],
            Side::B => [(ball, &theirs), (wall, &mine)],
        };
        let [p, q] = crate::contact::pair_accuracy(ops, pair, budget, stop)?;
        if let (Surface::Sphere(k), Surface::Plane(plane), EdgeShape::Curve { curve, .. }) =
            (ball.surface(), wall.surface(), ed.shape())
            && let reach = ops.coincidence(p, q)
            && Ring::on_plane(k, plane, reach, ops.a.resolution().zone().mm())
                .is_some_and(|ring| ring.ends_at(plane, (curve, fin.sense), reach))
        {
            return Ok(false);
        }
        let extents = match side {
            Side::A => [&we, &be],
            Side::B => [&be, &we],
        };
        let met = ops.closed_form(
            pair.map(|(f, _)| f.surface()),
            extents,
            p,
            q,
            analytic::Rims::default(),
        )?;
        let open = match met {
            Closed::Solved(Intersection::Empty) => true,
            Closed::Solved(Intersection::Pieces { curves, .. }) => {
                curves.iter().all(|c| c.contact == Contact::Tangent)
            }
            _ => false,
        };
        if open {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether the points `ends` stand between the two crossings of the seam `e` of `side`, a ball's or a
/// ring's, with a plane face of `faces` ([`seam_at_plane`]), both beside the seam's own arc and at
/// least one of them on it. A ring's other seam may cut the section between the two.
// perf: per section's piece read along an edge with an end at a point on it: one kind match, and
// the closed form for such a seam.
fn passes_seam(
    ops: Operands<'_>,
    faces: &[Of<'_>],
    (side, e): (Side, EdgeId),
    ends: [&Point; 2],
) -> bool {
    let Some(ed) = ops.of(side).edge(e) else {
        return false;
    };
    let EdgeShape::Curve {
        curve: Curve::Circle(c),
        interval,
    } = ed.shape()
    else {
        return false;
    };
    let on_seam = |p: &Point| {
        let [a, b] = &p.on;
        let on = match side {
            Side::A => a,
            Side::B => b,
        };
        on.iter().find_map(|o| match *o {
            On::Edge { edge, t } if edge == e => Some(t),
            _ => None,
        })
    };
    let ([Some(t0), other] | [other, Some(t0)]) = ends.map(on_seam) else {
        return false;
    };
    let Some(k) = seam_surface(ops.of(side), ed) else {
        return false;
    };
    let about = |p: &Point| {
        let (f, d) = (c.frame(), p.at - c.frame().origin());
        fmath::atan2(
            d.dot(f.y().as_vec()) * c.sense().sign(),
            d.dot(f.x().as_vec()),
        )
    };
    let [p, q] = ends;
    let t1 = other.unwrap_or_else(|| about(if on_seam(p).is_some() { q } else { p }));
    let reach = ops.coincidence(recorded(ed.accuracy()), None);
    let zone = ops.a.resolution().zone().mm();
    let slack = reach / c.radius().mm();
    faces.iter().filter(|o| o.side != side).any(|o| {
        let Surface::Plane(p) = o.face.surface() else {
            return false;
        };
        let Some(SeamAtPlane::Crosses([lo, hi])) =
            seam_at_plane((k, 0.0), c, (p, 0.0), t0, (reach, zone))
        else {
            return false;
        };
        // the crossings are told for the turn about `t0`, which may still lie on the seam's other
        // arc; the other end may be a turn on from its own parameter
        let between = |t: f64| {
            (lo - slack..=hi + slack).contains(&t)
                && (interval.min() - slack..=interval.max() + slack).contains(&t)
        };
        between(t0) && [t1, t1 - TAU, t1 + TAU].into_iter().any(between)
    })
}

/// Whether `p`, a touch of a ball or a ring with a plane, is only where a seam of the one comes near
/// the other: the seam is told to cross the plane or to miss it ([`seam_at_plane`]), `p` is beside the
/// seam's own arc, and from the seam's place there the plane is farther along the surface than the
/// reach ([`passes_by`]), so the two surfaces' section passes `p` by.
// perf: per touch of such a pair, one distance per circle edge of the turned face, and the closed
// form for a seam the touch is on.
fn off_the_seam(faces: [Face<'_>; 2], ops: Operands<'_>, p: Point3, reach: f64) -> bool {
    let [a, b] = faces;
    let zone = ops.a.resolution().zone().mm();
    [(Side::A, a, b), (Side::B, b, a)]
        .into_iter()
        .any(|(side, own, other)| {
            let (k @ (Surface::Sphere(_) | Surface::Torus(_)), Surface::Plane(plane)) =
                (own.surface(), other.surface())
            else {
                return false;
            };
            own.loops().flat_map(scx_brep::Loop::uses).any(|u| {
                let EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    interval,
                } = u.edge().shape()
                else {
                    return false;
                };
                let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
                let off = p - o;
                let up = off.dot(z);
                let (flat, r) = (off - z * up, c.radius().mm());
                let out = flat.length();
                if !(out > 0.0 && fmath::hypot(up, out - r) <= reach)
                    || seam_surface(ops.of(side), u.edge()) != Some(k)
                {
                    return false;
                }
                // the seam's own place beside `p`, on its arc
                let t = fmath::atan2(
                    flat.dot(c.frame().y().as_vec()) * c.sense().sign(),
                    flat.dot(c.frame().x().as_vec()),
                );
                let (min, max) = (interval.min(), interval.max());
                let t = min + (t - min).rem_euclid(TAU);
                let slack = reach / r;
                (t <= max + slack || t >= min + TAU - slack)
                    && seam_at_plane((k, 0.0), c, (plane, 0.0), t, (reach, zone)).is_some()
                    && passes_by((k, 0.0), o + flat * (r / out), plane, reach)
            })
        })
}

/// PF6889: [`inside_between_crossings`] for a ball's seam `ed` of `side`, on the curve `e`,
/// against another ball `s`, where the two balls cross in a circle: the stretch `t` lies between
/// the seam's two crossings ([`seam_dip`]), each end of `t` between them or within `reach` of one.
/// PF8530, PF8672: the same for a seam of a ball or a ring against a plane `s` ([`seam_at_plane`]).
/// PF12536: the same for a rim against a plane its wall crosses in lines ([`crate::flat_dip`]).
/// #698: the same for a cylinder's seam against another cylinder ([`crate::own_crossing::OwnCrossings::seam_past`]),
/// and `true` too where the seam is outside it and clears the section.
/// `false` for any other edge or surface: an edge that bounds its faces is read as before.
// perf: one kind match per window or stretch; two closed forms for a ball's seam near a ball, and
// for a ball's or a ring's near a plane. A few products and a root pair for a cylinder's seam.
fn seam_inside(
    ops: Operands<'_>,
    crossings: &OwnCrossings,
    (side, ed): (Side, Edge<'_>),
    e: &Curve,
    t: Extent1d,
    face: Face<'_>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let s = face.surface();
    // Between its two crossings a cylinder's seam (#698) is inside the other wall, and one that
    // clears the section is outside, though the whole stretch stays within the reach of it.
    if let (Curve::Line(l), Surface::Cylinder(k)) = (e, s) {
        let EdgeShape::Curve { interval, .. } = ed.shape() else {
            return Ok(false);
        };
        let past =
            crossings.seam_past(ops, (side, ed), (l, *interval), face, reach, budget, stop)?;
        return Ok(match past {
            Some(SeamPast::Clear) => true,
            Some(SeamPast::Cuts { shared: true, .. }) | None => false,
            Some(SeamPast::Cuts { at, .. }) => at
                .map_or_else(
                    || proved_cylinder_crossings(l, *interval, k, t.mid(), reach),
                    |at| told_crossings(l, *interval, at, t.mid(), reach),
                )
                .is_some_and(|[a, b]| {
                    let slack = reach / l.direction().length();
                    a - slack <= t.min() && t.max() <= b + slack
                }),
        });
    }
    // PF12536: so is a rim of a wall that crosses the plane in lines, between them.
    if matches!(s, Surface::Plane(_))
        && crate::flat_dip::between_crossings(ops, (side, ed), t, face, reach, budget, stop)?
    {
        return Ok(true);
    }
    let Curve::Circle(c) = e else {
        return Ok(false);
    };
    let read = (reach, ops.a.resolution().zone().mm());
    let dip = match s {
        Surface::Sphere(k) => seam_dip(ops.of(side), ed, c, k, t.mid(), read),
        Surface::Plane(p) => seam_surface(ops.of(side), ed)
            .and_then(|k| seam_at_plane((k, 0.0), c, (p, 0.0), t.mid(), read))
            .and_then(|met| match met {
                SeamAtPlane::Crosses(dip) => Some(dip),
                SeamAtPlane::Apart => None,
            }),
        _ => None,
    };
    Ok(dip.is_some_and(|dip| {
        let slack = reach / c.radius().mm();
        dip[0] - slack <= t.min() && t.max() <= dip[1] + slack
    }))
}

/// PF3434: [`inside_between_crossings`] for a line edge `e` (over `interval`) against a
/// NURBS face `other`: the stretch `t` lies between the two crossings
/// [`net_line_crossings`] proves either side of its middle, farther apart than `reach`
/// (two places, not one point), each end of `t` between them or within `reach` of one. A
/// plate's end edge dipping 1e-9..1e-5 into a weld tack's ellipsoid between crossings
/// 1.8e-4..5.6e-3 apart does not lie on it. `false` for any other curve or surface.
// perf: as [`net_line_crossings`], per small-angle window or stretch of a line on a NURBS
// face.
fn net_inside_between_crossings(
    other: Of<'_>,
    e: &Curve,
    interval: Extent1d,
    t: Extent1d,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (Curve::Line(l), Surface::Nurbs(_)) = (e, other.face.surface()) else {
        return Ok(false);
    };
    let Some(dip) = net_line_crossings(
        l,
        interval,
        other.face.surface(),
        t.mid(),
        reach,
        budget,
        stop,
    )
    .map_err(|x| {
        BooleanError::of_surface(
            x,
            other.side.operand(),
            other.face.id(),
            crate::error::NurbsSite::EdgeSurface,
        )
    })?
    else {
        return Ok(false);
    };
    let Some([x, y]) = dip.stretch() else {
        return Ok(false);
    };
    let slack = reach / l.direction().length();
    Ok(x - slack <= t.min() && t.max() <= y + slack)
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

/// How a line edge dips into a NURBS surface past one tangent touch ([`net_line_crossings`]).
#[derive(Debug, Clone, Copy)]
pub(crate) enum LineDip {
    /// Both crossings inside the edge's interval, in the order of the line.
    Two([scx_surface::NetCrossing; 2]),
    /// One crossing inside the interval; the line's other crossing lies past the interval's
    /// end at `end` (the edge's end vertex stands in the dip).
    Past {
        crossing: scx_surface::NetCrossing,
        end: f64,
    },
    /// One crossing on the net; the other root, inside the interval too, is where the line
    /// meets the net's end pieces continued past its side (PF5027). The line leaves the net
    /// at that side without crossing it, so nothing closes the dip there.
    One(scx_surface::NetCrossing),
}

impl LineDip {
    /// The crossings inside the edge's interval.
    pub(crate) fn crossings(self) -> Vec<scx_surface::NetCrossing> {
        match self {
            Self::Two(xs) => xs.to_vec(),
            Self::Past { crossing, .. } | Self::One(crossing) => vec![crossing],
        }
    }

    /// The stretch of the line in the dip, inside the interval: between the two crossings,
    /// or between the crossing and the end the dip runs past. `None` for a dip open at the
    /// net's side.
    fn stretch(self) -> Option<[f64; 2]> {
        match self {
            Self::Two([x, y]) => Some([x.t, y.t]),
            Self::Past { crossing, end } => Some([crossing.t.min(end), crossing.t.max(end)]),
            Self::One(_) => None,
        }
    }
}

/// PF3434: the two crossings of the line `l` with the NURBS surface `s` either side of its
/// nearest approach at `t0`, where the line dips into the net by less than `reach` and the
/// intersector reads one tangent touch there: each crossing proved by Krawczyk's test
/// ([`scx_surface::net_crossing`]), both inside `interval`, their places (less each one's
/// bound) farther apart than `reach` (two places, not one point: the pin's PF2234 reading,
/// as [`proved_crossings`] reads a sphere). A weld tack's ellipsoid tip 1e-9..1e-5 past a
/// plate's end edge crosses that edge at two points 1.8e-4..5.6e-3 apart.
///
/// Where one root is proved past an end of `interval` and the other inside it, the dip runs
/// past the edge's end (if the net does, else [`LineDip::One`]): [`LineDip::Past`], the
/// one crossing farther than `reach` from that end (a stem's corner edge ending 1e-9 inside
/// a weld tack's tip, which it leaves 8.9e-5 up the edge).
///
/// The solve continues the net's end pieces past its sides, so a root there is a crossing of
/// the net only where the net passes within `reach` of it (a side that closes on the other, or
/// a hair past one). Where one root is and one is not, the line crosses the net once:
/// [`LineDip::One`]. A tongue's edge 5e-10 inside a spline wall's plane neighbour crosses the
/// spline 7e-5 from its flat end, and the spline continued as far on the other side of that
/// end, where the wall is the plane: read as two crossings, the edge was inside the wall
/// between them and never cut it (PF5027).
///
/// The solve's starts come from the net's second-order shape at the foot of `l(t0)`: the
/// line's height off the tangent plane against the normal curvature along it, the two
/// roots of that quadratic, each start's `uv` the foot's moved by the line's tangential
/// step. The starts only seed the solve; each answer is a proved root
/// ([`scx_surface::net_root`]), however near the net its start is. `None` where `s`
/// is no NURBS surface, the quadratic has no two real roots, either solve does not prove
/// its root, the two are one place, or whether a root is on the net is not decided at the
/// reach ([`crossing_on_net`]): the touch then stands as it was read.
// perf: one certified foot, one jet and normal curvature, and two Newton + Krawczyk solves
// per tangent hit of a line on a NURBS face; one more foot per root past the net's sides,
// and one at the line's end for a dip past both.
pub(crate) fn net_line_crossings(
    l: &scx_curve::Line,
    interval: Extent1d,
    s: &Surface,
    t0: f64,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<LineDip>, SurfaceError> {
    let step = (l.direction(), Vec3::ZERO);
    net_crossings(&Curve::Line(*l), step, interval, s, t0, reach, budget, stop)
}

/// [`net_line_crossings`] of any `curve`, whose first and second derivatives at `t0` are `step`:
/// the curve's own bend off the tangent plane is counted in the starts (PF8129, a circle).
// perf: as [`net_line_crossings`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn net_crossings(
    curve: &Curve,
    (d, turn): (Vec3, Vec3),
    interval: Extent1d,
    s: &Surface,
    t0: f64,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<LineDip>, SurfaceError> {
    let Surface::Nurbs(net) = s else {
        return Ok(None);
    };
    let above = [Approach::Above; 2];
    let p0 = curve.point(t0);
    let uv0 = s.invert(p0, None, None, budget, stop)?.into_foot().at;
    let Some(n) = s
        .normal(uv0, above)
        .map(scx_num::vector3d::UnitVec3::as_vec)
    else {
        return Ok(None);
    };
    let jet = s.jet::<1>(uv0, above);
    let (Some(su), Some(sv)) = (jet.get(1, 0), jet.get(0, 1)) else {
        return Ok(None);
    };
    let (d0, dn) = ((p0 - s.point(uv0)).dot(n), d.dot(n));
    let flat = d - n * dn;
    let Some(bend) = s.normal_curvature(uv0, above, flat) else {
        return Ok(None);
    };
    // Height of the net off its tangent plane a tangential step `x` away, k |x|^2 / 2, met by
    // the line's d0 + dn tau: a tau^2 - dn tau - d0 = 0.
    let a = 0.5 * bend.along * flat.dot(flat) - 0.5 * turn.dot(n);
    let disc = dn * dn + 4.0 * a * d0;
    // NaN or not positive: no two real roots
    if a == 0.0 || disc.is_nan() || disc <= 0.0 {
        return Ok(None);
    }
    let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let det = e * g - f * f;
    let (fa, fb) = (su.dot(flat), sv.dot(flat));
    let (w1, w2) = ((g * fa - f * fb) / det, (e * fb - f * fa) / det);
    let root = disc.sqrt();
    let solve = |tau: f64| {
        let uv = Point2::new(uv0.x + w1 * tau, uv0.y + w2 * tau);
        scx_surface::net_root(curve, net, t0 + tau, uv)
    };
    let taus = [(dn - root) / (2.0 * a), (dn + root) / (2.0 * a)];
    let [Some(x), Some(y)] = taus.map(solve) else {
        return Ok(None);
    };
    let [x, y] = if x.crossing.t <= y.crossing.t {
        [x, y]
    } else {
        [y, x]
    };
    let mut on_net = |x: &scx_surface::NetRoot| crossing_on_net(x, s, reach, budget, stop);
    let (crossing, inside, beyond) = match [x, y].map(|r| r.over(curve, interval)) {
        [Some(a), Some(b)] => {
            let apart = a.point.distance(b.point) - a.bound - b.bound;
            if !(a.t < b.t && apart > reach) {
                return Ok(None);
            }
            return Ok(match [on_net(&x)?, on_net(&y)?] {
                [Some(true), Some(true)] => Some(LineDip::Two([a, b])),
                [Some(true), Some(false)] => Some(LineDip::One(a)),
                [Some(false), Some(true)] => Some(LineDip::One(b)),
                [Some(false), Some(false)] | [None, _] | [_, None] => None,
            });
        }
        [Some(a), None] => (a, x, y),
        [None, Some(b)] => (b, y, x),
        [None, None] => return Ok(None),
    };
    // the end its root is proved past
    let end = if beyond.t_box.max() < interval.min() {
        interval.min()
    } else if beyond.t_box.min() > interval.max() {
        interval.max()
    } else {
        // `over` also answers none where the root's own point is not finite: past neither end.
        return Ok(None);
    };
    let at = curve.point(end);
    let apart = crossing.point.distance(at) - crossing.bound;
    if !(apart > reach && on_net(&inside)? == Some(true)) {
        return Ok(None);
    }
    // The dip runs to the end where the net does: past it, to its other root, or as far as
    // the end itself.
    let there = match on_net(&beyond)? {
        Some(true) => Some(true),
        Some(false) | None => net_within(at, 0.0, s, reach, budget, stop)?,
    };
    Ok(there.map(|there| {
        if there {
            LineDip::Past { crossing, end }
        } else {
            LineDip::One(crossing)
        }
    }))
}

/// Whether the net `s`, which ends at its sides, passes within `reach` of the crossing `x`
/// ([`scx_surface::net_root`] solves on its end pieces continued past them). The proved
/// box inside the net's domain is on it. Any other is decided by the crossing's distance to
/// the net, enclosed: from above by the net's own point at the certified foot, from below by
/// the foot less the gap its search certified, each widened by how far the crossing may lie
/// from its point. `None` where the two stand either side of `reach`, or `s` is no NURBS
/// surface.
fn crossing_on_net(
    x: &scx_surface::NetRoot,
    s: &Surface,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, SurfaceError> {
    let Surface::Nurbs(net) = s else {
        return Ok(None);
    };
    let (have, root, x) = (net.domain(), x.uv_box, x.crossing);
    if have.x_min() <= root.x_min()
        && root.x_max() <= have.x_max()
        && have.y_min() <= root.y_min()
        && root.y_max() <= have.y_max()
    {
        return Ok(Some(true));
    }
    net_within(x.point, x.bound, s, reach, budget, stop)
}

/// Whether the net `s`, which ends at its sides, passes within `reach` of a place known to be
/// within `off` of `p`, by the enclosed distance [`crossing_on_net`] describes; `None` where
/// that is not decided, or `s` is no NURBS surface.
fn net_within(
    p: Point3,
    off: f64,
    s: &Surface,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, SurfaceError> {
    let Surface::Nurbs(net) = s else {
        return Ok(None);
    };
    let Some((foot, gap)) = s.invert_gapped(p, None, None, budget, stop)? else {
        return Ok(None);
    };
    let foot = foot.into_foot();
    let at = [foot.at.x, foot.at.y].map(Ivl::from);
    // the net's point less `p`, in intervals
    let Ok(jet) = net.partials_over::<1>(at, 0, scx_nurbs_surface::About::Point([p.x, p.y, p.z]))
    else {
        return Ok(None);
    };
    let [dx, dy, dz] = jet.point();
    let upper = (Vec3::new(dx, dy, dz).norm() + Ivl::from(off)).hi;
    let lower = (Ivl::from(foot.distance) - Ivl::from(gap) - Ivl::from(off)).lo;
    Ok(if upper <= reach {
        Some(true)
    } else if lower > reach {
        Some(false)
    } else {
        None
    })
}

/// The crossings of the line edge `e` over `interval` with the cylinder `k` where the edge's
/// point at `at` lies between them and they are farther apart than `reach`: the middles of the
/// closed-form roots' enclosures ([`line_cylinder_roots`]), root midpoints inside `interval`:
/// the ends of the enclosures are not asked. `None` where the enclosures do not part by more
/// than the reach, or either midpoint is not inside. The caller decides whether a shallow dip is
/// a crossing pair or the touch strip (PF3258).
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

/// [`proved_cylinder_crossings`] for a seam whose crossings `at` are told already
/// ([`crate::own_crossing::SeamPast::Cuts`]). The place asked about is read off the line as it is stored, so it
/// need only be within the reach of the stretch between them.
pub(crate) fn told_crossings(
    l: &scx_curve::Line,
    interval: Extent1d,
    at: [f64; 2],
    t: f64,
    reach: f64,
) -> Option<[f64; 2]> {
    let (speed, [a, b]) = (l.direction().length(), at);
    let slack = reach / speed;
    ((b - a) * speed > reach
        && a - slack < t
        && t < b + slack
        && interval.min() < a
        && b < interval.max())
    .then_some(at)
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
pub(crate) fn line_cylinder_roots(
    o: Point3,
    d: Vec3,
    c: Point3,
    z: Vec3,
    r: f64,
) -> Option<[Ivl; 2]> {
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

/// How far apart the line `l` is proved to cross the cylinder `k` ([`line_cylinder_roots`]); zero where the
/// roots' enclosures do not part.
pub(crate) fn proved_chord(l: &scx_curve::Line, k: &scx_surface::Cylinder) -> f64 {
    let (c, z, r) = (k.frame().origin(), k.frame().z().as_vec(), k.radius().mm());
    line_cylinder_roots(l.origin(), l.direction(), c, z, r)
        .map_or(0.0, |[lo, hi]| (hi.lo - lo.hi) * l.direction().length())
}

/// Whether the whole line `l` is proved outside the cylinder `k`: the least of `|w + t d|^2 - r^2` over
/// it, square to the axis ([`line_cylinder_roots`]), is positive with its rounding. A line along the
/// axis is not decided.
pub(crate) fn line_outside_cylinder(l: &scx_curve::Line, k: &scx_surface::Cylinder) -> bool {
    let dot = |p: Vec3<Ivl>, q: Vec3<Ivl>| p.x * q.x + p.y * q.y + p.z * q.z;
    let (c, z) = (k.frame().origin(), k.frame().z().as_vec());
    let (zi, d) = (z.map(Ivl::from), l.direction());
    let square = |v: Vec3<Ivl>| {
        let k = dot(zi, v) / dot(zi, zi);
        v - zi.map(|x| x * k)
    };
    let di = square(d.map(Ivl::from));
    // about the nearest point, as a float: any value keeps the bound true, a near one keeps it narrow
    let flat = |v: Vec3| v - z * (z.dot(v) / z.dot(z));
    let t0 = -flat(d).dot(flat(l.origin() - c)) / flat(d).dot(flat(d));
    let a = dot(di, di);
    if !t0.is_finite() || !a.is_positive() {
        return false;
    }
    let w = square(l.origin().map(Ivl::from) - c.map(Ivl::from)) + di.map(|x| x * Ivl::from(t0));
    let (b, r) = (dot(di, w), Ivl::from(k.radius().mm()));
    (dot(w, w) - r * r - b * b / a).is_positive()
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
    spreads: &mut Vec<Spreading>,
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
        spreads.push((i, by, None, None));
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

/// A kept piece over `t` ending at merged points `ends`, cut past a turn sharper than curve
/// check test 14 allows that lies near an end held off its point (PF3545). In the turned rod
/// frame (SEAMS[0], dx `-1e-10`) the traced section runs along the shared rim of the two walls
/// and leaves it along their crossing: its end stands `2.3e-5` off the merged point that holds
/// it (not a tangent point), and it turns `5.6e-6` past the cut there, from the rim onto the
/// crossing. The stretch from the end to the turn runs along the rim, which lies on the other
/// wall within the operands' coincidence there.
///
/// What is checked, per end `i` held at merged point `q`:
/// - the end stands off `q` past the point's reach, and within its hold (the capture distance
///   [`Operands::capture`], or the point's reach and gap where wider): only an end held off
///   its point is read; one within the reach is at the point (the tangent cylinders' seam
///   crossings, `tangent_node`, end `4e-15` from their points, where a reading of the radius
///   over a few ulps of parameter is no turn of the section);
/// - a turn sharper than test 14's tolerance lies within the hold of `q`, read from the end
///   inwards, and the rest past it passes test 14 with its own geometry
///   ([`scx_curve::turn_near_end_cut`]);
/// - the tail's certified ball (its hull, [`Curve::piece_ball`]) has its far side from `q`,
///   `by`, within the hold;
/// - an edge through `q` of either side runs out to `by` from `q` proved within the reach and
///   `q`'s gap of the other side's surface ([`in_dip`], read for any merged point, tangent or
///   not): the tail lies inside a stretch where one side's rim lies along the other's surface,
///   so the turn is where the march left the rim, not a shape of the section.
///
/// Where all hold, the piece ends at the cut and `q` records `by` as that end's gap, as
/// [`hook_cut`] does; a `by` past the zone is a sub-resolution stretch removed past the
/// resolution's extent, so it is recorded with the pair's faces and warned (the 12-13 PF3545
/// ruling, the build's [`DipLens`] record). Where any fails, the piece is kept whole and the
/// check reads the turn as before (main's refusal).
///
/// # Errors
///
/// [`BooleanUnsupported::TouchSpread`] where the check cannot read the rest past a turn it
/// met (as [`hook_cut`]); the budget and the stop.
// perf: per end of a kept B-spline piece, one curve point; where the end is held, one trim
// of the piece and a radius reading per sixteenth of each span within the hold, and only
// where a turn is met, the shape check of the rest, one piece ball and [`in_dip`]'s gap
// search per edge through the point.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn turn_cut(
    ops: Operands<'_>,
    ix: &Index,
    points: [&[Point]; 2],
    of: &[Of<'_>; 2],
    curve: &Curve,
    t: Extent1d,
    ends: [usize; 2],
    reach: f64,
    faces: [FaceId; 2],
    spreads: &mut Vec<Spreading>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Extent1d, BooleanError> {
    let Curve::Nurbs(n) = curve else {
        return Ok(t);
    };
    let capture = ix.capture(ops);
    let mut kept = t;
    for (end, i) in ends.into_iter().enumerate() {
        let Some(q) = merged(points, i) else {
            continue;
        };
        let hold = capture.max(reach + q.gap);
        let at = if end == 0 { kept.min() } else { kept.max() };
        // An end within the point's reach is at the point: the march met the node there, and
        // nothing of it lies off the point to cut. Only an end the point holds off it, past its
        // reach and within its hold, is where the march passed the node by.
        let off = curve.point(at).distance(q.at);
        if off <= reach || off > hold {
            continue;
        }
        let Ok(piece) = n.trimmed(kept) else {
            continue;
        };
        let near = |u: f64| {
            piece
                .point(u, Approach::Above)
                .is_ok_and(|p| Point3::new(p[0], p[1], p[2]).distance(q.at) <= hold)
        };
        let res = ops.a.resolution();
        let cut = scx_curve::turn_near_end_cut(&piece, end, near, res, budget, stop).map_err(
            |e| match e {
                scx_curve::PropertyError::Stopped => BooleanError::Cancelled,
                scx_curve::PropertyError::Exhausted(x) => BooleanError::of_budget(x),
                _ => BooleanError::Unsupported(BooleanUnsupported::TouchSpread { faces }),
            },
        )?;
        let Some(cut) = cut else {
            continue;
        };
        // the tail's certified ball (its hull, rounding included): its far side from `q`
        let Some(by) = curve
            .piece_ball(cut.min(at), cut.max(at))
            .map(|(c, r)| c.distance(q.at) + r)
            .filter(|by| by.is_finite() && *by <= hold)
        else {
            continue;
        };
        // the drop is bounded by the proof that a rim through `q` lies along the other
        // surface out to `by`, not by the hold
        if !in_dip(ops, q, of, by, reach, budget, stop)? {
            continue;
        }
        let Some(k) = (if end == 0 {
            Extent1d::new(cut, kept.max())
        } else {
            Extent1d::new(kept.min(), cut)
        }) else {
            continue;
        };
        let zone = ops.a.resolution().zone().mm();
        spreads.push((i, by, (by > zone).then_some(faces), None));
        kept = k;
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
                    Ok(_) => {}
                    Err(x) => crate::returning::unproved(&x)?,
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

/// The closed boundary edges of `mine` that start and end at a vertex member of `on`, its seams left out:
/// those [`through`] leaves out.
fn closed_rims(mine: Of<'_>, on: &[On]) -> Vec<EdgeId> {
    let mut out: Vec<EdgeId> = Vec::new();
    for r in mine.face.uses().map(Use::edge) {
        let id = mine.face.id();
        let at = |v: VertexId| r.ends() == [v, v];
        if on.iter().any(|o| matches!(*o, On::Vertex(v) if at(v)))
            && r.fins().filter(|fin| fin.face == id).count() == 1
            && !out.contains(&r.id())
        {
            out.push(r.id());
        }
    }
    out
}

/// The spans of a dip's rim between the merged points inside the dip. Each of its crossings `ends` is joined to the point
/// next to it on the rim ([`edge_end`]); where the dip about `q` holds more than one, as a rim's vertex beside the place it
/// touches, the rim lies on the other face between those too. One stage 2 has a span over is left out.
///
/// Each stretch is proved within the reach, each point's gap given only to the part next to that point
/// ([`window_within`]), as [`edge_end`] proves its own.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn spans_between(
    ops: Operands<'_>,
    ix: &Index,
    points: [&[Point]; 2],
    of: &[Of<'_>; 2],
    q: &Point,
    ends: &[(f64, EdgeEnd)],
    (reach, spans): (f64, &[Span]),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Span>, BooleanError> {
    let far = (ends.iter()).fold(0.0_f64, |d, (_, e)| d.max(e.point.at.distance(q.at)));
    let rims: BTreeSet<(Side, EdgeId, FaceId)> = (ends.iter())
        .flat_map(|(_, e)| e.spans.iter().map(|s| (s.side, s.edge, s.face)))
        .collect();
    let mut out = Vec::new();
    for (side, e, face) in rims {
        let Some(other) = of.iter().find(|o| o.side != side && o.face.id() == face) else {
            continue;
        };
        let Some(ed) = ops.of(side).edge(e) else {
            continue;
        };
        let EdgeShape::Curve { curve, interval } = ed.shape() else {
            continue;
        };
        let mut inside: Vec<(f64, f64)> = (ix.along(side, ed, interval).into_iter())
            .filter_map(|(t, j)| Some((t, merged(points, j)?)))
            .filter(|(_, p)| p.at.distance(q.at) < far && touches(*other, &p.on))
            .map(|(t, p)| (t, p.gap))
            .collect();
        inside.sort_by(|a, b| a.0.total_cmp(&b.0));
        for w in inside.windows(2) {
            let [(t0, g0), (t1, g1)] = *w else { continue };
            let Some(over) = Extent1d::new(t0, t1).filter(|x| x.length() > 0.0) else {
                continue;
            };
            let within = reach + g0.max(g1);
            let mid = curve.point(over.mid());
            let has = spans.iter().any(|s| {
                (s.side, s.edge, s.face) == (side, e, face) && s.t.contains_value(over.mid(), 0.0)
            });
            // a closed rim's points either side of its start: the rest of the rim is between them
            if has
                || mid.distance(q.at) >= far
                || !near_face(other.face, other.side, mid, within, budget, stop)?
            {
                continue;
            }
            match window_within(
                curve,
                over,
                [g0, g1],
                other.face.surface(),
                reach,
                budget,
                stop,
            ) {
                Ok(true) => out.push(Span {
                    side,
                    edge: e,
                    face,
                    t: over,
                    ranged: false,
                    read: within,
                    stub: reach,
                    bridged: None,
                }),
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                }) => return Err(BooleanError::Cancelled),
                Ok(false) | Err(_) => {}
            }
        }
    }
    Ok(out)
}

/// Puts the point `p`, made at a section's end on an edge, on the other side's edge the two run along together too: each
/// lies on the other's face there by a span of stage 2 (two seams on the line two walls touch along). Both are then cut at
/// it; cut on one alone, their pieces would not pair (PF8128).
fn on_twin_edges(
    ops: Operands<'_>,
    spans: &[Span],
    p: &mut Point,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let holds = |x: &Span, side: Side, e: EdgeId, t: f64| {
        x.side == side && x.edge == e && !x.ranged && x.t.contains_value(t, 0.0)
    };
    for side in Side::BOTH {
        let (k, j) = if side == Side::A { (0, 1) } else { (1, 0) };
        let own: Vec<(EdgeId, f64)> = (p.on.get(k).into_iter().flatten())
            .filter_map(|o| match *o {
                On::Edge { edge, t } => Some((edge, t)),
                On::Vertex(_) | On::Face { .. } => None,
            })
            .collect();
        for (e, t) in own {
            let Some(ed) = ops.of(side).edge(e) else {
                continue;
            };
            let walls = spans.iter().filter(|x| holds(x, side, e, t));
            let twins: BTreeSet<EdgeId> = walls
                .filter_map(|x| ops.of(side.other()).face(x.face))
                .flat_map(|w| w.uses().map(|u| u.edge().id()))
                .collect();
            for f in twins {
                let Some(fd) = ops.of(side.other()).edge(f) else {
                    continue;
                };
                let lies = |x: &Span| {
                    (x.side, x.edge) == (side.other(), f) && ed.fins().any(|fin| fin.face == x.face)
                };
                let taken = (p.on.get(j).into_iter().flatten()).any(|o| match *o {
                    On::Edge { edge, .. } => edge == f,
                    On::Vertex(v) => fd.ends().contains(&v),
                    On::Face { .. } => false,
                });
                if taken || !spans.iter().any(|x| !x.ranged && lies(x)) {
                    continue;
                }
                let reach = ops.coincidence(recorded(ed.accuracy()), recorded(fd.accuracy()));
                let Some(foot) = edge_foot(fd, side.other(), p.at, reach, budget, stop)?
                    .map(|f0| f0.certified(f, side.other()))
                    .transpose()?
                    .filter(|x| x.distance <= reach)
                else {
                    continue;
                };
                if !(spans.iter()).any(|x| lies(x) && holds(x, side.other(), f, foot.t)) {
                    continue;
                }
                let bounds = |g: FaceId| fd.fins().any(|fin| fin.face == g);
                if let Some(slot) = p.on.get_mut(j) {
                    slot.retain(|o| !matches!(*o, On::Face { face, .. } if bounds(face)));
                    slot.push(On::Edge { edge: f, t: foot.t });
                    slot.sort_by_key(On::key);
                }
                p.gap = p.gap.max(foot.distance);
            }
        }
    }
    Ok(())
}

/// Whether `p` is on a closed rim of one of the pair's faces that starts and ends at `q` ([`closed_rims`]).
fn on_a_closed_rim(of: &[Of<'_>; 2], p: &Point, q: &Point) -> bool {
    of.iter().zip(p.on.iter().zip(&q.on)).any(|(o, (ps, qs))| {
        let rims = closed_rims(*o, qs);
        ps.iter()
            .any(|x| matches!(*x, On::Edge { edge, .. } if rims.contains(&edge)))
    })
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

/// Whether `q` lies on an edge of one side that ends at a vertex `p` is of that side: the
/// edge runs from `p` to `q` (PF3434: the stem's end-face edge from its corner, crossing the
/// lens rim at the wafer corner).
pub(crate) fn on_edge_from(ops: Operands<'_>, p: &Point, q: &Point) -> bool {
    [Side::A, Side::B]
        .into_iter()
        .zip(p.on.iter().zip(&q.on))
        .any(|(side, (ps, qs))| {
            qs.iter().any(|b| {
                let On::Edge { edge, .. } = *b else {
                    return false;
                };
                ops.of(side).edge(edge).is_some_and(|e| {
                    let ends = e.ends();
                    ps.iter()
                        .any(|a| matches!(*a, On::Vertex(v) if ends.contains(&v)))
                })
            })
        })
}

/// Whether `curve` over `span`, cut only obliquely at the point `i` at `t`, passes that point
/// by: the point is a vertex of one of the two `faces` (`a`'s, then `b`'s) more than the reach
/// off the curve, and every place where the curve meets an edge bounding that face at the vertex
/// has a cut of its own among `hits`, a point on that edge there.
///
/// An oblique cut stands for a crossing of the curve with an edge ending at its point that no
/// other cut holds. Where each has its own, or the curve meets no such edge, nothing meets the curve at
/// the oblique cut: cut there too, its halves ran to the vertex off it, and were read along the
/// vertex's edge. Two shapes of it: a wedge's tip `2e-5` past the line where its top crosses the
/// other body's end leaning 0.05, crossed `2e-4` either side (PF3718, `FacesCross`); and a disc's corner
/// as far past it, whose arc is crossed `2e-4` on and whose chord never is (PF7023). Within the
/// reach the vertex is where the curve is, and the cut stands; so it does where the meetings
/// are not proved to be all of them, unless the curve is proved more than the reach off that edge at the cut
/// and the next cut on either side holds it on the edge (PF12521). Then the answer rests on there being no other
/// meeting, which it owes ([`Owed::PassedCorner`], and what the search owes itself): `None` where the cut stands, the
/// debts, most often none, where the curve passes. A curve known only `loose`ly, as far as an edge may be recorded or
/// farther, tells nothing by the reach it keeps from an edge, and its cut stands. An edge is asked once and each
/// meeting by its place, so neither the curve's direction nor other cuts beside a crossing's own change the answer.
///
/// perf: per oblique cut at a vertex past the reach, one search of the curve's meetings with
/// each edge of the two faces that ends there.
#[allow(
    clippy::too_many_arguments,
    reason = "the pair, its points, the curve and its cuts, the reach, the budget"
)]
pub(crate) fn passed_by(
    faces: [Face<'_>; 2],
    points: [&[Point]; 2],
    (curve, span, loose): (&Curve, Extent1d, bool),
    reach: f64,
    (t, i): (f64, usize),
    hits: &[(f64, usize)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<BTreeSet<Owed>>, BooleanError> {
    let Some(p) = merged(points, i) else {
        return Ok(None);
    };
    let off = p.at.distance(curve.point(t));
    if off <= reach {
        return Ok(None);
    }
    // Whether the curve comes down to an edge of the point where another cut holds it: within the point's gap only
    // that says the curve passes by.
    let mut run = false;
    // What that rests on.
    let mut owes: BTreeSet<Owed> = BTreeSet::new();
    // The point of a cut at `at` that lies on the edge `e` of the operand `k`.
    let own = |at: Point3, k: usize, e: EdgeId| {
        hits.iter().any(|&(u, j)| {
            j != i
                && curve.point(u).distance(at) <= reach
                && merged(points, j)
                    .and_then(|q| q.on.get(k))
                    .is_some_and(|on| {
                        on.iter()
                            .any(|x| matches!(*x, On::Edge { edge, .. } if edge == e))
                    })
        })
    };
    // PF12521: whether the curve, more than the reach off the edge `e` at the cut, comes to `e` where another
    // cut holds it, with none between the two: a wall's section that leaves the corner a hair over the wall's
    // bottom edge and comes down to that edge where the other body ends. Cut at the corner too, the section between
    // the two would be a second edge beside `e`.
    let comes_down = |e: Edge<'_>, k: usize, budget: &mut Budget| {
        let side = if k == 0 { Side::A } else { Side::B };
        let foot = edge_foot(e, side, curve.point(t), reach, budget, stop)?;
        if foot.is_some_and(|f| f.owed.is_some() || f.distance <= reach) {
            return Ok::<bool, BooleanError>(false);
        }
        let next = [
            hits.iter()
                .filter(|h| h.0 < t)
                .max_by(|g, h| g.0.total_cmp(&h.0)),
            hits.iter()
                .filter(|h| h.0 > t)
                .min_by(|g, h| g.0.total_cmp(&h.0)),
        ];
        Ok(next
            .into_iter()
            .flatten()
            .any(|&(u, _)| own(curve.point(u), k, e.id())))
    };
    let mut asked: Vec<(usize, EdgeId)> = Vec::new();
    for (k, (face, on)) in faces.into_iter().zip(&p.on).enumerate() {
        let Some(v) = on.iter().find_map(|x| match *x {
            On::Vertex(v) => Some(v),
            On::Edge { .. } | On::Face { .. } => None,
        }) else {
            continue;
        };
        for u in face.loops().flat_map(scx_brep::Loop::uses) {
            let e = u.edge();
            if !e.ends().contains(&v) || asked.contains(&(k, e.id())) {
                continue;
            }
            asked.push((k, e.id()));
            // An edge with no curve (a pole's) says nothing of the crossing.
            let EdgeShape::Curve {
                curve: ec,
                interval,
            } = e.shape()
            else {
                return Ok(None);
            };
            let met = match curve.meetings(span, ec, *interval, reach, budget, stop) {
                Ok(m) if m.proved && m.owed.is_none() => m,
                Ok(m) if !loose && comes_down(e, k, budget)? => {
                    run = true;
                    if !m.proved {
                        owes.insert(Owed::PassedCorner);
                    }
                    owes.extend(m.owed);
                    m
                }
                Err(CurveError::Exhausted(e)) => return Err(BooleanError::of_budget(e)),
                Err(CurveError::Stopped) => return Err(BooleanError::Cancelled),
                Ok(_) | Err(_) => return Ok(None),
            };
            if !met.meets.iter().all(|m| match *m {
                Meeting::Point { t: [s, _], .. } => own(curve.point(s), k, e.id()),
                // a run beside the edge, up to the cut that holds its end
                Meeting::Overlap { over: [s, _], .. } => {
                    !s.contains_value(t, 0.0)
                        && [s.min(), s.max()]
                            .into_iter()
                            .any(|s| own(curve.point(s), k, e.id()))
                }
            }) {
                return Ok(None);
            }
        }
    }
    let passes = !asked.is_empty() && (run || off > reach + p.gap);
    Ok(passes.then_some(owes))
}

/// Whether `p` and `q` are both on one edge of one side (PF3458).
pub(crate) fn shares_edge(p: &Point, q: &Point) -> bool {
    p.on.iter().zip(&q.on).any(|(ps, qs)| {
        ps.iter().any(|a| {
            let On::Edge { edge, .. } = *a else {
                return false;
            };
            qs.iter()
                .any(|b| matches!(*b, On::Edge { edge: e, .. } if e == edge))
        })
    })
}

/// Where the mirror plane of two tori cuts a seam of one of their faces ([`mirrored_seams`]).
struct SeamCut {
    /// Whose seam: 0 or 1 of the pair.
    k: usize,
    /// The place, on the seam.
    p: Point3,
    /// The seam's end there and its place, where the cut is within the reach of it.
    end: Option<(VertexId, Point3)>,
}

/// Where two rounds of one size that mirror each other are cut in their mirror plane (row PF8508),
/// the places that plane cuts the seams of their faces at, in closed form: a seam is a circle about
/// the tube, both of whose uses are the face's.
///
/// Two rounds that only just cross stay within the resolution of each other for a tenth of a
/// millimetre about their line, so stage 2 reads a seam that runs there as lying on the other
/// face, with no point where the line crosses it. Uncut there, the line runs over the seam, and
/// the face's loop winds round it. A place is on both faces' surfaces, being on the one and in
/// the plane; whether the other face holds it is the caller's to read.
fn mirrored_seams(ops: Operands<'_>, of: &[Of<'_>; 2], reach: f64) -> Vec<SeamCut> {
    let [Surface::Torus(a), Surface::Torus(b)] = [of[0].face.surface(), of[1].face.surface()]
    else {
        return Vec::new();
    };
    let (oa, ob) = (a.frame().origin(), b.frame().origin());
    let Some(n) = (ob - oa).normalized() else {
        return Vec::new();
    };
    let n = n.as_vec();
    let half = 0.5 * (ob - oa).length();
    let mut out = Vec::new();
    for (k, o) in of.iter().enumerate() {
        let mut uses: Vec<EdgeId> = o
            .face
            .loops()
            .flat_map(|l| l.uses().map(|u| u.record().edge))
            .collect();
        uses.sort_unstable();
        let body = ops.of(o.side);
        for [e, _] in uses.array_windows::<2>().filter(|[a, b]| a == b) {
            let Some(edge) = body.edge(*e) else {
                continue;
            };
            let EdgeShape::Curve {
                curve: Curve::Circle(circle),
                interval,
            } = edge.shape()
            else {
                continue;
            };
            let c = circle.frame().origin();
            let (u, v) = (circle.point(0.0) - c, circle.point(0.5 * PI) - c);
            let (x, y) = (n.dot(u), n.dot(v));
            let (h, off) = (fmath::hypot(x, y), half - n.dot(c - oa));
            if !(h > 0.0 && off.abs() <= h) {
                continue;
            }
            let (mid, w) = (fmath::atan2(y, x), fmath::acos(off / h));
            // a root just before the seam's start is at that end
            let slack = reach / circle.radius().mm();
            let from = interval.min() - slack;
            let cuts: Vec<f64> = [mid - w, mid + w]
                .into_iter()
                .map(|t| t + ((from - t) / TAU).ceil() * TAU)
                .filter(|&t| t <= interval.max() + slack)
                .collect();
            for &t in &cuts {
                let p = circle.point(t);
                let end = edge.ends().into_iter().find_map(|v| {
                    let at = body.vertex(v)?.point();
                    (at.distance(p) <= reach).then_some((v, at))
                });
                out.push(SeamCut { k, p, end });
            }
        }
    }
    out
}

/// The merged point at the end `v` of a seam of the `k`th face of the pair, on the other face
/// ([`mirrored_seams`]); `None` where that face does not hold it.
fn vertex_end(
    of: &[Of<'_>; 2],
    k: usize,
    (v, place): (VertexId, Point3),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeEnd>, BooleanError> {
    let [oa, ob] = *of;
    let other = if k == 0 { ob } else { oa };
    if !near_face(other.face, other.side, place, reach, budget, stop)? {
        return Ok(None);
    }
    let foot = face_foot(other.face, other.side, place, budget, stop)?;
    let mut on: [Vec<On>; 2] = [Vec::new(), Vec::new()];
    let [first, second] = &mut on;
    let (own, across) = if k == 0 {
        (first, second)
    } else {
        (second, first)
    };
    own.push(On::Vertex(v));
    across.push(On::Face {
        face: other.face.id(),
        uv: foot.uv,
    });
    Ok(Some(EdgeEnd {
        point: Point {
            at: place,
            anchor: None,
            gap: foot.distance,
            on,
            tangent: false,
            banded: false,
            crossed: 0.0,
            inside: Vec::new(),
        },
        spans: Vec::new(),
        faces: [oa.face.id(), ob.face.id()],
    }))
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

/// The crossings of each edge with a face's surface that [`dip_crossings`] read, kept for the stage
/// ([`Asked`]): an edge bounds two faces, each a pair with that face, and the second pass asks all
/// again.
type Dips = BTreeMap<(Side, EdgeId, FaceId), Vec<Point3>>;

/// The share of the resolution [`surface_crossings`] reads at.
const FINE: f64 = 1.0 / 1024.0;

/// The most control points [`turns_with`] walks of a curve or a net, each paid for before: one with more
/// is left to the search.
const TURNING_POINTS: usize = 1 << 12;

/// Whether the edge curve `e` is a circle that turns with the wall `wall`, one revolved about an axis: its
/// centre on the axis and its plane square to it, so that no point of it crosses the wall deeper than
/// `within`.
///
/// Turned about the axis, the wall comes to lie on itself and such a circle on itself: it keeps one
/// distance from the wall all the way round, on every sheet the wall has. A curve whose points are all
/// within `d` of one that turns with the wall, and that comes to the wall anywhere, is within `2 d` of
/// that place's own turn all the way. So it runs along the wall or clear of it. The wall may stand off
/// the revolved one it is read as: `d` is that gap, proved from the net's own points and weights
/// ([`scx_surface::net_revolution_proved`]), and the curve's own together.
///
/// The halves of a domed rod are such a pair: one half's rim runs on along the other half's wall. With
/// the seam inside that half, the face's box is the whole turn and holds the rim, which the search for
/// crossings leaves undecided (row `PF11101`). Every other pair is that search's.
///
/// # Errors
///
/// [`BooleanError::Cancelled`] and [`BooleanError::Exhausted`].
// perf: a few products for a circle and a revolved definition. A net, and a NURBS edge, is walked a few
// times, a unit for 16 of its points paid before, up to [`TURNING_POINTS`]; the edge then in as many units as
// it has spans.
fn turns_with(
    e: &Curve,
    wall: &Surface,
    within: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let mut walk = |points: usize| -> Result<bool, BooleanError> {
        if points > TURNING_POINTS {
            return Ok(false);
        }
        stop.check()?;
        budget.charge(1 + points as u64 / 16)?;
        Ok(true)
    };
    match e {
        Curve::Circle(_) => {}
        Curve::Nurbs(c) if walk(c.points().len())? => {}
        _ => return Ok(false),
    }
    let (o, k, gap) = match wall {
        Surface::Procedural(p) => match p.definition() {
            scx_surface::Definition::Revolution(r) => (r.origin(), r.axis().as_vec(), 0.0),
            _ => return Ok(false),
        },
        Surface::Nurbs(n) if walk(n.points().points().len())? => {
            match scx_surface::net_revolution_proved(n) {
                Some(r) => (r.centre, r.axis, r.gap),
                None => return Ok(false),
            }
        }
        _ => return Ok(false),
    };
    let size = |q: Point3| (q - Point3::ORIGIN).length();
    let rounding =
        |c: Point3, r: f64| 16.0 * f64::EPSILON * (size(o) + size(c) + (c - o).length() + r);
    // what the gap leaves of the depth for the curve's own distance from the circle
    let left = 0.5 * within.mm() - gap;
    let on_axis = |q: Point3| o + k * (q - o).dot(k);
    match e {
        Curve::Circle(c) => {
            let (centre, normal, radius) =
                (c.frame().origin(), c.frame().z().as_vec(), c.radius().mm());
            let beside = (centre - on_axis(centre)).length();
            let lean = (normal - k).length().min((normal + k).length());
            Ok(beside + radius * lean + rounding(centre, radius) <= left)
        }
        Curve::Nurbs(c) => {
            let at = e.point(c.domain().min());
            let centre = on_axis(at);
            let out = at - centre;
            let radius = out.length();
            let own = left - rounding(centre, radius);
            let circle = Frame::new(centre, k, out).and_then(|f| {
                scx_curve::Circle::new(f, Length::from_mm(radius), scx_num::frame::Sense::Forward)
                    .ok()
            });
            let (Some(circle), Some(own)) = (circle, Accuracy::new(Length::from_mm(own))) else {
                return Ok(false);
            };
            match scx_surface::certificate::on_circle(c, &circle, own, budget, stop) {
                Ok(proof) => Ok(matches!(
                    proof,
                    scx_surface::certificate::Proof::Proved { .. }
                )),
                Err(SurfaceError::Exhausted(x)) => Err(BooleanError::of_budget(x)),
                Err(SurfaceError::Stopped) => Err(BooleanError::Cancelled),
                Err(_) => Ok(false),
            }
        }
        _ => Ok(false),
    }
}

/// Where the edge `ed` of `side` crosses the surface of the face `other` at the rounding's
/// resolution: where its `dips` are, for [`dip_crossings`], or every place, for [`crossing_runs`].
fn surface_crossings(
    ops: Operands<'_>,
    ix: &Index,
    (side, ed): (Side, Edge<'_>),
    other: Face<'_>,
    dips: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Point3>, BooleanError> {
    let edge = ed.id();
    // The rounding's resolution: a dip deeper than it has two crossings apart.
    let Some(fine) = Resolution::new(ops.a.resolution().zone() * FINE) else {
        return Ok(Vec::new());
    };
    let zone = ops.a.resolution().zone().mm();
    let EdgeShape::Curve { curve: e, interval } = ed.shape() else {
        return Ok(Vec::new());
    };
    let Some(uv) = other.uv_box() else {
        return Ok(Vec::new());
    };
    budget.charge(1)?;
    if turns_with(e, other.surface(), fine.zone(), budget, stop)? {
        return Ok(Vec::new());
    }
    let turns = scx_surface::Turns::of(other.surface(), &uv)
        .map_err(|x| crate::given::of_edge_face(x, side, edge, e, other.id()))?;
    let uv = *turns.window();
    // The other face as stage 2 reads it: a procedural face no closed form takes
    // against this edge through its net, the resolution widened by the net's
    // bound (PF3573: a line touching a bent sweep's spindle wall at its end).
    let (surface, res) = if scx_surface::reads_exactly_along(e, interval, other.surface(), fine) {
        (Cow::Borrowed(other.surface()), fine)
    } else {
        let (s, gap) = read_as(other.surface(), &uv, zone, ix.proofs, budget, stop)
            .map_err(|x| crate::given::of_edge_face(x, side, edge, e, other.id()))?;
        // Never `None`, so `fine` is never taken: `fine` is a resolution (finite,
        // above 0) and the gap is 0 or a net's bound within `zone` (`read_as`),
        // so the sum is finite and above 0. Not a fallback.
        let res = Resolution::new(fine.zone() + Length::from_mm(gap)).unwrap_or(fine);
        (s, res)
    };
    let hits = scx_surface::intersect_curve(e, interval, &surface, &uv, res, budget, stop)
        .map_err(|x| crate::given::of_edge_face(x, side, edge, e, other.id()))?;
    // A run from a touch at the edge's end that is no deeper than this resolution is no dip: stage 2 has
    // placed what of it is a place of its own (PF9899).
    let hits = if dips {
        crate::returning::past_touch(e, interval, &surface, hits, res, budget, stop)?
    } else {
        hits
    };
    Ok(turns
        .hits(hits, res, |_| 0)
        .map_err(|x| crate::given::of_edge_face(x, side, edge, e, other.id()))?
        .into_iter()
        .filter_map(|h| match h {
            scx_surface::TurnedHit::Point {
                point,
                contact: scx_surface::Contact::Crossing,
                ..
            } => Some(point),
            _ => None,
        })
        .collect())
}

/// Whether the edge `ed` can have no dip at the merged point `i` whose far crossing is on the
/// section `on_curve` (row PF7136), told without looking for its crossings.
///
/// The crossing of a dip is joined to its point by a stretch of the edge that is all within the
/// reach and the point's gap of the other face ([`edge_end`]). Where the section keeps farther than
/// `r` and the reach from the point, a crossing on it is farther than `r` from the point, and the
/// stretch runs through every place of the edge that is reached from the point inside the ball of
/// radius `r`. With one such place farther from the other face than the stretch may be, there is no
/// such dip.
///
/// Four spindles through one point, their seams 30 degrees off it: each section of two of them is
/// in pieces that meet at a seam, and the piece that starts 2 mm from the point was asked for the
/// dips of the valleys that end there, some 1e6 units an edge. Such a valley leaves the other
/// spindle's wall within a hundredth of a millimetre.
// perf: a foot on the section and one on the surface a try, at most `HALVINGS` of them.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn dip_ends_before(
    ops: Operands<'_>,
    ix: &Index,
    points: [&[Point]; 2],
    i: usize,
    (mine, ed): (Of<'_>, Edge<'_>),
    other: Of<'_>,
    on_curve: &Cuts<'_>,
    reach: f64,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    /// The first place tried is the edge's length halved so often but once, each next one twice as
    /// far: the first that is off the face is still by it, where its foot is found at once. An
    /// edge's far end may lie on the other's axis, as a valley of three spindles 60 degrees apart
    /// does, all the way round as far from its wall.
    const HALVINGS: i32 = 12;
    let (EdgeShape::Curve { curve, interval }, Some(q)) = (ed.shape(), merged(points, i)) else {
        return Ok(false);
    };
    // The reach a stretch of the edge is judged at is the edge's own ([`Rim::near_by`]).
    let own = (ix.rims.get(usize::from(mine.side == Side::B)))
        .and_then(|r| r.get(&mine.face.id()))
        .and_then(|rim| rim.edges.iter().find(|(e, _)| *e == ed.id()))
        .map(|&(_, a)| ops.coincidence(a, acc));
    let Some(own) = own else {
        return Ok(false);
    };
    let within = own.max(reach) + q.gap;
    let ends = [interval.min(), interval.max()];
    // A closed edge leaves the point both ways.
    for (t, _) in (ix.along(mine.side, ed, interval).into_iter()).filter(|&(_, j)| j == i) {
        for end in ends.into_iter().filter(|&e| e != t) {
            let mut leaves = false;
            for k in (0..HALVINGS).rev() {
                let to = t + (end - t) * fmath::powi(0.5, k);
                let at = curve.point(to);
                // An arc's middle may stand a little farther from the point than its end.
                let r = 1.01 * at.distance(q.at);
                // The section by the point this near is as near for every place farther on.
                if on_curve.at(q.at, r + reach).is_some() {
                    break;
                }
                if curve.stays_within(t, to, q.at, r)
                    && surface_foot(other.face, other.side, at, budget, stop)?.2 > within
                {
                    leaves = true;
                    break;
                }
            }
            if !leaves {
                return Ok(false);
            }
        }
    }
    Ok(true)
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
///
/// An edge's crossings with the other face's surface depend on neither the section nor the point,
/// so `read` keeps them.
// perf: one curve-surface intersection per edge and other face asked for, whatever the count of
// pairs, passes and sections beside its point (row PF7135: a star of four spindles asked again for each of them).
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn dip_crossings(
    ops: Operands<'_>,
    ix: &Index,
    points: [&[Point]; 2],
    near: &[usize],
    of: &[Of<'_>; 2],
    on_curve: &Cuts<'_>,
    (reach, lying, closed): (f64, Option<&[Span]>, bool),
    read: &mut Dips,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, EdgeEnd)>, BooleanError> {
    let mut out: Vec<(f64, EdgeEnd)> = Vec::new();
    for &i in near {
        let Some(q) = merged(points, i).filter(|q| q.tangent) else {
            continue;
        };
        let within = reach + q.gap;
        for (side, on) in Side::BOTH.into_iter().zip(&q.on) {
            let [oa, ob] = *of;
            let (mine, other) = if side == Side::A { (oa, ob) } else { (ob, oa) };
            let mut edges: Vec<EdgeId> = through(mine, on).into_iter().map(|(e, _)| e).collect();
            if closed {
                edges.extend(closed_rims(mine, on));
            }
            for edge in edges {
                let Some(ed) = ops.of(side).edge(edge) else {
                    continue;
                };
                // With `lying` (an open section, PF3083), only an edge that ends at the point,
                // where stage 2 read its touch at that end, and that stage 2 read lying on the
                // other face nowhere (no span of it there): a touch inside an edge is a dip,
                // the section's own crossings there are its points, and a lying edge stays on
                // the face, no crossing to place.
                if let Some(spans) = lying {
                    let ends_here = on
                        .iter()
                        .any(|o| matches!(*o, On::Vertex(v) if ed.ends().contains(&v)));
                    let lies = spans
                        .iter()
                        .any(|s| s.side == side && s.edge == edge && s.face == other.face.id());
                    if !ends_here || lies {
                        continue;
                    }
                    let asked = read.contains_key(&(side, edge, other.face.id()));
                    if !asked
                        && dip_ends_before(
                            ops,
                            ix,
                            points,
                            i,
                            (mine, ed),
                            other,
                            on_curve,
                            reach,
                            acc,
                            budget,
                            stop,
                        )?
                    {
                        continue;
                    }
                }
                let crossings = match read.entry((side, edge, other.face.id())) {
                    Entry::Occupied(known) => known.into_mut(),
                    Entry::Vacant(slot) => slot.insert(surface_crossings(
                        ops,
                        ix,
                        (side, ed),
                        other.face,
                        true,
                        budget,
                        stop,
                    )?),
                };
                for &p in crossings.iter() {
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
    if matches!(c.curve, Curve::Line(_)) {
        return mouth_line_ends(ops, of, c, on_curve, reach, budget, stop);
    }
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
                        banded: false,
                        crossed: 0.0,
                        inside: Vec::new(),
                    },
                    spans: Vec::new(),
                },
            ));
        }
    }
    Ok(out)
}

/// The points where the boundary edges of either face of an opened pair cross one of its
/// mouth's lines `c` inside the line's span (PF3529), each with the line's parameter: a new
/// merged point on the edge at its crossing and on the other face at its foot there, as
/// [`mouth_ends`] makes them on a circle.
///
/// A mouth's line ([`crate::mouth`]) runs the length of the pair's crevice, and stage 2 cuts
/// it only where the faces' rims meet it at its ends. A hole in a face along the crevice (a
/// bar across two touching pins, its section arcs crossing the touch line) has rim edges
/// crossing the line inside its span, where no merged point lies, so the line ran across the
/// hole uncut: its pieces crossed the hole's rim with no vertex, and where a cylinder's seam
/// lies on the touch line the hole joined the face's outer cycle and was traced as a hole no
/// piece holds (`Defect(Trace)`). Each edge is crossed with the plane through the line and
/// the face's normal there, in closed form for an analytic edge, and a crossing is kept only
/// where it lies within the reach and the line's stand-off of the line, at a parameter
/// inside its span, and no cut there is held already (the line's ends).
///
/// perf: one curve-plane intersection per boundary edge of the two faces, per line of an
/// opened mouth (two lines per opened pair).
fn mouth_line_ends(
    ops: Operands<'_>,
    of: &[Of<'_>; 2],
    c: &IntersectionCurve,
    on_curve: &Cuts<'_>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, EdgeEnd)>, BooleanError> {
    let mut out: Vec<(f64, EdgeEnd)> = Vec::new();
    let (t0, t1) = (c.span.min(), c.span.max());
    let (p0, p1) = (c.curve.point(t0), c.curve.point(t1));
    let Some(dir) = (p1 - p0).normalized() else {
        return Ok(out);
    };
    let length = p0.distance(p1);
    let within = reach + c.near.mm();
    let Some(fine) = Resolution::new(ops.a.resolution().zone() * (1.0 / 1024.0)) else {
        return Ok(out);
    };
    let [oa, ob] = *of;
    for (mine, other) in [(oa, ob), (ob, oa)] {
        let side = mine.side;
        let k = usize::from(side == Side::B);
        // The plane through the line and the face's normal at the line's middle.
        let mid = c.curve.point(c.span.mid());
        let foot = face_foot(mine.face, side, mid, budget, stop)?;
        let Some(n) = mine
            .face
            .surface()
            .normal(foot.uv, [Approach::Above; 2])
            .map(scx_num::vector3d::UnitVec3::as_vec)
        else {
            continue;
        };
        let Some(frame) = Frame::new(p0, dir.as_vec().cross(n), dir.as_vec()) else {
            continue;
        };
        let flat = Surface::Plane(scx_surface::Plane::new(frame));
        let w = 2.0 * within;
        let Some(uv) = Extent2d::from_bounds(-w, -w, length + w, w) else {
            continue;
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
            let hits =
                scx_surface::intersect_curve(curve, interval, &flat, &uv, fine, budget, stop)
                    .map_err(|x| crate::given::of_edge_face(x, side, e, curve, other.face.id()))?;
            for h in hits {
                let scx_surface::CurveSurfaceHit::Point {
                    t: te, point: p, ..
                } = h
                else {
                    continue;
                };
                // Inside the span, past the reach of either end (the ends are cut already).
                if p.distance(p0) <= within
                    || p.distance(p1) <= within
                    || out.iter().any(|(_, x)| x.point.at.distance(p) <= within)
                {
                    continue;
                }
                let Some(t) = on_curve.at(p, within) else {
                    continue;
                };
                if t <= t0 || t >= t1 {
                    continue;
                }
                let at = face_foot(other.face, other.side, p, budget, stop)?;
                let mut on: [Vec<On>; 2] = [Vec::new(), Vec::new()];
                if let Some(slot) = on.get_mut(k) {
                    slot.push(On::Edge { edge: e, t: te });
                }
                if let Some(slot) = on.get_mut(1 - k) {
                    slot.push(On::Face {
                        face: other.face.id(),
                        uv: at.uv,
                    });
                }
                let gap = at.distance.max(c.curve.point(t).distance(p));
                out.push((
                    t,
                    EdgeEnd {
                        faces: if side == Side::A {
                            [mine.face.id(), other.face.id()]
                        } else {
                            [other.face.id(), mine.face.id()]
                        },
                        point: Point {
                            at: p,
                            anchor: None,
                            gap,
                            on,
                            tangent: false,
                            banded: false,
                            crossed: 0.0,
                            inside: Vec::new(),
                        },
                        spans: Vec::new(),
                    },
                ));
            }
        }
    }
    Ok(out)
}

/// A rim edge's crossing of a plane band's band-end line ([`plane_rulings`]).
#[derive(Debug, Clone, Copy)]
struct RimCrossing {
    /// The crossing.
    at: Point3,
    /// The rim's side.
    side: Side,
    /// The rim edge.
    edge: EdgeId,
    /// Its parameter there.
    t: f64,
}

/// Where the rims of two plane faces cross `c`, a band-end line of the band about their
/// shallow crossing (PF3261, PF3262): each rim edge against the plane through the line square
/// to its face, in closed form (the line stands within its `near` of each face, so the
/// crossing is the rim's point under the line).
///
/// # Errors
///
/// The crossing's own, as [`BooleanError::of_surface`] reads them.
fn plane_rulings(
    faces: [Face<'_>; 2],
    c: &IntersectionCurve,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<RimCrossing>, BooleanError> {
    let Curve::Line(line) = &c.curve else {
        return Ok(Vec::new());
    };
    let (o, d) = (line.origin(), line.direction());
    let mut out = Vec::new();
    for (face, side) in faces.into_iter().zip([Side::A, Side::B]) {
        let Surface::Plane(k) = face.surface() else {
            continue;
        };
        let Some(z) = d.cross(*k.frame().z()).normalized() else {
            continue;
        };
        let Some(frame) = Frame::new(o, *z, d) else {
            continue;
        };
        let cut = Surface::Plane(scx_surface::Plane::new(frame));
        // The cutting plane over the face's reach: its box's size about the line's origin.
        let Some(x) = face.bounding_box() else {
            continue;
        };
        let size = (x.max() - x.min()).length() + (x.mid() - o).length();
        let Some(ce) = Extent2d::from_bounds(-size, -size, size, size) else {
            continue;
        };
        for u in face.uses() {
            let ed = u.edge();
            let EdgeShape::Curve { curve, interval } = ed.shape() else {
                continue;
            };
            let hits = scx_surface::intersect_curve(curve, interval, &cut, &ce, res, budget, stop)
                .map_err(|e| {
                    BooleanError::of_surface(
                        e,
                        side.operand(),
                        face.id(),
                        crate::error::NurbsSite::EdgeSurface,
                    )
                })?;
            out.extend(hits.iter().filter_map(|h| match *h {
                scx_surface::CurveSurfaceHit::Point { point, t, .. } => Some(RimCrossing {
                    at: point,
                    side,
                    edge: ed.id(),
                    t,
                }),
                scx_surface::CurveSurfaceHit::Overlap { .. } => None,
            }));
        }
    }
    Ok(out)
}

/// Where an edge of either plane face of the pair, lying within the coincidence of the other
/// face (a stage-2 span of `spans`), crosses `c`, the pair's crossing line: the edge over the
/// span against the plane through the line square to the edge's own face, in closed form (as
/// [`plane_rulings`] places a band's rims: the edge crosses that plane steeply, where it
/// meets the line in its face's plane), so the point is the edge's, on the line to the edge's
/// accuracy. Nothing for a pair that is not two planes.
///
/// Only a crossing where the line passes through a gap of the edge's face is one: of two
/// crossings next along the line on one face's edges, farther apart than twice `reach`, the
/// line between them off that face (their middle outside it: a hole, or a notch in the outer
/// loop of a face with holes; a face of one loop is left as before). Where the line
/// between them runs on the face, the two are where it leaves the face, its open ends, which
/// [`edge_end`] places from `judge`'s pieces as before (a cap's rim lying on a plate across
/// the line: placed here too, the ends stood beside those, two points at one place).
///
/// perf: one closed-form curve-plane crossing per stage-2 span of the pair's edges on the
/// other face, and one face foot per two crossings next along the line, only for a plane
/// pair's crossing line. A crossing placed is a point made, so the stage runs its seeded
/// second pass (as for any open end, PF1124): a cap tilted 3e-4 over a holed plate's
/// difference 8.54M to 20.69M instructions, a cap tilted 1e-4 over a hole inside its rim
/// 22.04M to 35.95M (pin 2.52G, 603M; cap-band-14).
///
/// # Errors
///
/// The crossing's own, as [`BooleanError::of_surface`] reads them.
fn lying_crossings(
    of: &[Of<'_>; 2],
    c: &IntersectionCurve,
    spans: &[Span],
    res: Resolution,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Point3>, BooleanError> {
    let Curve::Line(line) = &c.curve else {
        return Ok(Vec::new());
    };
    let (o, d) = (line.origin(), line.direction());
    let mut out = Vec::new();
    for (k, mine) in of.iter().enumerate() {
        let Some(other) = of.get(1 - k) else {
            continue;
        };
        let (Surface::Plane(own), Surface::Plane(_)) = (mine.face.surface(), other.face.surface())
        else {
            return Ok(Vec::new());
        };
        // a gap the line can pass through is a hole: a face of one loop has none
        if mine.face.loops().len() < 2 {
            continue;
        }
        let lying: Vec<&Span> = spans
            .iter()
            .filter(|s| s.side == mine.side && s.face == other.face.id())
            .filter(|s| mine.face.uses().any(|u| u.edge().id() == s.edge))
            .collect();
        if lying.is_empty() {
            continue;
        }
        let Some(z) = d.cross(*own.frame().z()).normalized() else {
            continue;
        };
        let Some(frame) = Frame::new(o, *z, d) else {
            continue;
        };
        let cut = Surface::Plane(scx_surface::Plane::new(frame));
        let Some(x) = mine.face.bounding_box() else {
            continue;
        };
        let size = (x.max() - x.min()).length() + (x.mid() - o).length();
        let Some(ce) = Extent2d::from_bounds(-size, -size, size, size) else {
            continue;
        };
        let mut hits_here: Vec<Point3> = Vec::new();
        for s in lying {
            let Some(ed) = mine.face.uses().map(Use::edge).find(|e| e.id() == s.edge) else {
                continue;
            };
            let EdgeShape::Curve { curve, .. } = ed.shape() else {
                continue;
            };
            let hits = scx_surface::intersect_curve(curve, &s.t, &cut, &ce, res, budget, stop)
                .map_err(|e| {
                    BooleanError::of_surface(
                        e,
                        mine.side.operand(),
                        mine.face.id(),
                        crate::error::NurbsSite::EdgeSurface,
                    )
                })?;
            hits_here.extend(hits.iter().filter_map(|h| match h {
                scx_surface::CurveSurfaceHit::Point { point, .. } => Some(*point),
                scx_surface::CurveSurfaceHit::Overlap { .. } => None,
            }));
        }
        hits_here.sort_by(|p, q| (*p - o).dot(d).total_cmp(&(*q - o).dot(d)));
        let mut keep = vec![false; hits_here.len()];
        for (i, w) in hits_here.windows(2).enumerate() {
            let &[p, q] = w else {
                continue;
            };
            let mid = p + (q - p) * 0.5;
            if p.distance(q) > 2.0 * reach
                && face_foot(mine.face, mine.side, mid, budget, stop)?.side == Some(UvSide::Outside)
            {
                for k in [i, i + 1] {
                    if let Some(x) = keep.get_mut(k) {
                        *x = true;
                    }
                }
            }
        }
        out.extend(
            hits_here
                .into_iter()
                .zip(keep)
                .filter(|(_, k)| *k)
                .map(|(p, _)| p),
        );
    }
    Ok(out)
}

/// Whether the line from `ends[0]` to `ends[1]` runs inside both faces of `of` beyond the
/// lying holes' crossings `holes` (as [`lying_crossings`] gives them): read at the middle of
/// the stretch from each end to its nearest crossing strictly between the ends (farther than
/// `reach` from both), `ends[0]`'s stretch first. `None` where no crossing lies between them.
///
/// perf: up to two face feet on each face.
fn beyond_holes(
    of: &[Of<'_>; 2],
    ends: [Point3; 2],
    holes: &[Point3],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[bool; 2]>, BooleanError> {
    let [e0, e1] = ends;
    let dir = e1 - e0;
    let len2 = dir.dot(dir);
    let (lo, hi) = holes
        .iter()
        .filter(|&&h| h.distance(e0) > reach && h.distance(e1) > reach)
        .map(|&h| (h - e0).dot(dir) / len2)
        .filter(|&u| u > 0.0 && u < 1.0)
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), u| {
            (lo.min(u), hi.max(u))
        });
    if lo > hi {
        return Ok(None);
    }
    let mut on = [false; 2];
    for (slot, u) in on.iter_mut().zip([0.5 * lo, 0.5 * (hi + 1.0)]) {
        let p = e0 + dir * u;
        let mut inside = true;
        for o in of {
            if inside {
                inside = face_foot(o.face, o.side, p, budget, stop)?.side == Some(UvSide::Inside);
            }
        }
        *slot = inside;
    }
    Ok(Some(on))
}

/// Whether `c` is a band's ruling (PF670): a line the closed form placed off both walls,
/// beside the band's coincident piece of two cylinders.
fn is_ruling(c: &IntersectionCurve) -> bool {
    matches!(c.curve, Curve::Line(_)) && c.near > Length::ZERO
}

/// The open end `end` of the kept piece of `curve` over `t`, brought back onto both faces: where
/// the end stands outside a face (farther than coincidence from it, [`Place::Outside`]), the
/// last place, by bisection from `judge`'s last sample before the end, that is not outside it
/// (PF2858), walking back over `judge`'s samples to the first that is not outside. `end`
/// itself where it is outside neither face, or where no sample is.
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
    // `judge`'s samples before the end (as [`ends_beside`] reads them), back from it.
    let n = 1_u32 << REFINE;
    let step = t.length() / f64::from(n);
    let back = if end > t.mid() { -step } else { step };
    let mut at = end;
    let [a, b] = *of;
    for o in [a, b] {
        let outside = |x: f64, budget: &mut Budget| -> Result<bool, BooleanError> {
            Ok(matches!(
                place(ops, ix, o, curve.point(x), acc, Want::First, budget, stop)?,
                Place::Outside
            ))
        };
        if !outside(at, budget)? {
            continue;
        }
        // The first sample back from the end that is not outside, and the one after it: a
        // boundary edge leaning far across the iso lines leaves the box loose by more than
        // one sample (linejoin review 3: touching pins tilted 0.5 rad through a block's
        // face, the mouth line's box end 0.044 past the face's ellipse rim, a sample 0.025).
        // perf: one place per sample walked past, only where the last sample is outside.
        let (start, mut after, mut found) = (at, at, None);
        for k in 1..=n {
            let x = start + back * f64::from(k);
            if !t.contains_value(x, 0.0) {
                break;
            }
            if !outside(x, budget)? {
                found = Some(x);
                break;
            }
            after = x;
        }
        let Some(from) = found else {
            continue;
        };
        at = last(from, after, |x| Ok::<_, BooleanError>(!outside(x, budget)?))?;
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

/// A piece of a curve: the curve, its parameters over the piece and its recorded accuracy.
pub(crate) type Run<'c> = (&'c Curve, &'c Extent1d, Option<Accuracy>);

/// Whether two pieces between the same two `ends` (each a point and its gap) are proved one
/// place: every point of each within their coincidence of the other, or of an end within that
/// and its gap. Both ways ([`Curve::proved_together`]): an arc shorter than the balls at its
/// ends lies in them whole, so it is near the rest of its own circle too, which runs between
/// the same two ends and is nowhere near it.
pub(crate) fn one_run(
    ops: Operands<'_>,
    [(p, over_p, acc_p), (q, over_q, acc_q)]: [Run<'_>; 2],
    ends: &[(Point3, f64)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CurveError> {
    let reach = ops.coincidence(acc_p, acc_q);
    let balls: Vec<(Point3, f64)> = ends.iter().map(|&(at, gap)| (at, reach + gap)).collect();
    p.proved_together(over_p, q, over_q, reach, &balls, budget, stop)
}

/// Takes out of `stretches` (the pieces of edges that stand for a section along them,
/// [`stretch`], [`crossing_runs`]) each that dangles at a corner beside a crossing (PF7023):
/// - an end of it is inside the face it lies on, or on the face's own seam, at a point no section of the
///   face, no piece `lying` on it and no other stretch ends at, so it closes no cut there; and
/// - one of its edge's own walls is proved to pass that face beside that end
///   ([`passes_beside`](crate::contact::passes_beside)): the wall crosses the face more than the
///   coincidence away and leaves it on the other side, so the edge is close to the face only because
///   the section is near, and the section stands for the meeting. Or the edge itself crosses the face at
///   the other end, no wall's section comes to that end, and the stretch is short against the walls' bends
///   ([`beside_a_crossing`](crate::contact::beside_a_crossing)): stage 2 has read the crossing there.
///
/// Kept, a union held such a piece as an edge of four faces (`Defect(Build)`: a disc's arc from its
/// corner, 5e-6 under a leaning face, to where it crosses that face 5e-4 on, the disc's chord
/// leaving the corner above the face). A dangling piece of a wall that touches the face along its edge (a rod's
/// seam under a block's top, the wall between them thinner than the resolution) is a pinch and
/// stays: the wall turns back there. A wedge's tip has a stretch on each of its edges, which
/// meet at it: both stay (PF3718). A piece stage 2 read as lying is a contact of its own and is never
/// taken out.
// perf: nothing without a stretch; else, per round, a pass over the sections and the pieces for
// each stretch's two ends, two closed-form feet per wall of one that dangles, and a round more only
// where one was taken out.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn drop_loose(
    ops: Operands<'_>,
    touched: &Touched,
    readings: &mut Readings,
    sections: &[Section],
    lying: &[Lying],
    stretches: &mut Vec<Lying>,
    points: [&[Point]; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let key = |l: &Lying| (l.side, l.edge, l.face, l.ends);
    loop {
        // The place where a stretch dangles, if it does, and its other end.
        let loose = |l: &Lying| {
            let k = usize::from(l.side == Side::A);
            let [low, high] = l.ends;
            [[low, high], [high, low]]
                .into_iter()
                .find_map(|[i, other]| {
                    let p = merged(points, i)?;
                    let inside = p.on.get(k)?.iter().all(|x| match *x {
                        On::Face { .. } => true,
                        On::Edge { edge, .. } => {
                            let ed = ops.of(l.side.other()).edge(edge);
                            ed.and_then(rim_touch::seam_of) == Some(l.face)
                        }
                        On::Vertex(_) => false,
                    });
                    let met = sections.iter().any(|s| {
                        s.faces.get(k) == Some(&l.face) && s.ends.is_some_and(|e| e.contains(&i))
                    }) || lying.iter().chain(stretches.iter()).any(|m| {
                        (m.side, m.face) == (l.side, l.face)
                            && m.ends.contains(&i)
                            && key(m) != key(l)
                    });
                    (inside && !met).then_some((p.at, other))
                })
        };
        let dangling: Vec<Option<(Point3, usize)>> = stretches.iter().map(loose).collect();
        let mut keep = Vec::with_capacity(dangling.len());
        for (l, at) in stretches.iter().zip(dangling) {
            keep.push(match at {
                Some((at, other)) => {
                    let crosses = merged(points, other)
                        .filter(|q| crosses_there(l, q))
                        .map(|q| q.at);
                    !wall_passes(ops, touched, readings, l, (at, crosses), budget, stop)?
                }
                None => true,
            });
        }
        if keep.iter().all(|k| *k) {
            return Ok(());
        }
        let mut keep = keep.into_iter();
        stretches.retain(|_| keep.next().unwrap_or(true));
    }
}

/// Whether the edge of `l` crosses the face it lies on at `q`, inside both.
fn crosses_there(l: &Lying, q: &Point) -> bool {
    let k = usize::from(l.side == Side::B);
    let has = |k: usize, is: &dyn Fn(&On) -> bool| q.on.get(k).is_some_and(|on| on.iter().any(is));
    !q.tangent
        && has(
            k,
            &|o| matches!(*o, On::Edge { edge, .. } if edge == l.edge),
        )
        && has(
            1 - k,
            &|o| matches!(*o, On::Face { face, .. } if face == l.face),
        )
}

/// Whether a wall of the edge of `l` is proved to pass the face it lies on beside `at`, a point
/// of the edge ([`passes_beside`](crate::contact::passes_beside)), or, where the edge `crosses` the
/// face at the piece's other end, every wall to be near it only beside that crossing
/// ([`beside_a_crossing`](crate::contact::beside_a_crossing)).
fn wall_passes(
    ops: Operands<'_>,
    touched: &Touched,
    readings: &mut Readings,
    l: &Lying,
    (at, crosses): (Point3, Option<Point3>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (Some(ed), Some(face)) = (
        ops.of(l.side).edge(l.edge),
        ops.of(l.side.other()).face(l.face),
    ) else {
        return Ok(false);
    };
    let mut surface = |side: Side, f: Face<'_>| -> Result<(Surface, f64), BooleanError> {
        Ok(readings.of(ops, side, f, budget, stop)?.map_or_else(
            || (f.surface().clone(), 0.0),
            |r| (r.surface().clone(), r.gap),
        ))
    };
    let (other, gap) = surface(l.side.other(), face)?;
    let mut walls = Vec::new();
    for f in ed.fins().filter_map(|x| ops.of(l.side).face(x.face)) {
        walls.push(surface(l.side, f)?);
    }
    let Some(parts) = touched.parts(l.side.other(), l.face) else {
        return Ok(false);
    };
    // The reach the piece was read within ([`lying`]).
    let face_acc =
        crate::contact::face_accuracy_by_place(ops, parts, l.side.other(), l.edge, budget, stop)?
            .widest();
    let reach = ops.coincidence(recorded(ed.accuracy()), face_acc);
    let passes = walls.iter().any(|(w, own)| {
        crate::contact::passes_beside(w, &other, at, (reach, gap + own), budget, stop)
    });
    Ok(passes
        || crosses.is_some_and(|q| {
            !walls.is_empty()
                && walls.iter().all(|(w, own)| {
                    let reads = (reach, gap + own);
                    crate::contact::beside_a_crossing(w, &other, (at, q), reads, budget, stop)
                })
        }))
}

/// The indices in `lying` of an opened mouth's closing arcs beside a lying twin: a piece inside
/// the face (no `along`) of an edge bounding a face opened with the face it lies on, beside
/// another piece of the same operand on that face, of an edge bounding no face opened with it,
/// between the same two merged points and proved one place with it over the two pieces
/// ([`one_run`]). The twin closes the mouth on that face; the arc is no cut of its own.
// perf: one table of the lying pieces, and two curve proofs per closing arc and twin on its
// ends; nothing where no pair was opened.
fn closing_twins(
    ops: Operands<'_>,
    lying: &[Lying],
    opened: &BTreeSet<[FaceId; 2]>,
    points: [&[Point]; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<usize>, BooleanError> {
    let mut out = BTreeSet::new();
    if opened.is_empty() {
        return Ok(out);
    }
    let opens = |side: Side, edge: EdgeId, face: FaceId| {
        ops.of(side).edge(edge).is_some_and(|ed| {
            ed.fins().any(|f| {
                let pair = if side == Side::A {
                    [f.face, face]
                } else {
                    [face, f.face]
                };
                opened.contains(&pair)
            })
        })
    };
    let ends_of = |x: &Lying| {
        let [a, b] = x.ends;
        [a.min(b), a.max(b)]
    };
    let mut inside: BTreeMap<(Side, FaceId, [usize; 2]), Vec<&Lying>> = BTreeMap::new();
    for l in lying.iter().filter(|l| l.along.is_none()) {
        inside
            .entry((l.side, l.face, ends_of(l)))
            .or_default()
            .push(l);
    }
    for (i, l) in lying.iter().enumerate() {
        if l.along.is_some() {
            continue;
        }
        let beside = inside.get(&(l.side, l.face, ends_of(l)));
        if beside.is_none_or(|b| b.len() < 2) || !opens(l.side, l.edge, l.face) {
            continue;
        }
        let Some(el) = ops.of(l.side).edge(l.edge) else {
            continue;
        };
        let EdgeShape::Curve { curve: cl, .. } = el.shape() else {
            continue;
        };
        let ends: Vec<(Point3, f64)> = l
            .ends
            .iter()
            .filter_map(|&j| merged(points, j))
            .map(|q| (q.at, q.gap))
            .collect();
        for m in beside.into_iter().flatten() {
            if m.edge == l.edge || opens(m.side, m.edge, m.face) {
                continue;
            }
            let Some(em) = ops.of(m.side).edge(m.edge) else {
                continue;
            };
            let EdgeShape::Curve { curve: cm, .. } = em.shape() else {
                continue;
            };
            let near = one_run(
                ops,
                [
                    (cl, &l.t, recorded(el.accuracy())),
                    (cm, &m.t, recorded(em.accuracy())),
                ],
                &ends,
                budget,
                stop,
            )
            .map_err(|e| curve_failed(e, l.edge, l.side))?;
            if near {
                out.insert(i);
                break;
            }
        }
    }
    Ok(out)
}

/// The edges of `side` other than `skip` that stage 2 proved lying on `face` (`ix.lain`) and
/// that `p` is on, each within its coincidence by a certified foot inside a lain stretch
/// ([`edge_foot`]): an [`On::Edge`] at the foot for each, with the farthest foot's distance,
/// and the edges whose foot owes `NurbsEdgeFoot`, as [`rim_edges`].
// perf: one foot per edge lying on that face, per open end.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn lain_edges(
    ops: Operands<'_>,
    ix: &Index,
    (side, skip): (Side, EdgeId),
    face: FaceId,
    p: Point3,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<On>, f64, Vec<EdgeId>), BooleanError> {
    let (mut on, mut gap, mut owed) = (Vec::new(), 0.0_f64, Vec::new());
    for (&(s, edge, f), extents) in &ix.lain {
        if s != side || f != face || edge == skip {
            continue;
        }
        let Some(ed) = ops.of(side).edge(edge) else {
            continue;
        };
        let EdgeShape::Curve { curve, .. } = ed.shape() else {
            continue;
        };
        let reach = ops.coincidence(recorded(ed.accuracy()), acc);
        let Some(foot) =
            edge_foot(ed, side, p, reach, budget, stop)?.filter(|x| x.distance <= reach)
        else {
            continue;
        };
        // Stage 2 may read a closed curve's stretch a period away (`lying`).
        let period = curve.domain().period();
        let turns = if period.is_some() {
            -PERIODS..=PERIODS
        } else {
            0..=0
        };
        let lain = turns.into_iter().any(|n| {
            let t = foot.t + f64::from(n) * period.unwrap_or(0.0);
            extents.iter().any(|(x, _)| x.contains_value(t, 0.0))
        });
        if !lain {
            continue;
        }
        if foot.owed.is_some() {
            owed.push(edge);
        }
        gap = gap.max(foot.distance);
        on.push(On::Edge { edge, t: foot.t });
    }
    Ok((on, gap, owed))
}

/// A kept piece's open end `p` on a boundary edge `E` of one face, beside the merged point
/// `q` next to its foot on `E` (PF3942): `E` crosses the other face's surface at a small
/// angle, dipping under it by a hair, and stage 2 read its two crossings as one point `q`. The
/// section ends at a true crossing within `q`'s reach, which [`edge_end`] leaves (a point made
/// there would stand within the coincidence of `q`). The pin combines the two into one vertex
/// definition, placed by the steeper crossing, the section's end, its tolerance holding the
/// edge's grazing crossing (`VertexDefinition::place_by_crossing`, WR-410, #1059): here `q`
/// stands for the end and moves to `p` ([`Moved`]), when `p` is within the reach and `q`'s gap of `q`, `q` is a
/// contact of the other face, and `E`'s stretch from `q` to `p` is proved within that of the
/// other face's surface ([`curve_surface_gap`]). `None` where there is no such point.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn missed_end(
    ops: Operands<'_>,
    ix: &Index,
    points: [&[Point]; 2],
    of: &[Of<'_>; 2],
    p: Point3,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<usize>, BooleanError> {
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
            for &(tn, j) in next {
                let Some(n) = merged(points, j) else {
                    continue;
                };
                let within = reach + n.gap;
                let by = n.at.distance(p);
                if by > within || !touches(other, &n.on) {
                    continue;
                }
                let Some(over) = Extent1d::new(tn.min(foot.t), tn.max(foot.t)) else {
                    continue;
                };
                let proved = match curve_surface_gap(
                    curve,
                    &over,
                    other.face.surface(),
                    Aim::Against(within),
                    budget,
                    stop,
                ) {
                    Ok(gap) => gap.exceeds(within) == Some(false),
                    Err(x) => {
                        crate::returning::unproved(&x)?;
                        false
                    }
                };
                if proved {
                    if foot.owed.is_some() {
                        ix.feet
                            .lock()
                            .unwrap_or_else(PoisonError::into_inner)
                            .insert((side, e));
                    }
                    return Ok(Some(j));
                }
            }
        }
    }
    Ok(None)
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
/// contact of the other face, and the stretch between them is proved within `reach` of the other
/// face's surface, `q`'s gap given only to the part next to `q` ([`window_within`]), never
/// sampled. Read only on the way to a refusal. `None` where the end is no such crossing.
///
/// `q`'s gap read over the whole stretch took half a rod's rim, 1.0006e-5 off the other rod's end
/// at its middle, to lie on that end from a `q` 1.8e-7 wide (PF8569). The first operand's rim is
/// asked first, and only the thinner rod's has its middle inside the other's end: the two orders
/// parted, and the body was refused with the thinner rod first.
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
/// cylinder of radius 100 touching a block's face). A weld's curve ([`crate::weld`]) stands
/// its `near` off each face the same way (PF4146). 0 for any other end.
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
        // The end stands up to `stand` off the other face by construction, so its foot on an
        // edge of that face's rim may stand as far past the edge's reach (PF4843: a mouth's
        // line ending where a rib's face ends, the line the zone off the face's top edge
        // there). The stretch is judged at the edge's own reach.
        for (e, reach) in rim.near_by(ops, p, acc, stand) {
            let Some(ed) = ops.of(side).edge(e) else {
                continue;
            };
            let EdgeShape::Curve { curve, interval } = ed.shape() else {
                continue;
            };
            // A foot on a curved NURBS edge owes `NurbsEdgeFoot` (the pin drops the end on the
            // curve and builds on it), recorded with the stage's other feet once the end is
            // made (PF1685: a rod's section ending on a round thread's start rim).
            let Some(foot) = edge_foot(ed, side, p, reach + stand, budget, stop)?
                .filter(|f| f.distance <= reach + stand)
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
                    // The stretch lies on the other face, not on its surface only: a middle
                    // whose foot falls outside the face, farther than the reach from its rim,
                    // is on the surface past the face's boundary, where the face is not (a
                    // middle past the rim by less than the reach still meets the face: a
                    // crevice's stretch along a wall's edge) (PF4064: an inner cone's rim
                    // generator lying in a leg's end plane beyond the leg's section, joined to
                    // the far end of an apex circle crossing that plane, made a point at the
                    // rim's own end vertex and a piece of no length the trace could not walk).
                    // A band's stretch runs inside the band, where the walls part by less
                    // than the zone: its middle is within the reach itself, with no slack for
                    // `n`'s gap (a stretch to the band's other ruling end, across the walls'
                    // parting, would tie with that slack at a parting of one and a half
                    // zones).
                    let mid = curve.point(m);
                    let mid_within = if band.is_some() { reach } else { within };
                    if !near_face(other.face, other.side, mid, mid_within, budget, stop)? {
                        continue;
                    }
                    // A stretch stage 2 proved `E` lies on the other face along (`ix.lain`):
                    // the two faces' coincident rims related up front, as the pin's
                    // `relate_edges_with_vertices`, the end classified onto them and splitting
                    // both there (`merge_curve_on_surfaces`' `MergeIntoObject`) (row PF4403:
                    // SolidCraft's b11b7977175b, two sweeps of one circle unioned, their walls
                    // tangent where the section between them ends on the circle; the circle
                    // read on each sweep through its net, 1.16e-5 off, which the stretch's own
                    // gap search to the reach cannot settle)
                    // It stands as far from the face as stage 2 read that stretch to, no nearer.
                    let related: Option<f64> =
                        ix.lain.get(&(side, e, other.face.id())).and_then(|lain| {
                            pieces.iter().try_fold(within, |read, w| {
                                (lain.iter())
                                    .filter(|(t, _)| t.min() <= w.min() && w.max() <= t.max())
                                    .map(|&(_, by)| by)
                                    .min_by(f64::total_cmp)
                                    .map(|by| read.max(by))
                            })
                        });
                    let proved = band.is_some()
                        || related.is_some()
                        || match pieces.first().map(|&over| {
                            // the slack past `reach + stand` is the next point's own gap,
                            // so it holds by that point alone
                            let own = (within - reach - stand).max(0.0);
                            let ends = if tn <= foot.t { [own, 0.0] } else { [0.0, own] };
                            window_within(
                                curve,
                                over,
                                ends,
                                other.face.surface(),
                                reach + stand,
                                budget,
                                stop,
                            )
                        }) {
                            Some(Ok(proved)) => proved,
                            Some(Err(x)) => {
                                crate::returning::unproved(&x)?;
                                false
                            }
                            None => false,
                        };
                    if proved {
                        chosen = Some((pieces, related.unwrap_or(within)));
                        break;
                    }
                }
                let Some((pieces, read)) = chosen else {
                    continue;
                };
                let at = face_foot(other.face, other.side, p, budget, stop)?;
                let mut on: [Vec<On>; 2] = [Vec::new(), Vec::new()];
                let mut gap = foot.distance.max(at.distance);
                if let Some(slot) = on.get_mut(k) {
                    slot.push(On::Edge { edge: e, t: foot.t });
                    // `mine`'s edges stage 2 proved lying on the other face that pass there:
                    // the end is on each too (a mouth's line ending on a rim that lies in the
                    // wall the line runs on), so its lying stretch is cut at the end.
                    let (lain, by, owed) =
                        lain_edges(ops, ix, (side, e), other.face.id(), p, acc, budget, stop)?;
                    gap = gap.max(by);
                    ix.feet
                        .lock()
                        .unwrap_or_else(PoisonError::into_inner)
                        .extend(owed.into_iter().map(|oe| (side, oe)));
                    slot.extend(lain);
                    slot.sort_by_key(On::key);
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
                        banded: false,
                        crossed: 0.0,
                        inside: Vec::new(),
                    },
                    spans: pieces
                        .into_iter()
                        .map(|t| Span {
                            side,
                            edge: e,
                            face: other.face.id(),
                            t,
                            ranged: false,
                            read,
                            stub: reach,
                            bridged: None,
                        })
                        .collect(),
                }));
            }
        }
    }
    Ok(None)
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
        let end = (at, ends.iter().any(Option::is_some));
        if held.is_none() && left_at_rim(ops, ix, of, e, curve, t, end, read, acc, budget, stop)? {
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
/// whole gap ([`circle_on_arc`], `PF2233`), and so does an ellipse
/// ([`ellipse_on_arc`], PF6779) and any other curve by its hull ([`piece_on_arc`]). On a closed curve the point beyond may be a period
/// on or back. A piece open at both ends has each end carried so, to two different points.
/// `None` for any other edge, or no such point.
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
    // The nearest cut past `open` the way the piece runs on (`up`), or back before it.
    let beyond = |open: f64, up: bool| -> Option<(f64, usize)> {
        let past = cuts
            .iter()
            .filter(|c| if up { c.0 > open } else { c.0 < open });
        if up {
            past.min_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)))
        } else {
            past.max_by(|p, q| p.0.total_cmp(&q.0).then(q.1.cmp(&p.1)))
        }
        .copied()
    };
    let gap =
        |open: f64, up: bool, budget: &mut Budget| -> Result<Option<(f64, usize)>, BooleanError> {
            let Some((at, i)) = beyond(open, up) else {
                return Ok(None);
            };
            let held = gap_on_edge(ops, ix, of, curve, (open, at, i), acc, budget, stop)?;
            Ok(held.then_some((at, i)))
        };
    Ok(match ends {
        [Some(j), None] => gap(t.max(), true, budget)?
            .and_then(|(at, i)| Extent1d::new(t.min(), at).map(|t| (t, [j, i]))),
        [None, Some(j)] => gap(t.min(), false, budget)?
            .and_then(|(at, i)| Extent1d::new(at, t.max()).map(|t| (t, [i, j]))),
        // Both ends open on a closed curve whose one touch the merge holds lies in the gap
        // between them, a period apart (PF4757: a boss's foot circle over a block's side by the
        // contact tolerance, its seam vertex at the overhang's apex, held on the block's top
        // edge; the window leaves the circle either side of it): each end is carried to that
        // point, the way it runs, and the piece is the whole loop from it back to it. Where
        // the ends reach two points (the seam vertex a hair off the touch, both held on the
        // edge), the stretch between them round the rest of the period must be one such gap
        // too, by the same tests; else the ends lie in two gaps, and closing both would drop
        // the strip between them unrecorded (a bore's end circle over a pocket's top within
        // the resolution, tangent to both its sides: `api_cases`, left to stage 2).
        [None, None] if let Some(period) = period => {
            let (Some((lo, i)), Some((hi, j))) =
                (gap(t.min(), false, budget)?, gap(t.max(), true, budget)?)
            else {
                return Ok(None);
            };
            if hi > lo + period
                || (i != j
                    && !gap_on_edge(ops, ix, of, curve, (hi, lo + period, i), acc, budget, stop)?)
            {
                return Ok(None);
            }
            Extent1d::new(lo, hi).map(|t| (t, [i, j]))
        }
        // Both ends open on an open curve: each end carried to the point beyond it the way
        // it runs, by the same test, and the piece is the stretch between those two points
        // (PF5187: a G2 round's sampled section net on a block's end face, its tangent foot on
        // the face's top edge and its far end on the face's back edge, bulging past the top
        // plane by 7e-7 over its first 0.07 mm and past the back plane over its last, where
        // the window cut it at both ends).
        [None, None] => {
            let (Some((lo, i)), Some((hi, j))) =
                (gap(t.min(), false, budget)?, gap(t.max(), true, budget)?)
            else {
                return Ok(None);
            };
            if i == j {
                return Ok(None);
            }
            Extent1d::new(lo, hi).map(|t| (t, [i, j]))
        }
        _ => None,
    })
}

/// Whether `curve` over `t` is within `reach` of `rim` over `interval`: a conic by its own bound, any
/// other curve by its hull, which is charged piece by piece: a spent budget or a stop is an error here,
/// never a gap that is off the arc.
pub(crate) fn gap_on_arc(
    curve: &Curve,
    t: Extent1d,
    rim: &scx_curve::Circle,
    interval: Extent1d,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    Ok(match curve {
        Curve::Circle(c) => circle_on_arc(c, t, rim, interval, reach),
        Curve::Ellipse(e) => ellipse_on_arc(e, t, rim, interval, reach),
        _ => piece_on_arc(curve, t, rim, interval, reach, budget, stop).map_err(enclosed::ended)?,
    })
}

/// Whether the gap of `curve` from its open end `open` to the cut at `at` (the merged point
/// `i`) lies on a boundary edge of `of`, as [`bridged`] reads it.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn gap_on_edge(
    ops: Operands<'_>,
    ix: &Index,
    of: Of<'_>,
    curve: &Curve,
    (open, at, i): (f64, f64, usize),
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let on = |p: Point3, budget: &mut Budget| -> Result<Vec<EdgeId>, BooleanError> {
        Ok(match place(ops, ix, of, p, acc, Want::All, budget, stop)? {
            Place::Boundary(edges) => edges.into_iter().map(|(e, _)| e).collect(),
            _ => Vec::new(),
        })
    };
    let first = on(curve.point(open), budget)?;
    if first.is_empty() {
        return Ok(false);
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
    // An ellipse too, by [`ellipse_on_arc`] (PF6779: a pocket's leaning side cuts a hole's wall in
    // one, and at the hole's rim runs 4e-6 inside the point the two are merged at).
    // Any other curve but a line by its hull, [`piece_on_arc`], charged for each edge it is read against (#649: the edge a round's torus cuts a
    // bore's wall in, stored 5e-6 off the wall, meets the foot of another round's cut at a shallow
    // angle: the window closes on the foot, the merged point a hair past it).
    if let (false, Some(gap)) = (matches!(curve, Curve::Line(_)), gap) {
        let size = |x: Point3| x.x.abs().max(x.y.abs()).max(x.z.abs());
        for &e in &first {
            if !(second.contains(&e) || holds(e)) {
                continue;
            }
            let Some(ed) = body.edge(e) else {
                continue;
            };
            let EdgeShape::Curve {
                curve: Curve::Circle(rim),
                interval,
            } = ed.shape()
            else {
                continue;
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
            if gap_on_arc(curve, gap, rim, *interval, reach, budget, stop)? {
                return Ok(true);
            }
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
        return Ok(false);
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
            _ => return Ok(tube_on_edge(ops, body, curve, (open, at), &straight, acc)),
        };
        if sweep > PI {
            return Ok(false);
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
        return Ok(held);
    }
    Ok(true)
}

/// Whether the gap of `curve` (not a line or a conic: a NURBS rim) from `open` to `at` lies
/// within coincidence of one of the `straight` boundary edges, as [`gap_on_edge`] reads a
/// conic's: the gap's piece lies within its tube's radius of the tube's segment
/// ([`Curve::piece_tube`], its control hull), and that segment within its ends' farther
/// distance of the edge's segment (the distance to a segment is convex along a segment), so
/// the sum bounds the whole gap's distance from the edge (row PF5187: a G2 round's section
/// net, ending on a block's corner edge, past its plane by 7e-9 over its last 0.02 mm where
/// the window cut it). `false` where the piece has no tube.
fn tube_on_edge(
    ops: Operands<'_>,
    body: &scx_brep::Brep,
    curve: &Curve,
    (open, at): (f64, f64),
    straight: &[EdgeId],
    acc: Option<Accuracy>,
) -> bool {
    let Some(([p, q], rho)) = curve.piece_tube(open.min(at), open.max(at)) else {
        return false;
    };
    let big = |x: Point3| x.x.abs().max(x.y.abs()).max(x.z.abs());
    straight.iter().any(|&e| {
        body.edge(e).is_some_and(|ed| {
            let EdgeShape::Curve {
                curve: line,
                interval,
            } = ed.shape()
            else {
                return false;
            };
            let (a, b) = (line.point(interval.min()), line.point(interval.max()));
            let far = segment_point_distance(a, b, p)
                .0
                .max(segment_point_distance(a, b, q).0)
                + rho;
            let size = big(a).max(big(b)).max(big(p)).max(big(q));
            far <= coincidence_reach_3d(
                ops.a.resolution(),
                recorded(ed.accuracy()).unwrap_or(Accuracy::ZERO),
                acc.unwrap_or(Accuracy::ZERO),
                size,
            )
            .mm()
        })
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

/// Whether the piece of `ed`'s curve over `t`, from a merged point that holds an end vertex
/// `v` of `ed` to an open end, stays whole within `v`'s coincidence (`v`'s record and the
/// edge's): the reach step 1 of stage 3 reads an edge's crossing as its end vertex by
/// (`points::end_near`). A crossing of the edge that near is merged into the
/// vertex, so the edge is not cut where the span leaves the face, and the merged point already
/// is the whole piece: it adds nothing.
///
/// PF4244: a block's corner moved `2e-5` along its diagonal and recording `1e-4`, a 0.2 block's
/// corner set on it and turned along `(-1, -1, -1)`: the corner's z edge runs `6e-5` within
/// the small block's face to where it crosses that block's edge `4.9e-5` from the corner. The
/// ball is proved on the curve's hull ([`Curve::stays_within`]). Nothing is sampled.
fn within_end_vertex(
    ops: Operands<'_>,
    side: Side,
    ed: Edge<'_>,
    (curve, t): (&Curve, Extent1d),
    ends: [Option<usize>; 2],
    points: [&[Point]; 2],
) -> bool {
    let (held, from, to) = match ends {
        [Some(i), None] => (i, t.min(), t.max()),
        [None, Some(i)] => (i, t.max(), t.min()),
        _ => return false,
    };
    let Some(p) = merged(points, held) else {
        return false;
    };
    let on = match side {
        Side::A => &p.on[0],
        Side::B => &p.on[1],
    };
    ed.ends()
        .into_iter()
        .filter(|v| on.contains(&On::Vertex(*v)))
        .filter_map(|v| ops.of(side).vertex(v))
        .any(|v| {
            let reach = ops.coincidence(recorded(v.accuracy()), recorded(ed.accuracy()));
            curve.stays_within(from, to, v.point(), reach)
        })
}

/// The piece of `ed`'s curve over `t` with each open end carried on to the edge's own end there, where
/// the merged point at that end vertex holds the whole stretch between them: the stored curve, enclosed
/// over the stretch with every rounding counted ([`enclosed::stays`]), stays within the gap the point records already, less how far
/// the images of the curve on the edge's own faces may stand off it (the edge's record and its uses'). A
/// stretch that leaves that ball anywhere, though it comes back, is not held. `None` where an end is held
/// by no such point, and where both ends come to one point: no piece is left.
///
/// PF10170: a trim's flat side `1e-5` over a box's bottom, its corner `9.6e-6` past the box's side. The
/// curve along that side leaves the bottom at the box's edge, `8.6e-6` from the box's corner, and
/// stage 3 holds that crossing at the corner. The two corners are then one point ([`pole_join`]), which
/// names the edge by its end vertex alone, `1.29e-5` along from where the span ends: past the
/// coincidence, and within the `2.0e-5` the point records for that very crossing.
fn to_own_end(
    ops: Operands<'_>,
    ix: &Index,
    side: Side,
    ed: Edge<'_>,
    (curve, interval): (&Curve, Extent1d),
    (t, ends): (Extent1d, [Option<usize>; 2]),
    points: [&[Point]; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Extent1d, [usize; 2])>, BooleanError> {
    let mm = |r: Option<&Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
    let body = ops.of(side);
    let off = ed
        .fins()
        .filter_map(|f| body.face(f.face))
        .flat_map(Face::uses)
        .filter(|u| u.record().edge == ed.id())
        .map(|u| mm(u.record().bound.as_deref()))
        .fold(mm(ed.accuracy()), f64::max);
    let Some(held) = ix.vertices.get(usize::from(side == Side::B)) else {
        return Ok(None);
    };
    let [v0, v1] = ed.ends();
    let mut carried =
        |open: f64, end: f64, v: VertexId| -> Result<Option<(f64, usize)>, BooleanError> {
            let Some((&i, p)) = held.get(&v).and_then(|i| Some((i, merged(points, *i)?))) else {
                return Ok(None);
            };
            // what the record leaves, rounded down
            let left = Ivl::difference(p.gap, off).lo;
            let stays = enclosed::stays(curve, (open, end), p.at, left, budget, stop)?;
            Ok(stays.then_some((end, i)))
        };
    let low = match ends[0] {
        Some(i) => Some((t.min(), i)),
        None if interval.min() <= t.min() => carried(t.min(), interval.min(), v0)?,
        None => None,
    };
    let Some((lo, i)) = low else {
        return Ok(None);
    };
    let high = match ends[1] {
        Some(j) => Some((t.max(), j)),
        None if interval.max() >= t.max() => carried(t.max(), interval.max(), v1)?,
        None => None,
    };
    let Some((hi, j)) = high else {
        return Ok(None);
    };
    if i == j || lo >= hi {
        return Ok(None);
    }
    Ok(Extent1d::new(lo, hi).map(|t| (t, [i, j])))
}

/// How deep a wall may go into the other body and still count as leaving it, as a part of the
/// approximation tolerance: what rounding leaves of a true right angle.
const SQUARE_PART: f64 = 0.01;

/// The one unit direction the face of `body` that the use `fin` of its edge `ed` bounds leaves that
/// edge by, all along it: a plane beside a line, or a cylinder beside a circle round its axis, square
/// to it to within `slight` over the circle. `None` for any other.
fn way_into(
    body: &scx_brep::Brep,
    ed: Edge<'_>,
    fin: scx_brep::Fin,
    side: Side,
    slight: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, BooleanError> {
    let (Some(face), EdgeShape::Curve { curve, interval }) = (body.face(fin.face), ed.shape())
    else {
        return Ok(None);
    };
    let s = face.surface();
    let at = interval.mid();
    let run = curve.jet::<1>(at, Approach::Above).d[0] * fin.sense.sign();
    match (s, curve) {
        (Surface::Plane(p), Curve::Line(_)) => {
            let way = p.frame().z().as_vec().cross(run).normalized();
            Ok(way.map(scx_num::math::UnitVec3::as_vec))
        }
        (Surface::Cylinder(k), Curve::Circle(c)) => {
            let axis = k.frame().z().as_vec();
            let off = axis.cross(c.frame().z().as_vec()).length();
            if off * c.radius().mm() > slight {
                return Ok(None);
            }
            let foot = s
                .invert(curve.point(at), None, None, budget, stop)
                .map_err(|err| {
                    BooleanError::of_surface(
                        err,
                        side.operand(),
                        fin.face,
                        crate::error::NurbsSite::SurfaceFoot,
                    )
                })?
                .foot()
                .at;
            let Some(n) = s.normal(foot, [Approach::Above; 2]) else {
                return Ok(None);
            };
            // the middle says only which of the axis' two ways it is
            let up = n.as_vec().cross(run).dot(axis);
            Ok((up != 0.0).then(|| axis * up.signum()))
        }
        _ => Ok(None),
    }
}

/// Whether nothing of the face `on` of `body` lies farther along any of `ways` than its edge `ed`
/// does, by more than `slight`. All of the face counts, a part that comes back past an end of `ed`
/// too. A plane's or a cylinder's point has a straight line of the surface through it, along which it
/// goes at least as far until it meets the trim, so the edges' curves say how far the face goes; any
/// other surface is not told, which is no.
fn none_past(
    body: &scx_brep::Brep,
    (side, ed): (Side, Edge<'_>),
    on: FaceId,
    ways: &[Vec3],
    slight: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (Some(face), EdgeShape::Curve { curve, interval }) = (body.face(on), ed.shape()) else {
        return Ok(false);
    };
    if !matches!(face.surface(), Surface::Plane(_) | Surface::Cylinder(_)) {
        return Ok(false);
    }
    let about = curve.point(interval.mid());
    let mut far = |e: Edge<'_>, way: Vec3| -> Result<Option<Ivl>, BooleanError> {
        stop.check()?;
        budget.charge(1).map_err(BooleanError::of_budget)?;
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            // a point, no farther than what is round it
            return Ok(Some(Ivl::from(f64::NEG_INFINITY)));
        };
        let over = (interval.min(), interval.max());
        let reach = curve
            .reach_along_within(over, way, about, budget, stop)
            .map_err(|err| curve_failed(err, e.id(), side))?;
        Ok(reach.map(|[_, most]| most))
    };
    for &way in ways {
        let Some(own) = far(ed, way)? else {
            return Ok(false);
        };
        for u in face.loops().flat_map(scx_brep::Loop::uses) {
            match far(u.edge(), way)? {
                Some(most) if most.hi - own.lo <= slight => {}
                _ => return Ok(false),
            }
        }
    }
    Ok(true)
}

/// Whether every face of the edge `ed` stays out of the other body beside its rim `rim`, an edge of
/// its plane face `on`: nothing of either goes under `on`, nor on the way the rim's other wall goes,
/// farther than `ed` itself by more than a part ([`SQUARE_PART`]) of the approximation tolerance; and
/// nothing of that other wall comes up over `on` past the rim by more.
///
/// A foot set down on a plate has its walls going up from the plate's rim, and the rim may stand for
/// a run of the foot's edge beside it. A pocket's wall goes down beside the plate's side: the run
/// parts the strip left between them, and with it dropped the pocket opened the side all along at its
/// foot and not at the top, two faces through each other. A foot turned a hair goes as deep as it is
/// wide times the turn, a wall may lean out at one end of its edge and back at the other, and one that
/// goes up from all of its edge may come down again beside it, so the faces are read whole
/// ([`none_past`]). Not told is no; so is an edge without two faces, one on each side.
pub(crate) fn walls_part(
    ops: Operands<'_>,
    (side, ed): (Side, Edge<'_>),
    rim: Edge<'_>,
    on: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    // the six fins read next
    stop.check()?;
    budget.charge(6).map_err(BooleanError::of_budget)?;
    let two = |e: Edge<'_>| {
        let mut fins = e.fins();
        match [fins.next(), fins.next(), fins.next()] {
            [Some(a), Some(b), None] if a.face != b.face => Some([a, b]),
            _ => None,
        }
    };
    let (Some(walls), Some(rims)) = (two(ed), two(rim)) else {
        return Ok(false);
    };
    let past = match rims {
        [flat, past] | [past, flat] if flat.face == on => past,
        _ => return Ok(false),
    };
    let far = side.other();
    let top = ops.of(far).face(on).and_then(|f| match f.surface() {
        Surface::Plane(p) => outward(f, p),
        _ => None,
    });
    let Some(top) = top else {
        return Ok(false);
    };
    let slight = SQUARE_PART * ops.a.resolution().approx().mm();
    let Some(down) = way_into(ops.of(far), rim, past, far, slight, budget, stop)? else {
        return Ok(false);
    };
    let mut clear = none_past(
        ops.of(far),
        (far, rim),
        past.face,
        &[top],
        slight,
        budget,
        stop,
    )?;
    for fin in walls {
        clear = clear
            && none_past(
                ops.of(side),
                (side, ed),
                fin.face,
                &[-top, down],
                slight,
                budget,
                stop,
            )?;
    }
    Ok(clear)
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
    // The face's accuracy for this edge by where it is read (PF4244); over the whole edge, as
    // stage 2 read it (PF1745), the widest of it.
    let by_place =
        crate::contact::face_accuracy_by_place(ops, parts, fside, span.edge, budget, stop)?;
    let face_acc = by_place.widest();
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
    for (t, ends) in pieces(curve, span.t, false, TAU, &cuts, span.stub) {
        let t = home(t);
        let at = ends.map(|i| i.and_then(|i| merged(points, i)));
        // A piece between two points the merge holds, one in a ball of a wider vertex of the
        // face and one outside every such ball, is read where each sample is (PF4244), unless
        // both are the edge's own vertices: the whole edge then lies on the face by the ball's
        // record, and the other operand's edges from the same ball are read against this
        // edge's faces at that record all along; read here by place alone, the two reads
        // disagree (the review sweep's unions differ by order), so it is read as they are.
        let own_end = |p: &Point| {
            let on = match side {
                Side::A => &p.on[0],
                Side::B => &p.on[1],
            };
            ed.ends().iter().any(|v| on.contains(&On::Vertex(*v)))
        };
        let leaves_ball = matches!(at, [Some(p), Some(q)] if !(own_end(p) && own_end(q)))
            && by_place.in_ball(ops, curve.point(t.min()))
                != by_place.in_ball(ops, curve.point(t.max()));
        let verdict = judge(
            ops,
            ix,
            &of,
            curve,
            t,
            at,
            Some(span.read),
            // not a crossing of the two faces: it may stand `read` off this one
            (Some(Source::Edge(span.side, span.edge)), None),
            (worst, leaves_ball.then_some(&by_place)),
            budget,
            stop,
        )?;
        let along = match verdict {
            Verdict::Drop => continue,
            // PF7587: a piece of the other operand's own edge, so it cuts that one nowhere; on
            // this face a cut beside its own boundary, which stands for it.
            Verdict::Keep => match (ends, at) {
                ([Some(i), Some(j)], [Some(p), Some(q)]) => {
                    let ends = [(i, p), (j, q)];
                    // No vertex's or edge's wider record stands for the face here: each counts
                    // where it is (PF4244), and `boundary_beside` adds its own edge's.
                    let uses = parts.off_vertices;
                    let here = if acc >= uses { acc } else { uses };
                    boundary_beside(ops, ix, of[0], (curve, t), ends, here, budget, stop)?
                }
                _ => None,
            },
            // `Turns` is a section's only (`read` is `None`)
            Verdict::Along(_, e) | Verdict::Turns(_, e, _) => Some(e),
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
        // A run up to a crossing may start at the edge's own vertex
        // inside the coincidence band without the merge holding that
        // vertex on the other rim. There is no matching rim piece with
        // those ends to share. As for an open end below, the rim stands
        // for the touch only if it covers the entire run. Use the two
        // edges' records alone, never a wider face or vertex ball.
        // Where a wall of this edge runs down beside the rim's own wall
        // ([`walls_part`]), the run is a side of the strip between the two, and is kept.
        if let (Some(e), [Some(p), Some(q)]) = (along, at)
            && match [p, q].map(|v| held_on(ops, v, fside, e)) {
                [true, false] => own_end(q),
                [false, true] => own_end(p),
                _ => false,
            }
            && let Some(rim) = ops.of(fside).edge(e)
            && let EdgeShape::Curve {
                curve: other,
                interval: over,
            } = rim.shape()
            && walls_part(ops, (side, ed), rim, face.id(), budget, stop)?
            && curve
                .proved_near(
                    &t,
                    other,
                    over,
                    ops.coincidence(acc, recorded(rim.accuracy())),
                    &[],
                    budget,
                    stop,
                )
                .map_err(|err| curve_failed(err, span.edge, side))?
        {
            continue;
        }
        let [Some(i), Some(j)] = ends else {
            if touch_end(points, ends) {
                // A piece kept inside the face whose open end the window cut a hair short of a
                // merged point on a straight boundary edge, the gap within coincidence of that
                // edge ([`bridged`]), reaches that point: no lens (PF5187: a G2 round's section
                // net from its tangent foot to a block's corner edge, past the end plane by
                // 7e-9 over its last 0.02 mm).
                if along.is_none()
                    && let Some((t, ends)) = bridged(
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
                    )?
                {
                    out.push(Lying {
                        side,
                        edge: span.edge,
                        face: span.face,
                        t,
                        along,
                        ends,
                    });
                }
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
            // A piece from the edge's own end vertex that only that vertex's record put on
            // the face: it adds nothing (PF4244, [`read_by_end_vertex`]).
            // A piece from the edge's own end vertex within that vertex's coincidence: the
            // merged point is the whole piece (PF4244, [`within_end_vertex`]).
            if within_end_vertex(ops, side, ed, (curve, t), ends, points) {
                continue;
            }
            // An open end the point of the edge's own end vertex holds (PF10170,
            // [`to_own_end`]).
            if let Some((t, ends)) = to_own_end(
                ops,
                ix,
                side,
                ed,
                (curve, *interval),
                (t, ends),
                points,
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
mod circle_bulge_tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::frame::{Frame, Sense};

    use super::*;

    /// PF12533's review: a circle of radius 10 leaning by `lean` and an arc of 1e-3 that is within 7.1e-6 of
    /// it, point for point. Seen along the arc's axis the circle is an ellipse, 8e-5 short of the arc.
    #[test]
    fn an_arc_beside_a_leaning_circle_is_not_said_to_leave_it() {
        for lean in [0.0, 0.004_f64] {
            let (sin, cos) = fmath::sin_cos(lean);
            let circle = |o: Point3, z: Vec3, x: Vec3, r: f64| {
                let f = Frame::new(o, z, x).unwrap();
                scx_curve::Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap()
            };
            let b = circle(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(-sin, 0.0, cos),
                Vec3::new(cos, 0.0, sin),
                10.0,
            );
            let a = circle(
                Point3::new(-0.1, 0.0, 10.0 * sin),
                Vec3::Z,
                Vec3::X,
                0.1 + 10.0 * cos - 5e-6,
            );
            let t = Extent1d::new(-5e-5, 5e-5).unwrap();
            let curve = Curve::Circle(a);
            let gap = widest_bulge(&a, &b, (&curve, t), &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .unwrap();
            assert!((gap - 5e-6).abs() < 1e-9, "lean {lean}: {gap:e}");
        }
    }
}

#[cfg(test)]
mod goes_on_tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    /// Spans from 0 to 1, 2 to 3 and so on along a line, and the edge's points 5 and 6 at `at`, among others.
    fn ask(n: u32, at: [f64; 2], budget: &mut Budget, stop: &Stop) -> Result<bool, BooleanError> {
        let line = scx_curve::Line::new(Point3::new(1.0, 2.0, 3.0), Vec3::X).unwrap();
        let over =
            (0..n).map(|k| Extent1d::new(2.0 * f64::from(k), 2.0 * f64::from(k) + 1.0).unwrap());
        let cuts = [(at[1], 6), (0.0, 2), (at[0], 5), (1.0, 9)];
        goes_on_from_a_span(over, (&cuts, [5, 6]), &line.into(), 1e-5, budget, stop)
    }

    /// Only the piece's own points count, at either end of any span, to the tolerance and no farther.
    #[test]
    fn a_piece_goes_on_from_the_end_of_any_span_of_its_edge() {
        let told = |at| ask(3, at, &mut Budget::unlimited(), &Stop::new()).unwrap();
        for end in 0..6 {
            let end = f64::from(end);
            for off in [0.0, 9e-6, -9e-6] {
                assert!(
                    told([end + off, 7.5]) && told([7.5, end + off]),
                    "{end} {off}"
                );
            }
            assert!(
                !told([end + 1.1e-5, 7.5]) && !told([7.5, end - 1.1e-5]),
                "{end}"
            );
        }
    }

    /// Each span is paid for and the stop asked before it is read.
    #[test]
    fn the_spans_of_an_edge_are_paid_for_and_stop() {
        for n in [1, 4, 16] {
            let ask = |budget: &mut Budget, stop: &Stop| ask(n, [100.5, 200.5], budget, stop);
            let cost = 4 + 5 * u64::from(n);
            let mut all = Budget::unlimited();
            assert!(!ask(&mut all, &Stop::new()).unwrap());
            assert_eq!(all.used(), cost);
            assert!(!ask(&mut Budget::new(cost), &Stop::new()).unwrap());
            for short in [1, cost] {
                let got = ask(&mut Budget::new(cost - short), &Stop::new());
                assert!(
                    matches!(got, Err(BooleanError::Exhausted { .. })),
                    "{short}: {got:?}"
                );
            }
            let stop = Stop::new();
            stop.set();
            let got = ask(&mut Budget::unlimited(), &stop);
            assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
        }
    }
}

#[cfg(test)]
mod at_region_tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    const REACH: f64 = 1e-5;

    /// Whether a stretch is at the region with the `outline`, on a plane turned in space, by one of its three
    /// places: at `[x, y]` on the plane and `h` off it, the others far away. The outline either way round.
    fn told(outline: &[[f64; 2]], [x, y, h]: [f64; 3]) -> bool {
        let o = Point3::new(1.0, 2.0, 3.0);
        let plane = scx_surface::Plane::new(Frame::new(o, Vec3::X, Vec3::Y).unwrap());
        let q = o + Vec3::Y * x + Vec3::Z * y + Vec3::X * h;
        let far = q + Vec3::Y * 500.0;
        let mut outline: Vec<Point2> = outline.iter().map(|&[x, y]| Point2::new(x, y)).collect();
        let mut all = Vec::new();
        for _ in 0..2 {
            for at in [[q, far, far], [far, q, far], [far, far, q]] {
                let (mut budget, stop) = (Budget::new(outline.len() as u64), Stop::new());
                all.push(at_region(&plane, &outline, &at, REACH, &mut budget, &stop).unwrap());
            }
            outline.reverse();
        }
        assert!(all.iter().all(|x| *x == all[0]), "{x} {y} {h}: {all:?}");
        all[0]
    }

    /// At its corner, along its side or inside, and as far off the plane as the reach.
    #[test]
    fn a_stretch_is_at_a_strip_only_where_it_reaches_it() {
        let strip = [[0.0, 0.0], [5.0, 0.0], [5.0, 2.0], [0.0, 2.0]];
        for at in [[0.0, 0.0], [3.0, 2.0], [1.0, 1.0], [5.0 + 9e-6, 1.0]] {
            let [x, y] = at;
            assert!(
                told(&strip, [x, y, 0.0]) && told(&strip, [x, y, -4e-6]),
                "{at:?}"
            );
            assert!(!told(&strip, [x, y, 1.1e-5]), "{at:?}");
        }
        for [x, y] in [
            [6.0, 2.0],
            [5.0 + 1.1e-5, 1.0],
            [3.0, -1.0],
            [5.0 + 9e-6, 2.0 + 9e-6],
        ] {
            assert!(!told(&strip, [x, y, 0.0]), "{x} {y}");
        }
        // a strip with a corner that turns in: its notch is none of it
        let bent = [
            [0.0, 0.0],
            [5.0, 0.0],
            [5.0, 5.0],
            [4.0, 5.0],
            [4.0, 1.0],
            [0.0, 1.0],
        ];
        assert!(told(&bent, [4.5, 4.0, 0.0]) && told(&bent, [1.0, 0.5, 0.0]));
        assert!(!told(&bent, [2.0, 3.0, 0.0]));
    }

    /// A strip that runs out in a point 0.002 wide a millimetre from its tip: the two sides carried on pass
    /// within the reach of a place 0.008 past the tip, and no part of the strip does.
    #[test]
    fn a_stretch_past_a_strips_sharp_corner_is_not_at_it() {
        let sharp = [[0.0, 0.0], [10.0, -0.01], [10.0, 0.01]];
        for x in [-0.010, -0.009, -0.008, -1.1e-5] {
            assert!(!told(&sharp, [x, 0.0, 0.0]), "{x}");
        }
        for x in [-9e-6, 0.0, 1e-3, 9.0] {
            assert!(told(&sharp, [x, 0.0, 0.0]), "{x}");
        }
    }

    /// Each item is paid for before it is looked at, and a stop set in the second block ends the walk there.
    #[test]
    fn a_long_search_is_paid_for_and_stops_in_its_second_block() {
        let never = Stop::new();
        let none = |_: usize, _: &mut Budget| Ok(false);
        for n in [1024, 4096] {
            let grant = n as u64;
            assert!(!any_paid(0..n, &mut Budget::new(grant), &never, none).unwrap());
            let short = any_paid(0..n, &mut Budget::new(grant - 1), &never, none);
            assert!(matches!(short, Err(BooleanError::Exhausted { .. })));
        }
        let (stop, mut looked) = (Stop::new(), 0);
        let got = any_paid(0..4096, &mut Budget::unlimited(), &stop, |i, _| {
            looked += 1;
            if i == 1500 {
                stop.set();
            }
            Ok(false)
        });
        assert!(matches!(got, Err(BooleanError::Cancelled)));
        assert_eq!(looked, 2048);
    }
}

#[cfg(test)]
mod one_run_tests {
    #![allow(clippy::unwrap_used)]

    use core::f64::consts::TAU;

    use scx_brep::Document;
    use scx_curve::{Circle, Curve};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_testkit::bodies::made::block;

    use super::{Operands, one_run};

    /// The unit circle, turning about `z`.
    fn circle(z: Vec3) -> Curve {
        let f = Frame::new(Point3::ORIGIN, z, Vec3::X).unwrap();
        Curve::Circle(Circle::new(f, Length::from_mm(1.0), Sense::Forward).unwrap())
    }

    /// Whether the pieces, `p`'s ends the vertices, are proved one place: the same either way
    /// round.
    fn one(p: (&Curve, [f64; 2]), q: (&Curve, [f64; 2])) -> bool {
        let made = block(
            &Frame::WORLD,
            [Length::from_mm(1.0); 3],
            &Document::default(),
        )
        .unwrap();
        let ops = Operands {
            a: &made.body,
            b: &made.body,
        };
        let ext = |[a, b]: [f64; 2]| Extent1d::new(a, b).unwrap();
        let ends = p.1.map(|t| (p.0.point(t), 0.0));
        let ask = |x: (&Curve, [f64; 2]), y: (&Curve, [f64; 2])| {
            one_run(
                ops,
                [(x.0, &ext(x.1), None), (y.0, &ext(y.1), None)],
                &ends,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        let got = ask(p, q);
        assert_eq!(got, ask(q, p), "{:?} {:?}", p.1, q.1);
        got
    }

    /// The two arcs of one circle between the same two points are never one place, the short
    /// one a zone and a half long and so whole inside the balls at its ends, or longer.
    #[test]
    fn the_two_arcs_of_a_circle_are_two_places() {
        let c = circle(Vec3::Z);
        for cut in [1.5e-5, 1e-3, 1.0, 3.0] {
            assert!(!one((&c, [0.0, cut]), (&c, [cut, TAU])), "{cut}");
        }
    }

    /// Why one way is not enough: the short arc alone is proved near the long one, every point
    /// of it in a ball at its ends.
    #[test]
    fn an_arc_inside_its_ends_balls_is_near_the_rest_of_its_circle() {
        let c = circle(Vec3::Z);
        let [short, long] =
            [[0.0, 1.5e-5], [1.5e-5, TAU]].map(|[a, b]| Extent1d::new(a, b).unwrap());
        let balls = [short.min(), short.max()].map(|t| (c.point(t), 1e-5));
        let near = |x: &Extent1d, y: &Extent1d| {
            c.proved_near(
                x,
                &c,
                y,
                1e-5,
                &balls,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        assert!(near(&short, &long));
        assert!(!near(&long, &short));
    }

    /// An arc and the same arc run the other way are one place, short or long.
    #[test]
    fn an_arc_and_its_reverse_are_one_place() {
        let (c, back) = (circle(Vec3::Z), circle(-Vec3::Z));
        for [a, b] in [[0.0, 1.5e-5], [0.2, 1.7], [1.5e-5, TAU]] {
            assert!(one((&c, [a, b]), (&back, [TAU - b, TAU - a])), "{a} {b}");
        }
    }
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
mod one_strip_tests {
    use scx_curve::{Curve, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::one_strip;

    /// A cut from the start of a curved edge to the edge's point `LONG` on.
    const LONG: f64 = 1.9e-5;

    /// An edge along the cut that leaves it once by `high`, between a quarter and three eighths
    /// of the way, where none of the eighths a piece is sampled at sees it, and goes on for 1.
    fn edge(high: f64) -> Curve {
        let at = |f: f64, y: f64| [f * LONG, y, 0.0];
        let points = vec![
            at(0.0, 0.0),
            at(0.13, 0.0),
            at(0.26, 0.0),
            at(0.31, 2.0 * high),
            at(0.36, 0.0),
            at(0.68, 0.0),
            at(1.0, 0.0),
            [0.5, 0.0, 0.0],
            [1.0, 0.0, 0.0],
        ];
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        let knots = KnotVector::new(2, knots).unwrap();
        Curve::Nurbs(std::sync::Arc::new(
            NurbsCurve::new(knots, points, None).unwrap(),
        ))
    }

    fn held(edge: &Curve, stretch: [f64; 2], reach: f64) -> bool {
        let o = Point3::new(0.0, 0.0, 0.0);
        let cut = Curve::Line(Line::new(o, Vec3::new(LONG, 0.0, 0.0)).unwrap());
        let t = Extent1d::new(0.0, 1.0).unwrap();
        let mut budget = Budget::unlimited();
        one_strip(
            (&cut, t),
            edge,
            stretch,
            (o, reach),
            &mut budget,
            &Stop::new(),
        )
        .unwrap()
    }

    /// Every sample of the cut is on the edge, and the edge still leaves it between two of them by
    /// more than the coincidence: the edge does not stand for the cut. By less, it does.
    #[test]
    fn an_edge_that_leaves_a_short_cut_between_samples_does_not_stand_for_it() {
        assert!(held(&edge(0.0), [0.0, 3.0], 1e-5));
        assert!(held(&edge(0.5e-5), [0.0, 3.0], 1e-5));
        assert!(!held(&edge(1.2e-5), [0.0, 3.0], 1e-5));
    }

    /// The stretch asked is the one between the cut's own two points, not the edge's nearest.
    #[test]
    fn a_stretch_past_the_cuts_far_point_does_not_stand_for_it() {
        assert!(!held(&edge(0.0), [0.0, 3.5], 1e-5));
        assert!(!held(&edge(0.0), [3.0, 0.0], 1e-5));
    }
}

#[cfg(test)]
mod run_along_tests {
    use core::f64::consts::TAU;

    use scx_curve::{Circle, Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};

    use super::{round_closed, straight_run_on_line};

    /// The circle of radius `r` about the z axis in the plane `z = -6`.
    fn rim(r: f64) -> Curve {
        let f = Frame::new(
            Point3::new(0.0, 0.0, -6.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap())
    }

    /// A circle of radius `7.99999` runs round a closed rim of radius `8` (`1e-5 + 6.6e-17`
    /// apart) at a reach `3.6e-14` past `1e-5`, and not at `1e-5`; one `1e-4` inside does not.
    #[test]
    fn a_circle_the_coincidence_inside_a_closed_rim_runs_round_it() {
        let full = Extent1d::new(0.0, TAU).unwrap();
        let (edge, piece) = (rim(8.0), rim(7.99999));
        assert!(round_closed(
            &piece,
            &edge,
            &full,
            1.000_000_003_552_717_3e-5,
            || None
        ));
        assert!(!round_closed(&piece, &edge, &full, 1e-5, || None));
        assert!(!round_closed(&rim(7.9999), &edge, &full, 1e-5, || None));
    }

    /// A closed circle edge whose interval falls `2e-6` short of a whole turn (its ends one
    /// vertex, `1.6e-5` apart on the rim of `8`) does not hold the arc it misses within the
    /// reach: the same circle runs round it only at a reach that holds the miss.
    #[test]
    fn a_closed_rim_short_of_a_turn_holds_its_missing_arc_only_within_its_length() {
        let edge = rim(8.0);
        let short = Extent1d::new(0.0, TAU - 2e-6).unwrap();
        let full = Extent1d::new(0.0, TAU).unwrap();
        assert!(round_closed(&edge, &edge, &full, 1e-5, || None));
        assert!(!round_closed(&edge, &edge, &short, 1e-5, || None));
        assert!(round_closed(&edge, &edge, &short, 2e-5, || None));
    }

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
                past: false,
            };
            assert!(Measured::of(t).is_none(), "{dev}");
        }
        let m = Measured::of(Taken {
            dev: 0.25,
            owed: Owed::TracedSpan,
            past: false,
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

    /// Two joined arcs keep the larger deviation and both proofs owed (row PF7569).
    #[test]
    fn a_join_keeps_the_larger_deviation() {
        let [a, b] = [(0.5, Owed::TracedSpan), (0.75, Owed::TangentContact)].map(|(d, owed)| {
            Some(Measured {
                acc: acc(d),
                basis: scx_num::cert::Basis::Sampled { owed },
            })
        });
        let w = worse(a, b).unwrap();
        assert_eq!(w.acc, acc(0.75));
        let owed: Vec<_> = w.basis.debts().sampled().collect();
        assert_eq!(owed.len(), 2, "{owed:?}");
        assert!(owed.contains(&Owed::TracedSpan) && owed.contains(&Owed::TangentContact));
        // A branch the march's sampled arm took records its decision (PF3302), and a join
        // keeps it.
        let site = scx_num::cert::Site::Decision(scx_num::cert::DecisionSite::MarchCert);
        let d = a.map(|m| Measured {
            basis: site.basis(),
            ..m
        });
        assert_eq!(
            d.map(|m| m.basis),
            Some(scx_num::cert::Basis::Decided {
                owed: Owed::MarchCert
            })
        );
        let kept = worse(d, b).unwrap().basis;
        assert_eq!(kept.decided(), Some(Owed::MarchCert));
        assert!(kept.debts().sampled().eq([Owed::TangentContact]));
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

    /// PF1741: a NURBS section open by less than the reach, cut once at its joint, read open is
    /// one piece with no point at its end (PF2812: it was taken for two stubs and lost); read as
    /// the loop it is, it closes to the bit, owes the move as its `near`, and is one piece from
    /// the cut round to the cut.
    #[test]
    fn an_open_section_whose_ends_meet_is_a_loop() {
        let gap = 1e-9;
        let n = circle(gap);
        let c = section(Curve::Nurbs(Arc::new(n.clone())), [0.0, 4.0]);
        let cuts = [(0.0, 7)];
        // The open end the guard stands before.
        let open = pieces(&c.curve, c.span, false, TAU, &cuts, REACH);
        assert_eq!(open, [(c.span, [Some(7), None])]);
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

    /// PF2812: a turn whose ends lie nearer each other than a span's stub is long is no stub, at
    /// a net's distances off its face (coincidence 1e-5, the net's gap 2e-6) as at any other; the
    /// scrap past a cut that stays within the length is, at either end.
    #[test]
    fn a_whole_turn_between_near_ends_is_no_stub() {
        let (reach, gap) = (1e-5, 2e-6);
        let turn = Curve::Nurbs(Arc::new(circle(1.3e-5)));
        let span = Extent1d::new(0.0, 4.0).unwrap();
        for far in [reach, reach + gap, reach + 2.0 * gap, 1e-3] {
            let got = pieces(&turn, span, false, TAU, &[(0.0, 7)], far);
            assert_eq!(got, [(span, [Some(7), None])], "{far}");
            let got = pieces(&turn, span, false, TAU, &[(4.0, 7)], far);
            assert_eq!(got, [(span, [None, Some(7)])], "{far}");
        }
        // The arc's speed at its ends is sqrt(2): 5e-6 of the parameter is 7.1e-6 long.
        let cuts = [(5e-6, 1), (4.0 - 5e-6, 2)];
        let got = pieces(&turn, span, false, TAU, &cuts, reach);
        assert_eq!(got.len(), 1);
        assert_eq!(got[0].1, [Some(1), Some(2)]);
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

    /// PF4071: an open section's pieces end within its NURBS curve's knot range where its
    /// span, or a cut at a vertex's foot on its end, is an ulp past it (a cross hole's rim on a
    /// thread's flank: the span summed apart from the fit's knots, the end vertex's foot at the
    /// span's end). An edge past the range is refused at finish (`EdgeOutsideDomain`), and the
    /// boolean answered a defect.
    #[test]
    fn an_open_sections_pieces_stay_within_its_knot_range() {
        let round = Curve::Nurbs(Arc::new(circle(0.5)));
        let past = Extent1d::new(-f64::EPSILON, 4.0 + 4.0 * f64::EPSILON).unwrap();
        let end = 4.0 + 4.0 * f64::EPSILON;
        for cuts in [
            &[(1.5, 3)][..],
            &[(1.0, 2), (3.0, 4)][..],
            &[(1.5, 3), (end, 5)][..],
        ] {
            let got = pieces(&round, past, false, TAU, cuts, REACH);
            assert!(!got.is_empty());
            for (e, _) in &got {
                assert!(e.min() >= 0.0 && e.max() <= 4.0, "{cuts:?}: {got:?}");
            }
            assert_eq!(got.first().unwrap().0.min(), 0.0, "{got:?}");
            assert_eq!(got.last().unwrap().0.max(), 4.0, "{got:?}");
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

    /// [`joined`] across a gap makes the end with the shorter leg the joint (PF4347): a long
    /// piece ending 2.4e-7 off the start of one whose first leg is 6.5e-6 long turned that
    /// leg by 2 degrees, a kink; moved instead, the long leg turns by 1e-3 of a degree.
    #[test]
    fn a_join_across_a_gap_keeps_the_end_with_the_shorter_leg() {
        let cubic = |pts: Vec<[f64; 3]>| {
            let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
            NurbsCurve::new(kv, pts, None).unwrap()
        };
        let gap = [0.0, 2.4e-7, 0.0];
        let a = cubic(vec![
            [-3e-3, 0.0, 0.0],
            [-2e-3, 0.0, 0.0],
            [-1e-3, 0.0, 0.0],
            gap,
        ]);
        let b = cubic(vec![
            [0.0; 3],
            [6.5e-6, 0.0, 0.0],
            [1e-5, 0.0, 0.0],
            [2e-5, 0.0, 0.0],
        ]);
        let ab = joined(&a, &b).unwrap();
        assert_eq!(ab.points()[3], [0.0; 3]);
        assert_eq!(ab.points().len(), 7);
        // The short leg first: its end stays the joint.
        let flip =
            |c: &NurbsCurve<3>| cubic(c.points().iter().rev().map(|p| p.map(|x| -x)).collect());
        let back = joined(&flip(&b), &flip(&a)).unwrap();
        assert_eq!(back.points()[3], [0.0; 3]);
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
                side: false,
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

    /// `arc`'s pcurve on the first side: straight in `u` from `u0` to `u1`.
    fn along(mut a: Arc3, u0: f64, u1: f64) -> Arc3 {
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        a.pcurves[0] = Some(NurbsCurve::new(kv, vec![[u0, 0.5], [u1, 0.5]], None).unwrap());
        a
    }

    /// Two arcs meeting at one uv stay apart where another rim end lies there (row PF8326): a
    /// third arc's, of either contact, or the far end of one of the two, which comes back
    /// within the tolerance. Met a period apart, across a seam, they join all the same.
    #[test]
    fn arcs_meeting_where_another_ends_join_only_across_a_seam() {
        let whole = [[Some(1.0), None], [None, None]];
        let (a, b) = (
            along(arc(0.0, Contact::Transversal, true), 0.5, 1.0),
            arc(1.0, Contact::Transversal, false),
        );
        let on = along(b.clone(), 1.0, 1.5);
        let past = along(b, 0.0, 0.5);
        let joined = |arcs: &[Arc3]| rim_join(arcs, whole, 1e-9).map(|(i, j, _)| (i, j));
        assert_eq!(joined(&[a.clone(), on.clone()]), Some((0, 1)));
        for third in [Contact::Transversal, Contact::Tangent] {
            let c = arc(1.0, third, false);
            assert_eq!(
                joined(&[a.clone(), on.clone(), c.clone()]),
                None,
                "{third:?}"
            );
            assert_eq!(
                joined(&[a.clone(), past.clone(), c]),
                Some((0, 1)),
                "{third:?}"
            );
        }
        // Out from the point and back to 5e-10 of it, ending on a rim.
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[1.0, 0.0, 0.0], [1.0, 1e-3, 0.0], [1.0 + 5e-10, 0.0, 0.0]];
        let back = |x: &Arc3| Arc3 {
            curve: NurbsCurve::new(kv.clone(), points.clone(), None).unwrap(),
            rims: [true, true],
            ..x.clone()
        };
        assert_eq!(joined(&[a.clone(), back(&on)]), None);
        assert_eq!(joined(&[a, back(&past)]), Some((0, 1)));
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
                side: false,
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
        shut(&mut a, None);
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
#[path = "lying_edge_tests.rs"]
mod lying_edge_tests;

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod window_tests {
    use scx_brep::Document;
    use scx_curve::{Circle, Curve, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Cylinder, GapError, Plane, Surface};
    use scx_testkit::bodies::made::block;

    use super::{HeldAt, held_on, stretch_window, window_leaves, window_within};
    use crate::contact::On;
    use crate::error::BooleanError;
    use crate::geom::{Operands, Side};
    use crate::points::Point;

    /// An edge falling onto the unit block's top from 1.2e-5 over it at its low end, past the
    /// reach of 1e-5 for its first 2e-4 mm only. The held gap of the point at the low end
    /// answers for that part, whichever way the section runs between the two points and though
    /// the point at the high end is the nearer to the edge's low end (t2 1221zzZY); the same
    /// gap held at the high end does not.
    #[test]
    fn each_ends_gap_is_given_to_its_own_end_of_the_window() {
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let made = block(&frame, [Length::from_mm(1.0); 3], &Document::default()).unwrap();
        let (body, top) = (&made.body, made.body.face(made.faces.top).unwrap());
        let ops = Operands { a: body, b: body };
        let start = Point3::new(0.2, 0.5, 1.0 + 1.2e-5);
        let line = Curve::Line(Line::new(start, Vec3::new(1.2e-3, 0.0, -1.2e-5)).unwrap());
        let point = |x: f64, gap: f64| Point {
            at: Point3::new(x, 0.5, 1.0),
            anchor: None,
            gap,
            on: [Vec::new(), Vec::new()],
            tangent: true,
            banded: false,
            crossed: 0.0,
            inside: Vec::new(),
        };
        let cuts = [(0.0, 0), (1.0, 1)];
        for (gaps, leaves) in [([1e-3, 0.0], false), ([0.0, 1e-3], true)] {
            // the low end's point farther from the edge's low end than the high end's
            let points = [point(0.2009, gaps[0]), point(0.2001, gaps[1])];
            for ends in [[0, 1], [1, 0]] {
                let window = stretch_window(&cuts, 0.5, ends).unwrap();
                assert_eq!(window.1, [0, 1], "{ends:?}");
                let got = window_leaves(
                    ops,
                    [&points, &[]],
                    &line,
                    window,
                    top.surface(),
                    1e-5,
                    &mut Budget::new(1_000_000),
                    &Stop::new(),
                );
                assert_eq!(got.unwrap(), leaves, "{gaps:?} {ends:?}");
            }
        }
    }

    /// PF12366: a point held on thousands of places is read once, each place paid for before it is read
    /// and a stop seen on the way; the answer is [`held_on`]'s for every edge.
    #[test]
    fn what_a_point_is_held_on_is_paid_for_place_by_place() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let made = block(&frame, [Length::from_mm(1.0); 3], &Document::default()).unwrap();
        let body = &made.body;
        let ops = Operands { a: body, b: body };
        let edges: Vec<_> = body.edges().collect();
        let v = edges[0].ends()[0];
        for many in [2_usize, 5_000] {
            let mut on = vec![
                On::Edge {
                    edge: edges[3].id(),
                    t: 0.5,
                };
                many
            ];
            on.push(On::Vertex(v));
            let q = Point {
                at: Point3::ORIGIN,
                anchor: None,
                gap: 0.0,
                on: [on, Vec::new()],
                tangent: false,
                banded: false,
                crossed: 0.0,
                inside: Vec::new(),
            };
            let cost = u64::try_from(many).unwrap() + 1;
            let mut budget = Budget::new(cost);
            let held = HeldAt::of(&q, Side::A, &mut budget, &Stop::new()).unwrap();
            assert_eq!(budget.used(), cost);
            for ed in &edges {
                let want = held_on(ops, &q, Side::A, ed.id());
                assert_eq!(held.on(*ed), want, "{:?}", ed.id());
            }
            let short = HeldAt::of(&q, Side::A, &mut Budget::new(cost - 1), &Stop::new());
            assert!(matches!(short, Err(BooleanError::Exhausted { .. })));
            let stop = Stop::new();
            stop.set();
            let ended = HeldAt::of(&q, Side::A, &mut Budget::unlimited(), &stop);
            assert!(matches!(ended, Err(BooleanError::Cancelled)));
        }
    }

    const REACH: f64 = 1e-5;

    fn floor(z: f64) -> Surface {
        let at = Point3::new(0.0, 0.0, z);
        Surface::Plane(Plane::new(Frame::new(at, Vec3::Z, Vec3::X).unwrap()))
    }

    /// [`window_within`] with no gap held at either end.
    fn within(c: &Curve, (lo, hi): (f64, f64), s: &Surface) -> Result<bool, GapError> {
        let over = Extent1d::new(lo, hi).unwrap();
        let (mut budget, stop) = (Budget::new(1_000_000), Stop::new());
        window_within(c, over, [0.0; 2], s, REACH, &mut budget, &stop)
    }

    /// PF7023 (t2 1222zA): a window `2^-14` long at the parameter `2^36`, narrower there than places
    /// on a curve are told apart by their parameters (`8 eps t`). A line up from `5e-6` over a plane
    /// to `6.6e-5` leaves it by its other end. A line inside a rod of radius 1e-4 is `6.7e-6` under
    /// its wall at both ends and `1.2e-5` between them. Neither the way along the line nor
    /// where its parameter starts changes that.
    #[test]
    fn a_window_narrower_than_its_parameters_rounding_is_read_at_every_extreme() {
        let (far, long) = (fmath::powi(2.0, 36), fmath::powi(2.0, -14));
        let ways = |y: f64, from: f64| {
            let line = |z: f64, up: f64| {
                Curve::Line(Line::new(Point3::new(0.0, y, z), Vec3::new(0.0, 0.0, up)).unwrap())
            };
            [
                (line(from - far, 1.0), (far, far + long)),
                (line(from + long + far, -1.0), (far, far + long)),
                (line(from, 1.0), (0.0, long)),
                (line(from + long, -1.0), (0.0, long)),
            ]
        };
        let axis = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        let rod = Cylinder::new(axis, Length::from_mm(1e-4), Sense::Forward).unwrap();
        let rod = Surface::Cylinder(rod);
        for (c, over) in ways(0.0, 0.0) {
            assert_eq!(within(&c, over, &floor(-5e-6)), Ok(false), "{c:?}");
        }
        for (c, over) in ways(8.8e-5, -long / 2.0) {
            assert_eq!(within(&c, over, &rod), Ok(false), "{c:?}");
        }
        // The rod's wall 3e-6 nearer: within the reach between the ends too.
        for (c, over) in ways(9.1e-5, -long / 2.0) {
            assert_eq!(within(&c, over, &rod), Ok(true), "{c:?}");
        }
    }

    /// PF7023: a circle of radius 2 about `y`, its centre `up` over the plane, so `z = up + 2 cos t`
    /// from its top. Its top `1.2e-5` over the plane and both ends `9e-6` is past the reach between
    /// them. On one side of the top it only falls, and an end at the reach to the last digit is
    /// read as it stands: at 0.1 `4.5e-17` under it, at 0.2 `7.1e-17` past it (exact rational sums),
    /// where the double's own point is `6.6e-17` past it at both.
    #[test]
    fn an_end_at_the_reach_to_the_last_digit_is_read_exactly() {
        let circle = |up: f64, sense: Sense| {
            let f = Frame::new(Point3::new(0.0, 0.0, up), Vec3::Y, Vec3::Z).unwrap();
            Curve::Circle(Circle::new(f, Length::from_mm(2.0), sense).unwrap())
        };
        let flat = floor(0.0);
        let half = 3e-6_f64.sqrt();
        for sense in [Sense::Forward, Sense::Reversed] {
            let over = circle(1.2e-5 - 2.0, sense);
            assert_eq!(within(&over, (-half, half), &flat), Ok(false));
            // From the reach over the plane down to it or past it, 5e-5 on.
            for (t, want) in [(0.1, true), (0.2, false)] {
                let c = circle(REACH - circle(0.0, sense).point(t).z, sense);
                assert!(c.point(t).z > REACH && c.point(t).z - REACH < 1e-15);
                assert_eq!(within(&c, (t, t + 5e-5), &flat), Ok(want), "{t}");
                assert_eq!(within(&c, (-t - 5e-5, -t), &flat), Ok(want), "-{t}");
            }
        }
    }

    /// PF7023 (t2 1223W): a circle about `y` whose height over the plane falls from `1.0001` reach at 0.1
    /// to `-3.5e-8` at 0.10005 (exact rational sums), and one from `0.9999` reach. Moved up by
    /// `2^26` with its plane, where a double's point is `1.5e-8` coarse, the first end's bracket
    /// is a hundredth of the reach either side of it; the answer is the same.
    #[test]
    fn an_end_beside_the_reach_is_read_alike_far_from_the_origin() {
        for up in [0.0, fmath::powi(2.0, 26), -fmath::powi(2.0, 40)] {
            for (r, want) in [(2.010_051_888_015_116, false), (2.010_051_886_005_1, true)] {
                for sense in [Sense::Forward, Sense::Reversed] {
                    let at = Point3::new(0.0, 0.0, up - 2.0);
                    let f = Frame::new(at, Vec3::Y, Vec3::Z).unwrap();
                    let c = Curve::Circle(Circle::new(f, Length::from_mm(r), sense).unwrap());
                    let flat = floor(up);
                    assert_eq!(within(&c, (0.1, 0.100_05), &flat), Ok(want), "{up} {r}");
                    assert_eq!(within(&c, (-0.100_05, -0.1), &flat), Ok(want), "{up} {r}");
                }
            }
        }
    }

    /// PF7023 (t2 1233X): up the axis of a unit cylinder, an arc and a line a little past the
    /// reach off its wall at one end leave it, and a little within the reach they do not, whether
    /// the cylinder's `x` leans `2^-51` along its axis, either way, or not: read along that `x`,
    /// `2^20` up, both are 4.7e-10 nearer or farther.
    #[test]
    fn a_window_is_read_in_space_whatever_the_frame_s_axes_measure() {
        let one = Length::from_mm(1.0);
        for lean in [0.0, -2.0 * f64::EPSILON, 2.0 * f64::EPSILON] {
            let f = Frame::from_axes(Point3::ORIGIN, Vec3::new(1.0, 0.0, lean), Vec3::Z).unwrap();
            let wall = Surface::Cylinder(Cylinder::new(f, one, Sense::Forward).unwrap());
            for (up, off) in [(20, 1e-10), (20, -1e-10), (10, 1e-13), (10, -1e-13)] {
                let want = off < 0.0;
                let at = Point3::new(1.0 + REACH + off, 0.0, fmath::powi(2.0, up));
                let f = Frame::from_axes(at, Vec3::Z, Vec3::Y).unwrap();
                for (sense, over) in [
                    (Sense::Forward, (-1e-5, 0.0)),
                    (Sense::Reversed, (0.0, 1e-5)),
                ] {
                    let c = Curve::Circle(Circle::new(f, one, sense).unwrap());
                    assert_eq!(within(&c, over, &wall), Ok(want), "{lean:e} {off:e}");
                }
                let line = Curve::Line(Line::new(at, Vec3::Z).unwrap());
                assert_eq!(
                    within(&line, (0.0, 1.0), &wall),
                    Ok(want),
                    "{lean:e} {off:e}"
                );
            }
        }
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

    use scx_algo::box_tree::BoxTree;
    use scx_brep::UvSide;
    use scx_curve::{Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::Plane;

    use super::{
        EdgeArcs, Flats, Index, Of, Place, Rim, Verdict, Want, judge, left_at_rim, on_face,
        past_net_end, place,
    };
    use crate::error::{BooleanDefect, BooleanError};
    use crate::geom::{Operands, Side};
    use crate::own_crossing::OwnCrossings;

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
            inside: [BTreeMap::new(), BTreeMap::new()],
            mouths: BTreeMap::new(),
            bounds: [
                (BTreeMap::new(), BTreeMap::new()),
                (BTreeMap::new(), BTreeMap::new()),
            ],
            rims: [BTreeMap::new(), BTreeMap::new()],
            feet: Mutex::new(BTreeSet::new()),
            runs: Mutex::new(BTreeSet::new()),
            retried: Mutex::new(BTreeSet::new()),
            coincided: Mutex::new(BTreeMap::new()),
            undecided: Mutex::new(BTreeSet::new()),
            capture: std::sync::OnceLock::new(),
            proofs: scx_num::cert::Proofs::Prove,
            arcs: EdgeArcs::default(),
            lain: BTreeMap::new(),
            apart: BTreeMap::new(),
            crossings: OwnCrossings::default(),
            clear: crate::clear::Clear::default(),
        }
    }

    /// PF11658: the walk over the edges that cross a face ends at the wall's first, reads all of them
    /// where the wall has none, pays for each before it is read, and answers a stop.
    #[test]
    fn the_edges_that_cross_a_face_are_read_one_by_one_and_paid() {
        use scx_brep::{EdgeId, FaceId};
        use scx_num::budget::{Budget, Stop};

        use crate::error::BooleanError;
        use crate::geom::Side;

        let id = FaceId::from_raw;
        let (net, walls) = (id(5), [id(1), id(2)]);
        for side in Side::BOTH {
            let k = usize::from(side == Side::B);
            let mut ix = bare_index();
            // a thousand edges of other walls, the first of the first wall and the last of the second
            let edges: Vec<EdgeId> = (0..1000).map(EdgeId::from_raw).collect();
            for &e in &edges {
                ix.bounds[1 - k].1.insert(e, vec![id(10), id(11)]);
            }
            ix.bounds[1 - k].1.insert(edges[0], vec![walls[0], id(10)]);
            ix.bounds[1 - k]
                .1
                .insert(edges[999], vec![id(10), walls[1]]);
            ix.inside[k].insert(net, edges);
            let ask = |wall: FaceId, limit: u64, stop: &Stop| {
                let mut budget = Budget::new(limit);
                let got = ix.crossed_by((side, net), wall, &mut budget, stop);
                (got, budget.used())
            };
            let go = Stop::new();
            assert_eq!(ask(walls[0], 3000, &go), (Ok(true), 2));
            assert_eq!(ask(walls[1], 3000, &go), (Ok(true), 3000));
            assert_eq!(ask(id(3), 3000, &go), (Ok(false), 3000));
            assert_eq!(
                ask(id(3), 1500, &go).0,
                Err(BooleanError::Exhausted { limit: 1500 })
            );
            // a wall beside it that shares no crossing edge has none, on the other side too
            assert_eq!(ask(id(4), 3000, &go).0, Ok(false));
            let other = ix.crossed_by((side.other(), net), walls[0], &mut Budget::new(9), &go);
            assert_eq!(other, Ok(false));
            let stopped = Stop::new();
            stopped.set();
            assert_eq!(
                ask(walls[1], 3000, &stopped),
                (Err(BooleanError::Cancelled), 0)
            );
        }
    }

    /// Row `PF8543`: the open end of a piece along an edge, asked of a block's own top (`z = 0`,
    /// `y >= 0`) and its edge on `y = 0`, in both directions, the piece's other end held by the merge
    /// and not. A piece that leaves the edge onto the face is no end there, however little past the
    /// distance read, at 210 mm and at 2^30 mm, where the reach holds the rounding already, and
    /// however large a coordinate the feet share. On the face is within the coincidence of it: an end
    /// farther off, beside the edge, is one where the other end is held (row `PF8602`). An end that
    /// stands a rounding to either side of the reach is row `PF9087`.
    #[test]
    fn a_piece_that_leaves_the_edge_onto_the_face_has_no_open_end_there() {
        for (from, wide) in [(0.0, 1.45e-5), (0.0, 0.0), (1_073_741_614.0, 0.0)] {
            let doc = Document::default();
            let at = Frame::new(Point3::new(from, 0.0, -10.0), Vec3::Z, Vec3::X).unwrap();
            let made = block(&at, [300.0, 50.0, 10.0].map(Length::from_mm), &doc).unwrap();
            let body = &made.body;
            let ops = Operands { a: body, b: body };
            let face = body.face(made.faces.top).unwrap();
            let side = Side::A;
            let of = Of { side, face };
            let near = |p: Point3| p.y.abs() < 1e-9;
            let rim = face
                .uses()
                .map(scx_brep::Use::edge)
                .find(|e| near(e.start().point()) && near(e.end().point()))
                .unwrap();
            let read = ops.coincidence(None, None).max(wide);
            let (ix, mut budget, stop) = (bare_index(), Budget::unlimited(), Stop::new());
            let mut judged = |y: f64, z: f64| {
                let (a, b) = (
                    Point3::new(from + 200.0, 0.0, 0.0),
                    Point3::new(from + 210.0, y, z),
                );
                [false, true].map(|held| {
                    let ways = [(a, b, 1.0), (b, a, 0.0)].map(|(a, b, end)| {
                        let curve = Curve::Line(Line::new(a, b - a).unwrap());
                        let t = Extent1d::new(0.0, 1.0).unwrap();
                        let (e, b, end) = (rim.id(), &mut budget, (end, held));
                        left_at_rim(ops, &ix, of, e, &curve, t, end, wide, None, b, &stop).unwrap()
                    });
                    assert_eq!(ways[0], ways[1], "y {y:e} z {z:e} at {from}");
                    ways[0]
                })
            };
            let (none, held) = ([false, false], [false, true]);
            for z in [0.0, 0.5 * read] {
                assert_eq!(judged(read + 4e-13, z), none, "z {z:e} at {from}");
                assert_eq!(judged(1.1 * read, z), none, "z {z:e} at {from}");
            }
            assert_eq!(judged(1.5e-5, 0.0), none, "at {from}");
            assert_eq!(judged(0.0, read + 4e-13), held, "at {from}");
            // off the rim over 0.35 mm at 2^30 mm, apart from the face's foot in y alone: on the
            // face, but for the reach that is wider than the coincidence
            for (short, past) in [(1e-6, 0.5e-6), (3e-15, 1e-15)] {
                let (z, dist) = (read - short, read + past);
                let y = (dist * dist - z * z).sqrt();
                let want = if wide > 0.0 { held } else { none };
                assert_eq!(judged(y, z), want, "{short:e} at {from}");
            }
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

    /// `curve` over `[0, 1]`, no end held, judged against the net top of the unit block with the top's
    /// four edges about it: as a stage-2 span where `lying`, else as a section with `flats`.
    fn judged(curve: &Curve, lying: bool, flats: Option<&Flats>) -> Result<Verdict, BooleanError> {
        let (body, top) = netted_top(None, Document::default());
        let ops = Operands { a: &body, b: &body };
        let face = body.face(top).unwrap();
        let of = Of {
            side: Side::A,
            face,
        };
        let rims: Vec<_> = face.uses().map(scx_brep::Use::edge).collect();
        let boxes: Vec<_> = rims.iter().map(|e| e.bounding_box().unwrap()).collect();
        let mut ix = bare_index();
        ix.rims[0].insert(
            top,
            Rim {
                edges: rims.iter().map(|e| (e.id(), None)).collect(),
                level: BTreeMap::new(),
                tree: BoxTree::new(&boxes),
                worst: None,
            },
        );
        judge(
            ops,
            &ix,
            &[of],
            curve,
            Extent1d::new(0.0, 1.0).unwrap(),
            [None, None],
            lying.then(|| ops.coincidence(None, None)),
            (None, flats),
            (None, None),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    }

    fn is_undecided(v: &Result<Verdict, BooleanError>) -> bool {
        matches!(
            v,
            Err(BooleanError::Defect(BooleanDefect::UndecidedSpan { .. }))
        )
    }

    /// The quadratic Bezier curve on `p`.
    fn bezier(p: [[f64; 3]; 3]) -> Curve {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, p.to_vec(), None).unwrap()))
    }

    /// The vertical plane across the top's corner at `(0, 0)`, past it by `past`.
    fn corner_wall(past: f64) -> Plane {
        let half = 0.5_f64.sqrt() * past;
        let at = Point3::new(-half, -half, 1.0);
        Plane::new(Frame::new(at, Vec3::new(1.0, 1.0, 0.0), Vec3::Z).unwrap())
    }

    /// PF7581, review 1386Y: a stage-2 span stands up to the distance it was read at off its face, so
    /// how far the net is from its middle says nothing. The span runs from one side of the net's top to
    /// the other along the side between, `h` over or under it: undecided at each `h`, and along that
    /// side in the face. As a section whose distance from the faces' own is not known it is
    /// undecided too, at an `h` a fit may be off by.
    #[test]
    fn a_lying_span_beside_the_end_of_a_net_is_not_dropped() {
        let y = 13e-6;
        let span = |h: f64| bezier([[0.0, y, 1.0 + h], [0.5, -y, 1.0 + h], [1.0, y, 1.0 + h]]);
        for h in [5e-6, -5e-6, 2e-8] {
            let got = judged(&span(h), true, None);
            assert!(is_undecided(&got), "{h:e}: {got:?}");
            let got = judged(&span(h), false, None);
            assert!(is_undecided(&got), "section, {h:e}: {got:?}");
        }
        let got = judged(&span(0.0), true, None);
        assert!(matches!(got, Ok(Verdict::Along(Side::A, _))), "{got:?}");
    }

    /// PF7581: a piece of a section round a corner of the net's top, from beside one side to beside
    /// the next, its middle `PAST` off the second: the net's foot of it is on that side, and reads
    /// `Near`. As the crossing of two faces read as planes it is dropped where the readings' bounds
    /// leave the faces' own crossing short of the side, and undecided at the bound and past it,
    /// whichever face the bound is of. A curve with no such bound (a fitted section) is undecided,
    /// whether its band would reach the side or not; so is one between planes that do not cross.
    #[test]
    fn a_section_past_the_end_of_a_net_is_dropped_only_by_its_own_bound() {
        const PAST: f64 = 8e-7;
        let (p, q) = (
            Point3::new(-7e-6, 8.8e-6 - PAST, 1.0),
            Point3::new(1.2e-5, -8.8e-6 - PAST, 1.0),
        );
        let line = Curve::Line(Line::new(p, q - p).unwrap());
        let lid = Plane::new(Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap());
        let middle = Point3::new(2.5e-6, -PAST, 1.0);
        let wall = Plane::new(Frame::new(middle, (q - p).cross(Vec3::Z), Vec3::Z).unwrap());
        let read = |gaps: [f64; 2]| Flats {
            planes: [lid, wall],
            gaps,
        };
        let both = 0.5_f64.sqrt();
        for (gap, dropped) in [
            (0.0, true),
            (0.5 * PAST, true),
            (PAST - 1e-10, true),
            (PAST, false),
            (PAST + 1e-10, false),
            (3.0 * PAST, false),
        ] {
            for gaps in [[gap, 0.0], [0.0, gap], [both * gap, both * gap]] {
                let got = judged(&line, false, Some(&read(gaps)));
                if dropped {
                    assert!(matches!(got, Ok(Verdict::Drop)), "{gaps:?}: {got:?}");
                } else {
                    assert!(is_undecided(&got), "{gaps:?}: {got:?}");
                }
            }
        }
        let [a, b] = [p, q].map(|p| [p.x, p.y, p.z]);
        for (what, x) in [("beyond", PAST), ("reaching", 0.01 * PAST)] {
            let fit = bezier([a, [2.5e-6, PAST - 2.0 * x, 1.0], b]);
            let got = judged(&fit, false, None);
            assert!(is_undecided(&got), "{what}: {got:?}");
        }
        let level = Flats {
            planes: [lid, lid],
            gaps: [0.0; 2],
        };
        assert!(is_undecided(&judged(&line, false, Some(&level))));
    }

    /// The bound is of the point asked: a curve moved off the planes' line by `d` may pass the
    /// faces' crossing by `d` more. And a foot whose side the boundary did not tell decides nothing,
    /// however far the net is.
    #[test]
    fn a_moved_section_and_an_unread_uv_are_not_past_the_end_of_a_net() {
        let (body, top) = netted_top(None, Document::default());
        let of = Of {
            side: Side::A,
            face: body.face(top).unwrap(),
        };
        let lid = Plane::new(Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap());
        let past = |side: Option<UvSide>, middle: Point3, wall: f64| {
            let flats = Flats {
                planes: [lid, corner_wall(wall)],
                gaps: [0.0; 2],
            };
            let (mut b, stop) = (Budget::unlimited(), Stop::new());
            past_net_end(side, of, middle, Some(&flats), 1e-13, &mut b, &stop).unwrap()
        };
        let half = 0.5_f64.sqrt() * 2e-6;
        let middle = Point3::new(-half, -half, 1.0);
        let near = Some(UvSide::Near);
        assert!(past(near, middle, 2e-6));
        // the planes' line 0.9e-6, then 2.1e-6, nearer the corner than the point asked of
        assert!(past(near, middle, 1.1e-6));
        assert!(!past(near, middle, -0.1e-6));
        assert!(!past(None, middle, 2e-6));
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
mod dip_depth_tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

    use scx_brep::Document;
    use scx_curve::Curve;
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::Aim;
    use scx_testkit::bodies::made::block;

    use super::{Dip, curve_surface_gap, dip_depth, dip_stretch};
    use crate::geom::{Operands, Side};

    /// The class of the dip about `u = 0` of the edge `z = -(1 - u^2) (at0 + more u^2)` into the
    /// top, `z = 0`, of a block 20 wide, crossing it at `u = 1` and `-1` alone.
    fn class(at0: f64, more: f64) -> Dip {
        let doc = Document::default();
        let corner = Frame::new(Point3::new(0.0, 0.0, -20.0), Vec3::Z, Vec3::X).unwrap();
        let made = block(&corner, [Length::from_mm(20.0); 3], &doc).unwrap();
        let (body, top) = (made.body, made.faces.top);
        let ops = Operands { a: &body, b: &body };
        let a = 0.5 * ops.capture();
        // The quartic's Bezier heights over `u` from -1.5 to 1.5: the mean of `x^2` and of
        // `x^4` over the ways to pick 1.5 and -1.5 (the blossom).
        let points = (0..5_i32)
            .map(|i| {
                let ends: Vec<f64> = (0..4).map(|k| if k < i { 1.5 } else { -1.5 }).collect();
                let pairs: f64 = (0..4)
                    .flat_map(|k| (k + 1..4).map(move |l| (k, l)))
                    .map(|(k, l)| ends[k] * ends[l])
                    .sum::<f64>()
                    / 6.0;
                let all: f64 = ends.iter().product();
                let z = -at0 + (at0 - more) * pairs + more * all;
                [10.0 + a * 0.25 * ends.iter().sum::<f64>(), 10.0, z]
            })
            .collect();
        let knots = KnotVector::new(4, [[0.0; 5], [1.0; 5]].concat()).unwrap();
        let e = Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into());
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let face = body.face(top).unwrap();
        let edge = body.edges().next().unwrap();
        let on = dip_stretch(
            face,
            Side::A,
            &e,
            &over,
            0.5,
            ops.capture(),
            &mut budget,
            &stop,
        )
        .unwrap()
        .unwrap_or_else(|| panic!("{at0} {more}: no stretch"));
        assert!(
            on.min() < 1.0 / 6.0 + 1e-3 && on.max() > 5.0 / 6.0 - 1e-3,
            "{on:?}"
        );
        let zone = Aim::Against(1e-5);
        let proved = curve_surface_gap(&e, &on, face.surface(), zone, &mut budget, &stop).unwrap();
        let near = (e.point(0.5), a);
        let got = dip_depth(
            ops,
            Side::B,
            edge,
            &e,
            &on,
            face,
            near,
            proved,
            &mut budget,
            &stop,
        );
        assert!(budget.used() < 1 << 18, "{} units", budget.used());
        got.unwrap()
    }

    /// Row PF7383: a dip shallowest at its middle, 1e-15, and 1e-9 deep beside it, is no exact
    /// touch; one nowhere deeper than rounding ends the search, never as a lens proved there.
    #[test]
    fn a_dip_is_classed_by_its_whole_stretch_and_one_at_rounding_ends() {
        assert_eq!(class(1e-15, 4e-9), Dip::Under);
        // Deepest at the middle. Not a parabola: the walk's first step ends at its crossing to the
        // last bit, and the next one runs off this edge.
        assert_eq!(class(2e-12, 1e-12), Dip::Under);
        let least = class(2e-15, 1e-15);
        assert!(matches!(least, Dip::Exact | Dip::Unread), "{least:?}");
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
            proofs: scx_num::cert::Proofs::Prove,
            sides: scx_ssi::general::SideReach::Half,
            crossings: Vec::new(),
        }
    }

    /// An answer that charges `units` and counts its calls.
    fn traced(
        calls: &mut u32,
        units: u64,
        budget: &mut Budget,
    ) -> Result<
        (
            Traced,
            Option<scx_num::cert::Owed>,
            Option<scx_num::cert::Basis>,
        ),
        SsiError,
    > {
        *calls += 1;
        budget.charge(units)?;
        Ok((Traced::default(), None, None))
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

/// Row `PF6816`: a seam's crossing of a rim, read as the touch of the seam's start
/// ([`corner_of`]), ends the section of either of the rim's faces, whichever has the lower
/// number.
#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod seam_corner_tests {
    use scx_brep::Document;
    use scx_num::budget::{Budget, Stop};
    use scx_num::vector3d::Point3;
    use scx_surface::Surface;

    use super::{Of, corner_of};
    use crate::boolean::interfere;
    use crate::contact::On;
    use crate::geom::{Operands, Side};
    use crate::tests::seam_on_rim::{tilted, wedge};

    #[test]
    fn a_seams_touch_on_a_rim_ends_the_section_of_either_face() {
        let doc = Document::default();
        let cylinder = tilted(doc);
        let wall = cylinder
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        for upper_first in [true, false] {
            let (wedge, faces) = wedge(upper_first, doc);
            let ops = Operands {
                a: &wedge,
                b: &cylinder,
            };
            let met = interfere(ops, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let near: Vec<usize> = (0..met.points.len()).collect();
            // the seam crosses the rim 5e-5 from its start, on the x axis
            let crossing = met.touches.first().unwrap().at;
            assert!(crossing.distance(Point3::new(5e-5, 0.0, 0.0)) < 1e-7);
            let ends = faces.map(|f| {
                let of = [
                    Of {
                        side: Side::A,
                        face: wedge.face(f).unwrap(),
                    },
                    Of {
                        side: Side::B,
                        face: wall,
                    },
                ];
                corner_of([&met.points, &[]], &near, &of, crossing, 1e-6, &met.touches)
            });
            let [Some((i, by)), Some((j, _))] = ends else {
                panic!("upper first {upper_first}: {ends:?}");
            };
            assert_eq!(i, j, "upper first {upper_first}");
            assert!((by - 5e-5).abs() < 2e-6, "upper first {upper_first}: {by}");
            let on = met.points.get(i).map(|q| q.on[1].as_slice());
            assert!(
                matches!(on, Some([On::Vertex(_), ..])),
                "upper first {upper_first}: {on:?}"
            );
        }
    }
}

/// Rows `PF6984`, `PF7069`: a loose branch that ends where the surfaces touch and has no refit is
/// kept as traced ([`Found::traced`]), its pcurves held to the surfaces' domains.
#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod kept_at_touch_tests {
    use std::sync::Arc;

    use scx_curve::Curve2;
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Basis, DecisionSite, Owed, Site};
    use scx_num::extent2d::Extent2d;
    use scx_num::units::{Accuracy, Length, Resolution};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_ssi::SsiError;
    use scx_ssi::general::{
        self, Branch, CurveBound, End, Ends, Node, NodeKind, OnSurface, Traced,
    };
    use scx_surface::Surface;

    use super::Found;

    /// The bilinear patch over the unit square: `o + u x + v y`.
    fn patch(o: [f64; 3], x: [f64; 3], y: [f64; 3]) -> Surface {
        let kv = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let at = |u: f64, v: f64| core::array::from_fn(|i| o[i] + u * x[i] + v * y[i]);
        let net = vec![at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(1.0, 1.0)];
        NurbsSurface::new(kv(), kv(), Net::new(2, 2, net).unwrap(), None)
            .unwrap()
            .into()
    }

    /// Two flat squares 2e-5 apart, parallel everywhere, so no span between them solves. The
    /// branch lies on the lower one at `y` (a cubic's controls over `x`), its image on the upper
    /// 2e-5 off, as its certificate states, and the certificate states the curve 1e-3 from
    /// the surfaces: a debt of the touch.
    fn traced(y: [f64; 4]) -> Result<Found, SsiError> {
        let (x, up) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let flat = patch([0.0; 3], x, up);
        let above = patch([0.0, 0.0, 2e-5], x, up);
        // a certificate, from a wall that crosses the lower square
        let wall = patch([0.0, 0.5, -0.5], x, [0.0, 0.0, 1.0]);
        let res = Resolution::DEFAULT;
        let acc = Accuracy::new(res.zone()).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let mut met: Traced = general::intersect(
            &flat,
            &unit,
            &wall,
            &unit,
            [acc; 2],
            res,
            res.approx(),
            &mut budget,
            &stop,
        )
        .unwrap();
        let mut certificate = met.branches[0].certificate.clone();
        certificate.curve = CurveBound::ToSurfaces(Length::from_mm(1e-3));
        certificate.on_surface = [
            OnSurface::Within(Length::ZERO),
            // over the distance, as a certificate's bound is
            OnSurface::Within(Length::from_mm(2e-5 + 1e-12)),
        ];
        certificate.walls = None;
        certificate.read = None;
        let kv = || KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap();
        let xs = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
        let space = (0..4).map(|i| [xs[i], y[i], 0.0]).collect();
        let uv = (0..4).map(|i| [xs[i], y[i]]).collect();
        let p = Curve2::Nurbs(Arc::new(NurbsCurve::new(kv(), uv, None).unwrap()));
        let node = |i: usize| Node {
            point: Point3::new(xs[i], y[i], 0.0),
            uv: [Point2::new(xs[i], y[i].max(0.0)); 2],
            kind: NodeKind::Tangent,
            owed: None,
        };
        met.nodes = vec![node(0), node(3)];
        met.branches = vec![Branch {
            curve: Arc::new(NurbsCurve::new(kv(), space, None).unwrap()),
            pcurves: [p.clone(), p],
            ends: Ends::Open {
                start: End::Node(0),
                end: End::Node(1),
            },
            certificate,
        }];
        let decided = Some(Site::Decision(DecisionSite::MarchCert).basis());
        Found::traced(
            met,
            res,
            [[None; 2]; 2],
            [&flat, &above],
            (None, decided, false),
            &mut budget,
            &stop,
        )
    }

    /// Controls past the side by rounding: kept, at the debt the certificate states, owing the
    /// tangent proof. The same branch grazing the side with its controls 8.3e-5 past it: held
    /// there its images stand 6.25e-5 off the curve, which the debt does not answer for, and it
    /// is refused at its start.
    #[test]
    fn a_branch_kept_at_a_touch_keeps_its_debt_and_refuses_a_moved_image() {
        let found = traced([0.0, -1e-17, -1e-17, 0.0]).unwrap();
        let [Some(m)] = found.sampled.as_slice() else {
            panic!("{:?}", found.sampled)
        };
        assert!((m.mm() - 1e-3).abs() < 1e-15, "{}", m.mm());
        let owed = Owed::TangentContact;
        assert!(matches!(m.basis, Basis::Sampled { owed: o } if o == owed));

        let graze = [1e-3 / 4.0, -1e-3 / 12.0, -1e-3 / 12.0, 1e-3 / 4.0];
        let Err(SsiError::Uncertified { at }) = traced(graze).map(|f| f.sampled) else {
            panic!("a moved image taken")
        };
        assert!(at.distance(Point3::new(0.0, 1e-3 / 4.0, 0.0)) < 1e-12);
    }
}

#[cfg(test)]
mod leaves_over_tests {
    #![allow(clippy::unwrap_used)]

    use scx_brep::{Document, EdgeShape};
    use scx_curve::{Circle, Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::math::TWO_PI;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::Surface;
    use scx_testkit::bodies::made;

    use super::leaves_over;

    /// A curve that starts inside a rod's wall leaves over its rim only where its end is told to
    /// be outside: one that ends on the wall, an ulp to either side of it, is on neither side.
    #[test]
    fn an_end_on_the_wall_to_rounding_has_not_left_over_it() {
        let mm = Length::from_mm;
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::Y).unwrap();
        let rod = made::cylinder(&frame, mm(5.0), mm(20.0), &Document::default())
            .unwrap()
            .body;
        let wall = (rod.faces())
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let rim = (rod.edges())
            .find(|e| {
                matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                    if c.frame().origin().z > 10.0)
            })
            .unwrap();
        let at = |x: f64| Point3::new(x, 0.0, 20.0);
        let curve = Curve::Line(Line::new(at(0.0), Vec3::X).unwrap());
        let leaves = |from: f64, to: f64| {
            let t = Extent1d::spanning(from, to).unwrap();
            leaves_over(wall, rim, &curve, (&t, [to < from, from < to]), at(from))
        };
        let inside = 5.0 - 8e-6;
        assert!(leaves(inside, 5.0 + 1e-6));
        assert!(leaves(5.0 + 1e-6, inside));
        assert!(!leaves(inside, 5.0 - 1e-6));
        for end in [5.0_f64.next_down(), 5.0, 5.0_f64.next_up()] {
            assert!(!leaves(inside, end), "{end:?}");
            assert!(!leaves(end, inside), "{end:?}");
            assert!(!leaves(end, 5.0 + 1e-6), "{end:?}");
        }
    }

    /// 1235Q: a line that stays outside a wall of radius 1e6 all along, its feet on the wall
    /// rounded by more than its ends stand off it. `x^2 + (y - R)^2 - R^2` on the line
    /// `y = 1e-9 x - 1e-12` is `(x - 1e-3)^2 + 1e-6 + y^2` to 1e-12, so it leaves nothing. One that
    /// does pass through that wall is still told.
    #[test]
    fn a_line_beside_a_great_wall_has_not_left_over_it() {
        let mm = Length::from_mm;
        let r = 1e6;
        let frame = Frame::new(Point3::new(0.0, r, 0.0), Vec3::Z, -Vec3::Y).unwrap();
        let rod = made::cylinder(&frame, mm(r), mm(20.0), &Document::default())
            .unwrap()
            .body;
        let wall = (rod.faces())
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let rim = (rod.edges())
            .find(|e| {
                matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                    if c.frame().origin().z < 10.0)
            })
            .unwrap();
        let leaves = |p: Point3, q: Point3| {
            let way = (q - p).normalized().unwrap().as_vec();
            let curve = Curve::Line(Line::new(p, way).unwrap());
            let t = Extent1d::new(0.0, p.distance(q)).unwrap();
            leaves_over(wall, rim, &curve, (&t, [false, true]), p)
        };
        let (p, q) = (Point3::new(0.0, -1e-12, 0.0), Point3::new(2e-3, 1e-12, 0.0));
        assert!(!leaves(p, q));
        assert!(!leaves(q, p));
        let (inside, outside) = (Point3::new(0.0, 8e-6, 0.0), Point3::new(0.0, -1e-6, 0.0));
        assert!(leaves(inside, outside));
        assert!(leaves(outside, inside));
    }

    /// The rod of radius 5 on z, its wall and its rim at z = 0, asked of the piece `t` of `curve`
    /// beside the rim's point (5, 0, 0).
    fn by_the_rim(curve: &Curve, t: [f64; 2], open: [bool; 2]) -> bool {
        let mm = Length::from_mm;
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, -Vec3::X).unwrap();
        let rod = made::cylinder(&frame, mm(5.0), mm(20.0), &Document::default())
            .unwrap()
            .body;
        let wall = (rod.faces())
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let rim = (rod.edges())
            .find(|e| {
                matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                    if c.frame().origin().z < 10.0)
            })
            .unwrap();
        let t = Extent1d::new(t[0], t[1]).unwrap();
        leaves_over(wall, rim, curve, (&t, open), Point3::new(5.0, 0.0, 0.0))
    }

    /// 1239L: the line `(5 - 1e-6, s, 0)` is `s^2 / 10 - 1e-6` over the wall, so it crosses at
    /// `s = +-sqrt(1e-5)`, 3.162e-3. A piece past that crossing has not left over the wall, though
    /// the line's foot by the rim's point, at `s = 0`, is inside; one that holds it has. Run either
    /// way, with the other end on the rim or open too. A piece open at both ends leaves only with
    /// a crossing either side of the place between them.
    #[test]
    fn a_piece_past_the_lines_crossing_has_not_left_over_the_wall() {
        let line =
            |way: Vec3| Curve::Line(Line::new(Point3::new(5.0 - 1e-6, 0.0, 0.0), way).unwrap());
        let (on, back) = (line(Vec3::Y), line(-Vec3::Y));
        let asked = |[a, b]: [f64; 2], [p, q]: [bool; 2]| {
            let told = by_the_rim(&on, [a, b], [p, q]);
            assert_eq!(
                told,
                by_the_rim(&back, [-b, -a], [q, p]),
                "{a} {b}, reversed"
            );
            told
        };
        for open in [[true, true], [false, true], [true, false]] {
            assert!(!asked([0.004, 0.006], open), "{open:?}");
        }
        // over the crossing: the place at the foot, and at the piece's end nearer it
        assert!(asked([0.0, 0.006], [false, true]));
        assert!(asked([0.002, 0.006], [false, true]));
        assert!(!asked([0.002, 0.006], [true, true]));
        assert!(!asked([0.0, 0.002], [false, true]));
        // over both crossings
        assert!(asked([-0.006, 0.006], [true, true]));
        assert!(!asked([-0.002, 0.006], [true, true]));
    }

    /// The same of a circle, whose foot is read in the piece's own turn. It has radius 1, stands
    /// beside the rod and dips 1e-6 into it at the rim's point: at the angle `a` from there it is
    /// `(1 / 2 + 1 / 10) a^2 - 1e-6` over the wall, so it crosses at 1.291e-3 either way.
    #[test]
    fn a_circles_piece_is_read_in_its_own_turn() {
        let frame = Frame::new(Point3::new(6.0 - 1e-6, 0.0, 0.0), Vec3::Z, -Vec3::X).unwrap();
        let circle =
            Curve::Circle(Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap());
        for turn in [-TWO_PI, 0.0, TWO_PI, 2.0 * TWO_PI] {
            let asked =
                |a: f64, b: f64, open: [bool; 2]| by_the_rim(&circle, [turn + a, turn + b], open);
            assert!(asked(-0.002, 0.002, [true, true]), "{turn}");
            assert!(asked(0.0, 0.002, [false, true]), "{turn}");
            assert!(asked(-0.002, 0.0, [true, false]), "{turn}");
            assert!(asked(0.0005, 0.002, [false, true]), "{turn}");
            assert!(asked(-0.002, -0.0005, [true, false]), "{turn}");
            for open in [[true, true], [false, true], [true, false]] {
                assert!(!asked(0.0015, 0.002, open), "{turn} {open:?}");
                assert!(!asked(-0.002, -0.0015, open), "{turn} {open:?}");
            }
        }
    }
}

#[cfg(test)]
mod flat_tests {
    use scx_num::vector3d::Vec3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::flat_within;

    /// A bilinear net flat but for one corner `off` over the others' plane, held as stored
    /// numerators over the weights.
    fn net(off: f64, weights: [f64; 4]) -> NurbsSurface<3> {
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [
            [0.0, 0.0, 0.1],
            [0.0, 1.0, 0.1],
            [1.0, 0.0, 0.1],
            [1.0, 1.0, 0.1 + off],
        ];
        let stored = core::array::from_fn::<_, 4, _>(|i| points[i].map(|x| x * weights[i]));
        NurbsSurface::from_homogeneous(
            knots(),
            knots(),
            Net::new(2, 2, stored.to_vec()).unwrap(),
            Net::new(2, 2, weights.to_vec()).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn a_net_is_flat_within_its_farthest_control_point() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        for weights in [[1.0; 4], [1.0, 3.0, 0.7, 5.0]] {
            for off in [9e-6, -9e-6] {
                assert!(flat_within(&net(off, weights), up, 1e-5));
            }
            for off in [1.1e-5, -1.1e-5] {
                assert!(!flat_within(&net(off, weights), up, 1e-5));
            }
            // the direction's length does not count
            assert!(!flat_within(&net(1.1e-5, weights), up * 0.5, 1e-5));
            assert!(flat_within(&net(9e-6, weights), up * 2.0, 1e-5));
        }
    }
}

#[cfg(test)]
mod end_tests {
    #![allow(clippy::unwrap_used)]

    use super::{EdgeShape, FaceId, On, end_beside, runs_on_past};
    use core::f64::consts::PI;
    use scx_brep::Document;
    use scx_curve::{Circle, Curve, Line};
    use scx_num::budget::Budget;
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath::{cos, sin};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_testkit::bodies::made::{block, cylinder};

    const REACH: f64 = 1e-5;

    fn unit(sense: Sense) -> Curve {
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        Curve::Circle(Circle::new(f, Length::from_mm(1.0), sense).unwrap())
    }

    /// Row PF9751 (review 1330B): a rim open by 1.2e-5 at the angle pi. From the far side, level with
    /// both ends along the tangent there, neither is the piece's end, whichever way it goes. Beside the gap it
    /// is the end the rim comes to that way, though the other is as near, and a stand-off from the
    /// rim, 1.7e-5 off it or along its axis, does not hide it. Past the reach along the rim it is none.
    /// The same on a circle run the other way round.
    #[test]
    fn a_rims_end_is_the_one_beside_the_place_not_across_the_circle() {
        for (sense, down, up) in [(Sense::Forward, 1, 0), (Sense::Reversed, 0, 1)] {
            let rim = unit(sense);
            let t = Extent1d::new(-PI + 4e-6, PI - 8e-6).unwrap();
            let end =
                |x: f64, y: f64, z: f64, out| end_beside(&rim, t, Point3::new(x, y, z), out, REACH);
            for x in [1.0, 1.000_017, 0.999_983] {
                let across = [end(x, 0.0, 0.0, -Vec3::Y), end(x, 0.0, 0.0, Vec3::Y)];
                assert_eq!(across, [None, None], "{sense:?} {x}");
                for z in [0.0, 1.7e-5] {
                    let beside = [end(-x, 0.0, z, -Vec3::Y), end(-x, 0.0, z, Vec3::Y)];
                    assert_eq!(beside, [Some(down), Some(up)], "{sense:?} {x} {z}");
                }
                for y in [3e-5, -3e-5] {
                    let past = [end(-x, y, 0.0, -Vec3::Y), end(-x, y, 0.0, Vec3::Y)];
                    assert_eq!(past, [None, None], "{sense:?} {x} {y}");
                }
            }
            // a third of a turn: at its finish it is that end one way, and none the other
            let third = Extent1d::new(0.0, 2.0 * PI / 3.0).unwrap();
            let onward = |t: f64| Vec3::new(-sin(t), sense.sign() * cos(t), 0.0);
            let from = |t: f64, out| end_beside(&rim, third, rim.point(t), out, REACH);
            let (mid, last) = (third.mid(), third.max());
            assert_eq!(
                [from(mid, onward(mid)), from(mid, -onward(mid))],
                [None, None]
            );
            assert_eq!(
                [from(last, onward(last)), from(last, -onward(last))],
                [Some(1), None]
            );
        }
    }

    /// The same on a line, whose direction is not of unit length.
    #[test]
    fn a_lines_end_is_the_one_it_comes_to_that_way() {
        let l = Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::X * 4.0).unwrap());
        let t = Extent1d::new(0.0, 1.0).unwrap();
        let end = |x: f64, out| end_beside(&l, t, Point3::new(x, 1.7e-5, 0.0), out, REACH);
        assert_eq!([end(4.0, Vec3::X), end(4.0, -Vec3::X)], [Some(1), None]);
        assert_eq!([end(0.0, Vec3::X), end(0.0, -Vec3::X)], [None, Some(0)]);
        assert_eq!(
            [end(4.000_009, Vec3::X), end(4.000_02, Vec3::X)],
            [Some(1), None]
        );
    }

    /// A closed edge runs on past a place inside it whatever way is asked, as past its vertex; an open one
    /// only along itself.
    #[test]
    fn a_closed_edge_runs_on_whichever_way_is_asked() {
        let doc = Document::default();
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let rod = cylinder(&f, mm(1.0), mm(2.0), &doc).unwrap().body;
        let cube = block(&f, [mm(1.0); 3], &doc).unwrap().body;
        for (body, closed) in [(&rod, true), (&cube, false)] {
            let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
            let mut read = 0;
            for e in body.edges() {
                let [v, w] = e.ends();
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    continue;
                };
                if (v == w) != closed {
                    continue;
                }
                let on = On::Edge {
                    edge: e.id(),
                    t: interval.mid(),
                };
                let along = curve.point(interval.max()) - curve.point(interval.min());
                for (out, open) in [(Vec3::Z, along.x == 0.0 && along.y == 0.0), (along, true)] {
                    if out.length() == 0.0 {
                        continue;
                    }
                    let on = runs_on_past(body, &faces, &on, out, &mut Budget::unlimited());
                    assert_eq!(on.unwrap(), Some(closed || open));
                    read += 1;
                }
            }
            assert!(read > 0);
        }
    }
}

/// Row `PF10280`: where a wall's window goes out at a crossing of its rim with the other wall's.
#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod rim_run_tests {
    use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4};

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::{Frame, Sense};
    use scx_num::math::Affine;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Cone, Cylinder, Surface};
    use scx_testkit::bodies::made;
    use scx_testkit::relations::{mirrored, turned};

    use super::{on_a_ruling, runs_along_rim};
    use crate::BooleanOp;
    use crate::contact::On;
    use crate::geom::{Operands, Side};

    fn rod(o: Vec3, z: Vec3, x: Vec3) -> Surface {
        let frame = Frame::new(Point3::ORIGIN + o, z, x).unwrap();
        let rod = Cylinder::new(frame, Length::from_mm(1.0), Sense::Forward);
        Surface::Cylinder(rod.unwrap())
    }

    fn asked(wall: &Surface, other: &Surface, by: &Affine) -> bool {
        let [a, b] = [wall, other].map(|s| s.transformed(by).unwrap().0);
        runs_along_rim(&a, &b, by.apply(Point3::ORIGIN), 1e-5, 1e-5)
    }

    #[test]
    fn a_section_runs_along_a_rim_by_the_walls_and_not_their_charts() {
        let wall = rod(Vec3::X * -1.0, Vec3::Z, Vec3::X);
        let s = FRAC_1_SQRT_2;
        let (a, u) = (Vec3::new(0.5, 0.5, -s), Vec3::new(0.5, 0.5, s));
        // one cone in both charts, its normal the wall's axis: the section runs along the rim
        let flat = |half: f64, sense: Sense| {
            let frame = Frame::new(Point3::ORIGIN - u, a, u).unwrap();
            Surface::Cone(Cone::new(frame, Length::from_mm(1.0), half, sense).unwrap())
        };
        // a rod as flat to it, one that crosses the rim steeply, and two whose normals are the
        // wall's own, to a hair or in full
        let level = rod(Vec3::Z * -1.0, Vec3::X, Vec3::Z);
        let steep = rod(Vec3::new(-0.6, -0.8, 0.0), Vec3::Z, Vec3::X);
        let beside = rod(Vec3::X, Vec3::Z, Vec3::X);
        let hair = Vec3::new(-1.0, 0.0, 1e-6);
        let nearly = rod(hair * hair.length().recip(), Vec3::Y, Vec3::X);
        for by in [Affine::IDENTITY, turned().affine, mirrored().affine] {
            for (half, sense) in [(FRAC_PI_4, Sense::Forward), (-FRAC_PI_4, Sense::Reversed)] {
                assert!(asked(&wall, &flat(half, sense), &by), "{sense:?}");
                // the other cone through the point, its normal square to the wall's axis
                assert!(!asked(&wall, &flat(-half, sense), &by), "{sense:?}");
            }
            assert!(asked(&wall, &level, &by));
            for other in [&steep, &beside, &nearly] {
                assert!(!asked(&wall, other, &by), "{other:?}");
            }
        }
    }

    #[test]
    fn a_half_rods_flat_side_is_a_ruling_and_its_arc_is_not() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let rod = made::cylinder(&Frame::WORLD, mm(1.0), mm(2.0), &doc).unwrap();
        let at = Frame::new(Point3::new(-2.0, 0.25, -1.0), Vec3::Z, Vec3::X).unwrap();
        let block = made::block(&at, [mm(4.0); 3], &doc).unwrap();
        let mut plain = PlainCx::new();
        let half = crate::boolean(
            &rod.body,
            &block.body,
            BooleanOp::Intersect,
            &mut plain.cx(&doc),
        );
        let half = half.unwrap().body;
        let ops = Operands {
            a: &half,
            b: &block.body,
        };
        let wall = half
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let wall = wall.unwrap();
        let mut told = [0, 0];
        for u in wall.uses() {
            let e = u.edge();
            let level = (e.start().point().z - e.end().point().z).abs() < 1e-9;
            let on = [On::Edge {
                edge: e.id(),
                t: 0.5,
            }];
            let seam = e.fins().filter(|f| f.face == wall.id()).count() == 2;
            assert_eq!(
                on_a_ruling(ops, Side::A, wall.id(), &on),
                !level && !seam,
                "{e:?}"
            );
            if let Some(n) = told.get_mut(usize::from(level)) {
                *n += usize::from(!seam);
            }
        }
        assert!(told.iter().all(|&n| n >= 2), "{told:?}");
    }
}

/// Row `PF11101`: which edges have no crossing with a wall because they turn with it.
#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod turning_edge_tests {
    use std::sync::Arc;

    use scx_brep::Document;
    use scx_curve::{Circle, Curve};
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::Proofs;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Procedural, Revolution, Surface};
    use scx_testkit::bodies::made::wire;

    use super::{FINE, Index, surface_crossings, turns_with};
    use crate::contact::Touched;
    use crate::error::BooleanError;
    use crate::geom::{Operands, Side};
    use crate::tests::flat_walls::sheet;

    const HALF: f64 = core::f64::consts::PI;

    fn knots(v: &[f64]) -> KnotVector {
        KnotVector::new(1, v.to_vec()).unwrap()
    }

    /// The crossings of `edge` with the face of `wall` over the box from `lo` to `hi`.
    fn crossings(
        edge: &Curve,
        over: [f64; 2],
        (wall, lo, hi): (Surface, [f64; 2], [f64; 2]),
    ) -> Vec<Point3> {
        let doc = Document::default();
        let a = wire(edge, Extent1d::new(over[0], over[1]).unwrap(), &doc).unwrap();
        let (draft, face) = sheet(wall, lo, hi);
        let b = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let ops = Operands { a: &a, b: &b };
        let ix = Index::of(ops, &Touched::default(), (&[], &[], &[]), Proofs::Prove);
        let ed = a.edges().next().unwrap();
        let other = b.face(face).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        surface_crossings(ops, &ix, (Side::A, ed), other, false, &mut budget, &stop).unwrap()
    }

    /// Three strips in one net, the face on the last alone: an edge that lies on the first strip, off
    /// the face, crosses the last. Its nearest places on the net as a whole are all on the first.
    #[test]
    fn an_edge_along_another_sheet_of_the_wall_s_net_keeps_its_crossing() {
        let arch = [[-1.0, 0.0, 0.0], [0.0, 2e-4, 0.0], [1.0, 0.0, 0.0]];
        let arch = NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            arch.to_vec(),
            None,
        );
        let arch = Curve::Nurbs(Arc::new(arch.unwrap()));
        let circle = Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
        for g in [2.0, 0.0] {
            let rows = [(-2.0, 0.0), (2.0, 0.0), (g, 0.1), (-g, -0.1)];
            let points = rows.iter().flat_map(|&(x, z)| [[x, -2.0, z], [x, 2.0, z]]);
            let net = NurbsSurface::new(
                knots(&[0.0, 0.0, 1.0, 2.0, 3.0, 3.0]),
                knots(&[-2.0, -2.0, 2.0, 2.0]),
                Net::new(4, 2, points.collect()).unwrap(),
                None,
            );
            let wall = Surface::Nurbs(Arc::new(net.unwrap()));
            for (edge, over, at) in [
                (&arch, [0.0, 1.0], Point3::new(0.0, 1e-4, 0.0)),
                (
                    &Curve::Circle(circle),
                    [0.0, HALF],
                    Point3::new(0.0, 1.0, 0.0),
                ),
            ] {
                let face = (wall.clone(), [2.1, -1.5], [2.9, 1.5]);
                let got = crossings(edge, over, face);
                assert_eq!(got.len(), 1, "{g}: {got:?}");
                assert!((got[0] - at).length() < 1e-7, "{g}: {got:?}");
            }
        }
    }

    /// The wall a slanting line from `(1, 0, 0)` to `(2, 0, 1)` turns about z, in `spans` spans.
    fn cone(spans: u32) -> Procedural {
        let n = f64::from(spans);
        let inner = (0..=spans).map(|i| f64::from(i) / n);
        let all: Vec<f64> = [0.0]
            .into_iter()
            .chain(inner.clone())
            .chain([1.0])
            .collect();
        let points = inner.map(|t| [1.0 + t, 0.0, t]).collect();
        let line = NurbsCurve::new(knots(&all), points, None).unwrap();
        let whole = Extent1d::new(0.0, 1.0).unwrap();
        let line = Curve::Nurbs(Arc::new(line));
        let turned = Revolution::new(&line, whole, Point3::ORIGIN, Vec3::Z).unwrap();
        Procedural::new(turned).unwrap()
    }

    fn net_of(wall: &Procedural) -> Surface {
        Surface::Nurbs(Arc::clone(wall.shared_net()))
    }

    fn ring(centre: Point3, normal: Vec3, radius: f64) -> Circle {
        let frame = Frame::new(centre, normal, Vec3::X).unwrap();
        Circle::new(frame, Length::from_mm(radius), Sense::Forward).unwrap()
    }

    /// The quarter of [`ring`] about z at `(0, 0, 0.5)` as one rational span, its last point `off` too
    /// high.
    fn quarter(radius: f64, off: f64) -> Curve {
        let points = vec![
            [radius, 0.0, 0.5],
            [radius, radius, 0.5],
            [0.0, radius, 0.5 + off],
        ];
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let weights = vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0];
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(knots, points, Some(weights)).unwrap(),
        ))
    }

    fn turns(edge: &Curve, wall: &Surface, budget: &mut Budget) -> Result<bool, BooleanError> {
        turns_with(
            edge,
            wall,
            Length::from_mm(1e-5 * FINE),
            budget,
            &Stop::new(),
        )
    }

    /// Off the axis or leaning by more than the resolution, a circle may cross the wall, and is no
    /// such edge; whether it lies on the wall is not asked. The same of the wall as a net.
    #[test]
    fn a_circle_turns_with_a_wall_only_about_its_axis() {
        let up = Point3::new(0.0, 0.0, 0.5);
        let wall = cone(1);
        for wall in [net_of(&wall), Surface::Procedural(Arc::new(wall))] {
            for (centre, normal, want) in [
                (up, Vec3::Z, true),
                (up, Vec3::Z * -1.0, true),
                (Point3::new(1e-9, 0.0, 0.5), Vec3::Z, true),
                (Point3::new(1e-8, 0.0, 0.5), Vec3::Z, false),
                (up, Vec3::new(1e-9, 0.0, 1.0), true),
                (up, Vec3::new(1e-8, 0.0, 1.0), false),
                (up, Vec3::X + Vec3::Z, false),
            ] {
                for radius in [1.5, 1.7] {
                    let edge = Curve::Circle(ring(centre, normal, radius));
                    let got = turns(&edge, &wall, &mut Budget::unlimited());
                    assert_eq!(got, Ok(want), "{centre:?} {normal:?}");
                }
            }
            for (off, want) in [(0.0, true), (1e-9, true), (1e-8, false), (1e-3, false)] {
                let got = turns(&quarter(1.5, off), &wall, &mut Budget::unlimited());
                assert_eq!(got, Ok(want), "{off}");
            }
        }
    }

    /// A net of two spans, each almost half a turn about z at radius `1/128`, whose last point is `e` too
    /// far out: every point fits the others, and between them the wall is 2e-5 off the circle to both
    /// sides, crossing it. It is no revolved wall, along either parameter; without the fault it is.
    #[test]
    fn a_circle_crosses_a_net_that_only_its_points_read_as_revolved() {
        let r: f64 = 1.0 / 128.0;
        let x = r / 131_072.0;
        let y = (r * r - x * x).sqrt();
        let net = |e: f64| {
            let u = -4.0 * x;
            let v = -((r + e) * (r + e) - u * u).sqrt();
            let (a, b) = (0.5 * (u + x), 0.5 * (v + y));
            let m = a * a + b * b;
            let rows = [
                (x, -y, 1.0),
                (1024.0, 0.0, x / r),
                (x, y, 1.0),
                (a * r * r / m, b * r * r / m, m.sqrt() / r),
                (u, v, 1.0),
            ];
            let points = rows
                .iter()
                .flat_map(|&(x, y, _)| [[x, y, 0.0], [x, y, 1.0]]);
            NurbsSurface::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
                knots(&[0.0, 0.0, 1.0, 1.0]),
                Net::new(5, 2, points.collect()).unwrap(),
                Some(Net::new(5, 2, rows.iter().flat_map(|q| [q.2; 2]).collect()).unwrap()),
            )
            .unwrap()
        };
        let edge = Curve::Circle(ring(Point3::new(0.0, 0.0, 0.5), Vec3::Z, r));
        for (e, want) in [(9e-10, false), (5e-10, false), (-5e-10, false), (0.0, true)] {
            for n in [net(e).swapped(), net(e)] {
                let wall = Surface::Nurbs(Arc::new(n));
                let got = turns(&edge, &wall, &mut Budget::unlimited());
                assert_eq!(got, Ok(want), "{e:e}");
            }
        }
    }

    /// A net and an edge are paid for before they are walked, one of too many points is not walked at
    /// all, and a stop is heard.
    #[test]
    fn a_wall_s_net_is_paid_for_before_it_is_walked() {
        let (edge, wall) = (quarter(1.5, 0.0), net_of(&cone(300)));
        let mut spent = Budget::unlimited();
        assert_eq!(turns(&edge, &wall, &mut spent), Ok(true));
        assert!(spent.used() > 40, "{}", spent.used());
        for limit in 0..spent.used() {
            let got = turns(&edge, &wall, &mut Budget::new(limit));
            assert_eq!(got, Err(BooleanError::Exhausted { limit }));
        }
        assert_eq!(
            turns(&edge, &wall, &mut Budget::new(spent.used())),
            Ok(true)
        );
        let mut spent = Budget::unlimited();
        assert_eq!(turns(&edge, &net_of(&cone(1000)), &mut spent), Ok(false));
        assert_eq!(spent.used(), 1);
        let stop = Stop::new();
        stop.set();
        let within = Length::from_mm(1e-5 * FINE);
        let got = turns_with(&edge, &wall, within, &mut Budget::unlimited(), &stop);
        assert_eq!(got, Err(BooleanError::Cancelled));
    }
}
