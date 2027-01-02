// Written for solidcorex. Apache-2.0.
//! The finishing step every boundary reader shares (86 §9 Q7, CD1): a body's shared topology
//! over geometry already made, each edge's and vertex's accuracy raised to its certified gap,
//! the exact pcurves, the orientation by parity and the certified volume sign. The STEP build
//! ([`build`](crate::build)) feeds it from a file's entities; `scx-cadir` feeds it from its
//! neutral model. Nothing here reads a file: every entity is named by the caller's key (a
//! file's entity number, or a model's index), and the caller turns keys back into its own names.
//!
//! The steps, in order:
//!
//! 1. **Records** ([`Assembler::add_vertex`], [`Assembler::add_edge`],
//!    [`Assembler::add_face`]). Each vertex and edge is made once, the first time the caller
//!    gives it: entities the source shares are shared, and nothing else is joined (two vertices
//!    at one point stay two). An edge runs its curve's way, from the vertex its `same_sense`
//!    puts first, over the parameters of the vertices' feet on the curve; on a closed curve the
//!    end is taken past the start, a whole turn when the vertices are one. A closed B-spline
//!    (no period, its ends within the allowance) is whole from one vertex, and a piece of it
//!    through its closing point runs forward to the domain's end or from its start; one from the
//!    end to the start alone is the gap between them, a line. One vertex
//!    on a curve whose ends do not meet (a turn written as a spline that runs on past it) is
//!    the loop between the curve's two certified passes through it. On an open
//!    curve whose feet run against `same_sense`, the vertices are believed: the edge is turned
//!    and [`Note::TurnedEdge`] says so.
//! 2. **Gaps** (09 §6, R3). Each edge's curve against each face's surface that uses it,
//!    and each vertex against each edge end, is enclosed: within the zone it is `None`;
//!    beyond, the entity records the certified upper bound, and where that is past the
//!    source's stated uncertainty (or the zone when it states none) a [`Raise`] is recorded.
//!    A gap the budget leaves straddling is [`BuildError::Undecided`]: never a guess. A gap
//!    past the pin's largest tolerance (1 mm) is built and recorded, not refused: the body
//!    carries it as the entity's accuracy, and the import check names an entity that
//!    accuracy swallows.
//!    Before that, a seam past the zone off its one surface is laid on it (module `laid`).
//! 3. **Faces.** Loops are given relative to the surface's natural normal and written by
//!    the exact pcurve writer, with a collapsed edge where a loop passes a pole. A use the
//!    closed forms do not give is the certified uv line of a B-spline face's net where its
//!    curve lies along one, else the exact form of its projection where it is off the face
//!    within its reach and the zone ([`Note::Projected`]), else fitted by the step-5 fitter
//!    ([`Note::Fitted`]), an edge off the face past the zone too; a fit that fails waits
//!    ([`Waits::PcurveFit`]). A face with an outer bound, or on a plane, whose loops prove to
//!    bound the region from inside is turned ([`Note::TurnedFace`]). Where no bound is marked outer, the loop that alone
//!    bounds a region is put first.
//! 4. **Orientation** (R4). Within each shell, two faces through an edge must use it in
//!    opposite senses about their normals; a walk from the shell's first face turns the
//!    faces that disagree (an odd cycle is [`BuildError::NotOrientable`]). A solid's shell
//!    then needs a positive certified volume sign for the region it bounds; a negative one
//!    turns the whole shell ([`Note::TurnedShell`]), but where it is the hollow of another closed
//!    shell of a surface model (module `hollows`). Sheets take parity alone.
//!
//! The import check (`scx_check::check` under `Scope::Import`) is the caller's last step, after
//! [`sew`] where the body was assembled face by face.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Scratch, Warning, WarningKind};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, Entity, EntityChanges, FaceId, FaceRecord,
    FaceSide, Fin, FinOrderError, FinishCause, FitCause, Given, Located, Locus, OnSurface, Origin,
    PcurveWriteError, RegionId, ShellId, ShellRecord, Tracked, UseProof, VertexId, VertexRecord,
    Written, pcurve,
};
use scx_curve::{Curve, Curve2, CurveError, Line, Line2};
use scx_mass::{Sign, resolved_sign};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{
    Basis, BoundSite, Claim, DecisionSite, EdgeEnd, Method, Owed, Proofs, Recorded,
};
use scx_num::consts::MAX_ACCURACY_RATIO;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_stitch::{StitchReport, Want, sew_within};
use scx_surface::{
    Aim, Bracket, Definition, GapError, PcurveError, Short, Surface, near_form, pcurve_edge_gap,
    pcurve_of, pcurve_standing, vertex_curve_gap,
};

use crate::import::{BuildError, GeomCause, Note, Recognition, Waits};
use crate::places::{FaceOrigin, Made};
use crate::{GapKind, ProvedTo, Raise, ShellRole, SolidOrSheet, Uncertainty};

pub use crate::build::joined_touching;
mod extend;
mod hollows;
mod ids;
mod laid;
mod onto_seam;
mod passes;
mod pieces;
mod reach;
mod sampled {
    use scx_num::cert::{Licence, Unproved};

    /// The Sample arm of the bound site `StepEdgeGap` ([`super::Assembler::gaps`], row SD147):
    /// the edge's gap from a spline or procedural face is not searched (`false`: no proof
    /// runs), left to the face's fitted pcurve, as the pin takes the trim fit's distance for
    /// the edge's raise on import (`sampled_trim_raise_distance`,
    /// `Kernel::with_sampled_trim_raise`).
    #[allow(clippy::unnecessary_wraps)] // the shape a fork's sampled arm returns (L7)
    pub(super) const fn left_to_fit(
        lic: &Licence<'_>,
    ) -> Result<Unproved<bool>, core::convert::Infallible> {
        Ok(lic.unproved(false))
    }

    /// The least share of its faces' summed |flux| a shell's estimated volume must reach for
    /// the shell to keep the sides it is read with on the estimate alone (the pin's
    /// `ESTIMATE_SHARE`).
    const ESTIMATE_SHARE: f64 = 1.0 / 16.0;

    /// The relative accuracy the estimate is integrated to: only its sign against a sixteenth
    /// of the flux is read.
    const ESTIMATE_ACCURACY: f64 = 1e-3;

    /// The work the certified sign may spend before the shell keeps its sides: the pin's
    /// `SHELL_SIGN_CELLS` (2^14 cells) at an order-8 cell's charge (100).
    const SIGN_WORK: u64 = (1 << 14) * 100;

    /// The Sample arm of the decision site `SolidFacesOut` ([`super::Assembler::finish_draft`],
    /// row PF4357), for a shell whose faces parity left as read: the pin's `solid_faces_out`.
    /// The shell keeps its sides (`Positive`) when its estimated volume is positive by
    /// [`ESTIMATE_SHARE`] of its flux, and is more than [`super::thinnest`]; otherwise its
    /// certified sign within [`SIGN_WORK`] decides, and a sign left undecided (or past that work) keeps the sides as read, but for
    /// a shell proved to bound less than any solid `zone` across does for its area
    /// ([`scx_mass::solid_sign`]): that one is refused, its sign undecided, as under Prove.
    pub(super) fn faces_out(
        lic: &Licence<'_>,
        body: &scx_brep::Brep,
        (shell, zone): (scx_brep::ShellId, f64),
        budget: &mut scx_num::budget::Budget,
        stop: &scx_num::budget::Stop,
    ) -> Result<Unproved<scx_mass::Sign>, scx_mass::MassError> {
        use scx_brep::op::Scratch;
        use scx_mass::{MassError, MassUnsupported, RelAccuracy, Sign};
        let accuracy = RelAccuracy::new(ESTIMATE_ACCURACY)?;
        match scx_mass::shell_estimate(body, shell, accuracy, &mut Scratch::new(), budget, stop) {
            Ok((volume, flux))
                if volume > ESTIMATE_SHARE * flux
                    && volume > super::thinnest(body, shell, zone) =>
            {
                return Ok(lic.unproved(Sign::Positive));
            }
            Err(e @ (MassError::Exhausted { .. } | MassError::Cancelled)) => return Err(e),
            // An estimate that is not made, or does not support the sides, is certified.
            Ok(_) | Err(_) => {}
        }
        let room = budget.remaining();
        let sign = super::capped(budget, SIGN_WORK, |own| {
            scx_mass::volume_sign(body, shell, &mut Scratch::new(), own, stop)
        })?;
        match sign {
            Ok(s) => return Ok(lic.unproved(s)),
            Err(MassError::Unsupported(MassUnsupported::SignUndecided { .. })) => {}
            Err(MassError::Exhausted { .. }) if room > SIGN_WORK => {}
            Err(e) => return Err(e),
        }
        // No sign to be had. A shell proved thinner than the zone for its area has none to keep
        // sides by: two sheets laid on one another (row PF9165). The pin keeps those too, a solid
        // of no volume. That the area setting the limit is an estimate only moves the limit.
        // perf: a second enclosure, within the same work, for a shell left without a sign.
        let thin = super::capped(budget, SIGN_WORK, |own| {
            scx_mass::solid_sign(body, shell, zone, &mut Scratch::new(), own, stop)
        })?;
        match thin {
            Err(MassError::Unsupported(MassUnsupported::NoVolume { .. })) => {
                Err(MassError::Unsupported(MassUnsupported::SignUndecided {
                    shell,
                }))
            }
            Err(MassError::Cancelled) => Err(MassError::Cancelled),
            // Asked with the zone, the search told the sides after all.
            Ok(s) => Ok(lic.unproved(s)),
            // None: the file's sides are kept, as the pin keeps them.
            Err(_) => Ok(lic.unproved(Sign::Positive)),
        }
    }
}
pub(crate) use reach::{Reach, feature_reach};
pub(crate) mod seam;
pub(crate) use seam::{one_ball, pole_points, seam_has_room};
#[cfg(test)]
mod tests;
mod touching;
mod walls;
mod wide;

type Result<T> = core::result::Result<T, BuildError>;

/// About the least volume a solid `zone` across everywhere bounds for the area of `shell`:
/// a sixth of `zone` times that area (a ball's), with twice each face's box for its area. That
/// area is a scale to screen the estimate by and guarantees nothing: a folded surface can have
/// more than its box. It decides only whether the sign is asked for. An estimate no larger may be the rounding of two sheets laid on one another (row PF9165: 2.7e-14
/// mm3, and as much flux, for a 10 mm square in a tilted plane), so it keeps no side. Zero where
/// a face has no box: the estimate is taken as it was.
fn thinnest(body: &Brep, shell: ShellId, zone: f64) -> f64 {
    let Some(shell) = body.shell(shell) else {
        return 0.0;
    };
    let boxes: Option<f64> = shell
        .faces()
        .map(|(f, _)| {
            let b = f.bounding_box()?;
            let [x, y, z] = [
                b.x_max() - b.x_min(),
                b.y_max() - b.y_min(),
                b.z_max() - b.z_min(),
            ];
            Some(2.0 * (x * y + y * z + z * x))
        })
        .sum();
    boxes.map_or(0.0, |area| zone * area / 6.0)
}

/// `ask` on a budget of its own, at most `most` of what `budget` has left, its work charged to
/// `budget`.
fn capped<T>(
    budget: &mut Budget,
    most: u64,
    ask: impl FnOnce(&mut Budget) -> T,
) -> core::result::Result<T, scx_mass::MassError> {
    let mut own = Budget::new(budget.remaining().min(most));
    let got = ask(&mut own);
    budget
        .charge(own.used())
        .map_err(|_| scx_mass::MassError::Exhausted {
            limit: budget.limit(),
        })?;
    Ok(got)
}

/// Whether a face on `surface` has an inner loop written the way its outer one runs turned
/// round (the pin's `face_pcurves` `can_turn`: a plane, a cylinder, a cone, a spline, and a
/// procedural surface, which the pin reads on its spline form).
fn turns_inner(surface: &Surface) -> bool {
    !matches!(surface, Surface::Sphere(_) | Surface::Torus(_))
}

/// `uses` run the other way: reversed in order, each sense turned.
pub(crate) fn reversed(uses: &[(EdgeId, Sense)]) -> Vec<(EdgeId, Sense)> {
    uses.iter().rev().map(|&(e, s)| (e, s.reversed())).collect()
}

/// [`Sense::Forward`] where `forward`.
pub(crate) fn along(forward: bool) -> Sense {
    if forward {
        Sense::Forward
    } else {
        Sense::Reversed
    }
}

/// The accuracy a gap, or a surface written as another kind, is allowed without a raise in
/// `doc`: the source's stated uncertainty, never below the document's zone.
pub fn allowance(doc: Document, uncertainty: Uncertainty) -> f64 {
    let zone = doc.resolution().zone().mm();
    match uncertainty {
        Uncertainty::Stated(u) => u.max(zone),
        Uncertainty::Absent => zone,
    }
}

/// The end of an edge from `t0` to the foot `t1` of its last vertex on a curve of this `period`:
/// forward, a whole turn where both ends are one vertex.
fn once_round(t0: f64, t1: f64, period: f64, closed: bool) -> f64 {
    if closed {
        t0 + period
    } else {
        t0 + (t1 - t0).rem_euclid(period)
    }
}

/// The curve and the interval the reader has of an edge written on `curve` from `ends[0]` to
/// `ends[1]` (`closed`: one vertex), the curve's own way ([`Assembler::add_edge`]): a spline that is
/// a circle is that circle, and the interval is from foot to foot. It is the same for every reader
/// whose allowance is `tol` or more.
///
/// `None` where that is not plain, whether or not two readers would differ:
/// - one vertex on a spline whose ends are not within `tol` of it and of each other: a finer reader
///   takes the loop between two passes through the vertex, a coarser one the whole curve;
/// - a piece of a spline that runs over its closing point, or that is no longer than
///   [`SAME_FOOT`] of it: a coarser reader may take the spline's line instead;
/// - a control polygon that turns back on itself: a coarser reader may take that out;
/// - both vertices far off the curve: it may be read as the segment between them;
/// - a foot that is not found.
pub(crate) fn edge_as_read(
    curve: &scx_p21::part42::geom::Curve,
    ends: [Point3; 2],
    closed: bool,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<(Curve, Extent1d)> {
    let (curve, _) = crate::geom::edge_curve(curve).ok()?;
    let curve =
        crate::geom::circle::circle_edge(&curve, ends, true, closed, budget, stop).unwrap_or(curve);
    let mut foot = |p| Assembler::foot(&curve, p, 0, budget, stop).ok();
    let (t0, t1) = (foot(ends[0])?, foot(ends[1])?);
    let over = match curve.domain() {
        ParamDomain::Bounded(whole) if closed => {
            let [a, z] = [whole.min(), whole.max()].map(|t| curve.point(t));
            let near = |p: Point3, q: Point3| (p - q).length() <= tol;
            (near(a, ends[0]) && near(z, ends[0]) && near(a, z)).then_some(whole)?
        }
        ParamDomain::Bounded(whole) => {
            Extent1d::new(t0, t1).filter(|_| t1 - t0 > SAME_FOOT * whole.length())?
        }
        domain => {
            let t1 = domain
                .period()
                .map_or(t1, |period| once_round(t0, t1, period, closed));
            Extent1d::new(t0, t1).filter(|_| t0 < t1)?
        }
    };
    if matches!(&curve, Curve::Nurbs(n) if crate::geom::unfold::turns_back(n))
        || (!closed && far_off(&curve, [(over.min(), ends[0]), (over.max(), ends[1])]))
    {
        return None;
    }
    Some((curve, over))
}

/// The part of a spline's domain its two vertices' feet may be apart and still be one: where both
/// lie past one end of a straight spline, its line tells them apart ([`Assembler::add_edge`]).
const SAME_FOOT: f64 = 1e-9;

/// Whether both of an edge's `ends`, each a parameter of `curve` and its vertex, are far off it
/// ([`VERTEX_GAP_MARGIN`]).
fn far_off(curve: &Curve, ends: [(f64, Point3); 2]) -> bool {
    ends.into_iter().all(|(u, p)| {
        (VERTEX_GAP_MARGIN * (curve.point(u) - p).length())
            .partial_cmp(&1.0)
            .is_none_or(core::cmp::Ordering::is_gt)
    })
}

/// The pin's `VERTEX_GAP_MARGIN` (`assembly.rs`): a vertex whose gap to its straight edge
/// times this passes 1 mm (the pin's `MAX_TOLERANCE`) is far off it.
const VERTEX_GAP_MARGIN: f64 = 1.5;

/// The line through the ends of `n` where `n` is a straight line written as a spline (the
/// pin's `topology::straight_spline`): every weight positive and every control point within
/// `tol` (mm) of the line through its first and last, which lie more than `tol` apart. Every
/// point of the curve is a convex combination of its control points, so the curve lies within
/// `tol` of that line.
fn straight_spline(n: &NurbsCurve<3>, tol: f64) -> Option<Line> {
    if n.weights().is_some_and(|w| !w.iter().all(|&w| w > 0.0)) {
        return None;
    }
    let pts = n.points();
    let (a, z) = (Point3::from(*pts.first()?), Point3::from(*pts.last()?));
    if !pts.iter().flatten().all(|x| x.is_finite()) {
        return None;
    }
    let span = z - a;
    let length = span.length();
    if length.partial_cmp(&tol) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    pts.iter()
        .all(|&p| (Point3::from(p) - a).cross(span).length() / length <= tol)
        .then(|| Line::through(a, z).ok())
        .flatten()
}

/// A shell of the body being assembled.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ShellSpec {
    /// The caller's key for it (named by [`BuildError::NotOrientable`], [`BuildError::Flat`],
    /// [`BuildError::Mass`] and [`Note::TurnedShell`]).
    pub entity: u64,
    /// Its role in the body.
    pub role: ShellRole,
    /// Whether the source turns the whole shell (an oriented shell that reverses it).
    pub reversed: bool,
}

/// A vertex the assembler made, with its point. Only [`Assembler::add_vertex`] and
/// [`Assembler::vertex_of`] give one, so an edge always ends at a vertex of its own body.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Corner {
    id: VertexId,
    point: Point3,
}

impl Corner {
    /// The vertex.
    pub fn id(self) -> VertexId {
        self.id
    }

    /// Its point.
    pub fn point(self) -> Point3 {
        self.point
    }
}

/// An edge as the source gives it: a curve and its two vertices.
#[derive(Clone, Debug)]
pub struct EdgeSpec {
    /// The caller's key for the edge.
    pub entity: u64,
    /// The caller's key for its curve (named where the curve cannot be inverted).
    pub curve_entity: u64,
    /// The curve.
    pub curve: Curve,
    /// The vertex the source lists first.
    pub start: Corner,
    /// The vertex the source lists second.
    pub end: Corner,
    /// Whether the edge runs the curve's way from `start` to `end`.
    pub same_sense: bool,
}

/// One bound of a face: its uses in the face's senses about the face's normal.
#[derive(Clone, Debug, PartialEq)]
pub struct BoundSpec {
    /// The edges, each with whether the loop runs it forward.
    pub uses: Vec<(EdgeId, Sense)>,
    /// Whether the source marks it the outer bound.
    pub outer: bool,
    /// Each use's pcurve as the source states it exactly on the face's surface, over its
    /// edge's parameter, by index in `uses`; empty (or `None`) where it states none. Taken only
    /// where the exact writer has no closed form, in place of a fit (PF1649, PF1577 ruling A).
    pub pcurves: Vec<Option<Curve2>>,
}

/// A face as the source gives it.
#[derive(Clone, Debug)]
pub struct FaceSpec {
    /// The caller's key for the face.
    pub entity: u64,
    /// Its shell, by index in the [`ShellSpec`]s.
    pub shell: usize,
    /// Its surface.
    pub surface: Surface,
    /// Whether the face's normal is the surface's natural normal.
    pub natural: bool,
    /// Its edge bounds, in the source's order.
    pub bounds: Vec<BoundSpec>,
    /// Its point bounds (a vertex loop): each must be a pole of the surface, which the seam
    /// pass takes into the loop it adds there.
    pub points: Vec<VertexId>,
}

/// What an assembly says besides its body.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Assembled {
    /// The faces built on a quadric the source wrote as another kind, as the caller gave them.
    pub recognized: Vec<Recognition>,
    /// The accuracies raised to enclosed gaps, in the order found.
    pub raised: Vec<Raise>,
    /// What else the assembly changed in the source's data.
    pub notes: Vec<Note>,
    /// Each face key and its face, in the order given.
    pub faces: Vec<(u64, FaceId)>,
    /// Each face key and whether the face's normal is its surface's natural one, as its loops
    /// run (a turned face's as turned), before its shell was turned if it was.
    pub natural: Vec<(u64, bool)>,
    /// The input and result of sewing each source edge copy, in source order.
    pub edge_repairs: Vec<crate::EdgeRepair>,
    /// Each edge key and its edge, in the order first given.
    pub edges: Vec<(u64, EdgeId)>,
    /// Each vertex key and its vertex, in the order first given.
    pub vertices: Vec<(u64, VertexId)>,
    /// What the pcurve writer proved of the uses it wrote ([`UseProof`]), for the body's
    /// check ([`scx_check::check_proved`]).
    pub proofs: Vec<UseProof>,
    /// The first edge kept though its gap is past the body's size ([`BuildError::GapPastBody`]'s
    /// rule), within the file's stated uncertainty (row PF2029): the body's refusal if
    /// its check finds two of its edges or vertices within coincidence, its edges no longer
    /// apart at the accuracies its gaps give them (row PF2063).
    pub kept_past: Option<BuildError>,
    /// Each edge kept though its gap is past the body's size and the file's uncertainty, its
    /// faces being on one surface (row PF9173): the body's refusal if its check is not clean.
    pub kept_on_one: Vec<BuildError>,
    /// Each edge of a solid kept though its gap is past a thousandth of the body's size and the
    /// file's uncertainty (#3236, [`wide`], [`Note::WideGap`]): the body's refusal if its check is
    /// not clean.
    pub kept_wide: Vec<BuildError>,
    /// Each solid shell of the source written in pieces that touch along a line and built as
    /// a lump each (row PF2514): its key and a face of each piece. The build joins the
    /// pieces' copies of the line and refuses the shell (`ShellNotConnected`) unless that
    /// links them.
    pub pieces: Vec<(u64, Vec<FaceId>)>,
    /// Whether an edge's gap from a spline or procedural face was left to its fitted pcurve
    /// ([`Owed::StepEdgeGap`], [`Assembler::under`]): a build so made that is refused, or
    /// whose check finds a fault, is made again with every gap proved.
    pub left_to_fit: bool,
    /// Where each face left out with its number kept was listed ([`Assembler::number_unused`]):
    /// the face before it, `None` where it was the first. In the order of the ids.
    pub unused_numbers: Vec<Option<FaceId>>,
    /// Which of the faces given each face of the body came of: one for each it has a share of. A
    /// piece or wall is told from the face itself, which [`faces`](Self::faces) does not say.
    pub origins: Vec<FaceOrigin>,
    /// Whether a rule that came after 0.8.0 had a part in the body
    /// ([`Assembler::read_since_0_8`], or an edge of [`Self::kept_wide`]).
    pub(crate) read_since_0_8: bool,
    /// Whether a curve or surface asked for was nested past the reader's limit: the caller's to say.
    pub(crate) met_nesting_limit: bool,
}

/// Which version's rules a body is assembled by.
///
/// A rule that changes which faces, edges or vertices a body has is asked of [`Rules::Current`]
/// alone, and where it has a part in a body says so ([`Assembler::read_since_0_8`]). What
/// `build/old.rs` says of it holds here too.
#[derive(Clone, Copy, PartialEq)]
enum Rules {
    Current,
    /// Those of 0.8.0 ([`Assembler::by_rules_of_0_8`]).
    Of0_8,
}

/// An edge as the build holds it.
struct EdgeIn {
    entity: u64,
    id: EdgeId,
    curve: Curve,
    interval: Extent1d,
    ends: [VertexId; 2],
    /// Whether it is (a piece of) the source's edge; a seam the build adds is not.
    file: bool,
    /// The proof owed where the build placed it by a sampled read (a seam placed from
    /// sampled pcurves): recorded on the edge by the gaps.
    owed: Option<Owed>,
}

/// A face as the build holds it.
struct FaceIn {
    entity: u64,
    /// The face given that it came of, by its place among them, and how.
    of: (usize, Made),
    /// Its shell, by index in the body's shells.
    shell: usize,
    surface: Surface,
    /// Whether the face's normal (as built) is the surface's natural normal.
    natural: bool,
    /// Whether a bound is marked outer.
    marked: bool,
    /// Its loops in the source's senses about the face's normal, the outer bound first, with
    /// a collapsed edge at each joint at a pole.
    loops: Vec<Vec<(EdgeId, Sense)>>,
    /// The vertices of its point bounds. The seam pass ([`seam`]) takes one at a pole of the
    /// surface into the loop it adds there; any other is a loop of its own
    /// ([`Self::point_loops`]).
    points: Vec<VertexId>,
    /// The pcurves the source gives, by edge and the use's sense as given ([`BoundSpec`]),
    /// each with the edge's curve it was given over: taken only while the edge still runs
    /// that curve (a pcurve is over its edge's parameter).
    given: Vec<(EdgeId, Sense, Curve2, Curve)>,
    id: Option<FaceId>,
}

/// One body's assembly: the caller adds its vertices, edges and faces in its own order, then
/// [`finish`](Assembler::finish)es it.
pub struct Assembler<'a> {
    doc: &'a Document,
    kind: SolidOrSheet,
    uncertainty: Uncertainty,
    /// How tight the gaps are proved ([`Reach`]).
    proved_to: ProvedTo,
    /// The mode of the sites the assembly forks ([`Assembler::under`]): Prove unless asked.
    mode: Proofs,
    /// Whether an edge's gap from a spline or procedural face was left to its fitted pcurve
    /// ([`Assembled::left_to_fit`]).
    left_to_fit: bool,
    /// The plan shells some of whose faces parity turned from the file's sides
    /// ([`Self::orient`]): their side is certified ([`Self::finish_draft`]).
    reoriented: BTreeSet<usize>,
    /// The faces turned against the first of their shell ([`Self::orient`]).
    against: BTreeSet<usize>,
    /// The faces the seam pass turned over ([`seam`]): none is turned a second time.
    turned_over: BTreeSet<usize>,
    /// The faces whose sphere the seam pass turned to put a pole inside one of their loops
    /// ([`seam`]), each with its sphere before: none is turned so a second time.
    seated: BTreeMap<usize, Surface>,
    /// Whether the body is a surface model's whose closed shells may be hollows of each other
    /// ([`hollows`]).
    of_model: bool,
    /// The voids that the source lists again the other way round ([`Self::facing_both_ways`]).
    both_ways: BTreeSet<usize>,
    shells: Vec<ShellSpec>,
    draft: Draft,
    vertices: ids::Vertices,
    vertex_at: BTreeMap<u64, (VertexId, Point3)>,
    edges: ids::Edges,
    edge_at: BTreeMap<u64, (EdgeId, bool)>,
    /// Each edge key read as a copy of an earlier one ([`add_edge`](Self::add_edge)), with
    /// the key it copies.
    copies: Vec<(u64, u64)>,
    /// Each use of a copy's key: the key, the face (its index in `faces`) and the use's sense
    /// about the face's normal.
    copy_uses: Vec<(u64, usize, Sense)>,
    /// The tolerance the source states of an edge, by the edge's key
    /// ([`edge_tolerance`](Self::edge_tolerance)).
    stated: BTreeMap<u64, f64>,
    /// The joined edges whose fins [`wedges`](Self::wedges) put in the order their faces lie in.
    as_they_lie: BTreeSet<EdgeId>,
    /// The file's edges read so far by their two vertices, as indices in `edges`.
    by_ends: BTreeMap<[VertexId; 2], Vec<usize>>,
    /// The edges [`Self::runs_whole`] names.
    whole: BTreeSet<u64>,
    faces: Vec<FaceIn>,
    recognized: Vec<Recognition>,
    /// The part of a spindle torus each such face is on, by the face's entity.
    spindles: BTreeMap<u64, seam::apple::Spindle>,
    notes: Vec<Note>,
    raised: Vec<Raise>,
    /// Face by face (74 §68): the distance within which a face's own vertices are one, and
    /// the vertices made for the face being read.
    join: Option<f64>,
    local: Vec<(VertexId, Point3)>,
    /// The vertices, by key, that no face makes one: for each the others, with the first
    /// `EDGE_CURVE` between the two ([`Self::keep_apart`]).
    apart: BTreeMap<u64, BTreeMap<u64, u64>>,
    /// The pairs of [`Self::apart`] noted.
    kept_apart: BTreeSet<[u64; 2]>,
    /// Each face's edges proved near its surface by the gaps, by index in `faces`.
    near: BTreeMap<usize, Vec<OnSurface>>,
    /// What the pcurve writer proved of the uses it wrote.
    proofs: Vec<UseProof>,
    /// The first edge past its patch ([`BuildError::PastPatch`]) or off its face past the
    /// body's size ([`BuildError::GapPastBody`]): the body's refusal once its records
    /// finish, so a record that does not finish (the pin's first refusal) is named first.
    held: Option<BuildError>,
    /// The first edge kept though past the body's size
    /// ([`Assembled::kept_past`]).
    kept_past: Option<BuildError>,
    /// The edges kept as their faces are on one surface ([`Assembled::kept_on_one`]).
    kept_on_one: Vec<BuildError>,
    /// The edges of a solid kept with a wide gap ([`Assembled::kept_wide`]).
    kept_wide: Vec<BuildError>,
    /// [`Self::size`] before the first seam was laid on its wall.
    drawn: Option<f64>,
    /// Each solid shell built as pieces ([`pieces`]): its entity and the index in `faces` of
    /// a face of each piece.
    split: Vec<(u64, Vec<usize>)>,
    /// The box of the whole body's vertices on their curves, where its faces are built apart
    /// from it
    /// ([`Assembler::within_body`]).
    body: Option<Extent3d>,
    /// The vertices [`seam`]'s split put on a pole an edge passes off it (PF3603).
    pole_vertices: Vec<VertexId>,
    /// The meridian each piece of such an edge runs on, on its sphere, with its certified
    /// gap ([`Self::pole_meridians`]).
    meridians: Vec<Meridian>,
    /// The faces as they were before the seam pass, for what lies beside each ([`seam`]).
    neighbours: seam::Neighbours,
    /// The faces whose one rim the seam pass turned, by index: each is turned once.
    turned_rims: BTreeSet<usize>,
    /// How many faces were given before each one left out ([`Self::number_unused`]).
    unused_numbers: Vec<usize>,
    /// How many faces were given.
    given: usize,
    /// The rules it is read by ([`Self::by_rules_of_0_8`]).
    rules: Rules,
    /// [`Assembled::read_since_0_8`].
    read_since_0_8: bool,
}

/// A piece of an edge split at a pole it passes off it, on a sphere face: the sphere's
/// meridian the writer is given for it, and that pcurve's certified gap from the edge.
#[derive(Clone)]
struct Meridian {
    edge: EdgeId,
    sphere: Surface,
    pcurve: Curve2,
    bound: Arc<Recorded>,
}

/// What the fitting writer spends: the build's budget and the caller's stop.
struct Fit<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// The gap refusal ([`BuildError::GapPastBody`]) the gaps already certified for an edge
    /// ([`Assembler::held`]): the body is refused with it whatever the records do, so a face
    /// that uses that edge is not fitted (PF1696).
    held: Option<BuildError>,
    /// The file's entity of each edge, to tell whether a face uses the held edge.
    entities: BTreeMap<EdgeId, u64>,
    /// The pole pieces' meridians ([`Assembler::pole_meridians`]).
    meridians: Vec<Meridian>,
    /// The tolerances the source states of edges ([`Assembler::edge_tolerance`]).
    stated: &'a BTreeMap<EdgeId, Length>,
    /// The fitting writer's mode ([`Assembler::under`], row PF2830): under Defer and Sample a
    /// fitted use's bound is the pin's sampled trim gap, deferred (`Owed::PcurveEdgeGap`).
    proofs: Proofs,
    /// Whose rules the pole's edges are made by.
    rules: Rules,
    /// Whether an edge was made that 0.8.0 did not make so ([`Assembler::read_since_0_8`]).
    since_0_8: bool,
}

/// The shells of each plan shell: the shell on the side its faces point out to, and the one
/// on the other side.
#[derive(Clone, Copy)]
struct ShellPair {
    out: ShellId,
    inside: ShellId,
    /// The shell whose volume sign must be positive (a solid's), or `None` for a sheet.
    signed: Option<ShellId>,
}

impl<'a> Assembler<'a> {
    /// An empty assembly of a `kind` body of `shells` in `doc`, whose source states
    /// `uncertainty`, its gaps proved to `proved_to` ([`ProvedTo`]).
    ///
    /// A solid's every [`ShellRole::Outer`] shell is a lump of its own, and each
    /// [`ShellRole::Void`] lines the lump of the outer shell before it in `shells` (the first
    /// one's when none comes before it).
    ///
    /// With `join`, the body is assembled face by face (for [`sew`]): each face is made on
    /// edges and vertices of its own, and a face's vertices within `join` of each other are one
    /// vertex. Each [`add_face`](Self::add_face) closes the face whose vertices and edges were
    /// added before it.
    pub fn new(
        doc: &'a Document,
        kind: SolidOrSheet,
        uncertainty: Uncertainty,
        proved_to: ProvedTo,
        shells: Vec<ShellSpec>,
        join: Option<f64>,
    ) -> Self {
        Self {
            doc,
            kind,
            uncertainty,
            proved_to,
            mode: Proofs::Prove,
            left_to_fit: false,
            reoriented: BTreeSet::new(),
            against: BTreeSet::new(),
            turned_over: BTreeSet::new(),
            seated: BTreeMap::new(),
            of_model: false,
            both_ways: BTreeSet::new(),
            shells,
            draft: Draft::new(),
            vertices: ids::Vertices::default(),
            vertex_at: BTreeMap::new(),
            edges: ids::Edges::default(),
            edge_at: BTreeMap::new(),
            copies: Vec::new(),
            by_ends: BTreeMap::new(),
            whole: BTreeSet::new(),
            copy_uses: Vec::new(),
            stated: BTreeMap::new(),
            as_they_lie: BTreeSet::new(),
            faces: Vec::new(),
            recognized: Vec::new(),
            spindles: BTreeMap::new(),
            notes: Vec::new(),
            raised: Vec::new(),
            join,
            local: Vec::new(),
            apart: BTreeMap::new(),
            kept_apart: BTreeSet::new(),
            near: BTreeMap::new(),
            proofs: Vec::new(),
            held: None,
            pole_vertices: Vec::new(),
            meridians: Vec::new(),
            neighbours: seam::Neighbours::default(),
            turned_rims: BTreeSet::new(),
            unused_numbers: Vec::new(),
            given: 0,
            rules: Rules::Current,
            read_since_0_8: false,
            kept_past: None,
            kept_on_one: Vec::new(),
            kept_wide: Vec::new(),
            drawn: None,
            split: Vec::new(),
            body: None,
        }
    }

    /// This assembly with the voids `shells`, by their places among its shells, given once though the
    /// source lists each again with its faces the other way round: which way such a void faces is not
    /// said, and nothing is left out for lying in it.
    pub(crate) fn facing_both_ways(self, shells: BTreeSet<usize>) -> Self {
        Self {
            both_ways: shells,
            ..self
        }
    }

    /// This assembly with its forked sites under `proofs` (row SD147): under Defer and
    /// Sample an edge's gap from a spline or procedural face (row PF5824) is left to its
    /// fitted pcurve ([`Owed::StepEdgeGap`]), whose bound is deferred too
    /// (row PF2830). The record of each such edge says so ([`scx_brep::op::deferred`]). An
    /// assembly is made under [`Proofs::Prove`] until this is asked.
    ///
    /// **Under Sample or Defer the fit and the import check can both miss a gap.** An edge may stand
    /// off its face by more than the zone along a stretch neither looks at: the assembly is then made
    /// and the check ([`scx_check::check_proved`] at `Scope::Import`, with [`Assembled::proofs`])
    /// has an empty list. Keep the recorded debts and the check's `unchecked` and `undecided` with
    /// the body. Where proof is needed, check under [`Proofs::Prove`] and ask for
    /// [`is_proved`](scx_check::Findings::is_proved), and assemble again under Prove where that
    /// finds a gap.
    ///
    /// To do as [`build`](crate::build) does: where [`finish`](Self::finish) fails for any cause but
    /// a stop, or the check's list is not empty, and a face is a spline's or a procedural surface's
    /// ([`Self::has_spline_face`], asked before `finish` takes the assembly), give the same
    /// vertices, edges and faces once to a new assembly under Prove and take what that gives. This
    /// catches many edges that stand off their faces; it does not certify the body. For both tries:
    /// - a stop already set ends it, and no second try begins;
    /// - both draw on one budget ([`Self::finish_on`]), the second on what the first left;
    /// - a mark of the scratch ([`scx_brep::op::Scratch::owed_mark`]) is taken before each, the
    ///   notes of a try that is dropped are taken out ([`scx_brep::op::Scratch::take_owed`]), and
    ///   those of the body kept are settled on it ([`scx_brep::op::settle`]).
    ///
    /// Under Sample a solid's shell, with or without such a face, also keeps the sides it was given
    /// on an estimate of its volume, and where the sign of the volume stays undecided (row PF4357);
    /// under Prove that sign is certified. The debt, [`Owed::SolidFacesOut`], is noted in the
    /// scratch of the context given to [`finish`](Self::finish), not yet on the body:
    /// [`scx_brep::op::settle`] puts it there and gives its warning. Under
    /// Defer it is certified too, unless the context given to [`finish`](Self::finish) is itself
    /// under Sample: give the context's own proofs here, or Prove. A caller who does not know which
    /// way its faces point, or asks it of [`Note::TurnedShell`], assembles under Prove.
    #[must_use]
    pub const fn under(mut self, proofs: Proofs) -> Self {
        self.mode = proofs;
        self
    }

    /// This assembly as one of faces built apart from the rest of their body (a refused
    /// body's faces built alone, [`build_as_surfaces`](crate::build_as_surfaces)), whose
    /// vertices span `outer`: the body's size ([`BuildError::GapPastBody`]'s rule, and the
    /// walls step's) is taken over `outer` as well as these faces' edges, the body's, not
    /// one face's (row PF2870). `outer` is the box of the body's vertices that lie on their
    /// edges' curves (within the allowance), which the box of its edges holds: the size taken
    /// is at most the body's own.
    #[must_use]
    pub fn within_body(mut self, outer: Extent3d) -> Self {
        self.body = Some(outer);
        self
    }

    /// This assembly by the rules of 0.8.0: an edge with a wide gap ([`wide`]) refuses the body, one
    /// over the gap of its curve is the whole curve ([`Self::over_the_gap`]), a piece of a closed curve
    /// that takes next to nothing of its range has no length ([`Self::is_rounding`]), two vertices by the
    /// closing point are taken to it ([`Self::short_across`]), and a void outside
    /// its solid or in another void stays ([`Self::idle_voids`]).
    #[must_use]
    pub(crate) const fn by_rules_of_0_8(mut self) -> Self {
        self.rules = Rules::Of0_8;
        self
    }

    /// Says that a rule that came after 0.8.0 had a part in how the faces given were read.
    pub(crate) const fn read_since_0_8(&mut self) {
        self.read_since_0_8 = true;
    }

    /// Whether it was said so.
    pub(crate) const fn is_read_since_0_8(&self) -> bool {
        self.read_since_0_8
    }

    /// Whether a face of the body is a spline's or a procedural surface's (where
    /// [`Self::under`] Defer and Sample leaves an edge's gap to the fit, row PF5824). It asks the
    /// kinds of the faces alone. Whether a gap was left so is [`Assembled::left_to_fit`], which only
    /// a body made can say.
    #[must_use]
    pub fn has_spline_face(&self) -> bool {
        self.faces
            .iter()
            .any(|f| matches!(f.surface, Surface::Nurbs(_) | Surface::Procedural(_)))
    }

    /// The body's size: the diagonal of the box of its edges (and of the whole body's
    /// vertices, [`Self::within_body`]); `None` with no edge. As the file draws them: a seam laid on
    /// its wall ([`Self::lay_seams`]) does not make the body larger, nor the gaps it may have wider.
    fn size(&self) -> Option<f64> {
        if self.drawn.is_some() {
            return self.drawn;
        }
        self.edges
            .iter()
            .filter_map(edge_in_box)
            .reduce(Extent3d::union)
            .map(|b| self.body.map_or(b, |o| b.union(o)))
            .map(|b| b.size().length())
    }

    /// The accuracy a gap, or a surface written as another kind, is allowed without a raise:
    /// the source's stated uncertainty, never below the document's zone.
    pub fn allowance(&self) -> f64 {
        allowance(*self.doc, self.uncertainty)
    }

    /// The document's resolution.
    pub fn resolution(&self) -> Resolution {
        self.doc.resolution()
    }

    /// The vertex already made for `key`.
    pub fn vertex_of(&self, key: u64) -> Option<Corner> {
        self.vertex_at
            .get(&key)
            .map(|&(id, point)| Corner { id, point })
    }

    /// The vertex for `key` at `point`, made now. Face by face, another vertex of this face
    /// within the join distance stands for it.
    ///
    /// # Errors
    ///
    /// [`BuildError::TableFull`] where the draft holds no more vertices.
    pub fn add_vertex(&mut self, key: u64, point: Point3) -> Result<Corner> {
        if let Some(c) = self.vertex_of(key) {
            return Ok(c);
        }
        if let Some(join) = self.join
            && let Some(near) = self.near_corner(key, point, join)
        {
            // Closing gaps: this face's other vertex within the allowance stands for it.
            self.vertex_at.insert(key, near);
            return Ok(Corner {
                id: near.0,
                point: near.1,
            });
        }
        let v = self.draft.add_vertex(VertexRecord::new(point))?;
        self.vertices.push((key, v, point));
        self.vertex_at.insert(key, (v, point));
        self.local.push((v, point));
        Ok(Corner { id: v, point })
    }

    /// The first vertex of this face within `join` of `point` that the vertex `key` is not kept apart
    /// from; those passed over are noted.
    fn near_corner(&mut self, key: u64, point: Point3, join: f64) -> Option<(VertexId, Point3)> {
        let mut apart = BTreeMap::new();
        for (&other, &edge) in self.apart.get(&key).into_iter().flatten() {
            if let Some(&(v, _)) = self.vertex_at.get(&other) {
                apart.entry(v).or_insert((other, edge));
            }
        }
        for &(v, p) in &self.local {
            if (p - point).length() > join {
                continue;
            }
            let Some(&(other, edge)) = apart.get(&v) else {
                return Some((v, p));
            };
            let vertices = [other.min(key), other.max(key)];
            if self.kept_apart.insert(vertices) {
                self.notes.push(Note::EndsKeptApart {
                    edge,
                    vertices,
                    apart: (p - point).length(),
                });
            }
        }
        None
    }

    /// From how many others the vertex `key` is kept apart: what [`Self::add_vertex`] reads for it.
    pub(crate) fn kept_from(&self, key: u64) -> usize {
        self.apart.get(&key).map_or(0, BTreeMap::len)
    }

    /// Keeps the two `vertices` of `edge` two in every face, however near each other they are, each
    /// pair noted once where a face would have made them one ([`Note::EndsKeptApart`]).
    pub(crate) fn keep_apart(&mut self, edge: u64, [a, z]: [u64; 2]) {
        for (one, other) in [(a, z), (z, a)] {
            let first = self.apart.entry(one).or_default().entry(other);
            first.and_modify(|e| *e = edge.min(*e)).or_insert(edge);
        }
    }

    /// Whether a face's own vertices within the allowance are made one (face by face).
    pub(crate) fn joins_near(&self) -> bool {
        self.join.is_some()
    }

    /// The edge already made for `key`, and whether it runs the source's way
    /// ([`Sense::Forward`]: from its first vertex to its second).
    pub fn edge_of(&self, key: u64) -> Option<(EdgeId, Sense)> {
        self.edge_at
            .get(&key)
            .map(|&(e, flipped)| (e, along(!flipped)))
    }

    /// The curve `edge` runs now; `None` for a collapsed edge or one not made.
    pub fn edge_curve(&self, edge: EdgeId) -> Option<Curve> {
        match self.draft.edge(edge)?.shape()? {
            EdgeShape::Curve { curve, .. } => Some(curve.clone()),
            EdgeShape::Collapsed => None,
        }
    }

    /// Points of the edge: its curve's middle, then its ends.
    pub fn edge_points(&self, edge: EdgeId) -> Vec<Point3> {
        let Some(e) = self.edges.by_id(edge) else {
            return Vec::new();
        };
        let mut points = vec![e.curve.point(e.interval.mid())];
        points.extend(e.ends.iter().filter_map(|&v| self.vertex_point(v)));
        points
    }

    /// The edge's written vertices' points, its first then its second; `None` for an edge the
    /// assembler does not hold or a vertex without a point.
    pub fn edge_ends(&self, edge: EdgeId) -> Option<[Point3; 2]> {
        let e = self.edges.by_id(edge)?;
        Some([self.vertex_point(e.ends[0])?, self.vertex_point(e.ends[1])?])
    }

    /// The curve the edge was read on and its interval on it, the curve running from the
    /// edge's first vertex to its second over the interval.
    pub fn edge_run(&self, edge: EdgeId) -> Option<(&Curve, Extent1d)> {
        self.edges.by_id(edge).map(|e| (&e.curve, e.interval))
    }

    /// A box certified to hold every point of the edge: its curve's enclosure over its
    /// interval ([`Curve::enclose_over`]). `None` for an edge it does not hold or a box that
    /// is not finite.
    pub fn edge_box(&self, edge: EdgeId) -> Option<Extent3d> {
        self.edges.by_id(edge).and_then(edge_in_box)
    }

    /// Where the vertex is.
    pub fn vertex_point(&self, vertex: VertexId) -> Option<Point3> {
        self.vertices.point_of(vertex)
    }

    /// The vertex's foot on its edge's curve: the analytic kinds' closed forms, a NURBS curve's
    /// certified search (charged to `budget`).
    fn foot(
        curve: &Curve,
        p: Point3,
        entity: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64> {
        curve
            .invert_within(p, None, budget, stop)
            .map(|i| i.foot().at)
            .map_err(|e| BuildError::Geometry {
                entity,
                cause: GeomCause::Curve(e),
            })
    }

    /// Whether `curve` from `lo` to `hi` is only a rounding: next to nothing of its range, and proved no
    /// longer than the zone. The range alone does not tell: a side of any length may take as little of it.
    /// 0.8.0 asked the range alone, and where the length says no an edge was read since.
    ///
    /// # Errors
    ///
    /// As [`Self::no_longer`].
    fn is_rounding(
        &mut self,
        curve: &Curve,
        [lo, hi]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool> {
        if hi <= lo {
            return Ok(true);
        }
        let ParamDomain::Bounded(whole) = curve.domain() else {
            return Ok(false);
        };
        if hi - lo > 1e-9 * whole.length() {
            return Ok(false);
        }
        if self.rules == Rules::Of0_8 {
            return Ok(true);
        }
        let zone = self.resolution().zone().mm();
        let short = Self::no_longer(curve, [lo, hi], zone, budget, stop)?;
        self.read_since_0_8 |= !short;
        Ok(short)
    }

    /// The rule of 0.8.0 for two vertices near the closing point of `curve`: whether the pieces of the
    /// edge on either side of that point, from `t0` to the end and from the start to `t1`, are each
    /// proved at most twice the allowance long, one that takes next to nothing of the range taken as so.
    ///
    /// # Errors
    ///
    /// [`BuildError::Pending`] where a length is left open, as 0.8.0 refused the edge `id`;
    /// [`BuildError::Geometry`] where it cannot be read; [`BuildError::Exhausted`] and
    /// [`BuildError::Cancelled`].
    fn short_across(
        &self,
        curve: &Curve,
        whole: Extent1d,
        [t0, t1]: [f64; 2],
        id: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool> {
        let limit = 2.0 * self.allowance();
        let mut all = true;
        for (lo, hi) in [(t0, whole.max()), (whole.min(), t1)] {
            let Some(piece) = Extent1d::new(lo, hi).filter(|_| hi - lo > 1e-9 * whole.length())
            else {
                continue;
            };
            match curve.length_at_most_paid(piece, limit, SEAM_PIECE_PIECES, budget, stop) {
                Ok(Some(short)) => all &= short,
                Ok(None) => {
                    return Err(BuildError::Pending {
                        entity: id,
                        waits: Waits::BSplineCurve,
                    });
                }
                Err(CurveError::Exhausted(e)) => return Err(BuildError::Exhausted(e)),
                Err(CurveError::Stopped) => return Err(BuildError::Cancelled),
                Err(e) => {
                    return Err(BuildError::Geometry {
                        entity: id,
                        cause: GeomCause::Curve(e),
                    });
                }
            }
        }
        Ok(all)
    }

    /// The rule of 0.8.0 for [`Self::knot_at`]: of every knot that takes next to nothing of the range
    /// from `t0` and whose point is the vertex `p` within the allowance, the nearest.
    ///
    /// # Errors
    ///
    /// As [`Self::no_longer`].
    fn knot_at_0_8(
        &self,
        curve: &Curve,
        knots: &[f64],
        t0: f64,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>> {
        let ParamDomain::Bounded(whole) = curve.domain() else {
            return Ok(None);
        };
        let eps = 1e-9 * whole.length();
        let from = knots.partition_point(|&k| t0 - k > eps);
        let to = knots.partition_point(|&k| k - t0 <= eps);
        let near = knots.get(from..to).unwrap_or_default();
        stop.check().map_err(|_| BuildError::Cancelled)?;
        (budget.charge(near.len() as u64)).map_err(BuildError::Exhausted)?;
        let mut best: Option<f64> = None;
        for (i, &k) in near.iter().enumerate() {
            crate::geom::poll(i, stop).map_err(|_| BuildError::Cancelled)?;
            if best.is_none_or(|b| (k - t0).abs() < (b - t0).abs())
                && (curve.point(k) - p).length() <= self.allowance()
            {
                best = Some(k);
            }
        }
        Ok(best)
    }

    /// Whether `curve` from `lo` to `hi` is proved no longer than `limit`, each piece of it charged
    /// before it is made; not where that is left open.
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] and [`BuildError::Cancelled`] where the question was cut short.
    fn no_longer(
        curve: &Curve,
        [lo, hi]: [f64; 2],
        limit: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool> {
        let Some(piece) = Extent1d::new(lo, hi) else {
            return Ok(false);
        };
        match curve.length_at_most_paid(piece, limit, SEAM_PIECE_PIECES, budget, stop) {
            Ok(short) => Ok(short == Some(true)),
            Err(CurveError::Exhausted(e)) => Err(BuildError::Exhausted(e)),
            Err(CurveError::Stopped) => Err(BuildError::Cancelled),
            Err(_) => Ok(false),
        }
    }

    /// The knot of a spline that the vertex `p`, its foot at `t0`, stands at: the nearest on either
    /// side of `t0` that is only a rounding away and whose point is the vertex within the allowance,
    /// the nearer of two. `None` where there is none, and where `t0` is a knot itself.
    ///
    /// Only the next knot on each side is asked about. One beyond it is farther along the curve, so it
    /// is no rounding where the next is none; where the next is one and its point is not the vertex,
    /// the vertex is at no knot.
    ///
    /// # Errors
    ///
    /// As [`Self::no_longer`].
    fn knot_at(
        &mut self,
        curve: &Curve,
        t0: f64,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>> {
        let Curve::Nurbs(n) = curve else {
            return Ok(None);
        };
        if self.rules == Rules::Of0_8 {
            return self.knot_at_0_8(curve, n.knots(), t0, p, budget, stop);
        }
        let knots = n.knots();
        let (before, from) = knots.split_at(knots.partition_point(|&k| k < t0));
        let (below, above) = (before.last().copied(), from.first().copied());
        if above == Some(t0) {
            return Ok(None);
        }
        let mut next = [below, above];
        if let [Some(x), Some(y)] = next
            && y - t0 < t0 - x
        {
            next.reverse();
        }
        for k in next.into_iter().flatten() {
            if self.is_rounding(curve, [k.min(t0), k.max(t0)], budget, stop)? {
                if (curve.point(k) - p).length() <= self.allowance() {
                    return Ok(Some(k));
                }
                // 0.8.0 looked on.
                self.read_since_0_8 = true;
            }
        }
        Ok(None)
    }

    /// Whether an edge from `ends[0]`, its foot at `t0`, to `ends[1]`, its foot at `t1`, is the gap
    /// a bounded `curve` that closes within the allowance leaves between its end and its start,
    /// and not the curve: the feet are within the zone of those two ends, along the curve. Where
    /// the ends meet but for a rounding, a foot there may be at either of them and tells nothing,
    /// so the two points must also be no farther apart than twice the gap. Two points closer than
    /// that are read as the gap, as the file says, even where the gap is only a rounding.
    ///
    /// 0.8.0 did not ask: by its rules none is, and one that is now was read since.
    ///
    /// # Errors
    ///
    /// As [`Self::no_longer`].
    pub(crate) fn over_the_gap(
        &mut self,
        curve: &Curve,
        [t0, t1]: [f64; 2],
        ends: [Point3; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool> {
        let Some(whole) = self.gap_between(curve, ends).filter(|_| t1 < t0) else {
            return Ok(false);
        };
        let zone = self.resolution().zone().mm();
        for [lo, hi] in [[t0, whole.max()], [whole.min(), t1]] {
            if hi > lo && !Self::no_longer(curve, [lo, hi], zone, budget, stop)? {
                return Ok(false);
            }
        }
        self.read_since_0_8 = true;
        Ok(true)
    }

    /// The domain of a bounded `curve` that closes within the allowance, where the two points are no
    /// farther apart than twice the gap it leaves ([`Self::over_the_gap`]); `None` by the rules of
    /// 0.8.0.
    fn gap_between(&self, curve: &Curve, ends: [Point3; 2]) -> Option<Extent1d> {
        if self.rules == Rules::Of0_8 {
            return None;
        }
        let ParamDomain::Bounded(whole) = curve.domain() else {
            return None;
        };
        let gap = (curve.point(whole.max()) - curve.point(whole.min())).length();
        (gap <= self.allowance() && (ends[1] - ends[0]).length() <= 2.0 * gap).then_some(whole)
    }

    /// [`Self::over_the_gap`] of an edge from `ends[0]` to `ends[1]`, its feet charged to
    /// `budget`: none is asked for where the curve or the two points already say no. `None` where a
    /// foot is not found or the question was cut short.
    pub(crate) fn is_over_the_gap(
        &mut self,
        curve: &Curve,
        ends: [Point3; 2],
        curve_entity: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<bool> {
        if self.gap_between(curve, ends).is_none() {
            return Some(false);
        }
        let mut foot = |p| Self::foot(curve, p, curve_entity, budget, stop).ok();
        let feet = [foot(ends[0])?, foot(ends[1])?];
        self.over_the_gap(curve, feet, ends, budget, stop).ok()
    }

    /// The edge `edge` is the whole of its curve, though it is written from the curve's end to its
    /// start: another edge runs over the gap.
    pub(crate) fn runs_whole(&mut self, edge: u64) {
        self.whole.insert(edge);
    }

    /// Whether [`Self::runs_whole`] names `edge`.
    pub(crate) fn is_whole(&self, edge: u64) -> bool {
        self.whole.contains(&edge)
    }

    /// Whether `curve` from the foot of `ends[0]` to that of `ends[1]` (forward round a
    /// period; either way on an open curve) is certified no longer than `limit` (mm): the
    /// feet and the pieces of the length charged to `budget`, the length settled within the pin's
    /// `SEAM_PIECE_PIECES` pieces, or those its knots cut where they are more. `None` where a foot or
    /// the length is not settled. `curve_entity` names the curve to a foot's error.
    pub fn length_at_most(
        curve: &Curve,
        ends: [Point3; 2],
        limit: f64,
        curve_entity: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<bool> {
        let t0 = Self::foot(curve, ends[0], curve_entity, budget, stop).ok()?;
        let mut t1 = Self::foot(curve, ends[1], curve_entity, budget, stop).ok()?;
        if let Some(period) = curve.domain().period() {
            t1 = t0 + (t1 - t0).rem_euclid(period);
        }
        let piece = Extent1d::new(t0.min(t1), t0.max(t1))?;
        curve
            .length_at_most_paid(piece, limit, SEAM_PIECE_PIECES, budget, stop)
            .ok()
            .flatten()
    }

    /// A closed edge (its one vertex `p` at both ends) on a curve over `whole` whose ends do
    /// not meet: a full turn written as a curve that runs on past it (a periodic curve
    /// unrolled, as a record keeps a turn whose seam moved), so the curve passes the vertex
    /// twice. The edge is the loop between those two passes, each at its nearest point to
    /// the vertex; the passes are the stretches of the curve proved within the allowance of
    /// the vertex ([`passes::passes`]). `[edge, curve]` are the entities named.
    ///
    /// # Errors
    ///
    /// [`BuildError::Degenerate`] where the curve passes the vertex once, or three times or
    /// more (which loop is the edge is not said), [`BuildError::Pending`] where the passes
    /// are not settled, [`BuildError::Geometry`] for the nearest-point search's refusal.
    fn loop_on_open_curve(
        &self,
        curve: &Curve,
        whole: Extent1d,
        p: Point3,
        [edge, entity]: [u64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(f64, f64)> {
        let found =
            passes::passes(curve, whole, p, self.allowance(), budget, stop).map_err(|e| {
                BuildError::Geometry {
                    entity,
                    cause: GeomCause::Curve(e),
                }
            })?;
        match found.as_deref() {
            Some(&[x, y]) if x < y => Ok((x, y)),
            Some(_) => Err(BuildError::Degenerate { edge }),
            None => Err(BuildError::Pending {
                entity: edge,
                waits: Waits::BSplineCurve,
            }),
        }
    }

    /// The edge `spec` gives, made now (step 1), and whether it runs the source's way. The
    /// vertices' feet are charged to `budget`.
    ///
    /// # Errors
    ///
    /// [`BuildError::Geometry`] where a foot cannot be found, [`BuildError::Degenerate`] for
    /// an edge of no length, [`BuildError::TableFull`] where the draft is full.
    pub fn add_edge(
        &mut self,
        spec: EdgeSpec,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(EdgeId, Sense)> {
        if let Some(e) = self.edge_of(spec.entity) {
            return Ok(e);
        }
        let EdgeSpec {
            entity: id,
            curve_entity: g,
            mut curve,
            start,
            end,
            same_sense: same,
        } = spec;
        let (a, b) = ((start.id, start.point), (end.id, end.point));
        let (mut s, mut t) = if same { (a, b) } else { (b, a) };
        let mut flipped = !same;
        let mut t0 = Self::foot(&curve, s.1, g, budget, stop)?;
        let mut t1 = Self::foot(&curve, t.1, g, budget, stop)?;
        // Two vertices whose feet on an open spline are one end (both past it): where the
        // spline is straight, it is read as its line, whose feet tell them apart (the pin's
        // `open_or_closed` and `map_line`, #26236).
        if s.0 != t.0
            && let Curve::Nurbs(n) = &curve
            && let ParamDomain::Bounded(whole) = curve.domain()
            && (t1 - t0).abs() <= SAME_FOOT * whole.length()
            && (curve.point(whole.max()) - curve.point(whole.min())).length() > self.allowance()
            && let Some(line) = straight_spline(n, self.allowance())
        {
            curve = Curve::Line(line);
            t0 = Self::foot(&curve, s.1, g, budget, stop)?;
            t1 = Self::foot(&curve, t.1, g, budget, stop)?;
        }
        if let Some(period) = curve.domain().period() {
            t1 = once_round(t0, t1, period, s.0 == t.0);
        } else if s.0 == t.0 {
            // One vertex on a curve with no period: the edge is the whole of a curve whose
            // ends meet within the allowance (a closed B-spline), from its start to its end;
            // the vertex's gap to both ends is enclosed with the others. On a curve whose ends
            // do not meet it is the loop between the curve's two passes through the vertex.
            let ParamDomain::Bounded(whole) = curve.domain() else {
                return Err(BuildError::Degenerate { edge: id });
            };
            let closes =
                (curve.point(whole.max()) - curve.point(whole.min())).length() <= self.allowance();
            if closes {
                // A vertex off the curve's closing point (a thread's end loop as some writers
                // give it): the edge is the whole curve started at its vertex, the curve restarted
                // there (the pin's `open_or_closed`).
                let off = (s.1 - curve.point(whole.min())).length() > self.allowance()
                    && (s.1 - curve.point(whole.max())).length() > self.allowance();
                // A vertex at a knot (where the file's curve joins its pieces) starts the curve at
                // the knot, not a rounding beside it, whose span would be a rounding long: only a
                // knot whose point is the vertex within the allowance (the pin's rule).
                if let Some(k) = self.knot_at(&curve, t0, s.1, budget, stop)? {
                    t0 = k;
                }
                if off
                    && !self.is_rounding(&curve, [whole.min(), t0], budget, stop)?
                    && !self.is_rounding(&curve, [t0, whole.max()], budget, stop)?
                    && let Curve::Nurbs(n) = &curve
                    && let Some(r) = restarted(n, t0, self.allowance())
                {
                    let d = r.domain();
                    (t0, t1) = (d.min(), d.max());
                    curve = Curve::Nurbs(Arc::new(r));
                } else {
                    (t0, t1) = (whole.min(), whole.max());
                }
            } else {
                // One vertex on a curve that runs on past it (a turn written as a spline
                // that goes round more than once): the edge is the loop between the curve's
                // two passes through the vertex (the pin's `loop_on_open_curve`).
                (t0, t1) = self.loop_on_open_curve(&curve, whole, s.1, [id, g], budget, stop)?;
            }
        } else if !self.is_whole(id)
            && self.over_the_gap(&curve, [t0, t1], [s.1, t.1], budget, stop)?
        {
            // From the end of a curve that closes only within the allowance to its start: the
            // edge is the gap between them, which the curve does not run over.
            curve = Curve::Line(Line::through(s.1, t.1).map_err(|e| BuildError::Geometry {
                entity: id,
                cause: GeomCause::Curve(e),
            })?);
            (t0, t1) = (0.0, 1.0);
            self.notes.push(Note::SegmentBetweenVertices { edge: id });
        } else if let ParamDomain::Bounded(whole) = curve.domain()
            && t1 < t0
            && (curve.point(whole.max()) - curve.point(whole.min())).length() <= self.allowance()
        {
            // A piece of a closed curve with no period (a loft's section spline) through
            // its closing point: a vertex there stands at both ends of the domain, and the
            // piece runs forward from `t0` to the end or from the start to `t1`.
            let near = self.allowance();
            let at_close = |p: Point3| (p - curve.point(whole.min())).length() <= near;
            let start_at_end = self.is_rounding(&curve, [t0, whole.max()], budget, stop)?;
            let end_at_start = self.is_rounding(&curve, [whole.min(), t1], budget, stop)?;
            let (start_near, end_near) =
                (start_at_end || at_close(s.1), end_at_start || at_close(t.1));
            // Two vertices near each other, one of them near the closing point and neither at its
            // parameter: whether the edge is the few µm between them or the rest of the curve (a rim
            // written from a vertex a hair before the closing point round to another a hair before
            // that one), it is the curve restarted at the start's foot, running round to the end's.
            // So both vertices stay on the edge, as far apart as the file has them. The pin takes
            // both ends of the rest to the closing point (the whole curve), which leaves each vertex
            // its gap to it as its accuracy, so that the larger ball holds the other vertex and the
            // check refuses the two as one (`VerticesWithinCoincidence`); here no gap is made (truth
            // over pin, PF94 #25024's `cylinder_rim_two_edges_at_spline_seam`). Decided from the
            // vertices alone.
            let (at_start, at_end) = match self.rules {
                // Where one of the two stands at the closing point, the other stays where it is.
                Rules::Current => (!end_at_start, !start_at_end),
                Rules::Of0_8 => {
                    let short = start_near
                        && end_near
                        && self.short_across(&curve, whole, [t0, t1], id, budget, stop)?;
                    (!short, !short)
                }
            };
            let beside = !start_at_end
                && !end_at_start
                && match self.rules {
                    Rules::Current => {
                        (start_near || end_near) && (s.1 - t.1).length() <= 2.0 * self.allowance()
                    }
                    Rules::Of0_8 => start_near && end_near && at_start,
                };
            // Where one alone is near, 0.8.0 took it to the closing point; where both are, it may have,
            // or refused the edge.
            self.read_since_0_8 |=
                beside || (start_near && end_near && start_at_end != end_at_start);
            if beside && let Curve::Nurbs(n) = &curve {
                let r = restarted(n, t0, self.allowance()).ok_or(BuildError::Pending {
                    entity: id,
                    waits: Waits::BSplineCurve,
                })?;
                t1 += whole.length();
                curve = Curve::Nurbs(Arc::new(r));
            } else {
                if start_at_end || (start_near && at_start) {
                    t0 = whole.min();
                }
                if end_at_start || (end_near && at_end) {
                    t1 = whole.max();
                }
            }
            if t1 <= t0 {
                if let Curve::Nurbs(n) = &curve
                    && let Some(r) = restarted(n, t0, self.allowance())
                {
                    // Across the closing point, neither vertex at it or the few µm across
                    // it: the curve restarted at the edge's start, which runs on round to its
                    // end (the pin's `open_or_closed`). The restarted curve runs from `t0`,
                    // the piece before it shifted on by the domain's length.
                    t1 += whole.length();
                    curve = Curve::Nurbs(Arc::new(r));
                } else {
                    core::mem::swap(&mut s, &mut t);
                    core::mem::swap(&mut t0, &mut t1);
                    flipped = !flipped;
                    self.notes.push(Note::TurnedEdge { edge: id });
                }
            }
        } else if t1 < t0 {
            core::mem::swap(&mut s, &mut t);
            core::mem::swap(&mut t0, &mut t1);
            flipped = !flipped;
            self.notes.push(Note::TurnedEdge { edge: id });
        }
        // A control polygon that turns back on itself within the allowance is a wiggle of the
        // file's, taken out before anything is measured on the curve (the pin's
        // `unfolded_curve`). Its ends and knots stay, so the interval does too.
        if let Curve::Nurbs(n) = &curve
            && let Some(u) = crate::geom::unfold::curve(n, Length::from_mm(self.allowance()))
                .map_err(|n| n.at(g))?
        {
            curve = Curve::Nurbs(Arc::new(u));
        }
        // Topology first: a straight edge (a line, or a spline straight within the allowance)
        // whose vertices both lie far off it (a direction or a magnitude written wrong) is the
        // segment between its vertices, which the faces it bounds share (the pin's
        // `Builder::edge`, #26236). Far is the pin's: its `VERTEX_GAP_MARGIN` (1.5) times the
        // gap past its `MAX_TOLERANCE` (1 mm). Unlike the pin, a curve that runs through one
        // of its vertices keeps its shape and the far vertex is raised to its gap: that vertex
        // is the one written off (`tp_step`'s
        // `a_vertex_far_off_its_edges_is_raised_and_noted_not_refused`, which the pin refuses).
        if s.0 != t.0 && s.1 != t.1 {
            let far = far_off(&curve, [(t0, s.1), (t1, t.1)]);
            let straight = || match &curve {
                Curve::Line(_) => true,
                Curve::Nurbs(n) => straight_spline(n, self.allowance()).is_some(),
                _ => false,
            };
            if far && straight() {
                curve = Curve::Line(Line::through(s.1, t.1).map_err(|e| BuildError::Geometry {
                    entity: id,
                    cause: GeomCause::Curve(e),
                })?);
                (t0, t1) = (0.0, 1.0);
                self.notes.push(Note::SegmentBetweenVertices { edge: id });
            }
        }
        let interval = Extent1d::new(t0, t1)
            .filter(|_| t1 > t0)
            .ok_or(BuildError::Degenerate { edge: id })?;
        let ends = [s.0, t.0];
        // A copy of an edge already read: the same curve over the same interval between the
        // same two vertices. A writer gives an edge of more than two uses (where a solid
        // touches itself along a line, or two solids meet along one) one `EDGE_CURVE` for each
        // wedge of material round it, so that each has two uses; the copies are the one edge
        // (PF1070). Only two wedges are joined (an edge of four uses), whose radial order
        // the wedges decide ([`Self::wedges`]). Face by face, each face's edges are its own
        // and the stitch joins them.
        if self.join.is_none()
            && let Some(first) = self
                .by_ends
                .get(&ends)
                .into_iter()
                .flatten()
                .filter_map(|&i| self.edges.get(i))
                .find(|e| e.file && e.ends == ends && e.interval == interval && e.curve == curve)
            && !self.copies.iter().any(|c| c.1 == first.entity)
        {
            let (eid, entity) = (first.id, first.entity);
            self.copies.push((id, entity));
            self.edge_at.insert(id, (eid, flipped));
            return Ok((eid, along(!flipped)));
        }
        let eid = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval,
            },
            ends,
        ))?;
        if self.join.is_none() {
            self.by_ends.entry(ends).or_default().push(self.edges.len());
        }
        self.edges.push(EdgeIn {
            entity: id,
            id: eid,
            curve,
            interval,
            ends,
            file: true,
            owed: None,
        });
        self.edge_at.insert(id, (eid, flipped));
        Ok((eid, along(!flipped)))
    }

    /// Records a use of the edge `key` in the face read next, in `sense` about that face's
    /// normal, where `key` is a copy ([`add_edge`](Self::add_edge)): the use bounds the
    /// copy's wedge of material.
    pub fn copy_use(&mut self, key: u64, sense: Sense) {
        if self.copies.iter().any(|c| c.0 == key) {
            self.copy_uses.push((key, self.faces.len(), sense));
        }
    }

    /// Says that the source states `tolerance` of the edge `key` added before: how far the edge's
    /// curve, its ends and the trims it gives of it on its faces may lie from each other. A given
    /// trim is held to it and the face's allowance, a zone, together, where it is more than the
    /// edge's own gap ([`BoundSpec`]), up to [`MAX_ACCURACY_RATIO`] zones. The trim's gap as found is
    /// recorded. A curve off a face is judged as before, by the source's one uncertainty. Of two keys
    /// of one edge the larger counts.
    pub fn edge_tolerance(&mut self, key: u64, tolerance: Length) {
        let t = tolerance.mm();
        let zone = self.resolution().zone().mm();
        if !(t.is_finite() && t > zone) {
            return;
        }
        // a copy's key is the edge's it copies
        let Some(edge) = (self.edge_at.get(&key))
            .and_then(|&(e, _)| self.edges.slot_of(e))
            .and_then(|i| self.edges.get(i))
        else {
            return;
        };
        let widest = self.stated.entry(edge.entity).or_insert(t);
        *widest = widest.max(t).min(MAX_ACCURACY_RATIO * zone);
    }

    /// The tolerances the source states ([`edge_tolerance`](Self::edge_tolerance)) by the edges made,
    /// the pieces of one cut included.
    fn stated_by_edge(&self, budget: &mut Budget, stop: &Stop) -> Result<BTreeMap<EdgeId, Length>> {
        let mut by_edge = BTreeMap::new();
        // perf: one look-up an edge, where the source states a tolerance of any.
        if self.stated.is_empty() {
            return Ok(by_edge);
        }
        (budget.charge(self.edges.len() as u64)).map_err(BuildError::Exhausted)?;
        for (i, e) in self.edges.iter().enumerate() {
            crate::geom::poll(i, stop).map_err(|_| BuildError::Cancelled)?;
            if let Some(&t) = self.stated.get(&e.entity) {
                by_edge.insert(e.id, Length::from_mm(t));
            }
        }
        Ok(by_edge)
    }

    /// Takes back the shells `gone`, by index, whose every face the caller has left out: a shell
    /// without a face bounds nothing. The faces given keep their shells.
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] and [`BuildError::Cancelled`]: every shell and every face is
    /// charged first. Without a shell to take back nothing is.
    pub(crate) fn leave_out_shells(
        &mut self,
        gone: &BTreeSet<usize>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<()> {
        if gone.is_empty() {
            return Ok(());
        }
        stop.check().map_err(|_| BuildError::Cancelled)?;
        let work = self.shells.len().saturating_add(self.faces.len());
        budget.charge(work as u64).map_err(BuildError::Exhausted)?;
        // Each shell's place among those that stay, by its place now.
        let mut places = Vec::with_capacity(self.shells.len());
        let mut kept = Vec::with_capacity(self.shells.len());
        for (k, shell) in core::mem::take(&mut self.shells).into_iter().enumerate() {
            crate::geom::poll(k, stop).map_err(|_| BuildError::Cancelled)?;
            places.push(kept.len());
            if !gone.contains(&k) {
                kept.push(shell);
            }
        }
        self.shells = kept;
        for (k, f) in self.faces.iter_mut().enumerate() {
            crate::geom::poll(k, stop).map_err(|_| BuildError::Cancelled)?;
            if let Some(&place) = places.get(f.shell) {
                f.shell = place;
            }
        }
        Ok(())
    }

    /// Counts a face the caller leaves out here, so that the faces given after it keep the
    /// numbers they have with it ([`Built::face_numbers`](crate::Built::face_numbers)).
    pub fn number_unused(&mut self) {
        self.unused_numbers.push(self.faces.len());
    }

    /// The face `spec` gives: its outer bound first where the source marks one. Face by face,
    /// this closes the face: the next face's vertices and edges are its own.
    pub fn add_face(&mut self, spec: FaceSpec) {
        let FaceSpec {
            entity,
            shell,
            surface,
            natural,
            bounds,
            points,
        } = spec;
        let mut outer = None;
        let mut loops = Vec::with_capacity(bounds.len());
        let mut given = Vec::new();
        for b in bounds {
            if b.outer && outer.is_none() {
                outer = Some(loops.len());
            }
            for (&(e, s), p) in b.uses.iter().zip(b.pcurves) {
                let curve = self.draft.edge(e).and_then(|v| match v.shape() {
                    Some(EdgeShape::Curve { curve, .. }) => Some(curve.clone()),
                    _ => None,
                });
                if let (Some(p), Some(c)) = (p, curve) {
                    given.push((e, s, p, c));
                }
            }
            loops.push(b.uses);
        }
        if let Some(o) = outer {
            let first = loops.remove(o);
            loops.insert(0, first);
        }
        let mut surface = surface;
        if loops.len() == 2
            && points.is_empty()
            && let Some(seated) = self.on_rims(&surface, &loops)
        {
            surface = seated;
            given.clear();
        }
        self.faces.push(FaceIn {
            entity,
            of: (self.given, Made::Itself),
            shell,
            surface,
            natural,
            marked: outer.is_some(),
            loops,
            points,
            given,
            id: None,
        });
        self.given += 1;
        if self.join.is_some() {
            // A face of its own: nothing of the others' edges and vertices is shared.
            self.vertex_at.clear();
            self.edge_at.clear();
            self.local.clear();
        }
    }

    /// A sphere face of two bounds whose every edge is a circle about one axis through its
    /// centre (two latitudes of it, a band or a slice's side) on a sphere whose placement
    /// puts its poles off that axis: the same sphere placed on the first rim's axes, its
    /// poles on the rims' axis (the pin's `Assembly::add_face`: "an arbitrary placement
    /// cannot put a pole on a rim", PF3208). A pole on a rim leaves the face's loop through
    /// it winding round nothing, and the seam from the other rim to that pole crosses it.
    /// The rims' test is the pin's `form::on_frame`: centre within the allowance of the
    /// axis, normal along it within `1e-9`. A sphere already placed on that axis is left
    /// as it is (the pin places it again on the rim's `x`, the same poles). The pin counts a
    /// `VERTEX_LOOP` as one of the two bounds; here both are loops of edges, since a writer's
    /// vertex loop stands on a pole of the file's placement and moving the poles strands it
    /// (`sc_b17_step` ball with holes and a pole vertex loop).
    fn on_rims(&self, surface: &Surface, loops: &[Vec<(EdgeId, Sense)>]) -> Option<Surface> {
        let Surface::Sphere(sphere) = surface else {
            return None;
        };
        let circle = |e: EdgeId| match self.draft.edge(e).and_then(scx_brep::Edge::shape) {
            Some(EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            }) => Some(*c.frame()),
            _ => None,
        };
        let rim = circle(loops.first()?.first()?.0)?;
        let (o, z) = (sphere.frame().origin(), rim.z());
        let along = |a: scx_num::vector3d::Vec3| (a.dot(*z).abs() - 1.0).abs() <= 1e-9;
        if along(*sphere.frame().z()) {
            return None;
        }
        let tol = self.allowance();
        let coaxial = loops.iter().flatten().all(|&(e, _)| {
            circle(e).is_some_and(|f| {
                let d = f.origin() - o;
                (d - *z * d.dot(*z)).length() <= tol && along(*f.z())
            })
        });
        if !coaxial {
            return None;
        }
        let frame = Frame::from_axes(o, *rim.x(), *z).ok()?;
        scx_surface::Sphere::new(frame, sphere.radius(), sphere.sense())
            .ok()
            .map(Surface::Sphere)
    }

    /// Records what the source's reading changed, in order with the assembly's own notes.
    pub fn note(&mut self, note: Note) {
        self.notes.push(note);
    }

    /// Records which part of which spindle torus the spline of face `face` is.
    pub(crate) fn on_spindle(&mut self, face: u64, spindle: seam::apple::Spindle) {
        self.spindles.insert(face, spindle);
    }

    /// Records a face built on a quadric its source wrote as another kind.
    pub fn recognized(&mut self, recognition: Recognition) {
        self.recognized.push(recognition);
    }

    /// Steps 2 to 4: the finished body and what the assembly says. The gaps and the fitter are
    /// charged to a fresh budget of `cx`'s.
    ///
    /// # Errors
    ///
    /// [`BuildError`]: a gap the budget leaves undecided or cannot measure, a face whose loops
    /// cannot be placed, a shell that cannot be oriented or bounds no volume, a kind or shape a
    /// later task reads ([`BuildError::Pending`]), or records that do not finish.
    pub fn finish(self, cx: &mut Cx<'_>) -> Result<(Brep, Assembled)> {
        let mut budget = cx.budget();
        self.finish_on(cx, &mut budget)
    }

    /// [`Assembler::finish`], the gaps and the fitter charged to `budget`: the rest of a
    /// build's one budget (row PF1836).
    ///
    /// # Errors
    ///
    /// As [`Assembler::finish`].
    pub fn finish_on(mut self, cx: &mut Cx<'_>, budget: &mut Budget) -> Result<(Brep, Assembled)> {
        self.model_closure();
        self.sheet_copies()?;
        // A shallow step's floor bounded straight by the edges of the face above it (its walls
        // left out) gets those walls back, before anything is measured on its edges.
        self.walls(budget, cx.stop)?;
        self.split_at_poles(budget, cx.stop)?;
        // Which side of its loop a face between two poles is on, by the faces beside it, before
        // its seams and gaps are read on it.
        self.settle_lunes();
        self.seams(budget, cx.stop)?;
        self.lay_seams(budget, cx.stop)?;
        self.gaps(budget, cx.stop)?;
        self.pole_meridians(budget, cx.stop)?;
        self.pieces();
        let shells = self.shells()?;
        let meridians = core::mem::take(&mut self.meridians);
        let stated = self.stated_by_edge(budget, cx.stop)?;
        self.write_faces(
            &shells,
            Fit {
                budget: &mut *budget,
                stop: cx.stop,
                held: self.held.clone(),
                entities: self.edges.iter().map(|e| (e.id, e.entity)).collect(),
                meridians,
                stated: &stated,
                proofs: self.mode,
                rules: self.rules,
                since_0_8: false,
            },
        )?;
        self.unfolded()?;
        self.orient(&shells)?;
        self.wedges(&shells)?;
        let body = self.finish_draft(&shells, budget, cx)?;
        if let Some(e) = self.held.take() {
            return Err(e);
        }
        // The list of where each face came of.
        cx.stop.check().map_err(|_| BuildError::Cancelled)?;
        let work = self.faces.len() + self.unused_numbers.len();
        budget.charge(work as u64).map_err(BuildError::Exhausted)?;
        let mut before = (0, None);
        let unused_numbers = (self.unused_numbers.iter())
            .map(|&n| {
                // A face of a void left out is in the body no more: the one before those.
                for f in self.faces.get(before.0..n).into_iter().flatten() {
                    before = (before.0 + 1, f.id.or(before.1));
                }
                before.1
            })
            .collect();
        let parts = Assembled {
            read_since_0_8: self.read_since_0_8 || !self.kept_wide.is_empty(),
            met_nesting_limit: false,
            recognized: self.recognized,
            raised: self.raised,
            notes: self.notes,
            edge_repairs: Vec::new(),
            faces: self
                .faces
                .iter()
                .filter_map(|f| f.id.map(|id| (f.entity, id)))
                .collect(),
            natural: self.faces.iter().map(|f| (f.entity, f.natural)).collect(),
            edges: self
                .edges
                .iter()
                .filter(|e| e.file)
                .flat_map(|e| {
                    let copies = self.copies.iter().filter(move |c| c.1 == e.entity);
                    core::iter::once((e.entity, e.id)).chain(copies.map(move |c| (c.0, e.id)))
                })
                .collect(),
            vertices: self.vertices.iter().map(|&(s, v, _)| (s, v)).collect(),
            proofs: self.proofs,
            kept_past: self.kept_past,
            kept_on_one: self.kept_on_one,
            kept_wide: self.kept_wide,
            pieces: self
                .split
                .iter()
                .map(|(shell, firsts)| {
                    let ids = firsts
                        .iter()
                        .filter_map(|&fi| self.faces.get(fi).and_then(|f| f.id))
                        .collect();
                    (*shell, ids)
                })
                .collect(),
            left_to_fit: self.left_to_fit,
            unused_numbers,
            origins: (self.faces.iter())
                .filter_map(|f| {
                    let (place, made) = f.of;
                    f.id.map(|face| FaceOrigin { place, made, face })
                })
                .collect(),
        };
        Ok((body, parts))
    }

    /// The gap's upper bound, or `None` within the zone: decided against `reach.to` and,
    /// past it, searched to a bracket half the zone wide; a gap decided within `reach.to` but
    /// not within the zone keeps the upper bound the decision reached, never the zone and
    /// never none (PF2387: under [`ProvedTo::Source`] such a bound may be looser than the one
    /// the zone's question would reach, never untrue).
    ///
    /// A search that floating point ends first ([`Short::Precision`]) still holds the gap in
    /// the bracket it reached: its upper bound is certified, so it is recorded as a decided
    /// one's is, the bracket's width left in the accuracy (row PF2029; a budget or the stop
    /// ending it is still the build's refusal, [`BuildError::Undecided`]). The pin's SMLib
    /// measures every gap by sampling and never leaves one open.
    fn gap(
        reach: Reach,
        entity: u64,
        kind: GapKind,
        run: impl FnOnce(
            (Aim, Aim, &dyn Fn(Bracket) -> bool),
        ) -> core::result::Result<(Bracket, Option<Bracket>), GapError>,
    ) -> Result<Option<f64>> {
        let fail = |e: GapError| match e {
            GapError::Undecided { reached, why } => BuildError::Undecided {
                entity,
                gap: kind,
                reached,
                why,
            },
            cause => BuildError::Gap { entity, cause },
        };
        // Past the zone, or undecided at it, the bracket to record, asked of the same search
        // as the zone's question (row SD157). The zone is decided, or left straddled once the
        // bracket is as narrow as the one recorded: the search's points are padded for the
        // recorded width, so a gap within that padding of the zone is never decided against it,
        // and asking on ran to the build's whole budget (row PF2027).
        // Under [`ProvedTo::Source`] the question is the allowance's (PF2387); a gap past it
        // is raised past the file's claim anyway, so it is searched to the document's width,
        // as under [`ProvedTo::Document`]: a looser bound there would only widen a raise (on
        // the slow STEP extracts, past scx's validity limit where the true gap is under it).
        // So is a gap decided within `to` whose bound is past the accuracy the kernel keeps
        // (`MAX_ACCURACY_RATIO` zones): the decision's bound may be as loose as `to`, and kept
        // it would record the edge past the policy where its true gap is within it.
        let Reach { zone, to } = reach;
        let past =
            |b: Bracket| b.exceeds(to) != Some(false) || b.upper() > MAX_ACCURACY_RATIO * zone;
        match run((
            Aim::Decide {
                allowance: to,
                width: 0.5 * to,
            },
            Aim::Width(0.5 * zone),
            &past,
        )) {
            Ok((first, then)) => Ok(match then {
                // Both brackets hold the gap, and one searched afresh need not lie in the
                // other: the closer of their upper ends, the proof's
                // ([`OnSurface::prove_then`]).
                Some(b) => Some(b.upper().min(first.upper()).max(first.lower())),
                // Decided within `to`: within the zone none, else the bound reached (under
                // Document `to` is the zone, so this is always none).
                None => (first.upper() > zone).then_some(first.upper()),
            }),
            Err(GapError::Undecided {
                reached,
                why: Short::Precision,
            }) if reached.upper().is_finite() => {
                Ok((reached.upper() > zone).then_some(reached.upper()))
            }
            Err(e) => Err(fail(e)),
        }
    }

    /// Edge `id`'s `curve` over its interval against `surface`: the gap's upper bound past the
    /// zone (`None` within it, [`Self::gap`]), and the proof of the closest bound the last
    /// search found ([`OnSurface::prove`]), which lets the exact pcurve writer place the
    /// edge's form within it.
    fn edge_gap(
        reach: Reach,
        entity: u64,
        (id, curve, interval): (EdgeId, &Curve, Extent1d),
        surface: &Surface,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Option<f64>, Option<OnSurface>)> {
        let mut proved = None;
        let g = Self::gap(reach, entity, GapKind::EdgeToFace, |aims| {
            let (a, b, p) =
                OnSurface::prove_then(id, curve, &interval, surface, aims, budget, stop)?;
            proved = p;
            Ok((a, b))
        })?;
        Ok((g, proved))
    }

    /// Records `upper` as `entity`'s accuracy, and the raise where it is past `allowance`.
    fn record(
        &mut self,
        entity: u64,
        kind: GapKind,
        upper: f64,
        allowance: f64,
        zone: f64,
        claim: Claim,
    ) -> Option<Arc<Recorded>> {
        if upper > allowance {
            self.raised.push(Raise {
                entity,
                gap: kind,
                before: allowance,
                after: upper,
            });
        }
        let ratio = upper / zone;
        if ratio > MAX_ACCURACY_RATIO {
            self.notes.push(Note::PastRatio { entity, ratio });
        }
        Recorded::certified(claim, Method::Interval, Length::from_mm(upper)).map(Arc::new)
    }

    /// Whether the faces `on`, those an edge is used by, are all on one surface ([`one_surface`]:
    /// no distance at all between any two of them, so none adds up over many) and its gap is less
    /// than the longest side of the box of its curve over `interval` (row PF9173). They meet on
    /// that surface wherever the edge lies, so no band is open between them for its gap to cover.
    /// The box encloses the edge and so is no narrower than it: a gap past it is past the edge's
    /// own width, and says nothing of where the faces part.
    fn meet_on_one_surface(
        &self,
        on: &[usize],
        (curve, interval): (&Curve, Extent1d),
        gap: f64,
    ) -> bool {
        let mut on = on.iter().map(|&fi| self.faces.get(fi).map(|f| &f.surface));
        let Some(Some(first)) = on.next() else {
            return false;
        };
        box_over(curve, interval)
            .map(|b| b.size())
            .is_some_and(|s| gap < s.x.max(s.y).max(s.z))
            && on.all(|s| s.is_some_and(|s| one_surface(first, s)))
    }

    /// Each edge against each face that uses it, each vertex against each edge end.
    fn gaps(&mut self, budget: &mut Budget, stop: &Stop) -> Result<()> {
        let zone = self.doc.resolution().zone().mm();
        let (reach, finer) = self.reach();
        if let Some(smallest) = finer {
            self.notes.push(Note::ProvedFinerThanStated {
                stated: self.allowance(),
                smallest,
                proved_to: reach.to,
            });
        }
        let allowance = self.allowance();
        let mut on: BTreeMap<EdgeId, Vec<usize>> = BTreeMap::new();
        // The edges used twice at least, by two faces or by one.
        let mut twice: BTreeSet<EdgeId> = BTreeSet::new();
        for (fi, f) in self.faces.iter().enumerate() {
            for &(e, _) in f.loops.iter().flatten() {
                let faces = on.entry(e).or_default();
                if !faces.is_empty() {
                    twice.insert(e);
                }
                if !faces.contains(&fi) {
                    faces.push(fi);
                }
            }
        }
        let res = self.doc.resolution();
        let edges: Vec<(u64, EdgeId, Curve, Extent1d, Option<Owed>)> = self
            .edges
            .iter()
            .map(|e| (e.entity, e.id, e.curve.clone(), e.interval, e.owed))
            .collect();
        // Each edge's gap past the zone against each face that uses it. The bound site
        // StepEdgeGap's fork (row SD147): under Defer and Sample an edge's gap from a spline
        // or procedural face is left to the face's fitted pcurve, as the pin takes the trim
        // fit's distance for the edge's raise on import (`Kernel::with_sampled_trim_raise`,
        // on every face it reads, a revolution on its spline form, row PF5824); the edge
        // records the deferral. An edge the fit cannot then place refuses the build, which
        // `scx_step::build` runs again with the gap proved.
        let proofs = self.mode;
        let mut found: Vec<Vec<(usize, Option<f64>)>> = Vec::with_capacity(edges.len());
        let mut owes: Vec<Option<Basis>> = Vec::with_capacity(edges.len());
        for (entity, id, curve, interval, _) in &edges {
            let mut per = Vec::new();
            let mut owe = None;
            let surfaces = on
                .get(id)
                .into_iter()
                .flatten()
                .filter_map(|&fi| self.faces.get(fi).map(|f| (fi, &f.surface)));
            for (fi, s) in surfaces {
                let route = proofs.fork_bound_when(
                    BoundSite::StepEdgeGap,
                    &mut (),
                    (),
                    |(), ()| {
                        Ok::<_, core::convert::Infallible>(matches!(
                            s,
                            Surface::Nurbs(_) | Surface::Procedural(_)
                        ))
                    },
                    |(), ()| Ok(true),
                    |(), lic, ()| sampled::left_to_fit(lic),
                );
                let (prove, stamp) = match route {
                    Ok(e) => e.into_parts(),
                    Err(never) => match never {},
                };
                if let Some(b) = stamp.into_basis() {
                    owe = Some(b);
                }
                if !prove {
                    self.left_to_fit = true;
                    per.push((fi, None));
                    continue;
                }
                let (g, proved) =
                    Self::edge_gap(reach, *entity, (*id, curve, *interval), s, budget, stop)?;
                let g = g.map(|upper| upper.max(writer_reading(curve, *interval, s, res)));
                if let Some(p) = proved {
                    self.near.entry(fi).or_default().push(p);
                }
                per.push((fi, g));
            }
            found.push(per);
            owes.push(owe);
        }
        // A spline face whose edges run off past its knot range: its patch continued to them
        // where that puts them on it ([`extend`]).
        let mut off: BTreeMap<usize, Vec<extend::Off>> = BTreeMap::new();
        for ((entity, id, curve, interval, _), per) in edges.iter().zip(&found) {
            for &(fi, g) in per {
                if let Some(g) = g
                    && matches!(
                        self.faces.get(fi).map(|f| &f.surface),
                        Some(Surface::Nurbs(_))
                    )
                {
                    off.entry(fi)
                        .or_default()
                        .push((*entity, *id, curve.clone(), *interval, g));
                }
            }
        }
        for (fi, list) in off {
            let continued = match self.continued_patch(fi, &list, reach, budget, stop) {
                Err(e @ BuildError::PastPatch { .. }) => {
                    self.held.get_or_insert(e);
                    None
                }
                r => r?,
            };
            if let Some((s, gaps)) = continued {
                if let Some(f) = self.faces.get_mut(fi) {
                    f.surface = s;
                    // The source's pcurves are in the surface's uv as given.
                    f.given.clear();
                }
                self.notes.push(Note::PatchContinued {
                    face: self.faces.get(fi).map_or(0, |f| f.entity),
                });
                // Each edge that was off keeps its gap on the continued patch, raised to the
                // writer's reading there as a gap on the patch as given is (row PF2658).
                let kept = self.faces.get(fi).map(|f| &f.surface);
                for ((_, id, curve, interval, _), per) in edges.iter().zip(found.iter_mut()) {
                    if let Some(k) = list.iter().position(|o| o.1 == *id) {
                        let g = gaps.get(k).copied().flatten().map(|g| {
                            kept.map_or(g, |s| g.max(writer_reading(curve, *interval, s, res)))
                        });
                        for slot in per.iter_mut().filter(|x| x.0 == fi) {
                            slot.1 = g;
                        }
                    }
                }
            }
        }
        // The widest an edge's accuracy may be raised: the body's size over Test 82's ratio
        // (PF1659), the size the diagonal of the box of the body's edges.
        let size = self.size();
        // Each edge whose gap past the zone is now its accuracy, with that accuracy.
        let mut recorded: Vec<(EdgeId, f64)> = Vec::new();
        // The shortest edge of each face at an edge with a wide gap ([`wide`]).
        let mut shortest = BTreeMap::new();
        for (((entity, id, curve, interval, owed), per), owe) in
            edges.into_iter().zip(found).zip(owes)
        {
            let worst = per
                .iter()
                .filter_map(|x| x.1)
                .fold(None, |w: Option<f64>, g| Some(w.map_or(g, |w| w.max(g))));
            // Only a raise: a gap within the file's stated uncertainty is the accuracy the file
            // asserts of every entity, not a hidden one (row PF2029). Such a gap is kept, and
            // refuses the body only if its edges then coincide (row PF2063). So is a raise between
            // faces on one surface, which covers no band (row PF9173), and one up to a fiftieth of
            // a solid's size between faces that come together there (#3236, [`wide`]).
            if let (Some(gap), Some(size)) = (worst, size)
                && gap * MAX_ACCURACY_RATIO > size
            {
                let past = BuildError::GapPastBody {
                    entity,
                    gap,
                    size,
                    blocked: None,
                };
                let faces = on.get(&id).map_or(&[][..], Vec::as_slice);
                if gap > allowance
                    && twice.contains(&id)
                    && self.meet_on_one_surface(faces, (&curve, interval), gap)
                {
                    self.kept_on_one.push(past);
                } else if gap > allowance
                    && self.rules == Rules::Current
                    && self.keeps_wide(
                        &per,
                        (&curve, interval),
                        [gap, size],
                        &mut shortest,
                        (&mut *budget, stop),
                    )?
                {
                    self.kept_wide.push(past);
                    self.notes.push(Note::WideGap {
                        edge: entity,
                        gap,
                        size,
                    });
                } else if gap > allowance {
                    self.held.get_or_insert(past);
                } else {
                    self.kept_past.get_or_insert(past);
                }
            }
            let mut rec = worst.and_then(|g| {
                self.record(
                    entity,
                    GapKind::EdgeToFace,
                    g,
                    allowance,
                    zone,
                    Claim::CurveOnSurfaces,
                )
            });
            if let Some(owed) = owed {
                // The gap is certified, the placement is not: the edge owes the placement's
                // proof (within the zone, exact but for it).
                let acc = rec.as_ref().map_or(Accuracy::ZERO, |r| r.acc);
                rec = Some(Arc::new(Recorded {
                    acc,
                    basis: Basis::Sampled { owed },
                }));
            }
            if let Some(owe) = owe {
                // Left to the fit: the edge owes the search (at accuracy zero where nothing
                // is recorded, its reach the zone, as `Brep::owe` places a deferral).
                rec = Some(Arc::new(match rec.as_deref() {
                    Some(r) => Recorded {
                        acc: r.acc,
                        basis: r.basis.join(owe),
                    },
                    None => Recorded {
                        acc: Accuracy::ZERO,
                        basis: owe,
                    },
                }));
            }
            if let Some(acc) = rec.as_ref().map(|r| r.acc.length().mm()) {
                recorded.push((id, acc));
            }
            if rec.is_some()
                && let Some(edge) = self.draft.edge_mut(id)
            {
                edge.accuracy = rec;
            }
        }
        self.collapse_within_accuracy(&recorded, budget, stop)?;
        // Each vertex's entity and point, and each edge end at it.
        let at: BTreeMap<VertexId, (u64, Point3)> =
            self.vertices.iter().map(|&(s, v, p)| (v, (s, p))).collect();
        let mut ends: Vec<(VertexId, u64, Point3, Curve, f64, EdgeEnd)> = Vec::new();
        for e in &self.edges {
            let [v0, v1] = e.ends;
            let both = [
                (v0, e.interval.min(), EdgeEnd::Start),
                (v1, e.interval.max(), EdgeEnd::End),
            ];
            for (v, t, end) in both {
                if let Some(&(entity, p)) = at.get(&v) {
                    ends.push((v, entity, p, e.curve.clone(), t, end));
                }
            }
        }
        // The widest gap past the zone at each vertex, with the end that has it.
        let mut worst: BTreeMap<VertexId, (u64, f64, EdgeEnd)> = BTreeMap::new();
        for (v, entity, p, curve, t, end) in ends {
            let g = Self::gap(reach, entity, GapKind::VertexToEdge, |(_, _, carry_on)| {
                let b = vertex_curve_gap(p, &curve, t)?;
                Ok((b, carry_on(b).then_some(b)))
            })?;
            if let Some(g) = g
                && worst.get(&v).is_none_or(|&(_, w, _)| g > w)
            {
                worst.insert(v, (entity, g, end));
            }
        }
        for (v, (entity, g, end)) in worst {
            let rec = self.record(
                entity,
                GapKind::VertexToEdge,
                g,
                allowance,
                zone,
                Claim::EndsAtVertex(end),
            );
            if let Some(vx) = self.draft.vertex_mut(v) {
                vx.accuracy = rec;
            }
        }
        Ok(())
    }

    /// The meridian each piece of an edge split where it passes a sphere's pole off it runs
    /// on (PF3603: [`seam`]'s split puts the new vertex on the pole, as the pin's
    /// `split_at_poles` does). The curve's own projection onto the sphere passes the pole by
    /// the pass's distance and turns a quarter period about it inside each piece, close to
    /// the pole's line, where the face's area and volume cannot be integrated to a tight
    /// accuracy; the meridian (`scx_surface::near_form`: the sphere's great circle through
    /// the poles nearest the circle, at the circle's own parameter) ends on the pole's line,
    /// where the loop's collapsed edge turns, as an exact meridian's pcurve does. A circle
    /// piece only: another curve keeps its projection.
    ///
    /// Its gap from the curve is certified here and recorded on the use, a raise past the
    /// allowance where it is past it (as the gaps step records one): the stand-off and the
    /// pass together, about the distance the split vertex stands off the piece's end, which
    /// the gaps step recorded on the vertex (the pin raises that vertex's tolerance to 1.5
    /// times it). A search that cannot decide the gap refuses the body.
    fn pole_meridians(&mut self, budget: &mut Budget, stop: &Stop) -> Result<()> {
        if self.pole_vertices.is_empty() {
            return Ok(());
        }
        let zone = self.doc.resolution().zone().mm();
        let allowance = self.allowance();
        let mut found: Vec<Meridian> = Vec::new();
        for f in &self.faces {
            let Surface::Sphere(sphere) = &f.surface else {
                continue;
            };
            let poles = sphere.poles().map(|q| q.point);
            for &(e, _) in f.loops.iter().flatten() {
                if found.iter().any(|m| m.edge == e && m.sphere == f.surface) {
                    continue;
                }
                let Some(edge) = self.edges.by_id(e) else {
                    continue;
                };
                if !matches!(edge.curve, Curve::Circle(_))
                    || !edge.ends.iter().any(|v| self.pole_vertices.contains(v))
                {
                    continue;
                }
                let within = Length::from_mm(allowance);
                let Some(pcurve) = near_form(&edge.curve, &f.surface, edge.interval, within) else {
                    continue;
                };
                // An end of the meridian on a pole at a vertex of the file's (or another
                // split's) needs that vertex within the allowance of the pole, where the
                // writer gives it the pole's collapsed edge ([`Self::pole_edge`]); else the
                // piece keeps its projection, which ends at the vertex's own foot.
                let kept = edge
                    .ends
                    .iter()
                    .zip([edge.interval.min(), edge.interval.max()])
                    .all(|(&v, t)| {
                        let image = f.surface.point(pcurve.point(t));
                        let Some(&q) = poles.iter().find(|&&q| (image - q).length() <= zone) else {
                            return true;
                        };
                        self.pole_vertices.contains(&v)
                            || self
                                .draft
                                .vertex(v)
                                .is_some_and(|vx| (vx.point() - q).length() <= allowance)
                    });
                if !kept {
                    continue;
                }
                let aim = Aim::Width(0.5 * zone);
                let gap = match pcurve_edge_gap(
                    &f.surface,
                    &pcurve,
                    &edge.curve,
                    &edge.interval,
                    aim,
                    budget,
                    stop,
                ) {
                    Ok(b) => b,
                    Err(GapError::Undecided { reached, .. }) if reached.upper().is_finite() => {
                        reached
                    }
                    Err(cause) => {
                        return Err(BuildError::Gap {
                            entity: edge.entity,
                            cause,
                        });
                    }
                };
                let upper = gap.upper();
                if upper > allowance {
                    self.raised.push(Raise {
                        entity: edge.entity,
                        gap: GapKind::PcurveToEdge,
                        before: allowance,
                        after: upper,
                    });
                }
                let bound = Length::from_mm(upper);
                let Some(record) =
                    Recorded::certified(Claim::PcurveOnSurface, Method::Interval, bound)
                else {
                    continue;
                };
                found.push(Meridian {
                    edge: e,
                    sphere: f.surface.clone(),
                    pcurve,
                    bound: Arc::new(record),
                });
            }
        }
        self.meridians = found;
        Ok(())
    }

    /// Collapses each of the source's edges certified no longer than the accuracy its gap
    /// recorded (`recorded`, the edges given one and that accuracy in mm): at that accuracy
    /// it is no edge, and the body's finish would refuse it (scx-brep `EdgeTooShort`). Its
    /// two vertices are made one, under the lower key, no loop uses it, and the edges that
    /// ended at the other vertex end at the one kept, their gaps there measured by the
    /// vertex pass that follows ([`Note::CollapsedWithinAccuracy`], row PF2030). An edge
    /// whose length is not settled, a closed one, or one a loop holds nothing but is left as
    /// it is: the finish names it.
    ///
    /// # Errors
    ///
    /// As [`Self::no_longer`].
    fn collapse_within_accuracy(
        &mut self,
        recorded: &[(EdgeId, f64)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<()> {
        for &(id, acc) in recorded {
            let Some(k) = self
                .edges
                .slot_of(id)
                .filter(|&k| self.edges.get(k).is_some_and(|e| e.file))
            else {
                continue;
            };
            let Some(e) = self.edges.get(k) else {
                continue;
            };
            let [a, z] = e.ends;
            let over = [e.interval.min(), e.interval.max()];
            if a == z || !Self::no_longer(&e.curve, over, acc, budget, stop)? {
                continue;
            }
            let alone = self
                .faces
                .iter()
                .flat_map(|f| &f.loops)
                .any(|l| l.iter().all(|&(u, _)| u == id));
            let key = |v: VertexId| self.vertices.iter().find(|x| x.1 == v).map(|x| x.0);
            let (Some(ka), Some(kz)) = (key(a), key(z)) else {
                continue;
            };
            if alone {
                continue;
            }
            let entity = e.entity;
            let ((keep, kk), (gone, kg)) = if ka <= kz {
                ((a, ka), (z, kz))
            } else {
                ((z, kz), (a, ka))
            };
            let Some(pk) = self.vertex_point(keep) else {
                continue;
            };
            self.edges.remove(k);
            self.draft.remove_edge(id);
            for list in self.by_ends.values_mut() {
                list.retain(|&i| i != k);
                for i in list.iter_mut().filter(|i| **i > k) {
                    *i -= 1;
                }
            }
            self.edge_at.retain(|_, (e, _)| *e != id);
            for f in &mut self.faces {
                for l in &mut f.loops {
                    l.retain(|&(u, _)| u != id);
                }
                f.given.retain(|g| g.0 != id);
                for p in f.points.iter_mut().filter(|p| **p == gone) {
                    *p = keep;
                }
            }
            for ends in self.edges.ends_mut() {
                for end in ends.iter_mut().filter(|v| **v == gone) {
                    *end = keep;
                }
            }
            let ids: Vec<EdgeId> = self.draft.edges().map(scx_brep::Edge::id).collect();
            for eid in ids {
                if let Some(g) = self.draft.edge_mut(eid) {
                    for end in g.ends.iter_mut().filter(|v| **v == gone) {
                        *end = keep;
                    }
                }
            }
            self.draft.merge_vertex(gone, keep);
            self.vertices.remove(gone);
            for slot in self.vertex_at.values_mut().filter(|s| s.0 == gone) {
                *slot = (keep, pk);
            }
            for slot in self.local.iter_mut().filter(|s| s.0 == gone) {
                *slot = (keep, pk);
            }
            // The raise was of an edge the body no longer has; the note carries its accuracy.
            self.raised
                .retain(|r| !(r.entity == entity && r.gap == GapKind::EdgeToFace));
            self.notes.push(Note::CollapsedWithinAccuracy {
                edge: entity,
                vertices: [kk, kg],
                accuracy: acc,
            });
        }
        Ok(())
    }

    /// The shells of the body's regions, one pair per plan shell.
    ///
    /// A solid's every outer shell bounds a lump of its own: a solid region of its own, and a
    /// shell of its own in the outside (a shell must be connected, and two lumps apart are
    /// not; one solid region per connected face set, as the Boolean and the makers write
    /// them). A void lines the lump of the nearest outer shell before it in plan order (the
    /// first outer shell's when none comes before it), as a STEP solid lists its outer shell
    /// and then its voids.
    fn shells(&mut self) -> Result<Vec<ShellPair>> {
        let mut out = Vec::with_capacity(self.shells.len());
        match self.kind {
            SolidOrSheet::Solid => {
                let first_outer = self.shells.iter().position(|p| p.role != ShellRole::Void);
                // The solid region a void before any outer shell lines (with no outer shell
                // at all, the one solid region of the body).
                let mut solid = match first_outer {
                    Some(_) => None,
                    None => Some(self.draft.add_region(true)?),
                };
                let mut lead = None;
                for (i, plan) in self.shells.iter().enumerate() {
                    if plan.role == ShellRole::Void {
                        let region = if let Some(r) = solid.or(lead) {
                            r
                        } else {
                            let r = self.draft.add_region(true)?;
                            lead = Some(r);
                            r
                        };
                        let void = self.draft.add_region(false)?;
                        let v = self.draft.add_shell(ShellRecord::new(void))?;
                        let lining = self.draft.add_shell(ShellRecord::new(region))?;
                        out.push(ShellPair {
                            out: v,
                            inside: lining,
                            signed: Some(v),
                        });
                    } else {
                        // The first outer shell takes the region voids before it already
                        // line; every later one starts a lump of its own.
                        let region = match lead.take() {
                            Some(r) if Some(i) == first_outer => r,
                            _ => self.draft.add_region(true)?,
                        };
                        solid = Some(region);
                        let outside = self.draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
                        let m = self.draft.add_shell(ShellRecord::new(region))?;
                        out.push(ShellPair {
                            out: outside,
                            inside: m,
                            signed: Some(m),
                        });
                    }
                }
            }
            SolidOrSheet::Sheet => {
                for plan in &self.shells {
                    let s = self.draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
                    if matches!(plan.role, ShellRole::Model | ShellRole::Surface) {
                        // A model's shell that closes beside its sheets
                        // ([`Self::model_closure`]): material of its own, a lump; or a
                        // closed surface, round a region that holds none.
                        let region = self.draft.add_region(plan.role == ShellRole::Model)?;
                        let m = self.draft.add_shell(ShellRecord::new(region))?;
                        out.push(ShellPair {
                            out: s,
                            inside: m,
                            signed: Some(m),
                        });
                    } else {
                        out.push(ShellPair {
                            out: s,
                            inside: s,
                            signed: None,
                        });
                    }
                }
            }
        }
        Ok(out)
    }

    /// The loop records of `loops` (about the face's normal) about the surface's natural
    /// normal, adding a collapsed edge at each joint at a pole (and where the writer finds
    /// one the distance test missed).
    ///
    /// **Why the writer names pole joints (no retry).** The pin's record lets a loop jump
    /// along a pole's line at a joint, with no edge there; scx closes every loop in uv (01
    /// §2.1), so each joint where the loop meets a pole's line needs a collapsed edge, which
    /// the pin never adds. Which joints those are is the writer's decision, from where the
    /// pcurves end ([`PcurveWriteError::PoleNeedsEdge`]: the pole within the joint's budget
    /// of the joint's point), and the pcurves are not known before they are written: the
    /// opening pass ([`Self::pole_joint`]) finds those at vertices within their reach of a
    /// pole, the writer the rest (row PF2928: lines run past a cone's apex end their
    /// pcurves at the apex, their vertex 2e-3 mm past it). An edge added this way completes
    /// the topology the writer proved missing. The edge records its vertex's gap from the
    /// pole ([`Self::pole_edge`]): measured and certified (an interval bound on the vertex's
    /// distance from the pole's iso line), not chosen or iterated, and capped at the file's
    /// allowance; where the gap is past that the face is refused
    /// ([`PcurveWriteError::PoleEdgeOffPole`]: the vertex stands off the pole past what the
    /// file allows). The accuracy is set only after the writer refuses, where the opening
    /// pass finds no gap past the vertex's own reach, so it is the answer to the writer's
    /// ask and not a widening until the face passes; the same shape as the collapsed edge
    /// `scx-import-sc` adds at the writer's ask (`build.rs`, retry-audit row ROUTE). The
    /// pin has no such repair (its loops jump along the pole's line with no edge), so there
    /// is no pin retry to mirror and no Owed tag. The loops are then written again as they
    /// would have been with the edge from the start (one more write per such joint).
    ///
    /// A joint gets a collapsed edge only while neither use there is collapsed: the writer
    /// shares a pole's turn evenly over a run of collapsed uses, each its part, the last
    /// ending where the next use starts, so a second collapsed edge at a joint ends the run
    /// where the first did and the writer refuses the joint after it again. Where a joint
    /// beside a collapsed use is named, the face is refused
    /// ([`PcurveWriteError::PoleEdgeOffPole`], row PF2909: before PF2928 the joint after the
    /// collapsed edge at that cone's apex stayed off by the lines' overrun, and the reader
    /// added collapsed edges there without end). Each edge added turns one joint with no
    /// collapsed use into two with one, so the loops get at most as many as they had joints,
    /// and the writing stops. The edge records its vertex's gap from the pole where that is
    /// past the vertex's reach ([`Self::pole_edge`]).
    ///
    /// A use with no exact pcurve (a B-spline edge or face, or an analytic pair with no
    /// closed form) is fitted by the step-5 fitter ([`Draft::fitted_loops`]) to D10's aim;
    /// the edges it fitted are returned. A face whose uses are all exact does no fitting
    /// work: the exact writer runs first, and the fitter only where it refuses with
    /// `NeedsFit`.
    fn records(
        draft: &mut Draft,
        doc: Document,
        allowance: f64,
        ends: &BTreeMap<EdgeId, [VertexId; 2]>,
        face: &mut FaceIn,
        near: &[OnSurface],
        fit: &mut Fit<'_>,
    ) -> Result<Written> {
        // A collapsed edge at every joint at a pole: the pole's segment in uv is where the
        // loop meets the pole's line, a whole turn when the uses either side leave it at
        // the same `u` (a face bounded by its seam alone), which no gap would show.
        for lp in 0..face.loops.len() {
            while let Some((at, v)) = Self::pole_joint(draft, doc, ends, face, lp) {
                let pole = Self::pole_edge(draft, &face.surface, v, None, doc, allowance).ok_or(
                    BuildError::Pcurve {
                        face: face.entity,
                        cause: PcurveWriteError::PoleEdgeOffPole { lp, at },
                    },
                )?;
                let c = draft.add_edge(pole)?;
                if let Some(l) = face.loops.get_mut(lp) {
                    l.insert(at, (c, Sense::Forward));
                }
            }
        }
        let mut fitting = false;
        loop {
            let about: Vec<Vec<(EdgeId, Sense)>> = if face.natural {
                face.loops.clone()
            } else {
                face.loops.iter().map(|l| reversed(l)).collect()
            };
            let written = if fitting {
                let given = Self::givens(draft, doc, face, &about, fit);
                draft.fitted_loops_proved(
                    &face.surface,
                    &about,
                    &given,
                    fit.stated,
                    near,
                    &doc,
                    fit.proofs,
                    fit.budget,
                    fit.stop,
                )
            } else {
                draft.exact_loops_proved(&face.surface, &about, near, &doc)
            };
            match written {
                Ok(r) => return Ok(r),
                // The fit is the costly step (seconds where it cannot succeed, as for an edge
                // far off its face), and a body whose gaps already refuse it is refused
                // whatever the fit does: it names that refusal now rather than the fit's.
                Err(PcurveWriteError::NeedsFit { .. }) if !fitting => {
                    if let Some(held @ BuildError::GapPastBody { entity, .. }) = &fit.held
                        && face
                            .loops
                            .iter()
                            .flatten()
                            .any(|(e, _)| fit.entities.get(e) == Some(entity))
                        // a loop that does not close is the pin's first refusal, named
                        // from the records as before
                        && face.loops.iter().all(|l| loop_closes(l, ends))
                    {
                        return Err(held.clone());
                    }
                    fitting = true;
                }
                Err(cause @ PcurveWriteError::PoleNeedsEdge { lp, at, line }) => {
                    // The vertex between use `at - 1` and use `at` of the loop as written,
                    // which is the same joint of the file's loop.
                    let (lp_in, at_in) = if face.natural {
                        (lp, at)
                    } else {
                        let n = face.loops.get(lp).map_or(0, Vec::len);
                        (lp, (n - at) % n.max(1))
                    };
                    let uses = face.loops.get(lp_in).ok_or(BuildError::Pcurve {
                        face: face.entity,
                        cause,
                    })?;
                    let m = uses.len().max(1);
                    let &(e, s) = uses.get(at_in % m).ok_or(BuildError::Pcurve {
                        face: face.entity,
                        cause,
                    })?;
                    // A collapsed use at this joint already: another would end the run
                    // where this one does (see the doc above).
                    let before = uses.get((at_in + m - 1) % m).map(|&(b, _)| b);
                    if [Some(e), before]
                        .into_iter()
                        .flatten()
                        .any(|u| !ends.contains_key(&u))
                    {
                        return Err(BuildError::Pcurve {
                            face: face.entity,
                            cause: PcurveWriteError::PoleEdgeOffPole { lp, at },
                        });
                    }
                    let v = ends
                        .get(&e)
                        .map(|v| if s == Sense::Forward { v[0] } else { v[1] })
                        .ok_or(BuildError::Pcurve {
                            face: face.entity,
                            cause,
                        })?;
                    let line = line.filter(|_| fit.rules != Rules::Of0_8);
                    if let (Some(_), Surface::Nurbs(n)) = (line, &face.surface) {
                        // `line_reach` reads the net at most three times: its box, and two lines.
                        let work = 3 * n.points().points().len() as u64;
                        fit.stop.check().map_err(|_| BuildError::Cancelled)?;
                        fit.budget.charge(work).map_err(BuildError::Exhausted)?;
                    }
                    let pole = Self::pole_edge(draft, &face.surface, v, line, doc, allowance)
                        .ok_or(BuildError::Pcurve {
                            face: face.entity,
                            cause: PcurveWriteError::PoleEdgeOffPole { lp, at },
                        })?;
                    fit.since_0_8 |= line.is_some() && pole.accuracy.is_some();
                    let c = draft.add_edge(pole)?;
                    if let Some(l) = face.loops.get_mut(lp_in) {
                        l.insert(at_in, (c, Sense::Forward));
                    }
                }
                Err(cause) => {
                    return Err(match cause {
                        PcurveWriteError::Winds { .. } => BuildError::Pending {
                            entity: face.entity,
                            waits: Waits::Seamless,
                        },
                        PcurveWriteError::NeedsFit { .. } => BuildError::Pending {
                            entity: face.entity,
                            waits: Waits::PcurveFit,
                        },
                        // A search that ran out names the edge and what ran out.
                        PcurveWriteError::Fit {
                            edge,
                            cause: cause @ FitCause::Missed { .. },
                        } if fit.entities.contains_key(&edge) => BuildError::Unfitted {
                            face: face.entity,
                            edge: fit.entities.get(&edge).copied().unwrap_or(face.entity),
                            cause,
                        },
                        // A fit that fails waits for the fitter, as the pin's fit refusal
                        // does; a stop stays the caller's, and a budget that runs out is the
                        // caller's limit, not the fitter's refusal.
                        PcurveWriteError::Fit { cause, .. }
                            if !matches!(cause, FitCause::Stopped | FitCause::Exhausted(_)) =>
                        {
                            BuildError::Pending {
                                entity: face.entity,
                                waits: Waits::PcurveFit,
                            }
                        }
                        cause => BuildError::Pcurve {
                            face: face.entity,
                            cause,
                        },
                    });
                }
            }
        }
    }

    /// The collapsed edge at vertex `v` where a loop of a face on `surface` meets a pole's
    /// line: its use lifts to the pole, as the uses either side end there. Where the pole is
    /// past the vertex's own reach (the zone and the vertex's accuracy), the edge records how
    /// far its vertex stands off the pole ([`pcurve::pole_reach`], certified, as an edge
    /// off its face), so the writer gives the use its pole and the check holds its ends to
    /// that gap (row PF2928: the lines of a face run past a cone's apex have their pcurves
    /// end at the apex, and the vertex where they meet, past it, stands off the pole by the
    /// overrun). Where the writer names the `line` of a net the joint runs along, the edge records
    /// what it needs to stand for that line ([`pcurve::line_reach`]: a face whose sides end a little
    /// before they reach the net's pole, or whose fitted pcurves do). `None` where what the line needs
    /// is not proved, and where the gap is past the file's `allowance`: no accuracy is raised past
    /// the file's for a pole.
    fn pole_edge(
        draft: &Draft,
        surface: &Surface,
        v: VertexId,
        line: Option<pcurve::IsoLine>,
        doc: Document,
        allowance: f64,
    ) -> Option<EdgeGeom> {
        let zone = doc.resolution().zone().mm();
        let vx = draft.vertex(v)?;
        let own = zone + vx.accuracy().map_or(0.0, |r| r.acc.length().mm());
        let far = match line {
            Some(line) => Some(pcurve::line_reach(surface, line, vx.point(), own)?),
            None => pcurve::pole_reach(surface, vx.point()),
        };
        let far = far.filter(|&far| far > own);
        if far.is_some_and(|far| far > allowance) {
            return None;
        }
        Some(Self::collapsed_at(v, far))
    }

    /// A collapsed edge at vertex `v`, which stands off the point of the face its use is by `far`
    /// where that is past the vertex's own reach: a certified bound, recorded on the edge.
    fn collapsed_at(v: VertexId, far: Option<f64>) -> EdgeGeom {
        let mut edge = EdgeGeom::new(EdgeShape::Collapsed, [v, v]);
        edge.accuracy = far.map(Length::from_mm).and_then(|bound| {
            Recorded::certified(Claim::CurveOnSurfaces, Method::Interval, bound).map(Arc::new)
        });
        edge
    }

    /// What the fitter is handed for `about`'s uses with no exact pcurve: on a B-spline
    /// face, the uv line a use's curve lies along where one is certified within the zone
    /// (an iso line of a loft's or a skin's net, whose edge shares the surface's parameter);
    /// the rest are fitted, an edge off the face past the zone too, as the pin fits it (its
    /// gap, past what the pin takes, was refused by the gaps).
    fn givens(
        draft: &Draft,
        doc: Document,
        face: &FaceIn,
        about: &[Vec<(EdgeId, Sense)>],
        fit: &mut Fit<'_>,
    ) -> Vec<Given> {
        let surface = &face.surface;
        let res = doc.resolution();
        let zone = res.zone().mm();
        let mut out: Vec<Given> = Vec::new();
        for &(e, sense) in about.iter().flatten() {
            let Some(view) = draft.edge(e) else { continue };
            let Some(EdgeShape::Curve { curve, interval }) = view.shape() else {
                continue;
            };
            if out.iter().any(|g| g.edge == e && g.sense == sense) {
                continue;
            }
            // Only what the writer would fit; its other refusals stay its own.
            match pcurve_of(curve, surface, *interval, res) {
                Err(
                    PcurveError::NoClosedForm { .. }
                    | PcurveError::Inexact { .. }
                    | PcurveError::NotOnSurface { .. },
                ) => {}
                _ => continue,
            }
            // The source's own pcurve first, as given (PF1649): `about` runs the face's loops
            // about its natural normal, the source's senses turned where the face is not.
            let source = if face.natural {
                sense
            } else {
                sense.reversed()
            };
            if let Some((_, _, pcurve, _)) = face
                .given
                .iter()
                .find(|(ge, gs, _, gc)| *ge == e && *gs == source && gc == curve)
            {
                out.push(Given {
                    edge: e,
                    sense,
                    pcurve: pcurve.clone(),
                    interval: *interval,
                    bound: None,
                });
                continue;
            }
            // A piece of an edge split at a pole it passes off: its meridian, certified
            // ([`Assembler::pole_meridians`]).
            if let Some(m) = fit
                .meridians
                .iter()
                .find(|m| m.edge == e && m.sphere == *surface)
            {
                out.push(Given {
                    edge: e,
                    sense,
                    pcurve: m.pcurve.clone(),
                    interval: *interval,
                    bound: Some(Arc::clone(&m.bound)),
                });
                continue;
            }
            if let Surface::Nurbs(_) = surface
                && let Some(pcurve) = uv_line(surface, curve, *interval, sense, zone, fit)
            {
                out.push(Given {
                    edge: e,
                    sense,
                    pcurve,
                    interval: *interval,
                    bound: None,
                });
            }
        }
        if let Surface::Nurbs(n) = surface {
            let segments = pole_segments(draft, n, about, &out);
            out.extend(segments);
        }
        out
    }

    /// The first joint of loop `lp` (index of the use after it, and its vertex) at a pole of
    /// the face's surface with no collapsed edge on either side.
    fn pole_joint(
        draft: &Draft,
        doc: Document,
        ends: &BTreeMap<EdgeId, [VertexId; 2]>,
        face: &FaceIn,
        lp: usize,
    ) -> Option<(usize, VertexId)> {
        let poles: Vec<Point3> = match &face.surface {
            Surface::Sphere(s) => s.poles().iter().map(|p| p.point).collect(),
            Surface::Cone(c) => vec![c.pole().point],
            Surface::Torus(t) => t.pole().map(|p| p.point).into_iter().collect(),
            Surface::Nurbs(n) => net_poles(n, doc.resolution().zone().mm()),
            Surface::Procedural(p) => match p.definition() {
                Definition::Revolution(r) => r.poles().iter().map(|p| p.point).collect(),
                _ => return None,
            },
            _ => return None,
        };
        let uses = face.loops.get(lp)?;
        let collapsed = |e: EdgeId| !ends.contains_key(&e);
        let zone = doc.resolution().zone().mm();
        let n = uses.len();
        (0..n).find_map(|at| {
            let &(e, s) = uses.get(at)?;
            let &(before, _) = uses.get((at + n - 1) % n)?;
            if collapsed(e) || collapsed(before) {
                return None;
            }
            let [a, z] = *ends.get(&e)?;
            let v = if s == Sense::Forward { a } else { z };
            let vx = draft.vertex(v)?;
            let reach = zone + vx.accuracy().map_or(0.0, |r| r.acc.length().mm());
            poles
                .iter()
                .any(|&p| (vx.point() - p).length() <= reach)
                .then_some((at, v))
        })
    }

    /// Writes every face, turning one whose loops prove it inside out.
    fn write_faces(&mut self, shells: &[ShellPair], mut fit: Fit<'_>) -> Result<()> {
        let ends: BTreeMap<EdgeId, [VertexId; 2]> =
            self.edges.iter().map(|e| (e.id, e.ends)).collect();
        let entity: BTreeMap<EdgeId, u64> = self.edges.iter().map(|e| (e.id, e.entity)).collect();
        let allowance = self.allowance();
        for (fi, f) in self.faces.iter_mut().enumerate() {
            let pair = shells
                .get(f.shell)
                .ok_or(BuildError::NotOrientable { shell: 0 })?;
            let sides = [pair.out, pair.inside];
            let near = self.near.get(&fi).map_or(&[][..], Vec::as_slice);
            let Written {
                mut records,
                mut fitted,
                mut proofs,
            } = Self::records(
                &mut self.draft,
                *self.doc,
                allowance,
                &ends,
                f,
                near,
                &mut fit,
            )?;
            // A face whose loops disagree with its same_sense is turned over, whether or not the
            // source marks an outer bound (the pin's `face_pcurves`; the seam pass has completed
            // the faces that are the outside of their loops before).
            if FaceRecord::new(f.surface.clone(), sides, records.clone()).is_bounded_region()
                == Some(false)
            {
                // A sphere's face whose side is settled has its loops right: it is the outside of
                // them, and no seam was found for it. Turned over it would be laid over the faces
                // beside it. So it might where nothing proves the side. One the seam pass turned
                // over contradicts itself.
                if self.neighbours.settled(fi)
                    || self.neighbours.is_untold(fi)
                    || self.turned_over.contains(&fi)
                {
                    return Err(BuildError::Pending {
                        entity: f.entity,
                        waits: Waits::Seamless,
                    });
                }
                f.natural = !f.natural;
                Written {
                    records,
                    fitted,
                    proofs,
                } = Self::records(
                    &mut self.draft,
                    *self.doc,
                    allowance,
                    &ends,
                    f,
                    near,
                    &mut fit,
                )?;
                self.notes.push(Note::TurnedFace { face: f.entity });
            }
            // An inner bound beside a marked outer one that runs the way the outer runs (alone
            // it bounds a region) is run the other way (the pin's `face_pcurves`: on a face
            // whose loops close in uv, each loop but the outer runs clockwise). The pin turns
            // on a plane, a cylinder, a cone and a spline, a revolution there on its spline
            // form; a sphere's or a torus's loops are left as read (row PF5811).
            // Its uses and their pcurves are the same, each run the other way.
            if f.marked && records.len() > 1 && turns_inner(&f.surface) {
                let mut turned = false;
                for (k, r) in records.iter_mut().enumerate().skip(1) {
                    let alone = FaceRecord::new(f.surface.clone(), sides, vec![r.clone()])
                        .is_bounded_region();
                    if alone == Some(true)
                        && let Some(l) = f.loops.get_mut(k)
                    {
                        *l = reversed(l);
                        r.uses.reverse();
                        for u in &mut r.uses {
                            u.sense = u.sense.reversed();
                        }
                        turned = true;
                    }
                }
                if turned {
                    self.notes.push(Note::InnerLoopTurned { face: f.entity });
                }
            }
            // A use a hair past a closed direction's seam, beside uses that end on it, is
            // put on the seam (the pin's `onto_seam`), its certified gap recorded; past the
            // file's allowance it is reported as a raise, as the pin warns of its raised edge
            // (PF4265).
            let zone = self.doc.resolution().zone().mm();
            let moved = onto_seam::onto_seam(
                &self.draft,
                &f.surface,
                &mut records,
                zone,
                &entity,
                fit.budget,
                fit.stop,
            )?;
            for m in moved {
                let edge = entity.get(&m.edge).copied().unwrap_or(0);
                self.notes.push(Note::OntoSeam {
                    face: f.entity,
                    edge,
                    bound: m.bound,
                });
                if let Some(after) = m.bound.filter(|&b| b > allowance) {
                    self.raised.push(Raise {
                        entity: edge,
                        gap: GapKind::PcurveToEdge,
                        before: allowance,
                        after,
                    });
                }
            }
            self.proofs.append(&mut proofs);
            for u in fitted {
                let edge = entity.get(&u.edge).copied().unwrap_or(0);
                // No fit made: the use is its curve's exact projection.
                self.notes.push(if u.fits == 0 {
                    Note::Projected {
                        face: f.entity,
                        edge,
                        bound: u.bound,
                    }
                } else {
                    Note::Fitted {
                        face: f.entity,
                        edge,
                        bound: u.bound,
                        proved: u.proved,
                    }
                });
                // The step report's raise is past the file's allowance (as for the gaps);
                // the fitter's own (past D10's sum) is finer than that.
                if u.bound > allowance {
                    self.raised.push(Raise {
                        entity: edge,
                        gap: GapKind::PcurveToEdge,
                        before: allowance,
                        after: u.bound,
                    });
                }
            }
            let mut outer = f.marked.then_some(0);
            if !f.marked && records.len() > 1 {
                // No bound is marked outer: on a plane the outer loop is the one that alone
                // bounds a region.
                let found = records.iter().position(|r| {
                    FaceRecord::new(f.surface.clone(), sides, vec![r.clone()]).is_bounded_region()
                        == Some(true)
                });
                if let Some(o) = found.filter(|&o| o > 0) {
                    let first = records.remove(o);
                    records.insert(0, first);
                }
                outer = found.map(|_| 0);
            }
            // Loops that touch at one vertex are one loop through it (the pin's
            // `touching::join`).
            if touching::join_touching(&f.surface, sides, &ends, outer, &mut records) {
                self.notes.push(Note::LoopsJoined { face: f.entity });
            }
            f.id = Some(
                self.draft
                    .add_face(FaceRecord::new(f.surface.clone(), sides, records))?,
            );
        }
        for fi in 0..self.faces.len() {
            self.point_loops(fi, fit.budget, fit.stop)?;
        }
        self.read_since_0_8 |= fit.since_0_8;
        Ok(())
    }

    /// Each [`ShellRole::Model`] shell kept a model's shell that bounds material of its own
    /// (an outer shell, a lump) where every edge its faces use has two uses or more among
    /// them, else made a sheet's (the pin's
    /// `Assembly::closed` over `Kind::Model`, rows PF3605 and PF3606): whether the file names
    /// the shell `CLOSED_SHELL` or `OPEN_SHELL` does not decide. A shell whose faces use no
    /// edge (a whole sphere's face) closes, as the pin counts. The uses are counted on the
    /// faces as read, before a sheet's crowded edges get copies of their own
    /// ([`Self::sheet_copies`]). A body whose every shell closes is a solid, its shells outer
    /// shells, lumps of their own. A closed surface's shell ([`ShellRole::Surface`]) is counted
    /// the same way, and keeps its role where it closes. Faces built apart to be sewn (`join`) are sheets: the
    /// sewing decides.
    fn model_closure(&mut self) {
        let counted = |s: &ShellSpec| matches!(s.role, ShellRole::Model | ShellRole::Surface);
        if !self.shells.iter().any(counted) {
            return;
        }
        self.of_model = self.shells.iter().any(|s| s.role == ShellRole::Model);
        // perf: each surface model's build pays this pass (one count over its faces' uses),
        // measured in 88 "PF3605 + PF3606 as built".
        let mut open = vec![false; self.shells.len()];
        if self.join.is_none() {
            let mut uses: BTreeMap<(usize, EdgeId), u32> = BTreeMap::new();
            for f in &self.faces {
                for &(e, _) in f.loops.iter().flatten() {
                    *uses.entry((f.shell, e)).or_default() += 1;
                }
            }
            for (&(k, _), &n) in &uses {
                if n < 2
                    && let Some(o) = open.get_mut(k)
                {
                    *o = true;
                }
            }
        } else {
            open.fill(true);
        }
        for (plan, &open) in self.shells.iter_mut().zip(&open) {
            if counted(plan) && open {
                plan.role = ShellRole::Sheet;
            }
        }
        if self.kind == SolidOrSheet::Sheet
            && self.shells.iter().all(|s| s.role == ShellRole::Model)
        {
            self.kind = SolidOrSheet::Solid;
            for plan in &mut self.shells {
                plan.role = ShellRole::Outer;
            }
        }
    }

    /// A sheet's edge that more than two face uses share (sheets standing on one edge): no
    /// material lies on either side of any of its faces, so there are no wedges to pair
    /// across. Two uses keep the edge and every further use runs on a copy of its own, the
    /// same curve over the same interval between the same vertices, so the sheet is one open
    /// body whose extra uses are boundary edges (the pin's `split_touching` in
    /// solidcore-convert's record, row PF3094). The kept two are the first use in face order
    /// and the first later use that runs the other way about its face's normal, else the
    /// second use (row PF3604): the pin keeps the first two in face order, which is the same
    /// pair wherever those run opposite, but a same-sense pair is a join [`Self::orient`]
    /// must turn a face for, and on some face orders those turns close an odd cycle and the
    /// sheet is refused, not orientable. Each such edge is noted
    /// ([`Note::SheetEdgeCopied`]). An edge whose file wrote copies of it ([`Self::add_edge`])
    /// keeps the copies' own reading.
    fn sheet_copies(&mut self) -> Result<()> {
        if self.kind != SolidOrSheet::Sheet || self.join.is_some() {
            return Ok(());
        }
        // How many uses each edge has (ids are dense): most sheets have no edge of three, and
        // stop at this count.
        // perf: every sheet read pays this count (one pass over its uses; +0.27% of the import
        // of two sheets on one edge, 990,146 -> 992,845 instructions).
        // A model's shells that close bound material ([`Self::model_closure`]): only the
        // sheets' faces are counted.
        let sheet_face: Vec<bool> = self
            .faces
            .iter()
            .map(|f| {
                self.shells
                    .get(f.shell)
                    .is_some_and(|s| s.role == ShellRole::Sheet)
            })
            .collect();
        let on_sheet = |fi: usize| sheet_face.get(fi).copied().unwrap_or(false);
        let mut count: Vec<u8> = Vec::new();
        for &(e, _) in self
            .faces
            .iter()
            .enumerate()
            .filter(|&(fi, _)| on_sheet(fi))
            .flat_map(|(_, f)| f.loops.iter().flatten())
        {
            if count.len() <= e.index() {
                count.resize(e.index() + 1, 0);
            }
            if let Some(c) = count.get_mut(e.index()) {
                *c = c.saturating_add(1);
            }
        }
        let crowded = |e: EdgeId| count.get(e.index()).is_some_and(|&c| c > 2);
        if !count.iter().any(|&c| c > 2) {
            return Ok(());
        }
        // Each face's turn as `orient` reads it from the ordinary joins (edges of two uses), so
        // a crowded edge's uses are compared as they will run once the sheet is oriented (row
        // PF3604).
        let shell_of: Vec<usize> = self.faces.iter().map(|f| f.shell).collect();
        let mut turns = Turns::new(self.faces.len());
        let join = |turns: &mut Turns, f: usize, g: usize, same: bool| {
            if f != g && shell_of.get(f) == shell_of.get(g) {
                turns.join(f, g, same);
            }
        };
        // Each crowded edge's uses in face order: (face, loop, position); each ordinary edge's
        // first use (face, forward about its normal), held until its second.
        let mut uses: BTreeMap<EdgeId, Vec<(usize, usize, usize)>> = BTreeMap::new();
        let mut held: Vec<Option<(usize, bool)>> = vec![None; count.len()];
        for (fi, f) in self
            .faces
            .iter()
            .enumerate()
            .filter(|&(fi, _)| on_sheet(fi))
        {
            for (li, l) in f.loops.iter().enumerate() {
                for (p, &(e, s)) in l.iter().enumerate() {
                    let forward = s == Sense::Forward;
                    if crowded(e) {
                        uses.entry(e).or_default().push((fi, li, p));
                    } else if let Some(slot) = held.get_mut(e.index()) {
                        match slot.take() {
                            Some((g, earlier)) => join(&mut turns, g, fi, earlier == forward),
                            None => *slot = Some((fi, forward)),
                        }
                    }
                }
            }
        }
        for (e, at) in uses {
            if at.len() <= 2 {
                continue;
            }
            let Some(k) = self
                .edges
                .slot_of(e)
                .filter(|&k| self.edges.get(k).is_some_and(|x| x.file))
            else {
                continue;
            };
            let Some(edge) = self.edges.get(k) else {
                continue;
            };
            if self.copies.iter().any(|c| c.1 == edge.entity) {
                continue;
            }
            let (entity, curve, interval, ends, owed) = (
                edge.entity,
                edge.curve.clone(),
                edge.interval,
                edge.ends,
                edge.owed,
            );
            // The first use keeps the edge, with the first later use that runs the other way
            // once the faces are turned, else the first later use on a face no join ties to
            // the first's, else the second use (the pin's pair; row PF3604).
            let read: Vec<(usize, usize, bool, bool)> = at
                .iter()
                .map(|&(fi, li, p)| {
                    let forward = self
                        .faces
                        .get(fi)
                        .and_then(|f| f.loops.get(li))
                        .and_then(|l| l.get(p))
                        .is_some_and(|u| u.1 == Sense::Forward);
                    let (set, turned) = turns.find(fi);
                    (fi, set, forward, forward != turned)
                })
                .collect();
            let Some(&(f0, set0, forward0, runs0)) = read.first() else {
                continue;
            };
            let partner = read
                .iter()
                .skip(1)
                .position(|u| u.3 != runs0)
                .or_else(|| read.iter().skip(1).position(|u| u.1 != set0))
                .map_or(1, |k| k + 1);
            if let Some(&(g, _, forward, _)) = read.get(partner) {
                join(&mut turns, f0, g, forward == forward0);
            }
            let moved: Vec<(usize, usize, usize)> = at
                .iter()
                .enumerate()
                .filter(|&(k, _)| k != 0 && k != partner)
                .map(|(_, &u)| u)
                .collect();
            for (fi, li, p) in moved {
                let copy = self.draft.add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: curve.clone(),
                        interval,
                    },
                    ends,
                ))?;
                self.edges.push(EdgeIn {
                    entity,
                    id: copy,
                    curve: curve.clone(),
                    interval,
                    ends,
                    file: true,
                    owed,
                });
                let Some(f) = self.faces.get_mut(fi) else {
                    continue;
                };
                let Some(slot) = f.loops.get_mut(li).and_then(|l| l.get_mut(p)) else {
                    continue;
                };
                let sense = slot.1;
                slot.0 = copy;
                // The use's given pcurve goes with it.
                if let Some(g) = f.given.iter_mut().find(|g| g.0 == e && g.1 == sense) {
                    g.0 = copy;
                }
            }
            self.notes.push(Note::SheetEdgeCopied {
                edge: entity,
                uses: at.len(),
            });
        }
        Ok(())
    }

    /// Parity per shell, then each face's sides.
    fn orient(&mut self, shells: &[ShellPair]) -> Result<()> {
        // Each edge's uses: (face, forward about the face's normal).
        let mut uses: BTreeMap<EdgeId, Vec<(usize, bool)>> = BTreeMap::new();
        for (fi, f) in self.faces.iter().enumerate() {
            for &(e, s) in f.loops.iter().flatten() {
                uses.entry(e).or_default().push((fi, s == Sense::Forward));
            }
        }
        // An edge read with copies (an edge of more than two uses, [`add_edge`]) has two uses
        // for each copy; any other edge has two.
        let allowed = |e: &EdgeIn| 2 * (1 + self.copies.iter().filter(|c| c.1 == e.entity).count());
        if let Some(e) = self.edges.iter().find(|e| {
            uses.get(&e.id)
                .is_some_and(|u| u.len() > 2 && u.len() != allowed(e))
        }) {
            return Err(BuildError::Pending {
                entity: e.entity,
                waits: Waits::NonManifold,
            });
        }
        let shell_of: Vec<usize> = self.faces.iter().map(|f| f.shell).collect();
        let mut next: BTreeMap<usize, Vec<(usize, bool)>> = BTreeMap::new();
        // The pairs at an edge of more uses are not known from the edges: each wedge of
        // material keeps the senses the file gives it.
        for u in uses.values() {
            if let [(f, a), (g, b)] = u[..]
                && f != g
                && shell_of.get(f) == shell_of.get(g)
            {
                // Consistent when the two uses run opposite ways; otherwise one face turns.
                let turn = a == b;
                next.entry(f).or_default().push((g, turn));
                next.entry(g).or_default().push((f, turn));
            }
        }
        let mut turned: BTreeMap<usize, bool> = BTreeMap::new();
        for (start, &k) in shell_of.iter().enumerate() {
            if turned.contains_key(&start) {
                continue;
            }
            turned.insert(start, false);
            let mut queue = std::collections::VecDeque::from([start]);
            while let Some(f) = queue.pop_front() {
                let Some(&tf) = turned.get(&f) else { continue };
                for &(g, turn) in next.get(&f).into_iter().flatten() {
                    let want = tf != turn;
                    match turned.get(&g) {
                        None => {
                            turned.insert(g, want);
                            queue.push_back(g);
                        }
                        Some(&t) if t != want => {
                            return Err(BuildError::NotOrientable {
                                shell: self.shell_entity(k),
                            });
                        }
                        Some(_) => {}
                    }
                }
            }
        }
        for (&fi, _) in turned.iter().filter(|&(_, &t)| t) {
            self.against.insert(fi);
            if let Some(&k) = shell_of.get(fi) {
                self.reoriented.insert(k);
            }
        }
        for (fi, f) in self.faces.iter().enumerate() {
            let (Some(plan), Some(pair)) = (self.shells.get(f.shell), shells.get(f.shell)) else {
                continue;
            };
            let Some(&flip) = turned.get(&fi) else {
                continue;
            };
            let out_front = (f.natural != flip) != plan.reversed;
            let sides = if out_front {
                [pair.out, pair.inside]
            } else {
                [pair.inside, pair.out]
            };
            if let Some(r) = f.id.and_then(|id| self.draft.face_mut(id)) {
                r.sides = sides;
            }
        }
        Ok(())
    }

    /// The file entity of the plan's `k`th shell.
    fn shell_entity(&self, k: usize) -> u64 {
        self.shells.get(k).map_or(0, |s| s.entity)
    }

    /// Finishes the draft and turns each solid shell whose volume sign is negative.
    /// Puts the fins of each joined edge (an edge and its copy, [`add_edge`]) in radial order
    /// by its wedges: the two fins of each `EDGE_CURVE` bound one wedge of material, the
    /// first of them the one whose side after it (front for a forward use) is the solid's.
    /// This is the order whatever the faces' bends, where faces tangent along the edge leave
    /// the radial rule undecided.
    ///
    /// # Errors
    ///
    /// [`BuildError::Pending`] ([`Waits::NonManifold`]) where an edge of four uses does not
    /// have two for each `EDGE_CURVE`, one opening its wedge and one closing it.
    fn wedges(&mut self, shells: &[ShellPair]) -> Result<()> {
        for &(copy, first) in &self.copies {
            let refuse = BuildError::Pending {
                entity: first,
                waits: Waits::NonManifold,
            };
            let mut pieces = self.edges.iter().filter(|e| e.file && e.entity == first);
            let (Some(edge), None) = (pieces.next(), pieces.next()) else {
                return Err(refuse);
            };
            let eid = edge.id;
            let Some(fins) = self.draft.adjacency_mut(eid).map(|a| a.fins.clone()) else {
                return Err(refuse);
            };
            if fins.len() <= 2 {
                // An edge written twice, each copy used once: one edge of two uses.
                continue;
            }
            // Each fin: whether it is a use of the copy, and whether it opens a wedge.
            let mut sorted: [Vec<Fin>; 4] = Default::default();
            for fin in fins {
                let Some((fi, f)) = self
                    .faces
                    .iter()
                    .enumerate()
                    .find(|(_, f)| f.id == Some(fin.face))
                else {
                    return Err(refuse);
                };
                let about_face = if f.natural {
                    fin.sense
                } else {
                    fin.sense.reversed()
                };
                let of_copy = self
                    .copy_uses
                    .iter()
                    .any(|&(k, g, s)| k == copy && g == fi && s == about_face);
                let after = match fin.sense {
                    Sense::Forward => FaceSide::Front,
                    Sense::Reversed => FaceSide::Back,
                };
                let Some(side) = self.draft.face(fin.face).map(|g| g.record().side(after)) else {
                    return Err(refuse);
                };
                let opens = shells.get(f.shell).is_some_and(|pair| side == pair.inside);
                if let Some(slot) = sorted.get_mut(usize::from(of_copy) * 2 + usize::from(!opens)) {
                    slot.push(fin);
                }
            }
            if sorted.iter().any(|s| s.len() != 1) {
                return Err(refuse);
            }
            // An `EDGE_CURVE` whose two fins are one face's, out and back, says nothing of the
            // wedges: a slit inside that face (PF3202) bounds none of its own, the face is on both
            // sides of it, and a round wall's seam may bound one or none. The way the faces lie tells
            // ([`Draft::order_fins`]). Where they lie alike, which tells nothing, the `EDGE_CURVE` is
            // read as a slit: each of its fins then shares a wedge with a fin of the other
            // `EDGE_CURVE`, the opening one with the closing one. An edge that stands still where its
            // order is read, or whose records are not ready for one, says neither, and is refused.
            let face_of = |k: usize| sorted.get(k).and_then(|s| s.first()).map(|f| f.face);
            if face_of(0) == face_of(1) || face_of(2) == face_of(3) {
                let zone = self.doc.resolution().zone().mm();
                match self.draft.order_fins(eid, zone) {
                    Ok(()) => {
                        self.as_they_lie.insert(eid);
                        continue;
                    }
                    Err(FinOrderError::Tied { .. }) => sorted.swap(1, 3),
                    Err(_) => return Err(refuse),
                }
            }
            let order: Vec<Fin> = sorted.into_iter().flatten().collect();
            if let Some(adj) = self.draft.adjacency_mut(eid) {
                adj.fins = order;
            }
        }
        Ok(())
    }

    /// A finish's refusal with the file's face it is at: the first face `cause` names that one of
    /// the file's was made as (the pin's `name_record_face`).
    fn unfinished(&self, cause: FinishCause) -> BuildError {
        let named = cause.loci().into_iter().find_map(|l| match l {
            Locus::Entity(Entity::Face(id)) => {
                let f = self.faces.iter().find(|f| f.id == Some(id))?;
                Some(f.entity)
            }
            _ => None,
        });
        BuildError::Unfinished { face: named, cause }
    }

    fn finish_draft(
        &mut self,
        shells: &[ShellPair],
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Brep> {
        let stop = cx.stop;
        let mode = self.mode;
        let draft = core::mem::take(&mut self.draft);
        // The file's shells may be inside out: the volume signs below decide, and the
        // second finish checks the result.
        let (body, _) = draft
            .finish_unoriented(self.doc)
            .map_err(|u| self.unfinished(u.cause))?;
        let mut turn = Vec::new();
        let premised: BTreeSet<usize> = self
            .neighbours
            .premises()
            .filter_map(|fi| self.faces.get(fi).map(|f| f.shell))
            .collect();
        let zone = body.resolution().zone().mm();
        for (k, pair) in shells.iter().enumerate() {
            let Some(shell) = pair.signed else { continue };
            let held = (shell, zone);
            let entity = self.shell_entity(k);
            // The sign is the build's last step and may be long: a stop set before it ends
            // the build here (the pin's check on entering `shell_volume_positive`, #25377).
            stop.check().map_err(|_| BuildError::Cancelled)?;
            // The decision site SolidFacesOut (row PF4357): under Sample a shell parity left
            // as the file wrote it keeps its sides as the pin's `solid_faces_out` keeps them
            // (an estimate, then a capped sign, and a sign left undecided keeps the sides);
            // a turned shell, and every shell under Prove and Defer, is certified.
            // So is one that must bear out how a file that contradicts itself was read.
            let read = !(self.reoriented.contains(&k) || premised.contains(&k));
            let at = body
                .shell(shell)
                .and_then(|s| s.faces().next())
                .map(|(f, _)| Entity::Face(f.id()));
            let sign = cx
                .fork_decision_when(
                    DecisionSite::SolidFacesOut,
                    &mut *budget,
                    |_, _| Ok(read && !mode.proves()),
                    |cx, budget| {
                        // A damaged file can lay a shell's faces on one another: they bound
                        // nothing, and the enclosure would close in on zero to its cell cap.
                        resolved_sign(&body, shell, zone, &mut Scratch::new(), budget, cx.stop)
                    },
                    |cx, lic, budget| sampled::faces_out(lic, &body, held, budget, cx.stop),
                )
                .map(|d| cx.settle(d, at));
            match sign {
                Ok(Sign::Positive) => {}
                Ok(Sign::Negative) => turn.push(k),
                Ok(Sign::Zero) => return Err(BuildError::Flat { shell: entity }),
                Err(cause) => {
                    return Err(BuildError::Mass {
                        shell: entity,
                        cause,
                    });
                }
            }
        }
        // Which of two faces that contradict each other is wrong was told by the faces beside
        // them: a shell that comes out the other way round, or has no sign, does not bear it out.
        let unsettled = self.neighbours.unsettled(|fi| {
            let shell = self.faces.get(fi)?.shell;
            shells.get(shell)?.signed?;
            Some(self.against.contains(&fi) != turn.contains(&shell))
        });
        if let Some((rim, beside)) = unsettled {
            return Err(self.contradicted(rim, beside));
        }
        // A surface model's closed shells are placed by the way the file has them face, and a
        // hollow faces the right way as it is.
        let closed: Vec<hollows::Closed> = if self.of_model {
            let of_model = |k: usize| {
                let role = self.shells.get(k).map(|s| s.role);
                matches!(role, Some(ShellRole::Outer | ShellRole::Model))
            };
            let closed = shells.iter().enumerate().filter(|&(k, _)| of_model(k));
            closed
                .map(|(plan, &pair)| hollows::Closed {
                    plan,
                    pair,
                    inward: turn.binary_search(&plan).is_ok(),
                    both: false,
                })
                .collect()
        } else {
            Vec::new()
        };
        let places = hollows::places(&body, &closed, budget, cx)?;
        let entity = |i: usize| closed.get(i).map(|s| self.shell_entity(s.plan));
        let mut hollow = BTreeSet::new();
        let mut within = Vec::new();
        for (s, &place) in closed.iter().zip(&places) {
            match place {
                hollows::Place::HollowOf(_) => {
                    hollow.insert(s.plan);
                }
                hollows::Place::Untold(around, why) => within.push(Note::ClosedShellWithin {
                    shell: self.shell_entity(s.plan),
                    around: around.and_then(entity),
                    why,
                }),
                hollows::Place::Apart | hollows::Place::LooseIn(_) => {}
            }
        }
        self.notes.extend(within);
        let idle = self.idle_voids(&body, shells, &turn, budget, cx)?;
        turn.retain(|k| !hollow.contains(k) && !idle.contains(k));
        if turn.is_empty() && hollow.is_empty() && idle.is_empty() {
            return Ok(body);
        }
        let mut draft = body.into_draft();
        self.leave_out(&mut draft, shells, &idle, budget, stop)?;
        for &k in &turn {
            for f in self.faces.iter().filter(|f| f.shell == k) {
                if let Some(r) = f.id.and_then(|id| draft.face_mut(id)) {
                    r.sides = [r.side(FaceSide::Back), r.side(FaceSide::Front)];
                }
            }
            let shell = self.shell_entity(k);
            self.notes.push(Note::TurnedShell { shell });
        }
        // A joined edge's wedges were ordered by the sides as read ([`Self::wedges`]): with
        // its shell turned, the order runs the other way. One ordered as its faces lie stays.
        let turned: Vec<FaceId> = self
            .faces
            .iter()
            .filter(|f| turn.contains(&f.shell))
            .filter_map(|f| f.id)
            .collect();
        for &(_, first) in &self.copies {
            for e in self.edges.iter().filter(|e| e.file && e.entity == first) {
                if self.as_they_lie.contains(&e.id) {
                    continue;
                }
                if let Some(adj) = draft.adjacency_mut(e.id)
                    && adj.fins.iter().any(|f| turned.contains(&f.face))
                {
                    adj.fins.reverse();
                }
            }
        }
        let faces = self.faces.iter().filter_map(|f| Some((f.shell, f.id?)));
        hollows::write(&mut draft, &closed, &places, faces);
        let (body, _) = draft
            .finish(self.doc)
            .map_err(|u| self.unfinished(u.cause))?;
        Ok(body)
    }

    /// The plan shells of a solid's voids that take nothing from it ([`hollows::voids`]): those wholly
    /// outside it, in another void or listed again. Each has its note, and so has each void, and each
    /// two of them, kept in doubt. `turn` has the shells whose faces
    /// are the other way round than their role asks, ascending. By the rules of 0.8.0 there are none
    /// to leave out. The body is not marked as [read since](Self::read_since_0_8): 0.8.0 read it with
    /// the void's faces, whose numbers stay unused.
    fn idle_voids(
        &mut self,
        body: &Brep,
        shells: &[ShellPair],
        turn: &[usize],
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<BTreeSet<usize>> {
        // Read as a sheet, the shells of a solid enclose nothing.
        if self.kind == SolidOrSheet::Sheet || self.rules == Rules::Of0_8 {
            return Ok(BTreeSet::new());
        }
        let (mut outer, mut voids) = (Vec::new(), Vec::new());
        for (plan, (&pair, of)) in shells.iter().zip(&self.shells).enumerate() {
            let turned = turn.binary_search(&plan).is_ok();
            let (list, inward) = match of.role {
                ShellRole::Void => (&mut voids, !turned),
                ShellRole::Outer => (&mut outer, turned),
                _ => continue,
            };
            let both = self.both_ways.contains(&plan);
            list.push(hollows::Closed {
                plan,
                pair,
                inward,
                both,
            });
        }
        let told = hollows::voids(body, &outer, &voids, budget, cx)?;
        let entities = |of: &[hollows::Closed]| -> Vec<u64> {
            of.iter().map(|s| self.shell_entity(s.plan)).collect()
        };
        let stop = cx.stop;
        let poll = &mut || stop.check().map_err(|_| BuildError::Cancelled);
        let (notes, gone) = told.notes(&entities(&outer), &entities(&voids), poll)?;
        let plan = |k: usize| voids.get(k).map(|v| v.plan);
        let idle = gone.into_iter().filter_map(plan).collect();
        self.notes.extend(notes);
        Ok(idle)
    }

    /// Takes the plan shells `gone`, voids that take nothing from the solid, out of `draft` and out of what is
    /// told of the body: their faces, the edges and vertices only those use, and the space each
    /// encloses. The number of each such face stays unused ([`Self::number_unused`]).
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] and [`BuildError::Cancelled`]: each face, edge and vertex of the
    /// body is charged before any is read.
    fn leave_out(
        &mut self,
        draft: &mut Draft,
        shells: &[ShellPair],
        gone: &BTreeSet<usize>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<()> {
        if gone.is_empty() {
            return Ok(());
        }
        stop.check().map_err(|_| BuildError::Cancelled)?;
        let work = self.faces.len() + draft.edges().len() + draft.vertices().len();
        budget.charge(work as u64).map_err(BuildError::Exhausted)?;
        let mut entities = BTreeSet::new();
        for (k, f) in self.faces.iter_mut().enumerate() {
            if gone.contains(&f.shell)
                && let Some(id) = f.id.take()
            {
                draft.remove_face(id);
                entities.insert(f.entity);
                self.unused_numbers.push(k);
            }
        }
        self.unused_numbers.sort_unstable();
        // Every edge and vertex of a solid is a face's, so one that no face is left on was theirs.
        let bare: BTreeSet<EdgeId> = draft
            .edges()
            .filter(|e| e.fins().next().is_none())
            .map(scx_brep::Edge::id)
            .collect();
        for &e in &bare {
            draft.remove_edge(e);
        }
        let ends = draft.edges().flat_map(scx_brep::Edge::ends);
        let mut used: BTreeSet<VertexId> = ends.collect();
        used.extend(
            draft
                .shells()
                .flat_map(|s| s.lone_vertices().flatten().map(scx_brep::Vertex::id)),
        );
        let lone: BTreeSet<VertexId> = (draft.vertices().map(scx_brep::Vertex::id))
            .filter(|v| !used.contains(v))
            .collect();
        for &v in &lone {
            draft.remove_vertex(v);
        }
        for pair in gone.iter().filter_map(|&k| shells.get(k)) {
            let space = draft.remove_shell(pair.out).map(|s| s.region);
            draft.remove_shell(pair.inside);
            if let Some(space) = space {
                draft.remove_region(space);
            }
        }
        entities.extend(
            self.edges
                .iter()
                .filter(|e| bare.contains(&e.id))
                .map(|e| e.entity),
        );
        entities.extend(
            self.vertices
                .iter()
                .filter(|v| lone.contains(&v.1))
                .map(|v| v.0),
        );
        self.edges.retain(|e| !bare.contains(&e.id));
        self.vertices.retain(|v| !lone.contains(&v.1));
        self.proofs.retain(|p| !bare.contains(&p.edge()));
        self.raised.retain(|r| !entities.contains(&r.entity));
        Ok(())
    }
}

/// The points a NURBS surface's net collapses to on its sides, within `reach` (mm): a side
/// is the control line at a clamped end of the knots (the surface's boundary there), and it
/// is a pole when every one of its control points lies within `reach` of its first. A side
/// is taken only where the surface narrows to it: some control line parallel to it spans
/// more than `10 reach`, so a sliver is thin, not collapsed (the pin's `poles_within`, which
/// also snaps a side within its tolerance to one point; Owed: the read takes a near-pole
/// side as found, its vertex within the reach).
/// Faces tied by joins, each with whether it turns against the lowest face of its set (a
/// union-find with parity): the turns [`Assembler::orient`] gives them, read before
/// [`Assembler::sheet_copies`] picks the pair a crowded edge keeps (row PF3604).
struct Turns {
    /// Each face's parent in its set, and whether it turns against it.
    up: Vec<(usize, bool)>,
}

impl Turns {
    fn new(faces: usize) -> Self {
        Self {
            up: (0..faces).map(|f| (f, false)).collect(),
        }
    }

    /// The lowest face of `f`'s set, and whether `f` turns against it.
    fn find(&mut self, f: usize) -> (usize, bool) {
        let (mut root, mut turned) = (f, false);
        while let Some(&(up, t)) = self.up.get(root)
            && up != root
        {
            turned ^= t;
            root = up;
        }
        // Each face on the path now points at the set's face directly.
        let (mut at, mut left) = (f, turned);
        while at != root {
            let Some(slot) = self.up.get_mut(at) else {
                break;
            };
            let (up, t) = *slot;
            *slot = (root, left);
            left ^= t;
            at = up;
        }
        (root, turned)
    }

    /// Ties `f` and `g` by a join whose uses run the same way about their faces' normals
    /// where `same` (one of the two turns); a join within a set changes nothing.
    fn join(&mut self, f: usize, g: usize, same: bool) {
        let ((a, ta), (b, tb)) = (self.find(f), self.find(g));
        if a == b {
            return;
        }
        if let Some(slot) = self.up.get_mut(a.max(b)) {
            *slot = (a.min(b), ta ^ tb ^ same);
        }
    }
}

fn net_poles(n: &NurbsSurface<3>, reach: f64) -> Vec<Point3> {
    let net = n.points();
    let (rows, cols) = (net.nrows(), net.ncols());
    let pt = |i: usize, j: usize| net.get(i, j).map(|&[x, y, z]| Point3::new(x, y, z));
    // The control line `i` across direction `d` (`0`: row `i`, along v; `1`: column `i`).
    let line = |d: usize, i: usize| -> Vec<Point3> {
        if d == 0 {
            (0..cols).filter_map(|j| pt(i, j)).collect()
        } else {
            (0..rows).filter_map(|r| pt(r, i)).collect()
        }
    };
    let spread = |l: &[Point3]| -> f64 {
        l.first().map_or(0.0, |&a| {
            l.iter().map(|&p| (p - a).length()).fold(0.0, f64::max)
        })
    };
    let mut out = Vec::new();
    for (d, axis, count) in [(0, ParamAxis::U, rows), (1, ParamAxis::V, cols)] {
        if count < 2 || !n.knot_vector(axis).is_clamped() {
            continue;
        }
        let wide = (0..count).any(|i| spread(&line(d, i)) > 10.0 * reach);
        if !wide {
            continue;
        }
        for i in [0, count - 1] {
            let side = line(d, i);
            if spread(&side) <= reach
                && let Some(&p) = side.first()
            {
                out.push(p);
            }
        }
    }
    out
}

/// A pcurve for each collapsed use of `about` on a NURBS face whose neighbours' given
/// pcurves meet it at one side of the domain: the segment along that side from where the
/// use before ends to where the use after starts, over `[0, 1]`. A pole of a net has no
/// period to place it by (a sphere's or a cone's has), so the writer, given none, would
/// leave the loop open across the side.
fn pole_segments(
    draft: &Draft,
    n: &NurbsSurface<3>,
    about: &[Vec<(EdgeId, Sense)>],
    given: &[Given],
) -> Vec<Given> {
    let dom = n.domain();
    let sides = [
        [dom.x_interval().min(), dom.x_interval().max()],
        [dom.y_interval().min(), dom.y_interval().max()],
    ];
    let find = |e: EdgeId, s: Sense| given.iter().find(|g| g.edge == e && g.sense == s);
    // Where a given use starts (`at_end` false) or ends, in the use's direction.
    let tip = |g: &Given, at_end: bool| {
        let (lo, hi) = (
            g.pcurve.point(g.interval.min()),
            g.pcurve.point(g.interval.max()),
        );
        if (g.sense == Sense::Forward) == at_end {
            hi
        } else {
            lo
        }
    };
    let Some(unit) = Extent1d::new(0.0, 1.0) else {
        return Vec::new();
    };
    let mut out: Vec<Given> = Vec::new();
    for uses in about {
        let k = uses.len();
        for (at, &(e, sense)) in uses.iter().enumerate() {
            let collapsed = draft
                .edge(e)
                .is_some_and(|v| matches!(v.shape(), Some(EdgeShape::Collapsed)));
            if !collapsed || out.iter().any(|g| g.edge == e && g.sense == sense) {
                continue;
            }
            let (Some(&(pe, ps)), Some(&(ne, ns))) =
                (uses.get((at + k - 1) % k), uses.get((at + 1) % k))
            else {
                continue;
            };
            let (Some(before), Some(after)) = (find(pe, ps), find(ne, ns)) else {
                continue;
            };
            let (a, b) = (tip(before, true), tip(after, false));
            let on_side = sides.iter().enumerate().any(|(d, ends)| {
                let (ca, cb) = if d == 0 { (a.x, b.x) } else { (a.y, b.y) };
                ends.iter().any(|&end| ca == end && cb == end)
            });
            if !on_side {
                continue;
            }
            let Ok(line) = Line2::new(a, b - a) else {
                continue;
            };
            out.push(Given {
                edge: e,
                sense,
                pcurve: Curve2::Line(line),
                interval: unit,
                bound: None,
            });
        }
    }
    out
}

/// The exact pcurve writer's own reading of how far `curve` over `over` stands off
/// `surface`: the largest miss of [`pcurve_standing`]'s `NotOnSurface` over its samples
/// (`0` where it does not refuse so). A recorded gap is raised to it (row PF2658): the
/// gap's certified upper end bounds the true distance, and the reading is that distance
/// rounded at a sample, so it may stand a few units in the last place above a bracket read
/// to its own last digits (a line's closed form, PF2235: 9.7e-17 over on STEP 25538). The
/// larger is still a bound, and the writer's reading is then within the edge's reach, as
/// `scx-boolean`'s `imprint::write_loops` records it for the same reason.
fn writer_reading(curve: &Curve, over: Extent1d, surface: &Surface, res: Resolution) -> f64 {
    match pcurve_standing(curve, surface, over, res) {
        Err(PcurveError::NotOnSurface { miss, .. }) => miss,
        _ => 0.0,
    }
}

/// The uv line `curve` over `over` lies along on `surface`, certified within `zone` by
/// [`pcurve_edge_gap`], or `None`: the line through the feet of the curve's ends, affine in
/// the curve's parameter. An end on a side of a closed direction (where the opposite side
/// meets it within the zone) is tried on both sides; a line along such a side, used by a
/// seam, keeps the side the use's direction runs along in the natural, counter-clockwise
/// sense (up the `u` end, down the `u` start; along the `v` start, back along the `v` end).
/// The feet and three screening points cost a few evaluations; only lines that pass the
/// screen are certified.
fn uv_line(
    surface: &Surface,
    curve: &Curve,
    over: Extent1d,
    sense: Sense,
    zone: f64,
    fit: &mut Fit<'_>,
) -> Option<Curve2> {
    let (t0, t1) = (over.min(), over.max());
    let mut foot = |t: f64| {
        surface
            .invert(curve.point(t), None, None, fit.budget, fit.stop)
            .ok()
            .map(|i| i.into_foot().at)
    };
    let (a, b) = (foot(t0)?, foot(t1)?);
    let domain = surface.domain();
    // A period's sides are its base copy's ends, as a bounded direction's are its own.
    let bounded = |d: ParamDomain| match d {
        ParamDomain::Bounded(x) => Some(x),
        ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
        _ => None,
    };
    let (du, dv) = (bounded(domain.u), bounded(domain.v));
    // The sides an end may stand on in each direction: its own coordinate, and each side
    // of a bounded direction the surface meets the end's point on within the zone.
    let sides = |p: Point2| -> Vec<Point2> {
        let at = surface.point(p);
        let near = |q: Point2| (surface.point(q) - at).length() <= zone;
        let mut us = vec![p.x];
        if let Some(x) = du {
            us.extend(
                [x.min(), x.max()]
                    .into_iter()
                    .filter(|&u| near(Point2::new(u, p.y))),
            );
        }
        let mut vs = vec![p.y];
        if let Some(x) = dv {
            vs.extend(
                [x.min(), x.max()]
                    .into_iter()
                    .filter(|&v| near(Point2::new(p.x, v))),
            );
        }
        us.iter()
            .flat_map(|&u| vs.iter().map(move |&v| Point2::new(u, v)))
            .collect()
    };
    let screen = |pc: &Curve2| {
        [0.25, 0.5, 0.75].iter().all(|&s| {
            let t = t0 + (t1 - t0) * s;
            (surface.point(pc.point(t)) - curve.point(t)).length() <= zone
        })
    };
    let mut lines: Vec<(Curve2, Vec2)> = Vec::new();
    for pa in sides(a) {
        for pb in sides(b) {
            let d = (pb - pa) / (t1 - t0);
            let Ok(line) = Line2::new(pa - d * t0, d) else {
                continue;
            };
            let pc = Curve2::Line(line);
            // An end already on a side is listed twice: the same line once.
            let again = lines.iter().any(|(q, e)| *e == d && q.point(t0) == pa);
            if !again && screen(&pc) {
                lines.push((pc, d));
            }
        }
    }
    if lines.len() > 1 {
        // A seam's side: the use runs up the `u` end and along the `v` start.
        let along = |pc: &Curve2, d: Vec2| {
            let p = pc.point(t0);
            let d = if sense == Sense::Forward { d } else { -d };
            let u_ok = du.is_none_or(|x| {
                if d.x == 0.0 && p.x == x.max() {
                    d.y > 0.0
                } else if d.x == 0.0 && p.x == x.min() {
                    d.y < 0.0
                } else {
                    true
                }
            });
            let v_ok = dv.is_none_or(|x| {
                if d.y == 0.0 && p.y == x.min() {
                    d.x > 0.0
                } else if d.y == 0.0 && p.y == x.max() {
                    d.x < 0.0
                } else {
                    true
                }
            });
            u_ok && v_ok
        };
        let kept: Vec<_> = lines
            .iter()
            .filter(|(pc, d)| along(pc, *d))
            .cloned()
            .collect();
        if !kept.is_empty() {
            lines = kept;
        }
    }
    lines.into_iter().map(|(pc, _)| pc).find(|pc| {
        pcurve_edge_gap(
            surface,
            pc,
            curve,
            &over,
            Aim::Against(zone),
            fit.budget,
            fit.stop,
        )
        .is_ok_and(|g| g.exceeds(zone) == Some(false))
    })
}

/// The most pieces the length of a piece of a closed curve beside its closing point is
/// halved into to settle whether it is the few µm there (the pin's `SEAM_PIECE_PIECES`).
const SEAM_PIECE_PIECES: usize = 64;

/// The closed curve `n` started at `t`: its piece from `t` to its end, then its piece from its
/// start to `t`, joined at its closing point (whose ends are `gap` apart at most, and meet at
/// their middle). The same points, by the clamped form's split and join; `None` where either
/// refuses.
fn restarted(n: &NurbsCurve<3>, t: f64, gap: f64) -> Option<NurbsCurve<3>> {
    let (a, b) = n.clamped().ok()?.split(t).ok()?;
    b.joined(&a, gap).ok()
}

/// Notes each hollow a stitch kept on the wall it lies in ([`Note::HollowOnWall`]), by the source's
/// faces. The warnings are read at a unit each, and the faces, where there is such a hollow, at a
/// unit each.
fn on_walls(said: &[Warning], parts: &mut Assembled, stop: &Stop, work: &mut Budget) -> Result<()> {
    let mut pay = |n: usize| {
        stop.check().map_err(|_| BuildError::Cancelled)?;
        work.charge(n as u64).map_err(BuildError::Exhausted)
    };
    pay(said.len())?;
    let on: Vec<[FaceId; 2]> = said
        .iter()
        .filter_map(|w| match (w.entity, w.kind) {
            (Entity::Face(own), WarningKind::HollowOnWall { wall }) => Some([own, wall]),
            _ => None,
        })
        .collect();
    if on.is_empty() {
        return Ok(());
    }
    pay(parts.faces.len())?;
    let of: BTreeMap<FaceId, u64> = parts.faces.iter().map(|&(e, f)| (f, e)).collect();
    parts
        .notes
        .extend(on.iter().map(|[own, wall]| Note::HollowOnWall {
            face: of.get(own).copied(),
            wall: of.get(wall).copied(),
        }));
    Ok(())
}

/// A body [`Assembler::finish`]ed face by face (with `join`), sewn by [`sew_within`] at `join`:
/// vertices and edges of different faces within it are one, each join certified, and a solid's
/// result is oriented by the certified volume sign (74 §68). The sewn body's faces are the
/// sheets' faces, kept under their keys or derived from them; each source edge and vertex is
/// listed with every entity of the sewn body that stands for one of its copies ([`through`]).
///
/// A solid's hollow that touches the wall it lies in stays as the file has it
/// ([`Want::AsSaved`]), noted [`Note::HollowOnWall`].
///
/// The stitch runs on a fresh budget of `cx`'s limit ([`sew_on`] for a build's own).
///
/// # Errors
///
/// [`BuildError::Stitch`] where the stitch refuses, or cannot close a solid.
pub fn sew(
    exploded: &Brep,
    parts: Assembled,
    kind: SolidOrSheet,
    join: f64,
    cx: &mut Cx<'_>,
) -> Result<(Brep, Assembled, StitchReport)> {
    let mut work = cx.budget();
    sew_on(exploded, parts, kind, join, cx, &mut work)
}

/// [`sew`] on what is left of `work`, charged the stitch's work: a build's one budget.
///
/// # Errors
///
/// [`BuildError::Stitch`] where the stitch refuses, or cannot close a solid.
pub fn sew_on(
    exploded: &Brep,
    parts: Assembled,
    kind: SolidOrSheet,
    join: f64,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Result<(Brep, Assembled, StitchReport)> {
    let want = match kind {
        SolidOrSheet::Solid => Want::AsSaved,
        SolidOrSheet::Sheet => Want::Sheets,
    };
    sew_wanting(exploded, parts, want, join, cx, work)
}

/// [`sew_on`], for what `want` asks of the stitch.
///
/// # Errors
///
/// As [`sew_on`].
pub(crate) fn sew_wanting(
    exploded: &Brep,
    mut parts: Assembled,
    want: Want,
    join: f64,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Result<(Brep, Assembled, StitchReport)> {
    let sewn = cx
        .metered(work, |cx| {
            sew_within(exploded, Length::from_mm(join), want, cx)
        })
        .map_err(BuildError::Stitch)?;
    // Past the limit, the next step's first charge refuses the build.
    work.record(sewn.done.report.work);
    // The sewn body's faces are the sheets' faces: kept under their ids or derived from them.
    let sheet_face: BTreeMap<FaceId, u64> = parts.faces.iter().map(|&(e, f)| (f, e)).collect();
    parts.faces = sewn
        .done
        .body
        .faces()
        .filter_map(|f| {
            let id = f.id();
            let from = sewn.done.changes.faces.origins(id).map_or(Some(id), |o| {
                o.iter().find_map(|o| match o {
                    Origin::Operand(_, Entity::Face(f)) => Some(*f),
                    _ => None,
                })
            })?;
            sheet_face.get(&from).map(|&e| (e, id))
        })
        .collect();
    on_walls(&sewn.done.report.warnings, &mut parts, cx.stop, work)?;
    crate::places::pay_followed(&sewn.done.changes.faces, &parts.origins, cx.stop, work)?;
    parts.origins = crate::places::followed(&sewn.done.changes.faces, &parts.origins);
    (parts.origins).retain(|o| sewn.done.body.face(o.face).is_some());
    // Each face made its own edges and vertices (a source entity once per face that uses it),
    // which the stitch joined, cut and kept: each is followed to the result's.
    parts.edges = through(
        &sewn.done.changes.edges,
        sewn.done.body.edges().map(scx_brep::Edge::id),
        &parts.edges,
        crate::repair::record(
            exploded,
            &sewn.done.body,
            crate::RepairStage::Sew,
            Some(&sewn),
            &mut parts.edge_repairs,
        ),
    );
    parts.vertices = through(
        &sewn.done.changes.vertices,
        sewn.done.body.vertices().map(scx_brep::Vertex::id),
        &parts.vertices,
        |_, _, _| {},
    );
    Ok((sewn.done.body, parts, sewn.report))
}

/// Each source entity of `sheet` (its entity and the sheets' copy of it) with the entities of
/// the sewn body that stand for that copy, in `sheet`'s order: the copy itself where the
/// stitch kept it, the survivor that took it in where the stitch merged it, and every piece
/// of it where the stitch cut it (a piece and its derived ones name the copy as their
/// origin). A source entity that two sheets wrote has two copies, so it is listed for each
/// result entity either copy ended in; one the stitch identified with another source entity's
/// is listed under the survivor as well, so the source's entity is found from the result's
/// and the result's from the file's. The stitch's lineage names the survivors in four ways,
/// all read: origins of a new entity, entities a survivor merged, entities found lying on
/// one (`coincident`), and a kept entity's own id.
fn through<I: Tracked>(
    changes: &EntityChanges<I>,
    result: impl Iterator<Item = I>,
    sheet: &[(u64, I)],
    mut record: impl FnMut(u64, I, &[I]),
) -> Vec<(u64, I)> {
    let from = |o: &Origin| -> Option<I> {
        match *o {
            Origin::Operand(_, e) => I::of(e),
            o => o.part_of().and_then(I::of),
        }
    };
    // Where each sheet entity ended up.
    let mut into: BTreeMap<I, Vec<I>> = BTreeMap::new();
    for r in result {
        let mut sources: Vec<I> = Vec::new();
        match changes.origins(r) {
            Some(o) => sources.extend(o.iter().filter_map(from)),
            None => sources.push(r),
        }
        if let Some(m) = changes.merged.iter().find(|m| m.survivor == r) {
            sources.extend(m.absorbed.iter().copied());
            sources.extend(m.taken.iter().filter_map(from));
        }
        // Entities the stitch found lying on this one and let it stand for.
        sources.extend(
            changes
                .coincident
                .iter()
                .filter(|c| c.onto == r)
                .map(|c| c.entity),
        );
        for s in sources {
            let to = into.entry(s).or_default();
            if !to.contains(&r) {
                to.push(r);
            }
        }
    }
    sheet
        .iter()
        .flat_map(|&(entity, s)| {
            let targets = into.get(&s).map_or(&[][..], Vec::as_slice);
            record(entity, s, targets);
            targets.iter().map(move |&r| (entity, r))
        })
        .collect()
}

/// A box certified to hold every point of `e`: its curve's enclosure over its interval
/// ([`Curve::enclose_over`]); `None` for a box that is not finite.
fn edge_in_box(e: &EdgeIn) -> Option<Extent3d> {
    box_over(&e.curve, e.interval)
}

/// Whether `a` and `b` are the same points exactly: equal records, or analytic ones equal in
/// everything but the angle their turn starts at and the side they face. Unlike
/// [`scx_surface::same_surface`] it allows no distance (row PF9173): a zone on the centre and one
/// on each radius put two faces more than a zone apart.
fn one_surface(a: &Surface, b: &Surface) -> bool {
    let axis = |f: &Frame, g: &Frame| f.origin() == g.origin() && f.z() == g.z();
    match (a, b) {
        (Surface::Plane(p), Surface::Plane(q)) => axis(p.frame(), q.frame()),
        (Surface::Cylinder(p), Surface::Cylinder(q)) => {
            axis(p.frame(), q.frame()) && p.radius() == q.radius()
        }
        (Surface::Cone(p), Surface::Cone(q)) => {
            axis(p.frame(), q.frame())
                && p.radius() == q.radius()
                && p.half_angle() == q.half_angle()
                && p.sense() == q.sense()
        }
        (Surface::Sphere(p), Surface::Sphere(q)) => {
            p.frame().origin() == q.frame().origin() && p.radius() == q.radius()
        }
        (Surface::Torus(p), Surface::Torus(q)) => {
            axis(p.frame(), q.frame()) && p.major() == q.major() && p.minor() == q.minor()
        }
        _ => a == b,
    }
}

/// A box certified to hold `curve` over `interval`. `None` for one that is not finite.
pub(crate) fn box_over(curve: &Curve, interval: Extent1d) -> Option<Extent3d> {
    let (a, b) = (interval.min(), interval.max());
    if a >= b {
        return Extent3d::from_point(curve.point(a));
    }
    let p = curve.enclose_over(a, b);
    Extent3d::from_corners(
        Point3::new(p.x.lo, p.y.lo, p.z.lo),
        Point3::new(p.x.hi, p.y.hi, p.z.hi),
    )
}

/// Whether each use of `uses` ends at the vertex the next starts at (the last at the first's).
fn loop_closes(uses: &[(EdgeId, Sense)], ends: &BTreeMap<EdgeId, [VertexId; 2]>) -> bool {
    let at = |&(e, s): &(EdgeId, Sense)| {
        ends.get(&e).map(|v| {
            if s == Sense::Forward {
                *v
            } else {
                [v[1], v[0]]
            }
        })
    };
    let Some(first) = uses.first().and_then(at) else {
        return false;
    };
    let mut from = first;
    for u in uses.iter().skip(1) {
        let Some(next) = at(u) else { return false };
        if from[1] != next[0] {
            return false;
        }
        from = next;
    }
    from[1] == first[0]
}

#[cfg(test)]
mod gap_tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_brep::VertexRecord;

    const ZONE: f64 = 1e-5;

    fn ended(lower: f64, upper: f64, why: Short) -> Result<Option<f64>> {
        Assembler::gap(Reach::document(ZONE), 7, GapKind::EdgeToFace, |_| {
            Err(GapError::Undecided {
                reached: Bracket::new(lower, upper).unwrap(),
                why,
            })
        })
    }

    /// Row PF2029: a search floating point ends first records its bracket's certified upper
    /// bound, past the zone, as a decided search's is; within the zone, none.
    #[test]
    fn a_gap_floating_point_leaves_open_records_its_upper_bound() {
        assert_eq!(
            ended(0.0, 1.65e-3, Short::Precision).unwrap(),
            Some(1.65e-3)
        );
        assert_eq!(
            ended(1.288e-4, 1.372e-4, Short::Precision).unwrap(),
            Some(1.372e-4)
        );
        assert_eq!(ended(0.0, 0.5 * ZONE, Short::Precision).unwrap(), None);
    }

    /// The side of a net that bows away from its corner: 8.06e-6 off at its ends, 1.2e-5 in the middle,
    /// no two of its points 1e-5 apart. The collapsed edge along it records what reaches the middle
    /// where the file allows that, and there is none where it does not or where nothing is proved.
    #[test]
    fn a_pole_edge_records_the_way_to_all_of_its_line() {
        let points = vec![
            [-1e-6, 0.0, 8e-6],
            [-1.0, 1.0, 0.0],
            [0.0, 0.0, 16e-6],
            [0.0, 1.0, 0.0],
            [1e-6, 0.0, 8e-6],
            [1.0, 1.0, 0.0],
        ];
        let knots = |degree, at: &[f64]| scx_nurbs::KnotVector::new(degree, at.to_vec()).unwrap();
        let net = NurbsSurface::new(
            knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
            knots(1, &[0.0, 0.0, 1.0, 1.0]),
            scx_nurbs_surface::Net::new(3, 2, points).unwrap(),
            None,
        );
        let surface = Surface::Nurbs(Arc::new(net.unwrap()));
        let mut draft = Draft::new();
        let v = (draft.add_vertex(VertexRecord::new(Point3::ORIGIN))).unwrap();
        let edge = |range: Option<[f64; 2]>, allowance: f64| {
            let line = range.map(|range| pcurve::IsoLine {
                axis: ParamAxis::U,
                at: 0.0,
                range,
            });
            let doc = Document::default();
            Assembler::pole_edge(&draft, &surface, v, line, doc, allowance)
                .map(|e| e.accuracy.map(|r| r.acc.length().mm()))
        };
        for range in [[0.0, 1.0], [1.0, 0.0]] {
            let got = edge(Some(range), 0.01).unwrap().unwrap();
            assert!((1.2e-5..=3.3e-5).contains(&got), "{range:?}: {got}");
            assert_eq!(edge(Some(range), 1.1e-5), None, "{range:?}");
        }
        // Of a line at no place nothing is proved.
        assert_eq!(edge(Some([f64::NAN, 1.0]), 0.01), None);
        // With no line named the vertex's own reach is all that is asked, as before.
        assert_eq!(edge(None, 0.01), Some(None));
    }

    /// Under a source's reach (0.0508 mm, CTC-01's), a gap decided within it by a bound past the
    /// kept accuracy (0.046 mm, a thousand zones and more) is searched on and records the gap,
    /// 0.0055 mm: the file's curve is that close to its face.
    #[test]
    fn a_loose_bound_past_the_kept_accuracy_is_searched_on() {
        let reach = Reach {
            zone: ZONE,
            to: 0.0508,
        };
        let got = Assembler::gap(reach, 7, GapKind::EdgeToFace, |(_, _, carry_on)| {
            let first = Bracket::new(0.005_423, 0.046_466).unwrap();
            let then = carry_on(first).then(|| Bracket::new(0.005_427, 0.005_433).unwrap());
            Ok((first, then))
        })
        .unwrap();
        assert_eq!(got, Some(0.005_433));
    }

    /// What a gap decided within a source's reach by `first` records, `then` the search's answer
    /// where it is carried on; and whether it was.
    fn carried(
        first: (f64, f64),
        then: core::result::Result<(f64, f64), Short>,
    ) -> (Result<Option<f64>>, bool) {
        let reach = Reach {
            zone: ZONE,
            to: 0.0508,
        };
        let mut asked = false;
        let got = Assembler::gap(reach, 7, GapKind::EdgeToFace, |(_, _, carry_on)| {
            let first = Bracket::new(first.0, first.1).unwrap();
            asked = carry_on(first);
            if !asked {
                return Ok((first, None));
            }
            match then {
                Ok((lower, upper)) => Ok((first, Bracket::new(lower, upper))),
                Err(why) => Err(GapError::Undecided {
                    reached: first,
                    why,
                }),
            }
        });
        (got, asked)
    }

    /// A bound exactly at the accuracy the kernel keeps is kept, and searched no further; one
    /// past it that the search cannot better is recorded as it was, and a wider one from a
    /// search started afresh does not replace it.
    #[test]
    fn a_bound_the_search_cannot_better_is_kept() {
        let kept = MAX_ACCURACY_RATIO * ZONE;
        let (got, asked) = carried((0.0, kept), Err(Short::Stopped));
        assert_eq!((got.unwrap(), asked), (Some(kept), false));
        for then in [(0.03, 0.046), (0.03, 0.05)] {
            let (got, asked) = carried((0.02, 0.046), Ok(then));
            assert_eq!((got.unwrap(), asked), (Some(0.046), true), "{then:?}");
        }
        let (got, _) = carried((0.02, 0.046), Err(Short::Precision));
        assert_eq!(got.unwrap(), Some(0.046));
    }

    /// A search carried on past a loose bound that the budget or the stop ends is the build's
    /// refusal, not the loose bound.
    #[test]
    fn a_carried_search_the_budget_ends_is_undecided() {
        let spent = Budget::new(0).charge(1).unwrap_err();
        for why in [Short::Exhausted(spent), Short::Stopped] {
            let (got, asked) = carried((0.02, 0.046), Err(why));
            assert!(asked);
            assert!(matches!(got, Err(BuildError::Undecided { entity: 7, .. })));
        }
    }

    /// The stop (as the budget) still ends the build: the gap is the build's refusal.
    #[test]
    fn a_gap_the_stop_leaves_open_is_still_undecided() {
        assert!(matches!(
            ended(0.0, 1.65e-3, Short::Stopped),
            Err(BuildError::Undecided { entity: 7, .. })
        ));
    }

    /// Row PF2871: an undecided gap's kind is its search's, not always a spent budget: a
    /// stop is the caller's, floating point with no finite bound the method's.
    #[test]
    fn an_undecided_gap_keeps_its_searchs_kind() {
        use scx_num::error::ErrorKind;
        let kind = |why| ended(0.0, f64::INFINITY, why).unwrap_err().kind();
        assert_eq!(kind(Short::Stopped), ErrorKind::Cancelled);
        assert_eq!(kind(Short::Precision), ErrorKind::Unsupported);
        assert_eq!(kind(Short::DegenerateApex), ErrorKind::Unsupported);
        assert_eq!(kind(Short::Defect("search")), ErrorKind::Defect);
        let spent = ended(
            0.0,
            1.65e-3,
            Short::Exhausted(scx_num::budget::Exhausted { limit: 1 }),
        )
        .unwrap_err();
        assert_eq!(spent.kind(), ErrorKind::Exhausted);
        assert_eq!(spent.name(), "step_gap_undecided");
    }
}
