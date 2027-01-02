// Written for solidcorex. Apache-2.0.
//! The sweep of a planar profile along a path of lines and circular arcs, with no law: the
//! profile carried by the path's rotation-minimising frame ([`frames`]), its walls built by
//! kind and its mitres in closed form, all in one draft (research 75 §7 MK5).
//!
//! The profile is a [`Region`] in a frame at the path's start whose z axis is the start's
//! tangent. A station's placement takes a profile point `(x, y)` to `at + x R X + y R Y`,
//! `R` the station's [`Rotation`](crate::Rotation) and `X, Y` the frame's axes.
//!
//! - **Walls by kind** (75 R4, R5: chosen before anything is built). On a line piece the
//!   sweep is an extrusion: a profile line's wall is a plane, an arc's a cylinder. On an arc
//!   piece it is a partial revolve about the arc's axis, which lies in the profile's plane:
//!   a line's wall is a plane normal to the axis, a cylinder or a cone (the revolve's snap
//!   rules), an arc's a sphere, a ring torus or a horn torus. A helix piece needs the
//!   procedural kind and is [`Unsupported::HelixPiece`].
//! - **Collinear lines joined** (the pin's `join_collinear_path_lines`, #24492): a run of
//!   line pieces on one line with no corner between them is swept as that one line, so its
//!   walls are one face each; [`SweepFaces::walls`] still has an entry per piece given, each
//!   piece of a run naming the run's walls.
//! - **Sections shared.** Each joint's section (the profile placed there) is one set of
//!   vertices and edges, used by the walls either side and by a cap. The edge joining a
//!   profile vertex across a piece is a line on a line piece and a circle about the axis on
//!   an arc piece. A closed path (it ends where it starts) has no caps; its last section is
//!   its first, and a hole's walls line a hollow of their own.
//! - **Mitres in closed form.** At a corner between two lines the section is the mitre: the
//!   profile in the bisecting plane, stretched by [`Corner::stretch`] along the turn. Its
//!   lines are lines and its arcs ellipses on the cylinders either side (the principal axes
//!   from the stretch). A corner next to an arc piece would cut a cone, sphere or torus in a
//!   curve that is not a conic: [`Unsupported::CornerOnArc`]. A closed path may close at a
//!   corner between lines; its first section is then that mitre.
//! - **On the axis** (#23447, #23517). The profile may reach an arc piece's axis to within
//!   its corner band `near`, the larger of the zone and `zone_for_size(radius) √2`: outer
//!   loop vertices there turn in place, and a segment between two of them sweeps no face
//!   ([`Wall::OnAxis`]). Each such vertex is merged where the walls either side meet (the
//!   path-tangent lines through its places at the chain's two ends), its accuracy recorded
//!   when the spread passes the zone; the walls keep the true offset, so the volume does.
//!   A lone bend (every piece an arc about one axis, open) has no walls either side to keep
//!   it, so its band is the zone ([`band`]): what the turn collapses (the profile's strip
//!   past the axis, or its crease short of it) is thinner than the resolution, recorded on
//!   the body ([`Brep::removed`](scx_brep::Brep::removed)) and warned of
//!   ([`SweepFaces::warnings`]), as on every route that turns a vertex in place (PF3345).
//!   A bend with a cap at one end and a wall at the other ([`Cap::End`], PF3340) turns it
//!   in place wherever the vertex's turn moves it less than the zone, and within the zone
//!   ([`band`], one law, PF5163); its vertex is where the cap's plane meets the wall's line, or, nearer a
//!   quarter turn where they meet far off or never, between the two (`turns`, PF3822). A
//!   bend between walls ([`Cap::Walls`], PF3371) keeps the pin's band only where the
//!   vertex's move to the walls' meeting stays under the zone. One exception (PF7330): near a
//!   half turn a tip `e` short of the axis has its walls' lines meet `e / cos(theta / 2)`
//!   from it, too far for that vertex, though the tip itself moves by no more than `e`. Between
//!   two straight legs, the tip between two lines, it stands at the foot of its places on the
//!   axis instead ([`turns_apart`]): the walls keep their surfaces, the edges to the tip record
//!   how far off them they run, and the slivers along the turn and the legs are recorded on the
//!   body. At a half turn, where the legs' lines never part, it is refused.
//!   It must lie between lines of the outer loop, where an arc's circle touches the axis
//!   (an outer arc or circle touching it inside itself is split there first: the pin's horn
//!   bend, [`Wall::Split`], each part's wall a horn torus closing to the touch), or at the
//!   end of an arc that reaches farthest towards the axis there (its wall's pole: a sphere
//!   for an arc centred on the axis, the pin's half disc turned about its diameter, #24082;
//!   the apex of a spindle torus where the circle crosses the axis there, PF6370).
//!   Other arcs and holes must keep `near` off the axis.
//! - **Refused.** An arc piece the profile passes through the axis of by more than `near`,
//!   or touches other than as above, or whose axis an arc's circle passes by more than the
//!   zone at a vertex turning in place (where the profile passes it too, its lens past the
//!   axis turns back through the rest; where only the circle does, away from the arc, the
//!   spindle wall's pole is not the vertex; PF3346), or where a turning vertex's reach over
//!   its turn passes the capture distance (`turns`) ([`Refusal::TightArc`]); a line piece too short for
//!   its two mitres ([`Refusal::MitresMeet`]); an arc of a whole turn or more on a path that
//!   is not that one turn ([`Refusal::ArcTurn`]); a closed path that brings the profile back
//!   turned ([`Refusal::ClosedTurned`], a twist law's case); a frame not at the path's start
//!   along its tangent ([`Refusal::Placement`], but for an open chain tilted at the start:
//!   kc-make6 along lines, kc-make7 along arc pieces, each arc's walls the revolutions of the
//!   segments' exact forms, and round closed paths; kc-make8 its plane holding the tangent,
//!   along arc pieces, its ends allowed to move along the carried plane); a
//!   tilted chain a piece carries across its carried plane both ways, its walls folding, or
//!   through an arc's axis ([`Refusal::Law`] crossing); a piece that sweeps a
//!   profile vertex along an edge not provably longer than the resolution
//!   ([`Refusal::ShortPiece`], certified by `rail_length`: a line about the resolution long,
//!   or an arc turning a vertex that far).
//!
//! The swept body meeting itself across pieces that are not neighbours (a path that comes back
//! near itself) is not seen while the walls are made. For a region square to a path with a corner
//! or a closed one, the finished walls are asked (module `crossing`, issue 638); for an oblique
//! plain profile `along` checks it (PF2805, module `clear`), and for a smooth open path `ends`
//! does (PF4127). A chain's sheet and a framed chain's stay unchecked, as in the pin, but for an
//! arc that carries a leaning chain back: its walls are asked against those of the pieces beside it
//! ([`crossing::turned_back`]).

pub(super) mod crossing;
mod in_place;
mod past_axis;

use core::f64::consts::{PI, SQRT_2, TAU};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Removal, Removed, Warning, WarningKind};
use scx_brep::{Document, EdgeId, EdgeUse, Entity, FaceId, LoopRecord, ShellId, UseGeom, VertexId};
use scx_curve::arcs::Arcs;
use scx_curve::nurbs_form::FormMap;
use scx_curve::{AngleAxis, AngleLine2, Circle, Curve, Curve2, Ellipse, Line2};
use scx_num::cert::{Basis, Recorded};
use scx_num::certified::{Bounded, UNDERFLOW_ROOT, Verdict, gamma};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::tol::{zone_for_size, zone_reach_3d};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{LoopId, Polycurve, Region, Segment, SegmentRef};
use scx_surface::{
    Cone, Cylinder, Plane, Procedural, ProceduralError, Revolution, Sphere, Surface, SurfaceError,
    Torus,
};

use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::extrude::{
    Place as ExtrudePlace, extrude_into, general_reach, given, joins_in_loop, loops_of,
    one_curve_kinds, piece_nurbs, ruled_loop, ruled_net, runs_of, segment_nurbs,
};
use crate::face_nurbs::face_surface;
use crate::flat_side::{flattened, level, lies_flat, sizes, square_to};
use crate::frames::{Corner, FrameError, G1_TANGENTS, Path, Piece, Rotation, Station, Stop};
use crate::revolve::Wall;
use crate::screw::arc_nurbs;

/// Merged vertices by (section, outer-loop vertex): the place and its accuracy (mm) when
/// past the zone or [`Moved`], what its turning in place collapses (PF3345, [`collapsed`]), and
/// where it moved (`None` where its places are one point).
type Turns = BTreeMap<
    (usize, usize),
    (
        Point3,
        Option<f64>,
        Option<Removed>,
        Option<in_place::Moved>,
    ),
>;

/// By `(piece, outer-loop vertex)`: the arc pieces of a turning run whose place there is short
/// of the axis by less than the zone, between two arcs, where the exact ring tori's reach over
/// the turn passes the capture distance (`turns`): their walls at the vertex snap to the horn
/// torus, the sliver between left out (PF3346, the 12-12 sub-resolution ruling).
type Snaps = BTreeSet<(usize, usize)>;

/// The faces of a [`sweep`](crate::sweep), by role.
#[derive(Debug, Clone, PartialEq)]
pub struct SweepFaces {
    /// Every face of the cap at the path's start, its front facing back along the path;
    /// empty for a closed path, and where the path comes back over its start and the cap lies
    /// inside the body (issue 638). One face, except where the sweep is several solids (a lone
    /// bend the profile reaches past, swept by its two sides, module `bent`: each side's cap)
    /// or a union splits the cap (PF3238).
    pub start: Vec<FaceId>,
    /// Every face of the cap at the path's end, its front facing on along it, as `start`;
    /// empty for a closed path, and where the path ends inside the body.
    pub end: Vec<FaceId>,
    /// The walls, `[piece][loop][segment]`: each path piece's in order (the pieces of a run
    /// of collinear lines all name the run's one wall); loop 0 is the
    /// profile's outer loop and loop `1 + k` hole `k`, each segment at its index as given to
    /// [`Region::new`], whichever way the region turned the loop. A sweep with a twist or
    /// an end scale, rails or a helix piece has one entry for the whole path: each wall runs
    /// its length, and pieces that surely run on as one curve all name their one wall (PF7381).
    /// A segment
    /// lying on an arc piece's axis sweeps no face there: [`Wall::OnAxis`]. An arc or circle
    /// of the outer loop touching an arc piece's axis inside itself is split at the touch
    /// along every piece: [`Wall::Split`] (a circle's `before` part from the touch, a third
    /// of a turn on in its sense). Where another piece of the path runs through a wall and
    /// parts it, it names every face left of it, [`Wall::Split`] for two and [`Wall::Pieces`]
    /// for more (issue 638).
    pub walls: Vec<Vec<Vec<Wall>>>,
    /// The faces made at corners that are no piece's wall and no cap, by corner (PF1706): what
    /// is left of a cornered sweep's leads past a corner next to an arc piece and its faces on
    /// the corner's mitre plane ([`CornerFaces`]). Empty where every face is a wall or a cap
    /// (no corner next to an arc piece, or the runs meeting there leave nothing).
    pub corners: Vec<CornerFaces>,
    /// `Some(Basis::Sampled { owed: Owed::PathSkin })` for the skinned walls of a sweep by
    /// rails or along a helix (module `skin`): nothing bounds the skin between the stations.
    /// `None` where the walls carry the law exactly.
    pub basis: Option<Basis>,
    /// What the sweep says of its result, each feature it left out as thinner than the
    /// resolution named by a [`WarningKind::FeatureRemoved`], its area and bound on the
    /// body's [`Brep::removed`](scx_brep::Brep::removed): a profile vertex turned in place on
    /// an arc piece's axis collapses what the profile holds within the band about the axis
    /// (its strip past it, or its crease short of it; [`Removal::Collapsed`] on the vertex,
    /// PF3345); a wall turning in place at a half turn, short of the axis by less than the
    /// zone, snapped to the horn torus (its sliver over the bend, [`Removal::Collapsed`]
    /// on the face beside it, PF3346). Empty where nothing is left out. A caller holding the
    /// result as an [`Outcome`](scx_brep::op::Outcome) reads them, with the body's Sampled
    /// records, from [`Outcome::warnings`](scx_brep::op::Outcome::warnings) ([`crate::Record`],
    /// PF3350).
    pub warnings: Vec<Warning>,
}

/// The faces a sweep makes at one corner that are no piece's wall and no cap
/// ([`SweepFaces::corners`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CornerFaces {
    /// The corner, by the path piece leaving it: the corner at that piece's start (0 for a
    /// closed path's closing corner).
    pub piece: usize,
    /// What the runs' leads past the corner leave of each segment's walls, `[loop][segment]`
    /// as [`SweepFaces::walls`] (shorter where the last segments leave nothing): the faces it
    /// sweeps over the leads that are no piece's wall, empty where the cuts and the union take
    /// them or they run on into the piece's own wall.
    pub leads: Vec<Vec<Vec<FaceId>>>,
    /// The faces on the corner's mitre plane: what the runs' cuts leave of a solid's sections
    /// there (where the runs' sections differ), or the faces filling the gap where an open
    /// chain's runs part.
    pub mitre: Vec<FaceId>,
}

/// The plain sweep ([`sweep`](crate::sweep) with [`Shape::PLAIN`](crate::Shape::PLAIN)):
/// `profile`, placed in `frame`'s `x, y` plane, along `path` with no law: the profile
/// carried by the path's rotation-minimising frame, mitred at corners. `frame`'s origin is
/// the path's start and its z axis the start's tangent.
///
/// # Errors
///
/// - [`Refusal::Resolution`] when the profile was built at a resolution other than `doc`'s.
/// - [`Refusal::Placement`] when `frame` is not at the path's start along its tangent.
/// - [`Refusal::TightArc`], [`Refusal::MitresMeet`], [`Refusal::ArcTurn`] and
///   [`Refusal::ClosedTurned`] when the swept profile would meet itself or its ends not
///   meet, at the first piece that does; [`Refusal::ShortPiece`] for a piece whose edge
///   along the path is not provably longer than the resolution; [`Refusal::Path`] for a
///   closed path that doubles back where it closes.
/// - [`Unsupported::HelixPiece`], [`Unsupported::CornerOnArc`], [`Unsupported::Segment`] for
///   a profile segment of a kind with no exact NURBS form, and [`Unsupported::SpindleTorus`]
///   for a profile arc whose circle crosses an arc piece's axis outside it in a section that
///   is not rigid (elsewhere it is swept as its exact revolution, a pole where it ends on
///   the axis).
/// - [`Unsupported::Profile`] ([`scx_planar::PlanarError::Pinched`]) for a region with a
///   pinch (`Region::with_pinches`) along any path but one straight line ([`straight`]).
/// - A [`Defect`] when the body does not finish, or [`MakeError::Full`].
pub(crate) fn build(
    profile: &Region,
    joins: &[Vec<bool>],
    frame: &Frame,
    path: &Path,
    doc: Document,
) -> Result<Made<SweepFaces>, MakeError> {
    built(Profile::Region(profile), joins, frame, path, doc)
}

/// The walls alone of the plain sweep of the chain `profile` ([`sweep_open`](crate::sweep_open)),
/// as one sheet with no caps, as [`build`] builds a region's: an open chain's two end vertices
/// each sweep an edge along every piece, the sheet's free boundary with the profile at the
/// path's two ends.
///
/// # Errors
///
/// As [`build`]; and [`Refusal::TightArc`] where an arc piece's axis comes within the chain's
/// corner band (a chain does not turn in place on the axis, as a region's outer loop does).
pub(crate) fn build_open(
    profile: &Polycurve,
    joins: &[Vec<bool>],
    frame: &Frame,
    path: &Path,
    doc: Document,
) -> Result<Made<SweepFaces>, MakeError> {
    built(Profile::Chain(profile), joins, frame, path, doc)
}

/// What a sweep carries: a region's loops, capped on an open path, or a chain's walls alone.
#[derive(Clone, Copy)]
pub(super) enum Profile<'a> {
    Region(&'a Region),
    Chain(&'a Polycurve),
}

impl<'a> Profile<'a> {
    /// The resolution the profile was built at.
    pub(super) fn resolution(self) -> Resolution {
        match self {
            Profile::Region(r) => r.resolution(),
            Profile::Chain(c) => c.resolution(),
        }
    }

    /// Its loops' segments in the stored order, each with whether the region turned it and
    /// its id: a region's outer loop then its holes; a chain's one run as the outer loop.
    pub(super) fn loops(self) -> Vec<(&'a [Segment], bool, LoopId)> {
        match self {
            Profile::Region(r) => loops_of(r)
                .map(|(l, turned, id)| (l.segments(), turned, id))
                .collect(),
            Profile::Chain(c) => vec![(c.segments(), false, LoopId::Outer)],
        }
    }

    /// `joins` as given ([`sweep_joined`](crate::sweep_joined): `joins[l][i]` by loop, segment
    /// `i` as given to `Region::new`, or along the chain) in the stored order of each loop
    /// ([`Self::loops`]), the joint at stored segment `i` its start: a turned loop's read the
    /// other way ([`joins_in_loop`]). An open chain's first segment joins nothing.
    pub(super) fn stored_joins(self, joins: &[Vec<bool>]) -> Vec<Vec<bool>> {
        let open = self.open();
        self.loops()
            .iter()
            .enumerate()
            .map(|(l, (segments, turned, _))| {
                let given = joins.get(l).map_or(&[][..], Vec::as_slice);
                let mut stored = joins_in_loop(given, *turned, segments.len());
                if let (true, Some(first)) = (open, stored.first_mut()) {
                    *first = false;
                }
                stored
            })
            .collect()
    }

    /// Whether `joins` (as given) asks for a run the sweep joins: a joint where both segments
    /// are free-form of one degree ([`one_curve_kinds`]), before any split at an axis touch.
    pub(super) fn has_run(self, joins: &[Vec<bool>]) -> bool {
        self.stored_joins(joins)
            .iter()
            .zip(self.loops())
            .any(|(asked, (segments, ..))| {
                let n = segments.len();
                n > 1
                    && (0..n).any(|i| {
                        asked.get(i).copied().unwrap_or(false)
                            && segments
                                .get((i + n - 1) % n)
                                .zip(segments.get(i))
                                .is_some_and(|(b, h)| one_curve_kinds(b, h))
                    })
            })
    }

    /// Whether the profile is an open chain: its one run has two free ends.
    pub(super) fn open(self) -> bool {
        matches!(self, Profile::Chain(c) if !c.closed())
    }

    /// The outer loop's (a chain's own) segments, which bound the profile's reach.
    pub(super) fn outer(self) -> &'a [Segment] {
        match self {
            Profile::Region(r) => r.outer().segments(),
            Profile::Chain(c) => c.segments(),
        }
    }

    /// Its vertices: each loop's segments' starts, and an open chain's last end.
    pub(super) fn vertices(self) -> Vec<Point2> {
        let mut out: Vec<Point2> = self
            .loops()
            .iter()
            .flat_map(|(segments, ..)| segments.iter().map(Segment::start))
            .collect();
        if self.open()
            && let Some(last) = self.outer().last()
        {
            out.push(last.end());
        }
        out
    }
}

/// [`build`] or [`build_open`] of `profile`, `joins` as given
/// ([`sweep_joined`](crate::sweep_joined)).
pub(super) fn built(
    profile: Profile<'_>,
    joins: &[Vec<bool>],
    frame: &Frame,
    path: &Path,
    doc: Document,
) -> Result<Made<SweepFaces>, MakeError> {
    let joined = Joined::of(path, doc);
    let plan = Plan::new(
        profile,
        joins,
        frame,
        joined.path.as_ref().unwrap_or(path),
        doc,
    )
    .map_err(|e| joined.named(e))?;
    // A region tilted from the path that the path carries against its plane's normal
    // (PF3080: a profile whose plane holds the path's direction, carried round a closed path
    // the other way): its walls would face in. The same region mirrored across its plane's
    // y axis, in the plane with x and z reversed, is the same point set, carried with its
    // normal, so it is swept instead (decided once: the mirrored plan crosses with it).
    // perf: the first plan is read only for its sign, its surfaces built for nothing.
    if let (Profile::Region(region), true) = (profile, plan.oblique && plan.crossing < 0.0) {
        let mirror = super::placed::mirrored(region, doc.resolution(), |at| {
            MakeError::Unsupported(Unsupported::Segment(at))
        })
        .map_err(|e| crate::pieces::error_of_held(e, region))?;
        let back = super::placed::turned_over(frame)?;
        // the mirror is built from the loops as stored: the joins go with them, and what it
        // answers comes back to the pieces as given
        let stored = profile.stored_joins(joins);
        let mut made = built(Profile::Region(&mirror), &stored, &back, path, doc)
            .map_err(|e| crate::pieces::error_as_held(e, &mirror, region))?;
        crate::pieces::sweep_as_held(&mirror, region, &mut made.faces);
        return Ok(made);
    }
    // A pinched region (`Region::with_pinches`, PF1656) along one straight line is the pin's
    // linear sweep (`ops::sweep::sweep_placed`'s `path_as_line` route, `create_linear_sweep`):
    // the extrusion of the region along the frame's z (the start's tangent, `Plan::new`
    // checked), whose pinch uprights carry every wall through the pinch. Along any other path
    // it is refused by name.
    if let Profile::Region(region) = profile
        && !region.pinches().is_empty()
    {
        let Some([from, to]) = straight(path, doc) else {
            region.unpinched()?;
            return Err(MakeError::Defect(Defect::Interval));
        };
        let mut asm = Assembly::new(&doc)?;
        let made = extrude_into(
            &mut asm,
            region,
            joins,
            crate::extrude::Arcs::AsGiven,
            &ExtrudePlace::of(frame),
            [0.0, from.distance(to)],
            true,
        )?;
        let walls = made
            .walls
            .iter()
            .map(|l| l.iter().map(|&f| Wall::Face(f)).collect())
            .collect();
        return Ok(Made {
            body: asm.finish()?,
            faces: SweepFaces {
                start: vec![made.start],
                end: vec![made.end],
                walls: joined.spread(vec![walls]),
                corners: Vec::new(),
                basis: None,
                warnings: Vec::new(),
            },
        });
    }
    let asm = match profile {
        Profile::Region(_) => Assembly::new(&doc)?,
        Profile::Chain(_) => Assembly::one_sheet(&doc)?,
    };
    let mut build = Build::new(&plan, asm);
    let walls = joined.spread(build.walls()?);
    let (start, end) = if plan.closed || matches!(profile, Profile::Chain(_)) {
        (Vec::new(), Vec::new())
    } else {
        (vec![build.cap(false)?], vec![build.cap(true)?])
    };
    let warnings = core::mem::take(&mut build.warnings);
    Ok(Made {
        body: build.asm.finish()?,
        faces: SweepFaces {
            start,
            end,
            walls,
            corners: Vec::new(),
            basis: None,
            warnings,
        },
    })
}

/// The ends of `path` when it is one straight line: one line piece, or line pieces that
/// [`Joined`] joins into one (the pin's `path_as_line`, which `sweep_placed` sweeps as the
/// linear sweep); `None` for any other path.
pub(super) fn straight(path: &Path, doc: Document) -> Option<[Point3; 2]> {
    let joined = Joined::of(path, doc);
    let p = joined.path.as_ref().unwrap_or(path);
    let mut pieces = p.joints().map(|(piece, _, _)| *piece);
    match (pieces.next(), pieces.next()) {
        (Some(Piece::Line { from, to }), None) if !p.is_closed(doc.resolution()) => {
            Some([from, to])
        }
        _ => None,
    }
}

/// A path with each run of consecutive line pieces that lie on one line joined into that one
/// line (the pin's `join_collinear_path_lines`, #24492 and #24563): the walls swept along a
/// run are then one face each, not one per piece with an edge between faces on one surface,
/// and a short piece inside a run is no edge of its own (it was [`Refusal::ShortPiece`],
/// where the pin builds).
///
/// A run ([`collinear_run`]) is two or more line pieces with no corner between them, each
/// starting within the resolution of where the last ended, every joint within the
/// resolution of the line through the run's ends with the run going one way
/// ([`joints_on_line`]), every piece running along that line ([`legs_along_line`]) with its
/// tangent the line's to the frames' G1 rule ([`tangents_kept`], stricter than the pin), so
/// the profile is placed along the joined line as it was along the pieces. The joined path
/// is the given one to the resolution. A run is not joined across a closed path's seam.
struct Joined {
    /// The joined path; `None` when nothing joins.
    path: Option<Path>,
    /// By given piece, its piece of the joined path.
    of: Vec<usize>,
    /// By joined piece, the first given piece it stands for.
    first: Vec<usize>,
}

impl Joined {
    fn of(path: &Path, doc: Document) -> Self {
        let zone = doc.resolution().zone().mm();
        let joints: Vec<(Piece, Option<Corner>)> =
            path.joints().map(|(p, _, c)| (*p, c.copied())).collect();
        let straight: Vec<Straight> = joints
            .iter()
            .map(|(p, c)| Straight {
                ends: match *p {
                    Piece::Line { from, to } => Some((from, to)),
                    Piece::Arc { .. } | Piece::Helix { .. } => None,
                },
                after_corner: c.is_some(),
            })
            .collect();
        let mut pieces = Vec::with_capacity(joints.len());
        let mut of = Vec::with_capacity(joints.len());
        let mut first = Vec::with_capacity(joints.len());
        let mut i = 0;
        while let Some(&(piece, _)) = joints.get(i) {
            first.push(i);
            // a run starts at a line piece (collinear_run reads only lines)
            let end = if let Some((end, from, to)) = collinear_run(&straight, i, zone) {
                pieces.push(Piece::Line { from, to });
                end
            } else {
                pieces.push(piece);
                i + 1
            };
            of.extend(core::iter::repeat_n(pieces.len() - 1, end - i));
            i = end;
        }
        let unjoined = || Self {
            path: None,
            of: (0..joints.len()).collect(),
            first: (0..joints.len()).collect(),
        };
        if pieces.len() == joints.len() {
            return unjoined();
        }
        // The joined path keeps the given one's corners and closure: its lines' tangents are
        // each run's pieces' to the G1 rule, so a joint the frames read smooth stays smooth.
        // Where rounding takes one past the rule, the path is swept as given.
        let res = doc.resolution();
        match path.alike(&pieces, res) {
            Ok(p)
                if p.corners().count() == path.corners().count()
                    && p.is_closed(res) == path.is_closed(res) =>
            {
                Self {
                    path: Some(p),
                    of,
                    first,
                }
            }
            Ok(_) | Err(_) => unjoined(),
        }
    }

    /// `e` with the joined path's piece it names read as the first given piece it stands for.
    fn named(&self, e: MakeError) -> MakeError {
        let given = |piece: usize| self.first.get(piece).copied().unwrap_or(piece);
        // the corners and the length are the given path's
        e.renumbered(given, |corner| corner, |fraction| fraction)
    }

    /// The walls by joined piece, by given piece: each piece of a run names the run's walls.
    fn spread(&self, walls: Vec<Vec<Vec<Wall>>>) -> Vec<Vec<Vec<Wall>>> {
        if self.path.is_none() {
            return walls;
        }
        self.of
            .iter()
            .filter_map(|&j| walls.get(j).cloned())
            .collect()
    }
}

/// A path piece as [`collinear_run`] reads it.
#[derive(Debug, Clone, Copy)]
struct Straight {
    /// Its ends, for a line piece.
    ends: Option<(Point3, Point3)>,
    /// Whether a corner comes before it.
    after_corner: bool,
}

/// The run of line pieces starting at `i` that lies on one line, given each piece's ends
/// (`None` for a piece that is not a line) and the corners: no corner inside the run, each next piece starting
/// within `zone` of where the run ends, every joint (where a piece ends and where the next
/// starts) within `zone` of the line through the run's ends with the run going one way
/// ([`joints_on_line`]), and every piece running along that line ([`legs_along_line`]). The
/// polyline is then that line to `zone`: the distance to a line is convex along each
/// straight piece, so it is largest at the pieces' ends. `Some((end, start, last))` for a run
/// of two pieces or more (the pieces `i..end`, from `start` to `last`); `None` for a run of
/// one. The pin's `collinear_run`, for a path (`legs_along`).
fn collinear_run(straight: &[Straight], i: usize, zone: f64) -> Option<(usize, Point3, Point3)> {
    let (start, mut last) = straight.get(i)?.ends?;
    let mut end = i + 1;
    let mut joints = Vec::new();
    let mut legs = vec![(start, last)];
    while let Some(&Straight {
        ends: Some((next_start, next_end)),
        after_corner: false,
    }) = straight.get(end)
    {
        let mut trial = joints.clone();
        trial.push(last);
        trial.push(next_start);
        let mut trial_legs = legs.clone();
        trial_legs.push((next_start, next_end));
        if next_start.distance(last) > zone
            || !joints_on_line(start, next_end, &trial, zone)
            || !legs_along_line(start, next_end, &trial_legs, zone)
            || !tangents_kept(start, next_end, &trial_legs)
        {
            break;
        }
        joints = trial;
        legs = trial_legs;
        last = next_end;
        end += 1;
    }
    (end > i + 1).then_some((end, start, last))
}

/// Whether the line from `start` to `end` passes within `zone` of every point of `joints`,
/// each lying strictly between the two ends along it: the polyline through them is that line
/// to `zone`, running one way (the pin's `joints_on_line`).
fn joints_on_line(start: Point3, end: Point3, joints: &[Point3], zone: f64) -> bool {
    let d = end - start;
    let len2 = d.dot(d);
    if !(len2.is_finite() && len2 > 0.0) {
        return false;
    }
    joints.iter().all(|&j| {
        let along = (j - start).dot(d);
        let off = (j - start) - d * (along / len2);
        along > 0.0 && along < len2 && off.length() <= zone
    })
}

/// Whether every leg `(p, q)` of `legs` has the unit tangent of the line from `start` to
/// `end` to the frames' G1 rule ([`G1_TANGENTS`]): the joined line leaves and arrives as its
/// pieces did, so the profile's placement at the path's start and every corner stay as they
/// were. Stricter than the pin, which joins legs turning up to `zone` over the run's length:
/// there the frames see a corner, and a corner is kept.
fn tangents_kept(start: Point3, end: Point3, legs: &[(Point3, Point3)]) -> bool {
    let Some(d) = (end - start).normalized() else {
        return false;
    };
    legs.iter().all(|&(p, q)| {
        (q - p)
            .normalized()
            .is_some_and(|t| (t.as_vec() - d.as_vec()).length() <= G1_TANGENTS)
    })
}

/// Whether every leg `(p, q)` of `legs` runs along the line from `start` to `end`: the leg's
/// direction, carried the line's length, stays within `zone` of the line's,
/// `|(q - p) x (end - start)| <= zone |q - p|` (the line's length times the sine of the angle
/// between them). A short leg whose ends lie within `zone` of the line can still run across
/// it; a sweep along the joined line would then turn its profile by that angle less (the
/// pin's `legs_along_line`).
fn legs_along_line(start: Point3, end: Point3, legs: &[(Point3, Point3)], zone: f64) -> bool {
    let d = end - start;
    legs.iter().all(|&(p, q)| {
        let leg = q - p;
        let across = leg.cross(d).length();
        across.is_finite() && across <= zone * leg.length()
    })
}

/// Where a section puts the profile: `(x, y)` at `at + x ex + y ey`. A station's is a
/// rotation of the frame's axes (`rigid`); a mitre's is stretched along the turn.
#[derive(Debug, Clone, Copy)]
struct Place {
    at: Point3,
    ex: Vec3,
    ey: Vec3,
    rigid: bool,
}

impl Place {
    fn station(s: &Station, x: Vec3, y: Vec3) -> Self {
        Self {
            at: s.at,
            ex: s.turn.apply(x),
            ey: s.turn.apply(y),
            rigid: true,
        }
    }

    /// The mitre at `at` of the profile turned by `half` into the bisecting plane, then
    /// stretched by `stretch` along the unit `d`, the turn's direction in that plane.
    fn mitre(at: Point3, half: &Rotation, d: Vec3, stretch: f64, x: Vec3, y: Vec3) -> Self {
        let s = |v: Vec3| v + d * (v.dot(d) * (stretch - 1.0));
        Self {
            at,
            ex: s(half.apply(x)),
            ey: s(half.apply(y)),
            rigid: false,
        }
    }

    /// The place `from` moved along the unit `t` onto the plane through `at` square to `n`:
    /// each profile point's image there, an affine map of the profile (not rigid).
    fn onto(from: &Self, t: Vec3, at: Point3, n: Vec3) -> Self {
        let tn = t.dot(n);
        let along = |v: Vec3| v - t * (v.dot(n) / tn);
        Self {
            at: from.at + t * ((at - from.at).dot(n) / tn),
            ex: along(from.ex),
            ey: along(from.ey),
            rigid: false,
        }
    }

    fn point(&self, q: Point2) -> Point3 {
        self.at + (self.ex * q.x + self.ey * q.y)
    }

    fn dir(&self, (x, y): (f64, f64)) -> Vec3 {
        self.ex * x + self.ey * y
    }

    /// The profile coordinates of a direction `v`, for a rigid place.
    fn coords(&self, v: Vec3) -> (f64, f64) {
        (v.dot(self.ex), v.dot(self.ey))
    }
}

/// A path piece as the sweep builds it.
#[derive(Debug, Clone, Copy)]
pub(super) enum Run {
    Line,
    /// About the unit `axis` through `foot`, the radial direction `u` at the start, of
    /// `radius`, over `angle` (a whole turn exactly for a closed path of this one piece).
    Arc {
        foot: Point3,
        axis: Vec3,
        u: Vec3,
        angle: f64,
    },
}

/// A profile loop as stored, with whether the region turned it and its id. An outer-loop
/// arc or circle touching an arc piece's axis inside itself is stored as two arcs split at
/// the touch ([`split_touches`]); `parts` maps each stored segment to the stored segment it
/// was and which part of it, of the `given` stored before splitting.
///
/// A run of segments joined into one wall ([`join_runs`], PF2611) is stored as one item: its
/// first segment in `segments` (the item's start), its joined B-spline in the profile's plane
/// in `curves`, its end in `ends` and the stored segments it stands for in `members`.
struct Lp {
    segments: Vec<Segment>,
    turned: bool,
    id: LoopId,
    given: usize,
    parts: Vec<(usize, Part)>,
    /// By item: the run's one B-spline (`z = 0` in the profile's coordinates); `None` for a
    /// segment of its own.
    curves: Vec<Option<NurbsCurve<3>>>,
    /// By item: where it ends.
    ends: Vec<Point2>,
    /// By item: the segments stored before splitting it stands for (one, but a run's).
    members: Vec<Vec<usize>>,
    /// By item: whether it goes on as one wall from the item before it ([`mark_joins`]):
    /// the joint at its start is inside a run, no vertex.
    joined: Vec<bool>,
    /// By item: the one circle an arc's walls, rims and caps are all made from, over the
    /// interval kept of it (PF6370); read once, after the last change to the segments.
    circles: Vec<Option<Arc2>>,
}

/// Which part of a stored segment a segment is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Part {
    Whole,
    /// The part from the stored segment's start to the touch.
    First,
    /// The part from the touch to its end.
    Second,
}

impl Lp {
    fn at(&self, i: usize) -> SegmentRef {
        let (j, _) = self.parts.get(i).copied().unwrap_or((i, Part::Whole));
        given(self.id, self.turned, self.given, j)
    }

    /// Item `i`'s joined B-spline, if it is a run.
    fn form(&self, i: usize) -> Option<&NurbsCurve<3>> {
        self.curves.get(i).and_then(Option::as_ref)
    }

    /// Item `i`'s circle, if it is an arc or a circle.
    fn circle(&self, i: usize) -> Option<&Arc2> {
        self.circles.get(i).and_then(Option::as_ref)
    }
}

/// The sweep decided before anything is built: every section and every wall's surface.
struct Plan {
    loops: Vec<Lp>,
    runs: Vec<Run>,
    /// The section at each joint, the first piece's start first: one per piece and the end
    /// for an open path, one per piece for a closed one.
    sections: Vec<Place>,
    /// The surface of each wall, `[piece][loop][segment]` in the stored order; none for a
    /// segment on an arc piece's axis, which sweeps no face.
    surfaces: Vec<Vec<Vec<Option<Surface>>>>,
    /// By piece: the outer loop's vertices (by stored segment start) on the arc piece's
    /// axis; empty for a line piece and an arc the profile keeps off its axis.
    on_axis: Vec<Vec<bool>>,
    /// By `(section, vertex)`, where a run of arc pieces keeping an outer vertex on their
    /// axes starts: the one vertex it is across them, and its accuracy beyond the
    /// resolution (`turns`); and by a mitred bend's first section, a vertex past its axis or on
    /// it, on the plane that halves the turn, with how far a segment's point on the axis made
    /// one with it stands off.
    turns: Turns,
    /// By `(piece, loop, segment)`: a wall snapped to the horn torus (`Snaps`), the sliver it
    /// leaves out.
    removed: BTreeMap<(usize, usize, usize), Removed>,
    /// By `(section, loop, segment)`: the horn torus a wall on it (`removed`) stands on, whose
    /// circle in the section is the rim (PF3569), and how far that stands off the profile's
    /// circle at most (`horn_sliver`), recorded as the rim edge's accuracy (PF3526).
    rim_gaps: BTreeMap<(usize, usize, usize), (f64, Surface)>,
    /// By piece: a bend whose legs are mitred past its axis ([`past_axis`]).
    mitres: Vec<Option<past_axis::Mitre>>,
    /// Whether the section is tilted from the path (an open chain, kc-make6 and kc-make7): its
    /// arcs' walls and rims on line pieces are their exact rational forms ([`oblique_wall`]),
    /// every wall on an arc piece the revolution of the segment's form ([`nurbs_rim`]).
    oblique: bool,
    /// For an oblique section, the sign (`1` or `-1`) of the rate at which every piece carries
    /// it across its carried plane, against the plane's normal (`along::one_way`); `0` for a
    /// section square to the path.
    crossing: f64,
    /// The start's and the end's tangent.
    tangents: [Vec3; 2],
    closed: bool,
    /// Whether the one loop is an open chain ([`build_open`]): its last vertex is its last
    /// segment's end.
    open: bool,
}

/// The unit bisector of `a` and `b`.
/// The room a line piece of `length` along the unit `t` leaves between its mitres, the
/// profile's `outer` loop placed rigidly by `place` at its start: its length less how far
/// the section reaches along the difference of its mitre planes' normals `[into, out of]`
/// it (each slanted to meet `t` at one; `None` no corner there). At most the zone, the two
/// mitres meet inside the section ([`Refusal::MitresMeet`]).
///
/// A point `w` off the piece's start reaches a mitre plane of normal `m` through the
/// piece's end at `s = length - w . m / (t . m)` along the line, so the room is the least
/// travel between the two sections. With no corner, a square section is the plane square
/// to the line (`m = t`); an `oblique` one (PF3579) is the station's own carried plane,
/// where each point starts or ends as it lies (`s` its own end, a zero slant): a chain
/// lying along the line further than the piece is long is carried back past the mitre,
/// and its walls fold.
fn line_room(
    length: f64,
    (place, oblique): (&Place, bool),
    t: Vec3,
    [into, out]: [Option<Vec3>; 2],
    outer: &[Segment],
    zone: f64,
) -> f64 {
    let flat = if oblique { Vec3::splat(0.0) } else { t };
    let slant = |m: Option<Vec3>| m.map_or(flat, |m| m * (1.0 / t.dot(m)));
    length - reach(outer, place.coords(slant(out) - slant(into)), zone)
}

/// For each piece of `path`, whether it is a line whose two mitres meet inside the section
/// of `profile` (the outer loop placed by `plane`, as the plain sweep carries it), the test
/// [`build`] refuses by ([`Refusal::MitresMeet`]); a closed path's closing corner counts
/// where it has one (the walls' G1 rule). Lines joined with no corner are one line, their
/// mitres its two ends' (a closed path started mid-line: its split is no corner). Decided
/// before anything is swept, for the routes that cut such a path at its corners and unite
/// the runs (module `cornered`, PF3073).
///
/// # Errors
///
/// A [`Defect`] when a station does not place or a corner has no bisector.
pub(super) fn mitres_meet(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    zone: f64,
) -> Result<Vec<bool>, MakeError> {
    mitres_meet_at(profile, plane, path, zone, &joint_stations(path)?)
}

/// The stations of `path` at each piece's start and at its end, in order: what
/// [`mitres_meet_at`] reads, made once where another test reads them too.
///
/// # Errors
///
/// A [`Defect`] when a station does not place.
pub(super) fn joint_stations(path: &Path) -> Result<Vec<Station>, MakeError> {
    let mut stops: Vec<Stop> = path.joints().map(|j| Stop::At(j.1)).collect();
    stops.push(Stop::At(1.0));
    crate::frames::frames(path, &stops).map_err(|e| MakeError::Defect(Defect::Station(e)))
}

/// [`mitres_meet`] on `stations`, the path's [`joint_stations`].
///
/// # Errors
///
/// A [`Defect`] when a station is missing or a corner has no bisector.
pub(super) fn mitres_meet_at(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    zone: f64,
    stations: &[Station],
) -> Result<Vec<bool>, MakeError> {
    let joints = path_joints(path);
    let n = joints.len();
    let closed = path.is_closed(profile.resolution());
    let (t_start, t_end) = (
        station_at(stations, 0)?.tangent.as_vec(),
        station_at(stations, n)?.tangent.as_vec(),
    );
    let closing = if closed && (t_end - t_start).length() > G1_TANGENTS {
        Some(bisector(t_end, t_start)?)
    } else {
        None
    };
    let normals = corner_normals(&joints, closing)?;
    let (x, y) = (plane.x().as_vec(), plane.y().as_vec());
    let outer = profile.outer().segments();
    let line = |k: usize| match joints.get(k) {
        Some((Piece::Line { from, to }, ..)) => Some(from.distance(*to)),
        _ => None,
    };
    // joint `k` (piece `k`'s start) joins two lines with no corner: one straight line goes on
    // through it, as a closed path started mid-line does through its start (sweep-review-3
    // F2): a split is not a joint, its square end no end of the line
    let straight_through = |k: usize| {
        (k > 0 || closed)
            && normals.get(k).copied().flatten().is_none()
            && line(k).is_some()
            && line((k + n - 1) % n).is_some()
    };
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let Some(mut length) = line(i) else {
            out.push(false);
            continue;
        };
        // the whole straight line piece `i` is part of: back to its first piece, on to its last
        let (mut first, mut last) = (i, i);
        let mut steps = 1;
        while steps < n && straight_through(first) {
            first = (first + n - 1) % n;
            length += line(first).unwrap_or(0.0);
            steps += 1;
        }
        while steps < n && straight_through((last + 1) % n) {
            last = (last + 1) % n;
            length += line(last).unwrap_or(0.0);
            steps += 1;
        }
        let s = station_at(stations, i)?;
        let into = normals.get(first).copied().flatten();
        let out_of = if last + 1 == n {
            closing
        } else {
            normals.get(last + 1).copied().flatten()
        };
        let room = line_room(
            length,
            (&Place::station(&s, x, y), false),
            s.tangent.as_vec(),
            [into, out_of],
            outer,
            zone,
        );
        out.push(room.is_nan() || room <= zone);
    }
    Ok(out)
}

fn bisector(a: Vec3, b: Vec3) -> Result<Vec3, MakeError> {
    (a + b)
        .normalized()
        .map(UnitVec3::as_vec)
        .ok_or(MakeError::Defect(Defect::PlaneFrame))
}

type Joint = (Piece, f64, Option<Corner>);

fn path_joints(path: &Path) -> Vec<Joint> {
    path.joints().map(|(p, f, c)| (*p, f, c.copied())).collect()
}

fn is_arc_joint(joints: &[Joint], i: usize) -> bool {
    matches!(joints.get(i), Some((Piece::Arc { .. }, ..)))
}

fn station_at(stations: &[Station], k: usize) -> Result<Station, MakeError> {
    stations
        .get(k)
        .copied()
        .ok_or(MakeError::Defect(Defect::Interval))
}

fn corner_normals(joints: &[Joint], closing: Option<Vec3>) -> Result<Vec<Option<Vec3>>, MakeError> {
    joints
        .iter()
        .enumerate()
        .map(|(i, (_, _, c))| match c {
            Some(c) => bisector(c.from.as_vec(), c.to.as_vec()).map(Some),
            None if i == 0 => Ok(closing),
            None => Ok(None),
        })
        .collect()
}

/// The two piece indices meeting at section `k` (wrapped across a closed path's seam).
fn section_pieces(k: usize, n: usize, count: usize) -> [usize; 2] {
    let k = k % count;
    let before = if k == 0 { n - 1 } else { k - 1 };
    [k, before]
}

fn capped_at(capped: &[Cap], i: usize) -> Cap {
    capped.get(i).copied().unwrap_or(Cap::None)
}

fn is_past(past: &[Option<f64>], i: usize) -> bool {
    past.get(i).copied().flatten().is_some()
}

#[derive(Clone, Copy)]
struct PlanContext {
    axes: [Vec3; 2],
    zone: f64,
    oblique: bool,
    closed: bool,
    open: bool,
}

struct PathStations {
    joints: Vec<Joint>,
    stations: Vec<Station>,
    corners: usize,
}

struct MitredAndAxes {
    past: Vec<Option<f64>>,
    axes: Vec<AxisReach>,
}

struct PieceRuns {
    rigid: Vec<(Place, Vec3)>,
    runs: Vec<Run>,
    on_axis: Vec<Vec<bool>>,
    bents: Vec<Option<past_axis::Bent>>,
}

struct ArcRunInputs<'a> {
    joints: &'a [Joint],
    loops: &'a [Lp],
    capped: &'a [Cap],
    past: &'a [Option<f64>],
    ctx: PlanContext,
}

struct WallSurfaces {
    surfaces: Vec<Vec<Vec<Option<Surface>>>>,
    removed: BTreeMap<(usize, usize, usize), Removed>,
    rim_gaps: BTreeMap<(usize, usize, usize), (f64, Surface)>,
}

struct WallPlanInputs<'a> {
    joints: &'a [Joint],
    loops: &'a [Lp],
    runs: &'a [Run],
    rigid: &'a [(Place, Vec3)],
    sections: &'a [Place],
    on_axis: &'a [Vec<bool>],
    snaps: &'a Snaps,
    mitres: &'a [Option<past_axis::Mitre>],
    lone: Option<(Point3, Vec3)>,
    region: bool,
    ctx: PlanContext,
}

fn plan_loops(profile: Profile<'_>) -> Result<Vec<Lp>, MakeError> {
    let loops: Vec<Lp> = profile
        .loops()
        .into_iter()
        .map(|(segments, turned, id)| Lp {
            segments: segments.to_vec(),
            turned,
            id,
            given: segments.len(),
            parts: (0..segments.len()).map(|i| (i, Part::Whole)).collect(),
            curves: vec![None; segments.len()],
            ends: segments.iter().map(Segment::end).collect(),
            members: (0..segments.len()).map(|i| vec![i]).collect(),
            joined: vec![false; segments.len()],
            circles: Vec::new(),
        })
        .collect();
    for lp in &loops {
        for (i, s) in lp.segments.iter().enumerate() {
            if !(s.is_general()
                || matches!(
                    s,
                    Segment::Line { .. } | Segment::Arc { .. } | Segment::Circle { .. }
                ))
            {
                return Err(MakeError::Unsupported(Unsupported::Segment(lp.at(i))));
            }
        }
    }
    Ok(loops)
}

fn path_stations(path: &Path) -> Result<PathStations, MakeError> {
    let joints = path_joints(path);
    for (i, (p, ..)) in joints.iter().enumerate() {
        if matches!(p, Piece::Helix { .. }) {
            return Err(MakeError::Unsupported(Unsupported::HelixPiece { piece: i }));
        }
    }
    let mut corners = 0;
    for (i, (_, _, c)) in joints.iter().enumerate() {
        if c.is_some() {
            if is_arc_joint(&joints, i - 1) || is_arc_joint(&joints, i) {
                return Err(MakeError::Unsupported(Unsupported::CornerOnArc {
                    corner: corners,
                }));
            }
            corners += 1;
        }
    }

    // The stations: each piece's start, the end, then each corner's mitre.
    let mut stops: Vec<Stop> = joints.iter().map(|j| Stop::At(j.1)).collect();
    stops.push(Stop::At(1.0));
    stops.extend((0..corners).map(Stop::Corner));
    let stations =
        crate::frames::frames(path, &stops).map_err(|e| MakeError::Defect(Defect::Station(e)))?;
    Ok(PathStations {
        joints,
        stations,
        corners,
    })
}

/// An oblique section's walls fold unless every piece carries every point of it across
/// its carried plane one way, the start's (which also keeps it off every arc's axis), or
/// an arc piece carrying it both ways revolves it embedded all the same (`unfolded`):
/// decided first, so a plane holding a line piece's direction refuses at once. That exception
/// is a chain's alone: of a `region` carried both ways one side sweeps back through what the other
/// swept, and walls that are embedded all the same bound only what is left of the two.
fn oblique_crossing(
    joints: &[Joint],
    stations: &[Station],
    (loops, region): (&[Lp], bool),
    resolution: Resolution,
    ctx: PlanContext,
) -> Result<f64, MakeError> {
    let [x, y] = ctx.axes;
    let mut sign = 0.0;
    for (i, (piece, f, _)) in joints.iter().enumerate() {
        let place = Place::station(&station_at(stations, i)?, x, y);
        let normal = place.ex.cross(place.ey);
        // a line's rate needs no points (`one_way`)
        if let Piece::Line { from, to } = *piece {
            // a segment the line moves along itself sweeps a wall within the zone of
            // an edge (PF3158): refused as the plane holding the line exactly is
            let t = (to - from).normalized().map(UnitVec3::as_vec);
            let segments = loops.iter().flat_map(|l| &l.segments);
            if t.is_some_and(|t| {
                super::placed::collapsed_wall(segments, (place.ex, place.ey), t, ctx.zone)
            }) {
                return Err(MakeError::Refused(Refusal::Law(
                    super::LawFault::Crossing { stop: Stop::At(*f) },
                )));
            }
            sign = super::along::one_way(piece, normal, (&[], &[]), sign, *f)?;
            continue;
        }
        if let (true, Piece::Arc { axis, .. }) = (region, piece) {
            let mut most = Vec::new();
            for lp in loops {
                for (i, s) in lp.segments.iter().enumerate() {
                    most.extend(most_across(&place, s, axis.as_vec(), lp.at(i))?);
                }
            }
            sign = super::along::one_way(piece, normal, (&most, &[]), sign, *f)?;
            continue;
        }
        let mut hull = placed_hull(loops, &place)?;
        // an open chain's ends may move along the plane (`one_way`, kc-make8)
        let chain = loops.first().map_or(&[][..], |l| &l.segments[..]);
        let tips: Vec<Point3> = match (ctx.open, chain.first(), chain.last()) {
            (true, Some(a), Some(b)) => vec![place.point(a.start()), place.point(b.end())],
            _ => Vec::new(),
        };
        super::along::without_tips(&mut hull, &tips);
        // the cheap rule first; a piece carrying the chain both ways may still revolve
        // it unfolded, decided exactly (`unfolded`, kc-make9), the carried sign kept
        sign = match super::along::one_way(piece, normal, (&hull, &tips), sign, *f) {
            Ok(s) => s,
            Err(e) => match *piece {
                Piece::Arc { centre, axis, .. }
                    if unfolded(
                        chain,
                        (place.at, place.ex, place.ey),
                        centre,
                        axis.as_vec(),
                        resolution,
                        ctx.zone,
                    ) =>
                {
                    sign
                }
                _ => return Err(e),
            },
        };
    }
    Ok(sign)
}

fn collect_mitred_and_axes(
    profile: Profile<'_>,
    path: &Path,
    joints: &[Joint],
    stations: &[Station],
    capped: &[Cap],
    ctx: PlanContext,
) -> Result<MitredAndAxes, MakeError> {
    let [x, y] = ctx.axes;
    let n = joints.len();
    // the bends whose legs are mitred past their axes, from the profile as given
    let past = match profile {
        Profile::Region(region) if !ctx.oblique => {
            let mut seen = Vec::with_capacity(n);
            for (i, (piece, ..)) in joints.iter().enumerate() {
                let place = Place::station(&station_at(stations, i)?, x, y);
                let outer = region.outer().segments();
                seen.push(super::mitred::Seen::of(
                    piece,
                    (place.ex, place.ey),
                    outer,
                    ctx.zone,
                ));
            }
            super::mitred::mitres(region, path, &seen, ctx.closed, ctx.zone)
        }
        _ => vec![None; n],
    };
    let mut axes = Vec::new();
    for (i, (piece, ..)) in joints.iter().enumerate() {
        if is_past(&past, i) {
            continue;
        }
        if let Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } = *piece
        {
            let place = Place::station(&station_at(stations, i)?, x, y);
            axes.push(AxisReach::of(
                (centre, axis, start, angle),
                &place,
                ctx.zone,
                capped_at(capped, i),
            )?);
        }
    }
    Ok(MitredAndAxes { past, axes })
}

/// A closed path closes smoothly or at a corner between two lines, and must bring
/// the profile back to itself.
fn closing_corner(
    joints: &[Joint],
    corners: usize,
    ends: [&Station; 2],
    farthest: f64,
    ctx: PlanContext,
) -> Result<Option<(UnitVec3, f64)>, MakeError> {
    let [first, last] = ends;
    let [x, y] = ctx.axes;
    let n = joints.len();
    let (t_start, t_end) = (first.tangent.as_vec(), last.tangent.as_vec());
    if (t_end - t_start).length() > G1_TANGENTS
        && (is_arc_joint(joints, 0) || is_arc_joint(joints, n - 1))
    {
        return Err(MakeError::Unsupported(Unsupported::CornerOnArc {
            corner: corners,
        }));
    }
    let (back, closing) = closing_turn(first, last)?;
    let off = closing_off(&back, farthest, (x, y));
    if off.is_nan() || off > ctx.zone {
        return Err(MakeError::Refused(Refusal::ClosedTurned { off }));
    }
    Ok(closing)
}

fn plan_arc_run(
    i: usize,
    s: &Station,
    place: Place,
    inputs: &ArcRunInputs<'_>,
    out: &mut PieceRuns,
) -> Result<Run, MakeError> {
    let ctx = inputs.ctx;
    let [x, y] = ctx.axes;
    let Some((piece, ..)) = inputs.joints.get(i) else {
        return Err(MakeError::Defect(Defect::Interval));
    };
    let Piece::Arc {
        centre,
        axis,
        start,
        angle,
    } = *piece
    else {
        return Err(MakeError::Defect(Defect::Interval));
    };
    let outer: &[Segment] = inputs.loops.first().map_or(&[], |l| &l.segments);
    let cap = capped_at(inputs.capped, i);
    let a = axis.as_vec();
    let AxisReach {
        radius,
        u,
        toward,
        near,
    } = AxisReach::of((centre, axis, start, angle), &place, ctx.zone, cap)?;
    let radial = u * radius;
    let inward = reach(outer, toward, ctx.zone);
    let tight = || {
        MakeError::Refused(Refusal::TightArc {
            piece: i,
            radius,
            reach: inward,
        })
    };
    // an oblique section is kept off the axis by crossing it one way (above)
    let gap = radius - inward;
    let mitred = is_past(inputs.past, i);
    if mitred {
        let bent = past_axis::Bent {
            piece: i,
            run: Run::Arc {
                foot: start - radial,
                axis: a,
                u,
                angle,
            },
            drawn: level(inputs.joints.iter().take(i).map(|(q, ..)| q), a).then_some([x, y]),
            start: place,
            tangent: s.tangent.as_vec(),
            toward,
            radius,
            pad: super::mitred::Seen::of(piece, (place.ex, place.ey), outer, ctx.zone)
                .map_or(0.0, |s| s.pad()),
            zone: ctx.zone,
        };
        out.on_axis.resize_with(i, Vec::new);
        out.on_axis
            .push(outer.iter().map(|seg| bent.meets(seg.start())).collect());
        if let Some(b) = out.bents.get_mut(i) {
            *b = Some(bent);
        }
    }
    if !mitred && !ctx.oblique && (gap.is_nan() || past_band(gap, near.past, cap.any())) {
        return Err(tight());
    }
    // a lone bend's profile reaching short of its axis only by vertices
    // between lines whose inner edges are under the zone across (PF3464)
    let near = if let Cap::Lone { turn } = cap
        && !ctx.oblique
        && gap >= near.short
    {
        lone_short(
            outer,
            inputs.loops.get(1..).unwrap_or_default(),
            toward,
            radius,
            turn,
            ctx.zone,
        )
        .map_or(near, |short| Band { short, ..near })
    } else {
        near
    };
    let in_band = !mitred
        && if cap.any() {
            gap < near.short
        } else {
            gap <= near.short
        };
    if !ctx.oblique && in_band && ctx.open {
        return Err(tight());
    }
    if !ctx.oblique && in_band {
        let holes = inputs.loops.get(1..).unwrap_or_default();
        out.on_axis.resize_with(i, Vec::new);
        out.on_axis
            .push(touch(outer, holes, toward, radius, near, ctx.zone).ok_or_else(tight)?);
    }
    // a tilted section's farthest point from the axis: at a hull point, the
    // distance being convex
    let widest = if ctx.oblique {
        placed_hull(inputs.loops, &place)?
            .iter()
            .map(|&q| {
                let r = q - centre;
                (r - a * r.dot(a)).length()
            })
            .fold(0.0, f64::max)
    } else {
        radius + reach(outer, place.coords(u), ctx.zone)
    };
    let whole = ctx.closed && inputs.joints.len() == 1;
    let fits = if whole {
        (angle - TAU).abs() * widest <= ctx.zone
    } else {
        angle < TAU && (TAU - angle) * widest > ctx.zone
    };
    if !fits {
        return Err(MakeError::Refused(Refusal::ArcTurn { piece: i, angle }));
    }
    Ok(Run::Arc {
        foot: start - radial,
        axis: a,
        u,
        angle: if whole { TAU } else { angle },
    })
}

/// Each piece's own rigid placement at its start, its run and its tangent.
fn plan_piece_runs(
    stations: &[Station],
    inputs: &ArcRunInputs<'_>,
) -> Result<PieceRuns, MakeError> {
    let [x, y] = inputs.ctx.axes;
    let n = inputs.joints.len();
    let mut out = PieceRuns {
        rigid: Vec::with_capacity(n),
        runs: Vec::with_capacity(n),
        on_axis: Vec::new(),
        bents: vec![None; n],
    };
    for (i, (piece, ..)) in inputs.joints.iter().enumerate() {
        let s = station_at(stations, i)?;
        let place = Place::station(&s, x, y);
        let run = match *piece {
            Piece::Line { .. } => Run::Line,
            Piece::Arc { .. } => plan_arc_run(i, &s, place, inputs, &mut out)?,
            Piece::Helix { .. } => {
                return Err(MakeError::Unsupported(Unsupported::HelixPiece { piece: i }));
            }
        };
        out.rigid.push((place, s.tangent.as_vec()));
        out.runs.push(run);
    }
    Ok(out)
}

/// The mitre planes' normals either side of each line piece, and its room for them.
fn check_mitre_rooms(
    joints: &[Joint],
    rigid: &[(Place, Vec3)],
    outer: &[Segment],
    closing: Option<(UnitVec3, f64)>,
    tangents: [Vec3; 2],
    ctx: PlanContext,
) -> Result<(), MakeError> {
    let n = joints.len();
    let [t_start, t_end] = tangents;
    let closing_normal = match closing {
        Some(_) => Some(bisector(t_end, t_start)?),
        None => None,
    };
    let normals = corner_normals(joints, closing_normal)?;
    for (i, (piece, ..)) in joints.iter().enumerate() {
        let Piece::Line { from, to } = *piece else {
            continue;
        };
        let (place, t) = rigid
            .get(i)
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let n_out = if i + 1 == n {
            closing_normal
        } else {
            normals.get(i + 1).copied().flatten()
        };
        let room = line_room(
            from.distance(to),
            (&place, ctx.oblique),
            t,
            [normals.get(i).copied().flatten(), n_out],
            outer,
            ctx.zone,
        );
        if room.is_nan() || room <= ctx.zone {
            return Err(MakeError::Refused(Refusal::MitresMeet { piece: i }));
        }
    }
    Ok(())
}

/// The sections: a mitre after each corner (and at a closed path's closing corner),
/// otherwise the station's placement.
fn build_sections(
    joints: &[Joint],
    stations: &[Station],
    rigid: &[(Place, Vec3)],
    ends: [&Station; 2],
    closing: Option<(UnitVec3, f64)>,
    ctx: PlanContext,
) -> Result<Vec<Place>, MakeError> {
    let [first, last] = ends;
    let [x, y] = ctx.axes;
    let (t_start, t_end) = (first.tangent.as_vec(), last.tangent.as_vec());
    let n = joints.len();
    let count = if ctx.closed { n } else { n + 1 };
    let mut sections = Vec::with_capacity(count);
    let mut corner = 0;
    for k in 0..count {
        let place = if k == n {
            Place::station(last, x, y)
        } else if let Some((_, _, Some(c))) = joints.get(k) {
            let s = station_at(stations, n + 1 + corner)?;
            corner += 1;
            if ctx.oblique {
                // the arriving line's section moved along it onto the mitre plane
                let (from, t) = rigid
                    .get(k - 1)
                    .copied()
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                Place::onto(&from, t, s.at, bisector(c.from.as_vec(), c.to.as_vec())?)
            } else {
                let d = (c.to.as_vec() - c.from.as_vec())
                    .normalized()
                    .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
                Place::mitre(s.at, &s.turn, d.as_vec(), c.stretch, x, y)
            }
        } else if let (0, Some(_), true) = (k, closing, ctx.oblique) {
            // the last line's section moved along it onto the closing mitre plane
            let (from, t) = rigid
                .last()
                .copied()
                .ok_or(MakeError::Defect(Defect::Interval))?;
            Place::onto(&from, t, first.at, bisector(t_end, t_start)?)
        } else if let (0, Some((axis, angle))) = (k, closing) {
            let d = (t_start - t_end)
                .normalized()
                .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
            let half = Rotation::about(axis, -0.5 * angle);
            let stretch = 1.0 / fmath::cos(0.5 * angle);
            Place::mitre(first.at, &half, d.as_vec(), stretch, x, y)
        } else {
            rigid.get(k).ok_or(MakeError::Defect(Defect::Interval))?.0
        };
        sections.push(place);
    }
    Ok(sections)
}

/// The point of a leaning section's segment `s`, placed by `place`, that is nearest the axis of
/// the arc piece `run` inside the segment: the widest gap left there is swept round it. Seen along
/// the axis a line is a line and an arc is an ellipse's, whose nearest point is a closed form's.
/// `None` for a line piece, and for a nearest point at an end, which is a vertex and is asked as
/// one. Any other curve is [`nearest_of_general`]'s.
fn nearest_inside(run: Run, place: &Place, s: &Segment) -> Option<Point3> {
    let Run::Arc { foot, axis, u, .. } = run else {
        return None;
    };
    let flat = |v: Vec3| v - axis * v.dot(axis);
    if let Segment::Line { start, end } = *s {
        let (a, b) = (place.point(start), place.point(end));
        let from = foot + flat(a - foot);
        let (_, t) = scx_num::line::nearest_on_run(foot, from, flat(b - a));
        return (t > 0.0 && t < 1.0).then(|| a + (b - a) * t);
    }
    if s.is_general() {
        return nearest_of_general((foot, axis, u), place, s);
    }
    let g = arc2(s)?;
    let n = place.ex.cross(place.ey);
    // across the axis in the section's plane, and square to that in it
    let l = n.cross(axis).normalized()?.as_vec();
    let m = n.cross(l);
    let centre = place.point(g.centre);
    let seen = foot + flat(centre - foot);
    let phase = fmath::atan2(l.dot(place.ey), l.dot(place.ex));
    let round = flat(m)
        .normalized()
        .and_then(|y| {
            let frame = Frame::new(seen, l.cross(y.as_vec()), l)?;
            let semi_y = Length::from_mm(g.radius * flat(m).length());
            Ellipse::new(frame, Length::from_mm(g.radius), semi_y, Sense::Forward).ok()
        })
        .map(Curve::Ellipse);
    // from `l`, the way from the piece's own start
    let begin = (g.a0 - phase).rem_euclid(TAU);
    let at = match round {
        Some(ellipse) => {
            let over = Extent1d::new(begin, begin + g.sweep)?;
            let inversion = ellipse.invert(foot, Some(&over)).ok()?;
            ellipse.foot_within(&over, foot, inversion).at
        }
        // a plane along the axis sees the arc as a line
        None if (seen - foot).dot(l) > 0.0 => PI,
        None => 0.0,
    };
    let along = (at - begin).rem_euclid(TAU);
    (along > 0.0 && along < g.sweep)
        .then(|| centre + (l * fmath::cos(at) + m * fmath::sin(at)) * g.radius)
}

/// [`nearest_inside`] of an ellipse's arc, a cubic, a conic or a Bezier about the unit `axis`
/// through `foot`, `towards` a way across it, an end included: its image seen along the axis, which
/// is a curve of the same kind by its controls' images, and the nearest place of that
/// ([`Segment::closest_param`]: every place where the distance stands still is isolated, none is
/// sampled). The point given is level with `foot`, as only its distance from the axis is asked. An
/// ellipse's arc goes by its conic pieces, so that a plane along the axis, which sees it as a line,
/// is no case of its own. `None` where the image is not finite.
fn nearest_of_general(
    (foot, axis, towards): (Point3, Vec3, Vec3),
    place: &Place,
    s: &Segment,
) -> Option<Point3> {
    let across = Frame::new(foot, axis, towards)?;
    let (u, v) = (across.x().as_vec(), across.y().as_vec());
    let o = place.at - foot;
    let map = Affine::from_axes(
        Vec3::new(place.ex.dot(u), place.ex.dot(v), 0.0),
        Vec3::new(place.ey.dot(u), place.ey.dot(v), 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(o.dot(u), o.dot(v), 0.0),
    );
    let pieces = match s.conic_pieces() {
        Some(pieces) => (0..pieces.pieces())
            .filter_map(|k| match pieces.controls.get(2 * k..2 * k + 3)? {
                // a piece so short that its weight is 1 is its chord
                &[a, apex, b] => Some(
                    Segment::rational(a, apex, b, pieces.weight)
                        .unwrap_or_else(|| Segment::line(a, b)),
                ),
                _ => None,
            })
            .collect(),
        None => vec![*s],
    };
    let seen = super::skin::mapped(&pieces, &map).ok()?;
    let origin = Point2::new(0.0, 0.0);
    seen.iter()
        .filter_map(|g| Some(g.point_at(g.closest_param(origin)?)))
        .min_by(|a, b| a.distance(origin).total_cmp(&b.distance(origin)))
        .map(|q| foot + u * q.x + v * q.y)
}

/// A leaning section's segments, placed by `place`, stand off the axis of the arc piece `run` by
/// enough, each at its place nearest it ([`nearest_inside`]), for what is swept there to be longer
/// and wider than the resolution `zone`, as at a vertex: nearer, the walls would leave a hole
/// there that the resolution reads as none. `piece` is the piece's number.
///
/// # Errors
///
/// [`Refusal::ShortPiece`].
fn nearest_sweeps_enough<'s>(
    run: Run,
    place: &Place,
    mut segments: impl Iterator<Item = &'s Segment>,
    (piece, zone): (usize, f64),
) -> Result<(), MakeError> {
    segments.try_for_each(|s| {
        nearest_inside(run, place, s).map_or(Ok(()), |a| sweeps_enough(run, a, (piece, zone)))
    })
}

/// What the point `a` sweeps along `run` is longer and wider than `zone`.
fn sweeps_enough(run: Run, a: Point3, (piece, zone): (usize, f64)) -> Result<(), MakeError> {
    let short = [Some(rail_length(run, a, a)), rail_width(run, a)];
    match short
        .into_iter()
        .flatten()
        .find(|x| x.above(zone) != Verdict::Yes)
    {
        Some(short) => Err(MakeError::Refused(Refusal::ShortPiece {
            piece,
            length: short.value,
        })),
        None => Ok(()),
    }
}

/// [`nearest_sweeps_enough`] and the same of every vertex, for a section leaning to a smooth open
/// path, whose walls module `along` builds: round the arc piece number `piece` with the section's
/// plane at `(at, ex, ey)` at the piece's start.
///
/// # Errors
///
/// [`Refusal::ShortPiece`].
pub(super) fn leaning_clears_axis(
    piece: (usize, &Piece),
    (at, ex, ey): (Point3, Vec3, Vec3),
    segments: &[Segment],
    zone: f64,
) -> Result<(), MakeError> {
    let (
        i,
        &Piece::Arc {
            centre,
            axis,
            start,
            angle,
        },
    ) = piece
    else {
        return Ok(());
    };
    let run = Run::Arc {
        foot: centre,
        axis: axis.as_vec(),
        u: start - centre,
        angle: angle.abs(),
    };
    let rigid = true;
    let place = Place { at, ex, ey, rigid };
    for s in segments {
        for end in [s.start(), s.end()] {
            sweeps_enough(run, place.point(end), (i, zone))?;
        }
    }
    nearest_sweeps_enough(run, &place, segments.iter(), (i, zone))
}

/// Every edge along a piece is provably longer than its accuracy (SW1), and so is the way round an
/// arc piece of a leaning section's point nearest its axis, which need not be a vertex
/// ([`nearest_inside`]). What counts is the rail's length and its width there, `2 d sin(min(|angle|,
/// pi) / 2)` at `d` from the axis, not `d` alone: a point `1e-5` off builds a whole ring and is
/// refused on a bend of 0.8 rad, where its rail is `8e-6` long.
fn check_rail_lengths(
    runs: &[Run],
    sections: &[Place],
    loops: &[Lp],
    on_axis: &[Vec<bool>],
    bents: &[Option<past_axis::Bent>],
    ctx: PlanContext,
) -> Result<(), MakeError> {
    let n = runs.len();
    let count = sections.len();
    // A vertex past a mitred bend's axis, or on it, by section: its one place there.
    let met = |k: usize, l: usize, j: usize, q: Point2| -> Option<Point3> {
        let p = section_pieces(k, n, count)
            .into_iter()
            .find(|&p| bents.get(p).is_some_and(Option::is_some))?;
        let on = l == 0 && on_axis.get(p).and_then(|f| f.get(j)) == Some(&true);
        on.then(|| bents.get(p).copied().flatten().map(|b| b.mitre().point(q)))
            .flatten()
    };

    for (p, &run) in runs.iter().enumerate() {
        let from = sections.get(p).ok_or(MakeError::Defect(Defect::Interval))?;
        let to = sections
            .get((p + 1) % count)
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let axis = on_axis.get(p).map_or(&[][..], Vec::as_slice);
        if ctx.oblique {
            let segments = loops.iter().flat_map(|lp| &lp.segments);
            nearest_sweeps_enough(run, from, segments, (p, ctx.zone))?;
        }
        for (l, lp) in loops.iter().enumerate() {
            // an open chain's last vertex is its last segment's end
            let last = lp.segments.last().filter(|_| ctx.open).map(Segment::end);
            let starts = lp.segments.iter().map(Segment::start);
            for (j, q) in starts.chain(last).enumerate() {
                if l == 0 && axis.get(j) == Some(&true) {
                    // it stays on the axis: no edge
                    continue;
                }
                if lp.joined.get(j) == Some(&true) {
                    // inside a joined run: no edge (PF2611)
                    continue;
                }
                let [a, b] = [(p, from), (p + 1, to)]
                    .map(|(k, place)| met(k, l, j, q).unwrap_or_else(|| place.point(q)));
                let length = rail_length(run, a, b);
                if length.above(ctx.zone) != Verdict::Yes {
                    return Err(MakeError::Refused(Refusal::ShortPiece {
                        piece: p,
                        length: length.value,
                    }));
                }
                // an arc's edge as wide as the check reads it (bend-review-3 F1)
                if let Some(width) = rail_width(run, a)
                    && width.above(ctx.zone) != Verdict::Yes
                {
                    return Err(MakeError::Refused(Refusal::ShortPiece {
                        piece: p,
                        length: width.value,
                    }));
                }
            }
        }
    }
    Ok(())
}

/// An arc that runs past an arc piece's axis to an end turning in place there stops at
/// the axis (PF6370). Its circle is chosen before that and kept: read again from the
/// shorter arc, whose ends' distances from the centre have another mean, it would pass
/// the axis elsewhere.
fn stop_arcs_at_axis(
    loops: &mut [Lp],
    runs: &[Run],
    rigid: &[(Place, Vec3)],
    on_axis: &[Vec<bool>],
    snaps: &Snaps,
    past: &[Option<f64>],
    ctx: PlanContext,
) -> Result<Vec<Segment>, MakeError> {
    for lp in loops.iter_mut() {
        lp.circles = lp.segments.iter().map(arc2).collect();
    }
    let given = loops
        .first()
        .map_or_else(Vec::new, |lp| lp.segments.clone());
    let m = given.len().max(1);
    for (p, (&run, &(place, _))) in runs.iter().zip(rigid).enumerate() {
        let axis = on_axis.get(p).map_or(&[][..], Vec::as_slice);
        let Some(lp) = loops
            .first_mut()
            .filter(|_| !ctx.oblique && !is_past(past, p))
        else {
            continue;
        };
        let items = lp.segments.iter_mut().zip(&mut lp.circles).zip(&given);
        for (i, ((s, circle), given)) in items.enumerate() {
            let Some(circle) = circle else { continue };
            let ends = [i, i + 1].map(|j| axis.get(j % m) == Some(&true));
            if [i, i + 1].iter().any(|&j| snaps.contains(&(p, j % m))) {
                continue;
            }
            stopped_at_axis((p, run), &place, (s, circle), given, ends, ctx.zone)?;
        }
    }
    Ok(given)
}

fn cut_mitred_bends(
    loops: &[Lp],
    given: &[Segment],
    sections: &[Place],
    on_axis: &[Vec<bool>],
    bents: &[Option<past_axis::Bent>],
    turns: &mut Turns,
) -> Result<Vec<Option<past_axis::Mitre>>, MakeError> {
    let n = bents.len();
    let count = sections.len();
    let mut mitres: Vec<Option<past_axis::Mitre>> = vec![None; n];
    let holes: Vec<Vec<Option<Segment>>> = loops
        .iter()
        .skip(1)
        .map(|lp| {
            let lines = lp.segments.iter().enumerate();
            lines
                .map(|(i, s)| lp.form(i).is_none().then_some(*s))
                .collect()
        })
        .collect();
    for (p, bent) in bents.iter().enumerate() {
        let (Some(bent), Some(lp)) = (bent, loops.first()) else {
            continue;
        };
        let items: Vec<(Segment, Option<Arc2>, bool)> = given
            .iter()
            .enumerate()
            .map(|(i, s)| (*s, arc2(s), lp.form(i).is_some()))
            .collect();
        let ends = [p, (p + 1) % count].map(|k| sections.get(k).copied());
        let [Some(before), Some(after)] = ends else {
            return Err(MakeError::Defect(Defect::Interval));
        };
        let mitre = bent.cut(
            &items,
            (&holes, [before, after]),
            on_axis.get(p).map_or(&[], Vec::as_slice),
            |i| lp.at(i),
        )?;
        // a vertex another point was made one with stands that far off it
        for (j, off) in mitre.stand_off() {
            if let Some(t) = turns.get_mut(&(p, j)) {
                t.1 = Some(off);
            }
        }
        if let Some(slot) = mitres.get_mut(p) {
            *slot = Some(mitre);
        }
    }
    Ok(mitres)
}

fn plan_wall_surface(
    inputs: &WallPlanInputs<'_>,
    piece: (usize, Run, Place, Vec3),
    ends: [&Place; 2],
    seg: (usize, &Lp, usize, &Segment),
    out: &mut WallSurfaces,
) -> Result<Option<Surface>, MakeError> {
    let (p, run, place, t) = piece;
    let (l, lp, i, s) = seg;
    let ctx = inputs.ctx;
    let [x, y] = ctx.axes;
    let n = inputs.joints.len();
    let count = inputs.sections.len();
    let axis = inputs.on_axis.get(p).map_or(&[][..], Vec::as_slice);
    let m = lp.segments.len().max(1);
    let on = |j: usize| l == 0 && axis.get(j % m) == Some(&true);
    // a line between two vertices on the axis lies on it; an arc between
    // two (a half circle turned about its diameter, PF1530) sweeps its wall
    let line = matches!(s, Segment::Line { .. });
    // an end whose wall snaps to the horn torus there (`Snaps`)
    let snap = |j: usize| on(j) && inputs.snaps.contains(&(p, j % m));
    // past a mitred bend's axis nothing turns; what crosses it has its own walls
    let past = l == 0
        && inputs
            .mitres
            .get(p)
            .and_then(Option::as_ref)
            .is_some_and(|m| m.shapes(i));
    if past || (line && on(i) && on(i + 1)) {
        return Ok(None);
    }
    // on a leg, from and to the plane that halves the turn
    let ends = [(p, ends[0]), (p + 1, ends[1])].map(|(k, at)| {
        section_pieces(k, n, count)
            .into_iter()
            .filter(|_| l == 0)
            .find_map(|p| inputs.mitres.get(p)?.as_ref())
            .filter(|m| m.far.get(i) == Some(&true))
            .map_or(at, |m| &m.place)
    });
    let turning = if snap(i) || snap(i + 1) {
        // the horn torus's wall (`wall` takes it for a circle within the
        // zone of the axis that is not kept exact)
        Turning::Snapped
    } else if on(i) || on(i + 1) {
        // the piece, where an end turns in place about its axis (`touch`);
        // on a lone bend such an end is its places' foot on the axis
        // (`turns`), the wall's own point there (PF3464, PF4130)
        let foot = |j: usize| {
            inputs.lone.is_some()
                && on(j)
                && inputs.on_axis.iter().all(|f| f.get(j % m) == Some(&true))
        };
        Turning::InPlace {
            piece: p,
            foot: [foot(i), foot(i + 1)],
            ends: [on(i), on(i + 1)],
        }
    } else {
        Turning::No
    };
    let circle = lp.circle(i);
    let form = (s, circle, lp.form(i), turning);
    let how = (&place, ctx.oblique, inputs.region);
    let surface = wall(run, how, ends, t, form, lp.at(i), ctx.zone)?;
    // a horn torus standing in for a circle off the axis by less than the
    // zone, on either side of it (snapped short of it, PF3346 / PF3526, or
    // crossing it, PF3569): the sliver recorded
    if let Some((r, gap)) = horn_sliver(run, &place, circle, &surface) {
        out.removed.insert((p, l, i), r);
        // the wall's rims in its two sections stand off it by `gap`
        for k in [p, (p + 1) % count] {
            let at = out
                .rim_gaps
                .entry((k, l, i))
                .or_insert_with(|| (0.0_f64, surface.clone()));
            at.0 = at.0.max(gap);
        }
    }
    // a side laid on the plane at its middle height (PF7446): what lies
    // between that and its own wall recorded
    if let (
        Run::Arc {
            foot, axis, angle, ..
        },
        Segment::Line { start, end },
        Surface::Plane(_),
    ) = (run, s, &surface)
        && !(square_to([*start, *end], [x, y], axis)
            && level(inputs.joints.iter().take(p).map(|(q, ..)| q), axis))
    {
        let [a, b] = [*start, *end].map(|q| place.point(q));
        // each piece before turned the section, and rounded it
        let size = sizes(&[foot, place.at, a, b]) * (p + 1) as f64;
        out.removed
            .insert((p, l, i), flattened([a, b], (foot, axis), angle, size));
    }
    Ok(Some(surface))
}

/// Every wall's surface.
fn build_wall_surfaces(inputs: &WallPlanInputs<'_>) -> Result<WallSurfaces, MakeError> {
    let n = inputs.joints.len();
    let count = inputs.sections.len();
    let mut out = WallSurfaces {
        surfaces: Vec::with_capacity(n),
        removed: BTreeMap::new(),
        rim_gaps: BTreeMap::new(),
    };
    for (p, (&run, &(place, t))) in inputs.runs.iter().zip(inputs.rigid).enumerate() {
        let ends = [
            inputs
                .sections
                .get(p)
                .ok_or(MakeError::Defect(Defect::Interval))?,
            inputs
                .sections
                .get((p + 1) % count)
                .ok_or(MakeError::Defect(Defect::Interval))?,
        ];
        let mut per_loop = Vec::with_capacity(inputs.loops.len());
        for (l, lp) in inputs.loops.iter().enumerate() {
            let mut walls = Vec::with_capacity(lp.segments.len());
            for (i, s) in lp.segments.iter().enumerate() {
                walls.push(plan_wall_surface(
                    inputs,
                    (p, run, place, t),
                    ends,
                    (l, lp, i, s),
                    &mut out,
                )?);
            }
            per_loop.push(walls);
        }
        out.surfaces.push(per_loop);
    }
    Ok(out)
}

impl Plan {
    fn new(
        profile: Profile<'_>,
        joins: &[Vec<bool>],
        frame: &Frame,
        path: &Path,
        doc: Document,
    ) -> Result<Self, MakeError> {
        let resolution = profile.resolution();
        if resolution != doc.resolution() {
            return Err(MakeError::Refused(Refusal::Resolution {
                region: resolution,
                document: doc.resolution(),
            }));
        }
        let zone = doc.resolution().zone().mm();
        let mut loops = plan_loops(profile)?;
        let open = profile.open();
        let PathStations {
            joints,
            stations,
            corners,
        } = path_stations(path)?;
        let n = joints.len();
        let (first, last) = (station_at(&stations, 0)?, station_at(&stations, n)?);
        let offset = frame.origin().distance(first.at);
        let tilt = (*frame.z() - first.tangent.as_vec()).length();
        // An open chain tilted from a path of lines (kc-make6, KC-18), as SolidCraft sweeps it
        // where it lies: each line's walls the section carried by the path's turns and moved
        // along the line, cut at each corner on the mitre plane, exactly. The runs meet there
        // whatever the tilt: the reflection `M` in the mitre plane takes the arriving tangent
        // `t1` to `-t2` and agrees with the corner's turn `R` square to `t1`, so for a section
        // point `q = q' + c t1` (`q'` square to `t1`) `M q - R q = -2 c t2`: the arriving
        // wall's line through `q` along `t1` reflects onto the leaving wall's line through
        // `R q` along `t2`, and the two meet on the plane. A section whose plane holds the
        // path's direction (kc-make8) takes the same route: a line piece moves it along its
        // own plane, which `one_way` refuses, and an arc piece turns it as a tilted one. An
        // arc piece turns the section about its axis
        // (kc-make7): each wall the revolution of the segment's exact form placed there, the
        // walls kept from folding by every piece carrying every point across the carried plane
        // one way (`along::one_way`, as the procedural oblique walls are), or, where an arc
        // piece carries it both ways, by no two of its points sharing a circle about the
        // piece's axis (`unfolded`, kc-make9). Round a closed path
        // the section closes on itself as the square one does, at a closing corner on the
        // last line's section moved onto the mitre plane.
        // A region tilted from a path that is closed or has corners (PF3080, PF3091) is carried
        // the same way, as the pin's `sweep_along_segments` and `sweep_round_closed_segments`
        // carry a profile from where it lies: its caps (on an open path) lie in its carried
        // plane ([`Build::cap`]); a smooth open path takes it on the procedural walls first
        // (module `along`). One carried against its plane's normal is swept mirrored
        // ([`built`]), so its walls' fronts face out as a square profile's do.
        let closed = path.is_closed(doc.resolution());
        let region = matches!(profile, Profile::Region(_));
        let oblique = tilt > G1_TANGENTS;
        if !(offset <= zone && (tilt <= G1_TANGENTS || oblique)) {
            return Err(MakeError::Refused(Refusal::Placement { offset, tilt }));
        }
        let ctx = PlanContext {
            axes: [*frame.x(), *frame.y()],
            zone,
            oblique,
            closed,
            open,
        };
        let sign = if oblique {
            oblique_crossing(&joints, &stations, (&loops, region), resolution, ctx)?
        } else {
            0.0
        };

        // An outer arc or circle touching an arc piece's axis inside itself is split there,
        // so the touch is a vertex turning in place (the pin's horn bend).
        // a lone bend's band is the zone (PF3274, `band`); a bend capped at one end keeps the
        // pin's only while its turn's chord stays under the zone (PF3340, `capped`)
        // the profile's farthest from the path, the lever of the runs' axes (`drift`)
        let lever = farthest(loops.first().map_or(&[][..], |l| &l.segments[..]));
        let lone = lone_axis(path, closed, zone, lever);
        let capped = capped(path, closed, zone, lever);
        let MitredAndAxes { past, axes } =
            collect_mitred_and_axes(profile, path, &joints, &stations, &capped, ctx)?;
        if let (false, false, Some(lp)) = (oblique, open, loops.first_mut()) {
            split_touches(lp, &axes);
        }
        // a lone bend's whole circles seamed where their caps stand farthest apart (PF3540)
        if let (Some(_), Some(a)) = (lone, axes.first()) {
            for lp in &mut loops {
                seam_away(lp, a.toward);
            }
        }
        // which joints the runs of `joins` keep, by the pin's rule: the checks below skip them
        mark_joins(&mut loops, &profile.stored_joins(joins));
        let outer: &[Segment] = loops.first().map_or(&[], |l| &l.segments);
        let farthest = farthest(outer);

        let (t_start, t_end) = (first.tangent.as_vec(), last.tangent.as_vec());
        let closing = if closed {
            closing_corner(&joints, corners, [&first, &last], farthest, ctx)?
        } else {
            None
        };
        let PieceRuns {
            rigid,
            runs,
            mut on_axis,
            bents,
        } = plan_piece_runs(
            &stations,
            &ArcRunInputs {
                joints: &joints,
                loops: &loops,
                capped: &capped,
                past: &past,
                ctx,
            },
        )?;
        check_mitre_rooms(&joints, &rigid, outer, closing, [t_start, t_end], ctx)?;
        let sections = build_sections(&joints, &stations, &rigid, [&first, &last], closing, ctx)?;
        check_rail_lengths(&runs, &sections, &loops, &on_axis, &bents, ctx)?;

        let turned: Vec<Vec<bool>> = on_axis
            .iter()
            .enumerate()
            .map(|(p, f)| {
                if is_past(&past, p) {
                    Vec::new()
                } else {
                    f.clone()
                }
            })
            .collect();
        let (mut turns, mut snaps) = turns(&turned, &runs, &sections, outer, (closed, lone), zone)?;
        for (p, bent) in bents.iter().enumerate() {
            let Some(bent) = bent else { continue };
            let place = bent.mitre();
            for (j, (s, _)) in outer
                .iter()
                .zip(on_axis.get(p).into_iter().flatten())
                .enumerate()
                .filter(|(_, (_, on))| **on)
            {
                turns.insert((p, j), (place.point(s.start()), None, None, None));
            }
        }

        // Every check above read the segments as given; a run joined into one wall is the
        // same point set, so only its inner vertices go (PF2611).
        join_runs(
            &mut loops,
            (&mut on_axis, &mut turns, &mut snaps),
            open,
            zone,
        )?;
        let given = stop_arcs_at_axis(&mut loops, &runs, &rigid, &on_axis, &snaps, &past, ctx)?;
        let mitres = cut_mitred_bends(&loops, &given, &sections, &on_axis, &bents, &mut turns)?;
        let WallSurfaces {
            surfaces,
            removed,
            rim_gaps,
        } = build_wall_surfaces(&WallPlanInputs {
            joints: &joints,
            loops: &loops,
            runs: &runs,
            rigid: &rigid,
            sections: &sections,
            on_axis: &on_axis,
            snaps: &snaps,
            mitres: &mitres,
            lone,
            region,
            ctx,
        })?;
        Ok(Self {
            loops,
            runs,
            sections,
            surfaces,
            on_axis,
            turns,
            removed,
            rim_gaps,
            mitres,
            oblique,
            crossing: sign,
            tangents: [t_start, t_end],
            closed,
            open,
        })
    }
}

/// The length the body's check measures along the edge a piece sweeps from `a` (in the
/// piece's start section) to `b` (in its end section), certified: the finish refuses an
/// edge whose sampled polygon is no longer than its reach, the resolution for these exact
/// edges, so the sweep refuses it first, by name ([`Refusal::ShortPiece`]), unless the
/// bound proves it longer.
///
/// - **A line piece**: the edge is the line `a + (b - a) t`, `t` in `[0, 1]`. Its polygon
///   is at least the chord from its first sample (`a`, exact) to its last (`a + (b - a)`,
///   two roundings from `b`), and at most that chord plus twice the samples' distance
///   from the line, each within `gamma_2 (|a| + |b - a|)` a component. With the rounding
///   of `|b - a|` (`gamma_5`) and of the sampled sum of at most 16 distances (`gamma_20`
///   in all), the polygon is within `gamma_20 l + 32 gamma_2 (|a| + |b| + l)` of the
///   computed `l = |b - a|`.
/// - **An arc piece** about `axis` through `foot`: the edge is the circle of radius `r`,
///   the distance of `a` from the axis, over the piece's `angle`. Sixteen chords of an
///   exact circle over `theta` measure `16 r sin(theta / 16)`, between `r theta (1 -
///   theta^2 / 1536)` and `r theta`; each sample is within `gamma_32 (|c| + r)` of exact
///   (the centre `c`, two roundings for `cos` and `sin` as `scx_num::certified` counts
///   them, the frame's unit axes), so the polygon is within `r theta^3 / 1536 + gamma_20
///   r theta + 32 gamma_32 (|c| + r)` of `r theta`.
///
/// The check samples 8 segments (scx-brep's `check::geometry`); the bounds hold for up to 16.
pub(super) fn rail_length(run: Run, a: Point3, b: Point3) -> Bounded {
    let size = |p: Point3| (p - Point3::ORIGIN).length();
    match run {
        Run::Line => {
            let l = (b - a).length();
            Bounded {
                value: l,
                bound: gamma(20) * l + 32.0 * gamma(2) * (size(a) + size(b) + l) + UNDERFLOW_ROOT,
            }
        }
        Run::Arc {
            foot, axis, angle, ..
        } => {
            let centre = foot + axis * (a - foot).dot(axis);
            let r = (a - centre).length();
            let value = r * angle;
            Bounded {
                value,
                bound: value * angle * angle / 1536.0
                    + gamma(20) * value
                    + 32.0 * gamma(32) * (size(centre) + r)
                    + UNDERFLOW_ROOT,
            }
        }
    }
}

/// The width the body's check reads across the edge an arc piece sweeps from `a`, certified:
/// the check finds an edge no wider than its reach degenerate (scx-check's `degenerate`, the
/// edge's diameter), and an arc of radius `r` (the distance of `a` from the axis) over the
/// piece's `angle` is `2 r sin(angle / 2)` wide (its chord), `2 r` past a half turn. A vertex
/// near enough the axis for that to be under the zone while its arc is longer
/// ([`rail_length`]) sweeps an edge the resolution reads as a point: a turn of 1 rad at
/// `1.01e-5` (bend-review-3 F1, `9.68e-6` across). The chord's rounding is that of the arc's
/// samples (`rail_length`'s `gamma_20` of the value and `32 gamma_32 (|c| + r)`). `None`
/// for a line piece: its edge's width is its length.
pub(super) fn rail_width(run: Run, a: Point3) -> Option<Bounded> {
    let Run::Arc {
        foot, axis, angle, ..
    } = run
    else {
        return None;
    };
    let centre = foot + axis * (a - foot).dot(axis);
    let r = (a - centre).length();
    let value = 2.0 * r * fmath::sin(0.5 * angle.abs().min(PI));
    Some(Bounded {
        value,
        bound: gamma(20) * value
            + 32.0 * gamma(32) * ((centre - Point3::ORIGIN).length() + r)
            + UNDERFLOW_ROOT,
    })
}

/// Draws each of the `ends` of the arc `s` that turns in place past piece `p`'s axis back to
/// where its `circle` meets the axis, and the circle's interval with it (PF6370). Past it the
/// arc's revolution would have a pole inside its wall and run on beyond it with its radius turned
/// about. Where the end lies is read on the circle, not at the segment's own end: the two ends of
/// an arc may differ in their distance from its centre by a rounding, the circle's radius is
/// their mean, and the end may be on the axis, or short of it, where the circle is past it. An
/// end counts as on the axis while it is within the zone of it square to it, but along a steep
/// arc the circle may meet the axis far from there: the part drawn off fits the vertex's
/// allowance only while that place is within the zone of the end as `given`. The arc is monotone
/// in its distance from the axis over so short a part (its circle passes the axis by more than
/// the zone), so the part stays as near. A circle on the axis or passing it by at most the zone
/// is a sphere's or a horn torus's ([`wall`]) and is left as it is.
///
/// # Errors
///
/// [`Refusal::TightArc`] where the circle meets the axis farther than the zone from the end:
/// the profile's piece past the axis is resolved.
fn stopped_at_axis(
    (p, run): (usize, Run),
    place: &Place,
    (s, circle): (&mut Segment, &mut Arc2),
    given: &Segment,
    ends: [bool; 2],
    zone: f64,
) -> Result<(), MakeError> {
    let (
        Run::Arc { foot, axis, u, .. },
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        },
    ) = (run, s)
    else {
        return Ok(());
    };
    let (centre, radius) = (*centre, circle.radius);
    // distances from the axis (positive on the path's side) and heights along it
    let rh = |q: Point2| {
        let w = place.point(q) - foot;
        (w.dot(u), w.dot(axis))
    };
    let (cr, ch) = rh(centre);
    if cr.abs() <= zone || radius - cr.abs() <= zone {
        return Ok(());
    }
    let half = ((radius - cr) * (radius + cr)).sqrt();
    let [(ux, uy), (ax, ay)] = [place.coords(u), place.coords(axis)];
    let mut drawn = false;
    for ((q, given), on_axis) in [(&mut *start, given.start()), (&mut *end, given.end())]
        .into_iter()
        .zip(ends)
    {
        let gain = radius / q.distance(centre);
        let (r, h) = rh(Point2::new(
            centre.x + gain * (q.x - centre.x),
            centre.y + gain * (q.y - centre.y),
        ));
        let magnitudes =
            (place.point(*q) - Point3::ORIGIN).length() + (foot - Point3::ORIGIN).length() + radius;
        if !on_axis || !keeps_off_axis(-r, magnitudes) {
            continue;
        }
        let up = if h < ch { -half } else { half };
        let on = Point2::new(centre.x - cr * ux + up * ax, centre.y - cr * uy + up * ay);
        if on.distance(given) > zone {
            let radius = rh(Point2::ORIGIN).0;
            return Err(MakeError::Refused(Refusal::TightArc {
                piece: p,
                radius,
                reach: radius - rh(given).0,
            }));
        }
        *q = on;
        drawn = true;
    }
    if drawn {
        *circle = Arc2::between(centre, [*start, *end], *sense, Some(radius));
    }
    Ok(())
}

/// The wall surface of profile segment `s` on a piece of `run` from the rigid `place`
/// (tangent `t`), its front away from the solid: right of the segment's travel, which is
/// outward for the counter-clockwise outer loop and into the hole for a clockwise hole.
/// `ends` are the piece's start and end sections (mitres or stations).
///
/// Any other curve (an ellipse arc, a cubic, a hyperbola arc or a Bézier, PF1045) is swept
/// as its exact NURBS form ([`segment_nurbs`]): on a line piece the ruled surface from its
/// form in the start section to its form in the end section ([`ruled_net`]; both sections
/// are affine images of the profile, so the rulings are the piece's direction and the
/// surface is the extrusion between the mitres), on an arc piece the revolution of its form
/// in the start section about the piece's axis, run against the segment ([`general_rim`]
/// reversed) so the surface's normal is the wall's front.
#[allow(clippy::too_many_arguments)]
fn wall(
    run: Run,
    (place, oblique, region): (&Place, bool, bool),
    [from, to]: [&Place; 2],
    t: Vec3,
    (s, circle, form, turning): (&Segment, Option<&Arc2>, Option<&NurbsCurve<3>>, Turning),
    at: SegmentRef,
    zone: f64,
) -> Result<Surface, MakeError> {
    if let (true, Run::Line) = (oblique, run) {
        return oblique_wall(place, [from, to], t, (s, form), at);
    }
    // a joined run (PF2611) is general: its rims are its one B-spline placed
    if s.is_general() || oblique || form.is_some() {
        return match run {
            Run::Line => {
                let net = ruled_net(
                    [
                        &general_rim(from, (s, form), at)?,
                        &general_rim(to, (s, form), at)?,
                    ],
                    [0.0, 1.0],
                )?;
                Ok(face_surface(Arc::new(net)))
            }
            // A tilted section's segment (kc-make7) is in general skew to the axis: a line
            // sweeps a hyperboloid, an arc a surface no torus; each is the exact revolution
            // of its form in the section. But a line square to the axis sweeps the plane
            // through it square to the axis, and one along the axis the cylinder about it
            // (PF3080's rectangle round the ring): the revolve's snap rules, read with the
            // line's own distance from the axis. A chain's walls keep the revolution, whose
            // trims its corner joins and measures read (kc-make7, kc-make8).
            Run::Arc { foot, axis, .. } => match (*s, form, oblique && region) {
                (Segment::Line { start: a, end: b }, None, true) => {
                    let out = place.dir((b.y - a.y, a.x - b.x));
                    match tilted_line_wall(
                        [place.point(a), place.point(b)],
                        out,
                        (foot, axis),
                        zone,
                    )? {
                        Some(w) => Ok(w),
                        None => revolved_rim(place, (s, form), at, foot, axis),
                    }
                }
                _ => revolved_rim(place, (s, form), at, foot, axis),
            },
        };
    }
    let frame = |o: Point3, z: Vec3, x: Vec3| {
        Frame::new(o, z, x).ok_or(MakeError::Defect(Defect::PlaneFrame))
    };
    let sense = |forward: bool| {
        if forward {
            Sense::Forward
        } else {
            Sense::Reversed
        }
    };
    match run {
        Run::Line => match (*s, circle) {
            (Segment::Line { start: a, end: b }, _) => {
                let (dx, dy) = (b.x - a.x, b.y - a.y);
                Ok(Surface::Plane(Plane::new(frame(
                    place.point(a),
                    place.dir((dy, -dx)),
                    place.dir((dx, dy)),
                )?)))
            }
            (_, Some(g)) => Ok(Surface::Cylinder(Cylinder::new(
                frame(place.point(g.centre), t, place.dir(g.from))?,
                Length::from_mm(g.radius),
                g.sense,
            )?)),
            _ => Err(MakeError::Unsupported(Unsupported::Segment(at))),
        },
        Run::Arc { foot, axis, u, .. } => {
            let rh = |q: Point2| {
                let v = place.point(q) - foot;
                (v.dot(u), v.dot(axis))
            };
            let axial = |h: f64| frame(foot + axis * h, axis, u);
            match (*s, circle) {
                (Segment::Line { start: a, end: b }, _) => {
                    let ((ra, ha), (rb, hb)) = (rh(a), rh(b));
                    // PF3464, PF4130: an end that turns in place on a lone bend is its places'
                    // foot on the axis (`turns`), where the end's rims meet: the wall is the
                    // line's own from there (a cone's apex on the axis, a plane's centre), not
                    // the profile line's, which passes the foot by as much as the end stood
                    // short of the axis (a slanted line's cone ended off its rims there)
                    let on_foot = match turning {
                        Turning::InPlace { foot, .. } => foot,
                        _ => [false; 2],
                    };
                    let ra = if on_foot[0] { 0.0 } else { ra };
                    let rb = if on_foot[1] { 0.0 } else { rb };
                    let seg = s;
                    // The outward normal of the line in the profile's plane.
                    let out = place.dir((b.y - a.y, a.x - b.x));
                    if lies_flat(ha, hb, zone) {
                        let z = axis * out.dot(axis).signum();
                        return Ok(Surface::Plane(Plane::new(frame(
                            foot + axis * (0.5 * (ha + hb)),
                            z,
                            u,
                        )?)));
                    }
                    let s = sense(out.dot(u) > 0.0);
                    if (ra - rb).abs() <= zone {
                        return Ok(Surface::Cylinder(Cylinder::new(
                            axial(ha)?,
                            Length::from_mm(0.5 * (ra + rb)),
                            s,
                        )?));
                    }
                    // The frame at the wider end; the cone's height runs along the axis
                    // times the sense (as the revolve's).
                    let ((br, bh), (sr, sh)) = if ra >= rb {
                        ((ra, ha), (rb, hb))
                    } else {
                        ((rb, hb), (ra, ha))
                    };
                    // The cone's apex stands `slant` from the near rim, the circle of radius
                    // `sr` about the axis. Within the check's least pole reach of it
                    // ([`scx_brep::least_pole_reach`]: a use's budget and its edge's) that
                    // rim's pcurve would run along the pole's line, which the check cannot
                    // tell from a dog-leg (PF3373: a triangle's apex a zone to 1.8 zones short
                    // of a lone bend's axis, its rim 1.1 x that from the apex). The same cone
                    // is then written as the revolution of the line (`revolved_rim`), whose
                    // generator keeps off the axis: no pole, its pcurves written out
                    // (`Build::general_wall`). The least reach is the check's only while the
                    // rim and its uses carry no recorded accuracy above the zone, as a
                    // sweep's exact rims do.
                    let slant = sr * fmath::hypot(1.0, (bh - sh) / (br - sr));
                    let pole_reach = scx_brep::least_pole_reach(
                        Resolution::new(Length::from_mm(zone))
                            .ok_or(MakeError::Defect(Defect::Interval))?,
                    );
                    if turning == Turning::No && sr > 0.0 && slant <= pole_reach {
                        return revolved_rim(place, (seg, form), at, foot, axis);
                    }
                    let half_angle = fmath::atan((sr - br) / (s.sign() * (sh - bh)));
                    Ok(Surface::Cone(Cone::new(
                        axial(bh)?,
                        Length::from_mm(br),
                        half_angle,
                        s,
                    )?))
                }
                (_, Some(g)) => {
                    let (cr, ch) = rh(g.centre);
                    let r = g.radius;
                    // An arc ending at a vertex that turns in place (`touch`, PF3346) whose
                    // circle keeps off the axis keeps its exact wall, the ring torus `cr - r`
                    // from it, its end's side a collapsed edge whose accuracy covers that gap.
                    // Snapping it to the horn torus between moved the whole wall by half the
                    // gap, and the volume with it (`e / 2` of the tube). A circle on the axis
                    // to `cr`'s rounding (the placed centre's offset from the foot and its dot
                    // with `u`, within `gamma_8` of the magnitudes they are made of) is the
                    // horn torus; one crossing the axis by less than the zone stays on it.
                    // A wall `turns` snapped (`Snaps`) is the horn torus by that one decision
                    // (PF3539: not read again from `cr - r` here, which could straddle the
                    // zone where the place's own distance did not). Likewise an arc holding
                    // its circle's point nearest the axis whose ends do not turn: the band
                    // (`turns`, `touch`) read that point's distance, the profile's reach, and
                    // left it outside, so its wall is the exact ring torus too (PF3373: a
                    // circle exactly the zone short of a lone bend's axis, outside its open
                    // band, read `cr - r` within the zone to rounding and took the horn torus,
                    // its rims then a zone off it).
                    let snapped = matches!(turning, Turning::Snapped);
                    let toward = place.coords(u * -1.0);
                    // inclusive: an arc ending exactly at that point holds it too
                    let off = (fmath::atan2(toward.1, toward.0) - g.a0).rem_euclid(TAU);
                    let holds = g.sweep >= TAU || off <= g.sweep;
                    let ring = (matches!(turning, Turning::InPlace { .. })
                        || (matches!(turning, Turning::No) && holds))
                        && keeps_off_axis(
                            cr - r,
                            (place.point(g.centre) - Point3::ORIGIN).length()
                                + (foot - Point3::ORIGIN).length()
                                + r,
                        );
                    // a snapped wall whose circle crosses the axis (a spindle torus's arc
                    // ending there, PF6370) has no horn torus near it: its own revolution
                    let horn = (snapped && r - cr <= zone) || ((cr - r).abs() <= zone && !ring);
                    // an end turning in place farther than the zone from the axis
                    let off_pole = match turning {
                        Turning::InPlace { ends, .. } => [s.start(), s.end()]
                            .into_iter()
                            .zip(ends)
                            .any(|(q, on)| on && rh(q).0.abs() > zone),
                        _ => false,
                    };
                    if cr.abs() <= zone && !(snapped && horn) {
                        Ok(Surface::Sphere(Sphere::new(
                            axial(ch)?,
                            Length::from_mm(r),
                            g.sense,
                        )?))
                    } else if (cr > r + zone || ring) && !snapped {
                        Ok(Surface::Torus(Torus::new(
                            axial(ch)?,
                            Length::from_mm(cr),
                            Length::from_mm(r),
                            g.sense,
                        )?))
                    } else if horn {
                        Ok(Surface::Torus(Torus::horn(
                            axial(ch)?,
                            Length::from_mm(0.5 * (cr + r)),
                            g.sense,
                        )?))
                    } else if let Turning::InPlace { piece, .. } = turning
                        && off_pole
                    {
                        // A circle past the axis by more than the zone at a vertex that turns
                        // in place there (PF3346): the profile's lens past the axis turns the
                        // other way round it, through what the rest of the profile sweeps (on
                        // a lone bend the start and end caps both hold the axis chord across
                        // the lens, `2 sqrt(2 r e)` long, and cross there), a body no wall at
                        // the vertex mends. The pin refuses every circle past a lone bend's
                        // axis. Within the zone the horn torus stands in (above). The same
                        // where only the arc's circle crosses the axis, away from the arc,
                        // at a profile corner turning in place on it: that wall is a spindle
                        // torus's piece whose pole the vertex does not hold, so its side
                        // there would be no collapsed edge either.
                        let radius = rh(Point2::ORIGIN).0;
                        Err(MakeError::Refused(Refusal::TightArc {
                            piece,
                            radius,
                            reach: radius + (r - cr),
                        }))
                    } else {
                        // A spindle torus's arc (its circle crosses the axis outside the
                        // arc, which is clear of the axis or ends on it): the exact
                        // revolution of the arc's rational quadratic form about the axis, as
                        // the pin's B-spline surface swept from the arc's NURBS (#22569
                        // cusp_block cut 3; PF1604). No torus holds it. An end on the axis is
                        // the revolution's pole, which the wall's loop passes by a collapsed
                        // edge (`general_wall`, PF6370).
                        // both rims circles: the sections rigid (no mitre's ellipse)
                        let spindle = if to.rigid {
                            Spindle::of(from, g)?
                        } else {
                            None
                        };
                        let Some(spindle) = spindle else {
                            return Err(MakeError::Unsupported(Unsupported::SpindleTorus { at }));
                        };
                        if let Turning::InPlace { piece, ends, .. } = turning {
                            let radius = rh(Point2::ORIGIN).0;
                            for (q, on) in [s.start(), s.end()].into_iter().zip(ends) {
                                if let Some(r) = on
                                    .then(|| spindle.overshoot(place.point(q), (foot, u), zone))
                                    .flatten()
                                {
                                    return Err(MakeError::Refused(Refusal::TightArc {
                                        piece,
                                        radius,
                                        reach: radius - r,
                                    }));
                                }
                            }
                        }
                        revolution(spindle.generator, foot, axis)
                    }
                }
                _ => Err(MakeError::Unsupported(Unsupported::Segment(at))),
            }
        }
    }
}

/// The wall a tilted section's line from `pa` to `pb` (its outward normal in the section
/// `out`) sweeps about the line through `foot` along the unit `axis`, where it is a kind:
/// the plane square to the axis through a line whose ends' heights along it agree within
/// `zone`, its front the side `out` leans to along the axis; the cylinder about the axis
/// through a line whose ends' distances from it, square to it, agree within `zone`, its
/// front outward where `out` leans away from the axis. `None` for a skew line (the
/// revolution's hyperboloid, [`revolved_rim`]) or an `out` square to the axis or the radial.
fn tilted_line_wall(
    [pa, pb]: [Point3; 2],
    out: Vec3,
    (foot, axis): (Point3, Vec3),
    zone: f64,
) -> Result<Option<Surface>, MakeError> {
    let frame = |o: Point3, z: Vec3, x: Vec3| {
        Frame::new(o, z, x).ok_or(MakeError::Defect(Defect::PlaneFrame))
    };
    let (va, vb) = (pa - foot, pb - foot);
    let (ha, hb) = (va.dot(axis), vb.dot(axis));
    let (wa, wb) = (va - axis * ha, vb - axis * hb);
    let lean = out.dot(axis);
    if lies_flat(ha, hb, zone) && lean != 0.0 {
        let Some(x) = wa.normalized().or_else(|| wb.normalized()) else {
            return Ok(None);
        };
        return Ok(Some(Surface::Plane(Plane::new(frame(
            foot + axis * (0.5 * (ha + hb)),
            axis * lean.signum(),
            x.as_vec(),
        )?))));
    }
    let (ra, rb) = (wa.length(), wb.length());
    let Some(radial) = wa.normalized() else {
        return Ok(None);
    };
    let away = out.dot(radial.as_vec());
    if (wa - wb).length() <= zone && away != 0.0 {
        let sense = if away > 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        return Ok(Some(Surface::Cylinder(Cylinder::new(
            frame(foot + axis * ha, axis, radial.as_vec())?,
            Length::from_mm(0.5 * (ra + rb)),
            sense,
        )?)));
    }
    Ok(None)
}

/// The exact revolution about the line through `foot` along `axis` of segment `s` placed by
/// `place` ([`nurbs_rim`]), run against the segment so the surface's normal is the wall's
/// front: a tilted section's segment on an arc piece (kc-make7), and a profile arc whose
/// circle crosses the axis outside it (a spindle torus's arc, PF1604).
fn revolved_rim(
    place: &Place,
    form: (&Segment, Option<&NurbsCurve<3>>),
    at: SegmentRef,
    foot: Point3,
    axis: Vec3,
) -> Result<Surface, MakeError> {
    revolution(nurbs_rim(place, form, at)?.reversed(), foot, axis)
}

/// The exact revolution of `generator` over its domain about the line through `foot` along
/// `axis`.
fn revolution(generator: NurbsCurve<3>, foot: Point3, axis: Vec3) -> Result<Surface, MakeError> {
    let range = generator.domain();
    let defect =
        |e: ProceduralError| MakeError::Defect(Defect::Surface(SurfaceError::Procedural(e)));
    let rev =
        Revolution::new(&Curve::Nurbs(Arc::new(generator)), range, foot, axis).map_err(defect)?;
    Ok(Surface::Procedural(Arc::new(
        Procedural::new(rev).map_err(defect)?,
    )))
}

/// Profile arc `g`'s curve in the section `place` and its interval from the arc's
/// counter-clockwise first end: a circle in a station's section, an ellipse in a mitre's. For
/// `horn`, the horn torus its wall is on, that torus's own circle there (PF3569).
fn arc_curve(
    place: &Place,
    g: &Arc2,
    horn: Option<&Surface>,
) -> Result<(Curve, Extent1d), MakeError> {
    let mut centre = place.point(g.centre);
    Ok(if place.rigid {
        let mut radius = g.radius;
        if let Some(Surface::Torus(t)) = horn {
            (centre, radius) = horn_circle(t, centre)?;
        }
        let frame = Frame::new(centre, place.ex.cross(place.ey), place.dir(g.from))
            .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        let interval = Extent1d::new(0.0, g.sweep).ok_or(MakeError::Defect(Defect::Interval))?;
        (
            Curve::Circle(Circle::new(frame, Length::from_mm(radius), Sense::Forward)?),
            interval,
        )
    } else {
        // The principal axes: the profile directions the placement keeps
        // square, the eigenvectors of its Gram matrix.
        let (g11, g12, g22) = (
            place.ex.dot(place.ex),
            place.ex.dot(place.ey),
            place.ey.dot(place.ey),
        );
        let psi = 0.5 * fmath::atan2(2.0 * g12, g11 - g22);
        let (c, s) = (fmath::cos(psi), fmath::sin(psi));
        let (ax, ay) = (place.dir((c, s)), place.dir((-s, c)));
        let frame =
            Frame::new(centre, ax.cross(ay), ax).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        let t0 = g.a0 - psi;
        let interval =
            Extent1d::new(t0, t0 + g.sweep).ok_or(MakeError::Defect(Defect::Interval))?;
        (
            Curve::Ellipse(Ellipse::new(
                frame,
                Length::from_mm(g.radius * ax.length()),
                Length::from_mm(g.radius * ay.length()),
                Sense::Forward,
            )?),
            interval,
        )
    })
}

/// A spindle torus's arc on an arc piece (PF1604): its wall's generator, the exact NURBS form
/// of the circle of the arc's rim edge in the piece's start section (as [`Build::rim`] writes
/// it: a circle in the section's plane from the arc's counter-clockwise first end, over
/// `[0, sweep]`), run against the segment so the revolution's normal is the wall's front.
/// The form's parameter is its [`Arcs`] parameter of the circle's angle ([`FormMap::Arcs`]),
/// so each rim edge's pcurve on the wall is an angle line in `v`.
struct Spindle {
    /// The form, over its domain: `v_start` at its max, the segment's start.
    generator: NurbsCurve<3>,
    /// The form's arcs.
    arcs: Arcs,
    /// The circle's radius.
    radius: f64,
    /// How the generator circle's angle runs against the rim edge's parameter `t`: `-t`
    /// ([`Sense::Reversed`]) for a counter-clockwise arc, `t` for a clockwise one.
    sense: Sense,
}

impl Spindle {
    /// The generator of arc `g` in the rigid section `place`; `None` for a section that is
    /// not rigid (a mitre, whose rim is an ellipse).
    fn of(place: &Place, g: &Arc2) -> Result<Option<Self>, MakeError> {
        if !place.rigid {
            return Ok(None);
        }
        let frame = Frame::new(
            place.point(g.centre),
            place.ex.cross(place.ey),
            place.dir(g.from),
        )
        .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        let sense = g.sense.reversed();
        let circle = Curve::Circle(Circle::new(frame, Length::from_mm(g.radius), sense)?);
        let over = match sense {
            Sense::Forward => Extent1d::new(0.0, g.sweep),
            Sense::Reversed => Extent1d::new(-g.sweep, 0.0),
        }
        .ok_or(MakeError::Defect(Defect::Interval))?;
        let form = circle.nurbs_form(over)?;
        let FormMap::Arcs(arcs) = form.map else {
            return Err(MakeError::Defect(Defect::Interval));
        };
        Ok(Some(Self {
            generator: Arc::unwrap_or_clone(form.curve),
            arcs,
            radius: g.radius,
            sense,
        }))
    }

    /// Where the generator's own end nearest `vertex`, a vertex turning in place on the axis
    /// through `foot` square to `u`, does not end there: its distance from the axis along `u`,
    /// where that is past the axis by more than the end's rounding (`gamma_32` of the
    /// magnitudes, as [`rail_length`] reads a circle's samples), so that the revolution has a
    /// pole inside its wall, or where the end is farther than `zone` from the vertex. `None`
    /// for an end that holds (PF6370).
    fn overshoot(&self, vertex: Point3, (foot, u): (Point3, Vec3), zone: f64) -> Option<f64> {
        let points = self.generator.points();
        let end = [points.first(), points.last()]
            .into_iter()
            .flatten()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .min_by(|a, b| a.distance(vertex).total_cmp(&b.distance(vertex)))?;
        let r = (end - foot).dot(u);
        let magnitudes =
            (end - Point3::ORIGIN).length() + (foot - Point3::ORIGIN).length() + self.radius;
        let held = r >= -gamma(32) * magnitudes && end.distance(vertex) <= zone;
        (!held).then_some(r)
    }
}

/// The wall of segment `s` on a line piece along `t` for a section tilted from it (the
/// oblique open chain, kc-make6): a line's the plane through it and `t`, front right of its
/// travel as the square wall's; any curve's the ruled surface from its exact form in the
/// start section `from` to its form in the end section `to` (an arc's rational quadratic
/// pieces, [`arc_nurbs`]): both are affine images of the profile with the same weights, so
/// each ruling is the piece's direction and the surface is the oblique extrusion, which for
/// an arc is an elliptic cylinder, not the square wall's circular one.
fn oblique_wall(
    place: &Place,
    [from, to]: [&Place; 2],
    t: Vec3,
    (s, form): (&Segment, Option<&NurbsCurve<3>>),
    at: SegmentRef,
) -> Result<Surface, MakeError> {
    let rims = match *s {
        _ if form.is_some() => [
            general_rim(from, (s, form), at)?,
            general_rim(to, (s, form), at)?,
        ],
        Segment::Line { start: a, end: b } => {
            let along = place.dir((b.x - a.x, b.y - a.y));
            let frame = Frame::new(place.point(a), along.cross(t), along)
                .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
            return Ok(Surface::Plane(Plane::new(frame)));
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let rim = |p: &Place| arc_nurbs(centre, start, end, sense, &|q| p.point(q));
            [rim(from)?, rim(to)?]
        }
        // a whole circle: its rational quadratic quarter arcs from its seam round to it
        // (PF4644, the pin's `create_linear_sweep` of the circle's own NURB)
        Segment::Circle { .. } => [
            nurbs_rim(from, (s, None), at)?,
            nurbs_rim(to, (s, None), at)?,
        ],
        _ if s.is_general() => [
            general_rim(from, (s, form), at)?,
            general_rim(to, (s, form), at)?,
        ],
        _ => return Err(MakeError::Unsupported(Unsupported::Segment(at))),
    };
    let [a, b] = &rims;
    Ok(face_surface(Arc::new(ruled_net([a, b], [0.0, 1.0])?)))
}

/// A general segment placed by `place` (a rigid station or a mitre, both affine) as the exact
/// NURBS curve it is ([`segment_nurbs`]), running the segment's way: the rim edge in that
/// section, and on a line piece the ruled wall's iso curve to the bit.
///
/// A joined run (`form`, PF2611) is its one B-spline placed: an affine map of a NURBS curve
/// moves its control points and keeps its weights and knots, so every section's rim is exact
/// and all share one knot vector.
fn general_rim(
    place: &Place,
    (s, form): (&Segment, Option<&NurbsCurve<3>>),
    at: SegmentRef,
) -> Result<NurbsCurve<3>, MakeError> {
    let Some(c) = form else {
        return segment_nurbs(s, &|q| place.point(q).to_array(), at);
    };
    let points = c
        .points()
        .iter()
        .map(|&[x, y, _]| place.point(Point2::new(x, y)).to_array())
        .collect();
    Ok(NurbsCurve::new(
        c.knot_vector().clone(),
        points,
        c.weights().map(<[f64]>::to_vec),
    )
    .map_err(scx_curve::CurveError::Nurbs)?)
}

/// Segment `s` placed by `place` as the exact NURBS curve it is, running its way: a line's
/// degree-1 form over `[0, 1]`, an arc's rational quadratic pieces ([`arc_nurbs`]), any other
/// curve's [`general_rim`]. An oblique section's rims next to an arc piece and the generator
/// of its revolved walls (kc-make7), so each rim is the wall's iso curve to the bit.
fn nurbs_rim(
    place: &Place,
    (s, form): (&Segment, Option<&NurbsCurve<3>>),
    at: SegmentRef,
) -> Result<NurbsCurve<3>, MakeError> {
    if form.is_some() {
        return general_rim(place, (s, form), at);
    }
    match *s {
        Segment::Line { start, end } => {
            let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])
                .map_err(scx_curve::CurveError::Nurbs)?;
            let pts = vec![place.point(start).to_array(), place.point(end).to_array()];
            Ok(NurbsCurve::new(k, pts, None).map_err(scx_curve::CurveError::Nurbs)?)
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => arc_nurbs(centre, start, end, sense, &|q| place.point(q)),
        Segment::Circle {
            centre,
            radius,
            seam,
            sense,
        } => {
            let p = Point2::new(centre.x + radius * seam.x, centre.y + radius * seam.y);
            arc_nurbs(centre, p, p, sense, &|q| place.point(q))
        }
        _ => general_rim(place, (s, None), at),
    }
}

/// Whether an arc piece about the unit `axis` through `centre` revolves the open `chain`,
/// placed rigidly at `at` with the unit `ex, ey` square, into walls that do not fold (kc-make9, KC-18): the cases the
/// one-sign rule ([`super::along::one_way`]) refuses though the walls are embedded.
///
/// A turn of less than a whole one about the axis sweeps each point round its circle, so
/// the walls are embedded when no two points of the chain share a circle (the same axial
/// height and radius) and none lies on the axis. The walls of the pieces beside it are not read:
/// they are asked once the sheet is made ([`crossing::turned_back`]). Each circle meets the chain's plane at most
/// twice, the two points mirror images across the line `F` where the turn carries points
/// along the plane (the one-sign rule's zero rate): `F` holds the plane's points nearest the
/// axis at each height. So the plane folded onto one side of `F` (the far side reflected
/// across it) is the half-plane of (height, radius) itself, and the walls are embedded
/// exactly when the folded chain is simple: lines and arcs are cut where they cross `F` and
/// the far pieces reflected, closed form, then held to [`Polycurve::new`]'s checks (no two
/// segments crossing or touching away from a shared joint, at the resolution). A chain
/// crossing `F` square folds onto itself and touches, refused; one crossing it obliquely
/// folds to a corner on `F`. The axis meets the plane on `F` (or misses it); a point `d` from
/// that meeting in the plane is at least `d |n . a|` from the axis, which must pass the
/// zone, and a plane along the axis must stand clear of it by the zone. A cubic or other
/// general segment is not decided (`false`, the refusal kept).
pub(super) fn unfolded(
    chain: &[Segment],
    (at, ex, ey): (Point3, Vec3, Vec3),
    centre: Point3,
    axis: Vec3,
    res: Resolution,
    zone: f64,
) -> bool {
    let n = ex.cross(ey);
    let Some(l) = n.cross(axis).normalized() else {
        return false;
    };
    let l = l.as_vec();
    // `h` the signed distance from `F` in the plane (`g` the unit across it, in the plane)
    let g = Vec2::new(l.dot(ex), l.dot(ey));
    let h0 = (at - centre).dot(l);
    let h = |q: Point2| h0 + g.x * q.x + g.y * q.y;
    let mirror = |q: Point2| {
        let d = 2.0 * h(q);
        Point2::new(q.x - d * g.x, q.y - d * g.y)
    };
    let mut folded = Vec::with_capacity(chain.len() + 2);
    let mut put = |s: Segment, mid: Point2| {
        folded.push(match s {
            _ if h(mid) >= 0.0 => s,
            Segment::Line { start, end } => Segment::line(mirror(start), mirror(end)),
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => Segment::arc(mirror(centre), mirror(start), mirror(end), sense.reversed()),
            _ => s,
        });
    };
    let mut near_axis = f64::INFINITY;
    // where the axis meets the plane (far off for one along it, then unused)
    let na = n.dot(axis);
    let meets = centre + axis * (n.dot(at - centre) / na);
    let axis_at = Point2::new((meets - at).dot(ex), (meets - at).dot(ey));
    for s in chain {
        match *s {
            Segment::Line { start, end } => {
                let (a, b) = (h(start), h(end));
                let d = end - start;
                near_axis =
                    near_axis.min(scx_num::line::distance_to_segment_2d(axis_at, start, end));
                if a.abs() > zone && b.abs() > zone && (a < 0.0) != (b < 0.0) {
                    let m = start + d * (a / (a - b));
                    put(Segment::line(start, m), start.midpoint(m));
                    put(Segment::line(m, end), m.midpoint(end));
                } else {
                    put(*s, start.midpoint(end));
                }
            }
            Segment::Arc {
                centre: c,
                start,
                end,
                sense,
            } => {
                let r = start.distance(c);
                let way = if sense == Sense::Forward { 1.0 } else { -1.0 };
                let angle = |q: Point2| fmath::atan2(q.y - c.y, q.x - c.x);
                let a0 = angle(start);
                let span = (way * (angle(end) - a0)).rem_euclid(TAU);
                let at = |u: f64| {
                    let t = a0 + way * u;
                    Point2::new(c.x + r * fmath::cos(t), c.y + r * fmath::sin(t))
                };
                // nearest the axis's meeting: the arc's point toward it, else an end
                let toward = (way * (angle(axis_at) - a0)).rem_euclid(TAU);
                near_axis = near_axis
                    .min(start.distance(axis_at))
                    .min(end.distance(axis_at));
                if toward < span {
                    near_axis = near_axis.min((c.distance(axis_at) - r).abs());
                }
                // where the circle crosses `F`: `h(c) + r (g . dir) = 0`
                let mut cuts: Vec<f64> = Vec::with_capacity(2);
                let k = -h(c) / r;
                if k.abs() < 1.0 {
                    let (gamma, delta) = (fmath::atan2(g.y, g.x), fmath::acos(k));
                    for t in [gamma - delta, gamma + delta] {
                        let u = (way * (t - a0)).rem_euclid(TAU);
                        if r * u > zone && r * (span - u) > zone {
                            cuts.push(u);
                        }
                    }
                }
                cuts.sort_by(f64::total_cmp);
                let mut from = (0.0, start);
                for u in cuts.into_iter().chain([span]) {
                    let to = if u == span { end } else { at(u) };
                    put(Segment::arc(c, from.1, to, sense), at(0.5 * (from.0 + u)));
                    from = (u, to);
                }
            }
            _ => return false,
        }
    }
    if Polycurve::new(folded, res).is_err() {
        return false;
    }
    // clear of the axis: by the meeting's distance, or the plane's along it
    let clear = if na.abs() > f64::EPSILON {
        near_axis * na.abs()
    } else {
        n.dot(at - centre).abs()
    };
    clear > zone
}

/// The arc pieces of `path` that carry the open sweep's `chain`, leaning in `plane`, across its
/// carried plane other than one way with the pieces before them (`along::one_way`): [`unfolded`]
/// alone let them through, and it reads the arc's own walls only (issue 3921). None for a chain
/// square to the path.
///
/// The sign a run begins with after a corner is the way its line past the corner would carry the
/// chain (a run is swept with such a lead), and so is a closed path's that has a corner: its first
/// run may begin before the path's start.
///
/// `pay` takes the work: a unit for each piece, and one for each segment at each piece.
///
/// # Errors
///
/// A [`Defect`] when a station does not place; as `pay`.
pub(super) fn carried_back_at(
    chain: &Polycurve,
    plane: &Frame,
    path: &Path,
    res: Resolution,
    pay: &mut dyn FnMut(u64) -> Result<(), MakeError>,
) -> Result<Vec<usize>, MakeError> {
    // square to the path, well within what the walls take for square: nothing more is read
    let tilt = |t: Vec3| (*plane.z() - t).length();
    if super::placed::start_of(path).is_some_and(|(_, t)| tilt(t) <= 0.5 * G1_TANGENTS) {
        return Ok(Vec::new());
    }
    pay(1 + path.joints().count() as u64)?;
    let stations = joint_stations(path)?;
    let leans = |s: &Station| tilt(s.tangent.as_vec()) > G1_TANGENTS;
    if !stations.first().is_some_and(leans) {
        return Ok(Vec::new());
    }
    let round = path.is_closed(res) && path.joints().any(|(.., c)| c.is_some());
    let segments = chain.segments();
    let mut back = Vec::new();
    let mut sign = 0.0;
    for (i, ((piece, f, corner), station)) in path.joints().zip(&stations).enumerate() {
        pay(segments.len() as u64)?;
        let place = Place::station(station, *plane.x(), *plane.y());
        let normal = place.ex.cross(place.ey);
        // the sheet is made: what the rule refuses here is told by the answer alone
        let line = |from: Point3, to: Point3| {
            super::along::one_way(&Piece::Line { from, to }, normal, (&[], &[]), 0.0, f).ok()
        };
        if corner.is_some() || (i == 0 && round) {
            sign = line(station.at, station.at + station.tangent.as_vec()).unwrap_or(0.0);
        }
        match *piece {
            Piece::Line { from, to } => sign = line(from, to).unwrap_or(sign),
            Piece::Arc { .. } => {
                let mut hull = Vec::with_capacity(3 * segments.len());
                for (k, s) in segments.iter().enumerate() {
                    let at = given(LoopId::Outer, false, segments.len(), k);
                    let c = nurbs_rim(&place, (s, None), at)?;
                    hull.extend(c.points().iter().map(|&[x, y, z]| Point3::new(x, y, z)));
                }
                let tips: Vec<Point3> = match (chain.closed(), segments.first(), segments.last()) {
                    (false, Some(a), Some(b)) => vec![place.point(a.start()), place.point(b.end())],
                    _ => Vec::new(),
                };
                super::along::without_tips(&mut hull, &tips);
                match super::along::one_way(piece, normal, (&hull, &tips), sign, f) {
                    Ok(s) => sign = s,
                    Err(_) => back.push(i),
                }
            }
            Piece::Helix { .. } => {}
        }
    }
    Ok(back)
}

/// Points of segment `s`, placed by `place`, among which a turn about `axis` carries one the most
/// and one the least across the section's plane: its ends and, of an arc, the places farthest
/// each way across the axis in that plane, where the rate is linear; of a curve of another kind its
/// control points, whose rates bound it. An arc's control points would reach past it, by as much
/// as its seam lies askew.
fn most_across(
    place: &Place,
    s: &Segment,
    axis: Vec3,
    at: SegmentRef,
) -> Result<Vec<Point3>, MakeError> {
    let Some(g) = arc2(s) else {
        let c = nurbs_rim(place, (s, None), at)?;
        return Ok(c.points().iter().map(|&q| Point3::from_array(q)).collect());
    };
    let mut out = vec![place.point(s.start()), place.point(s.end())];
    let n = place.ex.cross(place.ey);
    // a plane square to the axis is carried along itself, at no rate anywhere
    if let Some(l) = n.cross(axis).normalized() {
        for l in [l.as_vec(), -l.as_vec()] {
            if within(
                fmath::atan2(l.dot(place.ey), l.dot(place.ex)),
                g.a0,
                g.sweep,
            ) {
                out.push(place.point(g.centre) + l * g.radius);
            }
        }
    }
    Ok(out)
}

/// [`most_across`] of every segment of the region `profile` placed at `(at, ex, ey)`, for the
/// procedural walls (module `along`).
///
/// # Errors
///
/// As [`nurbs_rim`].
pub(super) fn region_across(
    profile: Profile<'_>,
    (at, ex, ey): (Point3, Vec3, Vec3),
    axis: Vec3,
) -> Result<Vec<Point3>, MakeError> {
    let rigid = true;
    let place = Place { at, ex, ey, rigid };
    let mut out = Vec::new();
    for (segments, turned, id) in profile.loops() {
        for (i, s) in segments.iter().enumerate() {
            let at = given(id, turned, segments.len(), i);
            out.extend(most_across(&place, s, axis, at)?);
        }
    }
    Ok(out)
}

/// The hull of the profile's loops placed by `place`: each line's ends and each curve's
/// control points (positive weights, so the curve lies in their hull).
fn placed_hull(loops: &[Lp], place: &Place) -> Result<Vec<Point3>, MakeError> {
    let mut hull = Vec::new();
    for lp in loops {
        for (i, s) in lp.segments.iter().enumerate() {
            let c = nurbs_rim(place, (s, lp.form(i)), lp.at(i))?;
            hull.extend(c.points().iter().map(|&[x, y, z]| Point3::new(x, y, z)));
        }
    }
    Ok(hull)
}

/// A profile arc's or circle's circle: counter-clockwise from `from` (the offset of its
/// counter-clockwise-first end from the centre, at angle `a0`) over `sweep`, the radius
/// the mean of its ends' distances; `sense` the segment's.
#[derive(Debug, Clone, Copy)]
pub(super) struct Arc2 {
    pub(super) centre: Point2,
    pub(super) radius: f64,
    from: (f64, f64),
    pub(super) a0: f64,
    pub(super) sweep: f64,
    pub(super) sense: Sense,
}

impl Arc2 {
    /// The arc from `start` to `end` about `centre`, on the circle of `radius` or, for `None`,
    /// of the mean of its ends' distances.
    fn between(
        centre: Point2,
        [start, end]: [Point2; 2],
        sense: Sense,
        radius: Option<f64>,
    ) -> Self {
        let (first, last) = match sense {
            Sense::Forward => (start, end),
            Sense::Reversed => (end, start),
        };
        let u = (first.x - centre.x, first.y - centre.y);
        let w = (last.x - centre.x, last.y - centre.y);
        let mut sweep = fmath::atan2(u.0 * w.1 - u.1 * w.0, u.0 * w.0 + u.1 * w.1);
        if sweep <= 0.0 {
            sweep += TAU;
        }
        Self {
            centre,
            radius: radius
                .unwrap_or_else(|| 0.5 * (fmath::hypot(u.0, u.1) + fmath::hypot(w.0, w.1))),
            from: u,
            a0: fmath::atan2(u.1, u.0),
            sweep,
            sense,
        }
    }
}

pub(super) fn arc2(s: &Segment) -> Option<Arc2> {
    match *s {
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Some(Arc2::between(centre, [start, end], sense, None)),
        Segment::Circle {
            centre,
            radius,
            seam,
            sense,
        } => Some(if seam == UnitVec2::X {
            Arc2 {
                centre,
                radius,
                from: (radius, 0.0),
                a0: 0.0,
                sweep: TAU,
                sense,
            }
        } else {
            Arc2 {
                centre,
                radius,
                from: (radius * seam.x, radius * seam.y),
                a0: fmath::atan2(seam.y, seam.x),
                sweep: TAU,
                sense,
            }
        }),
        _ => None,
    }
}

/// Whether the direction at angle `phi` lies strictly inside the counter-clockwise arc from
/// angle `a0` over `sweep`.
pub(super) fn within(phi: f64, a0: f64, sweep: f64) -> bool {
    let off = (phi - a0).rem_euclid(TAU);
    off > 0.0 && off < sweep
}

/// The axis (a point on it and its direction) of a lone bend: an open path whose pieces are
/// all arcs about one axis line ([`one_axis_run`], the first piece's; `reach` the profile's
/// farthest from the path, [`farthest`]), each turn's caps then in planes through it. `None`
/// for any other path, and for a closed one.
pub(super) fn lone_axis(
    path: &Path,
    closed: bool,
    zone: f64,
    reach: f64,
) -> Option<(Point3, Vec3)> {
    let mut joints = path.joints();
    let Some((first @ &Piece::Arc { centre, axis, .. }, ..)) = joints.next() else {
        return None;
    };
    let rest = path.joints().count() - 1;
    (!closed && one_axis_run(first, joints.map(|(p, ..)| p), zone, reach) == rest)
        .then_some((centre, axis.as_vec()))
}

/// How far arc piece `b`'s turn about its own axis line can put a place it sweeps from where
/// the same turn about arc piece `a`'s axis line puts it, with the largest coordinate of the
/// pieces' centres and starts (the size their rounding is at). `None` where either is not
/// an arc.
///
/// A place `q` that `b` sweeps lies within `reach` (the profile's farthest from the path)
/// of `b`'s circle, so within `|start_b - d| + |d - c| + reach` of `a`'s centre `c` (`d`
/// `b`'s). Turned by `phi` about `b`'s line (`d`, direction `y`) instead of `a`'s (`c`, `x`,
/// signed nearer `y`, either way round it): `R_y (q - d) + d - R_x (q - c) - c =
/// (R_y - R_x)(q - c) + (R_y - I)(c - d)`. For every `phi` up to `b`'s turn `theta`,
/// `|R_y - R_x| <= 2 sin(min(theta, pi) / 2) |y - x|` and `|(R_y - I) v|` is at most that
/// sine times `v`'s distance off `y`: the bound is `2 sin(min(theta, pi) / 2)` times that
/// distance of `c - d` plus `|y - x|` times the lever above (sweep-bend-fix-1 FIX 1: the
/// first form, the distances unscaled, was up to twice under it at a half turn).
pub(super) fn drift(a: &Piece, b: &Piece, reach: f64) -> Option<(f64, f64)> {
    let (
        &Piece::Arc {
            centre: c,
            axis: x,
            start: s,
            ..
        },
        &Piece::Arc {
            centre: d,
            axis: y,
            start: t,
            angle,
        },
    ) = (a, b)
    else {
        return None;
    };
    let (x, y) = (x.as_vec(), y.as_vec());
    let chord = (y - x).length().min((y + x).length());
    let w = c - d;
    let off = (w - y * w.dot(y)).length();
    let lever = (t - d).length() + w.length() + reach;
    let size = [c, d, s, t]
        .iter()
        .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
        .fold(0.0, f64::max);
    let sine = 2.0 * fmath::sin(0.5 * angle.abs().min(PI));
    Some((sine * (off + chord * lever), size))
}

/// How many of the pieces `rest`, which follow arc piece `first` in order, turn with it about
/// `first`'s axis line (either way round it) as one run: while the [`drift`]s of each from
/// `first`'s axis, summed along the run, stay within the coincidence reach of two places held
/// to the zone (`scx_num::tol::zone_reach_3d`: the zone and the rounding of copies at the
/// run's size). Each turn is rigid and starts where the one before left the place, so the
/// drifts add: every place the run sweeps then lies within that reach of where the run's turns
/// about `first`'s axis put it. 0 where `first` is not an arc; a piece that is not one ends
/// the run.
///
/// PF3388: compared bit for bit, a second arc on the same axis whose centre was moved along
/// it, or whose axis was tilted, by 1e-15 was not one run, and a lone bend fell back to the
/// pin's band. A closed path's first and last pieces, made apart (a path starting mid-bend:
/// about 6e-15 apart on a rounded square), are read the same way ([`capped`]).
/// sweep-bend-fix-1 FIX 1: each piece was compared with `first` alone, so drifts under the
/// reach each added up past it along a run.
pub(super) fn one_axis_run<'p>(
    first: &Piece,
    rest: impl IntoIterator<Item = &'p Piece>,
    zone: f64,
    reach: f64,
) -> usize {
    let (mut spent, mut size) = (0.0_f64, 0.0_f64);
    let mut n = 0;
    for p in rest {
        let Some((d, s)) = drift(first, p, reach) else {
            break;
        };
        spent += d;
        size = size.max(s);
        // a NaN drift (a degenerate piece) ends the run too
        if spent.is_nan() || spent > zone_reach_3d(Length::from_mm(zone), size).mm() {
            break;
        }
        n += 1;
    }
    n
}

/// How an arc piece's run of arcs about its one axis (one centre, one axis line, as
/// [`lone_axis`] reads them) ends ([`capped`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Cap {
    /// No arc.
    None,
    /// A wall at both ends: a stretch (or a closed path's next run) either side; the run
    /// turns `turn` in all (PF3371).
    Walls {
        /// The run's whole turn.
        turn: f64,
        /// Whether the run goes round the whole of a closed path about its one axis (a
        /// torus): no stretch either side holds a corner, and its vertex keeps its place at
        /// the start (`turns`).
        whole: bool,
    },
    /// A cap at each end: a lone bend ([`lone_axis`]); the run turns `turn` in all.
    Lone {
        /// The run's whole turn.
        turn: f64,
    },
    /// A cap at one end of the open path, a wall at the other; the run turns `turn` in all
    /// (PF3340).
    End {
        /// The run's whole turn.
        turn: f64,
    },
}

impl Cap {
    /// Whether the run has a cap at either end.
    pub(super) fn any(self) -> bool {
        matches!(self, Self::Lone { .. } | Self::End { .. })
    }
}

/// For each piece of `path` (by its index in [`Path::joints`]), how its run of arcs about its
/// axis ends ([`Cap`]): at a cap where it reaches an end of the open path, else at walls
/// ([`Cap::Walls`], every arc of a closed path; a run round the whole of a closed path turns
/// all of it). [`Cap::None`] for a line.
pub(super) fn capped(path: &Path, closed: bool, zone: f64, reach: f64) -> Vec<Cap> {
    let pieces: Vec<Piece> = path.joints().map(|(p, ..)| *p).collect();
    let n = pieces.len();
    // the pieces from `hi` on that turn with piece `lo` about its one axis line
    // ([`one_axis_run`], the drifts summed along the run)
    let run = |lo: usize, rest: &mut dyn Iterator<Item = &Piece>| {
        pieces
            .get(lo)
            .map_or(0, |first| one_axis_run(first, rest, zone, reach))
    };
    let turn = |lo: usize, hi: usize| -> f64 {
        pieces
            .get(lo..hi)
            .into_iter()
            .flatten()
            .map(|p| match p {
                Piece::Arc { angle, .. } => angle.abs(),
                _ => 0.0,
            })
            .sum()
    };
    let mut out = vec![Cap::None; n];
    // each run `lo..hi` of arcs about one axis, once
    let mut runs = Vec::new();
    let mut lo = 0;
    while lo < n {
        let arc = matches!(pieces.get(lo), Some(Piece::Arc { .. }));
        let hi = lo + 1 + run(lo, &mut pieces.iter().skip(lo + 1));
        let cap = match (arc, closed, lo == 0, hi == n) {
            (false, ..) => Cap::None,
            (true, true, ..) | (true, false, false, false) => Cap::Walls {
                turn: turn(lo, hi),
                whole: closed && lo == 0 && hi == n,
            },
            (true, false, true, true) => Cap::Lone { turn: turn(lo, hi) },
            (true, false, ..) => Cap::End { turn: turn(lo, hi) },
        };
        runs.push((lo, hi, cap));
        lo = hi;
    }
    // A closed path's run through its start: its first and last runs are one where their
    // arcs share the axis, the drifts summed over the joined run from the last run's first
    // piece ([`one_axis_run`]: their centres and axes come from pieces made apart).
    // (The band is read before the vertices that turn in place are known (`touch` reads
    // it), so the run cannot be taken from the flagged run `turns` walks.)
    if let (
        true,
        [
            (_, h0, Cap::Walls { turn: t0, .. }),
            ..,
            (l1, _, Cap::Walls { turn: t1, .. }),
        ],
    ) = (closed, &runs[..])
        && run(
            *l1,
            &mut pieces.iter().skip(*l1 + 1).chain(pieces.iter().take(*h0)),
        ) == n - *l1 - 1 + *h0
    {
        let joined = Cap::Walls {
            turn: *t0 + *t1,
            whole: false,
        };
        let (h0, l1) = (*h0, *l1);
        for (lo, hi, cap) in &mut runs {
            if *hi <= h0 || *lo >= l1 {
                *cap = joined;
            }
        }
    }
    for (lo, hi, cap) in runs {
        out.get_mut(lo..hi)
            .into_iter()
            .flatten()
            .for_each(|c| *c = cap);
    }
    out
}

/// The corner band about an arc piece's axis of `radius`: within it a profile vertex turns
/// about the axis in place (#23447, #23517), the larger of the zone and the pin's corner
/// band for the radius, `zone_for_size(radius) √2`.
///
/// A lone bend ([`Cap::Lone`]) has no walls either side to take the turned vertex's move,
/// which collapses the profile's strip past the axis (or fills its crease short of it) over
/// the whole bend: its band is the zone, so only what is thinner than the resolution is
/// collapsed (12-10 ruling (e), PF3274); from the zone on, it sweeps by sides past the axis
/// ([`super::bent`]) and as it is short of it, except for a profile reaching the axis only
/// by vertices between lines ([`lone_short`], PF3464).
///
/// A bend with a cap at one end and a wall at the other ([`Cap::End`], PF3340): the cap lies
/// in a plane through the axis and the wall's line through the vertex's place there stands
/// off the axis by the reach `e` past or short of it, so the truth has a step between them
/// (the section's strip from the axis to the place, `e` wide, past the axis; the inner
/// wall's sliver of the cylinder of radius `e`, short of it), which turning the vertex in
/// place collapses. Within the zone of the axis that step is under the resolution. Beyond
/// it, the step stands at most the chord of the vertex's turn `theta` off the body turning
/// it in place builds (`e sin theta <= 2 e sin(theta / 2)`, the turned places' spread): the
/// band is as far as that chord stays under the zone, `zone / (2 sin(min(theta, pi) / 2))`,
/// and never below the zone (one law over every turn, PF5163: the pin's band for the radius
/// no longer caps it). That reach is also where the true route's own geometry goes under
/// the resolution (the side past the axis turning less than the zone, the inner wall's edge
/// shorter than it), so a vertex inside it that the pin's band left out was refused
/// (`Turn`, `ShortPiece`; 0.2 rad at radius 2, 2e-5 to 4.5e-5 either side, where the pin
/// refuses too) and is now turned in place, recorded and warned.
///
/// A bend with walls at both ends ([`Cap::Walls`], PF3371: a stretch either side, or a
/// closed path's neighbouring runs): the vertex turning in place stands where the walls'
/// lines meet, `e tan(theta / 2)` from each of its places (`e` its reach past or short of
/// the axis, `theta` the run's turn). Past the axis the stretches' walls meet on it at the
/// section's true corner, so turning it in place there builds the truth (volume-exact, about
/// 1e-12): that side keeps the pin's band as far as `turns` lets the vertex turn there, its
/// spread test `e tan(theta / 2) <= 4 e sin(theta / 2) + zone`: past about 2.64 rad
/// (`cos(theta / 2) < 1 / 4`) the band past the axis is the reach where that test stops
/// passing, `zone / (tan(theta / 2) - 4 sin(theta / 2))`, under the zone too near a half
/// turn (PF4275: 2.3e-7 zones at 3.1 rad), and beyond it the bend sweeps by sides (PF3850),
/// as the pin sweeps every bend its profile reaches past. Short of it the meeting fills the crease between
/// the inner wall's arc of radius `e` and the meeting, `e (sec(theta / 2) - 1)` thick at
/// most, and a profile segment oblique to the move moves by a sliver no thicker than the
/// move: everything it collapses is thinner than the move, so the band short of the axis is
/// the pin's only as far as the move stays under the zone, `zone / tan(min(theta, pi) / 2)`,
/// and never below the zone: a quarter turn gets the zone (the pin's band reaches 14 zones
/// at radius 1000), a small turn keeps the pin's. From there the bend sweeps on its true arc.
/// Past about 2.64 rad the same spread test stops passing short of the axis too, at the same
/// reach: the band short of it is then never over that reach or the piece's own inner edge's
/// (below), whichever is larger, so from there the bend sweeps on its true arc rather than
/// refusing (PF4273; under the inner edge's reach the arc's edge is under the zone across,
/// and a vertex between lines stands at its foot on the axis, PF7330; any other is refused).
/// A run round the whole of a closed path (`whole`) has no stretch either side and keeps its
/// vertex at its place (`turns`): the pin's band both sides. A piece of the run turning
/// `angle` sweeps its inner wall's edge on the true arc only where that edge is wider than
/// the zone (its chord `2 e sin(angle / 2)`, [`rail_width`]; else the sweep refuses it,
/// [`Refusal::ShortPiece`]): short of the axis the band is never under that edge's reach,
/// `zone / (2 sin(min(angle, pi) / 2))`, nor past the pin's (a run split into short pieces,
/// such as a closed path starting halfway round a bend, turns in place as the pin does
/// until its pieces' edges stand).
pub(super) fn band(radius: f64, zone: f64, cap: Cap, angle: f64) -> Band {
    let pin = zone.max(zone_for_size(radius).mm() * SQRT_2);
    let both = |near: f64| Band {
        short: near,
        past: near,
    };
    match cap {
        Cap::None | Cap::Walls { whole: true, .. } => both(pin),
        Cap::Walls { turn, .. } => {
            // the walls' meeting stands `e tan(theta / 2)` from each place; past a half
            // turn (and at no turn, NaN) the zone
            let moved = fmath::tan(0.5 * turn.min(PI));
            // the piece's own inner edge on its true arc: its chord over `e`
            let edge = 2.0 * fmath::sin(0.5 * angle.abs().min(PI));
            // PF3850: past the axis, the reach where `turns`' spread test stops passing (doc
            // above); beyond it by sides, as the pin sweeps every bend reached past its axis
            let over = moved - 4.0 * fmath::sin(0.5 * turn.min(PI));
            // never within the rounding of a reach about the axis (`keeps_off_axis`), which a
            // half turn's `zone / over` would be
            let round = gamma(8) * radius;
            let past = if over > 0.0 {
                pin.min(zone / over).max(round)
            } else {
                pin
            };
            // no turn moves nothing (and no angle sweeps no edge): the pin's band
            let short = zone.max(pin.min(zone / moved)).max(pin.min(zone / edge));
            // PF4273: where `turns`' spread test stops passing short of the axis too (past
            // about 2.64 rad), from that reach on the true arc, its edge wide enough
            let short = if over > 0.0 {
                short.min((zone / over).max(zone / edge).max(round))
            } else {
                short
            };
            Band { short, past }
        }
        Cap::Lone { .. } => both(zone),
        Cap::End { turn } => {
            let chord = 2.0 * fmath::sin(0.5 * turn.min(PI));
            // PF5163, one law: the vertex turns in place where the step it collapses is under
            // the zone (no turn, chord 0 or NaN, collapses nothing: the zone)
            both(zone.max(finite(zone / chord)))
        }
    }
}

/// `x` where it is finite, else 0: a reach over no turn (`zone / 0`, or NaN) bounds nothing
/// and gives way to the zone in [`band`].
fn finite(x: f64) -> f64 {
    if x.is_finite() { x } else { 0.0 }
}

/// The corner band about an arc piece's axis ([`band`]), on each side of it: a profile
/// vertex within `short` of the axis short of it, or within `past` of it past it, turns
/// about the axis in place.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Band {
    /// The band short of the axis (the profile's side of it).
    pub(super) short: f64,
    /// The band past the axis.
    pub(super) past: f64,
}

impl Band {
    /// The wider of the two sides.
    pub(super) fn widest(self) -> f64 {
        self.short.max(self.past)
    }

    /// The band on the side `gap` stands (short of the axis where positive, past it where
    /// negative).
    pub(super) fn at(self, gap: f64) -> f64 {
        if gap < 0.0 { self.past } else { self.short }
    }
}

/// PF3464: a lone bend's band short of its axis where the profile reaches it only by
/// vertices between lines. Short of the axis by `e`, such a vertex sweeps its inner wall's
/// edge, an arc of radius `e` over the run's turn `theta`, as wide as its chord
/// `2 e sin(min(theta, pi) / 2)` ([`rail_width`], which refuses it `ShortPiece` under the
/// zone). Turned in place instead, it fills the crease between that arc and the axis, the
/// sector of radius `e` and angle `theta` (a half disc past a half turn), no wider anywhere
/// than that chord: under the zone it is thinner than the resolution at every point, gone
/// (12-12 ruling), and so is the edge. So the band is `zone / (2 sin(min(theta, pi) / 2))`
/// where that is over the zone and every part of the profile reaching within it of the
/// axis is such a vertex (no arc or other curve and no hole reaching there: their walls
/// keep their own routes); `None` otherwise. A line ending at such a vertex whose other end
/// stays moves by a sliver no thicker than `e |sin a|`, refused by `turns` from the zone up
/// (a crease is only the part between the arc and the axis).
fn lone_short(
    outer: &[Segment],
    holes: &[Lp],
    d: (f64, f64),
    radius: f64,
    turn: f64,
    zone: f64,
) -> Option<f64> {
    let chord = 2.0 * fmath::sin(0.5 * turn.min(PI));
    let short = zone / chord;
    // no turn (chord 0, or NaN) sweeps no edge
    if !(chord > 0.0 && short > zone) {
        return None;
    }
    let inside = radius - short;
    let lines = outer.iter().all(|g| {
        matches!(g, Segment::Line { .. }) || reach(core::slice::from_ref(g), d, zone) <= inside
    });
    let holes_off = holes.iter().all(|h| reach(&h.segments, d, zone) <= inside);
    (lines && holes_off).then_some(short)
}

/// Whether a profile reaching to `gap` short of an arc piece's axis (negative: past it) is
/// past the band `near` there ([`Band::past`]): a capped piece's band ([`Cap::any`]) is open, `near`
/// itself past it.
pub(super) fn past_band(gap: f64, near: f64, capped: bool) -> bool {
    if capped { gap <= -near } else { gap < -near }
}

/// How a wall's segment ends at a vertex on its arc piece's axis ([`wall`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Turning {
    /// Neither end turns in place there.
    No,
    /// An end turns in place about `piece`'s axis (`touch`); `foot` says which ends are a
    /// lone bend's foot on the axis (`turns`), which the wall then passes exactly.
    InPlace {
        /// The arc piece.
        piece: usize,
        /// Whether the start and the end are a lone bend's foot on the axis.
        foot: [bool; 2],
        /// Whether the start and the end turn in place.
        ends: [bool; 2],
    },
    /// `turns` snapped the wall at that end to the horn torus (`Snaps`, PF3346).
    Snapped,
}

/// Whether a point `radial` from an arc piece's axis (along the run's `u`, positive on the
/// path's side) keeps off the axis by more than that offset's rounding: `gamma_8` of the
/// `magnitudes` it is made of (the placed points' and the foot's distances from the origin,
/// and an arc's radius taken off its centre's offset). Otherwise it is on the axis: the horn
/// torus's pole for a wall (PF3346), a place turning on no circle for a vertex (`turns`).
fn keeps_off_axis(radial: f64, magnitudes: f64) -> bool {
    radial > gamma(8) * magnitudes
}

/// Where each outer vertex that turns in place (`touch`) stands: one vertex for each run of
/// arc pieces `a..b` keeping it on their axes, by `(a, vertex)`. The pin grows the stitched
/// vertex to cover the turn's chord and leaves the walls where they are (#23517); here the
/// vertex is where the profile's paths into and out of the run meet, the lines through its
/// places at sections `a` and `b` along the path there, so the straight walls either side
/// meet on it exactly (the sharp corner the run's sliver stands in for). Its accuracy covers
/// its distance from each of its places across the run and from the whole circle each
/// place turns on about its piece's axis (`rho + e`, PF3346), with the pin's gap gain 1.1;
/// recorded only beyond the resolution. A run round the whole of a closed path keeps the
/// vertex at its place at the start. A run that is the whole of an open path about one axis
/// (a lone bend) has a cap at each end instead of walls, each cap's plane through the axis:
/// the vertex is its places' common foot on the axis, on both caps exactly, at the same
/// spread (PF3274). A run with a cap at one end only ([`Cap::End`], PF3340) takes the point
/// where the cap's plane and the wall's line meet, exact on both, where that passes the
/// spread test below (PF3822); nearer a quarter turn, where they meet far off or never, the
/// point between the cap's (the foot) and the walls' (the meeting) standing least far from
/// the cap's plane and the wall's line, their misses equal. [`Refusal::TightArc`] when the two
/// lines do not meet within twice the run's own spread (a run turning the path back on
/// itself), or that reach passes the capture distance ([`Resolution::capture`]; a turn near
/// a half one). Between two legs whose lines meet farther than that, the vertex is the foot of its
/// places on the axis, where the legs part ([`turns_apart`], PF7330).
///
/// Where it passes only because of places short of the axis by less than the zone between
/// two arcs, those arcs' walls snap to the horn torus there instead (the 12-12 ruling: a gap
/// under the resolution is removed with a warning, never refused), so the places turn on no
/// circle (`rho + e`, as a place on the axis): returned as [`Snaps`]. The reach is read
/// first, so the route is chosen from the geometry before any wall is made.
fn turns(
    on_axis: &[Vec<bool>],
    runs: &[Run],
    sections: &[Place],
    outer: &[Segment],
    (closed, lone): (bool, Option<(Point3, Vec3)>),
    zone: f64,
) -> Result<(Turns, Snaps), MakeError> {
    let mut out = BTreeMap::new();
    let mut snaps = BTreeSet::new();
    if on_axis.is_empty() {
        return Ok((out, snaps));
    }
    let n = runs.len();
    let flag = |p: usize, j: usize| on_axis.get(p).and_then(|f| f.get(j)).copied() == Some(true);
    for (j, s) in outer.iter().enumerate() {
        if !(0..n).any(|p| flag(p, j)) {
            continue;
        }
        let q = s.start();
        // between two arcs (a circle split at its touch, or two arcs meeting there): walls
        // that may snap to the horn torus
        let before = outer.get((j + outer.len() - 1) % outer.len().max(1));
        let between_arcs = arc2(s).is_some() && before.and_then(arc2).is_some();
        let between_lines = [Some(s), before]
            .iter()
            .all(|s| matches!(s, Some(Segment::Line { .. })));
        let place = |k: usize| {
            sections
                .get(k % sections.len().max(1))
                .ok_or(MakeError::Defect(Defect::Interval))
        };
        for a in 0..n {
            let before = if a > 0 {
                Some(a - 1)
            } else if closed {
                Some(n - 1)
            } else {
                None
            };
            let whole = (0..n).all(|p| flag(p, j)) && closed;
            if !flag(a, j) || (!whole && before.is_some_and(|p| flag(p, j))) || (whole && a > 0) {
                continue;
            }
            let mut b = a;
            while b - a < n && flag(b % n, j) && (closed || b < n) {
                b += 1;
            }
            let at = place(a)?.point(q);
            // how far a candidate vertex stands from the run's places, and the run's own spread
            let spread_of = |point: Point3| -> Result<Spread, MakeError> {
                let mut out = Spread {
                    spread: 0.0,
                    size: 0.0,
                };
                for k in a..=b {
                    let p = place(k)?.point(q);
                    out.spread = out.spread.max((point - p).length());
                    out.size = out.size.max((at - p).length());
                }
                Ok(out)
            };
            // a run that is the whole of an open path about one axis (a lone bend, PF3274)
            // has a cap at each end, each in a plane through that axis: the vertex is the
            // foot of its places on the axis, on both caps (their rims end on it exactly)
            let about = lone.filter(|_| a == 0 && b == n);
            // whether the vertex stays on the plane there of the leg before the run, or of the
            // path's cap; and after it
            let mut legs = [false; 2];
            // whether it is the foot of its places on their one axis, between two legs
            let mut on_foot = false;
            let point = if whole {
                at
            } else if let Some((foot, axis)) = about {
                legs = [true; 2];
                foot + axis * axis.dot(at - foot)
            } else {
                let (pa, pb) = (place(a)?, place(b)?);
                let to = pb.point(q);
                let (u, v) = (pa.ex.cross(pa.ey), pb.ex.cross(pb.ey));
                // The closest points of `at + s u` and `to + r v`, their midpoint. Over a half
                // turn the lines are parallel and have no closest points (`den` zero): a place
                // on the axis there is the same point at both sections (the D on no legs, its
                // semicircle closed by the diameter through its axis, PF3537), and the vertex
                // is the places midpoint, as the pin grows the vertex over the turns chord
                // (#23517); places apart are a turn the capture test below refuses.
                let w = at - to;
                let (uu, uv, vv, uw, vw) = (u.dot(u), u.dot(v), v.dot(v), u.dot(w), v.dot(w));
                let den = uu * vv - uv * uv;
                let s = (uv * vw - vv * uw) / den;
                let r = (uu * vw - uv * uw) / den;
                let (m1, m2) = (at + u * s, to + v * r);
                let met = m1 + (m2 - m1) * 0.5;
                // on both legs' lines, not on a cap
                legs = [
                    met.is_finite() && (closed || a > 0),
                    met.is_finite() && (closed || b < n),
                ];
                let met = if met.is_finite() { met } else { to + w * 0.5 };
                // A run with a cap at one end of the open path and a wall at the other
                // (PF3340, PF3822): the cap lies in a plane through the axis, the wall's line
                // through the place there along the path. Turned `theta` (not a quarter turn)
                // the two meet at one point, exact on both: in the bend's plane, with the cap's
                // place `e` from the axis, `e / cos theta` from the axis along the cap, `e tan
                // theta` from the wall's place along the wall (near the cap's place for a small
                // turn, past the axis beyond a quarter turn). That point is the vertex where it
                // passes the run's own test below (its spread within twice the run's, plus the
                // zone), read from the shapes before anything is built. Nearer a quarter turn
                // (where they are parallel and never meet) it lies too far, and the vertex is
                // the point between the cap's (the foot on the axis) and the walls' (`met`)
                // that stands least far from the cap's plane and the wall's line, their misses
                // in proportion: `lambda` of the meeting's from the cap's plane, `1 - lambda`
                // of the foot's from the wall's line.
                match (runs.get(a).copied(), !closed && a == 0, !closed && b == n) {
                    (Some(Run::Arc { foot, axis, .. }), true, false)
                    | (Some(Run::Arc { foot, axis, .. }), false, true) => {
                        let (cap, wall) = if a == 0 { (pa, pb) } else { (pb, pa) };
                        let (c, wp) = (cap.point(q), wall.point(q));
                        let n_cap = cap.ex.cross(cap.ey);
                        let t = wall.ex.cross(wall.ey);
                        let meet = wp + t * ((c - wp).dot(n_cap) / t.dot(n_cap));
                        if meet.is_finite() && spread_of(meet)?.passes(zone) {
                            legs = [true; 2];
                            meet
                        } else {
                            legs = [false; 2];
                            let f = foot + axis * axis.dot(c - foot);
                            let off_cap = ((met - c).dot(n_cap) / n_cap.length()).abs();
                            let r = f - wp;
                            let off_wall = (r - t * (r.dot(t) / t.dot(t))).length();
                            let lambda = off_wall / (off_cap + off_wall);
                            if lambda.is_finite() {
                                f + (met - f) * lambda
                            } else {
                                f
                            }
                        }
                    }
                    // Between two legs that meet too far off for the test below (a turn near a
                    // half one: `e / cos(theta / 2)` from the axis), the foot its places turn
                    // about, which its whole trace keeps `e` from (PF7330). The legs' edges
                    // leave their planes for it by no more than `e`, and say so.
                    (Some(Run::Arc { foot, axis, .. }), false, false)
                        if !spread_of(met)?.passes(zone) =>
                    {
                        let f = foot + axis * axis.dot(at - foot);
                        // (an arc's own wall has no way to say so)
                        on_foot = between_lines && turns_apart(runs, sections, (a, b), f, zone);
                        if on_foot {
                            legs = [false; 2];
                            f
                        } else {
                            met
                        }
                    }
                    _ => met,
                }
            };
            let reach = spread_of(point)?;
            let spread = reach.spread;
            // `max` drops a NaN: the point itself is read (no finite vertex is a tight arc);
            // a lone bend's foot on the axis is no meeting of lines (it is where its places
            // turn about), its spread their distance from the axis (PF3464)
            if !point.is_finite() || (about.is_none() && !reach.passes(zone)) {
                let run = runs.get(a).copied().unwrap_or(Run::Line);
                let radius = match run {
                    Run::Arc { foot, u, .. } => (place(a)?.at - foot).dot(u),
                    Run::Line => 0.0,
                };
                return Err(MakeError::Refused(Refusal::TightArc {
                    piece: a,
                    radius,
                    reach: radius + spread,
                }));
            }
            // The walls' sides at the vertex image the whole of `q`'s turn about each piece's
            // axis, an arc of the circle of `q`'s distance `e` from it (a ring torus's inner
            // circle, written as its `u` line, PF3346), which reaches `rho + e` from the
            // vertex: `rho` its distance from the axis, the two lines meeting at
            // `e / |cos(theta / 2)|` over a turn of `theta`, read from the lines' own
            // directions (`|u + v| = 2 |cos(theta / 2)|`, well conditioned where they meet
            // well) and never less than the meeting computed above. A reach past the
            // capture distance is no vertex: the lines barely meet (a half turn, where
            // they are parallel) and the vertex would hold the turn's places only that far
            // off, so the arc is too tight for its profile.
            let (u, v) = (
                place(a)?.ex.cross(place(a)?.ey),
                place(b)?.ex.cross(place(b)?.ey),
            );
            let half = 0.5 * (u * (1.0 / u.length()) + v * (1.0 / v.length())).length();
            // A place on the axis to its rounding (`keeps_off_axis`, the test `wall` takes
            // for its horn torus there) turns on no circle: its `e` is rounding, and over
            // `|cos(theta / 2)|` (rounding too at a half turn) it would read as any distance.
            // Its reach is `e` past the meeting itself (PF3346); the spread test above still
            // guards the meeting.
            // (exact, snapped): the reach with every place off the axis on its ring's inner
            // circle, and with those under the zone snapped onto the horn torus's pole
            let (mut far, mut snapped) = (0.0_f64, 0.0_f64);
            let mut under = Vec::new();
            for k in a..b {
                let Some(&Run::Arc { foot, axis, u, .. }) = runs.get(k % n) else {
                    continue;
                };
                let p = place(k)?.point(q);
                let centre = foot + axis * (p - foot).dot(axis);
                let e = (p - centre).length();
                let off = keeps_off_axis(
                    (p - foot).dot(u),
                    (p - Point3::ORIGIN).length() + (foot - Point3::ORIGIN).length(),
                );
                let rho = (point - centre).length();
                // on the foot no lines meet: the ring round it is all the trace
                let off = off && !on_foot;
                far = far.max(if off { rho.max(e / half) } else { rho } + e);
                let snaps_here = off && between_arcs && e < zone;
                snapped = snapped.max(
                    if off && !snaps_here {
                        rho.max(e / half)
                    } else {
                        rho
                    } + e,
                );
                if snaps_here {
                    under.push(k % n);
                }
            }
            let capture = Resolution::new(Length::from_mm(zone))
                .ok_or(MakeError::Defect(Defect::Interval))?
                .capture()
                .mm();
            if (far.is_nan() || far > capture) && !under.is_empty() && snapped <= capture {
                // PF3346 (12-12 ruling): the ring tori would need a vertex past the capture
                // distance, but every place that puts it there is short of the axis by less
                // than the zone: those walls snap to the horn torus (main's route) and the
                // sliver goes, warned and recorded (`horn_sliver`)
                snaps.extend(under.into_iter().map(|k| (k, j)));
                far = snapped;
            }
            if far.is_nan() || far > capture {
                let radius = match runs.get(a).copied().unwrap_or(Run::Line) {
                    Run::Arc { foot, u, .. } => (place(a)?.at - foot).dot(u),
                    Run::Line => 0.0,
                };
                return Err(MakeError::Refused(Refusal::TightArc {
                    piece: a,
                    radius,
                    reach: radius + far,
                }));
            }
            let acc = 1.1 * spread.max(far);
            let removed = if spread > 0.0 {
                let theta = (a..b)
                    .map(|k| match runs.get(k % n) {
                        Some(Run::Arc { angle, .. }) => angle.abs(),
                        _ => 0.0,
                    })
                    .sum::<f64>();
                let axis_of = match runs.get(a) {
                    Some(&Run::Arc { foot, axis, .. }) => (foot, axis),
                    _ => return Err(MakeError::Defect(Defect::Interval)),
                };
                let moved = (point - at, spread, about.is_some() || on_foot);
                // the legs whose planes it left thin out along their length too
                let beside = [(a + n - 1) % n, b % n].into_iter().zip(legs);
                let mut carried = 0.0;
                for (leg, on) in beside {
                    let stands = if leg == b % n {
                        closed || b < n
                    } else {
                        closed || a > 0
                    };
                    if stands && !on && matches!(runs.get(leg), Some(Run::Line)) {
                        carried += (place(leg + 1)?.at - place(leg)?.at).length();
                    }
                }
                let near = |k: usize| flag(a, k % outer.len().max(1));
                let (removed, thickest) =
                    collapsed(outer, j, near, place(a)?, axis_of, (theta, carried), moved)?;
                // PF3464: a lone bend's vertex short of the axis by the zone or more (its
                // edge under the zone across, `lone_short`) moves a segment whose other end
                // stays by a sliver as thick as the zone: not thinner than the resolution,
                // so not turned in place; its edge is refused by name, as it was
                if about.is_some() && thickest >= zone {
                    let length = runs
                        .get(a)
                        .and_then(|&run| rail_width(run, at))
                        .map_or(spread, |w| w.value);
                    return Err(MakeError::Refused(Refusal::ShortPiece { piece: a, length }));
                }
                Some(removed)
            } else {
                None
            };
            // places made one lie this far from it, the resolution or not. Only a vertex on every
            // axis it turns about has one place: two sections' places equal to rounding do not
            // tell, for between them it turns on its circle, whatever was collapsed.
            let mut one = true;
            let mut round = 0.0_f64;
            let mut axes = Vec::with_capacity(b - a);
            for k in a..b {
                if let Some(&Run::Arc { foot, axis, .. }) = runs.get(k % n) {
                    if !in_place::on_line(place(k)?, q, foot, axis) {
                        one = false;
                        let reach = in_place::ring_reach(place(k)?, q, (foot, axis), point)
                            .ok_or(MakeError::Defect(Defect::Interval))?;
                        round = round.max(reach);
                    }
                    axes.push(axis);
                }
            }
            let moved = (!one).then(|| in_place::Moved::new(&axes, about.is_some(), legs));
            let said = acc > zone || moved.is_some();
            out.insert(
                (a, j),
                (point, said.then_some(acc.max(round)), removed, moved),
            );
        }
    }
    Ok((out, snaps))
}

/// Whether the arc pieces `a..b` between two legs turn about one axis, through `f`, by less than a
/// half turn in all, and the legs part: the end of each stands more than the zone from the other's
/// line, so that two edges from one point on the axis are two (PF7330).
fn turns_apart(
    runs: &[Run],
    sections: &[Place],
    (a, b): (usize, usize),
    f: Point3,
    zone: f64,
) -> bool {
    let (n, m) = (runs.len().max(1), sections.len().max(1));
    let (mut theta, mut first) = (0.0, None);
    for k in a..b {
        let Some(&Run::Arc {
            foot, axis, angle, ..
        }) = runs.get(k % n)
        else {
            return false;
        };
        let w = f - foot;
        let off = (w - axis * w.dot(axis)).length();
        let magnitudes = (f - Point3::ORIGIN).length() + (foot - Point3::ORIGIN).length();
        if *first.get_or_insert(axis) != axis || keeps_off_axis(off, magnitudes) {
            return false;
        }
        theta += angle;
    }
    let part = |leg: usize| {
        let ends = (sections.get(leg % m), sections.get((leg + 1) % m));
        let (Some(Run::Line), (Some(from), Some(to))) = (runs.get(leg), ends) else {
            return false;
        };
        (to.at - from.at).length() * fmath::sin(theta) > zone
    };
    theta < PI && part((a + n - 1) % n) && part(b % n)
}

/// How far a turned vertex stands from its run's places (`spread`, the most from any), and
/// the run's own spread (`size`, the most any place stands from the first) (`turns`).
#[derive(Debug, Clone, Copy)]
struct Spread {
    spread: f64,
    size: f64,
}

impl Spread {
    /// Whether the vertex's lines meet within twice the run's own spread, plus the zone: past
    /// that the run turns the path back on itself (`turns`).
    fn passes(self, zone: f64) -> bool {
        self.spread <= 2.0 * self.size + zone
    }
}

/// The sliver a wall on the horn torus leaves out: `surface` the horn torus [`wall`] made for
/// the arc `s` of the profile placed by `place` on the arc piece `run`, whose circle (radius
/// `r`, centre `cr` from the axis) is off the axis by `|d|`, `d = cr - r`, under the zone:
/// short of it (`d > 0`, a wall `turns` snapped, `Snaps`, PF3346) or crossing it (`d < 0`,
/// a circle past a lone bend's axis, PF3569). The horn torus's circle (radius and centre
/// `(cr + r) / 2`) shares the circle's far point and is within `|d|` of it everywhere (its
/// centre and radius each `|d| / 2` off; inside the circle where it crosses the axis, about
/// it where it is short), so the region between the two lies in the annulus of half-width
/// `|d|` about the circle, of area `4 pi r |d|`, at most `cr + r + |d|` from the axis: over
/// the piece's angle `theta` it holds at most `theta (cr + r + |d|) 4 pi r |d|` (Pappus),
/// the bound. Crossing the axis that annulus holds the lens past it too, wherever its turn
/// takes it. The area is the ring torus's whole tube over `theta`, `2 pi r theta (cr + r)`
/// at most. `None` where `surface` is no horn torus or the circle is on the axis (`|d|`
/// within its rounding, `keeps_off_axis`: the horn torus is the circle's own revolution).
///
/// With it, how far the circle (a rim of the wall in each of the piece's sections) stands
/// off the horn torus at most: `|d|`, the same-angle points of the two circles being
/// `(|d| / 2) |x - dir(phi)| <= |d|` apart (`x` away from the axis), plus `d`'s rounding,
/// `gamma_8` of the magnitudes it is made of (as `keeps_off_axis` reads them). PF3526: the
/// rim edge records it as its accuracy. PF3569: the rim is the horn's own circle at the
/// same angles ([`horn_circle`]), on the wall and the cap exactly, its ends within that of
/// the profile's vertices; so the start and end caps of a half turn meet only at the axis.
fn horn_sliver(
    run: Run,
    place: &Place,
    circle: Option<&Arc2>,
    surface: &Surface,
) -> Option<(Removed, f64)> {
    let (Run::Arc { foot, u, angle, .. }, Some(g), Surface::Torus(t)) = (run, circle, surface)
    else {
        return None;
    };
    t.pole()?;
    let centre = place.point(g.centre);
    let (cr, r) = ((centre - foot).dot(u), g.radius);
    let magnitudes = (centre - Point3::ORIGIN).length() + (foot - Point3::ORIGIN).length() + r;
    let d = (cr - r).abs();
    if d.is_nan() || !keeps_off_axis(d, magnitudes) {
        return None;
    }
    let theta = angle.abs();
    let area = TAU * r * theta * (cr + r);
    let gap = d + gamma(8) * magnitudes;
    Some((
        Removed {
            how: Removal::Collapsed,
            area,
            bound: theta * (cr + r + d) * 2.0 * TAU * r * d,
            owed: None,
        },
        gap,
    ))
}

/// The horn torus `t`'s circle in the plane through its axis holding `centre` (the centre
/// of a profile circle in a section, off the axis on the side of it the tube is): its centre
/// and radius, the tube's, so a rim on it lies on the torus to the bit (PF3569). The profile
/// circle shares its far point and stands within `|d|` of it at the same angle
/// (`horn_sliver`).
fn horn_circle(t: &Torus, centre: Point3) -> Result<(Point3, f64), MakeError> {
    let frame = t.frame();
    let w = centre - frame.origin();
    let h = w.dot(frame.z().as_vec());
    let radial = (w - frame.z().as_vec() * h)
        .normalized()
        .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let tube = t.major().mm();
    Ok((
        frame.origin() + frame.z().as_vec() * h + radial.as_vec() * tube,
        tube,
    ))
}

/// What outer vertex `j` turning in place over a run of arc pieces turning `theta` in all
/// about `axis` through `foot` collapses (PF3345): the profile it holds within the band
/// about the axis, thinner than the resolution there (12-10 ruling (a), (d); the 12-12
/// ruling: it is gone, and the result says so). Read on the run's first section `place`.
///
/// `moved` is the vertex's move off its places (`d`), its length bound `spread` (the most
/// it stands from any of them) and whether `d` is the move at every one (a lone bend: it
/// moves onto the axis square to it, `turns`). Each segment ending at the vertex moves by
/// a sliver no thicker than `spread |sin a|` (`a` between the segment and `d`; `|sin a| = 1`
/// where `d` is not the move everywhere, or for an arc), thinning linearly to its far end,
/// or to that end's own move where it turns in place too (`near`), each end then counting
/// half. Turned through `theta` at most `R` from the axis (its farthest point, `spread`
/// more), a segment of length `l` sweeps a face of area at most `theta R l`; the sliver's
/// volume is at most that times its thickness. So the record's `area` is the sum of
/// `theta R l |sin a| w` (`w` 1 or 1/2) and its `bound` that times `spread`, under
/// `area x resolution` as the band is (for a lone bend's square: the strip of width `w`
/// past the axis by `e`, `area = theta w e`, `bound = theta w e^2` for the exact wedge
/// `theta w e^2 / 2`). A leg the vertex left the planes of (`carried`, the length of such legs)
/// holds the same slivers along it. With it, the thickest sliver of a segment whose far end does not
/// turn in place (`spread |sin a|`; `turns` reads it for a lone bend, PF3464).
fn collapsed(
    outer: &[Segment],
    j: usize,
    near: impl Fn(usize) -> bool,
    place: &Place,
    (foot, axis): (Point3, Vec3),
    (theta, carried): (f64, f64),
    (d, spread, exact): (Vec3, f64, bool),
) -> Result<(Removed, f64), MakeError> {
    let m = outer.len();
    let off = |q: Point2| {
        let r = place.point(q) - foot;
        (r - axis * axis.dot(r)).length()
    };
    let mut area = 0.0;
    // the thickest sliver of a segment whose far end stays
    let mut thickest = 0.0_f64;
    for (k, far) in [((j + m - 1) % m, (j + m - 1) % m), (j, j + 1)] {
        let s = outer.get(k).ok_or(MakeError::Defect(Defect::Interval))?;
        let w = if near(far) { 0.5 } else { 1.0 };
        let (r, l, sin) = if let Segment::Line {
            start: from,
            end: to,
        } = *s
        {
            let t = place.dir((to.x - from.x, to.y - from.y));
            let sin = if exact {
                let across = t.cross(d).length() / (t.length() * d.length());
                if across.is_finite() {
                    across.min(1.0)
                } else {
                    1.0
                }
            } else {
                1.0
            };
            (off(from).max(off(to)), t.length(), sin)
        } else {
            let g = arc2(s).ok_or(MakeError::Defect(Defect::Interval))?;
            (off(g.centre) + g.radius, g.radius * g.sweep.abs(), 1.0)
        };
        area += (theta * (r + spread) + carried) * l * sin * w;
        if !near(far) {
            thickest = thickest.max(spread * sin);
        }
    }
    Ok((
        Removed {
            how: Removal::Collapsed,
            area,
            bound: area * spread,
            owed: None,
        },
        thickest,
    ))
}

/// The outer loop's vertices within `near` of an arc piece's axis, the line `d . q =
/// radius` in the profile's plane (`d` towards the axis), by stored segment start; none when
/// the profile reaches the axis by no vertex. Such a vertex turns about the axis in place
/// (#23447, #23517): it sweeps no edge, and a line between two of them no face. The walls
/// are not moved. Only a vertex between lines, arcs whose circle touches the axis there (a
/// horn torus's pole, `split_touches`) and arcs reaching farthest towards the axis at that
/// end (their wall's pole there: a sphere's for an arc centred on the axis, PF1530) may do
/// so: none for an arc reaching that close inside itself (its wall would pinch off its
/// ends) or a hole.
fn touch(
    outer: &[Segment],
    holes: &[Lp],
    d: (f64, f64),
    radius: f64,
    near: Band,
    zone: f64,
) -> Option<Vec<bool>> {
    // a vertex past the axis is within its band there: the reach past it was read first
    let inside = radius - near.short;
    if holes.iter().any(|h| reach(&h.segments, d, zone) > inside) {
        return None;
    }
    let line = |s: &Segment| matches!(s, Segment::Line { .. });
    // an arc whose circle touches the axis at its end `q` (split there, `split_touches`)
    let tangent_at = |s: &Segment, q: Point2| {
        arc2(s).is_some_and(|g| {
            let t = touch_point(&g, d);
            fmath::hypot(t.x - q.x, t.y - q.y) <= near.widest()
        })
    };
    // an arc reaching farthest towards the axis only at its ends (its circle's farthest
    // point lies outside it): one ending on the axis meets it there and turns away, its wall
    // closing to that end as a pole (a sphere where the circle's centre is on the axis: the
    // pin's half disc turned about its diameter, #24082); its inside keeps off the axis
    let ends_reach =
        |s: &Segment| arc2(s).is_some_and(|g| !within(fmath::atan2(d.1, d.0), g.a0, g.sweep));
    let m = outer.len();
    let mut flags = vec![false; m];
    for (j, here) in outer.iter().enumerate() {
        let before = outer.get((j + m - 1) % m)?;
        let kept =
            tangent_at(here, here.start()) || tangent_at(here, here.end()) || ends_reach(here);
        if !line(here) && reach(&[*here], d, zone) > inside && !kept {
            return None;
        }
        let q = here.start();
        if d.0 * q.x + d.1 * q.y > inside {
            let ok = |s: &Segment| line(s) || tangent_at(s, q) || ends_reach(s);
            if !ok(here) || !ok(before) {
                return None;
            }
            if let Some(f) = flags.get_mut(j) {
                *f = true;
            }
        }
    }
    flags.contains(&true).then_some(flags)
}

/// An arc piece's axis seen from the profile placed at its start.
#[derive(Debug, Clone, Copy)]
struct AxisReach {
    /// The piece's radius.
    radius: f64,
    /// The unit radial direction from the axis to the path at the start.
    u: Vec3,
    /// The unit direction towards the axis in the profile's coordinates: the axis is the
    /// line `toward . q = radius`.
    toward: (f64, f64),
    /// Within this of the axis, on each side, a profile vertex turns about it in place
    /// (#23447, #23517): the larger of the resolution and the pin's corner band for this
    /// radius, `zone_for_size(radius) √2`, narrowed by how the piece's run ends ([`band`]).
    near: Band,
}

impl AxisReach {
    /// The arc piece `(centre, axis, start, angle)` seen from `place`, its run ending as
    /// `cap` ([`capped`]).
    fn of(
        (centre, axis, start, angle): (Point3, UnitVec3, Point3, f64),
        place: &Place,
        zone: f64,
        cap: Cap,
    ) -> Result<Self, MakeError> {
        let a = axis.as_vec();
        let d = start - centre;
        let radial = d - a * a.dot(d);
        let radius = radial.length();
        let u = radial
            .normalized()
            .ok_or(MakeError::Defect(Defect::PlaneFrame))?
            .as_vec();
        Ok(Self {
            radius,
            u,
            toward: place.coords(u * -1.0),
            near: band(radius, zone, cap, angle),
        })
    }
}

/// Where the circle of `g` reaches farthest along the unit `d`.
fn touch_point(g: &Arc2, d: (f64, f64)) -> Point2 {
    Point2::new(g.centre.x + g.radius * d.0, g.centre.y + g.radius * d.1)
}

/// Splits each arc or circle of the outer loop `lp` whose circle touches an arc piece's axis
/// (`axes`) inside itself, from the inside to within the piece's `near`, at the touch (the
/// pin's horn bend, `srf_adv::p6` `profile_end_is_fixed`): its two parts meet at a vertex
/// that turns about the axis in place ([`touch`]), each part's wall a horn torus closing to
/// it. A circle is split at the touch and a third of a turn on. Touches more than `near` apart on one
/// segment are left for [`touch`] to refuse ([`Refusal::TightArc`]); so is one within `near`
/// of an end, which is already a vertex.
fn split_touches(lp: &mut Lp, axes: &[AxisReach]) {
    let mut segments = Vec::with_capacity(lp.segments.len() + 2);
    let mut parts = Vec::with_capacity(lp.segments.len() + 2);
    for (j, s) in lp.segments.iter().enumerate() {
        let (j, whole) = lp.parts.get(j).copied().unwrap_or((j, Part::Whole));
        let split = arc2(s).filter(|_| whole == Part::Whole).and_then(|g| {
            let mut at: Option<Point2> = None;
            for a in axes {
                let len = fmath::hypot(a.toward.0, a.toward.1);
                if len.is_nan() || len <= 0.0 {
                    continue;
                }
                let d = (a.toward.0 / len, a.toward.1 / len);
                let far = d.0 * g.centre.x + d.1 * g.centre.y + g.radius;
                let phi = fmath::atan2(d.1, d.0);
                let off = (phi - g.a0).rem_euclid(TAU);
                // the band on the side of the axis the circle reaches to
                let near = a.near.at(a.radius - far);
                // clear of both ends by more than `near` along the arc
                let margin = near / g.radius.max(f64::MIN_POSITIVE);
                let inside = g.sweep >= TAU || (off > margin && off < g.sweep - margin);
                if (far - a.radius).abs() > near || !inside {
                    continue;
                }
                let t = touch_point(&g, d);
                match at {
                    None => at = Some(t),
                    Some(q) if fmath::hypot(q.x - t.x, q.y - t.y) <= near => {}
                    Some(_) => return None,
                }
            }
            at
        });
        let Some(t) = split else {
            segments.push(*s);
            parts.push((j, whole));
            continue;
        };
        match *s {
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                segments.push(Segment::Arc {
                    centre,
                    start,
                    end: t,
                    sense,
                });
                segments.push(Segment::Arc {
                    centre,
                    start: t,
                    end,
                    sense,
                });
            }
            Segment::Circle { centre, sense, .. } => {
                // the second split a third of a turn on, so neither part is a half turn
                // (whose sweep `arc2` could not tell from a whole one)
                let (c, s3) = (-0.5, 0.75_f64.sqrt());
                let (vx, vy) = (t.x - centre.x, t.y - centre.y);
                let o = Point2::new(centre.x + c * vx - s3 * vy, centre.y + s3 * vx + c * vy);
                segments.push(Segment::Arc {
                    centre,
                    start: t,
                    end: o,
                    sense,
                });
                segments.push(Segment::Arc {
                    centre,
                    start: o,
                    end: t,
                    sense,
                });
            }
            _ => {
                segments.push(*s);
                parts.push((j, whole));
                continue;
            }
        }
        parts.push((j, Part::First));
        parts.push((j, Part::Second));
    }
    lp.curves = vec![None; segments.len()];
    lp.ends = segments.iter().map(Segment::end).collect();
    lp.members = parts.iter().map(|&(j, _)| vec![j]).collect();
    lp.joined = vec![false; segments.len()];
    lp.segments = segments;
    lp.parts = parts;
}

/// PF3540: seams each whole circle of `lp` (one the axis touch left unsplit,
/// [`split_touches`]) at its point farthest from a lone bend's axis, `toward` the unit
/// direction to the axis in the profile's coordinates ([`AxisReach::toward`]). A circle's seam
/// is where it puts its one vertex, and a lone bend turning `theta` puts a point `rho` from
/// its axis on its two caps `2 rho |sin(theta / 2)|` apart: seamed nearest the axis (a
/// circle short of it by `e`, turned near a whole turn), the caps' two vertices stood within
/// coincidence of each other (`e` 1.4e-5 at `TAU - 0.01`: 1.4e-7 apart), one point the body
/// held twice, where the swept point set has no vertex at all. Seamed farthest, they stand
/// as far apart as any two places of the circle do (a turn whose opening is within the zone
/// even there is refused by its room, [`Refusal::ArcTurn`]). The same point set: the circle,
/// its wall and its caps are unchanged, only where its one edge starts (the pin builds these
/// bodies, valid by its check).
fn seam_away(lp: &mut Lp, toward: (f64, f64)) {
    for (j, s) in lp.segments.iter_mut().enumerate() {
        let Segment::Circle {
            centre,
            radius,
            sense,
            ..
        } = *s
        else {
            continue;
        };
        let away = Point2::new(centre.x - toward.0, centre.y - toward.1);
        if let Some(c) = Segment::circle_seamed_at(centre, radius, away, sense) {
            *s = c;
            if let Some(e) = lp.ends.get_mut(j) {
                *e = c.end();
            }
        }
    }
}

/// Marks each item of `loops` that goes on as one wall from the item before it (PF2611):
/// `joins` (by loop, in the stored order before splitting, [`Profile::stored_joins`]) asks
/// for it and the pin's rule takes it ([`one_curve_kinds`]: both free-form, of one degree),
/// both whole segments (an axis touch splits only arcs) next to each other in the loop. A
/// line or an arc keeps its own exact wall, as in the pin.
fn mark_joins(loops: &mut [Lp], joins: &[Vec<bool>]) {
    for (l, lp) in loops.iter_mut().enumerate() {
        let asked = joins.get(l).map_or(&[][..], Vec::as_slice);
        let n = lp.segments.len();
        lp.joined = (0..n)
            .map(|i| {
                let b = (i + n - 1) % n.max(1);
                let (Some(&(j, part)), Some(&(jb, part_b))) = (lp.parts.get(i), lp.parts.get(b))
                else {
                    return false;
                };
                let (Some(here), Some(before)) = (lp.segments.get(i), lp.segments.get(b)) else {
                    return false;
                };
                n > 1
                    && part == Part::Whole
                    && part_b == Part::Whole
                    && jb == (j + lp.given - 1) % lp.given.max(1)
                    && asked.get(j).copied().unwrap_or(false)
                    && one_curve_kinds(before, here)
            })
            .collect();
    }
}

/// Each run of items [`mark_joins`] marked as one item of its loop ([`Lp`]): the one B-spline
/// its pieces are ([`piece_nurbs`] each in the profile's plane, joined by
/// [`joined_pieces`](crate::loft::joined_pieces) within `zone`, as `extrude_joined` joins a
/// run), so it sweeps one wall with no vertex inside it. The outer loop's joint at a vertex
/// an arc piece keeps on its axis stays a vertex (the on-axis rule is the segments'). A loop
/// whose runs wrap past its first item starts at a run's start; `on_axis` and `turns` (the
/// outer loop's vertices) are renumbered with it.
///
/// # Errors
///
/// The joining's refusal ([`MakeError::Loft`]) for a run whose pieces cannot be one B-spline.
fn join_runs(
    loops: &mut [Lp],
    (on_axis, turns, snaps): (&mut [Vec<bool>], &mut Turns, &mut Snaps),
    open: bool,
    zone: f64,
) -> Result<(), MakeError> {
    for (l, lp) in loops.iter_mut().enumerate() {
        let n = lp.segments.len();
        let kept = |i: usize| l != 0 || on_axis.iter().all(|f| f.get(i) != Some(&true));
        let joined: Vec<bool> = (0..n)
            .map(|i| !(open && i == 0) && lp.joined.get(i) == Some(&true) && kept(i))
            .collect();
        if !joined.contains(&true) {
            continue;
        }
        let runs = runs_of(&joined, n);
        // old vertex (a run's first segment's start) to its new number
        let mut renumber = BTreeMap::new();
        let mut segments = Vec::with_capacity(runs.len());
        let mut parts = Vec::with_capacity(runs.len());
        let mut curves = Vec::with_capacity(runs.len());
        let mut ends = Vec::with_capacity(runs.len());
        let mut members = Vec::with_capacity(runs.len());
        for run in &runs {
            let (Some(&first), Some(&last)) = (run.first(), run.last()) else {
                return Err(MakeError::Defect(Defect::Interval));
            };
            let item = |i: usize| {
                lp.segments
                    .get(i)
                    .ok_or(MakeError::Defect(Defect::Interval))
            };
            renumber.insert(first, segments.len());
            segments.push(*item(first)?);
            parts.push(lp.parts.get(first).copied().unwrap_or((first, Part::Whole)));
            ends.push(item(last)?.end());
            let mut of = Vec::with_capacity(run.len());
            for &i in run {
                of.extend(lp.members.get(i).cloned().unwrap_or_default());
            }
            members.push(of);
            curves.push(if run.len() > 1 {
                let pieces = run
                    .iter()
                    .map(|&i| piece_nurbs(item(i)?, &|p: Point2| [p.x, p.y, 0.0], lp.at(i)))
                    .collect::<Result<Vec<_>, _>>()?;
                Some(crate::loft::joined_pieces(&pieces, zone)?)
            } else {
                None
            });
        }
        if open {
            renumber.insert(n, segments.len());
        }
        if l == 0 {
            for flags in on_axis.iter_mut().filter(|f| !f.is_empty()) {
                *flags = runs
                    .iter()
                    .map(|r| {
                        r.first()
                            .and_then(|&i| flags.get(i))
                            .copied()
                            .unwrap_or(false)
                    })
                    .collect();
            }
            *turns = core::mem::take(turns)
                .into_iter()
                .filter_map(|((k, i), v)| renumber.get(&i).map(|&j| ((k, j), v)))
                .collect();
            *snaps = core::mem::take(snaps)
                .into_iter()
                .filter_map(|(k, i)| renumber.get(&i).map(|&j| (k, j)))
                .collect();
        }
        lp.segments = segments;
        lp.parts = parts;
        lp.curves = curves;
        lp.ends = ends;
        lp.members = members;
        lp.joined = vec![false; lp.segments.len()];
    }
    Ok(())
}

/// Whether a section with unit normal `z` stands tilted from the path's unit tangent `t`
/// (beyond the frames' G1 rule, [`G1_TANGENTS`]) without its plane holding the tangent:
/// the sections a cornered sheet's runs carry rigidly (kc-make7). [`Plan`]'s `oblique` takes
/// these and a plane holding the tangent too (kc-make8).
pub(super) fn tilted(z: Vec3, t: Vec3) -> bool {
    (z - t).length() > G1_TANGENTS && z.dot(t).abs() > G1_TANGENTS
}

/// The most `d . q` over the points `q` of the loop or open chain `segments` (a region's outer loop
/// bounds it): at a vertex, or inside an arc where its normal is along `d`.
pub(super) fn reach(segments: &[Segment], d: (f64, f64), zone: f64) -> f64 {
    let len = fmath::hypot(d.0, d.1);
    let phi = fmath::atan2(d.1, d.0);
    let mut most = f64::MIN;
    for s in segments {
        // both ends: an open chain's last end is no segment's start
        for p in [s.start(), s.end()] {
            most = most.max(d.0 * p.x + d.1 * p.y);
        }
        if s.is_general() && len > 0.0 {
            // Any other curve (PF1045): its certified extent along the unit of `d`, widened by
            // `zone`, times the length of `d`: along a direction all but square to the section it
            // reaches nowhere, where the zone itself would stand it out of its own plane
            // (PF11426: a thin elliptical bar seemed to reach back over its arc's start, so its
            // lead was swept alone). Where the search fails, unbounded, which every check reads
            // as too far.
            let hi = general_reach(s, Vec2::new(d.0 / len, d.1 / len), zone)
                .map_or(f64::INFINITY, |r| r.1 * len);
            most = most.max(hi);
        }
        if let Some(g) = arc2(s)
            && len > 0.0
            && within(phi, g.a0, g.sweep)
        {
            most = most.max(d.0 * g.centre.x + d.1 * g.centre.y + g.radius * len);
        }
    }
    most
}

/// Round a closed path from station `first` (its start) to `last` (its end), the rotation
/// the plain sweep's frame comes back by: the rotation-minimising frame's turn along the
/// path, then, where the path closes on a corner, the corner's turn of the last tangent onto
/// the first (returned as its axis and angle, the closing mitre's). The pin's
/// `frame_comes_back` (solidcore-sweep `sweep/segments.rs`, a6b0e4fa843) carries its frame
/// the same way along lines and arcs; it reads a closed path's smooth joins only.
///
/// # Errors
///
/// [`Refusal::Path`] ([`FrameError::DoublesBack`]) for a closing corner that doubles back.
pub(super) fn closing_turn(
    first: &Station,
    last: &Station,
) -> Result<(Rotation, Option<(UnitVec3, f64)>), MakeError> {
    let (t_start, t_end) = (first.tangent.as_vec(), last.tangent.as_vec());
    if (t_end - t_start).length() <= G1_TANGENTS {
        return Ok((last.turn, None));
    }
    let cross = t_end.cross(t_start);
    let axis =
        cross
            .normalized()
            .ok_or(MakeError::Refused(Refusal::Path(FrameError::DoublesBack {
                index: 0,
            })))?;
    let angle = fmath::atan2(cross.length(), t_end.dot(t_start));
    Ok((
        Rotation::about(axis, angle).after(&last.turn),
        Some((axis, angle)),
    ))
}

/// How far the frame turned by `back` round a closed path leaves a profile reaching
/// `farthest` from the path, its plane's axes `x, y`, from itself where the path closes:
/// [`Refusal::ClosedTurned`] past the zone.
pub(super) fn closing_off(back: &Rotation, farthest: f64, (x, y): (Vec3, Vec3)) -> f64 {
    farthest
        * (back.apply(x) - x)
            .length()
            .max((back.apply(y) - y).length())
}

/// The farthest a point of the loop `segments` is from the profile's origin: exactly for
/// lines, arcs and circles, a bound above it for any other curve.
pub(super) fn farthest(segments: &[Segment]) -> f64 {
    let mut most = 0.0_f64;
    for s in segments {
        for p in [s.start(), s.end()] {
            most = most.max(fmath::hypot(p.x, p.y));
        }
        if let Some(g) = arc2(s) {
            let c = fmath::hypot(g.centre.x, g.centre.y);
            if c == 0.0 || within(fmath::atan2(g.centre.y, g.centre.x), g.a0, g.sweep) {
                most = most.max(c + g.radius);
            }
        }
        // Any other curve (PF1045): a bound above its reach. An ellipse arc is within its
        // longer semi-axis of its centre; a cubic, a hyperbola arc and a Bézier lie in their
        // control points' hull, so no farther than the farthest of them.
        match *s {
            Segment::Ellipse {
                centre,
                major,
                ratio,
                ..
            } => {
                let semi = fmath::hypot(major.x, major.y) * ratio.max(1.0);
                most = most.max(fmath::hypot(centre.x, centre.y) + semi);
            }
            Segment::Cubic { c1, c2, end, .. } => {
                for q in [c1, c2, end] {
                    most = most.max(fmath::hypot(q.x, q.y));
                }
            }
            Segment::Conic { apex, end, .. } => {
                for q in [apex, end] {
                    most = most.max(fmath::hypot(q.x, q.y));
                }
            }
            Segment::Bezier(b) => {
                for q in b.controls() {
                    most = most.max(fmath::hypot(q.x, q.y));
                }
            }
            _ => {}
        }
    }
    most
}

/// The least and the most `d . p` over the points `p` of `segments` (rounded outward; bounds
/// for a curve held by its control points or an ellipse by its longer semi-axis, as
/// [`farthest`] reads them), `d` a direction in the plane (PF4865: the oblique skin's fold rule
/// and guard read the profile across the path's plane). `(0, 0)` for no segments.
pub(super) fn extent_along(segments: &[Segment], d: Vec2) -> (f64, f64) {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut add = |v: f64| {
        lo = lo.min(v);
        hi = hi.max(v);
    };
    let dot = |p: Point2| d.x * p.x + d.y * p.y;
    let size = fmath::hypot(d.x, d.y);
    for s in segments {
        add(dot(s.start()));
        add(dot(s.end()));
        if let Some(g) = arc2(s) {
            let (c, phi) = (dot(g.centre), fmath::atan2(d.y, d.x));
            if within(phi, g.a0, g.sweep) {
                add(c + g.radius * size);
            }
            if within(phi + PI, g.a0, g.sweep) {
                add(c - g.radius * size);
            }
        }
        match *s {
            Segment::Ellipse {
                centre,
                major,
                ratio,
                ..
            } => {
                let semi = fmath::hypot(major.x, major.y) * ratio.max(1.0) * size;
                add(dot(centre) + semi);
                add(dot(centre) - semi);
            }
            Segment::Cubic { c1, c2, end, .. } => {
                for q in [c1, c2, end] {
                    add(dot(q));
                }
            }
            Segment::Conic { apex, end, .. } => {
                for q in [apex, end] {
                    add(dot(q));
                }
            }
            Segment::Bezier(b) => {
                for q in b.controls() {
                    add(dot(*q));
                }
            }
            _ => {}
        }
    }
    if lo > hi {
        return (0.0, 0.0);
    }
    // each value a dot of two (an arc's sum of three) rounded terms
    let pad = gamma(8) * lo.abs().max(hi.abs());
    (lo - pad, hi + pad)
}

/// The body being written from a plan.
struct Build<'p, 'd> {
    plan: &'p Plan,
    asm: Assembly<'d>,
    /// By `(section, loop, segment)`: the vertex at the segment's start.
    vertices: BTreeMap<(usize, usize, usize), VertexId>,
    /// By `(section, loop, segment)`: the segment's edge, with the sense of a use along it.
    rims: BTreeMap<(usize, usize, usize), (EdgeId, Sense)>,
    /// By `(piece, loop, segment)`: the edge along the piece from the segment's start, with
    /// the sense of a use along the path.
    rails: BTreeMap<(usize, usize, usize), (EdgeId, Sense)>,
    /// By loop: the shells in front of and behind its walls.
    sides: Vec<[ShellId; 2]>,
    /// What the sweep says of its result ([`SweepFaces::warnings`]): each vertex turned in
    /// place that collapses a feature and each wall snapped to the horn torus, named as left
    /// out.
    warnings: Vec<Warning>,
    /// The edges and faces about mitred bends.
    past: past_axis::Made,
}

impl<'p, 'd> Build<'p, 'd> {
    fn new(plan: &'p Plan, asm: Assembly<'d>) -> Self {
        Self {
            plan,
            asm,
            vertices: BTreeMap::new(),
            rims: BTreeMap::new(),
            rails: BTreeMap::new(),
            sides: Vec::new(),
            warnings: Vec::new(),
            past: past_axis::Made::default(),
        }
    }

    fn segment(&self, l: usize, i: usize) -> Result<Segment, MakeError> {
        self.plan
            .loops
            .get(l)
            .and_then(|lp| lp.segments.get(i))
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))
    }

    /// Item `i` of loop `l`'s joined B-spline, if it is a run (PF2611).
    fn form(&self, l: usize, i: usize) -> Option<&'p NurbsCurve<3>> {
        self.plan.loops.get(l).and_then(|lp| lp.form(i))
    }

    /// Item `i` of loop `l`'s circle, if it is an arc or a circle ([`Lp::circles`]).
    fn circle(&self, l: usize, i: usize) -> Option<&'p Arc2> {
        self.plan.loops.get(l).and_then(|lp| lp.circle(i))
    }

    fn count(&self, l: usize) -> usize {
        self.plan.loops.get(l).map_or(0, |lp| lp.segments.len())
    }

    /// Loop `l`'s vertex `i`: round the loop, or an open chain's own (its end the count).
    fn corner(&self, l: usize, i: usize) -> usize {
        if self.plan.open {
            i
        } else {
            i % self.count(l).max(1)
        }
    }

    /// Where loop `l`'s vertex `i` lies in the profile: the start of segment `i`, an open
    /// chain's end the end of its last.
    fn corner_point(&self, l: usize, i: usize) -> Result<Point2, MakeError> {
        let n = self.count(l);
        if self.plan.open && i == n && n > 0 {
            return self
                .plan
                .loops
                .get(l)
                .and_then(|lp| lp.ends.get(n - 1))
                .copied()
                .ok_or(MakeError::Defect(Defect::Interval));
        }
        Ok(self.segment(l, i)?.start())
    }

    /// Stored segment `i` of loop `l` as the region numbers it.
    fn at(&self, l: usize, i: usize) -> Result<SegmentRef, MakeError> {
        self.plan
            .loops
            .get(l)
            .map(|lp| lp.at(i))
            .ok_or(MakeError::Defect(Defect::Interval))
    }

    fn section(&self, k: usize) -> Result<(usize, Place), MakeError> {
        let k = k % self.plan.sections.len().max(1);
        let place = self
            .plan
            .sections
            .get(k)
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        Ok((k, place))
    }

    /// Whether the outer loop's vertex `i` stays on arc piece `p`'s axis.
    fn on_axis(&self, p: usize, l: usize, i: usize) -> bool {
        let i = self.corner(l, i);
        l == 0
            && self
                .plan
                .on_axis
                .get(p)
                .and_then(|f| f.get(i))
                .copied()
                .unwrap_or(false)
    }

    /// Whether segment `i` of loop `l` lies on arc piece `p`'s axis and sweeps no face there
    /// ([`Wall::OnAxis`]): a line between two vertices on it. An arc with both ends on the
    /// axis (a half circle turned about its diameter, PF1530) still sweeps its wall.
    fn sweeps_nothing(&self, p: usize, l: usize, i: usize) -> bool {
        p < self.plan.runs.len()
            && self
                .plan
                .surfaces
                .get(p)
                .and_then(|w| w.get(l))
                .and_then(|w| w.get(i))
                .is_some_and(Option::is_none)
    }

    /// Records that face `f` stands in for a wall within the resolution of it, `r` what lies
    /// between them, and warns of it.
    fn leave_out(&mut self, f: FaceId, r: Removed) {
        self.asm.note_removed(r);
        self.warnings.push(Warning {
            entity: Entity::Face(f),
            kind: WarningKind::FeatureRemoved { how: r.how },
        });
    }

    /// The first section, going back from `k`, that has what `same(piece)` says each arc
    /// piece passed over leaves where it was: a vertex or edge on its axis.
    fn first_section(&self, k: usize, same: impl Fn(usize) -> bool) -> usize {
        let n = self.plan.sections.len().max(1);
        let mut k = k % n;
        for _ in 0..n {
            let back = if k == 0 {
                if !self.plan.closed {
                    return k;
                }
                n - 1
            } else {
                k - 1
            };
            if back >= self.plan.runs.len() || !same(back) {
                return k;
            }
            k = back;
        }
        // every piece keeps it: a whole turn about one axis
        0
    }

    fn vertex(&mut self, k: usize, l: usize, i: usize) -> Result<VertexId, MakeError> {
        let i = self.corner(l, i);
        let k = self.first_section(k, |p| self.on_axis(p, l, i));
        let (k, place) = self.section(k)?;
        if let Some(&v) = self.vertices.get(&(k, l, i)) {
            return Ok(v);
        }
        let turn = if l == 0 {
            self.plan.turns.get(&(k, i)).copied()
        } else {
            None
        };
        let v = match turn {
            Some((point, acc, removed, _)) => {
                let v = self.asm.vertex_within(point, acc)?;
                if let Some(r) = removed {
                    self.asm.note_removed(r);
                    self.warnings.push(Warning {
                        entity: Entity::Vertex(v),
                        kind: WarningKind::FeatureRemoved { how: r.how },
                    });
                }
                v
            }
            None => self.asm.vertex(place.point(self.corner_point(l, i)?))?,
        };
        self.vertices.insert((k, l, i), v);
        Ok(v)
    }

    /// Segment `i`'s edge in section `k`: a line, a circle in a station's section, an
    /// ellipse in a mitre's.
    fn rim(&mut self, k: usize, l: usize, i: usize) -> Result<(EdgeId, Sense), MakeError> {
        let k = self.first_section(k, |p| self.sweeps_nothing(p, l, i));
        let (k, place) = self.section(k)?;
        if let Some(&e) = self.rims.get(&(k, l, i)) {
            return Ok(e);
        }
        // past a mitred bend's axis, on the plane that halves its turn
        let place = self.far_place(k, l, i).unwrap_or(place);
        let s = self.segment(l, i)?;
        let (va, vb) = (self.vertex(k, l, i)?, self.vertex(k, l, i + 1)?);
        // a tilted section's arc, and its line next to an arc piece (the revolved wall's
        // generator), as their exact NURBS forms
        let n = self.plan.runs.len();
        let before = match k {
            0 if self.plan.closed => n.checked_sub(1),
            0 => None,
            _ => Some(k - 1),
        };
        let next_to_arc = self.oblique_arc(k) || before.is_some_and(|b| self.oblique_arc(b));
        let oblique_arc = match s {
            Segment::Arc { .. } | Segment::Circle { .. } if self.plan.oblique => {
                Some(nurbs_rim(&place, (&s, None), self.at(l, i)?)?)
            }
            Segment::Line { .. } if next_to_arc => {
                Some(nurbs_rim(&place, (&s, None), self.at(l, i)?)?)
            }
            _ => None,
        };
        if let Some(curve) = oblique_arc {
            // the oblique wall's own iso curve, so the edge lies on it to the bit
            let along = curve.domain();
            let e = (
                self.asm
                    .edge(Curve::Nurbs(Arc::new(curve)), along, [va, vb])?,
                Sense::Forward,
            );
            self.rims.insert((k, l, i), e);
            return Ok(e);
        }
        let form = self.form(l, i);
        if s.is_general() || form.is_some() {
            let curve = general_rim(&place, (&s, form), self.at(l, i)?)?;
            let along = curve.domain();
            let e = (
                self.asm
                    .edge(Curve::Nurbs(Arc::new(curve)), along, [va, vb])?,
                Sense::Forward,
            );
            self.rims.insert((k, l, i), e);
            return Ok(e);
        }
        let e = match self.circle(l, i) {
            // A line to a vertex turning in place ends at its merged place, which lies on
            // the line's walls either side (the walls' common line through the section).
            None => self.asm.line(va, vb)?,
            Some(g) => {
                let ends = match g.sense {
                    Sense::Forward => [va, vb],
                    Sense::Reversed => [vb, va],
                };
                // a rim of a wall on the horn torus is the torus's own circle in the section
                // (PF3569), the arc at the profile arc's own angles
                let horn = self
                    .plan
                    .rim_gaps
                    .get(&(k, l, i))
                    .map(|(_, surface)| surface);
                let curve = arc_curve(&place, g, horn)?;
                // a rim of a wall snapped to the horn torus records how far it stands off
                // it (`Plan::rim_gaps`, PF3526)
                let accuracy = self
                    .plan
                    .rim_gaps
                    .get(&(k, l, i))
                    .and_then(|&(gap, _)| Accuracy::new(Length::from_mm(gap)))
                    .map(|acc| Recorded {
                        acc,
                        basis: Basis::Measured,
                    });
                (
                    self.asm.edge_within(curve.0, curve.1, ends, accuracy)?,
                    g.sense,
                )
            }
        };
        self.rims.insert((k, l, i), e);
        Ok(e)
    }

    /// Whether piece `p` (of a closed path, `p` past the last is the first) is an arc piece
    /// turning a tilted section, its walls revolutions.
    fn oblique_arc(&self, p: usize) -> bool {
        let n = self.plan.runs.len();
        self.plan.oblique
            && n > 0
            && matches!(self.plan.runs.get(p % n), Some(Run::Arc { .. }))
            && (self.plan.closed || p < n)
    }

    /// The edge along piece `p` from segment `i`'s start: a line, or a circle about an arc
    /// piece's axis.
    fn rail(&mut self, p: usize, l: usize, i: usize) -> Result<(EdgeId, Sense), MakeError> {
        let i = self.corner(l, i);
        if let Some(&e) = self.rails.get(&(p, l, i)) {
            return Ok(e);
        }
        let (va, vb) = (self.vertex(p, l, i)?, self.vertex(p + 1, l, i)?);
        let run = self
            .plan
            .runs
            .get(p)
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let e = match run {
            // A merged end lies on the rail's line: the line through it is the rail.
            Run::Line => self.asm.line(va, vb)?,
            Run::Arc {
                foot, axis, angle, ..
            } => {
                let (_, place) = self.section(p)?;
                let q = place.point(self.corner_point(l, i)?);
                let centre = foot + axis * (q - foot).dot(axis);
                let radial = q - centre;
                let frame = Frame::new(centre, axis, radial)
                    .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
                let circle = Circle::new(frame, Length::from_mm(radial.length()), Sense::Forward)?;
                let interval =
                    Extent1d::new(0.0, angle).ok_or(MakeError::Defect(Defect::Interval))?;
                (
                    self.asm.edge(Curve::Circle(circle), interval, [va, vb])?,
                    Sense::Forward,
                )
            }
        };
        self.rails.insert((p, l, i), e);
        Ok(e)
    }

    /// Every wall, in the record's order.
    fn walls(&mut self) -> Result<Vec<Vec<Vec<Wall>>>, MakeError> {
        for l in 0..self.plan.loops.len() {
            // A closed path's holes line hollows of their own; an open one's caps join them
            // to the outer loop's shell.
            let sides = if l == 0 || !self.plan.closed {
                self.asm.sides()?
            } else {
                self.asm.hollow()?
            };
            self.sides.push(sides);
        }
        let mut out = Vec::with_capacity(self.plan.runs.len());
        for p in 0..self.plan.runs.len() {
            let mut per_loop = Vec::with_capacity(self.plan.loops.len());
            for l in 0..self.plan.loops.len() {
                let n = self.count(l);
                let (given, turned) = self
                    .plan
                    .loops
                    .get(l)
                    .map(|lp| (lp.given, lp.turned))
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                let mut faces = vec![None; given];
                let mut halves: BTreeMap<usize, [Option<FaceId>; 2]> = BTreeMap::new();
                for i in 0..n {
                    let face = self.wall(p, l, i)?;
                    if let (Some(&r), &Wall::Face(f)) = (self.plan.removed.get(&(p, l, i)), &face) {
                        self.leave_out(f, r);
                    }
                    let (at, part) = self
                        .plan
                        .loops
                        .get(l)
                        .and_then(|lp| Some((lp.at(i), lp.parts.get(i)?.1)))
                        .ok_or(MakeError::Defect(Defect::Interval))?;
                    if part == Part::Whole {
                        // a joined run's wall is each of its segments' (PF2611)
                        let lp = self
                            .plan
                            .loops
                            .get(l)
                            .ok_or(MakeError::Defect(Defect::Interval))?;
                        let members = lp.members.get(i).map_or(&[][..], Vec::as_slice);
                        for &m in members {
                            let slot = faces
                                .get_mut(
                                    crate::extrude::given(lp.id, lp.turned, lp.given, m).segment,
                                )
                                .ok_or(MakeError::Defect(Defect::Interval))?;
                            *slot = Some(face.clone());
                        }
                        continue;
                    }
                    // a split part's face: the given segment's start is the stored end of
                    // a turned loop
                    let Wall::Face(f) = face else {
                        return Err(MakeError::Defect(Defect::Interval));
                    };
                    let before = (part == Part::First) != turned;
                    let h = halves.entry(at.segment).or_insert([None, None]);
                    if let Some(slot) = h.get_mut(usize::from(!before)) {
                        *slot = Some(f);
                    }
                }
                for (j, h) in halves {
                    let [Some(before), Some(after)] = h else {
                        return Err(MakeError::Defect(Defect::Interval));
                    };
                    let slot = faces
                        .get_mut(j)
                        .ok_or(MakeError::Defect(Defect::Interval))?;
                    *slot = Some(Wall::Split { before, after });
                }
                per_loop.push(
                    faces
                        .into_iter()
                        .collect::<Option<Vec<_>>>()
                        .ok_or(MakeError::Defect(Defect::Interval))?,
                );
            }
            out.push(per_loop);
        }
        Ok(out)
    }

    /// The wall of segment `i` of loop `l` along piece `p`: seen from its front, along the
    /// segment in the piece's start section, along the piece from its end, back along the
    /// segment in the end section, back along the piece to its start.
    fn wall(&mut self, p: usize, l: usize, i: usize) -> Result<Wall, MakeError> {
        if let Some(w) = self.past_axis(p, l, i)? {
            return Ok(w);
        }
        let surface = self
            .plan
            .surfaces
            .get(p)
            .and_then(|w| w.get(l))
            .and_then(|w| w.get(i))
            .cloned()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let Some(surface) = surface else {
            return Ok(Wall::OnAxis);
        };
        let sides = self
            .sides
            .get(l)
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        // a tilted section's curve on a line piece and every segment on an arc piece: their
        // pcurves written out (a ruled wall's rail may run against its `v`)
        let seg = self.segment(l, i)?;
        let tilted_curve = self.plan.oblique && !matches!(seg, Segment::Line { .. });
        // a revolution on an arc piece: a spindle torus's arc, the revolution of its
        // circle's form (PF1604), or a cone whose apex is within the check's pole reach of
        // its rim, the revolution of its line (PF3373)
        let revolved = matches!(surface, Surface::Procedural(_))
            && matches!(self.plan.runs.get(p), Some(Run::Arc { .. }));
        if seg.is_general()
            || self.form(l, i).is_some()
            || tilted_curve
            || (self.oblique_arc(p) && matches!(surface, Surface::Procedural(_)))
            || revolved
        {
            return self.general_wall(p, l, i, surface, sides);
        }
        if l == 0
            && matches!(seg, Segment::Line { .. })
            && let Some(f) = self.beside_turned(p, i, &surface)?
        {
            return Ok(Wall::Face(f));
        }
        let whole = self.plan.sections.len() == 1;
        if whole && matches!(surface, Surface::Plane(_)) {
            // A whole turn's plane is an annulus: a ring per end, the wider first.
            let (_, place) = self.section(0)?;
            let s = self.segment(l, i)?;
            let Some(Run::Arc { foot, axis, .. }) = self.plan.runs.first().copied() else {
                return Err(MakeError::Defect(Defect::Interval));
            };
            let radius = |q: Point2| {
                let v = place.point(q) - foot;
                (v - axis * v.dot(axis)).length()
            };
            // a ring on the axis is a point: the plane is a disc
            let mut rings = Vec::with_capacity(2);
            if !self.on_axis(p, l, i + 1) {
                rings.push((radius(s.end()), vec![self.rail(p, l, i + 1)?]));
            }
            if !self.on_axis(p, l, i) {
                let (e, sense) = self.rail(p, l, i)?;
                rings.push((radius(s.start()), vec![(e, sense.reversed())]));
            }
            rings.sort_by(|a, b| b.0.total_cmp(&a.0));
            let loops: Vec<_> = rings.into_iter().map(|(_, u)| u).collect();
            return Ok(Wall::Face(self.asm.face_between(surface, &loops, sides)?));
        }
        // A vertex on an arc piece's axis has no rail: the wall closes to it. On a horn
        // torus or a sphere (an arc centred on the axis ending on it, PF1530), or a cone (a
        // slanted line ending on the axis, its apex: the pin's #24715, a polygon corner on a
        // turn's axis) that vertex is the surface's pole, which the face's loop passes by a
        // collapsed edge of its own (as the revolve's).
        let pole = matches!(
            surface,
            Surface::Torus(_) | Surface::Sphere(_) | Surface::Cone(_)
        );
        let mut uses = Vec::with_capacity(4);
        uses.push(self.rim(p, l, i)?);
        if !self.on_axis(p, l, i + 1) {
            uses.push(self.rail(p, l, i + 1)?);
        } else if pole {
            let v = self.vertex(p, l, i + 1)?;
            uses.push((self.asm.collapsed(v)?, Sense::Forward));
        }
        let (back, back_sense) = self.rim(p + 1, l, i)?;
        uses.push((back, back_sense.reversed()));
        if !self.on_axis(p, l, i) {
            let (down, down_sense) = self.rail(p, l, i)?;
            uses.push((down, down_sense.reversed()));
        } else if pole {
            let v = self.vertex(p, l, i)?;
            uses.push((self.asm.collapsed(v)?, Sense::Forward));
        }
        Ok(Wall::Face(self.asm.face_between(
            surface,
            &[uses],
            sides,
        )?))
    }

    /// The wall of a general segment (its surface from [`wall`]), with its pcurves written out:
    /// its rims are its NURBS form in the piece's two sections, its rails lines or circles
    /// about the arc piece's axis, and the loop runs as [`Self::wall`]'s. A general segment
    /// keeps off an arc piece's axis (`touch` refuses it there); a spindle torus's arc may end
    /// on it, its rail there the revolution's pole, a collapsed edge (PF6370).
    ///
    /// - **A line piece**: the ruled surface's `u` is the rim curves' own parameter and its
    ///   `v` runs `[0, 1]` from the start section to the end ([`ruled_loop`]).
    /// - **An arc piece**: the revolution's `u` is the turn's rational arc parameter
    ///   ([`Arcs::turn`], a whole turn ending at 1) from the start section, its `v` the
    ///   reversed generator's, `-t` at the rim curve's `t`. Seen from the front, counter-clockwise
    ///   in uv: down the start rim (`u = 0`), along the end's rail, up the end rim, back
    ///   along the start's rail.
    fn general_wall(
        &mut self,
        p: usize,
        l: usize,
        i: usize,
        surface: Surface,
        sides: [ShellId; 2],
    ) -> Result<Wall, MakeError> {
        let run = self
            .plan
            .runs
            .get(p)
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let bottom = self.rim(p, l, i)?;
        let top = self.rim(p + 1, l, i)?;
        // no rail at a vertex on the arc piece's axis: a collapsed edge there (PF6370)
        let mut side = |j: usize| {
            Ok::<_, MakeError>(if self.on_axis(p, l, j) {
                let v = self.vertex(p, l, j)?;
                (self.asm.collapsed(v)?, None)
            } else {
                let (e, sense) = self.rail(p, l, j)?;
                (e, Some(sense))
            })
        };
        let start = side(i)?;
        let end = side(i + 1)?;
        let (_, place) = self.section(p)?;
        let seg = self.segment(l, i)?;
        let along = nurbs_rim(&place, (&seg, self.form(l, i)), self.at(l, i)?)?.domain();
        // A spindle torus's arc (PF1604): its rims are circles over `[0, sweep]`, each the
        // generator's angle line `v = arcs(-+t)`.
        let spindle = match (run, self.circle(l, i)) {
            (Run::Arc { .. }, Some(g)) if !self.plan.oblique => {
                let edge =
                    Extent1d::new(0.0, g.sweep).ok_or(MakeError::Defect(Defect::Interval))?;
                Spindle::of(&place, g)?.map(|sp| (sp, edge))
            }
            _ => None,
        };
        let record = match run {
            Run::Line => {
                // a line piece has no axis to end on
                let [Some(s0), Some(s1)] = [start.1, end.1] else {
                    return Err(MakeError::Defect(Defect::Interval));
                };
                ruled_loop(
                    along,
                    [0.0, 1.0],
                    [bottom, top],
                    [(start.0, s0), (end.0, s1)],
                )?
            }
            Run::Arc { angle, .. } => {
                let arcs = Arcs::turn(1.0);
                let end_u = if self.plan.sections.len() == 1 {
                    1.0
                } else {
                    arcs.parameter(angle)
                };
                let turn = Extent1d::new(0.0, angle).ok_or(MakeError::Defect(Defect::Interval))?;
                let defect = |e| MakeError::Defect(Defect::Curve(e));
                // The generator's `v` at the segment's start and end: the reversed rim's
                // domain's ends, or the spindle generator's.
                let (v_start, v_end) = match &spindle {
                    Some((sp, _)) => {
                        let d = sp.generator.domain();
                        (d.max(), d.min())
                    }
                    None => (-along.min(), -along.max()),
                };
                // A rim at `u`: `v = -t` over the rim curve's domain, or a spindle arc's
                // angle line over its circle's.
                let rim = |(e, sense): (EdgeId, Sense), u: f64, use_sense: Sense| {
                    let (curve, interval) = match &spindle {
                        Some((sp, edge)) => (
                            Curve2::AngleLine(
                                AngleLine2::new(sp.arcs, AngleAxis::V, 0.0, sp.sense, u, 0.0)
                                    .map_err(defect)?,
                            ),
                            *edge,
                        ),
                        // a line's rim whose segment runs from the higher vertex id to the
                        // lower is the edge `Assembly::line` made the other way (sense
                        // reversed): its `t` runs against the segment over the same `[0, 1]`,
                        // the segment's `s = 1 - t`, so `v = -s = t - 1` (PF3373: a cone wall
                        // written as its line's revolution on a bend between line pieces)
                        None if sense == Sense::Reversed && matches!(seg, Segment::Line { .. }) => {
                            (
                                Curve2::Line(
                                    Line2::new(
                                        Point2::new(u, -(along.min() + along.max())),
                                        Vec2::new(0.0, 1.0),
                                    )
                                    .map_err(defect)?,
                                ),
                                along,
                            )
                        }
                        None => (
                            Curve2::Line(
                                Line2::new(Point2::new(u, 0.0), Vec2::new(0.0, -1.0))
                                    .map_err(defect)?,
                            ),
                            along,
                        ),
                    };
                    Ok::<_, MakeError>(EdgeUse::new(
                        e,
                        if use_sense == Sense::Forward {
                            sense
                        } else {
                            sense.reversed()
                        },
                        UseGeom::Pcurve { curve, interval },
                    ))
                };
                // A rail at `v`, in its own parameter (the angle from the start section); at
                // a pole the collapsed edge, a line in `u` over its `[0, 1]` the loop's way.
                let unit = Extent1d::new(0.0, 1.0).ok_or(MakeError::Defect(Defect::Interval))?;
                let rail = |(e, sense): (EdgeId, Option<Sense>), v: f64, use_sense: Sense| {
                    let Some(sense) = sense else {
                        let (from, d) = match use_sense {
                            Sense::Forward => (0.0, end_u),
                            Sense::Reversed => (end_u, -end_u),
                        };
                        let line =
                            Line2::new(Point2::new(from, v), Vec2::new(d, 0.0)).map_err(defect)?;
                        return Ok(EdgeUse::new(
                            e,
                            Sense::Forward,
                            UseGeom::Pcurve {
                                curve: Curve2::Line(line),
                                interval: unit,
                            },
                        ));
                    };
                    Ok::<_, MakeError>(EdgeUse::new(
                        e,
                        if use_sense == Sense::Forward {
                            sense
                        } else {
                            sense.reversed()
                        },
                        UseGeom::Pcurve {
                            curve: Curve2::AngleLine(
                                AngleLine2::new(arcs, AngleAxis::U, 0.0, Sense::Forward, v, 0.0)
                                    .map_err(defect)?,
                            ),
                            interval: turn,
                        },
                    ))
                };
                LoopRecord::new(vec![
                    rim(bottom, 0.0, Sense::Forward)?,
                    rail(end, v_end, Sense::Forward)?,
                    rim(top, end_u, Sense::Reversed)?,
                    rail(start, v_start, Sense::Reversed)?,
                ])
            }
        };
        Ok(Wall::Face(self.asm.face_records_between(
            surface,
            vec![record],
            sides,
        )?))
    }

    /// An open path's cap at its start or its end: the section's loops, the outer one
    /// first, its front facing out of the path.
    fn cap(&mut self, end: bool) -> Result<FaceId, MakeError> {
        let k = if end { self.plan.runs.len() } else { 0 };
        let (_, place) = self.section(k)?;
        let [t_start, t_end] = self.plan.tangents;
        // a tilted section's cap lies in its carried plane, which the path crosses with its
        // normal (`crossing`, made positive by [`built`])
        let (start_out, end_out) = if self.plan.oblique {
            let n = place.ex.cross(place.ey);
            (n * -1.0, n)
        } else {
            (t_start * -1.0, t_end)
        };
        let normal = if end { end_out } else { start_out };
        let frame =
            Frame::new(place.at, normal, place.ex).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        let plane = Plane::new(frame);
        let mut loops = Vec::with_capacity(self.plan.loops.len());
        let mut bounds = Vec::new();
        for l in 0..self.plan.loops.len() {
            let mut uses = Vec::with_capacity(self.count(l));
            let mut reaches = Vec::with_capacity(self.count(l));
            for i in 0..self.count(l) {
                let rim = self.rim(k, l, i)?;
                uses.push(rim);
                reaches.push(self.off_cap((k, l, i), rim.0, &plane, end)?);
            }
            if !end {
                uses.reverse();
                for u in &mut uses {
                    u.1 = u.1.reversed();
                }
                reaches.reverse();
            }
            loops.push(uses);
            bounds.extend(reaches);
        }
        let sides = self.asm.sides()?;
        self.asm
            .face_within(Surface::Plane(plane), &loops, bounds, sides)
    }
}

#[cfg(test)]
mod tests {
    //! The exact fold test (`unfolded`, kc-make9) on its own: the plane `z = 0`, an arc
    //! piece's axis along `(1, 0, 1)` meeting it at `(2, 0, 0)`, so the turn carries points
    //! along the plane on the line `y = 0` and a point `d` from the meeting in the plane is
    //! at least `d / sqrt 2` from the axis.
    use super::*;

    fn decide(points: &[[f64; 2]]) -> bool {
        let chain: Vec<Segment> = points
            .windows(2)
            .map(|w| Segment::line(Point2::new(w[0][0], w[0][1]), Point2::new(w[1][0], w[1][1])))
            .collect();
        let res = Document::default().resolution();
        let axis = Vec3::new(1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
        unfolded(
            &chain,
            (Point3::ORIGIN, Vec3::X, Vec3::Y),
            Point3::new(1.0, 0.0, -1.0),
            axis,
            res,
            res.zone().mm(),
        )
    }

    #[test]
    fn a_chain_folds_where_two_of_its_points_share_a_circle_about_the_axis() {
        // on one side of the fold line, clear of the axis: embedded
        assert!(decide(&[[2.0, 1.0], [5.0, 1.0]]));
        // across the fold line obliquely: folded to a corner on it, still embedded
        assert!(decide(&[[3.0, -1.0], [4.0, 1.0]]));
        // across it square: each point's mirror image on the chain, folded
        assert!(!decide(&[[3.0, -1.0], [3.0, 1.0]]));
        // two pieces mirror images of each other: folded
        assert!(!decide(&[[3.0, 1.0], [4.0, 0.5], [3.0, -1.0], [3.0, -2.0]]));
        // a billionth of a millimetre from the axis's meeting with the plane: refused
        assert!(!decide(&[[2.0, 1e-9], [5.0, 1e-9]]));
        // through the meeting: on the axis, refused
        assert!(!decide(&[[2.0, -1.0], [2.0, 1.0]]));
    }

    /// Row `PF7114`: a turn of 0.001 about an axis at `x = 2^16 + 2`, `z = 2^24`, the profile's
    /// vertex `short` short of it: both sections place it at one rounded point, and between them it
    /// still turns on a circle of radius `short`.
    fn turned_at_one_rounded_place(short: f64) -> (Point3, Option<f64>, bool) {
        let (x, z, turn) = (65_536.0, 16_777_216.0, 0.001);
        let (s, c) = fmath::sin_cos(turn);
        let place = |at: Point3, ex: Vec3| Place {
            at,
            ex,
            ey: Vec3::Y,
            rigid: true,
        };
        let from = place(Point3::new(x, 0.0, z), Vec3::X);
        let to = place(
            Point3::new(x + (2.0 - 2.0 * c), 0.0, z + 2.0 * s),
            Vec3::new(c, 0.0, -s),
        );
        let after = to.at + Vec3::new(s, 0.0, c) * 10.0;
        let sections = [
            place(Point3::new(x, 0.0, z - 10.0), Vec3::X),
            from,
            to,
            place(after, to.ex),
        ];
        let q = Point2::new(2.0 - short, 0.0);
        assert_eq!(from.point(q), to.point(q), "one rounded place");
        let runs = [
            Run::Line,
            Run::Arc {
                foot: Point3::new(x + 2.0, 0.0, z),
                axis: Vec3::Y,
                u: Vec3::X * -1.0,
                angle: turn,
            },
            Run::Line,
        ];
        let corners = [
            Point2::new(-4.0, -3.0),
            Point2::new(1.0, -3.0),
            q,
            Point2::new(1.0, 3.0),
            Point2::new(-4.0, 3.0),
        ];
        let outer: Vec<Segment> = (0..5)
            .map(|i| Segment::line(corners[i], corners[(i + 1) % 5]))
            .collect();
        let on = vec![Vec::new(), vec![false, false, true, false, false]];
        let zone = Document::default().resolution().zone().mm();
        let (turns, _) = turns(&on, &runs, &sections, &outer, (false, None), zone).unwrap();
        let (at, acc, _, moved) = turns[&(1, 2)];
        (at, acc, moved.is_some())
    }

    #[test]
    fn a_vertex_turning_between_two_equal_rounded_places_says_so() {
        let (_, acc, moved) = turned_at_one_rounded_place(5e-7);
        assert!(moved, "it turns on a circle");
        // the circle's far side from the vertex, less the rounding of `x`
        assert!(acc.is_some_and(|a| a >= 4.9e-7), "{acc:?}");
    }

    #[test]
    fn a_vertex_on_the_axis_does_not_turn() {
        let (at, acc, moved) = turned_at_one_rounded_place(0.0);
        assert_eq!(at, Point3::new(65_538.0, 0.0, 16_777_216.0));
        assert!(acc.is_none() && !moved, "{acc:?}");
    }

    /// Along a direction square to its plane but for a rounding, an ellipse reaches no farther than
    /// that rounding takes it (PF11426); along one in the plane, its half axis within the zone.
    #[test]
    fn an_ellipse_does_not_stand_out_of_its_own_plane() {
        let ends = [Point2::new(2.0, 0.0), Point2::new(-2.0, 0.0)];
        let major = Vec2::new(2.0, 0.0);
        let half = Segment::ellipse(Point2::ORIGIN, major, 0.5, ends, Sense::Forward);
        let zone = 1e-5;
        let across = reach(&[half], (0.0, 1.0), zone);
        assert!((1.0..=1.0 + 3.0 * zone).contains(&across), "{across}");
        let square = reach(&[half], (0.0, 1e-16), zone);
        assert!((1e-16..1.1e-16).contains(&square), "{square}");
        assert_eq!(reach(&[half], (0.0, 0.0), zone), 0.0);
    }

    /// An oblique circular region that stays millimetres clear of an arc piece's axis must not
    /// be split by `split_touches` (which projects and normalizes `-u` assuming a square plane).
    #[test]
    fn oblique_circle_clear_of_arc_axis_is_not_split() {
        let doc = Document::default();
        let res = doc.resolution();
        let circle = Region::new(
            vec![Segment::circle(Point2::new(8.0, 20.0), 2.0, Sense::Forward)],
            Vec::new(),
            res,
        )
        .unwrap();
        let path = Path::new(
            &[Piece::Arc {
                centre: Point3::ORIGIN,
                axis: UnitVec3::Z,
                start: Point3::new(10.0, 0.0, 0.0),
                angle: core::f64::consts::FRAC_PI_4,
            }],
            res,
        )
        .unwrap();
        let n = Vec3::new(0.6, 0.6, 0.28_f64.sqrt());
        let ex = Vec3::new(-0.8, 0.45, 0.6 * 0.28_f64.sqrt() / 0.8);
        let frame = Frame::new(Point3::new(10.0, 0.0, 0.0), n, ex).unwrap();
        let plan = Plan::new(Profile::Region(&circle), &[], &frame, &path, doc).unwrap();
        assert_eq!(
            plan.loops[0].segments.len(),
            1,
            "tilted circle 5+ mm off the axis was falsely split into {} segments",
            plan.loops[0].segments.len()
        );
    }

    /// `station_at`, `corner_normals`, `section_pieces`, `capped_at`, and `is_past` behave as
    /// expected on cornered and smooth joints.
    #[test]
    fn path_and_section_index_helpers_behave_as_expected() {
        let res = Document::default().resolution();
        let path = Path::new(
            &[
                Piece::Line {
                    from: Point3::ORIGIN,
                    to: Point3::new(10.0, 0.0, 0.0),
                },
                Piece::Line {
                    from: Point3::new(10.0, 0.0, 0.0),
                    to: Point3::new(10.0, 10.0, 0.0),
                },
            ],
            res,
        )
        .unwrap();
        let PathStations {
            joints,
            stations,
            corners,
        } = path_stations(&path).unwrap();
        assert_eq!(joints.len(), 2);
        assert_eq!(corners, 1);
        // 2 piece starts + end + 1 corner mitre = 4 stations
        assert_eq!(stations.len(), 4);
        assert!(station_at(&stations, 0).is_ok());
        assert!(matches!(
            station_at(&stations, 99),
            Err(MakeError::Defect(Defect::Interval))
        ));

        let closing = Some(Vec3::new(-1.0, 1.0, 0.0).normalized().unwrap().as_vec());
        let normals = corner_normals(&joints, closing).unwrap();
        assert_eq!(normals[0], closing);
        let mid = normals[1].expect("90-degree corner has a bisector normal");
        assert!((mid.x - core::f64::consts::FRAC_1_SQRT_2).abs() < 1e-12);
        assert!((mid.y - core::f64::consts::FRAC_1_SQRT_2).abs() < 1e-12);

        assert_eq!(section_pieces(0, 3, 3), [0, 2]);
        assert_eq!(section_pieces(3, 3, 3), [0, 2]);
        assert_eq!(section_pieces(2, 3, 4), [2, 1]);
        assert_eq!(capped_at(&[Cap::None], 5), Cap::None);
        assert!(is_past(&[None, Some(1.0)], 1));
        assert!(!is_past(&[None, Some(1.0)], 0));
    }

    /// `path_stations`, `check_mitre_rooms`, and `build_sections` reject corners on arcs, detect
    /// overlapping mitres, and stretch the section at a corner.
    #[test]
    fn path_stations_mitre_rooms_and_sections_handle_corners() {
        let doc = Document::default();
        let res = doc.resolution();
        let zone = res.zone().mm();

        // Corner between a line and an arc is rejected by `path_stations`.
        let arc_corner = Path::new(
            &[
                Piece::Line {
                    from: Point3::ORIGIN,
                    to: Point3::new(10.0, 0.0, 0.0),
                },
                Piece::Arc {
                    centre: Point3::new(10.0, 10.0, 0.0),
                    axis: UnitVec3::Z,
                    start: Point3::new(10.0, 0.0, 0.0),
                    angle: core::f64::consts::FRAC_PI_2,
                },
            ],
            res,
        )
        .unwrap();
        // Smooth line-into-arc is accepted (0 corners).
        assert_eq!(path_stations(&arc_corner).unwrap().corners, 0);
        let sharp_arc = Path::new(
            &[
                Piece::Line {
                    from: Point3::ORIGIN,
                    to: Point3::new(0.0, 10.0, 0.0),
                },
                Piece::Arc {
                    centre: Point3::new(0.0, 20.0, 0.0),
                    axis: UnitVec3::Z,
                    start: Point3::new(0.0, 10.0, 0.0),
                    angle: core::f64::consts::FRAC_PI_2,
                },
            ],
            res,
        )
        .unwrap();
        assert!(matches!(
            path_stations(&sharp_arc),
            Err(MakeError::Unsupported(Unsupported::CornerOnArc {
                corner: 0
            }))
        ));

        // Square profile [-2, 2]^2 on a U-path with a short 1 mm bridge: mitres overlap on piece 1.
        let square = Region::new(
            vec![
                Segment::line(Point2::new(-2.0, -2.0), Point2::new(2.0, -2.0)),
                Segment::line(Point2::new(2.0, -2.0), Point2::new(2.0, 2.0)),
                Segment::line(Point2::new(2.0, 2.0), Point2::new(-2.0, 2.0)),
                Segment::line(Point2::new(-2.0, 2.0), Point2::new(-2.0, -2.0)),
            ],
            Vec::new(),
            res,
        )
        .unwrap();
        let u_path = |bridge: f64| {
            Path::new(
                &[
                    Piece::Line {
                        from: Point3::ORIGIN,
                        to: Point3::new(10.0, 0.0, 0.0),
                    },
                    Piece::Line {
                        from: Point3::new(10.0, 0.0, 0.0),
                        to: Point3::new(10.0, bridge, 0.0),
                    },
                    Piece::Line {
                        from: Point3::new(10.0, bridge, 0.0),
                        to: Point3::new(0.0, bridge, 0.0),
                    },
                ],
                res,
            )
            .unwrap()
        };
        let frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        let ctx = PlanContext {
            axes: [*frame.x(), *frame.y()],
            zone,
            oblique: false,
            closed: false,
            open: false,
        };
        let ps_short = path_stations(&u_path(1.0)).unwrap();
        let rigid_short: Vec<_> = (0..3)
            .map(|i| {
                let s = ps_short.stations[i];
                (
                    Place::station(&s, ctx.axes[0], ctx.axes[1]),
                    s.tangent.as_vec(),
                )
            })
            .collect();
        let outer = square.outer().segments();
        assert!(matches!(
            check_mitre_rooms(
                &ps_short.joints,
                &rigid_short,
                outer,
                None,
                [Vec3::X, -Vec3::X],
                ctx,
            ),
            Err(MakeError::Refused(Refusal::MitresMeet { piece: 1 }))
        ));

        // With a 10 mm bridge, mitre rooms pass and `build_sections` produces 4 sections with
        // stretched mitre axes (length sqrt(2)) at corners 1 and 2.
        let ps_wide = path_stations(&u_path(10.0)).unwrap();
        let rigid_wide: Vec<_> = (0..3)
            .map(|i| {
                let s = ps_wide.stations[i];
                (
                    Place::station(&s, ctx.axes[0], ctx.axes[1]),
                    s.tangent.as_vec(),
                )
            })
            .collect();
        assert!(
            check_mitre_rooms(
                &ps_wide.joints,
                &rigid_wide,
                outer,
                None,
                [Vec3::X, -Vec3::X],
                ctx,
            )
            .is_ok()
        );
        let sections = build_sections(
            &ps_wide.joints,
            &ps_wide.stations,
            &rigid_wide,
            [&ps_wide.stations[0], &ps_wide.stations[3]],
            None,
            ctx,
        )
        .unwrap();
        assert_eq!(sections.len(), 4);
        assert!((sections[0].ex.length() - 1.0).abs() < 1e-12);
        assert!((sections[1].ex.length() - SQRT_2).abs() < 1e-12);
    }

    /// `Plan::new`, `plan_arc_run`, and `check_rail_lengths` refuse mismatched resolution, an
    /// open square chain touching an arc piece's axis, and edges whose length or arc width fails
    /// to clear the resolution zone.
    #[test]
    fn plan_refuses_resolution_mismatch_open_tight_arc_and_short_rails() {
        let doc = Document::default();
        let res = doc.resolution();
        let zone = res.zone().mm();

        // 1. Mismatched resolution between profile and document.
        let coarse = Document::with_resolution(Resolution::new(Length::from_mm(1e-3)).unwrap());
        let line_chain = Polycurve::new(
            vec![Segment::line(Point2::new(0.0, 0.0), Point2::new(2.0, 0.0))],
            res,
        )
        .unwrap();
        let line_path = Path::new(
            &[Piece::Line {
                from: Point3::ORIGIN,
                to: Point3::new(0.0, 0.0, 10.0),
            }],
            res,
        )
        .unwrap();
        assert!(matches!(
            Plan::new(
                Profile::Chain(&line_chain),
                &[],
                &Frame::WORLD,
                &line_path,
                coarse,
            ),
            Err(MakeError::Refused(Refusal::Resolution { .. }))
        ));

        // 2. Open square chain reaching right onto an arc piece's axis (`in_band && open`).
        let arc_path = Path::new(
            &[Piece::Arc {
                centre: Point3::ORIGIN,
                axis: UnitVec3::Z,
                start: Point3::new(10.0, 0.0, 0.0),
                angle: core::f64::consts::FRAC_PI_2,
            }],
            res,
        )
        .unwrap();
        let touching_chain = Polycurve::new(
            vec![Segment::line(
                Point2::new(-10.0, 0.0),
                Point2::new(-5.0, 0.0),
            )],
            res,
        )
        .unwrap();
        let arc_frame = Frame::new(Point3::new(10.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
        assert!(matches!(
            Plan::new(
                Profile::Chain(&touching_chain),
                &[],
                &arc_frame,
                &arc_path,
                doc,
            ),
            Err(MakeError::Refused(Refusal::TightArc { piece: 0, .. }))
        ));

        // 3. `check_rail_lengths`: short line length and short arc width both return ShortPiece.
        let loops = plan_loops(Profile::Chain(&line_chain)).unwrap();
        let ctx = PlanContext {
            axes: [Vec3::X, Vec3::Y],
            zone,
            oblique: false,
            closed: false,
            open: true,
        };
        let short_sections = [
            Place {
                at: Point3::ORIGIN,
                ex: Vec3::X,
                ey: Vec3::Y,
                rigid: true,
            },
            Place {
                at: Point3::new(0.0, 0.0, 0.5 * zone),
                ex: Vec3::X,
                ey: Vec3::Y,
                rigid: true,
            },
        ];
        assert!(matches!(
            check_rail_lengths(&[Run::Line], &short_sections, &loops, &[], &[None], ctx),
            Err(MakeError::Refused(Refusal::ShortPiece { piece: 0, .. }))
        ));

        // Arc turning 3 rad at radius 0.4 * zone: arc length (1.2 * zone) clears `zone`, while
        // chord width (2 * 0.4 * zone = 0.8 * zone) fails `rail_width`.
        let r = 0.4 * zone;
        let run = Run::Arc {
            foot: Point3::ORIGIN,
            axis: Vec3::Z,
            u: Vec3::X,
            angle: 3.0,
        };
        let arc_sections = [
            Place {
                at: Point3::new(r, 0.0, 0.0),
                ex: Vec3::X,
                ey: Vec3::Y,
                rigid: true,
            },
            Place {
                at: Point3::new(r * fmath::cos(3.0), r * fmath::sin(3.0), 0.0),
                ex: Vec3::X,
                ey: Vec3::Y,
                rigid: true,
            },
        ];
        assert!(matches!(
            check_rail_lengths(&[run], &arc_sections, &loops, &[], &[None], ctx),
            Err(MakeError::Refused(Refusal::ShortPiece { piece: 0, .. }))
        ));
    }
}
