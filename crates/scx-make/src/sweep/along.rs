// Written for solidcorex. Apache-2.0.
//! The sweep by laws along a smooth path of lines and arcs (task CO31): the profile
//! carried along the path (perpendicular, parallel or upright, PF1044), twisted and scaled
//! in proportion to the arc length, its walls faces on the procedural path sweep
//! ([`scx_surface::PathMotion`], research 77 `PK3b`, carried by [`scx_surface::Carry`]).
//!
//! - **Orientation.** A parallel profile only moves ([`Carry::Parallel`]), twisted and
//!   sized about the start tangent (PF5873): with no twist or scale, or drawn square to the
//!   start, its sections lie in parallel planes the path crosses one way by at least the
//!   least angle, so no two meet; leaning under the laws its sections leave its plane's
//!   direction, and [`super::law_lean`] holds its walls to the least `t . t0` over the path.
//!   No arc's axis bounds it; it need only start on the path, its plane facing
//!   either way (facing back, each wall's generator runs with its loop, so the walls'
//!   natural normals still face out). An upright one ([`Carry::Upright`]) stands square to
//!   the path as a perpendicular one does, turned in its plane by the direction. The
//!   least crossing and the least sine hold at the stations ([`super::placements`]) and
//!   are read again over every piece in closed form ([`PathMotion::tangent_along`]), since
//!   the walls carry the law between the stations. The pin skins sections through the
//!   stations (`sweep_controlled`), checking the limits only there.
//!
//! - **An oblique plain profile** (PF1046): the plain sweep's profile not at the path's start
//!   or not square to it is carried rigidly from where it lies, as the pin's
//!   `sweep_along_segments` carries it (each line moving it, each arc turning it about its
//!   axis: the rotation-minimising frame of lines and arcs). Its walls fold unless every
//!   piece carries every profile point across the carried plane one way
//!   ([`crosses_one_way`], refused [`LawFault::Crossing`]; the pin does not check), which
//!   also keeps it off an arc's axis; its caps lie in its own plane, carried.
//!   Along one straight line it does not come here: it is the plain walls' exact oblique prism
//!   (PF8675).
//! - **One motion for every wall.** Each profile segment's wall is the procedural sweep of
//!   that segment by one [`PathMotion`]: the definition is the law exactly (the placement at
//!   every arc length), and the net is `FT7`'s fit within the resolution's approximation
//!   tolerance, carrying its own proof ([`scx_surface::Procedural::proof`]).
//! - **A wall's face** is the `uv` rectangle `[0, L] x [v0, v1]` of its surface, `L` the
//!   path's length. Its generator runs against the profile loop, so the surface's natural
//!   normal (`dS/du x dS/dv`, the tangent crossed with the generator's travel) faces away
//!   from the solid for the counter-clockwise outer loop and the clockwise holes alike.
//! - **Edges.** The profile at the start is the generator itself; at the end it is the
//!   generator placed by the end's [`Placement`] (a similarity, so a line stays a line over
//!   `[0, 1]`, a circle a circle over the same angles and an arc's rational form its image).
//!   A profile vertex's path is the net's row through it on the wall whose generator starts
//!   there. Both walls beside it are read by their definitions, which meet on the one
//!   definition curve, so each use along it records that net's bound (PF2389).
//! - **Bands** (PF1758): on a straight path, an arc centred on the path's line with a wall of
//!   another kind beside it at both ends is turned onto its own circle by the twist and grown
//!   about its centre by the end scale, so its wall is a band of an exact cylinder or cone
//!   ([`Axial`]), decided up front; its rims are circle arcs, its vertices' paths the rows of
//!   the walls beside it, run by the twist's angle so the band's pcurves are angle lines.
//! - **Flat walls** ([`flat_wall`]): on a straight path with no twist every point of the profile
//!   runs straight, all of them to one point (or side by side at an end scale of 1), so the wall
//!   of a straight side is a plane at any end scale (#4503). It is held as one, and every
//!   vertex's path there is a line.
//! - **Caps** are the profile at each end, in the planes square to the path there.
//! - **A chain** ([`Profile::Chain`], [`sweep_open`](crate::sweep_open), KC-18 item 2) has
//!   its walls alone, as one sheet with no caps: an open chain's run has one more vertex than
//!   walls, each end vertex's path on the one wall ending there, and its rims at the path's
//!   two ends the sheet's free edges with those paths.
//!
//! The pin builds a sweep with laws by skinning sections at stations (`sweep_stations`),
//! which carries no bound between them, and refuses an arc with an end scale ("ledger
//! path-scaled"); this build carries the law itself.

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Document, EdgeId, EdgeUse, FaceId, Fin, LoopRecord, UseGeom, VertexId};
use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, AngleLine2, Circle, Curve, Curve2, Line, Line2};
use scx_num::cert::Recorded;
use scx_num::certified::{Bounded, Verdict, gamma};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{LoopId, Region, Segment, SegmentRef};
use scx_surface::{
    Carry, Cone, Cylinder, Generator, PathMotion, Plane, Procedural, ProceduralError, Surface,
    SurfaceError, Sweep,
};

use super::skin::joined_in_sections;
use super::{LawFault, Orientation, Placement, Shape};
use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, JoinedRoute, MakeError, Refusal, Unsupported};
use crate::extrude::{given, piece_nurbs, runs_of, segment_nurbs};
use crate::frames::{G1_TANGENTS, Path, Piece, Station, Stop, frames};
use crate::screw::{ccw_sweep, circle_nurbs};
use crate::sweep::walls::{
    Profile, Run, SweepFaces, farthest, leaning_clears_axis, rail_length, reach, region_across,
};
use crate::sweep::within::{Within, part};

mod coils;

/// How far (mm) a path, or a side given as a curve, may be from a line, or a side's end from
/// parallel to its start, for the side's wall to be a plane: the rounding of their points, far
/// within the zone, so the wall's edges lie in its plane as they are.
const STRAIGHT: f64 = 1e-9;

/// One wall: its generator (running against the loop), the generator's range, and the
/// generator placed at the path's end over the same range.
struct Wall {
    generator: Curve,
    range: Extent1d,
    end: Curve,
    /// For a whole circle centred on a straight path's line: its wall exactly (KC-4).
    round: Option<Round>,
    /// For an arc: the conic the wall's sweep holds in closed form (PF1758), `generator`
    /// being its exact NURBS image in the same parameter (for the rims and the hull).
    conic: Option<Generator>,
    /// For an arc centred on a straight path's line: its wall exactly ([`Axial`], PF1758),
    /// once both its vertices have a wall of another kind beside it.
    axial: Option<Axial>,
}

/// An arc of the profile centred on a straight path's line, the profile square to it
/// (PF1758, generalising [`Round`] from whole circles to arcs): the twist turns it about its
/// own centre and the end scale grows it about that centre, so its wall is exactly a band of
/// a cylinder, or of a cone under an end scale, between its two vertices' paths (helices
/// under a twist, the band's [`AngleLine2`]s), its rims arcs of circles. The band is decided
/// up front, from the path, the profile and the law: no wall is fitted for it.
#[derive(Clone, Copy)]
struct Axial {
    /// The arc's centre at the start and at the end.
    centres: [Point3; 2],
    /// From the centre to the generator's start, at the start and at the end.
    arms: [Vec3; 2],
    /// The generator's way round the path's way.
    turn: Sense,
    /// The arc's angle.
    angle: f64,
    /// The segment's own sense: forward for the counter-clockwise outer loop, as [`Round`]'s.
    sense: Sense,
}

/// A whole circle of the profile centred on a straight path's line, the profile square to it
/// (KC-4, SolidCraft's `circle_on_axis` on its `straight_axis`): the twist turns it onto
/// itself and the end scale grows it in proportion to the length, so its wall is exactly a
/// cylinder, or a cone under an end scale, its seam the straight line between its seam
/// points at the two ends. SolidCraft skins the rest and cuts such holes back as cylinders
/// by a Boolean; here the wall is that surface from the start.
#[derive(Clone, Copy)]
struct Round {
    /// The circle's centre at the start and at the end.
    centres: [Point3; 2],
    /// Its radius at the start and at the end.
    radii: [f64; 2],
    /// The unit direction of its seam from its centre (the same at both ends).
    seam: Vec3,
    /// The segment's own sense: forward for the counter-clockwise outer loop.
    sense: Sense,
}

/// One edge of a vertex's path along the walls: the face's `u` at its parameter `t` is
/// `u_at_zero + per t`, over `over`. `bound` is the net's bound where the edge's curve is a
/// wall's net row ([`scx_surface::Procedural::row_record`]): every face beside it is read
/// by its definition, which runs within that bound of the row (PF2389); `None` where the
/// edge is the point's exact path.
#[derive(Clone)]
struct Rail {
    edge: EdgeId,
    u_at_zero: f64,
    per: f64,
    over: Extent1d,
    bound: Option<Arc<Recorded>>,
}

/// A pinch of the region (`Region::with_pinches`): its point in the profile's plane, its
/// vertices at the path's two ends, and its path, made by the first loop through it.
struct Pin {
    at: Point2,
    ends: [VertexId; 2],
    rail: Option<Vec<Rail>>,
}

/// A profile loop: its walls in the stored order (one per segment, or one per run of
/// segments joined, PF2617), its vertices' points at the start and at the end (vertex `i` at
/// the start of wall `i`), and where each wall goes in [`SweepFaces::walls`].
struct Lp {
    walls: Vec<Wall>,
    /// its vertices in the profile's plane: a pinch among them is shared with the loops there
    at: Vec<Point2>,
    starts: Vec<Point3>,
    ends: Vec<Point3>,
    /// By wall: the segments (as given) it stands for, one but a joined run's (PF2617).
    given: Vec<Vec<usize>>,
    /// The loop's segment count: [`SweepFaces::walls`] names a face for each.
    segments: usize,
    /// An open chain's run: one more vertex than walls, its two end vertices free.
    open: bool,
}

/// A procedural error from a motion already checked: the caller's defect never, ours.
/// Not [`ProceduralError::TooFine`] either, the one limit a sweep's definition has: it caps a
/// screw's net (`Sweep::new` counts a screw's rows), and the motion here is always a path's,
/// whose net is fitted under the fit's own cap, which ends the search (its `Ended`) and does
/// not refuse (row `PF2994`).
fn procedural(e: ProceduralError) -> MakeError {
    MakeError::Defect(Defect::Surface(SurfaceError::Procedural(e)))
}

fn interval(a: f64, b: f64) -> Result<Extent1d, MakeError> {
    Extent1d::new(a, b).ok_or(MakeError::Defect(Defect::Interval))
}

/// Sweeps `profile`, placed in `plane`'s `x, y` plane at the path's start, along the smooth
/// open `path` of lines and arcs by `shape` (perpendicular), with `end` the end's placement:
/// a region's walls and caps as a solid, a chain's walls alone as one sheet.
///
/// `promotes` is whether a side given as a curve may be read as the straight line it is
/// ([`scx_brep::op::Settings::promotes`]).
///
/// # Errors
///
/// - [`Unsupported::HelixPiece`] for a helix piece (module [`super`]'s docs).
/// - [`Refusal::Placement`] when `plane` is not at the path's start along its tangent (a
///   parallel profile's: not at the path's start).
/// - [`Refusal::Law`]: a parallel profile the path crosses by no more than the least angle,
///   or an upright direction the tangent comes within the least sine of, anywhere on it.
/// - [`Refusal::TightArc`] when a profile square to the path, at its largest along it,
///   reaches an arc piece's axis; [`Refusal::ArcTurn`] for an arc piece of a whole turn or
///   more.
/// - [`Unsupported::Segment`] for a profile segment of a kind [`segment_nurbs`] does not
///   take.
/// - A [`Defect`] when a surface or the body does not finish, or [`MakeError::Full`].
pub(super) fn build(
    profile: Profile<'_>,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    shape: &Shape,
    (at, placed): (&[f64], &[Placement]),
    (doc, promotes): (Document, bool),
) -> Result<Made<SweepFaces>, MakeError> {
    let res = doc.resolution();
    let end = placed.last().ok_or(MakeError::Defect(Defect::Interval))?;
    let zone = res.zone().mm();
    for (i, (piece, ..)) in path.joints().enumerate() {
        if matches!(piece, Piece::Helix { .. }) {
            return Err(MakeError::Unsupported(Unsupported::HelixPiece { piece: i }));
        }
    }
    let [first] = *frames(path, &[Stop::At(0.0)])
        .map_err(|e| MakeError::Defect(Defect::Station(e)))?
        .as_slice()
    else {
        return Err(MakeError::Defect(Defect::Interval));
    };
    // A parallel profile only needs to start on the path; one by laws stands square to it;
    // the plain sweep's is carried from wherever it lies (`oblique`, PF1046).
    let parallel = matches!(shape.orientation, Orientation::Parallel { .. });
    let oblique = !on_start(plane, &first, zone) && *shape == Shape::PLAIN;
    let offset = plane.origin().distance(first.at);
    // A profile square to the path may face back against it (PF3673): drawn with its
    // plane's normal against the path's way, its loops run with the walls (`with`, below).
    let back = plane.z().dot(*first.tangent) < 0.0;
    let tilt = if parallel {
        0.0
    } else if back {
        (*plane.z() + first.tangent.as_vec()).length()
    } else {
        (*plane.z() - first.tangent.as_vec()).length()
    };
    // A profile tilted from the start under a twist or an end scale is carried from where
    // it lies, keeping its lean, the laws turning and sizing it about the start's tangent
    // (PF5849; the pin's `controlled_stations`, as `scx_paths`' skin carries it, PF3565); a
    // parallel one too (PF5873), which needs no tilt test to start.
    let far = farthest(profile.outer()) + offset;
    let tilted = !oblique
        && super::tilted_by_laws(
            plane.z().as_vec(),
            first.tangent.as_vec(),
            shape,
            (far, zone),
        );
    if !(oblique || (offset <= zone && (tilt <= G1_TANGENTS || tilted))) {
        return Err(MakeError::Refused(Refusal::Placement { offset, tilt }));
    }
    // The laws hold at the stations (`placements`); the walls carry them between, so they
    // are read over every piece in closed form (`carry`).
    let length = path.length();
    let carry = carry(path, plane, &first, shape, res)?;
    // A profile drawn with its plane's normal against the path's way (parallel, oblique or,
    // PF3673, square to the path facing back): its loops run clockwise seen along the path,
    // so each wall's generator runs with its loop. An oblique region's way is the sign its
    // walls cross its carried plane by (below).
    let mut with = back;
    let (x, y) = (*plane.x(), *plane.y());
    let lift = |q: Point2| plane.origin() + (x * q.x + y * q.y);
    let place = |q: Point2| end.place(lift(q));

    // The profile at its largest stays off every arc's axis (`clear_of_axes`): under a
    // twist its farthest point is the reach in every direction; untwisted, its reach towards
    // each arc's axis (PF1788).
    short_pieces(profile, &lift, path, (at, placed), zone)?;
    let chain = matches!(profile, Profile::Chain(_));
    // A region's pinches (`Region::with_pinches`, PF1656): each loop's vertex there is one
    // vertex at each end and one path, shared by every wall through the pinch, its fins put in
    // radial order once the faces are made (as the extrusion's uprights, `extrude::Pins`).
    // The walls there are all procedural: no band or round wall, whose rims and paths are
    // their own.
    let pinched = match profile {
        Profile::Region(r) if !r.pinches().is_empty() => Some(r),
        _ => None,
    };
    let joins = stored_joins(profile, joins, pinched.is_some())?;

    // A parallel profile's sections, without laws or square to `t0`, lie in parallel planes
    // the path crosses one way, so no two meet; one square to the path turns about an arc's
    // axis, which it must not reach.
    // A tilted one's walls cross each section one way while its reach, leaned by the laws
    // (`law_lean`, which also refuses a twist or a scale that folds them on a line), keeps
    // off every arc's axis, as the skin's bend rule reads it (PF3565). A tilted parallel
    // one's sections turn about no axis: `law_lean` holds its walls to the least `t . t0`
    // over the path, read in closed form (PF5873).
    // Any lean the laws act on, within the cutoffs too, is held to the fold bound (t2 zzIM):
    // only a tilted profile takes its lean as its reach.
    let outer = profile.outer();
    let t0 = first.tangent.as_vec();
    let leans =
        !oblique && offset <= zone && super::leans_under_laws(plane.z().as_vec(), t0, shape);
    let lean = if tilted || leans {
        // a parallel one's least `t . t0` and least `t . n` (`n` facing along `t0`) over
        // the path, in closed form, less their rounding
        let (along, across) = if parallel {
            let probe = PathMotion::new(path.clone(), 0.0, 1.0, res).map_err(procedural)?;
            let n = plane.z().as_vec();
            let facing = if n.dot(t0) < 0.0 { -n } else { n };
            let least = |d: Vec3| probe.tangent_along(d)[0].0 - gamma(8);
            (least(t0), least(facing))
        } else {
            (1.0, 1.0)
        };
        super::law_lean(
            plane.z().as_vec(),
            t0,
            shape,
            far,
            path.length(),
            (spin(path, shape, res)?, along, across),
        )?
    } else {
        1.0
    };
    let reach = if tilted {
        Reach::Every(far * lean)
    } else {
        Reach::of(shape, outer, &lift, (at, placed), zone)
    };
    clear_of_axes(path, &reach, !(parallel || oblique), zone)?;

    // A path of lines along one line (every joint on the start's line, within the zone):
    // a whole circle centred on it keeps its wall exactly (`Round`, KC-4).
    let off_line = |q: Point3| {
        let w = q - first.at;
        (w - t0 * t0.dot(w)).length()
    };
    let straight = path.joints().all(|(piece, ..)| match *piece {
        Piece::Line { from, to } => off_line(from) <= zone && off_line(to) <= zone,
        _ => false,
    });

    // and with no twist, every point of the profile runs straight ([`flat_wall`]). A line after the first
    // turns the profile by its angle to the first, and one held to a direction by more than that the nearer
    // the direction is to the path
    let held = matches!(shape.orientation, Orientation::Direction { .. });
    let wide = far * shape.end_scale.max(1.0);
    let fanned = straight
        && !oblique
        && shape.twist == 0.0
        && !(held && path.joints().nth(1).is_some())
        && path.joints().all(|(piece, ..)| match *piece {
            Piece::Line { from, to } => {
                let way = to - from;
                off_line(from) <= STRAIGHT
                    && off_line(to) <= STRAIGHT
                    && way.cross(t0).length() * wide <= STRAIGHT * way.length()
            }
            _ => false,
        });

    let swing = |v: Vec3| end.apply(v);
    let drawn = |with: bool| Drawn {
        lift: &lift,
        place: &place,
        swing: &swing,
        x,
        y,
        with,
        on_line: straight && pinched.is_none() && !(parallel || oblique || back || tilted),
        zone,
        shape,
        shaped: pinched.is_none() && (shape.twist != 0.0 || shape.end_scale != 1.0),
        res,
        joins: &joins,
    };
    let Drawing {
        mut loops,
        mut hull,
        tips,
    } = loops_of(profile, &drawn(with))?;

    if oblique {
        without_tips(&mut hull, &tips);
        let sign = crosses_one_way(path, plane, (&hull, &tips), (at, placed), (profile, res))?;
        off_every_axis(profile, plane, path, (at, placed), zone)?;
        // and where the path comes back near itself, the sections keep clear (PF2805)
        clear_of_itself(path, plane, &first, (farthest(outer), &hull, &tips), zone)?;
        // A region the path carries against its plane's normal (PF3578: one in a plane
        // holding the start's tangent, round an arc whose turn takes it across the other
        // way) runs with its loops, as `walls::built` mirrors it (PF3080): decided once from
        // the crossing's sign, the walls the same whichever way they were drawn (`loops_of`'s
        // hull is the same points). A chain's sheet keeps its drawn side.
        // perf: a region drawn the other way is drawn twice (its loops only, no walls).
        if !chain && sign != 0.0 && (sign < 0.0) != with {
            with = sign < 0.0;
            loops = loops_of(profile, &drawn(with))?.loops;
        }
    }
    // perf: round an arc the walls' certified net fit (interval box jets) dominates: an
    // oblique square round a quarter bend costs 941.6M instructions against the pin's 145.8M
    // per-piece revolutions (6.5x), the upright one 2332.5M against 813.6M (SD25); new SD row
    // asked for the oblique case.
    let motion = PathMotion::carried(path.clone(), carry, shape.twist, shape.end_scale, res)
        .map_err(procedural)?;
    let along = interval(0.0, length)?;
    let mut asm = if chain {
        Assembly::one_sheet(&doc)?
    } else {
        Assembly::new(&doc)?
    };
    let mut faces = Vec::with_capacity(loops.len());
    let mut start_rims: Vec<Vec<EdgeId>> = Vec::with_capacity(loops.len());
    let mut end_rims: Vec<Vec<EdgeId>> = Vec::with_capacity(loops.len());
    // each pinch's vertices at the two ends and its path, made by the first loop through it
    let mut pins: Vec<Pin> = Vec::new();
    // each loop's faces in its own (the region's) segment order, for the pinches' fins
    let mut ring_faces: Vec<Vec<FaceId>> = Vec::with_capacity(loops.len());
    let run = Carried {
        motion: &motion,
        path,
        length,
        along,
        t0,
        zone,
        with,
        shape,
        pinched,
        fanned,
        promotes,
    };
    for lp in &loops {
        let r = loop_walls(&mut asm, lp, &run, &mut pins, None)?;
        let [rims0, rims1] = r.rims;
        faces.push(r.faces);
        start_rims.push(rims0);
        end_rims.push(rims1);
        ring_faces.push(r.ring);
    }
    if let Some(region) = pinched {
        pin_fins(&mut asm, region, &pins, &ring_faces, with)?;
    }

    let walls = vec![
        faces
            .into_iter()
            .map(|l: Vec<FaceId>| l.into_iter().map(crate::Wall::Face).collect())
            .collect(),
    ];
    // A chain's walls alone: no caps, its rims the sheet's free edges at the path's ends.
    if chain {
        return Ok(Made {
            body: asm.finish()?,
            faces: SweepFaces {
                start: Vec::new(),
                end: Vec::new(),
                walls,
                corners: Vec::new(),
                warnings: Vec::new(),
                basis: None,
            },
        });
    }
    // The caps: the start's front back along the path's way, the end's on along it. The
    // rims run against each loop, which is clockwise seen from the start cap's front (with
    // it, for a parallel profile drawn facing back, whose loops are counter-clockwise seen
    // from there).
    let way = match carry {
        _ if (oblique || tilted) && with => -plane.z().as_vec(),
        _ if oblique || tilted => plane.z().as_vec(),
        Carry::Parallel { .. } if with => -plane.z().as_vec(),
        Carry::Parallel { .. } => plane.z().as_vec(),
        _ => first.tangent.as_vec(),
    };
    // an oblique or tilted profile's caps lie in its own plane, carried
    let cap_at = if oblique || tilted {
        plane.origin()
    } else {
        first.at
    };
    let start_frame =
        Frame::new(cap_at, way * -1.0, x).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    // The end cap's normal is that of the placed plane, `m x . m y` turned the placed way's
    // way: the placement is not rigid under an end scale, so it does not carry the normal of a
    // tilted plane to the placed plane's (PF5849).
    let (ex, ey) = (end.apply(x), end.apply(y));
    let normal = ex.cross(ey);
    let normal = if normal.dot(end.apply(way)) < 0.0 {
        -normal
    } else {
        normal
    };
    let end_frame =
        Frame::new(end.place(cap_at), normal, ex).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let [start, end_cap] = caps(
        &mut asm,
        [start_frame, end_frame],
        [start_rims, end_rims],
        pinched,
        with,
    )?;
    Ok(Made {
        body: asm.finish()?,
        faces: SweepFaces {
            start: vec![start],
            end: vec![end_cap],
            walls,
            corners: Vec::new(),
            warnings: Vec::new(),
            basis: None,
        },
    })
}

/// A region translated along an open path of lines and arcs with corners (the pin's
/// translate `sweep_placed`; PF1961 pinched, PF1973 any region): the path is cut at its
/// corners into smooth runs, and each run's walls are the profile, moved to the run's start,
/// carried parallel along it ([`loop_walls`]). A translated section is the profile itself, so a corner's section is
/// exact: each run starts on the run before's end vertices and rims, one edge at each corner
/// shared by both runs' walls, and each pinch has one path per run, shared by every wall
/// there, its fins in the region's radial order. The caps are at the path's two ends, on the
/// region's walks.
///
/// # Errors
///
/// [`Unsupported::HelixPiece`] for a helix; [`Refusal::Placement`] for a profile off the
/// path's start; [`LawFault::Crossing`] where a run's tangent dips to the profile's plane or
/// turns back across it.
pub(super) fn build_runs(
    region: &Region,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &Path,
    shape: &Shape,
    doc: Document,
) -> Result<Made<SweepFaces>, MakeError> {
    let res = doc.resolution();
    let zone = res.zone().mm();
    let joins = stored_joins(Profile::Region(region), joins, !region.pinches().is_empty())?;
    let mut pieces: Vec<Vec<Piece>> = vec![Vec::new()];
    // where each run starts along the path, and with which of its pieces
    let mut run_at = vec![(0.0, 0)];
    for (i, (piece, along, corner)) in path.joints().enumerate() {
        if matches!(piece, Piece::Helix { .. }) {
            return Err(MakeError::Unsupported(Unsupported::HelixPiece { piece: i }));
        }
        if corner.is_some() && pieces.last().is_some_and(|r| !r.is_empty()) {
            pieces.push(Vec::new());
            run_at.push((along, i));
        }
        if let Some(run) = pieces.last_mut() {
            run.push(*piece);
        }
    }
    let runs = pieces
        .iter()
        .zip(&run_at)
        .map(|(p, &(_, first))| part(path, p, |q| first + q, res))
        .collect::<Result<Vec<Path>, _>>()
        .map_err(|e| MakeError::Defect(Defect::Station(e)))?;
    let ends = |run: &Path| -> Result<[Station; 2], MakeError> {
        match *frames(run, &[Stop::At(0.0), Stop::At(1.0)])
            .map_err(|e| MakeError::Defect(Defect::Station(e)))?
            .as_slice()
        {
            [a, b] => Ok([a, b]),
            _ => Err(MakeError::Defect(Defect::Interval)),
        }
    };
    let [first, _] = ends(runs.first().ok_or(MakeError::Defect(Defect::Interval))?)?;
    let offset = plane.origin().distance(first.at);
    if offset > zone {
        return Err(MakeError::Refused(Refusal::Placement { offset, tilt: 0.0 }));
    }
    // drawn facing back: the loops run clockwise seen along the path, so each wall's
    // generator runs with its loop (as `build`'s)
    let with = plane.z().dot(*first.tangent) < 0.0;
    let (x, y) = (*plane.x(), *plane.y());
    let lift = |q: Point2| plane.origin() + (x * q.x + y * q.y);
    let pinched = (!region.pinches().is_empty()).then_some(region);
    let mut asm = Assembly::new(&doc)?;
    let mut walls = Vec::with_capacity(runs.len());
    let mut before: Option<Vec<Walled>> = None;
    let mut start_rims: Vec<Vec<EdgeId>> = Vec::new();
    let mut moved = Vec3::new(0.0, 0.0, 0.0);
    for (run, &(along, first_piece)) in runs.iter().zip(&run_at) {
        let [s, e] = ends(run)?;
        // every run crosses the profile's plane the same way, never dipping to it
        if (plane.z().dot(*s.tangent) < 0.0) != with {
            return Err(MakeError::Refused(Refusal::Law(LawFault::Crossing {
                stop: Stop::At(along),
            })));
        }
        carry(run, plane, &s, shape, res).map_err(|e| {
            Within::new(path, run, first_piece..first_piece + run.joints().count()).error(e)
        })?;
        let (from, to) = (moved, e.at - first.at);
        let at = |d: Vec3| move |q: Point2| lift(q) + d;
        let Drawing { loops, .. } = loops_of(
            Profile::Region(region),
            &Drawn {
                lift: &at(from),
                place: &at(to),
                swing: &|v| v,
                x,
                y,
                with,
                on_line: false,
                zone,
                shape,
                shaped: false,
                res,
                joins: &joins,
            },
        )?;
        let length = run.length();
        let motion = PathMotion::carried(
            run.clone(),
            Carry::Parallel { normal: plane.z() },
            0.0,
            1.0,
            res,
        )
        .map_err(procedural)?;
        let carried = Carried {
            motion: &motion,
            path: run,
            length,
            along: interval(0.0, length)?,
            t0: s.tangent.as_vec(),
            zone,
            with,
            shape,
            pinched,
            fanned: false,
            promotes: false,
        };
        let mut pins: Vec<Pin> = Vec::new();
        let mut made = Vec::with_capacity(loops.len());
        for (k, lp) in loops.iter().enumerate() {
            let start = before.as_ref().and_then(|b| b.get(k));
            made.push(loop_walls(&mut asm, lp, &carried, &mut pins, start)?);
        }
        if let Some(region) = pinched {
            let ring_faces: Vec<Vec<FaceId>> = made.iter().map(|w| w.ring.clone()).collect();
            pin_fins(&mut asm, region, &pins, &ring_faces, with)?;
        }
        if before.is_none() {
            start_rims = made.iter().map(|w| w.rims[0].clone()).collect();
        }
        walls.push(
            made.iter()
                .map(|w| w.faces.iter().copied().map(crate::Wall::Face).collect())
                .collect(),
        );
        before = Some(made);
        moved = to;
    }
    let end_rims: Vec<Vec<EdgeId>> = before.iter().flatten().map(|w| w.rims[1].clone()).collect();
    // the caps: the start's front back along the path's way, the end's on along it (as
    // `build`'s for a parallel profile)
    let way = if with {
        -plane.z().as_vec()
    } else {
        plane.z().as_vec()
    };
    let start_frame =
        Frame::new(first.at, way * -1.0, x).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let end_frame =
        Frame::new(first.at + moved, way, x).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let [start, end_cap] = caps(
        &mut asm,
        [start_frame, end_frame],
        [start_rims, end_rims],
        pinched,
        with,
    )?;
    Ok(Made {
        body: asm.finish()?,
        faces: SweepFaces {
            start: vec![start],
            end: vec![end_cap],
            walls,
            corners: Vec::new(),
            warnings: Vec::new(),
            basis: None,
        },
    })
}

/// The caps at the path's two ends, on the planes of `frames` (the start's facing back along
/// the path's way, the end's on along it), bounded by `rims`, each loop's rim edges at that
/// end in its segment order. The rims run against each loop, which is clockwise seen from the
/// start cap's front (with it when `with`: a profile drawn facing back, whose loops are
/// counter-clockwise seen from there). A pinched region's caps are bounded by its walks
/// (`Region::walks`): the loops meeting at a pinch are one loop of the cap through it, as the
/// extrusion's caps are. [`build`]'s and [`build_runs`]' one cap code (PF1973).
///
/// # Errors
///
/// A [`Defect`] where a walk names a rim not made, or a cap face does not finish.
fn caps(
    asm: &mut Assembly,
    [start_frame, end_frame]: [Frame; 2],
    [start_rims, end_rims]: [Vec<Vec<EdgeId>>; 2],
    pinched: Option<&Region>,
    with: bool,
) -> Result<[FaceId; 2], MakeError> {
    let (start_rims, end_rims) = match pinched {
        Some(region) => (
            walked(&region.walks(), &start_rims)?,
            walked(&region.walks(), &end_rims)?,
        ),
        None => (start_rims, end_rims),
    };
    let ring = |r: &Vec<EdgeId>, back: bool, sense: Sense| -> Vec<(EdgeId, Sense)> {
        if back {
            r.iter().rev().map(|&e| (e, sense)).collect()
        } else {
            r.iter().map(|&e| (e, sense)).collect()
        }
    };
    let start_loops: Vec<Vec<(EdgeId, Sense)>> = start_rims
        .iter()
        .map(|r| ring(r, !with, Sense::Forward))
        .collect();
    let end_loops: Vec<Vec<(EdgeId, Sense)>> = end_rims
        .iter()
        .map(|r| ring(r, with, Sense::Reversed))
        .collect();
    let start = asm.face(Surface::Plane(Plane::new(start_frame)), &start_loops)?;
    let end = asm.face(Surface::Plane(Plane::new(end_frame)), &end_loops)?;
    Ok([start, end])
}

/// How a profile's loops are drawn at the path's two ends: its plane's points there, its
/// directions turned to the end, and what decides a band or a round wall.
struct Drawn<'a> {
    lift: &'a dyn Fn(Point2) -> Point3,
    place: &'a dyn Fn(Point2) -> Point3,
    swing: &'a dyn Fn(Vec3) -> Vec3,
    x: Vec3,
    y: Vec3,
    with: bool,
    /// a profile square to a straight path, unpinched: an arc or circle centred on its line
    /// may be a band or the round wall
    on_line: bool,
    zone: f64,
    shape: &'a Shape,
    /// a twist or an end scale of an unpinched profile
    shaped: bool,
    res: Resolution,
    /// By loop, in the stored order: which segments go on the curve of the one before
    /// ([`Profile::stored_joins`]); empty for none.
    joins: &'a [Vec<bool>],
}

/// A profile's loops as walls ([`loops_of`]).
struct Drawing {
    loops: Vec<Lp>,
    /// points whose hull holds the profile as drawn
    hull: Vec<Point3>,
    /// an open chain's two ends
    tips: Vec<Point3>,
}

/// Each loop of `profile` as walls between the path's two ends ([`Lp`]), with the points
/// whose hull holds the profile as drawn and an open chain's two ends.
fn loops_of(profile: Profile<'_>, drawn: &Drawn<'_>) -> Result<Drawing, MakeError> {
    let Drawn {
        lift,
        place,
        swing,
        x,
        y,
        with,
        on_line,
        zone,
        shape,
        joins,
        ..
    } = *drawn;
    let unit = interval(0.0, 1.0)?;
    let mut loops = Vec::new();
    // Points whose hull holds the profile as drawn: a line's ends, a curve's control points
    // (positive weights, so the curve lies in their hull).
    let mut hull: Vec<Point3> = Vec::new();
    // an open chain's two ends, which may move along its carried plane ([`one_way`])
    let mut tips: Vec<Point3> = Vec::new();
    for (l, (segments, turned, id)) in profile.loops().into_iter().enumerate() {
        let n = segments.len();
        let mut walls = Vec::with_capacity(n);
        for (i, s) in segments.iter().enumerate() {
            let wall = match *s {
                Segment::Line { start, end: e } => {
                    let (a, b) = if with { (start, e) } else { (e, start) };
                    Wall {
                        generator: Curve::Line(Line::new(lift(a), lift(b) - lift(a))?),
                        range: unit,
                        end: Curve::Line(Line::new(place(a), place(b) - place(a))?),
                        round: None,
                        conic: None,
                        axial: None,
                    }
                }
                Segment::Arc {
                    centre,
                    start,
                    end: e,
                    sense,
                } => {
                    let (a, b, turn) = if with {
                        (start, e, sense)
                    } else {
                        (e, start, sense.reversed())
                    };
                    // The arc in closed form at any extent (PF1758): the conic from `a` round
                    // `turn` by its angle, `o + u cos t + v sin t` with `u` to `a` and `v` the
                    // quarter turn on, over `[0, angle]`; its rims the exact NURBS image in the
                    // sweep's own parameter.
                    let (d, e) = (a - centre, b - centre);
                    let ccw = ccw_sweep(d, e);
                    let (angle, w) = match turn {
                        Sense::Forward => (ccw, Vec2::new(-d.y, d.x)),
                        Sense::Reversed if ccw == TAU => (TAU, Vec2::new(d.y, -d.x)),
                        Sense::Reversed => (TAU - ccw, Vec2::new(d.y, -d.x)),
                    };
                    let vec = |q: Vec2| x * q.x + y * q.y;
                    let (u, v) = (vec(d), vec(w));
                    let angles = interval(0.0, angle)?;
                    let (conic, range, start) =
                        Generator::conic_arc(lift(centre), u, v, angles).map_err(procedural)?;
                    let (_, _, finish) =
                        Generator::conic_arc(place(centre), swing(u), swing(v), angles)
                            .map_err(procedural)?;
                    // Centred on a straight path's line, square to it: a band of the turned
                    // and scaled circle's surface, when it stays short of a whole turn about
                    // the axis over the length (its uv one sheet of the surface).
                    let axial = (on_line
                        && fmath::hypot(centre.x, centre.y) <= zone
                        && angle + shape.twist.abs() < TAU)
                        .then_some(Axial {
                            centres: [lift(centre), place(centre)],
                            arms: [u, swing(u)],
                            turn,
                            angle,
                            sense,
                        });
                    Wall {
                        generator: Curve::Nurbs(Arc::new(start)),
                        range,
                        end: Curve::Nurbs(Arc::new(finish)),
                        round: None,
                        conic: Some(conic),
                        axial,
                    }
                }
                Segment::Circle {
                    centre,
                    radius,
                    seam,
                    sense,
                } => {
                    // The four rational quarter arcs over `[0, 1]` from the seam: the
                    // procedural sweep's own parameter of a circle generator, so the rims
                    // and the walls' pcurves share it.
                    let turn = if with { sense } else { sense.reversed() };
                    let (u, v) = scx_planar::seam_axes(x, y, seam);
                    let b = v * (radius * turn.sign());
                    let a = u * radius;
                    let round =
                        (on_line && fmath::hypot(centre.x, centre.y) <= zone).then_some(Round {
                            centres: [lift(centre), place(centre)],
                            radii: [radius, radius * shape.end_scale],
                            seam: u,
                            sense,
                        });
                    Wall {
                        generator: Curve::Nurbs(Arc::new(circle_nurbs(lift(centre), a, b)?)),
                        range: unit,
                        end: Curve::Nurbs(Arc::new(circle_nurbs(
                            place(centre),
                            swing(a),
                            swing(b),
                        )?)),
                        round,
                        conic: None,
                        axial: None,
                    }
                }
                // An ellipse arc, a cubic, a hyperbola arc or a Bézier: its exact NURBS form,
                // run from its end as the others are (PF1045), or with its loop as they are.
                _ => {
                    let at = given(id, turned, n, i);
                    let back = if with { *s } else { s.reversed() };
                    let generator = segment_nurbs(&back, &|q| lift(q).to_array(), at)?;
                    let range = generator.domain();
                    Wall {
                        generator: Curve::Nurbs(Arc::new(generator)),
                        range,
                        end: Curve::Nurbs(Arc::new(segment_nurbs(
                            &back,
                            &|q| place(q).to_array(),
                            at,
                        )?)),
                        round: None,
                        conic: None,
                        axial: None,
                    }
                }
            };
            match &wall.generator {
                Curve::Nurbs(c) => {
                    hull.extend(c.points().iter().map(|&[x, y, z]| Point3::new(x, y, z)));
                }
                _ => hull.extend([lift(s.start()), lift(s.end())]),
            }
            walls.push(wall);
        }
        let open = profile.open();
        let Joined {
            mut walls,
            starts: firsts,
            given: members,
        } = joined_walls(
            walls,
            (segments, id, turned),
            joins.get(l).map_or(&[][..], Vec::as_slice),
            open,
            drawn,
        )?;
        let n = walls.len();
        // A band takes its vertices' paths from the walls beside it, which must be of another
        // kind (an open chain's end vertex has none): else the arc's wall is procedural.
        let candidate: Vec<bool> = walls.iter().map(|w| w.axial.is_some()).collect();
        let beside = |k: usize| candidate.get(k).is_some_and(|&c| !c);
        for (i, w) in walls.iter_mut().enumerate() {
            let kept = if open {
                i.checked_sub(1).is_some_and(beside) && beside(i + 1)
            } else {
                n > 1 && beside((i + n - 1) % n) && beside((i + 1) % n)
            };
            if !kept {
                w.axial = None;
            }
        }
        // an open chain's last vertex: its last segment's end
        let last = segments.last().filter(|_| open).map(Segment::end);
        if let (true, Some(first), Some(last)) = (open, segments.first(), last) {
            tips.extend([lift(first.start()), lift(last)]);
        }
        let at: Vec<Point2> = firsts
            .iter()
            .filter_map(|&i| segments.get(i).map(Segment::start))
            .chain(last)
            .collect();
        let starts: Vec<Point3> = at.iter().copied().map(lift).collect();
        let ends: Vec<Point3> = at.iter().copied().map(place).collect();
        loops.push(Lp {
            walls,
            at,
            starts,
            ends,
            given: members,
            segments: segments.len(),
            open,
        });
    }
    Ok(Drawing { loops, hull, tips })
}

/// The runs `joins` (as given) asks for, in each loop's stored order
/// ([`Profile::stored_joins`]); none where none survives the pin's rule.
///
/// # Errors
///
/// [`Unsupported::JoinedRun`] ([`JoinedRoute::Pinched`]) for a run in a `pinched` region:
/// its walls and rims are walked by segment through the pinches (PF2617 left it).
fn stored_joins(
    profile: Profile<'_>,
    joins: &[Vec<bool>],
    pinched: bool,
) -> Result<Vec<Vec<bool>>, MakeError> {
    if !profile.has_run(joins) {
        return Ok(Vec::new());
    }
    if pinched {
        return Err(MakeError::Unsupported(Unsupported::JoinedRun {
            route: JoinedRoute::Pinched,
        }));
    }
    Ok(profile.stored_joins(joins))
}

/// Names `face` for each segment of a wall's `members` (one, or a joined run's) in `per`.
fn name(
    per: &mut [Option<FaceId>],
    members: Option<&Vec<usize>>,
    face: FaceId,
) -> Result<(), MakeError> {
    for &g in members.ok_or(MakeError::Defect(Defect::Interval))? {
        *per.get_mut(g).ok_or(MakeError::Defect(Defect::Interval))? = Some(face);
    }
    Ok(())
}

/// A loop's walls with its runs joined ([`joined_walls`]).
struct Joined {
    walls: Vec<Wall>,
    /// By wall: its first stored segment, whose start is the wall's first vertex.
    starts: Vec<usize>,
    /// By wall: the segments (as given) it stands for.
    given: Vec<Vec<usize>>,
}

/// The walls of a loop of `segments` (stored order, one wall each) with each run that
/// `asked` (stored order, [`Profile::stored_joins`]) asks for and the pin's rule keeps
/// ([`one_curve_kinds`]: free-form segments of one degree; `sweep_whole_sides`) made one
/// wall (PF2617): its generator the run's one B-spline ([`piece_nurbs`] each in the profile's
/// plane, [`joined_pieces`](crate::loft::joined_pieces) within the zone, as the plain walls
/// join a run), placed as `drawn` lifts it at the start and places it at the end (an affine image of
/// the curve: its control points moved, its knots and weights kept, so both rims share one
/// knot vector), run back from its end unless drawn `with` the loop, as every generator is. An open chain's
/// first segment starts a run.
///
/// # Errors
///
/// The joining's refusal ([`MakeError::Loft`]) for a run whose pieces cannot be one B-spline.
fn joined_walls(
    walls: Vec<Wall>,
    (segments, id, turned): (&[Segment], LoopId, bool),
    asked: &[bool],
    open: bool,
    drawn: &Drawn<'_>,
) -> Result<Joined, MakeError> {
    let Drawn {
        lift,
        place,
        with,
        zone,
        ..
    } = *drawn;
    let n = segments.len();
    // a twist or an end scale shapes the sections (PF7381), at its most at an end
    let own = drawn.shaped;
    let carried = [
        [drawn.x, drawn.y],
        [(drawn.swing)(drawn.x), (drawn.swing)(drawn.y)],
    ];
    let joined = joined_in_sections(segments, !open, asked, own, &carried, drawn.res);
    let at = |i: usize| given(id, turned, n, i);
    let Some(joined) = joined else {
        return Ok(Joined {
            walls,
            starts: (0..n).collect(),
            given: (0..n).map(|i| vec![at(i).segment]).collect(),
        });
    };
    let mut each: Vec<Option<Wall>> = walls.into_iter().map(Some).collect();
    let runs = runs_of(&joined, n);
    let mut out = Joined {
        walls: Vec::with_capacity(runs.len()),
        starts: Vec::with_capacity(runs.len()),
        given: Vec::with_capacity(runs.len()),
    };
    for run in runs {
        let Some(&first) = run.first() else {
            return Err(MakeError::Defect(Defect::Interval));
        };
        out.starts.push(first);
        out.given.push(run.iter().map(|&i| at(i).segment).collect());
        if let [one] = run.as_slice() {
            out.walls.push(
                each.get_mut(*one)
                    .and_then(Option::take)
                    .ok_or(MakeError::Defect(Defect::Interval))?,
            );
            continue;
        }
        let pieces = run
            .iter()
            .map(|&i| {
                let s = segments.get(i).ok_or(MakeError::Defect(Defect::Interval))?;
                piece_nurbs(s, &|q: Point2| [q.x, q.y, 0.0], at(i))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let curve = crate::loft::joined_pieces(&pieces, zone)?;
        let moved = |by: &dyn Fn(Point2) -> Point3| -> Result<NurbsCurve<3>, MakeError> {
            let points = curve
                .points()
                .iter()
                .map(|&[x, y, _]| by(Point2::new(x, y)).to_array())
                .collect();
            let c = NurbsCurve::new(
                curve.knot_vector().clone(),
                points,
                curve.weights().map(<[f64]>::to_vec),
            )
            .map_err(scx_curve::CurveError::Nurbs)?;
            Ok(if with { c } else { c.reversed() })
        };
        let generator = moved(lift)?;
        let range = generator.domain();
        out.walls.push(Wall {
            generator: Curve::Nurbs(Arc::new(generator)),
            range,
            end: Curve::Nurbs(Arc::new(moved(place)?)),
            round: None,
            conic: None,
            axial: None,
        });
    }
    Ok(out)
}

/// What every loop's walls share along one smooth path: its motion, the profile's way
/// against it, and the laws.
struct Carried<'a> {
    motion: &'a PathMotion,
    /// the path the motion runs along (its pieces say where a vertex's path turns)
    path: &'a Path,
    length: f64,
    /// the path's length as the walls' `u` range
    along: Extent1d,
    /// the path's tangent at its start
    t0: Vec3,
    zone: f64,
    with: bool,
    shape: &'a Shape,
    pinched: Option<&'a Region>,
    /// whether the path is one line, has no twist and carries the profile without turning it:
    /// every point of the profile then runs straight
    fanned: bool,
    /// whether a side given as a curve may be read as the straight line it is
    promotes: bool,
}

/// One loop's walls: its faces in the profile's given order, its rims at the path's two
/// ends (in the loop's order), and its faces in the loop's own order (for a pinch's fins).
struct Walled {
    faces: Vec<FaceId>,
    rims: [Vec<EdgeId>; 2],
    ring: Vec<FaceId>,
    /// its vertices at the path's two ends (none for the round wall)
    ends: [Vec<VertexId>; 2],
}

/// The walls of loop `lp` along `run`'s path: its vertices at the two ends, each vertex's
/// path, the rims and one face per segment (procedural, a band or the round wall). A pinch's
/// vertices and path are made by the first loop through it and taken from `pins` by the
/// others.
fn loop_walls(
    asm: &mut Assembly,
    lp: &Lp,
    run: &Carried<'_>,
    pins: &mut Vec<Pin>,
    start: Option<&Walled>,
) -> Result<Walled, MakeError> {
    let Carried {
        motion,
        path,
        length,
        along,
        t0,
        zone,
        with,
        shape,
        pinched,
        fanned,
        promotes,
    } = *run;
    if let ([w], [g]) = (lp.walls.as_slice(), lp.given.as_slice())
        && let [g] = g.as_slice()
        && let Some(r) = w.round
    {
        let (face, rim0, rim1) = round_wall(asm, &r, (t0, length), zone)?;
        let mut per = vec![None; 1];
        if let Some(slot) = per.get_mut(*g) {
            *slot = Some(face);
        }
        return Ok(Walled {
            faces: per
                .into_iter()
                .collect::<Option<Vec<_>>>()
                .ok_or(MakeError::Defect(Defect::Interval))?,
            rims: [vec![rim0], vec![rim1]],
            ring: vec![face],
            ends: [Vec::new(), Vec::new()],
        });
    }
    let n = lp.walls.len();
    // vertices: one a wall round a closed loop, one more along an open chain
    let nv = if lp.open { n + 1 } else { n };
    // wall `k` a band ([`Axial`]): no procedural surface, no net
    let is_band = |k: usize| lp.walls.get(k).is_some_and(|w| w.axial.is_some());
    let mut surfaces: Vec<Option<Arc<Procedural>>> = Vec::with_capacity(n);
    let mut flats: Vec<Option<Plane>> = Vec::with_capacity(n);
    for w in &lp.walls {
        let flat = if fanned { flat_wall(w, promotes) } else { None };
        flats.push(flat);
        if w.axial.is_some() || flat.is_some() {
            surfaces.push(None);
            continue;
        }
        let s = match &w.conic {
            Some(g) => Sweep::from_generator(g, w.range, motion.clone()),
            None => Sweep::new(&w.generator, w.range, motion.clone()),
        }
        .and_then(Procedural::new)
        .map_err(procedural)?;
        surfaces.push(Some(Arc::new(s)));
    }
    let mut v0: Vec<VertexId> = Vec::with_capacity(nv);
    let mut v1: Vec<VertexId> = Vec::with_capacity(nv);
    for (j, ((a, b), q)) in lp.starts.iter().zip(&lp.ends).zip(&lp.at).enumerate() {
        let pin = pinched.is_some_and(|r| r.pinches().contains(q));
        let [first, last] = if let Some(p) = pins.iter().find(|p| p.at == *q) {
            p.ends
        } else {
            // the run before's end vertex, or a new one
            let first = match start {
                Some(w) => w.ends[1]
                    .get(j)
                    .copied()
                    .ok_or(MakeError::Defect(Defect::Interval))?,
                None => asm.vertex(*a)?,
            };
            let ends = [first, asm.vertex(*b)?];
            if pin {
                pins.push(Pin {
                    at: *q,
                    ends,
                    rail: None,
                });
            }
            ends
        };
        v0.push(first);
        v1.push(last);
    }
    let at = |v: &[VertexId], i: usize| {
        v.get(i % nv.max(1))
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))
    };
    // Vertex `j`'s path, along the wall whose generator starts there, `j - 1` (segment
    // `j - 1` ends at vertex `j`), or `j` for generators with the loop: the point's exact
    // path piece by piece where the motion has one (`PathMotion::rail`), one edge per
    // piece; otherwise one edge on the row of that wall's net. An open chain's end vertex
    // with no wall starting there is the end of the one wall ending there.
    let mut paths: Vec<Vec<Rail>> = Vec::with_capacity(nv);
    for j in 0..nv {
        let (w, from_end) = match (with, lp.open) {
            (true, true) if j == n => (n - 1, true),
            (false, true) if j == 0 => (0, true),
            (true, _) => (j, false),
            (false, _) => ((j + n - 1) % n, false),
        };
        // A band's vertex (bands run against the loop): its path is the row of the wall
        // on its other side, which ends there (never a band, [`Axial`]).
        let (w, from_end) = if is_band(w) {
            (j % n.max(1), true)
        } else {
            (w, from_end)
        };
        // a band on either side of vertex `j`: the path runs in the band's angle
        let before = if lp.open {
            j.checked_sub(1)
        } else {
            Some((j + n - 1) % n)
        };
        let after = if lp.open {
            (j < n).then_some(j)
        } else {
            Some(j % n)
        };
        let by_band = before.is_some_and(is_band) || after.is_some_and(is_band);
        let wall = lp.walls.get(w).ok_or(MakeError::Defect(Defect::Interval))?;
        let v = if from_end {
            wall.range.max()
        } else {
            wall.range.min()
        };
        let (first, last) = (at(&v0, j)?, at(&v1, j)?);
        // a pinch's path, made once (every motion's path of the one point)
        let pin = lp
            .at
            .get(j % nv.max(1))
            .and_then(|q| pins.iter().position(|p| p.at == *q));
        if let Some(rail) = pin.and_then(|k| pins.get(k)).and_then(|p| p.rail.clone()) {
            paths.push(rail);
            continue;
        }
        let rail = if let Some(pieces) = motion.rail(wall.generator.point(v)) {
            let k = pieces.len();
            let mut out = Vec::with_capacity(k);
            let mut from = first;
            for (i, piece) in pieces.into_iter().enumerate() {
                let to = if i + 1 == k {
                    last
                } else {
                    asm.vertex(piece.curve.point(piece.over.max()))?
                };
                out.push(Rail {
                    edge: asm.edge(piece.curve, piece.over, [from, to])?,
                    u_at_zero: piece.u0 - piece.per * piece.over.min(),
                    per: piece.per,
                    over: piece.over,
                    bound: None,
                });
                from = to;
            }
            out
        } else if fanned {
            let end_of = |v: &[Point3]| {
                v.get(j % nv.max(1))
                    .copied()
                    .ok_or(MakeError::Defect(Defect::Interval))
            };
            let (a, b) = (end_of(&lp.starts)?, end_of(&lp.ends)?);
            let over = interval(0.0, 1.0)?;
            vec![Rail {
                edge: asm.edge(Curve::Line(Line::new(a, b - a)?), over, [first, last])?,
                u_at_zero: 0.0,
                per: length,
                over,
                bound: None,
            }]
        } else {
            let s = surfaces
                .get(w)
                .and_then(Option::as_ref)
                .ok_or(MakeError::Defect(Defect::Interval))?;
            let row = s
                .net()
                .iso(ParamAxis::V, v)
                .map_err(|e| procedural(ProceduralError::Net(e)))?;
            let bound = Some(Arc::new(
                s.row_record()
                    .ok_or_else(|| procedural(ProceduralError::NotFinite))?,
            ));
            if by_band && shape.twist != 0.0 {
                // Beside a twisted band the row runs by the turn's angle, `t = |twist| u
                // / L` (its knots scaled, the curve unchanged), so the band's pcurve is
                // an angle line in the edge's own parameter.
                let per = length / shape.twist.abs();
                let row = by_angle(&row, per)?;
                let over = row.domain();
                vec![Rail {
                    edge: asm.edge(Curve::Nurbs(Arc::new(row)), over, [first, last])?,
                    u_at_zero: 0.0,
                    per,
                    over,
                    bound,
                }]
            } else {
                // One edge per smooth piece of the row (PF3673): at a joint where the frame
                // turns at another rate (a line meeting an arc) a twist or a scale turns the
                // point's path there too, so the row is cut at the surface's kinks
                // (`Procedural::kinks_inside`) and each edge is one smooth piece of it.
                let row = Curve::Nurbs(Arc::new(row));
                let cuts = turning_kinks(s, path, along, length);
                let mut out = Vec::with_capacity(cuts.len() + 1);
                let (mut from, mut lo) = (first, along.min());
                for (i, &k) in cuts.iter().chain([along.max()].iter()).enumerate() {
                    let to = if i == cuts.len() {
                        last
                    } else {
                        asm.vertex(row.point(k))?
                    };
                    let over = interval(lo, k)?;
                    out.push(Rail {
                        edge: asm.edge(row.clone(), over, [from, to])?,
                        u_at_zero: 0.0,
                        per: 1.0,
                        over,
                        bound: bound.clone(),
                    });
                    (from, lo) = (to, k);
                }
                out
            }
        };
        if let Some(p) = pin.and_then(|k| pins.get_mut(k)) {
            p.rail = Some(rail.clone());
        }
        paths.push(rail);
    }
    let mut rims0 = Vec::with_capacity(n);
    let mut rims1 = Vec::with_capacity(n);
    for (i, w) in lp.walls.iter().enumerate() {
        // The generator of segment `i` runs from vertex `i + 1` to vertex `i`, or from
        // `i` to `i + 1` with the loop.
        let (a, b) = if with { (i, i + 1) } else { (i + 1, i) };
        let (ends0, ends1) = ([at(&v0, a)?, at(&v0, b)?], [at(&v1, a)?, at(&v1, b)?]);
        if let Some(ax) = &w.axial {
            let [c0, c1] = ax.centres;
            let [a0, a1] = ax.arms;
            rims0.push(band_rim(asm, ax, (c0, a0, t0), ends0)?);
            rims1.push(band_rim(asm, ax, (c1, a1, t0), ends1)?);
            continue;
        }
        // the run before's end rim, or a new one
        match start.and_then(|s| s.rims[1].get(i)) {
            Some(&rim) => rims0.push(rim),
            None => rims0.push(asm.edge(w.generator.clone(), w.range, ends0)?),
        }
        rims1.push(asm.edge(w.end.clone(), w.range, ends1)?);
    }
    let mut per: Vec<Option<FaceId>> = vec![None; lp.segments];
    let mut ring = Vec::with_capacity(n);
    for (i, ((w, s), flat)) in lp.walls.iter().zip(&surfaces).zip(&flats).enumerate() {
        let pc = |o: Point2, d: Vec2, iv: Extent1d| -> Result<UseGeom, MakeError> {
            Ok(UseGeom::Pcurve {
                curve: Curve2::Line(Line2::new(o, d)?),
                interval: iv,
            })
        };
        let (lo, hi) = (w.range.min(), w.range.max());
        let get = |v: &[EdgeId], k: usize| {
            v.get(k % n.max(1))
                .copied()
                .ok_or(MakeError::Defect(Defect::Interval))
        };
        let v_dir = Vec2::new(0.0, 1.0);
        // the paths through the generator's start (at `lo`) and end (at `hi`)
        let (p_lo, p_hi) = if with { (i, i + 1) } else { (i + 1, i) };
        let rail = |k: usize| {
            paths
                .get(k % nv.max(1))
                .ok_or(MakeError::Defect(Defect::Interval))
        };
        let along_at =
            |r: &Rail, v: f64| pc(Point2::new(r.u_at_zero, v), Vec2::new(r.per, 0.0), r.over);
        let mut uses = Vec::new();
        let on_rail = |r: &Rail, sense: Sense, geom: UseGeom| {
            let mut u = EdgeUse::new(r.edge, sense, geom);
            u.bound.clone_from(&r.bound);
            u
        };
        if let Some(ax) = &w.axial {
            let band = band(ax, (t0, length), shape.twist, zone)?;
            let at_lo = band.phi;
            let at_hi = at_lo + ax.turn.sign() * ax.angle;
            let on_band = |r: &Rail, phi: f64| band.path(r, phi, shape.twist, length);
            for r in rail(p_lo)? {
                uses.push(on_rail(r, Sense::Forward, on_band(r, at_lo)?));
            }
            uses.push(EdgeUse::new(
                get(&rims1, i)?,
                Sense::Forward,
                band.rim(ax, at_lo + shape.twist, band.up * length)?,
            ));
            for r in rail(p_hi)?.iter().rev() {
                uses.push(on_rail(r, Sense::Reversed, on_band(r, at_hi)?));
            }
            uses.push(EdgeUse::new(
                get(&rims0, i)?,
                Sense::Reversed,
                band.rim(ax, at_lo, 0.0)?,
            ));
            let face = asm.face_records(band.surface, vec![LoopRecord::new(uses)])?;
            ring.push(face);
            name(&mut per, lp.given.get(i), face)?;
            continue;
        }
        if let Some(flat) = flat {
            let mut ring_of: Vec<(EdgeId, Sense)> = Vec::new();
            ring_of.extend(rail(p_lo)?.iter().map(|r| (r.edge, Sense::Forward)));
            ring_of.push((get(&rims1, i)?, Sense::Forward));
            ring_of.extend(rail(p_hi)?.iter().rev().map(|r| (r.edge, Sense::Reversed)));
            ring_of.push((get(&rims0, i)?, Sense::Reversed));
            let face = asm.face(Surface::Plane(*flat), &[ring_of])?;
            ring.push(face);
            name(&mut per, lp.given.get(i), face)?;
            continue;
        }
        let s = s.as_ref().ok_or(MakeError::Defect(Defect::Interval))?;
        for r in rail(p_lo)? {
            uses.push(on_rail(r, Sense::Forward, along_at(r, lo)?));
        }
        uses.push(EdgeUse::new(
            get(&rims1, i)?,
            Sense::Forward,
            pc(Point2::new(length, 0.0), v_dir, w.range)?,
        ));
        for r in rail(p_hi)?.iter().rev() {
            uses.push(on_rail(r, Sense::Reversed, along_at(r, hi)?));
        }
        uses.push(EdgeUse::new(
            get(&rims0, i)?,
            Sense::Reversed,
            pc(Point2::new(0.0, 0.0), v_dir, w.range)?,
        ));
        let face = asm.face_records(
            Surface::Procedural(Arc::clone(s)),
            vec![LoopRecord::new(uses)],
        )?;
        ring.push(face);
        name(&mut per, lp.given.get(i), face)?;
    }
    Ok(Walled {
        faces: per
            .into_iter()
            .collect::<Option<Vec<_>>>()
            .ok_or(MakeError::Defect(Defect::Interval))?,
        rims: [rims0, rims1],
        ring,
        ends: [v0, v1],
    })
}

/// The plane that the wall `w` of a straight side is, where the path is one line and turns
/// nothing ([`Carried::fanned`]): each point then runs straight from `w.generator` to its like on
/// `w.end`, and where those two are parallel all of them run in one plane. `None` for a side that
/// is not straight, and for one that turns: a profile leaning from the path is only sized across
/// it, so a side that leans along the path turns with it. A side given as a curve is straight
/// where its control points are, its weights being positive, and is only looked at so where
/// `promotes`. The plane faces as the swept wall does: the path's way crossed with the
/// generator's.
fn flat_wall(w: &Wall, promotes: bool) -> Option<Plane> {
    if w.round.is_some() || w.axial.is_some() || w.conic.is_some() {
        return None;
    }
    let ends = |c: &Curve| [c.point(w.range.min()), c.point(w.range.max())];
    let ([a, b], [c, d]) = (ends(&w.generator), ends(&w.end));
    let way = (b - a).normalized()?;
    let aside = |from: Point3, q: Point3| (q - from).cross(*way).length() <= STRAIGHT;
    let straight = |from: Point3, side: &Curve| match side {
        Curve::Line(_) => true,
        Curve::Nurbs(n) if promotes => n
            .points()
            .iter()
            .all(|&[x, y, z]| aside(from, Point3::new(x, y, z))),
        _ => false,
    };
    if !(aside(c, d) && straight(a, &w.generator) && straight(c, &w.end)) {
        return None;
    }
    Frame::new(a, (c - a).cross(*way), *way).map(Plane::new)
}

/// The kinks of the wall `s` strictly inside `along` where a vertex's path turns: every
/// joint of the path (`Procedural::kinks_inside`, the surface's own record of where `S_u`
/// steps) but one between two lines, where the frame does not turn on either side and a
/// twist or scale runs on at the same rate (PF3673).
fn turning_kinks(s: &Procedural, path: &Path, along: Extent1d, length: f64) -> Vec<f64> {
    let joints: Vec<(&Piece, f64)> = path.joints().map(|(p, f, _)| (p, f * length)).collect();
    s.kinks_inside(ParamAxis::U, along.min(), along.max())
        .into_iter()
        .filter(|&k| {
            // the joint nearest the kink, and the piece before it
            let at = joints
                .iter()
                .enumerate()
                .skip(1)
                .min_by(|a, b| (a.1.1 - k).abs().total_cmp(&(b.1.1 - k).abs()))
                .map(|(i, _)| i);
            let both_lines = at.is_some_and(|i| {
                matches!(
                    (joints.get(i - 1).map(|j| j.0), joints.get(i).map(|j| j.0)),
                    (Some(Piece::Line { .. }), Some(Piece::Line { .. }))
                )
            });
            !both_lines
        })
        .collect()
}

/// The rims along a region's walks ([`scx_planar::Region::walks`]): each step's segment's
/// rim, `rims` each loop's in its segment order, outer loop first.
fn walked(walks: &[Vec<SegmentRef>], rims: &[Vec<EdgeId>]) -> Result<Vec<Vec<EdgeId>>, MakeError> {
    walks
        .iter()
        .map(|walk| {
            walk.iter()
                .map(|at| {
                    rims.get(loop_index(at.in_loop))
                        .and_then(|r| r.get(at.segment))
                        .copied()
                        .ok_or(MakeError::Defect(Defect::Interval))
                })
                .collect()
        })
        .collect()
}

/// A loop's place among a region's loops: the outer loop first, then the holes.
const fn loop_index(id: LoopId) -> usize {
    match id {
        LoopId::Outer => 0,
        LoopId::Hole(h) => h + 1,
    }
}

/// Puts the fins of each pinch's path in radial order: the order of the segments round the
/// pinch that the region certified ([`scx_planar::Region::pinch_rays`]), each segment's wall
/// in `ring_faces` (each loop's faces in its segment order, outer loop first). A wall goes
/// along its generator's start's path forward and its end's back; a generator runs with its
/// segment when `with`, so a segment leaving the pinch uses the path forward then, an
/// arriving one back, and the other way round against it. Every edge of a path runs along
/// the path, which leaves the plane to the side its normal faces unless `with` (`with` is a
/// profile drawn facing back): counter-clockwise about the normal is counter-clockwise about
/// the path then, else the order is turned.
fn pin_fins(
    asm: &mut Assembly<'_>,
    region: &Region,
    pins: &[Pin],
    ring_faces: &[Vec<FaceId>],
    with: bool,
) -> Result<(), MakeError> {
    for (k, q) in region.pinches().iter().enumerate() {
        let rail = pins
            .iter()
            .find(|p| p.at == *q)
            .and_then(|p| p.rail.as_ref())
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let mut fins = region
            .pinch_rays(k)
            .into_iter()
            .map(|(at, leaving)| {
                let face = *ring_faces
                    .get(loop_index(at.in_loop))
                    .and_then(|r| r.get(at.segment))
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                let sense = if leaving == with {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                Ok(Fin { face, sense })
            })
            .collect::<Result<Vec<_>, MakeError>>()?;
        if with {
            fins.reverse();
        }
        for r in rail {
            asm.set_fins(r.edge, fins.clone())?;
        }
    }
    Ok(())
}

/// The wall of a whole circle centred on a straight path's line ([`Round`]), the path along
/// the unit `t` for `length`, `zone` the resolution's: the face, and its rims at the start and the end, each running
/// as the loop's generator does (against the loop), from the seam point at that end. The
/// face's loop runs as the procedural walls' do: up the seam, along the end rim, down the
/// seam, back along the start rim.
fn round_wall(
    asm: &mut Assembly<'_>,
    r: &Round,
    (t, length): (Vec3, f64),
    zone: f64,
) -> Result<(FaceId, EdgeId, EdgeId), MakeError> {
    let [c0, c1] = r.centres;
    let [r0, r1] = r.radii;
    let v0 = asm.vertex(c0 + r.seam * r0)?;
    let v1 = asm.vertex(c1 + r.seam * r1)?;
    let (seam, up) = asm.line(v0, v1)?;
    let turn = Extent1d::new(0.0, TAU).ok_or(MakeError::Defect(Defect::Interval))?;
    let mut rim = |c: Point3, radius: f64, v: VertexId| -> Result<EdgeId, MakeError> {
        let frame = Frame::new(c, t, r.seam).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        let circle = Circle::new(frame, Length::from_mm(radius), r.sense.reversed())?;
        asm.edge(Curve::Circle(circle), turn, [v, v])
    };
    let rim0 = rim(c0, r0, v0)?;
    let rim1 = rim(c1, r1, v1)?;
    let frame = Frame::new(c0, t, r.seam).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let surface = if (r1 - r0).abs() <= zone {
        Surface::Cylinder(Cylinder::new(frame, Length::from_mm(r0), r.sense)?)
    } else {
        // the cone's height runs along its axis times its sense (as the walls')
        let half_angle = fmath::atan((r1 - r0) / (r.sense.sign() * length));
        Surface::Cone(Cone::new(frame, Length::from_mm(r0), half_angle, r.sense)?)
    };
    let uses = vec![
        (seam, up),
        (rim1, Sense::Forward),
        (seam, up.reversed()),
        (rim0, Sense::Reversed),
    ];
    let face = asm.face(surface, &[uses])?;
    Ok((face, rim0, rim1))
}

/// A band's surface ([`Axial`]) and how its pcurves read it.
struct Band {
    surface: Surface,
    /// Its angle direction's arcs (the surface's `u`).
    arcs: Arcs,
    /// The angle of the generator's start at the path's start, about the surface's frame.
    phi: f64,
    /// The surface's `v` per unit of the path's length: its sense's sign.
    up: f64,
}

impl Band {
    /// The pcurve of a vertex's path `r` on the band, the vertex at angle `phi` at the start.
    /// Under a twist `w` the path is a helix (a conical one under an end scale), its angle
    /// `phi + w u / L` and its height `u`; its rail runs by the angle (`per = L / |w|`, from
    /// `u = 0`), so it is the angle line `phi + sign(w) t`. Without a twist it is the line at
    /// `phi`'s `u`, its height `u_at_zero + per t`.
    fn path(&self, r: &Rail, phi: f64, twist: f64, length: f64) -> Result<UseGeom, MakeError> {
        let curve = if twist == 0.0 {
            Curve2::Line(Line2::new(
                Point2::new(self.arcs.parameter(phi), self.up * r.u_at_zero),
                Vec2::new(0.0, self.up * r.per),
            )?)
        } else {
            let way = if twist > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            Curve2::AngleLine(AngleLine2::new(
                self.arcs,
                AngleAxis::U,
                phi + twist * r.u_at_zero / length,
                way,
                self.up * r.u_at_zero,
                self.up * r.per,
            )?)
        };
        Ok(UseGeom::Pcurve {
            curve,
            interval: r.over,
        })
    }

    /// The pcurve of a rim of `ax` at height `v`, its start at angle `phi`: the angle line
    /// over the arc's angle, the rim circle's own parameter ([`band_rim`]).
    fn rim(&self, ax: &Axial, phi: f64, v: f64) -> Result<UseGeom, MakeError> {
        Ok(UseGeom::Pcurve {
            curve: Curve2::AngleLine(AngleLine2::new(
                self.arcs,
                AngleAxis::U,
                phi,
                ax.turn,
                v,
                0.0,
            )?),
            interval: interval(0.0, ax.angle)?,
        })
    }
}

/// The band of `ax` along the unit `t` for `length` under `twist` ([`Axial`]), `zone` the
/// resolution's: a cylinder, or a cone under an end scale, about the arc's centre's line,
/// sensed as [`round_wall`]'s. Its frame's `x` stands opposite the middle of the angles the
/// band takes over the length, so they lie inside one turn of its `u` and away from the seam.
fn band(ax: &Axial, (t, length): (Vec3, f64), twist: f64, zone: f64) -> Result<Band, MakeError> {
    let [c0, _] = ax.centres;
    let [a0, a1] = ax.arms;
    let (r0, r1) = (a0.length(), a1.length());
    let start = Frame::new(c0, t, a0).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    // the angles from the start's arm: the arc's, and the twist's on top
    let swept = ax.turn.sign() * ax.angle;
    let lo = swept.min(0.0) + twist.min(0.0);
    let hi = swept.max(0.0) + twist.max(0.0);
    let mid = 0.5 * (lo + hi);
    let (s, c) = fmath::sin_cos(mid);
    let x = -(*start.x() * c + *start.y() * s);
    let frame = Frame::new(c0, t, x).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let (surface, arcs) = if (r1 - r0).abs() <= zone {
        let cylinder = Cylinder::new(frame, Length::from_mm(r0), ax.sense)?;
        (Surface::Cylinder(cylinder), cylinder.arcs())
    } else {
        // the cone's height runs along its axis times its sense (as the walls')
        let half_angle = fmath::atan((r1 - r0) / (ax.sense.sign() * length));
        let cone = Cone::new(frame, Length::from_mm(r0), half_angle, ax.sense)?;
        (Surface::Cone(cone), Cone::arcs())
    };
    Ok(Band {
        surface,
        arcs,
        phi: PI - mid,
        up: ax.sense.sign(),
    })
}

/// A rim of the band `ax`: the arc about `c` from the generator's start at `c + arm` round
/// the unit `t` the generator's way over its angle (the circle's own parameter), between
/// `ends`.
fn band_rim(
    asm: &mut Assembly<'_>,
    ax: &Axial,
    (c, arm, t): (Point3, Vec3, Vec3),
    ends: [VertexId; 2],
) -> Result<EdgeId, MakeError> {
    let frame = Frame::new(c, t, arm).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let circle = Circle::new(frame, Length::from_mm(arm.length()), ax.turn)?;
    asm.edge(Curve::Circle(circle), interval(0.0, ax.angle)?, ends)
}

/// `row` (a net's row over the path's length `u`) run by `t = u / per`: its knots scaled,
/// its points and weights kept, so it is the same curve.
fn by_angle(row: &NurbsCurve<3>, per: f64) -> Result<NurbsCurve<3>, MakeError> {
    let knots = row.knots().iter().map(|&k| k / per).collect();
    let net = |e| MakeError::Defect(Defect::Curve(scx_curve::CurveError::Nurbs(e)));
    let kv = KnotVector::new(row.degree(), knots).map_err(net)?;
    NurbsCurve::new(
        kv,
        row.points().to_vec(),
        row.weights().map(<[f64]>::to_vec),
    )
    .map_err(net)
}

/// Whether `plane` is at the path's start (its first station `first`) along its tangent, within
/// `zone` and the joint's tangent tolerance: the square profile every route but the oblique
/// one takes.
fn on_start(plane: &Frame, first: &Station, zone: f64) -> bool {
    plane.origin().distance(first.at) <= zone
        && (*plane.z() - first.tangent.as_vec()).length() <= G1_TANGENTS
}

/// `hull` (a chain's hull points, segment by segment in chain order) without the chain's
/// `tips` (its first point, then its last), each taken out once: the first point where it
/// first stands, the last where it last does (an inner vertex is two segments' point). A
/// tip not found to the bit stays in `hull`, held to the stricter rule ([`one_way`]).
pub(super) fn without_tips(hull: &mut Vec<Point3>, tips: &[Point3]) {
    if let Some(i) = tips.first().and_then(|t| hull.iter().position(|q| q == t)) {
        hull.remove(i);
    }
    if let Some(i) = tips.last().and_then(|t| hull.iter().rposition(|q| q == t)) {
        hull.remove(i);
    }
}

/// How far from orthonormal a piece's placement of the plane's axes may be and still be taken
/// as rigid for the exact fold test ([`crosses_one_way`]): rounding only, a carried rotation.
const RIGID: f64 = 1e-12;

/// An oblique profile's walls fold unless every piece carries each of its points across the
/// profile's carried plane one way (PF1046; the pin builds them unchecked). Along a line the
/// crossing rate is `n . d`, the plane's normal against the line; round an arc about `a`
/// through `c` it is `n . (a x (q - c))`, linear in the point `q`, so its extremes over the
/// profile are among the `hull` points (lines' ends, curves' control points) carried there, or for
/// a region among its own farthest places (`walls::region_across`);
/// both are read at the piece's start, where the arc carries the plane and its points
/// together. Each must be proved of one sign, the first piece's, past the rounding of the
/// carried points and the products (`gamma(8)` of their size); an open chain's `tips` (its
/// two ends, left out of `hull`) may instead move along the plane ([`one_way`]). Where an arc
/// piece carries an open `chain` both ways, its walls may still be embedded: with the chain
/// placed rigidly there, that is decided exactly (`walls::unfolded`, kc-make9, PF1626), the
/// carried sign kept.
///
/// Returns that sign: `1` where the pieces carry the profile across its plane the normal's
/// way, `-1` against it, `0` where `unfolded` alone decided every piece.
///
/// # Errors
///
/// [`Refusal::Law`] [`LawFault::Crossing`] at the first piece that does not, named by its
/// start's fraction of the path.
fn crosses_one_way(
    path: &Path,
    plane: &Frame,
    (hull, tips): (&[Point3], &[Point3]),
    (at, placed): (&[f64], &[Placement]),
    (profile, res): (Profile<'_>, Resolution),
) -> Result<f64, MakeError> {
    let chain = profile.open().then(|| profile.outer());
    let normal = plane.z().as_vec();
    let mut sign = 0.0;
    for (piece, f, _) in path.joints() {
        let Some((_, pl)) = at
            .iter()
            .zip(placed)
            .min_by(|(a, _), (b, _)| (*a - f).abs().total_cmp(&(*b - f).abs()))
        else {
            return Err(MakeError::Defect(Defect::Interval));
        };
        // a line's rate needs no points (`one_way`)
        let arc = matches!(piece, Piece::Arc { .. });
        let carry = |qs: &[Point3]| -> Vec<Point3> {
            if arc {
                qs.iter().map(|&q| pl.place(q)).collect()
            } else {
                Vec::new()
            }
        };
        // a region is read at its own farthest places, as on the plain walls: its arcs' control
        // points would reach past them
        let carried = match (profile, piece) {
            (Profile::Region(_), Piece::Arc { axis, .. }) => {
                region_across(profile, placed_plane(plane, pl), axis.as_vec())?
            }
            _ => carry(hull),
        };
        let ends = carry(tips);
        sign = match one_way(piece, pl.apply(normal), (&carried, &ends), sign, f) {
            Ok(s) => s,
            // perf: the walls this lets through cost far over the pin's (the arched chain round
            // a quarter facing back 23.35G instructions against 117.7M, 198x; line, quarter,
            // line 90.14G against 197.2M; two quarters 69.10G against 277.0M), in the oblique
            // walls' certified fit (SD25); SD93. The test itself is about 38k.
            Err(e) => {
                let (ex, ey) = (pl.apply(*plane.x()), pl.apply(*plane.y()));
                // rigid: the chain's points where the walls place them, distances kept
                let rigid = (ex.length() - 1.0).abs() <= RIGID
                    && (ey.length() - 1.0).abs() <= RIGID
                    && ex.dot(ey).abs() <= RIGID;
                match (*piece, chain) {
                    (Piece::Arc { centre, axis, .. }, Some(chain))
                        if rigid
                            && super::walls::unfolded(
                                chain,
                                (pl.place(plane.origin()), ex, ey),
                                centre,
                                axis.as_vec(),
                                res,
                                res.zone().mm(),
                            ) =>
                    {
                        sign
                    }
                    _ => return Err(e),
                }
            }
        };
    }
    Ok(sign)
}

/// The origin and axes of `plane` where `pl` places it.
fn placed_plane(plane: &Frame, pl: &Placement) -> (Point3, Vec3, Vec3) {
    (
        pl.place(plane.origin()),
        pl.apply(*plane.x()),
        pl.apply(*plane.y()),
    )
}

/// An oblique profile stands off every arc piece's axis by enough at its place nearest it, which
/// need be no vertex, as on the plain walls (`walls::leaning_clears_axis`).
///
/// # Errors
///
/// [`Refusal::ShortPiece`]; a [`Defect`] where a piece's start has no station.
fn off_every_axis(
    profile: Profile<'_>,
    plane: &Frame,
    path: &Path,
    (at, placed): (&[f64], &[Placement]),
    zone: f64,
) -> Result<(), MakeError> {
    for (i, (piece, f, _)) in path.joints().enumerate() {
        if !matches!(piece, Piece::Arc { .. }) {
            continue;
        }
        let (_, pl) = at
            .iter()
            .zip(placed)
            .min_by(|(a, _), (b, _)| (*a - f).abs().total_cmp(&(*b - f).abs()))
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let there = placed_plane(plane, pl);
        for (segments, ..) in profile.loops() {
            leaning_clears_axis((i, piece), there, segments, zone)?;
        }
    }
    Ok(())
}

/// An oblique profile carried along `path` (its first station `first`) keeps clear of itself
/// where the path comes back near itself (PF2805, module `clear`): its reach from the path's
/// start the lesser of the farthest of its `hull` and `tips` points (drawn at the start) and
/// its reach from its plane's origin (`drawn`, [`farthest`]) plus the origin's distance from
/// the start, each piece's
/// carried normal its station's, an arc's turned with it in closed form. Read once the
/// walls are proved to cross the carried plane one way ([`crosses_one_way`]), which the guard
/// takes as given.
///
/// # Errors
///
/// [`Refusal::MeetsItself`] for two parts of the path not proved apart; a [`Defect`] when a
/// piece's station does not place or a helix piece.
fn clear_of_itself(
    path: &Path,
    plane: &Frame,
    first: &Station,
    (drawn, hull, tips): (f64, &[Point3], &[Point3]),
    zone: f64,
) -> Result<(), MakeError> {
    sections_apart(path, plane, first, (drawn, hull, tips), zone, false)?
        .map_err(MakeError::Refused)
}

/// [`clear_of_itself`]'s verdict as a value: `Ok(Err(MeetsItself))` for two parts of the
/// path not proved apart, which the square plain route reads as its cue to sweep the path in
/// halves and unite them (`ends::plain`, PF4127) rather than as a refusal. `square`: that
/// route's reading (module `clear`, "Runs on" and "Sections across").
///
/// # Errors
///
/// A [`Defect`] when a piece's station does not place or a helix piece.
pub(super) fn sections_apart(
    path: &Path,
    plane: &Frame,
    first: &Station,
    (drawn, hull, tips): (f64, &[Point3], &[Point3]),
    zone: f64,
    square: bool,
) -> Result<Result<(), Refusal>, MakeError> {
    let n0 = plane.z().as_vec();
    let reach = hull
        .iter()
        .chain(tips)
        .map(|q| q.distance(first.at))
        .fold(0.0_f64, f64::max)
        .min((drawn + plane.origin().distance(first.at)) * (1.0 + gamma(8)));
    let off = n0.dot(first.at - plane.origin());
    // the in-plane offset from the start's foot on the plane: the hull's farthest, else the
    // drawn reach past the origin's own (module `clear`, PF3443)
    let foot = first.at - n0 * off;
    let across = |q: Point3| {
        let d = q - foot;
        (d - n0 * n0.dot(d)).length()
    };
    let width = hull
        .iter()
        .chain(tips)
        .map(|&q| across(q))
        .fold(0.0_f64, f64::max)
        .min(drawn + across(plane.origin()))
        * (1.0 + gamma(8));
    // the in-plane offsets' box along the plane's axes, from the hull and tips (which hold
    // the profile)
    let (ux, uy) = (plane.x().as_vec(), plane.y().as_vec());
    let offsets = (hull.iter().chain(tips))
        .map(|&q| q - foot)
        .map(|d| Point2::new(d.dot(ux), d.dot(uy)));
    let spread = Extent2d::hull(offsets).map(|b| super::Spread {
        x: ux,
        y: uy,
        lo: b.min().to_array(),
        hi: b.max().to_array(),
    });
    let sections = super::Sections {
        reach,
        width,
        off,
        lean: n0.dot(first.tangent.as_vec()).abs(),
        spread,
    };
    let joints: Vec<(Piece, f64)> = path.joints().map(|(p, f, _)| (*p, f)).collect();
    let stops: Vec<Stop> = joints.iter().map(|&(_, f)| Stop::At(f)).collect();
    let stations = frames(path, &stops).map_err(|e| MakeError::Defect(Defect::Station(e)))?;
    let mut stretches = super::Stretches::new();
    for (i, ((piece, f), station)) in joints.iter().zip(&stations).enumerate() {
        let next = joints.get(i + 1).map_or(1.0, |&(_, g)| g);
        let normal = station.turn.apply(n0);
        let frame = square.then_some(station.turn);
        match *piece {
            Piece::Line { from, to } => {
                stretches.line_framed((from, to), normal, 0.0, [*f, next], (i, frame));
            }
            Piece::Arc {
                centre,
                axis,
                start,
                angle,
            } => stretches.arc_framed(
                (centre, axis, start, angle),
                normal,
                0.0,
                [*f, next],
                (i, frame),
            ),
            Piece::Helix { .. } => return Err(MakeError::Defect(Defect::Interval)),
        }
    }
    Ok(if square {
        let offsets: Vec<Vec3> = hull.iter().chain(tips).map(|&q| q - first.at).collect();
        stretches.clear_where_it_comes_back(&sections, zone, &offsets)
    } else {
        stretches.clear_of_itself(&sections, zone)
    })
}

/// The sign (`1` or `-1`) of the rate at which `piece` carries each of the `points` (the
/// profile's hull carried to the piece's start) across the carried plane of normal `n`, which
/// must be `sign`'s unless that is `0` (the first piece): along a line `n . d`, round an arc
/// about `a` through `c` `n . (a x (q - c))`, linear in `q`, so its extremes are among the
/// hull points. Proved of one sign past the rounding of the points and the products
/// (`gamma(8)` of their size). Shared by the oblique profile's procedural walls
/// ([`crosses_one_way`]) and the oblique chain's walls by kind (module `walls`, kc-make7).
///
/// An open chain's two ends (`ends`, carried as `points` are, and not among them) may also
/// move along the plane, their rate zero within the rounding (kc-make8): a chain whose plane
/// holds the path's tangent at its start sweeps its end on the path along that plane. Every
/// other point of a segment ending there is a positive blend of the segment's other hull
/// points (a line's other end, a curve's inner control points), all proved of the sign, so
/// it still crosses one way and the walls do not fold; at least one point must be proved.
/// A line piece's rate is the same at every point, so its points are not read (callers may
/// pass none).
///
/// # Errors
///
/// [`Refusal::Law`] [`LawFault::Crossing`] at the piece (`f` its start's fraction of the
/// path) when not one sign, or not `sign`'s; a [`Defect`] for a helix piece.
pub(super) fn one_way(
    piece: &Piece,
    n: Vec3,
    (points, ends): (&[Point3], &[Point3]),
    sign: f64,
    f: f64,
) -> Result<f64, MakeError> {
    // (least and most rate over `points`, over `ends`, and the products' size; a line's
    // rate is every point's, so it alone decides, whatever the points)
    let (lo, hi, ends_lo, ends_hi, size, uniform) = match *piece {
        Piece::Line { from, to } => {
            let d = to - from;
            let g = n.dot(d);
            (g, g, g, g, n.length() * d.length(), true)
        }
        Piece::Arc { centre, axis, .. } => {
            let mut size = 0.0_f64;
            let mut rates = |qs: &[Point3]| {
                let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
                for &q in qs {
                    let r = q - centre;
                    let g = n.dot(axis.as_vec().cross(r));
                    (lo, hi) = (lo.min(g), hi.max(g));
                    size = size.max(n.length() * r.length());
                }
                (lo, hi)
            };
            let (lo, hi) = rates(points);
            let (ends_lo, ends_hi) = rates(ends);
            (lo, hi, ends_lo, ends_hi, size, false)
        }
        Piece::Helix { .. } => return Err(MakeError::Defect(Defect::Interval)),
    };
    let err = gamma(8) * size;
    // every point proved of the sign, every end proved or along the plane, one proved
    let of = |s: f64| {
        if uniform {
            return s * lo > err;
        }
        (points.is_empty() || (s * lo).min(s * hi) > err)
            && (ends.is_empty() || (s * ends_lo).min(s * ends_hi) >= -err)
            && (!points.is_empty() || (s * ends_lo).max(s * ends_hi) > err)
    };
    let s = if of(1.0) {
        1.0
    } else if of(-1.0) {
        -1.0
    } else {
        0.0
    };
    if s == 0.0 || (sign != 0.0 && s != sign) {
        return Err(MakeError::Refused(Refusal::Law(LawFault::Crossing {
            stop: Stop::At(f),
        })));
    }
    Ok(s)
}

/// Whether `plane` is at `path`'s start along its tangent ([`on_start`]).
///
/// # Errors
///
/// A [`Defect`] when the path's first station does not place.
pub(super) fn starts_on(plane: &Frame, path: &Path, zone: f64) -> Result<bool, MakeError> {
    let [first] = *frames(path, &[Stop::At(0.0)])
        .map_err(|e| MakeError::Defect(Defect::Station(e)))?
        .as_slice()
    else {
        return Err(MakeError::Defect(Defect::Interval));
    };
    Ok(on_start(plane, &first, zone))
}

/// The carry of a profile by `shape` along `path` (its first station `first`), once the
/// orientation's limits hold over every piece in closed form: a parallel profile crossed by
/// the least angle, an upright direction kept off the tangent by the least sine
/// ([`PathMotion::tangent_along`]; the pin and [`super::placements`] read them only at the
/// stations).
///
/// # Errors
///
/// [`Refusal::Law`] ([`LawFault::Crossing`], [`LawFault::AlongDirection`]) naming the
/// fraction where a limit fails; a [`Defect`] when the probe motion is not made.
pub(super) fn carry(
    path: &Path,
    plane: &Frame,
    first: &Station,
    shape: &Shape,
    res: Resolution,
) -> Result<Carry, MakeError> {
    let length = path.length();
    let probe =
        PathMotion::new(path.clone(), shape.twist, shape.end_scale, res).map_err(procedural)?;
    Ok(match shape.orientation {
        Orientation::Perpendicular => Carry::Minimising,
        Orientation::Parallel { least_crossing } => {
            let normal = if plane.z().dot(*first.tangent) < 0.0 {
                -plane.z()
            } else {
                plane.z()
            };
            let [(least, at), _] = probe.tangent_along(normal.as_vec());
            if least.is_nan() || least <= fmath::sin(least_crossing) {
                return Err(MakeError::Refused(Refusal::Law(LawFault::Crossing {
                    stop: Stop::At(at / length),
                })));
            }
            Carry::Parallel { normal: plane.z() }
        }
        Orientation::Direction { along, least_sine } => {
            let [(lo, a_lo), (hi, a_hi)] = probe.tangent_along(along.as_vec());
            let (most, at) = if -lo > hi { (-lo, a_lo) } else { (hi, a_hi) };
            // the squared sine of the angle between the tangent and the direction
            let sine2 = 1.0 - most * most;
            if sine2.is_nan() || sine2 <= least_sine * least_sine {
                return Err(MakeError::Refused(Refusal::Law(LawFault::AlongDirection {
                    stop: Stop::At(at / length),
                })));
            }
            Carry::Upright { along }
        }
    })
}

/// How fast `shape`'s frame spins about `path`'s tangent past the rotation-minimising one
/// ([`super::frame_spin`]): none but for a direction kept upright, whose bound reads the
/// largest `|a . T|` over every piece in closed form ([`PathMotion::tangent_along`]) and the
/// largest curvature of a piece (an arc's `1 / rho`, a helix's `rho / (rho^2 + h^2)`, `h` its
/// rise a radian).
///
/// # Errors
///
/// A [`Defect`] when the probe motion is not made.
fn spin(path: &Path, shape: &Shape, res: Resolution) -> Result<f64, MakeError> {
    let Orientation::Direction { along, .. } = shape.orientation else {
        return Ok(0.0);
    };
    let probe =
        PathMotion::new(path.clone(), shape.twist, shape.end_scale, res).map_err(procedural)?;
    let [(lo, _), (hi, _)] = probe.tangent_along(along.as_vec());
    let most = (-lo).max(hi);
    let kappa = path.joints().fold(0.0_f64, |most, (piece, _, _)| {
        let (centre, axis, start, h) = match *piece {
            Piece::Line { .. } => return most,
            Piece::Arc {
                centre,
                axis,
                start,
                ..
            } => (centre, axis, start, 0.0),
            Piece::Helix {
                centre,
                axis,
                start,
                angle,
                rise,
            } => (centre, axis, start, rise / angle),
        };
        let d = start - centre;
        let rho = (d - axis.as_vec() * axis.as_vec().dot(d)).length();
        most.max(rho / (rho * rho + h * h))
    });
    Ok(super::frame_spin(most, kappa))
}

/// How far a profile standing square to the path reaches towards an arc piece's axis
/// ([`clear_of_axes`]).
pub(super) enum Reach<'a> {
    /// Its farthest point at its largest, in every direction: a twist (or a frame not
    /// carried by the rotation-minimising rule) turns it about the path, so any point may
    /// come to face the axis.
    Every(f64),
    /// A profile carried by shape laws. An untwisted one carried by the rotation-minimising
    /// frame (PF1788): along an arc piece the frame turns with the tangent about the arc's axis,
    /// so the direction towards the axis stands still in the profile and only the reach along it
    /// counts. Any other reaches as [`Reach::Every`].
    Carried(Carriage<'a>),
}

/// A profile carried by shape laws, for the readings of its place along a path.
#[derive(Clone, Copy)]
pub(super) struct Carriage<'a> {
    shape: Shape,
    /// The outer loop, drawn in the plane put in space by `lift`.
    outer: &'a [Segment],
    lift: &'a dyn Fn(Point2) -> Point3,
    /// Its placements at the stations (every piece's ends among them, as [`short_pieces`] reads
    /// them).
    stations: (&'a [f64], &'a [Placement]),
    /// The reach in every direction at its largest, for helix pieces (the frame turns against
    /// the principal normal there).
    every: f64,
    zone: f64,
}

impl Reach<'_> {
    /// The reach the profile carried by `shape` makes along a path, `outer`'s farthest point at
    /// the largest scale its reach in every direction.
    pub(super) fn of<'a>(
        shape: &Shape,
        outer: &'a [Segment],
        lift: &'a dyn Fn(Point2) -> Point3,
        stations: (&'a [f64], &'a [Placement]),
        zone: f64,
    ) -> Reach<'a> {
        Reach::Carried(Carriage {
            shape: *shape,
            outer,
            lift,
            stations,
            every: farthest(outer) * shape.end_scale.max(1.0),
            zone,
        })
    }

    /// The most the profile reaches towards the axis of the arc piece over `[f0, f1]` of the
    /// path, `centre` on its axis `axis`: over the placements at the stations inside it
    /// (with a constant direction towards the axis in the profile and a scale linear in the
    /// fraction, the reach along it is linear between stations, so its most is at one).
    ///
    /// A path point on the axis has no direction towards it: the reach in every direction
    /// (its radius is then nil, which refuses anyway).
    ///
    /// # Errors
    ///
    /// [`Defect::Interval`] when no station lies on the piece.
    fn towards_arc(
        &self,
        (f0, f1): (f64, f64),
        centre: Point3,
        axis: Vec3,
    ) -> Result<f64, MakeError> {
        let Reach::Carried(Carriage {
            shape,
            outer,
            lift,
            stations: (at, placed),
            zone,
            ..
        }) = *self
        else {
            return Ok(self.every());
        };
        if shape.twist != 0.0 || shape.orientation != Orientation::Perpendicular {
            return Ok(self.every());
        }
        let o = lift(Point2::new(0.0, 0.0));
        let (x, y) = (
            lift(Point2::new(1.0, 0.0)) - o,
            lift(Point2::new(0.0, 1.0)) - o,
        );
        let mut most = f64::MIN;
        for (_, pl) in at.iter().zip(placed).filter(|&(&f, _)| f >= f0 && f <= f1) {
            // the unit direction from the path's point towards the arc's axis
            let w = centre - pl.at;
            let Some(n) = (w - axis * axis.dot(w)).normalized() else {
                return Ok(self.every());
            };
            let n = n.as_vec();
            let d = (pl.apply(x).dot(n), pl.apply(y).dot(n));
            most = most.max(pl.apply(o - pl.from).dot(n) + reach(outer, d, zone));
        }
        if most == f64::MIN {
            return Err(MakeError::Defect(Defect::Interval));
        }
        Ok(most)
    }

    const fn every(&self) -> f64 {
        match *self {
            Reach::Every(r) | Reach::Carried(Carriage { every: r, .. }) => r,
        }
    }
}

/// Every arc piece turns less than a whole turn; and, for a profile standing `square` to the
/// path, every arc piece's radius exceeds the profile's reach towards its axis
/// ([`Reach`]), and every helix piece's radius of curvature (`(a^2 + b^2) / a`, `a` its
/// radius and `b` its rise per radian, constant along it) its reach in every direction, by
/// more than `zone`: a section square to the path turns about the centre of curvature,
/// which it must not reach, or the walls fold.
///
/// # Errors
///
/// [`Refusal::TightArc`] (its `radius` the helix's radius of curvature for a helix piece),
/// [`Refusal::ArcTurn`].
pub(super) fn clear_of_axes(
    path: &Path,
    largest: &Reach<'_>,
    square: bool,
    zone: f64,
) -> Result<(), MakeError> {
    let ends: Vec<f64> = path.joints().map(|(_, f, _)| f).chain([1.0]).collect();
    for (i, (piece, f0, _)) in path.joints().enumerate() {
        let f1 = ends.get(i + 1).copied().unwrap_or(1.0);
        let (radius, turn, reach) = match *piece {
            Piece::Arc {
                centre,
                axis,
                start,
                angle,
            } => {
                let d = start - centre;
                let reach = if square {
                    largest.towards_arc((f0, f1), centre, axis.as_vec())?
                } else {
                    0.0
                };
                (
                    (d - axis.as_vec() * axis.as_vec().dot(d)).length(),
                    Some(angle),
                    reach,
                )
            }
            Piece::Helix {
                centre,
                axis,
                start,
                rise,
                ..
            } => {
                let d = start - centre;
                let a = (d - axis.as_vec() * axis.as_vec().dot(d)).length();
                ((a * a + rise * rise) / a, None, largest.every())
            }
            Piece::Line { .. } => continue,
        };
        if square && ((radius - reach).is_nan() || radius - reach <= zone) {
            return Err(MakeError::Refused(Refusal::TightArc {
                piece: i,
                radius,
                reach,
            }));
        }
        if let Some(angle) = turn
            && (angle.is_nan() || angle >= TAU)
        {
            return Err(MakeError::Refused(Refusal::ArcTurn { piece: i, angle }));
        }
    }
    Ok(())
}

/// Along every helix of more than one turn, the coils of a profile carried by shape laws keep
/// clear of each other, as far as the search in module `coils` finds. It is paid from the step's
/// budget.
///
/// # Errors
///
/// [`Refusal::CoilsMeet`]; [`Unsupported::CrossingWork`] where the budget runs out first;
/// [`MakeError::Stopped`].
pub(super) fn clear_of_coils(
    path: &Path,
    largest: &Reach<'_>,
    cx: &mut Cx<'_>,
) -> Result<(), MakeError> {
    let Reach::Carried(carried) = largest else {
        return Ok(());
    };
    let mut budget = cx.budget();
    let read = coils::clear(path, carried, &mut coils::Spend::new(&mut budget, cx.stop));
    cx.scratch.note_charged(budget.used().min(budget.limit()));
    read
}

/// Every piece moves each profile vertex (and the path's own point) provably farther than the
/// resolution, the plain route's rule (SW1), else [`Refusal::ShortPiece`] by name: the chords
/// between the stations `at` inside the piece (its ends among them) bound the vertex's path
/// from below, each certified by `rail_length`. `lift` puts a profile point in space. Shared
/// by the exact route and the skin.
pub(super) fn short_pieces(
    profile: Profile<'_>,
    lift: &dyn Fn(Point2) -> Point3,
    path: &Path,
    (at, placed): (&[f64], &[Placement]),
    zone: f64,
) -> Result<(), MakeError> {
    // Every piece moves each profile vertex provably farther than the resolution, the plain
    // route's rule (SW1): the chords between the stations inside the piece (its ends among
    // them) bound the vertex's path from below, each certified by `rail_length`. A shorter
    // piece is refused by name, never built a resolution long.
    let joints: Vec<f64> = path.joints().map(|(_, f, _)| f).chain([1.0]).collect();
    // The path's own point with the vertices: the plain route's edges along a line piece
    // are exactly the piece long, whatever the twist does to a vertex.
    let vertices: Vec<Point3> = profile
        .vertices()
        .into_iter()
        .chain([Point2::new(0.0, 0.0)])
        .map(lift)
        .collect();
    for (p, ends) in joints.windows(2).enumerate() {
        let [f0, f1] = *ends else { continue };
        let inside: Vec<&Placement> = at
            .iter()
            .zip(placed)
            .filter(|&(&f, _)| f >= f0 && f <= f1)
            .map(|(_, pl)| pl)
            .collect();
        for &q in &vertices {
            let mut length = Bounded {
                value: 0.0,
                bound: 0.0,
            };
            for w in inside.windows(2) {
                let [a, b] = *w else { continue };
                let l = rail_length(Run::Line, a.place(q), b.place(q));
                length.value += l.value;
                length.bound += l.bound;
            }
            // the sum's own roundings, one a term
            length.bound += gamma(inside.len()) * length.value;
            if length.above(zone) != Verdict::Yes {
                return Err(MakeError::Refused(Refusal::ShortPiece {
                    piece: p,
                    length: length.value,
                }));
            }
        }
    }
    Ok(())
}
