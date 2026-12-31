// Written for solidcorex. Apache-2.0.
//! [`emboss`]: raise (`depth > 0`) or sink (`depth < 0`) planar profiles onto a picked face
//! of a body (research 88 PT38; the pin's `emboss::emboss_project_face`, `emboss_anchor`).
//!
//! Each profile is cut out of a slab between the face and its offset, so the raised or sunk
//! cap follows the face at `depth`, and the pieces are joined to or cut from the body in one
//! Boolean. On a cylindrical wall (outside, or a bore) each profile is laid on the wall at
//! its centroid's arc length from the sketch, wrapped by its tangent frame there; on any
//! other face it is projected along the sketch normal.
//!
//! The slab ends where the face does, so a raised or sunk profile covers the part of the face that
//! is there (Brett, D105): an opening under it stays open through the added height, and past the
//! face's end it is cut off, raised text square at the end, sunk text where the way down from the
//! face ends (`under`). Every part that leaves on a flat face or a cylinder is kept, and each face that
//! cuts a profile
//! off is named ([`WarningKind::ProfileClipped`], read from the pieces' lineage in `clip`). Where the
//! sketch leans on the face, a part that only passes the face's level clear of it, over or under an
//! opening's far side, is not built. A part that would touch the rest along a line alone is refused
//! ([`EmbossCause::Unattached`]). solidcore fills the opening under a raised profile instead.
//!
//! An opening, or a post on the wall, whose sides all run straight one way goes on that way through the slab,
//! whatever its section and whatever holds its sides (private `straight`, PF9031). On a round wall text raised
//! over any other opening is refused ([`EmbossCause::OpeningNotStraight`]), and so is one cut off where it is not
//! decided whether there is an opening ([`EmbossCause::OpeningUndecided`]); on a flat wall
//! its cut stands square to the wall, which is right where the opening's sides do; over one with a side ruled
//! at a slant that is not carried on, a drafted window, text is refused by the same name. A tapered round opening goes on along its cone (private `tapered`, PF9112), and is refused
//! where that would close ([`EmbossCause::OpeningCloses`]) or meet another opening
//! ([`EmbossCause::OpeningMeets`]). A keyway that runs out through an end of a round wall goes on straight too
//! (private `channel`, PF9114).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `emboss_project_face` | [`emboss`] (partial: below) |
//! | `emboss_anchor`, `cylinder_emboss_anchor` | [`emboss_anchor`] (whole; the cylinder-only form is its cylinder arm) |
//! | slab: `offset_faces` of the face as a sheet, then `thicken` | private `slab`: the wall's faces as a sheet ([`Brep::without_faces`]), thickened ([`scx_offset::thicken`]) from the wall itself, not from a little behind it: the pin's overlap passes out of a side that leans under the wall |
//! | a sketch past the face's edge: refused | sunk text goes on down past the edge (private `under`, PF6779); raised text ends square at it |
//! | cylinder slab: the ring between two cylinders | the same ring in `slab`, for a wall that goes round whole between two square ends, less its straight openings |
//! | `wall_angles`, `face_axial_bounds` | private `wall_angles`, `axial_bounds` |
//! | `crate::boolean` `Intersect`, `Union`, `Cut`; `join_pieces` | [`scx_boolean::boolean`], pieces unioned one by one into a tool |
//! | `crate::extrude` | [`scx_make::extrude`] |
//! | the prism's reach through the ring and what of a profile lands on it (`cad_geom::cylinder::{region_half_width, ring_pad}`, `lands`) | private `ring_pad`, and `footprint`, which holds the prism's own frame, the fit read in it (PF6541) |
//! | `Region2::centroid`, `polyline(1e-4)` | the outline sampled 64 times a segment (private `outline`) |
//! | `nearest_projected_patch`, `patch_separates_ends`, the `whole_slab_fits` lump count | not ported: a piece in several parts on a face that is neither flat nor a cylinder, which the prism may cross more than once, is [`EmbossCause::PatchChoice`] (needs `point_closest` over faces and lump splitting, Open) |
//! | `emboss_cylinder`, `emboss_cylinder_at`, `infer_cylinder_emboss`, `has_cylinder_emboss_wall`, `emboss_impl` and their helpers | the exact wrap, [`wrap`] ([`emboss_cylinder`]): the profiles' prisms bent round the axis and joined in one Boolean; its table names each helper |
//! | `emboss/{chain, flat, strip}` | not ported: a profile past a partial wall's side is [`EmbossCause::CrossesEdge`] (Open) |
//!
//! The faces offset are those `scx_offset` offsets: planes, cylinders, spheres and cones and
//! the rest it takes; where it refuses, the refusal is [`EmbossCause::Offset`].

use core::f64::consts::TAU;

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::BodyqError;
use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, Mm, Removal, Report, Warning, WarningKind, carried};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, FinishCause, Operand, RegionId};
use scx_check::Contacts;
use scx_make::MakeError;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::OffsetError;
use scx_planar::Region;
use scx_surface::Surface;

use crate::error::Feature;
use crate::error::{Caused, FeatureError, Stage, StepName};
use crate::exit::{Featured, exit_since};

/// The largest and smallest depth (mm) the pin takes.
pub const DEPTH: core::ops::RangeInclusive<f64> = 1e-6..=1e6;
/// The most profiles one emboss takes.
pub const MAX_PROFILES: usize = 4096;
/// The largest coordinate (mm) of the picked point.
pub const MAX_COORD: f64 = 1e9;
mod channel;
mod clip;
mod footprint;
mod opening;
mod rims;
mod slab;
mod straight;
mod tapered;
mod under;
pub mod wrap;
use clip::{From, Labels, traced};
use footprint::{Placed, Unread};
use slab::{Flare, Lies, Slab};
pub use wrap::{
    CylinderEmboss, MAX_WRAP_PROFILES, emboss_cylinder, has_cylinder_emboss_wall,
    infer_cylinder_emboss,
};

/// Samples a segment of a profile's outline is read at for its centroid and box.
const SAMPLES: usize = 64;

/// An emboss: the profiles, where they are drawn, the face and how far.
#[derive(Debug, Clone, Copy)]
pub struct Emboss<'a> {
    /// The profiles, each a region in `plane`'s x, y plane.
    pub regions: &'a [Region],
    /// The sketch plane; a cylinder's text reads round the wall when its x runs round it,
    /// along the axis otherwise.
    pub plane: Frame,
    /// The face the profiles are put on.
    pub face: FaceId,
    /// A point on the face (the pick), which names the wall's side for a cylinder.
    pub at: Point3,
    /// Raised (`> 0`) or sunk (`< 0`), in mm.
    pub depth: f64,
}

/// Why an emboss gave no body.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum EmbossCause {
    /// A depth that is not finite or outside [`DEPTH`], or no profile or more than
    /// [`MAX_PROFILES`].
    Params,
    /// A sketch frame or picked point that is not finite (or past [`MAX_COORD`]).
    Frame,
    /// The face is not in the body.
    NoFace,
    /// A picked point too far from the face, or on a cylinder's axis.
    Pick,
    /// The depth reaches the cylinder's radius.
    DepthPastRadius,
    /// The profiles do not fit the face: the listed ones have none of it under them. The pin's
    /// text for the user: scale the face up or the text down.
    NotFitting {
        /// The profiles that miss the face, in order.
        profiles: Vec<Missed>,
    },
    /// A piece of a profile on the face is in several parts (a face crossing the prism more
    /// than once); the pin picks the part nearest the pick, which needs more than this build
    /// has.
    PatchChoice {
        /// The profile (from 1).
        profile: usize,
    },
    /// A part of a profile that the face's openings and ends leave meets the body, or another part,
    /// along a line alone.
    Unattached {
        /// The profile (from 1).
        profile: usize,
        /// Where.
        at: Point3,
    },
    /// On a flat wall: raised, a profile is cut off by an opening not carried on, a side of which is ruled by lines
    /// at a slant to the wall's normal (a drafted window, a tapered hole held as a net).
    ///
    /// On a round wall: raised, a profile is cut off by an opening of the wall whose sides do not all run straight one
    /// way (a countersink, a flared or freeform hole), or not all inside the wall's own circle (a hole as wide as
    /// the rod), so there is no way for it to go on through the
    /// added height: square to the wall its sides would flare off the opening's own.
    OpeningNotStraight {
        /// The profile (from 1).
        profile: usize,
        /// The face of the opening's side.
        face: FaceId,
        /// A point of the cut.
        at: Point3,
    },
    /// Raised, a profile is cut off by a tapered opening whose cone comes to its apex inside the profile's
    /// height: it would close under the text's top.
    OpeningCloses {
        /// The profile (from 1).
        profile: usize,
        /// The face of the opening's side.
        face: FaceId,
        /// A point of the cut.
        at: Point3,
    },
    /// Raised, a profile is cut off by a tapered opening whose cone runs into another opening of the wall
    /// inside the profile's height.
    OpeningMeets {
        /// The profile (from 1).
        profile: usize,
        /// The face of the opening's side.
        face: FaceId,
        /// A point of the cut.
        at: Point3,
    },
    /// Raised, a profile is cut off along a run of a round wall's edges of which it is not decided whether it
    /// goes round an opening: it passes one vertex twice, or it runs over several faces of a wall that is
    /// neither flat nor a cylinder.
    OpeningUndecided {
        /// The profile (from 1).
        profile: usize,
        /// The face across the run.
        face: FaceId,
        /// A point of the cut.
        at: Point3,
    },
    /// No cylindrical wall the sketch plane touches clear of its seam (the exact wrap), or a picked
    /// cylinder with material on both sides or on neither.
    NoWall,
    /// Several walls touch the sketch plane and the profiles reach them; a pick names one.
    AmbiguousWall,
    /// A partial wall whose boundary is not read: an edge neither along the axis, round it,
    /// nor a plane's cut across it, a pole, or a boundary winding round the axis.
    WallShape,
    /// A profile (from 1) reaches the wall's seam, its side or its ends: the pin's strip
    /// across a tangent plane (`emboss/{chain, flat, strip}`) is not built.
    CrossesEdge {
        /// The profile (from 1).
        profile: usize,
    },
    /// A profile (from 1) lies on the wall, but on another turn of it than the first one there: the
    /// sketch goes further round the wall than one wrap takes.
    OtherTurn {
        /// The profile (from 1).
        profile: usize,
    },
    /// The sketch's normal points into the outside wall it touches.
    Facing,
    /// On a partial wall, raised material runs into the body or sunk material breaks out.
    Meets {
        /// Raised (runs into another part) or sunk (breaks through).
        raised: bool,
    },
    /// The bend of a profile's prism round the axis was refused.
    Deform(scx_deform::DeformError),
    /// A tool of a profile was not made.
    Make(MakeError),
    /// How a profile lies on the wall was not read: the work ran out or was stopped, or a query of
    /// the body failed.
    Fit(BodyqError),
    /// Whether the wall is there under a profile (from 1), or under which of its parts, or which faces
    /// cut it off, could not be decided.
    Unsettled {
        /// The profile (from 1).
        profile: usize,
        /// The nearest it was found to come to the wall, where that is what is not decided.
        at: Option<Point3>,
    },
    /// The search for where a profile with none of the wall found under it lies ended before it was
    /// known: the work ran out or was stopped.
    Interrupted {
        /// The profile (from 1).
        profile: usize,
        /// The nearest point to the wall it had reached.
        at: Option<Point3>,
        /// What ended it.
        why: BodyqError,
    },
    /// Sunk past the wall's edge, a profile (from 1) comes to a face that falls away from the wall in one
    /// part and rises or turns under in another, and where it turns is not found.
    Turns {
        /// The profile (from 1).
        profile: usize,
        /// The face.
        face: FaceId,
        /// A point of it.
        at: Option<Point3>,
    },
    /// Sunk past the wall's edge by a profile (from 1), a flat wall is held as another surface, and the
    /// operation may not read it as a plane ([`Cx::promotes`]).
    FlatUnread {
        /// The profile (from 1).
        profile: usize,
    },
    /// An edge that ends sunk text past the wall is not read as an outline on the wall's plane.
    Outline {
        /// The edge.
        edge: EdgeId,
    },
    /// The wall's faces did not make a sheet by themselves.
    Sheet(FinishCause),
    /// The offset of the face was refused.
    Offset(OffsetError),
    /// A Boolean was refused.
    Boolean(BooleanError),
    /// The tool does not meet the body.
    Misses,
}

/// A profile with none of the face under it ([`EmbossCause::NotFitting`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Missed {
    /// The profile (from 1).
    pub profile: usize,
    /// The point of it nearest the face, on its way along the sketch's normal to the face; of one too
    /// wide, its point furthest across; on the exact wrap, the nearest of its segments' ends and
    /// middles as they are laid on the wall. `None` where none was found.
    pub at: Option<Point3>,
    /// Why.
    pub why: Miss,
}

/// Why a profile has none of the face under it ([`Missed`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Miss {
    /// It is proved to lie clear of the face, by more than the resolution: past its end, or in an
    /// opening of it.
    Off,
    /// It comes to the face, and what is left of it there is no wider than the resolution.
    Sliver,
    /// It is wider than the cylinder.
    Wide,
}

impl Caused for EmbossCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::PatchChoice { .. }
            | Self::OpeningNotStraight { .. }
            | Self::OpeningUndecided { .. }
            | Self::OpeningCloses { .. }
            | Self::OpeningMeets { .. }
            | Self::CrossesEdge { .. }
            | Self::OtherTurn { .. }
            | Self::Unsettled { .. }
            | Self::Turns { .. }
            | Self::FlatUnread { .. }
            | Self::Outline { .. } => ErrorKind::Unsupported,
            Self::Fit(e) | Self::Interrupted { why: e, .. } => e.kind(),
            Self::Deform(e) => wrap::deform_kind(e),
            Self::Make(e) => e.kind(),
            Self::Sheet(e) => e.kind(),
            Self::Offset(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            _ => ErrorKind::Refused,
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Params => "params",
            Self::Frame => "frame",
            Self::NoFace => "no_face",
            Self::Pick => "pick",
            Self::DepthPastRadius => "depth_past_radius",
            Self::NotFitting { .. } => "not_fitting",
            Self::PatchChoice { .. } => "patch_choice",
            Self::Unattached { .. } => "unattached",
            Self::OpeningNotStraight { .. } => "opening_not_straight",
            Self::OpeningUndecided { .. } => "opening_undecided",
            Self::OpeningCloses { .. } => "opening_closes",
            Self::OpeningMeets { .. } => "opening_meets",
            Self::NoWall => "no_wall",
            Self::AmbiguousWall => "ambiguous_wall",
            Self::WallShape => "wall_shape",
            Self::CrossesEdge { .. } => "crosses_edge",
            Self::OtherTurn { .. } => "other_turn",
            Self::Facing => "facing",
            Self::Meets { .. } => "meets",
            Self::Deform(e) => e.name(),
            Self::Make(e) => e.name(),
            Self::Fit(e) | Self::Interrupted { why: e, .. } => e.name(),
            Self::Unsettled { .. } => "unsettled",
            Self::Turns { .. } => "turns",
            Self::FlatUnread { .. } => "flat_unread",
            Self::Outline { .. } => "outline",
            Self::Sheet(e) => e.name(),
            Self::Offset(e) => e.name(),
            Self::Boolean(e) => e.name(),
            Self::Misses => "misses",
        }
    }
}

type EmbossError = FeatureError<EmbossCause>;

fn fail(stage: Stage, cause: EmbossCause) -> EmbossError {
    FeatureError::Op {
        step: StepName::new(Feature::Emboss, stage),
        cause,
    }
}

fn unread(e: Unread, profile: usize) -> EmbossCause {
    match e {
        Unread::Query(e) => EmbossCause::Fit(e),
        Unread::Unsettled => EmbossCause::Unsettled { profile, at: None },
    }
}

fn finite(p: Point3) -> bool {
    p.x.is_finite() && p.y.is_finite() && p.z.is_finite()
}

/// A point on the face's surface for a pick on it: a plane (the pick's foot), a cylinder or
/// a sphere (the pick scaled to the radius). A pick on another surface is kept as given.
///
/// # Errors
///
/// [`EmbossCause::Frame`] for a pick that is not finite; [`EmbossCause::NoFace`];
/// [`EmbossCause::Pick`] for a pick further from the face than a thousandth of the body
/// (at least a thousandth of a millimetre, and a twentieth of a radius on a round face), or
/// on the axis or the centre.
pub fn emboss_anchor(body: &Brep, face: FaceId, at: Point3) -> Result<Point3, EmbossError> {
    if !(finite(at) && at.to_vec().length() <= MAX_COORD) {
        return Err(fail(Stage::Params, EmbossCause::Frame));
    }
    let f = body
        .face(face)
        .ok_or_else(|| fail(Stage::Params, EmbossCause::NoFace))?;
    let size = body
        .bounding_box()
        .map_or(1.0, |b| (b.max() - b.min()).length());
    let near = (size * 1e-3).max(1e-3);
    let pick = || fail(Stage::Params, EmbossCause::Pick);
    let onto = |c: Point3, r: f64, w: Vec3| -> Result<Point3, EmbossError> {
        if (w.length() - r).abs() > near.min(r * 0.05) {
            return Err(pick());
        }
        let u = w.normalized().ok_or_else(pick)?;
        Ok(c + Vec3::from(u) * r)
    };
    Ok(match f.surface() {
        Surface::Plane(pl) => {
            let n = Vec3::from(pl.frame().z());
            let off = (at - pl.frame().origin()).dot(n);
            if off.abs() > near {
                return Err(pick());
            }
            at - n * off
        }
        Surface::Cylinder(c) => {
            let o = c.frame().origin();
            let a = Vec3::from(c.frame().z());
            let h = a * (at - o).dot(a);
            onto(o + h, c.radius().mm(), at - o - h)?
        }
        Surface::Sphere(s) => {
            let o = s.frame().origin();
            onto(o, s.radius().mm(), at - o)?
        }
        _ => at,
    })
}

/// The centroid of the polygon of the outline.
fn centroid(pts: &[Point2]) -> Point2 {
    let (mut a2, mut cx, mut cy) = (0.0, 0.0, 0.0);
    for (i, p) in pts.iter().enumerate() {
        let q = pts.get((i + 1) % pts.len()).copied().unwrap_or(*p);
        let w = p.x * q.y - q.x * p.y;
        a2 += w;
        cx += (p.x + q.x) * w;
        cy += (p.y + q.y) * w;
    }
    if a2 == 0.0 {
        pts.first().copied().unwrap_or(Point2::new(0.0, 0.0))
    } else {
        Point2::new(cx / (3.0 * a2), cy / (3.0 * a2))
    }
}

/// How deep a prism through a wall's ring reaches each side of the profile's tangent plane, so
/// that it covers the ring under a profile that reaches `w` across it from the
/// prism's middle. `r` is the
/// wall's radius and `r_in` the ring's inner one; the emboss is `reach` deep with its `overlap`.
/// It goes past the ring's inside, which falls `sag` from the tangent plane at `w`, and stops short
/// of the ring's far side.
fn ring_pad(r: f64, r_in: f64, w: f64, reach: f64, overlap: f64) -> f64 {
    let inside = (r_in * r_in - w * w).max(0.0).sqrt();
    let sag = r - inside;
    let far = (r + inside - overlap).max(r);
    (reach * 2.5 + 2.0 + sag).min(far)
}

/// Whether a cylindrical face is an outside wall, its material towards the axis; a bore's is away
/// from it. Read from the side the solid is on: a bore a Boolean cut keeps the cylinder's own
/// sense and turns the face.
fn is_outside(body: &Brep, face: FaceId) -> Result<bool, EmbossError> {
    wrap::cylinder_of(body, face)
        .map(|(_, _, _, outside)| outside)
        .ok_or_else(|| fail(Stage::Params, EmbossCause::NoWall))
}

/// The angles a wall face spans about the axis, from one of its arcs about the axis: the
/// angles of the arc's ends about the angle of its middle, seen from `radial`. `pay` is asked before each use is
/// read, up to that arc.
fn wall_angles(
    body: &Brep,
    face: FaceId,
    o: Point3,
    axis: Vec3,
    radial: Vec3,
    tangent: Vec3,
    pay: &mut wrap::Pay<'_>,
) -> Result<Option<(f64, f64)>, BodyqError> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let angle = |p: Point3| {
        let w = p - o;
        let w = w - axis * w.dot(axis);
        fmath::atan2(w.dot(tangent), w.dot(radial))
    };
    for u in f.uses() {
        pay(1)?;
        let Some(e) = body.edge(u.record().edge) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        if !matches!(curve, scx_curve::Curve::Circle(_)) {
            continue;
        }
        let (t0, t1) = (interval.min(), interval.max());
        let (a, b) = (curve.point(t0), curve.point(t1));
        let m = curve.point(0.5 * (t0 + t1));
        // a circle about the axis: its points are at one height
        if ((a - o).dot(axis) - (b - o).dot(axis)).abs() > 1e-9 * (1.0 + (a - o).length()) {
            continue;
        }
        let mid = angle(m);
        let wrap = |x: f64| mid + (x - mid + TAU / 2.0).rem_euclid(TAU) - TAU / 2.0;
        let (lo, hi) = (wrap(angle(a)), wrap(angle(b)));
        // a whole turn from its seam: both ends at one angle
        if (lo - hi).abs() < 1e-9 {
            return Ok(Some((mid - TAU / 2.0, mid + TAU / 2.0)));
        }
        return Ok(Some((lo.min(hi), lo.max(hi))));
    }
    Ok(None)
}

/// The heights along the axis a face reaches, read at its edges' ends and middles.
/// `pay` is asked before each use is read.
fn axial_bounds(
    body: &Brep,
    face: FaceId,
    o: Point3,
    axis: Vec3,
    pay: &mut wrap::Pay<'_>,
) -> Result<Option<(f64, f64)>, BodyqError> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let mut range: Option<(f64, f64)> = None;
    for u in f.uses() {
        pay(1)?;
        let Some(EdgeShape::Curve { curve, interval }) =
            body.edge(u.record().edge).map(scx_brep::Edge::shape)
        else {
            return Ok(None);
        };
        for k in 0..=4 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4.0;
            let h = (curve.point(t) - o).dot(axis);
            range = Some(range.map_or((h, h), |(l, u)| (l.min(h), u.max(h))));
        }
    }
    Ok(range)
}

/// The raised or sunk caps of `emboss` joined to or cut from `body`: each profile is cut out
/// of a slab over the face (the face offset by a little against `depth` and by `depth`), by
/// a prism along the sketch normal, or on a cylinder one laid on the wall; the pieces are
/// united into one tool and applied in one Boolean, then the contract.
///
/// # Errors
///
/// [`FeatureError::Op`] with an [`EmbossCause`]: parameters and the pick at
/// [`Stage::Params`]; the slab, the prisms and the Booleans at `Make`, `Boolean`;
/// [`EmbossCause::NotFitting`] for profiles that miss the face, wholly in an opening of it or past
/// its end, or are wider than a cylinder (all are checked before any is reported);
/// [`EmbossCause::Unattached`] for a part left by an opening or an end that touches the rest along a
/// line alone; [`EmbossCause::OpeningNotStraight`] for a raised one over an opening of a round wall
/// whose sides are not proved to run straight one way, and [`EmbossCause::OpeningUndecided`] where it is not
/// decided whether there is an opening. A profile cut off but attached builds, with a [`WarningKind::ProfileClipped`] each face,
/// and one whose side just meets an opening's rim with a [`WarningKind::Pinched`] there, or a
/// [`WarningKind::FeatureRemoved`] ([`Removal::Opened`]) where it meets the opening's wall along a line.
/// [`FeatureError::Contract`] when the result fails the contract.
pub fn emboss(
    body: &Brep,
    e: &Emboss<'_>,
    cx: &mut Cx<'_>,
) -> Result<Featured<NoItems>, EmbossError> {
    let params = || fail(Stage::Params, EmbossCause::Params);
    if !(e.depth.is_finite() && DEPTH.contains(&e.depth.abs()))
        || e.regions.is_empty()
        || e.regions.len() > MAX_PROFILES
    {
        return Err(params());
    }
    if !(finite(e.at) && e.at.to_vec().length() <= MAX_COORD && finite(e.plane.origin())) {
        return Err(fail(Stage::Params, EmbossCause::Frame));
    }
    let face = body
        .face(e.face)
        .ok_or_else(|| fail(Stage::Params, EmbossCause::NoFace))?;
    let zone = cx.doc.resolution().zone().mm();
    let d = e.depth.abs();
    // The slab reaches a little past the face on the side away from the depth, so the pieces
    // overlap the body rather than touch it.
    let overlap = (d * 0.2).clamp(0.1, 2.0);
    let (lo, hi) = if e.depth > 0.0 {
        (-overlap, d)
    } else {
        (-d, overlap)
    };
    let mut prisms: Vec<Brep> = Vec::new();
    let lies = if matches!(face.surface(), Surface::Cylinder(_)) {
        Lies::Curved
    } else {
        slab::lies(body, e.face, cx)?
    };
    let plane = match &lies {
        Lies::Flat(on) | Lies::Unread(on) => Some(on),
        Lies::Curved => None,
    };
    let wall: Vec<FaceId> = match face.surface() {
        Surface::Cylinder(c) => {
            let (o, a, r) = (
                c.frame().origin(),
                Vec3::from(c.frame().z()),
                c.radius().mm(),
            );
            // The prisms reach at most the radius either side of the wall.
            if d + overlap >= r {
                return Err(fail(Stage::Params, EmbossCause::DepthPastRadius));
            }
            // the wall is every face of the body on this cylinder: stored as several faces
            let tol = zone.max(1e-7);
            // with its material on the same side: a rod and a bore of one radius are two walls
            let convex = is_outside(body, e.face)?;
            let on_cylinder = |f: &scx_brep::Face<'_>| {
                wrap::cylinder_of(body, f.id()).is_some_and(|(go, ga, gr, outside)| {
                    outside == convex
                        && (gr - r).abs() <= tol
                        && ga.dot(a).abs() > 1.0 - 1e-8
                        && ((go - o) - a * (go - o).dot(a)).length() <= tol
                })
            };
            body.faces()
                .filter(|f| f.id() == e.face || on_cylinder(f))
                .map(scx_brep::Face::id)
                .collect()
        }
        _ => match &lies {
            Lies::Flat(on) => slab::flat_wall(body, e.face, on, zone, cx)?,
            Lies::Unread(_) | Lies::Curved => vec![e.face],
        },
    };
    let slab = slab::slab(body, &wall, plane, None, e.depth, cx)?;

    if let Surface::Cylinder(c) = face.surface() {
        let (o, a, r) = (
            c.frame().origin(),
            Vec3::from(c.frame().z()),
            c.radius().mm(),
        );
        let w = e.at - o;
        let radial_at = (w - a * w.dot(a))
            .normalized()
            .map(Vec3::from)
            .ok_or_else(|| fail(Stage::Params, EmbossCause::Pick))?;
        let plane = &e.plane;
        let (px, py) = (Vec3::from(plane.x()), Vec3::from(plane.y()));
        // Text reads round the wall when the sketch's x runs round it, along the axis otherwise.
        let (kx, ky) = (px.dot(a), py.dot(a));
        let along_axis = kx.abs() > ky.abs();
        let reading = if along_axis { py } else { px };
        let v = reading.cross(a).normalized().map_or(radial_at, Vec3::from);
        let radial0 = if v.dot(radial_at) >= 0.0 { v } else { -v };
        let t = a.cross(radial0);
        let tangent0 = if t.dot(reading) >= 0.0 { t } else { -t };
        let rel = plane.origin() - o;
        let (u0, z0) = (rel.dot(tangent0), rel.dot(a));
        // The ring's inner radius; `lo` and `hi` run outward from the material.
        let convex = is_outside(body, e.face)?;
        let r_in = if convex { r + lo } else { r - hi };
        // How far across the wall a profile may reach: the rod or bore, or, where the depth goes
        // towards the axis, the cap's or floor's circle.
        let widest = if convex == (e.depth > 0.0) { r } else { r_in };
        let (tx, ty) = (px.dot(tangent0), py.dot(tangent0));
        // A sketch point's angle about the axis and height along it, as the wall lays it out.
        let laid = |p: Point2| ((u0 + p.x * tx + p.y * ty) / r, z0 + p.x * kx + p.y * ky);
        let mut missed = Vec::new();
        let mut budget = cx.budget();
        for (i, reg) in e.regions.iter().enumerate() {
            let c0 = centroid(&reg.outer().sample(SAMPLES).collect::<Vec<_>>());
            let (theta, height) = laid(c0);
            let (st, ct) = fmath::sin_cos(theta);
            // The one frame the prism is made in and the fit is read in: a sketch turned on its
            // plane is laid square to the axis, so its own box says nothing of the fit.
            let placed = Placed {
                centre: c0,
                along_axis,
                sign: if along_axis { kx } else { ky }.signum(),
                foot: o + a * height,
                axis: a,
                radial: radial0 * ct + tangent0 * st,
                tangent: tangent0 * ct - radial0 * st,
                radius: r,
            };
            let (lo2, hi2) = placed.extent(reg);
            let w = hi2.x.max(-lo2.x);
            let (known, furthest) =
                footprint::known_reach(reg, &placed, zone, &mut budget, cx.stop)
                    .map_err(|e| fail(Stage::Params, unread(e, i + 1)))?;
            if known > widest + zone {
                missed.push(Missed {
                    profile: i + 1,
                    at: Some(placed.on_plane(furthest)),
                    why: Miss::Wide,
                });
                continue;
            }
            let at_c = placed.foot + placed.radial * placed.radius;
            let (x, y) = if along_axis {
                (placed.axis * placed.sign, placed.tangent)
            } else {
                (placed.tangent, placed.axis * placed.sign)
            };
            let origin = at_c - x * c0.x - y * c0.y;
            let local = Frame::new(origin, x.cross(y), x)
                .ok_or_else(|| fail(Stage::Params, EmbossCause::Frame))?;
            let pad = ring_pad(r, r_in, w, d + overlap, overlap);
            let made = scx_make::extrude(
                reg,
                &local,
                scx_make::Span::new(Length::from_mm(-pad), Length::from_mm(pad)),
                cx,
            )
            .map_err(|e| fail(Stage::Make, EmbossCause::Make(e)))?;
            prisms.push(made.body);
        }
        if !missed.is_empty() {
            return Err(fail(
                Stage::Make,
                EmbossCause::NotFitting { profiles: missed },
            ));
        }
    } else {
        let bx = slab
            .body
            .bounding_box()
            .ok_or_else(|| fail(Stage::Make, EmbossCause::Misses))?;
        let n = Vec3::from(e.plane.z());
        let (mut h0, mut h1) = (f64::INFINITY, f64::NEG_INFINITY);
        for corner in 0..8_u8 {
            let pick = |bit: u8, l: f64, u: f64| if corner & bit == 0 { l } else { u };
            let p = Point3::new(
                pick(1, bx.min().x, bx.max().x),
                pick(2, bx.min().y, bx.max().y),
                pick(4, bx.min().z, bx.max().z),
            );
            let h = (p - e.plane.origin()).dot(n);
            h0 = h0.min(h);
            h1 = h1.max(h);
        }
        let (start, end) = (h0 - d - 1.0, h1 + d + 1.0);
        for reg in e.regions {
            let made = scx_make::extrude(
                reg,
                &e.plane,
                scx_make::Span::new(Length::from_mm(start), Length::from_mm(end)),
                cx,
            )
            .map_err(|e| fail(Stage::Make, EmbossCause::Make(e)))?;
            prisms.push(made.body);
        }
    }

    // Every profile must reach the face: one that misses it would leave its letter out.
    let mut pieces = Vec::new();
    let mut missed = Vec::new();
    let mut warnings = Vec::new();
    let mut moved = under::Moved::default();
    // A prism meets a flat wall, and a cylinder's near side, once: every part of a piece is the
    // profile's.
    let once = plane.is_some() || matches!(face.surface(), Surface::Cylinder(_));
    for (i, prism) in prisms.iter().enumerate() {
        let sketch: Labels = prism.faces().map(|f| (f.id(), From::Sketch)).collect();
        let unsettled = || {
            fail(
                Stage::Boolean,
                EmbossCause::Unsettled {
                    profile: i + 1,
                    at: None,
                },
            )
        };
        // Where a profile's side just meets an opening's along a line, the letter's two thin ends are
        // joined round the opening, and the piece comes with an edge for each (PF8542): said here, as
        // the last Boolean no longer sees it.
        let mut said: Vec<Warning> = Vec::new();
        let mut cut =
            |slab: &Slab, cx: &mut Cx<'_>| -> Result<Option<(Brep, Labels)>, EmbossError> {
                let done = boolean(prism, &slab.body, BooleanOp::Intersect, cx)
                    .map_err(|e| fail(Stage::Boolean, EmbossCause::Boolean(e)))?;
                // the last cut's: on edges of its body, which the part of it kept has under the same ids
                said = opened(&done.report.warnings);
                let faces = traced(&done.changes, &sketch, &[&slab.faces]);
                let landed = clip::landed(done.body, faces, cx).map_err(|_| unsettled())?;
                said.retain(|w| landed.as_ref().is_some_and(|(b, _)| holds(b, w.entity)));
                Ok(landed)
            };
        let Some((mut piece, mut faces)) = cut(&slab, cx)? else {
            missed.push(
                clip::missed(i + 1, prism, body, &wall, zone, cx)
                    .map_err(|e| fail(Stage::Make, e))?,
            );
            continue;
        };
        // Sunk text takes the material past the wall's edge too, where the next face is not square.
        let mut more = None;
        let mut past = None;
        let mut over = None;
        if e.depth < 0.0 {
            let leaning = under::leaning(body, plane, &slab, (&piece, &faces), d, zone)
                .map_err(|e| fail(Stage::Make, EmbossCause::Fit(e)))?;
            if matches!(lies, Lies::Unread(_)) && !leaning.is_empty() {
                // The way for a curved wall would carry a rounded edge down with it, below the depth.
                return Err(fail(
                    Stage::Params,
                    EmbossCause::FlatUnread { profile: i + 1 },
                ));
            }
            if let Lies::Flat(on) = &lies {
                let falling =
                    under::falling(body, (&wall, on), &leaning, prism, (i + 1, d, zone), cx)?;
                if !falling.faces.is_empty() {
                    let slab = slab::outlined(&falling.body, (&wall, on), &falling.faces, -d, cx)?;
                    (piece, faces) = cut(&slab, cx)?.ok_or_else(unsettled)?;
                    over = Some(slab);
                }
                past = Some(falling);
            } else if !leaning.is_empty() {
                more = Some(moved.under(prism, body, &wall, d, cx)?);
            }
        }
        // The slab the piece was cut from, and the body it was made from.
        let of = match (&over, &past) {
            (Some(slab), Some(p)) => (&p.body, &slab.rims),
            _ => (body, &slab.rims),
        };
        let mut cuts: BTreeMap<FaceId, Point3> = BTreeMap::new();
        for (by, at) in clip::clips((&piece, &faces), of, zone, cx)
            .map_err(|e| fail(Stage::Boolean, unread(e, i + 1)))?
        {
            // two parts of one face of the body are one
            let by = past.as_ref().map_or(by, |p| p.of(by));
            cuts.entry(by).or_insert(at);
        }
        if e.depth > 0.0
            && let Some((&face, &at, why)) = cuts
                .iter()
                .find_map(|(by, at)| Some((by, at, slab.flared.get(by)?)))
        {
            let profile = i + 1;
            let cause = match why {
                Flare::NotStraight => EmbossCause::OpeningNotStraight { profile, face, at },
                Flare::Undecided => EmbossCause::OpeningUndecided { profile, face, at },
                Flare::Closes => EmbossCause::OpeningCloses { profile, face, at },
                Flare::Meets => EmbossCause::OpeningMeets { profile, face, at },
            };
            return Err(fail(Stage::Make, cause));
        }
        for (by, at) in cuts {
            warnings.push(Warning {
                entity: Entity::Face(by),
                kind: WarningKind::ProfileClipped {
                    profile: i + 1,
                    at: [at.x, at.y, at.z].map(Mm::new),
                },
            });
        }
        if e.depth < 0.0 {
            let mut top: BTreeSet<FaceId> = wall.iter().copied().collect();
            top.extend(past.iter().flat_map(|p| &p.faces));
            let body = past.as_ref().map_or(body, |p| &p.body);
            (piece, said) = under::on_top(piece, said, body, &top, cx)?;
        }
        if !once && piece.lumps().count() > 1 {
            return Err(fail(
                Stage::Boolean,
                EmbossCause::PatchChoice { profile: i + 1 },
            ));
        }
        pieces.push((i + 1, piece, said));
        let more = more.filter(|m| m.faces().len() > 0);
        pieces.extend(more.map(|m| (i + 1, m, Vec::new())));
    }
    if !missed.is_empty() {
        return Err(fail(
            Stage::Make,
            EmbossCause::NotFitting { profiles: missed },
        ));
    }
    // united into one tool, applied in one Boolean
    let mut tool: Option<Brep> = None;
    // what the letters' own steps said, on what each entity is in the tool so far
    let mut said: Vec<Warning> = Vec::new();
    for (_, piece, own) in &pieces {
        tool = Some(match tool {
            None => {
                said.clone_from(own);
                piece.clone()
            }
            Some(t) => {
                let done = boolean(&t, piece, BooleanOp::Union, cx)
                    .map_err(|e| fail(Stage::Boolean, EmbossCause::Boolean(e)))?;
                said = followed(&said, None, &done);
                said.extend(followed(own, Some(TOOL), &done));
                said.extend(opened(&done.report.warnings));
                done.body
            }
        });
    }
    let tool = tool.ok_or_else(|| fail(Stage::Boolean, EmbossCause::Misses))?;
    let op = if e.depth > 0.0 {
        BooleanOp::Union
    } else {
        BooleanOp::Subtract
    };
    let mut done =
        boolean(body, &tool, op, cx).map_err(|e| fail(Stage::Boolean, EmbossCause::Boolean(e)))?;
    if done.changes.is_empty() {
        return Err(fail(Stage::Boolean, EmbossCause::Misses));
    }
    if let Some(at) = clip::contact(&done) {
        let mut budget = cx.budget();
        for (profile, piece, _) in &pieces {
            if clip::holds(piece, at, &mut budget, cx)
                .map_err(|e| fail(Stage::Boolean, EmbossCause::Fit(e)))?
            {
                let profile = *profile;
                return Err(fail(
                    Stage::Boolean,
                    EmbossCause::Unattached { profile, at },
                ));
            }
        }
    }
    warnings.extend(followed(&said, Some(TOOL), &done));
    done.report
        .extend(Report::new(warnings, Vec::new(), Vec::new(), 0));
    // A profile's side that just meets an opening's rim can leave two parts of the solid with that
    // point alone between them; where they are joined elsewhere the cut has opened it (PF8475). The
    // Boolean passed over what its tool had: the tool is built here, so only `body`'s own is old.
    let done = done.say_pinched(&[body]);
    exit_since(Feature::Emboss, body, done, cx, Contacts::Refused)
}

/// The tool's place among a Boolean's two operands.
const TOOL: Operand = Operand::from_raw(1);

/// What a step's `warnings` say was opened, or left where it could not be, for the caller of the whole
/// operation. One on a face names an operand's, which is a body nobody was given: it is the whole
/// result's.
fn opened(warnings: &[Warning]) -> Vec<Warning> {
    let how = Removal::Opened;
    let kinds = [
        WarningKind::FeatureRemoved { how },
        WarningKind::LineContactKept,
    ];
    let told = warnings.iter().filter(|w| kinds.contains(&w.kind));
    told.map(|w| match w.entity {
        Entity::Face(_) => whole(w),
        _ => *w,
    })
    .collect()
}

/// `w`, on the whole body.
const fn whole(w: &Warning) -> Warning {
    Warning {
        entity: Entity::Region(RegionId::OUTSIDE),
        kind: w.kind,
    }
}

/// Whether `body` has the entity.
fn holds(body: &Brep, entity: Entity) -> bool {
    match entity {
        Entity::Edge(e) => body.edge(e).is_some(),
        Entity::Vertex(v) => body.vertex(v).is_some(),
        _ => true,
    }
}

/// `said` of an operand of `done`, its first or the one given, on what each entity became there; on the
/// whole body where nothing of it is left, so that what was said is never lost.
fn followed(said: &[Warning], from: Option<Operand>, done: &Done<NoItems>) -> Vec<Warning> {
    let on = |w: &Warning| match carried(&[*w], from, &done.changes, &done.body) {
        on if on.is_empty() => vec![whole(w)],
        on => on,
    };
    said.iter().flat_map(on).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_ring_pad_covers_the_sag_and_stops_short_of_the_far_side() {
        // 20 wide at a ring from 28 to 30: the inside falls 30 - sqrt(784 - 400) away
        let sag = 30.0 - 384.0_f64.sqrt();
        let pad = ring_pad(30.0, 28.0, 20.0, 0.7, 0.2);
        assert!((pad - (0.7 * 2.5 + 2.0 + sag)).abs() < 1e-12, "{pad}");
        // past the inner circle the sag is the whole radius, cut at the far side
        let pad = ring_pad(30.0, 28.0, 29.0, 10.0, 2.0);
        assert!((pad - 30.0).abs() < 1e-12, "{pad}");
        // a wide reach is cut at the far side
        let far = 30.0 + 684.0_f64.sqrt() - 0.2;
        let pad = ring_pad(30.0, 28.0, 10.0, 100.0, 0.2);
        assert!((pad - far).abs() < 1e-12, "{pad}");
    }
}
