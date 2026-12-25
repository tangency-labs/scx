// Written for solidcorex. Apache-2.0.
//! A feature standing inside a round's band is kept (row `PT202`, the pin's
//! `blend/fillet_executive/session/keep_features.rs`, the SolidCraft fork's WR-703).
//!
//! A boss or a cut whose footprint is an inner loop of a face a round rolls on, lying whole in
//! the strip of that face the round takes (its band), stays: the round is built as if the
//! feature were not there, a cut's walls go on down to the round, and a boss's walls are
//! continued down from its footprint to the round: along the face's normal, or, where one
//! leans, each on its own surface (row `PF6778`, below).
//!
//! **The pin's method** (`FilletSession::keep_features_in_bands`): the round's sheet is built
//! along the whole edge; each sheet face is sectioned by each feature wall (a boss's walls
//! swept down from its footprint first), the pieces bounded by one feature's creases alone go,
//! and the kept sheet is imprinted on the body, the faces it encloses deleted, and the sheet
//! and the continued walls sewn in.
//!
//! **Here**, the same solid by the Boolean, as [`crate::crease`] replaces the pin's sheet trim
//! at creases. With `B` the body, `B0` the body with the features' faces deleted (the
//! footprint loop dropped, [`scx_local::delete_faces`]: no geometry is computed) and `R0` the
//! blend of `B0`:
//!
//! - a cut is kept by `R0 \ V`, `V` the cut's void `B0 \ B` run on out of the material past its
//!   mouth ([`opened_void`]): the round trimmed at the cut's own walls. (Until row PF7372 it was
//!   `R0 ∩ B`, whose operands share the support: where the mouth came near the contact line the
//!   Boolean met two tangent curves on one surface, and refused at some places of the mouth's
//!   first vertex.)
//! - a boss is kept by `R ∪ (B ∩ C)`, with `C` the footprint swept along the face's normal
//!   from past the reaching rounds' faces to past the body: the boss and the column under its
//!   footprint, the pin's continued walls.
//!
//! The pieces of the pin (sections, piece classification, imprint, deletion and sewing) are
//! the Boolean's; none is written twice.
//!
//! **Decided before the blend** ([`ahead`]), on the pin's step 1 and the band's closed form:
//! an asked edge whose round is the same in every section (of one size; a law's is read as
//! below), either straight between two faces each a plane or a cylinder about a line along it, or a closed
//! circle on a plane square to its axis whose other face turns about that axis (a rim); on
//! each of its faces, a loop holding no asked edge whose rim edges are all concave (a boss) or
//! all convex (a cut), its faces cut off from the rest of the body by the rim; the footprint
//! lies strictly inside the band ([`crate::trace::contact`] at the edge gives the contact).
//! The band is read on its closed form, as slabs measured exactly from the footprint's curves
//! (lines, circles, ellipses, NURBS of positive weights by their control polygons): on a
//! plane, for a straight edge strictly between its ends and between the edge and the contact
//! line, for a rim strictly between the edge's circle and the contact's; on a cylinder along
//! a straight edge, between its ends and on the far side from the axis of the plane through
//! the edge and the contact ruling (the arc between them); on a cylinder or cone about a
//! rim's axis, between the heights of the edge's circle and the contact's (PF1076). A law's
//! band on a plane keeps a footprint between the edge's ends that starts, across from the
//! edge, inside the law's greatest width over the footprint's span along the edge (a bound
//! from the law's certified range there) and runs on past the contact line as it likes:
//! astride the contact line, as the pin's sections keep it whatever the size (PF1076; where
//! the band misses the footprint the Boolean's set is the blend's). A boss astride a convex
//! constant round's contact line, its near side inside the strip, is kept the same way, whole
//! on its column (row PF5551, the pin's figure at 6ead6f50ca); a cut astride it, or anything
//! astride a convex chamfer's, takes the blend as it is. Any other law's band (on a rim, on a curved support, or along an edge
//! `LawWidth` does not read) is read per footprint as the band of the round of the law's
//! greatest value over the footprint's span (along a straight edge, or of angle about a rim's
//! axis; [`widest`]: the band widens with the size), its contact read at the edge as for one
//! size, and keeps a footprint whose near side, towards the edge, lies inside it, its far side
//! running on as it likes (on a cylinder along the edge: some of it inside the arc), the
//! pin's sections keeping it whatever the size (PF1076). Where that reading is wider than the
//! law's band at the footprint, the footprint takes the Boolean's set, which is the blend's
//! where the band misses it. On a curved support only a cut is kept (the pin's sections keep a cut on any support, and the
//! Boolean here does the same). A boss stands only on a plane. One whose walls keep inside its
//! footprint's column (planes and cylinders along the normal, cones about it narrowing away
//! from the face, capped by planes square to it) is put back by that column; one leaving it
//! (widening, leaning out or overhanging) whose faces lie on its side of the support's
//! plane (`stands_above`) is put back by a column that is the footprint's below the plane and, above it, a
//! prism holding the boss's boxes, so the boss stands whole on its walls continued down from
//! the footprint, as the pin's (PF1076).
//!
//! **Cuts that touch the contact line** (row `PF7372`). A cut in a convex constant round's
//! strip whose mouth comes to the contact line within the zone, or past it by up to two, is
//! kept as one inside is ([`Band::reaching`]): the round's rail would meet the mouth in one
//! tangent point, and the trim, which joined the two there, left the hole's wall standing
//! through the round (0.0636 mm3 short for a hole r 0.5 in a shaft r 20 under a round r 2). A
//! NURBS footprint is read by its curve's own extremes, not its control polygon's, so where
//! its first vertex or its knots lie does not change the answer. The pin refuses these.
//!
//! **Sides that lean** (row `PF6778`, Brett D113). Under a convex blend with
//! [`crate::WallFoot::Stop`], a boss one of whose walls does not run along the support's normal
//! has every wall carried on below its foot on that wall's own surface, clipped to the part:
//! `R ∪ (B ∩ D)`, with `D` the boss alone (the body less `B0`) and the face it was cut off by
//! moved down past the round ([`scx_local::move_faces`]), of `B ∩ D` the piece the boss stands
//! on. A bore down to the face the boss stands on ends there: what lies below its floor stays. So
//! no crease is left at the foot, and free walls follow the rule of those that run off
//! the part (row `PF6516`). Where the walls meet each other before the round closes them
//! (a cone's apex in the cut), the boss is refused, [`KeepError::SidesDoNotClose`], and where they are
//! not proved to keep clear of each other, [`KeepError::SidesNotTold`]. The pin
//! goes on straight down here for walls leaning up to its angular tolerance, and along the
//! walls where the round's contact line runs into the foot, so its result jumps between the
//! two as the round grows; its own source calls the first a stand-in. A concave round and a
//! blend cut under the walls keep the footprint's column.
//!
//! **Curved sides** (row `PF7036`). The same holds for a ball's, a ring torus's and a net's side.
//! A net goes on over its own domain first; past the domain's end it goes on along the rows' end
//! tangents, and there *the tangents define the shape*: the drawing says nothing below a net's
//! end. A net that is proved to be a cylinder or the like goes on as that surface, unless
//! promotion is off. The carried boss meets the part less its bosses, grown above the support
//! ([`boss_and_under`], row `PF7357`), so each side is one face. Each side is proved clear of itself
//! ([`crate::side_strip`]) and of every other. A side with no such continuation (one that ends
//! above the blend, a procedural one, tangents that meet above it) is refused by name, never cut
//! under. The boss is carried `9/8` of the way the blend needs, so sides that meet between the two
//! are refused though they close below the blend, except where the depth they meet at is read in
//! closed form ([`sides_meet`]). The footprint is read by its own arcs, not by the curves they
//! are cut from, and walls that are upright each but cross along a leaning line count as leaning.
//!
//! Anything else (a boss on a curved support, or one
//! reaching below its support's plane) takes the blend as it is, which refuses a footprint in
//! the band as [`InsertError::Consumed`]; the pin refuses a boss on a curved support too
//! (`WallsNotUpright`).
//!
//! **A concave edge**: its round only adds material, so a boss in its band
//! stands through the round, `R ∪ (B ∩ C)` as above, whether its top clears the fill or the
//! fill covers it in part (ruled 12-05: one re-apply rule for every kept boss; where the fill
//! covers the boss's foot, the fill meets the boss's walls in a sharp edge, not a ball rolled
//! over the boss). A cut on a plane is never sealed by the fill: it goes straight up from its
//! mouth along the support's normal, through the fill, open to the outside, as `R0 \ (C \ B)` with `C` its footprint's
//! prism through the body and, on the fill's side, just past the fills of the rounds rolling on its support ([`Through`], row `PF2614`; the
//! pin sections those rounds' sheets by a cut's walls whatever lies past them, and no other
//! round's: a round across the air the hole opens into keeps its fill, row `PF5094`). A constant
//! round's through cut astride its contact line, its near side inside the strip, is kept the
//! same way (row `PF2660`): the walls section the sheet wherever they cross it, so the set is
//! the round less its fill over the part of the footprint short of the contact line. Both hold blind or
//! through, however the cut's walls lean below the mouth (row `PF7800`, pin #37081); where
//! they go out past the footprint, what the deletion of the cut filled is taken away as well.
//! A cut whose support is curved, or whose rim is no line of segments, is refused as
//! [`KeepError::SealedCut`], naming the cut and the asked edge: a closed cavity is not the kept
//! feature. A boss astride the contact line is kept as one inside the strip.
//!
//! **Differs from the pin.** The pin refuses a boss whose walls lean past the fillet's angular
//! tolerance (30 and 45 degrees in its tests, and a cone widening 26.6); here a boss is kept
//! at any lean, on its own sides (above). That refusal is the tolerance cap of the pin's normal test, not a limit of
//! the result. On a rim the pin keeps a hole but loses its void (its volume is the round's
//! without the hole) and refuses a boss (`RoundNotSewn`); in a concave round's band it loses
//! a boss standing through the fill. Here each is its closed form (the tests in
//! `tests/keep_features.rs`).

use std::collections::BTreeSet;

use scx_bodyq::{BodyqDefect, BodyqError};
use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, EdgeShape, Entity, FaceId, FaceSide, Origin, Origins};
use scx_check::{Finding, Undecided};
use scx_curve::Curve;
use scx_local::LocalError;
use scx_make::{MakeError, Span, extrude};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::corner::BlendOptions;
use crate::edge_reach::{Found, Framed, Piece};
use crate::flat::line_of;
use crate::insert::{blend_step, reported};
use crate::plan::{Bend, Character};
use crate::retried::Retried;
use crate::{BlendAsk, Blended, InsertError, MadeFace, Size, TraceError};

/// Why a feature kept in a band was not built.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum KeepError {
    /// The features' faces were not deleted.
    Delete(LocalError),
    /// A cut's void was not run out past its mouth.
    Mouth(LocalError),
    /// A boss's column was not made.
    Make(MakeError),
    /// A Boolean did not finish.
    Boolean(BooleanError),
    /// A boss's column reaches the face of a round that does not roll on its face (pin
    /// #22144): the column would put back what that round takes. Or a through cut's prism,
    /// from its exit to the fills it opens, reaches the fill of a round that does not roll on
    /// its support (rows PF5094, PF5607): the prism would take that fill too.
    OtherRound {
        /// That round's face, in the blend of the body without the features.
        face: FaceId,
    },
    /// A cut on a curved face, or one whose rim is not made of segments, lies whole in the band of
    /// a concave asked edge (ruled 12-05): the round's fill would seal its mouth, leaving a
    /// closed cavity.
    SealedCut {
        /// The concave asked edge whose fill covers the cut.
        edge: scx_brep::EdgeId,
        /// The cut's faces (walls and floor).
        cut: Vec<FaceId>,
    },
    /// A through cut's prism has no proved end on the fill's side (row PF5094): no round
    /// rolls on its support, a made face or its edge has no box in the support's frame, the
    /// body did not move into that frame, or the rounds stand on both sides of the support. Or a
    /// boss's foot is not placed on what is put back of it.
    Unbounded {
        /// The cut's support.
        support: FaceId,
        /// The box's or the move's failure, where one failed.
        why: Option<BodyqError>,
    },
    /// A boss's sloping sides, carried on below its foot, do not close on the blend or on the
    /// part's own faces (row PF6778): they come together first (a cone at its apex, two planes
    /// at a line), or they could not be carried on that far.
    SidesDoNotClose {
        /// The face the boss stands on.
        support: FaceId,
        /// The boss's faces at its foot.
        sides: Vec<FaceId>,
        /// The step that failed, where one did.
        why: Option<Box<LocalError>>,
    },
    /// A boss's sides are not proved to keep above the face it stands on, or, carried on below its foot,
    /// to keep clear of each
    /// other, or the piece of the part the boss stands on is not told from the others.
    SidesNotTold {
        /// The face the boss stands on.
        support: FaceId,
        /// The boss's faces at its foot.
        sides: Vec<FaceId>,
    },
    /// The trace's planes, square to the picked edge, no longer cut the band one to one at the
    /// edge's tight ends: the shape goes on, the trace does not. A rim that is one edge is traced on
    /// its balls' centre ellipse there (row PF7256), so this is a rim still in several. It names no
    /// size: the one a trace reads there is a station's, not the shape's.
    Planes {
        /// The first picked edge of the rim.
        edge: scx_brep::EdgeId,
    },
}

impl KeepError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Delete(e) | Self::Mouth(e) => e.kind(),
            Self::SidesDoNotClose { why: Some(e), .. } => e.kind(),
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::OtherRound { .. } | Self::SidesNotTold { .. } | Self::Planes { .. } => {
                ErrorKind::Unsupported
            }
            Self::SealedCut { .. } | Self::SidesDoNotClose { why: None, .. } => ErrorKind::Refused,
            Self::Unbounded { why: Some(e), .. } => e.kind(),
            Self::Unbounded { why: None, .. } => ErrorKind::Defect,
        }
    }
}

impl core::fmt::Display for KeepError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Delete(e) => write!(f, "the features' faces are not deleted: {e}"),
            Self::Mouth(e) => write!(f, "a cut's void is not run out past its mouth: {e}"),
            Self::Make(e) => write!(f, "a boss's column is not made: {e}"),
            Self::Boolean(e) => write!(f, "the Boolean does not finish: {e}"),
            Self::OtherRound { .. } => write!(
                f,
                "a boss's column or a through cut's prism reaches a round that does not roll on \
                 its face"
            ),
            Self::SealedCut { cut, .. } => write!(
                f,
                "a cut of {} faces lies under the fill of a concave round, which would seal it",
                cut.len()
            ),
            Self::Planes { .. } => write!(
                f,
                "the band is traced on planes square to the edge, which do not cut it one to one \
                 at the edge's tight ends"
            ),
            Self::Unbounded { why: Some(e), .. } => {
                write!(f, "what a kept feature reaches is not read: {e}")
            }
            Self::Unbounded { why: None, .. } => {
                write!(f, "a cut's prism has no proved end over its support")
            }
            Self::SidesDoNotClose { why: Some(e), .. } => {
                write!(
                    f,
                    "a boss's sloping sides are not carried on below its foot: {e}"
                )
            }
            Self::SidesNotTold { .. } => write!(
                f,
                "a boss's sides are not proved to keep above the \
                 face it stands on, to stay clear of each other, or to hold one piece of the part"
            ),
            Self::SidesDoNotClose { why: None, .. } => write!(
                f,
                "a boss's sloping sides, carried on below its foot, meet each other before they \
                 reach the blend"
            ),
        }
    }
}

/// A feature kept in a band.
struct Feature {
    /// The face its footprint is a loop of.
    support: FaceId,
    /// Its faces: walls, caps, a cut's floor.
    faces: Vec<FaceId>,
    /// A boss's column (`None` for a cut).
    column: Option<Column>,
    /// A cut in a concave round's band: its walls continued through the fill.
    through: Option<Through>,
}

/// A cut in a concave round's band: one that runs on through the body (a hole whose faces, from
/// its walls, reach the support again; PF2614) or a blind one, however its walls lean (PF7800).
/// It goes on straight up from its mouth through the round's fill. The kept set is `R0 \ (C \ B)`,
/// `C` the footprint's prism through the cut's exit and past the fills of the rounds rolling
/// on the support (no further, rows `PF5094`, `PF5607`): the round less its fill over the cut, the
/// pin's sheet sectioned by the cut's walls (`keep_features_in_bands` takes every inner loop
/// of a cut, its walls alone).
struct Through {
    /// The footprint's frame: origin on the support, z along its normal.
    frame: Frame,
    /// The footprint in that frame.
    segs: Vec<Segment>,
    /// Whether it ends in the body.
    blind: bool,
    /// Whether it may go out of its footprint's column, by more than the zone ([`cut_inside`]).
    undercut: bool,
}

/// A boss's column: what of the body stands in it is put back on the round.
struct Column {
    /// The footprint's frame: origin on the support, z away from the material, towards the
    /// boss.
    frame: Frame,
    /// The footprint in that frame.
    segs: Vec<Segment>,
    /// The footprint's box.
    footbox: Extent3d,
    /// The boss's faces at its foot.
    walls: Vec<FaceId>,
    /// For a boss leaving its footprint's column (widening, leaning or overhanging, wholly on
    /// the boss's side of the support's plane): the rectangle `[x0, y0, x1, y1]` in the frame
    /// that holds the boss's faces' boxes, grown by its own size each way. Above the support
    /// the column is that rectangle's prism, below it the footprint's, the pin's walls
    /// continued down from the footprint under a boss kept whole.
    over: Option<[f64; 4]>,
    /// For a boss with a side at its foot that leans to the support's normal, under a convex
    /// blend stopped on the walls: what carries its sides on (row PF6778).
    slopes: Option<Slopes>,
}

/// A boss's sides at its foot, to be carried on below it along their own surfaces.
struct Slopes {
    /// The faces at the foot.
    walls: Vec<FaceId>,
    /// The foot's edges.
    rim: Vec<scx_brep::EdgeId>,
    /// The depth below the foot at which the sides come together, where that is read: a cone's
    /// apex, a sphere's lowest point, the end of a foot edge between two straight ones.
    meet: Option<f64>,
}

/// The features `asks` keep on `body` (module docs), decided before the blend.
pub(crate) struct Kept {
    features: Vec<Feature>,
}

/// [`Kept`] for `asks` on `body`, `None` where no feature lies whole in a band of an asked
/// edge this module reads (module docs). Only an asked edge with a candidate loop on a face
/// reads its contact. Owes [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry) where a
/// contact read took a refusal as none ([`crate::trace::contact`], RD11), whatever the answer.
///
/// # Errors
///
/// A spent budget and a stop, from reading a contact or an edge.
pub(crate) fn ahead(
    body: &Brep,
    asks: &[BlendAsk],
    wall_foot: crate::WallFoot,
    cx: &Cx<'_>,
) -> Result<Retried<Option<Kept>>, InsertError> {
    let mut retried = None;
    let asked: BTreeSet<_> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let zone = body.resolution().zone().mm();
    let mut features: Vec<Feature> = Vec::new();
    let mut taken: BTreeSet<FaceId> = BTreeSet::new();
    let mut budget = cx.budget();
    for ask in asks {
        for &edge in &ask.edges {
            let Some(e) = body.edge(edge) else { continue };
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let fins: Vec<_> = e.fins().collect();
            let &[fa, fb] = fins.as_slice() else { continue };
            if fa.face == fb.face {
                continue;
            }
            let plane = |f: FaceId| {
                body.face(f).and_then(|f| match f.surface() {
                    Surface::Plane(p) => Some(*p.frame()),
                    _ => None,
                })
            };
            let Some(along) = Along::of(body, e.ends(), curve, *interval, [fa.face, fb.face])
            else {
                continue;
            };
            // the cheap test first: a loop on a face of the edge that holds no asked edge
            let candidates = |f: FaceId| {
                body.face(f).is_some_and(|face| {
                    face.loops()
                        .any(|l| l.uses().all(|u| !asked.contains(&u.edge().id())))
                })
            };
            if !candidates(fa.face) && !candidates(fb.face) {
                continue;
            }
            let size = ask.size.scale().mm();
            // a concave round only adds material: a boss in its band stands through it, and a
            // cut under it is refused as sealed (module docs)
            let Character::Sharp(bend) =
                crate::plan::character(body, edge, size, &mut budget, cx.stop)
                    .map_err(InsertError::Plan)?
            else {
                continue;
            };
            // a concave edge reads its contact only with a loop on a face of the edge whose
            // first rim edge is sharp (a boss's or a cut's)
            if bend == Bend::Concave {
                let mut sharp_loop = false;
                for f in [fa.face, fb.face] {
                    let Some(face) = body.face(f) else { continue };
                    for l in face.loops() {
                        if sharp_loop || l.uses().any(|u| asked.contains(&u.edge().id())) {
                            continue;
                        }
                        let Some(first) = l.uses().next() else {
                            continue;
                        };
                        sharp_loop = matches!(
                            crate::plan::character(
                                body,
                                first.edge().id(),
                                size,
                                &mut budget,
                                cx.stop,
                            )
                            .map_err(InsertError::Plan)?,
                            Character::Sharp(_)
                        );
                    }
                }
                if !sharp_loop {
                    continue;
                }
            }
            // a round of one size has one section all along, so its contact is read where no
            // loop of either face seems to reach ([`clear_station`]): a foot in a hole or on its rim is no foot (row
            // `PF7469`: a hole touching the contact line beside the edge's middle). A law's is
            // read at the middle, whose value `LawWidth` measures from
            let station = match ask.size {
                Size::Law(_) => None,
                _ => clear_station(body, [fa.face, fb.face], &asked, along, curve, *interval),
            };
            let mut read = Retried {
                value: None,
                retried: None,
            };
            let owed = crate::trace::contacts_at(
                body,
                edge,
                &ask.size,
                ask.section,
                cx.doc.resolution().approx(),
                &[station],
                &mut budget,
                cx.stop,
                |at| {
                    match at {
                        crate::trace::At::Contact(c) => read.value = Some(*c),
                        crate::trace::At::None => {}
                        crate::trace::At::Unsolved => {
                            read.retried = Some(scx_num::cert::Owed::PinRetry);
                        }
                    }
                    false
                },
            )
            .map(|owed| retried = retried.or(owed));
            let read = owed.map(|()| read);
            let contact = match read {
                Ok(read) => {
                    retried = retried.or(read.retried);
                    let Some(c) = read.value else {
                        continue;
                    };
                    c
                }
                Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(_) => return Err(InsertError::Stopped),
            };
            let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
            // a law's band narrows and widens with it. On a plane along a straight
            // `Curve::Line` edge (whose parameter runs with the length along it) its greatest
            // width over the footprint is read from the law's certified range and the wedge
            // (`LawWidth`); any other law's band is read per footprint, as the band of the
            // law's greatest value over the footprint's span (`widest`)
            let law = match &ask.size {
                Size::Law(l) => Some(l),
                _ => None,
            };
            let strip = match (law, along) {
                (Some(l), Along::Line(dir)) => {
                    LawWidth::of(l, edge, e.ends(), curve, *interval, dir, &contact, a)
                }
                _ => None,
            };
            for (k, &support) in contact.faces.iter().enumerate() {
                let Some(&foot) = contact.station.feet().get(k) else {
                    continue;
                };
                let Some(face) = body.face(support) else {
                    continue;
                };
                let normal = plane(support).map(|f| Vec3::from(f.z()));
                // the band on a plane, or on a curved support the round runs along (module
                // docs); none on any other support. A law's is read per footprint below,
                // unless it is a strip `LawWidth` reads.
                let surface = face.surface();
                let band = match (along, normal, strip.clone()) {
                    (Along::Line(dir), Some(_), Some(w)) => {
                        Some(Band::strip(a, b, dir, foot, Across::Law(w)))
                    }
                    _ if law.is_some() => {
                        if band_of(along, normal.is_some(), surface, (a, b), foot, zone, true)
                            .is_none()
                        {
                            continue;
                        }
                        None
                    }
                    _ => {
                        let Some(band) =
                            band_of(along, normal.is_some(), surface, (a, b), foot, zone, false)
                        else {
                            continue;
                        };
                        Some(band)
                    }
                };
                for l in face.loops() {
                    if l.uses().any(|u| asked.contains(&u.edge().id())) {
                        continue;
                    }
                    budget.charge(1)?;
                    // a law's band over this footprint: the band of a constant round of the
                    // law's greatest value over the footprint's span, read on its near side
                    let widened;
                    let band = match (&band, law) {
                        (Some(band), _) => band,
                        (None, Some(edge_law)) => {
                            let Some(size) = loop_box(l).and_then(|footbox| {
                                widest(edge_law, edge, e.ends(), curve, *interval, a, footbox)
                            }) else {
                                continue;
                            };
                            let read = crate::trace::contact(
                                body,
                                edge,
                                &size,
                                ask.section,
                                cx.doc.resolution().approx(),
                                &mut budget,
                                cx.stop,
                            );
                            let wide = match read {
                                Ok(read) => {
                                    retried = retried.or(read.retried);
                                    let Some(c) = read.value else {
                                        continue;
                                    };
                                    c
                                }
                                Err(TraceError::Exhausted(x)) => {
                                    return Err(InsertError::Exhausted(x));
                                }
                                Err(_) => return Err(InsertError::Stopped),
                            };
                            let feet = wide.station.feet();
                            let Some(&foot) = wide
                                .faces
                                .iter()
                                .position(|&f| f == support)
                                .and_then(|i| feet.get(i))
                            else {
                                continue;
                            };
                            let Some(b) =
                                band_of(along, normal.is_some(), surface, (a, b), foot, zone, true)
                            else {
                                continue;
                            };
                            widened = b;
                            &widened
                        }
                        (None, None) => continue,
                    };
                    let rim: Vec<_> = l.uses().map(|u| u.edge().id()).collect();
                    let concave = bend == Bend::Concave;
                    // a constant round's strip also reads a footprint astride its contact line,
                    // its near side inside: a convex round keeps a boss as a law's band does
                    // (whole on its footprint's column: row PF5551, the pin's figure); a concave one only as a through
                    // cut (PF2660). Under [`crate::WallFoot::Stop`] every convex blend keeps it
                    // the same way, chamfers of every kind too (row PF5612, Brett D69: one
                    // behaviour for every blend kind); under [`crate::WallFoot::CutUnder`] a
                    // convex blend takes it (the chamfer's ruling d7, as the pin's chamfer),
                    // cutting under the boss's foot
                    let stops = wall_foot == crate::WallFoot::Stop;
                    let astride_band = match (along, normal) {
                        (Along::Line(dir), Some(_)) if law.is_none() && (concave || stops) => {
                            Some(Band::strip(a, b, dir, foot, Across::Near(false)))
                        }
                        _ => None,
                    };
                    let whole = in_band(l, band, zone, &mut budget, cx)?;
                    // a constant round's band also takes a footprint that comes to its contact
                    // line, for a cut (row PF7372, module docs)
                    // perf: PF7372: one more reading of a footprint that is not whole in the
                    // band of a convex constant round
                    let touch_band = match law {
                        None if !whole && !concave => band.reaching(foot, zone),
                        _ => None,
                    };
                    let touches = match &touch_band {
                        Some(near) => in_band(l, near, zone, &mut budget, cx)?,
                        None => false,
                    };
                    let astride = !whole
                        && !touches
                        && match &astride_band {
                            Some(wide) => in_band(l, wide, zone, &mut budget, cx)?,
                            None => false,
                        };
                    let Some(footbox) = loop_box(l).filter(|_| whole || touches || astride) else {
                        continue;
                    };
                    let planar = match normal {
                        Some(normal) => {
                            let (at, x_dir) = band.frame_at();
                            let Some(frame) = Frame::new(at, normal, x_dir) else {
                                continue;
                            };
                            Some((normal, frame, footprint(l, &frame, normal, zone)))
                        }
                        None => None,
                    };
                    let foot = (planar, footbox);
                    let Some(feature) = feature(
                        body,
                        support,
                        &rim,
                        &asked,
                        foot,
                        (size, concave, stops && !concave),
                        &mut budget,
                        cx,
                    )?
                    else {
                        continue;
                    };
                    // astride a convex round a cut takes the blend as it is (the same body
                    // either way), and so does what neither a column nor a prism keeps
                    let kept = feature.column.is_some() || (concave && feature.through.is_some());
                    if astride && !kept {
                        continue;
                    }
                    // a boss at the contact line is read as one astride it: under
                    // [`crate::WallFoot::Stop`] by a straight round alone, else as it is
                    if touches && feature.column.is_some() && astride_band.is_none() {
                        continue;
                    }
                    if concave && feature.column.is_none() && feature.through.is_none() {
                        return Err(InsertError::Kept {
                            face: support,
                            cause: KeepError::SealedCut {
                                edge,
                                cut: feature.faces,
                            },
                        });
                    }
                    if feature.faces.iter().any(|f| taken.contains(f)) {
                        continue;
                    }
                    taken.extend(feature.faces.iter().copied());
                    features.push(feature);
                }
            }
        }
    }
    Ok(Retried {
        value: (!features.is_empty()).then_some(Kept { features }),
        retried,
    })
}

/// The stations [`clear_station`] looks at: every 32nd of the edge.
const STATIONS: u32 = 32;

/// A parameter of the edge `curve` over `interval`, running `along`, whose section meets no loop
/// of `faces` but those that hold an asked edge: the middle where it is clear, else the clear one
/// nearest it among the edge's [`STATIONS`] parts, 1/32 and 31/32 the last. `None`, the middle,
/// where none is.
///
/// A hint of where to read the contact, not a proof that the section is clear: a loop is read by
/// its box, one without a box is passed over, and the signs are plain floats without a margin.
/// The feature is judged over its own footprint, wherever the contact was read.
fn clear_station(
    body: &Brep,
    faces: [FaceId; 2],
    asked: &BTreeSet<scx_brep::EdgeId>,
    along: Along,
    curve: &Curve,
    interval: Extent1d,
) -> Option<f64> {
    let boxes: Vec<Extent3d> = faces
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(scx_brep::Face::loops)
        .filter(|l| l.uses().all(|u| !asked.contains(&u.edge().id())))
        .filter_map(loop_box)
        .collect();
    // the section's plane at `p`, by its normal: across a line, or through a rim's axis, where
    // it is the half on `p`'s side
    let clear = |t: f64| {
        let p = curve.point(t);
        boxes.iter().all(|b| {
            let (normal, out) = match along {
                Along::Line(dir) => (dir, None),
                Along::Ring { centre, axis } => {
                    (axis.cross(p - centre), Some((centre, p - centre)))
                }
            };
            let at = corners(*b).map(|c| (c - p).dot(normal));
            at.iter().all(|h| *h > 0.0)
                || at.iter().all(|h| *h < 0.0)
                || out.is_some_and(|(centre, out)| {
                    corners(*b).iter().all(|c| (*c - centre).dot(out) < 0.0)
                })
        })
    };
    let mid = STATIONS / 2;
    (0..mid)
        .flat_map(|k| [mid - k, mid + k])
        .map(|k| {
            let w = f64::from(k) / f64::from(STATIONS);
            interval.min() + (interval.max() - interval.min()) * w
        })
        .find(|&t| clear(t))
}

/// How an asked edge runs, where this module reads its band ([`ahead`]).
#[derive(Clone, Copy)]
enum Along {
    /// A straight edge between two faces each a plane or a cylinder about a line along the
    /// edge (the round is the same in every section): its direction.
    Line(Vec3),
    /// A closed circle on a plane square to its axis, its other face turning about that axis
    /// (a rim): the round is the same in every section, so its contact on the plane is a
    /// circle about the axis.
    Ring {
        /// The circle's centre.
        centre: Point3,
        /// Its axis.
        axis: Vec3,
    },
}

impl Along {
    /// How the edge of `ends` along `curve` over `interval`, between `faces`, runs; `None`
    /// for any other edge.
    fn of(
        body: &Brep,
        ends: [scx_brep::VertexId; 2],
        curve: &Curve,
        interval: Extent1d,
        faces: [FaceId; 2],
    ) -> Option<Self> {
        let zone = body.resolution().zone().mm();
        let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
        let [sa, sb] = faces.map(surface);
        let (sa, sb) = (sa?, sb?);
        if let Some((_, dir)) = line_of(curve, interval, 1e-3 * zone) {
            // a plane, or a cylinder about a line along the edge: the same in every section
            let length = (curve.point(interval.max()) - curve.point(interval.min())).length();
            let tilt = zone / length.max(zone);
            let along = |s: &Surface| match s {
                Surface::Plane(_) => true,
                Surface::Cylinder(c) => Vec3::from(c.frame().z()).cross(dir).length() <= tilt,
                _ => false,
            };
            return (along(sa) && along(sb)).then_some(Self::Line(dir));
        }
        let Curve::Circle(c) = curve else {
            return None;
        };
        if ends[0] != ends[1] {
            return None;
        }
        let (centre, z) = (c.frame().origin(), c.frame().z());
        let axis = Vec3::from(z);
        let radius = c.radius().mm();
        // a plane square to the axis on one side, a surface about the axis on the other
        let square = |s: &Surface| match s {
            Surface::Plane(p) => Vec3::from(p.frame().z()).cross(axis).length() <= zone / radius,
            _ => false,
        };
        let about = |s: &Surface| {
            scx_surface::turns_about(s, centre, z, Length::from_mm(zone), Length::from_mm(radius))
        };
        ((square(sa) && about(sb)) || (square(sb) && about(sa)))
            .then_some(Self::Ring { centre, axis })
    }
}

/// The band on a support (a plane where `plane`, else `surface`) of a round running `along`
/// the edge `a`..`b` with its contact there at `foot` (module docs): a strip or a ring on a
/// plane, an arc on a cylinder along a straight edge, a slab on a cylinder or cone about a
/// rim's axis; `None` on any other support. A law's band (`near`, at its greatest value over
/// a footprint, [`widest`]) is read on its near side ([`Across`]).
fn band_of(
    along: Along,
    plane: bool,
    surface: &Surface,
    (a, b): (Point3, Point3),
    foot: Point3,
    zone: f64,
    near: bool,
) -> Option<Band> {
    match (along, plane, surface) {
        (Along::Line(dir), true, _) => {
            let across = if near {
                Across::Near(false)
            } else {
                Across::Whole
            };
            Some(Band::strip(a, b, dir, foot, across))
        }
        (Along::Ring { centre, axis }, true, _) => Some(Band::ring(centre, axis, a, foot, near)),
        (Along::Line(dir), false, Surface::Cylinder(c)) => {
            Band::arc(a, b, dir, foot, c.frame().origin(), zone, near)
        }
        (Along::Ring { centre, axis }, false, Surface::Cylinder(_) | Surface::Cone(_)) => {
            Some(Band::slab(centre, axis, a, foot, near))
        }
        _ => None,
    }
}

/// The box of loop `l`'s edges; `None` where an edge has none.
fn loop_box(l: scx_brep::Loop<'_>) -> Option<Extent3d> {
    let mut boxed = scx_num::extent3d::Hull3d::EMPTY;
    for u in l.uses() {
        boxed.add_extent(u.edge().bounding_box()?);
    }
    boxed.finish()
}

/// The constant size of the law `l`'s greatest value (a bound from its certified range) over
/// the span of the edge `edge` (of `ends`, along `curve` over `interval`, from `a`) a
/// footprint of box `footbox` lies along: on a [`Curve::Line`] the box's span along it, on a
/// [`Curve::Circle`] the box's span of angle about its axis (the box seen along the axis is
/// the hull of its corners, so its corners' angles bound it, where they span less than a half
/// turn); else, or past a half turn, the whole edge. The band of that size is as wide as the
/// law's anywhere over the footprint (its width grows with the size). `None` for a law not
/// on the edge or a range not read.
fn widest(
    l: &crate::EdgeLaw,
    edge: scx_brep::EdgeId,
    ends: [scx_brep::VertexId; 2],
    curve: &Curve,
    interval: Extent1d,
    a: Point3,
    footbox: Extent3d,
) -> Option<Size> {
    let (ta, tb) = (interval.min(), interval.max());
    let law = l.on(edge, curve, [ta, tb], ends).ok()?;
    let whole = vec![[ta, tb]];
    let spans = match curve {
        Curve::Line(_) => {
            let d = curve.point(tb) - a;
            let length = d.length();
            if length.is_nan() || length <= 0.0 {
                whole
            } else {
                let dir = d / length;
                let (lo, hi) = corners(footbox)
                    .into_iter()
                    .map(|c| ((c - a).dot(dir) / length).clamp(0.0, 1.0))
                    .fold((1.0_f64, 0.0_f64), |(lo, hi), s| (lo.min(s), hi.max(s)));
                vec![[ta + lo * (tb - ta), ta + hi.max(lo) * (tb - ta)]]
            }
        }
        Curve::Circle(c) => {
            let f = c.frame();
            let (o, x, y): (Point3, Vec3, Vec3) = (f.origin(), f.x().into(), f.y().into());
            let sign = c.sense().sign();
            let mut angles = Vec::with_capacity(8);
            for p in corners(footbox) {
                let w = p - o;
                let (u, v) = (w.dot(x), sign * w.dot(y));
                if fmath::hypot(u, v) <= 0.0 {
                    angles.clear();
                    break;
                }
                angles.push(fmath::atan2(v, u));
            }
            angles.sort_by(f64::total_cmp);
            // the least arc holding every angle: the circle less its widest gap
            let turn = 2.0 * core::f64::consts::PI;
            let gap = |i: usize| match (angles.get(i), angles.get(i + 1)) {
                (Some(p), Some(q)) => q - p,
                (Some(p), None) => angles.first().map_or(turn, |q| q + turn - p),
                _ => 0.0,
            };
            let widest_gap = (0..angles.len()).max_by(|&i, &j| gap(i).total_cmp(&gap(j)));
            match widest_gap {
                Some(i) if turn - gap(i) < 0.5 * turn => {
                    let start = angles.get((i + 1) % angles.len()).copied().unwrap_or(0.0);
                    let len = turn - gap(i);
                    // into the edge's parameter, a turn from `ta`
                    let t0 = ta + (start - ta).rem_euclid(turn);
                    let mut out = vec![[t0, (t0 + len).min(tb)]];
                    if t0 + len > tb {
                        out.push([ta, ta + (t0 + len - tb)]);
                    }
                    out
                }
                _ => whole,
            }
        }
        _ => whole,
    };
    let mut most = f64::NEG_INFINITY;
    for [t0, t1] in spans {
        let r = law.range(t0, t1.max(t0))?;
        most = most.max(r.lo).max(r.hi);
    }
    if !(most.is_finite() && most > 0.0) {
        return None;
    }
    let size = Length::from_mm(most);
    Some(match l.measure() {
        scx_surface::blend::Measure::Radius => Size::Radius(size),
        scx_surface::blend::Measure::ChordWidth => Size::ChordWidth(size),
    })
}

/// The part of a support a round takes (its band). The round is the same in every section
/// ([`Along`]), so its band runs between the asked edge and the line of the ball's contact,
/// both the section's points carried along the edge or turned about the axis.
enum Band {
    /// An intersection of slabs, each the points whose distance from `at` along a unit
    /// direction lies in a span: a straight round's on a plane (along the edge between its
    /// ends, and across from the edge to the contact line), a straight round's on a cylinder
    /// about a line along the edge (along the edge between its ends, and on the far side from
    /// the axis of the plane through the edge and the contact line: on the cylinder that is
    /// the arc between them, short of a half turn), and a rim round's on a cylinder or cone
    /// about the rim's axis (along the axis between the rim's circle and the contact's).
    Slabs {
        /// The point the slabs are measured from, on the support.
        at: Point3,
        /// A direction in the support at `at`, the x of a planar footprint's frame.
        x: Vec3,
        /// Each slab's unit direction and span.
        slabs: Vec<(Vec3, [f64; 2])>,
        /// How the last slab (across from the edge) is read.
        across: Across,
    },
    /// A rim round's on its plane: the ring between the edge's circle and the circle of the
    /// ball's contact.
    Ring {
        /// The circles' centre.
        centre: Point3,
        /// Their axis.
        axis: Vec3,
        /// A direction square to the axis.
        x: Vec3,
        /// The ring's inner and outer radius.
        radii: [f64; 2],
        /// For a law's band, read on its near side: whether the edge's circle is the outer
        /// one (`None`: the footprint lies whole in the ring).
        near: Option<bool>,
    },
}

/// How a band's last slab, the one across from the edge, keeps a footprint ([`Band::holds`]).
#[derive(Clone)]
enum Across {
    /// Whole inside, by more than the zone each side.
    Whole,
    /// A law's strip: across from the edge the footprint starts inside the law's greatest
    /// width over its span along the edge, and runs on as it likes.
    Law(LawWidth),
    /// A law's band at its greatest value over the footprint ([`widest`]): the footprint's
    /// near side, the one towards the edge (at the slab's high end where `true`), lies inside
    /// by more than the zone; its far side runs on as it likes (astride, as [`Self::Law`]).
    Near(bool),
    /// A law's arc on a cylinder at its greatest value over the footprint: some of the
    /// footprint lies past the plane through the edge and the contact ruling, inside the arc
    /// (on the support the arc is the set of points past that plane, so its near side then
    /// does too).
    Cap,
}

/// A law's band width along a straight edge between planes: the setback at the wedge is the
/// law's value times `per` ([`crate::size::law_at_wedge`]: a radius over `tan(a / 2)`, a chord
/// width over `2 sin(a / 2)`), and the edge parameter is `t0 + s dt` at `s` along the band.
#[derive(Debug, Clone)]
pub(crate) struct LawWidth {
    law: scx_surface::blend::Law,
    t0: f64,
    dt: f64,
    per: f64,
}

impl LawWidth {
    /// The width of the law `l` asked on `edge` (of `ends`, along `curve` over `interval` in
    /// direction `dir` from `a`), at the wedge between the feet of `contact`; `None` for an
    /// edge that is not a [`Curve::Line`], a law not on it, or a wedge or value that gives no
    /// setback.
    #[allow(clippy::too_many_arguments)]
    fn of(
        l: &crate::EdgeLaw,
        edge: scx_brep::EdgeId,
        ends: [scx_brep::VertexId; 2],
        curve: &Curve,
        interval: Extent1d,
        dir: Vec3,
        contact: &crate::trace::Contact,
        a: Point3,
    ) -> Option<Self> {
        let into = |foot: Point3| {
            let w = foot - a;
            let across = w - dir * w.dot(dir);
            let n = across.length();
            (n > 0.0).then(|| across / n)
        };
        let feet = contact.station.feet();
        let (b0, b1) = (into(*feet.first()?)?, into(*feet.get(1)?)?);
        let wedge = fmath::acos(b0.dot(b1).clamp(-1.0, 1.0));
        // the band runs from `a` along `dir`
        let length = (curve.point(interval.max()) - a).dot(dir);
        if length.is_nan() || length <= 0.0 {
            return None;
        }
        Self::at_wedge(l, edge, ends, curve, interval, a, wedge)
    }

    /// [`Self::of`] across a wedge of angle `wedge` (radians) the caller has read (the wall's
    /// foot judgement, [`crate::insert`]'s `WallBand`, row PF5612).
    pub(crate) fn at_wedge(
        l: &crate::EdgeLaw,
        edge: scx_brep::EdgeId,
        ends: [scx_brep::VertexId; 2],
        curve: &Curve,
        interval: Extent1d,
        a: Point3,
        wedge: f64,
    ) -> Option<Self> {
        let Curve::Line(_) = curve else {
            return None;
        };
        let (ta, tb) = (interval.min(), interval.max());
        let law = l.on(edge, curve, [ta, tb], ends).ok()?;
        let length = (curve.point(tb) - a).length();
        if length.is_nan() || length <= 0.0 {
            return None;
        }
        // the setback is linear in the law's value: read it where the law is at its middle
        let tm = 0.5 * (ta + tb);
        let at = crate::size::law_at_wedge(&law, edge, tm, wedge).ok()?;
        let per = at.setbacks[0] / law.at(tm);
        per.is_finite().then_some(Self {
            law,
            t0: ta,
            dt: (tb - ta) / length,
            per,
        })
    }

    /// The greatest width over `along` (band measures), a bound from the law's certified
    /// range there; `None` where the range is not read.
    pub(crate) fn greatest(&self, along: [f64; 2]) -> Option<f64> {
        let [t0, t1] = along.map(|s| self.t0 + s * self.dt);
        let range = self.law.range(t0.min(t1), t0.max(t1))?;
        Some((range.lo * self.per).max(range.hi * self.per))
    }
}

/// What a footprint reaches, in its band's measures: for slabs, its span along each slab's
/// direction; for a ring, its least and greatest distance from the axis.
struct Reach(Vec<[f64; 2]>);

impl Reach {
    const NONE: [f64; 2] = [f64::INFINITY, f64::NEG_INFINITY];

    fn of(band: &Band) -> Self {
        match band {
            Band::Slabs { slabs, .. } => Self(vec![Self::NONE; slabs.len()]),
            Band::Ring { .. } => Self(vec![Self::NONE]),
        }
    }
}

/// `span` grown to hold `lo..hi`.
fn grow(span: &mut [f64; 2], lo: f64, hi: f64) {
    *span = [span[0].min(lo), span[1].max(hi)];
}

impl Band {
    /// A straight round's band on a plane: from the edge `a`..`b` along `dir` to the contact
    /// line through `foot`, its far slab read as `across` says (a law's band narrows and
    /// widens along the edge).
    fn strip(a: Point3, b: Point3, dir: Vec3, foot: Point3, across: Across) -> Self {
        let w = foot - a;
        let off = w - dir * w.dot(dir);
        let width = off.length();
        let into = if width > 0.0 { off / width } else { off };
        let (s, t) = (0.0_f64, (b - a).dot(dir));
        Self::Slabs {
            at: a,
            x: dir,
            slabs: vec![(dir, [s.min(t), s.max(t)]), (into, [0.0, width])],
            across,
        }
    }

    /// A straight round's band on a cylinder about the line through `origin` along `dir`
    /// (the edge's): from the edge `a`..`b` to the contact ruling through `foot`, the arc
    /// between them being on the far side from the axis of the plane through both rulings.
    /// `None` where that plane holds the axis or lies within `zone` of it at the rulings (a
    /// half turn or more, or no width). A law's (`near`) is read as [`Across::Cap`].
    #[allow(clippy::too_many_arguments)]
    fn arc(
        a: Point3,
        b: Point3,
        dir: Vec3,
        foot: Point3,
        origin: Point3,
        zone: f64,
        near: bool,
    ) -> Option<Self> {
        let edge = a + dir * (foot - a).dot(dir);
        let chord = foot - edge;
        let n = dir.cross(chord);
        let len = n.length();
        if len <= zone {
            return None;
        }
        let n = n / len;
        let w = edge - origin;
        let axis_foot = origin + dir * w.dot(dir);
        // the axis lies on the near side; at the plane it is a half turn
        let side = (axis_foot - edge).dot(n);
        if side.abs() <= zone {
            return None;
        }
        let n = if side > 0.0 { -n } else { n };
        let (s, t) = ((a - edge).dot(dir), (b - edge).dot(dir));
        Some(Self::Slabs {
            at: edge,
            x: dir,
            slabs: vec![(dir, [s.min(t), s.max(t)]), (n, [0.0, f64::INFINITY])],
            across: if near { Across::Cap } else { Across::Whole },
        })
    }

    /// A rim round's band on a cylinder or cone about `axis` through `centre`: between the
    /// heights along the axis of the edge's point `on` and of the contact `foot`. A law's
    /// (`near`) is read on its near side, the edge's height.
    fn slab(centre: Point3, axis: Vec3, on: Point3, foot: Point3, near: bool) -> Self {
        let (h, k) = ((on - centre).dot(axis), (foot - centre).dot(axis));
        Self::Slabs {
            at: centre,
            x: axis,
            slabs: vec![(axis, [h.min(k), h.max(k)])],
            across: if near {
                Across::Near(h >= k)
            } else {
                Across::Whole
            },
        }
    }

    /// The ring about `axis` through `centre`, between the circle through `on` and the one
    /// through `foot`. A law's (`near`) is read on its near side, the edge's circle.
    fn ring(centre: Point3, axis: Vec3, on: Point3, foot: Point3, near: bool) -> Self {
        let off = |p: Point3| {
            let w = p - centre;
            w - axis * w.dot(axis)
        };
        let (edge, contact) = (off(on), off(foot).length());
        let r = edge.length();
        let x = if r > 0.0 { edge / r } else { edge };
        Self::Ring {
            centre,
            axis,
            x,
            radii: [r.min(contact), r.max(contact)],
            near: near.then_some(r >= contact),
        }
    }

    /// This band with its contact line moved out by three times the `zone`, so that
    /// [`Self::holds`] takes a footprint reaching to twice the zone past the contact line, whose
    /// foot is `foot`: one the insert reads as touching it (row PF7372; two curves that overlap
    /// by up to twice the reach are within it of a line between them, one meeting and not two). `None` for a law's band and
    /// for one on a cylinder along the edge, whose slab does not tell the contact ruling from
    /// the edge.
    fn reaching(&self, foot: Point3, zone: f64) -> Option<Self> {
        let out = |[lo, hi]: [f64; 2], at: f64| {
            if (at - lo).abs() < (at - hi).abs() {
                [lo - 3.0 * zone, hi]
            } else {
                [lo, hi + 3.0 * zone]
            }
        };
        match self {
            Self::Slabs {
                at,
                x,
                slabs,
                across: Across::Whole,
            } => {
                let mut slabs = slabs.clone();
                let (u, span) = slabs.last_mut()?;
                if !span[1].is_finite() {
                    return None;
                }
                *span = out(*span, (foot - *at).dot(*u));
                Some(Self::Slabs {
                    at: *at,
                    x: *x,
                    slabs,
                    across: Across::Whole,
                })
            }
            &Self::Ring {
                centre,
                axis,
                x,
                radii,
                near: None,
            } => {
                let w = foot - centre;
                let r = (w - axis * w.dot(axis)).length();
                Some(Self::Ring {
                    centre,
                    axis,
                    x,
                    radii: out(radii, r),
                    near: None,
                })
            }
            _ => None,
        }
    }

    /// A point of the support where the footprint's frame stands, and that frame's x.
    fn frame_at(&self) -> (Point3, Vec3) {
        match *self {
            Self::Slabs { at, x, .. } => (at, x),
            Self::Ring { centre, x, .. } => (centre, x),
        }
    }

    /// `reach` grown by the segment `p`..`q`.
    fn line(&self, p: Point3, q: Point3, reach: &mut Reach) {
        match self {
            Self::Slabs { at, slabs, .. } => {
                for v in [p, q] {
                    for ((u, _), span) in slabs.iter().zip(reach.0.iter_mut()) {
                        let s = (v - *at).dot(*u);
                        grow(span, s, s);
                    }
                }
            }
            &Self::Ring { centre, axis, .. } => {
                let off = |v: Point3| {
                    let w = v - centre;
                    w - axis * w.dot(axis)
                };
                let (a, b) = (off(p), off(q));
                let d = b - a;
                let len2 = d.dot(d);
                let t = if len2 > 0.0 {
                    (-a.dot(d) / len2).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let near = (a + d * t).length();
                if let Some(span) = reach.0.first_mut() {
                    grow(span, near, a.length().max(b.length()));
                }
            }
        }
    }

    /// `reach` grown by the circle of radius `r` about `c` square to the unit `n`: along a
    /// unit direction `u` it spans `c·u ± r sqrt(1 - (n·u)²)` exactly; about a rim's axis (a
    /// circle in the ring's plane) it lies within `r` of its centre.
    fn disc(&self, c: Point3, n: Vec3, r: f64, reach: &mut Reach) {
        match self {
            Self::Slabs { at, slabs, .. } => {
                for ((u, _), span) in slabs.iter().zip(reach.0.iter_mut()) {
                    let s = (c - *at).dot(*u);
                    let nu = n.dot(*u);
                    let h = r * (1.0 - nu * nu).max(0.0).sqrt();
                    grow(span, s - h, s + h);
                }
            }
            &Self::Ring { centre, axis, .. } => {
                let w = c - centre;
                let d = (w - axis * w.dot(axis)).length();
                if let Some(span) = reach.0.first_mut() {
                    grow(span, (d - r).max(0.0), d + r);
                }
            }
        }
    }

    /// `reach` grown by the whole ellipse `c + a cos φ x + b sin φ y` (`x` and `y` its unit
    /// axes). Along a unit direction `u` the ellipse spans `c·u ± sqrt((a x·u)² + (b y·u)²)`
    /// exactly; about a rim's axis it lies within its longer semi-axis of its centre.
    fn ellipse(&self, c: Point3, (x, a): (Vec3, f64), (y, b): (Vec3, f64), reach: &mut Reach) {
        let half = |u: Vec3| fmath::hypot(a * x.dot(u), b * y.dot(u));
        match self {
            Self::Slabs { at, slabs, .. } => {
                for ((u, _), span) in slabs.iter().zip(reach.0.iter_mut()) {
                    let (s, h) = ((c - *at).dot(*u), half(*u));
                    grow(span, s - h, s + h);
                }
            }
            &Self::Ring { centre, axis, .. } => {
                let w = c - centre;
                let d = (w - axis * w.dot(axis)).length();
                let r = a.max(b);
                if let Some(span) = reach.0.first_mut() {
                    grow(span, (d - r).max(0.0), d + r);
                }
            }
        }
    }

    /// Whether the band keeps a footprint of `reach`: it lies strictly inside, by more than
    /// `zone`; or, in a law's band ([`Across`], the ring's `near`), across from the edge it
    /// starts inside the law's greatest width over the footprint's span along the edge and
    /// runs on past the contact wherever it likes (astride: the pin's sections keep it
    /// whatever the size, and the Boolean's set is the same wherever the band misses it).
    fn holds(&self, reach: &Reach, zone: f64) -> bool {
        let inside = |x: f64, [lo, hi]: [f64; 2]| x > lo + zone && x < hi - zone;
        match self {
            Self::Slabs { slabs, across, .. } => {
                // a law's strip is read across once the footprint's span along the edge is
                // inside the ends (the slabs are tested in order)
                let along = reach.0.first();
                let last = slabs.len().saturating_sub(1);
                slabs.iter().zip(&reach.0).enumerate().all(
                    |(i, (&(_, [lo, hi]), r))| match across {
                        Across::Law(l) if i == 1 => along
                            .and_then(|s| l.greatest(*s))
                            .is_some_and(|most| inside(r[0], [lo, most])),
                        Across::Near(at_hi) if i == last => {
                            inside(if *at_hi { r[1] } else { r[0] }, [lo, hi])
                        }
                        Across::Cap if i == last => r[1] > lo + zone,
                        _ => r[0] > lo + zone && r[1] < hi - zone,
                    },
                )
            }
            Self::Ring { radii, near, .. } => reach.0.first().is_some_and(|r| match near {
                Some(outer) => inside(if *outer { r[1] } else { r[0] }, *radii),
                None => r[0] > radii[0] + zone && r[1] < radii[1] - zone,
            }),
        }
    }
}

/// The range of a value over a piece of a curve.
type ValueOver<'a> = dyn Fn(&Framed, [f64; 2], &Piece) -> [f64; 2] + 'a;

/// `reach` grown by the edge `curve` over `interval`, used from `p` to `q`, in `band`'s
/// measures: exact for a line, a whole circle or ellipse, and across a strip for an arc of one;
/// otherwise found by enclosures of the curve's pieces ([`crate::edge_reach`]), never too small
/// and too large by no more than a sixteenth of `zone` where that search is not cut short. An arc
/// is never read as its whole curve, which may run past the band where the arc does not (a boss
/// of two crossing cylinders, row `PF7036`). `None` for another curve and a NURBS whose weights
/// are not all positive.
///
/// # Errors
///
/// A spent budget or a stop.
fn reaches(
    band: &Band,
    (curve, interval): (&Curve, Extent1d),
    (p, q): (Point3, Point3),
    zone: f64,
    reach: &mut Reach,
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<Option<()>, InsertError> {
    let closed = (p - q).length() <= zone;
    match curve {
        Curve::Line(_) => {
            band.line(p, q, reach);
            return Ok(Some(()));
        }
        Curve::Circle(c) if closed => {
            band.disc(
                c.frame().origin(),
                c.frame().z().into(),
                c.radius().mm(),
                reach,
            );
            return Ok(Some(()));
        }
        Curve::Ellipse(el) if closed => {
            let f = el.frame();
            band.ellipse(
                f.origin(),
                (f.x().into(), el.semi_x().mm()),
                (f.y().into(), el.semi_y().mm()),
                reach,
            );
            return Ok(Some(()));
        }
        Curve::Circle(_) | Curve::Ellipse(_) => {}
        Curve::Nurbs(n)
            if !n
                .weights()
                .is_some_and(|w| w.iter().any(|x| x.is_nan() || *x <= 0.0)) => {}
        _ => return Ok(None),
    }
    let (at, x_dir) = band.frame_at();
    let axis = match band {
        Band::Slabs { .. } => match x_dir.normalized() {
            Some(x) => x.any_perp().into(),
            None => return Ok(None),
        },
        Band::Ring { axis, .. } => *axis,
    };
    let Some(frame) = Frame::new(at, axis, x_dir) else {
        return Ok(None);
    };
    let Some(seen) = Framed::of(curve, interval, &frame) else {
        return Ok(None);
    };
    let tol = zone / 16.0;
    // the least of a value over the curve, by its range over a piece
    let mut least = |of: &ValueOver<'_>| {
        seen.least(tol, budget, cx.stop, |c, over, piece| {
            let [lo, hi] = of(c, over, piece);
            if hi - lo <= tol {
                Found::At(lo)
            } else {
                Found::Above(lo)
            }
        })
        .map(|v| v.unwrap_or(f64::NEG_INFINITY))
    };
    match band {
        Band::Slabs { slabs, .. } => {
            for ((n, _), span) in slabs.iter().zip(reach.0.iter_mut()) {
                let n = Vec3::new(
                    n.dot(frame.x().into()),
                    n.dot(frame.y().into()),
                    n.dot(frame.z().into()),
                );
                let lo = least(&|c, over, _| c.along(over, n))?;
                let hi = -least(&|c, over, _| c.along(over, -n))?;
                grow(span, lo, hi);
            }
        }
        Band::Ring { .. } => {
            let off = |piece: &Piece| {
                let [x, y, _] = piece.spans;
                let [nx, ny] = [x, y].map(|s| s[0].max(-s[1]).max(0.0));
                let [fx, fy] = [x, y].map(|s| s[1].max(-s[0]));
                [fmath::hypot(nx, ny), fmath::hypot(fx, fy)]
            };
            let lo = least(&|_, _, piece| off(piece))?;
            let hi = -least(&|_, _, piece| {
                let [a, b] = off(piece);
                [-b, -a]
            })?;
            if let Some(span) = reach.0.first_mut() {
                grow(span, lo, hi);
            }
        }
    }
    Ok(Some(()))
}

/// Whether the loop `l` lies whole in `band`, by [`reaches`].
///
/// # Errors
///
/// A spent budget or a stop.
fn in_band(
    l: scx_brep::Loop<'_>,
    band: &Band,
    zone: f64,
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let mut reach = Reach::of(band);
    for u in l.uses() {
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(false);
        };
        let ends = (u.start().point(), u.end().point());
        if reaches(band, (curve, *interval), ends, zone, &mut reach, budget, cx)?.is_none() {
            return Ok(false);
        }
    }
    Ok(band.holds(&reach, zone))
}

/// The footprint loop `l`, of a support of normal `normal`, as segments in `frame` (on the
/// support, x along the band's edge, z along `normal`), where it lies in the support's plane and
/// every use is a line, a circle, an ellipse (exact, or a Boolean's rational quadratic NURBS,
/// [`elliptic_spans`]) or a polynomial NURBS of degree 3 or less (its Bezier spans,
/// [`scx_local::nurbs_spans`]); `None` for any other (a cut, and a boss carried on along its own
/// sides, need none). A whole ellipse is two arcs (a [`Segment::Ellipse`] stands for an arc),
/// split at its parameter's middle.
fn footprint(
    l: scx_brep::Loop<'_>,
    frame: &Frame,
    normal: Vec3,
    zone: f64,
) -> Option<Vec<Segment>> {
    let at = frame.origin();
    let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
    let local = |p: Point3| Point2::new((p - at).dot(x), (p - at).dot(y));
    let mut segs = Vec::new();
    for u in l.uses() {
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let (p, q) = (u.start().point(), u.end().point());
        match curve {
            Curve::Line(_) => {
                segs.push(Segment::line(local(p), local(q)));
            }
            Curve::Circle(c) => {
                if Vec3::from(c.frame().z()).cross(normal).length() > zone / c.radius().mm() {
                    return None;
                }
                let centre = c.frame().origin();
                if (centre - at).dot(normal).abs() > zone {
                    return None;
                }
                let r = c.radius().mm();
                if (p - q).length() <= zone {
                    // the whole circle starts at the edge's vertex (PF1373)
                    segs.push(Segment::circle_seamed_at(
                        local(centre),
                        r,
                        local(p),
                        Sense::Forward,
                    )?);
                } else {
                    let (a, b, m) = (local(p), local(q), local(curve.point(interval.mid())));
                    let (ab, am) = (b - a, m - a);
                    let sense = if ab.x * am.y - ab.y * am.x < 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    segs.push(Segment::arc(local(centre), a, b, sense));
                }
            }
            Curve::Ellipse(el) => {
                let f = el.frame();
                let ex: Vec3 = f.x().into();
                let (a, b) = (el.semi_x().mm(), el.semi_y().mm());
                if Vec3::from(f.z()).cross(normal).length() > zone / a.max(b) {
                    return None;
                }
                let centre = f.origin();
                if (centre - at).dot(normal).abs() > zone {
                    return None;
                }
                let major = local(centre + ex * a) - local(centre);
                let arc = |s: Point2, e: Point2, m: Point2| {
                    // the arc from s to e through m runs counter-clockwise where m lies to the
                    // right of the chord s -> e (an ellipse is convex)
                    let (se, sm) = (e - s, m - s);
                    let sense = if se.x * sm.y - se.y * sm.x < 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    Segment::Ellipse {
                        centre: local(centre),
                        major,
                        ratio: b / a,
                        start: s,
                        end: e,
                        sense,
                    }
                };
                let along = |k: f64| {
                    local(curve.point(interval.min() + k * (interval.max() - interval.min())))
                };
                if (p - q).length() <= zone {
                    let (s, m) = (local(p), along(0.5));
                    segs.push(arc(s, m, along(0.25)));
                    segs.push(arc(m, s, along(0.75)));
                } else {
                    segs.push(arc(local(p), local(q), along(0.5)));
                }
            }
            Curve::Nurbs(n) => {
                let pts: Vec<Point3> = n
                    .points()
                    .iter()
                    .map(|c| Point3::new(c[0], c[1], c[2]))
                    .collect();
                if pts.iter().any(|&c| (c - at).dot(normal).abs() > zone) {
                    return None;
                }
                let spans = if n.is_rational() {
                    // the use runs along the curve or against it
                    let (&first, &last) = (pts.first()?, pts.last()?);
                    let along = (p - first).length() <= (p - last).length();
                    elliptic_spans(n, interval, &local).map(|spans| {
                        if along {
                            spans
                        } else {
                            spans.into_iter().rev().map(reversed_ellipse).collect()
                        }
                    })
                } else {
                    // a polynomial NURBS: its Bezier spans, in the use's sense
                    scx_local::nurbs_spans(n, *interval, u.sense(), frame)
                };
                segs.extend(spans?);
            }
            _ => return None,
        }
    }
    Some(segs)
}

/// The rational quadratic NURBS `n` (a Boolean's ellipse) over its whole domain `interval`, in
/// Bezier form (every inner knot doubled), as one [`Segment::Ellipse`] arc a span in the plane
/// coordinates `local`; `None` for another curve, or a span that is not an ellipse's arc.
///
/// A span `P0, P1, P2` of weights `w0, w1, w2` is the conic of shape `w = w1 / sqrt(w0 w2)`,
/// an ellipse's arc for `w < 1`. With `M` the chord's middle, its centre is
/// `C = M + (M - P1) w² / (1 - w²)`, its shoulder `S = (M + w P1) / (1 + w)` lies on it with
/// the tangent there along the chord, so `u = S - C` and a `v` along the chord are conjugate
/// semi-diameters, `v`'s length set by `P0` on the ellipse; the axes are the eigenvectors of
/// `u uᵀ + v vᵀ`, the semi-axes the roots of its eigenvalues.
fn elliptic_spans(
    n: &scx_nurbs::NurbsCurve<3>,
    interval: &Extent1d,
    local: &impl Fn(Point3) -> Point2,
) -> Option<Vec<Segment>> {
    let (dom, w) = (n.domain(), n.weights()?);
    let len = dom.max() - dom.min();
    if n.degree() != 2
        || (interval.min() - dom.min()).abs() > 1e-12 * len.max(1.0)
        || (interval.max() - dom.max()).abs() > 1e-12 * len.max(1.0)
    {
        return None;
    }
    let pts = n.points();
    let k = n.knots();
    let count = (pts.len() - 1) / 2;
    if pts.len() != 2 * count + 1 || k.len() != pts.len() + 3 {
        return None;
    }
    // Bezier form: 0 0 0, each inner knot twice, then 1 1 1
    for i in 0..count.saturating_sub(1) {
        if k.get(3 + 2 * i)? != k.get(4 + 2 * i)? {
            return None;
        }
    }
    let pt = |i: usize| pts.get(i).map(|c| local(Point3::new(c[0], c[1], c[2])));
    let mut out = Vec::with_capacity(count);
    for j in 0..count {
        let (a, m, b) = (pt(2 * j)?, pt(2 * j + 1)?, pt(2 * j + 2)?);
        let (w0, w1, w2) = (*w.get(2 * j)?, *w.get(2 * j + 1)?, *w.get(2 * j + 2)?);
        if [w0, w1, w2].iter().any(|x| x.is_nan() || *x <= 0.0) {
            return None;
        }
        let shape = w1 / (w0 * w2).sqrt();
        if shape.is_nan() || shape >= 1.0 - 1e-9 {
            return None;
        }
        let mid = a + (b - a) * 0.5;
        let c = mid + (mid - m) * (shape * shape / (1.0 - shape * shape));
        let s = mid + (m - mid) * (shape / (1.0 + shape));
        let u = s - c;
        let chord = b - a;
        let cl = chord.length();
        if cl <= 0.0 {
            return None;
        }
        let vh = chord * (1.0 / cl);
        // a - c = alpha u + beta vh
        let r = a - c;
        let det = u.x * vh.y - u.y * vh.x;
        if det.abs() <= f64::EPSILON * u.length() {
            return None;
        }
        let alpha = (r.x * vh.y - r.y * vh.x) / det;
        let beta = (u.x * r.y - u.y * r.x) / det;
        let rest = 1.0 - alpha * alpha;
        if rest.is_nan() || rest <= 0.0 {
            return None;
        }
        let v = vh * (beta.abs() / rest.sqrt());
        // A = u uT + v vT
        let (a00, a01, a11) = (
            u.x * u.x + v.x * v.x,
            u.x * u.y + v.x * v.y,
            u.y * u.y + v.y * v.y,
        );
        let (half, det_a) = ((a00 + a11) * 0.5, a00 * a11 - a01 * a01);
        let disc = (half * half - det_a).max(0.0).sqrt();
        let (l1, l2) = (half + disc, half - disc);
        if l2.is_nan() || l2 <= 0.0 {
            return None;
        }
        let e = if a01.abs() > 1e-15 * l1 {
            scx_num::vector2d::Vec2::new(l1 - a11, a01)
        } else if a00 >= a11 {
            scx_num::vector2d::Vec2::new(1.0, 0.0)
        } else {
            scx_num::vector2d::Vec2::new(0.0, 1.0)
        };
        let major = e * (l1.sqrt() / e.length());
        // the arc from a to b through s runs counter-clockwise where s lies right of a -> b
        let sm = s - a;
        let sense = if chord.x * sm.y - chord.y * sm.x < 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        out.push(Segment::Ellipse {
            centre: c,
            major,
            ratio: (l2 / l1).sqrt(),
            start: a,
            end: b,
            sense,
        });
    }
    Some(out)
}

/// An ellipse arc run the other way.
fn reversed_ellipse(s: Segment) -> Segment {
    match s {
        Segment::Ellipse {
            centre,
            major,
            ratio,
            start,
            end,
            sense,
        } => Segment::Ellipse {
            centre,
            major,
            ratio,
            start: end,
            end: start,
            sense: sense.reversed(),
        },
        other => other,
    }
}

/// A footprint on a plane: its support's normal, its frame and its segments where every
/// edge is one ([`footprint`]).
type Planar = (Vec3, Frame, Option<Vec<Segment>>);

/// The feature whose footprint is the loop of rim edges `rim` on `support`: its faces, cut
/// off from the rest of the body by the rim, and a boss's column; `None` where the rim is not
/// all of one bend, the faces reach the support or an asked edge, a boss stands on a curved
/// support (`planar` is `None`), or a boss leaving its column reaches below its support's
/// plane (module docs). In a `concave` round's band a cut whose faces reach the support or
/// an asked edge runs on through the body: it is kept as [`Through`] on a plane with a footprint
/// of segments (PF2614, PF7800), else `None` as before. With `own` a boss's leaning sides go on along their
/// own surfaces ([`Slopes`], row PF6778).
#[allow(clippy::too_many_arguments)]
fn feature(
    body: &Brep,
    support: FaceId,
    rim: &[scx_brep::EdgeId],
    asked: &BTreeSet<scx_brep::EdgeId>,
    (planar, footbox): (Option<Planar>, Extent3d),
    (size, concave, own): (f64, bool, bool),
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<Option<Feature>, InsertError> {
    let zone = body.resolution().zone().mm();
    let mut bends = BTreeSet::new();
    let mut walls: BTreeSet<FaceId> = BTreeSet::new();
    for &e in rim {
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let fins: Vec<_> = edge.fins().collect();
        let &[a, b] = fins.as_slice() else {
            return Ok(None);
        };
        let wall = if a.face == support { b.face } else { a.face };
        if wall == support {
            return Ok(None);
        }
        walls.insert(wall);
        match crate::plan::character(body, e, size, budget, cx.stop).map_err(InsertError::Plan)? {
            Character::Sharp(bend) => {
                bends.insert(bend == Bend::Convex);
            }
            Character::Smooth => return Ok(None),
        }
    }
    let [convex] = bends.into_iter().collect::<Vec<_>>()[..] else {
        return Ok(None);
    };
    let boss = !convex;
    // the faces the rim cuts off: across every edge but the rim's
    let rims: BTreeSet<_> = rim.iter().copied().collect();
    let mut faces: BTreeSet<FaceId> = walls.clone();
    let mut front: Vec<FaceId> = walls.iter().copied().collect();
    let mut leaks = false;
    'flood: while let Some(f) = front.pop() {
        budget.charge(1)?;
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        for u in face.uses() {
            let e = u.edge();
            if rims.contains(&e.id()) {
                continue;
            }
            if asked.contains(&e.id()) {
                leaks = true;
                break 'flood;
            }
            for fin in e.fins() {
                if fin.face == support {
                    leaks = true;
                    break 'flood;
                }
                if faces.insert(fin.face) {
                    front.push(fin.face);
                }
            }
        }
    }
    if leaks {
        // a through cut, kept only in a concave round's band, its walls continued along the
        // support's normal
        if boss || !concave {
            return Ok(None);
        }
        let Some((normal, frame, Some(segs))) = planar else {
            return Ok(None);
        };
        let faces = to_other_mouths(body, support, (&walls, &rims), asked, budget)?;
        let inside = cut_inside(
            body,
            &faces,
            (&walls, &rims),
            (normal, &frame),
            footbox,
            zone,
        );
        return Ok(Some(Feature {
            support,
            faces: faces.into_iter().collect(),
            column: None,
            through: Some(Through {
                frame,
                segs,
                blind: false,
                undercut: !inside,
            }),
        }));
    }
    if !boss {
        // under a concave round's fill the cut goes on straight up from its mouth
        let through = match planar {
            Some((normal, frame, Some(segs))) if concave => {
                let cut = (&walls, &rims);
                let inside = cut_inside(body, &faces, cut, (normal, &frame), footbox, zone);
                Some(Through {
                    frame,
                    segs,
                    blind: true,
                    undercut: !inside,
                })
            }
            _ => None,
        };
        return Ok(Some(Feature {
            support,
            faces: faces.into_iter().collect(),
            column: None,
            through,
        }));
    }
    let faces: Vec<FaceId> = faces.into_iter().collect();
    // a boss: only on a plane, its walls continued along the plane's normal (module docs)
    let Some((normal, frame, segs)) = planar else {
        return Ok(None);
    };
    // its column is made of segments; sides carried on are not
    if segs.is_none() && !own {
        return Ok(None);
    }
    // towards it from the support
    let o = frame.origin();
    let side = faces
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(|f| f.uses().map(|u| u.start().point()).collect::<Vec<_>>())
        .map(|p| (p - o).dot(normal))
        .find(|h| h.abs() > zone);
    let Some(side) = side else {
        return Ok(None);
    };
    let up = if side > 0.0 { normal } else { -normal };
    let Some(frame) = Frame::new(o, up, frame.x().into()) else {
        return Ok(None);
    };
    // the most a wall runs, up to the boss's top or down to the body's far side: what leans by
    // more than the zone over it is no upright wall
    let Some(whole) = body.bounding_box() else {
        return Ok(None);
    };
    let reach = corners(whole)
        .into_iter()
        .map(|c| (c - o).dot(up).abs())
        .fold(footbox.max_length(), f64::max);
    let tilt = zone / reach.max(zone);
    let leaning = own
        && (segs.is_none()
            || !walls.iter().all(|&w| upright(body, w, up, tilt))
            || corners_lean(body, &rims, up, tilt));
    let within = faces
        .iter()
        .all(|&f| inside_column(body, f, &walls, up, &frame, reach, zone));
    if !within {
        // a boss leaving its column is kept whole where its faces lie on its side of the
        // support's plane (the prism over the support then holds it, and nothing of the body
        // below the plane is read from it)
        match stands_above(body, &faces, &rims, &frame, budget, cx)? {
            Above::Yes => {}
            // asked to stop on it, a blend must not cut under a boss that is merely not read
            Above::Untold if own => {
                return Err(InsertError::Kept {
                    face: support,
                    cause: KeepError::SidesNotTold {
                        support,
                        sides: walls.into_iter().collect(),
                    },
                });
            }
            Above::Untold | Above::No => return Ok(None),
        }
    }
    let over = if within || leaning {
        None
    } else {
        let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
        let mut rect = [
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ];
        for &f in &faces {
            let Some(b) = body.face(f).and_then(scx_brep::Face::bounding_box) else {
                return Ok(None);
            };
            for c in corners(b) {
                let w = c - o;
                let (px, py) = (w.dot(x), w.dot(y));
                rect = [
                    rect[0].min(px),
                    rect[1].min(py),
                    rect[2].max(px),
                    rect[3].max(py),
                ];
            }
        }
        let grow = (rect[2] - rect[0]).max(rect[3] - rect[1]);
        if !grow.is_finite() || grow <= zone {
            return Ok(None);
        }
        Some([
            rect[0] - grow,
            rect[1] - grow,
            rect[2] + grow,
            rect[3] + grow,
        ])
    };
    // the footprint seen from the boss side: x kept, y turned with z
    let segs = segs.unwrap_or_default();
    let segs = if side > 0.0 {
        segs
    } else {
        segs.into_iter().map(mirror_y).collect()
    };
    let slopes = leaning.then(|| Slopes {
        meet: sides_meet(body, &walls, &rims, &frame),
        walls: walls.iter().copied().collect(),
        rim: rim.to_vec(),
    });
    Ok(Some(Feature {
        support,
        faces,
        column: Some(Column {
            frame,
            segs,
            footbox,
            walls: walls.into_iter().collect(),
            over,
            slopes,
        }),
        through: None,
    }))
}

/// The faces of a cut through the body, from its `walls` at the mouth `rims` on `support` as far
/// as its other mouths: the holes it leaves in other faces, whose surfaces heal over them (row
/// `PF7986`: a counterbore's floor and the bore under it go with its wall; the wall gone alone, its
/// floor stood over nothing). A bore that leaves through a window's ceiling ends there: the window
/// is no part of it. Where it has an asked edge, its other mouths' too, where it
/// reaches the support another way, a mouth it shares with the outline of a face, or where that is
/// not told, its walls alone.
fn to_other_mouths(
    body: &Brep,
    support: FaceId,
    (walls, rims): (&BTreeSet<FaceId>, &BTreeSet<scx_brep::EdgeId>),
    asked: &BTreeSet<scx_brep::EdgeId>,
    budget: &mut scx_num::budget::Budget,
) -> Result<BTreeSet<FaceId>, InsertError> {
    // whether `e` bounds a hole in `g`; `None` where the loop does not tell
    let hole = |g: FaceId, e: scx_brep::EdgeId| {
        let face = body.face(g)?;
        let (_, l) = face
            .loops()
            .zip(&face.record().loops)
            .find(|(l, _)| l.uses().any(|u| u.edge().id() == e))?;
        match l.is_outer(face.surface()) {
            Some(outer) => Some(!outer),
            // a band's end; round a ball it may as well be a hole about its pole
            None if winds(l, face.surface()) => {
                (!matches!(face.surface(), Surface::Sphere(_))).then_some(false)
            }
            None => None,
        }
    };
    let mut faces = walls.clone();
    let mut front: Vec<FaceId> = walls.iter().copied().collect();
    while let Some(f) = front.pop() {
        budget.charge(1)?;
        let Some(face) = body.face(f) else {
            continue;
        };
        for u in face.uses() {
            let e = u.edge();
            if rims.contains(&e.id()) {
                continue;
            }
            if asked.contains(&e.id()) {
                return Ok(walls.clone());
            }
            for g in e.fins().map(|fin| fin.face) {
                if faces.contains(&g) {
                    continue;
                }
                match hole(g, e.id()).filter(|_| g != support) {
                    Some(true) => continue,
                    Some(false) => {}
                    None => return Ok(walls.clone()),
                }
                faces.insert(g);
                front.push(g);
            }
        }
    }
    Ok(faces)
}

/// Whether loop `l` runs round a period of `surface`, as each end of a band does: its uses' runs in uv
/// add up to a turn, and to none round a hole or an outline.
fn winds(l: &scx_brep::LoopRecord, surface: &Surface) -> bool {
    let mut run = scx_num::vector2d::Vec2::new(0.0, 0.0);
    for u in &l.uses {
        if let scx_brep::UseGeom::Pcurve { curve, interval } = &u.geom {
            run += (curve.point(interval.max()) - curve.point(interval.min())) * u.sense.sign();
        }
    }
    let d = surface.domain();
    [(d.u.period(), run.x), (d.v.period(), run.y)]
        .into_iter()
        .any(|(period, run)| period.is_some_and(|p| run.abs() > 0.5 * p))
}

/// Whether the `faces` of a cut keep inside its footprint's prism to within the zone, all the way
/// down: its `walls` run along `up` to an angle of the zone over the cut's own depth, each
/// face as [`inside_column`] reads it, and so does each edge that leaves a corner of its mouth
/// `rims` (two walls that meet at a small angle cross along a line that leans more than either).
/// What is not told so counts as outside: then what the cut's deletion fills is taken away by
/// itself, which is right for any cut and only costs more.
fn cut_inside(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    (walls, rims): (&BTreeSet<FaceId>, &BTreeSet<scx_brep::EdgeId>),
    (up, frame): (Vec3, &Frame),
    footbox: Extent3d,
    zone: f64,
) -> bool {
    let o = frame.origin();
    let boxes: Option<Vec<Extent3d>> = faces
        .iter()
        .map(|&f| body.face(f).and_then(scx_brep::Face::bounding_box))
        .collect();
    let Some(boxes) = boxes else {
        return false;
    };
    let reach = boxes
        .into_iter()
        .flat_map(corners)
        .map(|c| (c - o).dot(up).abs())
        .fold(footbox.max_length(), f64::max);
    let own = |e: &scx_brep::Edge<'_>| {
        let mut on: Vec<FaceId> = e.fins().map(|fin| fin.face).collect();
        on.dedup();
        on.len() > 1
    };
    faces
        .iter()
        .all(|&f| inside_column(body, f, walls, up, frame, reach, zone))
        && side_edges(body, rims)
            .filter_map(|e| body.edge(e))
            .filter(own)
            .all(|e| (e.end().point() - e.start().point()).cross(up).length() <= zone)
}

/// Whether wall `w` runs along `up`, to the angle `tilt`: a plane, a cylinder or a swept NURBS.
fn upright(body: &Brep, w: FaceId, up: Vec3, tilt: f64) -> bool {
    let along = |z: Vec3| z.cross(up).length() <= tilt;
    body.face(w).is_some_and(|face| match face.surface() {
        Surface::Plane(p) => Vec3::from(p.frame().z()).dot(up).abs() <= tilt,
        Surface::Cylinder(c) => along(c.frame().z().into()),
        Surface::Nurbs(n) => swept_along(n, along),
        _ => false,
    })
}

/// Whether a straight side edge at a corner of a boss's foot `rims` leans from `up` by more than
/// `tilt`: two walls that meet at a small angle, each upright to it, cross along a line that may
/// lean many times as far, and the boss's tip with it.
fn corners_lean(body: &Brep, rims: &BTreeSet<scx_brep::EdgeId>, up: Vec3, tilt: f64) -> bool {
    side_edges(body, rims)
        .filter_map(|e| body.edge(e))
        .any(|e| {
            let straight = matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            );
            let d = e.end().point() - e.start().point();
            straight && d.cross(up).length() > tilt * d.length()
        })
}

/// The edges that leave the corners of a boss's foot `rims`.
fn side_edges(
    body: &Brep,
    rims: &BTreeSet<scx_brep::EdgeId>,
) -> impl Iterator<Item = scx_brep::EdgeId> {
    let corners: BTreeSet<_> = rims
        .iter()
        .filter_map(|&e| body.edge(e))
        .flat_map(|e| [e.start().id(), e.end().id()])
        .collect();
    let leaving: BTreeSet<_> = corners
        .into_iter()
        .filter_map(|v| body.vertex(v))
        .flat_map(|v| v.edges().map(scx_brep::Edge::id).collect::<Vec<_>>())
        .filter(|e| !rims.contains(e))
        .collect();
    leaving.into_iter()
}

/// The least depth below `frame`'s plane at which a boss's sides `walls`, carried on below its
/// foot `rims`, come together, of those read in closed form: a cone's apex, a sphere's lowest
/// point, a ring torus's turn, a straight foot edge whose two corners, each running on along the
/// straight side edge that leaves it, meet, and the lowest point of a circle or an ellipse that
/// two sides cross along.
fn sides_meet(
    body: &Brep,
    walls: &BTreeSet<FaceId>,
    rims: &BTreeSet<scx_brep::EdgeId>,
    frame: &Frame,
) -> Option<f64> {
    let up: Vec3 = frame.z().into();
    let depth = |p: Point3| (frame.origin() - p).dot(up);
    let ends = walls.iter().filter_map(|&w| match body.face(w)?.surface() {
        Surface::Cone(c) => Some(depth(c.pole().point)),
        Surface::Sphere(s) => Some(depth(s.frame().origin()) + s.radius().mm()),
        // where the tube turns up again, at its nearer side
        Surface::Torus(t) => {
            let axis: Vec3 = t.frame().z().into();
            let tilt = (up - axis * axis.dot(up)).length();
            Some(depth(t.frame().origin()) + t.minor().mm() - t.major().mm() * tilt)
        }
        _ => None,
    });
    // how a foot corner moves along the plane for each unit down
    let run = |v: scx_brep::VertexId| -> Option<Vec3> {
        let mut sides = body.vertex(v)?.edges().filter(|e| !rims.contains(&e.id()));
        let (side, None) = (sides.next()?, sides.next()) else {
            return None;
        };
        let EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } = side.shape()
        else {
            return None;
        };
        let d = side.end().point() - side.start().point();
        let climb = d.dot(up);
        (climb.abs() > 1e-9 * d.length()).then(|| up - d * (1.0 / climb))
    };
    let edges = rims.iter().filter_map(|&e| {
        let edge = body.edge(e)?;
        let EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } = edge.shape()
        else {
            return None;
        };
        let (a, b) = (edge.start(), edge.end());
        let span = b.point() - a.point();
        let closing = (run(a.id())? - run(b.id())?).dot(span);
        (closing > 0.0).then(|| span.dot(span) / closing)
    });
    // two sides that cross along a conic part company at its lowest point: their corner goes no
    // further down (a lens of two crossing cylinders shrinks to nothing there)
    let turns = side_edges(body, rims).filter_map(|e| {
        let EdgeShape::Curve { curve, .. } = body.edge(e)?.shape() else {
            return None;
        };
        let (f, a, b) = match curve {
            Curve::Ellipse(c) => (c.frame(), c.semi_x().mm(), c.semi_y().mm()),
            Curve::Circle(c) => (c.frame(), c.radius().mm(), c.radius().mm()),
            _ => return None,
        };
        let (x, y): (Vec3, Vec3) = (f.x().into(), f.y().into());
        Some(depth(f.origin()) + fmath::hypot(a * x.dot(up), b * y.dot(up)))
    });
    ends.chain(edges)
        .chain(turns)
        .filter(|h| *h > 0.0)
        .reduce(f64::min)
}

/// Where a boss's faces lie to the plane it stands on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Above {
    /// Proved on its side of it.
    Yes,
    /// Some of them reaches past it.
    No,
    /// Not read.
    Untold,
}

/// Whether every one of a boss's `faces` is proved to stand on the z side of `frame`'s plane, its
/// support's, or below it by no more than its footprint may lie off that plane: the body's
/// resolution and the records of the edges `rims` of the footprint. A face is read by its range
/// along z, never by its box, which in a turned part reaches below the plane by as much as it is
/// wide; where the range dips under a face that does not (a cylinder leaning over the support, row
/// `PF7002`), by its edges. [`Above::Untold`] too where a face has no finite range.
///
/// # Errors
///
/// A spent budget or a stop.
fn stands_above(
    body: &Brep,
    faces: &[FaceId],
    rims: &BTreeSet<scx_brep::EdgeId>,
    frame: &Frame,
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<Above, InsertError> {
    let up: Vec3 = frame.z().into();
    let foot = frame.origin().to_vec().dot(up);
    let off = rims
        .iter()
        .filter_map(|&e| body.edge(e)?.accuracy())
        .map(|a| a.acc.length().mm())
        .fold(0.0, f64::max)
        + body.resolution().zone().mm();
    let mut told = Above::Yes;
    for &f in faces {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1)?;
        let Some(face) = body.face(f) else {
            return Ok(Above::Untold);
        };
        let (Ok(range), Some(b)) = (scx_bodyq::face_range_along(face, up), face.bounding_box())
        else {
            return Ok(Above::Untold);
        };
        // what the sums lose to rounding at these coordinates
        let far = [b.min(), b.max(), frame.origin()]
            .iter()
            .flat_map(|p| p.to_array().map(f64::abs))
            .fold(1.0, f64::max);
        let floor = -off - 64.0 * f64::EPSILON * far;
        if !(range.lo.is_finite() && range.hi.is_finite() && floor.is_finite()) {
            return Ok(Above::Untold);
        }
        if range.lo - foot < floor {
            match edges_hold_above(body, f, rims, frame, floor, budget, cx)? {
                Above::Yes => {}
                Above::Untold => told = Above::Untold,
                Above::No => return Ok(Above::No),
            }
        }
    }
    Ok(told)
}

/// Whether face `f` of a boss is proved to keep above `floor` along `frame`'s z by its edges: those
/// of `rims`, its footprint's, lie on the frame's plane. The face's least height is at an edge, or
/// at a point of it where its surface is level: none on a plane or a cylinder, where the height is
/// linear along each line, a cone's apex, a ball's or a ring torus's lowest point
/// ([`lowest_point`]); on any other surface no such point is proved to lie below `floor`
/// ([`level_below`]). [`Above::Untold`] where an edge or such a point is not read.
///
/// # Errors
///
/// A spent budget or a stop.
fn edges_hold_above(
    body: &Brep,
    f: FaceId,
    rims: &BTreeSet<scx_brep::EdgeId>,
    frame: &Frame,
    mut floor: f64,
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<Above, InsertError> {
    let Some(face) = body.face(f) else {
        return Ok(Above::Untold);
    };
    let up: Vec3 = frame.z().into();
    let mut rise = 0.0;
    let lowest = match face.surface() {
        Surface::Plane(_) | Surface::Cylinder(_) => None,
        Surface::Cone(c) => Some(c.pole().point),
        s @ (Surface::Sphere(_) | Surface::Torus(_)) => match lowest_point(s, up) {
            Some((p, more)) => {
                rise = more;
                Some(p)
            }
            None => return Ok(Above::Untold),
        },
        s => {
            let Some(uv) = face.uv_box() else {
                return Ok(Above::Untold);
            };
            if level_below(s, uv, frame, floor, budget, cx)? {
                return Ok(Above::Untold);
            }
            None
        }
    };
    if let Some(p) = lowest {
        let height = (p - frame.origin()).dot(up);
        // clear only where the least there is stands at or above the floor
        if !(height.is_finite() && height - rise >= floor) {
            match scx_bodyq::face_contains(body, f, p, budget, cx.stop) {
                Ok(false) => {}
                Err(BodyqError::Cancelled) => return Err(InsertError::Stopped),
                Err(BodyqError::Exhausted { limit }) => {
                    return Err(InsertError::Exhausted(scx_num::budget::Exhausted { limit }));
                }
                Ok(true) if height + rise < floor => return Ok(Above::No),
                Ok(true) | Err(_) => return Ok(Above::Untold),
            }
            // a lowest point in the face but a hair from the one read has an edge between them, no
            // more than `rise` above it
            floor += rise;
        }
    }
    for u in face.uses() {
        let e = u.edge().id();
        if rims.contains(&e) {
            continue;
        }
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1)?;
        let Some(seen) = Framed::new(body, e, frame) else {
            return Ok(Above::Untold);
        };
        // a point of it below the floor (told as the lowest value there is), or a stretch not
        // told from one
        let tol = body.resolution().zone().mm() / 16.0;
        let low = seen.least(tol, budget, cx.stop, |_, _, piece| {
            let [_, _, [least, most]] = piece.spans;
            if least.is_finite() && most.is_finite() && least >= floor {
                Found::Clear
            } else if piece.mid.z < floor {
                Found::At(f64::NEG_INFINITY)
            } else {
                Found::Above(least.max(f64::MIN))
            }
        })?;
        match low {
            None => {}
            Some(f64::NEG_INFINITY) => return Ok(Above::No),
            Some(_) => return Ok(Above::Untold),
        }
    }
    Ok(Above::Yes)
}

/// The lowest point along `up` of a sphere or a ring torus, and how far its height may lie from the
/// least there is, and the surface's between the two: every other point where such a surface is level is its
/// highest or a saddle, or one of a level circle of them (a torus about `up`).
///
/// **A torus.** With `up = (x, y, z)` in the torus's frame and `p` the length of `(x, y)`, the
/// height at the angle `a` round the axis from the lowest side and `b` round the tube is
/// `-(R + r cos b) p cos a + r z sin b`, least where `a = 0`, `cos b = p`, `sin b = -z`. The point
/// is built from those, so it is on the tube however small `p` is.
///
/// Round the axis the height is a linear function of the unit vector `(cos a, sin a)`, least where that
/// is `-(x, y) / p`. With `(x, y)` read `e` off as a vector, each unit vector's height is read within
/// `e` for each 1 from the axis; the one least by the reading is then at most `2 e` above the least,
/// whatever `p` is. The same holds round the tube with `(p, z)`. So the point read is at most
/// `2 e (R + 2 r)` above the lowest one, and its own coordinates, from the torus's origin, are rounded
/// besides. A true lowest point in the face with the point read outside it has the face's boundary
/// between the two within that rise, and the edges are read as well.
///
/// `None` for a torus whose tube reaches its axis, and any other surface.
fn lowest_point(s: &Surface, up: Vec3) -> Option<(Point3, f64)> {
    // what a unit vector's components, read in a frame, are off by
    let e = 16.0 * f64::EPSILON;
    let off = |o: Point3, reach: f64| e * (o.to_vec().length() + reach);
    match s {
        Surface::Sphere(s) => {
            let (o, r) = (s.frame().origin(), s.radius().mm());
            Some((o - up * r, off(o, r)))
        }
        Surface::Torus(t) => {
            let (big, small) = (t.major().mm(), t.minor().mm());
            if big <= small {
                return None;
            }
            let f = t.frame();
            let axes: [Vec3; 3] = [f.x().into(), f.y().into(), f.z().into()];
            let [x, y, z] = axes.map(|a| up.dot(a));
            let level = fmath::hypot(x, y);
            let (cos, sin) = if level > 0.0 {
                (x / level, y / level)
            } else {
                (1.0, 0.0)
            };
            let all = fmath::hypot(level, z);
            let low = f.origin()
                - (axes[0] * cos + axes[1] * sin) * (big + small * level / all)
                - axes[2] * (small * z / all);
            let rise = 2.0 * e * (big + 2.0 * small) + off(f.origin(), big + small);
            Some((low, rise))
        }
        _ => None,
    }
}

/// Whether `s` over `uv` may be level (its normal along `frame`'s z) at a height below `floor`: not
/// where each piece of the box that may dip so low has its normals in a cone clear of that
/// direction, pieces being halved up to [`crate::edge_reach::PIECES`] of them.
///
/// # Errors
///
/// A spent budget or a stop.
fn level_below(
    s: &Surface,
    uv: scx_num::extent2d::Extent2d,
    frame: &Frame,
    floor: f64,
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let up: Vec3 = frame.z().into();
    let foot = frame.origin().to_vec().dot(up);
    let mut left = vec![(uv, false)];
    let mut read = 0;
    while let Some((r, across)) = left.pop() {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1)?;
        read += 1;
        if s.range_along(up, r).is_some_and(|h| h.lo - foot >= floor) {
            continue;
        }
        let clear = s.normal_cone_over(r).is_some_and(|(n, half)| {
            // the angle from the cone's axis to the line along `up`
            let away = fmath::atan2(n.cross(up).length(), n.dot(up).abs());
            away > half
        });
        if clear {
            continue;
        }
        if read >= crate::edge_reach::PIECES {
            return Ok(true);
        }
        let (lo, hi, mid) = (r.min(), r.max(), r.mid());
        let halves = if across {
            [[lo.x, lo.y, hi.x, mid.y], [lo.x, mid.y, hi.x, hi.y]]
        } else {
            [[lo.x, lo.y, mid.x, hi.y], [mid.x, lo.y, hi.x, hi.y]]
        };
        for [x0, y0, x1, y1] in halves {
            match scx_num::extent2d::Extent2d::from_bounds(x0, y0, x1, y1) {
                Some(half) => left.push((half, !across)),
                None => return Ok(true),
            }
        }
    }
    Ok(false)
}

/// A segment with its y coordinates negated (the frame turned half about its x axis).
fn mirror_y(s: Segment) -> Segment {
    let m = |p: Point2| Point2::new(p.x, -p.y);
    match s {
        Segment::Line { start, end } => Segment::line(m(start), m(end)),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Segment::arc(m(centre), m(start), m(end), sense.reversed()),
        Segment::Circle {
            centre,
            radius,
            seam,
            sense,
        } => Segment::Circle {
            centre: m(centre),
            radius,
            // mirrored with the points; a unit direction's mirror is unit, so this never
            // falls back
            seam: scx_num::vector2d::Vec2::new(seam.x, -seam.y)
                .normalized()
                .unwrap_or(seam),
            sense: sense.reversed(),
        },
        Segment::Ellipse {
            centre,
            major,
            ratio,
            start,
            end,
            sense,
        } => Segment::Ellipse {
            centre: m(centre),
            major: scx_num::vector2d::Vec2::new(major.x, -major.y),
            ratio,
            start: m(start),
            end: m(end),
            sense: sense.reversed(),
        },
        Segment::Cubic { start, c1, c2, end } => Segment::cubic(m(start), m(c1), m(c2), m(end)),
        other => other,
    }
}

/// Whether boss face `f` keeps inside its footprint's column (module docs): a wall a plane,
/// a cylinder or a NURBS extruded along `up`, or a cone about it, the only wall, narrowing away from the support; any other face a
/// plane square to `up` bounded by walls and such planes alone.
fn inside_column(
    body: &Brep,
    f: FaceId,
    walls: &BTreeSet<FaceId>,
    up: Vec3,
    frame: &Frame,
    reach: f64,
    zone: f64,
) -> bool {
    let Some(face) = body.face(f) else {
        return false;
    };
    // an angle read within the zone over the footprint's size
    let tilt = zone / reach.max(zone);
    let along = |z: Vec3| z.cross(up).length() <= tilt;
    match face.surface() {
        Surface::Plane(p) => {
            let z: Vec3 = p.frame().z().into();
            if walls.contains(&f) {
                z.dot(up).abs() <= tilt
            } else {
                along(z)
            }
        }
        Surface::Cylinder(c) => walls.contains(&f) && along(c.frame().z().into()),
        // a wall the Boolean makes as a NURBS swept along `up` (an elliptic wall)
        Surface::Nurbs(n) => walls.contains(&f) && swept_along(n, along),
        Surface::Cone(c) => {
            // The one wall of its foot or mouth, all the way round: the feature is on the axis's side
            // of it. Beside other walls it may be on the far side (a tongue left in a slot's end),
            // and then the feature widens where the cone narrows: not told.
            if !walls.contains(&f) || walls.len() > 1 || !along(c.frame().z().into()) {
                return false;
            }
            // narrowing away from the support: its apex on the side of the support's plane the
            // face lies on. The radius only falls from the mouth to there, so no point of the face
            // is farther from the axis than the rim, inside its edges either (a closed exit's
            // vertex is not its deepest point). One that widens at all is not told.
            let height = |p: Point3| (p - frame.origin()).dot(up);
            let far = face
                .uses()
                .map(|u| height(u.start().point()))
                .fold(0.0, |a: f64, h| if h.abs() > a.abs() { h } else { a });
            far.abs() > zone && height(c.pole().point) * far.signum() > 0.0
        }
        _ => false,
    }
}

/// Whether NURBS `n` is swept along a direction `along` accepts: a ruled net
/// ([`scx_nurbs_surface::NurbsSurface::ruling_pairs`], the reading `extrusion_axis` shares),
/// each ruling's two points of one weight and apart along that direction. Every point of it
/// is then a point of its first row's curve moved along the direction, so a wall standing on
/// the rim keeps over the rim. Unlike [`scx_nurbs_surface::NurbsSurface::extrusion_axis`] the
/// rulings need not be one translation, and are compared within the direction's tilt (a
/// Boolean's net carries rounding in its last bits, which the exact test refuses).
fn swept_along(n: &scx_nurbs_surface::NurbsSurface<3>, along: impl Fn(Vec3) -> bool) -> bool {
    let points = n.points();
    let weights = n.weights();
    let at = |(i, j): (usize, usize)| -> Option<(Point3, f64)> {
        let w = weights.map_or(Some(1.0), |w| w.get(i, j).copied())?;
        let p = points.get(i, j)?;
        Some((Point3::new(p[0], p[1], p[2]), w))
    };
    n.ruling_pairs().is_some_and(|pairs| {
        pairs.into_iter().all(|[p, q]| {
            at(p).zip(at(q)).is_some_and(|((a, wa), (b, wb))| {
                let d = b - a;
                let len = d.length();
                wa > 0.0 && (wa - wb).abs() <= 1e-12 * wa && len > 0.0 && along(d * (1.0 / len))
            })
        })
    })
}

/// The cuts' voids ([`opened_void`]), with the changes from the body without the cuts and the
/// body with them (operand 1) to it, and the work spent.
struct Void {
    body: Brep,
    changes: Changes,
    work: u64,
}

/// How far a cut's void is run out past its mouth, in zones: past what two places of one body
/// may lie apart, so no face of the round grazes the void's end. What of the part stands
/// nearer than that over the mouth is left out of it ([`clear_of`]).
const PAST_MOUTH: f64 = 64.0;

/// The voids of the cuts, `without \ body` (`without` being `body` with the cuts filled), each
/// with its mouth moved out of the material by [`PAST_MOUTH`] zones, its walls running on to
/// it, less what else of the part stands in that run. Taking these from the `round` of
/// `without` takes the cuts alone: a void lies inside `without`, and its run past the mouth
/// meets neither `without` nor what the blend added to it. And the void's mouth lies on no
/// support, where the round's contact line would meet its rim in a tangent point (row PF7372).
///
/// `cuts` are the faces of `body` the blind cuts are made of.
///
/// # Errors
///
/// [`InsertError::Kept`] at `support` where a Boolean or the move does not finish.
fn opened_void(
    without: &Brep,
    body: &Brep,
    round: &Round<'_>,
    cuts: &[FaceId],
    support: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Void, InsertError> {
    let refuse = |cause: KeepError| InsertError::Kept {
        face: support,
        cause,
    };
    let void = boolean(without, body, BooleanOp::Subtract, cx)
        .map_err(|e| refuse(KeepError::Boolean(e)))?;
    let mouths = mouths(&void.body, &void.changes, cuts);
    let out = Length::from_mm(PAST_MOUTH * body.resolution().zone().mm());
    let moved = scx_local::move_faces(&void.body, &mouths, scx_local::Motion::Offset(out), cx)
        .map_err(|e| refuse(KeepError::Mouth(e)))?;
    // perf: SD91: the run is mostly told clear by its boxes, and the same body comes of the
    // Booleans below: they are 0.82G of 1.54G instructions for a hole down a shaft's wall
    let boxes = run_boxes(
        &void.body,
        &void.changes,
        &moved.body,
        &moved.changes,
        &mouths,
    );
    let clear = boxes.as_ref().is_some_and(|boxes| {
        boxes.iter().all(|(on, held)| {
            without.faces().all(|f| {
                f.id() == *on || f.bounding_box().is_some_and(|b| b.are_disjoint(held, 0.0))
            })
        })
    });
    let boxes: Option<Vec<Extent3d>> = boxes.map(|b| b.into_iter().map(|(_, b)| b).collect());
    // a round's own sheet lies inside `without` where it takes material: only what one adds can
    // stand in the run besides
    let filled = round.adds_in(without, boxes.as_deref(), cx)?;
    let mut open = Void {
        work: void.report.work + moved.report.work,
        changes: void.changes.then(moved.changes, &moved.body, |o| o),
        body: moved.body,
    };
    if clear && !filled {
        return Ok(open);
    }
    let run = boolean(&open.body, &void.body, BooleanOp::Subtract, cx)
        .map_err(|e| refuse(KeepError::Boolean(e)))?;
    open.work += run.report.work;
    for part in [(!clear).then_some(without), filled.then_some(round.body)]
        .into_iter()
        .flatten()
    {
        open = clear_of(open, &run.body, part, cx).map_err(|e| refuse(KeepError::Boolean(e)))?;
    }
    Ok(open)
}

/// For each of the `mouths` of `void` moved out in `moved`, the face of the part it lies on and
/// a box that holds the whole run between the two, off which that face's own surface keeps.
/// `None` where one is not told so.
///
/// The run is bounded by the mouth, the mouth moved, and the strips of the walls between them. On
/// a plane, a cylinder or a cone a point of a strip lies on a ruling, which ends in the strip's
/// own edge: on the one rim or the other, or on an edge between two walls, here straight from
/// rim to rim. So the box of the two mouths, being convex, holds the strips and what they bound. A
/// plane, or a cylinder the part is inside of, is left once by a ruling going out, so the
/// strips, and with them the run, lie outside it.
fn run_boxes(
    void: &Brep,
    from: &Changes,
    moved: &Brep,
    to: &Changes,
    mouths: &[FaceId],
) -> Option<Vec<(FaceId, Extent3d)>> {
    mouths
        .iter()
        .map(|&m| {
            // a face of the part keeps its id in the void, a piece split off it names it
            let on = match from.faces.origins(m) {
                None => from
                    .faces
                    .split
                    .iter()
                    .find(|s| s.pieces.contains(&m))
                    .map_or(m, |s| s.from),
                Some(os) => os.iter().find_map(|o| match *o {
                    Origin::Face(f) => Some(f),
                    Origin::Operand(op, Entity::Face(f)) if op.raw() == 0 => Some(f),
                    _ => None,
                })?,
            };
            let old = void.face(m)?;
            let mut now = to.faces.kept(m).into_iter().filter_map(|f| moved.face(f));
            let (Some(new), None) = (now.next(), now.next()) else {
                return None;
            };
            let out = match (old.surface(), new.surface()) {
                (Surface::Plane(_), Surface::Plane(_)) => true,
                (Surface::Cylinder(a), Surface::Cylinder(b)) => b.radius().mm() > a.radius().mm(),
                _ => false,
            };
            if !out || old.uses().count() != new.uses().count() {
                return None;
            }
            let rim: BTreeSet<_> = new.uses().map(|u| u.edge().id()).collect();
            let ends: BTreeSet<_> = new.uses().map(|u| u.start().id()).collect();
            for wall in rim
                .iter()
                .filter_map(|&e| moved.edge(e))
                .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
                .filter(|&f| f != new.id())
            {
                let wall = moved.face(wall)?;
                let ruled = matches!(
                    wall.surface(),
                    Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
                );
                let straight = wall
                    .uses()
                    .filter(|u| !rim.contains(&u.edge().id()))
                    .filter(|u| ends.contains(&u.start().id()) || ends.contains(&u.end().id()))
                    .all(|u| {
                        matches!(
                            u.edge().shape(),
                            EdgeShape::Curve {
                                curve: Curve::Line(_),
                                ..
                            }
                        )
                    });
                if !ruled || !straight {
                    return None;
                }
            }
            Some((on, old.bounding_box()?.union(new.bounding_box()?)))
        })
        .collect()
}

/// The mouths of the voids `void` = `without \ body` (`c` its changes) of the cuts whose faces in
/// `body` (operand 1) are `cuts`: of each piece one of those faces bounds, the faces that come
/// from `without` alone. `void` lies inside `without`, so such a face is a place of `without`'s
/// own boundary the cut opens, its outside the air there; a piece of another feature's void (a
/// through cut's plug) is not run out.
fn mouths(void: &Brep, c: &Changes, cuts: &[FaceId]) -> Vec<FaceId> {
    let from = |f: FaceId, is: &dyn Fn(&Origin) -> bool| {
        c.faces.origins(f).is_some_and(|os| os.iter().any(is))
    };
    let of_cut = |o: &Origin| matches!(*o, Origin::Operand(op, Entity::Face(f)) if op.raw() == 1 && cuts.contains(&f));
    let of_body = |o: &Origin| matches!(*o, Origin::Operand(op, _) if op.raw() == 1);
    let inside = |f: scx_brep::Face<'_>| {
        [FaceSide::Front, FaceSide::Back]
            .map(|s| f.shell(s).region())
            .into_iter()
            .find(|r| r.is_solid())
            .map(scx_brep::Region::id)
    };
    let held: BTreeSet<scx_brep::RegionId> = void
        .faces()
        .filter(|f| from(f.id(), &of_cut))
        .filter_map(inside)
        .collect();
    void.faces()
        .filter(|&f| !from(f.id(), &of_body) && inside(f).is_some_and(|r| held.contains(&r)))
        .map(scx_brep::Face::id)
        .collect()
}

/// `open` less what of `part` stands in its `run` past the mouths, by the Boolean, so exactly: a
/// shelf over the mouth nearer than the run is long, another solid, a wall beside a mouth the
/// cut's walls lean towards.
fn clear_of(open: Void, run: &Brep, part: &Brep, cx: &mut Cx<'_>) -> Result<Void, BooleanError> {
    let met = boolean(run, part, BooleanOp::Intersect, cx)?;
    let work = open.work + met.report.work;
    if !met.body.regions().any(scx_brep::Region::is_solid) {
        return Ok(Void { work, ..open });
    }
    let less = boolean(&open.body, &met.body, BooleanOp::Subtract, cx)?;
    // the faces the part leaves on it are no face of a cut
    let left = operand_origins(less.changes, |_| vec![Origin::Free]);
    Ok(Void {
        work: work + less.report.work,
        changes: open.changes.then(left, &less.body, |o| o),
        body: less.body,
    })
}

/// The round of a body and what made it.
struct Round<'a> {
    body: &'a Brep,
    asks: &'a [BlendAsk],
    made: &'a [MadeFace],
    fills: &'a [crate::MadeFill],
}

impl Round<'_> {
    /// Whether what the round adds to `without`, the body it was made on, may stand in `run`: a
    /// face made on an edge of it that is not convex, or a corner's fill, whose box meets one of
    /// `run`, the boxes that hold it (`None`: not known, so any may).
    ///
    /// # Errors
    ///
    /// A spent budget and a stop, from reading an edge.
    fn adds_in(
        &self,
        without: &Brep,
        run: Option<&[Extent3d]>,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let near = |f: FaceId| {
            let b = self.body.face(f).and_then(scx_brep::Face::bounding_box);
            b.zip(run)
                .is_none_or(|(b, run)| run.iter().any(|w| !b.are_disjoint(w, 0.0)))
        };
        if self
            .fills
            .iter()
            .flat_map(crate::MadeFill::faces)
            .any(|&f| near(f))
        {
            return Ok(true);
        }
        let mut budget = cx.budget();
        for m in self.made.iter().filter(|m| near(m.face)) {
            let size = self.asks.get(m.ask).map_or(0.0, |a| a.size.scale().mm());
            let bend = crate::plan::character(without, m.edge, size, &mut budget, cx.stop)
                .map_err(InsertError::Plan)?;
            if !matches!(bend, Character::Sharp(Bend::Convex)) {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// `body` with `asks` blended and the features of `kept` kept (module docs).
///
/// # Errors
///
/// [`InsertError::Kept`] where a step does not finish, and [`blend_step`]'s errors of the body
/// without the features.
pub(crate) fn blend_kept(
    body: &Brep,
    asks: &[BlendAsk],
    kept: &Kept,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let first = kept
        .features
        .first()
        .map_or(FaceId::from_raw(0), |f| f.support);
    let refuse = |face: FaceId| move |cause: KeepError| InsertError::Kept { face, cause };
    let gone: Vec<FaceId> = kept.features.iter().flat_map(|f| f.faces.clone()).collect();
    let deleted = scx_local::delete_faces(body, &gone, cx)
        .map_err(|e| refuse(first)(KeepError::Delete(e)))?;
    let Blended {
        done,
        mut made,
        mut fills,
    } = blend_step(&deleted.body, asks, opts, cx)?;
    let mut work = done.report.work;
    let mut changes = deleted.changes.then(done.changes, &done.body, |o| o);
    let mut at = done.body;
    let live = |r0: &Brep, e: Entity| -> Origin {
        let here = match e {
            Entity::Face(f) => r0.face(f).is_some().then_some(Origin::Face(f)),
            Entity::Edge(g) => r0.edge(g).is_some().then_some(Origin::Edge(g)),
            Entity::Vertex(v) => r0.vertex(v).is_some().then_some(Origin::Vertex(v)),
            _ => None,
        };
        here.unwrap_or(Origin::Free)
    };
    // the cuts: what is left of the round in the body
    let blind = |f: &&Feature| f.column.is_none() && f.through.is_none();
    if kept.features.iter().any(|f| blind(&f)) {
        let face = kept
            .features
            .iter()
            .find(blind)
            .map_or(first, |f| f.support);
        let cuts: Vec<FaceId> = kept
            .features
            .iter()
            .filter(blind)
            .flat_map(|f| f.faces.clone())
            .collect();
        // perf: SD91: three Booleans' worth of work for a cut (its void, the void's mouth moved,
        // the round less it). Instructions of the whole op under Sample, R0 ∩ B before row
        // PF7372 -> now (the pin): a hole down a wall in a rim round's band 0.279G -> 0.729G
        // (0.749G), one down the top 0.200G -> 0.199G (the pin refuses it), one in a straight
        // round's band 0.104G -> 0.100G (0.181G); under a law round 7 -> 9 10.81G -> 6.33G
        // (0.568G), astride a law round 0.2 -> 12.2's contact line 17.88G -> 8.36G (0.608G). The
        // hole down the wall is dearer because the void has two traced sections of its own: its
        // mouth on the shaft, and that mouth moved out
        let Void {
            body: void,
            changes: of_void,
            work: spent,
        } = opened_void(
            &deleted.body,
            body,
            &Round {
                body: &at,
                asks,
                made: &made,
                fills: &fills,
            },
            &cuts,
            face,
            cx,
        )?;
        let step = boolean(&at, &void, BooleanOp::Subtract, cx)
            .map_err(|e| refuse(face)(KeepError::Boolean(e)))?;
        // the void's entities stand for the body's they came from, where the round left them
        let of_body = |e: Entity| -> Vec<Origin> {
            let created = match e {
                Entity::Face(x) => of_void.faces.origins(x),
                Entity::Edge(x) => of_void.edges.origins(x),
                Entity::Vertex(x) => of_void.vertices.origins(x),
                _ => None,
            };
            created.map_or_else(
                || vec![Origin::Free],
                |os| {
                    os.iter()
                        .map(|o| match *o {
                            Origin::Operand(op, x) if op.raw() == 1 => live(&at, x),
                            _ => Origin::Free,
                        })
                        .collect()
                },
            )
        };
        let mapped = operand_origins(step.changes, of_body);
        work += spent + step.report.work;
        carry_made(&mut made, &mut fills, &mapped, &step.body);
        changes = changes.then(mapped, &step.body, |o| o);
        at = step.body;
    }
    // the bosses: each with the column under its footprint
    let reaching = |m: &MadeFace, support: FaceId| {
        body.edge(m.edge)
            .is_some_and(|e| e.fins().any(|f| f.face == support))
    };
    // the bosses alone, by the body's own ids: the body less the body without its features
    let mut stood: Option<Brep> = None;
    let mut unbossed: Option<Brep> = None;
    for f in &kept.features {
        let Some(Column {
            frame,
            segs,
            footbox,
            walls,
            over,
            slopes,
        }) = &f.column
        else {
            continue;
        };
        let up: Vec3 = frame.z().into();
        let o = frame.origin();
        let depth_of = |b: Extent3d| {
            corners(b)
                .into_iter()
                .map(|c| (o - c).dot(up))
                .fold(0.0, f64::max)
        };
        let mut sheet = scx_num::extent3d::Hull3d::EMPTY;
        for m in made.iter().filter(|m| reaching(m, f.support)) {
            if let Some(b) = at.face(m.face).and_then(scx_brep::Face::bounding_box) {
                sheet.add_extent(b);
            }
        }
        let Some(sheet) = sheet.finish() else {
            continue;
        };
        let depth = depth_of(sheet) + sheet.max_length();
        let whole = body.bounding_box().unwrap_or(sheet);
        let height = corners(whole)
            .into_iter()
            .map(|c| (c - o).dot(up))
            .fold(0.0, f64::max)
            + whole.max_length();
        // a boss with leaning sides: itself, its foot moved down past the blend
        let sloped = match slopes {
            None => None,
            Some(s) => {
                let alone = if let Some(alone) = stood.take() {
                    alone
                } else {
                    let alone = boolean(body, &deleted.body, BooleanOp::Subtract, cx)
                        .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
                    work += alone.report.work;
                    alone.body
                };
                let boss = carried_boss(&alone, s, frame, depth_of(sheet), f.support, cx)?;
                stood = Some(alone);
                Some(boss)
            }
        };
        // the column's box, and the rounds that do not roll on the support kept clear of it
        let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
        let rect_at = |[x0, y0, x1, y1]: [f64; 4], h: f64| {
            [[x0, y0], [x1, y0], [x1, y1], [x0, y1]].map(|[a, b]| o + x * a + y * b + up * h)
        };
        let column_box = match over {
            _ if sloped.is_some() => sloped.as_ref().and_then(|c| c.body.bounding_box()),
            None => Extent3d::hull(
                corners(*footbox)
                    .into_iter()
                    .flat_map(|c| [c - up * depth, c + up * height]),
            ),
            Some(r) => Extent3d::hull(
                corners(*footbox)
                    .into_iter()
                    .map(|c| c - up * depth)
                    .chain(rect_at(*r, 0.0))
                    .chain(rect_at(*r, height)),
            ),
        };
        if let Some(cb) = column_box
            && let Some(other) = made.iter().filter(|m| !reaching(m, f.support)).find(|m| {
                at.face(m.face)
                    .and_then(scx_brep::Face::bounding_box)
                    .is_some_and(|b| !b.are_disjoint(&cb, 0.0))
            })
        {
            return Err(refuse(f.support)(KeepError::OtherRound {
                face: other.face,
            }));
        }
        let mut plugs = None;
        let (mut column, cap) = if let Some(c) = sloped {
            plugs = c.plugs;
            (c.body, Some(c.cap))
        } else {
            let region = Region::new(segs.clone(), Vec::new(), cx.doc.resolution())
                .map_err(|e| refuse(f.support)(KeepError::Make(e.into())))?;
            let top = if over.is_some() { 0.0 } else { height };
            let span = Span::new(Length::from_mm(-depth), Length::from_mm(top));
            let made = extrude(&region, frame, span, cx)
                .map_err(|e| refuse(f.support)(KeepError::Make(e)))?;
            (made.body, None)
        };
        if let (Some([x0, y0, x1, y1]), None) = (*over, cap) {
            // the prism over the support holding the boss, on the footprint's column below
            let [a, b, c, d] =
                [[x0, y0], [x1, y0], [x1, y1], [x0, y1]].map(|[u, v]| Point2::new(u, v));
            let sides = vec![
                Segment::line(a, b),
                Segment::line(b, c),
                Segment::line(c, d),
                Segment::line(d, a),
            ];
            let rect = Region::new(sides, Vec::new(), cx.doc.resolution())
                .map_err(|e| refuse(f.support)(KeepError::Make(e.into())))?;
            let span = Span::new(Length::from_mm(0.0), Length::from_mm(height));
            let prism = extrude(&rect, frame, span, cx)
                .map_err(|e| refuse(f.support)(KeepError::Make(e)))?
                .body;
            let joined = boolean(&column, &prism, BooleanOp::Union, cx)
                .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
            work += joined.report.work;
            column = joined.body;
        }
        // perf: SD92: a boss with a polynomial NURBS footprint makes NURBS walls on both the
        // boss and its column; these two Booleans then cost 47.7G instructions for the 4-span
        // spline boss under a round r 8 (main refused it at 0.325G; pin figure owed)
        let tool = if let Some(s) = slopes {
            // a part with its bosses gone, so no wall of the carried boss is a wall of it
            let part = match &unbossed {
                Some(part) => part,
                None => unbossed.insert(without_bosses(body, &deleted.body, kept, cx)?),
            };
            let (tool, spent) = boss_and_under(
                part,
                (&column, column.bounding_box().unwrap_or(whole)),
                frame,
                cx,
            )
            .map_err(refuse(f.support))?;
            work += spent;
            let told = piece_at_foot(body, &tool.body, &s.rim, f.support, cx)?;
            match (told, &plugs) {
                // a bore that ends on the support is open down to it
                (Some(held), Some(plugs)) => {
                    let open = boolean(&held, plugs, BooleanOp::Subtract, cx)
                        .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
                    work += open.report.work;
                    let bored = operand_origins(open.changes, |_| vec![Origin::Free]);
                    Some(Kit {
                        changes: tool.changes.then(bored, &open.body, |o| o),
                        body: open.body,
                    })
                }
                (told, _) => told.map(|body| Kit { body, ..tool }),
            }
        } else {
            let done = boolean(body, &column, BooleanOp::Intersect, cx)
                .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
            work += done.report.work;
            let mut tool = Kit {
                body: done.body,
                changes: done.changes,
            };
            // past a gap in the part the column holds nothing of what the boss stands on
            if tool.body.regions().filter(|r| r.is_solid()).count() > 1 {
                with_boss(&tool.body, walls, &tool.changes, cx)?.map(|body| {
                    tool.body = body;
                    tool
                })
            } else {
                Some(tool)
            }
        };
        let tool = tool.ok_or_else(|| {
            refuse(f.support)(KeepError::SidesNotTold {
                support: f.support,
                sides: walls.clone(),
            })
        })?;
        let step = boolean(&at, &tool.body, BooleanOp::Union, cx)
            .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
        if let (Some(cap), Some(s)) = (cap, slopes) {
            // the sides close where nothing is left of the face moved down
            let left = from_tool(&step.changes, &from_tool(&tool.changes, &[cap]));
            if left.iter().any(|&g| step.body.face(g).is_some()) {
                return Err(refuse(f.support)(s.open(f.support, None)));
            }
        }
        work += step.report.work;
        // the tool's entities stand for the body's they came from, where the round left them. A part
        // less its bosses may have ids of its own, which name nothing here
        let ours = |e: Entity| {
            let has = match e {
                Entity::Face(x) => body.face(x).is_some(),
                Entity::Edge(x) => body.edge(x).is_some(),
                Entity::Vertex(x) => body.vertex(x).is_some(),
                _ => false,
            };
            if has { live(&at, e) } else { Origin::Free }
        };
        let of_tool = |e: Entity| -> Vec<Origin> {
            let created = match e {
                Entity::Face(x) => tool.changes.faces.origins(x),
                Entity::Edge(x) => tool.changes.edges.origins(x),
                Entity::Vertex(x) => tool.changes.vertices.origins(x),
                _ => None,
            };
            match created {
                Some(os) => os
                    .iter()
                    .map(|o| match o {
                        Origin::Face(x) => ours(Entity::Face(*x)),
                        Origin::Edge(x) => ours(Entity::Edge(*x)),
                        Origin::Vertex(x) => ours(Entity::Vertex(*x)),
                        _ => Origin::Free,
                    })
                    .collect(),
                None => vec![ours(e)],
            }
        };
        let mapped = operand_origins(step.changes, of_tool);
        carry_made(&mut made, &mut fills, &mapped, &step.body);
        changes = changes.then(mapped, &step.body, |o| o);
        at = step.body;
    }
    // what the deletion filled of cuts that go out past their footprint
    if let Some(f) = kept
        .features
        .iter()
        .find(|f| matches!(&f.through, Some(t) if t.undercut))
    {
        // perf: two Booleans more, only for such cuts
        let filled = boolean(&deleted.body, body, BooleanOp::Subtract, cx)
            .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
        let step = boolean(&at, &filled.body, BooleanOp::Subtract, cx)
            .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
        work += filled.report.work + step.report.work;
        let mapped = operand_origins(step.changes, |_| vec![Origin::Free]);
        carry_made(&mut made, &mut fills, &mapped, &step.body);
        changes = changes.then(mapped, &step.body, |o| o);
        at = step.body;
    }
    // the cuts under a fill: the round less its fill in each cut's prism, `R0 \ (C \ B)`
    for f in &kept.features {
        let Some(Through { frame, segs, .. }) = &f.through else {
            continue;
        };
        let o = frame.origin();
        let up: Vec3 = frame.z().into();
        // the prism's furthest run, past the round and the body each way
        let Some(whole) = at
            .bounding_box()
            .into_iter()
            .chain(body.bounding_box())
            .reduce(Extent3d::union)
        else {
            continue;
        };
        let reach = corners(whole)
            .into_iter()
            .map(|c| (c - o).dot(up).abs())
            .fold(0.0, f64::max)
            + whole.max_length();
        // on the fill's side the prism ends past the fills of the rounds that roll on the
        // support, not past the body: the pin sections only their sheets by the cut's walls,
        // and a round on another face across the air the cut opens into keeps its fill
        // (row PF5094: a hole through a window's floor under the floor corner's round, the
        // ceiling corner above it rounded too). Heights are read in the support's frame
        // ([`fill_heights`]), so the prism's end does not hang on how the part is turned. On
        // the body's side it ends past the cut's exit, short of any other round's fill there
        // (row PF5607: a bore through a shelf between two windows, both floor corners rounded).
        // the cut's healed exit: the faces its walls' neighbours other than the support (and
        // any face made from a wall) went to in the blend; deleting the walls healed them
        // over the cut, the plug's far side (row PF5607)
        let mut exits: Vec<FaceId> = Vec::new();
        for &w in &f.faces {
            let Some(wall) = body.face(w) else { continue };
            let near = wall
                .loops()
                .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
                .filter_map(|e| body.edge(e))
                .flat_map(|e| e.fins().map(|fin| fin.face).collect::<Vec<_>>())
                .filter(|&n| n != f.support && !gone.contains(&n))
                .chain([w]);
            for n in near {
                for g in changes.faces.kept(n) {
                    if at.face(g).is_some() && !exits.contains(&g) {
                        exits.push(g);
                    }
                }
            }
        }
        let Heights { fill, inward, sign } =
            fill_heights(body, &at, &made, f, &exits, reach, cx).map_err(refuse(f.support))?;
        let span = if sign > 0.0 {
            Span::new(Length::from_mm(-inward), Length::from_mm(fill))
        } else {
            Span::new(Length::from_mm(-fill), Length::from_mm(inward))
        };
        let region = Region::new(segs.clone(), Vec::new(), cx.doc.resolution())
            .map_err(|e| refuse(f.support)(KeepError::Make(e.into())))?;
        let column = extrude(&region, frame, span, cx)
            .map_err(|e| refuse(f.support)(KeepError::Make(e)))?
            .body;
        // perf: SD302: the walls' delete, the blend without them and these two Booleans take
        // the edge-contact round r 3 over a hole through its floor from 40.82M (main, the hole
        // bridged) to 172.13M instructions (4.2x; pin figure not measured); trimming the round
        // at the cut's walls directly would save the Booleans
        let tool = boolean(&column, body, BooleanOp::Subtract, cx)
            .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
        let step = boolean(&at, &tool.body, BooleanOp::Subtract, cx)
            .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
        work += tool.report.work + step.report.work;
        // the cut's walls continued through the fill are new faces
        let mapped = operand_origins(step.changes, |_| vec![Origin::Free]);
        carry_made(&mut made, &mut fills, &mapped, &step.body);
        changes = changes.then(mapped, &step.body, |o| o);
        at = step.body;
    }
    let report = reported(&at, work);
    Ok(Blended::new(Done::new(at, changes, report), made, fills))
}

impl Slopes {
    /// The refusal of these sides.
    fn open(&self, support: FaceId, why: Option<LocalError>) -> KeepError {
        KeepError::SidesDoNotClose {
            support,
            sides: self.walls.clone(),
            why: why.map(Box::new),
        }
    }

    /// The refusal of these sides where they are not told apart.
    fn unsure(&self, support: FaceId) -> KeepError {
        KeepError::SidesNotTold {
            support,
            sides: self.walls.clone(),
        }
    }
}

/// The faces of a Boolean's result that came from its tool's `faces`.
fn from_tool(c: &Changes, faces: &[FaceId]) -> Vec<FaceId> {
    let named = |o: &Origin| matches!(*o, Origin::Operand(op, Entity::Face(f)) if op.raw() == 1 && faces.contains(&f));
    c.faces
        .created
        .iter()
        .filter(|(_, os)| os.iter().any(named))
        .map(|(f, _)| *f)
        .collect()
}

/// The piece of `part` that holds what is left of the body's faces `walls`, the changes from the
/// body being `c`: `None` where none is left or they lie on several pieces, so which one the boss
/// stands on is not told, or where the piece touches another.
fn with_boss(
    part: &Brep,
    walls: &[FaceId],
    c: &Changes,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let held: BTreeSet<scx_brep::RegionId> = walls
        .iter()
        .flat_map(|&w| c.faces.kept(w))
        .filter_map(|w| part.face(w))
        .flat_map(|w| [FaceSide::Front, FaceSide::Back].map(|s| w.shell(s).region()))
        .filter(|r| r.is_solid())
        .map(scx_brep::Region::id)
        .collect();
    let mut held = held.into_iter();
    match (held.next(), held.next()) {
        (Some(one), None) => crate::carry_on::piece(part, one, cx),
        _ => Ok(None),
    }
}

/// What a boss puts back: the body, and its changes from the part.
struct Kit {
    body: Brep,
    changes: Changes,
}

/// `body` with the bosses of `kept` gone and its cuts there, by the body's ids: `bare`, `body`
/// without any feature, where none is a cut.
///
/// # Errors
///
/// [`InsertError::Kept`] where the bosses' faces are not deleted.
fn without_bosses(
    body: &Brep,
    bare: &Brep,
    kept: &Kept,
    cx: &mut Cx<'_>,
) -> Result<Brep, InsertError> {
    let bosses = || kept.features.iter().filter(|f| f.column.is_some());
    let Some(first) = bosses().next() else {
        return Ok(bare.clone());
    };
    if bosses().count() == kept.features.len() {
        return Ok(bare.clone());
    }
    let gone: Vec<FaceId> = bosses().flat_map(|f| f.faces.clone()).collect();
    match scx_local::delete_faces(body, &gone, cx) {
        Ok(done) => Ok(done.body),
        Err(e) => Err(InsertError::Kept {
            face: first.support,
            cause: KeepError::Delete(e),
        }),
    }
}

/// The boss `carried` ([`carried_boss`]) above its support and, below it, what of `part` (the body
/// less its bosses) lies inside its sides, with the changes from `part`: `carried` met with `part`
/// grown by a block above the support that holds the boss. The block hides nothing of `carried`, and
/// the two operands share no wall, so where the drawing cut the boss's outline does not matter
/// (row `PF7357`). `held` holds `carried`.
///
/// # Errors
///
/// The block's and the Booleans'.
fn boss_and_under(
    part: &Brep,
    (carried, held): (&Brep, Extent3d),
    frame: &Frame,
    cx: &mut Cx<'_>,
) -> Result<(Kit, u64), KeepError> {
    // as little of the part beside the boss as its box leaves
    let spare = held.max_length() / 8.0;
    let mut span = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    for c in corners(held) {
        let w = c - frame.origin();
        for (s, axis) in span.iter_mut().zip([frame.x(), frame.y(), frame.z()]) {
            let at = w.dot(axis.into());
            grow(s, at - spare, at + spare);
        }
    }
    let [[x0, x1], [y0, y1], [_, top]] = span;
    let [a, b, c, d] = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]].map(|[u, v]| Point2::new(u, v));
    let sides = vec![
        Segment::line(a, b),
        Segment::line(b, c),
        Segment::line(c, d),
        Segment::line(d, a),
    ];
    let rect = Region::new(sides, Vec::new(), cx.doc.resolution())
        .map_err(|e| KeepError::Make(e.into()))?;
    let up = Span::new(Length::from_mm(0.0), Length::from_mm(top));
    let block = extrude(&rect, frame, up, cx).map_err(KeepError::Make)?.body;
    let grown = boolean(part, &block, BooleanOp::Union, cx).map_err(KeepError::Boolean)?;
    let met =
        boolean(&grown.body, carried, BooleanOp::Intersect, cx).map_err(KeepError::Boolean)?;
    let work = grown.report.work + met.report.work;
    let changes =
        operand_origins(grown.changes, |_| vec![Origin::Free]).then(met.changes, &met.body, |o| o);
    Ok((
        Kit {
            body: met.body,
            changes,
        },
        work,
    ))
}

/// Of `tool` ([`boss_and_under`]), the piece the boss stands on, the one its foot's edges in `body`
/// lie on the side of: past a gap in the part the carried sides hold other pieces. `None` where the
/// foot lies on none or on several.
///
/// # Errors
///
/// A spent budget or a stop.
fn piece_at_foot(
    body: &Brep,
    tool: &Brep,
    rim: &[scx_brep::EdgeId],
    support: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    if tool.regions().filter(|r| r.is_solid()).count() < 2 {
        return Ok(Some(tool.clone()));
    }
    let mut held = None;
    let mut budget = cx.budget();
    for &e in rim {
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape)
        else {
            continue;
        };
        let p = curve.point(0.5 * (interval.min() + interval.max()));
        let side = match scx_bodyq::classify_point(tool, p, &mut budget, cx.stop) {
            Ok(scx_bodyq::PointClass::On(Entity::Face(f))) => f,
            Ok(_) => return Ok(None),
            Err(e) => match e.kind() {
                kind @ (ErrorKind::Exhausted | ErrorKind::Cancelled) => {
                    return Err(crate::carry_on::stopped(kind, cx));
                }
                ErrorKind::Defect => {
                    return Err(InsertError::Kept {
                        face: support,
                        cause: KeepError::Unbounded {
                            support,
                            why: Some(e),
                        },
                    });
                }
                _ => return Ok(None),
            },
        };
        let solid = tool
            .face(side)
            .into_iter()
            .flat_map(|f| [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).region()))
            .find(|r| r.is_solid())
            .map(scx_brep::Region::id);
        if solid.is_none() || held.is_some_and(|h| solid != Some(h)) {
            return Ok(None);
        }
        held = solid;
    }
    match held {
        Some(one) => crate::carry_on::piece(tool, one, cx),
        None => Ok(None),
    }
}

/// Whether the sides `walls` of `boss`, carried on, are proved to keep clear of each other but at
/// the edges they share, and none of them to turn over its own edge.
///
/// # Errors
///
/// A spent budget or a stop.
fn sides_clear(boss: &Brep, walls: &[FaceId], cx: &mut Cx<'_>) -> Result<Clear, InsertError> {
    let of = |f: FaceId| walls.contains(&f);
    let loops = scx_check::loops_cross(boss, cx).map_err(crate::room::lift)?;
    let crossed = loops.list.iter().any(|f| match *f {
        Finding::LoopsCross { face, .. } | Finding::EdgesOverlap { face, .. } => of(face),
        _ => false,
    });
    if crossed {
        return Ok(Clear::Meet);
    }
    let mut unsure = loops.undecided.iter().any(|u| match *u {
        Undecided::LoopsCross { face, .. } => of(face),
        _ => true,
    });
    if walls.len() > 1 {
        let pairs: BTreeSet<_> = walls
            .iter()
            .flat_map(|&a| walls.iter().map(move |&b| (a, b)))
            .filter(|(a, b)| a < b)
            .collect();
        let met = scx_check::faces_cross_of(boss, &pairs, cx).map_err(crate::room::lift)?;
        if !met.list.is_empty() {
            return Ok(Clear::Meet);
        }
        unsure |= !met.undecided.is_empty();
    }
    Ok(if unsure { Clear::Unsure } else { Clear::Yes })
}

/// [`sides_clear`]'s answer.
enum Clear {
    /// Proved clear.
    Yes,
    /// Two sides meet, or one crosses itself.
    Meet,
    /// Not decided.
    Unsure,
}

/// `boss`, cut off at its foot by the face `cap`, with the pockets that open there filled: a bore
/// down to the support has its floor there, so its wall is no side to carry on, and what lies below
/// that floor stays with the rest under the boss. The filled boss is proved to hold all of the boss.
/// With what filled them, if any: the bore is open above its floor.
fn foot_filled(
    boss: Brep,
    cap: FaceId,
    s: &Slopes,
    support: FaceId,
    cx: &mut Cx<'_>,
) -> Result<(Brep, FaceId, Option<Brep>), InsertError> {
    let refuse = |cause| InsertError::Kept {
        face: support,
        cause,
    };
    let pockets: BTreeSet<FaceId> = boss
        .face(cap)
        .into_iter()
        .flat_map(|f| f.loops().collect::<Vec<_>>())
        .filter(|l| !l.uses().any(|u| s.rim.contains(&u.edge().id())))
        .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        .filter_map(|e| boss.edge(e))
        .flat_map(|e| e.fins().map(|fin| fin.face).collect::<Vec<_>>())
        .filter(|&f| f != cap)
        .collect();
    if pockets.is_empty() {
        return Ok((boss, cap, None));
    }
    let pockets: Vec<FaceId> = pockets.into_iter().collect();
    let filled = scx_local::delete_faces(&boss, &pockets, cx)
        .map_err(|e| refuse(s.open(support, Some(e))))?;
    let lost = boolean(&boss, &filled.body, BooleanOp::Subtract, cx)
        .map_err(|e| refuse(KeepError::Boolean(e)))?;
    let cap = filled.changes.faces.kept(cap).first().copied();
    match cap {
        Some(cap) if !lost.body.regions().any(scx_brep::Region::is_solid) => {
            let plugs = boolean(&filled.body, &boss, BooleanOp::Subtract, cx)
                .map_err(|e| refuse(KeepError::Boolean(e)))?;
            Ok((filled.body, cap, Some(plugs.body)))
        }
        _ => Err(refuse(s.unsure(support))),
    }
}

/// A boss with its foot moved down ([`carried_boss`]).
struct Carried {
    body: Brep,
    /// The face it was cut off by.
    cap: FaceId,
    /// What fills the pockets that opened at its foot, above the support ([`foot_filled`]).
    plugs: Option<Brep>,
}

/// The boss with the sides `s` out of `alone` (the body's bosses, by the body's own ids), the
/// face it was cut off by moved down so far that its sides, each on its own surface, run past
/// `reach` below the foot, or to just short of where they come together.
fn carried_boss(
    alone: &Brep,
    s: &Slopes,
    frame: &Frame,
    reach: f64,
    support: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Carried, InsertError> {
    let refuse = |why| InsertError::Kept {
        face: support,
        cause: s.open(support, why),
    };
    let unsure = || InsertError::Kept {
        face: support,
        cause: s.unsure(support),
    };
    let boss = with_boss(alone, &s.walls, &Changes::default(), cx)?.ok_or_else(unsure)?;
    let cap = s
        .rim
        .iter()
        .filter_map(|&e| boss.edge(e))
        .flat_map(|e| e.fins().map(|fin| fin.face).collect::<Vec<_>>())
        .find(|f| !s.walls.contains(f))
        .ok_or_else(|| refuse(None))?;
    let (boss, cap, plugs) = foot_filled(boss, cap, s, support, cx)?;
    let past = reach * (1.0 + 1.0 / 8.0);
    let depth = s
        .meet
        .map_or(past, |meet| past.min(meet * (1.0 - 1.0 / 1024.0)));
    let up: Vec3 = frame.z().into();
    let down = scx_local::Motion::Translate(up * -depth);
    let moved =
        scx_local::move_faces_unread(&boss, &[cap], down, cx).map_err(|e| refuse(Some(e)))?;
    let cap = moved
        .changes
        .faces
        .kept(cap)
        .first()
        .copied()
        .ok_or_else(|| refuse(None))?;
    let walls: Vec<FaceId> = s
        .walls
        .iter()
        .flat_map(|&w| moved.changes.faces.kept(w))
        .collect();
    let zone = moved.body.resolution().zone().mm();
    let mut budget = cx.budget();
    // what the blend leaves of the sides ends within `reach`, short of the face moved down
    let used = depth.min(reach);
    for face in walls.iter().filter_map(|&w| moved.body.face(w)) {
        if !crate::side_strip::clear_of_itself(&face, frame, used, zone, &mut budget, cx)? {
            return Err(unsure());
        }
    }
    match sides_clear(&moved.body, &walls, cx)? {
        Clear::Yes => Ok(Carried {
            body: moved.body,
            cap,
            plugs,
        }),
        Clear::Meet => Err(refuse(None)),
        Clear::Unsure => Err(unsure()),
    }
}

/// How far the fills of the rounds rolling on a through cut's support reach along its normal
/// (`fill`, from the support's plane), and which way that is (`sign`, `+1` along the frame's
/// `z`): [`blend_kept`]'s prism ends there on the fill's side (row PF5094); and where it ends
/// on the body's side (`inward`, behind the plane): past the cut's exit, short of any other
/// round's fill (row PF5607).
struct Heights {
    fill: f64,
    inward: f64,
    sign: f64,
}

/// [`Heights`] of `f`'s through cut, read in its frame: the blended body `at` and the body
/// `body` are moved into the frame (a rigid motion, kept exact) and the made faces and their
/// edges boxed there ([`scx_bodyq::tight_box`], certified), so a part turned in space gets the
/// same heights as unturned (a world box's corners, projected, reach up to its whole run
/// further). A constant round's fill lies between its made face and the edge it replaced (the
/// section's arc and the two tangents from the edge), so the hull of the two boxes holds it.
/// The fill's side is the support's outside, read from the body (the region in front of the
/// support's plane is not solid, the one behind it is): a round adding material there (a
/// concave edge's) stands on that side, one removing it (a convex edge's, rolling on the same
/// support) on the material's, and only the first holds fill the cut opens. The prism ends
/// at the hull's furthest reach on the outside (row PF5094, t2's mixed floor and step: a
/// round removing 18 beside one adding 16 must not turn the prism into the stock). Behind
/// the plane the prism must run through the cut's walls (the deleted cut is plugged in the
/// blend), so at least to their furthest reach there, the exit (their certified boxes).
/// Every other round's fill whose box meets the cut's footprint between the exit and the
/// fill's height must not be there, so one prism sections only the fills it is meant to;
/// else [`KeepError::OtherRound`] (the pin sections only those rounds' sheets, which a
/// prism cannot do there). Past the exit the prism runs through the body's own material
/// and air, which the blend leaves as they were, and ends halfway from the exit to the
/// nearest such fill wholly past it (row PF5607: the bore through the shelf between two
/// windows must not cut the lower window's floor round), or to the body's `reach`: clear of
/// both the exit and that fill, so no face of the prism's end lies on either.
///
/// # Errors
///
/// [`KeepError::Unbounded`] where no round rolls on the support, a face or edge has no box,
/// the move does not finish, the support's two sides are both solid or both not (no outside
/// to read), no round reaches past the support's plane on its outside, or the cut's walls
/// do not reach behind it; and [`KeepError::OtherRound`] as above.
fn fill_heights(
    body: &Brep,
    at: &Brep,
    made: &[MadeFace],
    f: &Feature,
    exits: &[FaceId],
    reach: f64,
    cx: &mut Cx<'_>,
) -> Result<Heights, KeepError> {
    let unbounded = |why: Option<BodyqError>| KeepError::Unbounded {
        support: f.support,
        why,
    };
    let Some(Through {
        frame, segs, blind, ..
    }) = &f.through
    else {
        return Err(unbounded(None));
    };
    let into = frame
        .to_affine()
        .inverse()
        .ok_or_else(|| unbounded(Some(BodyqError::Defect(BodyqDefect::Moved))))?;
    let moved = |b: &Brep, cx: &mut Cx<'_>| -> Result<Brep, KeepError> {
        let mut draft = b.edit();
        draft
            .transform(&into, cx.doc)
            .map_err(|_| unbounded(Some(BodyqError::Defect(BodyqDefect::Moved))))?;
        let (b, _) = draft
            .finish(cx.doc)
            .map_err(|_| unbounded(Some(BodyqError::Defect(BodyqDefect::Moved))))?;
        Ok(b)
    };
    let (at_in, body_in) = (moved(at, cx)?, moved(body, cx)?);
    // the hull of a round's made face and the edge it replaced, in the frame
    let hull_of = |m: &MadeFace, cx: &mut Cx<'_>| -> Result<Extent3d, KeepError> {
        let face = scx_bodyq::tight_box(&at_in, Entity::Face(m.face()), cx)
            .map_err(|e| unbounded(Some(e)))?;
        let edge = scx_bodyq::tight_box(&body_in, Entity::Edge(m.edge()), cx)
            .map_err(|e| unbounded(Some(e)))?;
        Ok(face.union(edge))
    };
    let rolls = |m: &MadeFace| {
        body.edge(m.edge())
            .is_some_and(|e| e.fins().any(|fin| fin.face == f.support))
    };
    let mut own: Option<Extent3d> = None;
    for m in made.iter().filter(|m| rolls(m)) {
        let b = hull_of(m, cx)?;
        own = Some(own.map_or(b, |o| o.union(b)));
    }
    let own = own.ok_or_else(|| unbounded(None))?;
    // the support's plane is the frame's z = 0, its normal the plane's own one way or the
    // other; the outside is the side whose region is not solid
    let support = body.face(f.support).ok_or_else(|| unbounded(None))?;
    let Surface::Plane(plane) = support.surface() else {
        return Err(unbounded(None));
    };
    let solid = |side: FaceSide| support.shell(side).region().is_solid();
    let front_out = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => true,
        (true, false) => false,
        _ => return Err(unbounded(None)),
    };
    let along = Vec3::from(frame.z()).dot(Vec3::from(plane.frame().z()));
    let sign = match (along > 0.0, front_out) {
        (true, true) | (false, false) => 1.0,
        _ => -1.0,
    };
    // the adding rounds' furthest reach on the outside: the boxes are certified, so this
    // bounds their fill; a removing round's box reaches no further out than its growth
    let fill = if sign > 0.0 {
        own.max().z
    } else {
        -own.min().z
    };
    if !(fill.is_finite() && fill > 0.0) {
        return Err(unbounded(None));
    }
    // the cut's exit: the furthest reach behind the plane of its walls and of the healed
    // plug's far side, the faces the deletion grew over the cut (a ball's cap past the walls'
    // rim, row PF5607); whole faces' certified boxes, so the plug lies within it
    let behind = |b: Extent3d| if sign > 0.0 { -b.min().z } else { b.max().z };
    let mut exit = 0.0_f64;
    for &w in &f.faces {
        let b =
            scx_bodyq::tight_box(&body_in, Entity::Face(w), cx).map_err(|e| unbounded(Some(e)))?;
        exit = exit.max(behind(b));
    }
    // a blind cut ends at its own faces, all of them read above
    if exits.is_empty() && !*blind {
        return Err(unbounded(None));
    }
    for &g in exits {
        let b =
            scx_bodyq::tight_box(&at_in, Entity::Face(g), cx).map_err(|e| unbounded(Some(e)))?;
        exit = exit.max(behind(b));
    }
    if !(exit.is_finite() && exit > 0.0 && exit < reach) {
        return Err(unbounded(None));
    }
    // every other round's fill over the footprint lies past the fill's height or wholly
    // past the exit, the nearest of the latter bounding the prism's inward end
    let mut foot = scx_num::extent2d::Hull2d::EMPTY;
    for s in segs {
        let b = s.bounds().ok_or_else(|| unbounded(None))?;
        foot.add_extent(b);
    }
    let foot = foot.finish().ok_or_else(|| unbounded(None))?;
    let mut clear = reach;
    for m in made.iter().filter(|m| !rolls(m)) {
        let b = hull_of(m, cx)?;
        let over = b.min().x <= foot.x_max()
            && b.max().x >= foot.x_min()
            && b.min().y <= foot.y_max()
            && b.max().y >= foot.y_min();
        if !over {
            continue;
        }
        // along the outside's normal: `near` toward the body, `far` out
        let (near, far) = if sign > 0.0 {
            (b.min().z, b.max().z)
        } else {
            (-b.max().z, -b.min().z)
        };
        if far < -exit {
            clear = clear.min(-far);
        } else if near <= fill {
            return Err(KeepError::OtherRound { face: m.face() });
        }
    }
    let inward = (exit + clear) / 2.0;
    Ok(Heights { fill, inward, sign })
}

/// The eight corners of a box.
fn corners(b: Extent3d) -> [Point3; 8] {
    let (lo, hi) = (b.min(), b.max());
    core::array::from_fn(|i| {
        Point3::new(
            if i & 1 == 0 { lo.x } else { hi.x },
            if i & 2 == 0 { lo.y } else { hi.y },
            if i & 4 == 0 { lo.z } else { hi.z },
        )
    })
}

/// A Boolean's changes with each origin naming its tool (operand 1) replaced by what `of`
/// says that entity stands for, and the tool's coincidences dropped: the edit then names only
/// the body it edited.
pub(crate) fn operand_origins(mut c: Changes, of: impl Fn(Entity) -> Vec<Origin>) -> Changes {
    let map = |os: &[Origin]| -> Vec<Origin> {
        let mut out: Vec<Origin> = os
            .iter()
            .flat_map(|o| match *o {
                Origin::Operand(op, e) if op.raw() == 1 => of(e),
                Origin::Operand(..) => vec![Origin::Free],
                o => vec![o],
            })
            .collect();
        out.sort_unstable();
        out.dedup();
        if out.len() > 1 {
            out.retain(|o| *o != Origin::Free);
        }
        out
    };
    for (_, os) in &mut c.faces.created {
        *os = Origins::new(map(os.as_slice()));
    }
    for (_, os) in &mut c.edges.created {
        *os = Origins::new(map(os.as_slice()));
    }
    for (_, os) in &mut c.vertices.created {
        *os = Origins::new(map(os.as_slice()));
    }
    for m in &mut c.faces.merged {
        m.taken = map(&m.taken);
    }
    for m in &mut c.edges.merged {
        m.taken = map(&m.taken);
    }
    for m in &mut c.vertices.merged {
        m.taken = map(&m.taken);
    }
    c.faces.coincident.clear();
    c.edges.coincident.clear();
    c.vertices.coincident.clear();
    c
}

/// The made faces and fills carried across one step: a face kept stays, each piece cut from a
/// made face is made as it was, a face gone goes.
pub(crate) fn carry_made(
    made: &mut Vec<MadeFace>,
    fills: &mut [crate::MadeFill],
    c: &Changes,
    out: &Brep,
) {
    let mut next = Vec::with_capacity(made.len());
    for m in made.iter() {
        if out.face(m.face).is_some() && !c.faces.removed.contains(&m.face) {
            next.push(m.clone());
        }
        for (piece, os) in &c.faces.created {
            if os.contains(Origin::Face(m.face)) {
                let mut p = m.clone();
                p.face = *piece;
                next.push(p);
            }
        }
    }
    *made = next;
    for fill in fills {
        fill.carried(c, out);
    }
}

impl scx_brep::Located for KeepError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Delete(c0) | Self::Mouth(c0) => c0.loci(),
            Self::Make(c0) => c0.loci(),
            Self::Boolean(c0) => c0.loci(),
            Self::OtherRound { face } => face.loci(),
            Self::SealedCut { edge, cut } => [edge.loci(), cut.loci()].concat(),
            Self::Unbounded { support, .. } => support.loci(),
            Self::Planes { edge } => edge.loci(),
            Self::SidesDoNotClose { support, sides, .. }
            | Self::SidesNotTold { support, sides } => [support.loci(), sides.loci()].concat(),
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    /// A stepped hole from the top of a block goes with all its faces from mouth to mouth, unless an
    /// edge of it is asked: the far mouth's, whose other face sees a hole, or one between two walls
    /// below the floor, each of which is reached from the floor.
    #[test]
    fn a_stepped_hole_with_an_asked_edge_goes_by_its_walls_alone() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mm = Length::from_mm;
        let at =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&at(0.0, 0.0, -20.0), [40.0, 30.0, 20.0].map(mm), &mut cx)
            .unwrap()
            .body;
        for round in [true, false] {
            let [wide, stem] = if round {
                [(0.5, -3.0, 4.0), (0.2, -21.0, 19.0)].map(|(r, z, h)| {
                    scx_make::cylinder(&at(20.0, 15.0, z), mm(r), mm(h), &mut cx)
                        .unwrap()
                        .body
                })
            } else {
                [(0.5, -3.0, 4.0), (0.2, -21.0, 19.0)].map(|(r, z, h)| {
                    let size = [2.0 * r, 2.0 * r, h].map(mm);
                    scx_make::block(&at(20.0 - r, 15.0 - r, z), size, &mut cx)
                        .unwrap()
                        .body
                })
            };
            let mut b = block.clone();
            for tool in [&wide, &stem] {
                b = boolean(&b, tool, BooleanOp::Subtract, &mut cx)
                    .unwrap()
                    .body;
            }
            let ends = |e: &scx_brep::Edge<'_>| [e.start().point().z, e.end().point().z];
            let inner = |e: &scx_brep::Edge<'_>| (e.start().point().x - 20.0).abs() < 1.0;
            let level = |z: f64| -> BTreeSet<_> {
                b.edges()
                    .filter(|e| inner(e) && ends(e).iter().all(|x| (x - z).abs() < 1e-9))
                    .map(scx_brep::Edge::id)
                    .collect()
            };
            let (rims, exit) = (level(0.0), level(-20.0));
            let faces_of = |edges: &BTreeSet<scx_brep::EdgeId>| -> BTreeSet<FaceId> {
                b.edges()
                    .filter(|e| edges.contains(&e.id()))
                    .flat_map(|e| e.fins().map(|n| n.face).collect::<Vec<_>>())
                    .collect()
            };
            let support = b
                .faces()
                .find(|f| {
                    f.uses().count() > 4 && f.uses().all(|u| u.start().point().z.abs() < 1e-9)
                })
                .unwrap()
                .id();
            let mut walls = faces_of(&rims);
            walls.remove(&support);
            let ask = |asked: &BTreeSet<_>| {
                let cut = (&walls, &rims);
                to_other_mouths(
                    &b,
                    support,
                    cut,
                    asked,
                    &mut scx_num::budget::Budget::unlimited(),
                )
                .unwrap()
            };
            let whole = ask(&BTreeSet::new());
            assert_eq!(whole.len(), if round { 3 } else { 9 });
            for e in &exit {
                assert_eq!(
                    ask(&BTreeSet::from([*e])),
                    walls,
                    "round {round}, far mouth"
                );
            }
            let between: Vec<_> = b
                .edges()
                .filter(|e| inner(e) && ends(e).contains(&-20.0) && ends(e).contains(&-3.0))
                .filter(|e| e.fins().map(|n| n.face).collect::<BTreeSet<_>>().len() == 2)
                .map(scx_brep::Edge::id)
                .collect();
            assert_eq!(between.len(), if round { 0 } else { 4 });
            for e in between {
                assert_eq!(ask(&BTreeSet::from([e])), walls, "between two lower walls");
            }
        }
    }

    /// Of the loops of a bore that a smaller hole crosses, those at its two ends run round it and the
    /// holes in its wall do not.
    #[test]
    fn a_band_s_end_winds_and_a_hole_in_its_wall_does_not() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mm = Length::from_mm;
        let low = Frame::new(Point3::new(0.0, 0.0, -20.0), Vec3::Z, Vec3::X).unwrap();
        let mut b = scx_make::block(&low, [40.0, 30.0, 20.0].map(mm), &mut cx)
            .unwrap()
            .body;
        // its seam off the smaller hole's way, whose loop would else run along it
        let bore = Frame::new(Point3::new(20.0, 15.0, -21.0), Vec3::Z, Vec3::Y).unwrap();
        let across = Frame::new(Point3::new(-1.0, 15.0, -10.0), Vec3::X, Vec3::Y).unwrap();
        for (f, r, h) in [(&bore, 0.2, 22.0), (&across, 0.1, 42.0)] {
            let tool = scx_make::cylinder(f, mm(r), mm(h), &mut cx).unwrap().body;
            b = boolean(&b, &tool, BooleanOp::Subtract, &mut cx)
                .unwrap()
                .body;
        }
        let wall = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() > 0.15))
            .unwrap();
        let mut holes = 0;
        for (l, record) in wall.loops().zip(&wall.record().loops) {
            let end = |z: f64| z.abs() < 1e-9 || (z + 20.0).abs() < 1e-9;
            let at_end = l.uses().filter(|u| end(u.start().point().z)).count();
            if at_end == 0 {
                holes += 1;
                assert!(!winds(record, wall.surface()));
            } else if record.is_outer(wall.surface()).is_none() {
                assert!(winds(record, wall.surface()));
            }
        }
        assert_eq!(holes, 2);
    }

    /// The block 40 x 30 x 20 under z = 0, with the outline `under`, in x from 20 and z, taken away
    /// for `half` to each side of y = 15.
    fn plate(under: &[[f64; 2]; 6], half: f64, cx: &mut Cx<'_>) -> Brep {
        let mm = Length::from_mm;
        let low = Frame::new(Point3::new(0.0, 0.0, -20.0), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&low, [40.0, 30.0, 20.0].map(mm), cx)
            .unwrap()
            .body;
        let at = Point3::new(20.0, 15.0 + half, 0.0);
        let across = Frame::new(at, -Vec3::Y, Vec3::X).unwrap();
        let p = |i: usize| Point2::new(under[i % 6][0], under[i % 6][1]);
        let sides = (0..6).map(|i| Segment::line(p(i), p(i + 1))).collect();
        let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
        let under = extrude(&region, &across, Span::new(mm(0.0), mm(2.0 * half)), cx)
            .unwrap()
            .body;
        boolean(&block, &under, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    }

    /// A slot with a tongue left in its end, half a cone that narrows by 1.5e-5 for each unit down
    /// and so widens the slot, out through a sloping underside: the wall's corners move less than a
    /// zone, the middle of the tongue 8 of them. It is not inside the mouth's prism. With a straight
    /// tongue it is.
    #[test]
    fn a_cut_on_the_far_side_of_a_narrowing_cone_is_not_inside_its_mouth_s_prism() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mm = Length::from_mm;
        let slope = [
            [-1.5, -20.5],
            [2.5, -20.5],
            [2.5, -13.5],
            [1.3, -13.5],
            [-0.03, -0.2],
            [-1.5, -0.2],
        ];
        let plate = plate(&slope, 1.0, &mut cx);
        let deep = Frame::new(Point3::new(20.0, 14.25, -14.0), Vec3::Z, Vec3::X).unwrap();
        let slot = scx_make::block(&deep, [1.2, 1.5, 15.0].map(mm), &mut cx)
            .unwrap()
            .body;
        let foot = Frame::new(Point3::new(20.0, 15.0, -14.0), Vec3::Z, -Vec3::X).unwrap();
        for straight in [false, true] {
            let tongue = if straight {
                scx_make::cylinder(&foot, mm(0.5), mm(15.0), &mut cx)
                    .unwrap()
                    .body
            } else {
                let radii = [0.5 - 14.0 * 1.5e-5, 0.5 + 1.5e-5].map(mm);
                scx_make::cone(&foot, radii, mm(15.0), &mut cx)
                    .unwrap()
                    .body
            };
            let tool = boolean(&slot, &tongue, BooleanOp::Subtract, &mut cx)
                .unwrap()
                .body;
            let b = boolean(&plate, &tool, BooleanOp::Subtract, &mut cx)
                .unwrap()
                .body;
            let near = |p: Point3| p.z.abs() < 1e-9 && (p.x - 20.6).abs() < 1.0;
            let rims: BTreeSet<_> = b
                .edges()
                .filter(|e| near(e.start().point()) && near(e.end().point()))
                .map(scx_brep::Edge::id)
                .collect();
            let walls: BTreeSet<_> = b
                .edges()
                .filter(|e| rims.contains(&e.id()))
                .flat_map(|e| e.fins().map(|n| n.face).collect::<Vec<_>>())
                .filter(|&f| match b.face(f).unwrap().surface() {
                    Surface::Plane(p) => p.frame().z().as_vec().z.abs() < 0.5,
                    _ => true,
                })
                .collect();
            assert_eq!((rims.len(), walls.len()), (6, 6));
            let footbox =
                Extent3d::hull([Point3::new(20.0, 14.25, 0.0), Point3::new(21.2, 15.75, 0.0)])
                    .unwrap();
            let top = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            let cut = (&walls, &rims);
            let inside = cut_inside(&b, &walls, cut, (Vec3::Z, &top), footbox, 1e-5);
            assert_eq!(inside, straight);
        }
    }

    /// A hole of 0.5 whose walls widen by 1.5e-5 for each unit down, out through a sloping
    /// underside 0.5 deep on one side of it and 5.5 on the other. Its exit is one closed edge, 7.5e-6
    /// wider than the mouth at the shallow side and 8 zones at the deep one: it is not inside the
    /// mouth's prism whichever side its one vertex is on. Narrowing as much, it is.
    #[test]
    fn a_cone_that_widens_past_its_exit_s_vertex_is_not_inside_its_mouth_s_prism() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mm = Length::from_mm;
        let (up, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let top = Frame::new(Point3::new(0.0, 0.0, 0.0), up, x).unwrap();
        let (mid, mid_y) = (20.0, 15.0);
        let slope = [
            [-1.5, -21.0],
            [1.5, -21.0],
            [1.5, -5.7],
            [0.54, -5.7],
            [-0.54, -0.3],
            [-1.5, -0.3],
        ];
        let plate = plate(&slope, 0.8, &mut cx);
        for grows in [1.5e-5, -1.5e-5] {
            for seam in [-1.0, 1.0] {
                let foot = Frame::new(Point3::new(mid, mid_y, -10.0), up, x * seam).unwrap();
                let radii = [0.5 + 10.0 * grows, 0.5 - 5.0 * grows].map(mm);
                let tool = scx_make::cone(&foot, radii, mm(15.0), &mut cx)
                    .unwrap()
                    .body;
                let b = boolean(&plate, &tool, BooleanOp::Subtract, &mut cx)
                    .unwrap()
                    .body;
                let wall: Vec<_> = b
                    .faces()
                    .filter(|f| matches!(f.surface(), Surface::Cone(_)))
                    .collect();
                let [wall] = wall.as_slice() else {
                    panic!("one wall: {}", wall.len());
                };
                let rims: BTreeSet<_> = wall
                    .uses()
                    .map(scx_brep::Use::edge)
                    .filter(|e| {
                        [e.start(), e.end()]
                            .iter()
                            .all(|v| v.point().z.abs() < 1e-9)
                    })
                    .map(scx_brep::Edge::id)
                    .collect();
                let exit = wall.uses().map(|u| u.start().point().z).fold(0.0, f64::min);
                let depth = 3.0 + 2.5 * seam;
                assert!((exit + depth).abs() < 1e-3, "the exit's vertex at {exit}");
                let walls = BTreeSet::from([wall.id()]);
                let footbox = Extent3d::hull([
                    Point3::new(mid - 0.5, mid_y - 0.5, 0.0),
                    Point3::new(mid + 0.5, mid_y + 0.5, 0.0),
                ])
                .unwrap();
                let inside = cut_inside(&b, &walls, (&walls, &rims), (up, &top), footbox, 1e-5);
                assert_eq!(inside, grows < 0.0, "growing {grows}, seam at {seam}");
            }
        }
    }

    /// Row PF7002: a boss with an arm out over the block's edge whose end hangs 1 below the block's
    /// top does not stand above it, however the part is turned; one whose arm ends 1 above does, and
    /// so does a cylinder leaning 3 in 4, whose face's box dips below. (The footprint's box, turned,
    /// reaches 3 below the top, and was the allowance.)
    #[test]
    fn a_boss_below_its_support_is_told_from_one_above_however_the_part_is_turned() {
        let h = 0.5_f64.sqrt();
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mm = Length::from_mm;
        for (z, x) in [
            (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)),
            (Vec3::new(h, 0.0, h), Vec3::new(0.0, -1.0, 0.0)),
            (Vec3::new(0.36, 0.48, 0.8), Vec3::new(0.8, -0.6, 0.0)),
        ] {
            let y = z.cross(x);
            let at = |p: [f64; 3]| Point3::new(0.0, 0.0, 0.0) + x * p[0] + y * p[1] + z * p[2];
            let mut prism = |f: &Frame, pts: &[[f64; 2]], span: [f64; 2]| {
                let p = |i: usize| Point2::new(pts[i % pts.len()][0], pts[i % pts.len()][1]);
                let segs = (0..pts.len())
                    .map(|i| Segment::line(p(i), p(i + 1)))
                    .collect();
                let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
                extrude(&region, f, Span::new(mm(span[0]), mm(span[1])), &mut cx)
                    .unwrap()
                    .body
            };
            let foot = Frame::new(at([0.0, 0.0, 10.0]), z, x).unwrap();
            let block = prism(
                &foot,
                &[[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]],
                [-10.0, 0.0],
            );
            let side = Frame::new(at([17.0, 0.0, 10.0]), x, y).unwrap();
            let mut arm = |end: f64| {
                let outline = [
                    [1.5, -3.0],
                    [7.5, -3.0],
                    [7.5, 8.0],
                    [-9.0, 8.0],
                    [-9.0, end],
                    [-3.0, end],
                    [-3.0, 4.0],
                    [1.5, 4.0],
                ];
                prism(&side, &outline, [0.0, 6.0])
            };
            let (below, above) = (arm(-1.0), arm(1.0));
            let axis = Frame::new(at([20.0, 2.7, 7.6]), y * 0.6 + z * 0.8, x).unwrap();
            let leaning = scx_make::cylinder(&axis, mm(2.4), mm(11.0), &mut cx)
                .unwrap()
                .body;
            for (boss, stands) in [
                (below, Above::No),
                (above, Above::Yes),
                (leaning, Above::Yes),
            ] {
                let body = boolean(&block, &boss, BooleanOp::Union, &mut cx)
                    .unwrap()
                    .body;
                let along = |p: Point3| (p - at([0.0; 3])).dot(x);
                // the block's own faces reach its corners
                let faces: Vec<FaceId> = body
                    .faces()
                    .filter(|f| {
                        f.uses()
                            .all(|u| (1.0..39.0).contains(&along(u.start().point())))
                    })
                    .map(scx_brep::Face::id)
                    .collect();
                let rims: BTreeSet<_> = body
                    .edges()
                    .filter(|e| {
                        let on = e.fins().filter(|n| faces.contains(&n.face)).count();
                        on == 1 && e.fins().count() == 2
                    })
                    .map(scx_brep::Edge::id)
                    .collect();
                assert!(!faces.is_empty() && !rims.is_empty());
                let mut budget = cx.budget();
                assert_eq!(
                    stands_above(&body, &faces, &rims, &foot, &mut budget, &cx),
                    Ok(stands),
                    "up {z:?}"
                );
            }
        }
    }

    /// A ring torus of radii 10000 and 2.5 about `(1, 1, 1)`, `up` its axis or 1e-7 off it: the
    /// lowest point is on the tube at the height `-R p - r`, the frame turned any way about the axis.
    #[test]
    fn a_torus_s_lowest_point_is_on_it_however_little_it_tilts() {
        let (big, small) = (10_000.0, 2.5);
        let axis = Vec3::new(1.0, 1.0, 1.0) * (1.0 / 3.0_f64.sqrt());
        let tilted = Vec3::new(
            0.577_350_339_900_301,
            0.577_350_198_478_944_9,
            0.577_350_269_189_623,
        );
        for x in [
            Vec3::new(1.0, -1.0, 0.0),
            Vec3::new(0.3, 0.5, -0.8),
            Vec3::new(-2.0, 1.0, 1.0),
        ] {
            let f = Frame::new(Point3::new(0.0, 0.0, 0.0), axis, x).unwrap();
            let mm = Length::from_mm;
            let t = Surface::Torus(
                scx_surface::Torus::new(f, mm(big), mm(small), Sense::Forward).unwrap(),
            );
            for up in [axis, Vec3::from(f.z()), tilted, Vec3::new(0.0, 0.6, 0.8)] {
                let (p, rise) = lowest_point(&t, up).unwrap();
                let w = p.to_vec();
                let along = w.dot(axis);
                let off = fmath::hypot((w - axis * along).length() - big, along) - small;
                assert!(off.abs() < 1e-10, "{up:?}: {off} off the tube");
                let want = -big * up.cross(axis).length() - small;
                assert!((w.dot(up) - want).abs() < 1e-10, "{up:?}");
                assert!(rise < 1e-9);
            }
        }
    }

    /// Part of the tube's underside, 60 degrees each way from the lowest side and 0.1 round the
    /// tube: with the axis 1e-7 off the normal and the centre 2.50075 up, its middle dips 0.00025
    /// below the plane and all its edges stay above. With the axis along the normal the whole
    /// arc is level: under the plane whichever way the frame it was drawn in points.
    #[test]
    fn part_of_a_torus_s_lowest_circle_is_read_where_its_edges_are_not_below() {
        let axis = Vec3::new(1.0, 1.0, 1.0) * (1.0 / 3.0_f64.sqrt());
        let tilted = Vec3::new(
            0.577_350_339_900_301,
            0.577_350_198_478_944_9,
            0.577_350_269_189_623,
        );
        let low = {
            let across = Vec3::new(1.0, -1.0, 0.0);
            across * -(1.0 / across.length())
        };
        let side = axis.cross(low);
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let (big, small) = (10_000.0, 2.5);
        for (up, turn, high, stands) in [
            (tilted, 0.0, 2.500_75, Above::No),
            (tilted, 0.0, 2.501_35, Above::Yes),
            // the arc's middle half a turn, and a quarter, from the frame's own x
            (axis, core::f64::consts::PI, 2.499_9, Above::No),
            (axis, 0.5 * core::f64::consts::PI, 2.499_9, Above::No),
            (axis, 0.5 * core::f64::consts::PI, 2.500_1, Above::Yes),
        ] {
            let mid = low * fmath::cos(turn) + side * fmath::sin(turn);
            let part = underside(axis, mid, (big, small), &mut cx);
            let foot = Frame::new(Point3::new(0.0, 0.0, 0.0) - up * high, up, side).unwrap();
            let tube: Vec<FaceId> = part
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Torus(_)))
                .map(scx_brep::Face::id)
                .collect();
            assert_eq!(tube.len(), 1);
            let mut budget = cx.budget();
            let read = stands_above(&part, &tube, &BTreeSet::new(), &foot, &mut budget, &cx);
            assert_eq!(read, Ok(stands), "{up:?} {turn} {high}");
        }
    }

    /// The lowest point in the face, at the floor to rounding, is not told from one below it: the
    /// floor a hair under its height is clear, one a hair over is not, and between them neither is said.
    #[test]
    fn a_lowest_point_at_the_floor_to_rounding_is_not_told() {
        let axis = Vec3::new(1.0, 1.0, 1.0) * (1.0 / 3.0_f64.sqrt());
        let across = Vec3::new(1.0, -1.0, 0.0);
        let low = across * -(1.0 / across.length());
        let up = {
            // 1e-6 off the axis, so the least point is the arc's middle and well under its ends
            let leant = axis - low * 1e-6;
            leant * (1.0 / leant.length())
        };
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let part = underside(axis, low, (10_000.0, 2.5), &mut cx);
        let f = part
            .faces()
            .find(|f| matches!(f.surface(), Surface::Torus(_)))
            .unwrap();
        let foot = Frame::new(Point3::new(0.0, 0.0, 0.0), up, axis.cross(low)).unwrap();
        let up: Vec3 = foot.z().into();
        let (p, rise) = lowest_point(f.surface(), up).unwrap();
        let height = p.to_vec().dot(up);
        assert!(rise > 0.0 && rise < 1e-9, "{rise}");
        for (by, want) in [
            (-2.0, Above::Yes),
            (-0.5, Above::Untold),
            (0.0, Above::Untold),
            (0.5, Above::Untold),
            (2.0, Above::No),
        ] {
            let mut budget = cx.budget();
            let floor = height + by * rise;
            let rims = BTreeSet::new();
            let read = edges_hold_above(&part, f.id(), &rims, &foot, floor, &mut budget, &cx);
            assert_eq!(read, Ok(want), "{by}");
        }
    }

    /// The piece of a ring torus's inside within 0.1 round the tube of its lowest circle, closed by a
    /// flat face above, 60 degrees each way from `mid` about `axis` through the origin.
    fn underside(axis: Vec3, mid: Vec3, (big, small): (f64, f64), cx: &mut Cx<'_>) -> Brep {
        let third = core::f64::consts::PI / 3.0;
        // the section's plane: x out from the axis, y along it
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), mid.cross(axis), mid).unwrap();
        let (s, c) = (small * fmath::sin(0.1), small * fmath::cos(0.1));
        let (a, b) = (Point2::new(big - s, -c), Point2::new(big + s, -c));
        let segs = vec![
            Segment::arc(Point2::new(big, 0.0), a, b, Sense::Forward),
            Segment::line(b, a),
        ];
        let region = Region::new(segs, Vec::new(), cx.doc.resolution()).unwrap();
        let turn = scx_make::Turn::Partial {
            from: -third,
            to: third,
        };
        scx_make::revolve(&region, &f, turn, cx).unwrap().body
    }
}
