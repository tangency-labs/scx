// Written for solidcorex. Apache-2.0.
//! A feature standing inside a round's band is kept (row `PT202`, the pin's
//! `blend/fillet_executive/session/keep_features.rs`, the SolidCraft fork's WR-703).
//!
//! A boss or a cut whose footprint is an inner loop of a face a round rolls on, lying whole in
//! the strip of that face the round takes (its band), stays: the round is built as if the
//! feature were not there, a cut's walls go on down to the round, and a boss's walls are
//! continued down from its footprint, along the face's normal, to the round.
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
//! - a cut is kept by `R0 ∩ B`: the round less the cut's void, which is exactly the round
//!   trimmed at the cut's own walls;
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
//! the band misses the footprint the Boolean's set is the blend's). A constant round's
//! footprint astride its contact line takes the blend as it is, the cliff overflow's route
//! (the pin builds an astride pocket and refuses an astride boss in its overflow, before its
//! sections). Any other law's band (on a rim, on a curved support, or along an edge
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
//! (widening, leaning out or overhanging) whose faces' boxes lie on its side of the support's
//! plane is put back by a column that is the footprint's below the plane and, above it, a
//! prism holding the boss's boxes, so the boss stands whole on its walls continued down from
//! the footprint, as the pin's (PF1076). Anything else (a boss on a curved support, or one
//! reaching below its support's plane) takes the blend as it is, which refuses a footprint in
//! the band as [`InsertError::Consumed`]; the pin refuses a boss on a curved support too
//! (`WallsNotUpright`).
//!
//! **A concave edge** keeps only bosses: its round only adds material, so a boss in its band
//! stands through the round, `R ∪ (B ∩ C)` as above, whether its top clears the fill or the
//! fill covers it in part (ruled 12-05: one re-apply rule for every kept boss; where the fill
//! covers the boss's foot, the fill meets the boss's walls in a sharp edge, not a ball rolled
//! over the boss). A cut under the fill is refused as [`KeepError::SealedCut`], naming the cut
//! and the asked edge: the fill would seal its mouth, and neither a closed cavity nor the
//! cut filled (as the pin fills it) is the kept feature, a hole open to the outside. A cut
//! that runs on through the body (its faces reach the support again, a hole through the
//! floor) is not sealed: its walls, upright on a plane, run on through the fill, as
//! `R0 \ (C \ B)` with `C` its footprint's prism through everything ([`Through`], row
//! `PF2614`; the pin sections its sheet by a cut's walls whatever lies past them). A constant
//! round's through cut astride its contact line, its near side inside the strip, is kept the
//! same way (row `PF2660`): the walls section the sheet wherever they cross it, so the set is
//! the round less its fill over the part of the footprint short of the contact line. Any other
//! feature astride a constant round's contact line takes the blend as it is.
//!
//! **Differs from the pin.** The pin refuses a boss whose walls lean past the fillet's angular
//! tolerance (30 and 45 degrees in its tests); a cone narrowing away from the face is inside
//! its footprint's column at any lean and is kept here, the column under the footprint as for
//! an upright boss, and a boss widening away from it is kept whole at any lean (the pin
//! keeps a cone widening 11.3 degrees at the same closed form and refuses 26.6). That refusal is the tolerance cap of the pin's normal test, not a limit of
//! the result. On a rim the pin keeps a hole but loses its void (its volume is the round's
//! without the hole) and refuses a boss (`RoundNotSewn`); in a concave round's band it loses
//! a boss standing through the fill. Here each is its closed form (the tests in
//! `tests/keep_features.rs`).

use std::collections::BTreeSet;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, EdgeShape, Entity, FaceId, Origin, Origins};
use scx_curve::Curve;
use scx_local::LocalError;
use scx_make::{MakeError, Span, extrude};
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::corner::BlendOptions;
use crate::flat::line_of;
use crate::insert::{blend_with, reported};
use crate::plan::{Bend, Character};
use crate::retried::Retried;
use crate::{BlendAsk, Blended, InsertError, MadeFace, Size, TraceError};

/// Why a feature kept in a band was not built.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum KeepError {
    /// The features' faces were not deleted.
    Delete(LocalError),
    /// A boss's column was not made.
    Make(MakeError),
    /// A Boolean did not finish.
    Boolean(BooleanError),
    /// A boss's column reaches the face of a round that does not roll on its face (pin
    /// #22144): the column would put back what that round takes.
    OtherRound {
        /// That round's face, in the blend of the body without the features.
        face: FaceId,
    },
    /// A cut lies whole in the band of a concave asked edge (ruled 12-05): the round's fill
    /// would seal its mouth, leaving a closed cavity, and the cut kept open to the outside is
    /// not a set the round and the cut make.
    SealedCut {
        /// The concave asked edge whose fill covers the cut.
        edge: scx_brep::EdgeId,
        /// The cut's faces (walls and floor).
        cut: Vec<FaceId>,
    },
}

impl KeepError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Delete(e) => e.kind(),
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::OtherRound { .. } => ErrorKind::Unsupported,
            Self::SealedCut { .. } => ErrorKind::Refused,
        }
    }
}

impl core::fmt::Display for KeepError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Delete(e) => write!(f, "the features' faces are not deleted: {e}"),
            Self::Make(e) => write!(f, "a boss's column is not made: {e}"),
            Self::Boolean(e) => write!(f, "the Boolean does not finish: {e}"),
            Self::OtherRound { .. } => write!(
                f,
                "a boss's column reaches a round that does not roll on the boss's face"
            ),
            Self::SealedCut { cut, .. } => write!(
                f,
                "a cut of {} faces lies under the fill of a concave round, which would seal it",
                cut.len()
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
    /// A through cut in a concave round's band: its walls continued through the fill.
    through: Option<Through>,
}

/// A cut in a concave round's band that runs on through the body (a hole whose faces, from
/// its walls, reach the support again; PF2614): its walls, planes and cylinders along the
/// support's normal, continued through the round's fill. The kept set is `R0 \ (C \ B)`,
/// `C` the footprint's prism through everything: the round less its fill over the cut, the
/// pin's sheet sectioned by the cut's walls (`keep_features_in_bands` takes every inner loop
/// of a cut, its walls alone).
struct Through {
    /// The footprint's frame: origin on the support, z along its normal.
    frame: Frame,
    /// The footprint in that frame.
    segs: Vec<Segment>,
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
    /// For a boss leaving its footprint's column (widening, leaning or overhanging, wholly on
    /// the boss's side of the support's plane): the rectangle `[x0, y0, x1, y1]` in the frame
    /// that holds the boss's faces' boxes, grown by its own size each way. Above the support
    /// the column is that rectangle's prism, below it the footprint's, the pin's walls
    /// continued down from the footprint under a boss kept whole.
    over: Option<[f64; 4]>,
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
            let read = crate::trace::contact(
                body,
                edge,
                &ask.size,
                ask.section,
                cx.doc.resolution().approx(),
                &mut budget,
                cx.stop,
            );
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
                let band = match (along, normal, strip) {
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
                    // a constant concave round's strip also reads a footprint astride its
                    // contact line, its near side inside: kept only as a through cut (PF2660)
                    let astride_band = match (along, normal) {
                        (Along::Line(dir), Some(_)) if concave && law.is_none() => {
                            Some(Band::strip(a, b, dir, foot, Across::Near(false)))
                        }
                        _ => None,
                    };
                    let mut astride = false;
                    let foot = match normal {
                        Some(normal) => footprint(l, band, normal, zone)
                            .or_else(|| {
                                let wide = astride_band.as_ref()?;
                                astride = true;
                                footprint(l, wide, normal, zone)
                            })
                            .map(|(frame, segs, footbox)| (Some((normal, frame, segs)), footbox)),
                        None => curved_footprint(l, band, zone).map(|footbox| (None, footbox)),
                    };
                    let Some(foot) = foot else {
                        continue;
                    };
                    let Some(feature) = feature(
                        body,
                        support,
                        &rim,
                        &asked,
                        foot,
                        (size, concave),
                        &mut budget,
                        cx,
                    )?
                    else {
                        continue;
                    };
                    // astride, anything but a through cut takes the blend as it is
                    if astride && feature.through.is_none() {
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
        interval: scx_num::extent1d::Extent1d,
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
    interval: scx_num::extent1d::Extent1d,
    a: Point3,
    footbox: Extent3d,
) -> Option<Size> {
    let (ta, tb) = (interval.min(), interval.max());
    let law = l.on(edge, [ta, tb], ends).ok()?;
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
                if scx_num::fmath::hypot(u, v) <= 0.0 {
                    angles.clear();
                    break;
                }
                angles.push(scx_num::fmath::atan2(v, u));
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
#[derive(Clone, Copy)]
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
#[derive(Clone, Copy)]
struct LawWidth {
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
        interval: scx_num::extent1d::Extent1d,
        dir: Vec3,
        contact: &crate::trace::Contact,
        a: Point3,
    ) -> Option<Self> {
        let Curve::Line(_) = curve else {
            return None;
        };
        let (ta, tb) = (interval.min(), interval.max());
        let law = l.on(edge, [ta, tb], ends).ok()?;
        let into = |foot: Point3| {
            let w = foot - a;
            let across = w - dir * w.dot(dir);
            let n = across.length();
            (n > 0.0).then(|| across / n)
        };
        let feet = contact.station.feet();
        let (b0, b1) = (into(*feet.first()?)?, into(*feet.get(1)?)?);
        let wedge = scx_num::fmath::acos(b0.dot(b1).clamp(-1.0, 1.0));
        let length = (curve.point(tb) - a).dot(dir);
        if length.is_nan() || length <= 0.0 {
            return None;
        }
        // the setback is linear in the law's value: read it where the law is at its middle
        let tm = 0.5 * (ta + tb);
        let at = crate::size::law_at_wedge(law, edge, tm, wedge).ok()?;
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
    fn greatest(&self, along: [f64; 2]) -> Option<f64> {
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
        let half = |u: Vec3| scx_num::fmath::hypot(a * x.dot(u), b * y.dot(u));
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

/// `reach` grown by the edge `curve` over `interval`, used from `p` to `q`, in `band`'s
/// measures: exact for a line, a whole circle or ellipse (an arc by its whole curve's), a
/// NURBS of positive weights by its control polygon (which holds it); `None` for another
/// curve.
fn reaches(band: &Band, curve: &Curve, (p, q): (Point3, Point3), reach: &mut Reach) -> Option<()> {
    match curve {
        Curve::Line(_) => band.line(p, q, reach),
        Curve::Circle(c) => band.disc(
            c.frame().origin(),
            c.frame().z().into(),
            c.radius().mm(),
            reach,
        ),
        Curve::Ellipse(el) => {
            let f = el.frame();
            band.ellipse(
                f.origin(),
                (f.x().into(), el.semi_x().mm()),
                (f.y().into(), el.semi_y().mm()),
                reach,
            );
        }
        Curve::Nurbs(n) => {
            if n.weights()
                .is_some_and(|w| w.iter().any(|x| x.is_nan() || *x <= 0.0))
            {
                return None;
            }
            let pts: Vec<Point3> = n
                .points()
                .iter()
                .map(|c| Point3::new(c[0], c[1], c[2]))
                .collect();
            for (&c0, &c1) in pts.iter().zip(pts.iter().skip(1)) {
                band.line(c0, c1, reach);
            }
        }
        _ => return None,
    }
    Some(())
}

/// Whether the footprint loop `l` on a curved support lies whole in `band`, by [`reaches`]
/// (a cut's: no segments are read, a cut is kept by the Boolean alone), and its box.
fn curved_footprint(l: scx_brep::Loop<'_>, band: &Band, zone: f64) -> Option<Extent3d> {
    let mut reach = Reach::of(band);
    let mut boxed = scx_num::extent3d::Hull3d::EMPTY;
    for u in l.uses() {
        let edge = u.edge();
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            return None;
        };
        boxed.add_extent(edge.bounding_box()?);
        reaches(
            band,
            curve,
            (u.start().point(), u.end().point()),
            &mut reach,
        )?;
    }
    band.holds(&reach, zone).then(|| boxed.finish()).flatten()
}

/// The footprint loop `l` of a support of normal `normal`, where it lies in the support's
/// plane and whole in `band` (`None` otherwise), with its segments in a frame on the support
/// (x along the band's edge, z along `normal`) where every use is a line, a circle, an
/// ellipse (exact, or a Boolean's rational quadratic NURBS, [`elliptic_spans`]) or a
/// polynomial NURBS of degree 3 or less (its Bezier spans, [`scx_local::nurbs_spans`]); the
/// segments are `None` for a footprint with another NURBS (a cut needs none). A whole ellipse
/// is two arcs (a [`Segment::Ellipse`] stands for an arc), split at its parameter's middle. A
/// NURBS's reach is its control polygon's (which holds it): a footprint near the band's side
/// may be read as past it, and then takes the blend as it is.
fn footprint(
    l: scx_brep::Loop<'_>,
    band: &Band,
    normal: Vec3,
    zone: f64,
) -> Option<(Frame, Option<Vec<Segment>>, Extent3d)> {
    let (at, x_dir) = band.frame_at();
    let frame = Frame::new(at, normal, x_dir)?;
    let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
    let local = |p: Point3| Point2::new((p - at).dot(x), (p - at).dot(y));
    let mut reach = Reach::of(band);
    let mut segs = Vec::new();
    // every use read as segments (a boss's column needs them; a cut does not)
    let mut whole = true;
    let mut boxed = scx_num::extent3d::Hull3d::EMPTY;
    for u in l.uses() {
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let (p, q) = (u.start().point(), u.end().point());
        boxed.add_extent(edge.bounding_box()?);
        reaches(band, curve, (p, q), &mut reach)?;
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
                    scx_local::nurbs_spans(n, *interval, u.sense(), &frame)
                };
                match spans {
                    Some(spans) => segs.extend(spans),
                    None => whole = false,
                }
            }
            _ => return None,
        }
    }
    band.holds(&reach, zone)
        .then(|| boxed.finish().map(|b| (frame, whole.then_some(segs), b)))
        .flatten()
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
    interval: &scx_num::extent1d::Extent1d,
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
/// an asked edge runs on through the body: it is kept as [`Through`] where its walls are
/// planes, cylinders or swept NURBS along the support's normal on a plane with a footprint of
/// segments (PF2614), else `None` as before.
#[allow(clippy::too_many_arguments)]
fn feature(
    body: &Brep,
    support: FaceId,
    rim: &[scx_brep::EdgeId],
    asked: &BTreeSet<scx_brep::EdgeId>,
    (planar, footbox): (Option<Planar>, Extent3d),
    (size, concave): (f64, bool),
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
        let reach = footbox.max_length();
        let upright = walls.iter().all(|&w| {
            body.face(w).is_some_and(|face| {
                matches!(
                    face.surface(),
                    Surface::Plane(_) | Surface::Cylinder(_) | Surface::Nurbs(_)
                )
            }) && inside_column(body, w, &walls, normal, &frame, reach, zone)
        });
        if !upright {
            return Ok(None);
        }
        return Ok(Some(Feature {
            support,
            faces: walls.into_iter().collect(),
            column: None,
            through: Some(Through { frame, segs }),
        }));
    }
    let faces: Vec<FaceId> = faces.into_iter().collect();
    if !boss {
        return Ok(Some(Feature {
            support,
            faces,
            column: None,
            through: None,
        }));
    }
    // a boss: only on a plane, its walls continued along the plane's normal (module docs)
    let Some((normal, frame, Some(segs))) = planar else {
        return Ok(None);
    };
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
    let reach = footbox.max_length();
    let Some(frame) = Frame::new(o, up, frame.x().into()) else {
        return Ok(None);
    };
    let over = if faces
        .iter()
        .all(|&f| inside_column(body, f, &walls, up, &frame, reach, zone))
    {
        None
    } else {
        // a boss leaving its column is kept whole where its faces' boxes lie on its side of
        // the support's plane (the prism over the support then holds it, and nothing of the
        // body below the plane is read from it)
        let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
        // the boxes are grown by the body's resolution, as the footprint's box is: a face
        // box may reach below the plane as far as the footprint's does, and a zone more
        let floor = corners(footbox)
            .into_iter()
            .map(|c| (c - o).dot(up))
            .fold(0.0, f64::min)
            - zone;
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
                if w.dot(up) < floor {
                    return Ok(None);
                }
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
    let segs = if side > 0.0 {
        segs
    } else {
        segs.into_iter().map(mirror_y).collect()
    };
    Ok(Some(Feature {
        support,
        faces,
        column: Some(Column {
            frame,
            segs,
            footbox,
            over,
        }),
        through: None,
    }))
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
/// a cylinder or a NURBS extruded along `up`, or a cone about it narrowing away from the support; any other face a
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
            if !walls.contains(&f) || !along(c.frame().z().into()) {
                return false;
            }
            // narrowing away from the support: every point of the face no farther from the
            // axis than the rim's
            let (centre, axis): (Point3, Vec3) = (c.frame().origin(), c.frame().z().into());
            let off = |p: Point3| {
                let w = p - centre;
                (w - axis * w.dot(axis)).length()
            };
            let o = frame.origin();
            let pts: Vec<(f64, f64)> = face
                .uses()
                .map(|u| {
                    let p = u.start().point();
                    ((p - o).dot(up), off(p))
                })
                .collect();
            let rim = pts
                .iter()
                .filter(|(h, _)| h.abs() <= zone)
                .map(|(_, r)| *r)
                .fold(f64::NEG_INFINITY, f64::max);
            rim.is_finite() && pts.iter().all(|(_, r)| *r <= rim + zone)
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

/// `body` with `asks` blended and the features of `kept` kept (module docs).
///
/// # Errors
///
/// [`InsertError::Kept`] where a step does not finish, and [`blend_with`]'s errors of the body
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
        removed,
    } = blend_with(&deleted.body, asks, opts, cx)?;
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
        // perf: SD91: under a law round this Boolean (the round's NURBS face against the
        // planes it is tangent to) costs about 32x the round itself, 17.9x the pin's whole op
        // for a kept hole under a law round 7 -> 9 (10.19G vs 0.568G instructions), 24.8x
        // for a hole astride a law round 0.2 -> 12.2's contact line (15.06G vs 0.608G); the
        // whole op 12.9x the pin's for a hole in a law round 3 -> 5's band on a cylinder
        // (11.07G vs 0.860G) and 2.3x for a hole in a rim law round 3 -> 4 -> 3's band
        // (55.92G vs 24.42G, the pin's body invalid; the round alone 8.83G)
        let step = boolean(&at, body, BooleanOp::Intersect, cx)
            .map_err(|e| refuse(face)(KeepError::Boolean(e)))?;
        let mapped = operand_origins(step.changes, |e| vec![live(&at, e)]);
        work += step.report.work;
        carry_made(&mut made, &mut fills, &mapped, &step.body);
        changes = changes.then(mapped, &step.body, |o| o);
        at = step.body;
    }
    // the bosses: each with the column under its footprint
    let reaching = |m: &MadeFace, support: FaceId| {
        body.edge(m.edge)
            .is_some_and(|e| e.fins().any(|f| f.face == support))
    };
    for f in &kept.features {
        let Some(Column {
            frame,
            segs,
            footbox,
            over,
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
        // the column's box, and the rounds that do not roll on the support kept clear of it
        let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
        let rect_at = |[x0, y0, x1, y1]: [f64; 4], h: f64| {
            [[x0, y0], [x1, y0], [x1, y1], [x0, y1]].map(|[a, b]| o + x * a + y * b + up * h)
        };
        let column_box = match over {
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
        let region = Region::new(segs.clone(), Vec::new(), cx.doc.resolution())
            .map_err(|e| refuse(f.support)(KeepError::Make(e.into())))?;
        let top = if over.is_some() { 0.0 } else { height };
        let span = Span::new(Length::from_mm(-depth), Length::from_mm(top));
        let mut column = extrude(&region, frame, span, cx)
            .map_err(|e| refuse(f.support)(KeepError::Make(e)))?
            .body;
        if let Some([x0, y0, x1, y1]) = *over {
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
        let tool = boolean(body, &column, BooleanOp::Intersect, cx)
            .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
        let step = boolean(&at, &tool.body, BooleanOp::Union, cx)
            .map_err(|e| refuse(f.support)(KeepError::Boolean(e)))?;
        work += tool.report.work + step.report.work;
        // the tool's entities stand for the body's they came from, where the round left them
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
                        Origin::Face(x) => live(&at, Entity::Face(*x)),
                        Origin::Edge(x) => live(&at, Entity::Edge(*x)),
                        Origin::Vertex(x) => live(&at, Entity::Vertex(*x)),
                        _ => Origin::Free,
                    })
                    .collect(),
                None => vec![live(&at, e)],
            }
        };
        let mapped = operand_origins(step.changes, of_tool);
        carry_made(&mut made, &mut fills, &mapped, &step.body);
        changes = changes.then(mapped, &step.body, |o| o);
        at = step.body;
    }
    // the through cuts: the round less its fill in each cut's prism, `R0 \ (C \ B)`
    for f in &kept.features {
        let Some(Through { frame, segs }) = &f.through else {
            continue;
        };
        let o = frame.origin();
        let up: Vec3 = frame.z().into();
        // the prism runs past the round and the body each way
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
        let region = Region::new(segs.clone(), Vec::new(), cx.doc.resolution())
            .map_err(|e| refuse(f.support)(KeepError::Make(e.into())))?;
        let span = Span::new(Length::from_mm(-reach), Length::from_mm(reach));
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
    Ok(Blended {
        removed,
        ..Blended::new(Done::new(at, changes, report), made, fills)
    })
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
fn carry_made(made: &mut Vec<MadeFace>, fills: &mut [crate::MadeFill], c: &Changes, out: &Brep) {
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
