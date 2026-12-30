// Written for solidcorex. Apache-2.0.
//! The offset surfaces of a body's faces, a distance per face (research 80 row OF2): the
//! step the executive (`OF3a`'s `offset_faces` with its `Join`) builds on.

use std::collections::BTreeSet;

use scx_brep::{Brep, Face, FaceId, FaceSide};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::units::Length;
use scx_surface::Surface;

use crate::error::{OffsetFacesError, OffsetSurfaceError, Part};
use crate::surface::{Apex, SurfaceOffset, offset_with};

/// One face's offset.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct FaceOffset {
    /// The face.
    pub face: FaceId,
    /// The distance asked, away from the material (see [`offset_surfaces`]).
    pub distance: Length,
    /// The same distance along the surface's natural normal: `distance` where the material
    /// is behind the normal (or there is none), `-distance` where it is in front.
    pub along: Length,
    /// The face's surface offset by `along`.
    pub offset: SurfaceOffset,
}

/// The offset surface of each face in `asks`, each by its own distance, in the order asked.
///
/// A distance is measured away from the material: a positive one moves a solid's face
/// outward, growing the solid, and a negative one inward. A face with solid on one side only
/// has that direction; a sheet's face (no solid on either side) takes its natural normal,
/// `S_u x S_v`. Each surface is offset by kind over the face's box in uv (a cone's limit
/// over the face's extent, the radii it reaches)
/// ([`offset_surface`](crate::offset_surface)); the faces' edges and their neighbours are not touched.
/// What an offset rests on without proof is [`Surface::offset_rests_on`]'s to say, of the face's surface.
///
/// # Errors
///
/// - [`OffsetFacesError::NoFace`] for a face not in `body`, [`OffsetFacesError::Repeated`]
///   for a face asked twice, [`OffsetFacesError::Interior`] for a face with solid on both
///   sides, all before any surface is offset;
/// - [`OffsetFacesError::Face`] with the first face's refusal, in the order asked
///   ([`offset_surface`](crate::offset_surface): a collapse, a fold, a spindle, a missing box, the budget);
/// - [`OffsetFacesError::Stopped`] when the stop is set between faces.
pub fn offset_surfaces(
    body: &Brep,
    asks: &[(FaceId, Length)],
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceOffset>, OffsetFacesError> {
    surfaces_with(body, asks, Apex::Carried, aim, budget, stop)
}

/// [`offset_surfaces`] with the [`Apex`] rule named: under [`Apex::Rim`] the caller makes the
/// edge an apex moved off the axis leaves.
pub(crate) fn surfaces_with(
    body: &Brep,
    asks: &[(FaceId, Length)],
    apex: Apex,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceOffset>, OffsetFacesError> {
    let made = offsets_by(body, asks, stop, |face, along| {
        // A cone's limit is judged on the radii the face reaches, so it reads the face's
        // extent (research 81 §45); a fit covers the enclosure, which holds every pcurve.
        let reach = || match face.surface() {
            Surface::Cone(_) => face.uv_extent(),
            _ => face.uv_box(),
        };
        offset_with(
            face.surface(),
            along,
            (reach, None),
            apex,
            (aim, None, Proofs::Prove),
            budget,
            stop,
        )
    })?;
    Ok(made
        .into_iter()
        .map(|(face, distance, along, offset)| FaceOffset {
            face,
            distance,
            along,
            offset,
        })
        .collect())
}

/// [`offset_surfaces`]' checks and sides, each face's offset made by `make` from the face
/// and its distance along the surface's natural normal: `(face, distance, along, made)` in
/// the order asked.
pub(crate) fn offsets_by<T>(
    body: &Brep,
    asks: &[(FaceId, Length)],
    stop: &Stop,
    make: impl FnMut(Face<'_>, Length) -> Result<T, OffsetSurfaceError>,
) -> Result<Vec<(FaceId, Length, Length, T)>, OffsetFacesError> {
    offsets_naming(body, asks, stop, false, make)
}

/// [`offsets_by`], where a face's fold refuses, naming the least largest wall over that face
/// and the faces after it ([`least_fold`], the pin's #33649): for the fold check run before
/// an offset is built (`crate::meets::folds_first`).
pub(crate) fn offsets_naming_least_fold<T>(
    body: &Brep,
    asks: &[(FaceId, Length)],
    stop: &Stop,
    make: impl FnMut(Face<'_>, Length) -> Result<T, OffsetSurfaceError>,
) -> Result<Vec<(FaceId, Length, Length, T)>, OffsetFacesError> {
    offsets_naming(body, asks, stop, true, make)
}

/// The faces of `asks`, each with its distance and that distance along the face's natural normal.
///
/// # Errors
///
/// [`OffsetFacesError`] for the first face not in `body`, asked twice or with material on both
/// sides.
pub(crate) fn asked_faces<'a>(
    body: &'a Brep,
    asks: &[(FaceId, Length)],
) -> Result<Vec<(Face<'a>, Length, Length)>, OffsetFacesError> {
    let mut seen = BTreeSet::new();
    let mut faces = Vec::with_capacity(asks.len());
    for &ask in asks {
        faces.push(asked_face(body, ask, &mut seen)?);
    }
    Ok(faces)
}

/// The next of [`asked_faces`], after those in `seen`.
///
/// # Errors
///
/// As there.
pub(crate) fn asked_face<'a>(
    body: &'a Brep,
    (id, distance): (FaceId, Length),
    seen: &mut BTreeSet<FaceId>,
) -> Result<(Face<'a>, Length, Length), OffsetFacesError> {
    let face = body.face(id).ok_or(OffsetFacesError::NoFace { face: id })?;
    if !seen.insert(id) {
        return Err(OffsetFacesError::Repeated { face: id });
    }
    let solid = |side| face.shell(side).region().is_solid();
    let along = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (true, true) => return Err(OffsetFacesError::Interior { face: id }),
        (true, false) => Length::from_mm(-distance.mm()),
        (false, _) => distance,
    };
    Ok((face, distance, along))
}

fn offsets_naming<T>(
    body: &Brep,
    asks: &[(FaceId, Length)],
    stop: &Stop,
    least: bool,
    mut make: impl FnMut(Face<'_>, Length) -> Result<T, OffsetSurfaceError>,
) -> Result<Vec<(FaceId, Length, Length, T)>, OffsetFacesError> {
    let faces = asked_faces(body, asks)?;
    let mut made = Vec::with_capacity(faces.len());
    for (i, &(face, distance, along)) in faces.iter().enumerate() {
        stop.check().map_err(|_| OffsetFacesError::Stopped)?;
        let id = face.id();
        match make(face, along) {
            Ok(offset) => made.push((id, distance, along, offset)),
            Err(cause) if !least => return Err(OffsetFacesError::Face { face: id, cause }),
            Err(cause) => {
                let rest = faces.get(i + 1..).unwrap_or_default();
                return Err(least_fold(id, cause, rest, stop, &mut make));
            }
        }
    }
    Ok(made)
}

/// The refusal of face `id`'s offset (`cause`), where it folds, named by the least largest
/// wall over every face asked, not only `id`'s (the pin's `least_fold_of_faces`, #33649,
/// T-5017): the first face found folding is not always the one that curves tightest (two
/// strips of apex radii 10 and 2.5, found in that order: a wall of 3 is under the first's 10
/// and still folds the second). The faces before `id` made their offsets at this distance,
/// so none of them folds below it: only the faces after it (`rest`) are made, in order, the
/// first of equals kept (equal to within rounding, [`below`]). A face of `rest` refused for any other reason is passed over (it
/// would be refused for its own); any other refusal of `id` is returned as it is.
// perf: on the fold refusal path only, every later face's offset is made once more (the pin
// tests them beside one another; scx serially, core crates serial).
fn least_fold<T>(
    id: FaceId,
    cause: OffsetSurfaceError,
    rest: &[(Face<'_>, Length, Length)],
    stop: &Stop,
    make: &mut impl FnMut(Face<'_>, Length) -> Result<T, OffsetSurfaceError>,
) -> OffsetFacesError {
    let fold_wall = |c: &OffsetSurfaceError| match c {
        OffsetSurfaceError::Collapses {
            part: Part::Fold { .. },
            at,
            ..
        } => Some(at.abs()),
        _ => None,
    };
    let Some(mut least) = fold_wall(&cause) else {
        return OffsetFacesError::Face { face: id, cause };
    };
    let (mut face, mut cause) = (id, cause);
    for &(f, _, along) in rest {
        if stop.check().is_err() {
            return OffsetFacesError::Stopped;
        }
        if let Err(c) = make(f, along)
            && let Some(wall) = fold_wall(&c).filter(|&w| below(w, least))
        {
            (least, face, cause) = (wall, f.id(), c);
        }
    }
    OffsetFacesError::Face { face, cause }
}

/// Whether fold wall `w` is below `least` by more than rounding: two faces of one least
/// radius (the folding form wall's faces 0 and 2) read it in different last bits, and the
/// first of them keeps the name.
pub(crate) fn below(w: f64, least: f64) -> bool {
    w < least * (1.0 - 1e-9)
}
