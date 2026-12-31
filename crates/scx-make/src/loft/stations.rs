// Written for solidcorex. Apache-2.0.
// After solidcore at commit 303f928276: `solidcore-ops/src/sweep.rs` (`sweep_stations`,
// `maps_ok`, `MAX_STATIONS`, `MAX_STATION_CURVES`, `MAX_COORD`).
// Upstream record (verbatim from that file): Sweeps: planar faces, extrusion (straight or
// drafted), revolution, sweep along a path, loft through sections or to a point, the sweep
// of a profile placed at stations, the screw sweep of a thread or coil, and curves
// projected onto or sectioning a face (named by its record index through the body's
// [`Order`]). Profiles, paths and sections are lists of [`Curve`]s; each sweep returns a
// new body.
// Changes: the skin is the curve-by-curve loft's ([`loft_sheet`], [`loft_capped`]), the
// pin's skin primitive through the placed sections; a joined sweep closes its skin on itself
// where the last section is the first started at a joint ([`loft_joined`]), decided before
// the skin is made, where the pin stitches the open skin's end loops by their geometry.
// Errors are typed.

//! [`sweep_stations`]: a profile swept through placed stations (the pin's `sweep_stations`).
//!
//! Each station is an affine map ([`Affine`]); the profile's curves, each in its exact NURBS
//! form, are carried by it exactly (their control points mapped, their knots and weights
//! kept), and the sections so placed are skinned through, of degree 3 across them or one less
//! than their count, as the pin's skin primitive skins them: curve `k` of every section on
//! column `k`, a plane section turned or restarted to follow the one before
//! ([`loft_sheet`](super::loft_sheet)).
//!
//! **Ends** ([`StationEnds`]): open, a sheet; capped, plane caps on the first and last
//! sections, a solid ([`loft_capped`](super::loft_capped)); joined, the skin closed on itself
//! where the last section is the first started at one of its joints (a sweep round a closed
//! path), a solid with no caps.

use std::sync::Arc;

use scx_brep::op::{Cx, Warning};
use scx_curve::Curve;
use scx_num::math::Affine;

use super::build::MAX_DEGREE;
use super::error::{LoftError, LoftRefusal};
use super::leave::Leave;
use super::rules::LoftRules;
use super::sheet::{LoftCapped, LoftSheet, loft_capped, loft_joined, loft_sheet};
use crate::error::MakeError;
use crate::nurbs_form::{FormFault, exact_form};
use crate::{Made, PatchSide};

/// The most stations of a sweep (the pin's `MAX_STATIONS`).
pub const MAX_STATIONS: usize = 4096;
/// How far a station may move the origin, on each axis (mm; the pin's `MAX_COORD`).
const MAX_COORD: f64 = 1e9;
/// How long a station may make an axis: below this (the pin's `maps_ok`).
const MAX_AXIS: f64 = 1e6;
/// The conditioning a station's map must be proved above (the pin's `maps_ok`).
const REGULAR: f64 = 1e-9;

/// How a sweep through stations ends (the pin's `Ends`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StationEnds {
    /// Open: a sheet, or a tube with no caps.
    Open,
    /// Capped by planes on the first and last sections: a solid.
    Capped,
    /// Closed on itself, the last section being the first: a solid with no caps.
    Joined,
}

/// The faces of a sweep through stations, as it ends.
#[derive(Debug, Clone, PartialEq)]
pub enum StationFaces {
    /// [`StationEnds::Open`]: the sheet's faces.
    Open(LoftSheet),
    /// [`StationEnds::Capped`]: the walls and the caps.
    Capped(LoftCapped),
    /// [`StationEnds::Joined`]: the walls, closed on themselves.
    Joined(LoftSheet),
}

impl crate::Record for StationFaces {
    fn warnings(&self) -> &[Warning] {
        match self {
            Self::Open(faces) | Self::Joined(faces) => &faces.warnings,
            Self::Capped(faces) => &faces.warnings,
        }
    }
}

/// `profile` swept through `stations`, ended by `ends` (the [module](self)'s construction):
/// curve `k` of the profile placed by station `s` is curve `k` of section `s`, and the faces
/// are traced to them.
///
/// The work is one map of each curve's control points per station, and the curve-by-curve
/// loft's through the sections ([`loft_sheet`](super::loft_sheet)).
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError::Refused`]: [`LoftRefusal::StationCount`] for fewer
/// than two stations or more than [`MAX_STATIONS`]; [`LoftRefusal::StationMap`] for a map not
/// finite, moving the origin past 1e9 mm, stretching an axis to 1e6 or more, or not proved
/// regular to 1e-9 (the pin's `maps_ok`); [`LoftRefusal::Form`] for a curve with no exact
/// NURBS form; and the loft's own: [`loft_sheet`](super::loft_sheet)'s (open),
/// [`loft_capped`](super::loft_capped)'s (capped), and for joined ends
/// [`LoftRefusal::NotJoined`] where the last section is not the first started at one of its
/// joints.
pub fn sweep_stations(
    profile: &[PatchSide],
    stations: &[Affine],
    ends: StationEnds,
    cx: &mut Cx<'_>,
) -> Result<Made<StationFaces>, MakeError> {
    let refused = |r| MakeError::from(LoftError::Refused(r));
    if !(2..=MAX_STATIONS).contains(&stations.len()) {
        return Err(refused(LoftRefusal::StationCount {
            count: stations.len(),
        }));
    }
    if let Some(station) = stations.iter().position(|s| !map_ok(s)) {
        return Err(refused(LoftRefusal::StationMap { station }));
    }
    let mut forms = Vec::with_capacity(profile.len());
    for (curve, side) in profile.iter().enumerate() {
        let form = exact_form(&side.curve, side.interval).map_err(|f| match f {
            FormFault::Nurbs(e) => MakeError::from(LoftError::from(e)),
            FormFault::Interval => refused(LoftRefusal::Form { section: 0, curve }),
        })?;
        forms.push(Curve::Nurbs(Arc::new(form)));
    }
    let mut sections = Vec::with_capacity(stations.len());
    for (section, a) in stations.iter().enumerate() {
        cx.stop.check()?;
        let mut placed = Vec::with_capacity(forms.len());
        for (curve, form) in forms.iter().enumerate() {
            let (image, _) = form
                .transformed(a)
                .map_err(|_| refused(LoftRefusal::Form { section, curve }))?;
            let Curve::Nurbs(n) = &image else {
                return Err(refused(LoftRefusal::Form { section, curve }));
            };
            let domain = n.domain();
            placed.push(PatchSide::new(image, domain));
        }
        sections.push(placed);
    }
    let (body, faces) = match ends {
        StationEnds::Open => {
            let free = [Leave::default(); 2];
            let Made { body, faces } = loft_sheet(&sections, MAX_DEGREE, free, cx)?;
            (body, StationFaces::Open(faces))
        }
        StationEnds::Capped => {
            let Made { body, faces } =
                loft_capped(&sections, MAX_DEGREE, LoftRules::as_saved(), cx)?;
            (body, StationFaces::Capped(faces))
        }
        StationEnds::Joined => {
            let Made { body, faces } = loft_joined(&sections, MAX_DEGREE, cx)?;
            (body, StationFaces::Joined(faces))
        }
    };
    Ok(Made { body, faces })
}

/// The pin's `maps_ok` for one station: finite, its translation within [`MAX_COORD`] on each
/// axis, each axis's image shorter than [`MAX_AXIS`], and proved regular to [`REGULAR`].
fn map_ok(a: &Affine) -> bool {
    let t = a.translation_part();
    a.is_finite()
        && [t.x, t.y, t.z].iter().all(|x| x.abs() <= MAX_COORD)
        && a.axis_lengths().iter().all(|&l| l < MAX_AXIS)
        && a.is_regular(REGULAR).is_yes()
}
