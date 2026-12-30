// Written for solidcorex. Apache-2.0.
//! [`TessSpec`]: what a tessellation is asked to hold.

use std::sync::Arc;

use scx_num::fmath::asin;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, sqrt};

use crate::error::{TessError, TessRefusal};

/// What a tessellation holds: a chord bound, and optionally a turning bound and a longest
/// segment. Every value is checked when the spec is made, against the resolution of the
/// document its bodies belong to; a body of another resolution is refused
/// ([`TessRefusal::Resolution`]).
///
/// - **Chord.** No point of a segment or triangle lies farther than `chord` from the curve
///   or surface it stands for, and no point of those farther from the mesh. A proved bound,
///   not a target (research 72 §6.2, §12.4 row 6).
/// - **Angle** (radians). No segment turns its curve's tangent by more, and none is longer
///   than the length over which an adjacent face's normal could turn by more, or, on a ring
///   torus, the face's normal turns by no more along it (read for its direction: a parallel
///   turns it `|cos psi|` per radian, so the outer equator's segments may be longer than the
///   tube's radius allows, PF1697).
/// - **Angle floor** (a sag). No radius is divided for the angle into facets that sag less
///   than the floor: where a turn of the angle sags less, `r (1 - cos(angle / 2)) < floor`,
///   the turn that sags the floor binds instead ([`turn_at`]), so a tiny radius on a large
///   body takes few facets ([`crate::MeshTolerance`]).
///   A NURBS face or edge, with no one radius, keeps the angle everywhere.
/// - **Edge length.** No segment is longer.
/// - **Smallest angle** (radians, the pin's `MeshSpec::min_angle`). Each face is shaped
///   after it holds the chord: a point at the circumcentre of each triangle sharper than
///   the angle, or, where that point would cross or crowd a boundary segment (Ruppert's
///   rule), that segment's edge cut at its middle parameter and every face planned again.
///   An aim, not a bound: a corner of the boundary sharper than the angle keeps it, and a
///   face that rounds leave short is named in [`crate::PlanStats::unshaped`]. With it,
///   planar faces are triangulated with inner points too. Without it nothing is shaped.
///   [`TessSpec::with_faces`] keeps the faces on a plane, or the curved ones, out of it.
/// - **Size field** ([`SizeField`], the pin's `size_at`). The longest side a segment or
///   triangle may have at a point; where it asks for less than the edge length (or the edge
///   length is not set), it is the longest side there, read at the middle of each edge
///   segment and each triangle side. Never below the resolution's zone. Where it asks for
///   nothing (`None`) nothing changes.
///
/// There is no default: an invalid chord is refused, never replaced (the pin's 0.05 mm).
#[derive(Debug, Clone, PartialEq)]
pub struct TessSpec {
    chord: Length,
    resolution: Resolution,
    angle: Option<f64>,
    angle_floor: Option<Length>,
    edge_length: Option<Length>,
    min_angle: Option<f64>,
    size_field: Option<SizeField>,
    faces: FaceModes,
}

/// How a mesh meshes the faces that lie on a plane (the pin's `PlanarFaces`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum PlanarFaces {
    /// As every face: held to the edge length and the size field, and shaped to the smallest
    /// angle where the spec asks one.
    #[default]
    Shaped,
    /// As few triangles as the boundary allows: any triangulation of a plane's boundary is
    /// exact, so the face takes no size, no inner points and no shaping, and an edge between
    /// two such faces is not held to the edge length (a box is 12 triangles). A curved
    /// neighbour still sets the points of the edges it shares, so the mesh stays closed. A
    /// flat face that is a spline is a curved one here.
    Compact,
}

/// How a mesh meshes the faces that do not lie on a plane (the pin's `CurvedFaces`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum CurvedFaces {
    /// Held to the chord and the sizes asked, then shaped to the smallest angle where the spec
    /// asks one.
    #[default]
    Shaped,
    /// Held to the chord and the sizes asked alone: no point is added, and no edge cut, for a
    /// triangle only because it is sharp. Far fewer triangles on a narrow or long face.
    Chord,
}

/// How a mesh meshes each kind of face ([`TessSpec::with_faces`], the pin's `FaceModes`). A
/// [`PlanarFaces`] alone leaves the curved faces shaped.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct FaceModes {
    /// The faces on a plane.
    pub planar: PlanarFaces,
    /// The others.
    pub curved: CurvedFaces,
}

impl From<PlanarFaces> for FaceModes {
    fn from(planar: PlanarFaces) -> Self {
        Self {
            planar,
            curved: CurvedFaces::Shaped,
        }
    }
}

/// The smallest angle a shaped mesh aims for unless asked otherwise: 25°, in radians (the
/// pin's `MESH_MIN_ANGLE`).
pub const MESH_MIN_ANGLE: f64 = 25.0 * core::f64::consts::PI / 180.0;

/// The largest smallest angle a shaped mesh takes: 30°, in radians (the pin's
/// `MAX_MESH_MIN_ANGLE`). Past about 30° Delaunay refinement need not end: each point it adds
/// can make new triangles sharper than the angle.
pub const MAX_MESH_MIN_ANGLE: f64 = 30.0 * core::f64::consts::PI / 180.0;

/// The most segments a face's boundary takes from the turning bound (the pin's
/// `MAX_ANGLE_BOUNDARY`): past it the face's curved edges are sampled again under
/// [`TessSpec::relaxed`] (a plate with a thousand small holes is not worth a hundred times the
/// work to draw each hole round).
pub const MAX_ANGLE_BOUNDARY: usize = 4096;

/// How often a crowded face's turning bound is doubled before only the chord is left (the
/// pin's `MAX_RELAX`).
pub const MAX_RELAX: u8 = 4;

impl TessSpec {
    /// A spec holding `chord`, for bodies of resolution `resolution`.
    ///
    /// # Errors
    ///
    /// [`TessRefusal::Chord`] for a chord that is not finite or not above the resolution's
    /// zone: a bound below what the document can tell apart proves nothing.
    pub fn new(chord: Length, resolution: Resolution) -> Result<Self, TessError> {
        if above(chord, resolution) {
            Ok(Self {
                chord,
                resolution,
                angle: None,
                angle_floor: None,
                edge_length: None,
                min_angle: None,
                size_field: None,
                faces: FaceModes::default(),
            })
        } else {
            Err(TessError::Refused(TessRefusal::Chord { value: chord.mm() }))
        }
    }

    /// The same, holding the turning bound `radians` too.
    ///
    /// # Errors
    ///
    /// [`TessRefusal::Angle`] for an angle that is not finite or not above zero.
    pub fn with_angle(self, radians: f64) -> Result<Self, TessError> {
        if radians.is_finite() && radians > 0.0 {
            Ok(Self {
                angle: Some(radians),
                ..self
            })
        } else {
            Err(TessError::Refused(TessRefusal::Angle { value: radians }))
        }
    }

    /// The same, the turning bound widened where it sags less than `sag` ([`turn_at`]).
    ///
    /// # Errors
    ///
    /// [`TessRefusal::AngleFloor`] for a sag that is not finite or is negative.
    pub fn with_angle_floor(self, sag: Length) -> Result<Self, TessError> {
        if sag.mm().is_finite() && sag.mm() >= 0.0 {
            Ok(Self {
                angle_floor: Some(sag),
                ..self
            })
        } else {
            Err(TessError::Refused(TessRefusal::AngleFloor {
                value: sag.mm(),
            }))
        }
    }

    /// The same, with no segment of an edge longer than `length`.
    ///
    /// In a mesh shaped to a smallest angle ([`TessSpec::with_min_angle`]) no side of a triangle
    /// is longer either, on flat faces as on curved ones, but for a face [`FaceModes`] takes out
    /// of the shaping and a curved one the mesh names as left unshaped: there it is as in a mesh
    /// not shaped. That one holds the sides on its curved faces too if it is proved; one checked
    /// by samples may leave longer ones inside them. Its flat faces are triangulated from their
    /// boundaries' points alone, with sides as long as those make them.
    ///
    /// # Errors
    ///
    /// [`TessRefusal::EdgeLength`] for a length that is not finite or not above the
    /// resolution's zone.
    pub fn with_edge_length(self, length: Length) -> Result<Self, TessError> {
        if above(length, self.resolution) {
            Ok(Self {
                edge_length: Some(length),
                ..self
            })
        } else {
            Err(TessError::Refused(TessRefusal::EdgeLength {
                value: length.mm(),
            }))
        }
    }

    /// The same, shaped to the smallest angle `radians` ([`MESH_MIN_ANGLE`] the pin's
    /// default).
    ///
    /// # Errors
    ///
    /// [`TessRefusal::MinAngle`] for an angle not in (0, [`MAX_MESH_MIN_ANGLE`]].
    pub fn with_min_angle(self, radians: f64) -> Result<Self, TessError> {
        if radians > 0.0 && radians <= MAX_MESH_MIN_ANGLE {
            Ok(Self {
                min_angle: Some(radians),
                ..self
            })
        } else {
            Err(TessError::Refused(TessRefusal::MinAngle { value: radians }))
        }
    }

    /// The same, with the size field `field` (see the type's docs).
    #[must_use]
    pub fn with_size_field(self, field: SizeField) -> Self {
        Self {
            size_field: Some(field),
            ..self
        }
    }

    /// The same, with its faces on a plane and its curved faces meshed as `faces` says.
    #[must_use]
    pub fn with_faces(self, faces: impl Into<FaceModes>) -> Self {
        Self {
            faces: faces.into(),
            ..self
        }
    }

    /// How each kind of face is meshed.
    #[must_use]
    pub const fn faces(&self) -> FaceModes {
        self.faces
    }

    /// The size field, if one is set.
    #[must_use]
    pub const fn size_field(&self) -> Option<&SizeField> {
        self.size_field.as_ref()
    }

    /// The smallest angle asked, in radians: what each kind of face shaped ([`FaceModes`]) is
    /// shaped to ([`TessSpec::planar_min_angle`], [`TessSpec::curved_min_angle`]).
    #[must_use]
    pub const fn min_angle(&self) -> Option<f64> {
        self.min_angle
    }

    /// The smallest angle a face on a plane is shaped to, in radians.
    #[must_use]
    pub const fn planar_min_angle(&self) -> Option<f64> {
        match self.faces.planar {
            PlanarFaces::Shaped => self.min_angle,
            PlanarFaces::Compact => None,
        }
    }

    /// The smallest angle a curved face is shaped to, in radians.
    #[must_use]
    pub const fn curved_min_angle(&self) -> Option<f64> {
        match self.faces.curved {
            CurvedFaces::Shaped => self.min_angle,
            CurvedFaces::Chord => None,
        }
    }

    /// The angle a curved face's poles are fanned at, in radians (the pin's `ring_angle`):
    /// the smallest angle it is shaped to; for a face to the chord alone, which asks none, a
    /// quarter turn, so a pole's ring starts at its fewest sides and is divided only where a
    /// side sags past the chord. `None` where the spec asks no angle: no pole is fanned.
    #[must_use]
    pub fn pole_angle(&self) -> Option<f64> {
        self.min_angle.map(|asked| match self.faces.curved {
            CurvedFaces::Shaped => asked,
            CurvedFaces::Chord => core::f64::consts::FRAC_PI_2,
        })
    }

    /// The chord bound.
    #[must_use]
    pub const fn chord(&self) -> Length {
        self.chord
    }

    /// The resolution the spec was checked against.
    #[must_use]
    pub const fn resolution(&self) -> Resolution {
        self.resolution
    }

    /// The turning bound, in radians.
    #[must_use]
    pub const fn angle(&self) -> Option<f64> {
        self.angle
    }

    /// The same with the turning bound doubled `level` times, for a crowded face's edges (the
    /// pin's `Turn::relaxed`, see [`MAX_ANGLE_BOUNDARY`]): from level [`MAX_RELAX`], or once
    /// the bound passes half a turn, no turning bound at all (the chord alone). The chord, the
    /// edge length and the size field are unchanged.
    #[must_use]
    pub fn relaxed(&self, level: u8) -> Self {
        let angle = self.angle.and_then(|a| {
            let a = a * f64::from(1u32 << u32::from(level.min(MAX_RELAX)));
            (level == 0 || (level < MAX_RELAX && a < core::f64::consts::PI)).then_some(a)
        });
        Self {
            angle,
            ..self.clone()
        }
    }

    /// The sag below which the turning bound does not bind.
    #[must_use]
    pub const fn angle_floor(&self) -> Option<Length> {
        self.angle_floor
    }

    /// The turning bound at radius of curvature `rho` (mm), widened to the turn that sags the
    /// floor ([`turn_at`]).
    #[must_use]
    pub fn angle_at(&self, rho: f64) -> Option<f64> {
        turn_at(self.angle, self.angle_floor.map_or(0.0, Length::mm), rho)
    }

    /// The longest segment.
    #[must_use]
    pub const fn edge_length(&self) -> Option<Length> {
        self.edge_length
    }

    /// Refuses a body of another resolution.
    ///
    /// # Errors
    ///
    /// [`TessRefusal::Resolution`] when `body` is not the spec's resolution.
    pub fn check(&self, body: Resolution) -> Result<(), TessError> {
        if body == self.resolution {
            Ok(())
        } else {
            Err(TessError::Refused(TessRefusal::Resolution {
                spec: self.resolution.zone().mm(),
                body: body.zone().mm(),
            }))
        }
    }
}

/// A size function: the longest side asked at a point of space, in mm, or `None` where it
/// asks for nothing (the pin's `size_at`, whose non-finite or non-positive value meant the
/// same). Held by [`TessSpec::with_size_field`]; two fields are equal when they are the same
/// function.
#[derive(Clone)]
pub struct SizeField(Arc<dyn Fn(Point3) -> Option<Length> + Send + Sync>);

impl SizeField {
    /// The field `f`, read from many threads.
    #[must_use]
    pub fn new(f: impl Fn(Point3) -> Option<Length> + Send + Sync + 'static) -> Self {
        Self(Arc::new(f))
    }

    /// The side asked at `p`, in mm, at least `zone`; `None` for no ask (or one that is not
    /// finite and above zero).
    #[must_use]
    pub fn at(&self, p: Point3, zone: f64) -> Option<f64> {
        (self.0)(p)
            .map(Length::mm)
            .filter(|s| s.is_finite() && *s > 0.0)
            .map(|s| s.max(zone))
    }
}

impl core::fmt::Debug for SizeField {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str("SizeField(..)")
    }
}

impl PartialEq for SizeField {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.0, &other.0)
    }
}

/// The turning bound at radius `rho`: `angle`, or the wider turn that sags `floor` there; none
/// where half a circle sags no more. With no floor (`0.0`) always `angle`.
///
/// It widens without a jump as `rho` shrinks. A proved NURBS edge has no one radius and keeps the
/// angle.
#[must_use]
pub fn turn_at(angle: Option<f64>, floor: f64, rho: f64) -> Option<f64> {
    if floor <= 0.0 {
        return angle;
    }
    // A chord turning by `t` sags `2 rho sin^2(t / 4)`.
    let share = floor / (2.0 * rho);
    angle
        .filter(|_| share < 0.5)
        .map(|a| a.max(4.0 * asin(sqrt(share))))
}

fn above(l: Length, res: Resolution) -> bool {
    l.mm().is_finite() && l.mm() > res.zone().mm()
}

#[cfg(test)]
mod tests {
    use scx_num::fmath::{cos, sin};

    use super::turn_at;

    /// The bound meets the angle at the limit radius, sags the floor below it, and ends where
    /// half a circle sags no more.
    #[test]
    fn the_turn_widens_to_the_floors_sag_under_the_limit_radius() {
        let (angle, floor) = (0.045, 3e-5);
        let limit = floor / (1.0 - cos(0.5 * angle));
        for rho in [limit * (1.0 + 1e-9), 2.0 * limit, 1e3 * limit] {
            assert_eq!(turn_at(Some(angle), floor, rho), Some(angle));
        }
        let at = turn_at(Some(angle), floor, limit).unwrap();
        assert!((at - angle).abs() < 1e-9 * angle, "{at}");
        let mut last = angle;
        for share in [0.99, 0.5, 0.1, 0.01] {
            let rho = share * limit;
            let turn = turn_at(Some(angle), floor, rho).unwrap();
            assert!(turn > last, "{share}: {turn}");
            let half = sin(0.25 * turn);
            let sag = 2.0 * rho * half * half;
            assert!((sag - floor).abs() < 1e-9 * floor, "{share}: {sag}");
            last = turn;
        }
        assert_eq!(turn_at(Some(angle), floor, floor), None);
        assert_eq!(turn_at(Some(angle), 0.0, floor), Some(angle));
        assert_eq!(turn_at(None, floor, limit), None);
    }
}
