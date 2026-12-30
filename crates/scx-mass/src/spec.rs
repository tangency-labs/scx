// Written for solidcorex. Apache-2.0.
//! What a measurement is asked for and what it gives back.

use scx_num::cert::Owed;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{MassError, MassRefusal};

/// A relative accuracy: finite, in `(0, 1]`. Each piece of each integral is held to a tenth
/// of it against the larger of its own size and its share of the entity's size, so a
/// result's error is of order `accuracy` times the entity's size; every result states the
/// estimate it reached.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct RelAccuracy(f64);

impl RelAccuracy {
    /// Whether `error` is within this accuracy of `value`.
    pub(crate) fn holds(self, value: f64, error: f64) -> bool {
        error <= self.0 * value.abs()
    }

    /// `value`, checked.
    ///
    /// # Errors
    ///
    /// [`MassRefusal::BadAccuracy`] for a value not finite or not in `(0, 1]`.
    pub fn new(value: f64) -> Result<Self, MassError> {
        if value.is_finite() && value > 0.0 && value <= 1.0 {
            Ok(Self(value))
        } else {
            Err(MassError::Refused(MassRefusal::BadAccuracy { value }))
        }
    }

    /// The value.
    #[must_use]
    pub const fn get(self) -> f64 {
        self.0
    }
}

/// A value and the integrator's estimate of its error: an estimate, not a proved bound.
/// It is the Kronrod and Gauss values' difference, summed over the pieces with the inner
/// integrals' estimates carried through, plus a first-order bound of the floating-point
/// rounding (research 72 §14.31): the samples' rounding, the rules' sums and the shifts, so
/// that a value whose terms cancel (a thin shell, a face far from the reference) states
/// what the cancellation cost. The truncation part stays an estimate.
///
/// **It can be over the accuracy asked**, by far, and the value is still given: where a net has a
/// wall between two knots a few floats apart, where a body's stored gaps or its coordinates' own
/// rounding are what limits it, or where a trim's turn was not found. [`Estimate::reached`]
/// compares the two; a caller that decides by the value reads it first, or [`Estimate::error`]. A
/// miss that no sample shows is in neither. What a trim may hide by passing a knot line of a net
/// between two samples is counted in the error as so much area at sixteen times the face's mean: also
/// an estimate, and too little where the net is far steeper just there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Estimate {
    /// The value.
    pub value: f64,
    /// The estimated absolute error, at least zero: of the body as it is held. What an import moved
    /// a face by to hold it (`scx_step`'s `Recognition::deviation`) is on the import's record, and no
    /// part of this.
    pub error: f64,
    /// Whether `error` is at most the accuracy asked times the value: that comparison and no
    /// more, but for a value that owes [`Owed::MissedRun`]. There a part of the error has nothing
    /// measured behind it, and this is false however small it is. The error is an estimate, so
    /// true is no certificate that the value is that near. False is no ordinary success: the
    /// value may hold no digit asked for.
    pub reached: bool,
    /// Of an area, [`Mass::area_edges`]: an estimate, not a bound, and no part of `error`, of
    /// what the stored edges' standing off the surfaces moves it by. Zero for a volume or a
    /// length.
    pub edges: f64,
    /// As [`Mass::gaps_proved`]; true for a length.
    pub gaps_proved: bool,
    /// As [`Mass::rounding_estimated`]; false for an area or a length.
    pub rounding_estimated: bool,
    /// As [`Mass::area_owed`]; `None` for a volume or a length.
    pub area_owed: Option<Owed>,
    /// [`Owed::ScxRetry`] where scx's own integration retry made part of the value (PF1222:
    /// a face's or edge's first attempt gave up and it was integrated again on looser terms);
    /// before it [`Owed::MissedRun`], where the stated error holds a trim's turn the integration
    /// did not find by an estimate (PF8596), or a trim's pass over a knot line that was not found or
    /// ruled out (PF12234); `None` otherwise. A caller holding an operation's
    /// scratch owes it on the result.
    pub owed: Option<Owed>,
}

/// A symmetric 3 x 3 matrix by its six entries.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Sym3 {
    /// `(0, 0)`.
    pub xx: f64,
    /// `(1, 1)`.
    pub yy: f64,
    /// `(2, 2)`.
    pub zz: f64,
    /// `(1, 2)` and `(2, 1)`.
    pub yz: f64,
    /// `(2, 0)` and `(0, 2)`.
    pub zx: f64,
    /// `(0, 1)` and `(1, 0)`.
    pub xy: f64,
}

/// What [`mass`](crate::mass) measures.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct MassSpec {
    /// The relative accuracy.
    pub accuracy: RelAccuracy,
    /// The density, uniform: finite and above zero, 1 unless given.
    pub density: f64,
    /// Where the moments are taken about; the body box's middle, rounded to a grid, when
    /// `None`. A point outside the box costs accuracy ([`mass`](crate::mass)) and some work, which
    /// is charged.
    pub about: Option<Point3>,
}

impl MassSpec {
    /// At `accuracy`, unit density, about the body's own middle.
    #[must_use]
    pub const fn new(accuracy: RelAccuracy) -> Self {
        Self {
            accuracy,
            density: 1.0,
            about: None,
        }
    }

    /// The same at `density`, checked when measured.
    #[must_use]
    pub const fn with_density(self, density: f64) -> Self {
        Self { density, ..self }
    }

    /// The same about `about`, checked when measured.
    #[must_use]
    pub const fn with_about(self, about: Point3) -> Self {
        Self {
            about: Some(about),
            ..self
        }
    }
}

/// A body's mass properties about [`Mass::about`]: the volume integrals at unit density,
/// the boundary's area integrals, and each one's error estimate in [`Mass::error`].
///
/// The volume integrals count each face between a solid and a void region once, signed so
/// that the solid is inside; the area integrals count each face that is not between two
/// solid regions (sheets and the walls of voids included).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Mass {
    /// The reference point.
    pub about: Point3,
    /// The density.
    pub density: f64,
    /// `∫ 1 dV`.
    pub volume: f64,
    /// `∫ p dV`, `p` from [`Mass::about`].
    pub first: Vec3,
    /// `∫ p p^T dV`.
    pub second: Sym3,
    /// `∫ 1 dA` over the boundary.
    pub area: f64,
    /// An estimate, not a bound, in mm², of how far [`Mass::area`] stands from the exact body's
    /// because its stored edges stand off its faces' surfaces (PF7143). Each face's area ends
    /// at the feet of its stored edges; the ideal edge, where two surfaces meet, is about as
    /// far from there along each face as the stored one is off the surfaces, and which way no
    /// measure of the body can tell. It is the largest distance found along each use closed
    /// onto its edge (one with a recorded accuracy), times the edge's length: to first order,
    /// where the faces meet at a fair angle. At a sharp one the ideal edge lies further by one
    /// over the angle's sine, so nothing may be proved from it. Separate from
    /// [`Mass::error`], the measure's own, as [`Mass::removed`] is. Zero for a body with no
    /// such edge; it is of the area only, not `area_first`.
    pub area_edges: f64,
    /// Whether every gap between a face's trims and its edges that [`Mass::error`] allows for is
    /// proved no wider than it is taken for. False where one rests on a record nobody proved (a body
    /// made under [`Proofs::Sample`](scx_num::cert::Proofs::Sample), an imported file's stated
    /// accuracy) and that a short search did not prove (row PF8739; on an analytic surface only, and a volume alone,
    /// [`volume`](crate::volume), does not search), or on one that a sample contradicts and no
    /// search bounded: the error then counts the widest gap recorded or seen, and is no bound for
    /// one wider in between. True for a body with no recorded gap.
    pub gaps_proved: bool,
    /// Whether [`Mass::error`] is no bound of the volume and its moments, for a reason of its own
    /// beside `gaps_proved` and `owed` (row PF10375). Two faces that meet along an edge are each
    /// stored to the rounding of their coordinates and may stand off each other by that. What
    /// passes there is about the rounding times the edges' length times the farthest a point of
    /// the body lies from [`Mass::about`]. The error leaves the body's own size out of that
    /// distance; no body measured missed by it (88 `PF10174`), which is no proof. For a point
    /// outside the body's box it holds the rest, by an estimate: the edges are read at samples.
    /// True for a body with a face on its volume that has an edge; false for one with none, and
    /// for a mesh. Where a decision needs the volume contained, take
    /// [`enclose_volume`](crate::enclose_volume) or [`volume_sign`](crate::volume_sign).
    pub rounding_estimated: bool,
    /// [`Owed::StripArea`] where the area's error (and `area_first`'s) is an estimate and no bound though
    /// every gap may be proved: a face is closed onto an edge that stands off its trim, and its
    /// surface is not proved to turn little enough in the gap. One that folds back over in it has
    /// more area there than the gap is wide. Named beside [`Mass::owed`], which may hold a retry's
    /// debt as well. It is of the areas only.
    pub area_owed: Option<Owed>,
    /// `∫ p dA` over the boundary.
    pub area_first: Vec3,
    /// The error estimate of each.
    pub error: MassErrors,
    /// No point of the body stands farther than this from [`Mass::about`] (its box's farthest
    /// corner); infinite where that is not known.
    pub reach: f64,
    /// The most volume a shell may gain or lose and still agree with its region as this
    /// measurement's guard read it, the least over the shells; infinite where the guard read
    /// none. A copy whose shells may stand off by more is read by its own guard.
    pub guard: f64,
    /// The most, in mm³, that [`Mass::volume`] may stand from the exact body's volume
    /// because operations left out features thinner than the resolution: the sum of
    /// `Removed::bound` over `Brep::removed` (12-10 sub-resolution ruling (d), PF2791).
    /// Zero for a body nothing was left out of; a flat a round took whole
    /// (`Removal::Rounded`) adds nothing, its result being exact. It is separate from [`Mass::error`], the
    /// integration's own error: as far as that holds the exact volume lies within
    /// `error.volume + removed` of `volume`, and that is no proof while
    /// [`Mass::rounding_estimated`] is set or [`Mass::gaps_proved`] is not. It is of the volume
    /// only; the moments are not widened.
    /// Where [`Mass::removed_owed`] names a debt it is the sum of the figures there are, no
    /// bound on the volume.
    pub removed: f64,
    /// Why [`Mass::removed`] is no bound of what was left out; `None` where it is one (of what was
    /// left out alone: [`Mass::error`] has its own reservations). First a volume that is no part of it, the first the body
    /// notes (`Brep::noted`): [`Owed::LensBound`] where an operation left out a lens no proved
    /// bound reads, or an edit moved a part of what stands at one that has a bound (PF6251,
    /// PF6834); [`Owed::FilmReadApart`] where it may have left out a film between two NURBS faces
    /// read in contact at points only (PF8353). With neither, the debt of the first record whose
    /// figure is an estimate (`Removed::owed`, PF7597): [`Owed::FilmLocal`],
    /// [`Owed::RimStripWidth`], [`Owed::LegacyRemoved`]. The body keeps all of them through edits
    /// and when saved and reloaded.
    pub removed_owed: Option<Owed>,
    /// As [`Estimate::owed`]: [`Owed::MissedRun`] before any other, otherwise the first one read, face
    /// by face, of [`Owed::ScxRetry`], where a face was integrated by scx's own retry (PF1222), and
    /// [`Owed::LegacyPole`], where a face is an offset of a pole read by estimate (PF7215): the figures
    /// and their errors are of the surface so defined.
    pub owed: Option<Owed>,
}

/// One face's area and that area's first moment ([`face_area_moment`](crate::face_area_moment)).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AreaMoment {
    /// The area.
    pub area: Estimate,
    /// `∫ p dA` over the face, less the reference times the area.
    pub first: Vec3,
    /// The error estimate of `first`, per component. What [`Estimate::area_owed`] and
    /// [`Estimate::gaps_proved`] say of the area's holds for it too.
    pub first_error: Vec3,
}

/// The error estimates of a [`Mass`], field for field.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct MassErrors {
    /// Of [`Mass::volume`].
    pub volume: f64,
    /// Of [`Mass::first`], per component.
    pub first: Vec3,
    /// Of [`Mass::second`], per entry.
    pub second: Sym3,
    /// Of [`Mass::area`], as the area of each face's own surface up to the feet of its stored
    /// edges on it, where an edge or a use of it records an accuracy, and up to its trims
    /// where none does. How far the stored edges are from the ideal ones is not in it
    /// ([`Mass::area_edges`]).
    pub area: f64,
    /// Of [`Mass::area_first`], per component.
    pub area_first: Vec3,
}

impl Mass {
    /// The mass: the volume times the density.
    #[must_use]
    pub fn mass(&self) -> f64 {
        self.volume * self.density
    }

    /// Whether the stated errors are within `accuracy`: a comparison with the estimates, no
    /// certificate, as [`Estimate::reached`].
    ///
    /// Compared are [`MassErrors::volume`] with the volume, [`MassErrors::area`] with the area,
    /// each entry of [`MassErrors::first`] (the raw moment `∫ p dV` about [`Mass::about`], not the
    /// centroid) with the volume times [`Mass::reach`], and each of [`MassErrors::second`] with the
    /// volume times the reach squared. Nothing is said of the centroid's own error, nor of the
    /// inertia's about it, nor of [`Mass::area_first`]. False where the reach is not known, and where
    /// [`Mass::owed`] is [`Owed::MissedRun`], whatever the figures.
    #[must_use]
    pub fn reached(&self, accuracy: RelAccuracy) -> bool {
        let (held, e) = (accuracy.get() * self.volume.abs(), &self.error);
        let (f, s) = (&e.first, &e.second);
        self.owed != Some(Owed::MissedRun)
            && self.reach.is_finite()
            && e.volume <= held
            && e.area <= accuracy.get() * self.area.abs()
            && [f.x, f.y, f.z].iter().all(|&x| x <= held * self.reach)
            && [s.xx, s.yy, s.zz, s.yz, s.zx, s.xy]
                .iter()
                .all(|&x| x <= held * self.reach * self.reach)
    }

    /// The centre of volume, or `None` for no volume.
    #[must_use]
    pub fn centroid(&self) -> Option<Point3> {
        (self.volume != 0.0).then(|| self.about + self.first / self.volume)
    }

    /// The centre of area, or `None` for no area.
    #[must_use]
    pub fn area_centroid(&self) -> Option<Point3> {
        (self.area != 0.0).then(|| self.about + self.area_first / self.area)
    }

    /// The inertia tensor about the centroid, times the density: `I = tr(C) 1 - C` with
    /// `C = S - F F^T / V`. `None` for no volume.
    #[must_use]
    pub fn inertia(&self) -> Option<Sym3> {
        if self.volume == 0.0 {
            return None;
        }
        let (f, s, v) = (self.first, self.second, self.volume);
        // Divided first: the square of a first moment goes with the eighth power of the size, and
        // is no number for a body whose own moments are.
        let c = Sym3 {
            xx: s.xx - f.x * (f.x / v),
            yy: s.yy - f.y * (f.y / v),
            zz: s.zz - f.z * (f.z / v),
            yz: s.yz - f.y * (f.z / v),
            zx: s.zx - f.z * (f.x / v),
            xy: s.xy - f.x * (f.y / v),
        };
        let d = self.density;
        // Summed, not taken from the trace: about its length, a needle's is lost beside that.
        Some(Sym3 {
            xx: d * (c.yy + c.zz),
            yy: d * (c.zz + c.xx),
            zz: d * (c.xx + c.yy),
            yz: -d * c.yz,
            zx: -d * c.zx,
            xy: -d * c.xy,
        })
    }
}
