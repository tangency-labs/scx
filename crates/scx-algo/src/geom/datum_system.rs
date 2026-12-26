// Written for solidcorex. Apache-2.0.
//! A datum system: the frame an ordered list of planes, axes and points gives, and the motions
//! they leave free ([`datum_system`]).
//!
//! A drawing's "position to A, B, C" is an order. A is seated first, B takes what A leaves and
//! C the rest, so A, B and B, A are two systems. Each reference is a [`DatumReference`]: a plane
//! (a `Frame`), an axis (a [`Line`]) or a point. A common datum of two journals is one axis,
//! made by [`line_through_points`](super::datum::line_through_points). Which faces a letter means, the play of a datum at its
//! material limit and the fit of a datum to measured points are the caller's.
//!
//! # Not a standard's whole rule
//!
//! ASME Y14.5 and ISO 5459 both seat the references in the order of the list, each on what the ones
//! before it leave free, and that is the rule here. What they add, and where they part, is how a
//! datum is got from a real face: which mating or associated feature stands for it, held in which
//! way to the datums before it. None of that is done here, nor are modifiers read. The names x, y
//! and z of the frame's axes are this module's. The references are taken as they are given. So a
//! caller that wants the drawing's square secondary axis, and not the lean of the hole as made,
//! gives the square one: a leaning one counts as a slanted axis (below).
//!
//! `scx_step::pmi` reads a drawing's references as letters and modifiers (its `DatumRef`); a
//! [`DatumReference`] is the geometry one of them stands for.
//!
//! # Motions
//!
//! A motion is left when it keeps every reference in place: a plane or an axis may slide in
//! itself, a point stays where it is. The references leave one of these, and nothing else:
//!
//! | Left | After, for example | Along the frame's axes |
//! |---|---|---|
//! | two shifts and a turn | a plane | shifts x and y, turn z |
//! | a shift and a turn | an axis | shift z, turn z |
//! | three turns | a point | turns x, y and z |
//! | a turn | a plane and an axis square to it | turn z |
//! | a shift | an axis and a plane or an axis along it | shift z |
//! | | a plane and an axis along it | shift x |
//! | | two planes that meet | shift y |
//! | nothing | three planes that meet in a point | |
//!
//! So a free motion is always a shift along, or a turn about, an axis of the frame through its
//! origin, and what a reference takes is the difference of two such sets ([`Motions`]).
//!
//! # The frame
//!
//! The directions are the references' own, with the signs they are given: a plane's normal, an
//! axis's direction. Turning one round turns the frame's axis with it and changes no motion.
//!
//! - **z** is the first direction in the list: the first plane's normal or the first axis's
//!   direction, whichever comes first. Two points give the way from the first to the second. A
//!   point alone gives none, and z is then the world's.
//! - **x** is the next direction in the list that is not along z, its part square to z. Where
//!   the last turn is about z it is given by place instead: from the origin toward a point, or
//!   toward where an axis meets the plane z = 0, when that axis is parallel to z by the
//!   tolerance or within about 26 degrees of it (its cosine above [`PLACE_COS`]; at exactly that
//!   cosine it goes by its direction). An axis that passes through the origin, or was needed to
//!   fix the origin, has no place of its own and counts by its direction.
//! - **y** is z × x.
//! - **The origin** is where the references meet, moved only along what the earlier ones left
//!   free: on the first plane or axis, at the first point. Two axes that miss each other have it
//!   on the first, nearest the second.
//!
//! By place, an axis that leans off parallel by a little gives the x axis a parallel one gives;
//! by its direction, x would turn to wherever it happens to lean. The place is read at the origin
//! the whole list gives. While the shift along two parallel axes is left free, that is where the
//! first one is given; what takes the shift moves the origin, and x is read there again.
//!
//! What the references do not fix is taken from them where they have it, else picked. The origin
//! is as near the first reference's given point as what is fixed allows. While a turn about z is
//! left, x is the x axis of the plane among them, or as [`plane_from_normal`] picks it where
//! there is none; a lone point's axes are the world's. So moving every reference by one rigid
//! motion moves the frame by the same motion, except for a turn that is left free and has no
//! plane to be read from. Where nothing is left free the frame depends on the planes, axes and
//! points alone, not on the point or the x axis each happens to be given by. The given points
//! only say, right at the tolerance, what counts as parallel or as one and the same axis.
//!
//! # Parallel, square and coincident
//!
//! These are the decisions of [`super::datum`], made with [`Tolerances`], and there is no fixed
//! angle: what the tolerance takes as not parallel is not refused as parallel later. A tilt is
//! read from the directions as they are given, or from the exact way between two points, never from
//! an axis of the frame, and over the [`extent`](super::datum::extent) of the given points of the
//! references up to the one being seated: of the two of them that are farthest apart, so that
//! turning the whole list changes no decision but by rounding. The box round three points would
//! change with the turn. [`three_planes`] keeps that box, whose diagonal is at most √3 times as
//! long, so right at the tolerance it can find a point for three planes whose third is refused
//! here.
//!
//! A length is rounded in its last digits, as any square root is. The products and sums it is
//! compared in are exact, and none is too small or too large for them as for `f64`: a list and its
//! tolerances in a very small or a very large unit of length give the same system.
//!
//! An axis that leans off square to a plane by more than the tolerance over that extent is not
//! square to it: the two leave nothing free, not the turn about the normal. The model's size must
//! be above the linear tolerance: at or below it every tilt would count as parallel.
//!
//! # Far from the world's origin, and far given points
//!
//! The places are worked out exactly from the numbers given, as seen from the first reference's
//! given point, and converted out of exact sums once, at the end. So where the part lies in the world changes the
//! origin by no more than the rounding of its own coordinates, and nothing else. A plane or an
//! axis given by a point far along it gives the frame a near point gives.
//!
//! What cannot be made good is the rounding of a slanted direction: over 2^40 mm it carries a
//! plane or an axis some 1e-4 off. Where that is more than the linear tolerance at the place the
//! reference is read, or a tilt is as small as it over an extent where that counts, the reference
//! is refused with [`DatumError::PlaceLost`] and no other frame is given for it. Directions along
//! the world's axes are exact, and so is the way between two points. With a linear tolerance of 0
//! every number given is taken as exact.
//!
//! [`three_planes`]: super::datum::three_planes

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::expansion::Expansion;
use scx_num::frame::Frame;
use scx_num::math::Point3;
use scx_num::vector3d::{Axis, UnitVec3, Vec3};

use super::datum::{
    DatumError, Line, Result as DatumResult, Tolerances, check_finite, frame, moved,
    plane_from_axes, plane_from_normal,
};
use place::{Offset, Place, Share, TILT_ROUNDING, Way, exceeds};

/// The most references a system takes: primary, secondary and tertiary.
pub const MAX_REFERENCES: usize = 3;

/// The least cosine between a third axis and z at which it stops the turn about z by its place
/// and not by its direction: within about 26 degrees, the angle at which
/// [`sketch_plane`](super::datum::sketch_plane) takes a plane as level. No angle a drawing
/// commonly asks for is near it, so rounding does not decide. An axis that is parallel to z by the
/// tolerance goes by its place at any angle. The cosine must be greater: a third axis at exactly
/// this one goes by its direction.
pub const PLACE_COS: f64 = 0.9;

/// One reference of a datum system.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum DatumReference {
    /// A plane: the frame's xy plane, its z the normal.
    Plane(Frame),
    /// An axis.
    Axis(Line),
    /// A point.
    Point(Point3),
}

impl DatumReference {
    /// The point it is given by: a plane's or an axis's origin, or the point itself.
    #[must_use]
    pub const fn given_point(&self) -> Point3 {
        match self {
            Self::Plane(plane) => plane.origin(),
            Self::Axis(axis) => axis.origin,
            Self::Point(point) => *point,
        }
    }
}

/// A reference with its given point as seen from the system's base.
struct Given {
    reference: DatumReference,
    at: Place,
}

impl Given {
    fn new(reference: &DatumReference, base: Point3) -> DatumResult<Self> {
        let point = reference.given_point();
        // the tilts are read over the distances between the given points
        check_finite(&[point, (point - base).to_point()], &[])?;
        Ok(Self {
            reference: *reference,
            at: Place::seen(point, base),
        })
    }

    /// Whether the rounding of its direction hides where it is at `place`, by more than `linear`.
    /// A linear tolerance of 0 takes every number as exact.
    fn is_lost(&self, place: &Place, linear: &Expansion) -> bool {
        let (direction, is_normal) = match &self.reference {
            DatumReference::Plane(plane) => (plane.z(), true),
            DatumReference::Axis(axis) => (axis.direction, false),
            DatumReference::Point(_) => return false,
        };
        linear.sign() > 0 && place.is_lost(&self.at, direction, is_normal, linear)
    }
}

/// A motion along or about an axis of a [`DatumSystem`]'s frame.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Motion {
    /// A shift along the axis.
    Shift(Axis),
    /// A turn about the axis, which passes through the frame's origin.
    Turn(Axis),
}

impl Motion {
    /// Every motion: the shifts along x, y and z, then the turns about them.
    pub const ALL: [Self; 6] = [
        Self::Shift(Axis::X),
        Self::Shift(Axis::Y),
        Self::Shift(Axis::Z),
        Self::Turn(Axis::X),
        Self::Turn(Axis::Y),
        Self::Turn(Axis::Z),
    ];

    /// Its bit in a [`Motions`]: its place in [`Motion::ALL`].
    const fn bit(self) -> u8 {
        let (kind, axis) = match self {
            Self::Shift(axis) => (0, axis),
            Self::Turn(axis) => (3, axis),
        };
        let axis = match axis {
            Axis::X => 0,
            Axis::Y => 1,
            Axis::Z => 2,
        };
        1 << (kind + axis)
    }
}

/// A set of [`Motion`]s.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct Motions(u8);

impl Motions {
    /// No motion.
    pub const NONE: Self = Self(0);
    /// All six.
    pub const ALL: Self = Self(0b11_1111);

    /// The set of `motions`.
    #[must_use]
    pub fn of(motions: &[Motion]) -> Self {
        Self(motions.iter().fold(0, |bits, m| bits | m.bit()))
    }

    /// Whether `motion` is one of them.
    #[must_use]
    pub const fn contains(self, motion: Motion) -> bool {
        self.0 & motion.bit() != 0
    }

    /// How many they are.
    #[must_use]
    pub const fn count(self) -> usize {
        self.0.count_ones() as usize
    }

    /// Whether there is none.
    #[must_use]
    pub const fn is_empty(self) -> bool {
        self.0 == 0
    }

    /// Those that are not in `other`.
    #[must_use]
    pub const fn without(self, other: Self) -> Self {
        Self(self.0 & !other.0)
    }

    /// They, in the order of [`Motion::ALL`].
    pub fn iter(self) -> impl Iterator<Item = Motion> {
        Motion::ALL.into_iter().filter(move |m| self.contains(*m))
    }
}

/// The motions by name.
impl fmt::Debug for Motions {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_set().entries(self.iter()).finish()
    }
}

/// The frame an ordered list of references gives, and what they take and leave
/// ([`datum_system`]).
#[derive(Clone, Debug, PartialEq)]
pub struct DatumSystem {
    /// The frame to measure in, by the rule of the module's text. A point's offset from its
    /// third axis is the length of the x and y of `frame.to_local(point)`.
    pub frame: Frame,
    /// What each reference takes, in the list's order: at least one motion each, and none twice.
    pub taken: Vec<Motions>,
    /// What stays free: the motions no reference takes.
    pub left: Motions,
}

/// Why a list of references gives no datum system.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum DatumSystemError {
    /// The list is empty.
    NoReferences,
    /// The list is longer than [`MAX_REFERENCES`].
    TooManyReferences {
        /// Its length.
        given: usize,
    },
    /// A tolerance is not finite or is negative, or the model's size is not above the linear
    /// tolerance, so that every tilt would count as parallel.
    Tolerance,
    /// A reference takes nothing: the ones before it fix all that it could.
    TakesNothing {
        /// Its place in the list, from 0.
        reference: usize,
    },
    /// A reference cannot be seated: a coordinate is not finite or a construction on it has no
    /// answer.
    Reference {
        /// Its place in the list, from 0.
        reference: usize,
        /// Why.
        cause: DatumError,
    },
}

impl DatumSystemError {
    /// What the caller does next: the cause's kind for [`DatumSystemError::Reference`],
    /// [`ErrorKind::Refused`] for the rest.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Reference { cause, .. } => cause.kind(),
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoReferences => "datum_system_no_references",
            Self::TooManyReferences { .. } => "datum_system_too_many_references",
            Self::Tolerance => "datum_system_tolerance",
            Self::TakesNothing { .. } => "datum_system_takes_nothing",
            Self::Reference { cause, .. } => cause.name(),
        }
    }
}

/// The place in the list as a word: only the first [`MAX_REFERENCES`] are ever seated.
const fn ordinal(reference: usize) -> &'static str {
    match reference {
        0 => "first",
        1 => "second",
        _ => "third",
    }
}

impl fmt::Display for DatumSystemError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoReferences => f.write_str("a datum system needs a reference"),
            Self::TooManyReferences { given } => write!(
                f,
                "a datum system takes at most {MAX_REFERENCES} references, not {given}"
            ),
            Self::Tolerance => f.write_str(
                "the linear tolerance is not a length from 0 to less than the model's size",
            ),
            Self::TakesNothing { reference } => write!(
                f,
                "the {} reference fixes nothing the ones before it leave free",
                ordinal(*reference)
            ),
            Self::Reference { reference, cause } => {
                write!(f, "the {} reference: {cause}", ordinal(*reference))
            }
        }
    }
}

impl std::error::Error for DatumSystemError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Reference { cause, .. } => Some(cause),
            _ => None,
        }
    }
}

/// What the references seated so far leave free: the rows of the module's table.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Free {
    /// Every motion that keeps the plane z = 0.
    Plane,
    /// Every motion that keeps the axis z.
    Axis,
    /// Every turn about the origin.
    Point,
    /// The turn about z.
    Turn,
    /// The shift along an axis of the frame.
    Shift(Axis),
    /// None.
    Nothing,
}

impl Free {
    fn motions(self) -> Motions {
        match self {
            Self::Plane => Motions::of(&[
                Motion::Shift(Axis::X),
                Motion::Shift(Axis::Y),
                Motion::Turn(Axis::Z),
            ]),
            Self::Axis => Motions::of(&[Motion::Shift(Axis::Z), Motion::Turn(Axis::Z)]),
            Self::Point => Motions::of(&[
                Motion::Turn(Axis::X),
                Motion::Turn(Axis::Y),
                Motion::Turn(Axis::Z),
            ]),
            Self::Turn => Motions::of(&[Motion::Turn(Axis::Z)]),
            Self::Shift(axis) => Motions::of(&[Motion::Shift(axis)]),
            Self::Nothing => Motions::NONE,
        }
    }
}

/// The frame the references seated so far give, and what they leave.
struct Seated {
    /// The frame's axes, at any origin.
    axes: Frame,
    /// Its origin.
    origin: Place,
    free: Free,
    /// The line the origin may still move along or turn about, as the references give it and not
    /// as the frame's unit axis rounds it: z, or the shift that is left.
    way: Way,
    /// z as a unit direction, for the frame's axes: a reference's own to the bit, or the rounded
    /// way between two points. No tilt is read from it.
    z: UnitVec3,
    /// Whether z is the way between two points, which no rounding of a direction leaves unsure.
    by_points: bool,
    /// The axis that gives x by its place while a shift along z is left: what takes the shift
    /// moves the origin, and with it where that place is read.
    beside: Option<(Place, UnitVec3)>,
}

/// The datum system of `references`, one to three of them in order: the first fixes what it can,
/// each later one what is still free. The frame's axes, their signs and its origin follow the
/// rule in the module's text; `tol` decides what is parallel, square and coincident.
///
/// # Errors
///
/// [`DatumSystemError::NoReferences`] and [`DatumSystemError::TooManyReferences`] for a list of
/// none or of more than [`MAX_REFERENCES`]; [`DatumSystemError::Tolerance`] for a tolerance not
/// finite or negative, or a model's size not above the linear tolerance;
/// [`DatumSystemError::TakesNothing`], naming the reference, for one that fixes nothing new;
/// [`DatumSystemError::Reference`], naming it too, for one with a coordinate not finite, one
/// whose distance from the first or place in the system is past the range of `f64`, or one given
/// too far from where it is read ([`DatumError::PlaceLost`]).
pub fn datum_system(
    references: &[DatumReference],
    tol: &Tolerances,
) -> Result<DatumSystem, DatumSystemError> {
    let (linear, reach) = (tol.linear.mm(), tol.reach.mm());
    if !(linear >= 0.0 && reach > linear && reach.is_finite()) {
        return Err(DatumSystemError::Tolerance);
    }
    let Some(primary) = references.first() else {
        return Err(DatumSystemError::NoReferences);
    };
    if references.len() > MAX_REFERENCES {
        return Err(DatumSystemError::TooManyReferences {
            given: references.len(),
        });
    }
    let refused = |reference: usize| {
        move |cause: DatumError| DatumSystemError::Reference { reference, cause }
    };
    let base = primary.given_point();
    let given = references
        .iter()
        .enumerate()
        .map(|(at, reference)| Given::new(reference, base).map_err(refused(at)))
        .collect::<Result<Vec<_>, _>>()?;
    let exact_linear = Expansion::of(linear);
    // Every reference of `list` is where its numbers say, to the tolerance, at `origin`.
    let sure = |list: &[Given], origin: &Place| {
        let lost = |r: &Given| r.is_lost(origin, &exact_linear);
        match list.iter().position(lost) {
            Some(reference) => Err(refused(reference)(DatumError::PlaceLost)),
            None => Ok(()),
        }
    };

    let mut before: &[Given] = &[];
    let mut seated: Option<Seated> = None;
    let mut left = Motions::ALL;
    let mut taken = vec![];
    for (at, reference) in given.iter().enumerate() {
        let next = match &seated {
            None => Some(seat_first(reference).map_err(refused(at))?),
            Some(seated) => {
                let over = Over {
                    extent: widest(given.get(..=at).unwrap_or(&given), tol),
                    linear: exact_linear.clone(),
                };
                seat_next(seated, reference, &over).map_err(refused(at))?
            }
        };
        let Some(next) = next else {
            // that it takes nothing is read where the ones before it stand
            if let Some(seated) = &seated {
                sure(before, &seated.origin)?;
            }
            return Err(DatumSystemError::TakesNothing { reference: at });
        };
        before = given.get(..=at).unwrap_or(&given);
        let still = next.free.motions();
        taken.push(left.without(still));
        left = still;
        seated = Some(next);
    }
    let Some(seated) = seated else {
        return Err(DatumSystemError::NoReferences);
    };
    sure(&given, &seated.origin)?;
    let origin = seated.origin.in_world(base);
    Ok(DatumSystem {
        frame: moved(&seated.axes, origin).map_err(refused(given.len() - 1))?,
        taken,
        left,
    })
}

/// The extent a tilt between the references of `list` is read over: the largest
/// [`extent`](super::datum::extent) of the given points of any two of them, which stays the same
/// but for rounding when they are turned together. Not by that function, since it squares the
/// distance, which `f64` may not hold.
fn widest(list: &[Given], tol: &Tolerances) -> Expansion {
    let pairs = list
        .iter()
        .zip(1..)
        .flat_map(|(a, next)| list.iter().skip(next).map(|b| a.at.apart(&b.at)));
    let longer = |a: Expansion, b: Expansion| if exceeds(&b, &a) { b } else { a };
    let apart = pairs.fold(Expansion::of(tol.linear.mm()), longer);
    apart.add(&Expansion::of(tol.reach.mm()))
}

/// What a tilt is decided with: the extent it is read over and the linear tolerance.
struct Over {
    extent: Expansion,
    linear: Expansion,
}

impl Over {
    /// Whether a tilt of this sine is none by the tolerance, as
    /// [`tilt_within`](super::datum::tilt_within) reads it, but with the products exact; with a linear tolerance of 0 only a tilt of exactly 0 is. One past it that is
    /// no more than the rounding of the two directions is not known: the points are given too far
    /// apart.
    fn is_none(&self, sine: &Share) -> DatumResult<bool> {
        if sine.is_within(&self.linear, &self.extent) {
            Ok(true)
        } else if self.linear.sign() > 0 && !sine.exceeds(TILT_ROUNDING) {
            Err(DatumError::PlaceLost)
        } else {
            Ok(false)
        }
    }

    /// Whether `v` is parallel to `way`.
    fn parallel(&self, way: &Way, v: UnitVec3) -> DatumResult<bool> {
        self.is_none(&way.sine(v))
    }

    /// Whether `v` is square to `way`.
    fn square(&self, way: &Way, v: UnitVec3) -> DatumResult<bool> {
        self.is_none(&way.cosine(v))
    }
}

/// The first reference seated.
fn seat_first(given: &Given) -> DatumResult<Seated> {
    let here = Point3::ORIGIN;
    let (axes, z, free) = match &given.reference {
        DatumReference::Plane(plane) => (*plane, plane.z(), Free::Plane),
        DatumReference::Axis(axis) => {
            let z = axis.direction;
            (plane_from_normal(here, *z)?, z, Free::Axis)
        }
        DatumReference::Point(_) => {
            let axes = plane_from_axes(here, Vec3::X, Vec3::Y)?;
            (axes, axes.z(), Free::Point)
        }
    };
    seat(axes, z, given.at.clone(), free)
}

/// `reference` seated on what `seated` leaves; `None` where it takes nothing.
fn seat_next(seated: &Seated, reference: &Given, over: &Over) -> DatumResult<Option<Seated>> {
    match seated.free {
        Free::Plane => on_plane(seated, reference, over),
        Free::Axis => on_axis(seated, reference, over),
        Free::Point => on_point(&seated.origin, reference, over),
        Free::Turn => stop_turn(seated, reference, over),
        Free::Shift(_) => stop_shift(seated, reference, over),
        Free::Nothing => Ok(None),
    }
}

/// A frame of these axes at `origin` that leaves `free`, along or about its z. `z` is that axis
/// as its reference gives it: making it unit once more for the frame may change its last bits.
fn seat(axes: Frame, z: UnitVec3, origin: Place, free: Free) -> DatumResult<Seated> {
    check_finite(&[origin.in_world(Point3::ORIGIN)], &[])?;
    Ok(Seated {
        axes,
        origin,
        free,
        way: Way::of(*z),
        z,
        by_points: false,
        beside: None,
    })
}

/// [`seat`] with only the turn about `z` left.
fn turns(axes: Frame, z: UnitVec3, origin: Place) -> DatumResult<Option<Seated>> {
    seat(axes, z, origin, Free::Turn).map(Some)
}

/// [`seat`] with nothing left.
fn fixes(axes: Frame, origin: Place) -> DatumResult<Option<Seated>> {
    seat(axes, axes.z(), origin, Free::Nothing).map(Some)
}

/// [`seat`] with the shift along the line of `way` left.
fn slides(axes: Frame, origin: Place, along: Axis, way: Way) -> DatumResult<Option<Seated>> {
    let seated = seat(axes, axes.z(), origin, Free::Shift(along))?;
    Ok(Some(Seated { way, ..seated }))
}

/// Axes with `z`, the unit direction of `way`, and x along the part of `x` square to that way:
/// taken from the way, since of two directions a rounding apart the unit ones may be the same.
fn axes_toward(z: UnitVec3, way: &Way, x: UnitVec3) -> DatumResult<Frame> {
    let x = Way::of(*x).square_to(way).unit();
    axes_along(z, x.ok_or(DatumError::NoDirection)?)
}

/// Axes with `z` and `x`, square to each other within rounding.
fn axes_along(z: UnitVec3, x: UnitVec3) -> DatumResult<Frame> {
    frame(Point3::ORIGIN, z, x)
}

/// The second reference after a plane, z = 0 of `first`.
fn on_plane(first: &Seated, reference: &Given, over: &Over) -> DatumResult<Option<Seated>> {
    let (normal, at) = (first.z, &reference.at);
    match &reference.reference {
        DatumReference::Plane(second) => {
            if over.parallel(&first.way, second.z())? {
                return Ok(None);
            }
            // x is the second normal's part in the first plane, so y runs along the line where
            // they meet
            let axes = axes_toward(normal, &first.way, second.z())?;
            let second = Way::of(*second.z());
            let line = first.way.cross(&second);
            // the way in the first plane straight to that line
            let origin = met(first.origin.crossing(&line.cross(&first.way), at, &second))?;
            slides(axes, origin, Axis::Y, line)
        }
        DatumReference::Axis(axis) => {
            let way = Way::of(*axis.direction);
            if over.square(&first.way, axis.direction)? {
                let on = met(at.crossing(&first.way, &first.origin, &first.way))?;
                let line = way.square_to(&first.way);
                let origin = met(on.foot(&line, &first.origin))?;
                let axes = axes_toward(normal, &first.way, axis.direction)?;
                return slides(axes, origin, Axis::X, line);
            }
            let origin = met(at.crossing(&way, &first.origin, &first.way))?;
            if over.parallel(&first.way, axis.direction)? {
                turns(first.axes, normal, origin)
            } else {
                fixes(axes_toward(normal, &first.way, axis.direction)?, origin)
            }
        }
        DatumReference::Point(_) => {
            let origin = met(at.crossing(&first.way, &first.origin, &first.way))?;
            turns(first.axes, normal, origin)
        }
    }
}

/// The second reference after an axis, z of `first`.
fn on_axis(first: &Seated, reference: &Given, over: &Over) -> DatumResult<Option<Seated>> {
    let (z, at) = (first.z, &reference.at);
    match &reference.reference {
        DatumReference::Plane(plane) => {
            let normal = plane.z();
            if over.square(&first.way, normal)? {
                let axes = axes_toward(z, &first.way, normal)?;
                let origin = first.origin.clone();
                return slides(axes, origin, Axis::Z, first.way.clone());
            }
            let origin = met(first.origin.crossing(&first.way, at, &Way::of(*normal)))?;
            if over.parallel(&first.way, normal)? {
                turns(axes_toward(z, &first.way, plane.x())?, z, origin)
            } else {
                fixes(axes_toward(z, &first.way, normal)?, origin)
            }
        }
        DatumReference::Axis(second) => {
            let direction = second.direction;
            if !over.parallel(&first.way, direction)? {
                let origin = nearest(first, reference, direction)?;
                return fixes(axes_toward(z, &first.way, direction)?, origin);
            }
            if reference.is_lost(&first.origin, &over.linear) {
                return Err(DatumError::PlaceLost);
            }
            let Some(x) = beside(first, at, direction, &first.origin, &over.linear)? else {
                return Ok(None);
            };
            let origin = first.origin.clone();
            let seated = seat(axes_along(z, x)?, z, origin, Free::Shift(Axis::Z))?;
            Ok(Some(Seated {
                beside: Some((at.clone(), direction)),
                ..seated
            }))
        }
        DatumReference::Point(_) => {
            let origin = met(first.origin.foot(&first.way, at))?;
            match toward(at, &origin, &first.way, &over.linear)? {
                None => turns(first.axes, z, origin),
                Some(x) => fixes(axes_along(z, x)?, origin),
            }
        }
    }
}

/// The second reference after the point `origin`.
fn on_point(origin: &Place, reference: &Given, over: &Over) -> DatumResult<Option<Seated>> {
    let (here, at) = (Point3::ORIGIN, &reference.at);
    match &reference.reference {
        DatumReference::Plane(plane) => turns(*plane, plane.z(), origin.clone()),
        DatumReference::Axis(axis) => {
            let direction = axis.direction;
            if reference.is_lost(origin, &over.linear) {
                return Err(DatumError::PlaceLost);
            }
            match toward(origin, at, &Way::of(*direction), &over.linear)? {
                None => turns(
                    plane_from_normal(here, *direction)?,
                    direction,
                    origin.clone(),
                ),
                // the way from the axis to the point, turned round
                Some(from) => fixes(axes_along(direction, -from)?, origin.clone()),
            }
        }
        DatumReference::Point(_) => {
            let Some(z) = past(&at.from(origin), &over.linear)? else {
                return Ok(None);
            };
            // the unit direction is for the frame alone: rounded, it would pass beside a third
            // point on the line of these two
            let seated = seat(plane_from_normal(here, *z)?, z, origin.clone(), Free::Turn)?;
            Ok(Some(Seated {
                way: at.way_from(origin),
                by_points: true,
                ..seated
            }))
        }
    }
}

/// The third reference where only the turn about z of `second` is left: it gives x.
fn stop_turn(second: &Seated, reference: &Given, over: &Over) -> DatumResult<Option<Seated>> {
    let (origin, z) = (&second.origin, second.z);
    let given = &reference.reference;
    // x along the part of `direction` square to z
    let by_direction =
        |direction: UnitVec3| fixes(axes_toward(z, &second.way, direction)?, origin.clone());
    let x = match given {
        DatumReference::Plane(plane) if over.parallel(&second.way, plane.z())? => None,
        DatumReference::Plane(plane) => return by_direction(plane.z()),
        DatumReference::Point(_) => {
            // what is off by z's own rounding at that height
            let foot = met(origin.foot(&second.way, &reference.at))?;
            let is_sure = second.by_points || over.linear.sign() == 0;
            if !is_sure && foot.is_lost(origin, z, false, &over.linear) {
                return Err(DatumError::PlaceLost);
            }
            toward(&reference.at, origin, &second.way, &over.linear)?
        }
        DatumReference::Axis(third) => {
            let direction = third.direction;
            let along = over.parallel(&second.way, direction)?;
            let x = if along || second.way.cosine(direction).exceeds(PLACE_COS) {
                if reference.is_lost(origin, &over.linear) {
                    return Err(DatumError::PlaceLost);
                }
                beside(second, &reference.at, direction, origin, &over.linear)?
            } else {
                None
            };
            if x.is_none() && !along {
                return by_direction(direction);
            }
            x
        }
    };
    match x {
        None => Ok(None),
        Some(x) => fixes(axes_along(z, x)?, origin.clone()),
    }
}

/// The third reference where only the shift along `second`'s `way` is left: it gives the origin,
/// and x where that is the place of an axis there.
fn stop_shift(second: &Seated, reference: &Given, over: &Over) -> DatumResult<Option<Seated>> {
    let (axes, at) = (&second.axes, &reference.at);
    let origin = match &reference.reference {
        DatumReference::Plane(plane) => {
            if over.square(&second.way, plane.z())? {
                return Ok(None);
            }
            met(second
                .origin
                .crossing(&second.way, at, &Way::of(*plane.z())))?
        }
        DatumReference::Axis(axis) => {
            if over.parallel(&second.way, axis.direction)? {
                return Ok(None);
            }
            nearest(second, reference, axis.direction)?
        }
        DatumReference::Point(_) => met(second.origin.foot(&second.way, at))?,
    };
    let Some((place, direction)) = &second.beside else {
        return fixes(*axes, origin);
    };
    // It was past the tolerance where the first axis is given. Half of that is asked for here, so
    // that rounding cannot take the place of an axis at the tolerance's edge: one with less has
    // come nearer by its lean, and counts by its direction.
    let half = over.linear.mul(&Expansion::of(0.5));
    let axes = match beside(second, place, *direction, &origin, &half)? {
        Some(x) => axes_along(axes.z(), x)?,
        None => axes_toward(axes.z(), &second.way, *direction)?,
    };
    fixes(axes, origin)
}

/// A place the caller has decided from the tolerances to exist: no second angle is asked for, and
/// only a tilt of exactly 0 has none.
fn met(place: Option<Place>) -> DatumResult<Place> {
    place.ok_or(DatumError::NotFinite)
}

/// The point of `line`'s way through its origin nearest the axis `other` along `direction`: where
/// it crosses the plane that holds the axis and the way between the two, square to both. The caller
/// has decided from the tolerances that they are not parallel, and no second angle is asked for.
fn nearest(line: &Seated, other: &Given, direction: UnitVec3) -> DatumResult<Place> {
    let direction = Way::of(*direction);
    let normal = direction.cross(&line.way.cross(&direction));
    met(line.origin.crossing(&line.way, &other.at, &normal))
}

/// The way from the z axis of `seated` at `origin` to where the axis through `at` along
/// `direction` crosses the plane z = 0 there; `None` where it passes through the z axis. The
/// caller sees to it that the axis is not lost at `origin`.
fn beside(
    seated: &Seated,
    at: &Place,
    direction: UnitVec3,
    origin: &Place,
    linear: &Expansion,
) -> DatumResult<Option<UnitVec3>> {
    let z = &seated.way;
    let place = met(at.crossing(&Way::of(*direction), origin, z))?;
    toward(&place, origin, z, linear)
}

/// The way from the line through `on` along `way` to `point`, square to the line; `None` for a
/// point on it.
fn toward(
    point: &Place,
    on: &Place,
    way: &Way,
    linear: &Expansion,
) -> DatumResult<Option<UnitVec3>> {
    past(&point.off(on, way), linear)
}

/// The unit direction of `off` where it is longer than the linear tolerance; refused where it is
/// past the range of `f64`.
fn past(off: &Offset, linear: &Expansion) -> DatumResult<Option<UnitVec3>> {
    check_finite(&[], &[off.converted()])?;
    Ok(if off.is_past(linear) {
        off.unit()
    } else {
        None
    })
}

mod place;
#[cfg(test)]
mod tests;
