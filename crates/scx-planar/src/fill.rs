// Written for solidcorex. Apache-2.0.
//! Filling a channel: the region between two walls, closed across their open ends by a face
//! of a chosen contour, as a planar section (research 88 PT34; the pin's `prism::fill`).
//!
//! A [`Channel`] (two walls and, where given, the normal the depth is measured along) and
//! [`FillOptions`] (each face's [`Contour`] and a depth) give [`fill`], which returns the
//! filled section ([`Filled`], a validated [`Region`]) or a typed refusal ([`FillError`])
//! with the nearest size that builds. It reads and changes no body.
//!
//! | Rust | What it is |
//! |---|---|
//! | [`Channel`] | The channel: its two walls and the depth's normal |
//! | [`FillOptions`] | The contour of each face and the depth `s` (no defaults: the caller sets every one) |
//! | [`Contour`] | Flat, convex (sharp or blended toes) or concave |
//! | [`fill`] | The channel filled, closed by its faces |
//! | [`Filled`] | The section, the channel's and the filled depth, its notes |
//! | [`close`] | A face from its contour: a chord, a sagitta arc, or one with blended toes |
//! | [`arc_clearance`] | The deepest arc through two points that clears a set of sides, closed form |
//! | [`cut_chain`] | A chain of lines and arcs cut at a depth along a direction |
//!
//! # The geometry
//!
//! Each wall is a chain of lines and arcs running from its *toe* on the face side away from
//! the face; `left` is on the left seen from the face side. A wall ends where the channel
//! ends: apart from the other wall when the channel is open on the far side (`through`), or
//! where the two walls meet. The *face* closes the region between the two toes; an open
//! channel's far side is closed between the two wall ends flat or by a *second face*.
//! Contours: [`Contour::Flat`] (a chord), [`Contour::Convex`] (an arc through the toes, its
//! crest `height` off the chord), [`Contour::ConvexBlended`] (the same crest, run out
//! tangentially `overlap` past each toe) and [`Contour::Concave`] (an arc dipping `depth`
//! below the chord).
//!
//! **Blended toes.** A convex arc of radius `R` between the toes and at each toe a concave arc
//! of radius `r`, tangent to the chord's line at its outer end and to the convex arc at the
//! toe. With half the chord `a`, `x = a + o`: `R + r = (x² + h²) / 2h`, `R = a (R + r) / x`.
//! The sides beyond the toes run square to [`Channel::depth_normal`], so blended toes are built
//! only where it is given, else [`FillFailure::BlendedToesOffChord`]. Where it is square to the
//! chord the blends run along the chord's line (the formulas above). **At two levels** (plates
//! offset, or of unequal thickness on the root side: the chord is not square to the normal) the
//! convex arc is the one above, and each blend is the circle tangent to its own side `o` past
//! its own toe and to that arc: radius `r = (|T - C|^2 - R^2) / 2 (R - n . (T - C))`, `T` the
//! blend's outer end, `C` the arc's centre, `n` the side's outward normal (for level sides this
//! is the `r` above), taken about the arc's top so a large `R` does not cancel (#23749). Where a
//! blend has no such circle (the toes' levels too far apart for the overlap and the height) the
//! face is refused as [`FillFailure::BlendedToesOffChord`], with no fit. An overlap within the
//! zone is built with sharp toes ([`FillNote::SharpToes`]).
//!
//! **Run-out** ([`FillOptions::run_out`] `o`, the pin's #35311): the face's toes blended into
//! sides at any angle (a fillet's legs), not only sides square to a depth normal. The side
//! beyond a toe continues its wall's first line or arc away from the wall, `o` along it to `T`.
//! The run-out is the circle tangent to that side at `T`, on the fill's side, and to the face
//! (flat, convex or concave as built): with the face's top `P`, its outward normal `n`, its
//! signed radius `R` (`> 0` convex, `< 0` concave), `w = T - P` and the side's normal `u`,
//! `r = (|w|² + 2R n · w) / (R |u - n|² - 2 u · w)` (for a flat face `2 n · w / |u - n|²`), the
//! same circle as a blend at two levels. The face is kept between the two tangent points; the
//! loop runs toe, side to `T`, run-out, face, run-out, side back to the other toe. Refused
//! ([`FillFailure::BlendedToesOffChord`], no fit) where a run-out meets the face outside its own
//! toe's half, or an arc side turns a quarter circle or more in `o`. The half-face rule is
//! the pin's, kept for parity: it refuses some asymmetric curved faces whose run-outs meet the
//! face in order (docs/12). A run-out within the zone is invalid before any size is advised.
//!
//! **Fits.** A refusal's fit (a face's height or depth) is sized for that face alone; it is
//! kept only where the fill at that size builds, with the other face and any run-out as
//! asked, else the refusal stands with no fit (the pin offers it unchecked, docs/12).
//!
//! **Depth `s`.** From the deeper toe along `-depth_normal` where given (the fill's bottom
//! square to it), else from the chord. The rest of the channel stays empty, and the second
//! face does not apply. Deeper than a closed channel, or than where an open one opens on the
//! far side, fills it whole with a note.
//!
//! **A concave face** is built as asked and noted ([`FillNote::BelowToes`]). Its limit is
//! closed form: the depth `F` where it first touches another side of the section; the deepest
//! that builds is `F - δ`, δ the larger of the section's allowance and the zone.
//!
//! # What is certified
//!
//! The section is a [`Region`], so its non-crossing and apartness are the certified checks
//! of [`Region::new`] (one check where the pin has its near-miss crossing check and its
//! profile admission). [`arc_clearance`] and the limits drawn from it decide at the pin's
//! near-miss tolerance, not at a proved bound: a fill that consulted it reports
//! [`Filled::basis`], [`Owed::ChannelFill`].
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `prism::fill::fill` | [`fill`] (whole) |
//! | `build`, `check_input`, `scale`, `second`, `finite` | [`fill`] and its private parts (whole) |
//! | `close`, `close_beside`, `sagitta_arc`, `arc_about` | [`close`], and its private two-level form `close_beside` (whole) |
//! | `two_level_blend`, `two_level_fit` (#23749) | private, same rules |
//! | `arc_clearance`, `leaving`, `roots` | [`arc_clearance`] (whole) |
//! | `cut_chain`, `part` | [`cut_chain`] (whole) |
//! | `margin`, `margin_of` (#22504) | [`margin`], and the fill's own `delta` |
//! | `shallow`, `toes`, `check_face`, `unbuilt` | private, same rules; `toes` takes whether a depth normal is given (the sides' direction), `unbuilt` is told apart for two-level toes (the arc floor is the radius bound only: scx builds any arc above the zone, the pin's conic-window sweep floor is its circle builder's) |
//! | `loop_crosses`, `near_miss`, `check_regions` over the loop | [`Region::new`] (replaced by the certified check; `MAX_SEGMENTS` is not needed) |
//! | `FillFailure` (`error::fill`), `InvalidInput` strings | [`FillFailure`], [`FillInvalid`], [`FillError`] (typed) |
//! | `k.tolerances.zone_tol_3d` | the [`Resolution`]'s zone |

use core::f64::consts::{PI, TAU};
use core::fmt;

use scx_num::cert::{Basis, Owed};
use scx_num::error::ErrorKind;
use scx_num::fmath::{acos, atan2, sin_cos, tan};
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};

use crate::arc_conversion::{Vertex, bulge_arc};
use crate::error::PlanarError;
use crate::region::Region;
use crate::segment::Segment;
use scx_profile::Seg2;

/// The radius an arc of a section stays below (the pin's `MAX_ARC_RADIUS`).
pub const MAX_ARC_RADIUS: f64 = 1e9;

/// How one side of the fill is closed between its toes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Contour {
    /// A straight chord between the toes.
    Flat,
    /// An arc through the toes, its crest `height` off the chord, the toes sharp.
    Convex {
        /// The crest's height above the chord (> 0).
        height: f64,
    },
    /// The convex arc with its toes blended: run out tangentially `overlap` past each toe.
    ConvexBlended {
        /// The crest's height above the chord (> 0).
        height: f64,
        /// How far the blend runs past each toe (>= 0; 0 is the plain convex face).
        overlap: f64,
    },
    /// An arc through the toes dipping `depth` below the chord.
    Concave {
        /// How deep the arc dips below the chord (> 0).
        depth: f64,
    },
}

/// One channel: its two walls in the section plane.
#[derive(Debug, Clone, PartialEq)]
pub struct Channel {
    /// The left wall, from its face-side toe away from the face: lines and arcs, each
    /// starting where the one before ends.
    pub left: Vec<Seg2>,
    /// The right wall, the same way.
    pub right: Vec<Seg2>,
    /// The direction the depth is measured against, pointing away from the channel (out of
    /// the face side): the depth runs from the deeper toe along its opposite, and the sides
    /// beyond the toes run square to it. `None`: the depth runs from the chord, square to it,
    /// and blended toes are refused.
    pub depth_normal: Option<Vec2>,
}

/// How the channel is filled: every option set (the caller gives the defaults).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FillOptions {
    /// The face's contour.
    pub face: Contour,
    /// The second face's contour, closing the far side between the wall ends; `None` for a
    /// flat one. Used where the channel is open on the far side and filled whole.
    pub second_face: Option<Contour>,
    /// The depth `s`; `None` fills the whole channel.
    pub depth: Option<f64>,
    /// The face's toes run out this far past each toe along its side (see the module's docs:
    /// **Run-out**); `None` keeps them sharp. Not with [`Contour::ConvexBlended`].
    pub run_out: Option<f64>,
}

/// Which face of a fill something is about.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum FillSide {
    /// The face (across the toes, the side the walls start from).
    Face,
    /// The second face, closing the far side between the wall ends.
    Second,
}

impl fmt::Display for FillInvalid {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::EmptyWall => "a wall has no segment",
            Self::NotLineOrArc => "a wall segment is not a line or an arc",
            Self::NotFinite => {
                "a wall segment, a point or an arc's radius, start or sweep is not usable"
            }
            Self::WallNotJoined => "a wall's segments do not join",
            Self::BadDepthNormal => "the depth normal is not finite and non-zero",
            Self::BadContour => "a contour height, overlap or depth is not finite and positive",
            Self::BadDepth => "the depth is not finite and positive",
            Self::ToesCoincide => "the two toes are at one point",
            Self::WallTowardFace => "a wall does not run away from the face",
            Self::NormalIntoChannel => "the depth normal points into the channel",
            Self::NoDepth => "the channel has no depth below the deeper toe",
            Self::DepthCutsOneWall => "the depth cuts one wall only",
            Self::DepthAboveToe => "the depth lies above a toe",
            Self::NoArea => "the section has no area",
            Self::BadRunOut => "the run-out is not finite and positive",
            Self::RunOutOnBlendedToes => "a run-out on a face whose toes are already blended",
            Self::RunOutWithinZone => "a run-out no longer than the zone tolerance",
        })
    }
}

impl fmt::Display for FillSide {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Face => "the face",
            Self::Second => "the second face",
        })
    }
}

impl fmt::Display for FillFailure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ConcaveFaceCrossesWall { side, depth } => write!(
                f,
                "{side}, concave and {depth} deep, reaches the section's other sides"
            ),
            Self::ConcaveFaceTooDeep { side, depth } => {
                write!(
                    f,
                    "{side}, concave and {depth} deep, dips past half a circle"
                )
            }
            Self::FaceTooShallow { side, size } => write!(
                f,
                "{side}, {size} high or deep, is shallower than the smallest arc built on its chord"
            ),
            Self::ConvexFaceTooHigh { side, height } => {
                write!(f, "{side}, convex and {height} high, is past half a circle")
            }
            Self::BlendedToesOffChord { side } => write!(
                f,
                "{side}: the sides beyond blended toes do not run along the chord between them"
            ),
            Self::NoTouchingLine => f.write_str("no line touches both walls from that side"),
            Self::FaceBelowRoot { below } => write!(
                f,
                "a face {below} below the touching line reaches the walls' root"
            ),
        }
    }
}

/// Why a fill cannot be built as asked. Where a smaller one builds, the error's fit names it.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FillFailure {
    /// A concave face `depth` deep reaches the section's other sides (a wall, the other
    /// face or the bottom). The fit is the deepest that builds: `F - δ`, where that reaches
    /// the smallest arc built; else the zone, up to which a face is built flat.
    ConcaveFaceCrossesWall {
        /// Which face.
        side: FillSide,
        /// The depth asked for.
        depth: f64,
    },
    /// A concave face `depth` deep dips past half a circle, touching nothing. The fit is the
    /// half circle: half the toe distance, which builds.
    ConcaveFaceTooDeep {
        /// Which face.
        side: FillSide,
        /// The depth asked for.
        depth: f64,
    },
    /// A face `size` high or deep: past the zone, so not built flat, but shallower than the
    /// smallest arc built on its chord. The fit builds.
    FaceTooShallow {
        /// Which face.
        side: FillSide,
        /// The height or depth asked for.
        size: f64,
    },
    /// A convex face `height` high is past half a circle. The fit is the highest that
    /// builds: half the toe distance, plus the blend's overlap for blended toes.
    ConvexFaceTooHigh {
        /// Which face.
        side: FillSide,
        /// The height asked for.
        height: f64,
    },
    /// Blended toes where the sides beyond the toes do not run along the chord between them
    /// (no depth normal given, or one not square to the chord).
    BlendedToesOffChord {
        /// Which face.
        side: FillSide,
    },
    /// No line touches both walls of a bridge from the side asked ([`crate::bridge`]), or the
    /// walls' nearest points are not on the walls.
    NoTouchingLine,
    /// A bridge's face lowered by `below` reaches a wall's root ([`crate::bridge`]). The fit is
    /// the deepest `below` that builds.
    FaceBelowRoot {
        /// The depth asked for.
        below: f64,
    },
}

/// What is wrong with the channel or the options themselves (the pin's `InvalidInput`
/// strings, typed).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum FillInvalid {
    /// A wall has no segment.
    EmptyWall,
    /// A wall segment is not a line or an arc.
    NotLineOrArc,
    /// A wall segment, a point or an arc's radius, start or sweep is not finite (or the
    /// radius not positive, or the sweep a turn or more).
    NotFinite,
    /// A wall's segments do not join.
    WallNotJoined,
    /// The depth normal is not finite and non-zero.
    BadDepthNormal,
    /// A contour height, overlap or depth is not finite and positive.
    BadContour,
    /// The depth is not finite and positive.
    BadDepth,
    /// The two toes are at one point.
    ToesCoincide,
    /// A wall does not run away from the face (left and right swapped?).
    WallTowardFace,
    /// The depth normal points into the channel.
    NormalIntoChannel,
    /// The channel has no depth below the deeper toe.
    NoDepth,
    /// The depth cuts one wall only.
    DepthCutsOneWall,
    /// The depth lies above a toe.
    DepthAboveToe,
    /// The section has no area (left and right swapped?).
    NoArea,
    /// The run-out is not finite and positive.
    BadRunOut,
    /// A run-out was asked on a face whose toes are already blended.
    RunOutOnBlendedToes,
    /// The run-out is no longer than the zone tolerance.
    RunOutWithinZone,
}

/// Why [`fill`] has no answer.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FillError {
    /// The channel or an option is invalid.
    Invalid(FillInvalid),
    /// A face this construction does not build, with the nearest size that builds.
    Refused {
        /// Why.
        why: FillFailure,
        /// The nearest size that builds (a distance), where one is known.
        fit: Option<f64>,
    },
    /// The section is not a valid region (its walls cross or touch, a piece is too small).
    Section(PlanarError),
}

impl FillError {
    /// The cause's kind, [`ErrorKind::Refused`] for every cause: invalid input and a section
    /// that is no region are the caller's, and a face of a size the channel cannot hold (it
    /// crosses a wall, dips or rises past half a circle, is shallower than the widest arc, or
    /// has no blend circle at its toes) is the geometry's answer, with the nearest size that
    /// builds where one is known. Row `PF3739`.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Invalid(_) | Self::Section(_) | Self::Refused { .. } => ErrorKind::Refused,
        }
    }

    /// The nearest size that builds, where the refusal names one.
    #[must_use]
    pub const fn fit(&self) -> Option<f64> {
        match self {
            Self::Refused { fit, .. } => *fit,
            _ => None,
        }
    }
}

impl fmt::Display for FillError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Invalid(why) => write!(f, "invalid channel fill: {why}"),
            Self::Refused { why, fit: None } => write!(f, "channel fill refused: {why}"),
            Self::Refused {
                why,
                fit: Some(fit),
            } => {
                write!(
                    f,
                    "channel fill refused: {why} (the nearest size that builds is {fit})"
                )
            }
            Self::Section(e) => write!(f, "the filled section is no region: {e}"),
        }
    }
}

impl core::error::Error for FillError {}

impl From<PlanarError> for FillError {
    fn from(e: PlanarError) -> Self {
        Self::Section(e)
    }
}

/// What a caller may want to report about a fill that built.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FillNote {
    /// The depth asked for is deeper than a closed channel: the whole channel is filled.
    DeeperThanChannel {
        /// The depth asked for.
        asked: f64,
        /// The channel's depth.
        channel: f64,
    },
    /// The depth asked for is past where the channel opens on the far side: filled whole.
    DeeperThanOpening {
        /// The depth asked for.
        asked: f64,
        /// The depth where the channel opens (the shallower wall end's depth).
        opening: f64,
    },
    /// A face asked for no higher or deeper than the zone: built flat.
    BuiltFlat {
        /// Which side.
        side: FillSide,
        /// The height or depth asked for.
        asked: f64,
    },
    /// Blended toes asked with an overlap no longer than the zone: built with sharp toes.
    SharpToes {
        /// Which side.
        side: FillSide,
        /// The overlap asked for.
        overlap: f64,
        /// The height asked for.
        asked: f64,
        /// The sharp face's height: the one asked, at most half the chord where the blended
        /// face allows more.
        height: f64,
    },
    /// A concave contour dips below the chord between its toes.
    BelowToes {
        /// Which side.
        side: FillSide,
        /// How deep below the chord.
        depth: f64,
        /// How deep the face's lowest point lies below each toe's level, left then right:
        /// along `depth_normal` where given, else both `depth`.
        below: [f64; 2],
        /// `depth` over the channel's depth.
        ratio: f64,
    },
}

/// A filled channel.
#[derive(Debug, Clone, PartialEq)]
pub struct Filled {
    /// The filled section: one counter-clockwise loop, no holes.
    pub region: Region,
    /// How deep the channel reaches, measured as the depth `s` is.
    pub channel_depth: f64,
    /// How deep it is filled, measured the same way.
    pub filled_depth: f64,
    /// Whether the channel is open on the far side (the walls end apart).
    pub through: bool,
    /// What a caller may report.
    pub notes: Vec<FillNote>,
    /// `Some(Basis::Sampled { owed: Owed::ChannelFill })` where a concave face's limit was
    /// decided by [`arc_clearance`] at the near-miss tolerance (not a proved bound); `None`
    /// where the section is closed form and certified by [`Region::new`].
    pub basis: Option<Basis>,
}

const NAN_POINT: Point2 = Point2::new(f64::NAN, f64::NAN);

fn start(s: &Seg2) -> Point2 {
    s.start().unwrap_or(NAN_POINT)
}

fn end(s: &Seg2) -> Point2 {
    s.end().unwrap_or(NAN_POINT)
}

fn invalid(why: FillInvalid) -> FillError {
    FillError::Invalid(why)
}

fn refused(why: FillFailure, fit: Option<f64>) -> FillError {
    FillError::Refused { why, fit }
}

/// The fill of `section` with `options` at resolution `res`: the channel between its walls
/// filled, closed by its faces.
///
/// # Errors
///
/// [`FillError::Invalid`] for walls that are empty, not lines and arcs, not connected, not
/// finite, that do not run away from the face, a depth normal that is not finite or points
/// into the channel, or a contour or depth that is not finite and positive.
/// [`FillError::Refused`] for a face this construction does not build (see [`FillFailure`]),
/// each with its limit as the fit, in closed form. [`FillError::Section`] where the section
/// is not a region: walls that cross each other or a face, or a piece within the zone.
pub fn fill(
    section: &Channel,
    options: &FillOptions,
    res: Resolution,
) -> Result<Filled, FillError> {
    check_input(section, options)?;
    let zone = res.zone().mm();
    // a run-out within the zone is invalid before any size is advised
    if options.run_out.is_some_and(|o| o <= zone) {
        return Err(invalid(FillInvalid::RunOutWithinZone));
    }
    match build(section, options, zone, res) {
        // a size is advised for one face, read alone: kept only where the fill at that size
        // builds, with the other face and any run-out as asked (t2 1221zzPN, zzQC; the pin
        // offers it unchecked, docs/12)
        Err(FillError::Refused { why, fit: Some(f) }) => {
            let builds = with_fit(options, why, f)
                .is_some_and(|retry| build(section, &retry, zone, res).is_ok());
            Err(refused(why, builds.then_some(f)))
        }
        built => built,
    }
}

/// `options` with the size `why` names set to `fit`: a face's height or depth, on its side;
/// `None` where `why` names no size of a contour.
fn with_fit(options: &FillOptions, why: FillFailure, fit: f64) -> Option<FillOptions> {
    let (FillFailure::ConvexFaceTooHigh { side, .. }
    | FillFailure::ConcaveFaceTooDeep { side, .. }
    | FillFailure::ConcaveFaceCrossesWall { side, .. }
    | FillFailure::FaceTooShallow { side, .. }) = why
    else {
        return None;
    };
    let sized = |c: Contour| match c {
        Contour::Convex { .. } => Some(Contour::Convex { height: fit }),
        Contour::ConvexBlended { overlap, .. } => Some(Contour::ConvexBlended {
            height: fit,
            overlap,
        }),
        Contour::Concave { .. } => Some(Contour::Concave { depth: fit }),
        Contour::Flat => None,
    };
    let mut retry = *options;
    match side {
        FillSide::Face => retry.face = sized(options.face)?,
        FillSide::Second => retry.second_face = Some(sized(options.second_face?)?),
    }
    Some(retry)
}

/// The second face's contour: flat without one.
/// The depth margin a face of `section`'s fill keeps from what it touches (`delta` in [`fill`]):
/// the larger of the section's conservative allowance (1e-9 of its size) and the resolution's
/// zone. The fill reads it here, and so does a caller that compares walls against it: one
/// implementation (the pin's `prism::fill::margin`, #22504).
#[must_use]
pub fn margin(section: &Channel, res: Resolution) -> f64 {
    margin_of(
        1e-9 * scale(section.left.iter().chain(&section.right)),
        res.zone().mm(),
    )
}

/// [`margin`] from the section's allowance `eps` and the zone, for a caller that has `eps`
/// already ([`build`]).
fn margin_of(eps: f64, zone: f64) -> f64 {
    eps.max(zone)
}

fn second(options: &FillOptions) -> Contour {
    options.second_face.unwrap_or(Contour::Flat)
}

fn build(
    section: &Channel,
    options: &FillOptions,
    zone: f64,
    res: Resolution,
) -> Result<Filled, FillError> {
    let (left, right) = (&section.left, &section.right);
    let (Some(l0), Some(r0), Some(lb), Some(rb)) = (
        left.first().map(start),
        right.first().map(start),
        left.last().map(end),
        right.last().map(end),
    ) else {
        return Err(invalid(FillInvalid::EmptyWall));
    };
    let eps = 1e-9 * scale(left.iter().chain(right));
    let chord = r0 - l0;
    let width = chord.length();
    if width <= eps {
        return Err(invalid(FillInvalid::ToesCoincide));
    }
    let e = chord * (1.0 / width);
    let chord_up = left_normal(e);
    let under_chord = |p: Point2| -(p - l0).dot(chord_up);
    if under_chord(lb) <= eps || under_chord(rb) <= eps {
        return Err(invalid(FillInvalid::WallTowardFace));
    }
    // what the depth is measured from: the deeper toe, along the depth normal where given;
    // else the chord
    let normal = match section.depth_normal {
        Some(n) => {
            // scaled by its larger part first, so neither its length's overflow nor its
            // underflow matters
            let m = n.x.abs().max(n.y.abs());
            let n = Vec2::new(n.x / m, n.y / m);
            let up = n * (1.0 / n.length());
            if up.dot(chord_up) <= 0.0 {
                return Err(invalid(FillInvalid::NormalIntoChannel));
            }
            Some(up)
        }
        None => None,
    };
    let (origin, up) = match normal {
        Some(up) => (if (l0 - r0).dot(up) <= 0.0 { l0 } else { r0 }, up),
        None => (l0, chord_up),
    };
    let below = |p: Point2| -(p - origin).dot(up);
    let channel_depth = left
        .iter()
        .chain(right)
        .flat_map(|s| deepest_points(s, -up))
        .map(below)
        .fold(0.0_f64, f64::max);
    if channel_depth <= eps {
        return Err(invalid(FillInvalid::NoDepth));
    }
    let through = lb.distance(rb) > eps;
    // where an open channel opens on the far side: past it the channel is filled whole
    let full = if through {
        below(lb).min(below(rb))
    } else {
        channel_depth
    };
    let mut notes = Vec::new();

    // the walls as far as the fill reaches, and the closure at their far ends
    let (mut left_wall, mut right_wall) = (left.clone(), right.clone());
    let mut bottom: Vec<Seg2> = Vec::new();
    let mut cut = false;
    let mut filled_depth = channel_depth;
    if let Some(s) = options.depth {
        if s < full - eps {
            let (Some(l), Some(r)) = (
                cut_chain(left, s, origin, up, eps),
                cut_chain(right, s, origin, up, eps),
            ) else {
                return Err(invalid(FillInvalid::DepthCutsOneWall));
            };
            let (Some(le), Some(re)) = (l.last().map(end), r.last().map(end)) else {
                return Err(invalid(FillInvalid::DepthAboveToe));
            };
            left_wall = l;
            right_wall = r;
            if re.distance(le) > eps {
                bottom.push(Seg2::Line { a: re, b: le });
            }
            cut = true;
            filled_depth = s;
        } else if s > full + eps {
            notes.push(if through {
                FillNote::DeeperThanOpening {
                    asked: s,
                    opening: full,
                }
            } else {
                FillNote::DeeperThanChannel {
                    asked: s,
                    channel: channel_depth,
                }
            });
        }
    }
    // the two faces: what each would be, its own limits first (blended toes before the
    // heights: a height fit cannot make blended toes build where the sides do not allow them)
    let second_used = through && !cut;
    let mut shallow_options = *options;
    // the sides beyond a face's toes: square to the depth normal, each at its own toe's level;
    // `beside` gives their direction from `p`'s toe towards `q`'s where the chord is not square
    // to the normal (the toes at two levels), `None` where it is (or no normal is given)
    let beside = |p: Point2, q: Point2| {
        normal.filter(|n| (q - p).dot(*n).abs() > eps).map(|n| {
            let along = Vec2::new(n.y, -n.x);
            if along.dot(q - p) >= 0.0 {
                along
            } else {
                -along
            }
        })
    };
    shallow_options.face = toes(
        FillSide::Face,
        options.face,
        0.5 * l0.distance(r0),
        normal.is_some(),
        (zone, eps),
        &mut notes,
    )?;
    if second_used {
        shallow_options.second_face = Some(toes(
            FillSide::Second,
            second(options),
            0.5 * rb.distance(lb),
            normal.is_some(),
            (zone, eps),
            &mut notes,
        )?);
    }
    let face_floor;
    let face_asked = shallow_options.face;
    (shallow_options.face, face_floor) =
        shallow(FillSide::Face, l0, r0, face_asked, zone, &mut notes)
            .map_err(|e| two_level_fit(e, FillSide::Face, l0, r0, face_asked, beside(l0, r0)))?;
    let mut second_floor = 0.0;
    if second_used {
        let second_asked = second(&shallow_options);
        let (contour, floor) = shallow(FillSide::Second, rb, lb, second_asked, zone, &mut notes)
            .map_err(|e| {
                two_level_fit(e, FillSide::Second, rb, lb, second_asked, beside(rb, lb))
            })?;
        shallow_options.second_face = Some(contour);
        second_floor = floor;
    }
    let options = &shallow_options;
    if second_used {
        check_face(FillSide::Second, rb, lb, second(options), eps).map_err(|e| {
            two_level_fit(e, FillSide::Second, rb, lb, second(options), beside(rb, lb))
        })?;
    }
    check_face(FillSide::Face, l0, r0, options.face, eps)
        .map_err(|e| two_level_fit(e, FillSide::Face, l0, r0, options.face, beside(l0, r0)))?;
    let second_path = if second_used {
        close_beside(rb, lb, second(options), beside(rb, lb))
    } else {
        None
    };
    let face_path = close_beside(l0, r0, options.face, beside(l0, r0));
    // a concave face: the deepest that touches none of the section's other sides
    let walls: Vec<Seg2> = right_wall.iter().chain(&left_wall).copied().collect();
    let mut limits = Vec::new();
    let mut basis = None;
    if let Contour::Concave { depth } = options.face {
        let mut others = walls.clone();
        if second_used {
            others.extend(
                second_path
                    .clone()
                    .unwrap_or_else(|| vec![Seg2::Line { a: rb, b: lb }]),
            );
        } else {
            others.extend(bottom.iter().copied());
        }
        let (fit, contact) = arc_clearance(l0, r0, &others, eps);
        limits.push((FillSide::Face, depth, fit, contact, face_floor));
        basis = Some(Basis::Sampled {
            owed: Owed::ChannelFill,
        });
    }
    if let (true, Contour::Concave { depth }) = (second_used, second(options)) {
        let mut others = walls;
        others.extend(
            face_path
                .clone()
                .unwrap_or_else(|| vec![Seg2::Line { a: l0, b: r0 }]),
        );
        let (fit, contact) = arc_clearance(rb, lb, &others, eps);
        limits.push((FillSide::Second, depth, fit, contact, second_floor));
        basis = Some(Basis::Sampled {
            owed: Owed::ChannelFill,
        });
    }
    // delta, the depth margin a face keeps from what it touches (each side grown by twice the
    // near-miss tolerance, in arc_clearance): the larger of the section's allowance (eps) and
    // the zone. A concave face builds from its arc floor up to delta short of the touch (with
    // nothing touched, up to the half circle, which builds). Outside that, its fit is the
    // nearest size that builds: the floor below it, the deepest past it, the zone (built
    // flat) where the deepest is below the floor. Every fit builds when retried.
    let delta = margin_of(eps, zone);
    for &(side, depth, touch, contact, floor) in &limits {
        let (upper, slack) = if contact {
            (touch - delta, 0.0)
        } else {
            (touch, eps)
        };
        if depth >= floor && depth <= upper + slack {
            continue;
        }
        let why = if depth < floor {
            FillFailure::FaceTooShallow { side, size: depth }
        } else if contact {
            FillFailure::ConcaveFaceCrossesWall { side, depth }
        } else {
            FillFailure::ConcaveFaceTooDeep { side, depth }
        };
        let fit = if upper < floor {
            zone
        } else if depth < floor {
            floor
        } else {
            upper
        };
        return Err(refused(why, Some(fit)));
    }
    // blended toes at two levels with no blend circle: refused as such, not as too high
    let unbuilt_at = |side: FillSide, p: Point2, q: Point2, contour: Contour| match contour {
        Contour::ConvexBlended { .. } if beside(p, q).is_some() => {
            refused(FillFailure::BlendedToesOffChord { side }, None)
        }
        _ => unbuilt(side, p, q, contour),
    };
    if second_used {
        bottom =
            second_path.ok_or_else(|| unbuilt_at(FillSide::Second, rb, lb, second(options)))?;
    }
    let mut face = face_path.ok_or_else(|| unbuilt_at(FillSide::Face, l0, r0, options.face))?;
    if let Some(o) = options.run_out {
        let built = match (left.first(), right.first()) {
            (Some(lw), Some(rw)) => run_out(&face, (l0, r0), [lw, rw], options.face, o),
            _ => None,
        };
        face = built.ok_or_else(|| {
            refused(
                FillFailure::BlendedToesOffChord {
                    side: FillSide::Face,
                },
                None,
            )
        })?;
    }

    // the loop, clockwise: face, right wall down, bottom, left wall up
    let mut segs = face.clone();
    segs.extend(right_wall.iter().copied());
    segs.extend(bottom.clone());
    segs.extend(left_wall.iter().rev().map(Seg2::reversed));
    // the section is a region: the certified non-crossing, apartness and closure checks
    // stand where the pin's near-miss crossing check and profile admission were
    let region = Region::new(loop_segments(&segs), Vec::new(), res)?;
    if region.area() <= 0.0 {
        return Err(invalid(FillInvalid::NoArea));
    }
    // a concave face's dip: below the chord, and below each toe's level
    for (side, contour, closing, toes, out) in [
        (FillSide::Face, options.face, &face, [l0, r0], normal),
        (
            FillSide::Second,
            second(options),
            &bottom,
            [lb, rb],
            normal.map(|n| -n),
        ),
    ] {
        let used = side == FillSide::Face || (through && !cut);
        let (true, Contour::Concave { depth }) = (used, contour) else {
            continue;
        };
        let below_toes = match out {
            Some(n) => {
                let lowest = |toe: Point2| {
                    closing
                        .iter()
                        .flat_map(|s| deepest_points(s, -n))
                        .map(|q| (toe - q).dot(n))
                        .fold(0.0_f64, f64::max)
                };
                [lowest(toes[0]), lowest(toes[1])]
            }
            None => [depth, depth],
        };
        notes.push(FillNote::BelowToes {
            side,
            depth,
            below: below_toes,
            ratio: depth / channel_depth,
        });
    }
    Ok(Filled {
        region,
        channel_depth,
        filled_depth,
        through,
        notes,
        basis,
    })
}

/// The loose lines and arcs of a closed loop as [`Segment`]s: each segment's end is the
/// next one's start (the last one's the first's), so the joints are exact.
fn loop_segments(segs: &[Seg2]) -> Vec<Segment> {
    let n = segs.len();
    segs.iter()
        .enumerate()
        .filter_map(|(i, s)| {
            let a = start(s);
            let b = segs.get((i + 1) % n.max(1)).map_or_else(|| end(s), start);
            match *s {
                Seg2::Line { .. } => Some(Segment::line(a, b)),
                Seg2::Arc { centre, sweep, .. } => Some(Segment::arc(
                    centre,
                    a,
                    b,
                    if sweep >= 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                )),
                _ => None,
            }
        })
        .collect()
}

fn check_input(section: &Channel, options: &FillOptions) -> Result<(), FillError> {
    let eps = 1e-9 * scale(section.left.iter().chain(&section.right));
    for wall in [&section.left, &section.right] {
        if wall.is_empty() {
            return Err(invalid(FillInvalid::EmptyWall));
        }
        for s in wall {
            if !s.is_line_or_arc() {
                return Err(invalid(FillInvalid::NotLineOrArc));
            }
            let ok = match *s {
                Seg2::Line { a, b } => finite(a) && finite(b),
                Seg2::Arc {
                    centre,
                    radius,
                    start,
                    sweep,
                } => {
                    finite(centre)
                        && radius.is_finite()
                        && radius > 0.0
                        && start.is_finite()
                        && sweep.is_finite()
                        && sweep.abs() < TAU
                }
                _ => false,
            };
            if !ok {
                return Err(invalid(FillInvalid::NotFinite));
            }
        }
        if wall
            .iter()
            .zip(wall.iter().skip(1))
            .any(|(a, b)| end(a).distance(start(b)) > eps.max(1e-12) * 10.0)
        {
            return Err(invalid(FillInvalid::WallNotJoined));
        }
    }
    let positive = |v: f64| v.is_finite() && v > 0.0;
    if section
        .depth_normal
        .is_some_and(|n| !(n.x.is_finite() && n.y.is_finite()) || (n.x == 0.0 && n.y == 0.0))
    {
        return Err(invalid(FillInvalid::BadDepthNormal));
    }
    for contour in [options.face, second(options)] {
        let ok = match contour {
            Contour::Flat => true,
            Contour::Convex { height } => positive(height),
            Contour::ConvexBlended { height, overlap } => {
                positive(height) && overlap.is_finite() && overlap >= 0.0
            }
            Contour::Concave { depth } => positive(depth),
        };
        if !ok {
            return Err(invalid(FillInvalid::BadContour));
        }
    }
    if options.depth.is_some_and(|s| !positive(s)) {
        return Err(invalid(FillInvalid::BadDepth));
    }
    if options.run_out.is_some_and(|o| !positive(o)) {
        return Err(invalid(FillInvalid::BadRunOut));
    }
    if options.run_out.is_some() && matches!(options.face, Contour::ConvexBlended { .. }) {
        return Err(invalid(FillInvalid::RunOutOnBlendedToes));
    }
    Ok(())
}

/// The face `face` (one line or arc from the toe `l0` to the toe `r0`, its outside on the left,
/// `contour` as built) run out `o` past each toe along its side ([`FillOptions::run_out`]): the
/// side beyond a toe continues its wall's first line or arc (`walls`, left then right) away from
/// the wall; each run-out is the circle tangent to that side `o` past the toe and to the face, the
/// face kept between the two tangent points. `None` where a circle meets the face outside its own
/// toe's half, or an arc side is too short a radius for `o`. The pin's `prism::fill::run_out`
/// (#35311), whole; the `1e-9` relative margins of the half and side tests are the pin's.
fn run_out(
    face: &[Seg2],
    (l0, r0): (Point2, Point2),
    walls: [&Seg2; 2],
    contour: Contour,
    o: f64,
) -> Option<Vec<Seg2>> {
    let chord = r0 - l0;
    let width = chord.length();
    let e = chord * (1.0 / width);
    let n = left_normal(e);
    let m = l0 + chord * 0.5;
    let a = 0.5 * width;
    // the face's top (or bottom) and its signed radius: + convex, - concave, none flat
    let (top, big) = match contour {
        Contour::Flat => (m, None),
        Contour::Convex { height: h } => (m + n * h, Some((a * a + h * h) / (2.0 * h))),
        Contour::Concave { depth: d } => (m - n * d, Some(-(a * a + d * d) / (2.0 * d))),
        Contour::ConvexBlended { .. } => return None,
    };
    // each toe: its side's piece from the toe to `t`, `t`, and the side's normal at `t` on the
    // fill's side (the other toe's)
    let side = |wall: &Seg2, toe: Point2, other: Point2| -> Option<(Seg2, Point2, Vec2)> {
        match *wall {
            Seg2::Line { a: p, b } => {
                let run = p - b;
                let d = run * (1.0 / run.length());
                let t = toe + d * o;
                let normal = left_normal(d);
                let out = if normal.dot(other - toe) >= 0.0 {
                    normal
                } else {
                    -normal
                };
                Some((Seg2::Line { a: toe, b: t }, t, out))
            }
            Seg2::Arc {
                centre,
                radius,
                start,
                sweep,
            } => {
                let turn = o / radius;
                if turn >= 0.5 * PI {
                    return None;
                }
                let piece = Seg2::Arc {
                    centre,
                    radius,
                    start,
                    sweep: -sweep.signum() * turn,
                };
                let t = piece.end()?;
                let radial = (t - centre) * (1.0 / radius);
                let out = if (toe - centre).dot(other - toe) >= 0.0 {
                    radial
                } else {
                    -radial
                };
                Some((piece, t, out))
            }
            _ => None,
        }
    };
    // the circle tangent to the side at `t` and to the face: its centre and where it meets the face
    let blend = |t: Point2, out: Vec2| -> Option<(Point2, Point2)> {
        let w = t - top;
        let (r, meet) = if let Some(b) = big {
            let (r, at) = two_level_blend(w, n, out, b)?;
            (r, top + at)
        } else {
            let tilt = out - n;
            let r = 2.0 * n.dot(w) / tilt.dot(tilt);
            if !(r.is_finite() && r > 0.0) {
                return None;
            }
            (r, top + w + tilt * r)
        };
        Some((t + out * r, meet))
    };
    // a meeting point on the face's own half for its toe (`first`: the left toe's), on the face's
    // side of the chord (not the rest of its circle)
    let on_half = |q: Point2, first: bool| {
        let along = (q - l0).dot(e);
        let off = (q - l0).dot(n);
        let half = if first {
            along > 0.0 && along <= a * (1.0 + 1e-9)
        } else {
            along >= a * (1.0 - 1e-9) && along < width
        };
        let sided = match big {
            Some(b) if b > 0.0 => off >= -1e-9 * width,
            Some(_) => off <= 1e-9 * width,
            None => true,
        };
        half && sided
    };
    let (left_piece, t_left, out_left) = side(walls[0], l0, r0)?;
    let (right_piece, t_right, out_right) = side(walls[1], r0, l0)?;
    let (c_left, q_left) = blend(t_left, out_left)?;
    let (c_right, q_right) = blend(t_right, out_right)?;
    if !(on_half(q_left, true) && on_half(q_right, false)) {
        return None;
    }
    let minor = |c: Point2, p: Point2, q: Point2| {
        let (dp, dq) = (p - c, q - c);
        let turn = (atan2(dq.y, dq.x) - atan2(dp.y, dp.x)).rem_euclid(TAU);
        arc_about(c, p, q, turn <= PI)
    };
    let middle = match face {
        [Seg2::Arc { centre, sweep, .. }] => arc_about(*centre, q_left, q_right, *sweep > 0.0)?,
        _ => Seg2::Line {
            a: q_left,
            b: q_right,
        },
    };
    Some(vec![
        left_piece,
        minor(c_left, t_left, q_left)?,
        middle,
        minor(c_right, q_right, t_right)?,
        right_piece.reversed(),
    ])
}

fn finite(p: Point2) -> bool {
    p.x.is_finite() && p.y.is_finite()
}

/// The size of the walls: their largest coordinate (an arc's points where it passes an axis
/// direction included), at least 1, and at least a millionth of any arc's radius. That floor
/// keeps the near-miss tolerance above the rounding of an arc's points, which is a few
/// `f64::EPSILON` of the centre and radius; a shallow wall's centre lies far off, and its
/// own coordinates would outgrow the section, so they are not counted.
fn scale<'a>(segs: impl Iterator<Item = &'a Seg2>) -> f64 {
    let axes = [
        Vec2::new(1.0, 0.0),
        Vec2::new(-1.0, 0.0),
        Vec2::new(0.0, 1.0),
        Vec2::new(0.0, -1.0),
    ];
    segs.fold(1.0_f64, |m, s| {
        let far = match *s {
            Seg2::Arc { radius, .. } => axes
                .iter()
                .flat_map(|&d| deepest_points(s, d))
                .fold(radius * 1e-6, |m, p| m.max(p.max_dimension())),
            _ => 0.0,
        };
        m.max(start(s).max_dimension())
            .max(end(s).max_dimension())
            .max(far)
    })
}

/// `v` turned a quarter turn counter-clockwise: the left of a run along `v`.
fn left_normal(v: Vec2) -> Vec2 {
    Vec2::new(-v.y, v.x)
}

/// The near-miss tolerance of the clearance for a section of allowance `eps`: two sides
/// closer than this meet (the pin's `near_miss`).
fn near_miss(eps: f64) -> f64 {
    eps.max(1e-12) * 100.0
}

/// The points of `s` that may lie furthest along `dir`: its ends, and an arc's point facing
/// `dir` where the arc passes it.
fn deepest_points(s: &Seg2, dir: Vec2) -> Vec<Point2> {
    let mut out = vec![start(s), end(s)];
    if let Seg2::Arc { centre, radius, .. } = *s {
        let p = centre + dir * radius;
        if on_arc(s, p, 1e-12) {
            out.push(p);
        }
    }
    out
}

/// Whether the direction of `p` from an arc's centre lies within its sweep (`tol` along it).
fn on_arc(s: &Seg2, p: Point2, tol: f64) -> bool {
    let Seg2::Arc {
        centre,
        radius,
        start,
        sweep,
    } = *s
    else {
        return false;
    };
    let d = p - centre;
    let ang = atan2(d.y, d.x);
    let t = if sweep >= 0.0 {
        (ang - start).rem_euclid(TAU)
    } else {
        (start - ang).rem_euclid(TAU)
    };
    let slack = tol / radius;
    t <= sweep.abs() + slack || t >= TAU - slack
}

/// Whether `p` lies on the line or arc `s`, within `tol`.
fn on_seg(s: &Seg2, p: Point2, tol: f64) -> bool {
    match *s {
        Seg2::Line { a, b } => {
            let d = b - a;
            let len2 = d.length_squared();
            if len2 == 0.0 {
                return p.distance(a) <= tol;
            }
            let t = (p - a).dot(d) / len2;
            let near = a + d * t.clamp(0.0, 1.0);
            p.distance(near) <= tol
        }
        Seg2::Arc { centre, radius, .. } => {
            (p.distance(centre) - radius).abs() <= tol && on_arc(s, p, tol)
        }
        _ => false,
    }
}

/// A face closing the run from `p` to `q` with `contour`, its outside on the left of the run:
/// the chord, a sagitta arc, or the convex arc with blended toes (lines and arcs, joined in
/// order); `None` for a convex or concave arc past half a circle.
#[must_use]
pub fn close(p: Point2, q: Point2, contour: Contour) -> Option<Vec<Seg2>> {
    close_beside(p, q, contour, None)
}

/// [`close`] with blended toes run out along `beside` (a unit vector from `p`'s side towards
/// `q`'s, square to the sides' outward normal) on sides at two levels, each blend tangent to its
/// own side and to the crest's arc (see the module's docs); `None` also where a blend has no such
/// circle. With `beside` `None` the sides run along the chord.
fn close_beside(p: Point2, q: Point2, contour: Contour, beside: Option<Vec2>) -> Option<Vec<Seg2>> {
    let chord = q - p;
    let c = chord.length();
    if !(c.is_finite() && c > 0.0) {
        return None;
    }
    let e = chord * (1.0 / c);
    let n = left_normal(e);
    let m = p.midpoint(q);
    let a = 0.5 * c;
    match contour {
        Contour::Flat => Some(vec![Seg2::Line { a: p, b: q }]),
        Contour::Convex { height } => sagitta_arc(p, q, height).map(|arc| vec![arc]),
        Contour::Concave { depth } => sagitta_arc(p, q, -depth).map(|arc| vec![arc]),
        Contour::ConvexBlended {
            height: h,
            overlap: o,
        } => {
            if o <= 0.0 {
                return sagitta_arc(p, q, h).map(|arc| vec![arc]);
            }
            let x = a + o;
            let sum = (x * x + h * h) / (2.0 * h);
            let big = a * sum / x;
            let small = sum - big;
            let at = |u: f64, v: f64| m + e * u + n * v;
            let c_main = at(0.0, h - big);
            let ((c_left, i_left, t_left), (c_right, i_right, t_right)) = match beside {
                None => {
                    let (c_left, c_right) = (at(-x, small), at(x, small));
                    let inflect = |c_blend: Point2| c_main + (c_blend - c_main) * (big / sum);
                    (
                        (c_left, inflect(c_left), at(-x, 0.0)),
                        (c_right, inflect(c_right), at(x, 0.0)),
                    )
                }
                Some(along) => {
                    // each blend: the circle tangent to its side `o` past its toe and to the arc
                    let out = left_normal(along);
                    let top = at(0.0, h);
                    let blend = |toe: Point2, run: f64| {
                        let t = toe + along * run;
                        let (r, inflect) = two_level_blend(t - top, n, out, big)?;
                        Some((t + out * r, top + inflect, t))
                    };
                    (blend(p, -o)?, blend(q, o)?)
                }
            };
            Some(vec![
                Seg2::Line { a: p, b: t_left },
                arc_about(c_left, t_left, i_left, true)?,
                arc_about(c_main, i_left, i_right, false)?,
                arc_about(c_right, i_right, t_right, true)?,
                Seg2::Line { a: t_right, b: q },
            ])
        }
    }
}

/// The arc from `p` to `q` whose middle stands `sagitta` off the chord, on the left of the
/// run when positive, on its right when negative: the polyline arc of bulge
/// `-2 sagitta / chord` (a positive bulge turns counter-clockwise, bulging right of the run).
/// `None` past half a circle (`|sagitta|` more than half the chord).
fn sagitta_arc(p: Point2, q: Point2, sagitta: f64) -> Option<Seg2> {
    let bulge = -2.0 * sagitta / (q - p).length();
    bulge_arc(Vertex { at: p, bulge }, q).ok()
}

/// A blend on a side at its own level (see the module's docs): the circle tangent to the side at
/// `t` (its outward normal `out`, a unit vector) and to the crest's arc, of radius `big` and its
/// top `top` (`w = t - top`; the arc's centre lies `big` below `top` along `n`, the chord's unit
/// normal). Its radius `r` and where it meets the arc, from `top`; `None` where no such circle is
/// outside the arc (`r` not finite and positive).
///
/// Numerics: `|T - C|^2 - R^2` and `R - out . (T - C)` cancel badly when `R` is large (a crest
/// low over a long chord), so both are taken about the arc's top, not its centre:
/// `T - C = w + R n` gives `|T - C|^2 - R^2 = |w|^2 + 2 R (n . w)` and
/// `R - out . (T - C) = R |out - n|^2 / 2 - out . w` (`out` and `n` unit vectors), with no `R^2`
/// and no `1 - out . n`; the meeting point is `R / (R + r) (w + r (out - n))` from `top`, with
/// no `R` subtracted (the pin's review on #23749).
fn two_level_blend(w: Vec2, n: Vec2, out: Vec2, big: f64) -> Option<(f64, Vec2)> {
    let tilt = out - n;
    let power = w.dot(w) + 2.0 * big * n.dot(w);
    let reach = 0.5 * big * tilt.dot(tilt) - out.dot(w);
    let r = power / (2.0 * reach);
    (r.is_finite() && r > 0.0).then(|| (r, (w + tilt * r) * (big / (big + r))))
}

/// A fit offered for blended toes at two levels (`along` given) that the blends would not build
/// at: refused as such instead, with no fit (the pin's review on #23749). Any other refusal is
/// `err`.
fn two_level_fit(
    err: FillError,
    side: FillSide,
    p: Point2,
    q: Point2,
    contour: Contour,
    along: Option<Vec2>,
) -> FillError {
    match (contour, along, err.fit()) {
        (Contour::ConvexBlended { overlap, .. }, Some(_), Some(fit))
            if close_beside(
                p,
                q,
                Contour::ConvexBlended {
                    height: fit,
                    overlap,
                },
                along,
            )
            .is_none() =>
        {
            refused(FillFailure::BlendedToesOffChord { side }, None)
        }
        _ => err,
    }
}

/// The arc about `centre` from `p` to `q`, counter-clockwise when `ccw`, as the polyline arc
/// of its bulge `tan(sweep / 4)`; `None` past half a circle.
fn arc_about(centre: Point2, p: Point2, q: Point2, ccw: bool) -> Option<Seg2> {
    let (dp, dq) = (p - centre, q - centre);
    let turn = (atan2(dq.y, dq.x) - atan2(dp.y, dp.x)).rem_euclid(TAU);
    let sweep = if ccw { turn } else { turn - TAU };
    bulge_arc(
        Vertex {
            at: p,
            bulge: tan(sweep / 4.0),
        },
        q,
    )
    .ok()
}

/// A face too shallow for an arc: up to the zone it is built flat and a note says so. Past
/// it, a convex face lower than the smallest arc built (`floor`) is refused here with that
/// floor; a concave one is sized with it later, with what it touches. The floor is the
/// height at which the face's largest radius is below [`MAX_ARC_RADIUS`]: with `x = a + o`
/// (`o = 0` but for blended toes) and `m = max(a, o)`, the largest radius is
/// `m (x² + h²) / 2hx`. The `(1 + 1e-9)` keeps a conservative allowance above it.
fn shallow(
    side: FillSide,
    p: Point2,
    q: Point2,
    contour: Contour,
    zone: f64,
    notes: &mut Vec<FillNote>,
) -> Result<(Contour, f64), FillError> {
    let (size, overlap) = match contour {
        Contour::Convex { height } => (height, 0.0),
        Contour::ConvexBlended { height, overlap } => (height, overlap.max(0.0)),
        Contour::Concave { depth } => (depth, 0.0),
        Contour::Flat => return Ok((contour, 0.0)),
    };
    if size <= zone {
        notes.push(FillNote::BuiltFlat { side, asked: size });
        return Ok((Contour::Flat, 0.0));
    }
    let a = 0.5 * p.distance(q);
    let x = a + overlap;
    let m = a.max(overlap);
    let b = MAX_ARC_RADIUS;
    let floor = x * m / (b + (b * b - m * m).max(0.0).sqrt()) * (1.0 + 1e-9);
    if size < floor && !matches!(contour, Contour::Concave { .. }) {
        return Err(refused(
            FillFailure::FaceTooShallow { side, size },
            Some(floor),
        ));
    }
    Ok((contour, floor))
}

/// Blended toes, before a face's heights are sized (`a` half the chord). An overlap no longer
/// than the zone is built with sharp toes and a note says so: the sharp face lies within the
/// zone of the blended one. A height the blended face allows, up to `a + o`, is kept and
/// built at most `a` high, the sharp face's limit; past it the sharp face's own limit
/// refuses it. A longer overlap only where the sides beyond the toes run along the chord
/// (`along`), else refused whatever the height (a height within the zone is built flat).
fn toes(
    side: FillSide,
    contour: Contour,
    a: f64,
    along: bool,
    (zone, eps): (f64, f64),
    notes: &mut Vec<FillNote>,
) -> Result<Contour, FillError> {
    let Contour::ConvexBlended { height, overlap } = contour else {
        return Ok(contour);
    };
    if height <= zone || overlap <= 0.0 {
        return Ok(contour);
    }
    if overlap <= zone {
        let built = if height <= a + overlap + eps {
            height.min(a)
        } else {
            height
        };
        notes.push(FillNote::SharpToes {
            side,
            overlap,
            asked: height,
            height: built,
        });
        return Ok(Contour::Convex { height: built });
    }
    if !along {
        return Err(refused(FillFailure::BlendedToesOffChord { side }, None));
    }
    Ok(contour)
}

/// A face's own limits, before it is built: a convex face no higher than half a circle
/// allows (its fit `a + o`: the main arc's half sweep `2 atan(h / (a + o))` reaches a
/// quarter turn there).
fn check_face(
    side: FillSide,
    p: Point2,
    q: Point2,
    contour: Contour,
    eps: f64,
) -> Result<(), FillError> {
    let a = 0.5 * p.distance(q);
    let (height, overlap) = match contour {
        Contour::Convex { height } => (height, 0.0),
        Contour::ConvexBlended { height, overlap } => (height, overlap.max(0.0)),
        Contour::Flat | Contour::Concave { .. } => return Ok(()),
    };
    let fit = a + overlap;
    if height > fit + eps {
        return Err(refused(
            FillFailure::ConvexFaceTooHigh { side, height },
            Some(fit),
        ));
    }
    Ok(())
}

/// Why a face whose limits hold still has no polyline arcs (its arcs a rounding past half a
/// circle at the limit): a convex face is too high, a concave one too deep, with its fit.
fn unbuilt(side: FillSide, p: Point2, q: Point2, contour: Contour) -> FillError {
    let a = 0.5 * p.distance(q);
    let (height, overlap) = match contour {
        Contour::Convex { height } => (height, 0.0),
        Contour::ConvexBlended { height, overlap } => (height, overlap.max(0.0)),
        Contour::Concave { depth } => {
            return refused(FillFailure::ConcaveFaceTooDeep { side, depth }, Some(a));
        }
        Contour::Flat => return invalid(FillInvalid::NoArea),
    };
    refused(
        FillFailure::ConvexFaceTooHigh { side, height },
        Some(a + overlap),
    )
}

/// The deepest circular arc from `p` to `q` (dipping on the right of the run) that clears
/// `others`, lines and arcs: the depth where the arc first comes within the near-miss reach of
/// one of them, and whether it does (`false`: none is touched up to the half circle, half the
/// chord, which is then the limit). `eps` is the section's conservative allowance (the
/// pin's, 1e-9 of its size). Each side is grown towards the arcs by twice the near-miss
/// tolerance (100 `eps`); a side that leaves a toe (`p` or `q`) is grown the same way back
/// past the toe. A vertex of `others` between `eps` and that growth below the chord, between
/// the toes, leaves no arc clear of it: the limit is 0 (touched). A side that crosses the
/// chord between the toes and runs on below the half circle meets every arc and is not looked
/// for: the section's [`Region`] check refuses it. It decides at that tolerance, not at a
/// proved bound ([`Owed::ChannelFill`]); a caller keeps a depth margin below the limit. `p`
/// and `q` at one point (or not finite) give `(0, false)`.
///
/// Closed form: the arcs through `p` and `q` are a pencil of circles, each deeper one below
/// the one before, so the first that reaches a grown side does so at a vertex's circle or
/// where it is tangent to the side. The circle of dip `s` has its centre `m + n (R - s)`,
/// `R = (a² + s²) / 2s` (`m` the chord's middle, `a` half of it, `n` its normal on the
/// outside); tangency with a line or a circle is a quadratic in `s`.
#[must_use]
pub fn arc_clearance(p: Point2, q: Point2, others: &[Seg2], eps: f64) -> (f64, bool) {
    let chord = q - p;
    let a = 0.5 * chord.length();
    if !(a.is_finite() && a > 0.0) {
        return (0.0, false);
    }
    let e = chord * (0.5 / a);
    let n = left_normal(e);
    let m = p.midpoint(q);
    let circle = |s: f64| {
        let r = (a * a + s * s) / (2.0 * s);
        (m + n * (r - s), r)
    };
    // within the arcs' reach: below the chord, between the toes
    let inside = |x: Point2| (x - m).dot(n) <= eps && (x - m).dot(e).abs() <= a + eps;
    let tol = near_miss(eps);
    // every side grown towards the arcs by twice that: a miss up to it counts as a touch
    let off = 2.0 * tol;
    let (mut best, mut contact) = (a, false);
    let mut take = |s: f64| {
        if s >= 0.0 && s <= best {
            best = s;
            contact = true;
        }
    };
    let at_toe = |x: Point2| x.distance(p).min(x.distance(q)) <= tol;
    // |x - m|² - a², read as (x - p) . (x - q): no cancellation for a point near a toe
    let power = |x: Point2| (x - p).dot(x - q);
    for seg in others {
        let (s0, s1) = (start(seg), end(seg));
        // a side leaving a toe at the angle t: the arc leaves the toe 2 atan(s / a) below the
        // chord, so it reaches the side's line at the toe at s = a tan(t / 2), short of which
        // its circle meets that line again only behind the toe. Like every side it is grown
        // `off` towards the arcs, here back past the toe: the arc stops at the circle through
        // the side's line `off` behind the toe (a vertex's circle, below).
        for (toe, other) in [(p, q), (q, p)] {
            let Some(dir) = leaving(seg, toe, tol) else {
                continue;
            };
            let toward = (other - toe) * (1.0 / (2.0 * a));
            let angle = atan2(-dir.dot(n), dir.dot(toward));
            if angle > 0.0 && angle < PI {
                // read from the step back past the toe, not from the point's coordinates (whose
                // rounding is large beside a step of `off`)
                let back = -(dir * off);
                let wn = (m - toe).dot(n) - back.dot(n);
                let toe_power = (toe - other + back).dot(back);
                let mut found = false;
                for s in roots(-wn, toe_power, wn * a * a) {
                    if s > eps && s <= a + eps {
                        take(s);
                        found = true;
                    }
                }
                if !found {
                    // a side all but along the chord: the touch itself
                    take(a * tan(0.5 * angle));
                }
            }
        }
        for x in [s0, s1] {
            let v = x - m;
            let under = v.dot(n);
            if x.distance(p).min(x.distance(q)) <= eps || under >= -eps || v.dot(e).abs() >= a {
                continue;
            }
            // a vertex within `off` of the chord between the toes: no arc clears it (a channel
            // shallower than the tolerances, such as a wall at a tiny angle): the limit is flat
            if under > -off {
                take(0.0);
                continue;
            }
            // the first arc within `off` of the vertex: centre distance R + off
            let wn = (m - x).dot(n);
            for s in roots(-wn - off, power(x) - off * off, (wn - off) * a * a) {
                if s > eps && s <= a + eps {
                    take(s);
                }
            }
        }
        match *seg {
            Seg2::Line { a: l0, b: l1 } => {
                let d = l1 - l0;
                let len = d.length();
                if len <= eps {
                    continue;
                }
                let t = d * (1.0 / len);
                let ln = left_normal(t);
                let (g, k) = ((m - l0).dot(ln), n.dot(ln));
                for sigma in [1.0, -1.0] {
                    // the line moved `off` towards the arc: g + k (R - s) = sigma (R + off),
                    // that is (g - sigma off) + k (R - s) = sigma R, times 2s
                    let g = g - sigma * off;
                    for s in roots(-k - sigma, 2.0 * g, (k - sigma) * a * a) {
                        if s <= eps || s > a + eps {
                            continue;
                        }
                        let (c, _) = circle(s);
                        let x = c - ln * (c - l0).dot(ln);
                        let u = (x - l0).dot(t);
                        if (-tol..=len + tol).contains(&u) && inside(x) && !at_toe(x) {
                            take(s);
                        }
                    }
                }
            }
            Seg2::Arc { centre, radius, .. } => {
                let w = m - centre;
                let wn = w.dot(n);
                // the side grown towards the arc: outside it, its radius grows by `off`
                // (|c - centre| = R + radius + off); inside it, the side's circle grows if the
                // arc's circle holds it (R - radius - off) and shrinks if it holds the arc's
                // circle (radius - off - R). Never shrunk otherwise: that would add roots.
                for (sigma, grown, holds) in [
                    (1.0, radius + off, None),
                    (-1.0, radius + off, Some(false)),
                    (-1.0, radius - off, Some(true)),
                ] {
                    // |c - centre| = R + sigma grown, squared, times 2s
                    for s in roots(
                        -wn - sigma * grown,
                        w.dot(w) - a * a - grown * grown,
                        (wn - sigma * grown) * a * a,
                    ) {
                        if s <= eps || s > a + eps || grown <= 0.0 {
                            continue;
                        }
                        let (c, r) = circle(s);
                        if holds.is_some_and(|h| h != (radius > r)) {
                            continue;
                        }
                        let span = c - centre;
                        let dist = span.length();
                        if dist <= eps {
                            continue;
                        }
                        let u = span * (1.0 / dist);
                        let x = [centre + u * radius, centre - u * radius]
                            .into_iter()
                            .min_by(|x, y| {
                                (x.distance(c) - r)
                                    .abs()
                                    .total_cmp(&(y.distance(c) - r).abs())
                            })
                            .unwrap_or(centre);
                        if on_seg(seg, x, tol) && inside(x) && !at_toe(x) {
                            take(s);
                        }
                    }
                }
            }
            _ => {}
        }
    }
    (best, contact)
}

/// The unit direction a side runs in from `toe`, where it starts or ends there.
fn leaving(seg: &Seg2, toe: Point2, tol: f64) -> Option<Vec2> {
    let (at_start, at_end) = (
        start(seg).distance(toe) <= tol,
        end(seg).distance(toe) <= tol,
    );
    if !(at_start || at_end) {
        return None;
    }
    let d = match *seg {
        Seg2::Line { a, b } => {
            if at_start {
                b - a
            } else {
                a - b
            }
        }
        Seg2::Arc {
            start: s, sweep, ..
        } => {
            let at = if at_start { s } else { s + sweep };
            let (sin, cos) = sin_cos(at);
            let travel = Vec2::new(-sin, cos) * sweep.signum();
            if at_start { travel } else { -travel }
        }
        _ => return None,
    };
    let len = d.length();
    (len > 0.0).then(|| d * (1.0 / len))
}

/// The real roots of `a x² + b x + c` (one of `b x + c` when `a` is zero).
fn roots(a: f64, b: f64, c: f64) -> Vec<f64> {
    if a.abs() <= 1e-15 * (b.abs() + c.abs()) {
        return if b == 0.0 { Vec::new() } else { vec![-c / b] };
    }
    let disc = b * b - 4.0 * a * c;
    if disc < 0.0 {
        return Vec::new();
    }
    // the root without cancellation, and the other from the product
    let r = -0.5 * (b + b.signum() * disc.sqrt());
    if r == 0.0 {
        return vec![0.0];
    }
    vec![r / a, c / r]
}

/// The chain of lines and arcs `chain` up to where it first reaches `s` below the line through
/// `origin` square to `up` (a unit vector), ending there; `None` when it never does. `eps` is
/// the conservative allowance: a chain that reaches `s` within it of its start is `None`, one
/// that reaches it within it of a segment's end ends at that end. The caller passes finite
/// segments and a unit `up` (`s` is a distance only along a unit vector).
#[must_use]
pub fn cut_chain(chain: &[Seg2], s: f64, origin: Point2, up: Vec2, eps: f64) -> Option<Vec<Seg2>> {
    let below = |p: Point2| -(p - origin).dot(up);
    let mut out = Vec::new();
    for seg in chain {
        let hit = match *seg {
            Seg2::Line { a, b } => {
                let (da, db) = (below(a) - s, below(b) - s);
                (da * db <= 0.0 && da != db).then(|| da / (da - db))
            }
            Seg2::Arc {
                centre,
                radius,
                start,
                sweep,
            } => {
                // the circle meets the line where below(centre + r u(t)) = s, that is
                // below(centre) - r (u . up) = s: u . up = -d / r
                let d = s - below(centre);
                let k = -d / radius;
                if k.abs() > 1.0 {
                    None
                } else {
                    let base = atan2(up.y, up.x);
                    let off = acos(k);
                    [base + off, base - off]
                        .into_iter()
                        .filter_map(|ang| {
                            let t = if sweep >= 0.0 {
                                (ang - start).rem_euclid(TAU)
                            } else {
                                (start - ang).rem_euclid(TAU)
                            };
                            (t <= sweep.abs() + eps / radius).then_some(t / sweep.abs())
                        })
                        .fold(None, |m: Option<f64>, t| Some(m.map_or(t, |m| m.min(t))))
                }
            }
            _ => None,
        };
        // the cut's distance from the segment's ends along it, against eps (a distance)
        let len = match *seg {
            Seg2::Line { a, b } => a.distance(b),
            Seg2::Arc { radius, sweep, .. } => radius * sweep.abs(),
            _ => 0.0,
        };
        match hit {
            Some(t) if t * len <= eps => {
                return (!out.is_empty()).then_some(out);
            }
            Some(t) if (1.0 - t) * len > eps => {
                out.push(part(seg, t));
                return Some(out);
            }
            Some(_) => {
                out.push(*seg);
                return Some(out);
            }
            None => out.push(*seg),
        }
    }
    None
}

/// The first fraction `t` of a line or arc.
fn part(seg: &Seg2, t: f64) -> Seg2 {
    match *seg {
        Seg2::Line { a, b } => Seg2::Line {
            a,
            b: a + (b - a) * t,
        },
        Seg2::Arc {
            centre,
            radius,
            start,
            sweep,
        } => Seg2::Arc {
            centre,
            radius,
            start,
            sweep: sweep * t,
        },
        other => other,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Review on #23749: a crest 0.001 over a chord 2000 long (its arc's radius about 5e8), the
    /// right toe 0.001 lower, blends running 0.1 out. Taken about the arc's centre the blends'
    /// radii are lost to cancellation (one came out 113792 against 44448); taken about its top
    /// they keep it. The exact radii from a 60-digit evaluation of the same construction:
    /// 44448.3950179544266 (left) and 48004.6079815838692 (right). (The built face is not
    /// asked through [`fill`]: a section whose blends leave their sides by 1e-7 under arcs of
    /// 5e8 is within the certified region check's zone at any resolution.)
    #[test]
    fn a_two_level_blend_keeps_its_radius_under_a_large_crest_arc() {
        let (p, q) = (Point2::new(-1000.0, 0.0), Point2::new(1000.0, -0.001));
        let up = Vec2::new(0.0, 1.0);
        let along = Vec2::new(up.y, -up.x);
        let face = close_beside(
            p,
            q,
            Contour::ConvexBlended {
                height: 0.001,
                overlap: 0.1,
            },
            Some(along),
        )
        .unwrap();
        let radii: Vec<f64> = face
            .iter()
            .filter_map(|s| match *s {
                Seg2::Arc { radius, .. } => Some(radius),
                _ => None,
            })
            .collect();
        assert_eq!(radii.len(), 3, "{radii:?}");
        for (got, want) in [
            (radii[0], 44_448.395_017_954_43),
            (radii[2], 48_004.607_981_583_87),
        ] {
            assert!((got - want).abs() <= 1e-9 * want, "{got} != {want}");
        }
    }
}
