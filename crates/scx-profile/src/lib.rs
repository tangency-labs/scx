// Written for solidcorex. Apache-2.0.
//! solidcorex layer 0b: loose profile data and loose sketch planes (docs/07 §11, PF1589).
//!
//! What a sketch, a file or a plugin gives as a profile, held as it is: a boundary segment
//! ([`Seg2`]), a closed loop of them ([`Loop2`]), a region (an outer loop and holes,
//! [`Region2`]), and the plane a sketch lies in ([`SketchPlane`]). Making one never fails but
//! for the [`Bezier`] degree check: a NaN radius, a weight of any size or axes that are not
//! square are all kept. The kernel refuses bad values when it uses them, with a typed error:
//! scx-planar's `Segment::from_loose` and `Region::from_loose` build the checked, certified
//! forms, and `scx_algo::geom::datum::plane_from_axes` the checked frame of a plane.
//!
//! These types are plain maths shared by apps and the kernel: they carry no kernel meaning (no
//! resolution, ids or check state), implement `Debug` but not `Display`, and have no serde
//! (docs/07 §11). The crate depends on scx-num only, so a backend that is not scx can build
//! them from scx-num and this crate.
//!
//! | solidcore at the pin (`cad-values`) | here |
//! |---|---|
//! | `Seg2`, `Loop2`, `MAX_BEZIER_DEGREE`, `MAX_BEZIER_CTRL` | [`Seg2`], [`Loop2`], [`MAX_BEZIER_DEGREE`], [`MAX_BEZIER_CTRL`] |
//! | `Seg2::Bezier { n, p }` | [`Seg2::Bezier`] of a [`Bezier`] (degree 1 to 9 checked when made) |
//! | `Region2 { outer, holes }`, `Region2::loops` | [`Region2`], [`Region2::loops`] |
//! | `Plane { origin, x, y }`, `Plane::{XY, XZ, YZ}` | [`SketchPlane`], [`SketchPlane::XY`], [`SketchPlane::XZ`], [`SketchPlane::YZ`] |
//! | `Plane::named` | none: naming planes is the app's |
//! | serde derives | none (docs/07 §11) |
//! | `cad_geom::profile::{bezier, coordinates, Seg2Geom::check, cubic_cleanup_chord}` (SolidCraft 22d4cd3e4c) | [`Seg2::bezier`], [`check_coordinates`], [`Seg2::check`], [`cubic_cleanup_chord`] (PF5068) |

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod check;
mod loose;
mod seg;

pub use check::{MAX_WEIGHT, MIN_POSITIVE, check_coordinates, cubic_cleanup_chord};

pub use loose::{Region2, SketchPlane};
pub use seg::{
    Bezier, H2, Loop2, MAX_BEZIER_CTRL, MAX_BEZIER_DEGREE, MAX_EXTENT_PIECES, MAX_FACETS,
    ProfileError, Seg2, simple_loops, sub_bezier,
};
