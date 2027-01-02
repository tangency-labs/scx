// Written for solidcorex. Apache-2.0.
//! `frames` (research 75 `MK7a`): where along a path, and turned how, a section is carried, in
//! closed form on lines, circular arcs and helices, with the least rotation at corners.
//!
//! **A station** is a point of the path, its unit tangent and a [`Rotation`]: the rotation
//! that takes any frame at the path's start to the path's rotation-minimising frame (parallel
//! transport) at the station. It never turns about the tangent, and it does not depend on the
//! frame the start was given, so a section drawn at the start is placed at the station by
//! `at + R (q - start)`.
//!
//! The rotation on each piece:
//! - a **line**: the identity;
//! - a **circular arc** about the unit axis `n`: the rotation about `n` by the angle run;
//! - a **helix** of radius `a` and rise `b` per radian about `n`: the screw's rotation about
//!   `n` by the angle run `phi`, then about the new tangent by `psi = -b phi / sqrt(a^2 +
//!   b^2)` (the rotation-minimising normal `U = cos psi N + sin psi B` keeps `U'` along the
//!   tangent where `psi' = -tau`; Wang, Juettler, Zheng and Liu, ACM TOG 27, 2008; Guggenheimer,
//!   CAGD 6, 1989);
//! - a **corner**, tangents `t0` to `t1`: the least rotation taking one to the other, about
//!   `t0 x t1` by the angle between them. Two tangents within [`G1_TANGENTS`] are one, with
//!   no corner. A station asked as [`Stop::Corner`] is the corner's mitre plane: the rotation
//!   by half the angle, the tangent the bisector.
//!
//! Every rotation is Rodrigues' formula on [`scx_num::fmath`] (deterministic across
//! platforms), so a station's columns are orthonormal to `O(k eps)` for `k` composed turns.
//!
//! **What is not here.** Twist, end scale, orientation laws and rails are the sweep's
//! (`MK7b`); the mitre's stretch `1 / cos(angle / 2)` is [`Corner::stretch`], applied by
//! whoever mitres. A piece that is not a line, arc or helix is not a [`Piece`]: a spline path
//! needs a certified enclosure of its frame (step 5).
//!
//! Errors are a [`FrameError`], typed; `scx-make`'s sweep wraps it in its own error.
//!
//! Built in `scx-make` (`MK7a`) and moved down here for the procedural path sweep
//! ([`crate::Motion::Path`], research 77 `PK3b`): one G1 rule and one set of closed forms for
//! the B-rep sweep and the procedural surface. `scx-make` re-exports it.

mod curve;
#[cfg(test)]
mod tests;

pub use curve::{
    CurveFrameError, CurveFrames, CurveStation, FrameRate, Neighbours, NormalSource, SweepMotion,
    cross_tangent, curve_frames, frame_rate, spread_closing,
};

use core::fmt;

use scx_num::eft::{two_prod, two_sum};
use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

/// Two unit tangents closer than this are one: the procedural sweep's G1 rule.
pub const G1_TANGENTS: f64 = 1e-8;
/// Most pieces of a [`Path`].
pub const MAX_PIECES: usize = 1000;
/// Most turns of one arc or helix piece.
pub const MAX_TURNS: f64 = 1000.0;

/// A rotation, by its columns (the images of the axes).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rotation(pub [Vec3; 3]);

impl Rotation {
    /// The identity.
    pub const IDENTITY: Self = Self([Vec3::X, Vec3::Y, Vec3::Z]);

    /// The rotation about the unit `axis` by `angle` radians, right-handed.
    #[must_use]
    pub fn about(axis: UnitVec3, angle: f64) -> Self {
        let (s, c) = fmath::sin_cos(angle);
        let n = axis.as_vec();
        let turn = |v: Vec3| v * c + n.cross(v) * s + n * (n.dot(v) * (1.0 - c));
        Self([turn(Vec3::X), turn(Vec3::Y), turn(Vec3::Z)])
    }

    /// `R v`.
    #[must_use]
    pub fn apply(&self, v: Vec3) -> Vec3 {
        let [a, b, c] = self.0;
        a * v.x + b * v.y + c * v.z
    }

    /// This rotation after `first`.
    #[must_use]
    pub fn after(&self, first: &Self) -> Self {
        Self(first.0.map(|col| self.apply(col)))
    }

    /// The angle of the turn from this rotation to `other` (radians, 0 to pi).
    #[must_use]
    pub fn angle_to(&self, other: &Self) -> f64 {
        // over the three columns `|R - I|^2 = 8 sin^2(angle / 2)`
        let square: f64 = (self.0.iter().zip(&other.0))
            .map(|(a, b)| (*a - *b).length_squared())
            .sum();
        let half = (square / 8.0).sqrt().min(1.0);
        2.0 * fmath::atan2(half, (1.0 - half * half).sqrt())
    }

    /// The inverse: the transpose.
    #[must_use]
    pub fn inverse(&self) -> Self {
        let [a, b, c] = self.0;
        Self([
            Vec3::new(a.x, b.x, c.x),
            Vec3::new(a.y, b.y, c.y),
            Vec3::new(a.z, b.z, c.z),
        ])
    }

    /// The largest of `| |c_i|^2 - 1 |` and `|c_i . c_j|` over the columns: how far from
    /// orthonormal.
    #[must_use]
    pub fn defect(&self) -> f64 {
        let [a, b, c] = self.0;
        [
            (a.dot(a) - 1.0).abs(),
            (b.dot(b) - 1.0).abs(),
            (c.dot(c) - 1.0).abs(),
            a.dot(b).abs(),
            b.dot(c).abs(),
            a.dot(c).abs(),
        ]
        .into_iter()
        .fold(0.0, f64::max)
    }
}

/// One piece of a path.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Piece {
    /// From `from` to `to`.
    Line {
        /// Its start.
        from: Point3,
        /// Its end.
        to: Point3,
    },
    /// From `start`, `angle` radians (positive) right-handed about `axis` through `centre`.
    Arc {
        /// A point of the axis.
        centre: Point3,
        /// The axis.
        axis: UnitVec3,
        /// Its start, off the axis.
        start: Point3,
        /// The angle run (radians, positive).
        angle: f64,
    },
    /// As an arc, rising `rise` along the axis per radian (negative: falling).
    Helix {
        /// A point of the axis.
        centre: Point3,
        /// The axis.
        axis: UnitVec3,
        /// Its start, off the axis.
        start: Point3,
        /// The angle run (radians, positive).
        angle: f64,
        /// The rise per radian.
        rise: f64,
    },
}

/// The vector to `start` from the axis through `centre` along `axis`, square to it: `((axis x d) x
/// axis) / |axis|^2`, `d` the start from the centre.
///
/// The centre may lie anywhere on the axis: `d` and the products that cancel in `axis x d` keep the
/// digits they drop, so a centre 1e12 out costs none. The axis need not be a unit vector, and is
/// best given as it is known: a unit vector's own rounding turns it by about 1e-16, which moves
/// the axis by 1e-4 at the start of a centre 1e12 out.
///
/// About a coordinate axis, however long, it is the start's own differences from the centre, exact but
/// for the rounding of each.
///
/// An axis with no length gives a vector that is not finite.
#[must_use]
pub fn radial_from_axis(centre: Point3, axis: Vec3, start: Point3) -> Vec3 {
    // By a power of two, which is exact: the squares below then stay in range.
    let largest = axis.x.abs().max(axis.y.abs()).max(axis.z.abs());
    let exponent = (largest.to_bits() >> 52) & 0x7ff;
    let n = axis * f64::from_bits(2046_u64.saturating_sub(exponent).max(1) << 52);
    // A coordinate axis is its unit vector, exactly, so its length rounds nothing.
    let n = match [n.x, n.y, n.z].map(|c| c != 0.0) {
        [true, false, false] => Vec3::X * n.x.signum(),
        [false, true, false] => Vec3::Y * n.y.signum(),
        [false, false, true] => Vec3::Z * n.z.signum(),
        _ => n,
    };
    let x = two_sum(start.x, -centre.x);
    let y = two_sum(start.y, -centre.y);
    let z = two_sum(start.z, -centre.z);
    // `a b - c d`
    let minor = |a: f64, b: (f64, f64), c: f64, d: (f64, f64)| {
        let ((p, p_low), (q, q_low)) = (two_prod(a, b.0), two_prod(c, d.0));
        let (sum, low) = two_sum(p, -q);
        sum + (low + (p_low - q_low) + (a * b.1 - c * d.1))
    };
    let around = Vec3::new(
        minor(n.y, z, n.z, y),
        minor(n.z, x, n.x, z),
        minor(n.x, y, n.y, x),
    );
    around.cross(n) * (1.0 / n.dot(n))
}

/// The screw a curved piece is: foot of the start on the axis, axis, radius vector at the
/// start, angle and rise.
pub(crate) struct Screw {
    pub(crate) foot: Point3,
    pub(crate) axis: UnitVec3,
    pub(crate) radial: Vec3,
    pub(crate) angle: f64,
    pub(crate) rise: f64,
}

impl Piece {
    pub(crate) fn screw(&self) -> Option<Screw> {
        let (centre, axis, start, angle, rise) = match *self {
            Self::Line { .. } => return None,
            Self::Arc {
                centre,
                axis,
                start,
                angle,
            } => (centre, axis, start, angle, 0.0),
            Self::Helix {
                centre,
                axis,
                start,
                angle,
                rise,
            } => (centre, axis, start, angle, rise),
        };
        let radial = radial_from_axis(centre, axis.as_vec(), start);
        Some(Screw {
            foot: start - radial,
            axis,
            radial,
            angle,
            rise,
        })
    }

    fn check(&self, tiny: f64) -> Result<(), FrameError> {
        match *self {
            Self::Line { from, to } => {
                if !(from.is_finite() && to.is_finite() && from.distance(to) > tiny) {
                    return Err(FrameError::Piece(PieceFault::Line));
                }
            }
            Self::Arc { angle, .. } | Self::Helix { angle, .. } => {
                if !(angle > 0.0 && angle / core::f64::consts::TAU <= MAX_TURNS) {
                    return Err(FrameError::Piece(PieceFault::Angle));
                }
                let finite = match *self {
                    Self::Arc { centre, start, .. } => centre.is_finite() && start.is_finite(),
                    Self::Helix {
                        centre,
                        start,
                        rise,
                        ..
                    } => centre.is_finite() && start.is_finite() && rise.is_finite(),
                    Self::Line { .. } => true,
                };
                let size = self.screw().map_or(0.0, |s| s.radial.length());
                if !(finite && size > tiny && size.is_finite()) {
                    return Err(FrameError::Piece(PieceFault::Radius));
                }
            }
        }
        Ok(())
    }

    /// The piece's arc length (mm).
    #[must_use]
    pub fn length(&self) -> f64 {
        match self.screw() {
            None => match *self {
                Self::Line { from, to } => from.distance(to),
                _ => 0.0,
            },
            Some(s) => s.angle * fmath::hypot(s.radial.length(), s.rise),
        }
    }

    /// Point, unit tangent and the transport from the piece's start at the fraction `f` of
    /// its length (of its angle, for a curved piece: the same).
    pub(crate) fn at(&self, f: f64) -> Option<(Point3, UnitVec3, Rotation)> {
        let Some(s) = self.screw() else {
            let Self::Line { from, to } = *self else {
                return None;
            };
            return Some((
                from + (to - from) * f,
                (to - from).normalized()?,
                Rotation::IDENTITY,
            ));
        };
        let phi = s.angle * f;
        let screw = Rotation::about(s.axis, phi);
        let r = screw.apply(s.radial);
        let p = s.foot + r + s.axis.as_vec() * (s.rise * phi);
        let t = (s.axis.as_vec().cross(r) + s.axis.as_vec() * s.rise).normalized()?;
        let a = s.radial.length();
        let m = if s.rise == 0.0 {
            screw
        } else {
            Rotation::about(t, -s.rise * phi / fmath::hypot(a, s.rise)).after(&screw)
        };
        Some((p, t, m))
    }

    /// Where the piece starts, as it is stated.
    #[must_use]
    pub const fn start(&self) -> Point3 {
        match *self {
            Self::Line { from, .. } => from,
            Self::Arc { start, .. } | Self::Helix { start, .. } => start,
        }
    }

    /// Where the piece ends: a line's end as it is stated, a curved piece's start turned about its
    /// centre and risen along its axis. [`frames`] places a station there by the start's foot on
    /// the axis instead, so the two may differ by rounding.
    #[must_use]
    pub fn end(&self) -> Point3 {
        let (centre, axis, start, angle, rise) = match *self {
            Self::Line { to, .. } => return to,
            Self::Arc {
                centre,
                axis,
                start,
                angle,
            } => (centre, axis, start, angle, Vec3::ZERO),
            Self::Helix {
                centre,
                axis,
                start,
                angle,
                rise,
            } => (centre, axis, start, angle, axis.as_vec() * (rise * angle)),
        };
        centre + Rotation::about(axis, angle).apply(start - centre) + rise
    }

    /// The unit tangents at the piece's start and end; `None` for a piece with no length
    /// or radius.
    #[must_use]
    pub fn tangents(&self) -> Option<(UnitVec3, UnitVec3)> {
        self.ends().map(|(_, t0, _, t1)| (t0, t1))
    }

    fn ends(&self) -> Option<(Point3, UnitVec3, Point3, UnitVec3)> {
        let (p0, t0, _) = self.at(0.0)?;
        let (p1, t1, _) = self.at(1.0)?;
        Some((p0, t0, p1, t1))
    }
}

/// A corner between two pieces: where the tangent jumps.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Corner {
    /// The joint.
    pub at: Point3,
    /// The arriving unit tangent.
    pub from: UnitVec3,
    /// The leaving unit tangent.
    pub to: UnitVec3,
    /// The angle between them, in `(0, pi)`.
    pub angle: f64,
    /// The mitre's stretch `1 / cos(angle / 2)` along `to - from`.
    pub stretch: f64,
    /// The fraction of the path's length at which the corner is.
    pub fraction: f64,
}

/// A path measured: each piece with its start, length and the corner before it.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Measured {
    pub(crate) piece: Piece,
    pub(crate) start: f64,
    pub(crate) length: f64,
    pub(crate) corner: Option<Corner>,
    /// The rotation across the corner before the piece (identity without one).
    pub(crate) turn: Rotation,
    half: Rotation,
}

/// A path: validated pieces end to end, each starting where the last ended.
#[derive(Debug, Clone, PartialEq)]
pub struct Path {
    pub(crate) pieces: Vec<Measured>,
    total: f64,
    /// The most `|t1 - t0|` of two unit tangents read as one at a joint: [`G1_TANGENTS`],
    /// or more for a path built [`Path::reaching`].
    smooth: f64,
}

impl Path {
    /// The path of `pieces`, each starting where the last ends (within the resolution's
    /// zone).
    ///
    /// # Errors
    ///
    /// [`FrameError::Pieces`] for none or more than [`MAX_PIECES`]; [`FrameError::Piece`] for
    /// a piece that is not finite or has no length, radius or positive angle;
    /// [`FrameError::Gap`] for pieces that do not meet; [`FrameError::DoublesBack`] for a
    /// corner that turns the tangent a half turn.
    pub fn new(pieces: &[Piece], res: Resolution) -> Result<Self, FrameError> {
        Self::build(pieces, res, G1_TANGENTS)
    }

    /// The path of `pieces` as [`Path::new`], for a section that reaches at most `reach`
    /// from the path: a joint is smooth, with no corner, where the section turned across it
    /// moves by at most the resolution's zone, `reach |t1 - t0| <= zone` (a point `r` from the
    /// path turned by the angle between unit tangents `t0`, `t1` moves `r |t1 - t0|`), or
    /// within [`G1_TANGENTS`]. The section either side of such a joint is the same within the
    /// zone. The pin reads such joints smooth (its `meet` tolerance on the sweep); here the
    /// bound is the resolution's, so a profile that reaches farther sees more corners. A
    /// `reach` that is not positive and finite is [`Path::new`].
    ///
    /// # Errors
    ///
    /// Those of [`Path::new`].
    pub fn reaching(pieces: &[Piece], res: Resolution, reach: f64) -> Result<Self, FrameError> {
        Self::build(pieces, res, smooth_within(reach, res))
    }

    /// The path of `pieces` under this path's G1 rule (that of [`Path::new`] or of
    /// [`Path::reaching`]).
    ///
    /// # Errors
    ///
    /// Those of [`Path::new`].
    pub fn alike(&self, pieces: &[Piece], res: Resolution) -> Result<Self, FrameError> {
        Self::build(pieces, res, self.smooth)
    }

    /// The path of `pieces` under the G1 rule `smooth` (the most `|t1 - t0|` of two unit
    /// tangents read as one at a joint, [`Path::smooth`]): a path stated as a record holds
    /// it, rebuilt to the bit.
    ///
    /// # Errors
    ///
    /// Those of [`Path::new`].
    pub fn with_smooth(pieces: &[Piece], res: Resolution, smooth: f64) -> Result<Self, FrameError> {
        Self::build(pieces, res, smooth)
    }

    /// The path's G1 rule: the most `|t1 - t0|` of two unit tangents read as one at a joint
    /// ([`G1_TANGENTS`], or more for a path built [`Path::reaching`]).
    #[must_use]
    pub const fn smooth(&self) -> f64 {
        self.smooth
    }

    fn build(pieces: &[Piece], res: Resolution, smooth: f64) -> Result<Self, FrameError> {
        if pieces.is_empty() || pieces.len() > MAX_PIECES {
            return Err(FrameError::Pieces(pieces.len()));
        }
        let zone = res.zone().mm();
        let mut out: Vec<Measured> = Vec::with_capacity(pieces.len());
        let mut run = 0.0;
        let mut last: Option<(Point3, UnitVec3)> = None;
        for (index, piece) in pieces.iter().enumerate() {
            piece.check(zone)?;
            let ends = piece.ends().ok_or(FrameError::Piece(PieceFault::Radius))?;
            let (p0, t0, p1, t1) = ends;
            let (corner, turn, half) = match last {
                None => (None, Rotation::IDENTITY, Rotation::IDENTITY),
                Some((end, t_end)) => {
                    let gap = end.distance(p0);
                    if gap > zone {
                        return Err(FrameError::Gap { index, gap });
                    }
                    meet(t_end, t0, p0, index, smooth)?
                }
            };
            let length = piece.length();
            out.push(Measured {
                piece: *piece,
                start: run,
                length,
                corner,
                turn,
                half,
            });
            run += length;
            last = Some((p1, t1));
        }
        if !(run > 0.0 && run.is_finite()) {
            return Err(FrameError::Piece(PieceFault::Line));
        }
        for m in &mut out {
            if let Some(c) = &mut m.corner {
                c.fraction = m.start / run;
            }
        }
        Ok(Self {
            pieces: out,
            total: run,
            smooth,
        })
    }

    /// The path's arc length (mm).
    #[must_use]
    pub const fn length(&self) -> f64 {
        self.total
    }

    /// The corners, in order: corner `j` is [`Stop::Corner`]`(j)`.
    pub fn corners(&self) -> impl Iterator<Item = &Corner> {
        self.pieces.iter().filter_map(|m| m.corner.as_ref())
    }

    /// Whether the path ends where it starts (within the resolution's zone).
    #[must_use]
    pub fn is_closed(&self, res: Resolution) -> bool {
        let ends = self
            .pieces
            .first()
            .zip(self.pieces.last())
            .and_then(|(a, b)| Some((a.piece.at(0.0)?.0, b.piece.at(1.0)?.0)));
        ends.is_some_and(|(a, b)| a.distance(b) <= res.zone().mm())
    }

    /// The angle the unit tangent turns through along the pieces, corners not included
    /// (radians): an arc's angle, a helix's `angle a / sqrt(a^2 + b^2)`, a line's 0.
    #[must_use]
    pub fn tangent_turn(&self) -> f64 {
        self.tangent_turn_to(1.0)
    }

    /// The angle the unit tangent turns through over the first `f` of the length, as
    /// [`Path::tangent_turn`]: it turns evenly along each piece.
    #[must_use]
    pub fn tangent_turn_to(&self, f: f64) -> f64 {
        self.pieces
            .iter()
            .filter_map(|m| Some((m, m.piece.screw()?)))
            .map(|(m, s)| {
                let a = s.radial.length();
                let share = if f < 1.0 {
                    ((f * self.total - m.start) / m.piece.length()).clamp(0.0, 1.0)
                } else {
                    1.0
                };
                share * (s.angle * a / fmath::hypot(a, s.rise))
            })
            .sum()
    }

    fn fraction_of_start(&self, i: usize) -> Option<f64> {
        self.pieces.get(i).map(|m| m.start / self.total)
    }

    /// The fractions of the path's arc length at which it meets the plane through `origin`
    /// square to `normal`, in order along the path (the pin's `Path::plane_crossings`,
    /// solidcore-sweep `stations.rs`, #24503). In closed form on every piece: a line meets the
    /// plane where its signed distance from it, linear along the line, is 0; an arc where
    /// `A cos phi + B sin phi + C` is 0, at `phi = atan2(B, A) +- acos(-C / hypot(A, B))`, with
    /// `A`, `B` the normal's parts along the arc's radius at its start and a quarter turn on,
    /// and `C` the signed distance of its centre. A point within the resolution's zone of the
    /// plane is on it (the rule by which the pieces meet), so a piece's end on the plane is
    /// counted once where two pieces meet there, a root within the zone of an end is that end,
    /// and an arc that only touches the plane meets it once.
    ///
    /// # Errors
    ///
    /// [`FrameError::Normal`] for a normal of no length or not finite;
    /// [`FrameError::InPlane`] for a piece lying in the plane;
    /// [`FrameError::HelixCrossing`] for a helix piece.
    pub fn plane_crossings(
        &self,
        origin: Point3,
        normal: Vec3,
        res: Resolution,
    ) -> Result<Vec<f64>, FrameError> {
        let n = normal.normalized().ok_or(FrameError::Normal)?;
        let n = n.as_vec();
        let zone = res.zone().mm();
        let on = |p: Point3| (p - origin).dot(n).abs() <= zone;
        let mut out: Vec<f64> = Vec::new();
        // whether the piece before ended on the plane: the next one starts at that point
        let mut joint_on = false;
        for (index, m) in self.pieces.iter().enumerate() {
            let (p0, _, p1, _) = m
                .piece
                .ends()
                .ok_or(FrameError::Piece(PieceFault::Radius))?;
            let (on0, on1) = (on(p0), on(p1));
            let mut local: Vec<f64> = Vec::new();
            match m.piece {
                Piece::Line { from, to } => {
                    if on0 && on1 {
                        return Err(FrameError::InPlane { index });
                    }
                    let (d0, d1) = ((from - origin).dot(n), (to - origin).dot(n));
                    if !on0 && !on1 && (d0 < 0.0) != (d1 < 0.0) {
                        local.push(d0 / (d0 - d1));
                    }
                }
                Piece::Arc { .. } => {
                    let Some(s) = m.piece.screw() else {
                        return Err(FrameError::Piece(PieceFault::Radius));
                    };
                    let axis = s.axis.as_vec();
                    let (a, b) = (n.dot(s.radial), n.dot(axis.cross(s.radial)));
                    let c = (s.foot - origin).dot(n);
                    let reach = fmath::hypot(a, b);
                    let radius = s.radial.length();
                    // `a`, `b` carry the radius. The arc's plane is parallel to the plane
                    // where they vanish: every point is `c` from it.
                    if reach <= zone {
                        if on0 {
                            return Err(FrameError::InPlane { index });
                        }
                    } else if c.abs() <= reach {
                        let middle = fmath::atan2(b, a);
                        let half = fmath::acos((-c / reach).clamp(-1.0, 1.0));
                        // only touching (within the zone): the two roots are one, on the
                        // plane's side of the centre
                        let bases = if reach - c.abs() <= zone {
                            let side = if c <= 0.0 { 0.0 } else { core::f64::consts::PI };
                            vec![middle + side]
                        } else {
                            vec![middle - half, middle + half]
                        };
                        let near = zone / radius;
                        for base in bases {
                            let mut phi = base.rem_euclid(core::f64::consts::TAU);
                            while phi < s.angle {
                                let at_start = on0 && phi <= near;
                                let at_end = on1 && s.angle - phi <= near;
                                if phi > 0.0 && !at_start && !at_end {
                                    local.push(phi / s.angle);
                                }
                                phi += core::f64::consts::TAU;
                            }
                        }
                    }
                }
                Piece::Helix { .. } => return Err(FrameError::HelixCrossing { index }),
            }
            local.sort_by(f64::total_cmp);
            if on0 && !joint_on {
                out.push(m.start / self.total);
            }
            out.extend(local.iter().map(|f| (m.start + f * m.length) / self.total));
            if on1 {
                out.push((m.start + m.length) / self.total);
            }
            joint_on = on1;
        }
        Ok(out)
    }

    /// Each piece with the fraction of the path's length at which it starts and the corner
    /// before it (none for the first): what a sweep builds its walls from.
    pub fn joints(&self) -> impl Iterator<Item = (&Piece, f64, Option<&Corner>)> + '_ {
        self.pieces
            .iter()
            .map(|m| (&m.piece, m.start / self.total, m.corner.as_ref()))
    }
}

/// The most `|t1 - t0|` of two unit tangents at which a joint is smooth for a section
/// reaching at most `reach` from the path: `zone / reach`, where the section turned across
/// the joint moves by at most the resolution's zone, and never less than [`G1_TANGENTS`]
/// ([`G1_TANGENTS`] alone for a `reach` that is not positive and finite). The rule of
/// [`Path::reaching`]; [`is_smooth_joint`] applies it.
#[must_use]
pub fn smooth_within(reach: f64, res: Resolution) -> f64 {
    if reach > 0.0 && reach.is_finite() {
        G1_TANGENTS.max(res.zone().mm() / reach)
    } else {
        G1_TANGENTS
    }
}

/// `pieces` read as one arc where they are arcs end to end about one axis (the pin's
/// `curve::path::path_as_arc`, which its `ops::sweep::sweep_placed` reads a path with so a
/// sweep along arcs of one circle is its rotational sweep, one wall a profile segment
/// however many arcs the path has): every piece an arc whose axis is the first's (its
/// centre within `gap` of the first's axis line, its own axis along the first's, within
/// `gap` at its rim), consecutive ends within `gap`, every arc's end within `gap` of where
/// the first's start has turned to by then, and the total turn at most a whole turn (to a
/// relative `1e-12`, the pin's). Then the arc from the first's start about the first's
/// centre and axis through the summed turn; `None` for any other path, a helix included.
#[must_use]
pub fn one_turn(pieces: &[Piece], gap: f64) -> Option<Piece> {
    let &Piece::Arc {
        centre,
        axis,
        start,
        ..
    } = pieces.first()?
    else {
        return None;
    };
    let kv = axis.as_vec();
    let (mut t, mut prev) = (0.0_f64, None::<Point3>);
    for p in pieces {
        let &Piece::Arc {
            centre: c,
            axis: ki,
            start: a,
            angle,
        } = p
        else {
            return None;
        };
        let ki = ki.as_vec();
        let rim = (a - c).length();
        let coaxial = off_axis(c, centre, kv) <= gap && ki.cross(kv).length() * rim <= gap;
        let meets = prev.is_none_or(|q| (a - q).length() <= gap);
        t += angle.abs();
        let end = turned(a, c, ki, angle);
        if !(coaxial
            && ki.dot(kv) > 0.0
            && meets
            && (turned(start, centre, kv, t) - end).length() <= gap)
        {
            return None;
        }
        prev = Some(end);
    }
    (t > 0.0 && t <= core::f64::consts::TAU * (1.0 + 1e-12)).then_some(Piece::Arc {
        centre,
        axis,
        start,
        angle: t,
    })
}

/// The distance of `p` from the line through `a` along the unit `u`.
fn off_axis(p: Point3, a: Point3, u: Vec3) -> f64 {
    (p - a).cross(u).length()
}

/// `p` turned `angle` right-handed about the unit `k` through `centre`.
fn turned(p: Point3, centre: Point3, k: Vec3, angle: f64) -> Point3 {
    let x = p - centre;
    let (s, c) = fmath::sin_cos(angle);
    centre + (x * c + k.cross(x) * s + k * (k.dot(x) * (1.0 - c)))
}

/// Whether a joint from the unit tangent `t0` to `t1` is smooth, with no corner, for a
/// section reaching at most `reach` from the path: `|t1 - t0| <=`
/// [`smooth_within`]`(reach, res)`. The one smooth-or-corner decision of the sweeps that
/// read the path for their profile ([`Path::reaching`]).
#[must_use]
pub fn is_smooth_joint(t0: UnitVec3, t1: UnitVec3, reach: f64, res: Resolution) -> bool {
    (t1.as_vec() - t0.as_vec()).length() <= smooth_within(reach, res)
}

/// The corner (if any) where a piece leaving along `t1` follows one arriving along `t0`:
/// none where `|t1 - t0| <= smooth`.
fn meet(
    t0: UnitVec3,
    t1: UnitVec3,
    at: Point3,
    index: usize,
    smooth: f64,
) -> Result<(Option<Corner>, Rotation, Rotation), FrameError> {
    if (t1.as_vec() - t0.as_vec()).length() <= smooth {
        return Ok((None, Rotation::IDENTITY, Rotation::IDENTITY));
    }
    let (corner, whole, half) = corner_turn(t0, t1, at, index)?;
    Ok((Some(corner), whole, half))
}

/// The corner at `at` where a piece leaving along `t1` follows one arriving along `t0`
/// (`index` the leaving piece's, for the error), at fraction 0, with the rotations that turn
/// `t0` onto `t1` and onto their bisector (about `t0 x t1`): the mitre of a path's corner,
/// for a caller that reads its own corners (a free-form path).
///
/// # Errors
///
/// [`FrameError::DoublesBack`] where the tangents leave no axis between them: equal ones, or
/// a half turn.
pub fn corner_turn(
    t0: UnitVec3,
    t1: UnitVec3,
    at: Point3,
    index: usize,
) -> Result<(Corner, Rotation, Rotation), FrameError> {
    let cross = t0.cross(*t1);
    // past G1 the axis t0 x t1 vanishes only where the path doubles back
    let axis = cross
        .normalized()
        .ok_or(FrameError::DoublesBack { index })?;
    let angle = fmath::atan2(cross.length(), t0.dot(*t1));
    let half = 0.5 * angle;
    let corner = Corner {
        at,
        from: t0,
        to: t1,
        angle,
        stretch: 1.0 / fmath::cos(half),
        fraction: 0.0,
    };
    Ok((
        corner,
        Rotation::about(axis, angle),
        Rotation::about(axis, half),
    ))
}

/// Where a station is asked.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Stop {
    /// At this fraction of the path's arc length, in `[0, 1]`. A corner's own fraction is
    /// the leaving piece's start, never its mitre.
    At(f64),
    /// At the mitre of the path's corner `j`.
    Corner(usize),
}

impl fmt::Display for Stop {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::At(u) => write!(f, "the fraction {u} of the path"),
            Self::Corner(j) => write!(f, "the mitre of corner {j}"),
        }
    }
}

/// A station: a point of the path, its tangent and the rotation of the frame from the
/// path's start.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Station {
    /// The point.
    pub at: Point3,
    /// The unit tangent (at a [`Stop::Corner`], the bisector of the two).
    pub tangent: UnitVec3,
    /// The rotation-minimising frame's rotation from the path's start.
    pub turn: Rotation,
}

/// The stations of `path` at `stops`, in order.
///
/// # Errors
///
/// [`FrameError::Fraction`] for a fraction outside `[0, 1]` or not a number;
/// [`FrameError::NoCorner`] for a corner the path does not have.
pub fn frames(path: &Path, stops: &[Stop]) -> Result<Vec<Station>, FrameError> {
    // perf: stops that ascend are read in one walk along the path, not one each from its start
    let mut walked = (0, Rotation::IDENTITY);
    stops
        .iter()
        .map(|&s| locate(path, s, &mut walked))
        .collect()
}

/// The station of `path` at `stop`. `walked` is a piece the walk along the path has come to and
/// the transport there: a stop on it or past it is walked to from there, any other from the
/// path's start, and either way by the same rotations in the same order.
fn locate(path: &Path, stop: Stop, walked: &mut (usize, Rotation)) -> Result<Station, FrameError> {
    let (u, corner) = match stop {
        Stop::At(u) if (0.0..=1.0).contains(&u) => (u, None),
        Stop::At(u) => return Err(FrameError::Fraction(u)),
        Stop::Corner(j) => {
            let i = path
                .pieces
                .iter()
                .enumerate()
                .filter(|(_, m)| m.corner.is_some())
                .nth(j)
                .map(|(i, _)| i)
                .ok_or(FrameError::NoCorner(j))?;
            // piece `i` is where the walk stops: it starts at or before this fraction
            (path.fraction_of_start(i).unwrap_or(0.0), Some(i))
        }
    };
    let ahead = match corner {
        Some(i) => walked.0 <= i,
        None => path.fraction_of_start(walked.0).is_some_and(|at| at <= u),
    };
    let (first, mut transport) = if ahead {
        *walked
    } else {
        (0, Rotation::IDENTITY)
    };
    let count = path.pieces.len();
    for (i, m) in path.pieces.iter().enumerate().skip(first) {
        *walked = (i, transport);
        let before = m.turn.after(&transport);
        if corner == Some(i) {
            let (p, t1, _) = m.piece.at(0.0).ok_or(FrameError::NoCorner(i))?;
            let t0 = m.corner.map_or(t1, |c| c.from);
            let bisector = (t0.as_vec() + t1.as_vec())
                .normalized()
                .ok_or(FrameError::NoCorner(i))?;
            return Ok(Station {
                at: p,
                tangent: bisector,
                turn: m.half.after(&transport),
            });
        }
        let on = i + 1 == count || path.fraction_of_start(i + 1).is_some_and(|next| u < next);
        if on {
            let f = if m.length > 0.0 {
                ((u * path.total - m.start) / m.length).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let (at, tangent, local) = m.piece.at(f).ok_or(FrameError::NoCorner(i))?;
            return Ok(Station {
                at,
                tangent,
                turn: local.after(&before),
            });
        }
        let (_, _, whole) = m.piece.at(1.0).ok_or(FrameError::NoCorner(i))?;
        transport = whole.after(&before);
    }
    Err(FrameError::Pieces(0))
}

/// What is wrong with one piece.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum PieceFault {
    /// A line not finite, or not longer than the resolution.
    Line,
    /// An angle not positive, or past [`MAX_TURNS`] turns.
    Angle,
    /// A curved piece not finite, or starting on its axis (within the resolution).
    Radius,
}

impl fmt::Display for PieceFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Line => "a line is not finite or not longer than the resolution",
            Self::Angle => "an angle is not positive or turns too far",
            Self::Radius => "a curved piece is not finite or starts on its axis",
        })
    }
}

/// Why no frames were made.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FrameError {
    /// The path has this many pieces: none, or more than [`MAX_PIECES`].
    Pieces(usize),
    /// A piece is not valid.
    Piece(PieceFault),
    /// Piece `index` starts `gap` mm from where the last ended.
    Gap {
        /// The piece.
        index: usize,
        /// The distance (mm).
        gap: f64,
    },
    /// The path turns back on itself at the start of piece `index`.
    DoublesBack {
        /// The piece after the corner.
        index: usize,
    },
    /// A fraction outside `[0, 1]` or not a number.
    Fraction(f64),
    /// A corner the path does not have.
    NoCorner(usize),
    /// A plane's normal of no length, or not finite.
    Normal,
    /// Piece `index` lies in the plane it was to cross.
    InPlane {
        /// The piece.
        index: usize,
    },
    /// Piece `index` is a helix, whose crossings with a plane have no closed form.
    HelixCrossing {
        /// The piece.
        index: usize,
    },
}

impl FrameError {
    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Pieces(_) => "pieces",
            Self::Piece(_) => "piece",
            Self::Gap { .. } => "gap",
            Self::DoublesBack { .. } => "doubles_back",
            Self::Fraction(_) => "fraction",
            Self::NoCorner(_) => "no_corner",
            Self::Normal => "plane_normal",
            Self::InPlane { .. } => "piece_in_plane",
            Self::HelixCrossing { .. } => "helix_crossing",
        }
    }
}

impl fmt::Display for FrameError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Pieces(n) => write!(f, "a path of {n} pieces (1 to {MAX_PIECES} are taken)"),
            Self::Piece(p) => write!(f, "a piece that is not valid: {p}"),
            Self::Gap { index, gap } => {
                write!(f, "piece {index} starts {gap} mm from the end of the last")
            }
            Self::DoublesBack { index } => {
                write!(f, "the path doubles back at the start of piece {index}")
            }
            Self::Fraction(u) => write!(f, "the fraction {u} is outside [0, 1]"),
            Self::NoCorner(j) => write!(f, "the path has no corner {j}"),
            Self::Normal => f.write_str("a plane's normal has no length or is not finite"),
            Self::InPlane { index } => write!(f, "piece {index} lies in the plane"),
            Self::HelixCrossing { index } => write!(
                f,
                "piece {index} is a helix: where it meets a plane is not found"
            ),
        }
    }
}

impl core::error::Error for FrameError {}

/// The double reflection step (Wang, Juettler, Zheng and Liu, ACM TOG 27, 2008): the
/// reference axis `r` at `x` with tangent `t` carried to `x1` with tangent `t1`, reflected in
/// the plane bisecting `x x1` and then in the plane bisecting the reflected tangent and `t1`,
/// taken square to `t1` and made unit. Exact on a circle; fourth order on any smooth curve.
/// `None` when the carried axis has no part square to `t1`.
#[must_use]
pub fn reflect(r: Vec3, x: Point3, t: Vec3, x1: Point3, t1: Vec3) -> Option<Vec3> {
    let v1 = x1 - x;
    let c1 = v1.dot(v1);
    if c1 == 0.0 {
        return Some(r);
    }
    let rl = r - v1 * (2.0 / c1 * v1.dot(r));
    let tl = t - v1 * (2.0 / c1 * v1.dot(t));
    let v2 = t1 - tl;
    let c2 = v2.dot(v2);
    let r1 = if c2 == 0.0 {
        rl
    } else {
        rl - v2 * (2.0 / c2 * v2.dot(rl))
    };
    // back onto the plane square to t1, unit
    let r1 = r1 - t1 * r1.dot(t1);
    r1.normalized().map(UnitVec3::as_vec)
}

/// The rotation taking the frame `(t0, r0, t0 x r0)` onto `(t, r, t x r)`, `r0` and `r` taken
/// square to their tangents; `None` when either lies along its tangent.
#[must_use]
pub fn frame_rotation((t0, r0): (UnitVec3, Vec3), (t, r): (UnitVec3, Vec3)) -> Option<Rotation> {
    let frame = |t: UnitVec3, r: Vec3| -> Option<[Vec3; 3]> {
        let tv = t.as_vec();
        let r = (r - tv * r.dot(tv)).normalized()?.as_vec();
        Some([tv, r, tv.cross(r)])
    };
    let [a0, b0, c0] = frame(t0, r0)?;
    let [a1, b1, c1] = frame(t, r)?;
    // f1 f0^T applied to each axis
    let col = |e: Vec3| a1 * a0.dot(e) + b1 * b0.dot(e) + c1 * c0.dot(e);
    Some(Rotation([col(Vec3::X), col(Vec3::Y), col(Vec3::Z)]))
}
