// Written for solidcorex. Apache-2.0.
//! [`PathMotion`]: a profile carried along a path of lines, circular arcs and helices in the
//! path's rotation-minimising frame, with a twist and an end scale (research 77 `PK3b`).
//!
//! # The definition
//!
//! With `a` the arc length along the path (`u`, or `-u` once the surface is reversed in `u`),
//! `L` the path's length, `P(a)` its point, `R(a)` the rotation of its rotation-minimising
//! frame from the start ([`crate::frames`]), `t0` the start tangent, `P0` the start point and
//! `C(v)` the profile:
//!
//! `S(u, v) = place(P(a) + R(a) k(a) Rot(t0, twist a / L) (C(v) - P0))`,
//! `k(a) = 1 + (end_scale - 1) a / L`.
//!
//! The profile is drawn where it stands at the path's start and is carried rigidly, turned
//! by the twist about the start tangent and scaled about the path, both in proportion to the
//! arc length (`MK7b`'s law). `place` is the identity until the surface is transformed.
//!
//! `P` and `R` are `MK7a`'s closed forms, written once more over any [`Trig`] scalar: on a
//! line `R` is constant; on an arc or helix about the unit axis `n`, of radius `r` and rise
//! `b` per radian, with `c = sqrt(r^2 + b^2)` and `phi = s / c` at the arc length `s` into
//! the piece, the point is `foot + Rot(n, phi) radial + n b phi` and the frame
//! `Rot(t(phi), -b phi / c) Rot(n, phi)` after the frame at the piece's start. So a point is
//! one profile point, one or two sine-cosine pairs and the twist's, in `f64`; an enclosure
//! over a box is the same code in intervals, cut at the pieces' joints; a jet is the same
//! code in a truncated Taylor series.
//!
//! The pieces of a [`Path`] meet within the resolution, not exactly. The definition closes
//! each joint's gap `g` (the previous piece's end less this piece's start) across the piece,
//! adding `g (1 - s / l)` on a piece of length `l`, so the surface is continuous and every
//! point stays within its own piece's joint gap of the piece. A path with a corner (a
//! tangent jump past [`G1_TANGENTS`](crate::frames::G1_TANGENTS)) is not one smooth surface
//! and is refused ([`ProceduralError::Corner`]); a sweep mitres it into one surface per
//! smooth run (`MK7b`).
//!
//! # The net
//!
//! `FT7`'s certified fit ([`approximate`]) of the definition over its domain, cubic in both
//! directions (of degree 1 across a line's sweep, which is affine in `v`), aimed at the
//! resolution's approximation tolerance, the pieces' joints and the profile's breaks its
//! breaks. Each joint is a kink of the fit: off the path the surface's `u` partial steps
//! there (the frame turns at another rate), so the net is cut there and only continuous
//! across it, each piece fitted on its own (SD141). Its work is bounded by `FT7`'s constant control-point cap, not
//! by a budget: the fit is part of building the value. Where the certificate does not come
//! within the aim (the cap reached, or the aim under the evaluation's rounding) the net is
//! kept with the bound reached, and [`Procedural::proof`](super::Procedural::proof) says
//! [`NetProof::Unproven`](super::NetProof::Unproven).

use core::f64::consts::PI;

use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::math::Affine;
use scx_num::ring::Ring;
use scx_num::trig::Trig;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::base::placed;
use super::{Motion, ProceduralError, Profile, Shape};
use crate::approximate::{BoxJet, Ended, SurfaceAim, SurfaceFn, approximate};
use crate::frames::{Path, Piece, Rotation};

/// How a [`PathMotion`] turns the profile as it follows the path (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Carry {
    /// By the path's rotation-minimising frame, the twist about the start tangent.
    Minimising,
    /// Not at all: the profile only moves, its twist about `normal`, the unit normal of the
    /// plane it is drawn in (either way round).
    Parallel {
        /// The profile plane's unit normal.
        normal: UnitVec3,
    },
    /// Upright: by the frame `[t, r, t x r]`, `r` the unit part of `along` square to the
    /// tangent `t`, from the start's; the twist about the start tangent.
    Upright {
        /// The direction kept upright.
        along: UnitVec3,
    },
}

/// A path motion: the path, how it carries the profile, the twist and the end scale (module
/// docs).
#[derive(Debug, Clone, PartialEq)]
pub struct PathMotion {
    path: Path,
    carry: Carry,
    /// The twist's axis: the start tangent, or a parallel profile's normal turned to point
    /// the way the path leaves it.
    axis: UnitVec3,
    /// An upright carry's frame at the start, `[t0, r0, t0 x r0]` (unused otherwise).
    upright0: [Vec3; 3],
    twist: f64,
    end_scale: f64,
    aim: f64,
    legs: Vec<Leg>,
    start: Point3,
    tangent: UnitVec3,
    span: Extent1d,
    flip: bool,
    place: Affine,
}

/// One piece of a profile point's exact path ([`PathMotion::rail`]): `curve` over `over`,
/// its parameter `t` at the motion's `u0 + per (t - over.min())`.
#[derive(Debug, Clone, PartialEq)]
pub struct RailPiece {
    /// A line or a circle.
    pub curve: Curve,
    /// Its parameter range.
    pub over: Extent1d,
    /// The motion's `u` at `over.min()`.
    pub u0: f64,
    /// `du / dt`.
    pub per: f64,
}

/// One piece as the definition reads it.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Leg {
    /// The arc length at its start.
    start: f64,
    /// Its arc length.
    length: f64,
    /// The previous piece's end less this piece's start (zero for the first).
    mend: Vec3,
    /// The frame's rotation at its start.
    before: Rotation,
    form: Form,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Form {
    /// `from + dir s`.
    Line { from: Point3, dir: Vec3 },
    /// `foot + Rot(axis, s / c) radial + axis rise s / c`, `c = sqrt(|radial|^2 + rise^2)`.
    Screw {
        foot: Point3,
        axis: Vec3,
        radial: Vec3,
        rise: f64,
        c: f64,
    },
}

impl PathMotion {
    /// `path` as a motion, the profile turned by `twist` radians about the start tangent and
    /// scaled to `end_scale` by the end, both in proportion to the arc length; its net fitted
    /// within `res.approx()`.
    ///
    /// # Errors
    ///
    /// `Refused`: [`ProceduralError::NotFinite`] for a twist not finite;
    /// [`ProceduralError::EndScale`] for an end scale not finite and positive;
    /// [`ProceduralError::Corner`] for a path with a corner.
    pub fn new(
        path: Path,
        twist: f64,
        end_scale: f64,
        res: Resolution,
    ) -> Result<Self, ProceduralError> {
        Self::carried(path, Carry::Minimising, twist, end_scale, res)
    }

    /// [`PathMotion::new`] with the profile carried by `carry`: a parallel profile twisted
    /// about its plane's normal, an upright one carried by the frame its direction fixes.
    ///
    /// # Errors
    ///
    /// As [`PathMotion::new`], and [`ProceduralError::Law`] for an upright direction the
    /// path's tangent runs along somewhere (its frame undefined there), read in closed form
    /// over every piece ([`PathMotion::tangent_along`]).
    pub fn carried(
        path: Path,
        carry: Carry,
        twist: f64,
        end_scale: f64,
        res: Resolution,
    ) -> Result<Self, ProceduralError> {
        if !twist.is_finite() {
            return Err(ProceduralError::NotFinite);
        }
        if !(end_scale.is_finite() && end_scale > 0.0) {
            return Err(ProceduralError::EndScale { scale: end_scale });
        }
        if let Some(c) = path.corners().next() {
            return Err(ProceduralError::Corner {
                fraction: c.fraction,
            });
        }
        let mut legs = Vec::with_capacity(path.pieces.len());
        let mut transport = Rotation::IDENTITY;
        let mut last_end: Option<Point3> = None;
        let mut first: Option<(Point3, UnitVec3)> = None;
        for m in &path.pieces {
            let (p0, t0, _) = m.piece.at(0.0).ok_or(ProceduralError::NotFinite)?;
            let (_, _, whole) = m.piece.at(1.0).ok_or(ProceduralError::NotFinite)?;
            let (p1, _, _) = m.piece.at(1.0).ok_or(ProceduralError::NotFinite)?;
            first.get_or_insert((p0, t0));
            let before = m.turn.after(&transport);
            let form = match m.piece.screw() {
                Some(s) => Form::Screw {
                    foot: s.foot,
                    axis: s.axis.as_vec(),
                    radial: s.radial,
                    rise: s.rise,
                    c: fmath::hypot(s.radial.length(), s.rise),
                },
                None => match m.piece {
                    Piece::Line { from, to } => Form::Line {
                        from,
                        dir: (to - from) / m.length,
                    },
                    _ => return Err(ProceduralError::NotFinite),
                },
            };
            legs.push(Leg {
                start: m.start,
                length: m.length,
                mend: last_end.map_or(Vec3::splat(0.0), |e| e - p0),
                before,
                form,
            });
            transport = whole.after(&before);
            last_end = Some(p1);
        }
        let (start, tangent) = first.ok_or(ProceduralError::NotFinite)?;
        let span = Extent1d::new(0.0, path.length()).ok_or(ProceduralError::NotFinite)?;
        let (axis, upright0) = match carry {
            Carry::Minimising => (tangent, [Vec3::ZERO; 3]),
            Carry::Parallel { normal } => {
                let axis = if normal.dot(*tangent) < 0.0 {
                    -normal
                } else {
                    normal
                };
                (axis, [Vec3::ZERO; 3])
            }
            Carry::Upright { along } => {
                let [(lo, _), (hi, _)] = tangent_range(&legs, along.as_vec());
                if !(lo > -1.0 && hi < 1.0) {
                    return Err(ProceduralError::Law);
                }
                let f0 = upright_frame(tangent.as_vec(), along.as_vec());
                (tangent, f0)
            }
        };
        Ok(Self {
            path,
            carry,
            axis,
            upright0,
            twist,
            end_scale,
            aim: res.approx().mm(),
            legs,
            start,
            tangent,
            span,
            flip: false,
            place: Affine::IDENTITY,
        })
    }

    /// The path.
    #[must_use]
    pub const fn path(&self) -> &Path {
        &self.path
    }

    /// How the profile is carried.
    #[must_use]
    pub const fn carry(&self) -> Carry {
        self.carry
    }

    /// The least and the most `t . d` over the path, each with the arc length it is at, `t`
    /// the path's unit tangent and `d` the given vector, in closed form piece by piece (a line's constant; an arc's or helix's a
    /// sinusoid in its angle, read at its ends and its turning points inside), to `f64`
    /// rounding. A parallel profile is crossed by the least angle where the least of
    /// `t . n` is past its sine; an upright one stays off its direction by the least sine
    /// where `1 - max(|t . d|)^2` is past its square.
    #[must_use]
    pub fn tangent_along(&self, d: Vec3) -> [(f64, f64); 2] {
        tangent_range(&self.legs, d)
    }

    /// The twist about the start tangent by the end (radians); a parallel profile's about
    /// its plane's normal.
    #[must_use]
    pub const fn twist(&self) -> f64 {
        self.twist
    }

    /// The profile's scale at the end (1 at the start).
    #[must_use]
    pub const fn end_scale(&self) -> f64 {
        self.end_scale
    }

    /// The aim the net is fitted within (the resolution's approximation tolerance, mm).
    #[must_use]
    pub const fn aim(&self) -> f64 {
        self.aim
    }

    /// Whether `u` runs against the path: `u = -a` once the surface is reversed in `u`.
    #[must_use]
    pub const fn flipped(&self) -> bool {
        self.flip
    }

    /// The affine map applied after the motion ([`Affine::IDENTITY`] until the surface is
    /// transformed).
    #[must_use]
    pub const fn place(&self) -> &Affine {
        &self.place
    }

    /// The range of `u`: `[0, L]`, or `[-L, 0]` once reversed.
    pub(crate) const fn turn(&self) -> Extent1d {
        self.span
    }

    /// The joints between pieces, in `u`, increasing.
    pub(crate) fn joints(&self) -> Vec<f64> {
        let mut out: Vec<f64> = self.legs.iter().skip(1).map(|l| l.start).collect();
        if self.flip {
            out = out.into_iter().rev().map(|a| -a).collect();
        }
        out
    }

    /// The motion run the other way in `u`.
    pub(crate) fn reversed(&self) -> Self {
        Self {
            flip: !self.flip,
            span: Extent1d::new(-self.span.max(), -self.span.min()).unwrap_or(self.span),
            ..self.clone()
        }
    }

    /// The path a profile point `g` follows, piece by piece, as exact curves: where the
    /// motion moves every point rigidly along each piece (no twist, no end scale, not yet
    /// reversed or placed), a line piece carries `g` along a line and an arc piece (a screw
    /// with no rise) turns it about the arc's axis on a circle, for the minimising and the
    /// parallel carries, and for the upright one while its direction is the arc's axis to
    /// rounding (the frame then turns rigidly about it). A line piece's joint gap is closed
    /// along the line (still a line); an arc piece with a gap, a helix piece, a point on an
    /// arc's axis or any other motion has no such form and gives `None`, decided from the
    /// motion up front.
    ///
    /// Each [`RailPiece`]'s curve at `t` is the definition at `u0 + per (t - over.min())`,
    /// to rounding: the rows of the fitted net only come within its aim
    /// ([`PathMotion::aim`]), these within rounding.
    #[must_use]
    pub fn rail(&self, g: Point3) -> Option<Vec<RailPiece>> {
        let rigid = self.twist == 0.0
            && self.end_scale == 1.0
            && !self.flip
            && self.place == Affine::IDENTITY;
        if !rigid {
            return None;
        }
        let w = g - self.start;
        let mut out = Vec::with_capacity(self.legs.len());
        for leg in &self.legs {
            let u = Extent1d::new(leg.start, leg.start + leg.length)?;
            let piece = match leg.form {
                Form::Line { from, dir } => {
                    let w = match self.carry {
                        Carry::Minimising => apply(&leg.before, w),
                        Carry::Parallel { .. } => w,
                        Carry::Upright { along } => upright(&self.upright0, dir, along, w),
                    };
                    // from + dir s + mend (1 - s / l) + w at s = u - start
                    let velocity = dir - leg.mend / leg.length;
                    let at0 = from + leg.mend + w;
                    let line = Line::new(at0 - velocity * leg.start, velocity).ok()?;
                    RailPiece {
                        curve: Curve::Line(line),
                        over: u,
                        u0: leg.start,
                        per: 1.0,
                    }
                }
                Form::Screw {
                    foot,
                    axis,
                    radial,
                    rise,
                    c,
                } => {
                    if rise != 0.0 || leg.mend != Vec3::ZERO {
                        return None;
                    }
                    let w = match self.carry {
                        Carry::Minimising => apply(&leg.before, w),
                        Carry::Parallel { .. } => w,
                        Carry::Upright { along } => {
                            if along.as_vec().cross(axis).length() > gamma(4) {
                                return None;
                            }
                            upright(&self.upright0, axis.cross(radial) / c, along, w)
                        }
                    };
                    // the parallel carry moves `g` by the arc's point only: the circle of
                    // `radial` about `foot + w`; the others turn `radial + w` about the axis
                    let (centre, arm) = if let Carry::Parallel { .. } = self.carry {
                        (foot + w, radial)
                    } else {
                        let r = radial + w;
                        let up = axis * axis.dot(r);
                        (foot + up, r - up)
                    };
                    let frame = Frame::new(centre, axis, arm)?;
                    let circle =
                        Circle::new(frame, Length::from_mm(arm.length()), Sense::Forward).ok()?;
                    RailPiece {
                        curve: Curve::Circle(circle),
                        over: Extent1d::new(0.0, leg.length / c)?,
                        u0: leg.start,
                        per: c,
                    }
                }
            };
            out.push(piece);
        }
        Some(out)
    }

    /// The motion with no placement, its other fields as they are.
    pub(crate) fn unplaced(&self) -> Self {
        self.with_place(Affine::IDENTITY)
    }

    /// The motion with `place` as its placement, exactly (not composed with the one it has).
    pub(crate) fn with_place(&self, place: Affine) -> Self {
        Self {
            place,
            ..self.clone()
        }
    }

    /// The motion with `a` applied after it.
    pub(crate) fn transformed(&self, a: &Affine) -> Self {
        Self {
            place: *a * self.place,
            ..self.clone()
        }
    }

    /// The profile point `g` moved by the motion at `u`, in any [`Trig`] scalar; a range of
    /// `u` is cut at the joints, a point at a joint read on the piece `side` picks.
    pub(crate) fn eval<T: Trig>(&self, u: T, g: Point3<T>, side: Approach) -> Point3<T> {
        let (a, side) = if self.flip {
            let other = match side {
                Approach::Above => Approach::Below,
                Approach::Below => Approach::Above,
            };
            (T::lift(0.0) - u, other)
        } else {
            (u, side)
        };
        let undefined = Point3::new(T::undefined(), T::undefined(), T::undefined());
        let (lo, hi) = a.ends();
        if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
            return undefined;
        }
        let p = if lo == hi {
            match self.leg_at(lo, side) {
                Some(leg) => self.on(leg, a, g),
                None => return undefined,
            }
        } else {
            let mut all: Option<Point3<T>> = None;
            for (i, leg) in self.legs.iter().enumerate() {
                // The first and last legs extend past the path's ends.
                let s0 = if i == 0 { f64::NEG_INFINITY } else { leg.start };
                let s1 = self.legs.get(i + 1).map_or(f64::INFINITY, |n| n.start);
                let (from, to) = (lo.max(s0), hi.min(s1));
                if from >= to {
                    continue;
                }
                let q = self.on(leg, a.clip(from, to), g);
                all = Some(match all {
                    None => q,
                    Some(p) => Point3::new(p.x.join(q.x), p.y.join(q.y), p.z.join(q.z)),
                });
            }
            match all {
                Some(p) => p,
                None => return undefined,
            }
        };
        if self.place == Affine::IDENTITY {
            p
        } else {
            placed(&self.place, p)
        }
    }

    /// The leg holding the arc length `a` (the first or last past the ends), the one after
    /// a joint for [`Approach::Above`] and before it for [`Approach::Below`].
    fn leg_at(&self, a: f64, side: Approach) -> Option<&Leg> {
        let i = match side {
            Approach::Above => self.legs.partition_point(|l| l.start <= a),
            Approach::Below => self.legs.partition_point(|l| l.start < a),
        };
        self.legs.get(i.saturating_sub(1))
    }

    /// The definition on one leg, at the arc length `a`.
    fn on<T: Trig>(&self, leg: &Leg, a: T, g: Point3<T>) -> Point3<T> {
        let l = T::lift;
        let total = self.path.length();
        let f = a / l(total);
        let one = l(1.0);
        // The profile turned about the twist's axis and scaled, where it is drawn.
        let w = g - self.start.map(l);
        // No twist turns nothing: the rotation by the angle 0 is skipped, not enclosed.
        let w = if self.twist == 0.0 {
            w
        } else {
            let (st, ct) = (l(self.twist) * f).sin_cos();
            rotate(self.axis.as_vec().map(l), st, ct, w)
        };
        let w = w * (one + l(self.end_scale - 1.0) * f);
        let s = a - l(leg.start);
        let mend = leg.mend.map(l) * (one - s / l(leg.length));
        match leg.form {
            Form::Line { from, dir } => {
                let w = match self.carry {
                    // Carried to the leg's start; a line turns it no further.
                    Carry::Minimising => apply(&leg.before, w),
                    Carry::Parallel { .. } => w,
                    Carry::Upright { along } => upright(&self.upright0, dir.map(l), along, w),
                };
                from.map(l) + dir.map(l) * s + mend + w
            }
            Form::Screw {
                foot,
                axis,
                radial,
                rise,
                c,
            } => {
                let n = axis.map(l);
                let phi = s / l(c);
                let (sp, cp) = phi.sin_cos();
                let r0 = radial.map(l);
                let r = r0 * cp + n.cross(r0) * sp;
                let p = foot.map(l) + r + n * (l(rise) * phi);
                let t = (n.cross(r) + n * l(rise)) / l(c);
                let w = match self.carry {
                    Carry::Minimising => {
                        let w = rotate(n, sp, cp, apply(&leg.before, w));
                        if rise == 0.0 {
                            w
                        } else {
                            let (ss, cs) = (l(-rise / c) * phi).sin_cos();
                            rotate(t, ss, cs, w)
                        }
                    }
                    Carry::Parallel { .. } => w,
                    Carry::Upright { along } => upright(&self.upright0, t, along, w),
                };
                p + mend + w
            }
        }
    }
}

/// The upright frame `[t, r, t x r]` at the unit tangent `t`, `r` the unit part of `d`
/// square to it (in `f64`; zero columns where `d` runs along `t`).
fn upright_frame(t: Vec3, d: Vec3) -> [Vec3; 3] {
    let across = d - t * t.dot(d);
    let r = across.normalized().map_or(Vec3::ZERO, UnitVec3::as_vec);
    [t, r, t.cross(r)]
}

/// `w`, drawn in the upright frame `f0` at the start, carried into the upright frame at the
/// unit tangent `t` of the direction `d`: `F(t) F0^T w`.
///
/// With `s = t . d`, the part of `d` square to `t` is `d - t s`, of length `sqrt(1 - s^2)`
/// for unit `t` and `d`, and `t x r` is `(t x d) / sqrt(1 - s^2)`: one reciprocal root for
/// the frame, products of `t` with the constant `d`, and the reciprocal met with `w`'s
/// components before `t`, not jets in `t` multiplied together (SD25: an upright sweep round
/// an arc spent its certified fit in this frame).
fn upright<T: Trig>(f0: &[Vec3; 3], t: Vec3<T>, d: UnitVec3, w: Vec3<T>) -> Vec3<T> {
    let d = d.as_vec().map(T::lift);
    let s = t.dot(d);
    let inv = (T::lift(1.0) - s * s).recip_sqrt();
    let [e0, e1, e2] = f0.map(|e| e.map(T::lift));
    // t a0 + r a1 + (t x r) a2, with r a1 = d q1 - t s q1 and (t x r) a2 = (t x d) q2
    let (q1, q2) = (inv * e1.dot(w), inv * e2.dot(w));
    t * (e0.dot(w) - s * q1) + d * q1 + t.cross(d) * q2
}

/// The least and most `t . d` over `legs` with their arc lengths (as
/// [`PathMotion::tangent_along`]).
fn tangent_range(legs: &[Leg], d: Vec3) -> [(f64, f64); 2] {
    let mut lo = (f64::INFINITY, 0.0);
    let mut hi = (f64::NEG_INFINITY, 0.0);
    let mut take = |v: f64, at: f64| {
        if v < lo.0 {
            lo = (v, at);
        }
        if v > hi.0 {
            hi = (v, at);
        }
    };
    for leg in legs {
        match leg.form {
            Form::Line { dir, .. } => take(dir.dot(d), leg.start),
            Form::Screw {
                axis,
                radial,
                rise,
                c,
                ..
            } => {
                // t(phi) . d = (A cos phi + B sin phi + C) / c, n x r(phi) = (n x r0) cos phi
                // - r0 sin phi for r0 square to n.
                let a = axis.cross(radial).dot(d);
                let b = -radial.dot(d);
                let k = rise * axis.dot(d);
                let at = |phi: f64| {
                    let (s, co) = fmath::sin_cos(phi);
                    (a * co + b * s + k) / c
                };
                let end = leg.length / c;
                take(at(0.0), leg.start);
                take(at(end), leg.start + leg.length);
                // The turning points: phi = atan2(b, a) + j pi.
                let first = fmath::atan2(b, a);
                let turns = (end / PI).ceil();
                let mut j = -1.0;
                while j <= turns + 1.0 {
                    let phi = first + j * PI;
                    if phi > 0.0 && phi < end {
                        take(at(phi), leg.start + phi * c);
                    }
                    j += 1.0;
                }
            }
        }
    }
    [lo, hi]
}

/// `v` turned about the unit `n` by the angle of sine `s` and cosine `c` (Rodrigues).
fn rotate<T: Ring>(n: Vec3<T>, s: T, c: T, v: Vec3<T>) -> Vec3<T> {
    v * c + n.cross(v) * s + n * (n.dot(v) * (T::lift(1.0) - c))
}

/// `R v` for a rotation in `f64`.
fn apply<T: Ring>(r: &Rotation, v: Vec3<T>) -> Vec3<T> {
    let [a, b, c] = r.0.map(|col| col.map(T::lift));
    a * v.x + b * v.y + c * v.z
}

/// The definition over its domain, for [`approximate`]: a profile carried by a path motion
/// or a screw.
struct Source<'a> {
    profile: &'a Profile,
    motion: &'a Motion,
    over: Extent2d,
    breaks: [Vec<f64>; 2],
    /// The `u` breaks where the surface is only continuous ([`SurfaceFn::kinks`]).
    kinks: Vec<f64>,
}

impl<'a> Source<'a> {
    /// `profile` carried by `motion` over `over`: the motion's joints (a path's pieces', a
    /// screw's stations) and the profile's breaks inside it its breaks.
    fn new(profile: &'a Profile, motion: &'a Motion, over: Extent2d) -> Self {
        let inside = |ts: Vec<f64>, along: Extent1d| -> Vec<f64> {
            ts.into_iter()
                .filter(|&t| along.min() < t && t < along.max())
                .collect()
        };
        let (u, v) = (over.x_interval(), over.y_interval());
        let (joints, kinks) = match motion {
            // every joint of a path is a kink (`Source::kinks`)
            Motion::Path(m) => (m.joints(), m.joints()),
            // a screw's spans meet with `theta'` stepping at a station unless the screw is
            // smooth across them ([`Screw::smooth_across_stations`]), and `theta''` steps at
            // every station
            Motion::Screw(m) => {
                let inner = m.stations().get(1..m.stations().len().saturating_sub(1));
                let inner = inner.unwrap_or(&[]).to_vec();
                let kinks = if m.smooth_across_stations() {
                    Vec::new()
                } else {
                    inner.clone()
                };
                (inner, kinks)
            }
        };
        Self {
            profile,
            motion,
            over,
            breaks: [inside(joints, u), inside(profile_breaks(profile), v)],
            kinks: inside(kinks, u),
        }
    }
}

impl SurfaceFn<3> for Source<'_> {
    fn domain(&self) -> Extent2d {
        self.over
    }

    fn breaks(&self, axis: ParamAxis) -> &[f64] {
        let [u, v] = &self.breaks;
        match axis {
            ParamAxis::U => u,
            ParamAxis::V => v,
        }
    }

    /// The motion's joints in `u`: the surface is only once differentiable across one (module
    /// docs).
    fn joints(&self, axis: ParamAxis) -> &[f64] {
        match axis {
            ParamAxis::U => &self.breaks[0],
            ParamAxis::V => &[],
        }
    }

    /// A path's joints in `u`, every one a kink. The path is tangent-continuous there, but
    /// the frame's turning rate steps (a line meets an arc, or an arc one of another radius or
    /// axis), so `R(a) w` turns at another rate on either side and `S_u` steps off the path
    /// (the surface is G1, its `u` lines' lengths differing); a gap the definition closes
    /// across a piece steps it too. A net once or more differentiable across it closes on the
    /// step only by halving towards it down to the aim (SD141: the 127 spans of a scaled
    /// triangle's wall up a line and round a bend, most of them within a span of the joint);
    /// cut there and continuous across it, each side is fitted on its own smooth piece. A
    /// screw's stations where `theta'` steps, the same way.
    fn kinks(&self, axis: ParamAxis) -> &[f64] {
        match axis {
            ParamAxis::U => &self.kinks,
            ParamAxis::V => &[],
        }
    }

    /// The definition's box jet run to total order 4 for a path's motion (research 75
    /// §13.79b): `F - S`'s Taylor form about a box's centre then cancels the fit's low-order
    /// terms, where the order-3 enclosures over the box keep the profile's spread across it
    /// in `F_uuu` and `F_uuv` (SD25: an upright square's walls, `F` linear in `v`, the fit's
    /// first boxes 300 times the error). A screw's motion gives none.
    fn partials_over_deep(&self, u: Ivl, v: Ivl) -> Option<SurfaceJet<[Ivl; 3], 4>> {
        match self.motion {
            Motion::Path(_) => Some(BoxJet::partials(
                &self.eval(BoxJet::<5>::variable(u, 0), BoxJet::<5>::variable(v, 1)),
            )),
            Motion::Screw(_) => None,
        }
    }

    /// The deep jet is [`SurfaceFn::partials_over`]'s box jet run one order further, and on a
    /// path's motion it is cheap: a first box takes it at once (SD25: the op 1080.8M without
    /// the deep jets, 756.6M with them taken at once on first boxes and helped halves).
    fn deep_serves_partials(&self) -> bool {
        true
    }

    fn eval<T: Trig>(&self, u: T, v: T) -> [T; 3] {
        let (lo, hi) = v.ends();
        let g = self.profile.point(v, lo + (hi - lo) / 2.0);
        let p = match self.motion {
            Motion::Path(m) => m.eval(u, g, Approach::Above),
            Motion::Screw(m) => m.eval(u, g),
        };
        [p.x, p.y, p.z]
    }
}

/// The profile's parameters inside its range where it may fail to be twice differentiable:
/// a conic's quarter-arc breaks, a NURBS curve's interior knots.
pub(super) fn profile_breaks(profile: &Profile) -> Vec<f64> {
    let (lo, hi) = (profile.range.min(), profile.range.max());
    let mut out: Vec<f64> = match &profile.shape {
        Shape::Nurbs(n) => n
            .knots()
            .iter()
            .copied()
            .filter(|&k| lo < k && k < hi)
            .collect(),
        Shape::Meridian(m) => m
            .knots()
            .into_iter()
            .filter(|&k| lo < k && k < hi)
            .collect(),
        Shape::Closed(_) => profile
            .arcs()
            .and_then(|a| a.breaks(lo, hi))
            .unwrap_or_default()
            .into_iter()
            .filter(|&k| lo < k && k < hi)
            .collect(),
    };
    out.sort_by(f64::total_cmp);
    out.dedup();
    out
}

/// The fitted net of `profile` carried by `motion`, its certified bound and why the search
/// stopped (module docs).
///
/// # Errors
///
/// [`ProceduralError::Fit`] over the fit's refusals (a definition not finite on the domain).
pub(super) fn fit(
    profile: &Profile,
    motion: &Motion,
    m: &PathMotion,
) -> Result<(NurbsSurface<3>, f64, Ended), ProceduralError> {
    let (u, v) = (m.turn(), profile.range);
    let over = Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max())
        .ok_or(ProceduralError::NotFinite)?;
    fit_over(profile, motion, over, m.aim, NET_ALONG)
}

/// The degree along the motion of a sweep's whole net ([`fit`]): cubic, as the pin's.
const NET_ALONG: usize = 3;

/// The degree along the motion of a sweep's image over a corner's window
/// ([`super::Procedural::fit_over`], row `PF2526`): the corner patch reads the image's second
/// derivatives (its twists), which a fit of degree `p` aimed at position holds only to its
/// bound over its spans' length squared; a cubic image of a twisted sweep within `2e-12` is
/// off the definition's `S_uu` by up to `6.6e-6`, a quintic one by `4.5e-9`, on the same knots.
// perf: (row PF2526) the quintic window fit and the higher-degree corner face built on it
// cost the twisted-sweep concave N x N corner at K 1.0 11.8e9 instructions more than the
// cubic (blend op 203.6e9 against 191.8e9, +6.1%; the pin's op 63.8e9); the profile's top
// entries (the planar fill's QP, the Bernstein products) are the same in both; not traced further
pub(super) const WINDOW_ALONG: usize = 5;

/// The fitted net of `profile` carried by `motion` (a path motion or a screw) over the box
/// `over` of the sweep's parameters aimed at `within`, its certified bound and why the search
/// stopped: [`fit`]'s search on the box alone, the motion's joints and the profile's breaks
/// inside it its breaks (row `PF2045`: a corner patch on the sweep reads its partials along a
/// side, which the whole net, aimed at the resolution, holds only to its bound over its cells'
/// size; a screw's net is the pin's, within the resolution's approximation tolerance), of
/// degree `along` along the motion ([`NET_ALONG`] for the whole net, [`WINDOW_ALONG`] over a
/// corner's window). The cap bounds the work; nothing else stops the fit.
///
/// # Errors
///
/// As [`fit`].
pub(super) fn fit_over(
    profile: &Profile,
    motion: &Motion,
    over: Extent2d,
    within: f64,
    along: usize,
) -> Result<(NurbsSurface<3>, f64, Ended), ProceduralError> {
    // A line's sweep is affine in `v` (`S(u, v)` is `R(a) k(a)` applied to a point affine in
    // `v`; a screw turns and lifts a point affine in `v` by maps affine in it): degree 1
    // across holds it exactly, as the pin's skin of lines does (SD141).
    let across = match profile.shape {
        Shape::Closed(super::Closed::Line { .. }) => 1,
        _ => 3,
    };
    let fit = approximate(
        &Source::new(profile, motion, over),
        &SurfaceAim {
            within,
            degrees: (along, across),
        },
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(ProceduralError::Fit)?;
    Ok((fit.surface, fit.bound.value(), fit.ended))
}

#[cfg(test)]
mod tests;
