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
//! `S(u, v) = place(P(a) + R(a) K(a) Rot(t0, twist a / L) (C(v) - P0))`,
//! `K(a) w = (w . t0) t0 + k(a) (w - (w . t0) t0)`, `k(a) = 1 + (end_scale - 1) a / L`.
//!
//! The profile is drawn where it stands at the path's start and is carried rigidly, turned
//! by the twist about the start tangent and scaled about the path square to it, both in
//! proportion to the arc length (`MK7b`'s law): a point's part along `t0` is kept, as the
//! stations' law (`scx_make::sweep`) and the pin's `controlled_stations` keep it, so a
//! profile drawn tilted from the start keeps its lean (PF5849); one square to the start has
//! no such part. A parallel profile (`R` the identity) turns and scales about `t0` too, as
//! the pin's `controlled_stations` takes every orientation (PF5873): drawn tilted from the
//! start, its sections leave its plane's direction under a twist or an end scale.
//! `place` is the identity until the surface is transformed.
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
use scx_num::jet::{Jet2, SurfaceJet};
use scx_num::math::Affine;
use scx_num::ring::Ring;
use scx_num::trig::Trig;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::base::placed;
use super::{Motion, ProceduralError, Profile, Shape};
use crate::approximate::{
    self, BoxJet, Ended, NetBound, SurfaceAim, SurfaceFn, approximate, approximate_by_pieces,
};
use crate::frames::{Path, Piece, Rotation};

/// How a [`PathMotion`] turns the profile as it follows the path (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Carry {
    /// By the path's rotation-minimising frame, the twist about the start tangent.
    Minimising,
    /// Not at all: the profile only moves, twisted and scaled about the start tangent as every
    /// carry is (PF5873). `normal`, the unit normal of the plane it is drawn in (either way
    /// round), names that plane (the record keeps it); the definition does not read it.
    Parallel {
        /// The profile plane's unit normal.
        normal: UnitVec3,
    },
    /// As [`Carry::Parallel`], but twisted and scaled about `normal` (turned to point the way
    /// the path leaves it) in place of the start tangent: the parallel carry's law before
    /// PF5873: compatibility support, so that a record written then (`scx-record`'s `parallel`
    /// carry tag) reads back, and saves again, as the motion it was. No sweep builder makes
    /// it, though [`PathMotion::carried`] takes it and the record writes it.
    ParallelAboutNormal {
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
    /// An upright carry's frame at the start, `[t0, r0, t0 x r0]` (unused otherwise).
    upright0: [Vec3; 3],
    /// The twist's and the scale's axis: the start tangent, but a
    /// [`Carry::ParallelAboutNormal`]'s normal.
    axis: UnitVec3,
    twist: f64,
    end_scale: f64,
    /// The resolution the net is fitted for: within its net goal (row PF3083).
    res: Resolution,
    legs: Vec<Leg>,
    pub(super) start: Point3,
    /// The start tangent: the twist's and the scale's axis for every carry made now (PF5873).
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

/// A motion's map `b(u) + A(u) (g - g0)` read along a vector `w` over a range of `u`: the first two
/// derivatives of `w . b`, and `w A` with its first two.
type AlongMap = ([Ivl; 2], [Vec3<Ivl>; 3]);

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
    /// within `res.net_goal()`, so a wall read on its net stays under the zone (row PF3083).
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

    /// [`PathMotion::new`] with the profile carried by `carry`: a parallel profile only
    /// moved (still twisted and scaled about the start tangent), an upright one carried by
    /// the frame its direction fixes.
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
        // the twist and the scale act about the start tangent for every carry, a parallel
        // one's too, as the pin's `controlled_stations` takes every orientation (PF5873)
        let upright0 = match carry {
            Carry::Minimising | Carry::Parallel { .. } | Carry::ParallelAboutNormal { .. } => {
                [Vec3::ZERO; 3]
            }
            Carry::Upright { along } => {
                let [(lo, _), (hi, _)] = tangent_range(&legs, along.as_vec());
                if !(lo > -1.0 && hi < 1.0) {
                    return Err(ProceduralError::Law);
                }
                upright_frame(tangent.as_vec(), along.as_vec())
            }
        };
        let axis = match carry {
            Carry::ParallelAboutNormal { normal } if normal.dot(*tangent) < 0.0 => -normal,
            Carry::ParallelAboutNormal { normal } => normal,
            _ => tangent,
        };
        Ok(Self {
            path,
            carry,
            upright0,
            axis,
            twist,
            end_scale,
            // perf: fitted within the net goal (a third of the zone, row PF3083), not the
            // approximation tolerance: the fit takes more spans (research 88, "PF3083
            // proc-ssi-3 as built").
            res,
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
    /// sinusoid in its angle, read at its ends and its turning points inside), each read
    /// widened to hold the frame's unit tangent, the definition's and the points' derivative
    /// with their rounding (PF5873 t2 zzKF). A parallel profile is crossed by the least angle where the least of
    /// `t . n` is past its sine; an upright one stays off its direction by the least sine
    /// where `1 - max(|t . d|)^2` is past its square.
    #[must_use]
    pub fn tangent_along(&self, d: Vec3) -> [(f64, f64); 2] {
        tangent_range(&self.legs, d)
    }

    /// The twist by the end (radians): about the start tangent for every carry but
    /// [`Carry::ParallelAboutNormal`], whose twist is about its oriented normal.
    #[must_use]
    pub const fn twist(&self) -> f64 {
        self.twist
    }

    /// The profile's scale at the end (1 at the start).
    #[must_use]
    pub const fn end_scale(&self) -> f64 {
        self.end_scale
    }

    /// The aim the net is fitted within (the resolution's net goal, mm).
    #[must_use]
    pub fn aim(&self) -> f64 {
        self.res.net_goal().mm()
    }

    /// The resolution the net is fitted for ([`Self::aim`] is its net goal).
    #[must_use]
    pub const fn resolution(&self) -> Resolution {
        self.res
    }

    /// How many pieces the path has.
    pub(crate) fn pieces(&self) -> usize {
        self.legs.len()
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

    /// The same motion over a range of `u` that covers `to` (row PF5521): the first and last
    /// legs run on past the path's ends as the definition already reads them (module docs: the
    /// line or helix carried on, the twist and the scale still in proportion to the arc length,
    /// over the path's own length `L`), so the surface on its old range is unchanged. `None`
    /// where the range covers `to`.
    ///
    /// # Errors
    ///
    /// `Refused`: [`ProceduralError::NotFinite`] for an end of `to` not finite;
    /// [`ProceduralError::EndScale`] where the scale `k(a)` is not positive somewhere on the new
    /// range (the profile would shrink through a point); [`ProceduralError::Law`] for an upright
    /// carry run on along a helix leg (its tangent turns on past the path, and the frame its
    /// direction fixes is not proved defined there).
    pub(crate) fn spanned_to(&self, to: Extent1d) -> Result<Option<Self>, ProceduralError> {
        let (lo, hi) = (self.span.min(), self.span.max());
        if to.min() >= lo && to.max() <= hi {
            return Ok(None);
        }
        if !(to.min().is_finite() && to.max().is_finite()) {
            return Err(ProceduralError::NotFinite);
        }
        let span = self.span.union(to);
        // in arc length along the path: `a = u`, or `-u` once reversed
        let a = |u: f64| if self.flip { -u } else { u };
        let total = self.path.length();
        for u in [span.min(), span.max()] {
            let k = 1.0 + (self.end_scale - 1.0) * a(u) / total;
            if k.is_nan() || k <= 0.0 {
                return Err(ProceduralError::EndScale { scale: k });
            }
        }
        if let Carry::Upright { .. } = self.carry {
            let (first, last) = if self.flip {
                (span.max() > hi, span.min() < lo)
            } else {
                (span.min() < lo, span.max() > hi)
            };
            let screw = |l: Option<&Leg>| l.is_some_and(|l| matches!(l.form, Form::Screw { .. }));
            if (first && screw(self.legs.first())) || (last && screw(self.legs.last())) {
                return Err(ProceduralError::Law);
            }
        }
        Ok(Some(Self {
            span,
            ..self.clone()
        }))
    }

    /// Whether the two are equal once each is run on over the other's range.
    pub(super) fn one_run(&self, other: &Self) -> bool {
        let on =
            |m: &Self, to: Extent1d| m.spanned_to(to).map(|on| on.unwrap_or_else(|| m.clone()));
        matches!((on(self, other.span), on(other, self.span)), (Ok(a), Ok(b)) if a == b)
    }

    /// Whether the range of `u` is the path's own (not run on past its ends, as
    /// [`extend`](crate::extend) leaves a wall).
    #[must_use]
    pub fn on_path(&self) -> bool {
        let total = self.path.length();
        let own = if self.flip {
            [-total, 0.0]
        } else {
            [0.0, total]
        };
        [self.span.min(), self.span.max()] == own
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
        // the pieces cover the path only: a motion run on past it has no such form here
        let rigid = self.on_path()
            && self.twist == 0.0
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
                        Carry::Parallel { .. } | Carry::ParallelAboutNormal { .. } => w,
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
                        Carry::Parallel { .. } | Carry::ParallelAboutNormal { .. } => w,
                        Carry::Upright { along } => {
                            if along.as_vec().cross(axis).length() > gamma(4) {
                                return None;
                            }
                            upright(&self.upright0, axis.cross(radial) / c, along, w)
                        }
                    };
                    // the parallel carry moves `g` by the arc's point only: the circle of
                    // `radial` about `foot + w`; the others turn `radial + w` about the axis
                    let (centre, arm) = if let Carry::Parallel { .. }
                    | Carry::ParallelAboutNormal { .. } = self.carry
                    {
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
            let met = self.legs_met(lo, hi);
            for (i, leg) in self.legs.iter().enumerate().take(met.end).skip(met.start) {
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

    /// The legs that hold some of the arc lengths `lo < hi` inside, found by bisection.
    fn legs_met(&self, lo: f64, hi: f64) -> core::ops::Range<usize> {
        let from = self.legs.partition_point(|l| l.start <= lo);
        let to = self.legs.partition_point(|l| l.start < hi);
        from.saturating_sub(1)..to.max(1)
    }

    /// How many legs [`PathMotion::eval`] reads over the `u` range `lo..hi`.
    pub(crate) fn legs_over(&self, lo: f64, hi: f64) -> usize {
        let (lo, hi) = if self.flip { (-hi, -lo) } else { (lo, hi) };
        if lo < hi {
            self.legs_met(lo, hi).len()
        } else {
            1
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

    /// The motion's affine map at `u`, in any [`Trig`] scalar: where it takes the start point,
    /// and what it makes of each of the three unit vectors, so that a profile point `g` goes to
    /// the first plus the vectors by `g - start`'s coordinates (the definition is affine in `g`,
    /// module docs). `None` where a range of `u` spans a joint, or for a motion reversed: the
    /// caller cuts at the joints and runs the motion forward.
    fn frame_at<T: Trig>(&self, u: T, side: Approach) -> Option<(Point3<T>, [Vec3<T>; 3])> {
        if self.flip {
            return None;
        }
        self.frame_along(u, side)
    }

    /// The motion's map `b(u) + A(u) (g - g0)` read along each of `ws`, over each range of `u` in `us`:
    /// the first two derivatives of `w . b`, and `w A` with its first two. `None` where a range spans
    /// a joint.
    pub(super) fn along(&self, us: [Ivl; 2], ws: [Vec3<Ivl>; 2]) -> Option<[[AlongMap; 2]; 2]> {
        if let Some(all) = self.turned_along(us, ws) {
            return Some(all);
        }
        let [first, second] = us.map(|u| -> Option<[AlongMap; 2]> {
            let (a, side) = if self.flip {
                (Jet2::lift(0.0) - Jet2::variable(u), Approach::Below)
            } else {
                (Jet2::variable(u), Approach::Above)
            };
            let (b, cols) = self.frame_along(a, side)?;
            Some(ws.map(|w| {
                let of = |x: Vec3<Jet2>, f: fn(Jet2) -> Ivl| w.dot(x.map(f));
                let b = b.to_vec();
                let by = |f: fn(Jet2) -> Ivl| Vec3::from_array(cols.map(|c| of(c, f)));
                (
                    [of(b, |j| j.d1), of(b, |j| j.d2)],
                    [by(|j| j.f), by(|j| j.d1), by(|j| j.d2)],
                )
            }))
        });
        Some([first?, second?])
    }

    /// [`PathMotion::along`] on a straight leg whose profile keeps its size: with `n` the twist's axis
    /// and `t` its angle, linear in `u`, `w A` is `k + (w - k) cos t + (w x n) sin t`, `k = n (n . w)`,
    /// `w` read back through what comes after the twist. `None` for any other.
    // perf: one vector turned, where the map turns the three unit vectors, each in a jet
    fn turned_along(&self, us: [Ivl; 2], ws: [Vec3<Ivl>; 2]) -> Option<[[AlongMap; 2]; 2]> {
        if self.end_scale != 1.0 || matches!(self.carry, Carry::Upright { .. }) {
            return None;
        }
        let of = Ivl::from;
        let run = |u: Ivl| if self.flip { -u } else { u };
        let [first, second] = us.map(run);
        let (lo, hi) = (first.lo.min(second.lo), first.hi.max(second.hi));
        let leg = self.one_leg(lo, hi, Approach::Above)?;
        let Form::Line { dir, .. } = leg.form else {
            return None;
        };
        let back = |cols: [Vec3; 3], w: Vec3<Ivl>| Vec3::from_array(cols.map(|c| c.map(of).dot(w)));
        let sign = of(if self.flip { -1.0 } else { 1.0 });
        let speed = (dir.map(of) - leg.mend.map(of) * (of(1.0) / of(leg.length))) * sign;
        let n = self.axis.as_vec().map(of);
        let per = of(self.twist) / of(self.path.length());
        let rate = per * sign;
        let parts = ws.map(|w| {
            let w = if self.place == Affine::IDENTITY {
                w
            } else {
                let to = &self.place;
                back([to.x_axis(), to.y_axis(), to.z_axis()], w)
            };
            let b1 = speed.dot(w);
            let w = match self.carry {
                Carry::Minimising => back(leg.before.0, w),
                _ => w,
            };
            let kept = n * n.dot(w);
            (b1, kept, w - kept, w.cross(n))
        });
        Some([first, second].map(|a| {
            let (s, c) = (per * a).sin_cos();
            parts.map(|(b1, kept, flat, across)| {
                let turned = flat * c + across * s;
                let first = (across * c - flat * s) * rate;
                let second = turned * -(rate * rate);
                ([b1, of(0.0)], [kept + turned, first, second])
            })
        }))
    }

    /// The leg that holds the arc lengths `lo..=hi`, by `side` where they are one; `None` where they
    /// span a joint.
    fn one_leg(&self, lo: f64, hi: f64, side: Approach) -> Option<&Leg> {
        if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
            return None;
        }
        let at = if lo == hi { side } else { Approach::Above };
        let leg = self.leg_at(lo, at)?;
        // the last leg runs on past the path's end
        let i = self.legs.partition_point(|l| l.start <= leg.start);
        let next = self.legs.get(i);
        next.is_none_or(|next| hi <= next.start).then_some(leg)
    }

    /// The motion's map at the arc length `u`.
    fn frame_along<T: Trig>(&self, u: T, side: Approach) -> Option<(Point3<T>, [Vec3<T>; 3])> {
        let (lo, hi) = u.ends();
        let leg = self.one_leg(lo, hi, side)?;
        let (p, w) = self.carried_on(leg, u, [Vec3::X, Vec3::Y, Vec3::Z].map(|e| e.map(T::lift)));
        if self.place == Affine::IDENTITY {
            return Some((p, w));
        }
        let [x, y, z] = [
            self.place.x_axis(),
            self.place.y_axis(),
            self.place.z_axis(),
        ];
        let turned =
            |v: Vec3<T>| x.map(T::lift) * v.x + y.map(T::lift) * v.y + z.map(T::lift) * v.z;
        Some((placed(&self.place, p), w.map(turned)))
    }

    /// The definition on one leg, at the arc length `a`.
    fn on<T: Trig>(&self, leg: &Leg, a: T, g: Point3<T>) -> Point3<T> {
        let (p, [w]) = self.carried_on(leg, a, [g - self.start.map(T::lift)]);
        p + w
    }

    /// On one leg at the arc length `a`: where the motion takes the start point, and the
    /// vectors `ws` (from the start point) as it carries them.
    fn carried_on<T: Trig, const N: usize>(
        &self,
        leg: &Leg,
        a: T,
        ws: [Vec3<T>; N],
    ) -> (Point3<T>, [Vec3<T>; N]) {
        let l = T::lift;
        let total = self.path.length();
        let f = a / l(total);
        let one = l(1.0);
        // The profile turned about the twist's axis and scaled, where it is drawn.
        // No twist turns nothing: the rotation by the angle 0 is skipped, not enclosed.
        let ws = if self.twist == 0.0 {
            ws
        } else {
            let (st, ct) = (l(self.twist) * f).sin_cos();
            ws.map(|w| rotate(self.axis.as_vec().map(l), st, ct, w))
        };
        // Scaled square to the axis, its part along the axis kept (the stations' law,
        // `scx_make`'s, and the pin's `controlled_stations`, PF5849): a profile tilted from
        // the start keeps its lean; one square to the axis has no part along it. The twist
        // keeps that part too, so the order of the two does not matter.
        let k = one + l(self.end_scale - 1.0) * f;
        let ws = if self.end_scale == 1.0 {
            ws
        } else {
            let n = self.axis.as_vec().map(l);
            ws.map(|w| {
                let along = n * n.dot(w);
                along + (w - along) * k
            })
        };
        let s = a - l(leg.start);
        let mend = leg.mend.map(l) * (one - s / l(leg.length));
        match leg.form {
            Form::Line { from, dir } => {
                let ws = ws.map(|w| match self.carry {
                    // Carried to the leg's start; a line turns it no further.
                    Carry::Minimising => apply(&leg.before, w),
                    Carry::Parallel { .. } | Carry::ParallelAboutNormal { .. } => w,
                    Carry::Upright { along } => upright(&self.upright0, dir.map(l), along, w),
                });
                (from.map(l) + dir.map(l) * s + mend, ws)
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
                let ws = match self.carry {
                    Carry::Minimising => {
                        let ws = ws.map(|w| rotate(n, sp, cp, apply(&leg.before, w)));
                        if rise == 0.0 {
                            ws
                        } else {
                            let (ss, cs) = (l(-rise / c) * phi).sin_cos();
                            ws.map(|w| rotate(t, ss, cs, w))
                        }
                    }
                    Carry::Parallel { .. } | Carry::ParallelAboutNormal { .. } => ws,
                    Carry::Upright { along } => ws.map(|w| upright(&self.upright0, t, along, w)),
                };
                (p + mend, ws)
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
/// [`PathMotion::tangent_along`]), a screw's read off its unit tangent and widened to hold
/// each reading of it with its rounding.
fn tangent_range(legs: &[Leg], d: Vec3) -> [(f64, f64); 2] {
    let mut lo = (f64::INFINITY, 0.0);
    let mut hi = (f64::NEG_INFINITY, 0.0);
    let mut take = |v: f64, at: f64, gap: f64| {
        if v - gap < lo.0 {
            lo = (v - gap, at);
        }
        if v + gap > hi.0 {
            hi = (v + gap, at);
        }
    };
    for leg in legs {
        match leg.form {
            Form::Line { dir, .. } => take(dir.dot(d), leg.start, 0.0),
            Form::Screw {
                axis,
                radial,
                rise,
                c,
                ..
            } => {
                // The unit tangent `(n x r(phi) + n rise) / c_perp`, `n x r(phi) = (n x r0) cos
                // phi + (n x (n x r0)) sin phi`, read off the double cross (PF5873 t2 zzJQ,
                // zzKF): `r0`'s rounded part along `n` (of the order of `u` times the centre's
                // distance along a tilted axis) drops out of the crosses, and `c_perp =
                // hypot(|n x r0|, rise)` is the transverse radius's. Three readings stand
                // within `gap` of it: the frame's unit tangent (`frames.rs`, the same crosses
                // normalised), the definition's `(n x r + n rise) / c` (`c` taken with the
                // part along `n`: the same numerator over a larger length, `(c - c_perp) /
                // c_perp` of the read away), and the points' derivative, which carries the
                // part along `n` (`|r0 . n| |n . d| / c` more); and every read's own
                // rounding, the crosses' and `c_perp`'s, within `gamma(10)` of `(2 |r0| +
                // |rise|) |d| / c_perp`.
                let nr = axis.cross(radial);
                let a = nr.dot(d);
                let b = axis.cross(nr).dot(d);
                let k = rise * axis.dot(d);
                let c_perp = fmath::hypot(nr.length(), rise);
                if c_perp.is_nan() || c_perp <= 0.0 {
                    take(-d.length(), leg.start, f64::INFINITY);
                    continue;
                }
                let at = |phi: f64| {
                    let (s, co) = fmath::sin_cos(phi);
                    (a * co + b * s + k) / c_perp
                };
                let size = (a.abs() + b.abs() + k.abs()) / c_perp;
                let dl = d.length();
                let gap = ((radial.dot(axis) * axis.dot(d)).abs() / c
                    + (c - c_perp).abs() / c_perp * size
                    + gamma(10) * (2.0 * radial.length() + rise.abs()) * dl / c_perp
                    + gamma(4) * size)
                    * (1.0 + gamma(4));
                // The angle the definition reaches: its next station is the rounded sum
                // `start + length` (`frames.rs`, the last the path's length), from which it
                // takes `start` again, which may run past `length` (t2 zzKR: a long line
                // then an arc read past its quarter turn); the nominal end where the sum
                // rounds down. Both ends are read, the turning points over the longer.
                let station = (leg.start + leg.length) - leg.start;
                let end = leg.length.max(station) / c;
                take(at(0.0), leg.start, gap);
                take(at(leg.length / c), leg.start + leg.length, gap);
                take(at(end), leg.start + leg.length, gap);
                // The turning points: phi = atan2(b, a) + j pi.
                let first = fmath::atan2(b, a);
                let turns = (end / PI).ceil();
                let mut j = -1.0;
                while j <= turns + 1.0 {
                    let phi = first + j * PI;
                    if phi > 0.0 && phi < end {
                        take(at(phi), leg.start + phi * c, gap);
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
    /// The motion's frames over the stretches of `u` the rows have asked for ([`rows`]).
    framed: rows::Kept,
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
        let (joints, kinks) = motion_joints(motion);
        Self {
            profile,
            motion,
            over,
            breaks: [inside(joints, u), inside(profile_breaks(profile), v)],
            kinks: inside(kinks, u),
            framed: rows::Kept::default(),
        }
    }
}

/// `profile` carried by `motion`: its point and partials to order 2 over every `(u, v)` in
/// `uv`, certified, from the definition cut at its breaks (the fit's own enclosures,
/// [`crate::approximate::jet_of`]); `None` where a part is not enclosed.
pub(super) fn defining_jet(
    profile: &Profile,
    motion: &Motion,
    uv: Extent2d,
) -> Option<crate::patch::Jet> {
    approximate::jet_of(&Source::new(profile, motion, uv), uv)
}

/// A motion's joints in `u` (a path's pieces', a screw's inner stations) and those of them
/// where `S_u` steps ([`SurfaceFn::kinks`]), increasing.
pub(super) fn motion_joints(motion: &Motion) -> (Vec<f64>, Vec<f64>) {
    match motion {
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

    /// The definition's box jet run to order 2: the coefficients of order 3's, which are worked
    /// out from no higher ones.
    // perf: under half the products of the order 3 jet (row PF7143)
    fn partials2_over(&self, u: Ivl, v: Ivl) -> SurfaceJet<[Ivl; 3], 2> {
        BoxJet::partials(&self.eval(BoxJet::<3>::variable(u, 0), BoxJet::<3>::variable(v, 1)))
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
        // The generator's piece is the middle's. Between two neighbouring floats the middle can
        // round to `hi`, a break's next piece: `lo`'s is the one that holds the range.
        let mid = lo + (hi - lo) / 2.0;
        let g = self.profile.point(v, if mid < hi { mid } else { lo });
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
/// [`ProceduralError::Fit`] over the fit's refusals (a definition not finite on the domain), its
/// budget's end and its stop.
pub(super) fn fit(
    profile: &Profile,
    motion: &Motion,
    m: &PathMotion,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(NurbsSurface<3>, f64, Ended), ProceduralError> {
    let (u, v) = (m.turn(), profile.range);
    let over = Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max())
        .ok_or(ProceduralError::NotFinite)?;
    fit_over(profile, motion, over, m.aim(), NET_ALONG, budget, stop)
}

/// The certified distance of a given `net` from `profile` carried by `motion` (the path motion
/// `m`), on the net's own cells cut at the definition's breaks: the certificate [`fit`] accepts
/// its own net by (the control rows' where they apply, [`rows`]), without the search (row PF4175: a record's net proved on read), deciding
/// each cell against `within`. A net whose domain is not the sweep's box to the bit is
/// [`ProceduralError::NotAsStated`] with an infinite bound.
///
/// # Errors
///
/// That, and [`ProceduralError::Fit`] over the certificate's refusals.
pub(super) fn net_bound(
    profile: &Profile,
    motion: &Motion,
    m: &PathMotion,
    net: &NurbsSurface<3>,
    within: f64,
) -> Result<NetBound, ProceduralError> {
    let (u, v) = (m.turn(), profile.range);
    let over = Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max())
        .ok_or(ProceduralError::NotFinite)?;
    let have = net.domain();
    let same = [
        (have.min().x, over.min().x),
        (have.min().y, over.min().y),
        (have.max().x, over.max().x),
        (have.max().y, over.max().y),
    ]
    .iter()
    .all(|(a, b)| a.to_bits() == b.to_bits());
    if !same {
        return Err(ProceduralError::NotAsStated {
            stated: within,
            bound: f64::INFINITY,
        });
    }
    let source = Source::new(profile, motion, over);
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    // the certificate a fit of this definition takes (row PF4175), decided from the
    // definition and the net's degree
    if rows::applies(profile, motion, net.degree(ParamAxis::U)) {
        approximate::net_judged_by_pieces(&source, net, within, budget, stop)
    } else {
        approximate::net_bound(&source, net, within, budget, stop)
    }
    .map_err(ProceduralError::Fit)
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
/// corner's window), within `budget` until `stop`.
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
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(NurbsSurface<3>, f64, Ended), ProceduralError> {
    // A line's sweep is affine in `v` (`S(u, v)` is `R(a) k(a)` applied to a point affine in
    // `v`; a screw turns and lifts a point affine in `v` by maps affine in it): degree 1
    // across holds it exactly, as the pin's skin of lines does (SD141).
    let across = match profile.shape {
        Shape::Closed(super::Closed::Line { .. }) => 1,
        _ => 3,
    };
    let source = Source::new(profile, motion, over);
    let aim = SurfaceAim {
        within,
        degrees: (along, across),
    };
    // The certificate is decided from the definition before any fit: a polynomial profile or a
    // conic on a path is bounded by its control rows ([`rows`], rows PF4175 and PF8132),
    // anything else by the interval branch and bound.
    let fit = if rows::applies(profile, motion, along) {
        approximate_by_pieces(&source, &aim, budget, stop)
    } else {
        approximate(&source, &aim, budget, stop)
    }
    .map_err(ProceduralError::Fit)?;
    Ok((fit.surface, fit.bound.value(), fit.ended))
}

mod rows;
#[cfg(test)]
mod tests;
