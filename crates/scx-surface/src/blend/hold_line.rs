// Written for solidcorex. Apache-2.0.
//! A round held on an edge ([`HoldLine`], issue #4362): a ball tangent to one support, the kept
//! one, and touching a sharp edge, its radius whatever those two leave it.
//!
//! The kept support's rail, the edge and the spine share one parameter. At `t` the ball touches
//! the kept support at `K`, the rail's point, with `m` the unit normal there towards the ball, and
//! the edge at `P`. Its centre is `K + r m`, as far from `P`:
//!
//! ```text
//! r = |P - K|^2 / (2 (P - K) . m)
//! ```
//!
//! That ball passes through `P` for any pair of `K` and `P`. It rolls on the edge only where its
//! centre also lies in the plane square to the edge at `P`; a rail and an edge whose parameters
//! are shifted against each other fail that, and are refused ([`HoldLineError::NotSquare`]). So is
//! a ball the edge bends into beside `P` ([`HoldLineError::EdgeInside`]).
//!
//! **Not asked**: whether the ball runs into a face that meets at the edge, into any other face, or
//! into the edge farther on. Who builds a body with such a face has to prove that, or record it as
//! owed; no operation builds one yet.
//!
//! The section at `t` is controlled by [`HoldLine::section`]:
//!
//! - [`HoldSection::Envelope`] (the default for newly built held rounds): the shorter arc of the
//!   rolling-ball envelope's **characteristic circle** on the ball, where the plane
//!   `(X - C) . C' + r r' = 0` cuts the sphere `|X - C| = r`:
//!
//!   ```text
//!   O_section = C - (r r' / |C'|) c_hat,    rho_section = r sqrt(1 - (r' / |C'|)^2)
//!   ```
//!
//!   with `c_hat = C' / |C'|`. Where the radius is constant (`r' = 0`) this reduces to the shorter
//!   great arc about `C` of radius `r`. Where the ball's path has a corner (disagreeing one-sided
//!   sections) the station is refused with [`HoldLineError::PathCorner`]; where no real section
//!   circle exists it is refused with [`HoldLineError::NoSection`]; where the shorter arc is on
//!   the other side from one station read to the next it is refused with
//!   [`HoldLineError::NoArc`], which says nothing of the stretch between them. Whether
//!   neighbouring balls fold over one another is still not decided here.
//! - [`HoldSection::GreatCircle`]: the shorter great arc of the ball from `K` to `P`, preserved
//!   for faces saved under format versions 41 and 42 so previously saved records read back with
//!   their original shape and keep it when rewritten.
//!
//! **Sensitivity note:** where the ball's centre hardly moves relative to the edge's speed
//! (`|C'| << |P'|`), the characteristic plane `(X - C) . C' + r r' = 0` is sensitive to small
//! perturbations in the contact curve, which can tilt the section noticeably even for a small
//! radius variation. A section whose plane misses either contact by more than 1e-5 mm is refused
//! ([`HoldLineError::NoSection`]), however slowly the centre moves. Only a ball that stands still
//! has no such plane, and there the section is the great arc. It stands still if at every station
//! of the run its centre and its radius are the same, and neither changes at any rate, all to the
//! rounding of the numbers they are made of. That is asked component by component: a large
//! coordinate across the motion, or an uncertain radius, hides no motion of the contact. Where in
//! doubt the ball counts as moving, so one that stops for an instant only, or drifts by next to
//! nothing, is refused there.
//!
//! Such a blend is no blend of two tangent supports ([`Blend::two_sided`]): what solves, fits,
//! offsets or recognises those refuses it, or has no answer for it. Its net is made elsewhere and
//! measured against those arcs at samples on each of its spans ([`BlendNet::from_hold_line`]), and
//! the stations are asked at 65 places. With [`HoldSection::Envelope`] both also read the spans of
//! the edge and of the kept rail that end between two of those places. All of these are samples:
//! nothing is proved between them.
//!
//! [`BlendNet::from_hold_line`]: super::BlendNet::from_hold_line

use core::fmt;
use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::net::SAMPLE_V;
use super::{Blend, BlendError, NetError, Section, Size, Support};

#[cfg(test)]
mod tests;

/// How far apart, in millimetres, two places of a hold line that should be one may be: the centre
/// and the plane square to the edge, the edge and the other support's rail.
const WITHIN: f64 = 1e-5;

/// How far apart, as a part of it, the stated least radius and the one read may be: rounding.
const ROUNDING: f64 = 1e-12;

/// The rounding of one number of a held ball, as a part of the terms it is the sum of: an allowance
/// for what may be left of no motion at all, no proved bound.
const AT_REST: f64 = 16.0 * f64::EPSILON;

/// How many parts of the edge's run [`Blend::least_hold_radius`] reads, at their ends.
const PARTS: u32 = 64;

/// The least sine, of an angle between two directions, that gives them a plane or a side.
const LEAST_SINE: f64 = 1e-6;

/// Which circle on each rolling ball defines the section of a round held on an edge
/// ([`HoldLine::section`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum HoldSection {
    /// The shorter great arc on the ball between the two contacts (format versions 41 and 42;
    /// preserved when older saved faces are read and rewritten).
    GreatCircle,
    /// The shorter arc of the rolling-ball envelope's characteristic circle
    /// `(X - C) . C' + r r' = 0` on the ball (default for newly built held rounds, format 43+).
    #[default]
    Envelope,
}

/// The edge a round is held on, and which of the blend's supports it stays tangent to
/// ([`Blend::with_hold_line`]).
#[derive(Debug, Clone, PartialEq)]
pub struct HoldLine {
    /// The support the ball is tangent to, 0 or 1. The other one is the face the round is
    /// too wide for, between the picked edge and the edge held: its rail is the held edge's own
    /// curve on it, and the ball is not tangent to it. Only that the rail lies on the edge is asked, which is true of
    /// the face beyond the edge too.
    pub kept_support: usize,
    /// The edge's curve, which is the blend's spine too.
    pub cliff_curve: Curve,
    /// The edge's run on `cliff_curve`, the lower parameter first.
    pub cliff_span: [f64; 2],
    /// The least of the radii read along `cliff_span` ([`Blend::least_hold_radius_for`] with
    /// [`Self::section`]), to rounding: above zero. Between the stations the ball may be smaller.
    pub min_effective_r: Length,
    /// Which section circle on each ball defines the round ([`HoldSection::Envelope`] for new
    /// builds; [`HoldSection::GreatCircle`] for records saved under format versions 41–42).
    pub section: HoldSection,
}

/// The ball and section circle of a round held on an edge, at one parameter
/// ([`Blend::hold_line_station`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HoldLineEval {
    /// Where the ball touches the kept support, in its parameters.
    pub kept_uv: Point2,
    /// Where the ball touches the kept support.
    pub kept_point: Point3,
    /// Where the ball touches the edge.
    pub cliff_point: Point3,
    /// The ball's centre.
    pub center: Point3,
    /// The ball's radius, in millimetres.
    pub effective_r: f64,
    /// Rate of change of the ball's radius along the spine parameter, `r'(t)`, or `None` for
    /// [`HoldSection::GreatCircle`] where no envelope rate is computed.
    pub effective_r_deriv: Option<f64>,
    /// Velocity of the ball's centre along the spine parameter, `C'(t)`, or `None` for
    /// [`HoldSection::GreatCircle`] where no envelope rate is computed.
    pub center_deriv: Option<Vec3>,
    /// Centre of the section circle on the ball (`C - (r r' / |C'|) c_hat` for
    /// [`HoldSection::Envelope`], `C` for [`HoldSection::GreatCircle`]).
    pub section_center: Point3,
    /// Radius of the section circle in millimetres (`r sqrt(1 - (r' / |C'|)^2)` for
    /// [`HoldSection::Envelope`], `r` for [`HoldSection::GreatCircle`]).
    pub section_radius: f64,
    /// Unit normal of the section circle's plane, oriented so the shorter arc from `kept_point` to
    /// `cliff_point` turns positively about it.
    pub section_normal: Vec3,
}

impl HoldLineEval {
    /// Evaluates the section arc at normalized fraction `v` in `[0, 1]`, with `0` at `kept_point`
    /// and `1` at `cliff_point`.
    ///
    /// Returns `None` if `v` is outside `[0, 1]` or the contacts leave no shorter arc.
    #[must_use]
    pub fn point_at(&self, v: f64) -> Option<Point3> {
        if !(0.0..=1.0).contains(&v) {
            return None;
        }
        let arc = HeldArc::of(self)?;
        let angle = v * arc.turn;
        let dir = arc.axes[0] * fmath::cos(angle) + arc.axes[1] * fmath::sin(angle);
        let p = arc.centre + dir * arc.radius;
        p.is_finite().then_some(p)
    }
}

/// Why a blend is not held on an edge, or a net is not such a blend's.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum HoldLineError {
    /// The blend is held on no edge.
    NoHoldLine,
    /// The kept support is neither 0 nor 1.
    Support {
        /// The one given.
        kept: usize,
    },
    /// The blend is not a circular section of one size: no single ball's round.
    NotARound,
    /// The blend's spine is not the edge's curve alone, or a support is rolled off its face or
    /// cut at a knot line.
    Form,
    /// The edge's run is not finite, not ascending, leaves its curve, or goes round a closed one
    /// more than once.
    Span {
        /// The run given.
        span: [f64; 2],
    },
    /// The parameter is not in the edge's run.
    Outside {
        /// The parameter.
        t: f64,
    },
    /// The edge or the kept support has no finite point, no direction, or no single normal.
    NoFrame {
        /// The parameter.
        t: f64,
    },
    /// The other support's rail is not on the edge.
    RailOffEdge {
        /// The parameter.
        t: f64,
        /// How far off it is, in millimetres.
        by: f64,
    },
    /// The edge is not on the ball's side of the kept support, so no ball touches both.
    Behind {
        /// The parameter.
        t: f64,
    },
    /// The ball through both points does not roll on the edge: its centre is off the plane square
    /// to it.
    NotSquare {
        /// The parameter.
        t: f64,
        /// How far off it is, in millimetres.
        by: f64,
    },
    /// The edge bends into the ball beside the point it touches.
    EdgeInside {
        /// The parameter.
        t: f64,
    },
    /// The envelope equation `(X - C) . C' + r r' = 0` yields no real section circle on the ball
    /// (`|r'(t)| >= |C'(t)|`), or one whose plane misses a contact by more than 1e-5 mm:
    /// where the centre hardly moves, an edge a little off square tilts the plane that far.
    NoSection {
        /// The parameter.
        t: f64,
    },
    /// The ball's path has a corner at `t` (for example a curvature jump on the kept support or a
    /// corner in the contact rail), so the two one-sided section circles disagree.
    PathCorner {
        /// The parameter.
        t: f64,
    },
    /// The two contacts are one point or opposite on the section circle, or the shorter arc jumps
    /// to the opposite side across 180 degrees.
    NoArc {
        /// The parameter.
        t: f64,
    },
    /// The least radius stated is not the one read.
    LeastRadius {
        /// The one stated, in millimetres.
        stated: f64,
        /// The one read, in millimetres.
        read: f64,
    },
    /// The net does not run over the blend's run by 0 to 1 across.
    NetRun,
    /// The net is farther from the round than its tolerance at a sample, or turns back across its
    /// section there.
    NetOff {
        /// The sample: the parameter along the edge, then the one across.
        at: [f64; 2],
        /// How far off it is, in millimetres.
        by: f64,
    },
    /// The budget ran out before every station was read.
    Exhausted(Exhausted),
    /// The caller's stop flag was set.
    Stopped,
}

impl HoldLineError {
    /// The cause's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Exhausted(e) => e.kind(),
            Self::Stopped => ErrorKind::Cancelled,
            _ => ErrorKind::Refused,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoHoldLine => "hold_line_none",
            Self::Support { .. } => "hold_line_support",
            Self::NotARound => "hold_line_not_a_round",
            Self::Form => "hold_line_form",
            Self::Span { .. } => "hold_line_span",
            Self::Outside { .. } => "hold_line_outside",
            Self::NoFrame { .. } => "hold_line_no_frame",
            Self::RailOffEdge { .. } => "hold_line_rail_off_edge",
            Self::Behind { .. } => "hold_line_behind",
            Self::NotSquare { .. } => "hold_line_not_square",
            Self::EdgeInside { .. } => "hold_line_edge_inside",
            Self::NoSection { .. } => "hold_line_no_section",
            Self::PathCorner { .. } => "hold_line_path_corner",
            Self::NoArc { .. } => "hold_line_no_arc",
            Self::LeastRadius { .. } => "hold_line_least_radius",
            Self::NetRun => "hold_line_net_run",
            Self::NetOff { .. } => "hold_line_net_off",
            Self::Exhausted(e) => e.name(),
            Self::Stopped => "stopped",
        }
    }
}

impl fmt::Display for HoldLineError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoHoldLine => f.write_str("the blend is held on no edge"),
            Self::Support { kept } => write!(f, "support {kept} is neither 0 nor 1"),
            Self::NotARound => f.write_str("only a round of one size is held on an edge"),
            Self::Form => f.write_str(
                "a round held on an edge has the edge's curve for its spine and two whole supports",
            ),
            Self::Span { span: [a, b] } => {
                write!(f, "the edge has no run from {a} to {b} on its curve")
            }
            Self::Outside { t } => write!(f, "t = {t} is past the edge's run"),
            Self::NoFrame { t } => write!(
                f,
                "the edge has no direction or the kept support no single normal at t = {t}"
            ),
            Self::RailOffEdge { t, by } => write!(
                f,
                "the other support's rail is {by} mm off the edge at t = {t}"
            ),
            Self::Behind { t } => {
                write!(
                    f,
                    "no ball touches the kept support and the edge at t = {t}"
                )
            }
            Self::NotSquare { t, by } => write!(
                f,
                "the ball's centre is {by} mm off the plane square to the edge at t = {t}"
            ),
            Self::EdgeInside { t } => write!(f, "the edge bends into the ball at t = {t}"),
            Self::NoSection { t } => {
                write!(f, "the ball has no real envelope section at t = {t}")
            }
            Self::PathCorner { t } => {
                write!(f, "the ball's path has a corner at t = {t}")
            }
            Self::NoArc { t } => write!(
                f,
                "the ball's two contacts leave no shorter arc between them at t = {t}"
            ),
            Self::LeastRadius { stated, read } => write!(
                f,
                "the least radius is stated as {stated} mm and read as {read} mm"
            ),
            Self::NetRun => f.write_str("the net does not run over the blend, from 0 to 1 across"),
            Self::NetOff { at: [t, v], by } => {
                write!(f, "the net is {by} mm off the round at t = {t}, {v} across")
            }
            Self::Exhausted(e) => e.fmt(f),
            Self::Stopped => f.write_str("stopped"),
        }
    }
}

impl core::error::Error for HoldLineError {}

/// The section at one station: the shorter arc from the kept contact to the edge.
struct HeldArc {
    /// Its contacts, the kept one first.
    ends: [Point3; 2],
    centre: Point3,
    radius: f64,
    /// Unit, from the section centre to the first contact; square to it towards the second;
    /// and the section plane normal.
    axes: [Vec3; 3],
    /// The angle between the contacts along the section circle.
    turn: f64,
}

impl HeldArc {
    /// `None` where the contacts give no arc ([`HoldLineError::NoArc`]).
    fn of(s: &HoldLineEval) -> Option<Self> {
        if s.center_deriv.is_none() {
            return Self::great(s);
        }
        let r = s.section_radius;
        if !r.is_finite() || r <= 0.0 {
            return None;
        }
        let z = s.section_normal.normalized()?.as_vec();
        let inv_r = 1.0 / r;
        let from_k = (s.kept_point - s.section_center) * inv_r;
        let from_p = (s.cliff_point - s.section_center) * inv_r;
        let x = (from_k - z * from_k.dot(z)).normalized()?.as_vec();
        let y = z.cross(x);
        let to_in_plane = from_p - z * from_p.dot(z);
        let tx = to_in_plane.dot(x);
        let ty = to_in_plane.dot(y);
        let len = fmath::hypot(tx, ty);
        if !len.is_finite() || len <= LEAST_SINE {
            return None;
        }
        let sine = ty / len;
        let cosine = tx / len;
        if !sine.is_finite() || sine <= LEAST_SINE {
            return None;
        }
        Some(Self {
            ends: [s.kept_point, s.cliff_point],
            centre: s.section_center,
            radius: r,
            axes: [x, y, z],
            turn: fmath::atan2(sine, cosine),
        })
    }

    /// The great arc of a [`HoldSection::GreatCircle`] station, in the steps versions 41 and 42 of
    /// the format read it in: a saved net may lie exactly its tolerance off, and is then within it
    /// to the last bit only so.
    fn great(s: &HoldLineEval) -> Option<Self> {
        let r = s.effective_r;
        let x = (s.kept_point - s.center) * (1.0 / r);
        let to = (s.cliff_point - s.center) * (1.0 / r);
        let z = x.cross(to);
        let sine = z.length();
        if sine.is_nan() || sine <= LEAST_SINE {
            return None;
        }
        let z = z * (1.0 / sine);
        Some(Self {
            ends: [s.kept_point, s.cliff_point],
            centre: s.center,
            radius: r,
            axes: [x, z.cross(x), z],
            turn: fmath::atan2(sine, x.dot(to)),
        })
    }

    /// How far `p` is from the arc, and the angle it stands at from the first contact.
    fn place(&self, p: Point3) -> (f64, f64) {
        let d = p - self.centre;
        let [x, y, z] = self.axes.map(|a| d.dot(a));
        let mut angle = fmath::atan2(y, x);
        // the cut is opposite the arc's middle, so no place near the arc is at it
        if angle < 0.5 * self.turn - core::f64::consts::PI {
            angle += 2.0 * core::f64::consts::PI;
        }
        let off = if (0.0..=self.turn).contains(&angle) {
            let flat = (x * x + y * y).sqrt() - self.radius;
            (flat * flat + z * z).sqrt()
        } else {
            let [a, b] = self.ends.map(|e| (p - e).length());
            a.min(b)
        };
        (off, angle)
    }
}

/// Whether `by` is no more than `most`; a distance that is no number is not.
fn is_within(by: f64, most: f64) -> bool {
    by <= most
}

/// Dimensionless unit normal of the great circle through `kept_point` and `cliff_point` on the
/// ball `(center, effective_r)`. Returns the zero vector if the contacts are coincident or
/// antipodal within [`LEAST_SINE`].
fn great_circle_normal(
    kept_point: Point3,
    cliff_point: Point3,
    center: Point3,
    effective_r: f64,
) -> Vec3 {
    let inv_r = 1.0 / effective_r;
    let x = (kept_point - center) * inv_r;
    let to = (cliff_point - center) * inv_r;
    let z = x.cross(to);
    let sine = z.length();
    if sine.is_finite() && sine > LEAST_SINE {
        z * (1.0 / sine)
    } else {
        Vec3::new(0.0, 0.0, 0.0)
    }
}

/// The ball of `kept` and the edge at `t`, before its rolling is asked.
#[derive(Clone, Copy)]
struct Ball {
    kept_uv: Point2,
    kept_point: Point3,
    cliff_point: Point3,
    /// The kept support's unit normal towards the ball.
    m: Vec3,
    /// From the kept contact to the edge's.
    d: Vec3,
    /// `d` along `m`.
    rise: f64,
    effective_r: f64,
    center: Point3,
}

impl Ball {
    /// The one through `cliff_point`, the edge's point at `t`.
    fn at(kept: &Support, cliff_point: Point3, t: f64) -> Result<Self, HoldLineError> {
        let no_frame = HoldLineError::NoFrame { t };
        let kept_uv = kept.rail().point(t);
        if !(cliff_point.is_finite() && kept_uv.is_finite()) {
            return Err(no_frame);
        }
        let kept_point = kept.surface().point(kept_uv);
        if !kept_point.is_finite() {
            return Err(no_frame);
        }
        let m = normal(kept, kept_uv).ok_or(no_frame)?;
        let d = cliff_point - kept_point;
        let long = d.length();
        if is_within(long, WITHIN) {
            return Err(HoldLineError::NoArc { t });
        }
        let rise = d.dot(m);
        if is_within(rise, LEAST_SINE * long) {
            return Err(HoldLineError::Behind { t });
        }
        let effective_r = long * long / (2.0 * rise);
        let center = kept_point + m * effective_r;
        if !(effective_r.is_finite() && center.is_finite()) {
            return Err(HoldLineError::Behind { t });
        }
        Ok(Self {
            kept_uv,
            kept_point,
            cliff_point,
            m,
            d,
            rise,
            effective_r,
            center,
        })
    }
}

/// The sizes of the components of `v`.
fn sizes(v: Vec3) -> Vec3 {
    v.map(f64::abs)
}

/// The sizes of the terms each component of a cross product is made of, from those of its factors.
fn cross_sizes(a: Vec3, b: Vec3) -> Vec3 {
    Vec3::new(
        a.y * b.z + a.z * b.y,
        a.z * b.x + a.x * b.z,
        a.x * b.y + a.y * b.x,
    )
}

/// Whether no component of `v` is larger than that of `most`.
fn is_within_each(v: Vec3, most: Vec3) -> bool {
    is_within(v.x.abs(), most.x) && is_within(v.y.abs(), most.y) && is_within(v.z.abs(), most.z)
}

/// How a ball moves on one side of its station, and how far rounding may set its numbers off.
#[derive(Clone, Copy)]
struct Motion {
    r_deriv: f64,
    c_deriv: Vec3,
    /// Neither the rate of the centre nor that of the radius is more than its own rounding.
    is_still: bool,
    /// The rounding of the centre, component by component, and of the radius, in millimetres.
    center_off: Vec3,
    r_off: f64,
}

impl Motion {
    /// That of `ball` on `side` of `t`, where the edge has the speed `edge_speed`, its run `span`.
    fn at(
        kept: &Support,
        ball: &Ball,
        edge_speed: Vec3,
        side: Approach,
        t: f64,
        [lo, hi]: [f64; 2],
    ) -> Result<Self, HoldLineError> {
        let Ball {
            kept_uv,
            kept_point,
            cliff_point,
            m,
            d,
            rise,
            effective_r,
            center,
        } = *ball;
        let no_frame = HoldLineError::NoFrame { t };
        let uv_d = kept.rail().jet::<1>(t, side).d[0];
        if !uv_d.is_finite() {
            return Err(no_frame);
        }
        let sign_t = if side == Approach::Above { 1.0 } else { -1.0 };
        let surf_side = [
            if sign_t * uv_d.x >= 0.0 {
                Approach::Above
            } else {
                Approach::Below
            },
            if sign_t * uv_d.y >= 0.0 {
                Approach::Above
            } else {
                Approach::Below
            },
        ];
        let sj = kept.surface().jet::<2>(kept_uv, surf_side);
        let su = sj.get(1, 0).ok_or(no_frame)?;
        let sv = sj.get(0, 1).ok_or(no_frame)?;
        let suu = sj.get(2, 0).ok_or(no_frame)?;
        let suv = sj.get(1, 1).ok_or(no_frame)?;
        let svv = sj.get(0, 2).ok_or(no_frame)?;
        if !(su.is_finite()
            && sv.is_finite()
            && suu.is_finite()
            && suv.is_finite()
            && svv.is_finite())
        {
            return Err(no_frame);
        }

        let k_deriv = su * uv_d.x + sv * uv_d.y;
        let raw_n = su.cross(sv);
        let n_len = raw_n.length();
        if !n_len.is_finite() || n_len <= 0.0 {
            return Err(no_frame);
        }
        let n_hat = raw_n * (1.0 / n_len);
        let su_deriv = suu * uv_d.x + suv * uv_d.y;
        let sv_deriv = suv * uv_d.x + svv * uv_d.y;
        let raw_n_deriv = su_deriv.cross(sv) + su.cross(sv_deriv);
        let m_deriv = (raw_n_deriv - n_hat * raw_n_deriv.dot(n_hat)) * (kept.side().sign() / n_len);

        let from = cliff_point - center;
        let r_deriv = (from.dot(edge_speed - k_deriv) - effective_r * d.dot(m_deriv)) / rise;
        let c_deriv = k_deriv + m * r_deriv + m_deriv * effective_r;
        if !(r_deriv.is_finite() && c_deriv.is_finite()) {
            return Err(no_frame);
        }

        // From here on the roundings, each from the sizes of the terms of its own number. A size
        // in one component has no say in another, unless the frames turn the one into the other.
        let (su_s, sv_s, m_s, d_s) = (sizes(su), sizes(sv), sizes(m), sizes(d));
        let (du, dv) = (uv_d.x.abs(), uv_d.y.abs());
        let k_s = sizes(kept_point.to_vec()) + su_s * kept_uv.x.abs() + sv_s * kept_uv.y.abs();
        let p_s = sizes(cliff_point.to_vec());
        let k_off = k_s * AT_REST;
        let p_off = p_s * AT_REST;
        let m_off = (m_s + cross_sizes(su_s, sv_s) * (1.0 / n_len)) * AT_REST;
        let d_off = k_off + p_off;
        let rise_off = m_s.dot(d_off) + d_s.dot(m_off) + AT_REST * d_s.dot(m_s);
        let r_off = (d_s.dot(d_off) + effective_r * rise_off) / rise + AT_REST * effective_r;
        let center_off = k_off + m_s * r_off + m_off * effective_r;

        let k_deriv_s = su_s * du + sv_s * dv;
        let su_deriv_s = sizes(suu) * du + sizes(suv) * dv;
        let sv_deriv_s = sizes(suv) * du + sizes(svv) * dv;
        let raw_n_deriv_s = cross_sizes(su_deriv_s, sv_s) + cross_sizes(su_s, sv_deriv_s);
        let m_deriv_s = (raw_n_deriv_s + m_s * raw_n_deriv_s.dot(m_s)) * (1.0 / n_len);
        // The centre's way along the kept face, `C'` without `m r'`: the radius' rate, known far
        // less well, has no say in it, however the part is turned.
        let slide = k_deriv + m_deriv * effective_r;
        let slide_off = (k_deriv_s + m_deriv_s * effective_r) * AT_REST + sizes(m_deriv) * r_off;
        let speed_s = sizes(edge_speed);
        // the edge's rate is a difference of its places over the run
        let speed_off = (speed_s + p_s * (1.0 / (hi - lo)) + k_deriv_s) * AT_REST;
        let r_deriv_off = ((p_off + center_off).dot(sizes(edge_speed - k_deriv))
            + sizes(from).dot(speed_off)
            + r_off * d.dot(m_deriv).abs()
            + effective_r * (d_off.dot(sizes(m_deriv)) + AT_REST * d_s.dot(m_deriv_s))
            + r_deriv.abs() * rise_off)
            / rise;
        Ok(Self {
            r_deriv,
            c_deriv,
            is_still: is_within_each(slide, slide_off)
                && is_within(r_deriv.abs(), r_deriv_off)
                && is_within(c_deriv.length() * (hi - lo), WITHIN)
                && is_within(r_deriv.abs() * (hi - lo), WITHIN),
            center_off,
            r_off,
        })
    }
}

/// The sides of `t` on which the run `[lo, hi]` goes on.
fn run_sides(t: f64, [lo, hi]: [f64; 2]) -> impl Iterator<Item = Approach> {
    [(Approach::Below, t != lo), (Approach::Above, t != hi)]
        .into_iter()
        .filter_map(|(side, goes_on)| goes_on.then_some(side))
}

/// Whether the balls `a` and `b` are one, to the rounding of both; never if they are more than two
/// places that should be one may be apart.
fn is_one_ball(a: (&Ball, &Motion), b: (&Ball, &Motion)) -> bool {
    let apart = a.0.center - b.0.center;
    let by = (a.0.effective_r - b.0.effective_r).abs();
    is_within_each(apart, a.1.center_off + b.1.center_off)
        && is_within(apart.length(), WITHIN)
        && is_within(by, (a.1.r_off + b.1.r_off).min(WITHIN))
}

/// What [`Rest`] has read of the run.
enum Run {
    Unread,
    /// The ball moves at a station, or is not the same one at all, or there is none at one of them.
    Moves,
    /// The one ball of every station.
    Still(Box<(Ball, Motion)>),
}

/// Whether the ball of `kept` and `edge` stands still over the edge's run `span`, for
/// [`HoldSection::Envelope`]. Read where a station's own rates leave it open, and once only; each of
/// its places is paid from `budget` and `stop` asked before it is read.
struct Rest<'a> {
    kept: &'a Support,
    edge: &'a Curve,
    span: [f64; 2],
    budget: &'a mut Budget,
    stop: &'a Stop,
    read: Run,
}

impl<'a> Rest<'a> {
    const fn new(
        kept: &'a Support,
        edge: &'a Curve,
        span: [f64; 2],
        budget: &'a mut Budget,
        stop: &'a Stop,
    ) -> Self {
        Self {
            kept,
            edge,
            span,
            budget,
            stop,
            read: Run::Unread,
        }
    }

    /// Asks the stop, then pays `work`.
    fn pay(&mut self, work: u64) -> Result<(), HoldLineError> {
        self.stop.check().map_err(|_| HoldLineError::Stopped)?;
        self.budget.charge(work).map_err(HoldLineError::Exhausted)
    }

    /// Whether `ball`, which moves by `motion`, is the one that stands still.
    fn holds(&mut self, ball: &Ball, motion: &Motion) -> Result<bool, HoldLineError> {
        if !motion.is_still {
            return Ok(false);
        }
        if matches!(self.read, Run::Unread) {
            self.read = self.over_the_run()?;
        }
        Ok(match &self.read {
            Run::Still(one) => is_one_ball((ball, motion), (&one.0, &one.1)),
            Run::Unread | Run::Moves => false,
        })
    }

    fn over_the_run(&mut self) -> Result<Run, HoldLineError> {
        let (kept, edge, span) = (self.kept, self.edge, self.span);
        let mut first: Option<(Ball, Motion)> = None;
        for t in places(knots_read(kept, edge, HoldSection::Envelope), span) {
            self.pay(1)?;
            // a place without a ball is named by the station that is asked there
            let Ok(ball) = Ball::at(kept, edge.point(t), t) else {
                return Ok(Run::Moves);
            };
            for side in run_sides(t, span) {
                let speed = edge.jet::<1>(t, side).d[0];
                let Ok(motion) = Motion::at(kept, &ball, speed, side, t, span) else {
                    return Ok(Run::Moves);
                };
                let (had, by) = first.get_or_insert((ball, motion));
                if !(motion.is_still && is_one_ball((&ball, &motion), (had, by))) {
                    return Ok(Run::Moves);
                }
            }
        }
        Ok(first.map_or(Run::Moves, |one| Run::Still(Box::new(one))))
    }
}

/// Analytic first-order envelope kinematics and section circle on one side of `t`.
#[derive(Clone, Copy)]
struct SideSection {
    r_deriv: f64,
    c_deriv: Vec3,
    section_center: Point3,
    section_radius: f64,
    section_normal: Vec3,
}

fn side_section(
    kept: &Support,
    ball: &Ball,
    edge_speed: Vec3,
    side: Approach,
    t: f64,
    rest: &mut Rest<'_>,
) -> Result<SideSection, HoldLineError> {
    let Ball {
        kept_point,
        cliff_point,
        effective_r,
        center,
        ..
    } = *ball;
    let motion = Motion::at(kept, ball, edge_speed, side, t, rest.span)?;
    let Motion {
        r_deriv, c_deriv, ..
    } = motion;

    let vc = c_deriv.length();
    let (section_center, section_radius, section_normal) = if rest.holds(ball, &motion)? {
        // every circle through the contacts is on the one ball, and none is marked
        let z = great_circle_normal(kept_point, cliff_point, center, effective_r);
        (center, effective_r, z)
    } else {
        let c_hat = c_deriv * (1.0 / vc);
        let s = r_deriv / vc;
        let one_minus_s2 = 1.0 - s * s;
        if !one_minus_s2.is_finite() || one_minus_s2 <= LEAST_SINE * LEAST_SINE {
            return Err(HoldLineError::NoSection { t });
        }
        let section_center = center - c_hat * (effective_r * s);
        let section_radius = effective_r * one_minus_s2.sqrt();
        if !(section_center.is_finite() && section_radius.is_finite() && section_radius > 0.0) {
            return Err(HoldLineError::NoSection { t });
        }
        // The plane misses the edge's point by how far the ball is off square, times `|P'| / |C'|`:
        // far, where the centre hardly moves. It misses the kept one by rounding, times the same.
        // Such a circle is not the one the contacts are on.
        for contact in [cliff_point, kept_point] {
            let miss = (contact - section_center).dot(c_hat).abs();
            if !is_within(miss, WITHIN) {
                return Err(HoldLineError::NoSection { t });
            }
        }
        let inv_sr = 1.0 / section_radius;
        let raw_cross =
            ((kept_point - section_center) * inv_sr).cross((cliff_point - section_center) * inv_sr);
        let section_normal = if raw_cross.dot(c_hat) < 0.0 {
            -c_hat
        } else {
            c_hat
        };
        (section_center, section_radius, section_normal)
    };

    Ok(SideSection {
        r_deriv,
        c_deriv,
        section_center,
        section_radius,
        section_normal,
    })
}

/// Compares the side the shorter section arc is on from one station read to the next, for
/// [`HoldSection::Envelope`]. The arc changes sides where its turn passes 180 degrees: its normal
/// turns over, and the centre's path does not. On a path that bends, both turn together; where the
/// ball runs back, the path turns over and the normal does not. Neither is refused.
///
/// It says nothing of what lies between two stations: an arc that changes sides twice between
/// them, or while the path bends by more than a right angle, is not seen.
#[derive(Default)]
struct ArcSideTracker {
    /// The station before: its unit section normal, and on which side of it the centre moves.
    before: Option<(Vec3, f64)>,
}

impl ArcSideTracker {
    fn check(
        &mut self,
        s: &HoldLineEval,
        section: HoldSection,
        t: f64,
    ) -> Result<(), HoldLineError> {
        if section == HoldSection::GreatCircle {
            return Ok(());
        }
        let normal = s.section_normal;
        let along = s.center_deriv.map_or(0.0, |c| normal.dot(c));
        if let Some((had, had_along)) = self.before {
            let bent = along * had_along > 0.0;
            if had.dot(normal) < 0.0 && !bent {
                return Err(HoldLineError::NoArc { t });
            }
        }
        self.before = Some((normal, along));
        Ok(())
    }
}

/// The ball of `kept` and the edge at `t` (module docs), `edge` its curve over `span`, the other
/// support `across` it, using `section`.
fn station(
    [kept, across]: [&Support; 2],
    edge: &Curve,
    span: [f64; 2],
    section: HoldSection,
    t: f64,
    rest: &mut Rest<'_>,
) -> Result<HoldLineEval, HoldLineError> {
    let [lo, hi] = span;
    if !(lo..=hi).contains(&t) {
        return Err(HoldLineError::Outside { t });
    }
    let no_frame = HoldLineError::NoFrame { t };
    let cliff_point = edge.point(t);
    let other = across.rail().point(t);
    if !(cliff_point.is_finite() && other.is_finite()) {
        return Err(no_frame);
    }
    let by = (across.surface().point(other) - cliff_point).length();
    if !is_within(by, WITHIN) {
        return Err(HoldLineError::RailOffEdge { t, by });
    }
    let ball = Ball::at(kept, cliff_point, t)?;
    let Ball {
        kept_uv,
        kept_point,
        effective_r,
        center,
        ..
    } = ball;
    // on each side of `t` the edge has: a corner of it is square to no one plane
    let mut chosen: Option<SideSection> = None;
    for side in run_sides(t, span) {
        let [speed, bend] = edge.jet::<2>(t, side).d;
        let along = speed.normalized().ok_or(no_frame)?.as_vec();
        let from = cliff_point - center;
        let by = from.dot(along).abs();
        if !is_within(by, WITHIN) {
            return Err(HoldLineError::NotSquare { t, by });
        }
        // half the second derivative of the squared distance from the centre: below zero, the
        // edge comes nearer than the radius beside its point
        let square = speed.dot(speed);
        if !is_within(-from.dot(bend), square * (1.0 + 1e-9)) {
            return Err(HoldLineError::EdgeInside { t });
        }
        if section == HoldSection::Envelope {
            let cur = side_section(kept, &ball, speed, side, t, rest)?;
            if let Some(prev) = chosen {
                let center_diff = (prev.section_center - cur.section_center).length();
                let radius_diff = (prev.section_radius - cur.section_radius).abs();
                let normal_diff = (prev.section_normal - cur.section_normal).length();
                if !is_within(center_diff, WITHIN)
                    || !is_within(radius_diff, WITHIN)
                    || (prev.section_normal.length() > 0.5
                        && cur.section_normal.length() > 0.5
                        && !is_within(normal_diff, LEAST_SINE))
                {
                    return Err(HoldLineError::PathCorner { t });
                }
            }
            chosen = Some(cur);
        }
    }
    match section {
        HoldSection::GreatCircle => {
            let section_normal = great_circle_normal(kept_point, cliff_point, center, effective_r);
            Ok(HoldLineEval {
                kept_uv,
                kept_point,
                cliff_point,
                center,
                effective_r,
                effective_r_deriv: None,
                center_deriv: None,
                section_center: center,
                section_radius: effective_r,
                section_normal,
            })
        }
        HoldSection::Envelope => {
            let ch = chosen.ok_or(no_frame)?;
            Ok(HoldLineEval {
                kept_uv,
                kept_point,
                cliff_point,
                center,
                effective_r,
                effective_r_deriv: Some(ch.r_deriv),
                center_deriv: Some(ch.c_deriv),
                section_center: ch.section_center,
                section_radius: ch.section_radius,
                section_normal: ch.section_normal,
            })
        }
    }
}

/// The unit normal of `kept` at `uv` towards the ball; `None` where there is none, or where the
/// pieces that meet there have different ones.
fn normal(kept: &Support, uv: Point2) -> Option<Vec3> {
    use Approach::{Above, Below};
    let mut all: Option<Vec3> = None;
    for side in [
        [Above, Above],
        [Above, Below],
        [Below, Above],
        [Below, Below],
    ] {
        let j = kept.surface().jet::<1>(uv, side);
        let n = j.get(1, 0)?.cross(j.get(0, 1)?).normalized()?.as_vec() * kept.side().sign();
        if all.is_some_and(|had| !is_within((had - n).length(), LEAST_SINE)) {
            return None;
        }
        all = all.or(Some(n));
    }
    all
}

impl Blend {
    /// Whether the blend's ball touches both its supports at the size it states, as every blend's
    /// does but one held on an edge ([`Self::with_hold_line`]). Ask it before reading the supports
    /// as the two sides of a round, or the size as its radius.
    #[must_use]
    pub const fn two_sided(&self) -> bool {
        self.hold_line.is_none()
    }

    /// This blend held on an edge ([`HoldLine`]): tangent to one support only, its ball touching
    /// the edge in place of the other. The size stays what was asked, and is no longer the ball's
    /// radius.
    ///
    /// # Errors
    ///
    /// [`BlendError::HoldLine`] where the two do not fit: each [`HoldLineError`] says what is
    /// asked. The stations are asked at the 65 places [`HoldLine::min_effective_r`] is read at,
    /// each paid from `budget` and `stop` asked before it is read.
    pub fn with_hold_line(
        mut self,
        hold_line: HoldLine,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BlendError> {
        let (kept, span, section) = (
            hold_line.kept_support,
            hold_line.cliff_span,
            hold_line.section,
        );
        let read = self
            .least_hold_radius_for(kept, &hold_line.cliff_curve, span, section, budget, stop)
            .map_err(BlendError::HoldLine)?
            .mm();
        let stated = hold_line.min_effective_r.mm();
        // (a radius read is finite and above zero, and so is one this near it)
        if !is_within((stated - read).abs(), ROUNDING * read) {
            return Err(BlendError::HoldLine(HoldLineError::LeastRadius {
                stated,
                read,
            }));
        }
        self.hold_line = Some(Arc::new(hold_line));
        Ok(self)
    }

    /// What [`HoldLine::min_effective_r`] is for this blend held on `cliff_curve` over
    /// `cliff_span`, tangent to `kept_support`, using [`HoldSection::Envelope`]: the least radius
    /// at 65 stations evenly along the run, and at four more on each piece of a part between two
    /// of them that knots of the edge or of the kept rail cut. Each is paid from `budget` and
    /// `stop` asked before it is read; where the ball seems to stand still they are read, and paid,
    /// once more to show that it does.
    ///
    /// # Errors
    ///
    /// Every [`HoldLineError`] but those of the stated radius and of a net.
    pub fn least_hold_radius(
        &self,
        kept_support: usize,
        cliff_curve: &Curve,
        cliff_span: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Length, HoldLineError> {
        self.least_hold_radius_for(
            kept_support,
            cliff_curve,
            cliff_span,
            HoldSection::Envelope,
            budget,
            stop,
        )
    }

    /// Like [`Self::least_hold_radius`], evaluating stations under an explicit [`HoldSection`]. With
    /// [`HoldSection::GreatCircle`] the 65 stations are all that is read.
    ///
    /// # Errors
    ///
    /// Every [`HoldLineError`] but those of the stated radius and of a net.
    pub fn least_hold_radius_for(
        &self,
        kept_support: usize,
        cliff_curve: &Curve,
        cliff_span: [f64; 2],
        section: HoldSection,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Length, HoldLineError> {
        let sides = self.held_sides(kept_support)?;
        self.held_form(cliff_curve)?;
        let [lo, hi] = cliff_span;
        let domain = cliff_curve.domain();
        let on = |t: f64| t.is_finite() && domain.holds(t);
        let long = hi - lo;
        // a closed edge is run round once at most
        let once = domain.period().is_none_or(|p| long <= p);
        if !(on(lo) && on(hi) && long.is_finite() && long > 0.0 && once) {
            return Err(HoldLineError::Span { span: cliff_span });
        }
        let mut least = f64::INFINITY;
        let mut tracker = ArcSideTracker::default();
        let [kept, _] = sides;
        let mut rest = Rest::new(kept, cliff_curve, cliff_span, budget, stop);
        for t in places(knots_read(kept, cliff_curve, section), cliff_span) {
            rest.pay(1)?;
            let s = station(sides, cliff_curve, cliff_span, section, t, &mut rest)?;
            HeldArc::of(&s).ok_or(HoldLineError::NoArc { t })?;
            tracker.check(&s, section, t)?;
            least = least.min(s.effective_r);
        }
        Ok(Length::from_mm(least))
    }

    /// The kept support, then the other.
    const fn held_sides(&self, kept: usize) -> Result<[&Support; 2], HoldLineError> {
        let [a, b] = &self.supports;
        match kept {
            0 => Ok([a, b]),
            1 => Ok([b, a]),
            _ => Err(HoldLineError::Support { kept }),
        }
    }

    /// Refuses a blend of another form than a round on two whole supports along `edge`.
    fn held_form(&self, edge: &Curve) -> Result<(), HoldLineError> {
        if !(self.section == Section::Circle && matches!(self.size, Size::Constant(_))) {
            return Err(HoldLineError::NotARound);
        }
        let whole = self.uncut.is_none() && self.supports.iter().all(|s| s.leads().is_empty());
        if !(whole && self.spine.single() == Some(edge)) {
            return Err(HoldLineError::Form);
        }
        Ok(())
    }

    /// The edge the blend is held on, `None` for a blend of two tangent supports.
    #[must_use]
    pub fn hold_line(&self) -> Option<&HoldLine> {
        self.hold_line.as_deref()
    }

    /// The ball at `t` of a round held on an edge (module docs), to rounding. Where it seems to stand
    /// still, the whole run's stations are read to show that it does.
    ///
    /// # Errors
    ///
    /// [`HoldLineError::NoHoldLine`] for every other blend, and those of a station: nothing is
    /// answered past the edge's run, or where the ball does not roll on the edge.
    pub fn hold_line_station(&self, t: f64) -> Result<HoldLineEval, HoldLineError> {
        let h = self.hold_line().ok_or(HoldLineError::NoHoldLine)?;
        let sides = self.held_sides(h.kept_support)?;
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let rest = &mut Rest::new(sides[0], &h.cliff_curve, h.cliff_span, budget, stop);
        station(sides, &h.cliff_curve, h.cliff_span, h.section, t, rest)
    }

    /// How far `net` is from this round held on an edge over `along`, for each of the net's spans
    /// along `u`: its ends and the largest distance at samples, which bounds nothing between
    /// them. With [`HoldSection::Envelope`] a span that knots of the edge or of the kept rail cut
    /// is sampled on each piece. Each row of samples is paid from `budget` and `stop` asked before it is read.
    ///
    /// # Errors
    ///
    /// [`NetError::HoldLine`] where the two do not fit or a sample is off by more than
    /// `tolerance`; [`NetError::Net`], [`NetError::Stopped`] and [`NetError::Exhausted`].
    pub(super) fn held_net_off(
        &self,
        along: Extent1d,
        tolerance: f64,
        net: &NurbsSurface<3>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<([f64; 2], f64)>, NetError> {
        let refused = NetError::HoldLine;
        let held = |e| match e {
            HoldLineError::Stopped => NetError::Stopped,
            HoldLineError::Exhausted(e) => NetError::Exhausted(e),
            e => refused(e),
        };
        let h = self
            .hold_line()
            .ok_or_else(|| refused(HoldLineError::NoHoldLine))?;
        self.held_form(&h.cliff_curve).map_err(refused)?;
        let d = net.domain();
        let across = d.y_interval();
        if d.x_interval() != along || across.min() != 0.0 || across.max() != 1.0 {
            return Err(refused(HoldLineError::NetRun));
        }
        let [lo, hi] = h.cliff_span;
        for t in [along.min(), along.max()] {
            if !(lo..=hi).contains(&t) {
                return Err(refused(HoldLineError::Outside { t }));
            }
        }
        let least = h.min_effective_r.mm();
        let row = net.knots(ParamAxis::V).len() as u64;
        let mut out: Vec<([f64; 2], f64)> = Vec::new();
        let mut tracker = ArcSideTracker::default();
        let sides = self.held_sides(h.kept_support).map_err(refused)?;
        let knots = knots_read(sides[0], &h.cliff_curve, h.section);
        let mut rest = Rest::new(sides[0], &h.cliff_curve, h.cliff_span, budget, stop);
        for (a, b) in pieces(net.knots(ParamAxis::U)) {
            let mut most = 0.0_f64;
            let places = cut(knots, a, b).flat_map(|(from, to)| {
                SAMPLE_V
                    .into_iter()
                    // the end of the piece before
                    .filter(move |&part| part > 0.0 || from == a)
                    .map(move |part| between(from, to, part))
            });
            for t in places {
                rest.pay(row).map_err(held)?;
                let s = station(sides, &h.cliff_curve, h.cliff_span, h.section, t, &mut rest)
                    .map_err(held)?;
                if s.effective_r < least - WITHIN {
                    return Err(refused(HoldLineError::LeastRadius {
                        stated: least,
                        read: s.effective_r,
                    }));
                }
                let arc = HeldArc::of(&s).ok_or_else(|| refused(HoldLineError::NoArc { t }))?;
                tracker.check(&s, h.section, t).map_err(refused)?;
                most = most.max(row_off(&arc, h.kept_support, net, t, tolerance, stop)?);
            }
            out.push(([a, b], most));
        }
        Ok(out)
    }
}

/// The place `part` of the way from `a` to `b`, `b` itself at 1.
fn between(a: f64, b: f64, part: f64) -> f64 {
    if part == 1.0 { b } else { a + part * (b - a) }
}

/// The largest distance from `arc` of the samples of `net` across it at `t`: its sides from the
/// arc's own ends, and the samples in order along it. The kept support, `kept`, is at its number
/// across.
fn row_off(
    arc: &HeldArc,
    kept: usize,
    net: &NurbsSurface<3>,
    t: f64,
    tolerance: f64,
    stop: &Stop,
) -> Result<f64, NetError> {
    let [near, far] = arc.ends;
    let [first, last] = if kept == 0 { [near, far] } else { [far, near] };
    let mut most = 0.0_f64;
    let mut before = f64::NEG_INFINITY;
    for (a, b) in pieces(net.knots(ParamAxis::V)) {
        stop.check()?;
        for part in SAMPLE_V {
            // the end of the piece before
            if part == 0.0 && a != 0.0 {
                continue;
            }
            let v = between(a, b, part);
            let [x, y, z] = net
                .point([t, v], [Approach::Above; 2])
                .map_err(NetError::Net)?;
            let p = Point3::new(x, y, z);
            let (off, angle) = arc.place(p);
            let angle = if kept == 0 { angle } else { arc.turn - angle };
            let by = if v == 0.0 {
                (p - first).length()
            } else if v == 1.0 {
                (p - last).length()
            } else {
                off
            };
            if !is_within(by, tolerance) || is_within(angle, before) {
                return Err(NetError::HoldLine(HoldLineError::NetOff { at: [t, v], by }));
            }
            before = angle;
            most = most.max(by);
        }
    }
    Ok(most)
}

/// The knots of the edge and of the kept rail, in order: where the section may turn quickly between
/// two places that are far apart in the run. None for [`HoldSection::GreatCircle`], which is asked
/// only what versions 41 and 42 of the format asked.
fn knots_read<'a>(kept: &'a Support, edge: &'a Curve, section: HoldSection) -> [&'a [f64]; 2] {
    if section == HoldSection::GreatCircle {
        return [&[]; 2];
    }
    [
        match edge {
            Curve::Nurbs(n) => n.knots(),
            _ => &[],
        },
        match kept.rail() {
            Curve2::Nurbs(n) => n.knots(),
            _ => &[],
        },
    ]
}

/// The places a hold line is asked at over `span`, in order: the ends of its 64 equal parts, and the
/// quarters and the end of each piece of a part that `knots` cut.
fn places(knots: [&[f64]; 2], [lo, hi]: [f64; 2]) -> impl Iterator<Item = f64> + '_ {
    let end = move |i: u32| {
        if i == PARTS {
            hi
        } else {
            lo + (hi - lo) * (f64::from(i) / f64::from(PARTS))
        }
    };
    let inner = (1..=PARTS).flat_map(move |i| {
        let (a, b) = (end(i - 1), end(i));
        cut(knots, a, b).flat_map(move |(from, to)| {
            let whole = (from, to) == (a, b);
            SAMPLE_V
                .into_iter()
                .filter(move |&part| part == 1.0 || (part > 0.0 && !whole))
                .map(move |part| between(from, to, part))
        })
    });
    core::iter::once(lo).chain(inner)
}

/// The pieces `knots` cut `a` to `b` into, in order: itself where none lies between. Each is found
/// by a search of the knots.
fn cut(knots: [&[f64]; 2], a: f64, b: f64) -> impl Iterator<Item = (f64, f64)> + '_ {
    let mut at = a;
    core::iter::from_fn(move || {
        if at >= b {
            return None;
        }
        let from = at;
        at = knots
            .iter()
            .filter_map(|k| k.get(k.partition_point(|&k| k <= from)).copied())
            .fold(b, f64::min);
        Some((from, at))
    })
}

/// The pieces of a knot vector, each between two different knots.
fn pieces(knots: &[f64]) -> impl Iterator<Item = (f64, f64)> + '_ {
    knots
        .iter()
        .zip(knots.iter().skip(1))
        .map(|(&a, &b)| (a, b))
        .filter(|(a, b)| a < b)
}
