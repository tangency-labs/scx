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
//! The section is the shorter arc of the rolling-ball envelope's **characteristic circle** on the
//! ball, where the plane `(X - C) . C' + r r' = 0` cuts the sphere `|X - C| = r`:
//!
//! ```text
//! O_char = C - (r r' / |C'|) c_hat,    rho_char = r sqrt(1 - (r' / |C'|)^2)
//! ```
//!
//! with `c_hat = C' / |C'|`. Where the radius is constant (`r' = 0`) this reduces to the shorter
//! great arc about `C` of radius `r`. Where the radius varies, every point of the characteristic
//! arc lies on both the sphere and the envelope plane; where `|r'| >= |C'|` no real characteristic
//! circle exists and the station is refused ([`HoldLineError::EnvelopeFolds`]).
//!
//! Such a blend is no blend of two tangent supports ([`Blend::two_sided`]): what solves, fits,
//! offsets or recognises those refuses it, or has no answer for it. Its net is made elsewhere and
//! measured against those arcs at samples on each of its spans ([`BlendNet::from_hold_line`]), and
//! the stations are asked at 65 places; nothing is proved of either between them.
//!
//! [`BlendNet::from_hold_line`]: super::BlendNet::from_hold_line

use core::fmt;
use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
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

/// How many parts of the edge's run [`Blend::least_hold_radius`] reads, at their ends.
const PARTS: u32 = 64;

/// The least sine, of an angle between two directions, that gives them a plane or a side.
const LEAST_SINE: f64 = 1e-6;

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
    /// The least of the radii read at 65 stations evenly along `cliff_span`
    /// ([`Blend::least_hold_radius`]), to rounding: above zero. Between them the ball may be
    /// smaller.
    pub min_effective_r: Length,
}

/// The ball and rolling-ball envelope characteristic circle of a round held on an edge, at one
/// parameter ([`Blend::hold_line_station`]).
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
    /// Rate of change of the ball's radius along the spine parameter, `r'(t)`.
    pub effective_r_deriv: f64,
    /// Velocity of the ball's centre along the spine parameter, `C'(t)`.
    pub center_deriv: Vec3,
    /// Centre of the characteristic circle `(X - C) . C' + r r' = 0` on the ball.
    pub char_center: Point3,
    /// Radius of the characteristic circle, `r sqrt(1 - (r' / |C'|)^2)`, in millimetres.
    pub char_radius: f64,
    /// Unit normal of the characteristic circle's plane, oriented so the shorter arc from
    /// `kept_point` to `cliff_point` turns positively about it.
    pub char_normal: Vec3,
}

impl HoldLineEval {
    /// Evaluates the characteristic arc at normalized fraction `v` in `[0, 1]`, with `0` at
    /// `kept_point` and `1` at `cliff_point`.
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
    /// The rolling-ball envelope folds (`|r'(t)| >= |C'(t)|`), leaving no real characteristic
    /// circle.
    EnvelopeFolds {
        /// The parameter.
        t: f64,
    },
    /// The two contacts are one point or opposite on the ball, so no shorter arc joins them.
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
            Self::EnvelopeFolds { .. } => "hold_line_envelope_folds",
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
            Self::EnvelopeFolds { t } => {
                write!(f, "the rolling-ball envelope folds at t = {t}")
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

/// The section at one station: the shorter characteristic arc from the kept contact to the edge.
struct HeldArc {
    /// Its contacts, the kept one first.
    ends: [Point3; 2],
    centre: Point3,
    radius: f64,
    /// Unit, from the characteristic centre to the first contact; square to it towards the second;
    /// and the characteristic plane normal.
    axes: [Vec3; 3],
    /// The angle between the contacts along the characteristic circle.
    turn: f64,
}

impl HeldArc {
    /// `None` where the contacts give no arc ([`HoldLineError::NoArc`]).
    fn of(s: &HoldLineEval) -> Option<Self> {
        let r = s.char_radius;
        if !r.is_finite() || r <= 0.0 {
            return None;
        }
        let z = s.char_normal.normalized()?.as_vec();
        let from_k = s.kept_point - s.char_center;
        let from_p = s.cliff_point - s.char_center;
        let x = (from_k - z * from_k.dot(z)).normalized()?.as_vec();
        let y = z.cross(x);
        let to_in_plane = from_p - z * from_p.dot(z);
        let tx = to_in_plane.dot(x);
        let ty = to_in_plane.dot(y);
        let len = fmath::hypot(tx, ty);
        if !len.is_finite() || len <= LEAST_SINE * r {
            return None;
        }
        let sine = ty / len;
        let cosine = tx / len;
        if !sine.is_finite() || sine <= LEAST_SINE {
            return None;
        }
        Some(Self {
            ends: [s.kept_point, s.cliff_point],
            centre: s.char_center,
            radius: r,
            axes: [x, y, z],
            turn: fmath::atan2(sine, cosine),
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

/// Analytic first-order envelope kinematics and characteristic circle on one side of `t`.
#[derive(Clone, Copy)]
struct SideChar {
    r_deriv: f64,
    c_deriv: Vec3,
    char_center: Point3,
    char_radius: f64,
    char_normal: Vec3,
}

#[allow(clippy::too_many_arguments)]
fn side_characteristic(
    kept: &Support,
    kept_uv: Point2,
    kept_point: Point3,
    cliff_point: Point3,
    m: Vec3,
    d: Vec3,
    rise: f64,
    effective_r: f64,
    center: Point3,
    edge_speed: Vec3,
    side: Approach,
    t: f64,
) -> Result<SideChar, HoldLineError> {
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
    if !(su.is_finite() && sv.is_finite() && suu.is_finite() && suv.is_finite() && svv.is_finite())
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

    let vc = c_deriv.length();
    let (char_center, char_radius, char_normal) = if vc <= LEAST_SINE {
        if r_deriv.abs() > WITHIN {
            return Err(HoldLineError::EnvelopeFolds { t });
        }
        let z = (kept_point - center)
            .cross(cliff_point - center)
            .normalized()
            .map_or(Vec3::new(0.0, 0.0, 0.0), UnitVec3::as_vec);
        (center, effective_r, z)
    } else {
        let c_hat = c_deriv * (1.0 / vc);
        let s = r_deriv / vc;
        let one_minus_s2 = 1.0 - s * s;
        if !one_minus_s2.is_finite() || one_minus_s2 <= LEAST_SINE * LEAST_SINE {
            return Err(HoldLineError::EnvelopeFolds { t });
        }
        let char_center = center - c_hat * (effective_r * s);
        let char_radius = effective_r * one_minus_s2.sqrt();
        if !(char_center.is_finite() && char_radius.is_finite() && char_radius > 0.0) {
            return Err(HoldLineError::EnvelopeFolds { t });
        }
        let raw_cross = (kept_point - char_center).cross(cliff_point - char_center);
        let char_normal = if raw_cross.dot(c_hat) < 0.0 {
            -c_hat
        } else {
            c_hat
        };
        (char_center, char_radius, char_normal)
    };

    Ok(SideChar {
        r_deriv,
        c_deriv,
        char_center,
        char_radius,
        char_normal,
    })
}

/// The ball of `kept` and the edge at `t` (module docs), `edge` its curve over `span`, the other
/// support `across` it.
fn station(
    [kept, across]: [&Support; 2],
    edge: &Curve,
    span: [f64; 2],
    t: f64,
) -> Result<HoldLineEval, HoldLineError> {
    let [lo, hi] = span;
    if !(lo..=hi).contains(&t) {
        return Err(HoldLineError::Outside { t });
    }
    let no_frame = HoldLineError::NoFrame { t };
    let cliff_point = edge.point(t);
    let kept_uv = kept.rail().point(t);
    let other = across.rail().point(t);
    if !(cliff_point.is_finite() && kept_uv.is_finite() && other.is_finite()) {
        return Err(no_frame);
    }
    let kept_point = kept.surface().point(kept_uv);
    if !kept_point.is_finite() {
        return Err(no_frame);
    }
    let by = (across.surface().point(other) - cliff_point).length();
    if !is_within(by, WITHIN) {
        return Err(HoldLineError::RailOffEdge { t, by });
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
    // on each side of `t` the edge has: a corner of it is square to no one plane
    let mut chosen: Option<SideChar> = None;
    for side in [Approach::Below, Approach::Above] {
        if (side == Approach::Below && t == lo) || (side == Approach::Above && t == hi) {
            continue;
        }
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
        let cur = side_characteristic(
            kept,
            kept_uv,
            kept_point,
            cliff_point,
            m,
            d,
            rise,
            effective_r,
            center,
            speed,
            side,
            t,
        )?;
        if let Some(prev) = chosen {
            let center_diff = (prev.char_center - cur.char_center).length();
            let radius_diff = (prev.char_radius - cur.char_radius).abs();
            let normal_diff = (prev.char_normal - cur.char_normal).length();
            if !is_within(center_diff, WITHIN)
                || !is_within(radius_diff, WITHIN)
                || (prev.char_normal.length() > 0.5
                    && cur.char_normal.length() > 0.5
                    && !is_within(normal_diff, LEAST_SINE))
            {
                return Err(no_frame);
            }
        }
        chosen = Some(cur);
    }
    let ch = chosen.ok_or(no_frame)?;
    Ok(HoldLineEval {
        kept_uv,
        kept_point,
        cliff_point,
        center,
        effective_r,
        effective_r_deriv: ch.r_deriv,
        center_deriv: ch.c_deriv,
        char_center: ch.char_center,
        char_radius: ch.char_radius,
        char_normal: ch.char_normal,
    })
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
        let (kept, span) = (hold_line.kept_support, hold_line.cliff_span);
        let read = self
            .least_hold_radius(kept, &hold_line.cliff_curve, span, budget, stop)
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
    /// `cliff_span`, tangent to `kept_support`: the least radius at 65 stations evenly along the
    /// run, each paid from `budget` and `stop` asked before it is read.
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
        for i in 0..=PARTS {
            stop.check().map_err(|_| HoldLineError::Stopped)?;
            budget.charge(1).map_err(HoldLineError::Exhausted)?;
            let t = if i == PARTS {
                hi
            } else {
                lo + long * (f64::from(i) / f64::from(PARTS))
            };
            let s = station(sides, cliff_curve, cliff_span, t)?;
            HeldArc::of(&s).ok_or(HoldLineError::NoArc { t })?;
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

    /// The ball at `t` of a round held on an edge (module docs), to rounding.
    ///
    /// # Errors
    ///
    /// [`HoldLineError::NoHoldLine`] for every other blend, and those of a station: nothing is
    /// answered past the edge's run, or where the ball does not roll on the edge.
    pub fn hold_line_station(&self, t: f64) -> Result<HoldLineEval, HoldLineError> {
        let h = self.hold_line().ok_or(HoldLineError::NoHoldLine)?;
        let sides = self.held_sides(h.kept_support)?;
        station(sides, &h.cliff_curve, h.cliff_span, t)
    }

    /// How far `net` is from this round held on an edge over `along`, for each of the net's spans
    /// along `u`: its ends and the largest distance at samples, which bounds nothing between
    /// them. Each row of samples is paid from `budget` and `stop` asked before it is read.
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
        for (a, b) in pieces(net.knots(ParamAxis::U)) {
            let mut most = 0.0_f64;
            for part in SAMPLE_V {
                let t = between(a, b, part);
                stop.check()?;
                budget.charge(row).map_err(NetError::Exhausted)?;
                let s = self.hold_line_station(t).map_err(refused)?;
                if s.effective_r < least - WITHIN {
                    return Err(refused(HoldLineError::LeastRadius {
                        stated: least,
                        read: s.effective_r,
                    }));
                }
                let arc = HeldArc::of(&s).ok_or_else(|| refused(HoldLineError::NoArc { t }))?;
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

/// The pieces of a knot vector, each between two different knots.
fn pieces(knots: &[f64]) -> impl Iterator<Item = (f64, f64)> + '_ {
    knots
        .iter()
        .zip(knots.iter().skip(1))
        .map(|(&a, &b)| (a, b))
        .filter(|(a, b)| a < b)
}
