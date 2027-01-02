// Written for solidcorex. Apache-2.0.
//! The line touching two walls from one side, and the walls cut back to it: the channel a
//! flare makes between two rounds, or between a round and a corner (#18500; the pin's
//! `prism::bridge`).
//!
//! Two walls, each one line or one circular arc in a plane's coordinates, and the side `up` the
//! channel opens to. [`bridge`] finds the line touching both walls from that side (all of both
//! walls on or below it), where it touches each (the *toes*), and where the walls meet or come
//! nearest (the *root*), and returns each wall from its toe down to its root, ready for
//! [`fill`](crate::fill::fill). A face lower than that line by `below` gives the walls cut where
//! they cross the lowered line, the toes there. It reads and changes no body.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `prism::bridge::{bridge, Bridge}` | [`bridge`], [`Bridge`] (whole) |
//! | `valid`, `at`, `along`, `ends`, `reach`, `touchers`, `normals_with` | private (`Wall` is a checked line or arc, so `valid` is the conversion) |
//! | `touching`, `nearest`, `highest_crossing`, `nearest_on_line`, `on_arc_towards`, `touch`, `piece` | private, same rules |
//! | `InvalidInput` strings | [`BridgeInvalid`] (typed) |
//! | `FillFailure::{NoTouchingLine, FaceBelowRoot}` | the same two causes of [`FillFailure`], in [`BridgeError::Refused`] |
//! | `k.tolerances.zone_tol_3d` | the [`Resolution`]'s zone |
//!
//! # The geometry
//!
//! A line `n . p = h` (`n` a unit normal with `n . up > 0`) touches a wall from `up`'s side when
//! the wall reaches `h` along `n` and no further: a line wall by an end, an arc by its circle
//! where `n` points inside the arc's angles, else by an end. The line touching both walls is
//! found in closed form from each pair of what can touch: circle and circle
//! (`n . (c1 - c2) = r2 - r1`), point and circle (`n . (p - c) = r`), point and point (`n`
//! square to `q - p`). A candidate is kept when it touches both walls and neither reaches past
//! it; of those, the one whose `n` is nearest `up`.
//!
//! The root: for two arcs, the circles' nearest points along the line between their centres;
//! for a line and an arc, where the line crosses the arc (the crossing nearest the touching
//! line), else the line's point nearest the centre and the circle's point towards it. Each
//! must lie on its own wall. Walls nearer than the zone meet there (a closed channel: both
//! walls end at one point); apart, each ends at its own nearest point (an open channel, its far
//! side for the fill to close).
//!
//! # Not covered
//!
//! Each wall is one line or one arc: a chain of several is the caller's to pick the piece of.
//! Two lines have no root of their own (refused as input: a channel between two lines is a
//! groove's). Circles that overlap are refused as input.

use core::f64::consts::TAU;
use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::fmath::{acos, atan2, sin_cos};
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};

use crate::fill::FillFailure;
use scx_profile::Seg2;

/// Two walls cut back to the line touching both from one side ([`bridge`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Bridge {
    /// The left wall from its toe down to the root (empty where the toe is the root).
    pub left: Vec<Seg2>,
    /// The right wall from its toe down to the root (empty where the toe is the root).
    pub right: Vec<Seg2>,
    /// The toes, left then right: where the line (lowered by `below`) meets each wall.
    pub toes: [Point2; 2],
    /// The touching line's unit normal, on `up`'s side.
    pub normal: Vec2,
    /// How far below the touching line the root lies (the deeper of the two walls' root ends).
    pub depth: f64,
}

/// What is wrong with the walls or the options themselves.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BridgeInvalid {
    /// `below` is not finite, or is negative.
    BadBelow,
    /// `up` is not finite, or has no length.
    BadUp,
    /// A wall is not one finite line or arc (a line of some length, an arc of positive radius
    /// turning at most once).
    BadWall,
    /// Both walls are lines: they have no root of their own.
    TwoLines,
    /// The two walls' circles overlap.
    CirclesOverlap,
}

impl fmt::Display for BridgeInvalid {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::BadBelow => "below must be finite and not negative",
            Self::BadUp => "the up direction must be finite and of some length",
            Self::BadWall => "each wall must be one finite line or arc",
            Self::TwoLines => "two lines have no root of their own",
            Self::CirclesOverlap => "the walls' circles overlap",
        })
    }
}

/// Why [`bridge`] has no answer.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BridgeError {
    /// A wall or an option is invalid.
    Invalid(BridgeInvalid),
    /// No bridge builds: [`FillFailure::NoTouchingLine`] where no line touches both walls from
    /// that side (or their nearest points are not on the walls), [`FillFailure::FaceBelowRoot`]
    /// for a `below` that reaches a wall's root, the fit the deepest `below` that builds.
    Refused {
        /// Why.
        why: FillFailure,
        /// The nearest size that builds (a distance), where one is known.
        fit: Option<f64>,
    },
}

impl BridgeError {
    /// [`ErrorKind::Refused`] for both: invalid input is the caller's, and no touching line,
    /// or a face below the root, is walls no bridge of the asked side or depth spans (the
    /// geometry answers it; `fit` names the nearest that builds). Row `PF3739`.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Invalid(_) | Self::Refused { .. } => ErrorKind::Refused,
        }
    }

    /// The nearest size that builds, where the refusal names one.
    #[must_use]
    pub const fn fit(&self) -> Option<f64> {
        match self {
            Self::Refused { fit, .. } => *fit,
            Self::Invalid(_) => None,
        }
    }
}

impl fmt::Display for BridgeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Invalid(why) => write!(f, "bridge: {why}"),
            Self::Refused { why, fit: None } => write!(f, "bridge: {why}"),
            Self::Refused {
                why,
                fit: Some(fit),
            } => write!(f, "bridge: {why} (fits at {fit})"),
        }
    }
}

impl core::error::Error for BridgeError {}

/// A checked wall: one line, or one arc about a centre.
#[derive(Debug, Clone, Copy)]
enum Wall {
    Line {
        a: Vec2,
        b: Vec2,
    },
    Arc {
        centre: Vec2,
        radius: f64,
        start: f64,
        sweep: f64,
    },
}

/// What of a wall can touch a line: its circle, or a point (an end).
#[derive(Debug, Clone, Copy)]
enum Toucher {
    Circle(Vec2, f64),
    Point(Vec2),
}

fn finite(p: Point2) -> bool {
    p.x.is_finite() && p.y.is_finite()
}

fn wall_of(s: &Seg2) -> Option<Wall> {
    match *s {
        Seg2::Line { a, b } => {
            (finite(a) && finite(b) && a.distance(b) > 0.0).then(|| Wall::Line {
                a: a.to_vec(),
                b: b.to_vec(),
            })
        }
        Seg2::Arc {
            centre,
            radius,
            start,
            sweep,
        } => (finite(centre)
            && radius.is_finite()
            && radius > 0.0
            && start.is_finite()
            && sweep.is_finite()
            && sweep != 0.0
            && sweep.abs() <= TAU + 1e-12)
            .then(|| Wall::Arc {
                centre: centre.to_vec(),
                radius,
                start,
                sweep,
            }),
        _ => None,
    }
}

fn pt(v: Vec2) -> Point2 {
    Point2::new(v.x, v.y)
}

/// `left` and `right` cut back to the line touching both from `up`'s side, the face `below` that
/// line (zero: on it). Each wall is one line or one arc. Two points within the resolution's
/// zone are one.
///
/// # Errors
/// [`BridgeError::Invalid`] for a wall that is not one line or one arc, both lines, circles that
/// overlap, an `up` of no length or not finite, a `below` that is negative or not finite.
/// [`BridgeError::Refused`] with [`FillFailure::NoTouchingLine`] where no line touches both
/// walls from that side, or their nearest points are not on the walls; with
/// [`FillFailure::FaceBelowRoot`] for a `below` that reaches a wall's root, its fit the deepest
/// that builds.
pub fn bridge(
    left: &Seg2,
    right: &Seg2,
    up: Vec2,
    below: f64,
    res: Resolution,
) -> Result<Bridge, BridgeError> {
    let eps = res.zone().mm();
    let bad = BridgeError::Invalid;
    if !(below.is_finite() && below >= 0.0) {
        return Err(bad(BridgeInvalid::BadBelow));
    }
    let up = if up.x.is_finite() && up.y.is_finite() {
        up.normalized().map(scx_num::vector2d::UnitVec2::as_vec)
    } else {
        None
    }
    .ok_or_else(|| bad(BridgeInvalid::BadUp))?;
    let (Some(wl), Some(wr)) = (wall_of(left), wall_of(right)) else {
        return Err(bad(BridgeInvalid::BadWall));
    };
    match (wl, wr) {
        (Wall::Line { .. }, Wall::Line { .. }) => return Err(bad(BridgeInvalid::TwoLines)),
        (
            Wall::Arc {
                centre: c,
                radius: r,
                ..
            },
            Wall::Arc {
                centre: k,
                radius: q,
                ..
            },
        ) if (c - k).length() < r + q - eps => {
            return Err(bad(BridgeInvalid::CirclesOverlap));
        }
        _ => {}
    }
    let no_line = || BridgeError::Refused {
        why: FillFailure::NoTouchingLine,
        fit: None,
    };
    let (n, h) = touching(&wl, &wr, up, eps).ok_or_else(no_line)?;
    let [root_l, root_r] = nearest(&wl, &wr, n, eps).ok_or_else(no_line)?;
    let (dl, dr) = (h - n.dot(root_l), h - n.dot(root_r));
    let depth = dl.max(dr);
    // the toes: where each wall touches the line, or crosses it lowered by `below`
    let level = h - below;
    let shallower = dl.min(dr);
    if below > 0.0 && shallower <= below + eps {
        let fit = shallower - 2.0 * eps;
        return Err(BridgeError::Refused {
            why: FillFailure::FaceBelowRoot { below },
            fit: (fit > 0.0).then_some(fit),
        });
    }
    let cut = |w: &Wall, root: Vec2| -> Result<(Vec2, Vec<Seg2>), BridgeError> {
        let toe = touch(w, n, level, eps)
            .into_iter()
            .min_by(|p, q| (*p - root).length().total_cmp(&(*q - root).length()))
            .ok_or_else(no_line)?;
        Ok((toe, piece(w, toe, root, eps).into_iter().collect()))
    };
    let (toe_l, left) = cut(&wl, root_l)?;
    let (toe_r, right) = cut(&wr, root_r)?;
    Ok(Bridge {
        left,
        right,
        toes: [pt(toe_l), pt(toe_r)],
        normal: n,
        depth,
    })
}

/// The point of an arc at angle `t`.
fn at(centre: Vec2, radius: f64, t: f64) -> Vec2 {
    let (s, c) = sin_cos(t);
    Vec2::new(centre.x + radius * c, centre.y + radius * s)
}

/// How far along an arc (in `[0, |sweep|]`, from its start) the angle `t` lies, or `None` past
/// its ends by more than `slack` radians.
fn along(start: f64, sweep: f64, t: f64, slack: f64) -> Option<f64> {
    let u = ((t - start) * sweep.signum()).rem_euclid(TAU);
    if u <= sweep.abs() + slack {
        return Some(u.min(sweep.abs()));
    }
    // just before the start
    (TAU - u <= slack).then_some(0.0)
}

/// A wall's two ends.
fn ends(w: &Wall) -> [Vec2; 2] {
    match *w {
        Wall::Line { a, b } => [a, b],
        Wall::Arc {
            centre,
            radius,
            start,
            sweep,
        } => [at(centre, radius, start), at(centre, radius, start + sweep)],
    }
}

/// How far a wall reaches along `n`.
fn reach(w: &Wall, n: Vec2) -> f64 {
    let [a, b] = ends(w);
    let by_ends = n.dot(a).max(n.dot(b));
    match *w {
        Wall::Arc {
            centre,
            radius,
            start,
            sweep,
        } if along(start, sweep, atan2(n.y, n.x), 0.0).is_some() => n.dot(centre) + radius,
        _ => by_ends,
    }
}

/// What of a wall can touch a line: its circle (an arc), and its ends.
fn touchers(w: &Wall) -> Vec<Toucher> {
    let [a, b] = ends(w);
    let mut t = vec![Toucher::Point(a), Toucher::Point(b)];
    if let Wall::Arc { centre, radius, .. } = *w {
        t.push(Toucher::Circle(centre, radius));
    }
    t
}

/// The unit normals `n` with `n . d = k` (`|k| <= |d|`).
fn normals_with(d: Vec2, k: f64) -> Vec<Vec2> {
    let l = d.length();
    if l <= 0.0 || k.abs() > l {
        return Vec::new();
    }
    let base = atan2(d.y, d.x);
    let w = acos((k / l).clamp(-1.0, 1.0));
    [base + w, base - w]
        .into_iter()
        .map(|a| {
            let (s, c) = sin_cos(a);
            Vec2::new(c, s)
        })
        .collect()
}

/// The line touching both walls from `up`'s side: its unit normal and its level `h`
/// (`n . p = h`).
fn touching(left: &Wall, right: &Wall, up: Vec2, eps: f64) -> Option<(Vec2, f64)> {
    let mut best: Option<(Vec2, f64)> = None;
    for a in touchers(left) {
        for b in touchers(right) {
            let candidates: Vec<(Vec2, f64)> = match (a, b) {
                (Toucher::Circle(c, r), Toucher::Circle(k, q)) => normals_with(c - k, q - r)
                    .into_iter()
                    .map(|n| (n, n.dot(c) + r))
                    .collect(),
                (Toucher::Point(p), Toucher::Circle(c, r))
                | (Toucher::Circle(c, r), Toucher::Point(p)) => normals_with(p - c, r)
                    .into_iter()
                    .map(|n| (n, n.dot(p)))
                    .collect(),
                (Toucher::Point(p), Toucher::Point(q)) => {
                    let d = q - p;
                    let l = d.length();
                    if l <= eps {
                        Vec::new()
                    } else {
                        let n = Vec2::new(-d.y / l, d.x / l);
                        vec![(n, n.dot(p)), (-n, -n.dot(p))]
                    }
                }
            };
            for (n, h) in candidates {
                let facing = n.dot(up);
                if facing <= 0.0 {
                    continue;
                }
                let (rl, rr) = (reach(left, n), reach(right, n));
                if (rl - h).abs() > eps || (rr - h).abs() > eps {
                    continue;
                }
                if best.is_none_or(|(m, _)| facing > m.dot(up)) {
                    best = Some((n, h));
                }
            }
        }
    }
    best
}

/// An arc as its centre, radius, start angle and signed sweep.
type ArcParts = (Vec2, f64, f64, f64);

/// The point of the arc nearest `p` (its circle's, towards `p`), if it lies on the arc.
fn on_arc_towards((centre, radius, start, sweep): ArcParts, p: Vec2, eps: f64) -> Option<Vec2> {
    let d = p - centre;
    if d.length() <= 0.0 {
        return None;
    }
    let t = atan2(d.y, d.x);
    along(start, sweep, t, eps / radius)?;
    Some(at(centre, radius, t))
}

/// Where the walls meet or come nearest: the left wall's point, then the right's (one point
/// where they are within `eps`). A line crossing an arc meets it at the crossing nearest the
/// touching line (highest along `n`), the first point going down where the walls close.
fn nearest(left: &Wall, right: &Wall, n: Vec2, eps: f64) -> Option<[Vec2; 2]> {
    let arc = |centre, radius, start, sweep| (centre, radius, start, sweep);
    let [a, b] = match (*left, *right) {
        (
            Wall::Arc {
                centre: c,
                radius: r,
                start: s,
                sweep: w,
            },
            Wall::Arc {
                centre: k,
                radius: q,
                start: t,
                sweep: v,
            },
        ) => [
            on_arc_towards(arc(c, r, s, w), k, eps)?,
            on_arc_towards(arc(k, q, t, v), c, eps)?,
        ],
        (
            Wall::Line { a, b },
            Wall::Arc {
                centre,
                radius,
                start,
                sweep,
            },
        ) => {
            let g = arc(centre, radius, start, sweep);
            if let Some(x) = highest_crossing(a, b, g, n, eps) {
                return Some([x, x]);
            }
            let p = nearest_on_line(a, b, centre);
            [p, on_arc_towards(g, p, eps)?]
        }
        (
            Wall::Arc {
                centre,
                radius,
                start,
                sweep,
            },
            Wall::Line { a, b },
        ) => {
            let g = arc(centre, radius, start, sweep);
            if let Some(x) = highest_crossing(a, b, g, n, eps) {
                return Some([x, x]);
            }
            let p = nearest_on_line(a, b, centre);
            [on_arc_towards(g, p, eps)?, p]
        }
        (Wall::Line { .. }, Wall::Line { .. }) => return None,
    };
    Some(if (a - b).length() <= eps {
        [a, a]
    } else {
        [a, b]
    })
}

/// Where the line from `a` to `b` crosses the arc (on both, within `eps`), the crossing
/// highest along `n`; `None` where they do not cross (apart, or touching: the nearest points
/// give those).
fn highest_crossing(a: Vec2, b: Vec2, g: ArcParts, n: Vec2, eps: f64) -> Option<Vec2> {
    let (centre, radius, _, _) = g;
    // |a + d t - c|^2 = r^2: (d . d) t^2 + 2 (d . f) t + (f . f - r^2) = 0, f = a - c
    let d = b - a;
    let f = a - centre;
    let (qa, qb, qc) = (
        d.length_squared(),
        d.dot(f),
        f.length_squared() - radius * radius,
    );
    let disc = qb * qb - qa * qc;
    if !(qa > 0.0 && disc > 0.0) {
        return None;
    }
    let root = disc.sqrt();
    let slack = eps / qa.sqrt();
    [(-qb - root) / qa, (-qb + root) / qa]
        .into_iter()
        .filter(|t| *t >= -slack && *t <= 1.0 + slack)
        .map(|t| a + d * t.clamp(0.0, 1.0))
        .filter(|&x| on_arc_towards(g, x, eps).is_some())
        .max_by(|x, y| n.dot(*x).total_cmp(&n.dot(*y)))
}

/// The point of the line from `a` to `b` nearest `p`.
fn nearest_on_line(a: Vec2, b: Vec2, p: Vec2) -> Vec2 {
    let [a, b, p] = [a, b, p].map(Vec2::to_point);
    scx_num::line::nearest_on_segment_2d(p, a, b).0.to_vec()
}

/// Where a wall meets the line `n . p = level`: an arc where its circle crosses it within the
/// arc (or touches it), a line where it crosses it (or an end on it).
fn touch(w: &Wall, n: Vec2, level: f64, eps: f64) -> Vec<Vec2> {
    match *w {
        Wall::Line { a, b } => {
            let (fa, fb) = (n.dot(a) - level, n.dot(b) - level);
            if fa.abs() <= eps {
                return vec![a];
            }
            if fb.abs() <= eps {
                return vec![b];
            }
            if fa * fb < 0.0 {
                vec![a + (b - a) * (fa / (fa - fb))]
            } else {
                Vec::new()
            }
        }
        Wall::Arc {
            centre,
            radius,
            start,
            sweep,
        } => {
            // n . (c + r u(t)) = level: cos(t - phi) = (level - n . c) / r
            let k = (level - n.dot(centre)) / radius;
            if k > 1.0 + eps / radius {
                return Vec::new();
            }
            let phi = atan2(n.y, n.x);
            let w = acos(k.clamp(-1.0, 1.0));
            [phi + w, phi - w]
                .into_iter()
                .filter(|&t| along(start, sweep, t, eps / radius).is_some())
                .map(|t| at(centre, radius, t))
                .collect()
        }
    }
}

/// The piece of a wall from `from` to `to` (both on it), `None` where they are one point.
fn piece(w: &Wall, from: Vec2, to: Vec2, eps: f64) -> Option<Seg2> {
    if (from - to).length() <= eps {
        return None;
    }
    match *w {
        Wall::Line { .. } => Some(Seg2::Line {
            a: pt(from),
            b: pt(to),
        }),
        Wall::Arc {
            centre,
            radius,
            start,
            sweep,
        } => {
            let (f, t) = (from - centre, to - centre);
            let (tf, tt) = (atan2(f.y, f.x), atan2(t.y, t.x));
            let slack = eps / radius;
            let (uf, ut) = (
                along(start, sweep, tf, slack)?,
                along(start, sweep, tt, slack)?,
            );
            let turn = if sweep.abs() >= TAU - slack {
                // a whole circle: the shorter way round
                let d = (tt - tf).rem_euclid(TAU);
                if d <= TAU - d { d } else { d - TAU }
            } else {
                (ut - uf) * sweep.signum()
            };
            Some(Seg2::Arc {
                centre: pt(centre),
                radius,
                start: tf,
                sweep: turn,
            })
        }
    }
}
