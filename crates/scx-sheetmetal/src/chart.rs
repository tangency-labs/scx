// Written for solidcorex. Apache-2.0.
//! How a panel's parameters flatten: where each point of a panel's parameters lies once its
//! neutral surface, the surface the flat pattern is a development of, is laid flat (ported from
//! the pin's `develop/chart.rs`).
//!
//! A plane's chart is the identity and a roll's is affine, so every segment keeps its kind (a
//! roll's arc becomes exact conics). A cone's maps a ruling to a line and a circle round its axis
//! to an arc about the apex; every other curve on a cone is followed by cubic pieces, each proved
//! within the [`Aim`] of the curve's image by the Hermite remainder ([`crate::hermite`]).
//!
//! | pin | here |
//! |---|---|
//! | `Flatten { Same, Roll, Cone }`, crate-private | [`Chart`], public, made by [`Chart::of`] or [`Sheet::chart`](crate::Sheet::chart) |
//! | `CHORD_TOL = 1e-4` | [`Aim`], `1e-4` mm by default |
//! | a curve on a cone other than a line followed by chords within `CHORD_TOL / reach` | every curve on a cone through the Hermite proof: no chords |
//! | a line of one angle or one distance within `PARAM_TOL = 1e-12` | exactly one angle or one distance |
//! | `ConeSpiral` past `MAX_SPIRAL_PIECES = 4096` | past [`hermite::MAX_PIECES`] the bound reached is recorded ([`Followed::deviation`]); `ConeSpiral` only where no bound is had |
//! | `ROLL_K = 0.5` | [`RollNeutral`] (SH1) |

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};

use crate::hermite::{self, ROUNDING};
use crate::outline::Outline;
use crate::refusal::PanelRefusal;
use crate::rule::RollNeutral;
use crate::seg::{SegMeasure, arc_angles};
use crate::surface::Surface;
use scx_planar::{Segment, SegmentPoints};

/// How close a curve's flat image is followed where the chart does not keep its kind: above 0
/// and finite.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Aim(f64);

impl Aim {
    /// The aim `distance`, where it is above 0 and finite.
    #[must_use]
    pub fn new(distance: Length) -> Option<Self> {
        let d = distance.mm();
        (d > 0.0 && d.is_finite()).then_some(Self(d))
    }

    /// The distance.
    #[must_use]
    pub const fn distance(self) -> Length {
        Length::from_mm(self.0)
    }
}

impl Default for Aim {
    /// `1e-4` mm: the pin's `CHORD_TOL`.
    fn default() -> Self {
        Self(1e-4)
    }
}

/// From a panel's parameters to its neutral surface laid flat.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Chart {
    /// A planar panel: its parameters are its plane's coordinates, and the neutral surface has
    /// its shape.
    Plane,
    /// A cylinder: length along the axis stays, and the angle round it becomes arc length on the
    /// neutral circle of `radius` (mm).
    Roll {
        /// The neutral circle's radius (mm): above 0.
        radius: f64,
    },
    /// A cone: (distance from the apex along a ruling, angle round the axis) to polar
    /// coordinates in the flat, the distance moved by `shift` (the neutral surface's offset along
    /// the rulings, mm) and the angle scaled by `scale` (the sine of the half angle).
    Cone {
        /// The neutral surface's offset along the rulings (mm).
        shift: f64,
        /// The sine of the half angle: above 0, below 1.
        scale: f64,
    },
}

/// A curve's flat image: the segments that stand for it, in order, and a proved bound on how far
/// they lie from it.
#[derive(Debug, Clone, PartialEq)]
pub struct Followed {
    /// The segments, end to end from the image of the curve's start to its end's.
    pub segs: Vec<Segment>,
    /// No point of them lies further than this (mm) from the image at the same place: rounding
    /// alone where the chart keeps the curve's kind. Above the [`Aim`] only where the curve took
    /// [`hermite::MAX_PIECES`] pieces.
    pub deviation: f64,
}

/// An outline's flat image.
#[derive(Debug, Clone, PartialEq)]
pub struct Flat {
    /// The image: every segment's [`Followed::segs`], in order.
    pub outline: Outline,
    /// For each loop of `outline` (outer first), the index of the segment of the panel's loop
    /// each of its segments came from.
    pub from: Vec<Vec<usize>>,
    /// The largest [`Followed::deviation`] of any segment.
    pub deviation: f64,
}

impl Chart {
    /// The chart of a panel on `surface`, of a sheet `thickness` thick whose rolls and cones are
    /// developed at `roll`.
    ///
    /// # Errors
    /// [`PanelRefusal::RollRadius`] for a roll whose radius or neutral radius is not above 0 and
    /// finite, [`PanelRefusal::ConeHalfAngle`] for a cone outside 0 to a quarter turn.
    pub fn of(
        surface: &Surface,
        thickness: Length,
        roll: RollNeutral,
    ) -> Result<Self, PanelRefusal> {
        match *surface {
            Surface::Plane => Ok(Self::Plane),
            Surface::Cylinder { radius, material } => {
                let neutral = (radius + roll.neutral_offset(material, thickness)).mm();
                if radius.mm() > 0.0 && neutral > 0.0 && neutral.is_finite() {
                    Ok(Self::Roll { radius: neutral })
                } else {
                    Err(PanelRefusal::RollRadius)
                }
            }
            Surface::Cone {
                half_angle,
                material,
            } => {
                if !(half_angle > 0.0 && half_angle < FRAC_PI_2) {
                    return Err(PanelRefusal::ConeHalfAngle);
                }
                // Offset along the normal by h, a cone's apex moves along the axis and every
                // point's distance from it along its ruling changes by h / tan(half angle).
                let h = roll.neutral_offset(material, thickness).mm();
                Ok(Self::Cone {
                    shift: h / fmath::tan(half_angle),
                    scale: fmath::sin(half_angle),
                })
            }
        }
    }

    /// The flat point of the parameters `p`.
    #[must_use]
    pub fn point(&self, p: Point2) -> Point2 {
        match *self {
            Self::Plane => p,
            Self::Roll { radius } => Point2::new(p.x, p.y * radius),
            Self::Cone { shift, scale } => {
                let (s, c) = fmath::sin_cos(p.y * scale);
                Point2::new(c * (p.x + shift), s * (p.x + shift))
            }
        }
    }

    /// The parameters of a flat point: [`Chart::point`] undone. A cone's angle is the one nearest
    /// `near` (radians round its axis).
    #[must_use]
    pub fn param(&self, p: Point2, near: f64) -> Point2 {
        match *self {
            Self::Plane => p,
            Self::Roll { radius } => Point2::new(p.x, p.y / radius),
            Self::Cone { shift, scale } => {
                let turn = fmath::atan2(p.y, p.x);
                let turn = turn + ((near * scale - turn) / TAU).round() * TAU;
                Point2::new(fmath::hypot(p.x, p.y) - shift, turn / scale)
            }
        }
    }

    /// The parameter direction `v` at `p`, flattened: the chart's derivative there.
    #[must_use]
    pub fn push(&self, p: Point2, v: Vec2) -> Vec2 {
        match *self {
            Self::Plane => v,
            Self::Roll { radius } => Vec2::new(v.x, v.y * radius),
            Self::Cone { shift, scale } => {
                let (s, c) = fmath::sin_cos(p.y * scale);
                let out = Vec2::new(c, s);
                out * v.x + out.perp() * ((p.x + shift) * scale * v.y)
            }
        }
    }

    /// `seg`'s flat image ([`Followed`]).
    ///
    /// # Errors
    /// On a cone, [`PanelRefusal::ConeApex`] where the neutral surface would pass its apex
    /// within the segment's box, and [`PanelRefusal::ConeSpiral`] where no finite bound on its
    /// image's derivatives is had.
    pub fn follow(&self, seg: &Segment, aim: Aim) -> Result<Followed, PanelRefusal> {
        if let Self::Cone { shift, .. } = *self
            && !seg.bounds().is_some_and(|h| h.x_min() + shift > 0.0)
        {
            return Err(PanelRefusal::ConeApex);
        }
        self.follow_placed(seg, aim)
    }

    /// `outline`'s flat image ([`Flat`]).
    ///
    /// # Errors
    /// On a cone, [`PanelRefusal::ConeApex`] where the neutral surface would pass its apex
    /// within any loop's box (checked before any curve is followed),
    /// [`PanelRefusal::ConeOverlap`] where the outer loop's box spans more than a full turn
    /// round the axis once flattened (a line's and an arc's box is its own, a curve's its
    /// control points'), then the first
    /// [`PanelRefusal::ConeSpiral`] of [`Chart::follow`].
    pub fn flatten(&self, outline: &Outline, aim: Aim) -> Result<Flat, PanelRefusal> {
        if let Self::Cone { shift, .. } = *self {
            for lp in outline.loops() {
                let mut boxes = lp.iter().map(Segment::bounds);
                if !boxes.all(|h| h.is_some_and(|h| h.x_min() + shift > 0.0)) {
                    return Err(PanelRefusal::ConeApex);
                }
            }
            // Past a full turn round the apex the flat would lie over itself: the outline's
            // angles round the axis, scaled, may span a full turn and no more, within
            // `OVERLAP_TOL` (mm) at its furthest from the apex.
            if let (Self::Cone { scale, .. }, Some(b)) = (
                *self,
                outline
                    .outer()
                    .iter()
                    .filter_map(Segment::bounds)
                    .reduce(Extent2d::union),
            ) && (b.y_max() - b.y_min()) * scale - TAU > OVERLAP_TOL / (b.x_max() + shift)
            {
                return Err(PanelRefusal::ConeOverlap);
            }
        }
        let mut deviation = 0.0_f64;
        let mut from = Vec::new();
        let mut map_loop = |lp: &[Segment]| -> Result<Vec<Segment>, PanelRefusal> {
            let (mut segs, mut origin) = (Vec::new(), Vec::new());
            for (i, s) in lp.iter().enumerate() {
                let f = self.follow_placed(s, aim)?;
                deviation = deviation.max(f.deviation);
                origin.extend(core::iter::repeat_n(i, f.segs.len()));
                segs.extend(f.segs);
            }
            from.push(origin);
            Ok(segs)
        };
        let outer = map_loop(outline.outer())?;
        let holes = outline
            .holes()
            .iter()
            .map(|h| map_loop(h))
            .collect::<Result<_, _>>()?;
        // Each chart keeps every point's image (so every joint) and turns no loop over: a roll's
        // and a cone's (with the apex outside) have a positive Jacobian.
        Ok(Flat {
            outline: Outline::from_checked(outer, holes),
            from,
            deviation,
        })
    }

    /// [`Chart::follow`] past its apex check.
    fn follow_placed(&self, seg: &Segment, aim: Aim) -> Result<Followed, PanelRefusal> {
        match *self {
            Self::Plane => Ok(Followed {
                segs: vec![*seg],
                deviation: 0.0,
            }),
            Self::Roll { radius } => Ok(self.roll(seg, radius)),
            Self::Cone { shift, scale } => cone(seg, shift, scale, aim),
        }
    }

    /// A segment on a roll, whose map `(x, y) -> (x, y radius)` is affine: a line's, a
    /// hyperbola's, a cubic's and a Bézier's control points mapped; an arc's pieces of at most a
    /// quarter turn (the pin's conic pieces) each the exact arc of the ellipse it maps to, its
    /// angle kept as its parameter; an ellipse arc the ellipse its axes map to, put on its
    /// principal axes (its parameter shifted by a constant angle, so kept as a fraction).
    fn roll(&self, seg: &Segment, radius: f64) -> Followed {
        let m = |p: Point2| self.point(p);
        let mv = |v: Vec2| Vec2::new(v.x, v.y * radius);
        let segs = match *seg {
            Segment::Line { start, end } => vec![Segment::line(m(start), m(end))],
            Segment::Arc { .. } | Segment::Circle { .. } => {
                let (Some((centre, r, _, sweep)), Some(round)) =
                    (crate::seg::circle_frame(seg), crate::seg::Round::of(seg))
                else {
                    // Both read every arc and circle; were it not so, the infinite
                    // deviation refuses the follow rather than dropping the segment.
                    return Followed {
                        segs: vec![*seg],
                        deviation: f64::INFINITY,
                    };
                };
                let sense = if sweep < 0.0 {
                    Sense::Reversed
                } else {
                    Sense::Forward
                };
                round
                    .pieces()
                    .into_iter()
                    .map(|(a, _, b, _)| {
                        Segment::ellipse(m(centre), Vec2::new(r, 0.0), radius, [m(a), m(b)], sense)
                    })
                    .collect()
            }
            Segment::Ellipse {
                centre,
                start,
                end,
                sense,
                ..
            } => match crate::seg::ellipse_frame(seg) {
                Some((_, ma, na, _, _)) => {
                    let (ma, na) = (mv(ma), mv(na));
                    // The principal axes of `c + M' cos φ + N' sin φ`: at `φ*` with
                    // `tan 2φ* = 2 M'·N' / (|M'|² − |N'|²)`.
                    let phi = 0.5 * fmath::atan2(2.0 * ma.dot(na), ma.dot(ma) - na.dot(na));
                    let (s, c) = fmath::sin_cos(phi);
                    let major = ma * c + na * s;
                    let minor = na * c - ma * s;
                    vec![Segment::ellipse(
                        m(centre),
                        major,
                        minor.length() / major.length(),
                        [m(start), m(end)],
                        sense,
                    )]
                }
                None => vec![*seg],
            },
            Segment::Conic {
                start,
                apex,
                end,
                weight,
            } => vec![Segment::Conic {
                start: m(start),
                apex: m(apex),
                end: m(end),
                weight,
            }],
            Segment::Cubic { start, c1, c2, end } => {
                vec![Segment::cubic(m(start), m(c1), m(c2), m(end))]
            }
            Segment::Bezier(b) => {
                let points: Vec<Point2> = b.controls().iter().copied().map(m).collect();
                Segment::bezier(&points).map_or_else(Vec::new, |s| vec![s])
            }
            _ => vec![*seg],
        };
        let far = seg
            .control_points()
            .iter()
            .map(|p| p.to_vec().length())
            .fold(0.0, f64::max);
        Followed {
            segs,
            deviation: ROUNDING * far * radius.max(1.0),
        }
    }
}

/// A circular arc as rational quadratic pieces of at most a quarter turn each, `(start, apex,
/// end, weight)`: exact, and kept exact by any affine map. The arc's own ends are its first
/// piece's start and its last piece's end.
pub(crate) fn arc_as_conics(
    centre: Point2,
    start: Point2,
    end: Point2,
    sense: Sense,
) -> Vec<(Point2, Point2, Point2, f64)> {
    let [r, a0, sweep] = arc_angles(centre, start, end, sense);
    let n = (sweep.abs() / FRAC_PI_2).ceil().clamp(1.0, 4.0) as usize;
    let step = sweep / n as f64;
    let half = step / 2.0;
    let on = |k: usize| match k {
        0 => start,
        k if k == n => end,
        k => {
            let (s, c) = fmath::sin_cos(a0 + step * k as f64);
            centre + Vec2::new(c, s) * r
        }
    };
    let w = fmath::cos(half);
    (0..n)
        .map(|k| {
            let (s, c) = fmath::sin_cos(a0 + step * k as f64 + half);
            (on(k), centre + Vec2::new(c, s) * (r / w), on(k + 1), w)
        })
        .collect()
}

/// How far a cone's image of a point `r` from the apex at angle `turn` may lie from the exact
/// one: the rounding of the angle and of its sine and cosine.
fn image_slack(r: f64, turn: f64) -> f64 {
    ROUNDING * r.abs() * (1.0 + turn.abs())
}

/// A segment on a cone: a ruling (a line of one angle) is a line, a circle round the axis (a
/// line of one distance) arcs about the apex, and any other curve is followed by proved cubic
/// pieces ([`proved`]).
fn cone(seg: &Segment, shift: f64, scale: f64, aim: Aim) -> Result<Followed, PanelRefusal> {
    let chart = Chart::Cone { shift, scale };
    if let Segment::Line { start: a, end: b } = *seg {
        if a.y == b.y {
            let r = (a.x + shift).abs().max((b.x + shift).abs());
            return Ok(Followed {
                segs: vec![Segment::Line {
                    start: chart.point(a),
                    end: chart.point(b),
                }],
                deviation: image_slack(r, a.y * scale),
            });
        }
        if a.x == b.x
            && let Some(f) = ring(&chart, a, b, shift, scale)
        {
            return Ok(f);
        }
    }
    proved(&chart, seg, shift, scale, aim.0)
}

/// The line from `a` to `b` of one distance from a cone's apex: arcs about the apex of at most a
/// half turn each. `None` where an arc's ends do not read back as the turn it is (a turn so
/// small that its ends round together or past each other), which [`proved`] follows instead.
fn ring(chart: &Chart, a: Point2, b: Point2, shift: f64, scale: f64) -> Option<Followed> {
    let turn = (b.y - a.y) * scale;
    let n = (turn.abs() / PI).ceil().max(1.0);
    if n.is_nan() || n > hermite::MAX_PIECES as f64 {
        return None;
    }
    let n = n as usize;
    let sense = if turn > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let at = |k: usize| match k {
        0 => a,
        k if k == n => b,
        k => Point2::new(a.x, a.y + (b.y - a.y) * (k as f64 / n as f64)),
    };
    let points: Vec<Point2> = (0..=n).map(|k| chart.point(at(k))).collect();
    let centre = Point2::new(0.0, 0.0);
    let mut segs = Vec::with_capacity(n);
    for w in points.windows(2) {
        let &[start, end] = w else {
            return None;
        };
        let arc = Segment::Arc {
            centre,
            start,
            end,
            sense,
        };
        let [_, _, sweep] = arc_angles(centre, start, end, sense);
        let miss = (sweep - turn / n as f64).abs();
        if crate::seg::check_segment(&arc).is_err() || miss.is_nan() || miss >= FRAC_PI_2 {
            return None;
        }
        segs.push(arc);
    }
    let r = a.x + shift;
    let far = (a.y * scale).abs().max((b.y * scale).abs());
    Some(Followed {
        segs,
        // Each end's rounding, and the arc's radius the mean of its ends'.
        deviation: image_slack(r, far) + ROUNDING * r.abs(),
    })
}

/// `seg` on a cone followed by cubic Hermite pieces, each proved within `aim` of its image.
///
/// A conic or a Bézier is first cut into parts ([`parts`]) wherever the parts' own bounds call
/// for fewer pieces than the whole's: one set of [`hermite::Rates`] for a whole segment of uneven
/// speed (a conic of weight far from 1) charges every step the fastest part's rates. Each part
/// is proved on its own ([`Proof`]), within `aim` less the rounding of the cuts that made it.
fn proved(
    chart: &Chart,
    seg: &Segment,
    shift: f64,
    s: f64,
    aim: f64,
) -> Result<Followed, PanelRefusal> {
    let parts = parts(seg, shift, s, aim);
    let cut = cut_slack(seg, shift, s);
    let mut segs = Vec::new();
    let mut deviation = 0.0_f64;
    for (part, depth) in &parts {
        let carried = cut * f64::from(*depth);
        let followed = Proof::of(part, shift, s)
            .ok_or(PanelRefusal::ConeSpiral)?
            .follow(chart, aim - carried)?;
        segs.extend(followed.segs);
        deviation = deviation.max(followed.deviation + carried);
    }
    Ok(Followed { segs, deviation })
}

/// How deep [`parts`] cuts at most: up to `2⁸` parts.
const MAX_CUTS: u32 = 8;

/// How far (mm) a cone's flat may run past a full turn round its apex, at its furthest from it,
/// before it is read as lying over itself.
const OVERLAP_TOL: f64 = 1e-6;

/// `seg` cut in halves, and those in halves, while the halves' own starting counts
/// ([`Proof::start`]) sum to fewer than their whole's, to at most [`MAX_CUTS`] deep; each part
/// with how many cuts made it. A line or an arc, whose rates are even, stays whole.
fn parts(seg: &Segment, shift: f64, s: f64, aim: f64) -> Vec<(Segment, u32)> {
    let mut out = Vec::new();
    let mut todo = vec![(*seg, 0_u32)];
    while let Some((part, depth)) = todo.pop() {
        let even = matches!(part, Segment::Line { .. } | Segment::Arc { .. });
        let start = |p: &Segment| Proof::of(p, shift, s).map(|f| f.start(aim));
        let halves = if even || depth >= MAX_CUTS {
            None
        } else {
            part.split_at(0.5)
                .filter(|(l, r)| match (start(&part), start(l), start(r)) {
                    (Some(whole), Some(nl), Some(nr)) => whole > 1 && nl + nr < whole,
                    _ => false,
                })
        };
        if let Some((l, r)) = halves {
            // The right half first on the stack, so the parts come out in order.
            todo.push((r, depth + 1));
            todo.push((l, depth + 1));
        } else {
            out.push((part, depth));
        }
    }
    out
}

/// At least how far one cut ([`Segment::split_at`]) moves a part's image from the image of the
/// stretch of `seg` it stands for: the rounding of the cut's points and weight, generously
/// `8 · ROUNDING` of the furthest control point, carried by the chart's rate at most
/// `max(s R, 1)` at the hull's furthest `R`.
fn cut_slack(seg: &Segment, shift: f64, s: f64) -> f64 {
    let far = seg
        .control_points()
        .iter()
        .map(|p| p.to_vec().length())
        .fold(0.0, f64::max);
    let widest = seg.bounds().map_or(f64::INFINITY, |h| {
        (h.x_min() + shift).abs().max((h.x_max() + shift).abs())
    });
    8.0 * ROUNDING * far * (s * widest).max(1.0) * (1.0 + ROUNDING)
}

/// What [`proved`] needs of one segment on a cone, from its own [`hermite::Rates`].
///
/// The cone's chart `F(x, y) = (x + shift) e^{i s y}` has `|F⁽ᵏ⁾[vᵏ]| = sᵏ⁻¹ |v_y|ᵏ⁻¹
/// √(s² R² v_y² + k² v_x²)` at distance `R` from the apex, so its `k`-th derivative is at most
/// `sᵏ⁻¹ max(s R, k)` as a symmetric multilinear map (its norm that of its polynomial, Banach).
/// A step's `R` is at most its start's distance plus the segment's rate times the step, or the
/// segment's box's furthest. A line's image has the exact fourth derivative
/// `(s v_y)³ √(s² R² v_y² + 16 v_x²)` along it, at its further end's `R`: the pin's spiral
/// bound. Any other segment's goes through [`hermite::fourth`] with [`hermite::rates`].
///
/// Each piece's bound adds the rounding of its ends' points and rates and of the segment's own
/// points ([`hermite::Rates::slack`]) carried by the chart.
struct Proof {
    /// The segment's parameter prepared once for the many points a follow reads.
    points: SegmentPoints,
    shift: f64,
    s: f64,
    rates: hermite::Rates,
    turn: f64,
    widest: f64,
    line: Option<(Point2, Vec2)>,
}

impl Proof {
    fn of(seg: &Segment, shift: f64, s: f64) -> Option<Self> {
        let rates = hermite::rates(seg)?;
        let hull = seg.bounds()?;
        Some(Self {
            points: seg.points(),
            shift,
            s,
            rates,
            turn: s * hull.y_min().abs().max(hull.y_max().abs()),
            widest: (hull.x_min() + shift)
                .abs()
                .max((hull.x_max() + shift).abs())
                * (1.0 + ROUNDING),
            line: match *seg {
                Segment::Line { start, end } => Some((start, end - start)),
                _ => None,
            },
        })
    }

    /// At most the distance from the apex over the step from `t0` to `t1`.
    fn reach(&self, t0: f64, t1: f64) -> f64 {
        let up = 1.0 + ROUNDING;
        let shift = self.shift;
        if let Some((a, d)) = self.line {
            let r = |t: f64| (a.x + shift + t * d.x).abs();
            r(t0).max(r(t1)) * up + ROUNDING * (a.x.abs() + shift.abs() + d.x.abs())
        } else {
            let [c1, ..] = self.rates.bounds;
            let x0 = self.points.point(t0).x;
            let near = ((x0 + shift).abs() + c1 * (t1 - t0) + self.rates.slack) * up;
            near.min(self.widest)
        }
    }

    /// At most the image's fourth derivative over a step that keeps within `r` of the apex.
    fn f4(&self, r: f64) -> f64 {
        let (s, up) = (self.s, 1.0 + ROUNDING);
        if let Some((_, d)) = self.line {
            let dt = s * d.y;
            fmath::powi(dt.abs(), 3) * (dt * dt * r * r + 16.0 * d.x * d.x).sqrt() * up * up
        } else {
            let sr = s * r;
            let g = [
                sr.max(1.0) * up,
                s * sr.max(2.0) * up,
                s * s * sr.max(3.0) * up,
                s * s * s * sr.max(4.0) * up,
            ];
            hermite::fourth(self.rates.bounds, g)
        }
    }

    /// At most how far the piece from `t0` to `t1` lies from the image.
    fn off(&self, t0: f64, t1: f64) -> Option<f64> {
        let (r, h) = (self.reach(t0, t1), t1 - t0);
        let [c1, ..] = self.rates.bounds;
        let g1 = (self.s * r).max(1.0);
        let slack =
            ROUNDING * (2.0 * r * (1.0 + self.turn) + 2.0 * g1 * c1 * h) + g1 * self.rates.slack;
        let d = hermite::remainder(h, self.f4(r)) + slack;
        d.is_finite().then_some(d)
    }

    /// The even steps the whole segment's bound calls for.
    fn start(&self, aim: f64) -> usize {
        hermite::even_steps(self.f4(self.reach(0.0, 1.0).min(self.widest)), aim)
    }

    fn follow(&self, chart: &Chart, aim: f64) -> Result<Followed, PanelRefusal> {
        let nodes = hermite::nodes(|t0, t1| self.off(t0, t1), self.start(aim), aim)
            .ok_or(PanelRefusal::ConeSpiral)?;
        let at = |t: f64| {
            let q = self.points.point(t);
            (chart.point(q), chart.push(q, self.points.derivative(t)), t)
        };
        let ends: Vec<(Point2, Vec2, f64)> = nodes.params.iter().map(|&t| at(t)).collect();
        let segs = ends
            .windows(2)
            .filter_map(|w| match *w {
                [(p0, d0, t0), (p3, d3, t1)] => Some(hermite::cubic(p0, d0, p3, d3, t1 - t0)),
                _ => None,
            })
            .collect();
        Ok(Followed {
            segs,
            deviation: nodes.bound,
        })
    }
}
