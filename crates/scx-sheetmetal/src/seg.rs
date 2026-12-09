// Written for solidcorex. Apache-2.0.
//! The loose 2-D segments a panel's outline is given in, and the measures scx-sheetmetal reads
//! off the checked [`Segment`]s it holds (research 78 Q10, PF1609).
//!
//! A [`Seg`] is loose input: [`Seg::to_segment`] checks it and makes the [`Segment`] every
//! outline, rip and flat pattern is drawn with, through the one loose-to-checked path
//! ([`Segment::from_loose`]). A segment runs from its start to its end as its parameter `t`
//! runs from 0 to 1 ([`Segment::point_at`]'s). Its ends are data, never computed:
//! [`SegMeasure::at`] gives them back exactly at 0 and 1, so loops whose joints are exact stay
//! exact through every map that maps points (research 72 §14.6).
//!
//! | pin (`prism/profile.rs` `Seg2`, `develop/seg.rs`) | here |
//! |---|---|
//! | `Arc { center, radius, start, sweep }`, angles as data | [`Seg::Arc`] with its ends as data and a [`Sense`], made [`Segment::Arc`] |
//! | `Conic` of any weight, parameter the rational one | [`Segment::conic`]'s kind: below 1 an [`Segment::Ellipse`] where certified (else the held [`Segment::Conic`], PF1614), its parameter the ellipse's angle (PF1609: a crossing's or a cut's parameter on such a conic moves; the points do not) |
//! | `Bezier { n, p: [Vec2; 10] }`, a degree and a fixed array | [`Seg::Bezier`] with a `Vec` of its points, degree 1 to [`MAX_BEZIER_DEGREE`]; checked, degree 1 to 3 the line or cubic it is |
//! | `area_term() -> Option<(f64, f64)>` | [`SegMeasure::area_term`] returns a [`Measure`] |
//! | `length()` by five-point Gauss-Legendre, no bound | scx-planar's [`Segment::length`] encloses the length within a stated distance |
//! | `start_tangent` falling back to the X axis | not ported: a caller asks [`Segment::derivative_at`] |
//! | `split_at` with a margin past the ends | scx-planar's [`Segment::split_at`] inside the segment only; a box is [`Segment::bounds`] |
//! | `closest_param` by sampling and Newton | not ported (SH4) |

use core::f64::consts::{PI, TAU};

use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::motion2::Rigid2;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{Bezier, Degenerate, LooseFault, Seg2, Segment};

use crate::chart::arc_as_conics;

/// The highest degree of a [`Seg::Bezier`]: the pin's.
pub const MAX_BEZIER_DEGREE: usize = 9;

/// How far an arc's end may lie from the circle its start is on, as a fraction of the radius.
pub const ARC_RADIUS_TOL: f64 = 1e-9;

/// A loose 2-D segment, from `start` to `end`, as an outline is given: checked and made a
/// [`Segment`] by [`Seg::to_segment`]; [`Outline::new`](crate::Outline::new) and
/// [`Sheet::new`](crate::Sheet::new) check every one they are given.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Seg {
    /// The straight segment.
    Line {
        /// First end.
        start: Point2,
        /// Second end.
        end: Point2,
    },
    /// The circular arc about `centre` from `start` to `end`: counter-clockwise for
    /// [`Sense::Forward`], clockwise for [`Sense::Reversed`], less than a whole turn. Its angle
    /// runs evenly with its parameter. The ends lie on one circle within [`ARC_RADIUS_TOL`].
    Arc {
        /// The circle's centre.
        centre: Point2,
        /// First end.
        start: Point2,
        /// Second end.
        end: Point2,
        /// The sense of travel about the centre.
        sense: Sense,
    },
    /// The rational quadratic from `start` to `end` with `apex` between them of `weight` (the
    /// ends of weight 1): an ellipse's arc below weight 1, a parabola's at 1, a hyperbola's
    /// above.
    Conic {
        /// First end.
        start: Point2,
        /// The middle control point.
        apex: Point2,
        /// Second end.
        end: Point2,
        /// The middle point's weight: above 0.
        weight: f64,
    },
    /// The cubic Bézier of these control points, the first and last its ends.
    Cubic {
        /// The control points.
        points: [Point2; 4],
    },
    /// The Bézier of these control points, of degree one less than their number: 1 to
    /// [`MAX_BEZIER_DEGREE`].
    Bezier {
        /// The control points.
        points: Vec<Point2>,
    },
}

/// Why a [`Seg`] is refused by [`Seg::check`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SegFault {
    /// A coordinate or the weight is not finite.
    NotFinite,
    /// No length to it: a line, an arc or a Bézier whose ends are one point, or an arc of
    /// radius 0.
    Degenerate,
    /// An arc whose end is not on its start's circle ([`ARC_RADIUS_TOL`]).
    ArcRadius,
    /// A conic's weight is not above 0.
    Weight,
    /// A Bézier of fewer than two or more than `MAX_BEZIER_DEGREE + 1` points.
    Degree,
}

impl core::fmt::Display for SegFault {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::NotFinite => "a coordinate or the weight is not finite",
            Self::Degenerate => "the segment has no length",
            Self::ArcRadius => "an arc's end is not on its start's circle",
            Self::Weight => "a conic's weight is not above 0",
            Self::Degree => "a Bezier has too few or too many points",
        })
    }
}

/// A measured quantity and a proved bound on how far it lies from the true one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Measure {
    /// The value.
    pub value: f64,
    /// The true value lies within this of [`Measure::value`]: 0 or more.
    pub within: f64,
}

impl Measure {
    /// The sum of two measures.
    #[must_use]
    pub fn plus(self, o: Self) -> Self {
        let value = self.value + o.value;
        Self {
            value,
            within: self.within + o.within + gamma(1) * value.abs(),
        }
    }

    /// Whether the true value is surely above 0, surely below it, or neither.
    #[must_use]
    pub fn sign(self) -> Option<bool> {
        if self.value > self.within {
            Some(true)
        } else if -self.value > self.within {
            Some(false)
        } else {
            None
        }
    }
}

/// The arc's radius (the mean of its ends'), its start angle and its signed sweep.
pub(crate) fn arc_angles(centre: Point2, start: Point2, end: Point2, sense: Sense) -> [f64; 3] {
    let (u, v) = (start - centre, end - centre);
    let turn = fmath::atan2(u.cross(v), u.dot(v));
    let sweep = match sense {
        Sense::Forward if turn <= 0.0 => turn + TAU,
        Sense::Reversed if turn >= 0.0 => turn - TAU,
        _ => turn,
    };
    let radius = 0.5 * (u.length() + v.length());
    [radius, fmath::atan2(u.y, u.x), sweep]
}

/// `C(n, i)` for every `i` from 0 to `n`.
fn binomials(n: usize) -> Vec<f64> {
    let mut out = Vec::with_capacity(n + 1);
    let mut c = 1.0;
    for i in 0..=n {
        out.push(c);
        c = c * (n - i) as f64 / (i + 1) as f64;
    }
    out
}

/// A homogeneous 2-D point: its weighted coordinates and its weight.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Hom {
    pub(crate) xy: Vec2,
    pub(crate) w: f64,
}

impl Hom {
    fn of(p: Point2, w: f64) -> Self {
        Self {
            xy: p.to_vec() * w,
            w,
        }
    }
}

/// A conic's three homogeneous control points.
fn conic_hom(start: Point2, apex: Point2, end: Point2, weight: f64) -> [Hom; 3] {
    [
        Hom::of(start, 1.0),
        Hom::of(apex, weight),
        Hom::of(end, 1.0),
    ]
}

impl Seg {
    /// The loose segment moved by `m`: its points move, an arc's centre with them, and an arc
    /// keeps its sense. Exact for every kind, since a rigid motion maps each one to one of its
    /// own kind.
    #[must_use]
    pub fn moved(&self, m: &Rigid2) -> Self {
        let m = |p: Point2| m.point(p);
        match *self {
            Self::Line { start, end } => Self::Line {
                start: m(start),
                end: m(end),
            },
            Self::Arc {
                centre,
                start,
                end,
                sense,
            } => Self::Arc {
                centre: m(centre),
                start: m(start),
                end: m(end),
                sense,
            },
            Self::Conic {
                start,
                apex,
                end,
                weight,
            } => Self::Conic {
                start: m(start),
                apex: m(apex),
                end: m(end),
                weight,
            },
            Self::Cubic { points } => Self::Cubic {
                points: points.map(m),
            },
            Self::Bezier { ref points } => Self::Bezier {
                points: points.iter().copied().map(m).collect(),
            },
        }
    }

    /// Whether it is a segment: [`SegFault`] says why not.
    ///
    /// # Errors
    /// The first fault found, finiteness first.
    pub fn check(&self) -> Result<(), SegFault> {
        let points = self.loose_points();
        let weight_finite = match *self {
            Self::Conic { weight, .. } => weight.is_finite(),
            _ => true,
        };
        if !(points.iter().copied().all(Point2::is_finite) && weight_finite) {
            return Err(SegFault::NotFinite);
        }
        let (first, last) = (self.loose_start(), self.loose_end());
        match self {
            Self::Line { start, end } => {
                if start == end {
                    return Err(SegFault::Degenerate);
                }
            }
            &Self::Arc {
                centre, start, end, ..
            } => {
                let (u, v) = (start - centre, end - centre);
                let (ru, rv) = (u.length(), v.length());
                if start == end || ru.is_nan() || ru <= 0.0 || rv.is_nan() || rv <= 0.0 {
                    return Err(SegFault::Degenerate);
                }
                if (ru - rv).abs() > ARC_RADIUS_TOL * ru.max(rv) {
                    return Err(SegFault::ArcRadius);
                }
            }
            &Self::Conic { weight, .. } => {
                if weight.is_nan() || weight <= 0.0 {
                    return Err(SegFault::Weight);
                }
                if first == last {
                    return Err(SegFault::Degenerate);
                }
            }
            Self::Cubic { .. } => {
                if points.iter().all(|p| *p == first) {
                    return Err(SegFault::Degenerate);
                }
            }
            Self::Bezier { points } => {
                if !(2..=MAX_BEZIER_DEGREE + 1).contains(&points.len()) {
                    return Err(SegFault::Degree);
                }
                if points.iter().all(|p| *p == first) {
                    return Err(SegFault::Degenerate);
                }
            }
        }
        Ok(())
    }

    /// The checked [`Segment`] it is: [`Seg::check`], then the one path from loose to checked
    /// data. A line, a conic, a cubic and a Bézier go through scx-profile's `Seg2` and
    /// [`Segment::from_loose`] (a conic below weight 1 is the arc of its ellipse where that is
    /// certified, else held as its rational form, PF1614; at 1 the parabola's cubic; above 1 a
    /// hyperbola's arc; a Bézier of degree 1 to 3 the line or
    /// cubic it is). An arc, whose ends are data here (`Seg2`'s arc holds angles, which would
    /// recompute them), is [`Segment::arc`], the constructor `from_loose` builds arcs with.
    ///
    /// # Errors
    /// [`Seg::check`]'s fault; [`SegFault::Weight`] for a conic weight not above
    /// [`scx_planar::MIN_CONIC_WEIGHT`].
    pub fn to_segment(&self) -> Result<Segment, SegFault> {
        self.check()?;
        let loose = match *self {
            Self::Arc {
                centre,
                start,
                end,
                sense,
            } => return Ok(Segment::arc(centre, start, end, sense)),
            Self::Line { start, end } => Seg2::Line { a: start, b: end },
            Self::Conic {
                start,
                apex,
                end,
                weight,
            } => Seg2::Conic {
                a: start,
                apex,
                b: end,
                w: weight,
            },
            Self::Cubic {
                points: [p0, p1, p2, p3],
            } => Seg2::Cubic { p0, p1, p2, p3 },
            Self::Bezier { ref points } => {
                Seg2::Bezier(Bezier::new(points).map_err(|_| SegFault::Degree)?)
            }
        };
        Segment::from_loose(&loose, Resolution::DEFAULT).map_err(|f| match f {
            LooseFault::NotFinite => SegFault::NotFinite,
            LooseFault::Degenerate(Degenerate::Weight) => SegFault::Weight,
            _ => SegFault::Degenerate,
        })
    }

    fn loose_points(&self) -> Vec<Point2> {
        match self {
            Self::Line { start, end } => vec![*start, *end],
            Self::Arc {
                centre, start, end, ..
            } => vec![*start, *centre, *end],
            Self::Conic {
                start, apex, end, ..
            } => vec![*start, *apex, *end],
            Self::Cubic { points } => points.to_vec(),
            Self::Bezier { points } => points.clone(),
        }
    }

    fn loose_start(&self) -> Point2 {
        self.loose_points()
            .first()
            .copied()
            .unwrap_or(Point2::new(f64::NAN, f64::NAN))
    }

    fn loose_end(&self) -> Point2 {
        match self {
            Self::Arc { end, .. } => *end,
            _ => self
                .loose_points()
                .last()
                .copied()
                .unwrap_or(Point2::new(f64::NAN, f64::NAN)),
        }
    }
}

/// Whether a checked [`Segment`] is one the sheet reads: [`SegFault`] says why not. The same
/// rules as [`Seg::check`]: every point finite; a line, an arc, an ellipse arc or a curve whose
/// ends (or every control point) are one point degenerate; an arc's ends on one circle within
/// [`ARC_RADIUS_TOL`]; a whole circle of radius above 0.
///
/// # Errors
/// The first fault found, finiteness first.
pub fn check_segment(seg: &Segment) -> Result<(), SegFault> {
    let points = seg.control_points();
    let weight_finite = match *seg {
        Segment::Conic { weight, .. } => weight.is_finite(),
        Segment::Ellipse { ratio, .. } => ratio.is_finite(),
        Segment::Circle { radius, .. } => radius.is_finite(),
        _ => true,
    };
    if !(points.iter().copied().all(Point2::is_finite) && weight_finite) {
        return Err(SegFault::NotFinite);
    }
    let first = seg.start();
    match *seg {
        Segment::Arc {
            centre, start, end, ..
        } => {
            let (u, v) = (start - centre, end - centre);
            let (ru, rv) = (u.length(), v.length());
            if start == end || ru.is_nan() || ru <= 0.0 || rv.is_nan() || rv <= 0.0 {
                return Err(SegFault::Degenerate);
            }
            if (ru - rv).abs() > ARC_RADIUS_TOL * ru.max(rv) {
                return Err(SegFault::ArcRadius);
            }
        }
        Segment::Circle { radius, .. } => {
            if radius.is_nan() || radius <= 0.0 {
                return Err(SegFault::Degenerate);
            }
        }
        Segment::Conic { weight, .. } => {
            // a held conic: above the floor and not 1 (below 1 an ellipse arc whose axes
            // scx-planar could not certify, PF1614)
            if weight.is_nan() || weight <= scx_planar::MIN_CONIC_WEIGHT || weight == 1.0 {
                return Err(SegFault::Weight);
            }
            if first == seg.end() {
                return Err(SegFault::Degenerate);
            }
        }
        Segment::Line { start, end } | Segment::Ellipse { start, end, .. } => {
            if start == end {
                return Err(SegFault::Degenerate);
            }
        }
        _ => {
            if points.iter().all(|p| *p == first) {
                return Err(SegFault::Degenerate);
            }
        }
    }
    Ok(())
}

/// `seg` moved by a rigid motion, `m` its map of points and `v` of vectors: each kind maps to
/// one of its own, an arc and a circle keeping their sense, an ellipse its ratio.
pub(crate) fn moved(
    seg: &Segment,
    m: impl Fn(Point2) -> Point2,
    v: impl Fn(Vec2) -> Vec2,
) -> Segment {
    match *seg {
        Segment::Line { start, end } => Segment::line(m(start), m(end)),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Segment::arc(m(centre), m(start), m(end), sense),
        Segment::Circle {
            centre,
            radius,
            seam,
            sense,
        } => {
            let turned = v(seam.as_vec());
            match turned.normalized() {
                Some(seam) => Segment::circle_from(m(centre), radius, seam, sense),
                // a rigid motion keeps a unit vector one: only a motion of non-finite numbers
                // gets here, and the circle is left as given for the check to refuse
                None => *seg,
            }
        }
        Segment::Ellipse {
            centre,
            major,
            ratio,
            start,
            end,
            sense,
        } => Segment::ellipse(m(centre), v(major), ratio, [m(start), m(end)], sense),
        Segment::Cubic { start, c1, c2, end } => Segment::cubic(m(start), m(c1), m(c2), m(end)),
        Segment::Conic {
            start,
            apex,
            end,
            weight,
        } => Segment::Conic {
            start: m(start),
            apex: m(apex),
            end: m(end),
            weight,
        },
        Segment::Bezier(b) => {
            let points: Vec<Point2> = b.controls().iter().copied().map(m).collect();
            // as many controls as `b`'s, so `Bezier::new` (which refuses only a count) takes them
            Bezier::new(&points).map_or(*seg, Segment::Bezier)
        }
        _ => *seg,
    }
}

/// An ellipse arc's centre, its two semi-axes `M` and `N = ratio perp(M)`, its start angle and
/// its signed sweep: the arc is `centre + M cos φ + N sin φ`, `φ` running evenly with the
/// parameter of [`Segment::point_at`].
pub(crate) fn ellipse_frame(seg: &Segment) -> Option<(Point2, Vec2, Vec2, f64, f64)> {
    match *seg {
        Segment::Ellipse {
            centre,
            major,
            ratio,
            ..
        } => {
            let (a0, sweep) = seg.ellipse_angles()?;
            Some((centre, major, major.perp() * ratio, a0, sweep))
        }
        _ => None,
    }
}

/// An arc's or a whole circle's centre, radius (the mean of its ends' for an arc), start angle
/// and signed sweep.
pub(crate) fn circle_frame(seg: &Segment) -> Option<(Point2, f64, f64, f64)> {
    match *seg {
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let [r, a0, sweep] = arc_angles(centre, start, end, sense);
            Some((centre, r, a0, sweep))
        }
        Segment::Circle {
            centre,
            radius,
            seam,
            sense,
        } => Some((
            centre,
            radius,
            fmath::atan2(seam.y, seam.x),
            sense.sign() * TAU,
        )),
        _ => None,
    }
}

/// An arc, a whole circle or an ellipse arc, read once with everything its rational pieces
/// need, so [`Round::pieces`] cannot fail; [`Round::of`] is `None` only for any other kind.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Round {
    Arc {
        centre: Point2,
        start: Point2,
        end: Point2,
        sense: Sense,
    },
    Circle {
        centre: Point2,
        seam: Point2,
        sense: Sense,
    },
    Ellipse {
        c: Point2,
        m: Vec2,
        n: Vec2,
        a0: f64,
        sweep: f64,
        start: Point2,
        end: Point2,
    },
}

impl Round {
    /// The segment as a round kind, `None` for a line, hyperbola, cubic or Bézier.
    pub(crate) fn of(seg: &Segment) -> Option<Self> {
        match *seg {
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => Some(Self::Arc {
                centre,
                start,
                end,
                sense,
            }),
            Segment::Circle { centre, sense, .. } => Some(Self::Circle {
                centre,
                seam: seg.start(),
                sense,
            }),
            Segment::Ellipse { start, end, .. } => {
                let (c, m, n, a0, sweep) = ellipse_frame(seg)?;
                Some(Self::Ellipse {
                    c,
                    m,
                    n,
                    a0,
                    sweep,
                    start,
                    end,
                })
            }
            _ => None,
        }
    }

    /// Its rational quadratic pieces, each at most a quarter turn of its angle, as
    /// `(start, apex, end, weight)` in the order it runs, the first start and the last end
    /// the segment's own. An ellipse's are its circle's mapped by its axes (an affine map
    /// keeps a rational form and its weights).
    pub(crate) fn pieces(self) -> Vec<(Point2, Point2, Point2, f64)> {
        match self {
            Self::Arc {
                centre,
                start,
                end,
                sense,
            } => arc_as_conics(centre, start, end, sense),
            Self::Circle {
                centre,
                seam,
                sense,
            } => {
                let across = centre + (centre - seam);
                let mut out = arc_as_conics(centre, seam, across, sense);
                out.extend(arc_as_conics(centre, across, seam, sense));
                out
            }
            Self::Ellipse {
                c,
                m,
                n,
                a0,
                sweep,
                start,
                end,
            } => {
                let o = Point2::new(0.0, 0.0);
                let unit = |a: f64| {
                    let (s, co) = fmath::sin_cos(a);
                    Point2::new(co, s)
                };
                let sense = if sweep < 0.0 {
                    Sense::Reversed
                } else {
                    Sense::Forward
                };
                let map = |p: Point2| c + m * p.x + n * p.y;
                let mut out: Vec<_> = arc_as_conics(o, unit(a0), unit(a0 + sweep), sense)
                    .into_iter()
                    .map(|(a, apex, b, w)| (map(a), map(apex), map(b), w))
                    .collect();
                if let Some(first) = out.first_mut() {
                    first.0 = start;
                }
                if let Some(last) = out.last_mut() {
                    last.2 = end;
                }
                out
            }
        }
    }
}

/// A segment's rational Bézier spans as homogeneous control points, in the order it runs: a
/// line one span of degree 1, an arc, a circle or an ellipse arc its [`Round::pieces`], any
/// other curve its own control points.
pub(crate) fn spans(seg: &Segment) -> Vec<Vec<Hom>> {
    if let Some(round) = Round::of(seg) {
        return round
            .pieces()
            .into_iter()
            .map(|(a, apex, b, w)| conic_hom(a, apex, b, w).to_vec())
            .collect();
    }
    match *seg {
        Segment::Line { start, end } => vec![vec![Hom::of(start, 1.0), Hom::of(end, 1.0)]],
        _ => homogeneous(seg).into_iter().collect(),
    }
}

/// The measures scx-sheetmetal reads off a [`Segment`] beyond its own: its point with exact
/// ends, its control points, its pieces either side of a parameter, its box, its area term
/// and its length, each with a proved bound where it is a measure.
pub trait SegMeasure {
    /// Its point at `t` (0 to 1) by [`Segment::point_at`]'s parameter, in plain arithmetic
    /// ([`Segment::points`], as the pin's `Seg2::point_at`): exactly its start at 0 and its end
    /// at 1 (the ends are data, so joints stay exact through every map). A loop over many
    /// points of one segment prepares [`Segment::points`] once instead.
    fn at(&self, t: f64) -> Point2;

    /// Every point it holds: its ends, and a curve's control points, an arc's centre, a
    /// circle's or an ellipse's box corners about its centre.
    fn control_points(&self) -> Vec<Point2>;

    /// Its term of Green's integral `½ ∮ x dy − y dx`, with a proved bound on its rounding: a
    /// loop's signed area is the sum of its segments' terms.
    fn area_term(&self) -> Measure;

    /// The segment moved by `m`: each kind maps to one of its own, an arc and a circle keeping
    /// their sense (a rigid motion never reflects), an ellipse its ratio.
    #[must_use]
    fn moved(&self, m: &Rigid2) -> Segment;
}

impl SegMeasure for Segment {
    fn at(&self, t: f64) -> Point2 {
        self.points().point(t)
    }

    fn control_points(&self) -> Vec<Point2> {
        match *self {
            Segment::Line { start, end } => vec![start, end],
            Segment::Arc {
                centre, start, end, ..
            } => vec![start, centre, end],
            Segment::Circle { centre, radius, .. } => {
                let d = Vec2::new(radius, radius);
                let e = Vec2::new(radius, -radius);
                vec![self.start(), centre + d, centre + e, centre - d, centre - e]
            }
            Segment::Ellipse { start, end, .. } => {
                let mut out = vec![start];
                if let Some((c, m, n, _, _)) = ellipse_frame(self) {
                    out.extend([c + m + n, c + m - n, c - m - n, c - m + n]);
                }
                out.push(end);
                out
            }
            Segment::Cubic { start, c1, c2, end } => vec![start, c1, c2, end],
            Segment::Conic {
                start, apex, end, ..
            } => vec![start, apex, end],
            Segment::Bezier(b) => b.controls().to_vec(),
            _ => vec![self.start(), self.end()],
        }
    }

    fn area_term(&self) -> Measure {
        match *self {
            Segment::Line { start: a, end: b } => {
                let (p, q) = (a.x * b.y, a.y * b.x);
                Measure {
                    value: (p - q) * 0.5,
                    within: gamma(3) * (p.abs() + q.abs()) * 0.5,
                }
            }
            Segment::Arc {
                centre: c,
                start,
                end,
                sense,
            } => {
                let [r, _, sweep] = arc_angles(c, start, end, sense);
                let chord = end - start;
                let (p, q) = (c.x * chord.y, c.y * chord.x);
                let disc = r * r * sweep;
                // The ends' radii differ by up to ARC_RADIUS_TOL: the circle's area moves by
                // that much of its own; atan2 within a few ulps of the sweep.
                let size = p.abs() + q.abs() + disc.abs();
                let (ru, rv) = ((start - c).length(), (end - c).length());
                Measure {
                    value: (p - q + disc) * 0.5,
                    within: (gamma(16) * size + (ru - rv).abs() * 2.0 * r * sweep.abs()) * 0.5,
                }
            }
            Segment::Circle { radius, sense, .. } => {
                let value = sense.sign() * PI * radius * radius;
                Measure {
                    value,
                    within: gamma(8) * value.abs(),
                }
            }
            Segment::Ellipse { start, end, .. } => {
                let Some((c, m, n, _, sweep)) = ellipse_frame(self) else {
                    return Measure {
                        value: f64::NAN,
                        within: f64::INFINITY,
                    };
                };
                // `P × P' = c × P' + M × N` along `P = c + M cos φ + N sin φ`, so the term is
                // `½ (c × (end − start) + (M × N) sweep)`, its ends as given.
                let chord = end - start;
                let (p, q) = (c.x * chord.y, c.y * chord.x);
                let mn = m.cross(n);
                let disc = mn * sweep;
                let size = p.abs() + q.abs() + disc.abs();
                // An end off the ellipse by a fraction `δ` of its own radius there moves the
                // term by at most `δ (2 + |sweep|) a²`, `a` the longer semi-axis.
                let off = |e: Point2| {
                    let d = e - c;
                    let (x, y) = (d.dot(m) / m.dot(m), d.dot(n) / n.dot(n));
                    (fmath::hypot(x, y) - 1.0).abs()
                };
                let a2 = m.dot(m).max(n.dot(n));
                Measure {
                    value: (p - q + disc) * 0.5,
                    within: gamma(24) * size * 0.5
                        + (off(start) + off(end)) * (2.0 + sweep.abs()) * a2,
                }
            }
            Segment::Conic {
                start: a,
                apex,
                end: b,
                weight,
            } => conic_area(a, apex, b, weight),
            Segment::Cubic { start, c1, c2, end } => bezier_area(&[start, c1, c2, end]),
            Segment::Bezier(b) => bezier_area(b.controls()),
            _ => Measure {
                value: f64::NAN,
                within: f64::INFINITY,
            },
        }
    }

    fn moved(&self, m: &Rigid2) -> Segment {
        moved(self, |p| m.point(p), |v| m.vector(v))
    }
}

/// A conic's Green term: its chord's plus its control triangle's area times the factor of its
/// weight (Farin §12.4).
fn conic_area(a: Point2, apex: Point2, b: Point2, weight: f64) -> Measure {
    let (u, v) = (apex - a, b - a);
    let (p, q) = (a.x * b.y, a.y * b.x);
    let tri = u.cross(v) * 0.5;
    let Some((f, fb)) = conic_factor(weight) else {
        return Measure {
            value: f64::NAN,
            within: f64::INFINITY,
        };
    };
    let size = (p.abs() + q.abs()) * 0.5 + tri.abs() * f;
    let tri_err = gamma(6) * (u.x * v.y).abs().max((u.y * v.x).abs());
    Measure {
        value: (p - q) * 0.5 + tri * f,
        within: gamma(8) * size + tri.abs() * fb + tri_err * f,
    }
}

/// The Bernstein coefficients of the product of two Bernstein polynomials (Farin §5.2), and a
/// bound on their rounding.
fn product(a: &[f64], b: &[f64]) -> Option<(Vec<f64>, f64)> {
    let m = a.len().checked_sub(1)?;
    let n = b.len().checked_sub(1)?;
    let (cm, cn, ct) = (binomials(m), binomials(n), binomials(m + n));
    let mut out = vec![0.0; m + n + 1];
    let mut size = 0.0_f64;
    for (i, ai) in a.iter().enumerate() {
        for (j, bj) in b.iter().enumerate() {
            let f = cm.get(i)? * cn.get(j)? / ct.get(i + j)?;
            let t = ai * bj * f;
            *out.get_mut(i + j)? += t;
            size = size.max(t.abs());
        }
    }
    let count = m + n + 2;
    Some((out, gamma(4 * count + 8) * size * count as f64))
}

/// A Bézier's Green term: `½ ∫ x y′ − y x′`, the integral of a Bernstein polynomial its
/// coefficients' mean.
fn bezier_area(points: &[Point2]) -> Measure {
    let x: Vec<f64> = points.iter().map(|p| p.x).collect();
    let y: Vec<f64> = points.iter().map(|p| p.y).collect();
    let deriv = |c: &[f64]| -> Vec<f64> {
        let n = c.len().saturating_sub(1) as f64;
        c.iter()
            .zip(c.iter().skip(1))
            .map(|(a, b)| (b - a) * n)
            .collect()
    };
    let (Some((xy, xb)), Some((yx, yb))) = (product(&x, &deriv(&y)), product(&y, &deriv(&x)))
    else {
        return Measure {
            value: f64::NAN,
            within: f64::INFINITY,
        };
    };
    let m = xy.len() as f64;
    let value = (xy.iter().sum::<f64>() - yx.iter().sum::<f64>()) / m * 0.5;
    let size = xy.iter().chain(&yx).map(|c| c.abs()).sum::<f64>() / m * 0.5;
    let k = 4 * x.len() + 16;
    Measure {
        value,
        within: gamma(k) * size + (xb + yb) / m * 0.5,
    }
}

/// `f(w) = 2 w ∫₀¹ t² / W(t)² dt`, `W = 1 − 2 (1 − w) t (1 − t)`: the area between a rational
/// quadratic arc of middle weight `w` and its chord, over its control triangle's (Farin §12.4),
/// with a bound on its error. Near the parabola (`|1 − w| ≤ ½`) by its series
/// `1/W² = Σ (k + 1) (2 e τ)ᵏ` (`e = 1 − w`, `τ = t (1 − t) ≤ ¼`), whose terms integrate to
/// `B(k + 3, k + 1)`, the tail bounded by a geometric series. Elsewhere in closed form: with
/// `w = cos φ` (an ellipse) `w (φ − w s) / s³`, `s = sin φ`; with `w = cosh ψ` (a hyperbola)
/// `w (w s − ψ) / s³`, `s = sinh ψ`, `ψ = ln(w + √(w² − 1))`. Ported from the pin's
/// `prism/profile.rs`.
fn conic_factor(w: f64) -> Option<(f64, f64)> {
    if !(w.is_finite() && w > 1e-9 && w < 1e9) {
        return None;
    }
    let e = 1.0 - w;
    if e.abs() <= 0.5 {
        // B(k + 3, k + 1) = (k + 2)! k! / (2k + 3)!, by its ratio from k to k + 1.
        let (mut beta, mut power, mut sum, mut size, mut term) = (1.0 / 3.0, 1.0, 0.0, 0.0, 0.0);
        for k in 0..60u32 {
            let kf = f64::from(k);
            term = (kf + 1.0) * power * beta;
            sum += term;
            size += f64::abs(term);
            power *= 2.0 * e;
            beta *= (kf + 3.0) * (kf + 1.0) / ((2.0 * kf + 4.0) * (2.0 * kf + 5.0));
        }
        // The ratio of successive terms is below |2 e| / 4 (k + 2)/(k + 1) ≤ ½ past k = 0.
        let tail = f64::abs(term) * 2.0;
        return Some((2.0 * w * sum, 2.0 * w * (tail + gamma(512) * size)));
    }
    let (f, terms) = if w < 1.0 {
        let phi = fmath::acos(w);
        let s = fmath::sin(phi);
        (
            w * (phi - w * s) / (s * s * s),
            w * (phi + w * s) / (s * s * s),
        )
    } else {
        // acosh by its logarithm: w ≥ 3/2 here, so no cancellation in w + √(w² − 1).
        let psi = fmath::ln(w + (w * w - 1.0).sqrt());
        let s = fmath::sinh(psi);
        (
            w * (w * s - psi) / (s * s * s),
            w * (w * s + psi) / (s * s * s),
        )
    };
    // |1 − w| > ½: the difference cancels at most a factor ~10; the functions within 4 ulps.
    f.is_finite().then_some((f, gamma(64) * terms))
}

/// A hyperbola's, a cubic's or a Bézier's homogeneous control points, for the bounds of
/// [`crate::hermite`] and the spans of [`spans`]; `None` for any other kind.
pub(crate) fn homogeneous(seg: &Segment) -> Option<Vec<Hom>> {
    match *seg {
        Segment::Conic {
            start,
            apex,
            end,
            weight,
        } => Some(conic_hom(start, apex, end, weight).to_vec()),
        Segment::Cubic { start, c1, c2, end } => Some(
            [start, c1, c2, end]
                .iter()
                .map(|p| Hom::of(*p, 1.0))
                .collect(),
        ),
        Segment::Bezier(b) => Some(b.controls().iter().map(|p| Hom::of(*p, 1.0)).collect()),
        _ => None,
    }
}
