// Written for solidcorex. Apache-2.0.
//! The profile pieces arc conversion and recognition read (research 79 DX8): a boundary
//! segment as a path gives it ([`Seg2`]) and a closed loop of them ([`Loop2`]).
//!
//! These are the pin's `prism::profile::{Seg2, Loop2}` as data. A [`Seg2`] is not checked
//! when made: an arc may have a NaN radius, a conic a weight of any size. The readers that
//! build one decide what is admitted (DX3), and scx-planar's `loop_circle`, `loop_ellipse` and
//! `conic_ellipse` answer `None` for any such value. scx-planar's `Region` and `Segment` are
//! the checked, certified form of a profile; these are the loose one (moved here from
//! scx-planar unchanged, PF1589).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `Seg2::Bezier { n: u8, p: [Point2; 10] }`, any `n`, tail unused | [`Bezier`]: `n` checked at construction ([`ProfileError::BezierDegree`]), the tail kept zero, so equality is the controls' |
//! | `Seg2::end()` of a bad Bezier is `Vec2::UNDEF` | none: a [`Bezier`] has an end |
//! | points are `Vec2` | [`Point2`] |
//! | `Loop2::{signed_area, ..}` | none here (areas are scx-planar `Region`'s) |
//! | `Region2` (cad-values, the loose region) | [`Region2`](crate::Region2) |
//! | `Region2::extent_along(d, eps)`, `seg_max_along`, `span_max_along` | [`Loop2::extent_along`] (the outer loop; holes lie inside it), [`Seg2::max_along`]; `d` a [`UnitVec2`], so no non-unit refusal; `None` becomes [`ProfileError`] |
//! | `simple_loops`, `simple_loops_with_data` | [`simple_loops`], one function carrying data (use `()` for none) |

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::extent2d::{Extent2d, Hull2d};
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::wrap_angle;

/// Highest degree of a [`Bezier`].
pub const MAX_BEZIER_DEGREE: usize = 9;

/// Control points a [`Bezier`] holds at most: its highest degree plus one.
pub const MAX_BEZIER_CTRL: usize = MAX_BEZIER_DEGREE + 1;

/// Why a profile piece cannot be made.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ProfileError {
    /// A Bézier of this degree (one less than its control points) is not made: the degree
    /// is `1` to [`MAX_BEZIER_DEGREE`].
    BezierDegree {
        /// The degree asked for.
        degree: usize,
    },
    /// The loop has no segment.
    EmptyLoop,
    /// The tolerance is not finite and above 0.
    Tolerance,
    /// A segment is malformed: a coordinate, radius, start or sweep that is not finite, a
    /// radius not above 0, an arc of more than two turns, a weight that is not finite and
    /// above 0.
    Malformed,
    /// A span would not tighten to the tolerance within [`MAX_EXTENT_PIECES`] halvings.
    NotTight,
    /// A coordinate is not finite or is larger than the limit checked against
    /// ([`crate::check_coordinates`], [`Seg2::check`]).
    Coordinate,
    /// Every control of a curve is one point ([`Seg2::check`]).
    Collapsed,
    /// An arc's radius is not finite or is outside [`crate::MIN_POSITIVE`] to the limit
    /// ([`Seg2::check`]).
    ArcRadius,
    /// An arc's start angle is not finite or is more than 1e6 radians ([`Seg2::check`]).
    ArcStart,
    /// An arc's sweep is not finite or its size is outside [`crate::MIN_POSITIVE`] to a full
    /// turn ([`Seg2::check`]).
    ArcSweep,
    /// A conic's weight is not finite or is outside [`crate::MIN_POSITIVE`] to
    /// [`crate::MAX_WEIGHT`] ([`Seg2::check`]).
    ConicWeight,
    /// An end of the curve is not finite ([`Seg2::check`]).
    Endpoint,
    /// The sides are not finite and above 0, or the corner radius is not from 0 to half the
    /// shorter side ([`Loop2::rounded_rectangle`]).
    Rectangle,
    /// The chords asked for a turn are not 3 to [`MAX_FACETS`], or the loop would take more
    /// than [`MAX_FACETS`] in all ([`Loop2::faceted`]).
    Facets,
    /// A curve that is neither a line nor an arc ([`Loop2::faceted`]).
    NotLineOrArc,
}

impl ProfileError {
    /// Always [`ErrorKind::Refused`]: the piece given is not one.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::BezierDegree { .. } => "profile_bezier_degree",
            Self::EmptyLoop => "profile_empty_loop",
            Self::Tolerance => "profile_tolerance",
            Self::Malformed => "profile_malformed",
            Self::NotTight => "profile_not_tight",
            Self::Coordinate => "profile_coordinate",
            Self::Collapsed => "profile_collapsed",
            Self::ArcRadius => "profile_arc_radius",
            Self::ArcStart => "profile_arc_start",
            Self::ArcSweep => "profile_arc_sweep",
            Self::ConicWeight => "profile_conic_weight",
            Self::Endpoint => "profile_endpoint",
            Self::Rectangle => "profile_rectangle",
            Self::Facets => "profile_facets",
            Self::NotLineOrArc => "profile_not_line_or_arc",
        }
    }
}

impl fmt::Display for ProfileError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::BezierDegree { degree } => write!(
                f,
                "a Bezier of degree {degree} is not one (1 to {MAX_BEZIER_DEGREE})"
            ),
            Self::EmptyLoop => f.write_str("the loop has no segment"),
            Self::Tolerance => f.write_str("the tolerance is not finite and above 0"),
            Self::Malformed => f.write_str("a segment is malformed"),
            Self::NotTight => {
                write!(
                    f,
                    "a span did not tighten within {MAX_EXTENT_PIECES} pieces"
                )
            }
            Self::Coordinate => f.write_str("a coordinate is not finite or too large"),
            Self::Collapsed => f.write_str("the curve's controls are one point"),
            Self::ArcRadius => f.write_str("the arc's radius is out of range"),
            Self::ArcStart => f.write_str("the arc's start angle is out of range"),
            Self::ArcSweep => f.write_str("the arc's sweep is out of range"),
            Self::ConicWeight => f.write_str("the conic's weight is out of range"),
            Self::Endpoint => f.write_str("an end of the curve is not finite"),
            Self::Rectangle => f.write_str(
                "a rounded rectangle needs sides above 0 and a corner radius from 0 to half \
                 the shorter one",
            ),
            Self::Facets => write!(
                f,
                "a turn takes 3 to {MAX_FACETS} chords, and so does a loop"
            ),
            Self::NotLineOrArc => f.write_str("the curve is neither a line nor an arc"),
        }
    }
}

impl core::error::Error for ProfileError {}

/// A polynomial Bézier of degree `1` to [`MAX_BEZIER_DEGREE`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bezier {
    degree: u8,
    /// The controls, the tail past `degree` zero.
    controls: [Point2; MAX_BEZIER_CTRL],
    end: Point2,
}

impl Bezier {
    /// The Bézier over `controls`, one more than its degree.
    ///
    /// # Errors
    ///
    /// [`ProfileError::BezierDegree`] unless there are 2 to [`MAX_BEZIER_CTRL`] controls.
    pub fn new(controls: &[Point2]) -> Result<Self, ProfileError> {
        let degree = controls.len().saturating_sub(1);
        let bad = ProfileError::BezierDegree { degree };
        let (Ok(small), Some(&end)) = (u8::try_from(degree), controls.last()) else {
            return Err(bad);
        };
        if !(1..=MAX_BEZIER_DEGREE).contains(&degree) {
            return Err(bad);
        }
        let mut all = [Point2::new(0.0, 0.0); MAX_BEZIER_CTRL];
        for (slot, &c) in all.iter_mut().zip(controls) {
            *slot = c;
        }
        Ok(Self {
            degree: small,
            controls: all,
            end,
        })
    }

    /// The part between parameters `lo` and `hi` (de Casteljau, [`sub_bezier`]): the same
    /// number of controls, so the same degree, which needs no check again.
    #[must_use]
    pub fn part(&self, lo: f64, hi: f64) -> Self {
        let mut controls = [Point2::new(0.0, 0.0); MAX_BEZIER_CTRL];
        let mut end = self.end;
        for (slot, &c) in controls
            .iter_mut()
            .zip(&sub_bezier(self.controls(), lo, hi))
        {
            *slot = c;
            end = c;
        }
        Self {
            degree: self.degree,
            controls,
            end,
        }
    }

    /// The degree.
    #[must_use]
    pub const fn degree(&self) -> usize {
        self.degree as usize
    }

    /// The control points, `degree + 1` of them.
    #[must_use]
    pub fn controls(&self) -> &[Point2] {
        let n = self.degree();
        self.controls.get(..=n).unwrap_or(&[])
    }

    /// The first control.
    #[must_use]
    pub const fn start(&self) -> Point2 {
        let [first, ..] = self.controls;
        first
    }

    /// The last control.
    #[must_use]
    pub const fn end(&self) -> Point2 {
        self.end
    }

    /// The same curve traversed the other way.
    #[must_use]
    pub fn reversed(&self) -> Self {
        let mut all = [Point2::new(0.0, 0.0); MAX_BEZIER_CTRL];
        for (slot, &c) in all.iter_mut().zip(self.controls().iter().rev()) {
            *slot = c;
        }
        Self {
            degree: self.degree,
            controls: all,
            end: self.start(),
        }
    }

    /// The same curve moved by `by`: every control point shifted.
    #[must_use]
    pub fn translated(&self, by: Vec2) -> Self {
        let mut all = self.controls;
        for c in all.iter_mut().take(self.degree() + 1) {
            *c += by;
        }
        Self {
            degree: self.degree,
            controls: all,
            end: self.end + by,
        }
    }

    /// The same curve with its last control point, its end, at `end` instead.
    #[must_use]
    pub fn with_end(&self, end: Point2) -> Self {
        let mut all = self.controls;
        if let Some(last) = all.get_mut(self.degree()) {
            *last = end;
        }
        Self {
            degree: self.degree,
            controls: all,
            end,
        }
    }
}

/// One boundary segment, in a frame's coordinates, as a path gives it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Seg2 {
    /// The line from `a` to `b`.
    Line {
        /// Its start.
        a: Point2,
        /// Its end.
        b: Point2,
    },
    /// The arc about `centre` from angle `start` sweeping `sweep` radians (positive:
    /// counter-clockwise). Stored as given: the end is not computed.
    Arc {
        /// Its centre.
        centre: Point2,
        /// Its radius.
        radius: f64,
        /// Its start angle.
        start: f64,
        /// Its signed sweep.
        sweep: f64,
    },
    /// The cubic Bézier of `p0` to `p3`.
    Cubic {
        /// Its start.
        p0: Point2,
        /// The first inner control.
        p1: Point2,
        /// The second inner control.
        p2: Point2,
        /// Its end.
        p3: Point2,
    },
    /// The rational quadratic Bézier from `a` to `b` with control `apex` of weight `w` (end
    /// weights 1): a conic arc.
    Conic {
        /// Its start.
        a: Point2,
        /// The apex, where the end tangents meet.
        apex: Point2,
        /// Its end.
        b: Point2,
        /// The apex's weight.
        w: f64,
    },
    /// A Bézier of degree 1 to [`MAX_BEZIER_DEGREE`].
    Bezier(Bezier),
}

impl Seg2 {
    /// Where it starts, or `None` for an arc whose centre, radius or start is not finite
    /// (its end point is not worked out here).
    #[must_use]
    pub fn start(&self) -> Option<Point2> {
        match *self {
            Self::Line { a, .. } | Self::Conic { a, .. } => Some(a),
            Self::Arc {
                centre,
                radius,
                start,
                ..
            } => arc_point(centre, radius, start),
            Self::Cubic { p0, .. } => Some(p0),
            Self::Bezier(b) => Some(b.start()),
        }
    }

    /// Where it ends: as [`Seg2::start`], an arc's is `centre + radius (cos, sin)` at
    /// `start + sweep`.
    #[must_use]
    pub fn end(&self) -> Option<Point2> {
        match *self {
            Self::Line { b, .. } | Self::Conic { b, .. } => Some(b),
            Self::Arc {
                centre,
                radius,
                start,
                sweep,
            } => arc_point(centre, radius, start + sweep),
            Self::Cubic { p3, .. } => Some(p3),
            Self::Bezier(b) => Some(b.end()),
        }
    }

    /// The same curve traversed the other way.
    #[must_use]
    pub fn reversed(&self) -> Self {
        match *self {
            Self::Line { a, b } => Self::Line { a: b, b: a },
            Self::Arc {
                centre,
                radius,
                start,
                sweep,
            } => Self::Arc {
                centre,
                radius,
                start: start + sweep,
                sweep: -sweep,
            },
            Self::Cubic { p0, p1, p2, p3 } => Self::Cubic {
                p0: p3,
                p1: p2,
                p2: p1,
                p3: p0,
            },
            Self::Conic { a, apex, b, w } => Self::Conic {
                a: b,
                apex,
                b: a,
                w,
            },
            Self::Bezier(b) => Self::Bezier(b.reversed()),
        }
    }

    /// Whether it is a line or an arc: the pieces a polyline with bulges holds.
    #[must_use]
    pub const fn is_line_or_arc(&self) -> bool {
        matches!(self, Self::Line { .. } | Self::Arc { .. })
    }

    /// The point at `t` of the way (0 the start, 1 the end), in the segment's own parameter:
    /// an arc's by angle, a conic's by its weighted controls. `None` when it is not finite.
    #[must_use]
    pub fn point(&self, t: f64) -> Option<Point2> {
        let u = 1.0 - t;
        let p = match *self {
            Self::Line { a, b } => a.lerp(b, t),
            Self::Arc {
                centre,
                radius,
                start,
                sweep,
            } => return arc_point(centre, radius, start + sweep * t),
            Self::Conic { a, apex, b, w } => {
                let [ka, k, kb] = [u * u, 2.0 * w * u * t, t * t];
                let d = ka + k + kb;
                Point2::new(
                    (a.x * ka + apex.x * k + b.x * kb) / d,
                    (a.y * ka + apex.y * k + b.y * kb) / d,
                )
            }
            Self::Cubic { p0, p1, p2, p3 } => end_of_part(&[p0, p1, p2, p3], t)?,
            Self::Bezier(ref b) => end_of_part(b.controls(), t)?,
        };
        finite2(p).then_some(p)
    }

    /// The segment with its start moved to `q`: a line's or a curve's end control, or the angle
    /// an arc starts at, turned the least way (its circle and its end are kept, so `q` is on
    /// its circle).
    ///
    /// Exactly half a turn away, where both ways are as long, the start goes clockwise, as the end
    /// does in [`Seg2::with_end`]: its angle is π less. The end stays, so the sweep is π more: a
    /// counter-clockwise arc gets longer and a clockwise one shorter.
    #[must_use]
    pub fn with_start(&self, q: Point2) -> Self {
        self.reversed().with_end(q).reversed()
    }

    /// The segment with its end moved to `q`, as [`Seg2::with_start`] moves its start.
    ///
    /// Exactly half a turn away, where both ways are as long, an arc's end goes clockwise,
    /// whichever way the arc runs: the sweep is π less. Angles are compared as they round, so that
    /// takes in a `q` nearer to the half turn than an `f64` angle can tell.
    #[must_use]
    pub fn with_end(&self, q: Point2) -> Self {
        match *self {
            Self::Line { a, .. } => Self::Line { a, b: q },
            Self::Arc {
                centre,
                radius,
                start,
                sweep,
            } => {
                let turn = (q - centre).angle() - (start + sweep);
                Self::Arc {
                    centre,
                    radius,
                    start,
                    // Without adding π first, which rounds a turn just short of π up to a half
                    // turn. The signs bring the turn into [-π, π), so a half turn is -π.
                    sweep: sweep - wrap_angle(-turn),
                }
            }
            Self::Cubic { p0, p1, p2, .. } => Self::Cubic { p0, p1, p2, p3: q },
            Self::Conic { a, apex, w, .. } => Self::Conic { a, apex, b: q, w },
            Self::Bezier(b) => Self::Bezier(b.with_end(q)),
        }
    }

    /// A box round every point of the segment: a line's ends, an arc's whole circle, the
    /// controls of a cubic, a Bézier or a conic of weight 0 or more (each point is a mix of them
    /// with weights that are not negative). `None` when one of those is not finite, or for a
    /// conic of another weight.
    #[must_use]
    pub fn hull(&self) -> Option<Extent2d> {
        let of = |points: &[Point2]| {
            let finite = points.iter().all(|&p| finite2(p));
            finite.then(|| Extent2d::hull(points.iter().copied()))?
        };
        match *self {
            Self::Line { a, b } => of(&[a, b]),
            Self::Arc { centre, radius, .. } => {
                let r = Vec2::new(radius.abs(), radius.abs());
                of(&[centre - r, centre + r])
            }
            Self::Cubic { p0, p1, p2, p3 } => of(&[p0, p1, p2, p3]),
            Self::Conic { a, apex, b, w } if w >= 0.0 && w.is_finite() => of(&[a, apex, b]),
            Self::Conic { .. } => None,
            Self::Bezier(ref b) => of(b.controls()),
        }
    }
}

/// The point at `t` on the Bézier with control points `pts`.
fn end_of_part(pts: &[Point2], t: f64) -> Option<Point2> {
    sub_bezier(pts, 0.0, t).last().copied()
}

fn arc_point(centre: Point2, radius: f64, angle: f64) -> Option<Point2> {
    let (s, c) = scx_num::fmath::sin_cos(angle);
    let p = Point2::new(centre.x + radius * c, centre.y + radius * s);
    (p.x.is_finite() && p.y.is_finite()).then_some(p)
}

/// A closed loop of segments, each starting where the one before ends (not checked: the
/// recognitions decide what they accept).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Loop2 {
    /// The segments in order.
    pub segs: Vec<Seg2>,
}

impl Loop2 {
    /// The whole circle about `centre` as one counter-clockwise arc from angle 0: one closed
    /// curve, so a solid swept from it has one wall (the pin's `Loop2::circle`). Loose: the
    /// radius is not checked.
    #[must_use]
    pub fn circle(centre: Point2, radius: f64) -> Self {
        Self::circle_from(centre, radius, 0.0)
    }

    /// The whole circle about `centre` as one counter-clockwise arc starting and ending at
    /// angle `start` (the pin's `Loop2::circle_from`). Loose: nothing is checked.
    #[must_use]
    pub fn circle_from(centre: Point2, radius: f64, start: f64) -> Self {
        Self {
            segs: vec![Seg2::Arc {
                centre,
                radius,
                start,
                sweep: core::f64::consts::TAU,
            }],
        }
    }

    /// The closed polygon through `corners`, a line from each to the next and from the last
    /// back to the first (the pin's `Loop2::polygon`): empty for no corners, one line from the
    /// corner to itself for one. Loose: repeated corners and crossings are kept.
    #[must_use]
    pub fn polygon(corners: &[Point2]) -> Self {
        let next = corners.iter().cycle().skip(1);
        Self {
            segs: corners
                .iter()
                .zip(next)
                .map(|(&a, &b)| Seg2::Line { a, b })
                .collect(),
        }
    }

    /// The loop traversed the other way: the segments in reverse order, each reversed.
    #[must_use]
    pub fn reversed(&self) -> Self {
        Self {
            segs: self.segs.iter().rev().map(Seg2::reversed).collect(),
        }
    }
}

/// The most chords [`Loop2::faceted`] gives a turn, and a whole loop.
pub const MAX_FACETS: usize = 4096;

impl Loop2 {
    /// The rectangle `width` by `height` about the origin with its corners rounded by quarter
    /// circles of `radius`, counter-clockwise from its bottom edge: sharp corners at 0, a
    /// stadium at half the shorter side, one circle where both sides are twice the radius
    /// (SolidCraft's `cad_geom::buffer::rounded_rectangle`). A radius given as a share of the
    /// shorter side is `share * width.min(height)`.
    ///
    /// # Errors
    /// [`ProfileError::Rectangle`].
    pub fn rounded_rectangle(width: f64, height: f64, radius: f64) -> Result<Self, ProfileError> {
        use core::f64::consts::{FRAC_PI_2, PI};
        let (x, y) = (width * 0.5, height * 0.5);
        let sides = width.is_finite() && height.is_finite() && x > 0.0 && y > 0.0;
        if !(sides && (0.0..=x.min(y)).contains(&radius)) {
            return Err(ProfileError::Rectangle);
        }
        let p = Point2::new;
        if radius == 0.0 {
            return Ok(Self::polygon(&[p(-x, -y), p(x, -y), p(x, y), p(-x, y)]));
        }
        let (u, v) = (x - radius, y - radius);
        if u == 0.0 && v == 0.0 {
            return Ok(Self::circle(p(0.0, 0.0), radius));
        }
        // Each corner's centre, the angle its arc starts at, and the edge that leads into it.
        let corners = [
            (p(u, -v), -FRAC_PI_2, [p(-u, -y), p(u, -y)]),
            (p(u, v), 0.0, [p(x, -v), p(x, v)]),
            (p(-u, v), FRAC_PI_2, [p(u, y), p(-u, y)]),
            (p(-u, -v), PI, [p(-x, v), p(-x, -v)]),
        ];
        let mut segs = Vec::with_capacity(8);
        for (centre, start, [a, b]) in corners {
            if a != b {
                segs.push(Seg2::Line { a, b });
            }
            segs.push(Seg2::Arc {
                centre,
                radius,
                start,
                sweep: FRAC_PI_2,
            });
        }
        Ok(Self { segs })
    }

    /// The loop with each arc drawn as equal chords, `per_turn` to a whole turn and a part of
    /// a turn's count rounded up; its lines stay as they are (SolidCraft's
    /// `cad_geom::buffer::faceted_loop`). For a display or a mesh file that asks for that many
    /// sides, not for modelling: the chords' ends are on the arc, their middles inside it.
    ///
    /// # Errors
    /// [`ProfileError::Facets`]; [`ProfileError::NotLineOrArc`]; [`ProfileError::ArcSweep`] for
    /// an arc of more than a turn; [`ProfileError::Endpoint`] for a point that is not finite.
    pub fn faceted(&self, per_turn: usize) -> Result<Self, ProfileError> {
        if !(3..=MAX_FACETS).contains(&per_turn) {
            return Err(ProfileError::Facets);
        }
        let mut segs = Vec::new();
        for seg in &self.segs {
            let count = match *seg {
                Seg2::Line { .. } => 1,
                Seg2::Arc { sweep, .. } => chords_of(sweep, per_turn)?,
                _ => return Err(ProfileError::NotLineOrArc),
            };
            if segs.len() + count > MAX_FACETS {
                return Err(ProfileError::Facets);
            }
            #[allow(clippy::cast_precision_loss)] // at most MAX_FACETS
            let at = |k: usize| seg.point(k as f64 / count as f64);
            let mut a = at(0).ok_or(ProfileError::Endpoint)?;
            for k in 1..=count {
                let b = at(k).ok_or(ProfileError::Endpoint)?;
                segs.push(Seg2::Line { a, b });
                a = b;
            }
        }
        Ok(Self { segs })
    }
}

/// How many chords an arc of `sweep` takes at `per_turn` to a whole turn: at least one.
fn chords_of(sweep: f64, per_turn: usize) -> Result<usize, ProfileError> {
    use core::f64::consts::TAU;
    // A whole turn worked out as a difference of angles may end a few ulps past one (the
    // pin's 1e-12).
    if sweep.is_nan() || sweep.abs() > TAU + 1e-12 {
        return Err(ProfileError::ArcSweep);
    }
    #[allow(
        clippy::cast_precision_loss,
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss
    )] // from 0 to MAX_FACETS + 1
    let count = (sweep.abs() / TAU * per_turn as f64).ceil() as usize;
    Ok(count.max(1))
}

/// The most pieces [`Loop2::extent_along`] halves one span into before it gives up (the
/// pin's `MAX_EXTENT_PIECES`).
pub const MAX_EXTENT_PIECES: usize = 4096;

/// A homogeneous control point `[x w, y w, w]`.
pub type H2 = [f64; 3];

fn h(p: Point2, w: f64) -> H2 {
    [p.x * w, p.y * w, w]
}

fn finite2(p: Point2) -> bool {
    p.x.is_finite() && p.y.is_finite()
}

/// The point of a homogeneous control point.
fn point_of(p: H2) -> Point2 {
    Point2::new(p[0] / p[2], p[1] / p[2])
}

/// A span split in half (de Casteljau at 1/2): the left and the right halves.
fn halves(c: &[H2]) -> (Vec<H2>, Vec<H2>) {
    let [left, right] = scx_num::de_casteljau::split_by(c, |&[ax, ay, aw], &[bx, by, bw]| {
        [(ax + bx) * 0.5, (ay + by) * 0.5, (aw + bw) * 0.5]
    });
    (left, right)
}

impl Seg2 {
    /// Its homogeneous Bézier spans, in the direction it runs: a line one span of degree 1,
    /// an arc rational quadratic spans of at most a quarter turn each (the middle weight the
    /// cosine of half the span's angle, Piegl and Tiller section 7.3), the others their own
    /// control points. `None` for an arc of a non-finite or more than two turns' sweep.
    #[must_use]
    pub fn spans(&self) -> Option<Vec<Vec<H2>>> {
        Some(match *self {
            Self::Line { a, b } => vec![vec![h(a, 1.0), h(b, 1.0)]],
            Self::Arc {
                centre,
                radius,
                start,
                sweep,
            } => {
                if !(sweep.is_finite() && sweep.abs() <= 2.0 * core::f64::consts::TAU) {
                    return None;
                }
                // (at most eight quarter turns: the cast is of a small whole number)
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let n = (sweep.abs() / core::f64::consts::FRAC_PI_2).ceil().max(1.0) as usize;
                #[allow(clippy::cast_precision_loss)]
                let step = sweep / n as f64;
                let half = step * 0.5;
                let w = scx_num::fmath::cos(half);
                let at = |angle: f64, r: f64| {
                    let (s, c) = scx_num::fmath::sin_cos(angle);
                    Point2::new(centre.x + r * c, centre.y + r * s)
                };
                (0..n)
                    .map(|i| {
                        #[allow(clippy::cast_precision_loss)]
                        let a = start + step * i as f64;
                        vec![
                            h(at(a, radius), 1.0),
                            h(at(a + half, radius / w), w),
                            h(at(a + step, radius), 1.0),
                        ]
                    })
                    .collect()
            }
            Self::Cubic { p0, p1, p2, p3 } => {
                vec![vec![h(p0, 1.0), h(p1, 1.0), h(p2, 1.0), h(p3, 1.0)]]
            }
            Self::Conic { a, apex, b, w } => vec![vec![h(a, 1.0), h(apex, w), h(b, 1.0)]],
            Self::Bezier(b) => vec![b.controls().iter().map(|&q| h(q, 1.0)).collect()],
        })
    }

    /// The greatest `d . p` over the points `p` of the segment: a line's ends; an arc's ends,
    /// or its circle's point along `d` where the arc passes it; any other curve to within
    /// `eps`, by halving its spans until their control points' projections bound the extreme
    /// that tightly (the pin's `seg_max_along`).
    ///
    /// # Errors
    ///
    /// [`ProfileError::Tolerance`] for an `eps` not finite and above 0;
    /// [`ProfileError::Malformed`]; [`ProfileError::NotTight`].
    pub fn max_along(&self, d: UnitVec2, eps: f64) -> Result<f64, ProfileError> {
        self.max_along_by(d.as_vec(), eps)
    }

    /// [`Seg2::max_along`] along `d`, unit within rounding (its negation is, too).
    fn max_along_by(&self, d: Vec2, eps: f64) -> Result<f64, ProfileError> {
        if !(eps.is_finite() && eps > 0.0) {
            return Err(ProfileError::Tolerance);
        }
        let along = |p: Point2| d.x * p.x + d.y * p.y;
        match *self {
            Self::Line { a, b } => {
                if !(finite2(a) && finite2(b)) {
                    return Err(ProfileError::Malformed);
                }
                Ok(along(a).max(along(b)))
            }
            Self::Arc {
                centre,
                radius,
                start,
                sweep,
            } => {
                if !(finite2(centre)
                    && radius.is_finite()
                    && radius > 0.0
                    && start.is_finite()
                    && sweep.is_finite())
                {
                    return Err(ProfileError::Malformed);
                }
                let (Some(from), Some(to)) = (self.start(), self.end()) else {
                    return Err(ProfileError::Malformed);
                };
                let ends = along(from).max(along(to));
                // The circle's point furthest along `d` is at angle `atan2(d)`; the arc holds
                // it when that angle lies within its sweep.
                let toward = scx_num::fmath::atan2(d.y, d.x);
                let into = ((toward - start) * sweep.signum()).rem_euclid(core::f64::consts::TAU);
                Ok(if into <= sweep.abs() {
                    along(centre) + radius
                } else {
                    ends
                })
            }
            _ => {
                let mut best = f64::NEG_INFINITY;
                for span in self.spans().ok_or(ProfileError::Malformed)? {
                    best = best.max(span_max_along(&span, d.x, d.y, eps)?);
                }
                Ok(best)
            }
        }
    }
}

/// The greatest `d . p` over a homogeneous Bézier span with positive weights, within `eps`:
/// the span lies in its control points' hull, so their greatest projection bounds it above
/// and its ends' bound it below; halve until the two meet (the pin's `span_max_along`).
fn span_max_along(span: &[H2], dx: f64, dy: f64, eps: f64) -> Result<f64, ProfileError> {
    let along = |q: &H2| {
        let p = point_of(*q);
        dx * p.x + dy * p.y
    };
    let ends = |s: &[H2]| match (s.first(), s.last()) {
        (Some(a), Some(b)) => Ok(along(a).max(along(b))),
        _ => Err(ProfileError::Malformed),
    };
    let hull = |s: &[H2]| s.iter().map(along).fold(f64::NEG_INFINITY, f64::max);
    if span.len() < 2
        || !span
            .iter()
            .all(|q| q[2] > 0.0 && q.iter().all(|c| c.is_finite()))
    {
        return Err(ProfileError::Malformed);
    }
    let mut best = ends(span)?;
    let mut stack = vec![span.to_vec()];
    let mut pieces = 0_usize;
    while let Some(s) = stack.pop() {
        pieces += 1;
        if pieces > MAX_EXTENT_PIECES {
            return Err(ProfileError::NotTight);
        }
        best = best.max(ends(&s)?);
        if hull(&s) <= best + eps {
            continue;
        }
        let (left, right) = halves(&s);
        stack.push(left);
        stack.push(right);
    }
    if best.is_finite() {
        Ok(best)
    } else {
        Err(ProfileError::Malformed)
    }
}

/// How far [`Loop2::reach`] grows its box for the round-off of computed points, relative to
/// 1 mm and the largest coordinate (the pin's).
const REACH_ROUND_OFF: f64 = 1e-9;

impl Loop2 {
    /// The box round the segments' [`Seg2::hull`]s, grown by `pad` and by 1e-9 of (1 + its
    /// largest coordinate) for the round-off of the points: every point [`Seg2::point`] computes
    /// for `t` in 0 to 1 lies in it, at least `pad` from its sides. `None` for no segment, a
    /// segment without a hull, a `pad` below 0 or not finite, or a box that is not finite.
    #[must_use]
    pub fn reach(&self, pad: f64) -> Option<Extent2d> {
        if !(pad.is_finite() && pad >= 0.0) {
            return None;
        }
        let mut hull = Hull2d::EMPTY;
        for s in &self.segs {
            hull.add_extent(s.hull()?);
        }
        let area = hull.finish()?;
        let (lo, hi) = (area.min(), area.max());
        let far = [lo.x, lo.y, hi.x, hi.y]
            .into_iter()
            .fold(0.0, |m: f64, v| m.max(v.abs()));
        area.expanded(pad + REACH_ROUND_OFF * (1.0 + far))
    }

    /// Its extent along the unit direction `d`: the least and the greatest `d . p` over its
    /// points (the pin's `Region2::extent_along` of the outer loop; its holes lie inside it).
    /// Lines and arcs exactly; conics and Béziers to within `eps` ([`Seg2::max_along`]).
    ///
    /// # Errors
    ///
    /// [`ProfileError::EmptyLoop`]; those of [`Seg2::max_along`].
    pub fn extent_along(&self, d: UnitVec2, eps: f64) -> Result<(f64, f64), ProfileError> {
        if !(eps.is_finite() && eps > 0.0) {
            return Err(ProfileError::Tolerance);
        }
        if self.segs.is_empty() {
            return Err(ProfileError::EmptyLoop);
        }
        let (d, back) = (d.as_vec(), -d.as_vec());
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for seg in &self.segs {
            hi = hi.max(seg.max_along_by(d, eps)?);
            lo = lo.min(-seg.max_along_by(back, eps)?);
        }
        if lo.is_finite() && hi.is_finite() {
            Ok((lo, hi))
        } else {
            Err(ProfileError::Malformed)
        }
    }
}

/// A closed loop, each segment with a key for where it starts and data to carry, split where
/// it passes a point twice (`same` keys for two of its segments) into loops that pass every
/// point once (the pin's `simple_loops_with_data`; for no data use `()`). Each split leaves
/// two shorter loops, so the work is bounded by the segment count. Each loop comes with the
/// data of its segments, in order.
// perf: a loop without a repeat is given back as it came. In one with repeats a split moves only
// the segments' places and references to their keys, and each segment moves once, into its loop.
pub fn simple_loops<K, T>(
    segs: Vec<(K, Seg2, T)>,
    same: impl Fn(&K, &K) -> bool,
) -> Vec<(Loop2, Vec<T>)> {
    let mut found = first_repeat(&segs, |(key, ..)| key, &same);
    if found.is_none() {
        let (segs, data) = segs.into_iter().map(|(_, s, data)| (s, data)).unzip();
        return vec![(Loop2 { segs }, data)];
    }
    let (keys, mut held): (Vec<K>, Vec<Option<(Seg2, T)>>) = segs
        .into_iter()
        .map(|(key, s, data)| (key, Some((s, data))))
        .unzip();
    let mut todo: Vec<Vec<(usize, &K)>> = vec![keys.iter().enumerate().collect()];
    let mut out = Vec::new();
    while let Some(mut ring) = todo.pop() {
        let repeat = found
            .take()
            .or_else(|| first_repeat(&ring, |&(_, key)| key, &same));
        if let Some((i, j)) = repeat {
            // segments i..j close a loop of their own; the rest, from j round to i, another
            let inner = ring.drain(i..j).collect();
            ring.rotate_left(i);
            todo.push(inner);
            todo.push(ring);
        } else {
            let (segs, data) = ring
                .into_iter()
                .filter_map(|(at, _)| held.get_mut(at)?.take())
                .unzip();
            out.push((Loop2 { segs }, data));
        }
    }
    out
}

/// The places of the first entry of `ring` whose `key` comes again, and of where it does.
fn first_repeat<'a, R, K: 'a>(
    ring: &'a [R],
    key: impl Fn(&'a R) -> &'a K,
    same: impl Fn(&K, &K) -> bool,
) -> Option<(usize, usize)> {
    ring.iter().enumerate().find_map(|(i, a)| {
        ring.iter()
            .enumerate()
            .skip(i + 1)
            .find(|(_, b)| same(key(a), key(b)))
            .map(|(j, _)| (i, j))
    })
}

/// The control points of the polynomial Bézier `pts` over `[s0, s1]` of its parameter, by
/// de Casteljau's algorithm ([`casteljau_part`]).
#[must_use]
pub fn sub_bezier(pts: &[Point2], s0: f64, s1: f64) -> Vec<Point2> {
    casteljau_part(pts, s0, s1, |a, b, t| {
        Point2::new(a.x + t * (b.x - a.x), a.y + t * (b.y - a.y))
    })
}

/// The controls of the Bézier `pts` over `[s0, s1]` of its parameter, for controls of any
/// type (`lerp` their affine step: points, or a rational curve's homogeneous controls), by de
/// Casteljau's algorithm: split at `s0` and keep the right, split that at the remaining
/// fraction and keep the left.
#[must_use]
pub fn casteljau_part<T: Copy>(
    pts: &[T],
    s0: f64,
    s1: f64,
    lerp: impl Fn(T, T, f64) -> T,
) -> Vec<T> {
    let split = |q: &[T], t: f64| -> (Vec<T>, Vec<T>) {
        let mut row = q.to_vec();
        let (mut left, mut right) = (Vec::with_capacity(q.len()), Vec::with_capacity(q.len()));
        while let (Some(&f), Some(&l)) = (row.first(), row.last()) {
            left.push(f);
            right.push(l);
            row = row
                .windows(2)
                .map(|w| match w {
                    [a, b] => lerp(*a, *b, t),
                    _ => f,
                })
                .collect();
        }
        right.reverse();
        (left, right)
    };
    let (_, right) = split(pts, s0);
    let rest = if s0 < 1.0 {
        (s1 - s0) / (1.0 - s0)
    } else {
        1.0
    };
    split(&right, rest).0
}
