// Written for solidcorex. Apache-2.0.
//! Tapered extrusions in the case lab (PF5979): a planar profile in a frame's `x, y` plane
//! extruded along its z axis with every wall leaning by one draft angle, as SolidCraft's
//! extrude with a taper builds it.
//!
//! A script makes a profile with `disc(centre, r)` / `disc(centre, r, [a, b])` (the circle in
//! two arcs broken at `a` and `b` degrees, `a < b < a + 360`, PF6036), `stadium(a, b, r)` /
//! `stadium(a, b, r, offset)`, `waist(a, b, r[, offset])` (the stadium without its discs,
//! PF5990) (centres `[x, y]` in the frame's plane), `polygon([[x, y],
//! ...])` (a rectangle or any simple polygon, either sense), `arcs(corners, sags[, #{ split,
//! start, cw }])` (a polygon whose sides are circular arcs dipping in by each side's sag,
//! PF6126: [`arcs_pieces`]), `arc_polygon([[x, y], ...], through)` (the polygon closed by the
//! three-point arc from its last corner through `through` to its first, as SolidCraft's sketch
//! closes lines with an arc) or `spline_polygon([[x, y], ...], [[x, y], ...])` (the polygon
//! closed by the natural cubic spline from its last corner through the points to its first,
//! SolidCraft's fit spline) and extrudes it with
//! `tapered(frame, profile, height, draft)`: `draft` degrees, positive narrowing the section
//! upward (both kernels sign it so; SolidCraft's taper field writes the same narrowing as a
//! negative angle). A disc's draft makes a frustum, a cone's wall about the frame's z axis
//! through the centre with its seam on the frame's x axis.
//!
//! A stadium is two circles of radius `r` about `a` and `b` joined by their two outer tangent
//! lines, the region SolidCraft makes when the sketch's middle region and both discs are
//! extruded as one (its regions merged). Its outline, counter-clockwise: the right-hand line
//! from circle `a` to `b`'s tangent point, the half circle about `b`, the left-hand line back
//! to `a`'s tangent point, the arc about `a`. `offset` moves the right-hand line's start along
//! circle `a` by that much measured along the line (the point `a + offset u - sqrt(r^2 -
//! offset^2) n`, `u` from `a` to `b`, `n` to the left): a line drawn to a point snapped on the
//! circle a little off the tangent point, as in the design PF5979 comes from. The outline then
//! has a corner there of about `offset / r` radians.
//!
//! | lab | scx | pin |
//! |---|---|---|
//! | `tapered(frame, disc / stadium, h, draft)` | `scx_taper::extrude` of the [`scx_planar::Region`], [`Corner::Extend`], span `0..h` | `solidcore_ops::sweep::extrude` of the curves along z, `h`, the draft in radians, `DraftCorner::Curvature`, capped, then the frame |
//!
//! Both kernels get the profile from [`Profile::pieces`], the same points to the bit.

use rhai::{Array, Dynamic, Engine, EvalAltResult};
use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Corner, Region, Segment};
use scx_taper::{Span, Taper};

use crate::case::Place;
use crate::run::NotMade;

/// A profile a tapered extrusion takes, in its frame's `x, y` plane.
#[derive(Debug, Clone, PartialEq)]
pub enum Profile {
    /// The disc of `radius` about `centre`.
    Disc {
        /// The centre.
        centre: [f64; 2],
        /// The radius.
        radius: f64,
        /// `None`: one whole circle, its seam at angle 0. `Some([a, b])`: the circle in two
        /// arcs, broken at angles `a` and `b` (radians from the x axis, `a < b < a + 2 pi`), as
        /// SolidCraft sweeps a disc whose circle the sketch's other curves break (PF6036).
        breaks: Option<[f64; 2]>,
    },
    /// Two circles of `radius` about `ends` joined by their outer tangent lines, the
    /// right-hand line's start moved `offset` along circle `ends[0]` (module docs).
    Stadium {
        /// The two centres.
        ends: [[f64; 2]; 2],
        /// The circles' radius.
        radius: f64,
        /// How far the right-hand line's start lies off the tangent point, along the line.
        offset: f64,
    },
    /// The region between the circles of a [`Profile::Stadium`] and its two lines, without
    /// the discs: bounded by the lines and by each circle's arc from outside, the middle
    /// region of SolidCraft's stadium sketch taken as a profile of its own (PF5990). Its arcs
    /// are concave, so a positive draft leans their walls away from the circles' centres.
    Waist {
        /// The two centres.
        ends: [[f64; 2]; 2],
        /// The circles' radius.
        radius: f64,
        /// How far the right-hand line's start lies off the tangent point, along the line.
        offset: f64,
    },
    /// The polygon through `corners` in order (either sense), closed back to the first: a
    /// rectangle's four corners, any simple polygon's.
    Polygon(Vec<[f64; 2]>),
    /// The polygon through `corners` (counter-clockwise) whose side `i`, from `corners[i]` to the
    /// next, is the circular arc that dips `sags[i]` towards the inside at its middle (negative:
    /// bulges out; 0: the straight side) ([`arcs`](Profile::pieces), PF6126).
    Arcs {
        /// The corners, counter-clockwise.
        corners: Vec<[f64; 2]>,
        /// Each side's sag at its middle, towards the inside.
        sags: Vec<f64>,
        /// Each side in two pieces broken at its middle (a smooth vertex on an arc).
        split: bool,
        /// The side the outline starts with.
        start: usize,
        /// The outline clockwise: the pieces in reverse order, each reversed.
        cw: bool,
    },
    /// The polygon through `corners` in order, closed back to the first by an arc instead of
    /// a line: the arc of the circle through the last corner, `through` and the first, from
    /// the last corner through `through` to the first (SolidCraft's three-point arc closing a
    /// sketch's lines).
    ArcPolygon {
        /// The corners, two or more.
        corners: Vec<[f64; 2]>,
        /// A point the closing arc passes through, between the last corner and the first.
        through: [f64; 2],
    },
    /// The polygon through `corners` in order, closed back to the first by a fitted spline
    /// instead of a line: the natural cubic spline (`scx_planar::spline::fit_beziers`, open)
    /// from the last corner through `through` in order to the first, SolidCraft's fit spline
    /// closing a sketch's lines.
    SplinePolygon {
        /// The corners, two or more.
        corners: Vec<[f64; 2]>,
        /// The points the closing spline passes through, one or more, between the last corner
        /// and the first.
        through: Vec<[f64; 2]>,
    },
}

/// One piece of a profile's outline, counter-clockwise.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Piece {
    /// A straight piece.
    Line {
        /// Its start.
        start: [f64; 2],
        /// Its end.
        end: [f64; 2],
    },
    /// An arc of a circle from `start` to `end`, at angles `from` and `to` (radians from the
    /// x axis): counter-clockwise with `from < to <= from + 2 pi`, or clockwise (an arc
    /// bounding the region from outside) with `from - 2 pi <= to < from`.
    Arc {
        /// The circle's centre.
        centre: [f64; 2],
        /// Its radius.
        radius: f64,
        /// The start point.
        start: [f64; 2],
        /// The end point.
        end: [f64; 2],
        /// The start angle.
        from: f64,
        /// The end angle.
        to: f64,
        /// Whether the arc runs clockwise.
        clockwise: bool,
    },
    /// A cubic Bezier from `start` to `end` with inner controls `c1` and `c2`.
    Cubic {
        /// Its start.
        start: [f64; 2],
        /// The control after the start.
        c1: [f64; 2],
        /// The control before the end.
        c2: [f64; 2],
        /// Its end.
        end: [f64; 2],
    },
    /// A whole counter-clockwise circle, its seam at angle 0.
    Circle {
        /// The centre.
        centre: [f64; 2],
        /// The radius.
        radius: f64,
    },
}

/// A tapered extrusion of a profile, a primitive of the recipe.
#[derive(Debug, Clone, PartialEq)]
pub struct Tapered {
    /// The frame: the profile in its `x, y` plane, extruded along its z axis.
    pub at: Place,
    /// The profile.
    pub profile: Profile,
    /// The height.
    pub height: f64,
    /// The walls' draft, degrees, positive narrowing upward.
    pub draft: f64,
}

/// The angle of `p - c`, radians in `(-pi, pi]`.
fn angle(c: [f64; 2], p: [f64; 2]) -> f64 {
    fmath::atan2(p[1] - c[1], p[0] - c[0])
}

/// The pieces of an [`Profile::Arcs`]: side `i` from `corners[i]` to `corners[i + 1]` (the last
/// back to the first), of half chord `h`, is a line where `sags[i]` is 0, else the arc through
/// both corners and the point `sags[i]` in from the chord's middle (towards the inside, the
/// chord's left: the corners run counter-clockwise), radius `(h^2 + s^2) / (2 |s|)`. With
/// `split` each side is two pieces broken at its middle (that point, computed once). The
/// outline then starts with side `start` and, with `cw`, runs clockwise: the same pieces in
/// reverse order, each reversed, so it starts with the end of the side before `start` (as a
/// person drawing the sides the other way round would).
///
/// `None` for fewer than three corners, a sag per side missing, a value not finite, two
/// corners in one place, corners not counter-clockwise (twice the polygon's area not above 0),
/// `start` not a side, or neighbouring sides that cross at their corner: the outline turns
/// there by half a turn or more (the chord's turn plus the two sides' end angles
/// `2 atan(s / h)`; a square's sides of half chord 10 cross past a sag of
/// `10 (sqrt 2 - 1) = 4.1421`). Sides that are not neighbours are not checked.
#[must_use]
pub fn arcs_pieces(
    corners: &[[f64; 2]],
    sags: &[f64],
    split: bool,
    start: usize,
    cw: bool,
) -> Option<Vec<Piece>> {
    let n = corners.len();
    let finite = corners.iter().flatten().chain(sags).all(|x| x.is_finite());
    if n < 3 || sags.len() != n || start >= n || !finite {
        return None;
    }
    let twice_area: f64 = (0..n)
        .map(|i| {
            let (a, b) = (corners.get(i)?, corners.get((i + 1) % n)?);
            Some(a[0] * b[1] - b[0] * a[1])
        })
        .sum::<Option<f64>>()?;
    if twice_area.is_nan() || twice_area <= 0.0 {
        return None;
    }
    let turn = 2.0 * core::f64::consts::PI;
    // each side: its unit chord, half chord and end angle 2 atan(s / h) (signed as the sag)
    let mut sides = Vec::with_capacity(n);
    for (i, &s) in sags.iter().enumerate() {
        let (&a, &b) = (corners.get(i)?, corners.get((i + 1) % n)?);
        let h = fmath::hypot(b[0] - a[0], b[1] - a[1]) / 2.0;
        if h.is_nan() || h <= 0.0 {
            return None;
        }
        let u = [(b[0] - a[0]) / (2.0 * h), (b[1] - a[1]) / (2.0 * h)];
        sides.push((a, b, s, h, u, 2.0 * fmath::atan(s / h)));
    }
    // neighbouring sides must not cross: the turn at each corner within half a turn
    for i in 0..n {
        let (&(_, _, _, _, u0, e0), &(_, _, _, _, u1, e1)) =
            (sides.get((i + n - 1) % n)?, sides.get(i)?);
        let chord = fmath::atan2(u0[0] * u1[1] - u0[1] * u1[0], u0[0] * u1[0] + u0[1] * u1[1]);
        let at = chord + e0 + e1;
        // (the corners and sags are finite, so `at` is)
        if at.abs() >= turn / 2.0 {
            return None;
        }
    }
    let mut pieces = Vec::with_capacity(2 * n);
    for &(a, b, s, h, u, _) in &sides {
        let left = [-u[1], u[0]];
        let mid = [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0];
        let m = [mid[0] + s * left[0], mid[1] + s * left[1]];
        if s == 0.0 {
            if split {
                pieces.push(Piece::Line { start: a, end: m });
                pieces.push(Piece::Line { start: m, end: b });
            } else {
                pieces.push(Piece::Line { start: a, end: b });
            }
            continue;
        }
        // the centre on the chord's bisector, `r - |s|` past the chord away from the dip
        let r = (h * h + s * s) / (2.0 * s.abs());
        let off = s - s.signum() * r;
        let centre = [mid[0] + off * left[0], mid[1] + off * left[1]];
        // a dip inwards (to the left) has its centre on the right: the arc runs clockwise
        let clockwise = s > 0.0;
        let from = angle(centre, a);
        let mut to = angle(centre, b);
        let mut at_m = angle(centre, m);
        if clockwise {
            if to >= from {
                to -= turn;
            }
            if at_m > from {
                at_m -= turn;
            }
        } else {
            if to <= from {
                to += turn;
            }
            if at_m < from {
                at_m += turn;
            }
        }
        let arc = |start: [f64; 2], end: [f64; 2], from: f64, to: f64| Piece::Arc {
            centre,
            radius: r,
            start,
            end,
            from,
            to,
            clockwise,
        };
        if split {
            pieces.push(arc(a, m, from, at_m));
            pieces.push(arc(m, b, at_m, to));
        } else {
            pieces.push(arc(a, b, from, to));
        }
    }
    let per = if split { 2 } else { 1 };
    pieces.rotate_left(start * per);
    if cw {
        pieces.reverse();
        for p in &mut pieces {
            *p = p.reversed();
        }
    }
    Some(pieces)
}

impl Piece {
    /// The piece run the other way: its ends, and an arc's angles and sense, swapped.
    #[must_use]
    pub const fn reversed(self) -> Self {
        match self {
            Self::Line { start, end } => Self::Line {
                start: end,
                end: start,
            },
            Self::Arc {
                centre,
                radius,
                start,
                end,
                from,
                to,
                clockwise,
            } => Self::Arc {
                centre,
                radius,
                start: end,
                end: start,
                from: to,
                to: from,
                clockwise: !clockwise,
            },
            Self::Cubic { start, c1, c2, end } => Self::Cubic {
                start: end,
                c1: c2,
                c2: c1,
                end: start,
            },
            Self::Circle { .. } => self,
        }
    }

    /// The unit tangents at its start and its end, in its direction (`None` for a circle,
    /// which has no corner).
    #[must_use]
    pub fn tangents(&self) -> Option<[[f64; 2]; 2]> {
        match *self {
            Self::Line { start, end } => {
                let l = fmath::hypot(end[0] - start[0], end[1] - start[1]);
                let u = [(end[0] - start[0]) / l, (end[1] - start[1]) / l];
                Some([u, u])
            }
            Self::Arc {
                from,
                to,
                clockwise,
                ..
            } => {
                let sign = if clockwise { -1.0 } else { 1.0 };
                let t = |a: f64| [-sign * fmath::sin(a), sign * fmath::cos(a)];
                Some([t(from), t(to)])
            }
            // a Bezier's end tangents run along its first and last control legs (the next
            // control where a leg has no length)
            Self::Cubic { start, c1, c2, end } => {
                let unit = |p: [f64; 2], q: [f64; 2], r: [f64; 2]| {
                    let d = if p == q {
                        [r[0] - p[0], r[1] - p[1]]
                    } else {
                        [q[0] - p[0], q[1] - p[1]]
                    };
                    let l = fmath::hypot(d[0], d[1]);
                    [d[0] / l, d[1] / l]
                };
                let back = unit(end, c2, c1);
                Some([unit(start, c1, c2), [-back[0], -back[1]]])
            }
            Self::Circle { .. } => None,
        }
    }
}

/// The pieces of a [`Profile::SplinePolygon`], counter-clockwise; `None` for fewer than two
/// corners or no point to pass through, two equal neighbours, a spline the fit refuses, or no
/// area (the sense is the polygon's through the corners and the spline's points).
fn spline_polygon(corners: &[[f64; 2]], through: &[[f64; 2]]) -> Option<Vec<Piece>> {
    let (&first, &last) = (corners.first()?, corners.last()?);
    let fitted: Vec<[f64; 2]> = core::iter::once(last)
        .chain(through.iter().copied())
        .chain(core::iter::once(first))
        .collect();
    let outline: Vec<[f64; 2]> = corners.iter().chain(through).copied().collect();
    let next = |ps: &[[f64; 2]]| ps.iter().zip(ps.iter().skip(1)).any(|(p, q)| p == q);
    if corners.len() < 2 || through.is_empty() || next(corners) || next(&fitted) {
        return None;
    }
    // signed area local to the last corner, so it does not depend on the sketch's origin
    let twice_area: f64 = outline
        .iter()
        .zip(outline.iter().cycle().skip(1))
        .map(|(p, q)| (p[0] - last[0]) * (q[1] - last[1]) - (q[0] - last[0]) * (p[1] - last[1]))
        .sum();
    if twice_area == 0.0 || !twice_area.is_finite() {
        return None;
    }
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let xy = |q: Point2| [q.x, q.y];
    let points: Vec<Point2> = fitted.iter().map(|&q| p(q)).collect();
    let fit = scx_planar::spline::fit_beziers(&points, scx_planar::spline::Closure::Open).ok()?;
    let mut pieces: Vec<Piece> = corners
        .iter()
        .zip(corners.iter().skip(1))
        .map(|(&start, &end)| Piece::Line { start, end })
        .collect();
    let cubics = fit.iter().map(|&[a, c1, c2, b]| Piece::Cubic {
        start: xy(a),
        c1: xy(c1),
        c2: xy(c2),
        end: xy(b),
    });
    if twice_area > 0.0 {
        pieces.extend(cubics);
        return Some(pieces);
    }
    // clockwise as given: the same outline run backwards, each piece reversed
    Some(
        pieces
            .into_iter()
            .chain(cubics)
            .rev()
            .map(Piece::reversed)
            .collect(),
    )
}

/// The pieces of a [`Profile::ArcPolygon`], counter-clockwise; `None` for fewer than two
/// corners, two equal neighbours, a closing arc whose three points lie on a line, or no area.
fn arc_polygon(corners: &[[f64; 2]], through: [f64; 2]) -> Option<Vec<Piece>> {
    let (&first, &last) = (corners.first()?, corners.last()?);
    if corners.len() < 2
        || corners
            .iter()
            .zip(corners.iter().skip(1))
            .any(|(p, q)| p == q)
    {
        return None;
    }
    // the circle through last, through and first, worked in coordinates local to `last` so
    // the determinant, the centre and the area do not depend on where the sketch's origin is
    let (a, b, c) = (last, through, first);
    let (u, v) = ([b[0] - a[0], b[1] - a[1]], [c[0] - a[0], c[1] - a[1]]);
    let (uu, vv) = (u[0] * u[0] + u[1] * u[1], v[0] * v[0] + v[1] * v[1]);
    let d = 2.0 * (u[0] * v[1] - u[1] * v[0]);
    let length = uu.max(vv).sqrt();
    if d.is_nan() || d.abs() <= 1e-12 * length * length || a == c {
        return None;
    }
    let local = [(v[1] * uu - u[1] * vv) / d, (u[0] * vv - v[0] * uu) / d];
    let centre = [a[0] + local[0], a[1] + local[1]];
    let radius = fmath::hypot(local[0], local[1]);
    // the arc turns counter-clockwise when last -> through -> first does (d > 0)
    let ccw = d > 0.0;
    let turn = 2.0 * core::f64::consts::PI;
    let at = |q: [f64; 2]| fmath::atan2(q[1] - local[1], q[0] - local[0]);
    let (from, mut to, mut mid) = (at([0.0, 0.0]), at(v), at(u));
    if ccw && to <= from {
        to += turn;
    } else if !ccw && to >= from {
        to -= turn;
    }
    if ccw && mid <= from {
        mid += turn;
    } else if !ccw && mid >= from {
        mid -= turn;
    }
    // every one of the three points on the arc returned (its centre, radius and angles, which
    // the pin rebuilds it from): on the circle to rounding at the points' own size, `through`
    // strictly between the ends
    let size = [a, b, c]
        .iter()
        .map(|q| q[0].abs().max(q[1].abs()))
        .fold(0.0_f64, f64::max);
    let slack = 1e-9 * radius + 16.0 * f64::EPSILON * size;
    let on_circle = [a, b, c]
        .iter()
        .all(|q| (fmath::hypot(q[0] - centre[0], q[1] - centre[1]) - radius).abs() <= slack);
    let between = if ccw {
        from < mid && mid < to
    } else {
        to < mid && mid < from
    };
    if !(on_circle && between) {
        return None;
    }
    // the outline's signed area, local to `last`: the polygon's (closed by the chord) and the
    // arc's segment
    let twice_poly: f64 = corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(p, q)| (p[0] - a[0]) * (q[1] - a[1]) - (q[0] - a[0]) * (p[1] - a[1]))
        .sum();
    let theta = (to - from).abs();
    let segment = radius * radius * (theta - fmath::sin(theta));
    let twice_area = twice_poly + if ccw { segment } else { -segment };
    if twice_area == 0.0 || !twice_area.is_finite() {
        return None;
    }
    let arc = |start, end, from, to, clockwise| Piece::Arc {
        centre,
        radius,
        start,
        end,
        from,
        to,
        clockwise,
    };
    let mut pieces: Vec<Piece> = corners
        .iter()
        .zip(corners.iter().skip(1))
        .map(|(&start, &end)| Piece::Line { start, end })
        .collect();
    if twice_area > 0.0 {
        pieces.push(arc(last, first, from, to, !ccw));
        return Some(pieces);
    }
    // clockwise as given: the same outline run backwards, the arc first -> last
    let mut rev: Vec<Piece> = vec![arc(first, last, to, from, ccw)];
    rev.extend(
        corners
            .iter()
            .zip(corners.iter().skip(1))
            .rev()
            .map(|(&end, &start)| Piece::Line { start, end }),
    );
    Some(rev)
}

impl Profile {
    /// The outline's pieces, counter-clockwise (an [`Profile::Arcs`] with `cw` clockwise);
    /// `None` for a profile that makes no region (a radius not above 0, a stadium's centres
    /// closer than its radius' 1e-9 or an offset outside `[0, radius)`; [`arcs_pieces`]'s
    /// refusals).
    #[must_use]
    pub fn pieces(&self) -> Option<Vec<Piece>> {
        match self {
            Self::Arcs {
                corners,
                sags,
                split,
                start,
                cw,
            } => arcs_pieces(corners, sags, *split, *start, *cw),
            Self::Polygon(corners) => {
                let n = corners.len();
                let twice_area: f64 = (0..n)
                    .map(|i| {
                        let (a, b) = (corners.get(i)?, corners.get((i + 1) % n)?);
                        Some(a[0] * b[1] - b[0] * a[1])
                    })
                    .sum::<Option<f64>>()?;
                if n < 3 || twice_area == 0.0 || !twice_area.is_finite() {
                    return None;
                }
                // counter-clockwise, as every profile's outline runs
                let mut ccw = corners.clone();
                if twice_area < 0.0 {
                    ccw.reverse();
                }
                let pieces: Vec<Piece> = ccw
                    .iter()
                    .zip(ccw.iter().cycle().skip(1))
                    .map(|(&start, &end)| Piece::Line { start, end })
                    .collect();
                pieces
                    .iter()
                    .all(|p| matches!(p, Piece::Line { start, end } if start != end))
                    .then_some(pieces)
            }
            Self::ArcPolygon { corners, through } => arc_polygon(corners, *through),
            Self::SplinePolygon { corners, through } => spline_polygon(corners, through),
            &Self::Disc {
                centre,
                radius,
                breaks,
            } => {
                if radius.is_nan() || radius <= 0.0 {
                    return None;
                }
                let Some([a, b]) = breaks else {
                    return Some(vec![Piece::Circle { centre, radius }]);
                };
                let turn = 2.0 * core::f64::consts::PI;
                if !(a.is_finite() && b.is_finite() && a < b && b < a + turn) {
                    return None;
                }
                let on = |t: f64| {
                    [
                        centre[0] + radius * fmath::cos(t),
                        centre[1] + radius * fmath::sin(t),
                    ]
                };
                // the break points computed once each, so the two arcs meet to the bit
                let (p, q) = (on(a), on(b));
                let arc = |from: f64, to: f64, start: [f64; 2], end: [f64; 2]| Piece::Arc {
                    centre,
                    radius,
                    start,
                    end,
                    from,
                    to,
                    clockwise: false,
                };
                Some(vec![arc(a, b, p, q), arc(b, a + turn, q, p)])
            }
            &(Self::Stadium {
                ends: [a, b],
                radius: r,
                offset,
            }
            | Self::Waist {
                ends: [a, b],
                radius: r,
                offset,
            }) => {
                let waist = matches!(self, Self::Waist { .. });
                let len = fmath::hypot(b[0] - a[0], b[1] - a[1]);
                if !(r > 0.0 && len > 1e-9 * r && (0.0..r).contains(&offset)) {
                    return None;
                }
                // the waist needs the circles apart, else it has no inside
                if waist && len <= 2.0 * r {
                    return None;
                }
                let u = [(b[0] - a[0]) / len, (b[1] - a[1]) / len];
                let n = [-u[1], u[0]];
                let at = |c: [f64; 2], along: f64, across: f64| {
                    [
                        c[0] + along * u[0] + across * n[0],
                        c[1] + along * u[1] + across * n[1],
                    ]
                };
                // the right-hand line's start: on circle a, `offset` along the line
                let across = if offset == 0.0 {
                    -r
                } else {
                    -(r * r - offset * offset).sqrt()
                };
                let p0 = at(a, offset, across);
                let (b_right, b_left, a_left) = (at(b, 0.0, -r), at(b, 0.0, r), at(a, 0.0, r));
                // the stadium's arcs run counter-clockwise round the far sides; the waist's
                // clockwise round the near sides, the same end points
                let arc = |c: [f64; 2], start: [f64; 2], end: [f64; 2]| {
                    let from = angle(c, start);
                    let mut to = angle(c, end);
                    let turn = 2.0 * core::f64::consts::PI;
                    if waist && to >= from {
                        to -= turn;
                    } else if !waist && to <= from {
                        to += turn;
                    }
                    Piece::Arc {
                        centre: c,
                        radius: r,
                        start,
                        end,
                        from,
                        to,
                        clockwise: waist,
                    }
                };
                Some(vec![
                    Piece::Line {
                        start: p0,
                        end: b_right,
                    },
                    arc(b, b_right, b_left),
                    Piece::Line {
                        start: b_left,
                        end: a_left,
                    },
                    arc(a, a_left, p0),
                ])
            }
        }
    }

    /// The scx segments of [`Profile::pieces`].
    pub(crate) fn segments(&self) -> Option<Vec<Segment>> {
        let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
        let pieces = self.pieces()?;
        Some(
            pieces
                .into_iter()
                .map(|piece| match piece {
                    Piece::Line { start, end } => Segment::line(p(start), p(end)),
                    Piece::Arc {
                        centre,
                        start,
                        end,
                        clockwise,
                        ..
                    } => Segment::arc(
                        p(centre),
                        p(start),
                        p(end),
                        if clockwise {
                            Sense::Reversed
                        } else {
                            Sense::Forward
                        },
                    ),
                    Piece::Cubic { start, c1, c2, end } => {
                        Segment::cubic(p(start), p(c1), p(c2), p(end))
                    }
                    Piece::Circle { centre, radius } => {
                        Segment::circle(p(centre), radius, Sense::Forward)
                    }
                })
                .collect(),
        )
    }
}

/// `t` built on scx in `frame` (its [`Tapered::at`]): the profile's region extruded from 0 to
/// the height with [`Corner::Extend`]. A failure is node `node`'s, by the kernel's name:
/// `lab_profile_degenerate` for a profile [`Profile::pieces`] refuses, the region's
/// [`scx_planar::PlanarError`] or the taper's [`scx_taper::TaperError`].
///
/// # Errors
///
/// As above.
pub fn build(t: &Tapered, node: usize, frame: &Frame, cx: &mut Cx<'_>) -> Result<Brep, NotMade> {
    let named = |kind: &str, name: &str| NotMade {
        node,
        kind: kind.to_string(),
        name: name.to_string(),
        entities: Vec::new(),
    };
    let segments = t
        .profile
        .segments()
        .ok_or_else(|| named("refused", "lab_profile_degenerate"))?;
    let region = Region::new(segments, Vec::new(), cx.doc.resolution())
        .map_err(|e| named(e.kind().name(), e.name()))?;
    let span = Span::new(Length::ZERO, Length::from_mm(t.height));
    let taper = Taper::new(t.draft.to_radians(), Corner::Extend);
    scx_taper::extrude(&region, frame, span, taper, cx)
        .map(|m| m.body)
        .map_err(|e| named(e.kind().name(), e.name()))
}

type Fallible<T> = Result<T, Box<EvalAltResult>>;

/// A finite number from a script value: a float, or an integer taken as one.
fn number(d: &Dynamic, what: &str) -> Fallible<f64> {
    #[allow(clippy::cast_precision_loss)]
    let x = match (d.as_float(), d.as_int()) {
        (Ok(x), _) => x,
        (_, Ok(i)) => i as f64,
        _ => return Err(format!("{what}: not a number ({})", d.type_name()).into()),
    };
    if x.is_finite() {
        Ok(x)
    } else {
        Err(format!("{what}: not finite").into())
    }
}

/// A point `[x, y]` of the profile's plane.
fn point(a: &Array, what: &str) -> Fallible<[f64; 2]> {
    match a.as_slice() {
        [x, y] => Ok([number(x, what)?, number(y, what)?]),
        _ => Err(format!("{what}: not two numbers").into()),
    }
}

/// A profile, checked as [`Profile::pieces`] checks it.
fn checked(p: Profile, what: &str) -> Fallible<Profile> {
    if p.pieces().is_some() {
        Ok(p)
    } else {
        Err(format!(
            "{what}: makes no region (radius above 0, centres apart, offset in [0, radius); a polygon of 3 or more distinct corners enclosing area; an arc polygon of 2 or more, its arc not straight; a spline polygon of 2 or more and a point to pass through)"
        )
        .into())
    }
}

/// `arcs(corners, sags, #{ split, start, cw })` ([`Profile::Arcs`]): `split` and `cw` true or
/// false (default false), `start` a side's index (default 0), any other key refused.
fn arcs(corners: &Array, sags: &Array, how: &rhai::Map) -> Fallible<Profile> {
    let corners = corners
        .iter()
        .map(|c| {
            c.read_lock::<Array>()
                .ok_or_else(|| -> Box<EvalAltResult> { "arcs corner: not [x, y]".into() })
                .and_then(|a| point(&a, "arcs corner"))
        })
        .collect::<Fallible<Vec<_>>>()?;
    let sags = sags
        .iter()
        .map(|d| number(d, "arcs sag"))
        .collect::<Fallible<Vec<_>>>()?;
    let flag = |key: &str| -> Fallible<bool> {
        how.get(key).map_or(Ok(false), |d| {
            d.as_bool()
                .map_err(|_| format!("arcs {key}: not true or false").into())
        })
    };
    let start = match how.get("start") {
        None => 0,
        Some(d) => {
            let x = number(d, "arcs start")?;
            if x < 0.0 || x.fract() != 0.0 || x >= corners.len() as f64 {
                return Err(format!("arcs start: {x} is not a side's index").into());
            }
            x as usize
        }
    };
    if let Some(k) = how
        .keys()
        .find(|k| !["split", "start", "cw"].contains(&k.as_str()))
    {
        return Err(format!("arcs: unknown option {k}").into());
    }
    let p = Profile::Arcs {
        corners,
        sags,
        split: flag("split")?,
        start,
        cw: flag("cw")?,
    };
    if p.pieces().is_some() {
        Ok(p)
    } else {
        Err("arcs: makes no region (3 or more distinct corners counter-clockwise, a finite sag per side, neighbouring sides not crossing at their corner)".into())
    }
}

/// Registers the profiles' script functions, `disc`, `stadium`, `waist`, `polygon`, `arcs`, `arc_polygon` and `spline_polygon` (module docs), and the
/// `Profile` type. `tapered` itself is registered with the other shapes (`script`).
pub(crate) fn register(e: &mut Engine) {
    e.register_type_with_name::<Profile>("Profile");
    e.register_fn("disc", |c: Array, r: Dynamic| -> Fallible<Profile> {
        let p = Profile::Disc {
            centre: point(&c, "disc centre")?,
            radius: number(&r, "disc radius")?,
            breaks: None,
        };
        checked(p, "disc")
    });
    e.register_fn(
        "disc",
        |c: Array, r: Dynamic, at: Array| -> Fallible<Profile> {
            let [a, b] = point(&at, "disc break angles")?;
            let p = Profile::Disc {
                centre: point(&c, "disc centre")?,
                radius: number(&r, "disc radius")?,
                breaks: Some([a.to_radians(), b.to_radians()]),
            };
            checked(p, "disc")
        },
    );
    e.register_fn("polygon", |corners: Array| -> Fallible<Profile> {
        let corners = corners
            .iter()
            .map(|c| {
                c.read_lock::<Array>()
                    .ok_or_else(|| -> Box<EvalAltResult> { "polygon corner: not [x, y]".into() })
                    .and_then(|a| point(&a, "polygon corner"))
            })
            .collect::<Fallible<Vec<_>>>()?;
        checked(Profile::Polygon(corners), "polygon")
    });
    e.register_fn("arcs", |corners: Array, sags: Array| {
        arcs(&corners, &sags, &rhai::Map::new())
    });
    e.register_fn("arcs", |corners: Array, sags: Array, how: rhai::Map| {
        arcs(&corners, &sags, &how)
    });
    e.register_fn(
        "arc_polygon",
        |corners: Array, through: Array| -> Fallible<Profile> {
            let corners = corners
                .iter()
                .map(|c| {
                    c.read_lock::<Array>()
                        .ok_or_else(|| -> Box<EvalAltResult> {
                            "arc_polygon corner: not [x, y]".into()
                        })
                        .and_then(|a| point(&a, "arc_polygon corner"))
                })
                .collect::<Fallible<Vec<_>>>()?;
            let through = point(&through, "arc_polygon through")?;
            checked(Profile::ArcPolygon { corners, through }, "arc_polygon")
        },
    );
    e.register_fn(
        "spline_polygon",
        |corners: Array, through: Array| -> Fallible<Profile> {
            let list = |a: &Array, what: &str| {
                a.iter()
                    .map(|c| {
                        c.read_lock::<Array>()
                            .ok_or_else(|| -> Box<EvalAltResult> {
                                format!("{what}: not [x, y]").into()
                            })
                            .and_then(|q| point(&q, what))
                    })
                    .collect::<Fallible<Vec<_>>>()
            };
            let corners = list(&corners, "spline_polygon corner")?;
            let through = list(&through, "spline_polygon point")?;
            checked(
                Profile::SplinePolygon { corners, through },
                "spline_polygon",
            )
        },
    );
    for name in ["stadium", "waist"] {
        let make = move |a: &Array, b: &Array, r: &Dynamic, offset: f64| -> Fallible<Profile> {
            let ends = [point(a, "stadium end")?, point(b, "stadium end")?];
            let radius = number(r, "stadium radius")?;
            let p = if name == "waist" {
                Profile::Waist {
                    ends,
                    radius,
                    offset,
                }
            } else {
                Profile::Stadium {
                    ends,
                    radius,
                    offset,
                }
            };
            checked(p, name)
        };
        e.register_fn(name, move |a: Array, b: Array, r: Dynamic| {
            make(&a, &b, &r, 0.0)
        });
        e.register_fn(
            name,
            move |a: Array, b: Array, r: Dynamic, offset: Dynamic| {
                make(&a, &b, &r, number(&offset, "stadium offset")?)
            },
        );
    }
}
