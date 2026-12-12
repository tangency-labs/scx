// Derived from solidcore `solidcore/crates/solidcore/src/teeth/mesh.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (none at the pin; its first module-doc paragraph, verbatim): The check: how
// close two placed parts come to each other.
// Changes: a part is its outline's exact pieces (a `Body` of `Placed` pieces, each with the
// exact turn of its tooth), not a chain of points, and `gap` is a certified distance between
// the curves: a branch and bound over pieces' parameter ranges on `Ivl` enclosures, ending when
// the lower and the upper bound are an aim apart. The pin's point-to-chord measure (`Ring`,
// the reach, the `MAX_POINTS`, `MOST_WORK` and 1e-9 caps, the chord crossing test) is gone with
// the chains; the work is charged to a `Budget` instead. A range of a piece is bounded by its
// box and by its extent along its own tangent and normal and the other's, from the mean value
// form on the `Jet2` velocity (79 §30). Where the pin gave a negative distance
// for an overlap, the result names the case (`Gap::Overlapping`, `Gap::Meeting`) and the
// distance is the unsigned distance between the boundaries.
//! The check: how close two placed parts come to each other, certified.
//!
//! A part is the exact pieces of its outline, each turned to its tooth, and the side its
//! material is on. [`gap`] gives the distance between the boundaries of two parts as an
//! interval that holds it, `high - low` at most the aim, from enclosures of the pieces over
//! ranges of their parameters: nothing is cut to points. Each piece is the curve the doubles
//! it holds define; an arc's stored end is compared with the end of the arc its start, centre
//! and sweep define, and the difference is added to the interval's width.

use core::cmp::Ordering;
use core::f64::consts::TAU;
use std::collections::BinaryHeap;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::jet::Jet2;
use scx_num::trig::Trig;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_nurbs::fit::CurveFn;
use scx_planar::{PlanarError, Polycurve, Segment, loop_orientation, without_short};

use crate::error::{Quantity, TeethError, TeethRefusal, above, refused};
use crate::outline::{Outline, Piece, Side};
use crate::piece::{Fillet, Flank, HubFlank};

type P = [f64; 2];

/// On which side of its outline a part's material is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Material {
    /// Inside the outline, which runs counter-clockwise: a splined shaft.
    Inside,
    /// Outside the outline, which is then the part's opening: the hub that goes on a shaft.
    Outside,
}

/// A piece as a curve of a parameter `u` from 0 to 1, in its own coordinates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Shape {
    Line {
        from: P,
        to: P,
    },
    /// The arc about `centre` from the point `centre + v0` through the signed `sweep`.
    Arc {
        centre: P,
        v0: P,
        sweep: f64,
        /// The end the segment stored.
        end: P,
    },
    Flank(Flank, Side),
    Fillet(Fillet, Side),
    HubFlank(HubFlank, Side),
}

impl Shape {
    /// The piece as a shape.
    ///
    /// # Errors
    /// [`TeethError::Segment`] for a segment other than a line, an arc or a circle.
    pub(crate) fn of(piece: &Piece) -> Result<Self, TeethError> {
        Ok(match *piece {
            Piece::Segment(s) => Self::of_segment(&s)?,
            Piece::Flank(c, side) => Self::Flank(c, side),
            Piece::Fillet(c, side) => Self::Fillet(c, side),
            Piece::HubFlank(c, side) => Self::HubFlank(c, side),
        })
    }

    /// A line, an arc or a circle as a shape.
    ///
    /// # Errors
    /// [`TeethError::Segment`] for any other kind: the pieces' enclosures read these three.
    fn of_segment(s: &Segment) -> Result<Self, TeethError> {
        Ok(match *s {
            Segment::Line { start, end } => Self::Line {
                from: [start.x, start.y],
                to: [end.x, end.y],
            },
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => Self::arc(centre, start, end, sense),
            Segment::Circle { centre, sense, .. } => {
                // from its seam round to it
                let p = s.start();
                Self::Arc {
                    centre: [centre.x, centre.y],
                    v0: [p.x - centre.x, p.y - centre.y],
                    sweep: sense.sign() * TAU,
                    end: [p.x, p.y],
                }
            }
            _ => return Err(TeethError::Segment(s.kind())),
        })
    }

    /// Whether every number of a line or an arc is finite (the other shapes are built from
    /// checked numbers).
    fn is_finite(&self) -> bool {
        match *self {
            Self::Line { from, to } => from.iter().chain(&to).all(|v| v.is_finite()),
            Self::Arc {
                centre,
                v0,
                sweep,
                end,
            } => centre
                .iter()
                .chain(&v0)
                .chain(&end)
                .chain(&[sweep])
                .all(|v| v.is_finite()),
            _ => true,
        }
    }

    /// The arc about `centre` from `start` to `end`, counter-clockwise for [`Sense::Forward`].
    fn arc(centre: Point2, start: Point2, end: Point2, sense: Sense) -> Self {
        let c = [centre.x, centre.y];
        let (v0, v1) = (
            [start.x - c[0], start.y - c[1]],
            [end.x - c[0], end.y - c[1]],
        );
        let sign = sense.sign();
        let turned = fmath::atan2(
            sign * (v0[0] * v1[1] - v0[1] * v1[0]),
            v0[0] * v1[0] + v0[1] * v1[1],
        );
        // The way round in the arc's own sense, from 0 to a whole turn (a degenerate
        // arc, equal ends, is no sweep at all).
        let way = if turned < 0.0 { turned + TAU } else { turned };
        Self::Arc {
            centre: c,
            v0,
            sweep: sign * way,
            end: [end.x, end.y],
        }
    }

    fn eval<T: Trig>(&self, u: T) -> [T; 2] {
        let l = T::lift;
        match *self {
            Self::Line { from, to } => [
                l(from[0]) + u * (l(to[0]) - l(from[0])),
                l(from[1]) + u * (l(to[1]) - l(from[1])),
            ],
            Self::Arc {
                centre, v0, sweep, ..
            } => {
                let (s, c) = (l(sweep) * u).sin_cos();
                [
                    l(centre[0]) + l(v0[0]) * c - l(v0[1]) * s,
                    l(centre[1]) + l(v0[0]) * s + l(v0[1]) * c,
                ]
            }
            Self::Flank(c, side) => along(&c, side, u),
            Self::Fillet(c, side) => along(&c, side, u),
            Self::HubFlank(c, side) => along(&c, side, u),
        }
    }
}

/// The curve as the outline runs it on `side`, by `u` from 0 to 1.
fn along<T: Trig>(curve: &impl CurveFn<2>, side: Side, u: T) -> [T; 2] {
    let l = T::lift;
    let d = curve.domain();
    let (lo, hi) = (l(d.min()), l(d.max()));
    match side {
        Side::Lower => {
            let [x, y] = curve.eval(lo + u * (hi - lo));
            [x, -y]
        }
        Side::Upper => curve.eval(hi - u * (hi - lo)),
    }
}

/// One piece of an outline at its place: turned by its tooth's exact turn, then by the part's
/// placement, then moved.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Placed {
    shape: Shape,
    /// `[cos, sin]` of the tooth's turn.
    turn: P,
    /// `[cos, sin]` of the part's placement.
    rot: P,
    shift: P,
}

impl Placed {
    pub(crate) const fn new(shape: Shape, turn: P) -> Self {
        Self {
            shape,
            turn,
            rot: [1.0, 0.0],
            shift: [0.0, 0.0],
        }
    }

    /// The arc about `centre` from `start` to `end`, counter-clockwise for [`Sense::Forward`],
    /// unturned.
    pub(crate) fn of_arc(centre: Point2, start: Point2, end: Point2, sense: Sense) -> Self {
        Self::new(Shape::arc(centre, start, end, sense), [1.0, 0.0])
    }

    fn eval<T: Trig>(&self, u: T) -> [T; 2] {
        let l = T::lift;
        let [x, y] = self.shape.eval(u);
        let [c, s] = self.turn;
        let (x, y) = (x * l(c) - y * l(s), x * l(s) + y * l(c));
        let [c, s] = self.rot;
        [
            x * l(c) - y * l(s) + l(self.shift[0]),
            x * l(s) + y * l(c) + l(self.shift[1]),
        ]
    }

    /// The point at `u`, in `f64`.
    pub(crate) fn point(&self, u: f64) -> P {
        self.eval(u)
    }

    pub(crate) fn start(&self) -> P {
        self.eval(0.0)
    }

    /// An arc piece as its centre, its start and its stored end, and its sense, in its tooth's
    /// turn (not the part's placement).
    pub(crate) fn arc(&self) -> Option<([P; 3], Sense)> {
        let Shape::Arc {
            centre,
            v0,
            sweep,
            end,
        } = self.shape
        else {
            return None;
        };
        let [c, s] = self.turn;
        let turn = |p: P| [p[0] * c - p[1] * s, p[0] * s + p[1] * c];
        let sense = if sweep < 0.0 {
            Sense::Reversed
        } else {
            Sense::Forward
        };
        Some((
            [
                turn(centre),
                turn([centre[0] + v0[0], centre[1] + v0[1]]),
                turn(end),
            ],
            sense,
        ))
    }

    /// The same piece placed: turned by `rot` and moved by `shift`, instead of any placement.
    fn placed(&self, rot: P, shift: P) -> Self {
        Self {
            rot,
            shift,
            ..*self
        }
    }
}

/// A line or an arc as placed: the exact doubles of its geometry, for the closed forms.
#[derive(Clone, Copy, Debug)]
enum Flat {
    Line { a: P, b: P },
    Arc(FlatArc),
}

#[derive(Clone, Copy, Debug)]
struct FlatArc {
    c: P,
    r: f64,
    /// The angle of the first point and the signed sweep.
    from: f64,
    sweep: f64,
    ends: [P; 2],
}

fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1]]
}

fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn cross(a: P, b: P) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn norm(a: P) -> f64 {
    fmath::hypot(a[0], a[1])
}

impl Placed {
    fn map(&self, p: P) -> P {
        let [c, s] = self.turn;
        let (x, y) = (p[0] * c - p[1] * s, p[0] * s + p[1] * c);
        let [c, s] = self.rot;
        [x * c - y * s + self.shift[0], x * s + y * c + self.shift[1]]
    }

    /// The piece's line or arc, where it is one.
    fn flat(&self) -> Option<Flat> {
        match self.shape {
            Shape::Line { from, to } => Some(Flat::Line {
                a: self.map(from),
                b: self.map(to),
            }),
            Shape::Arc {
                centre, v0, sweep, ..
            } => {
                let c = self.map(centre);
                let p0 = self.map([centre[0] + v0[0], centre[1] + v0[1]]);
                let v = sub(p0, c);
                let (s, k) = fmath::sin_cos(sweep);
                let p1 = [c[0] + v[0] * k - v[1] * s, c[1] + v[0] * s + v[1] * k];
                Some(Flat::Arc(FlatArc {
                    c,
                    r: norm(v),
                    from: fmath::atan2(v[1], v[0]),
                    sweep,
                    ends: [p0, p1],
                }))
            }
            _ => None,
        }
    }
}

impl Flat {
    /// A circle that holds the piece: its centre and radius, a little over.
    fn circle(&self) -> (P, f64) {
        match self {
            Self::Line { a, b } => {
                let mid = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
                (mid, 0.5 * norm(sub(*b, *a)) * (1.0 + 4.0 * f64::EPSILON))
            }
            Self::Arc(arc) => {
                if arc.sweep.abs() > core::f64::consts::PI {
                    (arc.c, arc.r * (1.0 + 4.0 * f64::EPSILON))
                } else {
                    let [p, q] = arc.ends;
                    let mid = [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])];
                    let half = 0.5 * norm(sub(q, p));
                    let sag = arc.r * (1.0 - fmath::cos(0.5 * arc.sweep.abs()));
                    (
                        mid,
                        (half + sag) * (1.0 + 4.0 * f64::EPSILON) + 4.0 * f64::EPSILON * arc.r,
                    )
                }
            }
        }
    }
}

impl FlatArc {
    /// Whether the direction of `p` from the centre is within the arc.
    fn holds(&self, p: P) -> bool {
        let v = sub(p, self.c);
        let t = (fmath::atan2(v[1], v[0]) - self.from) * self.sweep.signum();
        t.rem_euclid(TAU) <= self.sweep.abs()
    }

    fn near(&self, p: P) -> f64 {
        if self.holds(p) {
            (norm(sub(p, self.c)) - self.r).abs()
        } else {
            norm(sub(p, self.ends[0])).min(norm(sub(p, self.ends[1])))
        }
    }
}

fn near_segment(p: P, a: P, b: P) -> f64 {
    let ab = sub(b, a);
    let l = dot(ab, ab);
    let t = if l > 0.0 {
        (dot(sub(p, a), ab) / l).clamp(0.0, 1.0)
    } else {
        0.0
    };
    norm(sub(p, [a[0] + t * ab[0], a[1] + t * ab[1]]))
}

/// Whether the segments `ab` and `cd` cross or touch (two on one line meet only where their
/// ranges overlap: collinear and apart is apart).
fn segments_meet(a: P, b: P, c: P, d: P) -> bool {
    let (o1, o2) = (cross(sub(b, a), sub(c, a)), cross(sub(b, a), sub(d, a)));
    let (o3, o4) = (cross(sub(d, c), sub(a, c)), cross(sub(d, c), sub(b, c)));
    if o1 == 0.0 && o2 == 0.0 && o3 == 0.0 && o4 == 0.0 {
        // On one line (or a point): they meet where their ranges along it overlap.
        let [ax, ay, bx, by, cx, cy, dx, dy] = [a[0], a[1], b[0], b[1], c[0], c[1], d[0], d[1]];
        let along_y = (by - ay).abs() + (dy - cy).abs() > (bx - ax).abs() + (dx - cx).abs();
        let (p, q, r, t) = if along_y {
            (ay, by, cy, dy)
        } else {
            (ax, bx, cx, dx)
        };
        return p.min(q) <= r.max(t) && r.min(t) <= p.max(q);
    }
    o1 * o2 <= 0.0 && o3 * o4 <= 0.0
}

/// The points where the circle of `arc` meets the line `a`, `b` (both ends of its chord).
fn line_circle(a: P, b: P, arc: &FlatArc) -> Vec<P> {
    let ab = sub(b, a);
    let l = dot(ab, ab);
    if l.is_nan() || l <= 0.0 {
        return Vec::new();
    }
    let t0 = dot(sub(arc.c, a), ab) / l;
    let foot = [a[0] + t0 * ab[0], a[1] + t0 * ab[1]];
    let h2 = arc.r * arc.r - dot(sub(foot, arc.c), sub(foot, arc.c));
    if h2 < 0.0 {
        return Vec::new();
    }
    let along = (h2 / l).sqrt();
    [-along, along]
        .into_iter()
        .map(|s| [foot[0] + s * ab[0], foot[1] + s * ab[1]])
        .collect()
}

fn on_segment(p: P, a: P, b: P, slack: f64) -> bool {
    near_segment(p, a, b) <= slack
}

/// The distance between two lines or arcs from the closed forms on their doubles: the least of
/// the distances from each end to the other piece and from the interiors' stationary points,
/// and 0 where they meet. The result is good to a few roundings of the pieces' size; the
/// caller widens it.
fn flat_distance(x: &Flat, y: &Flat, slack: f64) -> f64 {
    match (x, y) {
        (Flat::Line { a, b }, Flat::Line { a: c, b: d }) => {
            if segments_meet(*a, *b, *c, *d) {
                0.0
            } else {
                [
                    near_segment(*a, *c, *d),
                    near_segment(*b, *c, *d),
                    near_segment(*c, *a, *b),
                    near_segment(*d, *a, *b),
                ]
                .into_iter()
                .fold(f64::INFINITY, f64::min)
            }
        }
        (Flat::Line { a, b }, Flat::Arc(arc)) | (Flat::Arc(arc), Flat::Line { a, b }) => {
            let mut least = [near_arc_end(*a, arc), near_arc_end(*b, arc)]
                .into_iter()
                .chain(arc.ends.iter().map(|e| near_segment(*e, *a, *b)))
                .fold(f64::INFINITY, f64::min);
            let ab = sub(*b, *a);
            let l = dot(ab, ab);
            if l > 0.0 {
                let t0 = dot(sub(arc.c, *a), ab) / l;
                let foot = [a[0] + t0 * ab[0], a[1] + t0 * ab[1]];
                // The nearest place of the circle to the line, towards the foot.
                let v = sub(foot, arc.c);
                let vl = norm(v);
                if vl > 0.0 && on_segment(foot, *a, *b, slack) {
                    let q = [arc.c[0] + v[0] / vl * arc.r, arc.c[1] + v[1] / vl * arc.r];
                    if arc.holds(q) {
                        least = least.min((vl - arc.r).abs());
                    }
                }
                for q in line_circle(*a, *b, arc) {
                    if on_segment(q, *a, *b, slack) && arc.holds(q) {
                        least = 0.0;
                    }
                }
            }
            least
        }
        (Flat::Arc(p), Flat::Arc(q)) => {
            let mut least = p
                .ends
                .iter()
                .map(|e| q.near(*e))
                .chain(q.ends.iter().map(|e| p.near(*e)))
                .fold(f64::INFINITY, f64::min);
            let cc = sub(q.c, p.c);
            let d = norm(cc);
            if d > 0.0 {
                let u = [cc[0] / d, cc[1] / d];
                for s1 in [-1.0, 1.0] {
                    for s2 in [-1.0, 1.0] {
                        let a = [p.c[0] + s1 * p.r * u[0], p.c[1] + s1 * p.r * u[1]];
                        let b = [q.c[0] + s2 * q.r * u[0], q.c[1] + s2 * q.r * u[1]];
                        if p.holds(a) && q.holds(b) {
                            least = least.min(norm(sub(a, b)));
                        }
                    }
                }
                // The circles cross at two points, mirrored in the line of centres.
                let x = (d * d + p.r * p.r - q.r * q.r) / (2.0 * d);
                let h2 = p.r * p.r - x * x;
                if h2 >= 0.0 {
                    let h = h2.sqrt();
                    for s in [-1.0, 1.0] {
                        let m = [
                            p.c[0] + x * u[0] - s * h * u[1],
                            p.c[1] + x * u[1] + s * h * u[0],
                        ];
                        if p.holds(m) && q.holds(m) {
                            least = 0.0;
                        }
                    }
                }
            } else {
                // Concentric: every direction in both arcs is `|r - r'|` apart.
                let shared =
                    p.ends.iter().any(|e| q.holds(*e)) || q.ends.iter().any(|e| p.holds(*e));
                if shared {
                    least = least.min((p.r - q.r).abs());
                }
            }
            least
        }
    }
}

fn near_arc_end(p: P, arc: &FlatArc) -> f64 {
    arc.near(p)
}

/// A part in the plane of its teeth: the pieces of all its teeth, and the side its material is
/// on.
#[derive(Clone, Debug)]
pub struct Body {
    items: Vec<Placed>,
    material: Material,
    /// How many teeth, and how many pieces each (every tooth's pieces are together, in order).
    teeth: u32,
    per_tooth: usize,
    /// How far the arcs' stored ends and the rotations put the pieces off the curves their
    /// doubles define, and the largest coordinate or radius of the lines and arcs: from the
    /// pieces alone, worked out once.
    slack: f64,
    size: f64,
}

impl Body {
    /// The part of an outline: all its teeth, each tooth's pieces turned by the outline's exact
    /// turn.
    #[must_use]
    pub fn of_outline(outline: &Outline, material: Material) -> Self {
        let mut items = Vec::with_capacity(outline.tooth().len() * outline.teeth() as usize);
        for k in 0..outline.teeth() {
            let turn = outline.turn(k);
            items.extend(outline.shapes().iter().map(|&s| Placed::new(s, turn)));
        }
        Self::from_items(items, material, outline.teeth(), outline.tooth().len())
    }

    /// A part of one closed loop of segments, counter-clockwise, as one tooth all the way
    /// round.
    ///
    /// # Errors
    /// [`TeethError::Segment`] for a segment other than a line, an arc or a circle (the
    /// pieces' enclosures read those three), naming the first such kind;
    /// [`TeethRefusal::OutlineNotFinite`] for a coordinate that is not finite;
    /// [`TeethRefusal::OutlineNoArea`] for a loop whose signed area is not proved above or
    /// below zero (a loop of two points); [`TeethRefusal::OutlineClockwise`] for a loop that
    /// runs clockwise; [`TeethRefusal::OutlineOpen`] for a loop whose end is further than the
    /// default resolution from its start (or a joint that misses; a segment no longer than the
    /// resolution is left out of the check);
    /// [`TeethRefusal::OutlineNotSimple`] for one that crosses or touches itself;
    /// [`TeethRefusal::OutlineInvalid`] for another fault `scx_planar::Polycurve::new` names.
    pub fn from_segments(loop_: &[Segment], material: Material) -> Result<Self, TeethError> {
        let shapes = loop_
            .iter()
            .map(Shape::of_segment)
            .collect::<Result<Vec<_>, TeethError>>()?;
        if !shapes.iter().all(Shape::is_finite) {
            return Err(refused(TeethRefusal::OutlineNotFinite));
        }
        // Closed and simple, by scx-planar's own loop check (the default resolution): the
        // crossing and touching tests are its, not a second copy.
        // A segment no longer than the resolution (a repeated point) is no fault of the
        // outline, and the planar check refuses one: the check reads the loop without them.
        let res = Resolution::DEFAULT;
        match Polycurve::new(without_short(loop_.to_vec(), res.zone().mm()), res) {
            Ok(chain) if !chain.closed() => return Err(refused(TeethRefusal::OutlineOpen)),
            // An empty loop encloses no area: named below.
            Ok(_) | Err(PlanarError::Empty { .. }) => {}
            Err(PlanarError::Open { .. }) => return Err(refused(TeethRefusal::OutlineOpen)),
            Err(PlanarError::Crossing { .. } | PlanarError::Touching { .. }) => {
                if loop_orientation(loop_).is_none() {
                    return Err(refused(TeethRefusal::OutlineNoArea));
                }
                return Err(refused(TeethRefusal::OutlineNotSimple));
            }
            Err(e) => return Err(refused(TeethRefusal::OutlineInvalid(e))),
        }
        match loop_orientation(loop_) {
            Some(true) => {}
            Some(false) => return Err(refused(TeethRefusal::OutlineClockwise)),
            None => return Err(refused(TeethRefusal::OutlineNoArea)),
        }
        let items = shapes
            .into_iter()
            .map(|s| Placed::new(s, [1.0, 0.0]))
            .collect::<Vec<_>>();
        let n = items.len();
        Ok(Self::from_items(items, material, 1, n))
    }

    pub(crate) fn from_items(
        items: Vec<Placed>,
        material: Material,
        teeth: u32,
        per_tooth: usize,
    ) -> Self {
        let (slack, size) = (slack_of(&items), size_of(&items));
        Self {
            items,
            material,
            teeth,
            per_tooth,
            slack,
            size,
        }
    }

    pub(crate) fn items(&self) -> &[Placed] {
        &self.items
    }

    /// The side the material is on.
    #[must_use]
    pub const fn material(&self) -> Material {
        self.material
    }

    /// How many teeth go round (1 for a master spline: one tooth all the way round).
    #[must_use]
    pub const fn teeth(&self) -> u32 {
        self.teeth
    }

    pub(crate) const fn per_tooth(&self) -> usize {
        self.per_tooth
    }

    /// An upper bound of the distance of any point of the part from its axis.
    #[must_use]
    pub fn reach(&self) -> f64 {
        let mut far = 0.0_f64;
        for p in &self.items {
            for i in 0..START_RANGES {
                let n = f64::from(START_RANGES);
                let [x, y] = p.eval(Ivl::new(f64::from(i) / n, f64::from(i + 1) / n));
                far = far.max(fmath::hypot(x.mag(), y.mag()).next_up());
            }
        }
        far
    }

    /// The part turned about its axis by `angle`, on top of any turn it has, from
    /// [`fmath::sin_cos`] of the angle.
    pub fn turned(&self, angle: f64) -> Result<Self, TeethError> {
        if !angle.is_finite() {
            return Err(refused(TeethRefusal::AngleNotFinite));
        }
        let (s, c) = fmath::sin_cos(angle);
        let items = self
            .items
            .iter()
            .map(|p| {
                let [pc, ps] = p.turn;
                Placed {
                    turn: [pc * c - ps * s, pc * s + ps * c],
                    ..*p
                }
            })
            .collect();
        Ok(Self::from_items(
            items,
            self.material,
            self.teeth,
            self.per_tooth,
        ))
    }

    /// The part turned about its axis (the origin of its outline) by `angle` and then moved so
    /// that its axis is at `axis`, in place of any earlier placement. The turn is from
    /// [`fmath::sin_cos`] of the angle: the placed part is the one those doubles define.
    ///
    /// # Errors
    /// [`TeethRefusal::AngleNotFinite`] for an angle that is infinite or NaN;
    /// [`TeethRefusal::AxisNotFinite`] for an axis point with an infinite or NaN coordinate.
    /// (The axis is a position: the origin is a valid one.)
    pub fn placed(&self, angle: f64, axis: Point2) -> Result<Self, TeethError> {
        if !angle.is_finite() {
            return Err(refused(TeethRefusal::AngleNotFinite));
        }
        if !(axis.x.is_finite() && axis.y.is_finite()) {
            return Err(refused(TeethRefusal::AxisNotFinite));
        }
        let (s, c) = fmath::sin_cos(angle);
        let items = self
            .items
            .iter()
            .map(|p| p.placed([c, s], [axis.x, axis.y]))
            .collect();
        Ok(Self {
            items,
            ..self.clone()
        })
    }
}

/// The distance between the boundaries of two parts.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Gap {
    /// The parts' materials are clear of each other, the boundaries `low` to `high` apart
    /// (`low` above 0), the nearest points `at`.
    Apart {
        /// A lower bound of the distance.
        low: f64,
        /// An upper bound.
        high: f64,
        /// A point of each boundary, `high` apart at most.
        at: [Point2; 2],
    },
    /// The boundaries are `low` to `high` apart (`low` above 0), and the material of one is
    /// in the material of the other: the parts overlap, wholly (one inside the other).
    Overlapping {
        /// A lower bound of the distance between the boundaries.
        low: f64,
        /// An upper bound.
        high: f64,
        /// A point of each boundary.
        at: [Point2; 2],
    },
    /// The boundaries meet or cross, or come nearer than the interval can tell from touching:
    /// they are `within` apart at most, and no lower bound above 0 was found.
    Meeting {
        /// An upper bound of the distance between the boundaries.
        within: f64,
    },
}

impl Gap {
    /// A lower bound of the distance between the boundaries.
    #[must_use]
    pub const fn low(&self) -> f64 {
        match *self {
            Self::Apart { low, .. } | Self::Overlapping { low, .. } => low,
            Self::Meeting { .. } => 0.0,
        }
    }

    /// An upper bound.
    #[must_use]
    pub const fn high(&self) -> f64 {
        match *self {
            Self::Apart { high, .. } | Self::Overlapping { high, .. } => high,
            Self::Meeting { within } => within,
        }
    }

    /// Whether the parts are clear of each other.
    #[must_use]
    pub const fn is_apart(&self) -> bool {
        matches!(self, Self::Apart { .. })
    }

    /// The smallest of two gaps: an overlap is smaller than a meeting, a meeting than a gap,
    /// and gaps by their lower bounds.
    pub(crate) fn nearer(self, other: Self) -> Self {
        let rank = |g: &Self| match *g {
            Self::Overlapping { low, .. } => (0, -low),
            Self::Meeting { within } => (1, within),
            Self::Apart { low, .. } => (2, low),
        };
        let (a, b) = (rank(&self), rank(&other));
        if a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)) == Ordering::Greater {
            other
        } else {
            self
        }
    }
}

/// A piece over a range of its parameter: its box, the box of the point in the middle, and the
/// enclosure of its velocity over the range, so that its extent along any direction is
/// bounded by the mean value form: `a . (P(u) - P(m)) = (u - m) a . P'(xi)`, which is second
/// order in the range's width along the curve's own normal (the velocity's across-component
/// varies by the curvature times the width), where a box is first order.
#[derive(Clone, Copy)]
struct Chunk<'a> {
    piece: &'a Placed,
    lo: f64,
    hi: f64,
    boxed: [Ivl; 2],
    mid: [Ivl; 2],
    speed: [Ivl; 2],
    /// `[lo, hi] - m`.
    about: Ivl,
    /// The unit direction of the velocity in the middle, and its normal.
    axes: [P; 2],
}

impl<'a> Chunk<'a> {
    fn new(piece: &'a Placed, lo: f64, hi: f64) -> Self {
        let m = 0.5 * (lo + hi);
        let jet: [Jet2; 2] = piece.eval(Jet2::variable(Ivl::new(lo, hi)));
        let (speed, boxed) = ([jet[0].d1, jet[1].d1], [jet[0].f, jet[1].f]);
        let v = [speed[0].mid(), speed[1].mid()];
        let l = norm(v);
        let t = if l.is_finite() && l > 0.0 {
            [v[0] / l, v[1] / l]
        } else {
            [1.0, 0.0]
        };
        Self {
            piece,
            lo,
            hi,
            boxed,
            mid: piece.eval(Ivl::from(m)),
            speed,
            about: Ivl::new(lo, hi) - Ivl::from(m),
            axes: [t, [-t[1], t[0]]],
        }
    }

    /// The extent of the piece's range along the unit direction `a`.
    fn along(&self, a: P) -> Ivl {
        let l = Ivl::from;
        let by_box = l(a[0]) * self.boxed[0] + l(a[1]) * self.boxed[1];
        let centre = l(a[0]) * self.mid[0] + l(a[1]) * self.mid[1];
        let by_mean = centre + self.about * (l(a[0]) * self.speed[0] + l(a[1]) * self.speed[1]);
        Ivl::new(by_box.lo.max(by_mean.lo), by_box.hi.min(by_mean.hi))
    }

    fn size(&self) -> f64 {
        let [t, n] = self.axes;
        let (a, b) = (self.along(t), self.along(n));
        fmath::hypot(width(a), width(b))
    }

    fn halves(&self) -> [Self; 2] {
        let m = 0.5 * (self.lo + self.hi);
        [
            Self::new(self.piece, self.lo, m),
            Self::new(self.piece, m, self.hi),
        ]
    }
}

/// A lower bound of the distance between two ranges of pieces: the largest gap between their
/// extents along the box's axes and each one's own tangent and normal (the unit directions
/// are those of doubles, so a gap is taken off by eight roundings).
fn separated(x: &Chunk<'_>, y: &Chunk<'_>) -> f64 {
    let mut best = between(&x.boxed, &y.boxed).0;
    for a in x.axes.into_iter().chain(y.axes) {
        let (p, q) = (x.along(a), y.along(a));
        let gap = (q.lo - p.hi).max(p.lo - q.hi);
        if gap > 0.0 {
            best = best.max(gap * (1.0 - 8.0 * f64::EPSILON));
        }
    }
    best
}

fn width(i: Ivl) -> f64 {
    (i - Ivl::from(i.lo)).hi
}

/// A lower bound of the distance between two boxes, and an upper bound of the distance between
/// any point of one and any of the other.
fn between(a: &[Ivl; 2], b: &[Ivl; 2]) -> (f64, f64) {
    let (dx, dy) = (a[0] - b[0], a[1] - b[1]);
    let low = fmath::hypot(dx.mig(), dy.mig());
    let high = fmath::hypot(dx.mag(), dy.mag());
    (
        if low.is_nan() {
            0.0
        } else {
            low.next_down().max(0.0)
        },
        high.next_up(),
    )
}

/// A pair of chunks in the queue, the nearest lower bound first.
struct Pending<'a> {
    low: f64,
    a: Chunk<'a>,
    b: Chunk<'a>,
}

impl PartialEq for Pending<'_> {
    fn eq(&self, other: &Self) -> bool {
        self.low.total_cmp(&other.low) == Ordering::Equal
    }
}
impl Eq for Pending<'_> {}
impl PartialOrd for Pending<'_> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Pending<'_> {
    fn cmp(&self, other: &Self) -> Ordering {
        other.low.total_cmp(&self.low)
    }
}

/// How many ranges each piece starts as: enough that a long arc's box is not the whole circle's.
const START_RANGES: u32 = 4;

/// How far an arc's stored end is from the end of the arc its start, centre and sweep define,
/// and the rotations (their cosines and sines are not exactly a unit pair) moved a point: an
/// upper bound, to add to the interval's width.
fn slack_of(items: &[Placed]) -> f64 {
    let mut worst = 0.0_f64;
    for p in items {
        if let Shape::Arc { end, .. } = p.shape {
            let made = p.shape.eval(Ivl::from(1.0));
            let d = fmath::hypot(
                (made[0] - Ivl::from(end[0])).mag(),
                (made[1] - Ivl::from(end[1])).mag(),
            );
            worst = worst.max(d.next_up());
        }
        let [x, y] = p.eval(Ivl::new(0.0, 1.0));
        let size = fmath::hypot(x.mag(), y.mag());
        worst = worst.max(8.0 * f64::EPSILON * size);
    }
    worst
}

/// The chunks of a body's pieces, each with whether the piece is a curve the closed forms do
/// not cover.
fn chunks(body: &Body, other_curved: bool) -> Vec<(Chunk<'_>, bool)> {
    body.items()
        .iter()
        .filter(|p| other_curved || p.flat().is_none())
        .flat_map(|p| {
            let curved = p.flat().is_none();
            (0..START_RANGES).map(move |i| {
                let n = f64::from(START_RANGES);
                (
                    Chunk::new(p, f64::from(i) / n, f64::from(i + 1) / n),
                    curved,
                )
            })
        })
        .collect()
}

/// A pair's midpoints give an upper bound, its boxes a lower one; the pair is queued unless
/// it cannot come within `aim` of the best bound.
fn take<'a>(
    x: Chunk<'a>,
    y: Chunk<'a>,
    aim: f64,
    heap: &mut BinaryHeap<Pending<'a>>,
    best: &mut f64,
    left_out: &mut f64,
) {
    let (_, high) = between(&x.mid, &y.mid);
    *best = best.min(high);
    let low = separated(&x, &y);
    if low + aim >= *best {
        *left_out = left_out.min(low);
    } else {
        heap.push(Pending { low, a: x, b: y });
    }
}

/// The largest coordinate or radius a body's lines and arcs reach.
fn size_of(items: &[Placed]) -> f64 {
    let mut size = 1.0_f64;
    for f in items.iter().filter_map(Placed::flat) {
        match f {
            Flat::Line { a, b } => size = size.max(norm(a)).max(norm(b)),
            Flat::Arc(arc) => size = size.max(norm(arc.c) + arc.r),
        }
    }
    size
}

/// Whether the loop of `body`'s pieces winds round `p`, by a polyline of the pieces (lines as
/// they are, the other pieces cut into `n` chords, `n` doubled until `p` is more than four
/// sags of the chords' middles from the polyline): where that holds the polyline winds round
/// `p` as the pieces do. `None` where `p` is too near the loop to tell.
fn encloses(body: &Body, p: P) -> Option<bool> {
    let mut n = 8_u32;
    loop {
        let mut chain: Vec<P> = Vec::new();
        let mut sag = 0.0_f64;
        for item in body.items() {
            let is_line = matches!(item.shape, Shape::Line { .. });
            let k = if is_line { 1 } else { n };
            let pts: Vec<P> = (0..=k)
                .map(|i| item.point(f64::from(i) / f64::from(k)))
                .collect();
            if !is_line {
                for i in 0..k {
                    let m = item.point((f64::from(i) + 0.5) / f64::from(k));
                    if let (Some(a), Some(b)) = (pts.get(i as usize), pts.get(i as usize + 1)) {
                        sag = sag.max(near_segment(m, *a, *b));
                    }
                }
            }
            chain.extend(pts.into_iter().skip(1));
        }
        let mut near = f64::INFINITY;
        let mut turned = 0.0;
        let mut last = chain.last().copied();
        for q in &chain {
            if let Some(l) = last {
                near = near.min(near_segment(p, l, *q));
                let (u, v) = (sub(l, p), sub(*q, p));
                turned += fmath::atan2(cross(u, v), dot(u, v));
            }
            last = Some(*q);
        }
        if near > 4.0 * sag {
            return Some((turned / TAU).round() != 0.0);
        }
        if n >= 1 << 14 {
            return None;
        }
        n *= 2;
    }
}

/// The certified distance between the boundaries of two placed parts, as [`Gap`], within `aim`:
/// `high - low` is at most `aim` (and the widening of the closed forms, a hundred and twenty
/// eight roundings of the parts' size) where the parts are apart.
///
/// Lines and arcs are measured by closed forms on their doubles, so a clearance along a flank
/// or between concentric arcs is found at once. The other curves (involute flanks, fillets)
/// are measured by a branch and bound over ranges of their parameters on [`Ivl`] enclosures:
/// where two of them stay near their least distance along a stretch (parallel offset curves)
/// the ranges that must be split are as many as the stretch is long over the aim.
///
/// The work is charged to `budget`, a unit for each pair of ranges split.
///
/// # Errors
/// [`TeethRefusal::OutOfRange`] for an `aim` that is not above 0; [`TeethRefusal::Overflow`]
/// where a coordinate is not finite; [`TeethError::Exhausted`] and [`TeethError::Stopped`].
pub fn gap(
    a: &Body,
    b: &Body,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Gap, TeethError> {
    let aim = above(Quantity::Aim, aim, 0.0, f64::MAX)?;
    let spare = a.slack + b.slack + 128.0 * f64::EPSILON * (a.size + b.size);
    let curved = |body: &Body| body.items().iter().any(|p| p.flat().is_none());
    let (ca, cb) = (chunks(a, curved(b)), chunks(b, curved(a)));
    if ca
        .iter()
        .chain(&cb)
        .any(|(c, _)| !c.boxed.iter().all(|i| i.is_finite()))
    {
        return Err(refused(TeethRefusal::Overflow));
    }
    let mut best = f64::INFINITY;
    let mut left_out = f64::INFINITY;
    // Lines and arcs against lines and arcs, by closed forms.
    let slack_on = 64.0 * f64::EPSILON * a.size.max(b.size);
    let (fa, fb): (Vec<Flat>, Vec<Flat>) = (
        a.items().iter().filter_map(Placed::flat).collect(),
        b.items().iter().filter_map(Placed::flat).collect(),
    );
    // An upper bound first, from the ends: then only pairs whose bounding circles come nearer
    // than it are measured; the lower bound of the others is that of their circles.
    let ends = |f: &Flat| -> P {
        match f {
            Flat::Line { a, .. } => *a,
            Flat::Arc(arc) => arc.ends[0],
        }
    };
    for x in &fa {
        for y in &fb {
            best = best.min(norm(sub(ends(x), ends(y))));
        }
    }
    let circles_a: Vec<(P, f64)> = fa.iter().map(Flat::circle).collect();
    let circles_b: Vec<(P, f64)> = fb.iter().map(Flat::circle).collect();
    for (x, (cx, rx)) in fa.iter().zip(&circles_a) {
        for (y, (cy, ry)) in fb.iter().zip(&circles_b) {
            let low = norm(sub(*cx, *cy)) - rx - ry;
            if low >= best {
                left_out = left_out.min(low);
                continue;
            }
            let d = flat_distance(x, y, slack_on);
            if d.is_nan() {
                return Err(refused(TeethRefusal::Overflow));
            }
            best = best.min(d);
            left_out = left_out.min(d);
        }
    }
    // The rest by branch and bound.
    let mut heap: BinaryHeap<Pending<'_>> = BinaryHeap::new();
    for (x, xc) in &ca {
        for (y, yc) in &cb {
            if *xc || *yc {
                let (_, high) = between(&x.mid, &y.mid);
                best = best.min(high);
            }
        }
    }
    for (x, xc) in &ca {
        for (y, yc) in &cb {
            if *xc || *yc {
                take(*x, *y, aim, &mut heap, &mut best, &mut left_out);
            }
        }
    }
    let mut steps = 0_u32;
    while let Some(top) = heap.pop() {
        if top.low + aim >= best {
            left_out = left_out.min(top.low);
            break;
        }
        budget.charge(1)?;
        steps = steps.wrapping_add(1);
        if steps.is_multiple_of(256) {
            stop.check()?;
        }
        let (x, y) = (top.a, top.b);
        if x.size() >= y.size() {
            for h in x.halves() {
                take(h, y, aim, &mut heap, &mut best, &mut left_out);
            }
        } else {
            for h in y.halves() {
                take(x, h, aim, &mut heap, &mut best, &mut left_out);
            }
        }
    }
    let high = best + spare;
    if !high.is_finite() {
        return Err(refused(TeethRefusal::Overflow));
    }
    let low = (left_out.min(best) - spare).max(0.0);
    if low.is_nan() || low <= 0.0 {
        return Ok(Gap::Meeting { within: high });
    }
    // The boundaries are apart (no crossing): one lies wholly in the other's region or not.
    let first = |body: &Body| body.items().first().map(Placed::start);
    let (Some(p), Some(q)) = (first(a), first(b)) else {
        return Err(refused(TeethRefusal::Overflow));
    };
    let (Some(wb), Some(wa)) = (encloses(b, p), encloses(a, q)) else {
        return Ok(Gap::Meeting { within: high });
    };
    let in_b = wb == (b.material() == Material::Inside);
    let in_a = wa == (a.material() == Material::Inside);
    let at = [Point2::new(p[0], p[1]), Point2::new(q[0], q[1])];
    Ok(if in_b || in_a {
        Gap::Overlapping { low, high, at }
    } else {
        Gap::Apart { low, high, at }
    })
}
