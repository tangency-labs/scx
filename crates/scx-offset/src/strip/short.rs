// Written for solidcorex. Apache-2.0.
//! A short wall between a corner of the void and a corner of the material, whose inset is
//! empty (the pin's `offset_executive::short_wall`, solidcraft#37004; row `PF7861`).
//!
//! **The event.** A wall P (a plane or a cylinder) stands between two walls N1 and N2, each a
//! plane or a cylinder, all three ruled along one direction, so the section across it is made
//! of lines and circles. Inset by `d`, each moves into the material by `d` and P' runs from N1'
//! to N2'. Where one of its corners is reentrant (the void's own corner, as of a rectangular
//! pocket) and the other convex (as where the pocket runs into a round hole), the first carries
//! P' on by the wall and the second takes it back. Past one distance the second has overtaken
//! the first: P' has shrunk to nothing, and N1' and N2' meet each other. It is the edge event
//! of the straight skeleton, as a strip's is, with one of the corners reentrant.
//!
//! Offset all the same, P' runs backwards and N2' is cut where P' crosses it, not where N1'
//! does. The floor's outline does not cross itself then, so nothing refuses, and the wall round
//! N2 comes out thinner than asked.
//!
//! **How it is decided**, in the section alone. The two corners are followed from the face's
//! own: two curves moving along their normals cross at one point (two lines) or two (a circle
//! and another curve), told apart by the sign of the turn from one normal to the other, which
//! cannot change while they stay transversal. The wall is out where its corners have changed
//! places along P'; N1' and N2' meet on the branch they meet on at the distance where the three
//! curves pass through one point.
//!
//! **Not decided here:** where the wall beyond a round neighbour comes back out past the
//! pocket's next side ([`Wall::comes_back_out`]), the outline is not made right with this wall
//! left out either. The short wall goes only where that is ruled out at every height: the hole's
//! wall and the next side stay apart, or cross before the corner, by more than they can be off, or
//! the wall between them is gone as well. A wall that cannot be read there keeps the short wall in.
//!
//! **Walls that are not quite parallel.** Rulings that drift apart by the tolerance over the
//! wall's length are still read as one direction, so a section says what the walls are at its own
//! height only: a plane by its whole equation there, a cylinder by the point where its axis
//! crosses it, wherever along the direction their frames stand. How far each can be from that at
//! any other height of the body (its tilt over the body's reach, and rounding) is carried to the
//! corners, where a shallow turn makes it larger ([`shift`]). The wall is out only where its
//! corners have changed places by more than that.
//!
//! **Round walls.** A round wall is read only where it runs the short way round between its
//! corners, told by the side of each corner's ruling its face lies on ([`Section::runs_short`]);
//! one of half a turn or more stays.
//!
//! **Nets.** A wall on a net is not read here, so a short wall beside one stays as it was. Every
//! mix of nets tried is refused: most name the edge that vanishes, some only that two faces
//! cannot be told apart (`FacesUndecided`). Nothing there looks for the short wall itself.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide};
use scx_curve::Curve;
use scx_num::budget::{Stop, Stopped};
use scx_num::fmath::atan2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::neighbour;
use crate::extinct::{Halfspace, plane_of};

/// Steps of the bisection for the distance at which the wall shrinks to nothing: as many as
/// halve an interval of doubles down to its rounding (the pin's `EVENT_STEPS`).
const EVENT_STEPS: usize = 60;

type P2 = [f64; 2];

fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}

fn dot(a: P2, b: P2) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn cross(a: P2, b: P2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

/// A wall's section: a line or a circle, with its normal out of the material.
#[derive(Clone, Copy, Debug)]
enum Section {
    /// The points `x` with `n . x = c`.
    Line { n: P2, c: f64 },
    /// `out` is 1 for a boss (the material inside) and -1 for a hole.
    Circle { at: P2, r: f64, out: f64 },
}

impl Section {
    /// Whether both are the same line or circle within `tol`, the material on the same side, a
    /// line's direction within the sine `slack`.
    fn same(self, other: Self, tol: f64, slack: f64) -> bool {
        match (self, other) {
            (Self::Line { n: a, c: p }, Self::Line { n: b, c: q }) => {
                dot(a, b) > 0.0 && cross(a, b).abs() <= slack && (p - q).abs() <= tol
            }
            (
                Self::Circle { at, r, out },
                Self::Circle {
                    at: at2,
                    r: r2,
                    out: out2,
                },
            ) => {
                let apart = sub(at, at2);
                out * out2 > 0.0 && (r - r2).abs() <= tol && dot(apart, apart).sqrt() <= tol
            }
            _ => false,
        }
    }

    /// The section moved `d` into the material; `None` where a boss has shrunk to its axis.
    fn inset(self, d: f64, tol: f64) -> Option<Self> {
        match self {
            Self::Line { n, c } => Some(Self::Line { n, c: c - d }),
            Self::Circle { at, r, out } => {
                let r = r - out * d;
                (r > tol).then_some(Self::Circle { at, r, out })
            }
        }
    }

    /// Whether the wall between the corners `q`, its material going `into` it from each, is read
    /// here: every line, and a circle where it goes from one to the other in less than half a
    /// turn, by more than the sine `parallel`.
    fn runs_short(self, q: [P2; 2], into: [P2; 2], parallel: f64) -> bool {
        let Self::Circle { at, .. } = self else {
            return true;
        };
        let [a, b] = q.map(|x| sub(x, at));
        let whole = cross(a, b);
        if dot(a, b) <= 0.0 && whole.abs() <= parallel * (dot(a, a) * dot(b, b)).sqrt() {
            return false;
        }
        cross(a, into[0]) * whole > 0.0 && cross(b, into[1]) * whole < 0.0
    }

    /// Whether this circle and `other` stay apart, neither touching from outside nor from inside,
    /// where they are off by `drift` in all. Never said of two lines.
    fn is_clear_of(self, other: Self, drift: f64) -> bool {
        let gap = match (self, other) {
            (Self::Line { .. }, Self::Line { .. }) => return false,
            (Self::Line { n, c }, Self::Circle { at, r, .. })
            | (Self::Circle { at, r, .. }, Self::Line { n, c }) => (c - dot(n, at)).abs() - r,
            (Self::Circle { at, r, .. }, Self::Circle { at: at2, r: r2, .. }) => {
                let between = sub(at2, at);
                let apart = dot(between, between).sqrt();
                (apart - (r + r2)).max((r - r2).abs() - apart)
            }
        };
        gap > drift
    }

    fn normal(self, x: P2) -> P2 {
        match self {
            Self::Line { n, .. } => n,
            Self::Circle { at, r, out } => sub(x, at).map(|v| v * out / r),
        }
    }

    /// The points where it meets `other`, one of each turn from its normal to `other`'s (the
    /// same one twice for two lines); `None` where they do not cross.
    fn crossings(self, other: Self) -> Option<[P2; 2]> {
        match (self, other) {
            (Self::Line { n: a, c: p }, Self::Line { n: b, c: q }) => {
                let det = cross(a, b);
                let x = [(p * b[1] - q * a[1]) / det, (a[0] * q - b[0] * p) / det];
                Some([x, x])
            }
            (Self::Line { n, c }, Self::Circle { at, r, .. })
            | (Self::Circle { at, r, .. }, Self::Line { n, c }) => {
                on_circle(at, r, n, c - dot(n, at))
            }
            (Self::Circle { at, r, .. }, Self::Circle { at: at2, r: r2, .. }) => {
                let between = sub(at2, at);
                let apart = dot(between, between).sqrt();
                let n = between.map(|v| v / apart);
                on_circle(at, r, n, 0.5 * (apart + (r - r2) * (r + r2) / apart))
            }
        }
    }

    /// The point where it meets `other` with the turn from its normal to `other`'s of the sign
    /// of `turn`; `None` where there is none.
    fn meet(self, other: Self, turn: f64) -> Option<P2> {
        self.crossings(other)?.into_iter().find(|&x| {
            let sine = cross(self.normal(x), other.normal(x));
            x[0].is_finite() && x[1].is_finite() && sine * turn > 0.0
        })
    }
}

/// How far the corner `x` of `a` and `b` moves at most where they are off by `drift` in all;
/// `None` where they cross too shallowly for the bound.
///
/// Newton's map with the normals at `x`, whose inverse is at most `sqrt(2) / sine` long, takes
/// the disc of radius `4 drift / sine` about `x` into itself while the normals turn by `sine / 2`
/// at most in it: `sqrt(2) (1 / 4 + 1 / 4) < 1`. The one corner in the disc keeps its turn.
fn shift(a: Section, b: Section, x: P2, drift: f64) -> Option<f64> {
    let sine = cross(a.normal(x), b.normal(x)).abs();
    let far = 4.0 * drift / sine;
    let bend = |s: Section| match s {
        Section::Line { .. } => Some(0.0),
        Section::Circle { r, .. } => (r > far).then(|| far / (r - far)),
    };
    (bend(a)? + bend(b)? <= 0.5 * sine).then_some(far)
}

/// The two points of the circle at the height `h` along the unit direction `n` from its centre.
fn on_circle(at: P2, r: f64, n: P2, h: f64) -> Option<[P2; 2]> {
    let square = (r - h) * (r + h);
    if square.is_nan() || square <= 0.0 {
        return None;
    }
    let half = square.sqrt();
    let foot = [at[0] + h * n[0], at[1] + h * n[1]];
    Some([half, -half].map(|s| [foot[0] - s * n[1], foot[1] + s * n[0]]))
}

/// Why a wall is none between a reentrant and a convex corner.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum NoWall {
    /// Its corners are both reentrant or both convex.
    Alike,
    /// A corner cannot be read.
    Unread,
}

/// The wall's section between its two corners.
#[derive(Debug)]
struct Wall {
    p: Section,
    beside: [Section; 2],
    /// The turns from the wall's normal to each neighbour's at their corner.
    turns: [f64; 2],
    /// Whether the first corner is the reentrant one (else the second is).
    first_reentrant: bool,
    /// The middle of the wall, and the direction there from the first corner to the second.
    middle: P2,
    along: P2,
}

impl Wall {
    /// Reads the wall between the corners `q`; an error where they are not one reentrant and one
    /// convex, or one of them is no crossing beyond the sine `parallel`. The wall runs between
    /// them the short way ([`Section::runs_short`]).
    fn new(p: Section, beside: [Section; 2], q: [P2; 2], parallel: f64) -> Result<Self, NoWall> {
        let chord = sub(q[1], q[0]);
        let length = dot(chord, chord).sqrt();
        let half = [0.5 * (q[0][0] + q[1][0]), 0.5 * (q[0][1] + q[1][1])];
        let middle = match p {
            Section::Line { .. } => half,
            Section::Circle { at, r, .. } => {
                let m = sub(half, at);
                let far = dot(m, m).sqrt();
                [at[0] + m[0] * r / far, at[1] + m[1] * r / far]
            }
        };
        let along = chord.map(|v| v / length);
        if !middle.iter().chain(&along).all(|v| v.is_finite()) {
            return Err(NoWall::Unread);
        }
        // each corner's turn, and whether it is reentrant; `inward` is into the wall from it
        let corner = |x: P2, side: Section, inward: f64| {
            let (np, ns) = (p.normal(x), side.normal(x));
            let turn = cross(np, ns);
            if turn.is_nan() || turn.abs() <= parallel {
                return None;
            }
            let t = [-np[1], np[0]];
            let sense = if dot(t, along) * inward > 0.0 {
                1.0
            } else {
                -1.0
            };
            Some((turn, dot(ns, t) * sense > 0.0))
        };
        let (first, first_reentrant) = corner(q[0], beside[0], 1.0).ok_or(NoWall::Unread)?;
        let (second, second_reentrant) = corner(q[1], beside[1], -1.0).ok_or(NoWall::Unread)?;
        if first_reentrant == second_reentrant {
            return Err(NoWall::Alike);
        }
        Ok(Self {
            p,
            beside,
            turns: [first, second],
            first_reentrant,
            middle,
            along,
        })
    }

    /// How far the second corner stands past the first along the wall inset by `d`, negative
    /// where they have changed places, and the two corners.
    fn length(&self, d: f64, tol: f64) -> Option<(f64, [P2; 2])> {
        let p = self.p.inset(d, tol)?;
        let a = p.meet(self.beside[0].inset(d, tol)?, self.turns[0])?;
        let b = p.meet(self.beside[1].inset(d, tol)?, self.turns[1])?;
        let length = match p {
            Section::Line { .. } => dot(sub(b, a), self.along),
            Section::Circle { at, r, .. } => {
                // angles from the middle of the wall, which stays on its ray
                let m = sub(self.middle, at);
                let sense = cross(m, self.along).signum();
                // within a quarter turn of it, so that no corner is taken for one gone round
                let angle = |x: P2| {
                    let y = sub(x, at);
                    let ahead = dot(m, y);
                    (ahead > 0.0).then(|| sense * atan2(cross(m, y), ahead))
                };
                (angle(b)? - angle(a)?) * r
            }
        };
        length.is_finite().then_some((length, [a, b]))
    }

    /// How far the length and the corners `q` of [`Wall::length`] at the inset `d` can be off
    /// where the wall and its neighbours are off by `drift`; `None` where a corner is lost.
    fn doubt(&self, d: f64, tol: f64, q: [P2; 2], drift: Drift) -> Option<f64> {
        let p = self.p.inset(d, tol)?;
        let [a, b] = self.beside;
        let first = shift(p, a.inset(d, tol)?, q[0], drift.wall + drift.beside[0])?;
        let second = shift(p, b.inset(d, tol)?, q[1], drift.wall + drift.beside[1])?;
        // twice: along a circle its centre moves too, and an arc is longer than its chord
        Some(2.0 * (first + second))
    }

    /// Whether, some of the wall left at the inset `d`, its neighbours' insets may cross again past
    /// its reentrant corner: a hole whose wall comes back out beyond the pocket's next side. False
    /// only where one of three is certain for every section off by `drift`: the two stay apart,
    /// nothing is left of the wall, or, along a straight next side, one of their crossings comes
    /// before the corner. Round a circular one what lies behind the corner may lie ahead of it too,
    /// more than half a turn on, and how far that side goes on is not read: it may come back out.
    fn comes_back_out(&self, d: f64, tol: f64, drift: Drift) -> bool {
        let read = || {
            let [a, b] = [self.beside[0].inset(d, tol)?, self.beside[1].inset(d, tol)?];
            let (next, hole) = if self.first_reentrant { (a, b) } else { (b, a) };
            let off = drift.beside[0] + drift.beside[1];
            if next.is_clear_of(hole, tol + off) {
                return Some(false);
            }
            let p = self.p.inset(d, tol)?;
            let (length, q) = self.length(d, tol)?;
            let doubt = tol + self.doubt(d, tol, q, drift)?;
            if length < -doubt {
                return Some(false);
            }
            if matches!(next, Section::Circle { .. }) {
                return Some(true);
            }
            let corner = if self.first_reentrant { q[0] } else { q[1] };
            // along the next side away from the corner: into the void side of this wall
            let (np, ns) = (p.normal(corner), next.normal(corner));
            let t = [-ns[1], ns[0]];
            let away = if dot(np, t) > 0.0 { 1.0 } else { -1.0 };
            let before = |m: P2| {
                shift(next, hole, m, off)
                    .is_some_and(|off| dot(sub(m, corner), t) * away < -(doubt + off))
            };
            Some(!next.crossings(hole)?.into_iter().any(before))
        };
        read().unwrap_or(true)
    }

    /// Whether nothing of the wall is left at the inset `d` and its neighbours meet there,
    /// each of the three off by `drift` at most.
    fn closes(&self, d: f64, tol: f64, parallel: f64, drift: Drift) -> bool {
        let read = || {
            let (open, q) = self.length(0.0, tol)?;
            let (shut, q1) = self.length(d, tol)?;
            if open <= tol + self.doubt(0.0, tol, q, drift)?
                || shut >= -(tol + self.doubt(d, tol, q1, drift)?)
            {
                return None;
            }
            let (mut lo, mut hi) = (0.0, d);
            for _ in 0..EVENT_STEPS {
                let mid = 0.5 * (lo + hi);
                if self.length(mid, tol)?.0 > 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let (_, [x, _]) = self.length(hi, tol)?;
            let at = |d| Some((self.beside[0].inset(d, tol)?, self.beside[1].inset(d, tol)?));
            let ((a, b), (a1, b1)) = (at(hi)?, at(d)?);
            let turn = cross(a.normal(x), b.normal(x));
            let m = a1.meet(b1, turn)?;
            let sine = cross(a1.normal(m), b1.normal(m));
            let off = drift.beside[0] + drift.beside[1];
            shift(a, b, x, off)?;
            shift(a1, b1, m, off)?;
            Some(turn.abs() > parallel && sine.abs() > parallel)
        };
        read().unwrap_or(false)
    }
}

/// How far a wall and its two neighbours can be, at any height of the body, from the sections
/// read for them.
#[derive(Clone, Copy, Debug, Default)]
struct Drift {
    wall: f64,
    beside: [f64; 2],
}

/// The straight line of edge `e`: its first point, its unit direction and its length.
fn ruling(body: &Brep, e: EdgeId) -> Option<(Point3, Vec3, f64)> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve {
        curve: Curve::Line(_),
        ..
    } = edge.shape()
    else {
        return None;
    };
    let (from, to) = (edge.start().point(), edge.end().point());
    let along = to - from;
    let length = along.length();
    (length > 0.0 && length.is_finite()).then(|| (from, along * (1.0 / length), length))
}

/// The section's plane: a point of it, its two axes and the direction the walls are ruled along.
#[derive(Clone, Copy)]
struct Across {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    along: Vec3,
    /// The sine within which a wall is ruled along `along`.
    slack: f64,
}

impl Across {
    fn flat(&self, q: Point3) -> P2 {
        self.turned(q - self.origin)
    }

    fn turned(&self, v: Vec3) -> P2 {
        [v.dot(self.x), v.dot(self.y)]
    }

    /// Where `plane` crosses the section; `None` where it is not ruled along the direction.
    fn line(&self, plane: Halfspace) -> Option<Section> {
        if plane.outward.dot(self.along).abs() > self.slack {
            return None;
        }
        // the plane's whole equation at the section's origin: its frame may stand anywhere
        // along the direction, where the least tilt puts it well to one side
        let n = self.turned(plane.outward);
        let long = dot(n, n).sqrt();
        Some(Section::Line {
            n: n.map(|v| v / long),
            c: plane.outward.dot(plane.origin - self.origin) / long,
        })
    }

    /// Where the axis through `at` along the unit vector `axis` crosses the section; `None`
    /// where it is not along the direction.
    fn axis(&self, at: Point3, axis: Vec3) -> Option<P2> {
        if axis.cross(self.along).length() > self.slack {
            return None;
        }
        let up = (at - self.origin).dot(self.along) / axis.dot(self.along);
        Some(self.flat(at - axis * up))
    }

    /// The section of face `f`; `None` where it is no plane or cylinder ruled along the
    /// direction, or not on the body's outside.
    fn section(&self, body: &Brep, f: FaceId) -> Option<Section> {
        if let Some(plane) = plane_of(body, f) {
            return self.line(plane);
        }
        let face = body.face(f)?;
        let Surface::Cylinder(c) = face.surface() else {
            return None;
        };
        let at = self.axis(c.frame().origin(), c.frame().z().as_vec())?;
        let uv = face.uv_box()?.mid();
        let normal = scx_bodyq::outward_normal(body, f, uv).ok()??;
        // radially from the axis at the point's own height
        let from = face.surface().point(uv) - c.frame().origin();
        Some(Section::Circle {
            at,
            r: c.radius().mm(),
            out: normal.dot(from).signum(),
        })
    }

    /// The direction in the section from the ruling `e`, seen at `x`, into the material of face
    /// `f` of section `wall`; `None` where the face does not use the edge once (its own seam).
    fn inward(&self, body: &Brep, (f, wall): (FaceId, Section), e: EdgeId, x: P2) -> Option<P2> {
        let face = body.face(f)?;
        let mut uses = face.uses().filter(|u| u.edge().id() == e);
        let (used, None) = (uses.next()?, uses.next()) else {
            return None;
        };
        let (_, along, _) = ruling(body, e)?;
        let heading = along.dot(self.along).signum() * used.sense().sign();
        // a loop keeps its face on its left, seen from the front
        let front = if face.shell(FaceSide::Back).region().is_solid() {
            heading
        } else {
            -heading
        };
        let n = wall.normal(x);
        Some([n[1] * front, -n[0] * front])
    }

    /// How far face `f`, inset by up to `d`, can be from its section at any height up to `reach`
    /// from it. A plane's line and a cylinder's axis move by the tilt for each unit of height; a
    /// tilted cylinder's section is an ellipse, longer than its circle by less than the tilt's
    /// part of the radius; the inset along the tilted normal is short by less than the tilt's
    /// part of `d`. Twice the sum, and the rounding of the coordinates it was read from.
    fn drift(&self, body: &Brep, f: FaceId, reach: f64, d: f64) -> Option<f64> {
        let size = |q: Point3| q.x.abs() + q.y.abs() + q.z.abs();
        let (tilt, r, from) = if let Some(plane) = plane_of(body, f) {
            (plane.outward.dot(self.along).abs(), 0.0, plane.origin)
        } else {
            let Surface::Cylinder(c) = body.face(f)?.surface() else {
                return None;
            };
            let tilt = c.frame().z().as_vec().cross(self.along).length();
            (tilt, c.radius().mm(), c.frame().origin())
        };
        Some(
            2.0 * (tilt + 16.0 * f64::EPSILON) * (reach + r + d)
                + 16.0 * f64::EPSILON * (size(from) + size(self.origin)),
        )
    }

    /// The largest height of the body from the section, either way: the inset lies in the body.
    fn reach(&self, body: &Brep) -> Option<f64> {
        let heights = body.bounding_box()?.corners();
        let height = |q: Point3| (q - self.origin).dot(self.along).abs();
        Some(heights.map(height).into_iter().fold(0.0, f64::max))
    }
}

/// Whether the inset by `d` of wall `p` is empty between the neighbours across its opposite
/// edges `e1` and `e2` (module docs), `parallel` the sine of the tangency tolerance.
pub(super) fn closes(
    body: &Brep,
    p: FaceId,
    [e1, e2]: [EdgeId; 2],
    d: f64,
    tol: f64,
    parallel: f64,
) -> bool {
    let read = || {
        let (f1, f2) = (neighbour(body, p, e1)?, neighbour(body, p, e2)?);
        let ((q1, v, l1), (q2, v2, l2)) = (ruling(body, e1)?, ruling(body, e2)?);
        // over the wall's own length the rulings drift apart by the tolerance at most
        let slack = (tol / l1.max(l2)).min(parallel);
        if !slack.is_finite() || v.cross(v2).length() > slack {
            return None;
        }
        let apart = q2 - q1;
        let x = apart - v * apart.dot(v);
        let wide = x.length();
        if !(wide > 0.0 && wide.is_finite()) {
            return None;
        }
        let x = x * (1.0 / wide);
        let across = Across {
            origin: q1,
            x,
            y: v.cross(x),
            along: v,
            slack,
        };
        let of = |f| across.section(body, f);
        let (wall, n1, n2) = (of(p)?, of(f1)?, of(f2)?);
        let q = [[0.0; 2], across.flat(q2)];
        let of = |e, x| across.inward(body, (p, wall), e, x);
        if !wall.runs_short(q, [of(e1, q[0])?, of(e2, q[1])?], parallel) {
            return None;
        }
        let read = Wall::new(wall, [n1, n2], q, parallel).ok()?;
        if !read.closes(d, tol, parallel, Drift::default()) {
            return None;
        }
        // perf: the body's box only for a wall that is out in the section
        let reach = across.reach(body)?;
        let off = |f| across.drift(body, f, reach, d);
        let drift = Drift {
            wall: off(p)?,
            beside: [off(f1)?, off(f2)?],
        };
        if !read.closes(d, tol, parallel, drift) {
            return None;
        }
        // the walls beyond a round neighbour: does one of them come back out past the pocket's
        // other end?
        let out = [(e1, f1, n1), (e2, f2, n2)]
            .into_iter()
            .filter(|(_, _, n)| matches!(n, Section::Circle { .. }))
            .any(|(e, f, hole)| {
                other_ends(body, (f, hole), e, &across, tol).is_none_or(|ends| {
                    ends.iter().any(|b| {
                        comes_back_out(body, b, (f, hole), &across, (d, tol, parallel, reach))
                            .unwrap_or(true)
                    })
                })
            });
        Some(!out)
    };
    read().unwrap_or(false)
}

/// Whether the wall across `beyond` from the round wall `hole` leaves it to come back out past
/// the wall's other neighbour ([`Wall::comes_back_out`]), or may; `None` where one of them is not
/// read.
fn comes_back_out(
    body: &Brep,
    beyond: &Beyond,
    (hole_face, hole): (FaceId, Section),
    across: &Across,
    (d, tol, parallel, reach): (f64, f64, f64, f64),
) -> Option<bool> {
    let short = across.section(body, beyond.face)?;
    // a piece of a wall in several faces is the first one's within the tolerance besides
    let off = |f, piece| {
        let own = across.drift(body, f, reach, d)?;
        if piece == f {
            return Some(own);
        }
        Some(own.max(across.drift(body, piece, reach, d)?) + tol)
    };
    let start = across.flat(beyond.at);
    let into = across.inward(body, (beyond.face, short), beyond.edge, start)?;
    for end in other_ends(body, (beyond.face, short), beyond.edge, across, tol)? {
        let side = across.section(body, end.face)?;
        let corners = [start, across.flat(end.at)];
        let back = across.inward(body, (end.piece, short), end.edge, corners[1])?;
        if !short.runs_short(corners, [into, back], parallel) {
            return None;
        }
        let wall = match Wall::new(short, [hole, side], corners, parallel) {
            Ok(wall) => wall,
            Err(NoWall::Alike) => continue,
            Err(NoWall::Unread) => return None,
        };
        let drift = Drift {
            wall: off(beyond.face, end.piece)?,
            beside: [off(hole_face, beyond.piece)?, off(end.face, end.face)?],
        };
        if wall.comes_back_out(d, tol, drift) {
            return Some(true);
        }
    }
    Some(false)
}

/// The round holes of `body` whose walls, grown by `d`, may come back out past the side after the
/// one they run into (module docs), each named by one of its faces: no edge of the body leads to
/// that second piece of the wall, so no offset face by face makes it (`crate::skins`).
///
/// # Errors
///
/// [`Stopped`] where `stop` is set, asked at every face.
pub(crate) fn holes_that_come_back_out(
    body: &Brep,
    d: f64,
    tol: f64,
    stop: &Stop,
) -> Result<Vec<FaceId>, Stopped> {
    let parallel = scx_num::fmath::sin(super::TANGENT_ANGLE);
    let comes = |f: FaceId| {
        let face = body.face(f)?;
        let Surface::Cylinder(c) = face.surface() else {
            return None;
        };
        // its ends along the axis: a whole hole has only its seam
        let e = face.uses().map(|u| u.edge().id()).find(|&e| {
            ruling(body, e)
                .is_some_and(|(_, v, _)| v.cross(c.frame().z().as_vec()).length() <= parallel)
                && neighbour(body, f, e).is_some()
        })?;
        let (origin, along, length) = ruling(body, e)?;
        let x = c.frame().x().as_vec();
        let x = x - along * x.dot(along);
        let x = x * (1.0 / x.length());
        let across = Across {
            origin,
            x,
            y: along.cross(x),
            along,
            slack: (tol / length).min(parallel),
        };
        let hole = across.section(body, f)?;
        let Section::Circle { out, .. } = hole else {
            return None;
        };
        if out > 0.0 {
            return None;
        }
        let reach = across.reach(body)?;
        let ends = round_wall(body, f, hole, &across, tol)?;
        Some(ends.iter().any(|b| {
            comes_back_out(body, b, (f, hole), &across, (d, tol, parallel, reach)) == Some(true)
        }))
    };
    let mut out = Vec::new();
    for f in body.faces() {
        stop.check()?;
        if comes(f.id()) == Some(true) {
            out.push(f.id());
        }
    }
    Ok(out)
}

/// An end of a wall: an edge along the section's direction, a point of it, the face of the wall
/// it bounds and the face across it.
struct Beyond {
    edge: EdgeId,
    at: Point3,
    piece: FaceId,
    face: FaceId,
}

/// The ends of the whole wall of face `f` ([`round_wall`]) but the edge `e`; `None` where there is
/// none, so that the wall ends in some way not read here.
fn other_ends(
    body: &Brep,
    (f, wall): (FaceId, Section),
    e: EdgeId,
    across: &Across,
    tol: f64,
) -> Option<Vec<Beyond>> {
    let mut ends = round_wall(body, f, wall, across, tol)?;
    ends.retain(|b| b.edge != e);
    (!ends.is_empty()).then_some(ends)
}

/// The edges along the direction round the whole wall that face `f`, of section `wall`, is part
/// of. One wall can be several faces: a round hole is cut in two along its seam where the seam
/// is on the part of it that is left. `None` where the face across one of them is not to be told.
fn round_wall(
    body: &Brep,
    f: FaceId,
    wall: Section,
    across: &Across,
    tol: f64,
) -> Option<Vec<Beyond>> {
    let mut faces = vec![f];
    let mut out: Vec<Beyond> = Vec::new();
    let mut next = 0;
    while let Some(&piece) = faces.get(next) {
        next += 1;
        for u in body.face(piece)?.uses() {
            let edge = u.edge().id();
            let Some((at, along, _)) = ruling(body, edge) else {
                continue;
            };
            if along.cross(across.along).length() > across.slack {
                continue;
            }
            // the face's own seam
            if u.edge().fins().all(|n| n.face == piece) && u.edge().fins().len() == 2 {
                continue;
            }
            let face = neighbour(body, piece, edge)?;
            if faces.contains(&face) {
                continue;
            }
            let same = |s: Section| s.same(wall, tol, across.slack);
            if across.section(body, face).is_some_and(same) {
                faces.push(face);
            } else {
                out.push(Beyond {
                    edge,
                    at,
                    piece,
                    face,
                });
            }
        }
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::fmath::{acos, asin, atan2, cos, sin};

    use scx_num::vector3d::{Point3, Vec3};

    use super::{Across, Drift, NoWall, P2, Section, Wall, dot, shift};
    use crate::extinct::Halfspace;

    const TOL: f64 = 1e-5;
    const STILL: Drift = Drift {
        wall: 0.0,
        beside: [0.0; 2],
    };

    fn hole(at: P2, r: f64) -> Section {
        Section::Circle { at, r, out: -1.0 }
    }

    fn line(n: P2, c: f64) -> Section {
        Section::Line { n, c }
    }

    /// The pocket's side x = 7.1 from its corner at y = 0 to the hole of radius 8 about
    /// (-0.3, 3.7). Inset by `d` its ends are at y = -d and 3.7 - sqrt((8 + d)^2 - (7.4 - d)^2),
    /// so it is empty from the `d` with d^2 - 23.4 d + 4.45 = 0.
    #[test]
    fn a_pockets_short_side_beside_a_hole_closes_at_its_distance() {
        let side = line([1.0, 0.0], 7.1);
        let bottom = line([0.0, 1.0], 0.0);
        let end = 3.7 - (64.0_f64 - 7.4 * 7.4).sqrt();
        let round = hole([-0.3, 3.7], 8.0);
        let at = 11.7 - (11.7_f64 * 11.7 - 4.45).sqrt();
        for wall in [
            Wall::new(side, [bottom, round], [[7.1, 0.0], [7.1, end]], 1e-3),
            Wall::new(side, [round, bottom], [[7.1, end], [7.1, 0.0]], 1e-3),
        ] {
            let wall = wall.unwrap();
            for (d, closed) in [(at - 1e-3, false), (at + 1e-3, true), (3.6, true)] {
                assert_eq!(wall.closes(d, TOL, 1e-3, STILL), closed, "{d}");
            }
        }
    }

    /// A hole of radius 6.4 about (-3.28, 6.3256) across the side x = 0 of a pocket whose
    /// bottom is y = 0, 0.0744 below it. Inset 4.6 its wall, 11 round, meets the side's at
    /// y = 6.3256 - sqrt(121 - 1.32^2) = -4.5949, above the corner at -4.6, and passes the
    /// bottom's at x = -3.28 - 1.277 and -3.28 + 1.277, both past the corner at -4.6. Inset 1 it
    /// passes the bottom's at x = -3.28 - 1.049 and -3.28 + 1.049, both before the corner at -1.
    #[test]
    fn a_hole_that_comes_back_out_past_the_corner_is_seen() {
        let side = line([1.0, 0.0], 0.0);
        let bottom = line([0.0, 1.0], 0.0);
        let round = hole([-3.28, 6.3256], 6.4);
        let end = [0.0, 6.3256 - (6.4_f64 * 6.4 - 3.28 * 3.28).sqrt()];
        for wall in [
            Wall::new(side, [bottom, round], [[0.0; 2], end], 1e-3),
            Wall::new(side, [round, bottom], [end, [0.0; 2]], 1e-3),
        ] {
            let wall = wall.unwrap();
            assert!(wall.comes_back_out(4.6, 1e-6, STILL));
            assert!(!wall.comes_back_out(1.0, 1e-6, STILL));
            assert!(!wall.closes(4.6, 1e-6, 1e-3, STILL));
            assert!(wall.closes(3.0, 1e-6, 1e-3, STILL));
        }
    }

    /// The short piece of a round wall of radius 5 about the origin, from the line y = 0 to a
    /// hole of radius 3 that meets it 0.1 rad further on at a turn of 0.4 rad. Inset by `d`,
    /// with R = 5 + d and r = 3 + d, its ends are at the angles -asin(d / R) and, by the
    /// triangle of the two centres, a - acos((D^2 + R^2 - r^2) / (2 D R)).
    #[test]
    fn a_short_round_wall_closes_too() {
        let end = [5.0 * cos(0.1), 5.0 * sin(0.1)];
        let at = [end[0] + 3.0 * cos(0.5), end[1] + 3.0 * sin(0.5)];
        let sides = [line([0.0, 1.0], 0.0), hole(at, 3.0)];
        let wall = Wall::new(hole([0.0; 2], 5.0), sides, [[5.0, 0.0], end], 1e-3).unwrap();
        let apart = dot(at, at).sqrt();
        for d in [0.0_f64, 0.1, 0.5, 2.0] {
            let (big, small) = (5.0 + d, 3.0 + d);
            let across = (apart * apart + big * big - small * small) / (2.0 * apart * big);
            let want = big * (atan2(at[1], at[0]) - acos(across) + asin(d / big));
            let (length, _) = wall.length(d, 1e-6).unwrap();
            assert!((length - want).abs() < 1e-9, "{d}: {length} not {want}");
            assert_eq!(wall.closes(d, 1e-6, 1e-3, STILL), want < 0.0, "{d}");
        }
    }

    /// Two convex corners are a strip of the neighbours' wedge, two reentrant ones the end of a
    /// slot, which grows: neither is this event.
    #[test]
    fn a_wall_between_two_corners_of_one_kind_is_left_alone() {
        let p = line([0.0, 1.0], 0.0);
        for s in [1.0, -1.0] {
            let sides = [line([-s, 0.0], s), line([s, 0.0], s)];
            let wall = Wall::new(p, sides, [[-1.0, 0.0], [1.0, 0.0]], 1e-3);
            assert_eq!(wall.unwrap_err(), NoWall::Alike);
        }
    }

    /// The pocket of the first test, 12 high, its bottom tilted: y + 1e-7 z = 0. Written from a
    /// point of that plane 5e6 down it is the same plane, though the point stands at y = 0.5.
    /// The wall closes where the first test's does, read from either end.
    #[test]
    fn a_tilted_plane_is_read_where_the_section_is() {
        let end = 3.7 - (64.0_f64 - 7.4 * 7.4).sqrt();
        let at = 11.7 - (11.7_f64 * 11.7 - 4.45).sqrt();
        let round = [-0.3, 3.7];
        let tilted = Vec3::new(0.0, 1.0, 1e-7);
        let bottom = |origin| Halfspace {
            origin,
            outward: tilted * (1.0 / tilted.length()),
        };
        let up = Vec3::new(0.0, 0.0, 1.0);
        for origin in [Point3::new(7.1, 0.0, 0.0), Point3::new(7.1, 0.5, -5e6)] {
            for (first, last, y) in [
                ([7.1, 0.0], [7.1, end], 1.0),
                ([7.1, end], [7.1, 0.0], -1.0),
            ] {
                let across = Across {
                    origin: Point3::new(first[0], first[1], 0.0),
                    x: Vec3::new(0.0, y, 0.0),
                    y: up.cross(Vec3::new(0.0, y, 0.0)),
                    along: up,
                    slack: TOL / 12.0,
                };
                let flat = |q: P2| across.flat(Point3::new(q[0], q[1], 0.0));
                let side = across
                    .line(Halfspace {
                        origin: Point3::new(7.1, 20.0, 3.0),
                        outward: Vec3::new(1.0, 0.0, 0.0),
                    })
                    .unwrap();
                // the hole's axis, by a point of it far along
                let axis = across
                    .axis(Point3::new(round[0], round[1], 4e6), up)
                    .unwrap();
                let mut walls = [across.line(bottom(origin)).unwrap(), hole(axis, 8.0)];
                // 12 high and 3.6 of inset: 2e-7 for each unit
                let mut beside = [2e-7 * 15.6, 0.0];
                if y < 0.0 {
                    walls.reverse();
                    beside.reverse();
                }
                let q = [flat(first), flat(last)];
                let wall = Wall::new(side, walls, q, 1e-3).unwrap();
                let drift = Drift { wall: 0.0, beside };
                for (d, closed) in [
                    (0.1, false),
                    (at - 1e-3, false),
                    (at + 1e-3, true),
                    (3.6, true),
                ] {
                    let got = wall.closes(d, TOL, 1e-3, drift);
                    assert_eq!(got, closed, "{origin:?} from {first:?}, {d}");
                }
            }
        }
    }

    /// An axis tilted by 1e-7 along x is met at the section's own height, whichever of its
    /// points it is given by.
    #[test]
    fn a_tilted_axis_is_met_at_the_section() {
        let across = Across {
            origin: Point3::new(1.0, 2.0, 3.0),
            x: Vec3::new(1.0, 0.0, 0.0),
            y: Vec3::new(0.0, 1.0, 0.0),
            along: Vec3::new(0.0, 0.0, 1.0),
            slack: 1e-6,
        };
        let axis = Vec3::new(1e-7, 0.0, 1.0);
        for h in [0.0, 7.0, -5e6] {
            let at = Point3::new(5.0, 6.0, 3.0) + axis * h;
            let got = across.axis(at, axis * (1.0 / axis.length())).unwrap();
            assert!(
                (got[0] - 4.0).abs() < 1e-8 && (got[1] - 4.0).abs() < 1e-8,
                "{got:?}"
            );
        }
    }

    /// Two lines that cross at the sine 0.01, one moved by 1e-5: the corner moves by
    /// 1e-5 / 0.01, a hundred times as far, and the bound holds it. The first test's wall, just
    /// past its closing, is not out where its bottom may be off by more than it has passed.
    #[test]
    fn a_shallow_corner_carries_the_drift_further() {
        let slant = [0.01, (1.0_f64 - 1e-4).sqrt()];
        let (a, b) = (line([0.0, 1.0], 0.0), line(slant, 0.0));
        let moved = a.meet(line(slant, 1e-5), -1.0).unwrap();
        let bound = shift(a, b, [0.0; 2], 1e-5).unwrap();
        assert!(
            moved[0].abs() > 0.9e-3 && moved[0].abs() < bound,
            "{moved:?}, {bound}"
        );
        // a circle that turns by more than the corner does within the bound says nothing
        assert!(
            shift(
                line([0.0, 1.0], 0.0),
                hole([0.01, 1.0], 1.0),
                [0.0; 2],
                1e-4
            )
            .is_none()
        );

        let end = 3.7 - (64.0_f64 - 7.4 * 7.4).sqrt();
        let sides = [line([0.0, 1.0], 0.0), hole([-0.3, 3.7], 8.0)];
        let wall = Wall::new(line([1.0, 0.0], 7.1), sides, [[7.1, 0.0], [7.1, end]], 1e-3);
        let wall = wall.unwrap();
        let at = 11.7 - (11.7_f64 * 11.7 - 4.45).sqrt() + 1e-3;
        for (off, closed) in [(1e-6, true), (1e-2, false)] {
            let drift = Drift {
                wall: 0.0,
                beside: [off, 0.0],
            };
            assert_eq!(wall.closes(at, TOL, 1e-3, drift), closed, "{off}");
        }
    }

    /// The pocket and the hole of the test before last, the hole's centre at y = 6.400002: inset
    /// 4.6 the hole's wall, 11 round, misses the bottom's at -4.6 by 2e-6. Raised by 4e-6, as a
    /// tilt of 4e-7 does 10 along, the bottom crosses it at x = -3.28 -+ 0.0066, past the corner
    /// at -4.6. So a bottom that may be off by that much keeps the short wall in.
    #[test]
    fn a_hole_that_misses_the_next_side_by_less_than_the_drift_may_come_back_out() {
        let (y, side) = (6.400_002, line([1.0, 0.0], 0.0));
        let round = hole([-3.28, y], 6.4);
        let end = [0.0, y - (6.4_f64 * 6.4 - 3.28 * 3.28).sqrt()];
        let wall = |raised: f64| {
            let bottom = line([0.0, 1.0], raised);
            Wall::new(side, [bottom, round], [[0.0, raised], end], 1e-3).unwrap()
        };
        let off = |o: f64| Drift {
            wall: 0.0,
            beside: [o, 0.0],
        };
        assert!(!wall(0.0).comes_back_out(4.6, 1e-7, STILL));
        assert!(!wall(0.0).comes_back_out(4.6, 1e-7, off(1e-6)));
        assert!(wall(0.0).comes_back_out(4.6, 1e-7, off(4e-6)));
        assert!(wall(4e-6).comes_back_out(4.6, 1e-7, STILL));
        let (_, [corner, _]) = wall(4e-6).length(4.6, 1e-7).unwrap();
        let (a, b) = (line([0.0, 1.0], 4e-6 - 4.6), hole([-3.28, y], 11.0));
        for x in a.crossings(b).unwrap() {
            assert!(
                (x[0] + 3.28).abs() < 0.0067 && x[0] > corner[0] + 1.0,
                "{x:?}"
            );
        }
    }

    /// The side x = 0 between a round next side of radius 5 about (4, 3), which starts at (0, 0) and
    /// goes on counterclockwise to 138 degrees, and a hole of radius 6.4 about (-3.28, y). Inset 4.6
    /// they are 9.6 and 11 round. With y = 21 they cross at 91 and 133 degrees, on the way of the next
    /// side, which starts at -153.6: both lie behind the corner along its tangent. With y = 23 the
    /// centres are 21.3 apart, more than 20.6, and the two never meet.
    #[test]
    fn a_hole_that_comes_back_out_round_a_long_arc_is_seen() {
        let side = line([1.0, 0.0], 0.0);
        let next = hole([4.0, 3.0], 5.0);
        for (y, back) in [(21.0, true), (23.0, false)] {
            let round = hole([-3.28, y], 6.4);
            let end = [0.0, y - (6.4_f64 * 6.4 - 3.28 * 3.28).sqrt()];
            for wall in [
                Wall::new(side, [next, round], [[0.0; 2], end], 1e-3),
                Wall::new(side, [round, next], [end, [0.0; 2]], 1e-3),
            ] {
                let wall = wall.unwrap();
                assert!(wall.length(4.6, 1e-6).unwrap().0 > 0.0);
                assert_eq!(wall.comes_back_out(4.6, 1e-6, STILL), back, "{y}");
            }
        }
        let (a, b) = (hole([4.0, 3.0], 9.6), hole([-3.28, 21.0], 11.0));
        let mut at = a
            .crossings(b)
            .unwrap()
            .map(|x| atan2(x[1] - 3.0, x[0] - 4.0).to_degrees());
        at.sort_by(f64::total_cmp);
        assert!(
            (at[0] - 91.074).abs() < 1e-3 && (at[1] - 132.968).abs() < 1e-3,
            "{at:?}"
        );
    }

    /// Two circles 1e-3 short of touching, from outside and from inside, and a line as near one:
    /// apart where they are off by less than that, not told apart where by more.
    #[test]
    fn what_nearly_touches_is_clear_only_beyond_the_drift() {
        let round = hole([1.0, 2.0], 5.0);
        for other in [
            hole([1.0 + 8.001, 2.0], 3.0),
            hole([1.0, 2.0 - 1.999], 3.0),
            hole([1.0, 2.0 + 1.999], 7.0 - 1e-15),
            line([0.6, 0.8], 0.6 + 1.6 + 5.001),
            line([0.6, 0.8], 0.6 + 1.6 - 5.001),
        ] {
            for (a, b) in [(round, other), (other, round)] {
                assert!(a.is_clear_of(b, 0.9e-3), "{a:?} {b:?}");
                assert!(!a.is_clear_of(b, 1.1e-3), "{a:?} {b:?}");
            }
        }
        // a wall whose corner with the hole is lost is not said to be clear
        let side = line([1.0, 0.0], 0.0);
        let sides = [line([0.0, 1.0], 0.0), hole([-3.28, 6.3256], 6.4)];
        let end = [0.0, 6.3256 - (6.4_f64 * 6.4 - 3.28 * 3.28).sqrt()];
        let mut wall = Wall::new(side, sides, [[0.0; 2], end], 1e-3).unwrap();
        wall.p = line([1.0, 0.0], 30.0);
        assert!(wall.length(4.6, 1e-6).is_none() && wall.comes_back_out(4.6, 1e-6, STILL));
    }

    /// Between two corners 40 degrees apart a round wall runs the short way or the long way: the
    /// side of the corners its material is on tells which, and only the short way is read. One of
    /// half a turn is not.
    #[test]
    fn a_round_wall_the_long_way_round_is_not_read() {
        let round = Section::Circle {
            at: [1.0, 2.0],
            r: 5.0,
            out: 1.0,
        };
        let on = |a: f64| [1.0 + 5.0 * cos(a), 2.0 + 5.0 * sin(a)];
        let ahead = |a: f64| [-sin(a), cos(a)];
        let behind = |a: f64| [sin(a), -cos(a)];
        let (a, b) = (-0.35, 0.35);
        assert!(round.runs_short([on(a), on(b)], [ahead(a), behind(b)], 1e-3));
        assert!(round.runs_short([on(b), on(a)], [behind(b), ahead(a)], 1e-3));
        assert!(!round.runs_short([on(a), on(b)], [behind(a), ahead(b)], 1e-3));
        assert!(!round.runs_short([on(a), on(b)], [ahead(a), ahead(b)], 1e-3));
        let c = a + core::f64::consts::PI - 1e-4;
        assert!(!round.runs_short([on(a), on(c)], [ahead(a), behind(c)], 1e-3));
    }
}
