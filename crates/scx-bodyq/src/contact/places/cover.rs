// Written for solidcorex. Apache-2.0.
//! Which points of a surface or a curve lie in a face or an edge.
//!
//! A least place of two surfaces counts where both feet lie in their faces, and a run or an area is
//! cut to them. The boundary of a face is its edges, less the seams, which have the face on both
//! sides. A piece of a track no edge can meet lies on one side of the face as a whole, so its
//! middle tells ([`Ground::stretches`]); any other piece is halved. Where the track and an edge are
//! lines or circles, the points they share have a closed form and the track is cut there: halving
//! would take very many pieces where the two touch. An edge that runs along the track is found
//! first. Such a track is on the face's rim, which belongs to the face.

use scx_brep::{CellSides, Edge, EdgeId, EdgeShape, Entity, Face, UvSide};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use super::super::{exact, scale};
use super::Work;
use super::least::Halt;
use super::shape::Shape;
use crate::error::{BodyqError, BodyqUnsupported};
use crate::geom::{ABOVE, curve_foot, face_foot};

/// The share of the distance to the nearest edge at which points beside a seam are read: no edge is
/// as near to them.
const BESIDE: f64 = 0.25;

/// The edges of a face that are looked at for one unit of work.
const RIMS: u64 = 64;

/// An edge with what a search asks of it.
#[derive(Clone)]
pub(super) struct Rim<'a> {
    pub(super) id: EdgeId,
    pub(super) curve: &'a Curve,
    pub(super) from: f64,
    pub(super) to: f64,
    pub(super) shape: Option<Shape>,
    pub(super) bx: Extent3d,
    /// Whether it ends where it starts, smoothly.
    pub(super) round: bool,
}

impl<'a> Rim<'a> {
    /// `edge` read, `None` for a collapsed one or one with no box.
    pub(super) fn of(edge: Edge<'a>) -> Option<Self> {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let [start, end] = edge.ends();
        let shape = Shape::of_curve(curve);
        Some(Self {
            id: edge.id(),
            curve,
            from: interval.min(),
            to: interval.max(),
            shape,
            bx: edge.bounding_box()?,
            round: start == end && matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)),
        })
    }

    fn ends(&self) -> [Point3; 2] {
        [self.curve.point(self.from), self.curve.point(self.to)]
    }

    /// The least distance from `p` to the edge.
    fn distance(&self, p: Point3, work: &mut Work<'_>) -> Result<f64, BodyqError> {
        let unread = BodyqError::Unsupported(BodyqUnsupported::Nurbs {
            at: Entity::Edge(self.id),
        });
        let over = Extent1d::new(self.from, self.to).ok_or(unread)?;
        let foot = curve_foot(self.curve, &over, p, unread, work.budget, work.stop)?;
        let [a, b] = self.ends();
        let ends = p.distance(a).min(p.distance(b));
        Ok(foot.map_or(ends, |(_, _, d)| d.min(ends)))
    }

    /// The parameter and the point of the foot of `p` on the whole line or circle, the parameter of
    /// a circle in the turn from the edge's start; `None` for another curve.
    pub(super) fn foot(&self, p: Point3) -> Option<(f64, Point3)> {
        if let Curve::Circle(c) = self.curve {
            let q = c.frame().to_local(p);
            let t = fmath::atan2(q.y, q.x) * c.sense().sign();
            let turn = core::f64::consts::TAU;
            let turns = ((t - self.from) / turn).floor();
            let t = t - turns * turn;
            return Some((t, self.curve.point(t)));
        }
        let l = self.curve.as_line()?;
        let d = l.direction();
        let t = (p - l.origin()).dot(d) / d.length_squared();
        Some((t, self.curve.point(t)))
    }
}

/// A face with what a search asks of it.
pub(super) struct Trimmed<'a> {
    pub(super) face: Face<'a>,
    /// Its edges but the seams and the collapsed ones.
    pub(super) rims: Vec<Rim<'a>>,
    pub(super) shape: Option<Shape>,
    sides: CellSides<'a>,
}

impl<'a> Trimmed<'a> {
    pub(super) fn of(face: Face<'a>) -> Self {
        let mut edges: Vec<Edge<'a>> = face.uses().map(scx_brep::Use::edge).collect();
        edges.sort_by_key(|e| e.id());
        // an edge used twice has the face on both sides
        let mut rims = Vec::new();
        for same in edges.chunk_by(|a, b| a.id() == b.id()) {
            if let [one] = same {
                rims.extend(Rim::of(*one));
            }
        }
        Self {
            face,
            rims,
            shape: Shape::of_surface(face.surface()),
            sides: face.cell_sides(),
        }
    }

    /// Whether no point of the face has its parameters in `cell`.
    pub(super) fn is_clear_of(&mut self, cell: Option<Extent2d>) -> bool {
        cell.is_some_and(|c| self.sides.side_of(c) == Some(UvSide::Outside))
    }

    pub(super) fn is_inside_uv(&mut self, p: Point2) -> bool {
        matches!(
            self.sides.side_of_point(p),
            Some(UvSide::Inside | UvSide::Near)
        )
    }

    /// Whether the foot of `p` is inside the face, `None` where it is on an edge to the face's own
    /// accuracy. A foot on a seam is told by points beside it, no farther off than the nearest edge
    /// that is none.
    fn side(&self, p: Point3, work: &mut Work<'_>) -> Result<Option<bool>, BodyqError> {
        let foot = face_foot(self.face, p, work.budget, work.stop)?;
        match foot.side {
            Some(UvSide::Inside) => return Ok(Some(true)),
            Some(UvSide::Outside) => return Ok(Some(false)),
            Some(UvSide::Near) | None => {}
        }
        if self.rims.is_empty() {
            return Ok(Some(true));
        }
        let clear = self.to_rims(foot.point, f64::INFINITY, work)?;
        let Some(n) = self.face.surface().normal(foot.uv, ABOVE) else {
            return Ok(None);
        };
        let x = n.any_perp().as_vec();
        let y = n.cross(x);
        for way in [x + y, x - y, -x - y, y - x] {
            let q = foot.point + way * (BESIDE * clear);
            match face_foot(self.face, q, work.budget, work.stop)?.side {
                Some(UvSide::Inside) => return Ok(Some(true)),
                Some(UvSide::Outside) => return Ok(Some(false)),
                Some(UvSide::Near) | None => {}
            }
        }
        Ok(None)
    }

    /// The edge of the face `p` lies on, or the vertex, to `slack`. `None` inside the face.
    pub(super) fn boundary_at(
        &self,
        p: Point3,
        slack: f64,
        work: &mut Work<'_>,
    ) -> Result<Option<Entity>, BodyqError> {
        work.charge(self.rims.len() as u64 / RIMS)?;
        for r in &self.rims {
            if r.bx.min_distance_to_point(p) > slack || r.distance(p, work)? > slack {
                continue;
            }
            let near = |e: &Point3| !r.round && e.distance(p) <= slack;
            let vertex = r.ends().iter().position(near);
            let edge = self
                .face
                .uses()
                .map(scx_brep::Use::edge)
                .find(|e| e.id() == r.id);
            let vertex = edge.zip(vertex).and_then(|(e, i)| e.ends().get(i).copied());
            return Ok(Some(vertex.map_or(Entity::Edge(r.id), Entity::Vertex)));
        }
        Ok(None)
    }

    /// The least distance from `p` to the face's edges, exact where it is below `most`.
    fn to_rims(&self, p: Point3, most: f64, work: &mut Work<'_>) -> Result<f64, BodyqError> {
        work.charge(self.rims.len() as u64 / RIMS)?;
        let mut least = f64::INFINITY;
        for r in &self.rims {
            let bound = r.bx.min_distance_to_point(p);
            if bound > most || bound >= least {
                least = least.min(bound);
                continue;
            }
            least = least.min(r.distance(p, work)?);
        }
        Ok(least)
    }
}

/// A face, an edge or a vertex, to ask whether points lie in it.
#[allow(clippy::large_enum_variant)] // a handful a search
pub(super) enum Ground<'a> {
    Face(Trimmed<'a>),
    Edge(Rim<'a>),
    Vertex(Point3),
}

/// A piece of a track, and the rims of the face that may meet it.
struct Bit {
    from: f64,
    to: f64,
    rims: Vec<usize>,
}

impl Ground<'_> {
    /// Where the feet of a connected set of points lie that are within `reach` of the foot of `p`,
    /// which is one of them: all inside, all outside, or `None` where that is not proved.
    pub(super) fn side_within(
        &mut self,
        p: Point3,
        reach: f64,
        work: &mut Work<'_>,
    ) -> Result<Option<bool>, BodyqError> {
        match self {
            Self::Vertex(_) => Ok(Some(true)),
            Self::Edge(r) => {
                if r.round {
                    return Ok(Some(true));
                }
                let Some((t, foot)) = r.foot(p) else {
                    return Ok(None);
                };
                let clear = r.ends().iter().all(|e| foot.distance(*e) > reach);
                Ok(clear.then_some(t <= r.to && t >= r.from))
            }
            Self::Face(f) => {
                let foot = face_foot(f.face, p, work.budget, work.stop)?;
                if f.to_rims(foot.point, reach, work)? <= reach {
                    return Ok(None);
                }
                f.side(p, work)
            }
        }
    }

    /// Whether the foot of `p` lies inside, or no farther than `slack` outside. A point asked of an
    /// edge that is neither a line nor a circle is one of its own.
    pub(super) fn is_inside(
        &mut self,
        p: Point3,
        slack: f64,
        work: &mut Work<'_>,
    ) -> Result<bool, BodyqError> {
        match self {
            Self::Vertex(_) => Ok(true),
            Self::Edge(r) => {
                if r.round {
                    return Ok(true);
                }
                let Some((t, foot)) = r.foot(p) else {
                    return Ok(true);
                };
                let near = r.ends().iter().any(|e| foot.distance(*e) <= slack);
                Ok(near || (r.from <= t && t <= r.to))
            }
            Self::Face(f) => {
                let foot = face_foot(f.face, p, work.budget, work.stop)?;
                if matches!(foot.side, Some(UvSide::Inside | UvSide::Near)) {
                    return Ok(true);
                }
                Ok(f.to_rims(foot.point, slack, work)? <= slack)
            }
        }
    }

    /// Whether the foot of `p` lies inside and farther than `by` from the boundary.
    pub(super) fn is_deep(
        &mut self,
        p: Point3,
        by: f64,
        work: &mut Work<'_>,
    ) -> Result<bool, BodyqError> {
        Ok(self.side_within(p, by, work)? == Some(true))
    }

    /// The stretches of `from..to` of `track` whose feet lie inside, their ends to `slack`. The
    /// stretches no longer than that are left out. `on` is the shape the feet are taken on where
    /// the track is not a curve of this face or edge.
    pub(super) fn stretches(
        &mut self,
        track: &Curve,
        [from, to]: [f64; 2],
        on: Option<&Shape>,
        slack: f64,
        work: &mut Work<'_>,
    ) -> Result<Vec<[f64; 2]>, Halt> {
        let line = Shape::of_curve(track);
        let mut along: Vec<[f64; 2]> = Vec::new();
        // the edges the track has no closed form with, and where it meets the others
        let mut rims = Vec::new();
        let mut met: Vec<f64> = Vec::new();
        if let (Self::Face(f), None) = (&*self, on) {
            work.charge(f.rims.len() as u64 / RIMS)?;
            for (i, r) in f.rims.iter().enumerate() {
                let over = line.and_then(|l| beside(track, &l, [from, to], r, slack));
                match (over, line.and_then(|l| meets(track, &l, r))) {
                    (Some(over), _) => along.extend(over),
                    (None, Some(at)) => {
                        met.extend(at.iter().flat_map(|&t| turns(track, t, [from, to])));
                    }
                    (None, None) => rims.push(i),
                }
            }
        }
        let mut cuts: Vec<f64> = along
            .iter()
            .flatten()
            .copied()
            .chain(met)
            .filter(|t| from < *t && *t < to)
            .chain([from, to])
            .collect();
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let mut todo: Vec<Bit> = cuts
            .windows(2)
            .filter_map(|w| match w {
                &[from, to] => Some(Bit {
                    from,
                    to,
                    rims: rims.clone(),
                }),
                _ => None,
            })
            .collect();
        todo.reverse();
        let mut inside: Vec<[f64; 2]> = Vec::new();
        while let Some(bit) = todo.pop() {
            work.charge(1)?;
            let mid = 0.5 * (bit.from + bit.to);
            let on_rim = along.iter().any(|&[a, b]| a <= mid && mid <= b);
            let step = if on_rim {
                Side::In
            } else {
                self.side_of(track, &bit, on, slack, work)?
            };
            match step {
                Side::In => match inside.last_mut() {
                    Some([_, end]) if *end >= bit.from => *end = bit.to,
                    _ => inside.push([bit.from, bit.to]),
                },
                Side::Out => {}
                Side::Cut(rims) => {
                    if !(bit.from < mid && mid < bit.to) {
                        return Err(Halt::Fine);
                    }
                    todo.push(Bit {
                        from: mid,
                        to: bit.to,
                        rims: rims.clone(),
                    });
                    todo.push(Bit {
                        from: bit.from,
                        to: mid,
                        rims,
                    });
                }
            }
        }
        inside.retain(|&[a, b]| (track.point_over(Ivl::new(a, b)).to_vec()).width() > 4.0 * slack);
        Ok(inside)
    }

    /// Where the piece `bit` of `track` lies ([`Self::stretches`]).
    fn side_of(
        &mut self,
        track: &Curve,
        bit: &Bit,
        on: Option<&Shape>,
        slack: f64,
        work: &mut Work<'_>,
    ) -> Result<Side, Halt> {
        let p = track.point(0.5 * (bit.from + bit.to));
        let over = track.point_over(Ivl::new(bit.from, bit.to)).to_vec();
        let half = (over - exact(p.to_vec())).norm().hi;
        let small = half <= slack;
        let Some(shape) = on else {
            return self.side_on(bit, p, half, slack, work);
        };
        let near = shape.near(over);
        if near.is_past() {
            return Ok(Side::Out);
        }
        let reach = near
            .bend
            .map_or(f64::INFINITY, |b| half * (1.0 + near.s.mag() * b.size()));
        Ok(match self.side_within(p, reach, work)? {
            Some(true) => Side::In,
            Some(false) => Side::Out,
            None if small => Side::In,
            None => Side::Cut(Vec::new()),
        })
    }

    /// [`Self::side_of`] for a track that is a curve of this face or edge.
    fn side_on(
        &mut self,
        bit: &Bit,
        p: Point3,
        half: f64,
        slack: f64,
        work: &mut Work<'_>,
    ) -> Result<Side, Halt> {
        let Self::Face(f) = self else {
            return Ok(match self.side_within(p, half, work)? {
                Some(true) => Side::In,
                Some(false) => Side::Out,
                None if half <= slack => Side::In,
                None => Side::Cut(Vec::new()),
            });
        };
        let mut meets = Vec::new();
        for &i in &bit.rims {
            let Some(r) = f.rims.get(i) else { continue };
            if r.bx.min_distance_to_point(p) > half {
                continue;
            }
            let clear = r.distance(p, work)? > half;
            if !clear {
                meets.push(i);
            }
        }
        if !meets.is_empty() {
            return Ok(if half <= slack {
                Side::In
            } else {
                Side::Cut(meets)
            });
        }
        // a piece as near to an edge as the face is told to is on it
        Ok(match f.side(p, work)? {
            Some(false) => Side::Out,
            Some(true) | None => Side::In,
        })
    }
}

/// Where a piece of a track lies.
enum Side {
    In,
    Out,
    /// Not told: the rims that may meet it.
    Cut(Vec<usize>),
}

/// The parameters of `track`, the line or circle `line`, at every point it may share with the edge
/// `r`, a line or a circle that is not the same one; the nearest where the two just pass or touch.
/// `None` for another edge.
///
/// The points of a circle are those of its plane at its radius from its axis. So a line meets it
/// where it has that distance or passes that plane, and another circle where it passes that plane
/// or, in the same one, where the two centres and the point make a triangle of known sides. A point
/// too many does no harm: it is one more cut.
fn meets(track: &Curve, line: &Shape, r: &Rim<'_>) -> Option<Vec<f64>> {
    let mut at = match (line, r.shape?) {
        (&Shape::Rod { o, a, .. }, Shape::Rod { o: p, a: b, .. }) => {
            // the foot of the common perpendicular
            let n = a.cross(b);
            vec![track_line(
                track,
                o + a * ((p - o).cross(b).dot(n) / n.length_squared()),
            )?]
        }
        (
            &Shape::Rod { o, a, .. },
            Shape::Ring {
                o: c, a: n, big, ..
            },
        ) => {
            let points = line_and_circle(o, a, c, n, big);
            points
                .into_iter()
                .map(|p| track_line(track, p))
                .collect::<Option<_>>()?
        }
        (
            &Shape::Ring {
                o: c, a: n, big, ..
            },
            Shape::Rod { o, a, .. },
        ) => {
            let points = line_and_circle(o, a, c, n, big);
            points
                .into_iter()
                .map(|p| track_angle(track, p))
                .collect::<Option<_>>()?
        }
        (
            &Shape::Ring { o, big, .. },
            Shape::Ring {
                o: c, a: n, big: q, ..
            },
        ) => {
            let Curve::Circle(k) = track else {
                return None;
            };
            let (x, y) = (k.frame().x().as_vec() * big, k.frame().y().as_vec() * big);
            let sign = k.sense().sign();
            let about = |vx: f64, vy: f64, cos: f64| {
                let (mid, half) = (fmath::atan2(vy, vx), fmath::acos(cos.clamp(-1.0, 1.0)));
                [mid + half, mid - half].map(|t| t * sign)
            };
            // through the plane of the edge, and in it
            let (vx, vy) = (x.dot(n), y.dot(n));
            let mut out = about(vx, vy, (c - o).dot(n) / fmath::hypot(vx, vy)).to_vec();
            let w = c - o;
            let (wx, wy) = (w.dot(x), w.dot(y));
            let l = fmath::hypot(wx, wy) / big;
            out.extend(about(wx, wy, (big * big + l * l - q * q) / (2.0 * big * l)));
            out
        }
        _ => return None,
    };
    at.retain(|t| t.is_finite());
    Some(at)
}

/// The points of the line through `o` along the unit `a` that the circle about `c`, square to `n`,
/// of radius `r` may hold.
fn line_and_circle(o: Point3, a: Vec3, c: Point3, n: Vec3, r: f64) -> [Point3; 3] {
    let w = o - c;
    let (h, k) = (w.dot(n), a.dot(n));
    let (w0, w1) = (w - n * h, a - n * k);
    let l = w1.length_squared();
    let mid = -w0.dot(w1) / l;
    let half = ((r * r - (w0 + w1 * mid).length_squared()).max(0.0) / l).sqrt();
    [mid - half, mid + half, -h / k].map(|t| o + a * t)
}

fn track_line(track: &Curve, p: Point3) -> Option<f64> {
    let l = track.as_line()?;
    let d = l.direction();
    Some((p - l.origin()).dot(d) / d.length_squared())
}

fn track_angle(track: &Curve, p: Point3) -> Option<f64> {
    let Curve::Circle(c) = track else { return None };
    let q = c.frame().to_local(p);
    Some(fmath::atan2(q.y, q.x) * c.sense().sign())
}

/// The parameter `t` of `track`, and on a circle those whole turns from it, inside `from..to`.
fn turns(track: &Curve, t: f64, [from, to]: [f64; 2]) -> Vec<f64> {
    if !matches!(track, Curve::Circle(_)) {
        return vec![t];
    }
    let turn = core::f64::consts::TAU;
    let first = t + ((from - t) / turn).ceil() * turn;
    let mut out = Vec::new();
    let mut at = first;
    while at < to {
        out.push(at);
        at += turn;
    }
    out
}

/// The stretches of `from..to` of `track`, the line or circle `line`, that run along the edge `r`
/// within `slack`; `None` where the two are not one line or one circle.
fn beside(
    track: &Curve,
    line: &Shape,
    [from, to]: [f64; 2],
    r: &Rim<'_>,
    slack: f64,
) -> Option<Vec<[f64; 2]>> {
    let far = scale(&r.bx);
    match (line, r.shape?) {
        (&Shape::Rod { o, a, .. }, Shape::Rod { .. }) => {
            let [p, q] = r.ends();
            let off = |p: Point3| (p - o).cross(a).length();
            if off(p) > slack || off(q) > slack {
                return None;
            }
            let l = track.as_line()?;
            let d = l.direction();
            let at = |p: Point3| (p - l.origin()).dot(d) / d.length_squared();
            let (s, t) = (at(p), at(q));
            let over = [s.min(t).max(from), s.max(t).min(to)];
            Some(if over.first() < over.last() {
                vec![over]
            } else {
                Vec::new()
            })
        }
        (
            &Shape::Ring { o, a, big, .. },
            Shape::Ring {
                o: p,
                a: n,
                big: other,
                ..
            },
        ) => {
            let off = o.distance(p) + (big - other).abs() + a.cross(n).length() * far;
            if off > slack {
                return None;
            }
            if r.round {
                return Some(vec![[from, to]]);
            }
            let (Curve::Circle(c), Curve::Circle(k)) = (track, r.curve) else {
                return None;
            };
            let angle = |p: Point3| {
                let q = c.frame().to_local(p);
                fmath::atan2(q.y, q.x) * c.sense().sign()
            };
            // the edge runs the turns of the track the same way or the other
            let same = c.frame().z().as_vec().dot(k.frame().z().as_vec())
                * c.sense().sign()
                * k.sense().sign();
            let [s, e] = r.ends();
            let start = angle(if same > 0.0 { s } else { e });
            let turn = core::f64::consts::TAU;
            let long = r.to - r.from;
            let first = ((from - start - long) / turn).ceil();
            let mut out = Vec::new();
            let mut at = start + first * turn;
            while at < to {
                let over = [at.max(from), (at + long).min(to)];
                if over.first() < over.last() {
                    out.push(over);
                }
                at += turn;
            }
            Some(out)
        }
        _ => None,
    }
}

/// The widest side of a box.
trait Width {
    fn width(self) -> f64;
}

impl Width for Vec3<Ivl> {
    fn width(self) -> f64 {
        (self.x.hi - self.x.lo)
            .max(self.y.hi - self.y.lo)
            .max(self.z.hi - self.z.lo)
    }
}
