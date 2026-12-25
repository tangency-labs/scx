// Written for solidcorex. Apache-2.0.
//! The round in a ring groove whose contact is past every corner of the groove's rim (row
//! `PF7062`): no wall is left beside it, and its face ends on the rim or on the outer faces.
//! The outer faces are flat along the axis or cylinders about it.
//!
//! - **Rim kept**: the ball rolls on the whole rim. Over a flat face that is the net of
//!   [`crate::groove_net`]; over a cylinder, whose rim is a circle about the axis, a torus. At
//!   a corner the ball turns about the vertex, its centre on the circle at `r` from the vertex
//!   and `R + r` from the sphere's centre: its arc turned about the line from that centre
//!   through the vertex, exact as a rational patch with a pole at the vertex. Short of the
//!   size at which the arc first reaches that line at the vertex it meets the line before it:
//!   the patch ends there, and from there to the vertex the faces beside it meet in a small
//!   crease ([`super::corner_crease`]).
//! - **Rolled past**: the round keeps its torus and every outer face cuts it, a cylinder in a
//!   circle; the upright edges between the outer faces run on to it.
//!
//! **How far.** Rolled past, the ball lies between the sphere and the whole tube's wall while
//! its diameter is under the widest gap there, `sqrt(major^2 + h^2) + minor - R` with the
//! sphere's centre at height `h` over the tube's circle. Kept, the ball at a corner reaches the
//! wall across the groove where its centre is level with the tube's circle, as far from the
//! corner as from the point across from it ([`across`]). That is least at the corner farthest
//! from the axis: for `h = 0` it is `(|q|^2 + R^2 - 2 R rho) / (2 (rho - R))`, falling as the
//! rim's radius `rho` grows. Past either no ball fits: refused, naming the size.

use super::corner_crease::Crossing;
use super::{
    ABOVE, Arc, Arc1, BTreeMap, BTreeSet, Brep, Circle, Clipped, Contact, Curve, EdgeGeom, EdgeId,
    EdgeShape, EdgeUse, Extent1d, FaceId, FaceRecord, Flat, Frame, Groove, InsertError, KnotVector,
    Length, Meridian, NurbsCurve, On, OnRim, Origin, Point2, Point3, Profile, Rail, RimNet,
    RimPiece, Rolling, Run, Sense, ShellId, Surface, TAU, Torus, Turn, UseGeom, Vec2, Vec3,
    VertexId, VertexRecord, Work, line, middle, near, past_the_rim, wrap,
};
use scx_curve::Line;
use scx_num::fmath;
use scx_nurbs_surface::{Net, NurbsSurface};

/// An outer face at the rim: flat along the axis, or a cylinder about it of this radius.
#[derive(Clone, Copy, Debug)]
pub(super) enum Outer {
    Flat(Flat),
    Turned(FaceId, f64),
}

impl Outer {
    const fn face(&self) -> FaceId {
        match self {
            Self::Flat(f) => f.face,
            Self::Turned(f, _) => *f,
        }
    }
}

/// The rim's edges on one outer face, by ascending azimuth, each with its ends that way.
#[derive(Clone, Debug)]
pub(super) struct Stretch {
    on: Outer,
    edges: Vec<(EdgeId, [VertexId; 2])>,
    ends: [VertexId; 2],
}

impl Stretch {
    /// The corner it starts at.
    pub(super) const fn start(&self) -> VertexId {
        self.ends[0]
    }
}

/// How much of the wall the round leaves at the rim's corners.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Left {
    /// Wider than a point at every corner.
    All,
    /// At some corners only: not derived.
    Some,
    /// At none.
    None,
}

/// The size at which the ball on the sphere and at the rim's point `q` has its centre level
/// with the tube's circle, so touches the wall across the groove; `None` where it never does.
/// With the centre at `c` from the axis, `c^2 + h^2 = (R + r)^2` and
/// `(c - rho)^2 + z^2 = r^2`: `c = a + b r`, a quadratic in `r`, its least root above 0.
pub(super) fn across(g: &Groove, q: Point3) -> Option<f64> {
    let (s, big) = g.ball;
    let h = (s - g.centre).dot(g.axis);
    let w = q - g.centre;
    let z = w.dot(g.axis);
    let rho = (w - g.axis * z).length();
    let (a, b) = (
        (big * big + rho * rho + z * z - h * h) / (2.0 * rho),
        big / rho,
    );
    let (two, one, zero) = (b * b - 1.0, a * b - big, a * a + h * h - big * big);
    let off = one * one - two * zero;
    if off < 0.0 {
        return None;
    }
    // the root without cancellation, and the other by the product of both
    let k = -(one + off.sqrt().copysign(one));
    [k / two, zero / k]
        .into_iter()
        .filter(|r| r.is_finite() && *r > 0.0)
        .min_by(f64::total_cmp)
}

/// The rational quadratic of an arc under half a turn: its three points and the middle one's
/// weight.
type Three = ([Point3; 3], f64);

/// The arc of radius `r` about `c` from `a` to `b`.
fn arc(c: Point3, a: Point3, b: Point3, r: f64) -> Option<Three> {
    let (x, y) = ((a - c) * (1.0 / r), (b - c) * (1.0 / r));
    let k = 1.0 + x.dot(y);
    (k > 0.0).then(|| ([a, c + (x + y) * (r / k), b], (0.5 * k).sqrt()))
}

fn quadratic() -> Option<KnotVector> {
    KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).ok()
}

fn curve(([a, m, b], w): &Three) -> Option<Curve> {
    let points = [a, m, b].map(|p| [p.x, p.y, p.z]).to_vec();
    let c = NurbsCurve::new(quadratic()?, points, Some(vec![1.0, *w, 1.0])).ok()?;
    Some(Curve::Nurbs(Arc::new(c)))
}

/// The ball at the corner `v`, touching the sphere: its centre and its section, from its foot
/// on the sphere to the corner, down in the groove. In the half plane of the groove's axis,
/// where a cylinder's rim holds it.
fn at_corner(g: &Groove, v: Point3, r: f64) -> Option<(Point3, Three)> {
    let (s, big) = g.ball;
    let w = v - s;
    let d = w.length();
    let e = w * (1.0 / d);
    let along = ((big + r) * (big + r) - r * r + d * d) / (2.0 * d);
    let off = (big + r - along) * (big + r + along);
    // square to it in the half plane, down into the groove
    let n = crate::crease::unit(g.axis * -g.up + e * (e.dot(g.axis) * g.up))?;
    let c = (off > 0.0).then(|| s + e * along + n * off.sqrt())?;
    let foot = s + (c - s) * (big / (big + r));
    Some((c, arc(c, foot, v, r)?))
}

/// The meridian of the ball at the corner `v` of a cylinder's rim, its foot on the wall there:
/// what a round has for its own where no ball fits between the sphere and the wall.
pub(super) fn corner_meridian(g: &Groove, v: Point3, r: f64, edge: Point3) -> Option<Meridian> {
    let half = |p: Point3| g.half(p);
    let (c, section) = at_corner(g, v, r)?;
    let (s, big) = g.ball;
    Some(Meridian {
        centre: half(c),
        wall: half(v),
        ball: half(section.0[0]),
        sphere: ((s - g.centre).dot(g.axis), big),
        edge: half(edge),
        profile: Profile::Ball(r),
    })
}

/// Where the section `of` of the ball of radius `r` meets the line from the sphere's centre
/// to the corner, its last point, before the corner: how far short of the corner, and the
/// section's parameter there. `None` where it does not, by more than `one`.
fn short_of(g: &Groove, of: &Three, r: f64, one: f64) -> Option<(f64, f64)> {
    let (s, big) = g.ball;
    let ([foot, _, v], _) = of;
    let c = s + (*foot - s) * ((big + r) / big);
    let k = crate::crease::unit(*v - s)?;
    let (x, y) = (*foot - c, *v - c);
    let half = y.dot(k);
    if 2.0 * half <= one {
        return None;
    }
    let all = fmath::atan2(x.cross(y).length(), x.dot(y));
    // the angle about the centre from the section's middle, by the half angles' tangents
    let to = 0.5 * all - 2.0 * fmath::asin((half / r).min(1.0));
    let share = 0.5 + 0.5 * fmath::tan(0.5 * to) / fmath::tan(0.25 * all);
    (share > 0.0 && share < 1.0).then_some((2.0 * half, share))
}

/// The ball turned about a corner: `u` its turn from one section to the next, `v` its arc from
/// the sphere to the line it turns about, and its side on the sphere.
struct Turned {
    surface: Surface,
    rail: Curve,
}

/// The section `from`, its last point on the axis through `s`, turned about that axis until
/// its foot is at `to`: of the section, the part up to the parameter `share`, which ends on
/// the axis too.
fn turned(s: Point3, from: &Three, share: f64, to: Point3) -> Option<Turned> {
    let ([p0, p1, v], w) = *from;
    let k = crate::crease::unit(v - s)?;
    let split = |p: Point3| {
        let o = s + k * (p - s).dot(k);
        (o, p - o)
    };
    let (_, x) = split(p0);
    let (_, y) = split(to);
    let angle = fmath::atan2(x.cross(y).dot(k), x.dot(y));
    let (sin, cos) = (fmath::sin(angle), fmath::cos(angle));
    let half = fmath::cos(0.5 * angle);
    if half <= 0.0 {
        return None;
    }
    // the arc cut at `share`, by its control points in the homogeneous space
    let rest = 1.0 - share;
    let w1 = rest + share * w;
    let w2 = rest * w1 + share * (rest * w + share);
    let p1 = p0 + (p1 - p0) * (share * w / w1);
    let apex = if share < 1.0 {
        split(curve(from)?.point(share)).0
    } else {
        v
    };
    let mut rows = [[Point3::ORIGIN; 3]; 3];
    for (j, p) in [p0, p1, apex].into_iter().enumerate() {
        let (o, d) = split(p);
        let e = d * cos + k.cross(d) * sin;
        let middle = o + (d + e) * (1.0 / (1.0 + cos));
        // the last is on the axis, one point in every row
        let column = if j == 2 { [p; 3] } else { [p, middle, o + e] };
        for (row, q) in rows.iter_mut().zip(column) {
            *row.get_mut(j)? = q;
        }
    }
    let points = rows.iter().flatten().map(|p| [p.x, p.y, p.z]).collect();
    let weights = [1.0, half, 1.0]
        .iter()
        .flat_map(|a| [*a, a * w1, a * w2])
        .collect();
    let surface = NurbsSurface::new(
        quadratic()?,
        quadratic()?,
        Net::new(3, 3, points).ok()?,
        Some(Net::new(3, 3, weights).ok()?),
    )
    .ok()?;
    let foot = [rows[0][0], rows[1][0], rows[2][0]];
    Some(Turned {
        surface: Surface::Nurbs(Arc::new(surface)),
        rail: curve(&(foot, half))?,
    })
}

/// What the ball does over a piece of the turn.
enum Piece {
    /// On a flat face's rim.
    Net(Run, RimNet),
    /// On a cylinder's rim: its torus.
    Ring(Stretch, Torus),
    /// About a corner, up to its end and the share of the section there; and the outer face
    /// before it.
    Corner(Turned, (VertexId, f64), FaceId),
}

/// A piece with its sections' edges at its two ends, and at each its crease with the piece
/// round the corner, from the corner to the section, where the two run into each other.
struct Rolled {
    piece: Piece,
    ends: [Arc1; 2],
    creases: [Option<Arc1>; 2],
}

impl Piece {
    /// Its face, and the corner's parameters on it at its first or last end where it is a net.
    fn beside(&self, last: bool) -> Option<(Surface, Point2)> {
        match self {
            Self::Net(run, net) => {
                let u = if last { run.over.max() } else { run.over.min() };
                Some((
                    Surface::Nurbs(Arc::clone(&net.surface)),
                    Point2::new(u, 1.0),
                ))
            }
            Self::Ring(_, t) => Some((Surface::Torus(*t), Point2::ORIGIN)),
            Self::Corner(..) => None,
        }
    }
}

impl Work<'_, '_, '_> {
    /// The rim of `g`'s wall beside the edge, once round by ascending azimuth from a corner, in
    /// one stretch per outer face; `None` where an outer face is neither flat along the axis
    /// nor a cylinder about it, a rim is rounded, or the wall has another boundary.
    pub(super) fn rim(
        &mut self,
        body: &Brep,
        g: &Groove,
        flats: &BTreeMap<FaceId, Flat>,
        edges: &[EdgeId],
    ) -> Result<Option<Vec<Stretch>>, InsertError> {
        let Some(wall) = body.face(g.face) else {
            return Ok(None);
        };
        let ids: BTreeSet<EdgeId> = wall.uses().map(|u| u.record().edge).collect();
        let some = |a: Vec3| crate::crease::unit(a - g.axis * a.dot(g.axis));
        let Some(x) = middle(body, *edges.first().ok_or_else(|| self.bad.clone())?)
            .and_then(|p| some(p - g.centre))
        else {
            return Ok(None);
        };
        let y = g.axis.cross(x);
        let azimuth = |p: Point3| fmath::atan2((p - g.centre).dot(y), (p - g.centre).dot(x));
        let mut left: Vec<(Outer, EdgeId, [VertexId; 2])> = Vec::new();
        for id in ids {
            let Some(e) = body.edge(id).filter(|_| !edges.contains(&id)) else {
                continue;
            };
            // the wall's own seam is on no other face
            let Some(face) = e.fins().map(|f| f.face).find(|f| *f != g.face) else {
                continue;
            };
            let (a, b) = (e.start(), e.end());
            let on = match flats.get(&face) {
                Some(f) if f.lead <= 0.0 => Some(Outer::Flat(*f)),
                Some(_) => None,
                None => self.about(body, g, face)?.map(|r| Outer::Turned(face, r)),
            };
            let (Some(on), Some(m)) = (on, middle(body, id)) else {
                return Ok(None);
            };
            if !g.beside(a.point()) || !g.beside(b.point()) {
                return Ok(None);
            }
            let ends = if near(azimuth(m) - azimuth(a.point())) > 0.0 {
                [a.id(), b.id()]
            } else {
                [b.id(), a.id()]
            };
            left.push((on, id, ends));
        }
        // from a corner on
        let before = |k: VertexId, of: &[(Outer, EdgeId, [VertexId; 2])]| {
            of.iter().find(|p| p.2[1] == k).map(|p| p.0.face())
        };
        let first = left
            .iter()
            .position(|p| before(p.2[0], &left).is_some_and(|f| f != p.0.face()));
        let Some(first) = first else {
            return Ok(None);
        };
        let mut next = Some(first);
        let mut out: Vec<Stretch> = Vec::new();
        while let Some(k) = next {
            let (on, id, ends) = left.swap_remove(k);
            match out.last_mut() {
                Some(s) if s.on.face() == on.face() => {
                    s.edges.push((id, ends));
                    s.ends[1] = ends[1];
                }
                _ => out.push(Stretch {
                    on,
                    edges: vec![(id, ends)],
                    ends,
                }),
            }
            next = left.iter().position(|p| p.2[0] == ends[1]);
        }
        let closed = out.first().map(|s| s.ends[0]) == out.last().map(|s| s.ends[1]);
        Ok((closed && left.is_empty()).then_some(out))
    }

    /// What the round `m` leaves of the wall at the corners of `rim`; all is gone too where no
    /// ball fits between the wall and the sphere (`m` `None`).
    pub(super) fn wall_left(
        &self,
        g: &Groove,
        rim: &[Stretch],
        m: Option<&Meridian>,
    ) -> Result<Left, InsertError> {
        let Some(m) = m else { return Ok(Left::None) };
        let mut gone = 0;
        for s in rim {
            let w = self.point(s.ends[0])? - g.centre;
            let h = w.dot(g.axis);
            let rho = (w - g.axis * h).length();
            let strip = fmath::hypot(m.wall[0] - rho, m.wall[1] - h);
            gone += usize::from(m.wall[0] >= rho || strip <= self.one);
        }
        Ok(match gone {
            0 => Left::All,
            n if n == rim.len() => Left::None,
            _ => Left::Some,
        })
    }

    /// The size up to which the ball kept on `rim` clears the wall across the groove.
    pub(super) fn kept_to(&self, g: &Groove, rim: &[Stretch]) -> Result<Option<f64>, InsertError> {
        let mut least: Option<f64> = None;
        for s in rim {
            if let Some(r) = across(g, self.point(s.ends[0])?) {
                least = Some(least.map_or(r, |l| l.min(r)));
            }
        }
        Ok(least)
    }

    /// The radius of `face` where it is a cylinder about `g`'s axis, a NURBS one read as its
    /// cylinder where the operation promotes geometry.
    fn about(&mut self, body: &Brep, g: &Groove, face: FaceId) -> Result<Option<f64>, InsertError> {
        let Some(own) = body.face(face).map(scx_brep::Face::surface) else {
            return Ok(None);
        };
        let read = super::read_as(own, self.budget, self.cx)?;
        let Surface::Cylinder(c) = read.as_ref().unwrap_or(own) else {
            return Ok(None);
        };
        let (o, z) = (c.frame().origin() - g.centre, Vec3::from(c.frame().z()));
        let off = (o - g.axis * o.dot(g.axis)).length();
        let square = z.cross(g.axis).length() <= crate::fill_past_rim::SQUARE;
        Ok((square && off <= self.tol).then(|| c.radius().mm()))
    }

    fn point(&self, v: VertexId) -> Result<Point3, InsertError> {
        let v = self.draft.vertex(v).map(scx_brep::Vertex::point);
        v.ok_or_else(|| self.bad.clone())
    }

    /// Removes `g`'s wall and its edges no other face uses.
    fn unwall(&mut self, body: &Brep, g: &Groove, edges: &[EdgeId]) -> Result<(), InsertError> {
        let bad = || self.bad.clone();
        let wall = body.face(g.face).ok_or_else(bad)?;
        let gone: BTreeSet<EdgeId> = wall.uses().map(|u| u.record().edge).collect();
        self.draft.remove_face(g.face).ok_or_else(bad)?;
        self.clear(gone.iter().chain(edges))
    }

    /// The round or chamfer `m` rolled past the whole rim: its face, a band of its torus or cone
    /// all the way round.
    pub(super) fn past_all(
        &mut self,
        body: &Brep,
        g: &Groove,
        rim: &[Stretch],
        edges: &[EdgeId],
        m: &Meridian,
    ) -> Result<FaceId, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let first = *edges.first().ok_or_else(bad)?;
        let start = rim.first().ok_or_else(bad)?.ends[0];
        let radial = |p: Point3| {
            let w = p - g.centre;
            let h = w.dot(g.axis);
            (w - g.axis * h, h)
        };
        let x = crate::crease::unit(radial(self.point(start)?).0).ok_or_else(bad)?;
        let ball_at = m.contact(g, x, m.ball, -m.ball[0]).ok_or_else(bad)?;
        let ball_face = self.ball_face(body, g, first)?;
        let torus = m.surface(g, x).ok_or_else(bad)?;
        let ball = self.clip(ball_face, edges, &ball_at, &BTreeMap::new(), &mut [], first)?;

        // the upright edges run on to the round, their ends on it in the corners' place
        let on_rim: BTreeSet<EdgeId> = rim
            .iter()
            .flat_map(|s| s.edges.iter().map(|e| e.0))
            .collect();
        let walls: BTreeSet<EdgeId> = body
            .face(g.face)
            .ok_or_else(bad)?
            .uses()
            .map(|u| u.record().edge)
            .collect();
        let mut upright: BTreeMap<EdgeId, Arc1> = BTreeMap::new();
        let mut top = m.wall;
        for s in rim {
            let v = s.ends[0];
            let p = self.point(v)?;
            let (out, h) = radial(p);
            let to = m.height(g, out.length()).ok_or_else(bad)?;
            if v == start {
                top = [out.length(), to];
            }
            let own: Vec<EdgeId> = {
                let v = self.draft.vertex(v).ok_or_else(bad)?;
                v.edges().map(scx_brep::Edge::id).collect()
            };
            let mut own = own.into_iter().filter(|e| !walls.contains(e));
            let (Some(e), None) = (own.next(), own.next()) else {
                return Err(bad());
            };
            let ends = self.draft.edge(e).ok_or_else(bad)?.ends();
            let far = if ends[0] == v { ends[1] } else { ends[0] };
            let q = p + g.axis * (to - h);
            let w = self.point(far)? - q;
            let l = w.length();
            // straight along the axis, and not used up itself
            let edge = self.draft.edge(e).ok_or_else(bad)?;
            let straight = match &edge.geometry().shape {
                EdgeShape::Curve { curve, interval } => {
                    let c = curve.point(interval.mid()) - q;
                    c.cross(g.axis).length() <= self.tol
                }
                EdgeShape::Collapsed => false,
            };
            if !straight || w.cross(g.axis).length() > self.tol || w.dot(g.axis) * g.up <= self.one
            {
                return Err(bad());
            }
            let curve = Curve::Line(Line::new(q, w * (1.0 / l)).map_err(|_| bad())?);
            let over = Extent1d::new(0.0, l).ok_or_else(bad)?;
            *self.draft.vertex_mut(v).ok_or_else(bad)? = VertexRecord::new(q);
            upright.insert(e, self.edge(&curve, over, [v, far], Origin::Edge(e))?);
        }

        let mut creases: Vec<(Arc1, EdgeUse)> = Vec::with_capacity(rim.len());
        let lo = m.along(m.wall).ok_or_else(bad)?;
        let hi = m.along(m.ball).ok_or_else(bad)?;
        let vs = Extent1d::new(lo.min(hi), lo.max(hi)).ok_or_else(bad)?;
        let band = m.band(&torus, vs).ok_or_else(bad)?;
        for s in rim {
            let f = s.on.face();
            let (surface, fbox) = {
                let face = self.draft.face(f).ok_or_else(bad)?;
                let fbox = face.uv_box().ok_or_else(bad)?;
                past_the_rim(&face.record().surface, fbox, m.reach())
            };
            let (arc, on_round, on_face) = match s.on {
                Outer::Flat(_) => {
                    let (arc, on_round, on_face) = self.crease(
                        body,
                        [&torus, &surface],
                        [band, fbox],
                        f,
                        (s.ends, true),
                        first,
                    )?;
                    (arc, on_round, on_face)
                }
                Outer::Turned(_, radius) => {
                    let h = m.height(g, radius).ok_or_else(bad)?;
                    let at = Frame::new(g.centre + g.axis * h, g.axis, x).ok_or_else(bad)?;
                    let circle = Circle::new(at, Length::from_mm(radius), Sense::Forward)
                        .map_err(|_| bad())?;
                    let arc = self.turn(&Curve::Circle(circle), &ball_at, s.ends, first)?;
                    let on_round = self.on(&torus, &arc, Sense::Forward)?;
                    let on_face = self.on(&surface, &arc, Sense::Forward)?;
                    (arc, on_round, on_face)
                }
            };
            self.onto(f, surface, &on_rim, s, (&arc, on_face), &upright)?;
            creases.push((arc, on_round));
        }
        self.unwall(body, g, edges)?;
        // the rim's own edges went with the wall
        self.clear(upright.keys().chain(&ball.dropped))?;
        let wall = Clipped {
            arcs: Vec::new(),
            start,
            dropped: Vec::new(),
        };
        // smooth to the sphere along its circle
        let under = ball.arcs.first().ok_or_else(bad)?.clone();
        let sphere = self.draft.face(ball_face).ok_or_else(bad)?.record().clone();
        let sides = self.sides(&torus, &sphere, &under, first)?;
        self.ring(g, m, x, [&wall, &ball], &creases, (top, sides), first)
    }

    /// The edge on `circle`, whose angle is the azimuth about `at`'s frame, from `ends[0]` on
    /// to `ends[1]`.
    fn turn(
        &mut self,
        circle: &Curve,
        at: &Contact,
        ends: [VertexId; 2],
        first: EdgeId,
    ) -> Result<Arc1, InsertError> {
        let over = self.azimuths(at, ends)?;
        self.edge(circle, over, ends, Origin::Edge(first))
    }

    /// The azimuths of `ends`, ascending from the first, in `[0, 2 pi]`.
    fn azimuths(&self, at: &Contact, ends: [VertexId; 2]) -> Result<Extent1d, InsertError> {
        let zero = |a: f64| near(a).abs() * at.radius <= self.one;
        let [a, b] = [
            at.azimuth(self.point(ends[0])?),
            at.azimuth(self.point(ends[1])?),
        ];
        let (a, b) = (
            if zero(a) { 0.0 } else { a },
            if zero(b) { TAU } else { wrap(b) },
        );
        Extent1d::new(a, b)
            .filter(|_| a < b)
            .ok_or_else(|| self.bad.clone())
    }

    /// Writes the outer face `f` on `surface`, its pieces of the rim (`on_rim`) replaced by the
    /// round's section `arc` with it and its upright edges by those that run on.
    fn onto(
        &mut self,
        f: FaceId,
        surface: Surface,
        on_rim: &BTreeSet<EdgeId>,
        s: &Stretch,
        (arc, on_face): (&Arc1, EdgeUse),
        upright: &BTreeMap<EdgeId, Arc1>,
    ) -> Result<(), InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let mut loops = self.draft.face(f).ok_or_else(bad)?.record().loops.clone();
        let mut done = false;
        for l in &mut loops {
            let gone = |u: &EdgeUse| on_rim.contains(&u.edge);
            if !l
                .uses
                .iter()
                .any(|u| gone(u) || upright.contains_key(&u.edge))
            {
                continue;
            }
            let k = l.uses.iter().position(|u| !gone(u)).ok_or_else(bad)?;
            l.uses.rotate_left(k);
            let mut put: Vec<EdgeUse> = Vec::with_capacity(l.uses.len());
            let mut open = true;
            for u in &l.uses {
                if gone(u) {
                    if !core::mem::take(&mut open) {
                        continue;
                    }
                    if core::mem::replace(&mut done, true) {
                        return Err(bad());
                    }
                    let run = s.edges.iter().find(|e| e.0 == u.edge).ok_or_else(bad)?;
                    let [a, _] = self.draft.edge(u.edge).ok_or_else(bad)?.ends();
                    // up the azimuth in this loop, and the section's own way
                    let up = (a == run.1[0]) == (u.sense == Sense::Forward);
                    let own = arc.ends[0] == s.ends[0];
                    let mut on = on_face.clone();
                    on.sense = if up == own {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    put.push(on);
                    continue;
                }
                open = true;
                let Some(to) = upright.get(&u.edge) else {
                    put.push(u.clone());
                    continue;
                };
                let from = self.draft.edge(u.edge).ok_or_else(bad)?.ends()[0];
                let sense = if (from == to.ends[0]) == (u.sense == Sense::Forward) {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                put.push(self.on(&surface, to, sense)?);
            }
            if !crate::insert::fit_loop(&mut put, 0, &surface) {
                return Err(bad());
            }
            l.uses = put;
        }
        if !done {
            return Err(bad());
        }
        self.draft
            .edit_face(f, |r| {
                r.surface = surface;
                r.loops = loops;
            })
            .ok_or_else(bad)
    }

    /// The round with the whole rim kept, the ball rolling on it and about its corners: its
    /// faces, each with the outer face on whose rim (or at the end of whose rim) the ball is.
    pub(super) fn keep_all(
        &mut self,
        body: &Brep,
        g: &Groove,
        rim: &[Stretch],
        edges: &[EdgeId],
        r: f64,
    ) -> Result<Vec<(FaceId, Option<On>)>, InsertError> {
        let refused = self.bad;
        let bad = || refused.clone();
        let first = *edges.first().ok_or_else(bad)?;
        let within = 0.25 * self.tol;
        // each stretch's own piece and its two sections, from the foot to the rim
        let mut own: Vec<(Piece, [Three; 2])> = Vec::with_capacity(rim.len());
        for s in rim {
            let [p, q] = [self.point(s.ends[0])?, self.point(s.ends[1])?];
            own.push(match s.on {
                Outer::Flat(flat) => {
                    let at = |p: Point3| flat.offset(p - g.centre);
                    let over = Extent1d::new(at(p), at(q)).ok_or_else(bad)?;
                    let net = OnRim::new(g, flat, r, g.up, over)
                        .ok_or_else(bad)?
                        .net(g.centre, over, within, self.budget, self.cx.stop)?
                        .ok_or_else(bad)?;
                    let three = |n: &NurbsCurve<3>| -> Option<Three> {
                        let &[a, m, b] = n.points() else { return None };
                        let &[u, w, v] = n.weights()? else {
                            return None;
                        };
                        // the ends' weights are 1 within the net's rounding
                        let of = |[x, y, z]: [f64; 3]| Point3::new(x, y, z);
                        Some(([of(a), of(m), of(b)], w / (u * v).sqrt()))
                    };
                    let [a, b] = [three(&net.ends[0]), three(&net.ends[1])];
                    let mut pieces = Vec::with_capacity(s.edges.len());
                    for (edge, ends) in &s.edges {
                        pieces.push(RimPiece {
                            edge: *edge,
                            face: flat.face,
                            at: [at(self.point(ends[0])?), at(self.point(ends[1])?)],
                            slip: 0.0,
                            cut: 0.0,
                            ends: *ends,
                        });
                    }
                    let run = Run {
                        turn: Turn::Flat(flat),
                        over,
                        ends: s.ends,
                        rim: pieces,
                    };
                    let sections = [a.ok_or_else(bad)?, b.ok_or_else(bad)?];
                    (Piece::Net(run, net), sections)
                }
                Outer::Turned(..) => {
                    let (c, a) = at_corner(g, p, r).ok_or_else(bad)?;
                    let (_, b) = at_corner(g, q, r).ok_or_else(bad)?;
                    let w = c - g.centre;
                    let h = w.dot(g.axis);
                    let out = w - g.axis * h;
                    let at = Frame::new(
                        g.centre + g.axis * h,
                        g.axis,
                        crate::crease::unit(out).ok_or_else(bad)?,
                    );
                    let [major, minor] = [out.length(), r].map(Length::from_mm);
                    let torus = Torus::new(at.ok_or_else(bad)?, major, minor, Sense::Forward)
                        .map_err(|_| bad())?;
                    (Piece::Ring(s.clone(), torus), [a, b])
                }
            });
        }

        // the sections as edges, one where the two at a corner meet, else the ball's turn there
        let n = own.len();
        let mut leaves: Vec<Arc1> = Vec::with_capacity(n);
        let mut corners = Vec::with_capacity(n);
        for k in 0..n {
            let last = (k + n - 1) % n;
            let (before, after) = (own.get(last).ok_or_else(bad)?, own.get(k).ok_or_else(bad)?);
            let (arrive, leave) = (before.1[1], after.1[0]);
            let v = rim.get(k).ok_or_else(bad)?.ends[0];
            if (arrive.0[0] - leave.0[0]).length() <= self.one {
                let leaving = self.section(&leave, (v, 1.0), first)?;
                corners.push((None, leaving.clone(), None));
                leaves.push(leaving);
                continue;
            }
            // the balls all turn about one line, so meet it again at one point
            let (to, crease) = match short_of(g, &leave, r, self.one) {
                None => ((v, 1.0), None),
                Some((length, share)) => {
                    let corner = self.point(v)?;
                    let along = crate::crease::unit(corner - g.ball.0).ok_or_else(bad)?;
                    let end = VertexRecord::new(corner - along * length);
                    let end = self.draft.add_vertex(end)?;
                    let ball = g.ball.0 + (leave.0[0] - g.ball.0) * ((g.ball.1 + r) / g.ball.1);
                    let beside = [before.0.beside(true), after.0.beside(false)];
                    let [Some(a), Some(b)] = &beside else {
                        return Err(bad());
                    };
                    let curve =
                        Crossing::new([(&a.0, a.1), (&b.0, b.1)], corner, along, length, (ball, r))
                            .and_then(|mut c| c.curve(within))
                            .ok_or_else(bad)?;
                    let over = Extent1d::new(0.0, 1.0).ok_or_else(bad)?;
                    let crease = self.edge(&curve, over, [v, end], Origin::Edge(first))?;
                    ((end, share), Some(crease))
                }
            };
            let turn = turned(g.ball.0, &arrive, to.1, leave.0[0]).ok_or_else(bad)?;
            let face = rim.get(last).ok_or_else(bad)?.on.face();
            let arriving = self.section(&arrive, to, first)?;
            leaves.push(self.section(&leave, to, first)?);
            corners.push((Some(Piece::Corner(turn, to, face)), arriving, crease));
        }
        let mut pieces: Vec<Rolled> = Vec::with_capacity(2 * n);
        for (k, (piece, _)) in own.into_iter().enumerate() {
            let next = (k + 1) % n;
            let leave = leaves.get(k).ok_or_else(bad)?.clone();
            let back = corners.get(k).ok_or_else(bad)?.2.clone();
            let (corner, arrive, crease) = corners.get_mut(next).ok_or_else(bad)?;
            pieces.push(Rolled {
                piece,
                ends: [leave, arrive.clone()],
                creases: [back, crease.clone()],
            });
            if let Some(c) = corner.take() {
                let on = leaves.get(next).ok_or_else(bad)?.clone();
                pieces.push(Rolled {
                    piece: c,
                    ends: [arrive.clone(), on],
                    creases: [None, None],
                });
            }
        }

        // the feet on the sphere, once round from the first section's
        let start = leaves.first().ok_or_else(bad)?.ends[0];
        let w = self.point(start)? - g.centre;
        let x = crate::crease::unit(w - g.axis * w.dot(g.axis)).ok_or_else(bad)?;
        let from = middle(body, first).ok_or_else(bad)?;
        let corner = self.point(rim.first().ok_or_else(bad)?.ends[0])?;
        let m = corner_meridian(g, corner, r, from).ok_or_else(bad)?;
        let ball_at = m.contact(g, x, m.ball, -m.ball[0]).ok_or_else(bad)?;
        let mut rails: Vec<Rail> = Vec::with_capacity(pieces.len());
        for Rolled { piece, ends, .. } in &pieces {
            let feet = [ends[0].ends[0], ends[1].ends[0]];
            let at = self.azimuths(&ball_at, feet)?;
            let unit = Extent1d::new(0.0, 1.0).ok_or_else(bad)?;
            let (curve, over, gap) = match piece {
                Piece::Net(run, net) => (Curve::Nurbs(Arc::clone(&net.rail)), run.over, net.gap),
                Piece::Ring(..) => {
                    let p = self.point(feet[0])? - g.centre;
                    let h = p.dot(g.axis);
                    let f = Frame::new(g.centre + g.axis * h, g.axis, x).ok_or_else(bad)?;
                    let radius = Length::from_mm((p - g.axis * h).length());
                    let c = Circle::new(f, radius, Sense::Forward).map_err(|_| bad())?;
                    (Curve::Circle(c), at, within)
                }
                Piece::Corner(t, ..) => (t.rail.clone(), unit, within),
            };
            rails.push(Rail {
                curve,
                over,
                at: [at.min(), at.max()],
                ends: feet,
                gap,
                arcs: Vec::new(),
            });
        }
        let ball_face = self.ball_face(body, g, first)?;
        let none = BTreeMap::new();
        let ball = self.clip(ball_face, edges, &ball_at, &none, &mut rails, first)?;
        if !ball.arcs.is_empty() {
            return Err(bad());
        }
        let sphere = self.draft.face(ball_face).ok_or_else(bad)?.record().clone();

        let mut faces = Vec::with_capacity(pieces.len());
        let across = Vec2::new(0.0, 1.0);
        for (rolled, rail) in pieces.iter().zip(&rails) {
            let Rolled {
                piece,
                ends: [back, down],
                creases: [from, to],
            } = rolled;
            let mut uses = Vec::new();
            // a use along the net's or the turn's own side, off it by no more than the nets
            let side = |a: &Arc1, sense: Sense, at: Point2, way: Vec2| {
                let mut u = line(a, sense, at, way)?;
                u.bound = crate::insert::use_bound(Some(within)).ok()?;
                Some(u)
            };
            let along = Vec2::new(1.0, 0.0);
            let (surface, on, pole) = match piece {
                Piece::Net(run, net) => {
                    for e in &run.rim {
                        uses.push(self.on_net(g, run, net, e)?);
                    }
                    let surface = Surface::Nurbs(Arc::clone(&net.surface));
                    if let Some(a) = to {
                        uses.push(self.on(&surface, a, Sense::Forward)?);
                    }
                    let (lo, hi) = (run.over.min(), run.over.max());
                    uses.push(
                        side(down, Sense::Reversed, Point2::new(hi, 0.0), across)
                            .ok_or_else(bad)?,
                    );
                    for a in rail.arcs.iter().rev() {
                        uses.push(line(a, Sense::Reversed, Point2::ORIGIN, along).ok_or_else(bad)?);
                    }
                    uses.push(
                        side(back, Sense::Forward, Point2::new(lo, 0.0), across).ok_or_else(bad)?,
                    );
                    if let Some(a) = from {
                        uses.push(self.on(&surface, a, Sense::Reversed)?);
                    }
                    (surface, run.face(), false)
                }
                Piece::Ring(s, torus) => {
                    let surface = Surface::Torus(*torus);
                    for (e, ends) in &s.edges {
                        let edge = self.draft.edge(*e).ok_or_else(bad)?;
                        let own = edge.ends();
                        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                            return Err(bad());
                        };
                        let a = Arc1 {
                            id: *e,
                            curve: curve.clone(),
                            ends: own,
                            over: *interval,
                        };
                        let sense = if own[0] == ends[0] {
                            Sense::Forward
                        } else {
                            Sense::Reversed
                        };
                        uses.push(self.on(&surface, &a, sense)?);
                    }
                    if let Some(a) = to {
                        uses.push(self.on(&surface, a, Sense::Forward)?);
                    }
                    uses.push(self.on(&surface, down, Sense::Reversed)?);
                    for a in rail.arcs.iter().rev() {
                        uses.push(self.on(&surface, a, Sense::Reversed)?);
                    }
                    uses.push(self.on(&surface, back, Sense::Forward)?);
                    if let Some(a) = from {
                        uses.push(self.on(&surface, a, Sense::Reversed)?);
                    }
                    (surface, s.on.face(), false)
                }
                Piece::Corner(t, (v, share), face) => {
                    let across = Vec2::new(0.0, 1.0 / share);
                    let pole = EdgeGeom::new(EdgeShape::Collapsed, [*v, *v]);
                    let pole = self.draft.add_edge(pole)?;
                    self.draft.derive(pole, Origin::Edge(first))?;
                    let at = UseGeom::Point(Point2::new(0.0, 1.0));
                    uses.push(EdgeUse::new(pole, Sense::Forward, at));
                    let end = Point2::new(1.0, 0.0);
                    uses.push(side(down, Sense::Reversed, end, across).ok_or_else(bad)?);
                    for a in rail.arcs.iter().rev() {
                        uses.push(line(a, Sense::Reversed, Point2::ORIGIN, along).ok_or_else(bad)?);
                    }
                    uses.push(side(back, Sense::Forward, Point2::ORIGIN, across).ok_or_else(bad)?);
                    (t.surface.clone(), *face, true)
                }
            };
            if pole && !crate::insert::pole_loop(&mut uses, 0, &surface) {
                return Err(bad());
            }
            // smooth to the sphere along the first piece of its foot
            let foot = rail.arcs.first().ok_or_else(bad)?;
            let u = uses.iter().find(|u| u.edge == foot.id).ok_or_else(bad)?;
            let sides = self.as_sphere(&surface, u, &sphere, foot, first)?;
            let id = self.face(&surface, uses, sides, g.face, first)?;
            faces.push((id, Some(On::Rim(on))));
        }
        self.unwall(body, g, edges)?;
        self.clear(ball.dropped.iter())?;
        Ok(faces)
    }

    /// The edge of a section, from a foot of its own to `v`, at the section's parameter `share`.
    fn section(
        &mut self,
        s: &Three,
        (v, share): (VertexId, f64),
        first: EdgeId,
    ) -> Result<Arc1, InsertError> {
        let foot = self.draft.add_vertex(VertexRecord::new(s.0[0]))?;
        let c = curve(s).ok_or_else(|| self.bad.clone())?;
        let over = Extent1d::new(0.0, share).ok_or_else(|| self.bad.clone())?;
        self.edge(&c, over, [foot, v], Origin::Edge(first))
    }

    /// The sides of a face on `surface` smooth to the sphere's along `foot`, whose use on it is
    /// `u`.
    fn as_sphere(
        &mut self,
        surface: &Surface,
        u: &EdgeUse,
        sphere: &FaceRecord,
        foot: &Arc1,
        first: EdgeId,
    ) -> Result<[ShellId; 2], InsertError> {
        let there = self.on(&sphere.surface, foot, Sense::Forward)?;
        let normal = |s: &Surface, u: &EdgeUse| match &u.geom {
            UseGeom::Pcurve { curve, .. } => s.normal(curve.point(foot.over.mid()), ABOVE),
            UseGeom::Point(_) => None,
        };
        let (Some(a), Some(b)) = (normal(surface, u), normal(&sphere.surface, &there)) else {
            return Err(InsertError::Side { edge: first });
        };
        let [front, back] = sphere.sides;
        Ok(if Vec3::from(a).dot(Vec3::from(b)) >= 0.0 {
            [front, back]
        } else {
            [back, front]
        })
    }
}
