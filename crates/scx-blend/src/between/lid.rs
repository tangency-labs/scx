// Written for solidcorex. Apache-2.0.
//! An end of the filling that is not flat and square to the walls' axes: a slanting plane, a
//! ball, a cone or a cylinder across.
//!
//! However the walls end, the rounds between them are the same cylinders, so such an end is
//! only a cut: the filling is made past it and cut by the one surface that closes it. A
//! [`Lid`] is that surface, read as its height over the seat's plane. A line along the axes
//! meets a plane once and a quadric at the two roots of a quadratic; over the whole
//! [`Ground`] a lid is one root, which keeps the walls' ends graphs over their circles.
//!
//! **Which surface closes an end** ([`closing`]). The filling runs as far as both walls stand,
//! so it ends on the surface one wall ends on, carried on over the gap, where the other wall
//! ends on the same surface or goes on past it. Two surfaces that cross in the gap would leave
//! a crease nothing asked for; that is refused with the wall's edge and the face across it.

use core::f64::consts::{PI, TAU};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId};
use scx_make::{MakeError, block};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::BetweenError;
use super::section::{Ball, Shape};
use super::wall::{Read, Rim, Seat, Strip, material, turn};

/// The least share of its length a plane's normal has along the axes, and a quadric's leading
/// coefficient there: below it the surface runs along the walls rather than across them.
const LEAST_RISE: f64 = 1e-3;

/// The points an arc of the outline is read at, and the steps, each to two thirds, the least
/// value found there is narrowed down in: to a rounding of the arc's length.
const READ_AT: u32 = 32;
const NARROWED: u32 = 48;

/// A piece of the filling's outline: an arc, counter-clockwise about its centre, or the straight
/// piece on a flat wall.
#[derive(Debug, Clone, Copy)]
pub(super) enum Arc {
    /// An arc of a circle.
    Round {
        centre: Point2,
        radius: f64,
        /// Where it starts about the centre, and how far it turns.
        span: [f64; 2],
    },
    /// A straight piece from a point along a unit direction.
    Straight {
        from: Point2,
        along: Vec2,
        length: f64,
    },
}

impl Arc {
    fn of_strip(strip: &Strip) -> Self {
        let [start, over] = strip.span();
        match strip.shape {
            Shape::Round(radius) => Self::Round {
                centre: strip.centre,
                radius,
                span: [start, over],
            },
            Shape::Flat => Self::Straight {
                from: strip.centre + Vec2::new(0.0, start),
                along: Vec2::new(0.0, 1.0),
                length: over,
            },
        }
    }

    /// The part of `ball` between its feet that faces the gap: the shorter arc.
    fn of_ball(ball: &Ball) -> Self {
        let [a, b] = ball.feet.map(|f| {
            let d = f - ball.centre;
            fmath::atan2(d.y, d.x)
        });
        let there = turn(a, b);
        Self::Round {
            centre: ball.centre,
            radius: ball.radius,
            span: if there <= PI {
                [a, there]
            } else {
                [b, TAU - there]
            },
        }
    }

    /// How far it goes: the angle it turns, or its length.
    const fn over(&self) -> f64 {
        match self {
            Self::Round { span, .. } => span[1],
            Self::Straight { length, .. } => *length,
        }
    }

    /// The least value of `f` along the arc: read at its ends and evenly between them, and
    /// narrowed down on either side of the least of those. Below every number where `f` has no
    /// value somewhere (is not a number).
    fn least(&self, f: impl Fn(Point2) -> f64) -> f64 {
        let over = self.over();
        let f = |t: f64| f(self.at(t));
        let step = over / f64::from(READ_AT);
        let (mut at, mut least) = (0.0, f64::INFINITY);
        for i in 0..=READ_AT {
            let t = step * f64::from(i);
            let value = f(t);
            if value.is_nan() {
                return f64::NEG_INFINITY;
            }
            if value < least {
                (at, least) = (t, value);
            }
        }
        let (mut lo, mut hi) = ((at - step).max(0.0), (at + step).min(over));
        for _ in 0..NARROWED {
            let third = (hi - lo) / 3.0;
            let (l, h) = (f(lo + third), f(hi - third));
            least = least.min(l).min(h);
            if l < h {
                hi -= third;
            } else {
                lo += third;
            }
        }
        least
    }

    /// The point `t` past its start.
    fn at(&self, t: f64) -> Point2 {
        match self {
            Self::Round {
                centre,
                radius,
                span,
            } => {
                let angle = span[0] + t;
                *centre + Vec2::new(fmath::cos(angle), fmath::sin(angle)) * *radius
            }
            Self::Straight { from, along, .. } => *from + *along * t,
        }
    }
}

/// What the filling covers of the seat's plane.
#[derive(Debug, Clone, Copy)]
pub(super) struct Ground {
    /// A point inside its section: heights are compared there.
    pub(super) middle: Point2,
    /// A box round both walls, a flat one between its contacts, so round the section.
    over: Extent2d,
    /// The section's outline: along the two walls, and the rounds in front and behind.
    outline: [[Arc; 2]; 2],
}

impl Ground {
    pub(super) fn new(strips: &[Strip; 2], balls: &[Ball; 2]) -> Option<Self> {
        let [front, behind] = balls;
        let outline = [
            strips.each_ref().map(Arc::of_strip),
            balls.each_ref().map(Arc::of_ball),
        ];
        let corners = strips.iter().flat_map(|s| match s.shape {
            Shape::Round(radius) => {
                let r = Vec2::new(radius, radius);
                [s.centre - r, s.centre + r]
            }
            Shape::Flat => s.contacts,
        });
        let [[wall, _], _] = &outline;
        let across = behind.centre - front.centre;
        let middle = if let Some((_, to)) = across.length_and_unit()
            && front.faces(across)
            && behind.faces(-across)
        {
            // halfway across the waist
            let [f, b] = [
                front.centre + to.as_vec() * front.radius,
                behind.centre - to.as_vec() * behind.radius,
            ];
            f + (b - f) * 0.5
        } else {
            // out from the middle of the first wall, halfway to what is nearest
            let at = wall.at(wall.over() / 2.0);
            let [first, second] = strips;
            let to_second = match second.shape {
                Shape::Round(radius) => (at - second.centre).length() - radius,
                Shape::Flat => (at.x - second.centre.x).abs(),
            };
            let free = [front, behind]
                .map(|ball| (at - ball.centre).length() - ball.radius)
                .into_iter()
                .fold(to_second, f64::min);
            let out = match first.shape {
                Shape::Round(radius) => (at - first.centre) * (1.0 / radius),
                Shape::Flat => Vec2::new(first.toward, 0.0),
            };
            at + out * (free / 2.0)
        };
        Some(Self {
            middle,
            over: Extent2d::hull(corners)?,
            outline,
        })
    }

    /// A block over the ground from the height `at` to beyond `to`.
    pub(super) fn slab(
        &self,
        seat: &Seat,
        [at, to]: [f64; 2],
        cx: &mut Cx<'_>,
    ) -> Result<Brep, BetweenError> {
        let more = self.over.max_dimension() / 8.0;
        let margin = Vec2::new(more, more);
        let (lo, size) = (self.over.min() - margin, self.over.size() + margin * 2.0);
        let (from, to) = if at < to {
            (at, to + more)
        } else {
            (to - more, at)
        };
        let frame =
            Frame::new(seat.at(lo, from), seat.z, seat.x).ok_or(BetweenError::Definition)?;
        let size = [size.x, size.y, to - from].map(Length::from_mm);
        block(&frame, size, cx)
            .map(|b| b.body)
            .map_err(|e| match e {
                MakeError::Stopped(_) => BetweenError::Stopped,
                e => BetweenError::Make(e),
            })
    }

    fn arcs(&self) -> impl Iterator<Item = &Arc> {
        self.outline.iter().flatten()
    }

    /// The arc of the round in front, or of the one behind.
    pub(super) const fn round(&self, behind: bool) -> &Arc {
        let [_, [front, back]] = &self.outline;
        if behind { back } else { front }
    }
}

/// A quadric `|w|^2 - bend (w.axis)^2 = level`, `w` from its centre: a ball (`bend` 0), a
/// cylinder (1) or a cone about its apex (`1 / cos^2` of its half-angle, `level` 0), in the
/// seat's coordinates.
#[derive(Debug, Clone, Copy)]
struct Quadric {
    centre: Vec3,
    axis: Vec3,
    bend: f64,
    level: f64,
    /// The factor of the height's square, `1 - bend axis.z^2`.
    lead: f64,
    /// Whether this is the root whose height over the middle of both has the sign of `lead`.
    plus: bool,
}

impl Quadric {
    /// The middle of the two roots at `p` and the square of the distance from it to either,
    /// times `lead^2`.
    fn roots(&self, p: Point2) -> (f64, f64) {
        let (x, y) = (p.x - self.centre.x, p.y - self.centre.y);
        let along = x * self.axis.x + y * self.axis.y;
        let middle = self.centre.z + self.bend * along * self.axis.z / self.lead;
        (middle, self.square([x * x, x * y, y * y]))
    }

    /// The discriminant, a quadratic form in the offset from the centre.
    fn square(&self, [xx, xy, yy]: [f64; 3]) -> f64 {
        let (bx, by) = (self.bend * self.axis.x, self.bend * self.axis.y);
        self.lead * self.level
            + (bx * self.axis.x - self.lead) * xx
            + 2.0 * bx * self.axis.y * xy
            + (by * self.axis.y - self.lead) * yy
    }

    fn height(&self, p: Point2) -> Option<f64> {
        let (middle, square) = self.roots(p);
        let half = square.max(0.0).sqrt() / self.lead;
        (square > 0.0 || self.one_root()).then_some(if self.plus {
            middle + half
        } else {
            middle - half
        })
    }

    /// Whether this root is the greater.
    const fn upper(&self) -> bool {
        self.plus == (self.lead > 0.0)
    }

    /// Whether every line along the axes meets the surface once: a cone they run within the
    /// angle of. The other root is on its other nappe, which is no part of the surface.
    const fn one_root(&self) -> bool {
        self.lead < 0.0
    }

    /// The least and greatest middle of the roots over `over`, and of the distance from it to
    /// either; `None` where a line along the axes over `over` misses the quadric.
    fn spread(&self, over: &Extent2d) -> Option<[[f64; 2]; 2]> {
        let c = Point2::new(self.centre.x, self.centre.y);
        let (lo, hi) = (over.min() - c, over.max() - c);
        let corners = [[lo.x, lo.y], [lo.x, hi.y], [hi.x, lo.y], [hi.x, hi.y]];
        // a quadratic form is least and greatest over a box at a corner, at the turning point of
        // a side, or at its centre
        let (qx, qy) = (
            self.bend * self.axis.x * self.axis.x - self.lead,
            self.bend * self.axis.y * self.axis.y - self.lead,
        );
        let cross = self.bend * self.axis.x * self.axis.y;
        let turns = [
            [lo.x, -cross * lo.x / qy],
            [hi.x, -cross * hi.x / qy],
            [-cross * lo.y / qx, lo.y],
            [-cross * hi.y / qx, hi.y],
            [0.0, 0.0],
        ];
        let within = |[x, y]: &[f64; 2]| lo.x <= *x && *x <= hi.x && lo.y <= *y && *y <= hi.y;
        let range = |values: &mut dyn Iterator<Item = f64>| {
            values.fold([f64::INFINITY, f64::NEG_INFINITY], |[l, h], v| {
                [l.min(v), h.max(v)]
            })
        };
        let middle = range(
            &mut corners
                .iter()
                .map(|&[x, y]| self.roots(c + Vec2::new(x, y)).0),
        );
        let [least, most] = range(
            &mut corners
                .iter()
                .chain(turns.iter().filter(|t| within(t)))
                .map(|&[x, y]| self.square([x * x, x * y, y * y])),
        );
        ((least > 0.0 || self.one_root()) && most.is_finite()).then(|| {
            [
                middle,
                [least, most].map(|s| s.max(0.0).sqrt() / self.lead.abs()),
            ]
        })
    }
}

/// A lid's height over the seat's plane.
#[derive(Debug, Clone, Copy)]
enum Form {
    /// `at + slope . p`.
    Flat { at: f64, slope: Vec2 },
    /// A root of a quadric.
    Round(Quadric),
}

impl Form {
    /// The height of `surface` over the plane of `seat`, a quadric's at the root on whose side
    /// `on` lies, and whether the surface's normal points up along the axes; `None` for another
    /// kind and for one that runs along the walls.
    fn of(surface: &Surface, seat: &Seat, on: Option<Point3>) -> Option<(Self, bool)> {
        let here = |v: Vec3| Vec3::new(v.dot(seat.x), v.dot(seat.y), v.dot(seat.z));
        let (centre, axis, bend, level, sense) = match surface {
            Surface::Plane(p) => {
                let n = here(p.frame().z().into());
                if n.z.abs() < LEAST_RISE {
                    return None;
                }
                let slope = Vec2::new(-n.x / n.z, -n.y / n.z);
                // from the plane's point nearest the seat's axis, where it reaches there
                let o = here(p.frame().origin() - seat.origin);
                let at = o.z - slope.x * o.x - slope.y * o.y;
                return Some((Self::Flat { at, slope }, n.z > 0.0));
            }
            Surface::Sphere(s) => {
                let r = s.radius().mm();
                (s.frame().origin(), s.frame().z(), 0.0, r * r, s.sense())
            }
            Surface::Cylinder(c) => {
                let r = c.radius().mm();
                (c.frame().origin(), c.frame().z(), 1.0, r * r, c.sense())
            }
            Surface::Cone(c) => {
                let k = c.slope();
                let axis = c.frame().z();
                let apex = c.frame().origin() - Vec3::from(axis) * (c.radius().mm() / k);
                (apex, axis, 1.0 + k * k, 0.0, c.sense())
            }
            _ => return None,
        };
        let (centre, axis) = (here(centre - seat.origin), here(axis.into()));
        let lead = 1.0 - bend * axis.z * axis.z;
        if lead.abs() < LEAST_RISE {
            return None;
        }
        let mut quadric = Quadric {
            centre,
            axis,
            bend,
            level,
            lead,
            plus: true,
        };
        if let Some(on) = on {
            let p = here(on - seat.origin);
            let (middle, _) = quadric.roots(Point2::new(p.x, p.y));
            quadric.plus = (p.z - middle) * lead > 0.0;
        }
        // away from the axis the quadric's own function rises along the walls' as its root's sign
        let up = quadric.plus == (sense == Sense::Forward);
        Some((Self::Round(quadric), up))
    }

    fn height(&self, p: Point2) -> Option<f64> {
        match self {
            Self::Flat { at, slope } => Some(at + slope.x * p.x + slope.y * p.y),
            Self::Round(q) => q.height(p),
        }
    }
}

/// How far the filling is made past a lid it is cut by.
#[derive(Debug, Clone, Copy)]
pub(super) struct Past {
    /// The height the filling is made to: past the lid all over the ground.
    pub(super) to: f64,
    /// Where a quadric's other root lies on the filling's side of this one: the height it comes
    /// nearest to, and one that parts the two roots, where one does.
    pub(super) other: Option<(f64, Option<f64>)>,
}

/// A surface that closes an end of the filling, from the wall that ends on it.
#[derive(Debug, Clone)]
pub(super) struct Lid {
    /// The wall's edge on it, and the face across that edge.
    pub(super) edge: EdgeId,
    pub(super) face: FaceId,
    /// The face's surface.
    pub(super) by: Surface,
    /// Whether the surface's normal points up along the axes.
    normal_up: bool,
    /// Whether the face faces up, away from its material.
    pub(super) faces_up: bool,
    form: Form,
}

impl Lid {
    /// The surface of `face`, across the wall's `edge` through `on`, as a lid; `None` where it
    /// is no plane or quadric that lies across the walls all over `ground`.
    pub(super) fn read(
        body: &Brep,
        seat: &Seat,
        ground: &Ground,
        (edge, face): (EdgeId, FaceId),
        on: Point3,
    ) -> Option<Self> {
        let by = body.face(face)?.surface();
        let (form, normal_up) = Form::of(by, seat, Some(on))?;
        if let Form::Round(q) = &form {
            q.spread(&ground.over)?;
        }
        let (front, _) = material(body, face)?;
        Some(Self {
            edge,
            face,
            by: by.clone(),
            normal_up,
            faces_up: normal_up != front,
            form,
        })
    }

    /// The same lid, from another wall's `edge` on the `face` across it.
    pub(super) fn at(&self, (edge, face): (EdgeId, FaceId)) -> Self {
        Self {
            edge,
            face,
            ..self.clone()
        }
    }

    /// Its height at `p`: within the ground it has one.
    pub(super) fn height(&self, p: Point2) -> f64 {
        self.form.height(p).unwrap_or(f64::NAN)
    }

    /// The least and greatest height along `arc`.
    pub(super) fn along(&self, arc: &Arc) -> [f64; 2] {
        [
            arc.least(|p| self.height(p)),
            -arc.least(|p| -self.height(p)),
        ]
    }

    /// Whether the filling, below this lid where `upper` and above it otherwise, is in front of
    /// the surface.
    pub(super) fn filling_in_front(&self, upper: bool) -> bool {
        self.normal_up != upper
    }

    /// How far to make the filling past this lid at its `upper` end or the lower one, `None`
    /// where the quadric comes back over the filling before it is all past it.
    pub(super) fn past(&self, ground: &Ground, upper: bool) -> Option<Past> {
        let over = &ground.over;
        let margin = over.max_dimension();
        let away = if upper { 1.0 } else { -1.0 };
        let q = match &self.form {
            Form::Flat { at, slope } => {
                let (c, half) = (over.mid(), over.size() * 0.5);
                let most = slope.x.abs() * half.x + slope.y.abs() * half.y;
                let to = at + slope.x * c.x + slope.y * c.y + away * (most + margin);
                return Some(Past { to, other: None });
            }
            Form::Round(q) => q,
        };
        let [[low, high], [least, most]] = q.spread(over)?;
        if q.one_root() {
            let to = if upper { high + most } else { low - most };
            return Some(Past {
                to: to + away * margin,
                other: None,
            });
        }
        // a height every greater root is above and every lesser one below
        let parts = (high - low < 1.9 * least).then_some((low + high) / 2.0);
        if q.upper() == upper {
            let (to, other) = if upper {
                (high + most, high - least)
            } else {
                (low - most, low + least)
            };
            Some(Past {
                to: to + away * margin,
                other: Some((other, parts)),
            })
        } else {
            parts.map(|to| Past { to, other: None })
        }
    }

    /// Whether `face` lies on this lid's surface, within the resolution over its extent, and
    /// faces the same way along the axes.
    pub(super) fn holds(&self, body: &Brep, face: FaceId, seat: &Seat, ground: &Ground) -> bool {
        let zone = body.resolution().zone().mm();
        let Some(f) = body.face(face) else {
            return false;
        };
        let Some((mut form, normal_up)) = Form::of(f.surface(), seat, None) else {
            return false;
        };
        // the root the lid is at; the surface's own normal is read there
        let mut up = normal_up;
        let same = match (&mut form, &self.form) {
            (Form::Flat { at, slope }, Form::Flat { at: b, slope: s }) => {
                let reach = f
                    .uses()
                    .map(|u| (u.edge().start().point() - seat.origin).length())
                    .fold(1.0, f64::max);
                (*slope - *s).length() * reach <= zone && (*at - b).abs() <= zone
            }
            (Form::Round(q), Form::Round(own)) => {
                up = own.plus == normal_up;
                q.plus = own.plus;
                self.agrees(&form, ground, zone)
            }
            _ => false,
        };
        same && material(body, face).is_some_and(|(front, _)| (up != front) == self.faces_up)
    }

    /// Whether `other` has this lid's heights over the ground, within `zone`.
    fn agrees(&self, other: &Form, ground: &Ground, zone: f64) -> bool {
        let kind = matches!(
            (&self.form, other),
            (Form::Flat { .. }, Form::Flat { .. }) | (Form::Round(_), Form::Round(_))
        );
        let off = |p: Point2| {
            let h = other.height(p).unwrap_or(f64::NAN);
            (h - self.height(p)).abs()
        };
        kind && ground.arcs().all(|arc| arc.least(|p| -off(p)) >= -zone)
    }

    /// The refusal of this end.
    pub(super) const fn refused(&self) -> BetweenError {
        BetweenError::EndNotSquare {
            edge: self.edge,
            face: self.face,
        }
    }
}

/// How a face leaves a square rim of a wall, away from it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Leaves {
    /// It faces up along the axes, or down.
    Faces {
        /// Up.
        up: bool,
    },
    /// It goes on along the wall and draws in from it: a rounded rim.
    In,
}

/// How `face`, across a rim of radius `radius` about the axis through `centre` (at the rim's
/// height), leaves the rim: a ball, a cone or a ring about the same axis. `None` for any other
/// face, and for one that goes on along the wall and spreads from it.
pub(super) fn leaves(
    body: &Brep,
    face: FaceId,
    seat: &Seat,
    (centre, radius): (Point3, f64),
) -> Option<Leaves> {
    let (front, _) = material(body, face)?;
    let zone = body.resolution().zone().mm();
    // the way out of the quadric's or the ring's own inside at the rim, out from the axis and up
    let ([out, up], sense) = match body.face(face)?.surface() {
        Surface::Sphere(s) => {
            let up = seat.height(centre) - seat.height(s.frame().origin());
            ([radius, up], s.sense())
        }
        Surface::Cone(c) => {
            let k = c.slope();
            let along = Vec3::from(c.frame().z()).dot(seat.z);
            // its radius grows along its own axis by `k`
            ([1.0, -k * along], c.sense())
        }
        Surface::Torus(t) => {
            let o = t.frame().origin();
            let lean = Vec3::from(t.frame().z()).cross(seat.z).length();
            let up = seat.height(centre) - seat.height(o);
            let off = (centre - seat.z * up - o).length();
            if lean * (t.major().mm() + radius) > zone || off > zone {
                return None;
            }
            ([radius - t.major().mm(), up], t.sense())
        }
        _ => return None,
    };
    // the surface's normal points out of its inside where its sense is forward; the material is
    // on its front or behind it
    let away = if (sense == Sense::Forward) == front {
        -1.0
    } else {
        1.0
    };
    if up.abs() > 1e-9 * out.abs() {
        Some(Leaves::Faces {
            up: up * away > 0.0,
        })
    } else {
        // tangent to the wall: it draws in where the material is inside the ball or the ring, and
        // spreads from the wall as a rounded foot does where it is outside
        (out > 0.0 && away > 0.0).then_some(Leaves::In)
    }
}

/// How `face`, across a level rim of a flat wall that runs through `on` and faces `out`, leaves
/// the rim: a plane, or a cylinder along the rim. `None` for any other face, and for one that
/// goes on along the wall and does not draw in from it.
pub(super) fn leaves_flat(
    body: &Brep,
    face: FaceId,
    seat: &Seat,
    (on, out): (Point3, Vec3),
) -> Option<Leaves> {
    let (front, _) = material(body, face)?;
    // the direction out of the material, and whether the material is inside a cylinder
    let (n, inside) = match body.face(face)?.surface() {
        Surface::Plane(p) => {
            let n = Vec3::from(p.frame().z());
            (if front { -n } else { n }, false)
        }
        Surface::Cylinder(c) => {
            let axis = Vec3::from(c.frame().z());
            let d = on - c.frame().origin();
            let away = (d - axis * d.dot(axis)) * (1.0 / c.radius().mm());
            let inside = super::wall::turned_out(c) != front;
            (if inside { away } else { -away }, inside)
        }
        _ => return None,
    };
    let up = n.dot(seat.z);
    if up.abs() > 1e-9 {
        Some(Leaves::Faces { up: up > 0.0 })
    } else {
        (inside && n.dot(out) > 0.0).then_some(Leaves::In)
    }
}

/// The rims `read`'s wall ends on past the height `from` of the filling's `upper` end or its
/// lower one, at the ground's middle: the nearest, with every one at its height there.
fn ending(read: &Read, from: f64, upper: bool, zone: f64) -> Vec<&Rim> {
    let beyond = |r: &&Rim| {
        if upper {
            r.height >= from - zone
        } else {
            r.height <= from + zone
        }
    };
    let past = |r: &Rim| (r.height - from).abs();
    let nearest = read
        .rims()
        .iter()
        .filter(beyond)
        .map(past)
        .fold(f64::INFINITY, f64::min);
    read.rims()
        .iter()
        .filter(beyond)
        .filter(|r| past(r) <= nearest + zone)
        .collect()
}

/// The heights an edge must keep clear of for the filling between the ends `heights` (at the
/// ground's middle): as far as the lids there reach along the outline.
pub(super) fn window(reads: [&Read; 2], heights: [f64; 2], ground: &Ground, zone: f64) -> [f64; 2] {
    let [mut lower, mut upper] = heights;
    for read in reads {
        for (h, top) in heights.into_iter().zip([false, true]) {
            for lid in ending(read, h, top, zone)
                .iter()
                .filter_map(|r| r.lid.as_ref())
            {
                for arc in ground.arcs() {
                    let [l, u] = lid.along(arc);
                    if top {
                        upper = upper.max(u);
                    } else {
                        lower = lower.min(l);
                    }
                }
            }
        }
    }
    [lower, upper]
}

/// What closes an end of the filling.
#[derive(Debug, Clone)]
pub(super) struct Closing {
    /// The height at the ground's middle.
    pub(super) height: f64,
    /// The surface, `None` for a plane square to the axes.
    pub(super) lid: Option<Lid>,
    /// The faces the walls end on that lean and lie along it over the gap, to the resolution.
    pub(super) on: Vec<FaceId>,
}

/// What closes the filling's `upper` end or its lower one, about `height` at the ground's
/// middle (module docs).
///
/// # Errors
///
/// [`BetweenError::EndNotSquare`] where a wall ends on two surfaces across the gap, or the two
/// walls end on surfaces that cross in it.
pub(super) fn closing(
    reads: [&Read; 2],
    strips: &[Strip; 2],
    ground: &Ground,
    (height, upper): (f64, bool),
    zone: f64,
) -> Result<Closing, BetweenError> {
    let [a, b] = reads.map(|r| ending(r, height, upper, zone));
    let lean = |rims: &[&Rim]| rims.iter().find_map(|r| r.lid.clone());
    let Some(first) = lean(&a).or_else(|| lean(&b)) else {
        return Ok(Closing {
            height,
            lid: None,
            on: Vec::new(),
        });
    };
    // each wall's end is one surface, all across its strip
    let one = |rims: &[&Rim], strip: &Strip| -> Result<(f64, Option<Lid>), BetweenError> {
        let Some(start) = rims.first() else {
            return Err(first.refused());
        };
        let lid = start.lid.clone();
        let same = rims.iter().all(|r| match (&lid, &r.lid) {
            (Some(l), Some(m)) => l.agrees(&m.form, ground, zone),
            (None, None) => true,
            _ => false,
        });
        let [_, across] = strip.span();
        let covered: f64 = rims.iter().map(|r| r.within(strip)).sum();
        if same && strip.length(across - covered) <= 4.0 * zone {
            Ok((start.height, lid))
        } else {
            Err(lean(rims).unwrap_or_else(|| first.clone()).refused())
        }
    };
    let [strip_a, strip_b] = strips;
    let (end_a, end_b) = (one(&a, strip_a)?, one(&b, strip_b)?);
    let form = |(h, lid): &(f64, Option<Lid>)| {
        lid.as_ref().map_or(
            Form::Flat {
                at: *h,
                slope: Vec2::new(0.0, 0.0),
            },
            |l| l.form,
        )
    };
    let (form_a, form_b) = (form(&end_a), form(&end_b));
    // whether the wall that ends on `wall` along `arc` stands wherever `lid` ends the filling
    let stands = |lid: &Form, wall: &Form, arc: &Arc| {
        let above = |p: Point2| {
            let [l, w] = [lid, wall].map(|f| f.height(p).unwrap_or(f64::NAN));
            if upper { w - l } else { l - w }
        };
        arc.least(above) >= -zone
    };
    let [[arc_a, arc_b], _] = &ground.outline;
    let same = [&end_a, &end_b]
        .into_iter()
        .zip([&form_b, &form_a])
        .any(|((_, lid), other)| lid.as_ref().is_some_and(|l| l.agrees(other, ground, zone)));
    let (a_closes, b_closes) = (
        stands(&form_a, &form_b, arc_b),
        stands(&form_b, &form_a, arc_a),
    );
    let closing = |(height, lid): (f64, Option<Lid>), on: &[&[&Rim]]| Closing {
        height,
        lid,
        on: on
            .iter()
            .flat_map(|rims| rims.iter())
            .filter_map(|r| r.lid.as_ref())
            .map(|l| l.face)
            .collect(),
    };
    match (a_closes, b_closes) {
        // a square end within the zone of a leaning one stays the plane it is
        _ if same => Ok(closing(
            if end_b.1.is_none() { end_b } else { end_a },
            &[&a, &b],
        )),
        (true, false) => Ok(closing(end_a, &[&a])),
        (false, true) => Ok(closing(end_b, &[&b])),
        _ => Err(first.refused()),
    }
}

/// Whether the filling is thicker than `least` between the ends `lower` and `upper` (a height
/// at the ground's middle, or a lid) all round its outline.
pub(super) fn clear(ground: &Ground, [lower, upper]: [(f64, Option<&Lid>); 2], least: f64) -> bool {
    let at = |(h, lid): (f64, Option<&Lid>), p: Point2| lid.map_or(h, |l| l.height(p));
    let thick = |p: Point2| at(upper, p) - at(lower, p);
    thick(ground.middle) > least && ground.arcs().all(|arc| arc.least(thick) > least)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The least of a height that rises one way lies where the arc is farthest the other way,
    /// or at an end the arc stops at before.
    #[test]
    fn the_least_along_an_arc() {
        let arc = |span| Arc::Round {
            centre: Point2::new(2.0, 1.0),
            radius: 5.0,
            span,
        };
        for (span, far) in [([2.0, 3.0], PI), ([-1.0, 2.5], 1.5), ([3.5, 1.0], 3.5)] {
            let found = arc(span).least(|p| p.x);
            assert!((found - (2.0 + 5.0 * fmath::cos(far))).abs() < 1e-14);
        }
        let straight = Arc::Straight {
            from: Point2::new(3.0, -4.0),
            along: Vec2::new(0.0, 1.0),
            length: 6.0,
        };
        assert!((straight.least(|p| (p.y - 0.7).abs()) - 0.0).abs() < 1e-7);
        assert_eq!(straight.least(|p| -p.y), -2.0);
        let hole = arc([0.0, 1.0]).least(|p| if p.y > 3.0 { f64::NAN } else { p.y });
        assert!(hole < f64::MIN);
    }
}
