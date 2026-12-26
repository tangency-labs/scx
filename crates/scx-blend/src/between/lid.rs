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
//!
//! **Two ends that meet.** Inside the section the filling is then pierced: under a dish that goes
//! through the floor the floor shows in a ring, and what is added is the material between the
//! two. Where they cross on the outline a round, or a wall, is parted in two; a round is one
//! face, so that is refused, once the filling is cut or where the wall's own end is read.

use core::f64::consts::{PI, TAU};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId};
use scx_make::block;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::jet::Jet2;
use scx_num::ring::Ring;
use scx_num::trig::Trig;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::BetweenError;
use super::section::Ball;
use super::wall::{Read, Rim, Seat, Strip, material, turn};

/// The least share of its length a plane's normal has along the axes, and a quadric's leading
/// coefficient there: below it the surface runs along the walls rather than across them.
const LEAST_RISE: f64 = 1e-3;

/// How near a search tells a height, in zones: far below what any end is compared at.
const FINE: f64 = 1e-4;

/// The boxes a search reads before it leaves a comparison open. One that is not within a
/// rounding of its bound takes some tens.
const MOST_READ: usize = 1 << 13;

/// What the searches spend, and what ends them.
pub(super) struct Work<'a> {
    pub(super) budget: &'a mut Budget,
    pub(super) stop: &'a Stop,
}

impl Work<'_> {
    fn read(&mut self, boxes: usize) -> Result<(), BetweenError> {
        self.stop.check()?;
        self.budget
            .charge(boxes as u64)
            .map_err(BetweenError::Exhausted)
    }
}

/// How far a search for a least value goes.
#[derive(Clone, Copy)]
enum Until {
    /// The least is known within this.
    Within(f64),
    /// The least is known to lie above this, or a value is known to lie below it.
    Told(f64),
}

/// Whether `[least, some]`, the bounds [`Until::Told`] of `bar` leaves, tell that every value
/// lies above it. `false` also where that is left open: each caller then refuses the end.
fn above([least, _]: [f64; 2], bar: f64) -> bool {
    least > bar
}

/// An arc of the filling's outline, counter-clockwise about its centre.
#[derive(Debug, Clone, Copy)]
pub(super) struct Arc {
    centre: Point2,
    radius: f64,
    /// Where it starts about the centre, and how far it turns.
    span: [f64; 2],
}

impl Arc {
    fn of_strip(strip: &Strip) -> Self {
        Self {
            centre: strip.centre,
            radius: strip.radius,
            span: strip.span(),
        }
    }

    /// The part of `ball` between its feet that faces the gap: the shorter arc.
    fn of_ball(ball: &Ball) -> Self {
        let [a, b] = ball.feet.map(|f| {
            let d = f - ball.centre;
            fmath::atan2(d.y, d.x)
        });
        let there = turn(a, b);
        Self {
            centre: ball.centre,
            radius: ball.radius,
            span: if there <= PI {
                [a, there]
            } else {
                [b, TAU - there]
            },
        }
    }

    /// Bounds of the least value of `f` along the arc: a number no value of it is below, and
    /// one some value of it is not above. The arc is halved where it is not told yet; each part
    /// is bounded by its two ends where `f` only rises or falls over it, and by its second-order
    /// expansion otherwise. The first is below every number where `f` has no value somewhere.
    fn least(
        &self,
        f: &dyn Fn([Jet2; 2]) -> Jet2,
        until: Until,
        work: &mut Work<'_>,
    ) -> Result<[f64; 2], BetweenError> {
        let [start, over] = self.span;
        let at = |t: Ivl| {
            let (sin, cos) = Jet2::variable(Ivl::from(start) + t).sin_cos();
            let [x, y, r] = [self.centre.x, self.centre.y, self.radius].map(Jet2::lift);
            f([x + r * cos, y + r * sin])
        };
        let (mut least, mut some) = (f64::INFINITY, f64::INFINITY);
        let (mut open, mut read) = (vec![[0.0, over]], 0);
        while !open.is_empty() {
            work.read(open.len())?;
            read += open.len();
            let mut left = Vec::new();
            for [a, b] in open {
                let mid = f64::midpoint(a, b);
                let [first, middle, last] = [a, mid, b].map(|t| at(Ivl::from(t)));
                let ends = [first.f, middle.f, last.f];
                if ends.iter().any(|v| !v.is_finite()) {
                    return Ok([f64::NEG_INFINITY, some]);
                }
                some = ends.iter().fold(some, |s, v| s.min(v.hi));
                let whole = at(Ivl::new(a, b));
                let off = Ivl::new(a, b) - Ivl::from(mid);
                let low = if whole.d1.lo >= 0.0 {
                    first.f.lo
                } else if whole.d1.hi <= 0.0 {
                    last.f.lo
                } else {
                    let half = Ivl::from(0.5) * whole.d2 * off.square();
                    let second = middle.f + middle.d1 * off + half;
                    // `max` passes over what is not a number
                    whole.f.lo.max(second.lo)
                };
                left.push(([a, b], low));
            }
            let enough = match until {
                Until::Within(width) => some - width,
                Until::Told(bar) if some <= bar => return Ok([f64::NEG_INFINITY, some]),
                Until::Told(bar) => bar,
            };
            open = Vec::new();
            for ([a, b], low) in left {
                let mid = f64::midpoint(a, b);
                if low > enough || read >= MOST_READ || mid <= a || mid >= b {
                    least = least.min(low);
                } else {
                    open.extend([[a, mid], [mid, b]]);
                }
            }
        }
        Ok([least, some])
    }

    /// The least and the greatest value of `f` along the arc, each moved out by no more than
    /// `width`.
    fn range(
        &self,
        f: &dyn Fn([Jet2; 2]) -> Jet2,
        width: f64,
        work: &mut Work<'_>,
    ) -> Result<[f64; 2], BetweenError> {
        let [least, _] = self.least(f, Until::Within(width), work)?;
        let [most, _] = self.least(&|p| -f(p), Until::Within(width), work)?;
        Ok([least, -most])
    }

    /// The point `t` past its start.
    fn at(&self, t: f64) -> Point2 {
        let angle = self.span[0] + t;
        self.centre + Vec2::new(fmath::cos(angle), fmath::sin(angle)) * self.radius
    }
}

/// What the filling covers of the seat's plane.
#[derive(Debug, Clone, Copy)]
pub(super) struct Ground {
    /// A point of its section, on its edge where the walls touch: heights are compared there.
    pub(super) middle: Point2,
    /// A box round both walls' circles, so round the section.
    extent: Extent2d,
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
        let corners = strips.iter().flat_map(|s| {
            let r = Vec2::new(s.radius, s.radius);
            [s.centre - r, s.centre + r]
        });
        let [[wall, other], [_, _]] = &outline;
        let across = behind.centre - front.centre;
        // halfway across the waist, unless that lies in a wall: beside unlike walls that nearly
        // touch the balls come nearest to each other over the lesser one
        let waist = across.length_and_unit().and_then(|(_, to)| {
            let [f, b] = [
                front.centre + to.as_vec() * front.radius,
                behind.centre - to.as_vec() * behind.radius,
            ];
            let at = f + (b - f) * 0.5;
            let free = [wall, other]
                .iter()
                .all(|w| (at - w.centre).length() > w.radius);
            (free && front.faces(across) && behind.faces(-across)).then_some(at)
        });
        let middle = waist.unwrap_or_else(|| {
            // out from the middle of the first wall, halfway to what is nearest
            let at = wall.at(wall.span[1] / 2.0);
            let free = [front, behind]
                .map(|ball| (at - ball.centre).length() - ball.radius)
                .into_iter()
                .fold((at - other.centre).length() - other.radius, f64::min);
            at + (at - wall.centre) * (free.max(0.0) / 2.0 / wall.radius)
        });
        Some(Self {
            middle,
            extent: Extent2d::hull(corners)?,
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
        let more = self.extent.max_dimension() / 8.0;
        let margin = Vec2::new(more, more);
        let (lo, size) = (
            self.extent.min() - margin,
            self.extent.size() + margin * 2.0,
        );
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
            .map_err(BetweenError::make)
    }

    fn arcs(&self) -> impl Iterator<Item = &Arc> {
        self.outline.iter().flatten()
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
    /// The way from the centre to `p`, in the seat's plane.
    fn off<T: Trig>(&self, [x, y]: [T; 2]) -> [T; 2] {
        [x - T::lift(self.centre.x), y - T::lift(self.centre.y)]
    }

    /// The middle of the two roots at `p`.
    fn middle<T: Trig>(&self, p: [T; 2]) -> T {
        let [x, y] = self.off(p);
        let along = x * T::lift(self.axis.x) + y * T::lift(self.axis.y);
        T::lift(self.centre.z) + T::lift(self.bend * self.axis.z / self.lead) * along
    }

    /// The square of the distance from the middle of the roots at `p` to either, times `lead^2`:
    /// the discriminant, a quadratic form in the offset from the centre.
    fn square<T: Trig>(&self, p: [T; 2]) -> T {
        let [x, y] = self.off(p);
        let (bx, by) = (self.bend * self.axis.x, self.bend * self.axis.y);
        T::lift(self.lead * self.level)
            + T::lift(bx * self.axis.x - self.lead) * x.sqr()
            + T::lift(2.0 * bx * self.axis.y) * (x * y)
            + T::lift(by * self.axis.y - self.lead) * y.sqr()
    }

    /// The height of this root at `p`, no number where there is none.
    fn value<T: Trig>(&self, p: [T; 2]) -> T {
        let half = self.square(p).sqrt() / T::lift(self.lead);
        if self.plus {
            self.middle(p) + half
        } else {
            self.middle(p) - half
        }
    }

    fn height(&self, p: Point2) -> Option<f64> {
        let p = [p.x, p.y];
        let square = self.square(p);
        let half = square.max(0.0).sqrt() / self.lead;
        let half = if self.plus { half } else { -half };
        (square > 0.0 || self.one_root()).then_some(self.middle(p) + half)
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

    /// The least and greatest middle of the roots over the section of `ground`, and of the
    /// distance from it to either; `None` where a line along the axes there misses the quadric.
    /// The surface may end short of the section elsewhere: only the filling is cut by it.
    fn spread(
        &self,
        ground: &Ground,
        fine: f64,
        work: &mut Work<'_>,
    ) -> Result<Option<[[f64; 2]; 2]>, BetweenError> {
        // the middle is linear, so least and greatest on the outline; and so is the discriminant,
        // a quadratic form, or at its centre, taken in wherever that may be in the section
        let size = ground.extent.max_dimension();
        let far = size * size + self.level.abs();
        let mut middle = [f64::INFINITY, f64::NEG_INFINITY];
        let [mut least, mut most] = middle;
        for arc in ground.arcs() {
            let [l, h] = arc.range(&|p| self.middle(p), fine, work)?;
            middle = [middle[0].min(l), middle[1].max(h)];
            let [l, h] = arc.range(&|p| self.square(p), far * 1e-9, work)?;
            (least, most) = (least.min(l), most.max(h));
        }
        let centre = Point2::new(self.centre.x, self.centre.y);
        if ground.extent.contains_point(centre, 0.0) {
            let there = self.square([centre.x, centre.y]);
            (least, most) = (least.min(there), most.max(there));
        }
        let covers = (least > 0.0 || self.one_root()) && most.is_finite();
        Ok(covers.then(|| {
            [
                middle,
                [least, most].map(|s| s.max(0.0).sqrt() / self.lead.abs()),
            ]
        }))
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
            let middle = quadric.middle([p.x, p.y]);
            quadric.plus = (p.z - middle) * lead > 0.0;
        }
        // away from the axis the quadric's own function rises along the walls' as its root's sign
        let up = quadric.plus == (sense == Sense::Forward);
        Some((Self::Round(quadric), up))
    }

    /// The height at `p`, enclosed where `p` is; no number where a quadric has none.
    fn value<T: Trig>(&self, [x, y]: [T; 2]) -> T {
        match self {
            Self::Flat { at, slope } => T::lift(*at) + T::lift(slope.x) * x + T::lift(slope.y) * y,
            Self::Round(q) => q.value([x, y]),
        }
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
    /// The height the filling is made to: past the lid all over its section.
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
    /// The least and greatest height along each arc of the ground's outline.
    along: [[[f64; 2]; 2]; 2],
    /// A quadric's [`Quadric::spread`].
    spread: Option<[[f64; 2]; 2]>,
}

impl Lid {
    /// The surface of `face`, across the wall's `edge` through `on`, as a lid; `None` where it
    /// is no plane or quadric that lies across the walls all over the section of `ground`.
    pub(super) fn read(
        body: &Brep,
        seat: &Seat,
        ground: &Ground,
        (edge, face): (EdgeId, FaceId),
        on: Point3,
        work: &mut Work<'_>,
    ) -> Result<Option<Self>, BetweenError> {
        let Some((by, (front, _))) = body.face(face).zip(material(body, face)) else {
            return Ok(None);
        };
        let by = by.surface();
        let Some((form, normal_up)) = Form::of(by, seat, Some(on)) else {
            return Ok(None);
        };
        let fine = body.resolution().zone().mm() * FINE;
        let spread = match &form {
            Form::Flat { .. } => None,
            Form::Round(q) => {
                let Some(spread) = q.spread(ground, fine, work)? else {
                    return Ok(None);
                };
                Some(spread)
            }
        };
        let mut along = [[[0.0; 2]; 2]; 2];
        for (pair, arcs) in along.iter_mut().zip(&ground.outline) {
            for (out, arc) in pair.iter_mut().zip(arcs) {
                *out = arc.range(&|p| form.value(p), fine, work)?;
            }
        }
        Ok(Some(Self {
            edge,
            face,
            by: by.clone(),
            normal_up,
            faces_up: normal_up != front,
            form,
            along,
            spread,
        }))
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

    /// The least and greatest height along the round in front, or along the one `behind`.
    pub(super) const fn along_round(&self, behind: bool) -> [f64; 2] {
        let [_, [front, back]] = self.along;
        if behind { back } else { front }
    }

    /// The least and greatest height along the whole outline.
    pub(super) fn over(&self) -> [f64; 2] {
        let all = self.along.iter().flatten();
        all.fold([f64::INFINITY, f64::NEG_INFINITY], |[l, h], [a, b]| {
            [l.min(*a), h.max(*b)]
        })
    }

    /// Whether the filling, below this lid where `upper` and above it otherwise, is in front of
    /// the surface.
    pub(super) fn filling_in_front(&self, upper: bool) -> bool {
        self.normal_up != upper
    }

    /// How far to make the filling past this lid at its `upper` end or the lower one, `None`
    /// where the quadric comes back over the filling before it is all past it.
    pub(super) fn past(&self, ground: &Ground, upper: bool) -> Option<Past> {
        let over = &ground.extent;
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
        let [[low, high], [least, most]] = self.spread?;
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
    pub(super) fn holds(
        &self,
        body: &Brep,
        face: FaceId,
        (seat, ground): (&Seat, &Ground),
        work: &mut Work<'_>,
    ) -> Result<bool, BetweenError> {
        let zone = body.resolution().zone().mm();
        let Some(f) = body.face(face) else {
            return Ok(false);
        };
        let Some((mut form, normal_up)) = Form::of(f.surface(), seat, None) else {
            return Ok(false);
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
                self.agrees(&form, ground, zone, work)?
            }
            _ => false,
        };
        let faces = material(body, face).map(|(front, _)| up != front);
        Ok(same && faces == Some(self.faces_up))
    }

    /// Whether `other` has this lid's heights over the ground, within `zone`, proved.
    fn agrees(
        &self,
        other: &Form,
        ground: &Ground,
        zone: f64,
        work: &mut Work<'_>,
    ) -> Result<bool, BetweenError> {
        let kind = matches!(
            (&self.form, other),
            (Form::Flat { .. }, Form::Flat { .. }) | (Form::Round(_), Form::Round(_))
        );
        if !kind {
            return Ok(false);
        }
        for arc in ground.arcs() {
            for (one, two) in [(&self.form, other), (other, &self.form)] {
                let off = |p: [Jet2; 2]| one.value(p) - two.value(p);
                if !above(arc.least(&off, Until::Told(-zone), work)?, -zone) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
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
pub(super) fn window(reads: [&Read; 2], heights: [f64; 2], zone: f64) -> [f64; 2] {
    let [mut lower, mut upper] = heights;
    for read in reads {
        for (h, top) in heights.into_iter().zip([false, true]) {
            for lid in ending(read, h, top, zone)
                .iter()
                .filter_map(|r| r.lid.as_ref())
            {
                let [l, u] = lid.over();
                if top {
                    upper = upper.max(u);
                } else {
                    lower = lower.min(l);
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
    work: &mut Work<'_>,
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
    let mut one = |rims: &[&Rim], strip: &Strip| -> Result<(f64, Option<Lid>), BetweenError> {
        let Some(start) = rims.first() else {
            return Err(first.refused());
        };
        let lid = start.lid.clone();
        let mut same = true;
        for r in rims {
            same = same
                && match (&lid, &r.lid) {
                    (Some(l), Some(m)) => l.agrees(&m.form, ground, zone, work)?,
                    (None, None) => true,
                    _ => false,
                };
        }
        let [_, across] = strip.span();
        let covered: f64 = rims.iter().map(|r| r.within(strip)).sum();
        if same && (across - covered) * strip.radius <= 4.0 * zone + strip.unrimmed(zone) {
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
    let mut same = false;
    for ((_, lid), other) in [(&end_a, &form_b), (&end_b, &form_a)] {
        if let Some(lid) = lid {
            same = same || lid.agrees(other, ground, zone, work)?;
        }
    }
    // whether the wall that ends on `wall` along `arc` stands wherever `lid` ends the filling
    let mut stands = |lid: &Form, wall: &Form, arc: &Arc| {
        let over = |p: [Jet2; 2]| {
            let [l, w] = [lid, wall].map(|f| f.value(p));
            if upper { w - l } else { l - w }
        };
        let least = arc.least(&over, Until::Told(-zone), work)?;
        Ok::<_, BetweenError>(above(least, -zone))
    };
    let [[arc_a, arc_b], _] = &ground.outline;
    let (a_closes, b_closes) = (
        stands(&form_a, &form_b, arc_b)?,
        stands(&form_b, &form_a, arc_a)?,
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

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_num::trig::Ranged;

    use super::*;

    /// The least of a height that rises one way lies where the arc is farthest the other way,
    /// or at an end the arc stops at before; a height with no value somewhere has none.
    #[test]
    fn the_least_along_an_arc() {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut work = Work {
            budget: &mut budget,
            stop: &stop,
        };
        let arc = |span| Arc {
            centre: Point2::new(2.0, 1.0),
            radius: 5.0,
            span,
        };
        for (span, far) in [([2.0, 3.0], PI), ([-1.0, 2.5], 1.5), ([3.5, 1.0], 3.5)] {
            let want = 2.0 + 5.0 * fmath::cos(far);
            let [least, some] = arc(span)
                .least(&|[x, _]| x, Until::Within(1e-9), &mut work)
                .unwrap();
            assert!(least <= want && want <= some + 1e-14 && some - least <= 1e-9);
            // a bar on either side of it is told
            for (bar, over) in [(want - 1e-9, true), (want + 1e-9, false)] {
                let told = arc(span).least(&|[x, _]| x, Until::Told(bar), &mut work);
                assert_eq!(above(told.unwrap(), bar), over);
            }
        }
        let root = |[_, y]: [Jet2; 2]| (Jet2::lift(3.0) - y).sqrt();
        let hole = arc([0.0, 1.0]).least(&root, Until::Within(1e-9), &mut work);
        assert!(hole.unwrap()[0] < f64::MIN);
    }

    /// Two equal heights are never told to lie above each other, and the search ends.
    #[test]
    fn a_comparison_left_open_ends() {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut work = Work {
            budget: &mut budget,
            stop: &stop,
        };
        let arc = Arc {
            centre: Point2::new(0.0, 0.0),
            radius: 15.0,
            span: [-1.0, 2.0],
        };
        let zero = |[x, y]: [Jet2; 2]| x.sqr() + y.sqr() - Jet2::lift(225.0);
        let told = arc.least(&zero, Until::Told(0.0), &mut work).unwrap();
        assert!(!above(told, 0.0));
        assert!(budget.used() < 1 << 15);
    }
}
