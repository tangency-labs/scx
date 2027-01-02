// Written for solidcorex. Apache-2.0.
//! The walls of a body cut just under a flat floor (row `PF10873`). Where a foot's round is joined to a
//! floor that another blend covers in part, the floor's outline is carried on under that blend from the
//! sides beside it. No rim of the floor says whether that is where the body's walls run there: a tab of the
//! plate, a notch, a corner or an opening may lie wholly under the blend. The section does say it, however
//! the walls are divided and whatever stands on them: it is read from every face of the body, none reached
//! by steps from the blend.
//!
//! The outline is taken only where, within the ring the round passes over, the section is exactly the
//! outline's own sides ([`Section::is_told`]): no wall but those the floor's rims show and the lines carried
//! on, and a wall all along each of those lines. A wall is told by where it is, never by which face it is on:
//! another loop or a further piece of a face whose rim is known is a wall like any other. What is not read in
//! closed form (a net, a surface about another axis, a curved edge where it is cut) is held by its box, and
//! denies the outline if that comes within the ring; so does a body with no level to cut it at.

use core::f64::consts::TAU;
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, Finished, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::eft::{two_prod, two_sum};
use scx_num::expansion::{Expansion, cross3, difference3, dot3, point3, vec3};
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Definition, Generator, Plane, Surface};

use crate::chain::outward;
use crate::fill_past_rim::{SQUARE, any_square_to};
use crate::foot_on_foot::Paced;
use crate::swath::{Swath, Trace, is_rough};

/// A piece of a plane wall where it meets the floor's plane.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Flat {
    /// The way out of the material, in the floor's plane.
    out: Vec3,
    ends: [Point3; 2],
}

/// A length along a direction, in two parts whose sum it is, the second below the last bit of the first: what
/// is left of two that nearly cancel is as good as either.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Far(f64, f64);

impl Far {
    /// How far `p` is from `from` along `way`.
    fn along(way: Vec3, p: Point3, from: Point3) -> Self {
        let mut sum = Self(0.0, 0.0);
        for (w, p, q) in [
            (way.x, p.x, from.x),
            (way.y, p.y, from.y),
            (way.z, p.z, from.z),
        ] {
            let (d, rest) = two_sum(p, -q);
            let (x, low) = two_prod(w, d);
            let (hi, lo) = two_sum(sum.0, x);
            let (hi, lo) = two_sum(hi, lo + (sum.1 + (low + w * rest)));
            sum = Self(hi, lo);
        }
        sum
    }

    /// `self` less `other`, rounded once.
    fn less(self, other: Self) -> f64 {
        let (hi, lo) = two_sum(self.0, -other.0);
        hi + (lo + (self.1 - other.1))
    }

    /// It, rounded once.
    fn whole(self) -> f64 {
        self.0 + self.1
    }

    fn order(&self, other: &Self) -> Ordering {
        (self.0.total_cmp(&other.0)).then(self.1.total_cmp(&other.1))
    }

    fn max(self, other: Self) -> Self {
        if self.order(&other).is_lt() {
            other
        } else {
            self
        }
    }

    /// Whether it is no longer than `tol` either way.
    fn within(self, tol: f64) -> bool {
        self.less(Self(tol, 0.0)) <= 0.0 && self.less(Self(-tol, 0.0)) >= 0.0
    }
}

/// The line of a plane wall in the floor's plane, by its values: the way out of the material, and how far along
/// that it lies, exactly. Two are one only where both are the same, however near they are.
#[derive(Clone, Debug)]
struct Support {
    out: Vec3,
    height: Expansion,
}

impl Support {
    fn of(w: &Flat) -> Self {
        let height = dot3(&point3(w.ends[0]), &vec3(w.out));
        Self { out: w.out, height }
    }
}

impl Ord for Support {
    fn cmp(&self, other: &Self) -> Ordering {
        let bits = |v: Vec3| [v.x, v.y, v.z].map(f64::to_bits);
        (bits(self.out).cmp(&bits(other.out)))
            .then_with(|| self.height.sub(&other.height).sign().cmp(&0))
    }
}

impl PartialOrd for Support {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for Support {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl Eq for Support {}

/// A plane wall's line as it is read: the way out of the material, and a place on it that its distances are
/// taken from, so that they are as good as the points, however far off the swath's centre is.
#[derive(Clone, Copy, Debug)]
struct Line {
    out: Vec3,
    at: Point3,
}

impl Line {
    /// Whether the whole of `piece` lies on it within `tol`, the material on the same side: the piece is then
    /// gathered on it. The piece's own line need not run along the whole of what else is.
    fn gathers(self, piece: &Flat, tol: f64) -> bool {
        piece.out.dot(self.out) > 0.0
            && piece.out.cross(self.out).length() <= SQUARE
            && (piece.ends.iter()).all(|p| Far::along(self.out, *p, self.at).within(tol))
    }
}

/// Whether the piece of a line runs on in `swath` over more than `least`: the line that passes the centre at any
/// of `heights` along `out`, over `span` along `way`. All of them are told from the centre and rounded only
/// then, so that none is less good for how far off the line starts.
fn runs_in(
    swath: &Swath,
    (out, heights): (Vec3, [f64; 2]),
    (way, span): (Vec3, [Far; 2]),
    least: f64,
) -> bool {
    let span = span.map(Far::whole);
    (heights.iter())
        .filter_map(|h| swath.run((out, *h), way, span))
        .any(|t| swath.enters(&t, least))
}

/// Whether the wall `w` may run in `swath`, read along its own two ends. One no longer than the resolution is
/// not told from them.
fn reaches(w: &Flat, (swath, up): (&Swath, Vec3)) -> bool {
    let centre = swath.centre();
    let [a, b] = w.ends;
    let along = (b - a) - up * (b - a).dot(up);
    let long = along.length();
    if swath.is_rough(0.0) || long.is_nan() || long <= swath.tol() {
        return true;
    }
    let way = along * (1.0 / long);
    let out = way.cross(up);
    let heights = w.ends.map(|p| Far::along(out, p, centre).whole());
    let span = w.ends.map(|p| Far::along(way, p, centre));
    runs_in(swath, (out, heights), (way, span), 0.0)
}

/// A piece of a cylinder or a cone about the floor's normal where it meets the floor's plane.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Bent {
    /// Whether the way out of the material is away from the axis.
    outside: bool,
    centre: Point3,
    radius: f64,
    /// Where it starts, as a direction from the axis, and the angle it runs on from there round the floor's
    /// normal, a whole turn at most.
    from: Vec3,
    turn: f64,
}

/// The section of a body just under a floor, each wall of it read where it meets the floor's plane.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Section {
    /// The floor's plane, and how far that may lie off the floor.
    floor: (Point3, Vec3),
    off: f64,
    flat: Vec<Flat>,
    bent: Vec<Bent>,
    /// For each face it cuts that is not read, a box that holds it (`None`: it has none).
    held: Vec<Option<Extent3d>>,
    /// The body has no level to cut it at.
    unread: bool,
}

/// A side of the outline: the rim of the floor it lies on, and where the outline runs along that rim's line
/// past the rim.
pub(crate) type CarriedOn = (EdgeId, [Point3; 2]);

/// The cap on the estimated price of one box, in reads of a curve's or a surface's own data, paid for ahead: the
/// stop is not asked while they are done.
const MOST_READS: usize = 1 << 18;

/// The steps an analytic curve's box, or a face's of one use, is paid as.
const BOX: usize = 8;

/// The heights an edge's curve or a face's surface may take, and a box that holds it.
type Reach = ([f64; 2], Option<Extent3d>);

/// Heights that are not known.
const ANY: [f64; 2] = [f64::NEG_INFINITY, f64::INFINITY];

/// The least and the most of `points` along `up` from `on`.
fn heights(points: &[Point3], (on, up): (Point3, Vec3)) -> [f64; 2] {
    points
        .iter()
        .map(|p| (*p - on).dot(up))
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], h| {
            [lo.min(h), hi.max(h)]
        })
}

/// The heights a box takes in, and what those are rounded by; every height where there is none.
fn held(of: Option<Extent3d>, floor: (Point3, Vec3)) -> [f64; 2] {
    of.map_or(ANY, |b| {
        let corners = b.corners();
        let size = (corners.iter()).fold(0.0_f64, |m, p| m.max((*p - floor.0).length()));
        let off = 16.0 * f64::EPSILON * size;
        let [lo, hi] = heights(&corners, floor);
        [lo - off, hi + off]
    })
}

fn along(a: Vec3, up: Vec3) -> bool {
    a.cross(up).length() <= SQUARE
}

/// How far the edge `e` reaches, paid for before it is read: its ends where it is straight, else its curve's
/// box, met for a circle and an ellipse with the heights of the whole of it, which are no wider where the floor
/// is level with no axis. A curve of too many
/// points is not read.
fn edge_reach<E: From<Exhausted> + From<Stopped>>(
    e: Edge<'_, Finished>,
    floor: (Point3, Vec3),
    paced: &mut Paced,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Reach, E> {
    let ends = [e.start().point(), e.end().point()];
    let curve = match e.shape() {
        EdgeShape::Curve { curve, .. } => curve,
        EdgeShape::Collapsed => return Ok((heights(&ends, floor), Extent3d::hull(ends))),
    };
    let round = |f: &scx_num::frame::Frame, [a, b]: [f64; 2]| {
        let up = floor.1;
        let wide = fmath::hypot(a * Vec3::from(f.x()).dot(up), b * Vec3::from(f.y()).dot(up));
        let from = f.origin() - floor.0;
        let (at, off) = (
            from.dot(up),
            16.0 * f64::EPSILON * (from.length() + a.max(b)),
        );
        [at - wide - off, at + wide + off]
    };
    let whole = match curve {
        Curve::Line(_) => return Ok((heights(&ends, floor), Extent3d::hull(ends))),
        Curve::Circle(c) => round(c.frame(), [c.radius().mm(); 2]),
        Curve::Ellipse(c) => round(c.frame(), [c.semi_x().mm(), c.semi_y().mm()]),
        _ => ANY,
    };
    let steps = match curve {
        Curve::Nurbs(n) => n.points().len().saturating_mul(n.degree() + 1),
        _ => BOX,
    };
    if steps > MOST_READS {
        return Ok((ANY, None));
    }
    paced.pay::<E>(steps, budget, stop)?;
    let bx = e.curve_box();
    let [lo, hi] = held(bx, floor);
    Ok(([lo.max(whole[0]), hi.min(whole[1])], bx))
}

/// What reading a box of the surface costs: `None` where that is not known before it is done, a fitted net
/// saying nothing of its definition's size (a sweep, an offset, a surface carried through a map).
fn surface_price(s: &Surface) -> Option<usize> {
    let net = |n: &NurbsSurface<3>| {
        [ParamAxis::U, ParamAxis::V]
            .iter()
            .fold(n.points().points().len(), |c, a| {
                c.saturating_mul(n.degree(*a) + 1)
            })
    };
    let p = match s {
        Surface::Nurbs(n) => return Some(net(n)),
        Surface::Procedural(p) => p,
        _ => return Some(BOX),
    };
    match p.definition() {
        // it is its net
        Definition::Blend(_) => Some(net(p.net())),
        // its net, and its generator over each part of each quarter of the turn
        Definition::Revolution(r) => {
            let g = match r.generator() {
                Generator::Nurbs(g) => g.points().len().saturating_mul(g.degree() + 1),
                Generator::Line { .. } | Generator::Conic { .. } => BOX,
                _ => return None,
            };
            Some(net(p.net()).saturating_add(g.saturating_mul(16)))
        }
        _ => None,
    }
}

/// What reading the boxes of a pcurve costs: `None` for one read through the chart of a curve in space, whose
/// own points it does not show.
fn pcurve_price(c: &Curve2) -> Option<usize> {
    match c {
        // its points are read for the box of each part of it, and twice whole
        Curve2::Nurbs(n) => {
            Some((n.points().len().saturating_mul(n.degree() + 1)).saturating_mul(BOX))
        }
        Curve2::Line(_)
        | Curve2::Circle(_)
        | Curve2::Ellipse(_)
        | Curve2::Parabola(_)
        | Curve2::Hyperbola(_)
        | Curve2::AngleLine(_)
        | Curve2::AngleWave(_)
        | Curve2::BoostLine(_) => Some(BOX),
        _ => None,
    }
}

/// What reading the box of the face `f` costs, its boundary's and its surface's reads counted, `None` where
/// one of them has no known price.
fn price<E: From<Exhausted> + From<Stopped>>(
    f: Face<'_, Finished>,
    paced: &mut Paced,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<usize>, E> {
    let Some(mut all) = surface_price(f.surface()) else {
        return Ok(None);
    };
    for u in f.uses() {
        paced.pay::<E>(1, budget, stop)?;
        let one = match u.geom() {
            UseGeom::Pcurve { curve, .. } => pcurve_price(curve),
            UseGeom::Point(_) => Some(BOX),
        };
        let Some(one) = one else {
            return Ok(None);
        };
        all = all.saturating_add(one);
    }
    Ok(Some(all))
}

/// The heights and a box of a whole sphere or torus: `None` for any other surface.
fn whole_reach(s: &Surface, (on, up): (Point3, Vec3)) -> Option<Reach> {
    // the way from the centre to the farthest place along `d`
    let (centre, far): (Point3, Box<dyn Fn(Vec3) -> f64>) = match s {
        Surface::Sphere(s) => {
            let r = s.radius().mm();
            (s.frame().origin(), Box::new(move |_| r))
        }
        Surface::Torus(t) => {
            let (z, major, minor) = (Vec3::from(t.frame().z()), t.major().mm(), t.minor().mm());
            let far = move |d: Vec3| major * d.cross(z).length() + minor;
            (t.frame().origin(), Box::new(far))
        }
        _ => return None,
    };
    let half = Vec3::new(far(Vec3::X), far(Vec3::Y), far(Vec3::Z));
    let from = centre - on;
    let h = far(up) + 16.0 * f64::EPSILON * (from.length() + far(up));
    let at = from.dot(up);
    Some((
        [at - h, at + h],
        Extent3d::hull([centre - half, centre + half]),
    ))
}

/// How far the surface of the face `f` reaches over the face, paid for before it is read ([`price`]). One of no
/// known price, or of too high a one, is not read: a sphere or a torus then counts whole, any other anywhere.
fn face_reach<E: From<Exhausted> + From<Stopped>>(
    f: Face<'_, Finished>,
    floor: (Point3, Vec3),
    paced: &mut Paced,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Reach, E> {
    let whole = whole_reach(f.surface(), floor);
    let steps = price::<E>(f, paced, budget, stop)?.filter(|n| *n <= MOST_READS);
    let Some(steps) = steps else {
        return Ok(whole.unwrap_or((ANY, None)));
    };
    paced.pay::<E>(steps, budget, stop)?;
    let bx = f.surface_box();
    let own = held(bx, floor);
    Ok(match whole {
        Some(([lo, hi], all)) => ([lo.max(own[0]), hi.min(own[1])], bx.or(all)),
        None => (own, bx),
    })
}

/// The level a body is cut at under a floor (a height below 0), from the heights its edges start and end at.
/// Those within the resolution under the floor belong to it: the level lies midway between the lowest of them
/// and the highest further down, so that no edge ends at it, and no wall that comes up to the floor ends
/// above it.
#[derive(Clone, Copy, Debug)]
struct Level {
    tol: f64,
    /// The lowest end that belongs to the floor, and the highest under those.
    floor: f64,
    under: f64,
    /// What a height of them is rounded by.
    off: f64,
}

impl Level {
    /// The least part of the resolution those two lie apart.
    const APART: f64 = 1.0 / 1024.0;

    const fn new(tol: f64) -> Self {
        Self {
            tol,
            floor: 0.0,
            under: f64::NEG_INFINITY,
            off: 0.0,
        }
    }

    /// Heights told over a way `long` are among them.
    fn over(&mut self, long: f64) {
        self.off = self.off.max(4.0 * height_off(long));
    }

    fn add(&mut self, h: f64) {
        if h < -self.tol {
            self.under = self.under.max(h);
        } else {
            self.floor = self.floor.min(h);
        }
    }

    /// `None` where nothing lies under the floor, or the two are too near one another: rounding could then put
    /// it between two readings of one end.
    fn at(self) -> Option<f64> {
        let apart = (self.tol * Self::APART).max(self.off);
        (self.under.is_finite() && self.floor - self.under > apart)
            .then_some(0.5 * (self.floor + self.under))
    }
}

/// What a height over a way `long` is rounded by: its difference, its products with the floor's normal, that
/// normal's own rounding and the sum.
fn height_off(long: f64) -> f64 {
    8.0 * f64::EPSILON * long
}

/// The most that `q` may lie off the plane `p` its floor is on: an exact sum of the stored values, rounded up
/// once, so that a frame a long way off along the plane hides nothing. Both by the frame's normal and by the
/// product of the axes the plane's places are made with, which far off are not quite one.
pub(crate) fn off_floor(p: &Plane, q: Point3) -> f64 {
    let f = p.frame();
    let made = cross3(&vec3(f.x().as_vec()), &vec3(f.y().as_vec()));
    let by_made = dot3(&difference3(q, f.origin()), &made).enclosure()
        / dot3(&made, &made).enclosure().sqrt();
    let by_normal = Expansion::height(f.origin(), f.z().as_vec(), q);
    by_normal.mag().max(by_made.mag())
}

/// The largest of a place's coordinates: a place put together from others is rounded by that, however near to
/// one another they are.
fn size(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// What a place made in a few steps of places and ways no longer than `size` is rounded by.
fn place_off(size: f64) -> f64 {
    8.0 * f64::EPSILON * size
}

/// Whether all that a place is off by together leaves it settled: less than an eighth of the resolution.
fn settles(off: f64, tol: f64) -> bool {
    off < 0.125 * tol
}

/// Where the straight edge from `a` to `b` meets the floor, or its upper end where that lies under it. The
/// place moves along the edge by its slope times what the heights are off by, `off` what the floor's own is,
/// and is rounded where it is put: `None` where the two together do not leave it settled.
fn crossing(
    [a, b]: [Point3; 2],
    (on, up): (Point3, Vec3),
    (off, tol): (f64, f64),
) -> Option<Point3> {
    let (from, to, way) = (a - on, b - on, b - a);
    let (ha, hb) = (from.dot(up), to.dot(up));
    let level = (way - up * way.dot(up)).length();
    let high = off + height_off(from.length().max(to.length()));
    let put = place_off(size(a).max(size(b)) + way.length());
    settles(high * level / (hb - ha).abs() + put, tol)
        .then(|| a + way * ((ha.max(hb).min(0.0) - ha) / (hb - ha)))
}

/// The least sine of the angle between a plane and the floor at which the line the two meet in is read: its
/// direction is what is left of the plane's normal beside the floor's, and as much less sure as that is short.
const LEAN: f64 = 1e-5;

/// How a face is read where the section cuts it.
#[derive(Clone, Copy)]
enum Wall {
    /// A plane, its way out of the material in the floor's plane.
    Flat(Vec3),
    /// A cylinder or cone about the floor's normal: which side is out, a point of the axis in the floor's
    /// plane and the radius there.
    Bent(bool, Point3, f64),
    /// Straight along a direction, so within its edges' hull, and not read.
    Ruled,
    Other,
}

impl Wall {
    /// A cylinder or cone counts as one about the floor's normal only while all that parts it from the circle
    /// it is read as stays settled together, anywhere round it: its axis carried to the floor along the normal
    /// and not along itself, its lean over the whole of its width and the height's own error, both as steep as
    /// its slope makes them, and the rounding of its radius and its place.
    fn of(
        body: &Brep,
        f: Face<'_, Finished>,
        (on, up): (Point3, Vec3),
        (off, tol): (f64, f64),
    ) -> Self {
        let bent = |frame: &scx_num::frame::Frame, wide: f64, slope: f64, sense: f64| {
            let z = Vec3::from(frame.z());
            if !along(z, up) {
                return Self::Ruled;
            }
            let from = frame.origin() - on;
            let h = from.dot(up);
            let radius = wide - slope * h * z.dot(up);
            let lean = z.cross(up).length() + 4.0 * f64::EPSILON;
            let shift = lean * h.abs();
            // of a circle `r` wide the lean makes one from `r / (1 + k)` to `r / (1 - k)`
            let k = slope.abs() * lean;
            let round = if k < 0.5 {
                2.0 * k * (radius.abs() + shift)
            } else {
                f64::INFINITY
            };
            let high = slope.abs() * (off + height_off(from.length()));
            let put = place_off(size(frame.origin()) + h.abs() + wide.abs() + (slope * h).abs());
            if !settles(shift + round + high + put, tol) {
                return Self::Ruled;
            }
            // the side the natural normal is on, seen along the frame's x
            match outward(body, f.id(), Vec3::X * sense) {
                Some(out) if radius > 0.0 => {
                    Self::Bent(out.x > 0.0, frame.origin() - up * h, radius)
                }
                _ => Self::Ruled,
            }
        };
        match f.surface() {
            Surface::Plane(p) => outward(body, f.id(), p.frame().z().into())
                .map(|n| n - up * n.dot(up))
                .filter(|n| n.length() > LEAN)
                .and_then(crate::crease::unit)
                .map_or(Self::Ruled, Self::Flat),
            Surface::Cylinder(c) => bent(c.frame(), c.radius().mm(), 0.0, c.sense().sign()),
            Surface::Cone(c) => bent(
                c.frame(),
                c.radius().mm(),
                c.slope_along_z(),
                c.sense().sign(),
            ),
            // straight along its direction, at any lean
            Surface::Procedural(p)
                if matches!(
                    p.definition(),
                    Definition::Extrusion(_) | Definition::DraftWall(_)
                ) =>
            {
                Self::Ruled
            }
            _ => Self::Other,
        }
    }
}

/// The circle's arc `c` over `turn` from its parameter `a` to `b`, as a piece of the wall `outside`, `centre`,
/// `radius` run round `up`. Its ends are directions from its own centre, so what they and that centre are off
/// by grows as the wall is wider than the circle: `None` where they are then not settled on the wall.
fn arc(
    (outside, centre, radius): (bool, Point3, f64),
    (c, [a, b]): (&scx_curve::Circle, [f64; 2]),
    up: Vec3,
    tol: f64,
) -> Option<Bent> {
    let t = if Vec3::from(c.frame().z()).dot(up) * c.sense().sign() > 0.0 {
        a
    } else {
        b
    };
    let (own, from) = (c.radius().mm(), c.frame().origin() - centre);
    let beside = (from - up * from.dot(up)).length();
    let put = place_off(size(c.frame().origin()) + from.length() + own);
    settles((beside + put) * (radius / own).max(1.0), tol).then(|| Bent {
        outside,
        centre,
        radius,
        from: (c.point(t) - c.frame().origin()) * (1.0 / own),
        turn: (b - a).min(TAU),
    })
}

impl Bent {
    /// The point `turn` on from its start.
    fn at(&self, up: Vec3, turn: f64) -> Point3 {
        let way = self.from * fmath::cos(turn) + up.cross(self.from) * fmath::sin(turn);
        self.centre + way * self.radius
    }

    /// Its trace in `swath`'s plane.
    fn trace(&self, up: Vec3, swath: &Swath) -> Trace {
        let ends = [0.0, 0.5 * self.turn, self.turn].map(|t| self.at(up, t));
        swath.circle((self.centre, self.radius), ends, self.turn >= TAU)
    }

    /// The values of its circle and its side, each told from every other.
    fn bits(&self) -> (bool, [u64; 4]) {
        let c = self.centre;
        (self.outside, [c.x, c.y, c.z, self.radius].map(f64::to_bits))
    }

    /// Whether `other` lies on its circle, the material on the same side, within `tol`.
    fn joins(&self, other: &Self, tol: f64) -> bool {
        other.outside == self.outside
            && other.centre.distance(self.centre) <= tol
            && (other.radius - self.radius).abs() <= tol
    }

    /// The angles from its start that the pieces `of` its circle run over, on the turn before, its own and
    /// the next, so that a piece across the start is whole.
    fn beside<E: From<Exhausted> + From<Stopped>>(
        &self,
        of: &[Self],
        (up, tol): (Vec3, f64),
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<[Far; 2]>, E> {
        let side = up.cross(self.from);
        let mut on: Vec<[Far; 2]> = Vec::new();
        for o in of {
            paced.pay::<E>(1, budget, stop)?;
            if self.joins(o, tol) {
                let a = fmath::atan2(o.from.dot(side), o.from.dot(self.from)).rem_euclid(TAU);
                on.extend([a - TAU, a, a + TAU].map(|a| [Far(a, 0.0), Far(a + o.turn, 0.0)]));
            }
        }
        Ok(on)
    }
}

/// The intervals of the line that `of` cover and `by` do not, each a connected one: `of` counts as one piece
/// over a joint no wider than `join`, however it is divided.
fn uncovered<E: From<Exhausted> + From<Stopped>>(
    of: Vec<[Far; 2]>,
    by: Vec<[Far; 2]>,
    join: f64,
    paced: &mut Paced,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<[Far; 2]>, E> {
    let mut one = |mut all: Vec<[Far; 2]>, join: f64| -> Result<Vec<[Far; 2]>, E> {
        all.sort_unstable_by(|a, b| a[0].order(&b[0]));
        let mut out: Vec<[Far; 2]> = Vec::new();
        for [lo, hi] in all {
            paced.pay::<E>(1, budget, stop)?;
            match out.last_mut() {
                Some(last) if lo.less(last[1]) <= join => last[1] = last[1].max(hi),
                _ => out.push([lo, hi]),
            }
        }
        Ok(out)
    };
    let (of, by) = (one(of, join)?, one(by, 0.0)?);
    let mut out = Vec::new();
    let mut by = by.into_iter().peekable();
    for [mut from, to] in of {
        paced.pay::<E>(1, budget, stop)?;
        while let Some(&[lo, hi]) = by.peek() {
            if lo.order(&to).is_ge() {
                break;
            }
            if lo.order(&from).is_gt() {
                out.push([from, lo]);
            }
            from = from.max(hi);
            // one that runs on past the end may cover the next too
            if hi.order(&to).is_gt() {
                break;
            }
            paced.pay::<E>(1, budget, stop)?;
            by.next();
        }
        if from.order(&to).is_lt() {
            out.push([from, to]);
        }
    }
    Ok(out)
}

/// Whether the round walls `of` run nowhere in `swath` but where the pieces `by` do: all that lies on one
/// circle, its material on one side, is taken together, and each connected part left over is judged once.
///
/// Each circle that a wall of `of` lies on is read once, by its own values alone and round from one direction:
/// no reading stands for a circle that differs from it in any bit, and none depends on which wall comes first.
/// Of a swath so wide that places on it are no longer told to the resolution every wall counts as in it, and so
/// does all of a circle that wide.
fn bent_told<E: From<Exhausted> + From<Stopped>>(
    of: &[Bent],
    by: &[Bent],
    (swath, up): (&Swath, Vec3),
    paced: &mut Paced,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, E> {
    let tol = swath.tol();
    let Some(start) = any_square_to(up) else {
        return Ok(of.is_empty());
    };
    let mut read: BTreeSet<(bool, [u64; 4])> = BTreeSet::new();
    for b in of {
        paced.pay::<E>(1, budget, stop)?;
        let near = swath.is_rough(b.radius) || swath.enters(&b.trace(up, swath), 0.0);
        if read.contains(&b.bits()) || !near {
            continue;
        }
        read.insert(b.bits());
        let b = &Bent {
            from: start,
            turn: TAU,
            ..*b
        };
        let at = (up, 2.0 * tol);
        let walls = b.beside::<E>(of, at, paced, budget, stop)?;
        let rims = b.beside::<E>(by, at, paced, budget, stop)?;
        for ends in uncovered::<E>(walls, rims, tol / b.radius, paced, budget, stop)? {
            paced.pay::<E>(1, budget, stop)?;
            let [from, to] = ends.map(|t| t.0);
            // the way round is not to be told from the ends of one shorter than the resolution
            if to <= 0.0 || from >= TAU || (to - from) * b.radius <= tol {
                continue;
            }
            if swath.is_rough(b.radius) {
                return Ok(false);
            }
            let side = up.cross(b.from);
            let left = Bent {
                from: b.from * fmath::cos(from) + side * fmath::sin(from),
                turn: (to - from).min(TAU),
                ..*b
            };
            if swath.enters(&left.trace(up, swath), tol) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// [`bent_told`] for the pieces of plane walls, all that lies on one line taken together: each line read once,
/// by its own values alone, from the first of the places the walls on it start at. `false` too for a wall that
/// does not lie on its own line.
fn flat_told<E: From<Exhausted> + From<Stopped>>(
    of: &[Flat],
    by: &[Flat],
    (swath, up): (&Swath, Vec3),
    paced: &mut Paced,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, E> {
    let tol = swath.tol();
    let centre = swath.centre();
    let mut lines = [Lines::default(), Lines::default()];
    for (l, pieces) in lines.iter_mut().zip([of, by]) {
        for w in pieces {
            paced.pay::<E>(1, budget, stop)?;
            l.add(*w, centre);
        }
    }
    let [walls, rims] = lines;
    let first = |a: Point3, b: Point3| {
        let by = (a.x.total_cmp(&b.x)).then(a.y.total_cmp(&b.y));
        if by.then(a.z.total_cmp(&b.z)).is_le() {
            a
        } else {
            b
        }
    };
    // for each line a place on it, and the least and the most its walls' ends are off the centre along its way
    // out: that way is itself rounded, which over a long wall is seen at its far end
    let mut supports: BTreeMap<Support, (Point3, [f64; 2])> = BTreeMap::new();
    for w in of {
        paced.pay::<E>(1, budget, stop)?;
        if !reaches(w, (swath, up)) {
            continue;
        }
        let at = w.ends[0];
        if !(Line { out: w.out, at }).gathers(w, 2.0 * tol) {
            return Ok(false);
        }
        let [a, b] = w.ends.map(|p| Far::along(w.out, p, centre).whole());
        let own = [a.min(b), a.max(b)];
        let (from, off) = supports.entry(Support::of(w)).or_insert((at, own));
        *from = first(*from, at);
        *off = [off[0].min(own[0]), off[1].max(own[1])];
    }
    let rough = swath.is_rough(0.0);
    for (Support { out, .. }, (at, heights)) in supports {
        let line = Line { out, at };
        let within = (up, centre, 2.0 * tol);
        let on = walls.beside::<E>(line, within, paced, budget, stop)?;
        let covers = rims.beside::<E>(line, within, paced, budget, stop)?;
        let way = up.cross(out);
        for [from, to] in uncovered::<E>(on, covers, tol, paced, budget, stop)? {
            paced.pay::<E>(1, budget, stop)?;
            if to.less(from) > tol
                && (rough || runs_in(swath, (out, heights), (way, [from, to]), tol))
            {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

impl Section {
    /// The section of `body` under the floor through `on`, whose normal out of the material is `up`, at the
    /// level that lies nearest under it and at no edge's end ([`Level`]). Each wall is read where it meets the
    /// floor's plane, which may lie `off` the floor itself. A body that runs so far from `on`, or that lies so
    /// far from where its coordinates are counted from, that places on it are not settled is not read.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    // perf: PF10873: every edge and face of the body read once for a floor where a foot meets another blend
    pub(crate) fn under<E: From<Exhausted> + From<Stopped>>(
        body: &Brep,
        floor: (Point3, Vec3),
        (off, tol): (f64, f64),
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, E> {
        let mut out = Self {
            floor,
            off,
            flat: Vec::new(),
            bent: Vec::new(),
            held: Vec::new(),
            unread: false,
        };
        let mut edges: BTreeMap<EdgeId, Reach> = BTreeMap::new();
        let mut level = Level::new(tol);
        for e in body.edges() {
            paced.pay::<E>(1, budget, stop)?;
            // a height or a place told over so long a way is not settled
            let ends = [e.start(), e.end()].map(scx_brep::Vertex::point);
            let long = ends.map(|p| (p - floor.0).length());
            let long = long[0].max(long[1]);
            let far = size(ends[0]).max(size(ends[1])).max(size(floor.0));
            if is_rough(long.max(far), tol) {
                out.unread = true;
                return Ok(out);
            }
            level.over(long);
            let reach = edge_reach::<E>(e, floor, paced, budget, stop)?;
            for h in reach.0 {
                level.add(h);
            }
            edges.insert(e.id(), reach);
        }
        let Some(level) = level.at() else {
            out.unread = true;
            return Ok(out);
        };
        for f in body.faces() {
            paced.pay::<E>(1, budget, stop)?;
            out.cut::<E>(body, f, (level, tol), &edges, paced, budget, stop)?;
        }
        Ok(out)
    }

    /// Reads the face `f` where `level` cuts it.
    fn cut<E: From<Exhausted> + From<Stopped>>(
        &mut self,
        body: &Brep,
        f: Face<'_, Finished>,
        (level, tol): (f64, f64),
        edges: &BTreeMap<EdgeId, Reach>,
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), E> {
        let (floor, by) = (self.floor, (self.off, tol));
        let (on, up) = floor;
        let cuts = |[lo, hi]: [f64; 2]| lo <= level && level <= hi;
        let wall = Wall::of(body, f, floor, by);
        if matches!(wall, Wall::Other) {
            let (span, bx) = face_reach::<E>(f, floor, paced, budget, stop)?;
            if cuts(span) {
                self.held.push(bx);
            }
            return Ok(());
        }
        // highest and lowest on its edges, and within their hull
        let mut span = [f64::INFINITY, f64::NEG_INFINITY];
        let mut hull: Option<Option<Extent3d>> = None;
        // every edge cut is straight; every edge is a line or a circle round `up`
        let (mut straight, mut plain) = (true, true);
        let mut at: Vec<Point3> = Vec::new();
        // each of those edges says where it is cut
        let mut located = true;
        let mut arcs: Vec<Bent> = Vec::new();
        // the edges cut that the face lies on one side of
        let mut once: BTreeSet<EdgeId> = BTreeSet::new();
        for u in f.uses() {
            paced.pay::<E>(1, budget, stop)?;
            let e = u.edge();
            let (own, bx) = edges.get(&e.id()).copied().unwrap_or((ANY, None));
            span = [span[0].min(own[0]), span[1].max(own[1])];
            hull = Some(match hull {
                None => bx,
                Some(h) => h.zip(bx).map(|(a, b)| a.union(b)),
            });
            let curve = match e.shape() {
                EdgeShape::Curve { curve, interval } => Some((curve, interval)),
                EdgeShape::Collapsed => None,
            };
            match curve {
                Some((Curve::Line(_), _)) if cuts(own) => {
                    // where it meets the floor's plane, or ends within the resolution under it
                    let (a, b) = (e.start().point(), e.end().point());
                    match crossing([a, b], floor, by) {
                        Some(p) => at.push(p),
                        None => located = false,
                    }
                    if !once.remove(&e.id()) {
                        once.insert(e.id());
                    }
                }
                Some((Curve::Line(_), _)) => {}
                Some((Curve::Circle(c), i)) if !cuts(own) && along(c.frame().z().into(), up) => {
                    if let Wall::Bent(outside, centre, radius) = wall {
                        let wall = (outside, centre, radius);
                        match arc(wall, (c, [i.min(), i.max()]), up, tol) {
                            Some(a) => arcs.push(a),
                            None => located = false,
                        }
                    }
                }
                _ => {
                    straight &= !cuts(own);
                    plain = false;
                }
            }
        }
        if !cuts(span) {
            return Ok(());
        }
        match wall {
            Wall::Flat(out) if straight && located && at.len().is_multiple_of(2) => {
                let way = up.cross(out);
                paced.pay::<E>(at.len(), budget, stop)?;
                at.sort_unstable_by(|a, b| (*a - on).dot(way).total_cmp(&(*b - on).dot(way)));
                let pieces = at.as_chunks::<2>().0;
                self.flat
                    .extend(pieces.iter().map(|&ends| Flat { out, ends }));
            }
            // cut across no edge but its own seam, it goes all the way round
            Wall::Bent(outside, centre, radius)
                if straight
                    && once.is_empty()
                    && let Some(from) = any_square_to(up) =>
            {
                self.bent.push(Bent {
                    outside,
                    centre,
                    radius,
                    from,
                    turn: TAU,
                });
            }
            // cut across its own generators alone, it shows all it is round the axis on its other edges
            Wall::Bent(..) if straight && plain && located && !arcs.is_empty() => {
                self.bent.append(&mut arcs);
            }
            _ => self.held.push(hull.flatten()),
        }
        Ok(())
    }

    /// Whether, within `swath` over the floor `f`, the section is the outline's own sides: the walls across the
    /// rims of `f` that `up` does not hold, each along its rim, and the lines `on` carried on from those.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    pub(crate) fn is_told<E: From<Exhausted> + From<Stopped>>(
        &self,
        body: &Brep,
        (f, up): (FaceId, &BTreeSet<EdgeId>),
        on: &[CarriedOn],
        (swath, axis): (&Swath, Vec3),
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, E> {
        if self.unread {
            return Ok(false);
        }
        // the rims are read in the plane the walls were, so that one circle is one in both
        let (floor, tol) = (self.floor, swath.tol());
        let normal = floor.1;
        if !along(axis, normal) || is_rough(size(swath.centre()), tol) {
            return Ok(false);
        }
        let mut rims: Vec<Flat> = Vec::new();
        let mut arcs: Vec<Bent> = Vec::new();
        // the way out of the upright plane wall across a rim, which the lines carried on from it have too
        let mut ways: BTreeMap<EdgeId, Vec3> = BTreeMap::new();
        for u in body.face(f).into_iter().flat_map(Face::uses) {
            paced.pay::<E>(1, budget, stop)?;
            let e = u.edge();
            if up.contains(&e.id()) {
                continue;
            }
            for g in e.fins().map(|x| x.face) {
                paced.pay::<E>(1, budget, stop)?;
                let Some(g) = body.face(g).filter(|_| g != f) else {
                    continue;
                };
                match (Wall::of(body, g, floor, (self.off, tol)), e.shape()) {
                    (
                        Wall::Flat(out),
                        EdgeShape::Curve {
                            curve: Curve::Line(_),
                            ..
                        },
                    ) => {
                        let ends = [e.start().point(), e.end().point()];
                        rims.push(Flat { out, ends });
                        if matches!(g.surface(), Surface::Plane(p)
                            if Vec3::from(p.frame().z()).dot(normal).abs() <= SQUARE)
                        {
                            ways.insert(e.id(), out);
                        }
                    }
                    (
                        Wall::Bent(outside, centre, radius),
                        EdgeShape::Curve {
                            curve: Curve::Circle(c),
                            interval: i,
                        },
                    ) if along(c.frame().z().into(), normal) => {
                        let wall = (outside, centre, radius);
                        arcs.extend(arc(wall, (c, [i.min(), i.max()]), normal, tol));
                    }
                    _ => {}
                }
            }
        }
        let mut carried: Vec<Flat> = Vec::with_capacity(on.len());
        for (e, ends) in on {
            paced.pay::<E>(1, budget, stop)?;
            let Some(out) = ways.get(e) else {
                return Ok(false);
            };
            carried.push(Flat {
                out: *out,
                ends: *ends,
            });
        }
        rims.extend(&carried);
        // no wall but those, and a wall all along each line carried on
        let at = (swath, normal);
        if !flat_told::<E>(&self.flat, &rims, at, paced, budget, stop)?
            || !flat_told::<E>(&carried, &self.flat, at, paced, budget, stop)?
            || !bent_told::<E>(&self.bent, &arcs, at, paced, budget, stop)?
        {
            return Ok(false);
        }
        for held in &self.held {
            paced.pay::<E>(1, budget, stop)?;
            if !held.is_some_and(|b| swath.misses(&b.corners())) {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// Pieces of plane walls or rims in the floor's plane, found by about how far their line passes from a centre:
/// which of them lie on a line is asked of each ([`Line::gathers`]), never told from that.
#[derive(Default)]
struct Lines {
    at: BTreeMap<i64, Vec<Flat>>,
    /// How far from the centre the farthest end lies.
    reach: f64,
}

impl Lines {
    /// How wide a cell of distances is (mm).
    const CELL: f64 = 1e-2;

    fn cell(far: f64) -> i64 {
        #[allow(clippy::cast_possible_truncation)] // a saturated cell is one like any other
        let cell = (far / Self::CELL).floor() as i64;
        cell
    }

    fn add(&mut self, piece: Flat, centre: Point3) {
        for p in piece.ends {
            self.reach = self.reach.max((p - centre).length());
        }
        let far = piece.out.dot(piece.ends[0] - centre);
        self.at.entry(Self::cell(far)).or_default().push(piece);
    }

    /// Where the pieces on `line` within `tol`, their material on the same side, run along it, told from
    /// `centre`, towards `up x out`.
    fn beside<E: From<Exhausted> + From<Stopped>>(
        &self,
        line: Line,
        (up, centre, tol): (Vec3, Point3, f64),
        paced: &mut Paced,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<[Far; 2]>, E> {
        let way = up.cross(line.out);
        let far = line.out.dot(line.at - centre);
        // a piece on the line passes the centre as far off as it, but for the limit, the turn between the two
        // over the way to the piece, and what both distances are rounded by
        let reach = self.reach.max((line.at - centre).length());
        let off = tol + 2.0 * (SQUARE + 8.0 * f64::EPSILON) * reach;
        let mut on: Vec<[Far; 2]> = Vec::new();
        let cells = Self::cell(far - off)..=Self::cell(far + off);
        for o in self.at.range(cells).flat_map(|(_, pieces)| pieces) {
            paced.pay::<E>(1, budget, stop)?;
            if line.gathers(o, tol) {
                let [a, b] = o.ends.map(|p| Far::along(way, p, centre));
                on.push(if a.order(&b).is_le() { [a, b] } else { [b, a] });
            }
        }
        Ok(on)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::cast_precision_loss)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    use scx_testkit::bodies::{made, spline_block};

    use super::*;
    use crate::TraceError;

    const TOL: f64 = 1e-5;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// The section of `body` under the floor at the height `z`, and its cost.
    fn read(body: &Brep, z: f64, limit: u64, stop: &Stop) -> (Result<Section, TraceError>, u64) {
        let mut budget = Budget::new(limit);
        let floor = (Point3::new(0.0, 0.0, z), Vec3::Z);
        let got = Section::under(
            body,
            floor,
            (0.0, TOL),
            &mut Paced::default(),
            &mut budget,
            stop,
        );
        (got, budget.used())
    }

    /// The level lies at no end of an edge, the ends within the resolution under the floor included: a wall
    /// split there, or at the heights next to it, is cut as the whole one is.
    #[test]
    fn the_level_is_at_no_end_of_an_edge() {
        let d: f64 = 1.0 / 131_072.0; // under the resolution, and twice it is over it
        let half: f64 = 0.5 * (d + 2.0 * d);
        for split in [
            d,
            d.next_up(),
            d.next_down(),
            0.5 * d,
            half,
            half.next_up(),
            half.next_down(),
        ] {
            let mut level = Level::new(TOL);
            for h in [1.0, 0.0, -10.0, -2.0 * d, -split] {
                level.add(h);
            }
            let at = level.at().unwrap();
            let pieces = [[-10.0, -split], [-split, 1.0]];
            let cut = pieces.iter().filter(|[lo, hi]| *lo < at && at < *hi);
            assert_eq!(cut.count(), 1, "{split} at {at}");
        }
        let mut near = Level::new(TOL);
        for h in [-TOL, (-TOL).next_down()] {
            near.add(h);
        }
        assert!(near.at().is_none());
        // told over a long way, two readings of one end lie farther apart
        for (long, given) in [(1e3, true), (1e8, false)] {
            let mut far = Level::new(TOL);
            far.over(long);
            for h in [0.0, -1.01 * TOL, -0.99 * TOL] {
                far.add(h);
            }
            assert_eq!(far.at().is_some(), given, "{long}");
        }
        assert!(Level::new(TOL).at().is_none());
    }

    /// Four walls that end within the resolution under the floor are all in its section, whichever height there
    /// they end at, with a body elsewhere whose top is the highest edge further down.
    #[test]
    fn walls_that_end_at_half_the_next_depth_are_read() {
        let d: f64 = 1.0 / 131_072.0;
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Prove);
        let block = |x: f64, top: f64| {
            let on = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            made::block(&on, [4.0, 4.0, top].map(mm), &doc)
                .unwrap()
                .body
        };
        for under in [d, d.next_up(), d.next_down(), 0.5 * d, 1.25 * d] {
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let (near, far) = (block(0.0, 10.0 - under), block(50.0, 10.0 - 2.0 * d));
            let both = boolean(&near, &far, BooleanOp::Union, &mut cx)
                .unwrap()
                .body;
            let got = read(&both, 10.0, u64::MAX, &Stop::new()).0.unwrap();
            assert!(!got.unread && got.held.is_empty() && got.bent.is_empty());
            assert_eq!(got.flat.len(), 4, "{under}");
            let near = |f: &Flat| f.ends.iter().all(|p| p.x < 5.0);
            assert!(got.flat.iter().all(near), "{under}");
        }
    }

    /// A block whose front wall stands on a spline of `n` points.
    fn wavy(n: usize) -> Brep {
        let doc = Document::default();
        let net: Vec<[f64; 2]> = (0..n)
            .map(|k| [k as f64, if k % 2 == 0 { 0.0 } else { 0.25 }])
            .collect();
        let inner = (1..n - 1).map(|k| k as f64);
        let mut knots = vec![0.0; 2];
        knots.extend(inner);
        knots.extend([(n - 1) as f64; 2]);
        let block = spline_block((1, &knots), &net, 20.0, [0.0, 10.0], &doc).unwrap();
        block.draft.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// A long spline and its net are paid for before they are read, and not read past [`MOST_READS`]: the
    /// wall may then lie anywhere.
    #[test]
    fn a_long_spline_is_paid_for_before_it_is_read() {
        let (short, long) = (wavy(500), wavy(1000));
        let used = [&short, &long].map(|b| {
            let (got, used) = read(b, 5.0, u64::MAX, &Stop::new());
            let got = got.unwrap();
            assert_eq!((got.flat.len(), got.held.len()), (3, 1));
            assert!(got.held.iter().all(Option::is_some) && !got.unread);
            used
        });
        // two rims of the wall, each point at its degree and one more, and the net
        assert!(used[1] >= 3 * 2 * 1000, "{used:?}");
        assert!(used[1] <= 2 * used[0] + 64, "{used:?}");
        // bodies not read before, so that nothing of them is known
        for limit in (0..used[1]).step_by(977).chain([used[1] - 1]) {
            let (got, _) = read(&wavy(1000), 5.0, limit, &Stop::new());
            assert!(matches!(got, Err(TraceError::Exhausted(_))), "{limit}");
        }
        let stop = Stop::new();
        stop.set();
        let (got, _) = read(&wavy(1000), 5.0, u64::MAX, &stop);
        assert!(matches!(got, Err(TraceError::Stopped)), "{got:?}");

        let (got, used) = read(&wavy(MOST_READS / 2 + 2), 5.0, u64::MAX, &Stop::new());
        // the caps are as unknown as the wall: their rims are the same splines
        assert_eq!(got.unwrap().held, [None; 3]);
        assert!(used < 1000, "{used}");
    }

    /// A cylinder in many arcs is one wall all the way round, each use of it paid for once.
    #[test]
    fn a_wall_of_many_arcs_is_read_once() {
        let settings = Settings::new().with_proofs(Proofs::Prove);
        let doc = Document::default();
        let on = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let round = |times: u32| {
            let made = made::cylinder(&on, mm(5.0), mm(10.0), &doc);
            let mut body = made.unwrap().body;
            for _ in 0..times {
                let rims: Vec<_> = body
                    .edges()
                    .filter_map(|e| match e.shape() {
                        EdgeShape::Curve {
                            curve: Curve::Circle(_),
                            interval,
                        } => Some((e.id(), interval.mid())),
                        _ => None,
                    })
                    .collect();
                for (e, t) in rims {
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    body = scx_local::split_edge(&body, e, t, &mut cx)
                        .unwrap()
                        .done
                        .body;
                }
            }
            body
        };
        let (few, many) = (round(4), round(5));
        let used = [&few, &many].map(|b| {
            let (got, used) = read(b, 5.0, u64::MAX, &Stop::new());
            let got = got.unwrap();
            assert!(got.flat.is_empty() && got.held.is_empty() && !got.unread);
            let [b] = got.bent[..] else {
                panic!("{got:?}");
            };
            assert!(b.outside && b.turn == TAU && (b.radius - 5.0).abs() < 1e-12);
            used
        });
        assert!(used[1] <= 2 * used[0], "{used:?}");
        for limit in 0..used[1] {
            let (got, _) = read(&many, 5.0, limit, &Stop::new());
            assert!(matches!(got, Err(TraceError::Exhausted(_))), "{limit}");
        }
        let stop = Stop::new();
        stop.set();
        let (got, used) = read(&many, 5.0, u64::MAX, &stop);
        assert!(matches!(got, Err(TraceError::Stopped)), "{got:?}");
        assert!(used <= 80, "{used}");
    }

    /// The search for what is left over of a long line of pieces pays for each, finds a gap at the very end, and
    /// is stopped within a block.
    #[test]
    fn a_late_gap_is_found_and_paid_for() {
        let by: Vec<[f64; 2]> = (0..1000)
            .map(|k| {
                [
                    f64::from(k),
                    f64::from(k) + if k == 998 { 0.5 } else { 1.0 },
                ]
            })
            .collect();
        let look = |to: f64, limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let far = |i: &[f64; 2]| i.map(|t| Far(t, 0.0));
            let (of, by) = (vec![far(&[0.0, to])], by.iter().map(far).collect());
            let mut paced = Paced::default();
            let got = uncovered::<TraceError>(of, by, TOL, &mut paced, &mut budget, stop);
            let got = got.map(|all| all.iter().map(|i| i.map(|t| t.0)).collect::<Vec<_>>());
            (got, budget.used())
        };
        let go = Stop::new();
        let (got, used) = look(1000.0, u64::MAX, &go);
        assert_eq!(got.unwrap(), [[998.5, 999.0]]);
        assert!((1000..1010).contains(&used), "{used}");
        assert!(look(998.5, u64::MAX, &go).0.unwrap().is_empty());
        for limit in 0..used {
            let short = look(1000.0, limit, &go).0;
            assert!(matches!(short, Err(TraceError::Exhausted(_))), "{limit}");
        }
        let stop = Stop::new();
        stop.set();
        let (got, used) = look(1000.0, u64::MAX, &stop);
        assert!(matches!(got, Err(TraceError::Stopped)), "{got:?}");
        assert_eq!(used, Paced::BLOCK as u64);
    }

    /// A ring about the origin from 5 to 20 on the plane `z = 10`.
    fn ring() -> Swath {
        let at = |x: f64| Point3::new(x, 0.0, 10.0);
        Swath::new(at(0.0), Vec3::Z, (at(5.0), at(20.0)), None, 5e-6).unwrap()
    }

    fn told(walls: &[Bent], rims: &[Bent]) -> bool {
        let (mut paced, mut budget) = (Paced::default(), Budget::unlimited());
        let at = (&ring(), Vec3::Z);
        bent_told::<TraceError>(walls, rims, at, &mut paced, &mut budget, &Stop::new()).unwrap()
    }

    /// Round `(12, 0)` at the radius 1, inside the ring: from the angle `a` to `b`.
    fn round(a: f64, b: f64) -> Bent {
        Bent {
            outside: true,
            centre: Point3::new(12.0, 0.0, 10.0),
            radius: 1.0,
            from: Vec3::new(fmath::cos(a), fmath::sin(a), 0.0),
            turn: b - a,
        }
    }

    /// One gap in the rims over a round wall is one gap however the wall is divided there, across the start of
    /// the circle too.
    #[test]
    fn a_gap_over_a_divided_round_wall_is_judged_once() {
        let h = 7.5e-6;
        for at in [1.0, 0.0, 3.0, TAU] {
            let p = |a: f64, b: f64| round(at + a, at + b);
            let rims = [p(-1.0, -h), p(h, 1.0)];
            let covers = [p(-1.0, 1e-3), p(-1e-3, 1.0)];
            for walls in [
                vec![p(-1.0, 1.0)],
                vec![p(-1.0, 0.0), p(0.0, 1.0)],
                vec![p(0.0, 1.0), p(-1.0, -0.5 * h), p(-0.5 * h, 0.0)],
            ] {
                assert!(!told(&walls, &rims), "{at} {walls:?}");
                assert!(told(&walls, &covers), "{at} {walls:?}");
                assert!(!told(&walls, &[]), "{at}");
            }
        }
        // short pieces alone are no less a wall
        let bits: Vec<Bent> = (0..8)
            .map(|k| round(f64::from(k) * 4e-6, f64::from(k + 1) * 4e-6))
            .collect();
        assert!(!told(&bits, &[]));
        // a rim just within the limit of the one wall, just past it for the other
        let h = 1.0 / f64::from(1 << 28);
        let (first, mut second) = (round(-1.0, 0.0), round(0.0, 1.0));
        second.centre.x += h;
        second.radius -= h;
        for (d, holds) in [
            (0.0, true),
            (9.99e-6, true),
            (9.999e-6, false),
            (1.001e-5, false),
        ] {
            let mut rim = round(-1.0, 1.0);
            rim.radius += d;
            assert_eq!(told(&[first, second], &[rim]), holds, "{d}");
            assert_eq!(told(&[second, first], &[rim]), holds, "{d}");
        }
        let h = 7.5e-6;
        // a whole turn, its start in the gap
        let whole = [round(0.5, 0.5 + TAU)];
        assert!(!told(&whole, &[round(0.5 + h, 0.5 + TAU - h)]));
        assert!(told(&whole, &[round(2.0, 2.0 + TAU)]));
        assert!(!told(&whole, &[]));
    }

    /// The same along a straight wall, and where a gap runs out over the ring's edge.
    #[test]
    fn a_gap_over_a_divided_straight_wall_is_judged_once() {
        let line = |a: f64, b: f64| Flat {
            out: Vec3::Y,
            ends: [a, b].map(|x| Point3::new(x, 0.0, 10.0)),
        };
        let told = |walls: &[Flat], rims: &[Flat]| {
            let (mut paced, mut budget) = (Paced::default(), Budget::unlimited());
            let at = (&ring(), Vec3::Z);
            flat_told::<TraceError>(walls, rims, at, &mut paced, &mut budget, &Stop::new()).unwrap()
        };
        let h = 4e-6;
        // the ring's outer edge, which the swath is grown past by its resolution
        let edge = 20.0 + 5e-6;
        for (at, rims) in [
            (12.0, vec![line(8.0, 12.0 - h), line(12.0 + h, 25.0)]),
            (edge - h, vec![line(8.0, edge - 2.0 * h)]),
        ] {
            for walls in [
                vec![line(8.0, 25.0)],
                vec![line(8.0, at), line(at, 25.0)],
                vec![line(at, 25.0), line(at, 8.0)],
            ] {
                assert!(!told(&walls, &rims), "{walls:?}");
                assert!(told(&walls, &[line(7.0, 26.0)]), "{walls:?}");
            }
        }
        assert!(told(&[line(8.0, 25.0)], &[line(8.0, 20.0 + h)]));
        assert!(told(&[line(21.0, 25.0)], &[]));

        // a short wall on the line of a long one, which leaves the short one's line far out: the long one is
        // judged for itself, whichever comes first
        let slant = |a: f64, b: f64| {
            let k = 1.0 / f64::from(1 << 30);
            Flat {
                out: Vec3::new(-k, 1.0, 0.0),
                ends: [a, b].map(|x| Point3::new(x, (x - 10.0) * k, 10.0)),
            }
        };
        let (short, far) = (line(8.0, 10.0), 16394.0);
        let (long, parts) = (slant(10.0, far), [slant(10.0, 15.0), slant(15.0, far)]);
        assert_eq!(long.ends[1].y, 1.0 / f64::from(1 << 16));
        assert!(told(&[short, long], &[short, long]) && told(&[long, short], &[long, short]));
        for walls in [
            vec![short, long],
            vec![long, short],
            vec![short, parts[0], parts[1]],
            vec![parts[1], short, parts[0]],
            vec![parts[0], parts[1], short],
        ] {
            assert!(!told(&walls, &[short]), "{walls:?}");
            assert!(!told(&walls, &[short, parts[0]]), "{walls:?}");
            assert!(told(&walls, &[short, parts[0], parts[1]]), "{walls:?}");
        }

        // a rim that runs along the short wall just within the limit is just past it for the other's far end
        for (d, holds) in [
            (0.0, true),
            (9.99e-6, true),
            (9.999e-6, false),
            (1.001e-5, false),
        ] {
            let rim = Flat {
                out: Vec3::Y,
                ends: [8.0, 15.0].map(|x| Point3::new(x, -d, 10.0)),
            };
            assert_eq!(told(&[short, parts[0]], &[rim]), holds, "{d}");
            assert_eq!(told(&[parts[0], short], &[rim]), holds, "{d}");
        }
    }

    /// The answer is one of the set of walls, in whatever order they come: near every limit at once, on circles
    /// and on lines that differ by less than it.
    #[test]
    fn the_order_of_the_walls_changes_nothing() {
        const ORDERS: [[usize; 3]; 6] = [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ];
        // a joint in the walls near the resolution, which a circle's own radius bridges or not
        let mut first = round(-1.0, 0.0);
        first.radius += 2e-6;
        for (g, holds) in [
            (4.99998e-6, false),
            (4.999995e-6, false),
            (5.00002e-6, true),
        ] {
            let second = round(g, 1.0);
            let rims = [round(-1.0, -2e-9), round(g + 2e-9, 1.0)];
            assert_eq!(told(&[first, second], &rims), holds, "{g}");
            assert_eq!(told(&[second, first], &rims), holds, "{g}");
        }
        let flat = |walls: &[Flat], rims: &[Flat]| {
            let (mut paced, mut budget) = (Paced::default(), Budget::unlimited());
            let at = (&ring(), Vec3::Z);
            flat_told::<TraceError>(walls, rims, at, &mut paced, &mut budget, &Stop::new()).unwrap()
        };
        let line = |a: f64, b: f64, y: f64, k: f64| Flat {
            out: Vec3::new(-k, 1.0, 0.0),
            ends: [a, b].map(|x| Point3::new(x, y + (x - 12.0) * k, 10.0)),
        };
        let mut answers = [0_u32; 2];
        for g in [4.99998e-6, 4.999995e-6, 5e-6, 5.00002e-6] {
            for off in [0.0, 2e-9, 2e-6, 9.999e-6, 1.0001e-5] {
                for rim in [0.0, 2e-9, 2.6e-6, 9.999e-6] {
                    let mut walls = [round(-1.0, 0.0), round(g, 0.5), round(0.5, 1.0)];
                    walls[0].radius += off;
                    walls[2].centre.x -= 0.5 * off;
                    let mut rims = [round(-1.0, -rim), round(g + rim, 1.0)];
                    rims[1].radius -= rim;
                    let got = ORDERS.map(|o| told(&o.map(|k| walls[k]), &rims));
                    assert!(got.iter().all(|x| *x == got[0]), "{g} {off} {rim} {got:?}");
                    answers[usize::from(got[0])] += 1;

                    let k = off * 1e-4;
                    let walls = [
                        line(8.0, 12.0, off, 0.0),
                        line(12.0 + g, 15.0, 0.0, k),
                        line(15.0, 25.0, -0.5 * off, -k),
                    ];
                    let rims = [
                        line(8.0, 12.0 - rim, 0.0, 0.0),
                        line(12.0 + g + rim, 25.0, -rim, 0.0),
                    ];
                    let got = ORDERS.map(|o| flat(&o.map(|k| walls[k]), &rims));
                    assert!(got.iter().all(|x| *x == got[0]), "{g} {off} {rim} {got:?}");
                    answers[usize::from(got[0])] += 1;
                }
            }
        }
        assert!(answers.iter().all(|n| *n > 10), "{answers:?}");
    }

    /// How far off the ring's centre is changes nothing about a wall in it: bare, covered, and with a rim beside it
    /// at the limit and past it, with the material on either side, the wall square to the axes and not.
    #[test]
    fn a_wall_is_told_as_well_far_from_the_centre() {
        let p = |x: f64, y: f64| Point3::new(x, y, 10.0);
        let limit = 1e-5;
        for d in [40.0, 100.0, 68_719_476_736.0, 137_438_953_472.0] {
            let around = |c: Point3, near: Point3, far: Point3| {
                Swath::new(c, Vec3::Z, (near, far), None, 5e-6).unwrap()
            };
            let ring = around(p(0.0, -d), p(0.0, -20.0), p(0.0, 20.0));
            let told = |walls: &[Flat], rims: &[Flat]| {
                let (mut paced, mut budget) = (Paced::default(), Budget::unlimited());
                let at = (&ring, Vec3::Z);
                flat_told::<TraceError>(walls, rims, at, &mut paced, &mut budget, &Stop::new())
                    .unwrap()
            };
            for (way, a, b) in [
                (Vec3::new(0.6, 0.8, 0.0), p(4.125, -3.0), p(0.125, 0.0)),
                (Vec3::Y, p(5.0, 0.0), p(-5.0, 0.0)),
            ] {
                for (out, ends) in [(way, [a, b]), (way, [b, a]), (-way, [a, b]), (-way, [b, a])] {
                    let wall = Flat { out, ends };
                    let turned = Flat { out: -out, ends };
                    let mid = a + (b - a) * 0.5;
                    let halves = [[ends[0], mid], [mid, ends[1]]].map(|ends| Flat { out, ends });
                    let case = format!("{d} {wall:?}");
                    assert!(!told(&[wall], &[]) && !told(&halves, &[]), "{case}");
                    assert!(
                        !told(&halves, &halves[..1]) && !told(&halves, &halves[1..]),
                        "{case}"
                    );
                    assert!(told(&[wall], &[wall]) && told(&[wall], &halves), "{case}");
                    assert!(
                        told(&halves, &[wall]) && !told(&[wall], &[turned]),
                        "{case}"
                    );
                }
            }
            // exactly at the limit it is one line still, from either side, and past it two
            for (off, one) in [(limit, true), (1.25e-5, false), (2e-5, false)] {
                for (out, off) in [
                    (Vec3::Y, off),
                    (Vec3::Y, -off),
                    (-Vec3::Y, off),
                    (-Vec3::Y, -off),
                ] {
                    let line = |y: f64| Flat {
                        out,
                        ends: [p(5.0, y), p(-5.0, y)],
                    };
                    assert_eq!(told(&[line(0.0)], &[line(off)]), one, "{d} {out:?} {off}");
                    assert_eq!(told(&[line(off)], &[line(0.0)]), one, "{d} {out:?} {off}");
                }
            }
            // two that round to one distance from the centre are two all the same
            let line = |y: f64| Flat {
                out: Vec3::Y,
                ends: [p(5.0, y), p(-5.0, y)],
            };
            for walls in [[line(0.0), line(1.25e-5)], [line(1.25e-5), line(0.0)]] {
                assert!(
                    !told(&walls, &[line(0.0)]) && !told(&walls, &[line(1.25e-5)]),
                    "{d}"
                );
                assert!(told(&walls, &walls), "{d}");
            }
        }
    }

    /// Nor does it how far along its line a wall runs: a gap in its rims at the one end is as long as it is.
    #[test]
    fn a_gap_far_along_a_wall_is_as_long_as_it_is() {
        let p = |x: f64| Point3::new(x, 12.0, 10.0);
        let line = |a: f64, b: f64| Flat {
            out: Vec3::Y,
            ends: [p(a), p(b)],
        };
        let told = |walls: &[Flat], rims: &[Flat]| {
            let (mut paced, mut budget) = (Paced::default(), Budget::unlimited());
            let at = (&ring(), Vec3::Z);
            flat_told::<TraceError>(walls, rims, at, &mut paced, &mut budget, &Stop::new()).unwrap()
        };
        for start in [-30.0, -68_719_476_736.0, -137_438_953_472.0] {
            for (gap, one) in [(4e-6, true), (6e-6, false), (1.2e-5, false)] {
                for wall in [line(start, 30.0), line(30.0, start)] {
                    let rims = [line(start, 0.0), line(gap, 30.0)];
                    assert_eq!(told(&[wall], &rims), one, "{start} {gap}");
                    let parts = [line(start, 0.5 * gap), line(0.5 * gap, 30.0)];
                    assert_eq!(told(&parts, &rims), one, "{start} {gap}");
                }
            }
        }
    }

    /// Where a gap lies does not depend on how far off its wall starts: by the ring's edge, just inside it and just
    /// outside, the material on either side, the ring anywhere and the line at a slant.
    #[test]
    fn a_gap_by_the_edge_of_the_ring_is_where_it_is_however_long_the_wall() {
        let across = |x: f64, y: f64| Vec3::new(x, y, 0.0);
        for by in [across(0.0, 0.0), across(1000.5, -300.25)] {
            // a unit way square to the line, and along it a step without rounding
            for (square, step) in [
                (Vec3::Y, across(1.0, 0.0)),
                (across(0.6, 0.8), across(-0.8, 0.6)),
                (across(-0.8, 0.6), across(-0.6, -0.8)),
            ] {
                let c = Point3::new(0.0, 0.0, 10.0) + by;
                let ring = Swath::new(
                    c,
                    Vec3::Z,
                    (c + Vec3::X * 5.0, c + Vec3::X * 20.0),
                    None,
                    5e-6,
                )
                .unwrap();
                let told = |walls: &[Flat], rims: &[Flat]| {
                    let (mut paced, mut budget) = (Paced::default(), Budget::unlimited());
                    let at = (&ring, Vec3::Z);
                    flat_told::<TraceError>(walls, rims, at, &mut paced, &mut budget, &Stop::new())
                        .unwrap()
                };
                // the line passes the centre at 12, so it leaves the ring 16 along
                let p = |t: f64| c + square * 12.0 + step * t;
                for start in [-30.0, -34_359_738_368.0 * 5.0, -8_589_934_592.0 * 5.0] {
                    for out in [square, -square] {
                        let line = |a: f64, b: f64| Flat {
                            out,
                            ends: [p(a), p(b)],
                        };
                        let case = format!("{by:?} {square:?} {start} {out:?}");
                        for (from, to, covered) in [
                            (15.999_989, 16.000_016, false),
                            (16.000_020, 16.000_050, true),
                            (-3.0, -3.0 + 1.2e-5, false),
                        ] {
                            let rims = [line(start, from), line(to, 30.0)];
                            for wall in [line(start, 30.0), line(30.0, start)] {
                                assert_eq!(told(&[wall], &rims), covered, "{case} {from}");
                            }
                        }
                        // a wall that only just comes in, and one that only just does not
                        for (end, clear) in [(-15.999_985, false), (-16.000_020, true)] {
                            for ends in [[p(start), p(end)], [p(end), p(start)]] {
                                assert_eq!(told(&[Flat { out, ends }], &[]), clear, "{case} {end}");
                            }
                        }
                    }
                }
            }
        }
        // the ring's own edge between two places that a start at 2^37 does not tell apart
        let p = |x: f64| Point3::new(x, 12.0, 10.0);
        for start in [-30.0, -68_719_476_736.0, -137_438_953_472.0] {
            for out in [Vec3::Y, -Vec3::Y] {
                let line = |a: f64, b: f64| Flat {
                    out,
                    ends: [p(a), p(b)],
                };
                for (from, to, covered) in [
                    (15.999_989, 16.000_016, false),
                    (16.000_010, 16.000_040, true),
                ] {
                    let rims = [line(start, from), line(to, 30.0)];
                    for wall in [line(start, 30.0), line(30.0, start)] {
                        let (mut paced, mut budget) = (Paced::default(), Budget::unlimited());
                        let at = (&ring(), Vec3::Z);
                        let got = flat_told::<TraceError>(
                            &[wall],
                            &rims,
                            at,
                            &mut paced,
                            &mut budget,
                            &Stop::new(),
                        );
                        assert_eq!(got.unwrap(), covered, "{start} {out:?} {from}");
                    }
                }
            }
        }
    }

    /// A wall that ends where an edge of it crosses the floor at a very small slope is not passed over for the
    /// rounding of that place: `lift` how far the ends of an edge 10 m long are off the floor, the crossing just
    /// inside the ring or just outside it, on either side of the ring.
    #[test]
    fn a_wall_that_ends_on_a_nearly_level_edge_is_not_misplaced() {
        const FINE: f64 = 5e-6;
        let up = Vec3::new(0.6, 0.8, 0.0);
        let on = Point3::new(0.0, 0.0, 0.0);
        let doc = Document::default();
        let plain = |a: [f64; 2], b: [f64; 2], side: f64| {
            let p = |[x, y]: [f64; 2]| Point2::new(x, y);
            let deep = |[x, y]: [f64; 2]| p([x - 60.0, y - 80.0]);
            let ring = [p(a), deep(a), deep(b), p(b)];
            let outer = (0..4).map(|k| Segment::line(ring[k], ring[(k + 1) % 4]));
            let region = Region::new(outer.collect(), Vec::new(), doc.resolution()).unwrap();
            // the wall lies 12 off the ring's centre, the material beyond it
            let span = if side > 0.0 {
                [12.0, 40.0]
            } else {
                [-40.0, -12.0]
            };
            let span = made::Span::new(mm(span[0]), mm(span[1]));
            let body = made::extrude(&region, &Frame::WORLD, span, &doc)
                .unwrap()
                .body;
            let (mut paced, mut budget) = (Paced::default(), Budget::unlimited());
            let (stop, floor) = (Stop::new(), (on, up));
            let got = Section::under::<TraceError>(
                &body,
                floor,
                (0.0, FINE),
                &mut paced,
                &mut budget,
                &stop,
            )
            .unwrap();
            assert!(!got.unread && got.bent.is_empty());
            let swath = Swath::new(
                on,
                up,
                (on + Vec3::Z * 5.0, on + Vec3::Z * 20.0),
                None,
                FINE,
            )
            .unwrap();
            let clear = got
                .held
                .iter()
                .all(|b| b.is_some_and(|b| swath.misses(&b.corners())));
            let told = flat_told::<TraceError>(
                &got.flat,
                &[],
                (&swath, up),
                &mut paced,
                &mut budget,
                &stop,
            );
            told.unwrap() && clear
        };
        // an edge that rises by `2 * lift` and crosses the floor `at` along
        let edge = |at: f64, lift: f64| {
            let end = |t: f64, h: f64| [0.8 * t + 0.6 * h, -0.6 * t + 0.8 * h];
            (end(at - 5000.0, -lift), end(at + 5000.0, lift))
        };
        for side in [1.0, -1.0] {
            // its exact crossing is 15.99998435 along, and doubles read it at 16.0000966
            let shallow = (
                [-3_987.200_018_86, 2_990.400_001_52],
                [4_012.799_993_26, -3_009.599_982_32],
            );
            // 15.999984, and read there
            let steep = (
                [-3_987.206_012_8, 2_990.392_009_6],
                [4_012.805_987_2, -3_009.591_990_4],
            );
            for (a, b) in [shallow, steep, edge(15.999_984, 1.0)] {
                assert!(!plain(a, b, side), "{side} {a:?}");
            }
            let (a, b) = edge(16.000_03, 1.0);
            assert!(plain(a, b, side), "{side}");
        }
    }

    /// An edge's crossing is given only where it is settled, from either end, and at the upper end of one that
    /// ends under the floor.
    #[test]
    fn an_edge_near_to_level_has_no_place_on_the_floor() {
        let up = Vec3::new(0.6, 0.8, 0.0);
        let on = Point3::new(0.0, 0.0, 0.0);
        let place = |t: f64, h: f64| Point3::new(0.8 * t + 0.6 * h, -0.6 * t + 0.8 * h, 12.0);
        for (rise, given) in [(1e-5, false), (1e-2, false), (1.0, true), (100.0, true)] {
            let ends = [place(16.0 - 5000.0, -rise), place(16.0 + 5000.0, rise)];
            for ends in [ends, [ends[1], ends[0]]] {
                let got = crossing(ends, (on, up), (0.0, 5e-6));
                assert_eq!(got.is_some(), given, "{rise}");
                assert!(
                    got.is_none_or(|p| p.distance(place(16.0, 0.0)) < 1e-6),
                    "{rise}"
                );
            }
        }
        let under = [place(3.0, -10.0), place(3.0, -4e-6)];
        let got = crossing(under, (on, up), (0.0, 5e-6)).unwrap();
        assert!(got.distance(under[1]) < 1e-12);
    }

    /// Whether no wall of `body` runs in the ring about `on` from `near` to `far`, over the floor square to `up`.
    fn is_clear(
        body: &Brep,
        (on, up, off): (Point3, Vec3, f64),
        way: Vec3,
        [near, far]: [f64; 2],
    ) -> bool {
        const FINE: f64 = 5e-6;
        let (mut paced, mut budget) = (Paced::default(), Budget::unlimited());
        let (stop, floor) = (Stop::new(), (on, up));
        let got =
            Section::under::<TraceError>(body, floor, (off, FINE), &mut paced, &mut budget, &stop)
                .unwrap();
        let ring = Swath::new(on, up, (on + way * near, on + way * far), None, FINE).unwrap();
        let at = (&ring, up);
        !got.unread
            && (got.held.iter()).all(|b| b.is_some_and(|b| ring.misses(&b.corners())))
            && flat_told::<TraceError>(&got.flat, &[], at, &mut paced, &mut budget, &stop).unwrap()
            && bent_told::<TraceError>(&got.bent, &[], at, &mut paced, &mut budget, &stop).unwrap()
    }

    /// A wall's end just inside the ring is not lost where the coordinates are too coarse to say so: nothing is
    /// clear there any more. The wall on either side, its edges run either way.
    #[test]
    fn a_wall_far_from_the_origin_is_not_put_beside_its_place() {
        let doc = Document::default();
        for (far, read) in [
            (0.0, true),
            (33_554_432.0, true),
            (549_755_813_888.0, false),
            (1_099_511_627_776.0, false),
        ] {
            for (q, inside) in [(0.198_65, true), (0.198_75, false)] {
                for side in [1.0, -1.0] {
                    for turned in [false, true] {
                        let p = |x: f64, y: f64| Point2::new(side * x, y);
                        let mut ring = [
                            p(15.0, -q),
                            p(15.0, -10.0),
                            p(17.0, -10.0),
                            p(17.0, 2.0 - q),
                        ];
                        if turned != (side < 0.0) {
                            ring.reverse();
                        }
                        let outer = (0..4).map(|k| Segment::line(ring[k], ring[(k + 1) % 4]));
                        let region =
                            Region::new(outer.collect(), Vec::new(), doc.resolution()).unwrap();
                        let on = Point3::new(far, 0.0, 0.0);
                        let frame = Frame::new(on, Vec3::Z, Vec3::X).unwrap();
                        let span = made::Span::new(mm(13.0), mm(40.0));
                        let body = made::extrude(&region, &frame, span, &doc).unwrap().body;
                        let clear = is_clear(&body, (on, Vec3::Y, 0.0), Vec3::X, [5.0, 20.0]);
                        assert_eq!(clear, read && !inside, "{far} {q} {side} {turned}");
                    }
                }
            }
        }
        // a crossing alone, from either end
        for (far, given) in [(0.0, true), (1_099_511_627_776.0, false)] {
            let ends = [[15.0, -0.25], [17.0, 1.75]].map(|[x, y]| Point3::new(far + x, y, 13.0));
            for ends in [ends, [ends[1], ends[0]]] {
                let floor = (Point3::new(far, 0.0, 0.0), Vec3::Y);
                assert_eq!(crossing(ends, floor, (0.0, 5e-6)).is_some(), given, "{far}");
            }
        }
        // the floor's own height counts with the edge's slope
        let ends = [[15.0, -0.25], [17.0, 1.75]].map(|[x, y]| Point3::new(x, y, 13.0));
        let floor = (Point3::new(0.0, 0.0, 0.0), Vec3::Y);
        assert!(crossing(ends, floor, (5e-7, 5e-6)).is_some());
        assert!(crossing(ends, floor, (7e-7, 5e-6)).is_none());
    }

    /// A cone or a cylinder that leans within what counts as upright is read as a circle only where the lean
    /// does not show at the floor: over a flat cone's whole width, and at the end of a long cylinder.
    #[test]
    fn a_lean_that_shows_at_the_floor_is_not_read_as_a_circle() {
        let doc = Document::default();
        let floor = (Point3::new(0.0, 0.0, 0.0), Vec3::Z);
        // the half height, the radius at the floor, the slope, and the ring
        for (half, wide, slope, ring) in [
            (0.01, 50_000.02, 1000.0, [49_995.0, 50_000.0]),
            (0.001, 20.000_05, 10_000.0, [10.0, 20.0]),
        ] {
            for (lean, clear) in [
                (0.0, true),
                (8e-10, false),
                (-8e-10, false),
                (1.1e-9, false),
            ] {
                let z = Vec3::new(lean, 0.0, 1.0);
                let frame = Frame::new(floor.0 - z * half, z, Vec3::Y).unwrap();
                let radii = [wide - slope * half, wide + slope * half].map(mm);
                let body = made::cone(&frame, radii, mm(2.0 * half), &doc)
                    .unwrap()
                    .body;
                assert_eq!(
                    is_clear(&body, (floor.0, floor.1, 0.0), Vec3::X, ring),
                    clear,
                    "{wide} {lean}"
                );
            }
        }
        for (lean, clear) in [(0.0, true), (8e-10, false), (-8e-10, false)] {
            let z = Vec3::new(lean, 0.0, 1.0);
            let frame = Frame::new(floor.0 - z * 1e6, z, Vec3::Y).unwrap();
            let body = made::cylinder(&frame, mm(20.000_05), mm(1e6 + 10.0), &doc)
                .unwrap()
                .body;
            let got = read(&body, 0.0, u64::MAX, &Stop::new()).0.unwrap();
            assert_eq!(
                (got.bent.len(), got.held.len()),
                if clear { (1, 0) } else { (0, 1) },
                "{lean}"
            );
        }
    }

    /// How far a foot's centre lies off its floor is not lost where the floor's frame is far off along it, for a
    /// flat cone and for an edge near to level; on the floor itself both are read.
    #[test]
    fn a_floor_with_a_far_frame_is_off_by_as_much_as_with_a_near_one() {
        let doc = Document::default();
        let up = Vec3::new(-1.0, -1.0, 0.0) * 0.5_f64.sqrt();
        for origin in [Point3::ORIGIN, Point3::new(8e7, -8e7, 0.0)] {
            for normal in [up, -up] {
                let floor = Plane::new(Frame::new(origin, normal, Vec3::Z).unwrap());
                for by in [0.0, 4e-9, -4e-9] {
                    let on = Point3::new(0.0, by, 0.0);
                    let off = off_floor(&floor, on);
                    let case = format!("{origin:?} {normal:?} {by}: {off}");
                    let true_off = by.abs() * 0.5_f64.sqrt();
                    assert!(
                        off >= true_off && off <= true_off * (1.0 + 1e-12) + 1e-300,
                        "{case}"
                    );
                    // the wall is 20.000015 wide at the centre's height, and 19.99999 on the floor under it
                    let frame = Frame::new(on - up * 0.001, up, Vec3::Z).unwrap();
                    let radii = [10.000_015, 30.000_015].map(mm);
                    let body = made::cone(&frame, radii, mm(0.002), &doc).unwrap().body;
                    let clear = is_clear(&body, (on, up, off), Vec3::Z, [10.0, 20.0]);
                    assert_eq!(clear, by == 0.0, "{case}");
                    let half = Vec3::Z * 150.0 + up * 0.4;
                    for ends in [[on - half, on + half], [on + half, on - half]] {
                        let got = crossing(ends, (on, up), (off, 5e-6));
                        assert_eq!(got.is_some(), by == 0.0, "{case}");
                    }
                }
            }
        }
    }

    /// A rim is read in the plane the walls were cut in, not about the axis of the ring that asks: where that
    /// leans within what counts as upright, a flat cone's rim still covers its wall.
    #[test]
    fn a_rim_is_read_in_the_plane_of_the_walls() {
        let doc = Document::default();
        let on = Point3::ORIGIN;
        let frame = Frame::new(Point3::new(0.0, 0.0, -0.01), Vec3::Z, Vec3::X).unwrap();
        let radii = [10.0, 20.0].map(mm);
        let body = made::cone(&frame, radii, mm(0.01), &doc).unwrap().body;
        let top = (body.faces())
            .find(|f| {
                matches!(f.surface(), Surface::Plane(_))
                    && f.uses().all(|u| u.edge().start().point().z.abs() < 1e-9)
            })
            .unwrap();
        let rims: BTreeSet<EdgeId> = top.uses().map(|u| u.edge().id()).collect();
        let (mut paced, mut budget, stop) = (Paced::default(), Budget::unlimited(), Stop::new());
        let by = (0.0, 5e-6);
        let section =
            Section::under::<TraceError>(&body, (on, Vec3::Z), by, &mut paced, &mut budget, &stop)
                .unwrap();
        assert_eq!((section.bent.len(), section.held.len()), (1, 0));
        for (lean, upright) in [(0.0, true), (8e-10, true), (-8e-10, true), (2e-9, false)] {
            let axis = Vec3::new(lean, 0.0, 1.0);
            let ring = Swath::new(
                on,
                axis,
                (on + Vec3::Y * 15.0, on + Vec3::Y * 25.0),
                None,
                5e-6,
            )
            .unwrap();
            for (left_out, covered) in [(&BTreeSet::new(), true), (&rims, false)] {
                let told = section.is_told::<TraceError>(
                    &body,
                    (top.id(), left_out),
                    &[],
                    (&ring, axis),
                    &mut paced,
                    &mut budget,
                    &stop,
                );
                assert_eq!(told.unwrap(), upright && covered, "{lean} {covered}");
            }
        }
    }

    /// The ends of an arc are taken from it to a wall far wider only where they are settled there, and only
    /// from one about the wall's own axis.
    #[test]
    fn an_arc_is_carried_to_a_wider_wall_only_while_its_ends_are_settled() {
        let wall = (true, Point3::new(0.0, 0.0, 10.0), 1000.0);
        for (radius, beside, given) in [
            (1000.0, 0.0, true),
            (1.0, 0.0, true),
            (1e-5, 0.0, false),
            (1000.0, 1e-6, false),
            (1.0, 1e-8, false),
        ] {
            let on = Frame::new(Point3::new(beside, 0.0, 2.0), Vec3::Z, Vec3::X).unwrap();
            let c = scx_curve::Circle::new(on, mm(radius), Sense::Forward).unwrap();
            let got = arc(wall, (&c, [0.5, 1.5]), Vec3::Z, 5e-6);
            assert_eq!(got.is_some(), given, "{radius} {beside}");
        }
    }

    /// A body that runs too far from the floor's place for its heights to be told there has no section.
    #[test]
    fn a_body_too_long_to_be_settled_is_not_read() {
        let doc = Document::default();
        for (long, unread) in [(1.7e8, false), (1.8e8, true)] {
            let on = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            let body = made::block(&on, [long, 4.0, 10.0].map(mm), &doc)
                .unwrap()
                .body;
            let got = read(&body, 10.0, u64::MAX, &Stop::new()).0.unwrap();
            assert_eq!(got.unread, unread, "{long}");
        }
    }

    /// A wall divided into many pieces is read once, and walls on as many lines once for each; both paid for as
    /// they are walked.
    #[test]
    fn a_wall_of_many_pieces_is_read_once_and_each_line_for_itself() {
        let line = |a: f64, b: f64, y: f64| Flat {
            out: Vec3::Y,
            ends: [a, b].map(|x| Point3::new(x, y, 10.0)),
        };
        let look = |n: u32, step: f64, limit: u64| {
            let at = |k: u32| 6.0 + 12.0 * f64::from(k) / f64::from(n);
            let walls: Vec<Flat> = (0..n)
                .map(|k| line(at(k), at(k + 1), step * f64::from(k)))
                .collect();
            let (mut paced, mut budget) = (Paced::default(), Budget::new(limit));
            let (at, stop) = ((&ring(), Vec3::Z), Stop::new());
            let rims = [line(5.0, 19.0, 0.0)];
            let got = flat_told::<TraceError>(&walls, &rims, at, &mut paced, &mut budget, &stop);
            (got, budget.used())
        };
        for (step, most) in [(0.0, 2), (1e-9, 4)] {
            let [few, many] = [100, 200].map(|n| {
                let (got, used) = look(n, step, u64::MAX);
                assert!(got.unwrap(), "{step}");
                used
            });
            assert!(
                many <= most * few + 64 && many >= 2 * few - 64,
                "{step} {few} {many}"
            );
            for limit in [0, 1, few / 2, few - 1] {
                let short = look(100, step, limit).0;
                assert!(
                    matches!(short, Err(TraceError::Exhausted(_))),
                    "{step} {limit}"
                );
            }
        }
        let (once, each) = (look(200, 0.0, u64::MAX).1, look(200, 1e-9, u64::MAX).1);
        assert!(once < 3000 && each > 40_000, "{once} {each}");
    }

    /// A pcurve through the chart of a curve in space has no price, nor has a surface whose fitted net is
    /// small beside its definition: a sphere with such a pcurve counts whole, and none of it is read.
    #[test]
    fn what_has_no_price_is_not_read() {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Prove);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let frame = |x: f64, z: f64| Frame::new(Point3::new(x, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let ball = made::sphere(&frame(0.0, 10.0), mm(5.0), &doc).unwrap().body;
        let bar = made::cylinder(&frame(2.0, 0.0), mm(1.5), mm(30.0), &doc);
        let body = boolean(&ball, &bar.unwrap().body, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let round = |f: &Face<'_, Finished>| matches!(f.surface(), Surface::Sphere(_));
        let f = body.faces().find(round).unwrap();
        let charted = f.uses().any(|u| {
            matches!(u.geom(), UseGeom::Pcurve { curve: c @ Curve2::OnChart(_), .. }
                if pcurve_price(c).is_none())
        });
        assert!(
            charted,
            "{:?}",
            f.uses().map(scx_brep::Use::geom).collect::<Vec<_>>()
        );
        let floor = (Point3::new(0.0, 0.0, 9.0), Vec3::Z);
        let look = |limit: u64, stop: &Stop| {
            let (mut paced, mut budget) = (Paced::default(), Budget::new(limit));
            let got = face_reach::<TraceError>(f, floor, &mut paced, &mut budget, stop);
            (got, budget.used())
        };
        let ((span, held), used) = {
            let (got, used) = look(u64::MAX, &stop);
            (got.unwrap(), used)
        };
        assert!((span[0] + 4.0).abs() < 1e-9 && (span[1] - 6.0).abs() < 1e-9);
        assert!((held.unwrap().min().x + 5.0).abs() < 1e-9);
        assert!(used <= f.uses().count() as u64, "{used}");
        assert!(matches!(look(0, &stop).0, Err(TraceError::Exhausted(_))));

        let range = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
        let from = Point3::new(47.0, 0.0, -2.5);
        let flank = scx_curve::Line::through(from, Point3::new(50.0, 0.0, -0.4)).unwrap();
        let turn = scx_num::extent1d::Extent1d::new(0.0, 9.0).unwrap();
        let axis = Point3::new(0.0, 0.0, 0.0);
        let screw = scx_surface::Screw::new(axis, Vec3::Z, 6.0, turn, None, doc.resolution());
        let sweep = scx_surface::Sweep::new(&Curve::Line(flank), range, screw.unwrap()).unwrap();
        let swept: Surface = scx_surface::Procedural::new(sweep).unwrap().into();
        assert!(swept.net().is_some() && surface_price(&swept).is_none());
    }

    /// A round wall is told by the arcs of the floor's rim over it alone: another piece of the same circle, or
    /// one with its material on the other side, is not.
    #[test]
    fn a_round_wall_is_told_only_where_a_rim_runs() {
        let rims = [round(3.0, 4.0), round(4.0, 5.5)];
        let other = Bent {
            outside: false,
            ..round(3.2, 5.2)
        };
        assert!(told(&[round(3.2, 5.2)], &rims));
        assert!(!told(&[other], &rims));
        assert!(!told(&[round(5.2, 5.7)], &rims));
        assert!(!told(&[round(0.0, 1.0)], &rims));
        // from within the rims, round the rest of the turn and back into them
        assert!(!told(&[round(5.4, 3.2 + TAU)], &rims));
        assert!(!told(&[round(0.0, TAU)], &rims));
        assert!(told(&[round(0.0, TAU)], &[round(2.0, 2.0 + TAU)]));
    }
}
