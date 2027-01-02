// Written for solidcorex. Apache-2.0.
//! Tube bounds: a sphere is the set of points at its radius from its centre, a ring torus the
//! set of points at its minor radius from its spine circle (`r < R`: the nearest point of the
//! spine to a point of the tube is the centre of its own cross-section). The distance from a
//! point or from a circle is 1-Lipschitz, so a point `q` is at least `|d(q, S) - r|` from every
//! point of a tube of spine `S` and radius `r`. Over a second tube (or an exact circle or point,
//! radius 0) of spine `S'` and radius `r'`, `d(q, S)` lies within `r'` of `d(s', S)` for the
//! centre `s'` of `q`'s cross-section, so the two are at least `min d(S', S) - r' - r` apart, and,
//! one inside the other, `r - max d(S', S) - r'` (read where one spine is a point; two circles
//! get the first alone, so a ring inside another's tube is left to the cells).
//!
//! That closes, in one read, the pairs the boxes close only cell by cell: two linked rings
//! whose nearest points form a whole circle (each point of one spine as far from the other
//! spine), a ball in a spherical socket, a circular seam concentric with another ring's spine.
//!
//! `min d(S', S)` for two circles is the least distance from a point of one circle to the other
//! circle (no closed form: a degree-eight equation), proved here by a best-first split of the
//! first circle's angle. On each arc the distance `G(u) = hypot(rho - R, z)` (from the point
//! `s(u)` to the circle of radius `R` about the second circle's axis) is bounded below by
//! - its second-order expansion at the arc's middle, with `|G''| <= R1^2 max(1/G, 1/rho) + R1`:
//!   `|s'| = |s''| = R1`, the distance from a circle has a gradient of length 1 and a Hessian of
//!   eigenvalues `0`, `1/G` (across the tube) and `(rho - R) / (G rho)` (about the axis), all
//!   at most `max(1/G, 1/rho)` where `G` and `rho` are above zero over the arc (`G` read at its
//!   least over the arc, 1-Lipschitz with the arc within `R1 h` of its middle; `rho`, the length
//!   of the point's part square to the axis, by that part's expansion below);
//! - near the axis, where `rho` vanishes and that expansion fails: `hypot(R - rho_max, |z|_min)`,
//!   with `rho_max` from the second-order expansion of the point's part square to the axis
//!   (exact to `R1 h^3 / 6`, the third derivative's bound), and `|z|` from its own;
//! - its third-order expansion at the middle, where `G` and `rho` are above zero over the arc:
//!   `G''(u_mid)` read (below), less `|G'''| h^3 / 6` with
//!   `|G'''| <= 6 k^2 R1^3 + 3 k R1^2 + R1`, `k = max(1/G, 1/rho)` over the arc. `G(u) = D(s(u))`
//!   for the distance `D` from the circle, so `G''' = D'''[s', s', s'] + 3 D''[s', s''] + D'[s''']`
//!   with `|s'''| = R1`. `D = h(rho, z)` for `h` the distance in the half plane from `(R, 0)`;
//!   `rho` is a distance in the plane square to the axis and `z` is linear. A distance from a
//!   point in a plane has a third derivative along a line of `-3 sin^2 t cos t / r^2` for the
//!   angle `t` from the line to the point, so at most `2 / sqrt(3) / r^2`. Along a line, with
//!   `q = (rho, z)`, `D''' = h'''[q', q', q'] + 3 h''[q', q''] + h'.q'''` with `|q'| <= 1`,
//!   `|q''| <= 1/rho` and `|q'''| <= 2 / sqrt(3) / rho^2`, so
//!   `|D'''| <= 1.155 / G^2 + 3 / (G rho) + 1.155 / rho^2 <= 6 k^2`. `G''` at the middle is
//!   `(rho - R)/G (e_phi . s')^2 / rho + ((e_rho . s')^2 + (n . s')^2 - G'^2) / G + grad D . s''`:
//!   the Hessian of `D` is `(rho - R)/(G rho)` about the axis and that of `h` across the tube;
//! - near the axis, where `1/rho` makes the expansion above loose, by
//!   `G^2 = (rho - R)^2 + z^2 = R^2 + |w|^2 - 2 R rho` for `w = s - o2`: `|w|^2` and `rho^2`
//!   are smooth (`|w|^2'''` is `2 w . s'''`, at most `2 |w| R1`, and `rho^2'''` is
//!   `2 (3 p' . p'' + p . p''')` for the part `p` square to the axis, at most
//!   `2 (3 R1^2 + rho R1)`), each to second order with that bound on the third, and
//!   `rho <= (rho^2 + c^2) / 2c` for any `c > 0` (taken as `rho` at the middle, or its reach over
//!   the arc where more), which leaves a quadratic in the angle less a cube;
//! - and everywhere `G(u_mid) - R1 h`.
//!
//! The split ends where the least lower bound is within `eps` of the least distance read, or
//! after [`MOST`] arcs; either way the least lower bound held is the answer, less the rounding.
//! A search works it out once for each two faces or edges it meets ([`Tubes`]), and is
//! charged for the arcs ([`ARCS_A_UNIT`]).

use core::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap};

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::wall::{
    Close, Flat, Rim, Wall, flat_to_wall, rim_of, rim_to_wall, tube_to_wall, wall_to_wall,
};
use super::{Of, Part, Piece, Source, source};
use crate::error::BodyqError;

/// The arcs a split of a circle starts from.
const START: usize = 256;

/// The arcs split at most, per pair of circles (about 20 ms where the least distance holds all the
/// way round, the bound then within a part in 10^10 of the circles' size).
const MOST: usize = 1 << 16;

/// The arcs charged as one unit of work: about what a search spends on a pair it cuts.
pub(super) const ARCS_A_UNIT: u64 = 64;

/// What a part is a subset of: points within `r` of a spine, every point of the part exactly `r`
/// from the spine.
#[derive(Clone, Copy)]
pub(super) struct Tube {
    pub(super) spine: Spine,
    pub(super) r: f64,
}

#[derive(Clone, Copy)]
pub(super) enum Spine {
    Point(Point3),
    Circle(Circle),
}

/// A circle: centre, the unit axes of its plane, its unit normal and its radius.
#[derive(Clone, Copy)]
pub(super) struct Circle {
    pub(super) o: Point3,
    pub(super) x: Vec3,
    pub(super) y: Vec3,
    pub(super) z: Vec3,
    pub(super) r: f64,
}

impl Circle {
    pub(super) fn of(k: &scx_curve::Circle) -> Option<Self> {
        let (f, r) = (k.frame(), k.radius().mm());
        r.is_finite().then_some(Self {
            o: f.origin(),
            x: f.x().as_vec(),
            y: f.y().as_vec(),
            z: f.z().as_vec(),
            r,
        })
    }

    pub(super) fn point(&self, u: f64) -> Point3 {
        let (s, c) = fmath::sin_cos(u);
        self.o + self.x * (c * self.r) + self.y * (s * self.r)
    }

    /// The first derivative of [`Circle::point`] (the second is the negated offset from the centre).
    fn tangent(&self, u: f64) -> Vec3 {
        let (s, c) = fmath::sin_cos(u);
        self.x * (-s * self.r) + self.y * (c * self.r)
    }

    /// `(rho, z)` of `p` about this circle's axis: its distance from the axis and its height.
    fn cylindrical(&self, p: Point3) -> (f64, f64) {
        let w = p - self.o;
        let z = w.dot(self.z);
        ((w - self.z * z).length(), z)
    }

    /// The distance from `p` to this circle.
    fn distance(&self, p: Point3) -> f64 {
        let (rho, z) = self.cylindrical(p);
        fmath::hypot(rho - self.r, z)
    }

    pub(super) fn scale(&self) -> f64 {
        self.o.to_vec().max_dimension().abs() + self.r
    }
}

fn surface_tube(s: &Surface) -> Option<Tube> {
    match s {
        Surface::Sphere(sp) => Some(Tube {
            spine: Spine::Point(sp.frame().origin()),
            r: sp.radius().mm(),
        }),
        Surface::Torus(t) => {
            let (big, small) = (t.major().mm(), t.minor().mm());
            // a ring torus only: on a horn or spindle torus a point's nearest spine point need
            // not be its own cross-section's centre
            if !(small.is_finite() && big.is_finite() && small > 0.0 && small < big * (1.0 - 1e-9))
            {
                return None;
            }
            let f = t.frame();
            Some(Tube {
                spine: Spine::Circle(Circle {
                    o: f.origin(),
                    x: f.x().as_vec(),
                    y: f.y().as_vec(),
                    z: f.z().as_vec(),
                    r: big,
                }),
                r: small,
            })
        }
        _ => None,
    }
}

/// What a part is to these bounds and those of [`wall`](super::wall).
enum Round<'a> {
    Tube(Tube),
    Wall(Wall),
    Rim(Rim),
    Flat(Flat<'a>),
}

/// Whether [`round`] has an answer to look for: by the kind alone, asked of every pair a search makes. A flat face
/// only once the search runs `late`: its edges are all read, for what a pair or two of cells mostly settle.
fn may_be_round(p: &Part<'_>, late: bool) -> bool {
    match p {
        Part::Cell(c) => match c.face.surface() {
            Surface::Sphere(_) | Surface::Torus(_) | Surface::Cylinder(_) | Surface::Cone(_) => {
                true
            }
            Surface::Plane(_) => late,
            _ => false,
        },
        Part::Piece(e) => {
            matches!(e.of, Of::Edge(_))
                && matches!(e.span, Some((Curve::Circle(_) | Curve::Line(_), _, _)))
        }
        _ => false,
    }
}

fn round<'a>(
    p: &Part<'a>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Round<'a>>, BodyqError> {
    Ok(match p {
        Part::Cell(c) => match c.face.surface() {
            Surface::Cylinder(_) | Surface::Cone(_) => Wall::of(c.face).map(Round::Wall),
            Surface::Plane(_) => Flat::of(c.face, budget, stop)?.map(Round::Flat),
            s => surface_tube(s).map(Round::Tube),
        },
        Part::Piece(Piece {
            of: Of::Edge(e), ..
        }) => rim_of(*e).map(Round::Rim),
        _ => None,
    })
}

/// The bound of each two faces or edges a search meets, the first body's first: it reads only
/// their surfaces, curves and reach, so it is worked out once. With it, where the two come that near, until the
/// search has looked there ([`Tubes::place`]).
#[derive(Default)]
pub(super) struct Tubes(BTreeMap<(Source, Source), (Option<f64>, Option<Point3>)>);

impl Tubes {
    /// A lower bound on the distance between a point of `a` and one of `b`, where each is a cell
    /// of a sphere, ring torus, cylinder or cone, or a piece of an exact circle or a straight edge, and
    /// one of them a cell (see the module note, and [`wall`](super::wall)'s); once the search runs `late`, a cell of
    /// a flat face beside a cylinder or cone too. `None` for other parts and for a probe's.
    ///
    /// # Errors
    /// The budget's and the stop's, between the arcs of a split: nothing is kept then.
    pub(super) fn gap(
        &mut self,
        a: &Part<'_>,
        b: &Part<'_>,
        late: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, BodyqError> {
        if !(may_be_round(a, late) && may_be_round(b, late)) {
            return Ok(None);
        }
        let (Some(sa), Some(sb)) = (source(a), source(b)) else {
            return Ok(None);
        };
        if let Some(&(g, _)) = self.0.get(&(sa, sb)) {
            return Ok(g);
        }
        // (two edges, or two flat faces, have no bound here, nor a flat face beside an edge or a tube)
        let wall = |p: &Part<'_>| match p {
            Part::Cell(c) => matches!(c.face.surface(), Surface::Cylinder(_) | Surface::Cone(_)),
            _ => false,
        };
        let flat = |p: &Part<'_>| matches!(p, Part::Cell(c) if matches!(c.face.surface(), Surface::Plane(_)));
        let cell = matches!(a, Part::Cell(_)) || matches!(b, Part::Cell(_));
        if !cell || ((flat(a) || flat(b)) && !(wall(a) || wall(b))) {
            return Ok(None);
        }
        let (ra, rb) = (round(a, budget, stop)?, round(b, budget, stop)?);
        let (Some(ra), Some(rb)) = (ra, rb) else {
            self.0.insert((sa, sb), (None, None));
            return Ok(None);
        };
        let of = |c: Option<Close>| (c.map(|c| c.gap), c.map(|c| c.at));
        let found = match (&ra, &rb) {
            (Round::Wall(v), Round::Wall(w)) => of(wall_to_wall(v, w, budget, stop)?),
            (Round::Tube(t), Round::Wall(w)) | (Round::Wall(w), Round::Tube(t)) => {
                of(tube_to_wall(t, w, budget, stop)?)
            }
            (Round::Rim(r), Round::Wall(w)) | (Round::Wall(w), Round::Rim(r)) => {
                of(rim_to_wall(r, w, budget, stop)?)
            }
            (Round::Flat(f), Round::Wall(w)) | (Round::Wall(w), Round::Flat(f)) => {
                of(flat_to_wall(f, w, budget, stop)?)
            }
            (Round::Tube(t), Round::Tube(x)) => (tube_gap(t, x, budget, stop)?, None),
            (Round::Tube(t), Round::Rim(Rim::Circle(k)))
            | (Round::Rim(Rim::Circle(k)), Round::Tube(t)) => {
                let x = Tube {
                    spine: Spine::Circle(*k),
                    r: 0.0,
                };
                (tube_gap(t, &x, budget, stop)?, None)
            }
            _ => (None, None),
        };
        self.0.insert((sa, sb), found);
        Ok(found.0)
    }

    /// A point beside which the faces or edges of `a` and `b` come as near as [`Tubes::gap`] has found, the first
    /// time it is asked: beside a ball or a ring at once, else, where it is on a rim of one of them, once the search
    /// runs `late`.
    pub(super) fn place(&mut self, a: &Part<'_>, b: &Part<'_>, late: bool) -> Option<Point3> {
        let place = &mut self.0.get_mut(&(source(a)?, source(b)?))?.1;
        let tube = |p: &Part<'_>| matches!(p, Part::Cell(c) if matches!(c.face.surface(), Surface::Sphere(_) | Surface::Torus(_)));
        if place.is_none() || !(late || tube(a) || tube(b)) {
            return None;
        }
        place.take()
    }
}

fn tube_gap(
    ta: &Tube,
    tb: &Tube,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BodyqError> {
    // two circles' least distance is the same either way round: split once
    if let (Spine::Circle(k1), Spine::Circle(k2)) = (&ta.spine, &tb.spine) {
        let slack = 64.0 * f64::EPSILON * (k1.scale() + k2.scale() + ta.r + tb.r);
        let least = split_min(k1, k2, budget, stop)?;
        return Ok(least.map(|d| d - ta.r - tb.r - slack));
    }
    let mut lo: Option<f64> = None;
    for (r, x) in [(ta, tb), (tb, ta)] {
        if r.r > 0.0
            && let Some(g) = bound(r, x)
        {
            lo = Some(lo.map_or(g, |l| l.max(g)));
        }
    }
    Ok(lo)
}

/// Every point of `x` against the tube `r` (`r.r > 0`).
fn bound(r: &Tube, x: &Tube) -> Option<f64> {
    let (near, far, scale) = spine_range(&x.spine, &r.spine)?;
    let slack = 64.0 * f64::EPSILON * (scale + r.r + x.r);
    let out = near - x.r - r.r;
    let inside = r.r - far - x.r;
    Some(out.max(inside) - slack)
}

/// Bounds on the least and greatest distance from a point of spine `from` to spine `to`, and
/// the scale of the coordinates read (for the rounding), where one is a point.
fn spine_range(from: &Spine, to: &Spine) -> Option<(f64, f64, f64)> {
    match (from, to) {
        (Spine::Point(p), Spine::Point(c)) => {
            let d = (*p - *c).length();
            let s = p.to_vec().max_dimension().abs() + c.to_vec().max_dimension().abs();
            Some((d, d, s))
        }
        (Spine::Point(p), Spine::Circle(k)) => {
            let d = k.distance(*p);
            Some((d, d, k.scale() + p.to_vec().max_dimension().abs()))
        }
        (Spine::Circle(k), Spine::Point(c)) => {
            let (rho, z) = k.cylindrical(*c);
            let s = k.scale() + c.to_vec().max_dimension().abs();
            Some((fmath::hypot(rho - k.r, z), fmath::hypot(rho + k.r, z), s))
        }
        // (two circles are bounded in [`tube_gap`], which splits once for both ways round)
        (Spine::Circle(_), Spine::Circle(_)) => None,
    }
}

/// A stretch of a circle's angle, `mid +- half`, and a lower bound over it: the least first out of a heap.
#[derive(Clone, Copy)]
pub(super) struct Arc {
    pub(super) lower: f64,
    pub(super) mid: f64,
    pub(super) half: f64,
}

impl PartialEq for Arc {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl Eq for Arc {}
impl PartialOrd for Arc {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Arc {
    // the least lower bound first out of a max-heap
    fn cmp(&self, o: &Self) -> Ordering {
        o.lower.total_cmp(&self.lower)
    }
}

/// A lower bound on the least distance from a point of `k1` to circle `k2` (see the module note).
fn split_min(
    k1: &Circle,
    k2: &Circle,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BodyqError> {
    let scale = k1.scale() + k2.scale();
    if !(scale.is_finite() && k1.r > 0.0 && k2.r > 0.0) {
        return Ok(None);
    }
    // before each block of arcs: a split that ends soon has asked too, and none is worked out unpaid
    let mut begin = |made: usize| -> Result<(), BodyqError> {
        if (made as u64).is_multiple_of(ARCS_A_UNIT) {
            stop.check()?;
            budget.charge(1)?;
        }
        Ok(())
    };
    let eps = 2e-9 * (1.0 + scale).sqrt();
    let slack = 64.0 * f64::EPSILON * scale;
    let mut best = f64::INFINITY;
    let mut heap = BinaryHeap::new();
    let half = core::f64::consts::PI / START as f64;
    for i in 0..START {
        begin(i)?;
        let mid = (2 * i + 1) as f64 * half;
        let (lower, at) = arc_lower(k1, k2, mid, half);
        best = best.min(at);
        heap.push(Arc { lower, mid, half });
    }
    let mut made = START;
    while let Some(a) = heap.pop() {
        if a.lower >= best - eps || made >= MOST || !a.lower.is_finite() {
            stop.check()?;
            return Ok(a.lower.is_finite().then_some(a.lower.min(best) - slack));
        }
        begin(made)?;
        let h = 0.5 * a.half;
        for mid in [a.mid - h, a.mid + h] {
            let (lower, at) = arc_lower(k1, k2, mid, h);
            best = best.min(at);
            heap.push(Arc {
                lower,
                mid,
                half: h,
            });
        }
        made += 2;
    }
    Ok(None)
}

/// A lower bound on the distance from `k1`'s points over angles `mid +- half` to circle `k2`,
/// and that distance at `mid` (see the module note; the rounding is taken off by the caller).
fn arc_lower(k1: &Circle, k2: &Circle, mid: f64, half: f64) -> (f64, f64) {
    let (r1, h) = (k1.r, half);
    let s = k1.point(mid);
    let d1 = k1.tangent(mid);
    let d2 = k1.o - s; // s''
    let n = k2.z;
    let w = s - k2.o;
    let z = w.dot(n);
    let perp = w - n * z;
    let rho = perp.length();
    let g = fmath::hypot(rho - k2.r, z);
    let reach = r1 * h;
    let mut lower = g - reach;
    let perp1 = d1 - n * d1.dot(n);
    let perp2 = d2 - n * d2.dot(n);
    // the part square to the axis over the arc, to second order (third derivative at most `r1`)
    let off = perp1.length() * h + 0.5 * perp2.length() * h * h + r1 * h * h * h / 6.0;
    // where the distance is smooth over the arc: to second order with `|G''|` bounded, and to
    // third with `G''` read at the middle and `|G'''|` bounded
    let (g_lo, rho_lo) = (g - reach, rho - off.min(reach));
    if g_lo > 0.0 && rho_lo > 0.0 {
        let kappa = (1.0 / g_lo).max(1.0 / rho_lo);
        let (e_rho, nu_rho, nu_z) = (perp * (1.0 / rho), (rho - k2.r) / g, z / g);
        let e_phi = n.cross(e_rho);
        let (a, b, c) = (e_rho.dot(d1), n.dot(d1), e_phi.dot(d1));
        let g1 = nu_rho * a + nu_z * b;
        let curve = r1 * r1 * kappa + r1;
        lower = lower.max(g - g1.abs() * h - 0.5 * curve * h * h);
        let g2 = nu_rho * c * c / rho
            + (a * a + b * b - g1 * g1) / g
            + nu_rho * e_rho.dot(d2)
            + nu_z * n.dot(d2);
        let m3 = 6.0 * kappa * kappa * r1 * r1 * r1 + 3.0 * kappa * r1 * r1 + r1;
        let quad = |t: f64| g + g1 * t + 0.5 * g2 * t * t;
        let mut least = quad(-h).min(quad(h));
        if g2 > 0.0 {
            least = least.min(quad((-g1 / g2).clamp(-h, h)));
        }
        let cube = m3 * h * h * h / 6.0;
        // the rounding of the terms, each a few ulps
        let round = 8.0 * f64::EPSILON * (g.abs() + g1.abs() * h + g2.abs() * h * h + cube);
        lower = lower.max(least - cube - round);
    }
    // near the axis, where `1/rho` grows: `G^2 = R^2 + |w|^2 - 2 R rho`, with `|w|^2` and `rho^2`
    // smooth, and `rho <= (rho^2 + c^2) / 2c` for any `c > 0`
    {
        let w0 = w.length();
        let (w1, w2) = (2.0 * w.dot(d1), 2.0 * (r1 * r1 + w.dot(d2)));
        let ew = (w0 + reach) * r1 / 3.0;
        let (q0, q1, q2) = (
            rho * rho,
            2.0 * perp.dot(perp1),
            2.0 * (perp1.dot(perp1) + perp.dot(perp2)),
        );
        let eq = r1 * r1 + (rho + reach) * r1 / 3.0;
        let c = rho.max(off).max(f64::MIN_POSITIVE.sqrt());
        let k = k2.r / c;
        let (a0, a1, a2) = (
            k2.r * k2.r + w0 * w0 - k * (q0 + c * c),
            w1 - k * q1,
            w2 - k * q2,
        );
        let quad = |t: f64| a0 + a1 * t + 0.5 * a2 * t * t;
        let mut least = quad(-h).min(quad(h));
        if a2 > 0.0 {
            least = least.min(quad((-a1 / a2).clamp(-h, h)));
        }
        let cube = (ew + k * eq) * h * h * h;
        let size =
            k2.r * k2.r + w0 * w0 + k * (q0 + c * c) + a1.abs() * h + a2.abs() * h * h + cube;
        let f_lo = least - cube - 16.0 * f64::EPSILON * size;
        if f_lo > 0.0 {
            lower = lower.max(f_lo.sqrt());
        }
    }
    // near the axis: the part square to the axis to second order, the height to second order
    let rho_hi = rho + off;
    let z1 = d1.dot(n);
    let z_lo = (z.abs() - z1.abs() * h - 0.5 * r1 * h * h).max(0.0);
    if rho_hi < k2.r {
        lower = lower.max(fmath::hypot(k2.r - rho_hi, z_lo));
    } else {
        lower = lower.max(z_lo);
    }
    (lower.min(g), g)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;
    use scx_base::hash::Rng;

    fn circle(o: [f64; 3], normal: Vec3, r: f64) -> Circle {
        let z = normal.normalized().unwrap().as_vec();
        let seed = if z.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
        let x = seed.cross(z).normalized().unwrap().as_vec();
        let y = z.cross(x);
        Circle {
            o: Point3::from(o),
            x,
            y,
            z,
            r,
        }
    }

    fn random_vec(rng: &mut Rng) -> Vec3 {
        loop {
            let v = Vec3::new(
                rng.next_signed_unit(),
                rng.next_signed_unit(),
                rng.next_signed_unit(),
            );
            if v.length() > 0.1 {
                return v;
            }
        }
    }

    /// The least distance from `k1`'s points over `mid +- half` to `k2`, by `n` samples and a
    /// golden section about the least: the truth to far below the bounds' slack.
    fn sampled(k1: &Circle, k2: &Circle, mid: f64, half: f64, n: usize) -> f64 {
        let at = |u: f64| k2.distance(k1.point(u));
        let step = 2.0 * half / n as f64;
        let (mut best, mut arg) = (f64::INFINITY, mid);
        for i in 0..=n {
            let u = mid - half + i as f64 * step;
            let d = at(u);
            if d < best {
                (best, arg) = (d, u);
            }
        }
        let (mut lo, mut hi) = ((arg - step).max(mid - half), (arg + step).min(mid + half));
        let phi = 0.5 * (5.0_f64.sqrt() - 1.0);
        for _ in 0..80 {
            let (a, b) = (hi - phi * (hi - lo), lo + phi * (hi - lo));
            if at(a) < at(b) {
                hi = b;
            } else {
                lo = a;
            }
        }
        best.min(at(0.5 * (lo + hi)))
    }

    /// Pairs of circles: random ones, and the continua (linked through each other's axis,
    /// coaxial, concentric in one plane), one through the other's centre, and far out.
    fn pairs() -> Vec<(Circle, Circle)> {
        let mut out = vec![
            (
                circle([30.0, 0.0, 0.0], Vec3::Y, 30.0),
                circle([0.0; 3], Vec3::Z, 30.0),
            ),
            (
                circle([30.0, 0.0, 0.0], Vec3::Y, 22.0),
                circle([0.0; 3], Vec3::Z, 30.0),
            ),
            (
                circle([0.0, 0.0, 5.0], Vec3::Z, 10.0),
                circle([0.0; 3], Vec3::Z, 12.0),
            ),
            (
                circle([0.0; 3], Vec3::Z, 10.0),
                circle([0.0; 3], Vec3::Z, 12.0),
            ),
            (
                circle([10.0, 0.0, 0.0], Vec3::new(0.3, 1.0, 0.2), 10.0),
                circle([0.0; 3], Vec3::Z, 7.0),
            ),
            (
                circle([3.0e6, -1.0e6, 2.0e6], Vec3::new(1.0, 2.0, 3.0), 3.0e4),
                circle(
                    [3.0e6 + 3.0e4, -1.0e6, 2.0e6],
                    Vec3::new(-2.0, 1.0, 0.0),
                    3.0e4,
                ),
            ),
        ];
        let mut rng = Rng::new(Rng::DEFAULT_SEED);
        for _ in 0..40 {
            let o = random_vec(&mut rng) * 20.0;
            let r1 = 0.5 + 30.0 * rng.next_f64();
            let r2 = 0.5 + 30.0 * rng.next_f64();
            out.push((
                circle([o.x, o.y, o.z], random_vec(&mut rng), r1),
                circle([0.0; 3], random_vec(&mut rng), r2),
            ));
        }
        out
    }

    /// No arc's bound exceeds the least distance over it, for arcs of every size the split
    /// makes and anywhere round the circle.
    #[test]
    fn an_arc_bound_never_exceeds_the_sampled_least() {
        let mut rng = Rng::new(7);
        for (i, (k1, k2)) in pairs().iter().enumerate() {
            for level in 0..14 {
                let half = core::f64::consts::PI / 256.0 / f64::from(1u32 << level) * 32.0;
                for _ in 0..12 {
                    let mid = core::f64::consts::TAU * rng.next_f64();
                    let (lower, at) = arc_lower(k1, k2, mid, half);
                    let truth = sampled(k1, k2, mid, half, 200);
                    let slack = 64.0 * f64::EPSILON * (k1.scale() + k2.scale());
                    assert!(
                        lower <= truth + slack,
                        "pair {i}, half {half}, mid {mid}: {lower} over {truth}"
                    );
                    assert!((at - k2.distance(k1.point(mid))).abs() <= slack, "pair {i}");
                }
            }
        }
    }

    /// The split's bound holds the least distance between the circles, and is near it.
    #[test]
    fn the_split_bounds_the_least_distance_closely() {
        for (i, (k1, k2)) in pairs().iter().enumerate() {
            let truth = sampled(
                k1,
                k2,
                core::f64::consts::PI,
                core::f64::consts::PI,
                200_000,
            );
            let lower = split_min(k1, k2, &mut Budget::new(MOST as u64), &Stop::new())
                .unwrap()
                .unwrap();
            let scale = k1.scale() + k2.scale();
            assert!(lower <= truth, "pair {i}: {lower} over {truth}");
            // within the split's own tolerance, where it ends before its cap
            let eps = 2e-9 * (1.0 + scale).sqrt() + 64.0 * f64::EPSILON * scale;
            assert!(truth - lower <= eps, "pair {i}: {lower} far below {truth}");
        }
    }

    /// The split's arcs are charged, and a budget too small or a stop set ends it with no bound.
    #[test]
    fn a_split_is_charged_and_stopped() {
        let ring = |o, z| circle(o, z, 30.0);
        let (a, b) = (ring([0.0; 3], Vec3::Z), ring([30.0, 0.0, 0.0], Vec3::Y));
        let mut all = Budget::new(MOST as u64);
        assert!(split_min(&a, &b, &mut all, &Stop::new()).unwrap().is_some());
        let first = START as u64 / ARCS_A_UNIT;
        assert!(
            all.used() > first && all.used() <= MOST as u64 / ARCS_A_UNIT,
            "{}",
            all.used()
        );
        for units in [0, first, all.used() - 1] {
            assert!(split_min(&a, &b, &mut Budget::new(units), &Stop::new()).is_err());
        }
        let stop = Stop::new();
        stop.set();
        assert!(split_min(&a, &b, &mut Budget::new(MOST as u64), &stop).is_err());
    }

    /// A split is charged for each block of arcs it begins, a part of one too, and asks the stop however soon it
    /// ends: 282 arcs are five units, and one circle against itself ends with the 256 it starts from, four.
    #[test]
    fn a_short_split_is_charged_and_stopped_too() {
        let flat = |x, r| circle([x, 0.0, 0.0], Vec3::Z, r);
        let stopped = Stop::new();
        stopped.set();
        // (the second circle lies outside the first: 14 between the centres, less 1 and 8)
        for (a, b, units, want) in [
            (flat(2.0, 1.0), flat(16.0, 8.0), 5, 5.0),
            (flat(0.0, 1.0), flat(0.0, 1.0), 4, 0.0),
        ] {
            let mut enough = Budget::new(units);
            let got = split_min(&a, &b, &mut enough, &Stop::new())
                .unwrap()
                .unwrap();
            assert!(got <= want && want - got < 1e-7, "{got} for {want}");
            assert_eq!(enough.used(), units);
            let short = split_min(&a, &b, &mut Budget::new(units - 1), &Stop::new());
            assert!(
                matches!(short, Err(BodyqError::Exhausted { .. })),
                "{short:?}"
            );
            let mut unspent = Budget::new(units);
            let cut = split_min(&a, &b, &mut unspent, &stopped);
            assert!(matches!(cut, Err(BodyqError::Cancelled)), "{cut:?}");
            assert_eq!(unspent.used(), 0);
        }
    }

    /// A ring torus is bounded by its spine, a horn or spindle one is not; a sphere by its centre.
    #[test]
    fn tubes_are_rings_and_spheres() {
        let gap = |a: &Tube, b: &Tube| {
            tube_gap(a, b, &mut Budget::new(MOST as u64), &Stop::new())
                .unwrap()
                .unwrap()
        };
        let a = Tube {
            spine: Spine::Circle(circle([0.0; 3], Vec3::Z, 30.0)),
            r: 8.0,
        };
        let b = Tube {
            spine: Spine::Circle(circle([30.0, 0.0, 0.0], Vec3::Y, 30.0)),
            r: 8.0,
        };
        let g = gap(&a, &b);
        assert!(g <= 14.0 && g > 14.0 - 1e-7, "{g}");
        let ball = Tube {
            spine: Spine::Point(Point3::from([0.0; 3])),
            r: 21.0,
        };
        let g = gap(&a, &ball);
        assert!(g <= 1.0 && g > 1.0 - 1e-11, "{g}");
        // a ball round the ring: the inside bound
        let shell = Tube {
            spine: Spine::Point(Point3::from([0.0; 3])),
            r: 40.0,
        };
        let g = gap(&a, &shell);
        assert!(g <= 2.0 && g > 2.0 - 1e-11, "{g}");
    }
}
