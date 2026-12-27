// Written for solidcorex. Apache-2.0.
//! Two revolutions on one axis that meet only on the axis, at poles both generators reach
//! (rows PF2641, PF3544).
//!
//! A sweep whose profile reaches past a bend's axis revolves each side of the cut about that
//! axis on its own (`scx_make`'s bent sweep, the pin's `swept_run` with `halves_across`): the
//! side on the path's side turns one way from the cut, the side past the axis the other way,
//! so their walls stand in half-planes on either side of the axis and touch only where a
//! profile curve crosses the cut, at the axis. There both walls collapse to one point (each
//! generator's pole), and the general intersector, which reads the pair near the touch as a
//! tangent band, cannot decide it. Turned less than half way the two walls cover apart
//! angles about the axis; turned further (or where the side past the axis turns from the near
//! side's end cap round to its start cap) they cover some azimuths both, one inside the other
//! there: a circle crossing the axis sweeps a spindle whose outer wall (the near side's) and
//! inner wall (the side past the axis) meet only at its two poles (PF3544).
//!
//! # The proof
//!
//! - **One half-plane each.** Every control point of a generator lies within the rounding of
//!   the plane through the axis along a unit `e` square to it, on `e`'s side, and the weights
//!   are positive, so the curve lies in the half-plane (in its points' hull). There a point's
//!   distance from the axis is `rho = e . (G - o)` and its height `h = axis . (G - o)`, to
//!   within the rounding: linear in the point, so a piece's control points bound both.
//! - **Apart in the meridian.** Turning about the axis moves no point's `rho` or `h`, so two
//!   points are at least `|rho1 - rho2|` and `|h1 - h2|` apart whatever their azimuths.
//! - **Apart angles.** The face over the angles `t0..t1` covers the azimuths `phi + s [t0, t1]` (`phi`
//!   the half-plane's, `s` the axis's sense against the first's). Where the two arcs are at
//!   least `g > 0` apart round the axis, two points at `rho1` and `rho2` from it are at least
//!   `max(rho1, rho2) sin(min(g, pi / 2))` apart (`overlap::apart_angle`'s bound). Where they
//!   overlap this bound is not taken (zero). A face's `u` counts whole turns, a rational
//!   parameter of the angle, so each arc is read through [`scx_surface::Turning::angle`]: read as
//!   radians, a whole turn is an arc of 1, and two whole spindles whose seams stand further
//!   apart than that were taken as apart round the axis (PF8441).
//! - **Pairs of pieces.** The two generators over the faces' `v` are read as pairs of pieces,
//!   from the whole pair: a pair whose boxes of `(rho, h)` are apart by more than the
//!   tolerance and the rounding (`slack`) by either bound has no point of one within the
//!   tolerance of the other, and is dropped; else the wider piece is halved, until both
//!   pieces' control points lie in boxes no wider than the tolerance within [`POLE_BAND`]
//!   tolerances of a pole both generators reach (a pair that small elsewhere is halved on;
//!   each piece at most a double's precision deep).
//! - **The touch.** Every such pair left lies in the band of a pole both generators
//!   have in their faces (within the tolerance of each other): one touch there, answered as
//!   the first surface's pole, tangent. No pair left is [`Intersection::Empty`]. A pair that
//!   neither parts nor reaches a shared pole (a crossing of the meridians, or a generator
//!   running along the axis) within a double's precision of halving, or more pairs than
//!   [`MOST_PAIRS`], is the general intersector's (`None`).
//! - **Orders in the band.** Where the turns overlap, a pair parted by `rho` at one height
//!   says which wall stands outside there. A pair in a pole's band read in the other order
//!   from the walls' elsewhere (or in both orders there) has meridians that cross inside the
//!   band, a meeting off the pole that the band would take for its touch: `None` (PF3544
//!   review).
//!
//! Taken up front when both surfaces are procedural revolutions on one axis (the second's
//! axis within the rounding of the first's over the pair's reach) with planar generators each
//! in its half-plane: `None` for any other pair, decided before any solve.

use core::f64::consts::{FRAC_PI_2, TAU};

use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_surface::{Revolution, Surface, Turning, turning};

use super::{Contact, Intersection, IntersectionPoint};

/// The rounding of a coordinate of size `size`: the slack within which a point is on a
/// plane or a line through the stored axis.
fn rounding(size: f64) -> f64 {
    8.0 * f64::EPSILON * size
}

/// A revolution read about the first one's axis: its generator over the face's `v` (`v`),
/// the unit `e` of its half-plane, and its axis's sense against the first's (`1` or `-1`).
struct Side {
    generator: NurbsCurve<3>,
    e: Vec3,
    v: Extent1d,
    revolution: Revolution,
    sense: f64,
}

/// The most pairs of pieces [`at_poles`] reads before it leaves the pair to the general
/// intersector: near a shared pole each halving keeps a few pairs, and halving stops within a
/// double's precision (`f64::MANTISSA_DIGITS` deep), so a touch at the poles needs far fewer;
/// two generators that stay within the tolerance of each other along a stretch (one wall on
/// the other) would need a pair per tolerance of its length.
// perf: the bent sweep's walls (PF3544) read at most 143 pairs over the sweep of bend
// angles and offsets (one pair per halving near each pole; the pole band only ends pairs
// sooner); the cap is 3,392.
const MOST_PAIRS: usize = 64 * f64::MANTISSA_DIGITS as usize;

/// The band about a shared pole, in tolerances, within which two pieces within the
/// tolerance of each other are the pole's touch: two meridians leaving the pole with `rho`
/// growing at rates `s_a` and `s_b` along the axis stay within the tolerance of each other
/// out to about `tol / |s_a - s_b|` from it, so this band holds the touch of meridians whose
/// rates differ by an eighth or more (a lens's walls, the far one inside the near one, part
/// at about half its rate). Closer rates leave pieces in the band's edge unparted, and the
/// halving runs out: the general intersector's (`None`).
const POLE_BAND: f64 = 8.0;

/// The pair when both are procedural revolutions on one axis that meet only at poles both
/// generators reach (module docs): `None` for any other pair, decided before any solve.
pub(super) fn at_poles(
    x: &Surface,
    xe: &Extent2d,
    y: &Surface,
    ye: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    let (Surface::Procedural(_), Surface::Procedural(_)) = (x, y) else {
        return None;
    };
    let (ta, tb) = (turning(x)?, turning(y)?);
    let (ra, rb): (&Revolution, &Revolution) = (&ta.revolution, &tb.revolution);
    let (axis, o) = (ra.axis().as_vec(), ra.origin());
    let size = reach(ra, o).max(reach(rb, o)) + o.to_vec().length();
    let slack = rounding(size);
    let b_axis = rb.axis().as_vec();
    let sense = if axis.dot(b_axis) < 0.0 { -1.0 } else { 1.0 };
    let w = rb.origin() - o;
    // On one axis: the second's axis direction and point within the rounding over the reach.
    if axis.cross(b_axis).length() * size > slack || (w - axis * w.dot(axis)).length() > slack {
        return None;
    }
    let a = side(ra.clone(), xe, axis, o, slack, 1.0)?;
    let b = side(rb.clone(), ye, axis, o, slack, sense)?;
    // the angle bound's factor where the turns are apart, else none
    let spread = gap(&a, arc(x, &ta, xe)?, &b, arc(y, &tb, ye)?, axis)
        .map_or(0.0, |g| fmath::sin(g.min(FRAC_PI_2)));
    let height = |p: Point3| (p - o).dot(axis);
    let in_face = |s: &Side| -> Vec<Point3> {
        s.revolution
            .poles()
            .into_iter()
            .filter(|q| s.v.contains_value(q.v, 0.0))
            .map(|q| q.point)
            .collect()
    };
    let (poles_a, poles_b) = (in_face(&a), in_face(&b));
    // the poles both reach: the first's, at its height
    let shared: Vec<(Point3, f64)> = poles_a
        .iter()
        .filter(|p| poles_b.iter().any(|q| p.distance(*q) <= tol))
        .map(|&p| (p, height(p)))
        .collect();
    let apart = tol + slack;
    let mut touches: Vec<Point3> = Vec::new();
    // Where the turns overlap, the orders of `rho` (whether the first's piece stands outside
    // the second's) of pairs parted by `rho` at one height ([`Orders`]): in a pole's band, and
    // elsewhere.
    let (mut in_band, mut outside) = (Orders::default(), Orders::default());
    let mut stack = vec![(
        Piece::of(a.generator.clone(), &a, axis, o),
        Piece::of(b.generator.clone(), &b, axis, o),
        0_u32,
    )];
    let mut read = 0_usize;
    while let Some((pa, pb, depth)) = stack.pop() {
        read += 1;
        if read > MOST_PAIRS {
            return None;
        }
        let far = pa.rho[0].max(pb.rho[0]) * spread;
        let (a_out, b_out) = (pa.rho[0] > pb.rho[1] + apart, pb.rho[0] > pa.rho[1] + apart);
        if a_out || b_out || pa.h[0] > pb.h[1] + apart || pb.h[0] > pa.h[1] + apart || far > apart {
            // parted by `rho` at one height (their heights overlap by more than the rounding)
            // where the turns overlap: note which stands outside, in a pole's band or not
            if spread == 0.0
                && (a_out || b_out)
                && pa.h[0] < pb.h[1] - slack
                && pb.h[0] < pa.h[1] - slack
            {
                let band = shared
                    .iter()
                    .any(|(_, h)| pa.near(*h, POLE_BAND * tol) && pb.near(*h, POLE_BAND * tol));
                if band { &mut in_band } else { &mut outside }.note(a_out);
            }
            continue;
        }
        let (wa, wb) = (pa.wide(), pb.wide());
        // Two pieces no wider than the tolerance, within it of each other, in the band of a
        // shared pole touch there ([`POLE_BAND`]); elsewhere they are halved on, until they
        // part or the halving runs out (`None`).
        if wa <= tol
            && wb <= tol
            && let Some(&(pole, _)) = shared
                .iter()
                .find(|(_, h)| pa.near(*h, POLE_BAND * tol) && pb.near(*h, POLE_BAND * tol))
        {
            if !touches.contains(&pole) {
                touches.push(pole);
            }
            continue;
        }
        if depth >= 2 * f64::MANTISSA_DIGITS {
            return None;
        }
        if wa >= wb {
            let [l, r] = pa.halves(&a, axis, o)?;
            stack.push((l, pb.clone(), depth + 1));
            stack.push((r, pb, depth + 1));
        } else {
            let [l, r] = pb.halves(&b, axis, o)?;
            stack.push((pa.clone(), l, depth + 1));
            stack.push((pa, r, depth + 1));
        }
    }
    // A pair parted in a pole's band in the other order from the walls' elsewhere (or in
    // both orders there) has meridians that cross inside the band, a meeting off the pole the
    // band would read as its touch (PF3544 review: a kinked meridian crossing the other
    // within a few tolerances of the pole): the general intersector's.
    if in_band.crosses(outside) {
        return None;
    }
    if touches.is_empty() {
        return Some(Intersection::Empty);
    }
    Some(Intersection::Pieces {
        curves: Vec::new(),
        points: touches
            .into_iter()
            .map(|point| IntersectionPoint {
                point,
                contact: Contact::Tangent,
                narrow: false,
            })
            .collect(),
    })
}

/// The orders seen of pairs of pieces parted by `rho` at one height: the first's piece
/// outside the second's, and inside it.
#[derive(Clone, Copy, Default)]
struct Orders {
    outside: bool,
    inside: bool,
}

impl Orders {
    /// Notes one pair's order (`a_out`: the first's piece outside).
    fn note(&mut self, a_out: bool) {
        if a_out {
            self.outside = true;
        } else {
            self.inside = true;
        }
    }

    /// Whether these orders (in a pole's band) show the meridians crossing: both orders, or
    /// one that `elsewhere` (out of every band) never shows while it shows the other.
    fn crosses(self, elsewhere: Self) -> bool {
        (self.outside && self.inside)
            || (self.outside && elsewhere.inside && !elsewhere.outside)
            || (self.inside && elsewhere.outside && !elsewhere.inside)
    }
}

/// A piece of a generator with the box of its control points' `(rho, h)` about the axis.
#[derive(Clone)]
struct Piece {
    curve: NurbsCurve<3>,
    rho: [f64; 2],
    h: [f64; 2],
}

impl Piece {
    /// `curve`, a piece of `s`'s generator, with its box.
    fn of(curve: NurbsCurve<3>, s: &Side, axis: Vec3, o: Point3) -> Self {
        let (mut rho, mut h) = (
            [f64::INFINITY, f64::NEG_INFINITY],
            [f64::INFINITY, f64::NEG_INFINITY],
        );
        for &[px, py, pz] in curve.points() {
            let w = Point3::new(px, py, pz) - o;
            let (r, z) = (w.dot(s.e), w.dot(axis));
            rho = [rho[0].min(r), rho[1].max(r)];
            h = [h[0].min(z), h[1].max(z)];
        }
        Self { curve, rho, h }
    }

    /// The diagonal of its box.
    fn wide(&self) -> f64 {
        fmath::hypot(self.rho[1] - self.rho[0], self.h[1] - self.h[0])
    }

    /// Whether its box comes within `tol` of the point of the axis at height `at`.
    fn near(&self, at: f64, tol: f64) -> bool {
        let dr = self.rho[0].max(0.0);
        let dh = (self.h[0] - at).max(at - self.h[1]).max(0.0);
        fmath::hypot(dr, dh) <= tol
    }

    /// Its two halves, at the middle of its domain.
    fn halves(&self, s: &Side, axis: Vec3, o: Point3) -> Option<[Self; 2]> {
        let d = self.curve.domain();
        let (l, r) = self.curve.split(0.5 * (d.min() + d.max())).ok()?;
        Some([Self::of(l, s, axis, o), Self::of(r, s, axis, o)])
    }
}

/// The farthest a control point of `r`'s generator stands from `o`.
fn reach(r: &Revolution, o: Point3) -> f64 {
    r.generator_nurbs().map_or(f64::INFINITY, |g| {
        g.points()
            .iter()
            .map(|&[px, py, pz]| (Point3::new(px, py, pz) - o).length())
            .fold(0.0, f64::max)
    })
}

/// `r` read about the first axis: its generator over the face's `v`, in one half-plane.
fn side(
    revolution: Revolution,
    e2: &Extent2d,
    axis: Vec3,
    o: Point3,
    slack: f64,
    sense: f64,
) -> Option<Side> {
    let v = e2.y_interval().intersect(revolution.range())?;
    let whole = revolution.generator_nurbs()?;
    if whole
        .weights()
        .is_some_and(|w| w.iter().any(|&x| x.is_nan() || x <= 0.0))
    {
        return None;
    }
    let generator = clipped(whole, v)?;
    let radial: Vec<Vec3> = generator
        .points()
        .iter()
        .map(|&[px, py, pz]| {
            let w = Point3::new(px, py, pz) - o;
            w - axis * w.dot(axis)
        })
        .collect();
    let far = radial
        .iter()
        .copied()
        .max_by(|p, q| p.length().total_cmp(&q.length()))?;
    let e = far.normalized()?.as_vec();
    let across = axis.cross(e);
    let planar = radial
        .iter()
        .all(|r| r.dot(across).abs() <= slack && r.dot(e) >= -slack);
    planar.then_some(Side {
        generator,
        e,
        v,
        revolution,
        sense,
    })
}

/// `g` over `v` (inside its domain), split at `v`'s ends where they are inside.
pub(super) fn clipped(g: NurbsCurve<3>, v: Extent1d) -> Option<NurbsCurve<3>> {
    let d = g.domain();
    let g = if v.min() > d.min() && v.min() < d.max() {
        g.split(v.min()).ok()?.1
    } else {
        g
    };
    let d = g.domain();
    if v.max() > d.min() && v.max() < d.max() {
        Some(g.split(v.max()).ok()?.0)
    } else {
        Some(g)
    }
}

/// How many turns from the base turn a face's angles are no longer read: the surface is evaluated
/// about the middle of a quarter turn, `(k + 1/2) / 4`, and from `k = 2^52` on the half is
/// rounded away.
const MOST_TURNS: f64 = (1_u64 << (f64::MANTISSA_DIGITS - 3)) as f64;

/// The angles about its own axis, in radians from its generator, the face `e` of `s`, read as
/// `t`, covers: from an angle in the base turn, on past it where the face runs across the seam.
/// Both ends are moved by one number of whole periods first, which takes nothing from them: the
/// angle of a parameter many turns on is rounded by more than the faces may stand apart. `None`
/// from [`MOST_TURNS`] on, where the surface's own points stand at other angles.
fn arc(s: &Surface, t: &Turning<'_>, e: &Extent2d) -> Option<Extent1d> {
    let period = s.domain().u.period()?;
    let far = e.x_min().abs().max(e.x_max().abs());
    if far.is_nan() || far >= MOST_TURNS * period {
        return None;
    }
    let turns = (e.x_min() / period).floor() * period;
    Extent1d::new(t.angle(e.x_min() - turns), t.angle(e.x_max() - turns))
}

/// The least angle between the arcs of azimuth the two faces cover about `axis`, if they
/// are apart (more than zero); `None` where they overlap or either covers a whole turn. `ua` and
/// `ub` are each face's angles about its own axis ([`arc`]).
fn gap(a: &Side, ua: Extent1d, b: &Side, ub: Extent1d, axis: Vec3) -> Option<f64> {
    let (la, lb) = (ua.length(), ub.length());
    if la + lb >= TAU {
        return None;
    }
    // b's half-plane's azimuth from a's, right-handed about the first axis.
    let phi = fmath::atan2(b.e.dot(axis.cross(a.e)), b.e.dot(a.e));
    // Each arc as its start and length, right-handed about the first axis.
    let a0 = ua.min();
    let b0 = if b.sense > 0.0 {
        phi + ub.min()
    } else {
        phi - ub.max()
    };
    let start = (b0 - a0).rem_euclid(TAU);
    let (before, after) = (start - la, TAU - (start + lb));
    // Less the rounding of the angles, each within three turns: arcs that meet end to end are not
    // apart by it.
    let least = before.min(after) - rounding(3.0 * TAU);
    (least > 0.0).then_some(least)
}

#[cfg(test)]
mod tests;
