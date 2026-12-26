// Written for solidcorex. Apache-2.0.
//! [`revolution_twin`]: whether two procedural revolutions are one surface up to where their
//! seams stand, and the map between their uv (PF7134).
//!
//! A revolution turned about its own axis is the same point set under another record: its
//! generator starts the turn in another half plane. The same goes for one drawn with its axis
//! the other way, or its generator run backwards (a body turned end for end). The two are one
//! surface when their axis lines agree and one generator, carried round the axis, is the
//! other; that is read here from the axes and the generators' control nets, with a bound, and
//! nothing is sampled.
//!
//! **The bound**, read in intervals throughout, so it holds the rounding of every step.
//! Let `(x, y, h)` be a generator's coordinates in its own exact frame `(e, n x e, n)`: its
//! axis `n` and a radial direction `e` towards one paired control point. With the first's
//! frame turned by `shift` to `(e', y', n)`, the two surfaces' points at paired angles `t` and
//! one parameter are apart by
//!
//! - the generators' difference in those coordinates, `(x_a - x_b, y_a - y_b, h_a - h_b - h0)`,
//!   `h0` the height of the second's origin over the first's: a turn keeps its length;
//! - the axes' distance at the height `h_b`, affine in it, so greatest at an end of the heights;
//! - the frames' difference on the second's radial vector: at most its length times
//!   `sqrt(|e' - e_b|^2 + |y' - y_b|^2)`, whatever `t`.
//!
//! The generators are read on **one basis**: the affine map of the one's range onto the
//! other's carries knot onto knot exactly, multiplicities with them, decided in exact
//! arithmetic. Knots a rounding apart are two bases (how far a point then moves depends on the
//! weights' spread and the stretches between knots) and are not read here. On one basis each
//! generator's point is a mean of its control points weighted by the basis times its weights,
//! all positive, so the two are apart by at most the greatest distance of paired control points
//! plus, where the weights' ratios span `[m, M]`, `M / m - 1` of the first net's width. A net
//! states its points twice, `P` and `w P`; the enclosures hold both ([`Revolution::generator_in`]).
//!
//! The nets must pair point for point: one generator split or raised otherwise, or another
//! arc of the same circle, is not read here ([`super::same_revolution`] proves such meridians
//! one, with no map between their parameters). `None` says nothing of the two being apart.

use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector3d::{Point3, Vec3};

use super::{HomogeneousControls, Revolution};

/// How the uv of two revolutions that are one surface map to each other ([`revolution_twin`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RevolutionTwin {
    /// 1 where the axes point the same way, -1 where they are opposed: the first's angle
    /// (radians about its axis from its generator) is `shift + turn * ` the second's.
    pub turn: f64,
    /// The second's generator's angle about the first's axis, from the first's generator.
    pub shift: f64,
    /// A bound on the distance between the two surfaces at paired uv (mm): the generators'
    /// parameters paired exactly, which [`RevolutionTwin::v_on_a`] and
    /// [`RevolutionTwin::v_on_b`] round.
    pub gap: f64,
    /// The greatest distance of either generator's control points from the axis (mm).
    pub reach: f64,
    /// The distance between the two axes' unit vectors, the second's turned to the first's side.
    pub tilt: f64,
    ranges: [Extent1d; 2],
    backwards: bool,
}

impl RevolutionTwin {
    /// The first's `v` at the second's `v`.
    #[must_use]
    pub fn v_on_a(&self, v: f64) -> f64 {
        let [a, b] = self.ranges;
        self.carry(v, b, a)
    }

    /// The second's `v` at the first's `v`.
    #[must_use]
    pub fn v_on_b(&self, v: f64) -> f64 {
        let [a, b] = self.ranges;
        self.carry(v, a, b)
    }

    fn carry(&self, v: f64, from: Extent1d, to: Extent1d) -> f64 {
        if self.backwards {
            to.max() - (v - from.min()) * (to.length() / from.length())
        } else if from == to {
            v
        } else {
            to.min() + (v - from.min()) * (to.length() / from.length())
        }
    }
}

/// Whether `a` and `b` are one surface within `tol` (mm) up to where their seams stand, and
/// the map between their uv (module docs). `None` where that is not proved: the axes or the
/// generators part by more, their nets do not pair point for point on one basis, or the
/// coordinates are too large for their rounding to stay within `tol`.
#[must_use]
pub fn revolution_twin(a: &Revolution, b: &Revolution, tol: f64) -> Option<RevolutionTwin> {
    let (n, axis_b) = (a.axis().as_vec(), b.axis().as_vec());
    let turn = if n.dot(axis_b) < 0.0 { -1.0 } else { 1.0 };
    let nb = axis_b * turn;
    // Axes at an angle no zone could hold: no net is read.
    if n.dot(nb).is_nan() || n.dot(nb) < 0.5 {
        return None;
    }
    let (ca, cb) = (a.generator_nurbs()?, b.generator_nurbs()?);
    if ca.points().len() != cb.points().len() || ca.degree() != cb.degree() {
        return None;
    }
    // The first's farthest control point gives its half plane, its mate the second's.
    let len = ca.points().len();
    let (far, towards) = farthest(a, n, ca.points())?;
    let fa = frame(n, towards)?;
    let net_a = a.generator_in(fa)?;
    [false, true].into_iter().find_map(|backwards| {
        if !one_basis((ca.knots(), a.range()), (cb.knots(), b.range()), backwards) {
            return None;
        }
        let mate = if backwards { len - 1 - far } else { far };
        let fb = frame(nb, radial(b, nb, cb.points().get(mate)?))?;
        let mut net_b = b.generator_in(fb)?;
        if backwards {
            net_b.2.reverse();
        }
        let [[ea, ya, _], [eb, _, _]] = [fa, fb];
        let shift = fmath::atan2(eb.dot(ya).mid(), eb.dot(ea).mid());
        let (gap, reach, tilt) = apart((a, fa, &net_a), (b, fb, &net_b), shift)?;
        (gap <= tol).then_some(RevolutionTwin {
            turn,
            shift,
            gap,
            reach,
            tilt,
            ranges: [a.range(), b.range()],
            backwards,
        })
    })
}

/// The part of the control point `p` of `r`'s generator square to `k`, from `r`'s origin.
fn radial(r: &Revolution, k: Vec3, p: &[f64; 3]) -> Vec3 {
    let w = Point3::from_array(*p) - r.origin();
    w - k * w.dot(k)
}

/// Which of the control `points` of `r`'s generator stands farthest from the axis along `n`,
/// and its radial part.
fn farthest(r: &Revolution, n: Vec3, points: &[[f64; 3]]) -> Option<(usize, Vec3)> {
    points
        .iter()
        .map(|p| radial(r, n, p))
        .enumerate()
        .max_by(|(_, p), (_, q)| p.length_squared().total_cmp(&q.length_squared()))
}

/// How a generator that never turns back along its axis runs ([`climb`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Climb {
    /// 1 where it goes the way of the revolution's own axis as its parameter grows, -1 where it
    /// goes against it.
    pub sense: f64,
    /// The least part of a way along the generator that goes along the axis, in `(0, 1]`: two
    /// of its points `h` apart along the axis are at most `h / least` apart.
    pub least: f64,
    /// The greatest distance of its control points from the revolution's origin (mm).
    pub far: f64,
}

/// How `r`'s generator climbs its axis, `None` where it is not proved to climb all the way: then
/// no two of its points stand at one height, and the revolution meets no other at a height only
/// the other reaches.
///
/// Every leg of the control polygon goes the one way along the axis, by at least `least` of its
/// length. The weights are above 0, so the generator's derivative is a sum of the control points'
/// differences, later less earlier, with factors of 0 or more (each pair of basis functions has
/// a ratio that grows), and those differences are sums of legs: a cone holds the legs, so it
/// holds every chord. Read in enclosures; nothing is sampled.
#[must_use]
pub fn climb(r: &Revolution) -> Option<Climb> {
    let n = r.axis().as_vec();
    let (_, towards) = farthest(r, n, r.generator_nurbs()?.points())?;
    let (_, _, net) = r.generator_in(frame(n, towards)?)?;
    let points: Vec<Vec3<Ivl>> = net.iter().map(place).collect::<Option<_>>()?;
    let up = points.last()?.z.mid() > points.first()?.z.mid();
    let (mut least, mut far) = (1.0_f64, 0.0_f64);
    for p in &points {
        far = far.max(most(p.norm())?);
    }
    for (p, q) in points.iter().zip(points.iter().skip(1)) {
        let leg = if up { *q - *p } else { *p - *q };
        let long = most(leg.norm())?;
        let part = (leg.z / Ivl::from(long)).lo;
        if part.is_nan() || part <= 0.0 {
            return None;
        }
        least = least.min(part);
    }
    let sense = if up { 1.0 } else { -1.0 };
    Some(Climb { sense, least, far })
}

/// The place of a homogeneous control point, enclosed; `None` where its weight is not above 0.
fn place(&[x, y, h, w]: &[Ivl; 4]) -> Option<Vec3<Ivl>> {
    (w.is_finite() && w.is_positive()).then(|| Vec3::new(x / w, y / w, h / w))
}

/// The frame `(e, n x e, n)` of the unit vector along `n`, `e` square to it on the side of
/// `towards`, enclosed.
fn frame(n: Vec3, towards: Vec3) -> Option<[Vec3<Ivl>; 3]> {
    let k = n.map(Ivl::from).unit()?;
    let t = towards.map(Ivl::from);
    let e = (t - k * k.dot(t)).unit()?;
    Some([e, k.cross(e), k])
}

/// The upper end of `x`, `None` where it is not finite.
fn most(x: Ivl) -> Option<f64> {
    x.is_finite().then_some(x.hi)
}

/// Bounds on how far the two surfaces are apart at paired uv, on the generators' distance from
/// their axes and on the distance between the axes' unit vectors, from each one's frame and generator in it, control point for control point
/// (module docs). `None` where a weight is not above 0 or a value is not finite.
fn apart(
    (a, [ea, ya, na], net_a): (&Revolution, [Vec3<Ivl>; 3], &HomogeneousControls),
    (b, [eb, yb, nb], net_b): (&Revolution, [Vec3<Ivl>; 3], &HomogeneousControls),
    shift: f64,
) -> Option<(f64, f64, f64)> {
    let between = a.origin().map(Ivl::from) - b.origin().map(Ivl::from);
    let h0 = -between.dot(na);
    let (mut first, mut ratio) = (None, None::<Ivl>);
    let (mut net, mut span, mut reach_a, mut reach_b) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let mut heights: Option<Ivl> = None;
    let from_axis = |p: Vec3<Ivl>| most((p.x.square() + p.y.square()).sqrt());
    for (ga, gb) in net_a.2.iter().zip(&net_b.2) {
        let (p, q) = (place(ga)?, place(gb)?);
        net = net.max(most((p - Vec3::new(q.x, q.y, q.z + h0)).norm())?);
        span = span.max(most((p - *first.get_or_insert(p)).norm())?);
        reach_a = reach_a.max(from_axis(p)?);
        reach_b = reach_b.max(from_axis(q)?);
        most(q.z)?;
        heights = Some(heights.map_or(q.z, |h| h.hull(q.z)));
        let r = gb[3] / ga[3];
        most(r)?;
        ratio = Some(ratio.map_or(r, |s| s.hull(r)));
    }
    let (heights, ratio) = (heights?, ratio?);
    // the axes' distance, at the ends of the second's heights
    let (base, lean) = (between + na * h0, na - nb);
    let at = |h: f64| most((base + lean * Ivl::from(h)).norm());
    let axes = at(heights.lo)?.max(at(heights.hi)?);
    let (s, c) = Ivl::from(shift).sin_cos();
    let frames =
        ((ea * c + ya * s - eb).norm_squared() + (ya * c - ea * s - yb).norm_squared()).sqrt();
    let one = Ivl::from(1.0);
    let bend = Ivl::from(ratio.hi) / Ivl::from(ratio.lo) - one;
    let gap = Ivl::from(axes)
        + Ivl::from(net)
        + Ivl::from(most(frames)?) * Ivl::from(reach_b)
        + Ivl::from(most(bend)?) * Ivl::from(span);
    Some((most(gap)?, reach_a.max(reach_b), most(lean.norm())?))
}

/// Whether the affine map of the first's range onto the second's (onto it reversed when
/// `backwards`) carries the first's knots onto the second's one for one, exactly: the two
/// curves of one degree then have one basis, multiplicities and all.
fn one_basis((ka, ra): (&[f64], Extent1d), (kb, rb): (&[f64], Extent1d), backwards: bool) -> bool {
    if ka.len() != kb.len() {
        return false;
    }
    if !backwards && ra == rb {
        return ka == kb;
    }
    let (la, lb) = (
        Expansion::difference(ra.max(), ra.min()),
        Expansion::difference(rb.max(), rb.min()),
    );
    // (s - a0) / (a1 - a0) is (t - b0) / (b1 - b0), or (b1 - t) / (b1 - b0) backwards
    let pairs = |s: f64, t: f64| {
        let t = if backwards {
            Expansion::difference(rb.max(), t)
        } else {
            Expansion::difference(t, rb.min())
        };
        Expansion::difference(s, ra.min())
            .mul(&lb)
            .sub(&t.mul(&la))
            .sign()
            == 0
    };
    let last = kb.len();
    ka.iter().enumerate().all(|(i, &s)| {
        let j = if backwards { last - 1 - i } else { i };
        kb.get(j).is_some_and(|&t| pairs(s, t))
    })
}
