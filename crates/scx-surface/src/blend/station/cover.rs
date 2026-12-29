// Written for solidcorex. Apache-2.0.
//! Which spans of its surface a held chamfer's section runs over (row `PF1992`, t2 1245A).
//!
//! The section of a surface by the station's plane is read at a few nodes along its chord. On a
//! surface of many spans (a net, a sweep of a spline) a span between two nodes is one no node says
//! anything of: a rib narrower than the nodes' spacing adds nothing to the length and hides nothing
//! from the chord. [`cover`] follows the section from its foot to its start and gives the places it
//! crosses from one span to the next, so each span it runs over has nodes of its own.
//!
//! It is followed in stretches. A stretch is taken only where a box of parameters is proved to hold
//! it: the section's rates by `tau`, from the surface's first partials enclosed over the box, do not
//! carry it out of the box from the stretch's end. In a direction the rate has one sign in, the
//! section meets each knot line between the stretch's ends once and no other, but for one it is shown
//! to run along and is found to meet nowhere ([`along`]). In one where it has none, no line may be in
//! the box, but for one it is shown to run along, and one the box reaches past so little that the span
//! beyond cannot have left the one before by more than a [`GROWN`] part of itself: a section that
//! touches a line. A stretch that shows neither is halved. What is still not known at [`SHORTEST`] is
//! not known, and the section does not read.
//!
//! Where no crossing of a line is found in a stretch, one of its ends stands for it only where the
//! section is shown to run along the line, or to cross it no farther off than a node may stand
//! ([`runs_along`], [`Graph::crossing`]); else the stretch is halved. Such a section is read on the
//! span above the line. The line's points are both spans' own, so the length is the same from either
//! side, on a crease too.
//!
//! Far from the origin a crossing may be told less nearly than a node may stand ([`Met::Rounded`]). It
//! keeps how far it may be off along the chord ([`Crossed::part`]): the section is read only outside
//! that, where its span is known, and not at all where another crossing or an end may be inside it.
//! Where the section is shown to run along the line all over that part ([`runs_along`]), the crossing
//! is no better located, but the section leaves the line by no more than a node may stand off, so it is
//! read on the side sampled, as if the crossing were there.
//!
//! What is left to the nodes is the quadrature's error on spans they stand in, stated as sampled
//! (`Owed::ChamferAlong`).
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Boundary, ParamAxis};

use super::{ABOVE, Work};
use crate::enclose::nurbs_jet_parts;
use crate::patch::Patch;
use crate::{Definition, Generator, Surface};

/// The shortest stretch the section is followed in, as a part of its chord.
const SHORTEST: f64 = 1.0 / 4096.0;

/// The shortest beside a pole, where the parameters turn the faster the nearer the section comes.
const SHORTEST_BY_POLE: f64 = 1.0 / 65536.0;

/// How many of those the way past a pole itself is, of which no box can say anything: a thousandth of
/// the chord.
const PAST_POLE: f64 = 64.0;

/// The part of its size a span may have grown apart from the one before it as far past their line as a
/// box reaches, and still count as not run over: where they agree up to their `c`th derivative it is
/// the depth, as a part of the span's width, to the power of `c + 1`.
const GROWN: f64 = 1e-6;

/// Two crossings nearer than this along the chord are asked whether they are one place
/// ([`Graph::one_place`]); farther ones have room for the nodes between them.
const CLOSE: f64 = 1e-9;

/// How many times a bracket on a crossing is closed further ([`Graph::crossing`]): every other time
/// halves it, so ten metres come under [`WALKED`].
const CLOSING: usize = 90;

/// How many halvings bring a side of that bracket in from the first place its side of the plane is sure
/// at towards the last it was not: those are eight times as far out as one another.
const CLOSER: usize = 4;

/// The surface read at a node's parameters: its two plane equations there, the inverse of their
/// Jacobian, the point and the first partials.
#[derive(Clone, Copy)]
pub(super) struct Read {
    pub(super) g: [f64; 2],
    pub(super) inv: [f64; 4],
    pub(super) p: Vec3,
    su: Vec3,
    sv: Vec3,
}

/// How far, in millimetres, a node may stand from its two planes: Newton's own ending is far under
/// it, and a start in another part of the net does not come near it.
pub(super) const WALKED: f64 = 1e-9;

/// The section of `s` by the plane through `c` square to `d`, from `from`, as a graph over its chord
/// `e`: the point at `tau` solves `(P - c) . d = 0`, `(P - from) . e = tau |e|^2`.
pub(super) struct Graph<'a> {
    spans: [usize; 2],
    pub(super) s: &'a Surface,
    c: Vec3,
    d: Vec3,
    from: Vec3,
    e: Vec3,
    ee: f64,
}

/// A place on the section: its `tau`, the parameters and what is read there.
pub(super) type Place = (f64, Point2, Read);

impl<'a> Graph<'a> {
    /// Of the section from `from` to the foot at `uv`; `None` where the foot has no point.
    pub(super) fn new(
        s: &'a Surface,
        (c, d): (Vec3, Vec3),
        from: Vec3,
        uv: Point2,
    ) -> Option<Self> {
        // the chord in the section's plane: a foot off it, as one of Newton's starts is, would
        // else ask for nodes the surface has no point at
        let mut spans = [0; 2];
        let foot = if let Surface::Nurbs(n) = s {
            Vec3::from(
                n.jet_near::<1>(uv.to_array(), ABOVE, &mut spans)
                    .ok()?
                    .point(),
            )
        } else {
            s.jet::<1>(uv, ABOVE).get(0, 0)?
        };
        let e = foot - from;
        let e = e - d * (e.dot(d) / d.dot(d));
        let ee = e.dot(e);
        Some(Self {
            spans,
            s,
            c,
            d,
            from,
            e,
            ee,
        })
    }

    /// The parameters of the section's point beside `from`, a point that may stand off the surface:
    /// the one square across `on`, a direction along the section there, sought from `near`. `None`
    /// where Newton does not settle.
    pub(super) fn beside(
        s: &'a Surface,
        (c, d): (Vec3, Vec3),
        (from, on): (Vec3, Vec3),
        near: Point2,
    ) -> Option<Vec3> {
        let (e, ee) = (on, on.dot(on));
        let g = Self {
            spans: [0; 2],
            s,
            c,
            d,
            from,
            e,
            ee,
        };
        g.settled(near, 0.0).map(|(_, _, at)| at.p)
    }

    /// The system at `uv` for the node `tau`, on the piece `side` picks.
    pub(super) fn read(&self, uv: Point2, tau: f64, side: [Approach; 2]) -> Option<Read> {
        let mut hint = self.spans;
        self.read_near(uv, tau, side, &mut hint)
    }

    // perf: inlining lets Newton keep just the residual and inverse
    // between reads. With only the previous parameters kept below,
    // walks on ruled spline walls took 3-5% less time.
    #[expect(clippy::inline_always, reason = "measured inner Newton loop above")]
    #[inline(always)]
    fn read_near(
        &self,
        uv: Point2,
        tau: f64,
        side: [Approach; 2],
        hint: &mut [usize; 2],
    ) -> Option<Read> {
        // Newton usually stays in the same knot rectangle. Keep its
        // indices local to this section; the basis still checks both
        // sides, including crossings and periodic wraparound.
        let j = if let Surface::Nurbs(n) = self.s {
            let j = n.jet_near::<1>(uv.to_array(), side, hint).ok()?;
            j.map(Vec3::from)
        } else {
            self.s.jet::<1>(uv, side)
        };
        let (p, su, sv) = (j.get(0, 0)?, j.get(1, 0)?, j.get(0, 1)?);
        let Self {
            c, d, from, e, ee, ..
        } = *self;
        let g = [(p - c).dot(d), (p - from).dot(e) - tau * ee];
        let (a, b, cc, dd) = (su.dot(d), sv.dot(d), su.dot(e), sv.dot(e));
        let det = a * dd - b * cc;
        (det != 0.0 && det.is_finite()).then_some(Read {
            g,
            inv: [dd / det, -b / det, -cc / det, a / det],
            p,
            su,
            sv,
        })
    }

    /// `dP/dtau` where `at` was read.
    pub(super) fn along(&self, at: &Read) -> Vec3 {
        at.su * (at.inv[1] * self.ee) + at.sv * (at.inv[3] * self.ee)
    }

    /// Newton from `x` onto the node's point, and the system there; `None` where it does not settle.
    /// A step small beside the parameters ends it only on the section: where one parameter is large
    /// (a height on a cylinder whose frame stands far along its axis) it says nothing of the other.
    pub(super) fn settled(&self, mut x: Point2, node: f64) -> Option<Place> {
        let mut hint = self.spans;
        // Keep only the point. In the exceptional case of an even
        // two-cycle we can recover its exact read with the same side.
        let mut prior = None;
        let bits = |p: Point2| [p.x.to_bits(), p.y.to_bits()];
        for step in 1..=8 {
            let at = self.read_near(x, node, ABOVE, &mut hint)?;
            let Read { g, inv, .. } = at;
            let previous = x;
            let du = inv[0] * g[0] + inv[1] * g[1];
            let dv = inv[2] * g[0] + inv[3] * g[1];
            x = Point2::new(x.x - du, x.y - dv);
            // perf: a rounded fixed point already has its exact jet.
            // Repeating the same correction cannot change the residual.
            if x.x.to_bits() == previous.x.to_bits() && x.y.to_bits() == previous.y.to_bits() {
                return self.landed(x, node, at);
            }
            if du.abs() + dv.abs() <= f64::EPSILON * (1.0 + x.x.abs() + x.y.abs())
                && let Some(at) = self.landed(x, node, self.read_near(x, node, ABOVE, &mut hint)?)
            {
                return Some(at);
            }
            // Both transitions of an exact two-cycle have now been
            // tested, including their stopping conditions. Newton would
            // alternate to step eight. Return its very same last read.
            if let Some(old) = prior
                && bits(old) == bits(x)
            {
                return if step % 2 == 0 {
                    self.landed(x, node, self.read_near(x, node, ABOVE, &mut hint)?)
                } else {
                    self.landed(previous, node, at)
                };
            }
            prior = Some(previous);
        }
        self.landed(x, node, self.read_near(x, node, ABOVE, &mut hint)?)
    }

    /// The place `at`, read at `x`, where its point is the node's.
    fn landed(&self, x: Point2, node: f64, at: Read) -> Option<Place> {
        let off = (at.g[0].abs() / self.d.length()).max(at.g[1].abs() / self.ee.sqrt());
        (off <= WALKED + 64.0 * f64::EPSILON * at.p.length()).then_some((node, x, at))
    }

    /// One solution branch throughout the chord. When the edge itself
    /// is fitted, its miss can exceed the distance to the first node.
    /// Enclose the fixed-point map x - B F(x,tau) for *all* tau in [0,1],
    /// preconditioning with the inverse at the start. Strict inclusion
    /// and contraction on the same closed box give existence, uniqueness
    /// and continuous dependence on tau. A periodic jump is not smooth.
    pub(super) fn one_branch(
        &self,
        start: &Place,
        near: Point2,
        foot: Point2,
        work: &mut Work<'_>,
    ) -> Option<()> {
        let (_, a, read) = *start;
        let width = (a.x - foot.x).abs().max((a.y - foot.y).abs());
        if !(width.is_finite() && width > 0.) {
            return None;
        }
        let ends = |p: f64, q: f64| {
            let room = (p - q).abs() * 0.5 + width * 0.125;
            Ivl::new(p.min(q) - room, p.max(q) + room)
        };
        let (u, v) = (ends(a.x, foot.x), ends(a.y, foot.y));
        if !((u.lo..u.hi).contains(&near.x) && (v.lo..v.hi).contains(&near.y)) {
            return None;
        }
        let over = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?;
        work.charge(1)?;
        // A continuous net has the same mean-value bound across
        // internal knot lines (piecewise derivatives). Never use a
        // periodic net here: its two ends can have a recorded gap.
        match self.s {
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => {}
            Surface::Nurbs(n) => {
                for axis in [ParamAxis::U, ParamAxis::V] {
                    let k = n.knot_vector(axis);
                    work.charge(k.knots().len() as u64)?;
                    if n.period(axis).is_some() || k.check_continuous().is_err() {
                        return None;
                    }
                }
            }
            _ => return None,
        }
        let j = self.s.jet1_over(over)?;
        let p = Patch::at(self.s, a)?
            .jet1(Ivl::from(a.x), Ivl::from(a.y))?
            .p;
        let [c, d, from, e] = [self.c, self.d, self.from, self.e].map(|w| w.map(Ivl::from));
        let f = (p - c).dot(d);
        let g = (p - from).dot(e) - Ivl::new(0., self.ee);
        let [xx, xy, yx, yy] = read.inv.map(Ivl::from);
        let [x, y] = [a.x, a.y].map(Ivl::from);
        let row = |b: Ivl, h: Ivl, diag: [f64; 2], z: Ivl, range: Ivl| {
            let r = Ivl::from(diag[0]) - (b * j.su.dot(d) + h * j.su.dot(e));
            let s = Ivl::from(diag[1]) - (b * j.sv.dot(d) + h * j.sv.dot(e));
            let image = z - (b * f + h * g) + r * (u - x) + s * (v - y);
            r.mag() + s.mag() < 1. && range.lo < image.lo && image.hi < range.hi
        };
        (row(xx, xy, [1., 0.], x, u) && row(yx, yy, [0., 1.], y, v)).then_some(())
    }

    /// The parameters the tangent at `now` runs to at the node `to`.
    pub(super) fn ahead(&self, (tau, x, at): &Place, to: f64) -> Point2 {
        let step = to - tau;
        Point2::new(
            x.x + at.inv[1] * step * self.ee,
            x.y + at.inv[3] * step * self.ee,
        )
    }

    /// The node `to` from the place `now`: Newton from the tangent's end, or from the surface's point
    /// nearest where a step in space comes to. Where the section passes beside a pole of a net the
    /// parameters of two nodes on either side are far apart, and only the second finds it.
    pub(super) fn node(&self, now: &Place, to: f64, work: &mut Work<'_>) -> Option<Place> {
        if let Some(found) = self.settled(self.ahead(now, to), to) {
            return Some(found);
        }
        let (tau, _, at) = now;
        let near = Point3::ORIGIN + at.p + self.along(at) * (to - tau);
        let start = work.foot(self.s, near)?;
        self.settled(start, to)
    }

    /// The section's rates in the parameters over the box `[u, v]`, the partials read as `by` says:
    /// `None` where they are not enclosed there or the section may turn square to its chord.
    fn rates(
        &self,
        cut: &Cut,
        [u, v]: [Ivl; 2],
        by: Slopes,
        work: &mut Work<'_>,
    ) -> Option<[Ivl; 2]> {
        let over = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?;
        let [d, e] = [self.d, self.e].map(|w| w.map(Ivl::from));
        let slopes = match by {
            Slopes::Boxed => (cut.partials(self.s, over, work)?.into_iter())
                .map(|(su, sv)| [su.dot(d), sv.dot(d), su.dot(e), sv.dot(e)])
                .collect(),
            Slopes::Centred => cut.centred(self.s, over, [d, e], work)?,
        };
        self.rates_on(slopes)
    }

    /// Enclose the speed on each piece before taking their hull.
    fn rates_on(&self, slopes: impl IntoIterator<Item = [Ivl; 4]>) -> Option<[Ivl; 2]> {
        let ee = Ivl::from(self.ee);
        let (mut out, mut sign): (Option<[Ivl; 2]>, Option<bool>) = (None, None);
        // span by span, and their hull last: the speeds of a thin span and of the wide one beside it
        // have no quotient worth reading once they are one interval (t2 1246W)
        for [a, b, cc, dd] in slopes {
            let det = a * dd - b * cc;
            // one way round on every span: where two of them fold, no graph goes on past their line
            let up = det.lo > 0.0;
            if !(up || det.hi < 0.0) || sign.is_some_and(|s| s != up) {
                return None;
            }
            sign = Some(up);
            let [ru, rv] = [-(b / det * ee), a / det * ee];
            if !(ru.is_finite() && rv.is_finite()) {
                return None;
            }
            out = Some(out.map_or([ru, rv], |[u, v]| [u.hull(ru), v.hull(rv)]));
        }
        out
    }

    /// How far the place `at` misses the section's two equations at its `tau`, by the surface's point
    /// enclosed there, so with what the places' own arithmetic rounds away far out.
    fn missed(&self, cut: &Cut, (tau, x, _): &Place, work: &mut Work<'_>) -> Option<[Ivl; 2]> {
        work.charge(1)?;
        let s = cut.net.as_ref().unwrap_or(self.s);
        let p = Patch::at(s, *x)?.jet1(Ivl::from(x.x), Ivl::from(x.y))?.p;
        let [c, d, from, e] = [self.c, self.d, self.from, self.e].map(|w| w.map(Ivl::from));
        let gone = Ivl::from(*tau) * Ivl::from(self.ee);
        Some([(p - c).dot(d), (p - from).dot(e) - gone])
    }

    /// Whether a pole of the surface is within `reach` of `p`.
    fn beside_pole(&self, x: Point2, p: Vec3, reach: f64) -> bool {
        let near = |q: Vec3| (q - p).length() <= reach;
        let lines = self.s.pole_lines();
        if lines
            .iter()
            .flatten()
            .any(|q| near(q.point - Point3::ORIGIN))
        {
            return true;
        }
        let Surface::Nurbs(n) = self.s else {
            return false;
        };
        let (lo, hi) = (n.domain().min(), n.domain().max());
        Boundary::ALL.into_iter().any(|side| {
            let at = match side {
                Boundary::UMin => Point2::new(lo.x, x.y),
                Boundary::UMax => Point2::new(hi.x, x.y),
                Boundary::VMin => Point2::new(x.x, lo.y),
                Boundary::VMax => Point2::new(x.x, hi.y),
            };
            self.s.jet::<0>(at, ABOVE).get(0, 0).is_some_and(near) && self.s.collapsed_side(side)
        })
    }

    /// What a `tau` read off a point of the section is known to, by the rounding of the points alone,
    /// with room for the nodes of a stretch to be told apart.
    fn told(&self) -> f64 {
        let size = self.from.length().max((self.from + self.e).length());
        64.0 * f64::EPSILON * (1.0 + size.max(self.c.length()) / self.ee.sqrt())
    }

    /// Whether the section from the place `a` to `b`, `gap` of its chord on, is no longer than
    /// [`WALKED`], how far each node may stand off its planes: two lines crossed at their common
    /// point, or a piece too short to add anything (t2 1257M point 1). Proved over a box of
    /// parameters the section's rates do not carry it out of; `false` where they are not enclosed.
    fn one_place(&self, cut: &Cut, [a, b]: [Point2; 2], gap: f64, work: &mut Work<'_>) -> bool {
        if a == b {
            return true;
        }
        let Some(at) = self.read(a, 0.0, ABOVE) else {
            return false;
        };
        let gap = gap + self.told();
        let ends = [
            (a.x, b.x, at.inv[1] * self.ee),
            (a.y, b.y, at.inv[3] * self.ee),
        ];
        let held = ends.map(|(p, q, rate)| {
            let room =
                (p - q).abs() + 4.0 * (rate * gap).abs() + 1e3 * f64::EPSILON * (1.0 + p.abs());
            Ivl::new(p.min(q) - room, p.max(q) + room)
        });
        let Some(rates) = self.rates(cut, held, Slopes::Boxed, work) else {
            return false;
        };
        let runs = rates.map(|r| r.mag() * gap);
        let inside = (ends.iter().zip(&held).zip(runs))
            .all(|(((p, _, _), h), run)| h.lo < p - run && p + run < h.hi);
        let over = Extent2d::from_bounds(held[0].lo, held[1].lo, held[0].hi, held[1].hi);
        let Some(parts) = over.and_then(|over| cut.partials(self.s, over, work)) else {
            return false;
        };
        let speed = |v: Vec3<Ivl>| v.dot(v).hi.max(0.0).sqrt();
        inside
            && (parts.into_iter())
                .all(|(su, sv)| speed(su) * runs[0] + speed(sv) * runs[1] <= WALKED)
    }

    /// Which side of the plane the point at `uv` is on: `Some(true)` where it is surely below,
    /// `Some(false)` where surely above, `None` where its enclosure holds the plane or there is none. It
    /// is enclosed on the net its points are exactly, where `cut` has one. A world coordinate far from
    /// the origin is known no better than its own rounding, so a distance of exactly zero says nothing
    /// (t2 1285W), and no allowance by the point's size bounds what cancels on the way to it (t2 1288E).
    fn below(&self, cut: &Cut, uv: Point2) -> Option<bool> {
        let patch = Patch::at(cut.net.as_ref().unwrap_or(self.s), uv)?;
        let p = patch.jet1(Ivl::from(uv.x), Ivl::from(uv.y))?.p;
        let far = (p - self.c.map(Ivl::from)).dot(self.d.map(Ivl::from));
        if far.hi < 0.0 {
            Some(true)
        } else if far.lo > 0.0 {
            Some(false)
        } else {
            None
        }
    }

    /// The longest bracket on a crossing over `over` that is still used where it is longer than
    /// [`WALKED`] ([`Met::Rounded`]): 64 roundings at each of its ends, a threshold chosen, of the most
    /// that the coordinates of one of the net's points there add up to along the plane's normal, each
    /// taken without its sign. That is 3e-8 mm for a point 2^20 up the normal, 3e-5 mm at 2^30. It does
    /// not say the points are uncertain by that, nor that no shorter bracket is to be had; the bracket
    /// is proved without it and keeps its length. Past an open end of the net the points are its end
    /// span's, which goes on there: a scale alone, as the surface is no mean of them there. `None` for a
    /// surface read on no net.
    // perf: visits the box's hulls once for a crossing not located to `WALKED`, which few are
    fn coarse(&self, cut: &Cut, over: Extent2d) -> Option<f64> {
        let Surface::Nurbs(n) = cut.net.as_ref().unwrap_or(self.s) else {
            return None;
        };
        // past the net's end its end spans go on, by their own points
        let on = |axis: ParamAxis, lo: f64, hi: f64| {
            let (a, b) = n.knot_vector(axis).ends();
            if n.period(axis).is_some() {
                (lo, hi)
            } else {
                (lo.clamp(a, b), hi.clamp(a, b))
            }
        };
        let (u0, u1) = on(ParamAxis::U, over.x_min(), over.x_max());
        let (v0, v1) = on(ParamAxis::V, over.y_min(), over.y_max());
        let over = Extent2d::from_bounds(u0, v0, u1, v1)?;
        let d = self.d.to_array();
        let mut most = 0.0_f64;
        n.visit_hulls_over(&over, |h| {
            for q in h.points() {
                let high: f64 = q.iter().zip(d).map(|(x, d)| x.mag() * d.abs()).sum();
                most = most.max(high);
            }
            Some(())
        })?;
        Some(128.0 * f64::EPSILON * most / self.d.length())
    }

    /// Where the section crosses the line `k` of `axis` between the places `a` and `b`. `held` is the
    /// box proved to hold the section. In it the plane's distance goes one way along the line, so the
    /// line meets the plane there once at most. The meeting is kept in a bracket of the line that only
    /// a sure side of the plane shrinks ([`Graph::below`]); Newton's steps say where to ask, not where
    /// it is. [`Met::At`] where the bracket is no longer in space than [`WALKED`], by the partial along
    /// the line enclosed over the box, [`Met::Rounded`] where it is no longer than [`Graph::coarse`]
    /// allows, else [`Met::Near`]. `None` where the plane does not meet the line in the box.
    pub(super) fn crossing(
        &self,
        cut: &Cut,
        (axis, k): (usize, f64),
        [a, b]: [&Place; 2],
        held: [Ivl; 2],
        work: &mut Work<'_>,
    ) -> Option<Met> {
        let pair = |p: Point2| if axis == 0 { [p.x, p.y] } else { [p.y, p.x] };
        let on = |w: f64| {
            if axis == 0 {
                Point2::new(k, w)
            } else {
                Point2::new(w, k)
            }
        };
        let within = if axis == 0 { held[1] } else { held[0] };
        let line = Ivl::new(k.next_down(), k.next_up());
        let [u, v] = if axis == 0 {
            [line, within]
        } else {
            [within, line]
        };
        let over = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?;
        let (mut speed, mut climb): (f64, Option<Ivl>) = (0.0, None);
        for (su, sv) in cut.partials(self.s, over, work)? {
            let s = if axis == 0 { sv } else { su };
            speed = speed.max(s.dot(s).hi.max(0.0).sqrt());
            let c = s.dot(self.d.map(Ivl::from));
            climb = Some(climb.map_or(c, |all| all.hull(c)));
        }
        if !(speed > 0.0 && speed.is_finite()) {
            return None;
        }
        // whether the meeting is past `w`: not known where the line may go either way
        let rises = climb.and_then(|c| match (c.lo >= 0.0, c.hi <= 0.0) {
            (true, false) => Some(true),
            (false, true) => Some(false),
            _ => None,
        });
        let past = |w: f64| Some(self.below(cut, on(w))? == rises?);
        if past(within.lo) == Some(false) || past(within.hi) == Some(true) {
            return None;
        }
        let newton = |mut w: f64| {
            for _ in 0..16 {
                let j = self.s.jet::<1>(on(w), ABOVE);
                let by = if axis == 0 {
                    j.get(0, 1)?
                } else {
                    j.get(1, 0)?
                };
                let step = (j.get(0, 0)? - self.c).dot(self.d) / by.dot(self.d);
                w -= step;
                if !w.is_finite() {
                    return None;
                }
                if step.abs() <= 4.0 * f64::EPSILON * (1.0 + w.abs()) {
                    break;
                }
            }
            Some(w)
        };
        let ([ka, wa], [kb, wb]) = (pair(a.1), pair(b.1));
        let mut w = wa + (wb - wa) * ((k - ka) / (kb - ka));
        let (mut lo, mut hi) = (within.lo, within.hi);
        // perf: the enclosed points and partials make reading a bent sheet's section 1.1 to 2 times as
        // long as Newton alone did (row PF8352)
        for n in 0..CLOSING {
            let was = hi - lo;
            let inside = |w: &f64| lo < *w && *w < hi;
            // every other time the middle, which halves the bracket wherever Newton goes
            let to = if n % 2 == 0 { newton(w) } else { None };
            w = to.filter(inside).unwrap_or(0.5 * (lo + hi));
            if rises.is_none() || was * speed <= 0.5 * WALKED {
                break;
            }
            // outwards from there until each side is sure
            let mut off = (0.2 * WALKED / speed).max(2.0 * f64::EPSILON * w.abs());
            let (at, mut sure, mut told) = (w, [false; 2], true);
            while sure != [true; 2] {
                for (up, sure) in sure.iter_mut().enumerate() {
                    let x = if up == 1 { at + off } else { at - off };
                    if *sure {
                        continue;
                    }
                    if !(lo < x && x < hi) {
                        // what is past the bracket is known; the other way it says nothing yet
                        *sure = if up == 1 { x >= hi } else { x <= lo };
                        continue;
                    }
                    match past(x) {
                        Some(true) => (lo, *sure) = (x, up == 0),
                        Some(false) => (hi, *sure) = (x, up == 1),
                        None => told = false,
                    }
                }
                off *= 8.0;
            }
            // each step out was eight times the last: a side is sure somewhere between two of them
            // perf: up to eight more points, only where the first two did not tell
            if !told {
                let (mut near, mut above) = (lo, hi);
                for up in [false, true] {
                    let mut unsure = at;
                    for _ in 0..CLOSER {
                        let x = 0.5 * (unsure + if up { above } else { near });
                        if !(near < x && x < above) {
                            break;
                        }
                        match past(x) {
                            Some(true) => near = x,
                            Some(false) => above = x,
                            None => unsure = x,
                        }
                    }
                }
                // only where that places the crossing: one known no better than its points' rounding
                // is sought again in a shorter stretch while its bracket is wide ([`Met::Near`])
                if (above - near) * speed <= WALKED {
                    (lo, hi) = (near, above);
                }
            }
            w = w.clamp(lo, hi);
            // points no closer together than their rounding: no more to be had
            if !told && hi - lo > 0.5 * was {
                break;
            }
        }
        let way = Ivl::from(speed) * (Ivl::from(hi) - Ivl::from(lo));
        let p = self.s.jet::<0>(on(w), ABOVE).get(0, 0)?;
        let tau = (p - self.from).dot(self.e) / self.ee;
        let (near, tight) = (tau.clamp(b.0, a.0), way.hi <= WALKED);
        // far from the origin the bracket may not close to that (PF8352 with PF9050)
        let rounded = !tight && self.coarse(cut, over).is_some_and(|by| way.hi <= by);
        let told = self.told();
        let far = (tau - near).abs() + way.hi / self.ee.sqrt() + told;
        if (tau - near).abs() <= told {
            return Some(if tight {
                Met::At(near, on(w))
            } else if rounded {
                Met::Rounded(near, on(w), far)
            } else {
                Met::Near(near, on(w), way.hi / self.ee.sqrt() + told)
            });
        }
        let end = if tau > a.0 { a } else { b };
        Some(if tight && (end.2.p - p).length() <= WALKED {
            Met::At(end.0, end.1)
        } else if rounded && (end.2.p - p).length() <= WALKED {
            Met::Rounded(end.0, end.1, far)
        } else {
            Met::Near(end.0, end.1, far)
        })
    }
}

/// Where a section meets a line of its surface's spans ([`Graph::crossing`]): its `tau` and parameters.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Met {
    /// There, to [`WALKED`] along the line, or at the stretch's end no farther from it than that.
    At(f64, Point2),
    /// No farther along the chord from there than the last, as a part of it: the proved bracket is
    /// longer than [`WALKED`], but no longer than [`Graph::coarse`] allows.
    Rounded(f64, Point2, f64),
    /// Somewhere no farther along the chord from there than the last, as a part of it: the points are
    /// not known well enough to say where, as where the section is at a small angle to the line.
    Near(f64, Point2, f64),
}

/// The lines a surface's spans meet along, and which of its partials are enclosed how.
pub(super) struct Cut {
    /// By axis, in increasing order, the domain's ends among them where it has any, each with how
    /// deep a box may reach past it, as a part of the span beyond ([`GROWN`]).
    lines: [Vec<(f64, f64)>; 2],
    /// By axis, how far apart the copies of a closed net's lines are.
    period: [Option<f64>; 2],
    /// The net the surface's points are exactly, where that is not the surface as given.
    net: Option<Surface>,
    last: Option<SpanBox>,
}

/// First partials on a box of one non-periodic polynomial piece of this support.
/// Only the partials are reusable. Every new chord has its own Jacobian.
struct SpanBox {
    domain: [Ivl; 2],
    su: Vec3<Ivl>,
    sv: Vec3<Ivl>,
}

impl SpanBox {
    fn over(g: &Graph<'_>, at: Point2, domain: [Ivl; 2]) -> Option<Self> {
        let [u, v] = domain;
        let j = Patch::at(g.s, at)?.jet1(u, v)?;
        Some(Self {
            domain,
            su: j.su,
            sv: j.sv,
        })
    }

    fn contains(&self, a: Point2, b: Point2) -> bool {
        let [u, v] = self.domain;
        let inside = |t: Ivl, x: f64| t.lo < x && x < t.hi;
        inside(u, a.x) && inside(u, b.x) && inside(v, a.y) && inside(v, b.y)
    }

    fn rates(&self, g: &Graph<'_>) -> Option<[Ivl; 2]> {
        let [d, e] = [g.d, g.e].map(|w| w.map(Ivl::from));
        let (u, v) = (self.su, self.sv);
        g.rates_on([[u.dot(d), v.dot(d), u.dot(e), v.dot(e)]])
    }
}

impl Cut {
    /// The open knot rectangle containing both ends on a non-repeating net.
    /// A point on a line or an extension past the end needs the usual line tests.
    fn rectangle(&self, a: Point2, b: Point2) -> Option<[Ivl; 2]> {
        if self.period != [None; 2] {
            return None;
        }
        let span = |lines: &[(f64, f64)], p: f64, q: f64| {
            let at = lines.partition_point(|(k, _)| *k < p);
            let lo = lines.get(at.checked_sub(1)?)?.0;
            let hi = lines.get(at)?.0;
            (lo < p && p < hi && lo < q && q < hi).then_some(Ivl::new(lo, hi))
        };
        let [u, v] = &self.lines;
        Some([span(u, a.x, b.x)?, span(v, a.y, b.y)?])
    }

    /// The end pieces continue beyond a non-periodic domain. Only
    /// interior knots split them. Keep even a touch of one such knot
    /// on the ordinary path, which selects the incident pieces.
    fn single_piece(&self, domain: [Ivl; 2]) -> bool {
        self.period == [None; 2]
            && self.lines.iter().zip(domain).all(|(keys, t)| {
                let [_, interior @ .., _] = keys.as_slice() else {
                    return false;
                };
                let index = interior.partition_point(|(k, _)| *k < t.lo);
                t.is_finite() && t.lo <= t.hi && interior.get(index).is_none_or(|(k, _)| t.hi < *k)
            })
    }

    /// Of `s`; `None` where it is one span.
    pub(super) fn of(s: &Surface) -> Option<Self> {
        let lines = |kv: &KnotVector| {
            let d = kv.domain();
            let runs = kv.knots().chunk_by(|a, b| a == b);
            let runs = runs.filter_map(|run| Some((*run.first()?, run.len())));
            runs.filter(|(k, _)| (d.min()..=d.max()).contains(k))
                .map(|(k, times)| {
                    let depth = match kv.degree().saturating_sub(times) {
                        0 => GROWN,
                        1 => GROWN.sqrt(),
                        _ => scx_num::fmath::cbrt(GROWN),
                    };
                    (k, depth)
                })
                .collect::<Vec<_>>()
        };
        let both = |n: &scx_nurbs_surface::NurbsSurface<3>| {
            [ParamAxis::U, ParamAxis::V].map(|a| lines(n.knot_vector(a)))
        };
        let along = |g: &Generator| match g {
            Generator::Nurbs(n) | Generator::Meridian { source: n, .. } => lines(n.knot_vector()),
            Generator::Line { .. } | Generator::Conic { .. } => Vec::new(),
        };
        let (mut period, mut net) = ([None; 2], None);
        let lines = match s {
            Surface::Nurbs(n) => {
                period = [ParamAxis::U, ParamAxis::V].map(|a| n.period(a));
                if period == [None; 2]
                    && [ParamAxis::U, ParamAxis::V].into_iter().all(|axis| {
                        let k = n.knot_vector(axis);
                        k.point_count() == k.degree() + 1
                    })
                {
                    return None;
                }
                both(n)
            }
            Surface::Procedural(p) => match p.definition() {
                Definition::Revolution(r) => [Vec::new(), along(&r.generator())],
                Definition::Extrusion(e) => [along(&e.generator()), Vec::new()],
                Definition::DraftWall(w) => {
                    // a wall that closes repeats, as a closed net does (row PF8949); a conic's
                    // own turn has no lines
                    if w.closes() {
                        period = [p.domain().u.period(), None];
                    }
                    [along(&w.generator()), Vec::new()]
                }
                Definition::Blend(b) => {
                    net = Some(Surface::Nurbs(b.shared_net().clone()));
                    both(b.net())
                }
                // their fits are cut at every line of what they are fits of
                Definition::Sweep(_) | Definition::InVolume(_) | Definition::Offset(_) => {
                    both(p.net())
                }
            },
            _ => return None,
        };
        let inside = lines.iter().any(|l| l.len() > 2) || period.iter().any(Option::is_some);
        inside.then_some(Self {
            lines,
            period,
            net,
            last: None,
        })
    }

    /// The lines of `axis` strictly between `lo` and `hi`, increasing, each with the widths of the
    /// depths a box may reach below and above it. No span is past a domain's end: its end pieces run on.
    /// `None` where they are not all told: on more than [`MOST_COPIES`] copies of a closed net, or past
    /// [`FARTHEST_COPY`].
    fn between(&self, axis: usize, lo: f64, hi: f64) -> Option<Vec<(f64, [f64; 2])>> {
        let mut out = Vec::new();
        let (Some(own), Some(period)) = (self.lines.get(axis), self.period.get(axis)) else {
            return Some(out);
        };
        let (Some((first, _)), Some((last, _))) = (own.first(), own.last()) else {
            return Some(out);
        };
        let copies = match period {
            None => vec![0.0],
            Some(p) => {
                let (from, to) = (((lo - last) / p).floor(), ((hi - first) / p).ceil());
                // (written to accept: a NaN fails)
                let told = from >= -FARTHEST_COPY && to <= FARTHEST_COPY && to - from < MOST_COPIES;
                if !told {
                    return None;
                }
                // whole numbers within `FARTHEST_COPY`
                (from as i32..=to as i32)
                    .map(|k| f64::from(k) * p)
                    .collect()
            }
        };
        for by in copies {
            for (i, line) in own.iter().enumerate() {
                let (k, depth) = *line;
                let width = |a: Option<&(f64, f64)>, b: Option<&(f64, f64)>| match (a, b) {
                    (Some((a, _)), Some((b, _))) => Some(b - a),
                    _ => None,
                };
                let below = width(i.checked_sub(1).and_then(|j| own.get(j)), Some(line));
                let above = width(Some(line), own.get(i + 1));
                let (below, above) = match (below, above, period) {
                    (Some(b), Some(a), _) => (b, a),
                    // the cut of a closed net: its first line, its last the next copy's
                    (None, Some(a), Some(_)) => {
                        let n = own.len();
                        (
                            last - own.get(n.saturating_sub(2)).map_or(*last, |(k, _)| *k),
                            a,
                        )
                    }
                    _ => continue,
                };
                let k = k + by;
                if lo < k && k < hi {
                    out.push((k, [below * depth, above * depth]));
                }
            }
        }
        Some(out)
    }

    /// The box `over` cut at the lines of `s`, and at the arcs a turn or a conic generator is read by,
    /// each of which has a formula of its own ([`crate::Procedural::near_arcs`]).
    fn parts(&self, s: &Surface, over: Extent2d) -> Option<Vec<(Ivl, Ivl)>> {
        let mut parts = Vec::new();
        if let Surface::Nurbs(n) = self.net.as_ref().unwrap_or(s) {
            nurbs_jet_parts(n, over, &mut parts)?;
            return Some(parts);
        }
        let arcs = match s {
            Surface::Procedural(p) => p.near_arcs(),
            _ => [None; 2],
        };
        let (lo, hi) = (over.min(), over.max());
        let cuts = |axis: usize, lo: f64, hi: f64| {
            let mut at = vec![lo];
            at.extend(self.between(axis, lo, hi)?.iter().map(|(k, _)| *k));
            if let Some(Some(arcs)) = arcs.get(axis) {
                at.extend(arcs.breaks(lo, hi)?);
                at.sort_by(f64::total_cmp);
                at.dedup();
            }
            at.push(hi);
            Some(at)
        };
        let (us, vs) = (cuts(0, lo.x, hi.x)?, cuts(1, lo.y, hi.y)?);
        for u in us.windows(2) {
            for v in vs.windows(2) {
                if let (&[u0, u1], &[v0, v1]) = (u, v) {
                    parts.push((Ivl::new(u0, u1), Ivl::new(v0, v1)));
                }
            }
        }
        Some(parts)
    }

    /// The place a part is picked by, the span and the arc above it: its middle, but its low end where
    /// that rounds onto the high one, whose span and arc are the next part's.
    fn inside(u: Ivl, v: Ivl) -> Point2 {
        let [u, v] = [u, v].map(|x| if x.mid() < x.hi { x.mid() } else { x.lo });
        Point2::new(u, v)
    }

    /// The first partials of `s` over the box `over`, on each span it meets.
    fn partials(
        &self,
        s: &Surface,
        over: Extent2d,
        work: &mut Work<'_>,
    ) -> Option<Vec<(Vec3<Ivl>, Vec3<Ivl>)>> {
        if let Surface::Procedural(p) = s
            && let Definition::Offset(o) = p.definition()
        {
            work.charge(1)?;
            return Some(vec![o.slopes_over(over)?]);
        }
        let parts = self.parts(s, over)?;
        let s = self.net.as_ref().unwrap_or(s);
        work.charge(parts.len() as u64)?;
        (parts.into_iter())
            .map(|(u, v)| {
                let j = Patch::at(s, Self::inside(u, v))?.jet1(u, v)?;
                Some((j.su, j.sv))
            })
            .collect()
    }

    /// `[S_u . d, S_v . d, S_u . e, S_v . e]` over the box `over` on each span it meets, by the mean
    /// value from the span's middle. A section that runs beside a line of its surface has `S_v . d`
    /// near zero all along (`v` along the line), which the partials enclosed first do not show.
    fn centred(
        &self,
        s: &Surface,
        over: Extent2d,
        [d, e]: [Vec3<Ivl>; 2],
        work: &mut Work<'_>,
    ) -> Option<Vec<[Ivl; 4]>> {
        if let Surface::Procedural(p) = s
            && let Definition::Offset(_) = p.definition()
        {
            return None;
        }
        let parts = self.parts(s, over)?;
        let s = self.net.as_ref().unwrap_or(s);
        // the parts and the middles' own reads
        work.charge(2 * parts.len() as u64)?;
        (parts.into_iter())
            .map(|(u, v)| {
                let at = Self::inside(u, v);
                let patch = Patch::at(s, at)?;
                let mid = patch.jet1(Ivl::from(at.x), Ivl::from(at.y))?;
                let j = patch.jet(u, v)?;
                let [du, dv] = [u - Ivl::from(at.x), v - Ivl::from(at.y)];
                let of = |x: Vec3<Ivl>, by_u: Vec3<Ivl>, by_v: Vec3<Ivl>, w: Vec3<Ivl>| {
                    x.dot(w) + by_u.dot(w) * du + by_v.dot(w) * dv
                };
                Some([
                    of(mid.su, j.suu, j.suv, d),
                    of(mid.sv, j.suv, j.svv, d),
                    of(mid.su, j.suu, j.suv, e),
                    of(mid.sv, j.suv, j.svv, e),
                ])
            })
            .collect()
    }

    /// `S_u . d` of a surface of revolution on each of those, in their order, by what the turn does to
    /// `d` ([`crate::Revolution::turn_along`]): read coordinate by coordinate, the partial of a turned
    /// one has a part along its own axis as wide as the box. `None` for any other.
    fn turns(&self, s: &Surface, over: Extent2d, d: Vec3) -> Option<Vec<Ivl>> {
        let Surface::Procedural(p) = s else {
            return None;
        };
        let Definition::Revolution(r) = p.definition() else {
            return None;
        };
        let parts = self.parts(s, over)?;
        let read = |&(u, v): &(Ivl, Ivl)| r.turn_along((u, v), Self::inside(u, v), d);
        Some(parts.iter().map(read).collect())
    }
}

/// The most copies of a closed net whose lines are looked at at once: the box of a stretch is no wider
/// than a few turns.
const MOST_COPIES: f64 = 8.0;

/// The farthest copy of a closed net whose lines are told apart from its neighbours': a shift by so
/// many turns is exact to about 1e-10 of the period.
const FARTHEST_COPY: f64 = 1_048_576.0;

/// Whether the section runs along the line `k` of `axis` from the place `a` over the `step` of its
/// chord behind it: it leaves the line in space by no more than [`WALKED`], how far a node may stand
/// off its planes. `held` is the box the stretch is proved in; `false` where a bound is not to be had.
///
/// How near the line lies to the section's plane does not say so, nor how near the places are to it in
/// the parameter: a whole span may be that narrow, and the surface may climb almost along the plane
/// there (t2 1290G, 1292R). There are two bounds ([`Reach`]), and what the surface is says which: how
/// high a net's line stands over the plane is enclosed all along the reach ([`height`]), and the
/// section leaves it by that times the reach's quotient. No other surface's line has that form, and
/// there the section's own way across the lines is what is bounded.
// perf: encloses the partials once more for each line asked about, and a net's line itself: up to
// 3.1% of the wrapped slot's chamfer on nets, under 0.1% on its own faces (row PF8946).
fn along(
    g: &Graph<'_>,
    cut: &Cut,
    (axis, k): (usize, f64),
    (a, step): (&Place, f64),
    held: [Ivl; 2],
    work: &mut Work<'_>,
) -> bool {
    let Some(reach) = Reach::of(g, cut, (axis, k), (a, step), held, work) else {
        return false;
    };
    let off = match cut.net.as_ref().unwrap_or(g.s) {
        net @ Surface::Nurbs(_) => reach.off(g, net, (axis, k), work),
        _ => Some(reach.way),
    };
    off.is_some_and(|off| off <= WALKED)
}

/// Where a stretch of the section goes, for a line `k` it is followed beside: the stretch from its first
/// place, and from the section's own point there, which Newton ends beside ([`Graph::missed`]).
struct Reach {
    /// A box of the parameters shown to hold it all, and the line beside it.
    over: [Ivl; 2],
    /// How far the first place is off the plane, times the length of its normal.
    missed: f64,
    /// The most the surface goes in space across the lines, `|S'|`, for each `|S' . d|` it goes to the
    /// plane, `S'` the partial that way, on any span met. `None` where `S' . d` may be none or has not
    /// the one sign on every span: the way there and the way back would cancel.
    quotient: Option<f64>,
    /// The way across the lines in space from the line to the first place, from there to the section's
    /// point and as far as the section's rate carries it, there and back again, on all spans together.
    way: f64,
}

impl Reach {
    /// `None` where the partials are not enclosed, the section may turn square to its chord or the box
    /// is not shown to hold it.
    fn of(
        g: &Graph<'_>,
        cut: &Cut,
        (axis, k): (usize, f64),
        (a, step): (&Place, f64),
        [u, v]: [Ivl; 2],
        work: &mut Work<'_>,
    ) -> Option<Self> {
        let missed = g.missed(cut, a, work)?;
        // room for the way from the place to the section's point, as the place's own inverse has it
        let [m, n] = missed.map(Ivl::mag);
        let [p, q, r, s] = a.2.inv.map(f64::abs);
        let start = [a.1.x, a.1.y].map(Ivl::from);
        let line = Ivl::from(k);
        let [mut u, mut v] = [(u, p * m + q * n), (v, r * m + s * n)]
            .map(|(h, by)| Ivl::new(h.lo - 4.0 * by, h.hi + 4.0 * by));
        if axis == 0 {
            u = u.hull(line);
        } else {
            v = v.hull(line);
        }
        let over = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?;
        let [d, e] = [g.d, g.e].map(|w| w.map(Ivl::from));
        let back = Ivl::new(-step, 0.0) * Ivl::from(g.ee);
        let zero = Ivl::from(0.0);
        let (mut way, mut up, mut to_plane) = (zero, None, None);
        let mut quotient = Some(0.0_f64);
        // by axis, where the section's point may be from the place, and the section from there
        let mut runs = [[zero; 2]; 2];
        let partials = cut.partials(g.s, over, work)?;
        let mut turns = cut.turns(g.s, over, g.d).into_iter().flatten();
        for (su, sv) in partials {
            let (mut a, b, cc, dd) = (su.dot(d), sv.dot(d), su.dot(e), sv.dot(e));
            if let Some(turn) = turns.next() {
                a = Ivl::new(a.lo.max(turn.lo), a.hi.min(turn.hi));
                // both hold it, so they meet
                if a.lo > a.hi {
                    return None;
                }
            }
            let det = a * dd - b * cc;
            // one way round on every span, as in `Graph::rates`
            if !(det.lo > 0.0 || det.hi < 0.0) || up.is_some_and(|up| up != (det.lo > 0.0)) {
                return None;
            }
            up = Some(det.lo > 0.0);
            let first = [
                (dd * missed[0] - b * missed[1]) / det,
                (a * missed[1] - cc * missed[0]) / det,
            ]
            .map(|by| Ivl::new(-by.mag(), by.mag()));
            let then = [-(b * back / det), a * back / det];
            for (run, (first, then)) in runs.iter_mut().zip(first.into_iter().zip(then)) {
                *run = [run[0].hull(first), run[1].hull(then)];
            }
            let [su, sv] = [su, sv].map(|s| s.dot(s).sqrt());
            let (speed, climb, gone) = if axis == 0 {
                (su, a, [start[0] - line, first[0], then[0]])
            } else {
                (sv, b, [start[1] - line, first[1], then[1]])
            };
            for by in gone {
                way = way + speed * Ivl::from(by.mag());
            }
            let one_way = climb.mig() > 0.0 && to_plane.is_none_or(|up| up == (climb.lo > 0.0));
            to_plane = Some(climb.lo > 0.0);
            quotient = quotient
                .filter(|_| one_way)
                .map(|most| most.max((speed / Ivl::from(climb.mig())).hi));
        }
        let inside = (start.iter().zip(runs).zip([u, v])).all(|((at, [first, then]), h)| {
            let to = *at + first + then;
            h.lo < to.lo && to.hi < h.hi
        });
        (inside && way.is_finite()).then_some(Self {
            over: [u, v],
            missed: m,
            quotient,
            way: way.hi,
        })
    }

    /// How far in space the section leaves the line `k` of the net `n`, rounded up. Across the lines the
    /// surface goes from the line to the section, from the line's height over the plane to none, so by no
    /// more than that height times the quotient. The stretch followed from the first place keeps what
    /// that is off the plane, which the quotient makes as much of.
    fn off(
        &self,
        g: &Graph<'_>,
        n: &Surface,
        (axis, k): (usize, f64),
        work: &mut Work<'_>,
    ) -> Option<f64> {
        let quotient = Ivl::from(self.quotient?);
        let high = height(g, n, (axis, k), self.over, work)?;
        let off = (Ivl::from(high.mag()) + Ivl::from(self.missed)) * quotient;
        off.is_finite().then_some(off.hi)
    }
}

/// The height of the line `k` of `axis` of the net `n` over the section's plane, times the length of the
/// plane's normal, all along the box `over`: also past the net's knots, where its end spans go on and
/// its row's own points hold nothing (t2 1300U). Read from the Bernstein form of `S . d` on a strip as
/// wide as the box's rounding, which that form asks for.
fn height(
    g: &Graph<'_>,
    n: &Surface,
    (axis, k): (usize, f64),
    [u, v]: [Ivl; 2],
    work: &mut Work<'_>,
) -> Option<Ivl> {
    work.charge(1)?;
    let strip = |h: Ivl| Ivl::new(k, (k + f64::EPSILON * (h.hi - h.lo)).max(k.next_up()));
    let [u, v] = if axis == 0 {
        [strip(u), v]
    } else {
        [u, strip(v)]
    };
    let over = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?;
    let at = n.jet_over_mapped(over, &[g.d.to_array(); 3])?.p.x;
    let [c, d] = [g.c, g.d].map(|w| w.map(Ivl::from));
    Some(at - c.dot(d))
}

/// Whether the section runs along a line of `axis` it meets, over the part `step` of its chord on
/// either side of the meeting: its velocity across, at every place of the stretch, times that part is
/// no longer than [`WALKED`], so no place of the part is farther from the line, on either span, and
/// a cut anywhere in it leaves nothing out. An end near the line does not show it: the section may
/// leave the line far from that end (t2 1279K).
fn runs_along(
    g: &Graph<'_>,
    cut: &Cut,
    (axis, rate): (usize, Ivl),
    held: [Ivl; 2],
    step: f64,
    work: &mut Work<'_>,
) -> bool {
    let over = Extent2d::from_bounds(held[0].lo, held[1].lo, held[0].hi, held[1].hi);
    let Some(parts) = over.and_then(|over| cut.partials(g.s, over, work)) else {
        return false;
    };
    parts.into_iter().all(|(su, sv)| {
        let s = if axis == 0 { su } else { sv };
        s.dot(s).hi.max(0.0).sqrt() * rate.mag() * step <= WALKED
    })
}

/// How the first partials along the plane's normal and the chord are enclosed over a box.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Slopes {
    /// The partials over the box, then their products: out by the box's length times how fast the
    /// partials turn, though the products hardly move.
    Boxed,
    /// The products at each span's middle, and what they change by over it from the second partials:
    /// out by the square of the box's length ([`Cut::centred`]).
    Centred,
}

/// A place the section is cut at: where it crosses a line of its surface's spans, or one of its ends.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Crossed {
    pub(super) tau: f64,
    /// Its parameters; none at a start on a pole.
    pub(super) at: Option<Point2>,
    /// How far along the chord to either side of `tau` it may be, as a part of the chord, where that is
    /// more than [`WALKED`] ([`Met::Rounded`]); else none, and none where the section runs along the
    /// line all over that part ([`runs_along`]), so that the side it is read on does not matter.
    pub(super) part: f64,
}

impl Crossed {
    const fn located(tau: f64, at: Option<Point2>) -> Self {
        Self { tau, at, part: 0.0 }
    }
}

/// The lines crossed in the stretch from `a` back to `b`, or `None` where the stretch is not proved.
fn stretch(
    g: &Graph<'_>,
    cut: &mut Cut,
    a: &Place,
    b: &Place,
    work: &mut Work<'_>,
) -> Option<Vec<Crossed>> {
    let step = a.0 - b.0;
    let sketch = g.ahead(a, b.0);
    let ends = [[a.1.x, b.1.x, sketch.x], [a.1.y, b.1.y, sketch.y]];
    // room for what the section bends by, as its end is off its tangent's
    let mut held = ends.map(|[p, q, tangent]| {
        let room = 0.25 * (p - q).abs()
            + (q - tangent).abs()
            + 1e3 * f64::EPSILON * (1.0 + p.abs() + q.abs());
        Ivl::new(p.min(q) - room, p.max(q) + room)
    });
    let back = Ivl::new(-step, 0.0);
    let reached = |[ru, rv]: [Ivl; 2]| [Ivl::from(a.1.x) + back * ru, Ivl::from(a.1.y) + back * rv];
    // perf: a previous iterate often enclosed this whole stretch. Check
    // both endpoints, the new determinant and strict containment afresh.
    // No result about crossings, signs or speeds travels with the box.
    if let Some(old) = &cut.last
        && old.contains(a.1, b.1)
        && let Some(rates) = old.rates(g)
        && reached(rates)
            .iter()
            .zip(old.domain)
            .all(|(t, h)| h.lo < t.lo && t.hi < h.hi)
    {
        work.charge(1)?;
        return Some(Vec::new());
    }
    // A whole knot rectangle has the same enclosure from one station to the next.
    // If even those rates keep the graph strictly inside it, no line can be met.
    // A wide bound, a possible turn or a weight not proved positive on that rectangle
    // says nothing about the smaller box: try it as usual.
    if matches!(g.s, Surface::Nurbs(_))
        && let Some(rect) = cut.rectangle(a.1, b.1)
    {
        work.charge(1)?;
        if let Some(bounds) = SpanBox::over(g, a.1, rect)
            && let Some(rates) = bounds.rates(g)
            && reached(rates)
                .iter()
                .zip(rect)
                .all(|(t, h)| h.lo < t.lo && t.hi < h.hi)
        {
            cut.last = Some(bounds);
            return Some(Vec::new());
        }
    }
    let mut run = None;
    for _ in 0..2 {
        let single = matches!(g.s, Surface::Nurbs(_)) && cut.single_piece(held);
        let rates = if single {
            work.charge(1)?;
            let bounds = SpanBox::over(g, a.1, held)?;
            let rates = bounds.rates(g)?;
            cut.last = Some(bounds);
            rates
        } else {
            g.rates(cut, held, Slopes::Boxed, work)?
        };
        let to = reached(rates);
        let inside = to
            .iter()
            .zip(&held)
            .all(|(t, h)| h.lo < t.lo && t.hi < h.hi);
        if inside {
            if single {
                return Some(Vec::new());
            }
            run = Some((rates, to));
            break;
        }
        // once more over the box the section may have reached
        for (h, t) in held.iter_mut().zip(to) {
            let room = 0.125 * (t.hi - t.lo);
            *h = Ivl::new(h.lo.min(t.lo - room), h.hi.max(t.hi + room));
        }
    }
    let (rates, to) = run?;
    match lines_met(g, cut, [a, b], held, (rates, to), work)? {
        Lines::Met(crossed) => Some(crossed),
        // The box is proved to hold the section, so rates known better over it say better how far the
        // section comes. perf: a section 1e-6 of a turn beside a line of a ball's net took 4145 units of
        // work a reading and takes 1073; the second partials are read only here
        Lines::Unsure => {
            let rates = g.rates(cut, held, Slopes::Centred, work)?;
            match lines_met(g, cut, [a, b], held, (rates, reached(rates)), work)? {
                Lines::Met(crossed) => Some(crossed),
                Lines::Unsure => None,
            }
        }
    }
}

/// What [`lines_met`] says of a stretch.
enum Lines {
    /// The lines crossed, by `tau` from the stretch's upper end.
    Met(Vec<Crossed>),
    /// The section may reach a line it is not shown to cross once, to run along or to leave alone.
    Unsure,
}

/// The lines crossed between the places `a` and `b` by a section proved to stay in `held`, its rates
/// there and where they take it from `a`. `None` where a line it crosses has no meeting to be told.
fn lines_met(
    g: &Graph<'_>,
    cut: &Cut,
    [a, b]: [&Place; 2],
    held: [Ivl; 2],
    (rates, to): ([Ivl; 2], [Ivl; 2]),
    work: &mut Work<'_>,
) -> Option<Lines> {
    let step = a.0 - b.0;
    let ends = [[a.1.x, b.1.x], [a.1.y, b.1.y]];
    let mut crossed = Vec::new();
    for (axis, ((rate, to), [p, q])) in rates.into_iter().zip(to).zip(ends).enumerate() {
        if rate.lo >= 0.0 || rate.hi <= 0.0 {
            // one the stretch ends on is its own, one it starts on the last one's
            let (lo, hi) = if q < p {
                (q.next_down(), p)
            } else {
                (p, q.next_up())
            };
            for (k, _) in cut.between(axis, lo, hi)? {
                // of a section along the line the plane may meet it past the stretch, by the ends' own
                // rounding, or nowhere (row PF8352)
                match g.crossing(cut, (axis, k), [a, b], held, work) {
                    Some(Met::At(tau, at)) => crossed.push(Crossed::located(tau, Some(at))),
                    // not located by this: it lets the side be the one sampled, all over the part
                    Some(Met::Near(tau, at, part) | Met::Rounded(tau, at, part))
                        if runs_along(g, cut, (axis, rate), held, part.min(step), work) =>
                    {
                        crossed.push(Crossed::located(tau, Some(at)));
                    }
                    Some(Met::Rounded(tau, at, part)) => {
                        let at = Some(at);
                        crossed.push(Crossed { tau, at, part });
                    }
                    // row PF8946: a section along the line, its rate the plane's own rounding, steps
                    // from one side of it to the other by an ulp, and meets it nowhere in particular
                    _ if along(g, cut, (axis, k), (a, step), held, work) => {}
                    _ => return None,
                }
            }
            continue;
        }
        for (k, [below, above]) in cut.between(axis, to.lo, to.hi)? {
            let thin = to.hi - k <= above || k - to.lo <= below;
            if !thin && !along(g, cut, (axis, k), (a, step), held, work) {
                return Some(Lines::Unsure);
            }
        }
    }
    crossed.sort_by(|x, y| y.tau.total_cmp(&x.tau));
    Some(Lines::Met(crossed))
}

/// Whether the place `next` is one of its own after the last of `out`: not where the section between
/// them is proved too short to count ([`Graph::one_place`]). `None` where it is not and the two are too
/// near along the chord for a node between them: what lies there is not read. Nor is it where one is
/// known only to a part of the chord ([`Crossed::part`]) and the other may be inside that: which comes
/// first is not known, and they are not one place, since that part alone is longer than [`WALKED`].
fn apart(
    g: &Graph<'_>,
    cut: &Cut,
    out: &[Crossed],
    next: Crossed,
    work: &mut Work<'_>,
) -> Option<bool> {
    let last = out.last()?;
    let gap = last.tau - next.tau;
    if last.part > 0.0 || next.part > 0.0 {
        // one located is so to `WALKED` in space
        let least = WALKED / g.ee.sqrt() + g.told();
        let wide = last.part.max(least) + next.part.max(least);
        return (gap > wide + CLOSE.max(g.told())).then_some(true);
    }
    if gap > CLOSE.max(g.told()) {
        return Some(true);
    }
    if g.one_place(cut, [last.at?, next.at?], gap.max(0.0), work) {
        return Some(false);
    }
    (gap > g.told()).then_some(true)
}

/// The places from the foot back to the start, `tau` from 1 to 0, between each two of which the
/// section runs over one span of its surface, but for lines met at one place ([`Graph::one_place`]):
/// the ends alone on a surface of one span. The start has
/// no parameters of its own where the section ends at a pole. `None` where the section is not
/// followed to its start, where two lines are crossed too near each other to read the span between
/// them ([`apart`]), or `work` ended first.
pub(super) fn cover(
    g: &Graph<'_>,
    uv: Point2,
    work: &mut Work<'_>,
    saved: Option<&mut Cut>,
) -> Option<Vec<Crossed>> {
    let mut out = vec![Crossed::located(1.0, Some(uv))];
    let mut own;
    let cut = if let Some(cut) = saved {
        cut
    } else if let Some(cut) = Cut::of(g.s) {
        own = cut;
        &mut own
    } else {
        out.push(Crossed::located(0.0, None));
        return Some(out);
    };
    // the foot's place on the plane: one of Newton's iterates stands off it, and beside a line the way
    // from there to the next node is no section's (case 15858: 8.9e-5 mm off, the line between them)
    let mut now: Place = match g.settled(uv, 1.0) {
        Some(on) => on,
        None => (1.0, uv, g.read(uv, 1.0, ABOVE)?),
    };
    if let Some(first) = out.first_mut() {
        first.at = Some(now.1);
    }
    // perf: the whole section first, which a flat one passes in one box
    let mut step = 1.0;
    // perf: a stretch twice as long is tried after `wait` good ones, twice as many each time it does
    // not hold: beside a line 64 even stretches were each followed by a longer one in vain
    let (mut good, mut wait, mut longer) = (0_u32, 1_u32, false);
    while now.0 > 0.0 {
        work.charge(1)?;
        let to = if now.0 - step <= 0.5 * SHORTEST_BY_POLE {
            0.0
        } else {
            now.0 - step
        };
        let next = g.settled(g.ahead(&now, to), to);
        let taken = next.and_then(|b| Some((stretch(g, cut, &now, &b, work)?, b)));
        if let Some((crossed, b)) = taken {
            for next in crossed {
                if apart(g, cut, &out, next, work)? {
                    out.push(next);
                }
            }
            now = b;
            if longer {
                wait = 1;
            }
            good += 1;
            longer = good >= wait;
            if longer {
                good = 0;
                step *= 2.0;
            }
            continue;
        }
        if work.ended() {
            return None;
        }
        let length = g.along(&now.2).length();
        let least = if step > SHORTEST || !g.beside_pole(now.1, now.2.p, 0.125 * length) {
            SHORTEST
        } else {
            SHORTEST_BY_POLE
        };
        if longer {
            wait = wait.saturating_mul(2);
        }
        (good, longer) = (0, false);
        if step > least {
            step *= 0.5;
            continue;
        }
        // a pole has every parameter along its side, so no box holds the way through it: a stretch
        // as short as this one stays beside it
        let over = PAST_POLE * SHORTEST_BY_POLE;
        if !g.beside_pole(now.1, now.2.p, over * length) {
            return None;
        }
        if now.0 <= over {
            break;
        }
        now = g.node(&now, now.0 - over, work)?;
    }
    let start = Crossed::located(0.0, (now.0 == 0.0).then_some(now.1));
    ended(g, cut, out, start, work)
}

/// `out` with the section's `start` behind it, in place of a line met at the start itself, which has no
/// span behind it. A start on a pole has no parameters to ask that by, but it is at 0 all the same: a
/// last crossing known only to a part of the chord ([`Crossed::part`]) is held clear of it too. `None`
/// as [`apart`].
fn ended(
    g: &Graph<'_>,
    cut: &Cut,
    mut out: Vec<Crossed>,
    start: Crossed,
    work: &mut Work<'_>,
) -> Option<Vec<Crossed>> {
    let asked = start.at.is_some() || out.last().is_some_and(|last| last.part > 0.0);
    if asked && out.len() > 1 && !apart(g, cut, &out, start, work)? {
        out.pop();
    }
    out.push(start);
    Some(out)
}

#[cfg(test)]
mod tests;
