// Written for solidcorex. Apache-2.0.
//! How far an arc from a node is shown to stay within both extents (row PF6453).
//!
//! The points a first step from a node ends at say nothing of the way to them: a patch may turn
//! back in its parameter, so the arc leaves the extent and comes back. A step over that would
//! join two arcs across the gap, and take the seed the second starts from. So the way is
//! enclosed, not looked at. From the node to its first regular section the arc is one graph over
//! its direction ([`March::cone`]). From there it is taken in pieces between two sections, planes
//! across its direction. On each its crossing is proved in a box ([`March::root`]); its
//! parameters' rates are enclosed over a tube it is shown not to leave ([`March::rates_along`]),
//! which carries the first crossing to the second section, and only one crossing there is in
//! reach ([`March::carried`]). So each section's crossing is the same arc's.
//!
//! An arc past an edge by no more than the coincidence counts as within: there each of its
//! points has a point of the extent within the coincidence, as an edge only touched has
//! ([`March::touches`]). So does the stretch by the node that no graph is shown over, no longer
//! than the resolution or the node's own distance to the curve: it stands for the node.

use super::cone::{Boxes, Cone};
use super::{
    Corr, Fix, Frame, Ivl, March, NEAR, Point2, Point3, SsiError, State, Vec2, Vec3, ahead,
    certify, coord, frame, iv, up,
};

/// A piece of the way is cut no shorter than this share of its distance from the node.
const LEAST_SHARE: f64 = 1.0 / 256.0;

/// The sections an arm nothing is shown of is read on, up to the resolution.
const READS: u32 = 8;

/// An arm is shown from its node no nearer than to this share of the resolution.
const LEAST_CONE: f64 = 1.0 / 4096.0;

/// A solved point is within this share of the coincidence of its section and of the arc, as
/// solved; where the arc is beside it, its proved box says.
const POINT: f64 = 1.0 / 64.0;

/// A crossing of the surfaces on a section across an arc.
#[derive(Debug)]
struct Root {
    st: Box<State>,
    /// It is in here.
    at: Boxes,
}

/// A stretch of an arc between two sections.
#[derive(Debug)]
struct Piece {
    from: f64,
    to: f64,
    /// The arc's parameters at `from`, and their rates along the direction from there on.
    start: Boxes,
    rates: Boxes,
}

/// The uv places about the line from an arc's point along its rates `v`, over `way` of it and
/// `aside` from it.
struct Tube {
    v: [[f64; 2]; 2],
    way: Ivl,
    aside: Boxes,
}

impl Tube {
    /// The boxes it lies in, from the point at `uv`.
    fn boxes(&self, uv: &[Point2; 2]) -> Boxes {
        let mut b = self.aside;
        for (k, (b, v)) in b.iter_mut().zip(&self.v).enumerate() {
            for (axis, (b, v)) in b.iter_mut().zip(v).enumerate() {
                *b = *b + iv(coord(uv, k, axis)) + self.way * iv(*v);
            }
        }
        b
    }
}

/// How far along its direction an arc from a node is shown to stay within the extents.
#[derive(Debug)]
pub(super) struct Held {
    /// Shown to here, a distance along the direction.
    pub(super) to: f64,
    /// It is past an edge by more than the coincidence soon after.
    pub(super) left: bool,
    /// Not decided past `to`.
    stuck: bool,
    /// The way is read, not proved, from `to` on at the latest: no graph is shown from the node
    /// ([`March::read_about`]), or the arc passes a seam nothing is enclosed across
    /// ([`March::hold`]).
    pub(super) read: bool,
    /// Followed to here: past `to` where it runs on neither shown within the coincidence of an
    /// edge nor past it by more.
    seen: f64,
    /// The arc's point at `seen`; `None` before any.
    at: Option<Root>,
    /// The next piece's length as a share of `seen`.
    share: f64,
    /// The arc from the node to its first section.
    cone: Option<Cone>,
    /// The pieces from there on.
    pieces: Vec<Piece>,
}

impl Held {
    /// Whether nothing is decided at `h`, nor will be.
    pub(super) fn stuck_before(&self, h: f64) -> bool {
        self.stuck && h > self.to
    }

    /// Whether nothing past [`Self::to`] can be shown within the extents any more.
    pub(super) fn ended(&self) -> bool {
        self.left || self.stuck || self.seen > self.to
    }
}

impl March<'_, '_> {
    /// The arc from the node at `at`, its point `np`, along `d` before any piece of it: shown
    /// within the extents to the greatest halving of `far` (or of twice the resolution) over which it is one graph
    /// ([`Self::cone`]) and that graph is within them, or no further than the coincidence from
    /// the node.
    ///
    /// perf: two enclosures of second partials and one crossing proved a node's arm, and again
    /// for each halving the arm's direction does not already take past an edge.
    pub(super) fn held_about(
        &mut self,
        np: Point3,
        err: f64,
        d: Vec3,
        at: &[Point2; 2],
        vel: &[Vec2; 2],
        far: f64,
    ) -> Result<Held, SsiError> {
        let mut held = Held {
            to: 0.0,
            seen: 0.0,
            left: false,
            stuck: false,
            read: false,
            at: None,
            share: 0.5,
            cone: None,
            pieces: Vec::new(),
        };
        if (0..2).any(|k| self.side(k).n.is_none()) {
            return Ok(held);
        }
        // Outside from the node on by its direction: then first whether it is, over a graph that may
        // go further than an arc held beside the edge can be followed.
        if !self.inside(&ahead(at, vel, 2.0 * self.res))
            && self.leaves_node(np, err, d, at, vel, far)?
        {
            held.left = true;
            return Ok(held);
        }
        let least = LEAST_CONE * self.res;
        let mut x = far;
        while x >= least {
            let ends = ahead(at, vel, x).map(|q| [iv(q.x), iv(q.y)]);
            if x <= self.res || self.within_coincidence(&ends, false) {
                self.budget.charge(1)?;
                self.stop.check()?;
                if let Some(cone) = self.cone(np, d, at, x)
                    && self.stands_for(&cone, err)
                    && (self.within_coincidence(&cone.on, false) || self.about_node(at, &cone.on))
                    && let Some(st) = self.arc_point(np, d, ahead(at, vel, x), x)
                    && let Some(root) = self.root(np, d, x, &st)
                    && self.in_cone(&cone, &root.st, &root.at, x)
                {
                    (held.to, held.seen) = (x, x);
                    held.cone = Some(cone);
                    held.at = Some(root);
                    return Ok(held);
                }
            }
            // Twice the resolution is one of the lengths, wherever `far`'s halvings fall: a graph
            // that starts just short of the resolution and an edge just past it leave no room for
            // another.
            let two = 2.0 * self.res;
            x = if x > two && 0.5 * x < two {
                two
            } else {
                0.5 * x
            };
        }
        self.read_about(&mut held, np, d, at, vel)?;
        Ok(held)
    }

    /// The arc from the node along `d` as read, where no graph of it is shown at any length, neither
    /// within the extents nor out of them: the named site `Owed::NodeArmRead`, whose Prove arm for
    /// such a node is pending, so Prove takes the reading too and the node owes it. The arc's points
    /// on [`READS`] sections up to the resolution are solved, each no further from the node
    /// than twice its section and none past an edge by more than the coincidence; from there its
    /// pieces are read by the pin's span test ([`Self::read_way`]). Nothing read says that an arc has
    /// left: that is shown, or undecided.
    ///
    /// perf: a solve a section, for an arm nothing is shown of.
    fn read_about(
        &mut self,
        held: &mut Held,
        np: Point3,
        d: Vec3,
        at: &[Point2; 2],
        vel: &[Vec2; 2],
    ) -> Result<(), SsiError> {
        held.stuck = true;
        let mut last = None;
        for k in 1..=READS {
            self.budget.charge(1)?;
            self.stop.check()?;
            let x = self.res * f64::from(k) / f64::from(READS);
            let Some(q) = self.arc_point(np, d, ahead(at, vel, x), x) else {
                return Ok(());
            };
            if (q.p - np).length() > 2.0 * x + self.tol || self.off_edges(&q) < -1.0 / NEAR {
                return Ok(());
            }
            last = Some(q);
        }
        if let Some(q) = last {
            (held.stuck, held.read) = (false, true);
            (held.to, held.seen) = (self.res, self.res);
            held.at = Some(Self::read_root(q));
        }
        Ok(())
    }

    /// Whether the stretch by the node that no graph is shown over may stand for it: it is no
    /// longer than twice the resolution or the node's own error, or the surfaces are proved within
    /// the coincidence of each other all along it. That it is within the extents is asked apart.
    /// Where the surfaces bend alike, rounding hides how they cross for as far as the root of its
    /// share of the difference of their bends, whatever the resolution.
    fn stands_for(&self, cone: &Cone, err: f64) -> bool {
        cone.stands_from() <= 2.0 * self.res.max(err) || cone.apart() <= self.tol
    }

    /// Whether the arc from the node at `at` is outside an extent from what stands for the node on,
    /// and gets past its edge by more than the coincidence: it has no part within them. Read over
    /// the same graph as an arc that is held ([`Self::cone`]), which where the surfaces bend
    /// nearly alike is shown only from some way past the node on, for an arc square to the edge
    /// further than the coincidence.
    ///
    /// perf: two enclosures of second partials a doubling of the resolution, to the first graph shown
    /// that is not all outside, or that ends a coincidence past the edge.
    fn leaves_node(
        &mut self,
        np: Point3,
        err: f64,
        d: Vec3,
        at: &[Point2; 2],
        vel: &[Vec2; 2],
        far: f64,
    ) -> Result<bool, SsiError> {
        let mut x = 2.0 * self.res;
        while x <= far {
            self.budget.charge(1)?;
            self.stop.check()?;
            if let Some(cone) = self.cone(np, d, at, x)
                && cone.stands_from() <= 2.0 * self.res.max(err)
            {
                if !self.outside(&cone.after) {
                    return Ok(false);
                }
                if let Some(st) = self.arc_point(np, d, ahead(at, vel, x), x)
                    && let Some(root) = self.root(np, d, x, &st)
                    && self.in_cone(&cone, &root.st, &root.at, x)
                    && self.past_coincidence(&root)
                {
                    return Ok(true);
                }
            }
            x *= 2.0;
        }
        Ok(false)
    }

    /// Whether all of the boxes `on` is past one edge of an extent. A seam is no edge.
    fn outside(&self, on: &Boxes) -> bool {
        on.iter().enumerate().any(|(k, b)| {
            let sd = self.side(k);
            b.iter().enumerate().any(|(axis, i)| {
                !sd.seam.get(axis).copied().unwrap_or(false)
                    && (i.hi < sd.lo(axis) || i.lo > sd.hi(axis))
            })
        })
    }

    /// Whether every point in the boxes `on` is within the coincidence of the node at `at`, which
    /// is within the extents.
    fn about_node(&self, at: &[Point2; 2], on: &Boxes) -> bool {
        self.inside(at)
            && (0..2).all(|k| {
                let (Some(b), Some(uv)) = (on.get(k), at.get(k)) else {
                    return false;
                };
                let off = [b[0] - iv(uv.x), b[1] - iv(uv.y)];
                self.moves(k, *b, *uv, off).is_some_and(|l| l <= self.tol)
            })
    }

    /// How far surface `k`'s points go at most for the uv displacements `off`, over the box `b` and
    /// `uv` beside it.
    fn moves(&self, k: usize, b: [Ivl; 2], uv: Point2, off: [Ivl; 2]) -> Option<f64> {
        let over = [b[0].hull(iv(uv.x)), b[1].hull(iv(uv.y))];
        let [su, sv] = certify::firsts(self.side(k).net_over(over)?, over)?;
        Some((su * off[0] + sv * off[1]).norm().hi)
    }

    /// The point of the arc `x` along `d` from `np`, solved from `guess`.
    fn arc_point(&self, np: Point3, d: Vec3, guess: [Point2; 2], x: f64) -> Option<Box<State>> {
        let fix = Fix::Free {
            x0: np + d * x,
            n: d,
        };
        match self.correct_to(guess, fix, POINT * self.tol, POINT * self.tol) {
            Corr::Done(q) => Some(q),
            _ => None,
        }
    }

    /// The step of the interval Newton method for the crossing of the surfaces on the section `x`
    /// along `d` from `np`, about the solved `st`: how far from `st` any crossing in the boxes
    /// `over` is. The four equations are the surfaces' difference and the place of the first's
    /// point along `d`, with their rounding.
    fn newton(&self, np: Point3, d: Vec3, x: f64, st: &State, over: &Boxes) -> Option<[Ivl; 4]> {
        let ([ua, ub], [oa, ob]) = (st.uv, over);
        // One net for the point and its boxes: they are read against each other.
        let net = |k: usize, uv: Point2, b: &[Ivl; 2]| {
            let on = [b[0].hull(iv(uv.x)), b[1].hull(iv(uv.y))];
            self.side(k).net_over(on)
        };
        let (na, nb) = (net(0, ua, oa)?, net(1, ub, ob)?);
        let [pa, au, av] = certify::tangents(na, [iv(ua.x), iv(ua.y)])?;
        let [pb, bu, bv] = certify::tangents(nb, [iv(ub.x), iv(ub.y)])?;
        let (d, zero) = (d.map(iv), iv(0.0));
        let rows = |au: Vec3<Ivl>, av: Vec3<Ivl>, bu: Vec3<Ivl>, bv: Vec3<Ivl>| {
            [
                [au.x, av.x, zero - bu.x, zero - bv.x],
                [au.y, av.y, zero - bu.y, zero - bv.y],
                [au.z, av.z, zero - bu.z, zero - bv.z],
                [au.dot(d), av.dot(d), zero, zero],
            ]
        };
        let inv = certify::inv4(&rows(au, av, bu, bv).map(|r| r.map(Ivl::mid)))?;
        let gap = pa - pb;
        let along = (pa - Vec3::new(np.x, np.y, np.z).map(iv)).dot(d) - iv(x);
        let f = [gap.x, gap.y, gap.z, along];
        let at = [ua.x, ua.y, ub.x, ub.y];
        let [au, av] = certify::firsts(na, *oa)?;
        let [bu, bv] = certify::firsts(nb, *ob)?;
        let j = rows(au, av, bu, bv);
        let mut off = [oa[0], oa[1], ob[0], ob[1]];
        for (o, at) in off.iter_mut().zip(at) {
            *o = *o - iv(at);
        }
        let mut out = [zero; 4];
        for (i, (m, out)) in inv.iter().zip(&mut out).enumerate() {
            for (m, f) in m.iter().zip(f) {
                *out = *out - f * iv(*m);
            }
            for (c, o) in off.iter().enumerate() {
                let mut a = iv(if i == c { 1.0 } else { 0.0 });
                for (m, row) in m.iter().zip(&j) {
                    a = a - *row.get(c)? * iv(*m);
                }
                *out = *out + a * *o;
            }
        }
        out.iter().all(|x| x.is_finite()).then_some(out)
    }

    /// The boxes `off` from the parameters of `st`.
    fn about(st: &State, off: [Ivl; 4]) -> Boxes {
        let ([ua, ub], [a, b, c, e]) = (st.uv, off);
        [[iv(ua.x) + a, iv(ua.y) + b], [iv(ub.x) + c, iv(ub.y) + e]]
    }

    /// The crossing of the surfaces beside the solved `st`, on the section `x` along `d` from
    /// `np`: shown to be there, and the only one near.
    fn root(&self, np: Point3, d: Vec3, x: f64, st: &State) -> Option<Root> {
        // The corrector stops at a share of the coincidence, which beside the node is not short of
        // the section's distance: one step more from there, to rounding.
        let point = Self::about(st, [iv(0.0); 4]);
        let [a, b, c, e] = self.newton(np, d, x, st, &point)?.map(Ivl::mid);
        let [ua, ub] = st.uv;
        let st = Box::new(self.state([ua + Vec2::new(a, b), ub + Vec2::new(c, e)])?);
        let point = Self::about(&st, [iv(0.0); 4]);
        let first = self.newton(np, d, x, &st, &point)?;
        let size = st
            .uv
            .iter()
            .fold(1.0_f64, |m, q| m.max(q.x.abs()).max(q.y.abs()));
        // Twice as wide as a step at the point, and over the parameters' own rounding.
        let mut wide = first.map(|x| up(2.0 * x.mag() + 8.0 * f64::EPSILON * size));
        // Beside the node the point is free along one parameter by the rounding over the section's
        // distance, and where a surface bends in it, that moves the others by more than their own
        // step: room for that where the first box has none.
        for _ in 0..2 {
            let alone = Self::about(&st, wide.map(|r| Ivl::new(-r, r)));
            let at = self.newton(np, d, x, &st, &alone)?;
            if at.iter().zip(wide).all(|(a, r)| a.mag() < r) {
                return Some(Root {
                    at: Self::about(&st, at),
                    st,
                });
            }
            for (r, a) in wide.iter_mut().zip(at) {
                *r = up(1.5 * a.mag()).max(*r);
            }
        }
        None
    }

    /// Whether every crossing on the section `x` in the boxes `end` is `q`'s: the interval Newton
    /// method takes boxes about `q`'s that hold `end` and `q` inside themselves, so they hold one
    /// crossing.
    fn carried(&self, np: Point3, d: Vec3, x: f64, end: Boxes, q: &Root) -> bool {
        let ([ua, ub], [ea, eb], [qa, qb]) = (q.st.uv, end, q.at);
        let far = |at: f64, e: Ivl, q: Ivl| {
            let both = e.hull(q) - iv(at);
            both.mag()
        };
        let mut r = [
            far(ua.x, ea[0], qa[0]),
            far(ua.y, ea[1], qa[1]),
            far(ub.x, eb[0], qb[0]),
            far(ub.y, eb[1], qb[1]),
        ];
        let about = |r: [f64; 4]| Self::about(&q.st, r.map(|r| Ivl::new(-r, r)));
        let Some(first) = self.newton(np, d, x, &q.st, &about(r)) else {
            return false;
        };
        // A parameter may move with another's box: room for that, before the one test.
        for (r, k) in r.iter_mut().zip(first) {
            *r = up(1.5 * k.mag()).max(*r);
        }
        self.newton(np, d, x, &q.st, &about(r))
            .is_some_and(|k| k.iter().zip(r).all(|(k, r)| k.mag() < r))
    }

    /// The arc's point `h` along its direction `d` from the node at `np`, solved from `guess`: `None`
    /// where it is not shown to be the arc's, or `h` is past what is shown.
    pub(super) fn on_arc(
        &self,
        held: &Held,
        np: Point3,
        d: Vec3,
        guess: &State,
        h: f64,
    ) -> Option<State> {
        if h > held.to {
            return None;
        }
        if let Some(r) = &held.at
            && h == held.seen
        {
            return Some(*r.st);
        }
        let st = self.arc_point(np, d, guess.uv, h)?;
        let piece = held.pieces.iter().find(|p| p.from <= h && h <= p.to);
        if held.read || (0..2).any(|k| self.side(k).n.is_none()) {
            return Some(*st);
        }
        let root = self.root(np, d, h, &st)?;
        let its = if let Some(p) = piece {
            let end = Self::along(&p.start, &p.rates, iv(h) - iv(p.from));
            self.carried(np, d, h, end, &root)
        } else {
            let cone = held.cone.as_ref()?;
            self.in_cone(cone, &root.st, &root.at, h)
        };
        its.then_some(*root.st)
    }

    /// Where parameters that start in `start` with the rates `rates` are after `way`.
    fn along(start: &Boxes, rates: &Boxes, way: Ivl) -> Boxes {
        let mut on = *start;
        for (b, r) in on.iter_mut().flatten().zip(rates.iter().flatten()) {
            *b = *b + *r * way;
        }
        on
    }

    /// The coincidence in surface `k`'s parameter across `axis` at `st`.
    fn coincidence(&self, st: &State, k: usize, axis: usize) -> f64 {
        self.uv_tol(st, k, axis) / NEAR
    }

    /// Takes `held`, of the arc from node `n` at `at` along `d` with the uv velocities `vel`,
    /// on to `to`, or to where the arc leaves or nothing is shown.
    ///
    /// Where the way passes a seam that its net does not repeat across exactly
    /// ([`super::Side::net_over`]), no enclosure says what is there, however short the piece: from
    /// there on the arc is read as [`Self::read_about`] reads one, and the node owes it.
    ///
    /// perf: a crossing proved and two enclosures of second partials a piece, about two pieces a
    /// doubling of the distance from the node; none where the arm's first graph reaches `to`.
    pub(super) fn hold(
        &mut self,
        held: &mut Held,
        n: usize,
        d: Vec3,
        at: &[Point2; 2],
        vel: &[Vec2; 2],
        to: f64,
    ) -> Result<(), SsiError> {
        let Some((np, err)) = self.nodes.get(n).map(|r| (r.point, r.err)) else {
            return Ok(());
        };
        while held.seen < to && !held.left && !held.stuck {
            self.budget.charge(1)?;
            self.stop.check()?;
            let Some(p) = held.at.take() else {
                self.first_read(held, np, err, d, at, vel)?;
                continue;
            };
            let most = held.share * held.seen;
            // The last piece ends at `to` itself.
            let x = if held.seen + most < to {
                held.seen + most
            } else {
                to
            };
            if let Some((q, on, piece)) = self.piece(np, d, &p, held.seen, x, held.read) {
                let on_edge = held.seen > held.to;
                if self.past_coincidence(&q) {
                    if held.read {
                        held.stuck = true;
                        continue;
                    }
                    held.left = true;
                    continue;
                }
                if !on_edge && self.within_coincidence(&on, held.read) {
                    held.pieces.push(piece);
                    (held.to, held.seen) = (x, x);
                    held.share = (2.0 * held.share).min(0.5);
                    held.at = Some(q);
                    continue;
                }
                let off = self.off_edges(&q.st);
                // About a coincidence past the edge, where neither can be shown: followed on, no
                // more of it held, until it is clearly out. Back toward the edge: undecided.
                if off > -0.5 / NEAR && on_edge {
                    held.stuck = true;
                    continue;
                }
                if off < -0.5 / NEAR && held.share <= 0.0625 {
                    held.seen = x;
                    held.at = Some(q);
                    continue;
                }
            }
            held.share *= 0.5;
            held.stuck = held.share < LEAST_SHARE;
            if held.stuck && !held.read && self.meets_open_seam(&p.st, d, x - held.seen) {
                (held.stuck, held.read, held.share) = (false, true, 0.5);
            }
            held.at = Some(p);
        }
        Ok(())
    }

    /// Whether the boxes a piece of length `dx` from `st` along `d` is shown over may pass a seam that
    /// no net encloses ([`super::Side::net_over`]): four times the way, the room beside it and what
    /// the tests at an edge look at.
    fn meets_open_seam(&self, st: &State, d: Vec3, dx: f64) -> bool {
        let Some(f) = frame(st) else {
            return false;
        };
        let along = f.t.dot(d).abs();
        if along == 0.0 {
            return false;
        }
        (0..2).any(|k| {
            let sd = self.side(k);
            let on = [0, 1].map(|axis| {
                let near = self.coincidence(st, k, axis);
                let v = f
                    .vel
                    .get(k)
                    .map_or(0.0, |v| if axis == 0 { v.x } else { v.y }.abs());
                let r = 4.0 * (near + dx * (near / self.tol + v / along));
                iv(coord(&st.uv, k, axis)) + Ivl::new(-r, r)
            });
            sd.n.is_some() && sd.net_over(on).is_none()
        })
    }

    /// The first point of an arc of surfaces with no NURBS form to enclose, under the sampled rule
    /// alone (`Owed::MarchCert`'s arm, as [`Self::read_way`]): at the resolution, or up to twice
    /// the node's own distance to the curve.
    fn first_read(
        &mut self,
        held: &mut Held,
        np: Point3,
        err: f64,
        d: Vec3,
        at: &[Point2; 2],
        vel: &[Vec2; 2],
    ) -> Result<(), SsiError> {
        held.stuck = true;
        if !self.rule.samples() || (0..2).all(|k| self.side(k).n.is_some()) {
            return Ok(());
        }
        let mut x = self.res;
        while x <= 2.0 * self.res.max(err) {
            self.budget.charge(1)?;
            if let Some(q) = self.arc_point(np, d, ahead(at, vel, x), x) {
                let q = Self::read_root(q);
                held.stuck = false;
                if self.off_edges(&q.st) < -1.0 / NEAR {
                    held.left = true;
                } else {
                    (held.to, held.seen) = (x, x);
                    held.at = Some(q);
                }
                break;
            }
            x *= 2.0;
        }
        Ok(())
    }

    /// The solved point `st` as read, where nothing is enclosed.
    fn read_root(st: Box<State>) -> Root {
        let at = Self::about(&st, [iv(0.0); 4]);
        Root { st, at }
    }

    /// The arc's crossing on the section `x` along `d` from the node at `np`, from its crossing `p`
    /// on the section `x0`, with where its parameters are on the way; `None` where that is not
    /// shown. `read`: by the reading of [`Self::read_about`].
    fn piece(
        &self,
        np: Point3,
        d: Vec3,
        p: &Root,
        x0: f64,
        x: f64,
        read: bool,
    ) -> Option<(Root, Boxes, Piece)> {
        let toward = |st: &State| {
            let f = frame(st)?;
            let along = f.t.dot(d);
            (along != 0.0).then(|| f.vel.map(|v| v * (1.0 / along)))
        };
        let dx = x - x0;
        let v = toward(&p.st)?;
        let q = self.arc_point(np, d, ahead(&p.st.uv, &v, dx), x)?;
        if read || (self.rule.samples() && (0..2).any(|k| self.side(k).n.is_none())) {
            let on = self.read_way(d, &p.st, &q)?;
            let piece = Piece {
                from: x0,
                to: x,
                start: on,
                rates: [[iv(0.0); 2]; 2],
            };
            return Some((Self::read_root(q), on, piece));
        }
        let w = toward(&q)?;
        // `None` where a surface has no NURBS form to enclose.
        let q = self.root(np, d, x, &q)?;
        let way = Ivl::new(0.0, up(dx));
        let mut tube = Tube {
            v: [[0.0; 2]; 2],
            way,
            aside: [[Ivl::whole(); 2]; 2],
        };
        for k in 0..2 {
            for axis in 0..2 {
                let of = |v: &[Vec2; 2]| v.get(k).map(|v| if axis == 0 { v.x } else { v.y });
                let (v, w, at) = (of(&v)?, of(&w)?, *p.at.get(k)?.get(axis)?);
                // Room for the first crossing's box over again, for the turn, and aside for an
                // eighth of the piece: the arms of a node may be close, so it shrinks with it.
                let r = 2.0 * (at.hi - at.lo)
                    + 0.75 * (w - v).abs() * dx
                    + 0.125 * dx * (self.coincidence(&p.st, k, axis) / self.tol + 0.5 * v.abs());
                *tube.v.get_mut(k)?.get_mut(axis)? = v;
                *tube.aside.get_mut(k)?.get_mut(axis)? = Ivl::new(-r, r);
            }
        }
        let rates = self.rates_along(&tube, &p.st, d)?;
        let on = Self::along(&p.at, &rates, way);
        // The arc does not leave the tube: from its line it goes no further aside than its rates
        // part from the line's.
        for k in 0..2 {
            for axis in 0..2 {
                let (r, v) = (*rates.get(k)?.get(axis)?, *tube.v.get(k)?.get(axis)?);
                let from = *p.at.get(k)?.get(axis)? - iv(coord(&p.st.uv, k, axis));
                let (off, room) = (from + (r - iv(v)) * way, *tube.aside.get(k)?.get(axis)?);
                if !(off.lo > room.lo && off.hi < room.hi) {
                    return None;
                }
            }
        }
        let end = Self::along(&p.at, &rates, iv(x) - iv(x0));
        self.carried(np, d, x, end, &q).then(|| {
            let piece = Piece {
                from: x0,
                to: x,
                start: p.at,
                rates,
            };
            (q, on, piece)
        })
    }

    /// Where the arc's parameters are from `p` to `q` as read: the hulls of the step's uv cubics where
    /// the step passes the pin's span test ([`Self::span_reads`]). For a surface with no NURBS form
    /// to enclose under the sampled rule alone (`Owed::MarchCert`'s arm), and for an arm no
    /// graph is shown of (`Owed::NodeArmRead`).
    fn read_way(&self, d: Vec3, p: &State, q: &State) -> Option<[[Ivl; 2]; 2]> {
        let (fp, fq): (Frame, Frame) = (frame(p)?, frame(q)?);
        let sign = if fp.t.dot(d) >= 0.0 { 1.0 } else { -1.0 };
        if !self.span_reads(p, &fp, q, &fq, sign) {
            return None;
        }
        let third = sign * (q.p - p.p).length() / 3.0;
        let from = ahead(&p.uv, &fp.vel, third);
        let to = ahead(&q.uv, &fq.vel, -third);
        let hull = |k: usize, axis: usize| {
            let on = [&p.uv, &from, &to, &q.uv].map(|uv| iv(coord(uv, k, axis)));
            on.into_iter().reduce(Ivl::hull).unwrap_or(Ivl::whole())
        };
        Some([0, 1].map(|k| [hull(k, 0), hull(k, 1)]))
    }

    /// The uv rates over the tube `on` about `p` of the intersection's curves, per length along the unit
    /// `d`: `None` where one may run square to it. A curve that starts in the tube goes on in it,
    /// and forward along `d`, as long as these rates do not take it out.
    ///
    /// The tangent is `N_A x N_B`, scaled to go 1 along `d`: `T = d + a e + b f` with `e` and
    /// `f` square to `d`, so only what the curve goes aside is enclosed by a quotient. On each
    /// surface `u' = (T x S_v) . N / |N|^2` and `v' = (S_u x T) . N / |N|^2`.
    fn rates_along(&self, on: &Tube, p: &State, d: Vec3) -> Option<Boxes> {
        let bx = on.boxes(&p.uv);
        let first = |k: usize| {
            let b = *bx.get(k)?;
            certify::firsts(self.side(k).net_over(b)?, b)
        };
        let (sa, sb) = (first(0)?, first(1)?);
        let t = match self.tangent_about(on, p) {
            Some(t) => t,
            None => sa[0].cross(sa[1]).cross(sb[0].cross(sb[1])),
        };
        let e = Vec3::from(d.normalized()?.any_perp());
        let f = d.cross(e);
        let of = |v: Vec3| v.map(iv);
        let along = t.dot(of(d));
        if !(along.lo > 0.0 || along.hi < 0.0) {
            return None;
        }
        let (a, b) = (t.dot(of(e)) / along, t.dot(of(f)) / along);
        let part = |d: f64, e: f64, f: f64| iv(d) + a * iv(e) + b * iv(f);
        let t = Vec3::new(
            part(d.x, e.x, f.x),
            part(d.y, e.y, f.y),
            part(d.z, e.z, f.z),
        );
        let rates = |[u, v]: [Vec3<Ivl>; 2]| {
            let n = u.cross(v);
            let size = n.x.square() + n.y.square() + n.z.square();
            [t.cross(v).dot(n) / size, u.cross(t).dot(n) / size]
        };
        let r = [rates(sa), rates(sb)];
        r.iter().flatten().all(|r| r.is_finite()).then_some(r)
    }

    /// `N_A x N_B` at the intersection's points in the tube `on` about `p`: `None` where a
    /// surface is not enclosed there.
    ///
    /// Near a node of two surfaces that bend alike the normals part by far less than each turns
    /// over the box, and enclosed apart they decide nothing. So it is read from its value at `p`
    /// by the mean value theorem, `T(p) + T_a da + T_b db`, and `db` goes with `da`, as the two
    /// points are one: `B db = g + A da`, `A` and `B` the first partials over the box and `g` the
    /// gap at `p`. With any left inverse `P` of `B`, `db = P (g + A da) + (1 - P B) db`; then
    /// `T_a + T_b P A` holds the difference of the two bends. A displacement in the tube is the way
    /// along its line, the same for all four parameters, and what is aside: over a skew chart the
    /// line's parts cancel, as boxes they would not.
    ///
    /// Where a surface's first partials may jump in the box (across a seam, or a full circle's
    /// quarter) each of its pieces is continued over all of the box and to `p`
    /// ([`certify::pieces_about`]), and the above holds of each pair of pieces for the points on
    /// both: the hull of the pairs holds them all.
    fn tangent_about(&self, on: &Tube, p: &State) -> Option<Vec3<Ivl>> {
        let bx = on.boxes(&p.uv);
        let pieces = |k: usize| {
            let (b, uv) = (*bx.get(k)?, *p.uv.get(k)?);
            certify::pieces_about(self.side(k).net_over(b)?, uv, b)
        };
        let (of_a, of_b) = (pieces(0)?, pieces(1)?);
        let mut all: Option<Vec3<Ivl>> = None;
        for a in &of_a {
            for b in &of_b {
                let t = Self::tangent_of(on, a, b)?;
                all = Some(match all {
                    Some(h) => Vec3::new(h.x.hull(t.x), h.y.hull(t.y), h.z.hull(t.z)),
                    None => t,
                });
            }
        }
        all
    }

    /// [`Self::tangent_about`] for a piece of each surface.
    fn tangent_of(on: &Tube, a: &certify::Piece1, b: &certify::Piece1) -> Option<Vec3<Ivl>> {
        let (([pa, au0, av0], ja), ([pb, bu0, bv0], jb)) = (*a, *b);
        let gap = pa - pb;
        let ([au, av, ..], [bu, bv, ..]) = (ja, jb);
        let (n_a, n_b) = (au.cross(av), bu.cross(bv));
        // The normals' partials.
        let turns = |[u, v, uu, uv, vv]: [Vec3<Ivl>; 5]| {
            [uu.cross(v) + u.cross(uv), uv.cross(v) + u.cross(vv)]
        };
        let ta = turns(ja).map(|n| n.cross(n_b));
        let tb = turns(jb).map(|n| n_a.cross(n));
        // The left inverse of `B` at its middle.
        let [mu, mv] = [bu, bv].map(|v| v.map(Ivl::mid));
        let (e, f, g) = (mu.dot(mu), mu.dot(mv), mv.dot(mv));
        let det = e * g - f * f;
        if det.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return None;
        }
        let inv = [
            (mu * g - mv * f) * (1.0 / det),
            (mv * e - mu * f) * (1.0 / det),
        ];
        let inv = inv.map(|v| v.map(iv));
        // `T_b P`, of a displacement.
        let by = |w: Vec3<Ivl>| tb[0] * inv[0].dot(w) + tb[1] * inv[1].dot(w);
        let mut t = au0.cross(av0).cross(bu0.cross(bv0)) + by(gap);
        let [a0, a1] = [(ta[0], au), (ta[1], av)].map(|(t, a)| t + by(a));
        let [b0, b1] = [(tb[0], bu), (tb[1], bv)].map(|(t, b)| t - by(b));
        let ([[v0, v1], [v2, v3]], [[r0, r1], [r2, r3]]) = (on.v, on.aside);
        let mut line = Vec3::splat(iv(0.0));
        for (c, v, r) in [(a0, v0, r0), (a1, v1, r1), (b0, v2, r2), (b1, v3, r3)] {
            line = line + c * iv(v);
            t = t + c * r;
        }
        t = t + line * on.way;
        t.to_array().iter().all(|x| x.is_finite()).then_some(t)
    }

    /// Whether no point of the surfaces in the boxes `on` is past an edge by more than the
    /// coincidence: the point of the extent beside it, each parameter held at the edge it is past,
    /// is that near, both parameters' parts together. A seam is no edge. `read`: of a way that is
    /// read, so where nothing is enclosed the speeds are too.
    fn within_coincidence(&self, on: &Boxes, read: bool) -> bool {
        on.iter().enumerate().all(|(k, b)| {
            let sd = self.side(k);
            let mut off = [iv(0.0); 2];
            let mut held = *b;
            for (axis, ((i, o), h)) in b.iter().zip(&mut off).zip(&mut held).enumerate() {
                if !sd.seam.get(axis).copied().unwrap_or(false) {
                    let (lo, hi) = (sd.lo(axis), sd.hi(axis));
                    *o = Ivl::new(
                        (iv(i.lo) - iv(lo)).lo.min(0.0),
                        (iv(i.hi) - iv(hi)).hi.max(0.0),
                    );
                    *h = i.hull(iv(i.lo.clamp(lo, hi))).hull(iv(i.hi.clamp(lo, hi)));
                }
            }
            if off.iter().all(|o| o.lo == 0.0 && o.hi == 0.0) {
                return true;
            }
            let net = sd.net_over(held);
            if sd.n.is_none() || (read && net.is_none()) {
                // Read, not enclosed: by the speeds at the box's middle.
                let mid = Point2::new(b[0].mid(), b[1].mid());
                return sd.eval(mid).is_some_and(|j| {
                    scx_num::fmath::hypot(
                        j.su.length() * off[0].mag(),
                        j.sv.length() * off[1].mag(),
                    ) <= self.tol
                });
            }
            net.and_then(|n| certify::firsts(n, held))
                .is_some_and(|[su, sv]| (su * off[0] + sv * off[1]).norm().hi <= self.tol)
        })
    }

    /// Whether the crossing `q` is past an edge by more than the coincidence: every point of the
    /// extent beside it on that surface, at any value of the other parameter, is further.
    fn past_coincidence(&self, q: &Root) -> bool {
        (0..2).any(|k| {
            let sd = self.side(k);
            let (Some(&b), Some(j), Some(uv)) = (q.at.get(k), q.st.j.get(k), q.st.uv.get(k)) else {
                return false;
            };
            let area = j.su.cross(j.sv).length();
            // Beside it: as far as two coincidences take each parameter.
            let reach = [j.sv, j.su].map(|s| 2.0 * self.tol * s.length() / area);
            (0..2).any(|axis| {
                if sd.seam.get(axis).copied().unwrap_or(false) {
                    return false;
                }
                let (i, r, across) = if axis == 0 {
                    (b[0], reach[0], reach[1])
                } else {
                    (b[1], reach[1], reach[0])
                };
                let low = (iv(sd.lo(axis)) - iv(i.hi)).lo;
                let high = (iv(i.lo) - iv(sd.hi(axis))).lo;
                let past = low.max(high);
                if past <= 0.0 {
                    return false;
                }
                let own = if low > high {
                    Ivl::new(past, past.max(r))
                } else {
                    Ivl::new(-past.max(r), -past)
                };
                // The other parameter in eighths: across it the lines may bend.
                (0..8).all(|m| {
                    let at = |m: i32| across * (0.25 * f64::from(m) - 1.0);
                    let other = Ivl::new(at(m), at(m + 1));
                    let off = if axis == 0 {
                        [own, other]
                    } else {
                        [other, own]
                    };
                    if sd.n.is_none() {
                        let v = j.su.map(iv) * off[0] + j.sv.map(iv) * off[1];
                        return v.norm().lo > self.tol;
                    }
                    let over = [
                        b[0].hull(iv(uv.x) + off[0]).hull(b[0] + off[0]),
                        b[1].hull(iv(uv.y) + off[1]).hull(b[1] + off[1]),
                    ];
                    sd.net_over(over)
                        .and_then(|n| certify::firsts(n, over))
                        .is_some_and(|[su, sv]| (su * off[0] + sv * off[1]).norm().lo > self.tol)
                })
            })
        })
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::super::*;
    use super::{Boxes, iv};
    use scx_nurbs_surface::Net;

    const TOL: f64 = 1e-5;

    /// The patch of degree 2 by 1 over `[-w, w]^2` with the corners and the middles `at(u, v)`, the
    /// blossom of its points in `u` for `(-w, -w)`, `(-w, w)` and `(w, w)`.
    fn patch(w: f64, at: impl Fn([f64; 2], f64) -> [f64; 3]) -> Surface {
        let kv = |p: usize| KnotVector::new(p, [vec![-w; p + 1], vec![w; p + 1]].concat()).unwrap();
        let us = [[-w, -w], [-w, w], [w, w]];
        let points = us.iter().flat_map(|&u| [-w, w].map(|v| at(u, v)));
        let net = Net::new(3, 2, points.collect()).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(kv(2), kv(1), net, None).unwrap(),
        ))
    }

    /// The plane `(u + v, k v, 0)`.
    fn skew(k: f64) -> Surface {
        patch(2.0, |[a, b], v| [0.5 * (a + b) + v, k * v, 0.0])
    }

    fn march_of<'a>(
        [a, b]: &'a [Surface; 2],
        [ae, be]: &'a [Extent2d; 2],
        budget: &'a mut Budget,
        stop: &'a Stop,
    ) -> March<'a, 'a> {
        March::new([a, b], [ae, be], &[], TOL, TOL, None, budget, stop).unwrap()
    }

    fn square(w: f64) -> Extent2d {
        Extent2d::from_bounds(-w, -w, w, w).unwrap()
    }

    /// On the planes `(u + v, v / 100, 0)` and `(s, 0, t)` the points at `(-100 g, 100 g)` and `(0, 0)`
    /// are `g` apart, the section is met and the planes square, but the crossing is `100 g` away in
    /// each of the first's parameters: its box holds it.
    #[test]
    fn a_root_on_a_skew_chart_is_in_its_box() {
        let s = [skew(0.01), patch(2.0, |[a, b], v| [0.5 * (a + b), 0.0, v])];
        let (e, mut budget, stop) = ([square(1.0); 2], Budget::unlimited(), Stop::new());
        let m = march_of(&s, &e, &mut budget, &stop);
        let g = TOL / 1024.0;
        let st = m
            .state([Point2::new(-100.0 * g, 100.0 * g), Point2::new(0.0, 0.0)])
            .unwrap();
        assert!((st.gap - g).abs() < 1e-3 * g);
        let root = m
            .root(Point3::new(0.0, 0.0, 0.0), Vec3::X, 0.0, &st)
            .unwrap();
        assert!(
            root.at.iter().flatten().all(|i| i.lo <= 0.0 && i.hi >= 0.0),
            "{root:?}"
        );
        assert!(
            root.at.iter().flatten().all(|i| i.hi - i.lo < g),
            "{root:?}"
        );
    }

    /// On `(v, u + v / 2 - 40000 v^2, 0)` and `z = x y`, five millionths down the `y` axis from their
    /// node, the rounding leaves `v` free by some 1e-10, and the bend moves `u` by more than its own
    /// rounding with it: the crossing is still shown.
    #[test]
    fn a_root_beside_a_node_has_room_for_the_bend() {
        let w = 1e-3;
        let kv = |p: usize, w: f64| KnotVector::new(p, [vec![-w; p + 1], vec![w; p + 1]].concat());
        let mut points = Vec::new();
        for u in [-1.0, 1.0] {
            // The blossoms of `v` and `v^2` at the ends' and the middle's knots.
            for (one, two) in [(-w, w * w), (0.0, -w * w), (w, w * w)] {
                points.push([one, u + 0.5 * one - 4e4 * two, 0.0]);
            }
        }
        let net = Net::new(2, 3, points).unwrap();
        let floor = NurbsSurface::new(kv(1, 1.0).unwrap(), kv(2, w).unwrap(), net, None).unwrap();
        let saddle = patch(1.0, |[a, b], y| {
            let x = 0.5 * (a + b);
            [x, y, x * y]
        });
        let s = [Surface::Nurbs(Arc::new(floor)), saddle];
        let e = [
            Extent2d::from_bounds(-1.0, -w, 1.0, w).unwrap(),
            square(1.0),
        ];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let m = march_of(&s, &e, &mut budget, &stop);
        for h in [2e-5, 5e-6, 1e-6] {
            let st = m
                .state([Point2::new(-h, 0.0), Point2::new(0.0, -h)])
                .unwrap();
            let root = m.root(Point3::new(0.0, 0.0, 0.0), -Vec3::Y, h, &st);
            let at = root.unwrap().at;
            assert!(at[0][0].lo <= -h && at[0][0].hi >= -h, "{h}: {at:?}");
            assert!(at[0][1].lo <= 0.0 && at[0][1].hi >= 0.0, "{h}: {at:?}");
        }
    }

    /// Past the corner of a square window by 0.8 coincidences each way a point is 1.13 from it, past
    /// it by 0.6 each way 0.85.
    #[test]
    fn a_corner_is_as_far_as_both_parameters_take_it() {
        let s = [patch(2.0, |[a, b], v| [0.5 * (a + b), v, 0.0]), skew(1.0)];
        let (e, mut budget, stop) = ([square(1.0), square(2.0)], Budget::unlimited(), Stop::new());
        let m = march_of(&s, &e, &mut budget, &stop);
        for (off, within) in [(0.6, true), (0.8, false)] {
            let x = iv(1.0 + off * TOL);
            let on: Boxes = [[x, x], [iv(0.0), iv(0.0)]];
            assert_eq!(m.within_coincidence(&on, false), within, "{off}");
        }
    }

    /// Three coincidences past the edge `u = 0` in the parameter, a point of the plane
    /// `(u + v, v / 100, 0)` is 0.03 from a point of the window at another `v`; on the plane
    /// `(u, v, 0)` it is three from any.
    #[test]
    fn a_parameter_past_an_edge_is_out_only_by_its_distance() {
        for (s, out) in [
            (skew(0.01), false),
            (patch(2.0, |[a, b], v| [0.5 * (a + b), v, 0.0]), true),
        ] {
            let s = [s, patch(2.0, |[a, b], v| [0.5 * (a + b), 0.0, v])];
            let e = [
                Extent2d::from_bounds(0.0, -1.0, 1.0, 1.0).unwrap(),
                square(1.0),
            ];
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let m = march_of(&s, &e, &mut budget, &stop);
            let x = -3.0 * TOL;
            let st = m.state([Point2::new(x, 0.0), Point2::new(x, 0.0)]).unwrap();
            let root = m.root(Point3::new(0.0, 0.0, 0.0), Vec3::X, x, &st).unwrap();
            assert_eq!(m.past_coincidence(&root), out);
            assert!(!m.within_coincidence(&root.at, false) || !out);
        }
    }

    /// The floor and `(s^2 - 1 + t, s, s t)` cross on the section `x = 0` at `s = -1` and at `s = 1`,
    /// both with the normals' product to one side of it: a box about both does not lead to
    /// either, one about the second alone does.
    #[test]
    fn a_section_crossed_twice_the_same_way_carries_no_arc() {
        let s = [
            patch(2.0, |[a, b], v| [0.5 * (a + b), v, 0.0]),
            patch(2.0, |[a, b], t| {
                [a * b - 1.0 + t, 0.5 * (a + b), 0.5 * (a + b) * t]
            }),
        ];
        let (e, mut budget, stop) = ([square(2.0); 2], Budget::unlimited(), Stop::new());
        let m = march_of(&s, &e, &mut budget, &stop);
        let np = Point3::new(0.0, 0.0, 0.0);
        let one = |s: f64| {
            let st = m.state([Point2::new(0.0, s), Point2::new(s, 0.0)]).unwrap();
            let f = |k: usize| st.j[k].normal().unwrap();
            assert!(f(0).cross(f(1)).x > 0.0, "{s}");
            m.root(np, Vec3::X, 0.0, &st).unwrap()
        };
        let (low, high) = (one(-1.0), one(1.0));
        let about = |lo: f64, hi: f64| {
            let (y, x) = (Ivl::new(lo, hi), Ivl::new(-0.1, 0.1));
            [[x, y], [y, x]]
        };
        for q in [&low, &high] {
            assert!(!m.carried(np, Vec3::X, 0.0, about(-1.2, 1.2), q));
        }
        assert!(m.carried(np, Vec3::X, 0.0, about(0.9, 1.1), &high));
        assert!(!m.carried(np, Vec3::X, 0.0, about(0.9, 1.1), &low));
    }
}
