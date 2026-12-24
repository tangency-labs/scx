// Written for solidcorex. Apache-2.0.
//! Whether a swept piece of a path goes past a corner's mitre plane (PF6845), decided on the
//! path as stored.
//!
//! The question has a jump behind it: a mitre that only touches a third piece of the path is
//! cut, one that takes anything of it is not, and the corner keeps every swept point and is
//! named. So the height of the sweep over the plane is not read against an allowance for its own
//! rounding, which says where the sign is in doubt and never that it is none. It is summed from
//! the stored numbers in twice a double's digits ([`Fine`]): differences of stored places
//! exactly, and every tangent, halving plane and turn of the section made anew from the pieces,
//! none read from a rounded one. Where the part stands does not enter: only differences do.
//!
//! **A touch.** A drawn touch is stored rounded (a disc of `50 sqrt 2` by a plane `50 / sqrt 2`
//! off), so its height is not exactly none. A height is a sum of lengths along the plane's
//! normal: how far the path stands from the plane (round an arc its centre's distance and the
//! arc's radius), and the section's reach. They count as equal and opposite where they are so to
//! `2^-52` of the greatest of them, a double's last place; past that it is a height, however
//! small. Only what lies along the normal is asked: how far a piece runs along the plane, or
//! where it is drawn in two, is no part of it. Lengths that all but vanish leave no room, so a
//! touch there is one only where the sums give none exactly.
//!
//! **What is not told** is taken to go past, so the sweep is kept and the corner named: a
//! section with a free-form curve reaching farthest, known to a bound only, within that bound of
//! the plane; a helix; and the directions the last paragraph leaves out.

use scx_num::expansion::Expansion;
use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

use super::walls::{arc2, farthest, reach, within};
use crate::frames::{G1_TANGENTS, Path, Piece};

/// The least cosine a direction is divided by.
const LEAST: f64 = 1e-6;

/// A number held as two doubles, each result rounded to them (some `2^-104` of it).
#[derive(Clone, Debug)]
struct Fine(Expansion);

impl Fine {
    fn of(x: f64) -> Self {
        Self(Expansion::of(x))
    }

    fn rounded(e: &Expansion) -> Self {
        let one = Expansion::of(1.0);
        let high = Expansion::of(e.quotient(&one));
        let low = Expansion::of(e.sub(&high).quotient(&one));
        Self(high.add(&low))
    }

    fn get(&self) -> f64 {
        self.0.quotient(&Expansion::of(1.0))
    }

    fn add(&self, o: &Self) -> Self {
        Self::rounded(&self.0.add(&o.0))
    }

    fn sub(&self, o: &Self) -> Self {
        Self::rounded(&self.0.sub(&o.0))
    }

    fn mul(&self, o: &Self) -> Self {
        Self::rounded(&self.0.mul(&o.0))
    }

    /// `self / o`, `o` not none: the double nearest, and the double nearest what it leaves.
    fn over(&self, o: &Self) -> Self {
        let high = Expansion::of(self.0.quotient(&o.0));
        let left = self.0.sub(&high.mul(&o.0));
        Self(high.add(&Expansion::of(left.quotient(&o.0))))
    }

    /// The root, by one step of Newton's from the double's; none of none or less.
    fn root(&self) -> Self {
        if self.0.sign() <= 0 {
            return Self::of(0.0);
        }
        let near = Expansion::of(self.get().sqrt());
        let left = self.0.sub(&near.mul(&near));
        Self(near.add(&Expansion::of(left.quotient(&near.add(&near)))))
    }

    fn most(self, o: Self) -> Self {
        if self.0.sub(&o.0).sign() < 0 { o } else { self }
    }
}

/// The sine of `angle` and one less its cosine: their series at the angle halved to 1/16 or
/// less (to the 21st power, what is left out under `2^-150`), then doubled back.
fn sine_and_versine(angle: f64) -> (Fine, Fine) {
    let (mut a, mut halvings) = (angle, 0);
    while a.abs() > 0.0625 {
        a *= 0.5;
        halvings += 1;
    }
    let (one, a) = (Fine::of(1.0), Fine::of(a));
    let square = a.mul(&a);
    let next = |s: &Fine, m: i32| one.sub(&square.mul(s).over(&Fine::of(f64::from(m * (m + 1)))));
    let (mut s, mut v) = (one.clone(), one.clone());
    for k in (1..=10).rev() {
        s = next(&s, 2 * k);
        v = next(&v, 2 * k + 1);
    }
    let mut sine = a.mul(&s);
    let mut versine = square.mul(&v).mul(&Fine::of(0.5));
    for _ in 0..halvings {
        let half = sine.mul(&one.sub(&versine));
        versine = sine.mul(&sine).mul(&Fine::of(2.0));
        sine = half.add(&half);
    }
    (sine, versine)
}

/// A vector of [`Fine`] numbers.
#[derive(Clone, Debug)]
struct V([Fine; 3]);

impl V {
    fn of(v: Vec3) -> Self {
        Self([v.x, v.y, v.z].map(Fine::of))
    }

    /// `to - from`, exactly.
    fn between(from: Point3, to: Point3) -> Self {
        Self(
            [(to.x, from.x), (to.y, from.y), (to.z, from.z)]
                .map(|(a, b)| Fine(Expansion::difference(a, b))),
        )
    }

    fn with(&self, o: &Self, f: impl Fn(&Fine, &Fine) -> Fine) -> Self {
        let ([a, b, c], [d, e, g]) = (&self.0, &o.0);
        Self([f(a, d), f(b, e), f(c, g)])
    }

    fn add(&self, o: &Self) -> Self {
        self.with(o, Fine::add)
    }

    fn sub(&self, o: &Self) -> Self {
        self.with(o, Fine::sub)
    }

    fn times(&self, s: &Fine) -> Self {
        Self(self.0.each_ref().map(|c| c.mul(s)))
    }

    fn dot(&self, o: &Self) -> Fine {
        let [a, b, c] = self.with(o, Fine::mul).0;
        a.add(&b).add(&c)
    }

    fn cross(&self, o: &Self) -> Self {
        let ([a, b, c], [d, e, f]) = (&self.0, &o.0);
        let minor = |p: &Fine, q: &Fine, r: &Fine, s: &Fine| p.mul(q).sub(&r.mul(s));
        Self([minor(b, f, c, e), minor(c, d, a, f), minor(a, e, b, d)])
    }

    fn length(&self) -> Fine {
        self.dot(self).root()
    }

    /// Of length one; `None` for no length.
    fn unit(&self) -> Option<Self> {
        let l = self.length();
        (l.0.sign() > 0).then(|| Self(self.0.each_ref().map(|c| c.over(&l))))
    }

    /// Turned about the unit `k` by the angle of this sine and versine.
    fn turned(&self, k: &Self, (sine, versine): &(Fine, Fine)) -> Self {
        let across = k.cross(self);
        self.add(&across.times(sine))
            .add(&k.cross(&across).times(versine))
    }
}

/// The unit normal of the plane halving the joint of the unit tangents `a` and `b`, along the
/// path; `None` where they all but double back.
fn halving(a: &V, b: &V) -> Option<V> {
    let sum = a.add(b);
    (sum.length().get() > LEAST).then(|| sum.unit())?
}

/// The unit tangents at a piece's two ends; `None` for a helix or a piece without one.
fn tangents(p: &Piece) -> Option<[V; 2]> {
    match *p {
        Piece::Line { from, to } => {
            let d = V::between(from, to).unit()?;
            Some([d.clone(), d])
        }
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } => {
            let k = V::of(axis.as_vec()).unit()?;
            let t = k.cross(&V::between(centre, start)).unit()?;
            let end = t.turned(&k, &sine_and_versine(angle));
            Some([t, end])
        }
        Piece::Helix { .. } => None,
    }
}

/// Where a piece starts, as stored.
fn start_of(p: &Piece) -> Point3 {
    match *p {
        Piece::Line { from, .. } => from,
        Piece::Arc { start, .. } | Piece::Helix { start, .. } => start,
    }
}

/// The section: the profile's outer loop on two unit axes square to each other, and its plane's
/// origin from the path.
#[derive(Clone, Debug)]
struct Axes {
    x: V,
    y: V,
    off: V,
}

impl Axes {
    fn of(off: V, x: Vec3, y: Vec3) -> Option<Self> {
        let x = V::of(x).unit()?;
        let y = V::of(y);
        let y = y.sub(&x.times(&x.dot(&y))).unit()?;
        Some(Self { x, y, off })
    }

    /// This section set square to the unit tangent `t` on the path, as a run past a cut corner
    /// is framed: `x` made square to it, `y` across the two.
    fn squared(&self, t: &V) -> Option<Self> {
        let x = self.x.sub(&t.times(&self.x.dot(t))).unit()?;
        let y = t.cross(&x);
        Some(Self {
            x,
            y,
            off: V::of(Vec3::ZERO),
        })
    }

    fn each(&self, f: impl Fn(&V) -> V) -> Self {
        Self {
            x: f(&self.x),
            y: f(&self.y),
            off: f(&self.off),
        }
    }

    /// Turned with the path at a corner from the unit tangent `a` to `b`, about `a x b`.
    fn round_corner(&self, a: &V, b: &V) -> Option<Self> {
        let c = a.cross(b);
        let sum = Fine::of(1.0).add(&a.dot(b));
        (sum.get() > LEAST * LEAST / 2.0).then(|| {
            let by = Fine::of(1.0).over(&sum);
            self.each(|v| {
                let across = c.cross(v);
                v.add(&across).add(&c.cross(&across).times(&by))
            })
        })
    }

    /// How far the section reaches along `w`. A free-form curve's reach is a bound above it.
    fn reach(&self, outer: &[Segment], w: &V) -> Option<Fine> {
        let (u, v) = (self.x.dot(w), self.y.dot(w));
        let along = |p: &Point2| Fine::of(p.x).mul(&u).add(&Fine::of(p.y).mul(&v));
        let at = Vec2::new(u.get(), v.get());
        let length = u.mul(&u).add(&v.mul(&v)).root();
        let mut most: Option<Fine> = None;
        let mut take = |h: Fine| {
            most = Some(match most.take() {
                Some(m) => m.most(h),
                None => h,
            });
        };
        for s in outer {
            take(along(&s.start()));
            take(along(&s.end()));
            match *s {
                Segment::Line { .. } => {}
                Segment::Circle { centre, radius, .. } => {
                    take(along(&centre).add(&Fine::of(radius).mul(&length)));
                }
                Segment::Arc { centre, start, .. } => {
                    let peak = fmath::atan2(at.y, at.x);
                    if length.0.sign() > 0 && arc2(s).is_some_and(|g| within(peak, g.a0, g.sweep)) {
                        let side = |a, b| Fine(Expansion::difference(a, b));
                        let (a, b) = (side(start.x, centre.x), side(start.y, centre.y));
                        let radius = a.mul(&a).add(&b.mul(&b)).root();
                        take(along(&centre).add(&radius.mul(&length)));
                    }
                }
                Segment::Ellipse {
                    centre,
                    major,
                    ratio,
                    start,
                    end,
                    sense,
                } => {
                    // over the two half axes: `a cos t + b sin t`, greatest at `t = atan2(b, a)`
                    let a = along(&Point2::new(major.x, major.y));
                    let b = along(&Point2::new(-major.y, major.x)).mul(&Fine::of(ratio));
                    let turn = |p: Point2| {
                        let q = p - centre;
                        fmath::atan2(major.x * q.y - major.y * q.x, ratio * major.dot(q))
                    };
                    let (from, to) = match sense {
                        scx_num::frame::Sense::Forward => (turn(start), turn(end)),
                        scx_num::frame::Sense::Reversed => (turn(end), turn(start)),
                    };
                    let sweep = (to - from).rem_euclid(core::f64::consts::TAU);
                    let height = a.mul(&a).add(&b.mul(&b)).root();
                    if height.0.sign() > 0 && within(fmath::atan2(b.get(), a.get()), from, sweep) {
                        take(along(&centre).add(&height));
                    }
                }
                _ => {
                    let one = core::slice::from_ref(s);
                    let zone = 8.0 * f64::EPSILON * farthest(one) * at.length().max(1.0);
                    let bound = reach(one, (at.x, at.y), zone);
                    if !bound.is_finite() {
                        return None;
                    }
                    take(Fine::of(bound));
                }
            }
        }
        // the profile's plane is placed on the path to the zone only, and the runs past the
        // first on the path itself: the farther of the two
        most.map(|m| m.add(&self.off.dot(w).most(Fine::of(0.0))))
    }
}

/// A piece of the path as swept: itself, the section at its start, and the unit normals of the
/// planes halving its joints, at its start and its end; `None` at a free end, where the sweep
/// ends on the section as it stands, leaning or square.
#[derive(Clone, Debug)]
struct Swept {
    piece: Piece,
    axes: Axes,
    ends: [Option<V>; 2],
}

impl Swept {
    /// Whether the section, its path point standing off the plane of unit normal `n` by the sum
    /// of `parts`, goes on along the unit `d` to the end's plane of unit normal `k` through that
    /// point past the plane: each of its points goes furthest there, and its height is linear in
    /// the point, so the greatest is the section's reach. `true` where it runs along the end's
    /// plane.
    fn past(axes: &Axes, outer: &[Segment], parts: &[Fine], (d, k): (&V, &V), n: &V) -> bool {
        let dk = d.dot(k);
        if dk.get().abs() <= LEAST {
            return true;
        }
        // the direction whose reach is the height gained
        let w = n.sub(&k.times(&d.dot(n).over(&dk)));
        Self::over(axes, outer, parts, &w)
    }

    /// Whether the heights `parts` and the section's reach along `w` come to more than a touch:
    /// than the last place of the greatest of them (module docs).
    fn over(axes: &Axes, outer: &[Segment], parts: &[Fine], w: &V) -> bool {
        let Some(reach) = axes.reach(outer, w) else {
            return true;
        };
        let mut greatest = reach.get().abs();
        let mut height = reach;
        for part in parts {
            greatest = greatest.max(part.get().abs());
            height = height.add(part);
        }
        // a height that is no number is told of nothing
        let height = height.get();
        height.is_nan() || height > f64::EPSILON * greatest
    }

    /// What a section off square to its arc may stand over the heights [`Swept::reaches`] reads.
    /// The frames let it lean by `1e-8`; a point `b` along the unit tangent `t` and `a` out from
    /// the axis along the unit `e` goes round at `hypot(a, b)`, over `a` by at most `b^2 / 2 a`,
    /// and by at most `b`. `None` where it has no bound.
    fn leaning(&self, outer: &[Segment], t: &V, (e, radius): (&V, &Fine)) -> Option<Fine> {
        let back = |v: &V| v.times(&Fine::of(-1.0));
        let b = self
            .axes
            .reach(outer, t)?
            .most(self.axes.reach(outer, &back(t))?);
        let least = radius.sub(&self.axes.reach(outer, &back(e))?);
        let twice = least.add(&least);
        if twice.get() <= b.get() {
            return Some(b);
        }
        Some(b.mul(&b).over(&twice))
    }

    /// Whether the sweep goes past the plane through `at` with the unit normal `n` by more than
    /// a touch.
    ///
    /// A line's sweep is furthest at one of its two ends: on a joint's plane ([`Swept::past`]),
    /// or at a free end on the section where it stands. Round an arc a point of the section
    /// goes up and down with the cosine of its own turn from the plane's normal, so it is
    /// highest at an end of the arc, or where it passes the normal or its opposite. The section
    /// is asked at both ends as it stands, and where the path's own point passes them as if it
    /// were square to the arc, when its reach is convex in that cosine and so greatest there.
    /// What it leans moves a point's turn from the path's, and the point's distance from the
    /// axis: both within [`Swept::leaning`], charged at the ends too, since a point may pass the
    /// normal just inside an end that the path's point has not come to. The arc's straight way
    /// on to a corner's plane is a line's end; what that plane takes off the arc's inner side is
    /// not taken off here, so there the answer may be `true` for a sweep just short of the plane.
    fn reaches(&self, outer: &[Segment], at: Point3, n: &V) -> bool {
        let Some([t0, t1]) = tangents(&self.piece) else {
            return true;
        };
        let [k0, k1] = &self.ends;
        match self.piece {
            Piece::Line { from, to } => [(from, k0), (to, k1)].into_iter().any(|(e, k)| {
                let parts = [V::between(at, e).dot(n)];
                match k {
                    Some(k) => Self::past(&self.axes, outer, &parts, (&t0, k), n),
                    None => Self::over(&self.axes, outer, &parts, n),
                }
            }),
            Piece::Arc {
                centre,
                axis,
                start,
                angle,
            } => {
                let Some(k) = V::of(axis.as_vec()).unit() else {
                    return true;
                };
                let (middle, arm) = (V::between(at, centre), V::between(centre, start));
                // the arm along the axis, none but for the rounding of the places, and square to it
                let along = k.times(&k.dot(&arm));
                let Some(e) = arm.sub(&along).unit() else {
                    return true;
                };
                let radius = arm.dot(&e);
                let Some(lean) = self.leaning(outer, &t0, (&e, &radius)) else {
                    return true;
                };
                let middle = middle.dot(n);
                let turn = sine_and_versine(angle);
                let end = self.axes.each(|v| v.turned(&k, &turn));
                let start = [V::between(at, start).dot(n)];
                let stop = [middle.clone(), arm.turned(&k, &turn).dot(n)];
                for (axes, parts, t, plane) in [
                    (&self.axes, &start[..], &t0, k0),
                    (&end, &stop[..], &t1, k1),
                ] {
                    let leant: Vec<Fine> = parts.iter().chain([&lean]).cloned().collect();
                    if Self::over(axes, outer, &leant, n)
                        || plane
                            .as_ref()
                            .is_some_and(|plane| Self::past(axes, outer, parts, (t, plane), n))
                    {
                        return true;
                    }
                }
                // the plane's normal, up or down, as the arm passes it
                let Some(up) = n.sub(&k.times(&k.dot(n))).unit() else {
                    return false;
                };
                let middle = middle.add(&along.dot(n));
                [1.0, -1.0].into_iter().any(|side| {
                    let up = up.times(&Fine::of(side));
                    let phi = fmath::atan2(up.dot(&t0).get(), up.dot(&e).get());
                    if angle < core::f64::consts::TAU && !within(phi, 0.0, angle) {
                        return false;
                    }
                    let ahead = k.cross(&up);
                    let axes = self.axes.each(|v| {
                        up.times(&v.dot(&e))
                            .add(&k.times(&v.dot(&k)))
                            .add(&ahead.times(&v.dot(&t0)))
                    });
                    let parts = [middle.clone(), up.dot(n).mul(&radius), lean.clone()];
                    Self::over(&axes, outer, &parts, n)
                })
            }
            Piece::Helix { .. } => true,
        }
    }
}

/// A path as its corners are asked: its pieces, each with whether it starts at a corner (the
/// first with whether a closed path turns one as it closes), whether the path closes on itself
/// and may be cut where it does, and the profile's outer loop with its plane's origin and axes.
pub(super) struct Route<'a> {
    pieces: Vec<(Piece, bool)>,
    closed: bool,
    cut_at_close: bool,
    outer: &'a [Segment],
    plane: (Point3, Vec3, Vec3),
}

impl<'a> Route<'a> {
    /// `path`, `closed` or not, swept by the profile of outer loop `outer` in `plane`.
    ///
    /// [`Path::joints`] tells no corner before the first piece. A run on through the close is
    /// swept along its pieces end to end ([`Path::alike`]), so the closing joint is a corner
    /// there by the path's own rule, and it is a cut one, where a run starts square to the
    /// path, by the frames' (`super::cornered`'s `cuts`): a path read smooth for how far its
    /// profile reaches ([`Path::reaching`]) may be cut there and turn nothing.
    pub(super) fn of(
        path: &Path,
        closed: bool,
        outer: &'a [Segment],
        plane: (Point3, Vec3, Vec3),
    ) -> Self {
        let mut pieces: Vec<(Piece, bool)> =
            path.joints().map(|(p, _, c)| (*p, c.is_some())).collect();
        let kink = || {
            let (first, last) = (pieces.first()?.0.tangents()?, pieces.last()?.0.tangents()?);
            Some((last.1.as_vec() - first.0.as_vec()).length())
        };
        // a piece without tangents is told of nothing ([`Route::reaches`])
        let kink = if closed { kink().unwrap_or(0.0) } else { 0.0 };
        if let Some(first) = pieces.first_mut() {
            first.1 = kink > path.smooth();
        }
        Self {
            pieces,
            closed,
            cut_at_close: kink > G1_TANGENTS,
            outer,
            plane,
        }
    }

    fn piece(&self, i: usize) -> Option<&Piece> {
        self.pieces.get(i).map(|p| &p.0)
    }

    fn before(&self, i: usize) -> Option<usize> {
        i.checked_sub(1)
            .or_else(|| (self.closed).then(|| self.pieces.len() - 1))
    }

    fn after(&self, i: usize) -> Option<usize> {
        (i + 1 < self.pieces.len())
            .then_some(i + 1)
            .or_else(|| self.closed.then_some(0))
    }

    /// The section `axes` at the start of piece `from`, carried `steps` pieces on along the path
    /// (round a closed one), as its frames are ([`crate::frames`]): turned with each arc, and
    /// about each corner's own axis.
    fn carried(&self, mut axes: Axes, from: usize, steps: usize) -> Option<Axes> {
        let mut at = from;
        for _ in 0..steps {
            let p = self.piece(at)?;
            if let Piece::Arc { axis, angle, .. } = p {
                let k = V::of(axis.as_vec()).unit()?;
                let turn = sine_and_versine(*angle);
                axes = axes.each(|v| v.turned(&k, &turn));
            }
            let next = self.after(at)?;
            let (q, corner) = self.pieces.get(next)?;
            if *corner {
                axes = axes.round_corner(&tangents(p)?[1], &tangents(q)?[0])?;
            }
            at = next;
        }
        Some(axes)
    }

    /// The section the profile's plane carries to the start of piece `i`.
    fn drawn(&self, i: usize) -> Option<Axes> {
        let (origin, x, y) = self.plane;
        let first = self.piece(0)?;
        self.carried(Axes::of(V::between(start_of(first), origin), x, y)?, 0, i)
    }

    /// Every section piece `i` may be swept with: a run past a cut corner is framed square to
    /// its first tangent, its lean gone, and a run no corner is cut before, or a chain set
    /// tilted, keeps the drawn one. Which corners are cut is settled only after this is asked
    /// (the runs may be planned again), so each corner the piece's run may start at counts, and
    /// the drawn section with them, a closed path's close with the other corners. Before an open
    /// path's first corner it is the drawn one alone.
    fn sections(&self, i: usize) -> Option<Vec<Axes>> {
        let n = self.pieces.len();
        let mut out = vec![self.drawn(i)?];
        for (j, (p, corner)) in self.pieces.iter().enumerate() {
            let cut = if j == 0 { self.cut_at_close } else { *corner };
            if !cut || (j > i && !self.closed) {
                continue;
            }
            let framed = self.drawn(j)?.squared(&tangents(p)?[0])?;
            let steps = if j <= i { i - j } else { i + n - j };
            out.push(self.carried(framed, j, steps)?);
        }
        Some(out)
    }

    /// Piece `i` swept with each of its [`Route::sections`].
    fn swept(&self, i: usize) -> Option<Vec<Swept>> {
        let piece = *self.piece(i)?;
        let [t0, t1] = tangents(&piece)?;
        let start = match self.before(i) {
            Some(j) => Some(halving(&tangents(self.piece(j)?)?[1], &t0)?),
            None => None,
        };
        let end = match self.after(i) {
            Some(j) => Some(halving(&t1, &tangents(self.piece(j)?)?[0])?),
            None => None,
        };
        let with = |axes| Swept {
            piece,
            axes,
            ends: [start.clone(), end.clone()],
        };
        Some(self.sections(i)?.into_iter().map(with).collect())
    }

    /// Whether piece `i`'s sweep goes past the mitre plane of the joint before piece `joint`
    /// (`ahead`: on the side the path goes on to) by more than a touch, or is not told from it
    /// (module docs).
    pub(super) fn reaches(&self, i: usize, joint: usize, ahead: bool) -> bool {
        // past this a square is no double
        let tame = |p: Point3| [p.x, p.y, p.z].iter().all(|c| c.abs() < 1e100);
        let stored = |(p, _): &(Piece, bool)| match *p {
            Piece::Line { from, to } => tame(from) && tame(to),
            Piece::Arc { centre, start, .. } => tame(centre) && tame(start),
            Piece::Helix { .. } => false,
        };
        let asked = || -> Option<bool> {
            let next = self.piece(joint)?;
            let last = tangents(self.piece(self.before(joint)?)?)?;
            let n = halving(&last[1], &tangents(next)?[0])?;
            let n = if ahead { n } else { n.times(&Fine::of(-1.0)) };
            let at = start_of(next);
            Some(self.swept(i)?.iter().any(|s| s.reaches(self.outer, at, &n)))
        };
        !self.pieces.iter().all(stored) || asked().unwrap_or(true)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use core::f64::consts::{FRAC_PI_2, SQRT_2, TAU};

    use scx_num::frame::Sense;
    use scx_num::vector3d::UnitVec3;

    use super::*;

    fn unit(x: f64, y: f64, z: f64) -> V {
        V::of(Vec3::new(x, y, z)).unit().unwrap()
    }

    fn disc(r: f64) -> [Segment; 1] {
        [Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)]
    }

    fn axes(x: Vec3, y: Vec3) -> Axes {
        Axes::of(V::of(Vec3::ZERO), x, y).unwrap()
    }

    /// The line `from` to `to` along x, its section on y and z, ending square but for `last`.
    fn line(from: Point3, to: Point3, last: V) -> Swept {
        Swept {
            piece: Piece::Line { from, to },
            axes: axes(Vec3::Y, Vec3::Z),
            ends: [Some(unit(1.0, 0.0, 0.0)), Some(last)],
        }
    }

    /// A quarter turn about z from (100, 0, 0) to (0, 100, 0), and on to the plane of normal
    /// `last` through its end, asked of the plane through `at` with the normal `n`: all of it
    /// moved by `shift`.
    fn bend_reaches(outer: &[Segment], last: V, (at, n): (Point3, &V), shift: Vec3) -> bool {
        Swept {
            piece: Piece::Arc {
                centre: Point3::ORIGIN + shift,
                axis: UnitVec3::Z,
                start: Point3::new(100.0, 0.0, 0.0) + shift,
                angle: FRAC_PI_2,
            },
            axes: axes(Vec3::X, Vec3::Z),
            ends: [None, Some(last)],
        }
        .reaches(outer, at + shift, n)
    }

    /// Where a part stands: drawn, and 65,536 mm along x, along z, and along all three.
    const PLACES: [Vec3; 4] = [
        Vec3::ZERO,
        Vec3::new(65536.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 65536.0),
        Vec3::new(65536.0, -65536.0, 65536.0),
    ];

    /// The sine and versine to twice a double's digits: the square's identity, the double's own
    /// answers, and `pi / 2` as stored, short of a right angle by 6.123233995736766e-17.
    #[test]
    fn a_turn_is_read_past_a_double_s_digits() {
        for angle in [1e-9, 0.7, FRAC_PI_2, 3.0, TAU, 40.0] {
            let (sine, versine) = sine_and_versine(angle);
            let cosine = Fine::of(1.0).sub(&versine);
            let (s, c) = fmath::sin_cos(angle);
            assert!((sine.get() - s).abs() <= f64::EPSILON, "{angle}");
            assert!((cosine.get() - c).abs() <= f64::EPSILON, "{angle}");
            let off = sine
                .mul(&sine)
                .add(&cosine.mul(&cosine))
                .sub(&Fine::of(1.0));
            assert!(off.get().abs() < 1e-28, "{angle} {}", off.get());
        }
        let cosine = Fine::of(1.0).sub(&sine_and_versine(FRAC_PI_2).1).get();
        assert!(
            (cosine - 6.123_233_995_736_766e-17).abs() < 1e-28,
            "{cosine}"
        );
    }

    /// The line (0, 0, 0) to (100, 0, 0) and the mitre plane `y + z = 50` of the corner at
    /// (150, 0, 50). The disc of `50 sqrt 2` touches it, one of a hair more goes past by half
    /// that, and does so wherever the part stands: 65,536 mm along the line (the review's 1225F)
    /// and along the plane (its 1226Q, 2.5e-10 past, where the rounding of the places'
    /// coordinates was charged though every difference of them is exact).
    #[test]
    fn a_line_reaches_a_plane_past_the_touch_wherever_it_stands() {
        let n = unit(0.0, 1.0, 1.0);
        for shift in PLACES {
            for (more, reaches) in [
                (1e-9, true),
                (5e-10, true),
                (1e-12, true),
                (0.0, false),
                (-1e-12, false),
                (-1e-9, false),
            ] {
                let outer = disc(25.0 * SQRT_2 + more / 2.0);
                let [from, to, at] = [[0.0, 0.0, 0.0], [100.0, 0.0, 0.0], [150.0, 0.0, 50.0]]
                    .map(|[x, y, z]| Point3::new(x, y, z) + shift);
                for (from, to) in [(from, to), (to, from)] {
                    assert_eq!(
                        line(from, to, unit(1.0, 0.0, 0.0)).reaches(&outer, at, &n),
                        reaches,
                        "{shift:?} {more}"
                    );
                }
            }
        }
    }

    /// How far the line runs on is no part of its height over a plane along it (the review's
    /// 1230P): begun 4,096 mm back, whole or drawn in two, the disc a hair past the touch is
    /// past it, and the disc of `50 sqrt 2` touches.
    #[test]
    fn a_long_line_s_touch_is_the_short_one_s() {
        let n = unit(0.0, 1.0, 1.0);
        let on = |x: f64| Point3::new(x, 0.0, 0.0);
        let mut wrong = Vec::new();
        for shift in PLACES {
            for (from, to) in [(-4096.0, 100.0), (-4096.0, 0.0), (0.0, 100.0)] {
                for (more, reaches) in [(1e-12, true), (0.0, false), (-1e-12, false)] {
                    let outer = disc(25.0 * SQRT_2 + more / 2.0);
                    let at = Point3::new(150.0, 0.0, 50.0) + shift;
                    for (from, to) in [(from, to), (to, from)] {
                        let swept = line(on(from) + shift, on(to) + shift, unit(1.0, 0.0, 0.0));
                        if swept.reaches(&outer, at, &n) != reaches {
                            wrong.push((shift, from, to, more));
                        }
                    }
                }
            }
        }
        assert!(wrong.is_empty(), "{wrong:?}");
    }

    /// At a free end the section stands as it leans, not square to the path (the review's
    /// 1230P): the bend's start is passed by the lean's sine of the disc's radius, `1.6e-7` over
    /// the two axes, where the section squared reaches 120. The same at the far end, and at a
    /// line's two ends. Leaning the other way the section falls short by as much.
    #[test]
    fn a_leaning_section_reaches_past_a_free_end() {
        const LEAN: f64 = 8e-9;
        let mut wrong = Vec::new();
        for (lean, past, reaches) in [
            (LEAN, 8e-8, true),
            (LEAN, 1.59e-7, true),
            (LEAN, 1.61e-7, false),
            (-LEAN, 8e-8, false),
            (-LEAN, -1.59e-7, false),
            (-LEAN, -1.61e-7, true),
        ] {
            let (sin, cos) = fmath::sin_cos(lean);
            let (far, square) = (120.0 + past, Vec3::Z);
            let bend = |x: Vec3| Swept {
                piece: Piece::Arc {
                    centre: Point3::ORIGIN,
                    axis: UnitVec3::Z,
                    start: Point3::new(100.0, 0.0, 0.0),
                    angle: FRAC_PI_2,
                },
                axes: axes(x, square),
                ends: [None, None],
            };
            let straight = |x: Vec3| Swept {
                piece: Piece::Line {
                    from: Point3::ORIGIN,
                    to: Point3::new(100.0, 0.0, 0.0),
                },
                axes: axes(x, square),
                ends: [None, None],
            };
            for (what, swept, at, n) in [
                (
                    "bend's start",
                    bend(Vec3::new(cos, -sin, 0.0)),
                    Point3::new(far, 0.0, 0.0),
                    unit(1.0, -1.0, 0.0),
                ),
                (
                    "bend's end",
                    bend(Vec3::new(cos, sin, 0.0)),
                    Point3::new(0.0, far, 0.0),
                    unit(-1.0, 1.0, 0.0),
                ),
                (
                    "line's end",
                    straight(Vec3::new(sin, cos, 0.0)),
                    Point3::new(far, 0.0, 0.0),
                    unit(1.0, 1.0, 0.0),
                ),
                (
                    "line's start",
                    straight(Vec3::new(-sin, cos, 0.0)),
                    Point3::new(100.0 - far, 0.0, 0.0),
                    unit(-1.0, 1.0, 0.0),
                ),
            ] {
                if swept.reaches(&disc(20.0), at, &n) != reaches {
                    wrong.push((what, lean, past));
                }
            }
        }
        assert!(wrong.is_empty(), "{wrong:?}");
    }

    /// An end's plane that all but holds the line, `2^-17` from it: the disc of 20 runs on
    /// `20 * 2^17` past the line's end, and the plane there is told to that length's rounding.
    #[test]
    fn a_line_s_long_way_on_reaches_a_plane_past_the_touch() {
        let on = 20.0 * 131_072.0;
        let last = unit(1.0 / 131_072.0, 1.0, 0.0);
        let (from, to) = (Point3::ORIGIN, Point3::new(100.0, 0.0, 0.0));
        for shift in PLACES {
            for (past, reaches) in [(1e-8, true), (0.0, false), (-1e-8, false)] {
                let at = Point3::new(100.0 + on - past, 0.0, 0.0) + shift;
                let swept = line(from + shift, to + shift, last.clone());
                assert_eq!(
                    swept.reaches(&disc(20.0), at, &unit(1.0, 0.0, 0.0)),
                    reaches,
                    "{past} {shift:?}"
                );
            }
        }
        // along the line, no way on ends: it reaches
        let along = line(from, to, unit(1e-7, 1.0, 0.0));
        assert!(along.reaches(
            &disc(20.0),
            Point3::new(1e30, 0.0, 0.0),
            &unit(1.0, 0.0, 0.0)
        ));
    }

    /// The greatest height lies between the arc's ends (the review's 1222xL), for a disc and for
    /// a square alike. Its farthest point goes round at 120, so a plane square to the turn's
    /// radius at `phi` is passed by 120 less its distance, whatever `phi`.
    #[test]
    fn a_bend_over_the_plane_between_its_ends_reaches_it() {
        let corners = [(-20.0, -20.0), (20.0, -20.0), (20.0, 20.0), (-20.0, 20.0)]
            .map(|(x, y)| Point2::new(x, y));
        let square: Vec<Segment> = corners
            .iter()
            .zip(corners.iter().cycle().skip(1))
            .map(|(&a, &b)| Segment::line(a, b))
            .collect();
        for i in 1..200 {
            let phi = f64::from(i) * FRAC_PI_2 / 200.0;
            let (sin, cos) = fmath::sin_cos(phi);
            let n = unit(cos, sin, 0.0);
            // moved along the axis: any other way rounds the plane's own place
            for shift in [Vec3::ZERO, Vec3::new(0.0, 0.0, 65536.0)] {
                for (past, reaches) in [(1e-9, true), (0.0, false), (-1e-9, false)] {
                    let at = Point3::ORIGIN + Vec3::new(cos, sin, 0.0) * (120.0 - past);
                    for outer in [&disc(20.0)[..], &square] {
                        assert_eq!(
                            bend_reaches(outer, unit(-1.0, 0.0, 0.0), (at, &n), shift),
                            reaches,
                            "{phi} {past} {shift:?}"
                        );
                    }
                }
            }
        }
    }

    /// The bend goes on straight past its end, or back past its start, to a mitre plane there:
    /// its inner side runs on by the disc's radius, to 20 past the axis, where the bend itself
    /// stays short of it.
    #[test]
    fn a_bend_s_straight_ways_on_reach_a_plane_past_the_touch() {
        for shift in PLACES {
            for (past, reaches) in [(1e-9, true), (0.0, false), (-1e-9, false)] {
                let at = Point3::new(past - 20.0, 0.0, 0.0);
                let last = unit(-1.0, 1.0, 0.0);
                let n = unit(-1.0, 0.0, 0.0);
                assert_eq!(
                    bend_reaches(&disc(20.0), last, (at, &n), shift),
                    reaches,
                    "end {past} {shift:?}"
                );
                let back = Swept {
                    piece: Piece::Arc {
                        centre: Point3::ORIGIN + shift,
                        axis: UnitVec3::Z,
                        start: Point3::new(100.0, 0.0, 0.0) + shift,
                        angle: FRAC_PI_2,
                    },
                    axes: axes(Vec3::X, Vec3::Z),
                    ends: [Some(unit(-1.0, 1.0, 0.0)), None],
                };
                let at = Point3::new(0.0, past - 20.0, 0.0) + shift;
                assert_eq!(
                    back.reaches(&disc(20.0), at, &unit(0.0, -1.0, 0.0)),
                    reaches,
                    "start {past} {shift:?}"
                );
            }
        }
    }

    /// A section leaning `1e-8` off square, as the frames let it: a touch between the bend's ends
    /// stays one, and where the section comes to the bend's axis what the lean may add is kept.
    #[test]
    fn a_leaning_section_s_touch_is_told_from_its_lean() {
        let (sin, cos) = fmath::sin_cos(1e-8);
        let n = unit(1.0, 1.0, 0.0);
        let half = Vec3::new(1.0, 1.0, 0.0) * (0.5 * SQRT_2);
        let bend = Swept {
            piece: Piece::Arc {
                centre: Point3::ORIGIN,
                axis: UnitVec3::Z,
                start: Point3::new(100.0, 0.0, 0.0),
                angle: FRAC_PI_2,
            },
            axes: axes(Vec3::new(cos, sin, 0.0), Vec3::Z),
            ends: [None, None],
        };
        for (r, past, reaches) in [
            (20.0, 1e-9, true),
            (20.0, 0.0, false),
            (20.0, -1e-9, false),
            // to the axis: a lean of 1e-6 is allowed for, and no more
            (100.0, -1e-7, true),
            (100.0, -1e-5, false),
        ] {
            let at = Point3::ORIGIN + half * (100.0 + r - past);
            assert_eq!(bend.reaches(&disc(r), at, &n), reaches, "{r} {past}");
        }
    }

    /// The plane square to the bend's axis: one height all round.
    #[test]
    fn a_bend_along_the_plane_is_told_from_its_one_height() {
        for (past, reaches) in [(1e-10, true), (0.0, false), (-1e-10, false)] {
            let at = Point3::new(0.0, 0.0, 20.0 - past);
            let (last, n) = (unit(-1.0, 0.0, 0.0), unit(0.0, 0.0, 1.0));
            assert_eq!(
                bend_reaches(&disc(20.0), last, (at, &n), Vec3::ZERO),
                reaches,
                "{past}"
            );
        }
    }

    /// An ellipse of 20 by 10 touching with its long axis, and turned a quarter with its short.
    #[test]
    fn a_touch_of_an_ellipse_is_told() {
        let (low, high) = (Point2::new(0.0, -10.0), Point2::new(0.0, 10.0));
        let oval = [[low, high], [high, low]].map(|ends| {
            Segment::ellipse(
                Point2::new(0.0, 0.0),
                Vec2::new(20.0, 0.0),
                0.5,
                ends,
                Sense::Forward,
            )
        });
        let swept = line(
            Point3::ORIGIN,
            Point3::new(100.0, 0.0, 0.0),
            unit(1.0, 0.0, 0.0),
        );
        for (past, reaches) in [(1e-9, true), (0.0, false), (-1e-9, false)] {
            let (wide, tall) = (
                Point3::new(0.0, 20.0 - past, 0.0),
                Point3::new(0.0, 0.0, 10.0 - past),
            );
            let (y, z) = (unit(0.0, 1.0, 0.0), unit(0.0, 0.0, 1.0));
            assert_eq!(swept.reaches(&oval, wide, &y), reaches, "wide {past}");
            assert_eq!(swept.reaches(&oval, tall, &z), reaches, "tall {past}");
        }
    }

    /// A run past a cut corner is framed square to its first tangent, so its section stands
    /// otherwise than the drawn one carried there (the review's 1233B). The disc of 20 leans
    /// 8e-9 at the first line's start; past the corner at the origin the path comes round to a
    /// free end whose rim is `past` short of the corner's plane `x + y = 0`. Carried, the rim
    /// moves by 1.6e-7 toward the plane or off it by the lean's sign; framed square it does not.
    #[test]
    fn a_run_past_a_corner_is_asked_as_it_is_framed() {
        for lean in [8e-9, -8e-9] {
            let (sin, cos) = fmath::sin_cos(lean);
            // the rim over the plane by 8e-8 as framed; short of it by 2e-7 however it stands
            for (end, reaches) in [(-23.000_000_08, true), (-22.999_999_8, false)] {
                let pieces = round_to(end);
                let outer = disc(20.0);
                let plane = (start_of(&pieces[0]), Vec3::new(cos, sin, 0.0), -Vec3::Z);
                let route = Route::of(&path(&pieces), false, &outer, plane);
                assert_eq!(route.reaches(4, 1, false), reaches, "{lean} {end}");
                // the first run keeps its lean alone, the last has both
                assert_eq!(route.sections(0).unwrap().len(), 1);
                let [drawn, framed] = &route.sections(4).unwrap()[..] else {
                    panic!("two sections");
                };
                let along = |a: &Axes| a.x.dot(&unit(-1.0, 0.0, 0.0)).get();
                assert!((along(drawn).abs() - 8e-9).abs() < 1e-15, "{lean}");
                assert!(along(framed).abs() < 1e-15, "{lean}");
            }
        }
    }

    /// Up y to a square corner at the origin, along x and round by two bends of radius 21, and
    /// back along x at `y = 43` to `end`.
    fn round_to(end: f64) -> [Piece; 5] {
        use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4};
        let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
        let half = 21.0 * FRAC_1_SQRT_2;
        let (a, b) = (at(half, 21.0 - half), at(1.0 + half, 22.0 - half));
        let arc = |centre, start, angle| Piece::Arc {
            centre,
            axis: UnitVec3::Z,
            start,
            angle,
        };
        [
            Piece::Line {
                from: at(0.0, -100.0),
                to: Point3::ORIGIN,
            },
            arc(at(0.0, 21.0), Point3::ORIGIN, FRAC_PI_4),
            Piece::Line { from: a, to: b },
            arc(at(1.0, 22.0), b, 3.0 * FRAC_PI_4),
            Piece::Line {
                from: at(1.0, 43.0),
                to: at(end, 43.0),
            },
        ]
    }

    fn path(pieces: &[Piece]) -> Path {
        Path::new(pieces, scx_brep::Document::default().resolution()).unwrap()
    }

    /// A rectangle of half sizes 14 and 1 along its plane's axes.
    fn bar() -> [Segment; 4] {
        let at = [(-14.0, -1.0), (14.0, -1.0), (14.0, 1.0), (-14.0, 1.0)];
        core::array::from_fn(|i| {
            let p = |(x, y)| Point2::new(x, y);
            Segment::line(p(at[i]), p(at[(i + 1) % 4]))
        })
    }

    /// The review's 1234V: out along x, a step up y, a quarter bend about -y into z, and home by
    /// lines. The way round turns the section by a quarter of a turn about x, y to z.
    fn home_by_lines() -> [Piece; 7] {
        let at = Point3::new;
        let line = |from, to| Piece::Line { from, to };
        let (o, a, b) = (Point3::ORIGIN, at(100.0, 0.0, 0.0), at(100.0, 16.0, 0.0));
        let (c, d) = (at(70.0, 16.0, 30.0), at(0.0, 16.0, 30.0));
        let (e, f) = (at(0.0, -100.0, 30.0), at(0.0, -100.0, 0.0));
        [
            line(o, a),
            line(a, b),
            Piece::Arc {
                centre: at(70.0, 16.0, 0.0),
                axis: -UnitVec3::Y,
                start: b,
                angle: FRAC_PI_2,
            },
            line(c, d),
            line(d, e),
            line(e, f),
            line(f, o),
        ]
    }

    /// A run that goes on through the close of a closed path turns there as at any corner. Drawn
    /// at the origin the bar reaches `sqrt 2` along `y + z`, and at most `15 / sqrt 2` turned any
    /// way but its own: the run past the corner before the bend comes home over the closing corner
    /// with it at `14 sqrt 2`, past that corner's mitre plane `y + z = 16`. It is the same sweep
    /// whichever piece the path is started at.
    #[test]
    fn a_run_through_the_close_turns_there() {
        let pieces = home_by_lines();
        let half = core::f64::consts::FRAC_1_SQRT_2;
        let outer = bar();
        // on the first line where the run past the bend's corner has not come round yet, and a way
        // round before: a path started past the bend sweeps that run from the plane it starts on
        let drawn = |x, y| Route::of(&path(&pieces), true, &outer, (Point3::ORIGIN, x, y));
        let now = drawn(Vec3::new(0.0, half, -half), Vec3::new(0.0, half, half));
        let before = drawn(Vec3::new(0.0, -half, -half), Vec3::new(0.0, half, -half));
        let up = unit(0.0, half, half);
        let along = |a: &Axes| a.reach(&outer, &up).unwrap().get() * 2.0_f64.sqrt();
        assert!((along(&now.drawn(0).unwrap()) - 2.0_f64.sqrt()).abs() < 1e-13);
        let mut wrong = Vec::new();
        for s in 0..7 {
            let there = if s < 3 { &now } else { &before }.drawn(s).unwrap();
            let vec = |v: &V| Vec3::new(v.0[0].get(), v.0[1].get(), v.0[2].get());
            let mut turned = pieces;
            turned.rotate_left(s);
            let plane = (start_of(&turned[0]), vec(&there.x), vec(&there.y));
            let route = Route::of(&path(&turned), true, &outer, plane);
            let (first, bend) = ((7 - s) % 7, (9 - s) % 7);
            let most = route
                .sections(first)
                .unwrap()
                .iter()
                .map(along)
                .fold(0.0, f64::max);
            if (most - 14.0 * 2.0_f64.sqrt()).abs() > 1e-12 || !route.reaches(first, bend, true) {
                wrong.push((s, most));
            }
        }
        assert!(wrong.is_empty(), "{wrong:?}");
    }

    /// Where a closed path's closing corner may be cut a run starts at it, framed square to the
    /// path like any other: the section leaning 8e-9 at the start of a bend is asked squared
    /// there too, on that bend and carried past it. By the frames' rule for a cut, and by the
    /// path's own for a turn: a kink of 1e-7 in a path read smooth to 1e-6 is cut and turns
    /// nothing.
    #[test]
    fn a_run_from_the_close_is_framed_square_there() {
        let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
        let line = |from, to| Piece::Line { from, to };
        // a half turn from the origin, up to (0, 100), and home, square to it or 1e-7 off it
        let round = |back: f64| {
            [
                Piece::Arc {
                    centre: at(0.0, 50.0),
                    axis: UnitVec3::Z,
                    start: Point3::ORIGIN,
                    angle: core::f64::consts::PI,
                },
                line(at(0.0, 100.0), at(-100.0, 100.0)),
                line(at(-100.0, 100.0), at(-100.0, back)),
                line(at(-100.0, back), Point3::ORIGIN),
            ]
        };
        let (sin, cos) = fmath::sin_cos(8e-9);
        let plane = (Point3::ORIGIN, Vec3::new(sin, cos, 0.0), Vec3::Z);
        let outer = disc(5.0);
        let res = scx_brep::Document::default().resolution();
        // the closing joint: a corner, one the path reads smooth, none
        for (back, turns, cut) in [
            (-50.0, true, true),
            (1e-5, false, true),
            (0.0, false, false),
        ] {
            let path = Path::with_smooth(&round(back), res, 1e-6).unwrap();
            let route = Route::of(&path, true, &outer, plane);
            assert_eq!(route.pieces[0].1, turns, "{back}");
            for i in 0..2 {
                let tangent = &tangents(&route.pieces[i].0).unwrap()[0];
                let lean = |a: &Axes| a.x.dot(tangent).get().abs();
                let sections = route.sections(i).unwrap();
                // the drawn one, the close's where it is cut, and the two corners' after
                assert_eq!(sections.len(), 3 + usize::from(cut), "{back} {i}");
                assert!((lean(&sections[0]) - 8e-9).abs() < 1e-15, "{back} {i}");
                if cut {
                    assert!(lean(&sections[1]) < 1e-15, "{back} {i}");
                }
            }
        }
    }

    /// The section carried round a path is the one the sweep's own frames place there.
    #[test]
    fn the_section_is_carried_as_the_path_s_frames_carry_it() {
        use crate::frames::{Stop, frames};
        let start = Point3::new(100.0, 0.0, 0.0);
        let pieces = [
            Piece::Line {
                from: Point3::ORIGIN,
                to: start,
            },
            Piece::Arc {
                centre: Point3::new(100.0, 0.0, 50.0),
                axis: -UnitVec3::Y,
                start,
                angle: FRAC_PI_2,
            },
            Piece::Line {
                from: Point3::new(150.0, 0.0, 50.0),
                to: Point3::new(140.0, 80.0, 70.0),
            },
            Piece::Line {
                from: Point3::new(140.0, 80.0, 70.0),
                to: Point3::new(100.0, 90.0, 0.0),
            },
        ];
        let path = path(&pieces);
        let outer = disc(5.0);
        let route = Route::of(&path, false, &outer, (Point3::ORIGIN, Vec3::Y, Vec3::Z));
        for (i, (_, f, _)) in path.joints().enumerate() {
            let st = frames(&path, &[Stop::At(f)]).unwrap()[0];
            let got = route.drawn(i).unwrap();
            for (v, from) in [(&got.x, Vec3::Y), (&got.y, Vec3::Z)] {
                let off = v.sub(&V::of(st.turn.apply(from))).length().get();
                assert!(off < 1e-14, "piece {i}: {off}");
            }
        }
    }
}
