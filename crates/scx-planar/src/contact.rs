// Written for solidcorex. Apache-2.0.
//! Contacts between two segments: proved apart, proved crossing, or neither (touching).
//!
//! Two segments are apart when their distance is proved above the resolution, away from
//! the joints they share. The distance between two segments is attained at an end of one
//! of them, at a point where they meet, or at an interior critical pair whose connecting
//! line is normal to both. Each of these is an *event* with an interval location, a
//! verdict on whether it lies inside both segments, and a verdict on whether its distance
//! is above the resolution; the pair is apart when every event is proved outside, proved
//! far, or (for a shared joint) proved within the joint's neighbourhood. A meeting point
//! proved inside both segments where the two proved cross transversally is a crossing.
//!
//! Lines decide by the exact orientation sign; arcs by intervals rounded outward. A whole
//! circle is an arc whose angular range holds every direction; its seam point stands for
//! both its ends, which is sound: the seam lies on the circle, so a test of it against the
//! other segment is a test of a point of the circle. An arc's
//! radius is the band between its two end distances, so a decision holds for every circle
//! the arc may stand for.

use scx_num::certified::Verdict;
use scx_num::frame::Sense;
use scx_num::tol::rounding_along;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;

use crate::cert::{IP, Iv, greater, not, or, orient};
use crate::segment::Segment;

/// A segment prepared for the tests: a line with its ends in lexicographic order, or an
/// arc taken counter-clockwise, so a pair's answer does not depend on how a loop runs.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Shape {
    Line(LineG),
    Arc(ArcG),
    /// An ellipse arc or a cubic, decided by subdivision ([`crate::general`]).
    General(Segment),
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct LineG {
    pub(crate) a: Point2,
    pub(crate) b: Point2,
    ia: IP,
    d: IP,
    len2: Iv,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct ArcG {
    pub(crate) c: Point2,
    pub(crate) s: Point2,
    pub(crate) e: Point2,
    ic: IP,
    u: IP,
    w: IP,
    uw: Iv,
    /// The radius band: every radius between the two end distances.
    pub(crate) r: Iv,
    /// The radius as it is given, for a whole circle; else the band.
    given: Iv,
    /// A whole circle: every direction is inside it, and `s` and `e` are its seam.
    pub(crate) full: bool,
}

/// How near two places are one: the resolution, and what the coordinates they are drawn in are known to.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Zone {
    res: f64,
    /// The largest coordinates, axis by axis, of the space the two stand in; zeros allow no rounding.
    at: [f64; 3],
    /// That space's directions of the outline's `x` and `y`.
    axes: [Vec3; 2],
    /// How far the axes may be turned from where they are given (rad).
    turned: f64,
    /// `at` and `axes` are the outline's own, not those of a body made of it.
    drawn: bool,
}

impl Zone {
    /// `res` itself, in every direction.
    pub(crate) const fn sharp(res: f64) -> Self {
        Self {
            res,
            at: [0.0; 3],
            axes: [Vec3::X, Vec3::Y],
            turned: 0.0,
            drawn: true,
        }
    }

    /// `self` for two segments that reach `x` and `y`, whose coordinates are rounded so far out.
    pub(crate) const fn known_to(self, [x, y]: [f64; 2]) -> Self {
        Self {
            at: [x, y, 0.0],
            ..self
        }
    }

    /// `self` for an outline put in space along `axes`, or up to `turned` off them, in a body that reaches `at`.
    pub(crate) const fn placed(self, axes: [Vec3; 2], turned: f64, at: [f64; 3]) -> Self {
        Self {
            at,
            axes,
            turned,
            drawn: false,
            ..self
        }
    }

    /// `self` at a place of a straight side that reaches no farther than `x` and `y`: how far out the side goes on to
    /// allows nothing here. For [`Self::known_to`] only.
    const fn near(&self, [x, y]: [f64; 2]) -> Self {
        let [a, b, c] = self.at;
        Self {
            at: [a.min(x), b.min(y), c],
            ..*self
        }
    }

    pub(crate) const fn res(&self) -> f64 {
        self.res
    }

    fn is_sharp(&self) -> bool {
        self.at == [0.0; 3]
    }

    /// The least distance at which two places parted along `n` are two: the resolution less the rounding of
    /// their copies along `n` ([`rounding_along`]), each axis for its own share. How far out a wall runs along
    /// itself allows it nothing. Where that rounding is no small part of the resolution, the resolution.
    pub(crate) fn along(&self, n: IP) -> Iv {
        self.less(n, 0.0)
    }

    /// [`Self::along`], less how far the band of a radius `r` leaves that open too: the radius of an arc is
    /// given by its two ends, and their coordinates round it in every direction, not in their own alone. No
    /// more of the band counts than that rounding could make.
    fn along_radii(&self, n: IP, r: &[Iv]) -> Iv {
        let most = self
            .rounding(Vec3::new(1.0, 0.0, 0.0))
            .max(self.rounding(Vec3::new(0.0, 1.0, 0.0)));
        let open: f64 = r.iter().map(|r| (r.0.hi - r.0.lo).min(most)).sum();
        self.less(n, open)
    }

    fn rounding(&self, n: Vec3) -> f64 {
        let [x, y] = self.axes;
        let off = rounding_along(x * n.x + y * n.y, self.at).mm();
        if self.turned == 0.0 {
            return off;
        }
        // Turning the direction by an angle takes no more than that share of the most any direction has.
        let far = Vec3::new(self.at[0], self.at[1], self.at[2]);
        off - self.turned * rounding_along(far, self.at).mm()
    }

    /// The directions of the outline in which a coordinate of its space counts for nothing: between two of them the
    /// rounding along the direction is no less than at one of the two.
    fn turns(&self) -> impl Iterator<Item = IP> {
        let [x, y] = self.axes;
        [(x.x, y.x), (x.y, y.y), (x.z, y.z)]
            .into_iter()
            .filter(|&(a, b)| a != 0.0 || b != 0.0)
            .flat_map(|(a, b)| [(-b, a), (b, -a)])
            .map(|(a, b)| IP::exact(Point2::new(a, b)))
    }

    fn less(&self, n: IP, open: f64) -> Iv {
        if self.is_sharp() {
            return Iv::exact(self.res);
        }
        let off = self.rounding(Vec3::new(n.x.0.mid(), n.y.0.mid(), 0.0)) + open;
        if off > 0.0 && 2.0 * off <= self.res / 16.0 {
            Iv::exact(self.res - off)
        } else {
            Iv::exact(self.res)
        }
    }
}

impl Zone {
    /// `self` at `t` of the line `l`, beside a place that reaches `by`: a line's place there is made of its two ends,
    /// each by its share.
    fn along_line(&self, l: &LineG, t: Iv, by: [f64; 2]) -> Self {
        let t = t.0.mid();
        if self.is_sharp() || !self.drawn || !t.is_finite() {
            return *self;
        }
        let t = t.clamp(0.0, 1.0);
        let at = |a: f64, b: f64, by: f64| ((1.0 - t) * a.abs() + t * b.abs()).max(by.abs());
        self.near([at(l.a.x, l.b.x, by[0]), at(l.a.y, l.b.y, by[1])])
    }

    /// `self` between two places.
    pub(crate) fn between(&self, p: IP, q: Point2) -> Self {
        if self.is_sharp() || !self.drawn {
            return *self;
        }
        self.near([
            p.x.0.mid().abs().max(q.x.abs()),
            p.y.0.mid().abs().max(q.y.abs()),
        ])
    }
}

impl Shape {
    pub(crate) fn new(seg: &Segment) -> Self {
        match *seg {
            Segment::Line { start, end } => {
                let (a, b) = if (start.x, start.y) <= (end.x, end.y) {
                    (start, end)
                } else {
                    (end, start)
                };
                let ia = IP::exact(a);
                let d = IP::exact(b).sub(ia);
                Self::Line(LineG {
                    a,
                    b,
                    ia,
                    d,
                    len2: d.norm2(),
                })
            }
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let (s, e) = match sense {
                    Sense::Forward => (start, end),
                    Sense::Reversed => (end, start),
                };
                let ic = IP::exact(centre);
                let u = IP::exact(s).sub(ic);
                let w = IP::exact(e).sub(ic);
                let r = u.norm2().sqrt().hull(w.norm2().sqrt());
                Self::Arc(ArcG {
                    c: centre,
                    s,
                    e,
                    ic,
                    u,
                    w,
                    uw: u.cross(w),
                    r,
                    given: r,
                    full: false,
                })
            }
            Segment::Circle { centre, radius, .. } => {
                // The seam is the circle's one point given as data; the band holds both the
                // radius and the seam's distance, which differ by its rounding.
                let s = seg.start();
                let ic = IP::exact(centre);
                let u = IP::exact(s).sub(ic);
                Self::Arc(ArcG {
                    c: centre,
                    s,
                    e: s,
                    ic,
                    u,
                    w: u,
                    uw: u.cross(u),
                    r: circle_band(radius, u),
                    given: Iv::exact(radius),
                    full: true,
                })
            }
            Segment::Ellipse { .. }
            | Segment::Cubic { .. }
            | Segment::Conic { .. }
            | Segment::Bezier(_) => Self::General(*seg),
        }
    }

    pub(crate) fn ends(&self) -> [Point2; 2] {
        match self {
            Self::Line(l) => [l.a, l.b],
            Self::Arc(a) => [a.s, a.e],
            Self::General(g) => [g.start(), g.end()],
        }
    }

    /// A box holding every point the segment may stand for, grown by `pad` each way:
    /// `[x_lo, x_hi, y_lo, y_hi]`.
    pub(crate) fn bbox(&self, pad: f64) -> [f64; 4] {
        let [p, q] = self.ends();
        let mut b = match self {
            Self::General(g) => crate::general::bbox(g),
            _ => [p.x.min(q.x), p.x.max(q.x), p.y.min(q.y), p.y.max(q.y)],
        };
        if let Self::Arc(a) = self {
            let r = a.r.hi();
            let axes = [
                (
                    IP::exact(Point2::new(1.0, 0.0)),
                    [a.c.x + r, a.c.x + r, a.c.y, a.c.y],
                ),
                (
                    IP::exact(Point2::new(-1.0, 0.0)),
                    [a.c.x - r, a.c.x - r, a.c.y, a.c.y],
                ),
                (
                    IP::exact(Point2::new(0.0, 1.0)),
                    [a.c.x, a.c.x, a.c.y + r, a.c.y + r],
                ),
                (
                    IP::exact(Point2::new(0.0, -1.0)),
                    [a.c.x, a.c.x, a.c.y - r, a.c.y - r],
                ),
            ];
            for (dir, ext) in axes {
                if a.contains_dir(dir) != Verdict::No {
                    b = [
                        b[0].min(ext[0]),
                        b[1].max(ext[1]),
                        b[2].min(ext[2]),
                        b[3].max(ext[3]),
                    ];
                }
            }
        }
        let scale = 1e-14 * (1.0 + b.iter().fold(0.0_f64, |m, v| m.max(v.abs())));
        let g = pad + scale;
        [b[0] - g, b[1] + g, b[2] - g, b[3] + g]
    }
}

impl ArcG {
    /// The radius to hold a distance from the circle against: under a zone that allows for rounding, a
    /// whole circle's own radius, which its seam point says no better.
    fn radius(&self, zone: &Zone) -> Iv {
        if zone.is_sharp() { self.r } else { self.given }
    }

    /// The direction `q` from the centre lies strictly inside the arc's angular range.
    pub(crate) fn contains_dir(&self, q: IP) -> Verdict {
        if self.full {
            return Verdict::Yes;
        }
        let a = self.u.cross(q).pos();
        let b = q.cross(self.w).pos();
        let minor = a.and(b);
        let major = or(a, b);
        match self.uw.pos() {
            Verdict::Yes => minor,
            _ if self.uw.neg_sign() == Verdict::Yes => major,
            // A half circle (or not decided between): both forms agree off its diameter.
            _ if minor == major => minor,
            _ => Verdict::Undecided,
        }
    }

    /// The direction `q` from the centre is proved to lie past both ends of the arc: one along an end is not.
    fn leaves_out(&self, q: IP) -> bool {
        let a = self.u.cross(q).neg_sign() == Verdict::Yes;
        let b = q.cross(self.w).neg_sign() == Verdict::Yes;
        let minor = self.uw.pos() == Verdict::Yes;
        !self.full && if minor { a || b } else { a && b }
    }

    /// A direction from the centre strictly inside the arc.
    ///
    /// The quarter turn from the start is inside any arc of more than a quarter
    /// turn, and is used when the ends are proved more than a quarter turn apart:
    /// the sum of the unit ends cancels near a half circle and cannot be signed.
    fn mid_dir(&self) -> IP {
        if self.full || self.u.dot(self.w).neg_sign() == Verdict::Yes {
            return self.u.perp();
        }
        let uh = self.u.scale(Iv::exact(1.0).div(self.u.norm2().sqrt()));
        let wh = self.w.scale(Iv::exact(1.0).div(self.w.norm2().sqrt()));
        if self.uw.pos() == Verdict::Yes {
            uh.add(wh)
        } else if self.uw.neg_sign() == Verdict::Yes {
            uh.add(wh).neg()
        } else {
            self.u.perp()
        }
    }
}

/// The stored radius and the distance to the seam can differ by rounding.
fn circle_band(radius: f64, to_seam: IP) -> Iv {
    Iv::exact(radius).hull(to_seam.norm2().sqrt())
}

/// A whole circle's seam is both ends and every direction is inside
/// its angular range. Reuse the squared distance for the winding test.
pub(crate) fn circle_position(
    p: IP,
    seam: Point2,
    centre: Point2,
    radius: f64,
    res: Iv,
) -> Option<Verdict> {
    let c = IP::exact(centre);
    let at = IP::exact(seam);
    let band = circle_band(radius, at.sub(c));
    let d2 = p.sub(c).norm2();
    if greater(p.sub(at).norm2(), res.sq()) != Verdict::Yes
        || radial_far(d2, band, res) != Verdict::Yes
    {
        return None;
    }
    Some(greater(Iv::exact(radius).sq(), d2))
}

/// Whether the point `p` is proved farther than `zone` from the segment.
pub(crate) fn point_apart(p: IP, s: &Shape, zone: &Zone) -> Verdict {
    let past = |q: Point2| {
        let v = p.sub(IP::exact(q));
        greater(v.norm2(), zone.between(p, q).along(v).sq())
    };
    match s {
        Shape::Line(l) => {
            let m = p.sub(l.ia);
            let ends = past(l.a).and(past(l.b));
            let t = m.dot(l.d);
            let outside = or(t.neg_sign(), greater(t, l.len2));
            let here = zone.along_line(l, t.div(l.len2), [p.x.0.mid(), p.y.0.mid()]);
            let perp = greater(m.cross(l.d).sq(), here.along(l.d.perp()).sq() * l.len2);
            ends.and(or(perp, outside))
        }
        Shape::Arc(a) => {
            let ends = past(a.s).and(past(a.e));
            let q = p.sub(a.ic);
            let r = a.radius(zone);
            let far = radial_far(q.norm2(), r, zone.along_radii(q, &[r]));
            ends.and(or(far, not(a.contains_dir(q))))
        }
        Shape::General(g) => crate::general::point_apart(p, g, zone),
    }
}

/// As [`point_apart`], but a straight side can stand exactly one resolution
/// from the other side. Only a point about that far off needs the exact comparison:
/// the rounding that comparison allows is under a sixteenth of `res`.
pub(crate) fn point_clear(p: Point2, s: &Shape, res: f64) -> bool {
    let apart = |r: f64| point_apart(IP::exact(p), s, &Zone::sharp(r)) == Verdict::Yes;
    let Shape::Line(l) = s else {
        return apart(res);
    };
    apart(res) || (apart(0.9 * res) && crate::cert::clear_of_line(p, l.a, l.b, res))
}

/// `|sqrt(rho2) - r| > res` for every radius `r` in the band.
fn radial_far(rho2: Iv, r: Iv, res: Iv) -> Verdict {
    let outside = greater(rho2, (r + res).sq());
    let inner = r - res;
    let inside = inner.pos().and(greater(inner.sq(), rho2));
    or(outside, inside)
}

/// What two segments do to each other.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum Contact {
    /// Proved more than the resolution apart, away from shared joints.
    Apart,
    /// Not proved apart, and not proved to cross.
    Touching,
    /// Proved to cross transversally at a point interior to both.
    Crossing,
}

/// The running verdict over a pair's events.
struct Acc<'a> {
    joints: &'a [Point2],
    rho2: Iv,
    apart: Verdict,
    crossing: bool,
}

impl Acc<'_> {
    /// An event at `at`, inside both segments by `inside`, its distance above the
    /// resolution by `far`; `crosses` when the segments are proved transversal there.
    fn event(&mut self, inside: Verdict, far: Verdict, at: IP, crosses: bool) {
        if inside == Verdict::No || self.at_joint(at) {
            return;
        }
        if crosses && inside == Verdict::Yes {
            self.crossing = true;
        } else {
            self.apart = self.apart.and(far);
        }
    }

    fn at_joint(&self, at: IP) -> bool {
        self.joints
            .iter()
            .any(|j| greater(self.rho2, at.sub(IP::exact(*j)).norm2()) == Verdict::Yes)
    }

    /// The ends of `of` that are not shared joints, against `other`.
    fn ends(&mut self, of: &Shape, other: &Shape, zone: &Zone) {
        for p in of.ends() {
            if !self.joints.contains(&p) {
                self.apart = self.apart.and(point_apart(IP::exact(p), other, zone));
            }
        }
    }

    fn contact(&self) -> Contact {
        if self.crossing {
            Contact::Crossing
        } else if self.apart == Verdict::Yes {
            Contact::Apart
        } else {
            Contact::Touching
        }
    }
}

/// How far from a joint of curves of radius up to `r` (0 for lines) the joint is ambiguous
/// at the resolution `res`: `4 sqrt(r res) + 4 res`, an arc staying within `res` of its
/// tangent for `sqrt(2 r res)`. Events this near a shared joint belong to it ([`contact`]),
/// and pieces leaving a vertex are ordered by where they go past it (the trace's
/// `leave_same_way`).
pub(crate) fn joint_reach(r: f64, res: f64) -> f64 {
    4.0 * (r * res).sqrt() + 4.0 * res
}

/// The contact between `a` and `b`, which share exactly the points `joints` as joints
/// (empty unless adjacent in a loop). Events within `rho` of a shared joint belong to the
/// joint: `rho = 4 sqrt(R res) + 4 res` for the larger radius `R` in the pair, the reach of
/// a tangent joint's ambiguity (an arc stays within `res` of its tangent for
/// `sqrt(2 R res)`).
pub(crate) fn contact(a: &Shape, b: &Shape, joints: &[Point2], zone: &Zone) -> Contact {
    if matches!(a, Shape::General(_)) || matches!(b, Shape::General(_)) {
        return crate::general::contact(a, b, joints, zone);
    }
    let rmax = [a, b]
        .iter()
        .map(|s| match s {
            Shape::Arc(g) => g.r.hi(),
            _ => 0.0,
        })
        .fold(0.0_f64, f64::max);
    let rho = joint_reach(rmax, zone.res());
    let mut acc = Acc {
        joints,
        rho2: Iv::exact(rho * rho),
        apart: Verdict::Yes,
        crossing: false,
    };
    match (a, b) {
        (Shape::Line(l), Shape::Line(m)) => line_line(l, m, &mut acc),
        (Shape::Line(l), Shape::Arc(c)) | (Shape::Arc(c), Shape::Line(l)) => {
            line_arc(l, c, zone, &mut acc);
        }
        (Shape::Arc(p), Shape::Arc(q)) => {
            if arc_arc(p, q, zone, &mut acc) {
                return Contact::Apart;
            }
        }
        (Shape::General(_), _) | (_, Shape::General(_)) => return Contact::Touching,
    }
    if acc.crossing {
        return Contact::Crossing;
    }
    acc.ends(a, b, zone);
    acc.ends(b, a, zone);
    acc.contact()
}

/// Two lines meet at most once unless collinear; a proper crossing is decided exactly, and
/// any other meeting puts an end of one on the other, which the end tests see.
fn line_line(l: &LineG, m: &LineG, acc: &mut Acc<'_>) {
    let o1 = orient(l.a, l.b, m.a);
    let o2 = orient(l.a, l.b, m.b);
    let o3 = orient(m.a, m.b, l.a);
    let o4 = orient(m.a, m.b, l.b);
    if o1 * o2 < 0 && o3 * o4 < 0 {
        acc.crossing = true;
    }
}

fn in_unit(t: Iv) -> Verdict {
    t.pos().and((Iv::exact(1.0) - t).pos())
}

fn line_arc(l: &LineG, c: &ArcG, zone: &Zone, acc: &mut Acc<'_>) {
    let m = l.ia.sub(c.ic);
    let b = m.dot(l.d);
    let cr = l.d.cross(m);
    let cr2 = cr.sq();
    let disc = l.len2 * c.r.sq() - cr2;
    // Where the line meets the circle.
    if disc.hi() >= 0.0 {
        let root = disc.sqrt();
        let secant = disc.pos() == Verdict::Yes;
        for t in [(-b - root).div(l.len2), (-b + root).div(l.len2)] {
            let x = l.ia.add(l.d.scale(t));
            let inside = in_unit(t).and(c.contains_dir(x.sub(c.ic)));
            acc.event(inside, Verdict::No, x, secant);
        }
    }
    // The foot of the centre on the line: the critical pair.
    let t = (-b).div(l.len2);
    let f = l.ia.add(l.d.scale(t));
    let inside = in_unit(t).and(c.contains_dir(f.sub(c.ic)));
    let r = c.radius(zone);
    // the arc's own numbers count wherever on it the line comes near
    let b = Shape::Arc(*c).bbox(0.0);
    let by = [b[0].abs().max(b[1].abs()), b[2].abs().max(b[3].abs())];
    let res = zone.along_line(l, t, by).along_radii(l.d.perp(), &[r]);
    let out = greater(cr2, l.len2 * (r + res).sq());
    let inner = r - res;
    let within = inner.pos().and(greater(l.len2 * inner.sq(), cr2));
    acc.event(inside, or(out, within), f, false);
}

/// The directions among which two arcs about one centre are parted along the one whose coordinates are known
/// best: the axes ([`Zone::turns`]) and the ends of both that neither is proved to leave out. Between two of them
/// the rounding along the direction is no less than at one of the two.
fn shared_dirs(p: &ArcG, q: &ArcG, zone: &Zone) -> impl Iterator<Item = IP> {
    let (p, q) = (*p, *q);
    zone.turns()
        .chain([p.u, p.w, q.u, q.w])
        .filter(move |&n| !p.leaves_out(n) && !q.leaves_out(n))
}

/// The events of two arcs; `true` when they are proved apart outright (concentric, radii
/// more than the resolution apart).
fn arc_arc(p: &ArcG, q: &ArcG, zone: &Zone, acc: &mut Acc<'_>) -> bool {
    let v = IP::exact(q.c).sub(p.ic);
    let d2 = v.norm2();
    let d = d2.sqrt();
    // Centres within the resolution are one centre (PF1451: the quarters of a circle read
    // from a rational NURBS put their centres a rounding apart, where the crossing of the
    // two circles below is undecided everywhere). Moving `q` onto `p`'s centre moves each
    // of its points by `d`, so the concentric test holds at the band `res + d`; equal
    // centres are `d = 0`.
    // Least along the line of centres; elsewhere the radii alone part them.
    let radii = [p.radius(zone), q.radius(zone)];
    if p.c == q.c || greater(Iv::exact(zone.res()).sq(), d2) == Verdict::Yes {
        let dr = radii[0] - radii[1];
        let past = |band: Iv| or(greater(dr, band), greater(-dr, band));
        let apart = |zone: Iv| past(zone + Iv::exact(d.hi()));
        let far = if zone.is_sharp() {
            apart(Iv::exact(zone.res()))
        } else {
            // perf: the directions both have, only for a pair found touching.
            let least = shared_dirs(p, q, zone).map(|n| zone.along_radii(n, &radii).hi());
            // none: only their ends come near, and those are asked for themselves
            let least = least.reduce(f64::max).unwrap_or_else(|| zone.res());
            let least = past(Iv::exact(least));
            if p.c == q.c {
                least
            } else {
                least.and(apart(zone.along_radii(v, &radii)))
            }
        };
        if far == Verdict::Yes {
            return true;
        }
        // Concentric: the distance is least where the ranges overlap; an overlap without
        // an end of one inside the other is the same or the complementary range, which an
        // interior direction of each tells apart.
        for (of, inside) in [(q, p), (p, q)] {
            let dir = of.mid_dir();
            let at = of.ic.add(dir.scale(of.r.div(dir.norm2().sqrt())));
            acc.event(inside.contains_dir(dir), far, at, false);
        }
        return false;
    }
    let (r1, r2) = (p.r, q.r);
    let k = d2 + r1.sq() - r2.sq();
    let disc = Iv::exact(4.0) * r1.sq() * d2 - k.sq();
    if disc.hi() >= 0.0 {
        let two_d2 = Iv::exact(2.0) * d2;
        let along = v.scale(k.div(two_d2));
        let root = disc.sqrt().div(two_d2);
        let secant = disc.pos() == Verdict::Yes;
        for side in [v.perp().scale(root), v.perp().scale(root).neg()] {
            let x = p.ic.add(along).add(side);
            let inside = p.contains_dir(x.sub(p.ic)).and(q.contains_dir(x.sub(q.ic)));
            acc.event(inside, Verdict::No, x, secant);
        }
    }
    // The critical pairs on the line of centres.
    let res = zone.along_radii(v, &radii);
    let (w1, w2) = (radii[0], radii[1]);
    for s1 in [1.0, -1.0] {
        for s2 in [1.0, -1.0] {
            let (k1, k2) = (Iv::exact(s1), Iv::exact(s2));
            let inside = p.contains_dir(v.scale(k1)).and(q.contains_dir(v.scale(k2)));
            let gap = d + k2 * w2 - k1 * w1;
            let far = or(greater(gap, res), greater(-gap, res));
            let at = p.ic.add(v.scale((k1 * r1).div(d)));
            acc.event(inside, far, at, false);
        }
    }
    false
}
