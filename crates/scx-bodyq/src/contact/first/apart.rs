// Written for solidcorex. Apache-2.0.
//! How far two parts of two boundaries are proved apart over a span of the way ([`apart`]).
//!
//! Each bound is a separation that holds at every place of the span at once: along a direction,
//! where the two parts' ranges stay clear of each other however the one moves ([`Pose::sweep`]);
//! along the three axes of a body, for the parts' boxes; and across an axis that the one part keeps
//! its distance from. A part that moves across a direction loses nothing along it, so a ball that
//! rolls along a wall is proved clear of it over the whole way at once.

use scx_brep::{EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath::hypot;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::super::{
    Of, Part, Piece, ROUND, band, box_gap, no_inner_least, on_domain_end, part_reach, past_steps,
    range, scale,
};
use super::travel::{Pose, Sweep, Travel, box_range};

/// Two bounds that differ by less than this share of their sizes say the same.
const SAME: f64 = 1e-9;

/// The share of the width of two parts that the bound between them is likely to gain by cutting.
const LIKELY: f64 = 1.0 / 16.0;

/// Two parts, one of each boundary.
#[derive(Clone, Copy)]
pub(super) struct Pair<'a> {
    pub(super) a: Part<'a>,
    pub(super) b: Part<'a>,
    /// How far the trims that a piece of an edge stands for may stand off it, on both sides
    /// together.
    pub(super) off: f64,
    /// The face whose boundary a piece of an edge stands for.
    pub(super) via: [Option<FaceId>; 2],
    /// The direction between the nearest points found of the pair this one is cut from.
    pub(super) line: Option<Vec3>,
}

/// The two bodies over a span of the way: the second as the first sees it move, and the first as
/// the second does.
pub(super) struct Span<'t> {
    way: &'t Travel,
    pub(super) b: Pose,
    pub(super) a: Pose,
}

impl<'t> Span<'t> {
    /// The places `from` to `to` of `way`, whose way back is `back`.
    pub(super) fn new(way: &'t Travel, back: &Travel, [from, to]: [f64; 2], size: f64) -> Self {
        let m = 0.5 * (from + to);
        let h = (m - from).max(to - m);
        Self {
            way,
            b: Pose::new(way, m, h, size),
            a: Pose::new(back, m, h, size),
        }
    }
}

/// How far apart a pair is proved.
#[derive(Debug, Clone, Copy)]
pub(super) struct Apart {
    /// At every place of the span.
    pub(super) all: f64,
    /// At the middle of the span.
    pub(super) mid: f64,
    /// How wide each of the two parts is along the direction that says the most: what cutting it
    /// may still gain.
    pub(super) wide: [f64; 2],
}

impl Apart {
    /// Of a pair nothing is proved of.
    pub(super) fn unknown(pair: &Pair<'_>) -> Self {
        Self {
            all: 0.0,
            mid: 0.0,
            wide: [size(&pair.a.bx()), size(&pair.b.bx())],
        }
    }

    /// How wide the two parts are together.
    pub(super) fn width(&self) -> f64 {
        let [a, b] = self.wide;
        a + b
    }

    /// About how far apart the parts are at the middle.
    pub(super) fn likely(&self) -> f64 {
        self.mid.max(0.0) + LIKELY * self.width()
    }

    /// Takes in another bound of the same pair, less `off`. Of two that say the same the one that
    /// reads the parts as narrower stands.
    fn take(&mut self, other: &Self, off: f64) {
        let less = |lo: f64| lo - off * (1.0 + ROUND);
        self.mid = self.mid.max(less(other.mid));
        let all = less(other.all);
        let same = SAME * other.width().max(self.all.abs());
        if all >= self.all - same && other.width() < self.width() {
            self.wide = other.wide;
        }
        self.all = self.all.max(all);
    }
}

/// What of a pair the boxes and the directions find.
pub(super) enum Look {
    /// They are proved this far apart.
    Apart(Apart),
    /// No point inside the face the first (the second) part is a cell of is nearest to the other
    /// part at any place of the span: the face's edges stand for it.
    Aside(usize),
    /// No point inside the first face or edge is nearest to one inside the second: the ends of the
    /// one against the other stand for the pair, and the ends of the other against the one, which
    /// are a face's edges and an edge's vertices.
    Ends,
}

/// What a pair may be proved by.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum By {
    /// Its bounds alone.
    Bounds,
    /// These, or the face's edges where the boundaries are proved apart at the place at hand.
    Place,
    /// These, or the faces' edges where the boundaries are proved apart up to the start of the
    /// span ([`no_two_insides`]).
    Way,
}

/// How far the pair is proved apart over `span`. Bounds are read until one is past `enough`. `hint`
/// is a direction along which the bodies were nearest before. `None` where the numbers are not
/// finite.
pub(super) fn look(
    pair: &Pair<'_>,
    span: &Span<'_>,
    enough: f64,
    hint: Option<Vec3>,
    by: By,
) -> Option<Look> {
    let (a, b) = (&pair.a, &pair.b);
    let (ba, bb) = (a.bx(), b.bx());
    let (arm_a, arm_b) = (span.way.arm(&ba), span.way.arm(&bb));
    let less = |lo: f64| lo - pair.off * (1.0 + ROUND);
    // the boxes, along the axes of the one body and of the other
    let [mid_b, all_b] = span.b.boxes(&bb, arm_b)?;
    let (wide_a, wide_b) = (size(&ba), size(&bb));
    // (boxes that meet leave it open how deep the parts may lie in each other, and a direction
    // says it)
    let boxed = |a: &Extent3d, b: &Extent3d| match box_gap(a, b) {
        g if g > 0.0 => less(g),
        _ => -(wide_a + wide_b),
    };
    let mut best = Apart {
        all: boxed(&ba, &all_b),
        mid: boxed(&ba, &mid_b),
        wide: [wide_a, wide_b],
    };
    if best.all > enough {
        return Some(Look::Apart(best));
    }
    let [mid_a, all_a] = span.a.boxes(&ba, arm_a)?;
    if !span.b.is_shift() {
        best.all = best.all.max(boxed(&all_a, &bb));
        best.mid = best.mid.max(boxed(&mid_a, &bb));
        if best.all > enough {
            return Some(Look::Apart(best));
        }
    }
    if let Part::Cell(c) = a
        && by != By::Bounds
        && no_inner_least(c, &all_b)
    {
        return Some(Look::Aside(0));
    }
    if let Part::Cell(c) = b
        && by != By::Bounds
        && no_inner_least(c, &all_a)
    {
        return Some(Look::Aside(1));
    }
    if by == By::Way && pair.off == 0.0 && no_two_insides(a, b, &span.b) {
        return Some(Look::Ends);
    }
    let turned = across(b, a, &span.b).map(|g| {
        let [b, a] = g.wide;
        Apart { wide: [a, b], ..g }
    });
    for g in [across(a, b, &span.a), turned].into_iter().flatten() {
        best.take(&g, pair.off);
    }
    if best.all > enough {
        return Some(Look::Apart(best));
    }
    // along a direction: the line between the middles, and square to either part there
    let d = mid_b.mid() - ba.mid();
    let line = d.normalized().map(UnitVec3::as_vec);
    let square = |v: Option<Square>| match v? {
        Square::Normal(n) => Some(n),
        Square::Tangent(t) => (d - t * d.dot(t)).normalized().map(UnitVec3::as_vec),
    };
    let (sa, sb) = (squared(a), squared(b).map(|s| s.moved(&span.b)));
    let both = match (sa, sb) {
        (Some(Square::Tangent(s)), Some(Square::Tangent(t))) => {
            s.cross(t).normalized().map(UnitVec3::as_vec)
        }
        _ => None,
    };
    for n in [pair.line, hint, line, square(sa), square(sb), both]
        .into_iter()
        .flatten()
    {
        let Some(g) = along(a, b, span, n, arm_b) else {
            continue;
        };
        best.take(&g, pair.off);
        if best.all > enough {
            break;
        }
    }
    Some(Look::Apart(best))
}

/// `apart` with the bound along the unit `n` taken in: the line between two near points of the
/// pair, along which parts that lie beside each other are apart, where the normal of neither says
/// so.
pub(super) fn towards(pair: &Pair<'_>, span: &Span<'_>, n: Vec3, apart: &mut Apart) {
    let arm = span.way.arm(&pair.b.bx());
    if let Some(g) = along(&pair.a, &pair.b, span, n, arm) {
        apart.take(&g, pair.off);
    }
}

/// Whether no point inside the face or edge of `a` is nearest to one inside that of `b` at any
/// place of the span, nor is the first to meet one there.
///
/// Two such points could move freely in their faces, so the line between them is square to both,
/// and where two faces first meet inside both they touch: either way the normal of the one face is
/// square to the partials of the other. A pair where it is not to one of them, all over the two
/// cells and the span, is ruled out, however near the two are; and so is a cell and a piece of an
/// edge that runs through its face at a slant all along. (Faces that cross do so away from such
/// points too. They have met before, so this holds only while the way up to the span is proved
/// clear.) A cell on a bounded end of its surface's domain is not read, as in [`no_inner_least`].
fn no_two_insides(a: &Part<'_>, b: &Part<'_>, moves: &Pose) -> bool {
    let world = [Vec3::X, Vec3::Y, Vec3::Z];
    let (own_a, own_b) = (own_axes(a), own_axes(b));
    if own_a.is_none() && own_b.is_none() {
        return slanted(a, b, moves, world);
    }
    // (the normal of a round face is narrowest in the face's own axes: a cylinder that leans by a
    // little against another has its normals told apart from the other's axis there and in no
    // other)
    own_a.is_some_and(|axes| slanted(a, b, moves, axes))
        || own_b.is_some_and(|axes| slanted(a, b, moves, axes.map(|n| moves.direction(n))))
}

/// The directions of the frame that a cell's surface has.
fn own_axes(part: &Part<'_>) -> Option<[Vec3; 3]> {
    let Part::Cell(c) = part else { return None };
    let frame = match c.face.surface() {
        Surface::Plane(s) => s.frame(),
        Surface::Cylinder(s) => s.frame(),
        Surface::Cone(s) => s.frame(),
        Surface::Sphere(s) => s.frame(),
        Surface::Torus(s) => s.frame(),
        _ => return None,
    };
    Some([frame.x(), frame.y(), frame.z()].map(UnitVec3::as_vec))
}

/// Whether the normal of the one is nowhere square to a partial of the other, read along `axes`,
/// three unit vectors square to each other.
fn slanted(a: &Part<'_>, b: &Part<'_>, moves: &Pose, axes: [Vec3; 3]) -> bool {
    let (Some(a), Some(b)) = (runs(a, axes), runs(b, axes.map(|n| moves.back(n)))) else {
        return false;
    };
    // (the second's as they turn over the span)
    let lean = moves.turn().length() * moves.half() + 4.0 * ROUND;
    let turned = |d: Vec3<Ivl>| {
        let by = lean * (d.x.mag() + d.y.mag() + d.z.mag());
        d.map(|x| Ivl::new(x.lo - by, x.hi + by))
    };
    let across = |of: Runs, to: Runs| {
        let Runs(u, Some(v)) = of else { return false };
        let n = u.cross(v);
        let slants = |d: Vec3<Ivl>| {
            let k = n.dot(d);
            k.is_finite() && k.mig() > 0.0
        };
        slants(to.0) || to.1.is_some_and(slants)
    };
    let b = Runs(turned(b.0), b.1.map(turned));
    across(a, b) || across(b, a)
}

/// The partials of a cell, or the derivative along a piece, enclosed.
#[derive(Clone, Copy)]
struct Runs(Vec3<Ivl>, Option<Vec3<Ivl>>);

/// The [`Runs`] of a part along three directions.
fn runs(part: &Part<'_>, axes: [Vec3; 3]) -> Option<Runs> {
    match part {
        Part::Cell(c) if !on_domain_end(c) => {
            let over = past_steps(c);
            let [x, y, z] = axes.map(|n| c.face.surface().along(n, over.uv));
            let (x, y, z) = (x?, y?, z?);
            let u = |d| over.told(ParamAxis::U, d);
            let v = |d| over.told(ParamAxis::V, d);
            let du = Vec3::new(u(x.du), u(y.du), u(z.du));
            Some(Runs(du, Some(Vec3::new(v(x.dv), v(y.dv), v(z.dv)))))
        }
        // (a vertex has no way to go, so nothing is said of it)
        Part::Piece(Piece {
            span: Some((c, t0, t1)),
            of,
            ..
        }) if t0 < t1 => {
            // (as a cell's: a piece that ends on a corner of its curve is read past it)
            let end = match of {
                Of::Edge(e) => match e.shape() {
                    EdgeShape::Curve { interval, .. } => interval.max(),
                    EdgeShape::Collapsed => *t1,
                },
                Of::Probe(_, over) => over.max(),
            };
            let t1 = match c {
                Curve::Nurbs(n) if *t1 < end && n.knot_vector().multiplicity(*t1) >= n.degree() => {
                    t1.next_up()
                }
                _ => *t1,
            };
            let [d] = c.jet_over::<Ivl, 1>(Ivl::new(*t0, t1), Approach::Above).d;
            let [x, y, z] =
                axes.map(|n| d.x * Ivl::from(n.x) + d.y * Ivl::from(n.y) + d.z * Ivl::from(n.z));
            Some(Runs(Vec3::new(x, y, z), None))
        }
        _ => None,
    }
}

/// The diagonal of a box.
pub(super) fn size(b: &Extent3d) -> f64 {
    (b.max() - b.min()).length()
}

/// The range of `n . p` over a part, the narrowest of three: its own ([`range`]), its box's, which
/// is all a node of the face tree has, and that of the whole round it is of ([`round_about`]).
fn reach(part: &Part<'_>, n: Vec3) -> Option<Ivl> {
    let bx = box_range(&part.bx(), n);
    let own = range(part, n);
    let mut best = own.unwrap_or(bx);
    for r in [Some(bx), round_about(part, n)].into_iter().flatten() {
        let met = Ivl::new(best.lo.max(r.lo), best.hi.min(r.hi));
        if met.lo <= met.hi {
            best = met;
        }
    }
    best.is_finite().then_some(best)
}

/// The way `v` runs along the axis of a cylinder or a cone: against the frame's own `z` on a face of
/// reversed sense, as a bore's or a countersink's wall often is.
fn axis(frame: &Frame, sense: Sense) -> Vec3 {
    frame.z().as_vec() * sense.sign()
}

/// The range of `n . p` over the whole round that a part is of: its sphere, its torus, its circle,
/// or the stretch of its cylinder or cone between the ends of the cell. It is exact there, so a
/// cell that holds the furthest point along `n` needs no cutting, where its own range is wider by
/// the square of its size.
fn round_about(part: &Part<'_>, n: Vec3) -> Option<Ivl> {
    // (across the axis: how far a unit circle about it goes along `n`)
    let wide = |axis: Vec3| n.cross(axis).length();
    let about = |o: Point3, by: f64| {
        let (m, far) = (n.dot(o.to_vec()), o.to_vec().length() + by);
        let by = by + 4.0 * ROUND * far;
        Ivl::new(m - by, m + by)
    };
    let hull = |a: Ivl, b: Ivl| Ivl::new(a.lo.min(b.lo), a.hi.max(b.hi));
    match part {
        Part::Cell(c) => {
            let (v0, v1) = (c.uv.min().y, c.uv.max().y);
            let stretch = |frame: &Frame, sense: Sense, r: &dyn Fn(f64) -> f64| {
                let z = axis(frame, sense);
                let ring = |v: f64| about(frame.origin() + z * v, r(v).abs() * wide(z));
                hull(ring(v0), ring(v1))
            };
            match c.face.surface() {
                Surface::Sphere(s) => Some(about(s.frame().origin(), s.radius().mm() * n.length())),
                Surface::Cylinder(s) => Some(stretch(s.frame(), s.sense(), &|_| s.radius().mm())),
                Surface::Cone(s) => {
                    let r = |v: f64| s.radius().mm() + s.slope() * v;
                    Some(stretch(s.frame(), s.sense(), &r))
                }
                Surface::Torus(s) => {
                    let by =
                        s.major().mm() * wide(s.frame().z().as_vec()) + s.minor().mm() * n.length();
                    Some(about(s.frame().origin(), by))
                }
                _ => None,
            }
        }
        Part::Piece(Piece {
            span: Some((Curve::Circle(k), ..)),
            ..
        }) => {
            let by = k.radius().mm() * wide(k.frame().z().as_vec());
            Some(about(k.frame().origin(), by))
        }
        _ => None,
    }
}

/// How far apart the pair is along the unit `n`, whichever is further along it.
fn along(a: &Part<'_>, b: &Part<'_>, span: &Span<'_>, n: Vec3, arm: f64) -> Option<Apart> {
    let ra = reach(a, n)?;
    let Sweep { mid, all } = span.b.sweep(n, arm, |v| reach(b, v))?;
    let gap = |rb: Ivl| {
        let round = |x: f64, y: f64| x - y - ROUND * (x.abs() + y.abs());
        let g = round(rb.lo, ra.hi).max(round(ra.lo, rb.hi));
        // (the unit vector is one to a few roundings)
        g - ROUND * g.abs()
    };
    Some(Apart {
        all: gap(all),
        mid: gap(mid),
        wide: [ra.hi - ra.lo, mid.hi - mid.lo],
    })
}

/// How far apart the pair is across the axis or about the centre that `r` keeps its distance from
/// ([`band`], or a sphere's), `r` inside the other or about it. `r_moves` is how the part `r` moves
/// as the body of `x` sees it.
///
/// The distance of a point of `x` from the axis changes only as the axis itself slips across, seen
/// from the body of `x`: not at all where the body turns about that axis or slides along it. That
/// from a centre changes by what the centre goes.
fn across(r: &Part<'_>, x: &Part<'_>, r_moves: &Pose) -> Option<Apart> {
    let xb = x.bx();
    let (o, d, r0, r1) = match (r, band(r)) {
        (_, Some((o, d, r0, r1))) => (o, Some(d), r0, r1),
        (Part::Cell(c), None) => {
            let Surface::Sphere(s) = c.face.surface() else {
                return None;
            };
            let r = s.radius().mm();
            (s.frame().origin(), None, r, r)
        }
        _ => return None,
    };
    let (o, d) = (r_moves.point(o), d.map(|d| r_moves.direction(d)));
    let (mut m0, mut m1) = off_middle(x, &xb, o, d)?;
    let slip = if let Some(d) = d {
        let (s0, s1) = part_reach(x, &xb, o, d)?;
        m0 = m0.max(s0);
        m1 = m1.min(s1);
        // The stretch of the axis that holds the foot of every point of `x` at any place of the
        // span: a foot runs along the axis as its own point does, seen from the body of `r`, and
        // not as the axis does there. A rod that turns about its own middle passes a point beside
        // it with a foot that runs on where the axis itself stands still.
        let [z0, z1] = xb.span_along(o, d);
        let runs = xb.corners().map(|p| r_moves.runs(p, d));
        let runs = runs.into_iter().fold(0.0, f64::max);
        r_moves
            .slips(o + d * (z0 - runs), d)
            .max(r_moves.slips(o + d * (z1 + runs), d))
    } else {
        r_moves.far(o)
    };
    let round = r_moves.rounding() + 4.0 * ROUND * (scale(&xb) + r1);
    let mid = (r0 - m1).max(m0 - r1) - round;
    Some(Apart {
        all: mid - slip,
        mid,
        wide: [r1 - r0, m1 - m0],
    })
}

/// The least and greatest distance of a point of part `x` in box `xb` from the line through `o`
/// along the unit `d`, or from `o` without one.
///
/// By the ranges of `x` along the way out through the middle of its box and across it, which is off
/// the truth by the square of the size of `x`, where its box is off by the size. A part that is
/// round itself ([`spokes`]) keeps its distance from its own middle `m`, and
/// `|p - o|^2 = |m - o|^2 + 2 (m - o) . (p - m) + |p - m|^2` is then exact.
fn off_middle(x: &Part<'_>, xb: &Extent3d, o: Point3, d: Option<Vec3>) -> Option<(f64, f64)> {
    let flat = |w: Vec3| d.map_or(w, |d| w - d * w.dot(d));
    let along = |n: Vec3, from: Point3| {
        let (r, by) = (reach(x, n)?, n.dot(from.to_vec()));
        Some(Ivl::new(r.lo - by, r.hi - by))
    };
    let far = scale(xb) + o.to_vec().length();
    let round = 4.0 * ROUND * far;
    let (mut lo, mut hi) = (0.0_f64, f64::INFINITY);
    let w = xb.mid() - o;
    let out = d.map_or_else(
        || w.normalized().map(UnitVec3::as_vec),
        |d| square_towards(w, d),
    );
    if let Some(out) = out {
        let side = d.map_or_else(|| square_to(out), |d| Some(d.cross(out)))?;
        let up = if d.is_some() {
            Ivl::from(0.0)
        } else {
            along(out.cross(side), o)?
        };
        let (r, t) = (along(out, o)?, along(side, o)?);
        lo = hypot(hypot(r.mig(), t.mig()), up.mig()) - round;
        hi = hypot(hypot(r.mag(), t.mag()), up.mag()) + round;
    }
    if let Some((m, [r0, r1])) = spokes(x, d) {
        let e = flat(m - o);
        let (off, by) = match e.normalized() {
            Some(n) => (e.length(), along(n.as_vec(), m)?),
            // (too short to have a direction, but not nothing)
            None => (e.length(), Ivl::new(-r1, r1)),
        };
        let square = |r: f64, by: f64| off * off + 2.0 * off * by + r * r;
        let round = 8.0 * ROUND * (far + r1) * (far + r1);
        lo = lo.max((square(r0, by.lo) - round).max(0.0).sqrt());
        hi = hi.min((square(r1, by.hi) + round).max(0.0).sqrt());
    }
    (lo.is_finite() && hi.is_finite()).then_some((lo, hi))
}

/// A unit vector square to the unit `d`, on the side of it that `w` leans to where that is more than
/// rounding: of a `w` that runs all but along `d`, what is left without its share along `d` is
/// rounding, which may point along `d` itself. Read as square to it, that would take a length along
/// the axis for a distance from it.
fn square_towards(w: Vec3, d: Vec3) -> Option<Vec3> {
    let mut n = w;
    for _ in 0..3 {
        let Some(unit) = (n - d * n.dot(d)).normalized() else {
            break;
        };
        n = unit.as_vec();
        if n.dot(d).abs() <= ROUND {
            return Some(n);
        }
    }
    square_to(d)
}

/// A unit vector square to the unit `n`.
fn square_to(n: Vec3) -> Option<Vec3> {
    let by = if n.x.abs() < 0.5 { Vec3::X } else { Vec3::Y };
    n.cross(by).normalized().map(UnitVec3::as_vec)
}

/// The middle of a round part, and the least and greatest distance of its points from it, or with
/// `d` across that direction.
fn spokes(x: &Part<'_>, d: Option<Vec3>) -> Option<(Point3, [f64; 2])> {
    // (a ring of radius `r` square to `axis`, seen along `d`)
    let ring = |axis: Vec3, r: f64| [r * d.map_or(1.0, |d| axis.dot(d).abs()), r];
    let pipe = |frame: &Frame, sense: Sense, uv: Extent2d, r: &dyn Fn(f64) -> f64| {
        let (v0, v1) = (uv.min().y, uv.max().y);
        let (m, half) = (0.5 * (v0 + v1), 0.5 * (v1 - v0));
        let axis = axis(frame, sense);
        let (r0, r1) = (r(v0).abs(), r(v1).abs());
        let [lo, hi] = ring(axis, 1.0).map(|k| k * r0.max(r1));
        let lo = lo - (r1 - r0).abs();
        let span = match d {
            Some(d) => {
                let s = half * axis.cross(d).length();
                [(lo - s).max(0.0), hi + s]
            }
            None => [lo.max(0.0), hypot(hi, half)],
        };
        Some((frame.origin() + axis * m, span))
    };
    match x {
        Part::Cell(c) => match c.face.surface() {
            Surface::Sphere(s) => {
                let r = s.radius().mm();
                Some((s.frame().origin(), [if d.is_some() { 0.0 } else { r }, r]))
            }
            Surface::Cylinder(s) => pipe(s.frame(), s.sense(), c.uv, &|_| s.radius().mm()),
            Surface::Cone(s) if s.radius().mm() + s.slope() * c.uv.mid().y > 0.0 => {
                let r = |v: f64| s.radius().mm() + s.slope() * v;
                pipe(s.frame(), s.sense(), c.uv, &r)
            }
            _ => None,
        },
        Part::Piece(Piece {
            span: Some((Curve::Circle(k), ..)),
            ..
        }) => {
            let r = ring(k.frame().z().as_vec(), k.radius().mm());
            Some((k.frame().origin(), r))
        }
        _ => None,
    }
}

/// What is square to a part at its middle: a cell's normal, or all that is square to a piece's
/// tangent.
#[derive(Clone, Copy)]
enum Square {
    Normal(Vec3),
    Tangent(Vec3),
}

impl Square {
    fn moved(self, by: &Pose) -> Self {
        match self {
            Self::Normal(n) => Self::Normal(by.direction(n)),
            Self::Tangent(t) => Self::Tangent(by.direction(t)),
        }
    }
}

fn squared(p: &Part<'_>) -> Option<Square> {
    match p {
        Part::Cell(c) => {
            let n = c.face.surface().normal(c.uv.mid(), [Approach::Above; 2])?;
            Some(Square::Normal(n.as_vec()))
        }
        Part::Piece(e) => {
            let (c, t0, t1) = e.span?;
            let [t] = c.jet::<1>(0.5 * (t0 + t1), Approach::Above).d;
            Some(Square::Tangent(t.normalized()?.as_vec()))
        }
        _ => None,
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use super::super::super::tops;
    use super::*;
    use scx_brep::{Brep, Document};
    use scx_num::units::Length;
    use scx_testkit::bodies::made::{cylinder, sphere};

    /// A rod that turns by 36 degrees either way about a point of its axis, and a ball 10 beside
    /// that point: the axis stands still where the ball's foot on it is at the middle of the span,
    /// and is `10 cos(36)` from the ball at its ends. No bound over the span says more than that,
    /// whichever of the two moves.
    #[test]
    fn a_bound_across_an_axis_holds_while_the_axis_turns() {
        let mm = Length::from_mm;
        let doc = Document::default();
        let half: f64 = 0.2 * core::f64::consts::PI;
        let along = Frame::new(Point3::new(-20.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        let rod = cylinder(&along, mm(8.0), mm(40.0), &doc).unwrap().body;
        // (at the middle of the way the ball is square to the rod, seen from the rod's body)
        let (sin, cos) = scx_num::fmath::sin_cos(half);
        let at = Point3::new(-10.0 * sin, 10.0 * cos, 0.0);
        let ball = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        let ball = sphere(&ball, mm(0.05), &doc).unwrap().body;
        let wall = |b: &Brep| {
            let round = b
                .faces()
                .find(|f| !matches!(f.surface(), Surface::Plane(_)));
            [round.unwrap().id()]
        };
        let truth = 10.0 * cos - 8.0 - 0.05;
        for (a, b, by) in [(&ball, &rod, 2.0 * half), (&rod, &ball, -2.0 * half)] {
            let way = Travel::turn(Point3::ORIGIN, Vec3::Z, by).unwrap();
            let back = way.reversed();
            let span = Span::new(&way, &back, [0.0, 1.0], 30.0);
            let (of_a, of_b) = (tops(a, Some(&wall(a))), tops(b, Some(&wall(b))));
            for a in of_a.unwrap() {
                for b in of_b.as_ref().unwrap() {
                    let pair = Pair {
                        a,
                        b: *b,
                        off: 0.0,
                        via: [None; 2],
                        line: None,
                    };
                    let got = look(&pair, &span, f64::INFINITY, None, By::Bounds);
                    let Some(Look::Apart(got)) = got else {
                        panic!("no bound");
                    };
                    assert!(got.all <= truth, "{got:?} for {truth}");
                    assert!(got.mid > 1.9 && got.mid <= 1.95, "{got:?}");
                }
            }
        }
    }
}
