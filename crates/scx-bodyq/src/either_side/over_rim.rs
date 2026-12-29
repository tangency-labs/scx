// Written for solidcorex. Apache-2.0.
//! Two faces either side of a surface through the rim they share, where no plane holds that rim
//! (PF11512).
//!
//! A sweep cut where its two runs are equally far from their paths leaves a rim that is no plane
//! curve. At a corner of 0.001 rad between arcs of radius 8 and 10 it stands 1.2e-4 mm off its best
//! plane, and the walls' surfaces cross again 9e-3 mm away. Letting the rims stand further off the
//! plane proves nothing there: a common point is then told only to within half of what they stand off.
//!
//! **The surface between.** Let `h` be the height over a plane near the rim, `q` the foot on it, and `L`
//! a slope, twice the steepest that a few points of the rim they share show ([`Rims::rise`]). If for every
//! point `x` of the lower face's rim and `y` of the upper one's
//!
//! `h(x) - h(y) <= L |q(x) - q(y)| + s`,
//!
//! then `g(q) = max over x of (h(x) - s - L |q - q(x)|)` is a height over the whole plane which rises by
//! at most `L` a unit of length, with the lower rim no more than `s` over it and the upper rim nowhere
//! under it (a Lipschitz function given on a set, carried on to the plane). Held between the least height
//! of the upper rim and the greatest of the lower one it is still that. The rim they share lies on it
//! within `s`, however far from the plane.
//!
//! **The proof** is then the one for a plane ([module](super)), with `k = h - g` for the height.
//! Where `h` climbs by `c` a unit of length in some direction along a face, `k` climbs by `c - L` at least.
//! So `k` has no greatest value inside the lower face, and is at most what it is on that face's rim: there
//! at most `e = s + (1 + L) d`, `d` the largest distance of a pcurve's image from its edge. The same holds
//! of the upper face, upside down. A common point has `k` between the two, and goes up the one face or
//! down the other to a rim within `(e + e') / (2 (c - L))`. The climb is asked for down to the least
//! height that `g` has, less `e'`: whatever is lower is under `g` as it stands.
//!
//! The heights that the rims stand off the plane are not in the bound. A second crossing of the surfaces
//! is on one side of `g`, and at most one of the two faces is there. A common point is near **one** of
//! the rims, and that is all: a second contact nearer to a rim than the reach is not told from the rim itself.
//!
//! **The rims** are read by halving pairs of their pieces, one of each face's. A pair is done where its
//! boxes show the inequality; where both are of one edge and it rises by less than `L` between them; and
//! where both start at one vertex, in directions `u` and `v` along the plane, if some `w` of the plane has
//! `h(u) <= L u.w` and `-h(v) <= -L v.w`: `|a u - b v| >= (a u - b v).w` for `a, b >= 0`, so every two
//! points on the two are as asked. There `s` holds what the two curves' ends are apart, measured: the
//! vertex's id only says which ends to try.
//!
//! **One edge.** An id numbers a record of one body, and the two faces may be of two. So two sides are of
//! one edge only where they read one and the same curve in memory ([`Side::is_one_with`]), and faces with no
//! such edge are not asked here at all.

use std::collections::BTreeSet;

use scx_brep::{EdgeShape, Face, Use, UseGeom, VertexId};
use scx_curve::{Curve, CurveError, enclosure_units};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;

use super::{FINE, Level, ROUND, SQUARE, climbs, image_gap, one_read, reads};
use crate::error::BodyqError;

/// The least and the most the surface between may rise a unit of length. The walls have to climb by more
/// than it does, so it is taken no steeper than the rim asks for. The least leaves the pieces of a rim that is
/// nearly flat room for how finely they are enclosed; a rim that asks for more than the most is no
/// rim beside a plane.
const RISES: [f64; 2] = [1.0 / 32.0, 0.25];

/// The spans of a polynomial cubic walked for one unit: whole ones are read by their control points in one run.
/// perf: 0.3 us a span measured in a run of 64 and 0.01 in one of 1,024, and 5 to 20 us for a unit of the climb
/// and the images, which are most of a proof.
const SPANS_A_UNIT: u64 = 16;

/// What a span of a rational curve costs, in spans of a polynomial one: each is enclosed by itself, so it has
/// the full price of [`enclosure_units`]. perf: 2.5 to 7 us a span at degree 3 and 30 at 9, however many.
const RATIONAL: u64 = 16;

/// The most units of an enclosure between two asks of the stop.
const BLOCK: u64 = 64;

/// The most edges of a rim that [`denied`] reads.
const SCREENED: usize = 16;

/// A vector by its parts along the plane and its height.
type Parts = [Ivl; 3];

/// The plane, with two directions along it.
struct Over {
    from: Point3,
    axes: [UnitVec3; 3],
    /// The most that the surface between rises a unit of length.
    rise: f64,
}

impl Over {
    fn new((from, up): Level, rise: f64) -> Option<Self> {
        let one = up.any_perp();
        let other = up.as_vec().cross(one.as_vec()).normalized()?;
        Some(Self {
            from,
            axes: [one, other, up],
            rise,
        })
    }

    fn of(&self, v: Vec3<Ivl>) -> Parts {
        self.axes.map(|a| v.dot(a.as_vec().map(Ivl::from)))
    }

    fn at(&self, p: Point3<Ivl>) -> Parts {
        self.of(p - self.from.map(Ivl::from))
    }
}

/// One edge of a rim.
struct Side<'a> {
    curve: &'a Curve,
    over: Extent1d,
    ends: [VertexId; 2],
}

impl<'a> Side<'a> {
    /// `None` for an edge with no curve.
    fn of(used: &Use<'a>) -> Option<Self> {
        let edge = used.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        Some(Self {
            curve,
            over: *interval,
            ends: [edge.start().id(), edge.end().id()],
        })
    }

    /// Whether the two are of one edge ([module](self), "One edge").
    fn is_one_with(&self, other: &Self) -> bool {
        core::ptr::eq(self.curve, other.curve)
    }

    /// The knots between `lo` and `hi`: the spans that an enclosure over them walks, less one.
    fn knots_in(&self, [lo, hi]: [f64; 2]) -> &[f64] {
        let Curve::Nurbs(n) = self.curve else {
            return &[];
        };
        let knots = n.knots();
        let from = knots.partition_point(|&k| k <= lo);
        let to = knots.partition_point(|&k| k < hi);
        knots.get(from..to).unwrap_or_default()
    }

    /// What one span costs, [`SPANS_A_UNIT`] to the unit.
    fn span_price(&self) -> u64 {
        let rational = matches!(self.curve, Curve::Nurbs(n) if n.is_rational());
        enclosure_units(self.curve) * if rational { RATIONAL } else { 1 }
    }

    /// What the enclosure of the curve over a range costs: the spans it walks, one unit at least.
    fn price(&self, over: [f64; 2]) -> u64 {
        let spans = self.knots_in(over).len() as u64 + 1;
        spans
            .saturating_mul(self.span_price())
            .div_ceil(SPANS_A_UNIT)
    }

    /// `[lo, hi]` cut at knots into ranges that cost [`BLOCK`] units each at most, or one span.
    fn blocks(&self, [lo, hi]: [f64; 2]) -> impl Iterator<Item = [f64; 2]> {
        let spans = (BLOCK * SPANS_A_UNIT / self.span_price()).max(1) as usize;
        let mut cuts = self
            .knots_in([lo, hi])
            .iter()
            .skip(spans - 1)
            .step_by(spans);
        let mut from = Some(lo);
        core::iter::from_fn(move || {
            let start = from?;
            // (a knot of many equal ones is one cut)
            let cut = cuts.find(|&&k| k > start).copied();
            from = cut;
            Some([start, cut.unwrap_or(hi)])
        })
    }
}

/// The boxes that `read` gives over each of `blocks`, joined: they hold what any of them does. The stop is
/// asked before each. `None` where one is not enclosed.
fn joined(
    blocks: impl Iterator<Item = [f64; 2]>,
    mut read: impl FnMut([f64; 2]) -> [Parts; 2],
    stop: &Stop,
) -> Result<Option<[Parts; 2]>, BodyqError> {
    let mut all: Option<[Parts; 2]> = None;
    for block in blocks {
        stop.check().map_err(|_| BodyqError::Cancelled)?;
        let one = read(block);
        if !one.iter().flatten().all(|i| i.is_finite()) {
            return Ok(None);
        }
        all = Some(all.map_or(one, |all| {
            let [[ax, ay, ah], [vx, vy, vh]] = all;
            let [[bx, by, bh], [wx, wy, wh]] = one;
            [
                [ax.hull(bx), ay.hull(by), ah.hull(bh)],
                [vx.hull(wx), vy.hull(wy), vh.hull(wh)],
            ]
        }));
    }
    Ok(all)
}

/// A piece of an edge: where it is, and its first derivative.
#[derive(Clone, Copy)]
struct Part {
    over: [f64; 2],
    at: Parts,
    way: Parts,
}

impl Part {
    /// `None` where it is not enclosed. Paid for in full before it is read ([`Side::price`]), and read in
    /// [`Side::blocks`], the stop asked before each.
    fn read(
        side: &Side<'_>,
        over: [f64; 2],
        plane: &Over,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, BodyqError> {
        reads(side.price(over), budget, stop)?;
        let [lo, hi] = over;
        let mid = lo + (hi - lo) / 2.0;
        if !(lo < mid && mid < hi) {
            return Ok(None);
        }
        let boxes = |[from, to]: [f64; 2]| {
            let jet = side.curve.enclose_jet_over(from, to);
            let [d] = jet.d;
            [plane.at(jet.point), plane.of(d)]
        };
        let Some([[bx, by, bh], way]) = joined(side.blocks(over), boxes, stop)? else {
            return Ok(None);
        };
        let half = Ivl::new(lo, hi) - Ivl::from(mid);
        let [mx, my, mh] = plane.at(side.curve.point_over(Ivl::from(mid)));
        let [wx, wy, wh] = way;
        // the box, met with the middle and the way from it
        let at = [
            bx.narrowed(mx + wx * half),
            by.narrowed(my + wy * half),
            bh.narrowed(mh + wh * half),
        ];
        let known = at.iter().chain(&way).all(|i| i.is_finite());
        Ok(known.then_some(Self { over, at, way }))
    }

    fn halves(
        &self,
        side: &Side<'_>,
        plane: &Over,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[Self; 2]>, BodyqError> {
        let [lo, hi] = self.over;
        let mid = lo + (hi - lo) / 2.0;
        let one = Self::read(side, [lo, mid], plane, budget, stop)?;
        let other = Self::read(side, [mid, hi], plane, budget, stop)?;
        Ok(one.zip(other).map(|(a, b)| [a, b]))
    }

    /// Its widest side.
    fn size(&self) -> f64 {
        self.at.iter().map(|i| i.hi - i.lo).fold(0.0, f64::max)
    }

    /// The directions out of the vertices of `side` that it starts at, each with the end it is.
    fn out_of(&self, side: &Side<'_>) -> [Option<(usize, VertexId, Parts)>; 2] {
        let [start, end] = side.ends;
        let [lo, hi] = self.over;
        [
            (lo <= side.over.min()).then_some((0, start, self.way)),
            (hi >= side.over.max()).then_some((1, end, self.way.map(|i| -i))),
        ]
    }
}

/// `v . w` along the plane.
fn along([x, y, _]: Parts, [wx, wy]: [f64; 2]) -> Ivl {
    x * Ivl::from(wx) + y * Ivl::from(wy)
}

/// The middle of `v`'s directions along the plane, its length one or so.
fn middle([x, y, _]: Parts) -> [f64; 2] {
    let (x, y) = (x.mid(), y.mid());
    let l = scx_num::fmath::hypot(x, y);
    if l > 0.0 { [x / l, y / l] } else { [0.0, 0.0] }
}

/// Whether an edge that goes `way` rises over the plane by no more than `most` a unit of length between any
/// two points.
fn is_gentle(way: Parts, most: f64) -> bool {
    let [_, _, rise] = way;
    let on = along(way, middle(way)).lo;
    on > 0.0 && rise.mag() <= (Ivl::from(most) * Ivl::from(on)).lo
}

/// Whether any point on from a vertex along `u` is as asked against any on from it along `v`
/// ([module](self), "The rims").
fn part_at_vertex(u: Parts, v: Parts, most: f64) -> bool {
    let ([ux, uy], [vx, vy]) = (middle(u), middle(v));
    let between = [ux - vx, uy - vy];
    [between, [ux, uy], [-vx, -vy]].into_iter().any(|[wx, wy]| {
        // no longer than one, by more than its rounding
        let l = scx_num::fmath::hypot(wx, wy) * (1.0 + ROUND);
        if l <= ROUND {
            return false;
        }
        let w = [wx / l, wy / l];
        let ([_, _, rise], [_, _, other]) = (u, v);
        rise.hi <= (Ivl::from(most) * along(u, w)).lo
            && (-other).hi <= (Ivl::from(most) * -along(v, w)).lo
    })
}

/// Whether the boxes of `low` and `high` show the inequality.
fn part_by_boxes(low: &Part, high: &Part, most: f64) -> bool {
    let ([ax, ay, ah], [bx, by, bh]) = (low.at, high.at);
    let over = (ah - bh).hi;
    let (dx, dy) = (Ivl::from((ax - bx).mig()), Ivl::from((ay - by).mig()));
    let apart = (dx.square() + dy.square()).sqrt();
    over <= 0.0 || over <= (Ivl::from(most) * apart).lo
}

/// The rims of two faces that share an edge.
pub(super) struct Rims<'a> {
    a: Vec<Side<'a>>,
    b: Vec<Side<'a>>,
    /// The places in `a` of the edges that are in `b` too, one or more.
    common: Vec<usize>,
}

impl<'a> Rims<'a> {
    /// `None` where they share no edge ([module](self), "One edge"), or an edge has no curve. One unit an
    /// edge, paid before it is read.
    pub(super) fn of(
        on_a: &[Use<'a>],
        on_b: &[Use<'a>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, BodyqError> {
        let (mut a, mut b) = (Vec::new(), Vec::new());
        let mut held = BTreeSet::new();
        for used in on_b {
            one_read(budget, stop)?;
            let Some(s) = Side::of(used) else {
                return Ok(None);
            };
            held.insert(core::ptr::from_ref(s.curve));
            b.push(s);
        }
        let mut common = Vec::new();
        for used in on_a {
            one_read(budget, stop)?;
            let Some(s) = Side::of(used) else {
                return Ok(None);
            };
            if held.contains(&core::ptr::from_ref(s.curve)) {
                common.push(a.len());
            }
            a.push(s);
        }
        Ok((!common.is_empty()).then_some(Self { a, b, common }))
    }

    /// Twice the steepest slope that the edges the two share have over a plane square to `n` at a few of
    /// their points, held to [`RISES`]. A guess: the proof reads the rims with it. `None` past the most.
    fn rise(
        &self,
        n: UnitVec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, BodyqError> {
        let mut steepest = 0.0_f64;
        for s in self.common.iter().filter_map(|&i| self.a.get(i)) {
            one_read(budget, stop)?;
            for k in 0..=8 {
                let t = s.over.min() + s.over.length() * f64::from(k) / 8.0;
                if let Some(way) = s.curve.tangent_dir(t, Approach::Above) {
                    let up = way.as_vec().dot(n.as_vec()).abs();
                    steepest = steepest.max(up / (1.0 - up * up).max(0.0).sqrt());
                }
            }
        }
        let [least, most] = RISES;
        let rise = (2.0 * steepest).max(least);
        Ok((rise <= most).then_some(rise))
    }
}

/// Whether a few points of the rims deny the inequality by more than `reach`. Five points of each edge,
/// and of [`SCREENED`] edges of a rim at most, evenly picked: what is not denied is left to [`spare`]. One
/// unit an edge read, and one a point of `low` for the points of `high` it is held against.
fn denied(
    low: &[Side<'_>],
    high: &[Side<'_>],
    plane: &Over,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let mut some = |sides: &[Side<'_>]| -> Result<Vec<[f64; 3]>, BodyqError> {
        let mut points = Vec::new();
        for s in sides.iter().step_by(sides.len().div_ceil(SCREENED).max(1)) {
            one_read(budget, stop)?;
            points.extend((0..=4).map(|k| {
                let t = s.over.min() + s.over.length() * f64::from(k) / 4.0;
                let v = s.curve.point(t) - plane.from;
                plane.axes.map(|a| v.dot(a.as_vec()))
            }));
        }
        Ok(points)
    };
    let (low, high) = (some(low)?, some(high)?);
    for [ax, ay, ah] in low {
        one_read(budget, stop)?;
        let off = |&[bx, by, bh]: &[f64; 3]| {
            ah - bh > plane.rise * scx_num::fmath::hypot(ax - bx, ay - by) + reach
        };
        if high.iter().any(off) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// `s` of the inequality for the rims `low` and `high`, `None` where it is not proved with one up to
/// `reach` ([module](self), "The rims"). One unit a pair, and what each piece costs ([`Side::price`]).
fn spare(
    low: &[Side<'_>],
    high: &[Side<'_>],
    plane: &Over,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BodyqError> {
    let mut spare = 0.0_f64;
    let mut whole = |sides: &[Side<'_>]| -> Result<Option<Vec<Part>>, BodyqError> {
        let mut out = Vec::new();
        for s in sides {
            let over = [s.over.min(), s.over.max()];
            match Part::read(s, over, plane, budget, stop)? {
                Some(part) => out.push(part),
                None => return Ok(None),
            }
        }
        Ok(Some(out))
    };
    let (Some(lows), Some(highs)) = (whole(low)?, whole(high)?) else {
        return Ok(None);
    };
    for (a, &all_a) in low.iter().zip(&lows) {
        for (b, &all_b) in high.iter().zip(&highs) {
            let one = a.is_one_with(b);
            let mut pairs = vec![(all_a, all_b)];
            while let Some((x, y)) = pairs.pop() {
                one_read(budget, stop)?;
                if part_by_boxes(&x, &y, plane.rise) {
                    continue;
                }
                if one {
                    let (from, to) = (x.over[0].min(y.over[0]), x.over[1].max(y.over[1]));
                    let way = if x.over == y.over {
                        Some(x.way)
                    } else {
                        Part::read(a, [from, to], plane, budget, stop)?.map(|p| p.way)
                    };
                    if way.is_some_and(|w| is_gentle(w, plane.rise)) {
                        continue;
                    }
                }
                let mut held = false;
                for (i, u, way_u) in x.out_of(a).into_iter().flatten() {
                    for (j, v, way_v) in y.out_of(b).into_iter().flatten() {
                        // (one end of one edge is two points on one way, told above)
                        if held
                            || u != v
                            || (one && i == j)
                            || !part_at_vertex(way_u, way_v, plane.rise)
                        {
                            continue;
                        }
                        held = true;
                        let end = |s: &Side<'_>, k: usize| {
                            let t = if k == 0 { s.over.min() } else { s.over.max() };
                            s.curve.point_over(Ivl::from(t))
                        };
                        let gap = (end(a, i) - end(b, j)).norm();
                        spare = spare.max((gap * Ivl::from(1.0 + plane.rise)).hi);
                    }
                }
                if spare.is_nan() || spare > reach {
                    return Ok(None);
                }
                if held {
                    continue;
                }
                if one && x.over == y.over {
                    let Some([p, q]) = x.halves(a, plane, budget, stop)? else {
                        return Ok(None);
                    };
                    pairs.extend([(p, p), (q, q), (p, q), (q, p)]);
                } else if x.size() >= y.size() {
                    let Some(halves) = x.halves(a, plane, budget, stop)? else {
                        return Ok(None);
                    };
                    pairs.extend(halves.map(|p| (p, y)));
                } else {
                    let Some(halves) = y.halves(b, plane, budget, stop)? else {
                        return Ok(None);
                    };
                    pairs.extend(halves.map(|q| (x, q)));
                }
            }
        }
    }
    Ok(Some(spare))
}

/// The greatest height of `sides` over a plane, told to `fine`.
fn highest(
    sides: &[Side<'_>],
    (from, up): Level,
    fine: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BodyqError> {
    let mut most = f64::NEG_INFINITY;
    for s in sides {
        one_read(budget, stop)?;
        match s.curve.heights_over(s.over, from, up, fine, budget, stop) {
            Ok(Some(h)) if h.most.hi.is_finite() => most = most.max(h.most.hi),
            Err(CurveError::Exhausted(x)) => return Err(BodyqError::of_budget(x)),
            Err(CurveError::Stopped) => return Err(BodyqError::Cancelled),
            Ok(_) | Err(_) => return Ok(None),
        }
    }
    Ok(Some(most))
}

/// The farthest a pcurve's image is from its edge on the rim of `face`, `None` past `reach`.
fn farthest_image(
    face: Face<'_>,
    rim: &[Use<'_>],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BodyqError> {
    let mut most = 0.0_f64;
    for u in rim {
        let UseGeom::Pcurve { curve, .. } = u.geom() else {
            return Ok(None);
        };
        match image_gap(face, u.edge(), curve, reach, budget, stop)? {
            Some(off) => most = most.max(off),
            None => return Ok(None),
        }
    }
    Ok(Some(most))
}

/// Whether every common point of `a` and `b`, whose rims are `rims`, is proved within `reach` of the
/// nearer of their two rims, by a surface between them that rises little over `level` ([module](self)).
pub(super) fn parted_by_rim(
    [(a, on_a), (b, on_b)]: [(Face<'_>, &[Use<'_>]); 2],
    rims: &Rims<'_>,
    (o, n): Level,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let (rim_a, rim_b) = (rims.a.as_slice(), rims.b.as_slice());
    let Some(rise) = rims.rise(n, budget, stop)? else {
        return Ok(false);
    };
    // which one is the lower, by a few points of the rims
    let mut found = None;
    for up in [n, -n] {
        if let Some(plane) = Over::new((o, up), rise)
            && !denied(rim_a, rim_b, &plane, reach, budget, stop)?
        {
            found = Some((up, plane));
            break;
        }
    }
    let Some((up, plane)) = found else {
        return Ok(false);
    };
    let Some(spare) = spare(rim_a, rim_b, &plane, reach, budget, stop)? else {
        return Ok(false);
    };
    // what the surface between lies between: the least height of `b`'s rim and the greatest of `a`'s
    let fine = reach * FINE;
    let (Some(most), Some(least)) = (
        highest(rim_a, (o, up), fine, budget, stop)?,
        highest(rim_b, (o, -up), fine, budget, stop)?,
    ) else {
        return Ok(false);
    };
    let (floor, ceiling) = (most.min(-least), most.max(-least));
    // a wall that does not climb is told before the images are measured, which costs most
    if !climbs(a, (o, up), floor, rise, budget, stop)?
        || !climbs(b, (o, -up), -ceiling, rise, budget, stop)?
    {
        return Ok(false);
    }
    let (Some(image_a), Some(image_b)) = (
        farthest_image(a, on_a, reach, budget, stop)?,
        farthest_image(b, on_b, reach, budget, stop)?,
    ) else {
        return Ok(false);
    };
    let grown = |image: f64| Ivl::from(image) * Ivl::from(1.0 + rise);
    let (over_a, over_b) = (grown(image_a) + Ivl::from(spare), grown(image_b));
    let room = (Ivl::from(reach) - Ivl::from(image_a.max(image_b))).lo;
    if room.is_nan() || room <= 0.0 {
        return Ok(false);
    }
    let climb = (Ivl::from((over_a + over_b).hi / 2.0) / Ivl::from(room)).hi + rise + ROUND;
    if climb.is_nan() || climb > SQUARE {
        return Ok(false);
    }
    let low_a = (Ivl::from(floor) - over_b).lo;
    let low_b = (Ivl::from(-ceiling) - over_a).lo;
    Ok(climbs(a, (o, up), low_a, climb, budget, stop)?
        && climbs(b, (o, -up), low_b, climb, budget, stop)?)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::{
        BLOCK, Over, Part, Parts, RATIONAL, SCREENED, SPANS_A_UNIT, Side, denied, is_gentle,
        joined, part_at_vertex, spare,
    };
    use crate::error::BodyqError;
    use scx_brep::{Document, VertexId};
    use scx_curve::{Curve, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Frame;
    use scx_num::interval::Ivl;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, UnitVec3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};

    const RISE: f64 = 0.125;

    fn way(x: f64, y: f64, h: f64) -> Parts {
        [x, y, h].map(Ivl::from)
    }

    fn line(from: [f64; 3], way: Vec3) -> Curve {
        Curve::Line(Line::new(Point3::from(from), way).unwrap())
    }

    /// `curve` over `[0, 1]`, both its ends at `v`.
    fn side(curve: &Curve, v: VertexId) -> Side<'_> {
        Side {
            curve,
            over: Extent1d::new(0.0, 1.0).unwrap(),
            ends: [v; 2],
        }
    }

    fn vertex() -> VertexId {
        let mm = Length::from_mm;
        let doc = Document::default();
        let rod = scx_testkit::bodies::made::cylinder(&Frame::WORLD, mm(2.0), mm(3.0), &doc);
        rod.unwrap().body.vertices().next().unwrap().id()
    }

    fn ground(rise: f64) -> Over {
        Over::new((Point3::ORIGIN, UnitVec3::Z), rise).unwrap()
    }

    fn is_exhausted<T>(r: &Result<T, BodyqError>) -> bool {
        matches!(r, Err(BodyqError::Exhausted { .. }))
    }

    /// Two edges of two bodies, whatever ids both have: the lower one crosses over the other one 0.001
    /// above it, between the points that the screen reads. A single edge that gentle would be told.
    #[test]
    fn two_curves_are_one_edge_only_where_they_are_one_in_memory() {
        let (v, plane, reach) = (vertex(), ground(1.0 / 32.0), 1e-5);
        let a = line([0.0; 3], Vec3::X);
        let b = line([0.125, -0.125, -0.001], Vec3::Y);
        let (low, high) = ([side(&a, v)], [side(&b, v)]);
        let ask = |low: &[Side<'_>], high: &[Side<'_>]| {
            let (mut budget, stop) = (Budget::new(10_000), Stop::new());
            assert!(!denied(low, high, &plane, reach, &mut budget, &stop).unwrap());
            spare(low, high, &plane, reach, &mut budget, &stop)
        };
        assert!(!matches!(ask(&low, &high), Ok(Some(_))));
        assert!(matches!(ask(&low, &[side(&a, v)]), Ok(Some(s)) if s <= reach));
        // the same line held twice is read as two edges
        let twin = a.clone();
        assert!(!low[0].is_one_with(&side(&twin, v)));
    }

    /// Two rims of 300 edges, the lower wholly under the upper but at its last point: the screen reads a
    /// few edges, says no more than it reads, and pays for each block of points.
    #[test]
    fn the_screen_of_two_long_rims_is_bounded_and_can_be_stopped() {
        let (v, plane) = (vertex(), ground(1.0 / 32.0));
        let row = |y: f64, h: f64, last: f64| -> Vec<Curve> {
            let at = |i: u32| f64::from(i) * 2.0;
            let mut row: Vec<_> = (0..300).map(|i| line([at(i), y, h], Vec3::X)).collect();
            row[299] = line([at(299), y, last], Vec3::X);
            row
        };
        let (low, high) = (row(0.0, -1.0, 1.0), row(1.0, 0.0, 0.0));
        let of = |row: &[Curve]| -> Vec<VertexId> { vec![v; row.len()] };
        let (ends_low, ends_high) = (of(&low), of(&high));
        let low: Vec<_> = low
            .iter()
            .zip(&ends_low)
            .map(|(c, &v)| side(c, v))
            .collect();
        let high: Vec<_> = high
            .iter()
            .zip(&ends_high)
            .map(|(c, &v)| side(c, v))
            .collect();
        let ask = |low: &[Side<'_>], budget: &mut Budget, stop: &Stop| {
            denied(low, &high, &plane, 1e-5, budget, stop)
        };
        let most = 7 * SCREENED as u64;
        let mut budget = Budget::unlimited();
        assert!(
            !ask(&low, &mut budget, &Stop::new()).unwrap(),
            "the late miss is left to the proof"
        );
        assert!(budget.used() <= most, "{}", budget.used());
        let mut rest = Budget::new(10_000);
        assert!(!matches!(
            spare(&low, &high, &plane, 1e-5, &mut rest, &Stop::new()),
            Ok(Some(_))
        ));
        // alone it is seen, at the last of its points too
        assert!(ask(&low[299..], &mut Budget::unlimited(), &Stop::new()).unwrap());
        // a grant that ends in the reading, and one that ends in the pairs
        for grant in [3, 40] {
            assert!(is_exhausted(&ask(
                &low,
                &mut Budget::new(grant),
                &Stop::new()
            )));
        }
        let stop = Stop::new();
        stop.set();
        assert!(matches!(
            ask(&low, &mut Budget::unlimited(), &stop),
            Err(BodyqError::Cancelled)
        ));
    }

    /// A line of `spans` spans of one length over `[0, 1]`, rational with `weight` between its ends.
    fn long(spans: u32, weight: Option<f64>) -> Curve {
        let at = |i: u32| f64::from(i) / f64::from(spans);
        let mut knots = vec![0.0];
        knots.extend((0..=spans).map(at));
        knots.push(1.0);
        let points = (0..=spans).map(|i| [at(i), 0.0, 0.0]).collect();
        let weights = weight.map(|w| {
            let w = |i| if i == 0 || i == spans { 1.0 } else { w };
            (0..=spans).map(w).collect()
        });
        let knots = KnotVector::new(1, knots).unwrap();
        Curve::Nurbs(NurbsCurve::new(knots, points, weights).unwrap().into())
    }

    /// One edge of 4,000 spans: a read of it is paid by the spans it walks, before it walks them.
    #[test]
    fn a_long_spline_is_paid_for_by_its_spans() {
        const SPANS: u32 = 4_000;
        let at = |i: u32| f64::from(i) / f64::from(SPANS);
        let curve = long(SPANS, None);
        let (side, plane) = (side(&curve, vertex()), ground(1.0 / 32.0));
        let read =
            |over, budget: &mut Budget| Part::read(&side, over, &plane, budget, &Stop::new());
        let mut budget = Budget::unlimited();
        assert!(read([0.0, 1.0], &mut budget).unwrap().is_some());
        assert_eq!(budget.used(), 250);
        assert!(is_exhausted(&read([0.0, 1.0], &mut Budget::new(249))));
        // half of it by its half, and a part of one span by that one
        let mut budget = Budget::unlimited();
        assert!(read([0.0, 0.5], &mut budget).unwrap().is_some());
        assert_eq!(budget.used(), 125);
        let mut budget = Budget::unlimited();
        assert!(read([at(7), at(8)], &mut budget).unwrap().is_some());
        assert_eq!(budget.used(), 1);
        let stop = Stop::new();
        stop.set();
        assert!(matches!(
            Part::read(&side, [0.0, 1.0], &plane, &mut Budget::unlimited(), &stop),
            Err(BodyqError::Cancelled)
        ));
    }

    /// A rational curve has no cheap run of spans, so each is paid as what it costs.
    #[test]
    fn a_span_of_a_rational_curve_has_its_own_price() {
        let (curve, plane) = (long(400, Some(2.0)), ground(1.0 / 32.0));
        let side = side(&curve, vertex());
        let price = (400 * RATIONAL).div_ceil(SPANS_A_UNIT);
        let read =
            |budget: &mut Budget| Part::read(&side, [0.0, 1.0], &plane, budget, &Stop::new());
        let mut budget = Budget::unlimited();
        assert!(read(&mut budget).unwrap().is_some());
        assert_eq!(budget.used(), price);
        assert!(is_exhausted(&read(&mut Budget::new(price - 1))));
    }

    /// What is read between two asks of the stop has a bound, whatever the length of the curve, and a stop set
    /// during a read ends it at the next block.
    #[test]
    fn a_long_read_is_cut_into_blocks_and_ends_at_a_late_stop() {
        let plane = ground(1.0 / 32.0);
        for (spans, weight) in [(1, None), (1_024, None), (20_001, None), (3_000, Some(2.0))] {
            let curve = long(spans, weight);
            let side = side(&curve, vertex());
            let blocks: Vec<_> = side.blocks([0.0, 1.0]).collect();
            let price = side.price([0.0, 1.0]);
            assert_eq!(blocks.len() as u64, price.div_ceil(BLOCK), "{spans}");
            assert!(blocks.iter().all(|&b| side.price(b) <= BLOCK), "{spans}");
            // end to end, from the one end to the other
            assert_eq!((blocks[0][0], blocks[blocks.len() - 1][1]), (0.0, 1.0));
            assert!(blocks.windows(2).all(|w| w[0][1] == w[1][0]));
            assert!(blocks.iter().all(|[a, b]| a < b));
        }
        // the boxes joined meet the interval of each place read of the curve
        let curve = long(3_000, None);
        let side = side(&curve, vertex());
        let go = Stop::new();
        let part = Part::read(&side, [0.0, 1.0], &plane, &mut Budget::unlimited(), &go);
        let part = part.unwrap().unwrap();
        for k in 0..=100 {
            let t = Ivl::from(f64::from(k) / 100.0);
            let held = plane.at(curve.point_over(t));
            let holds = |(all, one): (&Ivl, &Ivl)| all.lo <= one.hi && one.lo <= all.hi;
            assert!(part.at.iter().zip(&held).all(holds), "{k}");
        }
        // set while the second of the blocks is read
        let (stop, mut reads) = (Stop::new(), 0);
        let read = |_| {
            reads += 1;
            if reads == 2 {
                stop.set();
            }
            [[Ivl::from(0.0); 3]; 2]
        };
        let ended = joined(side.blocks([0.0, 1.0]), read, &stop);
        assert!(matches!(ended, Err(BodyqError::Cancelled)));
        assert_eq!((reads, side.blocks([0.0, 1.0]).count()), (2, 3));
    }

    /// The bound holds for every pair of points on two straight ways out of one vertex where it is told, and
    /// it is told of ways that go on across the vertex, at right angles, and of a steep one below.
    #[test]
    fn two_ways_from_a_vertex_are_told_only_where_every_pair_is_as_asked() {
        let (low, high) = ([0.0, 0.06, -0.06, 0.2, -3.0], [0.0, 0.06, -0.06, -0.2, 3.0]);
        let mut told = 0;
        for k in 0..=12 {
            let (s, c) = scx_num::fmath::sin_cos(f64::from(k) * core::f64::consts::PI / 12.0);
            for (a, b) in low.iter().flat_map(|a| high.iter().map(move |b| (*a, *b))) {
                if !part_at_vertex(way(1.0, 0.0, a), way(c, s, b), RISE) {
                    continue;
                }
                told += 1;
                for (p, q) in (0..=20).flat_map(|p| (0..=20).map(move |q| (p, q))) {
                    let (p, q) = (f64::from(p) / 20.0, f64::from(q) / 20.0);
                    let apart = scx_num::fmath::hypot(p - q * c, q * s);
                    assert!(p * a - q * b <= RISE * apart + 1e-12, "{k} {a} {b} {p} {q}");
                }
            }
        }
        assert!(told > 60, "{told}");
        assert!(part_at_vertex(
            way(1.0, 0.0, 0.06),
            way(-1.0, 0.0, -0.06),
            RISE
        ));
        assert!(part_at_vertex(
            way(1.0, 0.0, 0.06),
            way(0.0, 1.0, 0.06),
            RISE
        ));
        // back along itself, and up into the other
        assert!(!part_at_vertex(
            way(1.0, 0.0, 0.06),
            way(1.0, 0.0, -0.06),
            RISE
        ));
        assert!(!part_at_vertex(
            way(1.0, 0.0, 0.2),
            way(-1.0, 0.0, 0.0),
            RISE
        ));
    }

    #[test]
    fn an_edge_is_gentle_only_where_it_keeps_one_way_and_rises_little() {
        assert!(is_gentle(
            [
                Ivl::new(0.7, 1.0),
                Ivl::new(-0.7, 0.7),
                Ivl::new(-0.05, 0.05)
            ],
            RISE
        ));
        assert!(!is_gentle(
            [Ivl::new(0.7, 1.0), Ivl::new(-0.7, 0.7), Ivl::new(0.0, 0.1)],
            RISE
        ));
        // it may turn round
        assert!(!is_gentle(
            [Ivl::new(-1.0, 1.0), Ivl::new(0.0, 1.0), Ivl::from(0.0)],
            RISE
        ));
    }
}
