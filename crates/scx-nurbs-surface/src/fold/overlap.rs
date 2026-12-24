// Written for solidcorex. Apache-2.0.
//! Whether a sheet in a thin slab lies over itself ([`overlap`], rows `PF6936`, `PF7027`): the
//! one witness of a fold.
//!
//! **What is asked.** Pieces of a surface whose images lie in a slab thinner than the zone, `n`
//! across it, `F` the surface seen along `n` and `J` the orientation of `F` ([`super::planar`]).
//! The sheet folds where **one disc wider than the zone is covered twice, by two branches of
//! opposite orientation**: two open sets of the pieces, each mapped one to one onto that disc,
//! `J > 0` on one and `J < 0` on the other. They are apart by less than the slab, so by less
//! than the zone. That both orientations cover some disc is not enough: `(u, u v)` over
//! `[-1, 1]^2` turns over at `u = 0`, where it is one point, and its two halves lie side by
//! side.
//!
//! **Found.** `A` and `B` are the unions of the pieces proved inside the trims that have the one
//! orientation and the other, `r` half the zone, `a` a point of `A` and `D` the disc of radius
//! `r` about `F(a)`, seen along `n`. The images of both boundaries are proved farther than `r`
//! from `F(a)`, and some point `b` of `B` is proved to have its image in `D`. Over `D` `F` on `A`
//! meets no boundary, so its degree is constant there; each preimage counts 1 with the one sign,
//! and there is one, so it is not 0. `F` is then a proper local homeomorphism over the disc (on a
//! `C0` knot line too: the pieces round a point have one sign, so their images go round once),
//! that is a covering, and a disc is simply connected: the part of `A` over it that holds `a` is a
//! branch. So for `B` and `b`. Both reach over `F(a)`: two lifts of one point, on two branches.
//! The two must be joined through pieces inside the trims: sheets joined only outside are two.
//! Where to look is read from samples; what is found is proved.
//!
//! **Not there.** Where one orientation is proved nowhere to cover a disc wider than the zone
//! ([`super::planar`], paths) there is no such pair: [`Overlap::Shallow`]. Nor is there where
//! that holds of the pieces of one orientation whose images may meet those of the other: a
//! branch over a disc the other covers lies in them. That is [`Overlap::Beside`]: a sheet whose
//! two sides are wide and lie beside each other, a pinch, or one that turns back by less than the
//! zone where only a part of it is asked. Neither found nor excluded is [`Overlap::Open`].

use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::atan2;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use super::cell::{Shadow, other};
use super::planar::{
    Lines, MAX_SEGMENT_SPLITS, Piece, Segment, Stretch, TrimSide, Turn, axes, boundary, charge,
    flattened, met, shallow, shallow_across,
};
use crate::{NurbsSurfaceError, ParamAxis, Result};

/// The other sheet's pieces a lift of a point is looked for in, the nearest first.
const LIFTS: usize = 8;

/// The steps of Newton's method toward a lift in one piece.
const LIFT_STEPS: usize = 16;

/// What is asked of a sheet.
pub(super) struct Ask<'a> {
    /// Across the slab, unit.
    pub(super) n: Vec3,
    pub(super) zone: f64,
    pub(super) stop: &'a Stop,
    /// The most pieces examined past those given.
    pub(super) pieces: usize,
    /// Whether to ask [`Overlap::Beside`].
    pub(super) beside: bool,
}

/// The answer.
pub(super) enum Overlap {
    /// One orientation is nowhere wider than the zone.
    Shallow,
    /// One disc is covered by both; about these two points, rounded after the proof.
    Folds([Point2; 2]),
    /// Both may be, but where the two lie over each other one is nowhere wider than the zone.
    Beside,
    Open,
}

/// The pieces of one orientation proved inside the trims, and their union's boundary.
struct Sheet<'a> {
    pieces: &'a [Piece],
    sides: Vec<Stretch>,
    segments: Vec<Segment>,
}

/// A point of a sheet: the number of its piece, and its place there.
#[derive(Clone, Copy)]
struct At {
    piece: usize,
    shares: [f64; 2],
}

/// Whether the pieces `open` lie over themselves (module docs). `side` answers where a box of
/// the parameters lies against the trims. The budget is charged before what it is charged for.
pub(super) fn overlap(
    mut open: Vec<Piece>,
    ask: &Ask<'_>,
    side: &mut dyn FnMut(Extent2d) -> TrimSide,
    budget: &mut Budget,
) -> Result<Overlap> {
    let limit = open.len() + ask.pieces;
    let mut examined = 0;
    let (mut along, mut against): (Vec<Piece>, Vec<Piece>) = (Vec::new(), Vec::new());
    // pieces of one orientation that meet the trims, parted once there is some of the other
    let mut idle: Vec<Piece> = Vec::new();
    let mut tried = 0;
    loop {
        let mut mixed = Vec::with_capacity(open.len());
        for mut piece in open {
            ask.stop.check().map_err(NurbsSurfaceError::Stopped)?;
            examined += 1;
            charge(budget, 1)?;
            if !piece.inside {
                match piece.cell.around(piece.cell.at).map(&mut *side) {
                    Some(TrimSide::Outside) => continue,
                    Some(TrimSide::Inside) => piece.inside = true,
                    Some(TrimSide::Near) | None => {}
                }
            }
            match piece.turn() {
                None if piece.may_hold(Turn::Along) || piece.may_hold(Turn::Against) => {
                    mixed.push(piece);
                }
                None => {}
                Some(_) if !piece.inside => idle.push(piece),
                Some(Turn::Along) => along.push(piece),
                Some(Turn::Against) => against.push(piece),
            }
        }
        for (turn, sheet) in [(Turn::Along, &along), (Turn::Against, &against)] {
            let held: Vec<&Piece> = mixed
                .iter()
                .chain(&idle)
                .filter(|p| p.may_hold(turn))
                .chain(sheet)
                .collect();
            for axis in [ParamAxis::U, ParamAxis::V] {
                if shallow(&held, axis, ask.zone, budget)? {
                    return Ok(Overlap::Shallow);
                }
            }
        }
        if ask.beside
            && beside(
                mixed.iter().chain(&idle).chain(&along).chain(&against),
                ask,
                budget,
            )?
        {
            return Ok(Overlap::Beside);
        }
        // a piece at the trims matters where it may lie over the other orientation
        let reach = |turn: Turn, sheet: &[Piece]| {
            let at_trims = idle.iter().filter(|p| p.turn() == Some(turn));
            Reach::of(at_trims.chain(sheet), ask.zone)
        };
        // counting those at the trims themselves: a face may have no piece clear of them yet
        let reaches = [reach(Turn::Along, &along), reach(Turn::Against, &against)];
        let (part, rest): (Vec<Piece>, Vec<Piece>) = idle.into_iter().partition(|p| {
            let [along, against] = &reaches;
            let other = match p.turn() {
                Some(Turn::Along) => against,
                _ => along,
            };
            other.as_ref().is_some_and(|r| r.meets(p))
        });
        idle = rest;
        let last = (mixed.is_empty() && part.is_empty()) || examined >= limit;
        // asked again only once the unions have grown by half
        let pieces = along.len() + against.len();
        if !along.is_empty() && !against.is_empty() && (last || 2 * pieces >= 3 * tried) {
            tried = pieces;
            let between: Vec<&Piece> = mixed.iter().filter(|p| p.inside).collect();
            if let Some(at) = witness(&along, &against, &between, ask, budget)? {
                return Ok(Overlap::Folds(at));
            }
        }
        if last {
            return Ok(Overlap::Open);
        }
        open = Vec::with_capacity(2 * (mixed.len() + part.len()));
        for piece in mixed.into_iter().chain(part) {
            let [first, second] = axes(&piece, side);
            match piece.halves(first).or_else(|| piece.halves(second)) {
                Some(parts) => open.extend(parts),
                None => return Ok(Overlap::Open),
            }
        }
    }
}

/// Whether the sheets of the two orientations, both held by `pieces`, are proved to lie over
/// each other nowhere that is wider than the zone (module docs): of each only the pieces whose
/// image, seen along `n`, may meet that of a piece of the other.
fn beside<'a>(
    pieces: impl Iterator<Item = &'a Piece>,
    ask: &Ask<'_>,
    budget: &mut Budget,
) -> Result<bool> {
    let pieces: Vec<&Piece> = pieces.collect();
    charge(budget, pieces.len())?;
    let Some(from) = pieces.first().map(|p| p.cell.base) else {
        return Ok(true);
    };
    // first along the way they reach farthest, so that few stand beside each other in order
    let reach = pieces.iter().map(|p| {
        let d = flattened(p.cell.base - from, ask.n);
        (d.length_squared(), d)
    });
    let far = reach.fold((0.0, Vec3::ZERO), |a, b| if b.0 > a.0 { b } else { a });
    let e = match flattened(far.1, ask.n).normalized() {
        Some(e) => e.as_vec(),
        None => ask.n.any_perp().as_vec(),
    };
    let frame = [e, ask.n.cross(e)];
    let held = |turn: Turn| -> Vec<(Shadow, &'a Piece)> {
        let of = pieces.iter().filter(|p| p.may_hold(turn));
        let mut held: Vec<_> = of.map(|&p| (p.cell.shadow(frame, from), p)).collect();
        held.sort_by(|a, b| a.0[0].0.total_cmp(&b.0[0].0));
        held
    };
    let (along, against) = (held(Turn::Along), held(Turn::Against));
    let narrowed = |few: &[(Shadow, &'a Piece)],
                    many: &[(Shadow, &'a Piece)],
                    budget: &mut Budget|
     -> Result<Vec<&'a Piece>> {
        // the farthest any of `many` up to each reaches, so that none further back can meet
        let mut far = f64::NEG_INFINITY;
        let reach: Vec<f64> = many
            .iter()
            .map(|(s, _)| {
                far = far.max(s[0].1);
                far
            })
            .collect();
        let mut out = Vec::new();
        for (s, p) in few {
            let end = many.partition_point(|(o, _)| o[0].0 <= s[0].1);
            let mut met = 0;
            for k in (0..end).rev() {
                met += 1;
                if reach.get(k).is_none_or(|&r| r < s[0].0) {
                    break;
                }
                let held = many
                    .get(k)
                    .is_some_and(|(o, _)| s.iter().zip(o).all(|(a, b)| a.0 <= b.1 && b.0 <= a.1));
                if held {
                    out.push(*p);
                    break;
                }
            }
            // a comparison is a small part of a piece's work
            charge(budget, 1 + met / 16)?;
        }
        Ok(out)
    };
    for (few, many) in [(&along, &against), (&against, &along)] {
        let held = narrowed(few, many, budget)?;
        for axis in [ParamAxis::U, ParamAxis::V] {
            if shallow(&held, axis, ask.zone, budget)? {
                return Ok(true);
            }
        }
        if shallow_across(&held, ask.zone, budget)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// About the box that holds the images of some pieces.
struct Reach([(f64, f64); 3]);

impl Reach {
    /// The box of `pieces`, `more` wider each way; `None` for none.
    fn of<'a>(pieces: impl Iterator<Item = &'a Piece>, more: f64) -> Option<Self> {
        let joined = pieces.map(|p| p.cell.extents()).reduce(|a, b| {
            let [ax, ay, az] = a;
            let [bx, by, bz] = b;
            [(ax, bx), (ay, by), (az, bz)].map(|(a, b)| (a.0.min(b.0), a.1.max(b.1)))
        });
        joined.map(|j| Self(j.map(|(lo, hi)| (lo - more, hi + more))))
    }

    fn meets(&self, piece: &Piece) -> bool {
        let mut each = self.0.iter().zip(piece.cell.extents());
        each.all(|(a, b)| a.0 <= b.1 && b.0 <= a.1)
    }
}

/// The parts of the pieces that are joined side by side: for each piece, the number of its part.
fn parts(pieces: &[&Piece], budget: &mut Budget) -> Result<Vec<usize>> {
    charge(budget, pieces.len())?;
    let mut lows: [Lines; 2] = Default::default();
    for (i, p) in pieces.iter().enumerate() {
        for (axis, line) in [ParamAxis::U, ParamAxis::V].into_iter().zip(&mut lows) {
            let (low, _) = p.cell.part(axis).ends();
            let (a, b) = p.cell.part(other(axis)).ends();
            line.entry(low).or_default().push((a, b, i));
        }
    }
    for line in lows.iter_mut().flat_map(Lines::values_mut) {
        line.sort_unstable();
    }
    let mut part: Vec<usize> = (0..pieces.len()).collect();
    let root = |part: &[usize], mut i: usize| {
        while let Some(&up) = part.get(i).filter(|&&up| up != i) {
            i = up;
        }
        i
    };
    for (i, p) in pieces.iter().enumerate() {
        for (axis, line) in [ParamAxis::U, ParamAxis::V].into_iter().zip(&lows) {
            let (_, high) = p.cell.part(axis).ends();
            let (a, b) = p.cell.part(other(axis)).ends();
            for &(_, _, k) in met(line, high, a, b) {
                charge(budget, 1)?;
                let (x, y) = (root(&part, i), root(&part, k));
                let (x, y) = (x.min(y), x.max(y));
                // a part is numbered by its first piece; `i` and `k` are shorter next time
                for j in [y, i, k] {
                    if let Some(up) = part.get_mut(j) {
                        *up = x;
                    }
                }
            }
        }
    }
    Ok((0..pieces.len()).map(|i| root(&part, i)).collect())
}

impl<'a> Sheet<'a> {
    /// The sheet, its boundary's images from `from`; `None` where one does not form.
    fn new(pieces: &'a [Piece], from: Point3, budget: &mut Budget) -> Result<Option<Self>> {
        let sides = boundary(pieces, budget)?;
        charge(budget, sides.len())?;
        let segments: Option<Vec<Segment>> =
            sides.iter().map(|s| segment(pieces, s, from)).collect();
        Ok(segments.map(|segments| Self {
            pieces,
            sides,
            segments,
        }))
    }

    /// About how far `b` is from the image of the boundary, or less than `floor`.
    fn room(&self, b: Vec3, n: Vec3, floor: f64) -> f64 {
        let mut least = f64::INFINITY;
        for s in &self.segments {
            least = least.min(s.near(b, n));
            if least <= floor {
                break;
            }
        }
        least
    }

    /// Whether the image of the boundary goes round `b` (computed, along its control points):
    /// then the sheet covers it.
    fn covers(&self, b: Vec3, n: Vec3) -> bool {
        let mut turned = 0.0_f64;
        for (s, &(_, axis, high, _, _)) in self.segments.iter().zip(&self.sides) {
            let mut angle = 0.0_f64;
            for (p, q) in s.points.iter().zip(s.points.iter().skip(1)) {
                let (p, q) = (flattened(*p - b, n), flattened(*q - b, n));
                angle += atan2(n.dot(p.cross(q)), p.dot(q));
            }
            // round the pieces: along u on the low side of v, along v on the high side of u
            if high == (axis == ParamAxis::U) {
                turned += angle;
            } else {
                turned -= angle;
            }
        }
        turned.abs() > core::f64::consts::PI
    }

    /// Whether the image of the boundary is proved farther than `r` from `b`, both from `from`.
    fn clear(&self, b: Vec3, from: Point3, n: Vec3, r: f64, budget: &mut Budget) -> Result<bool> {
        let mut open: Vec<(usize, Stretch)> = self.sides.iter().map(|&s| (0, s)).collect();
        while let Some((splits, side)) = open.pop() {
            charge(budget, 1)?;
            let Some(s) = segment(self.pieces, &side, from) else {
                return Ok(false);
            };
            if s.clear(b, n, r) {
                continue;
            }
            let (i, axis, high, lo, hi) = side;
            // a stretch may end between a piece's parts; its middle is a whole number of them
            let m = lo + (hi - lo) / 2;
            if splits >= MAX_SEGMENT_SPLITS || m == lo {
                return Ok(false);
            }
            open.push((splits + 1, (i, axis, high, lo, m)));
            open.push((splits + 1, (i, axis, high, m, hi)));
        }
        Ok(true)
    }
}

/// The image of one stretch of the boundary, from `from`.
fn segment(pieces: &[Piece], s: &Stretch, from: Point3) -> Option<Segment> {
    let &(i, axis, high, a, b) = s;
    pieces.get(i)?.cell.side(axis, high, a, b, from)
}

/// A disc wider than the zone proved covered by both sheets, joined through the pieces
/// `between`: a point of each over it (module docs).
fn witness(
    along: &[Piece],
    against: &[Piece],
    between: &[&Piece],
    ask: &Ask<'_>,
    budget: &mut Budget,
) -> Result<Option<[Point2; 2]>> {
    let area = |w: &[Piece]| w.iter().map(Piece::area).sum::<f64>();
    // looked for on the smaller sheet
    let turned = area(along) < area(against);
    let (few, many) = if turned {
        (along, against)
    } else {
        (against, along)
    };
    let Some(from) = few.first().map(|p| p.cell.base) else {
        return Ok(None);
    };
    let (Some(a), Some(b)) = (
        Sheet::new(few, from, budget)?,
        Sheet::new(many, from, budget)?,
    ) else {
        return Ok(None);
    };
    let all: Vec<&Piece> = few
        .iter()
        .chain(many)
        .chain(between.iter().copied())
        .collect();
    let part = parts(&all, budget)?;
    let (n, r) = (ask.n, 0.5 * ask.zone);
    let Some(at) = middle([&a, &b], from, n, r, budget)? else {
        return Ok(None);
    };
    let joined = |k: usize| part.get(at.piece) == part.get(few.len() + k);
    let Some(lift) = lifted(&a, at, &b, &joined, n, budget)? else {
        return Ok(None);
    };
    let (Some(p), Some(q)) = (few.get(at.piece), many.get(lift.piece)) else {
        return Ok(None);
    };
    // the proof, from the point's own piece: what lies near is read as closely as it stands
    let from = p.cell.base;
    let (fa, ea) = p.cell.image(at.shares[0], at.shares[1], from);
    let clear = (r + ea) * (1.0 + gamma(8));
    let proved = stands_within(q, lift.shares, (fa, ea), from, ask, budget)?
        && a.clear(fa, from, n, clear, budget)?
        && b.clear(fa, from, n, clear, budget)?;
    let [pa, pb] =
        [(p, at), (q, lift)].map(|(p, at)| p.cell.parameters(at.shares[0], at.shares[1]));
    Ok(proved.then_some(if turned { [pa, pb] } else { [pb, pa] }))
}

/// Whether the point at `shares` of `q` is proved to stand, seen across the slab, within half the
/// zone of the point `at` (known to its bound). A long piece is read about its own middle, so it
/// is cut down about the point until it is read closely enough.
fn stands_within(
    q: &Piece,
    [mut s, mut t]: [f64; 2],
    (at, ea): (Vec3, f64),
    from: Point3,
    ask: &Ask<'_>,
    budget: &mut Budget,
) -> Result<bool> {
    let mut q = q.clone();
    loop {
        charge(budget, 1)?;
        let (image, eb) = q.cell.image(s, t, from);
        let step = image - at;
        let apart = flattened(step, ask.n).length() + gamma(16) * step.length();
        if (apart + ea + eb) * (1.0 + gamma(8)) < 0.5 * ask.zone {
            return Ok(true);
        }
        // no cut brings the images themselves together
        if apart > ask.zone + 2.0 * (ea + eb) {
            return Ok(false);
        }
        let axis = q.longer();
        let share = match axis {
            ParamAxis::U => &mut s,
            ParamAxis::V => &mut t,
        };
        let high = *share > 0.5;
        // exact
        *share = 2.0 * *share - if high { 1.0 } else { 0.0 };
        let Some([low, up]) = q.halves(axis) else {
            return Ok(false);
        };
        q = if high { up } else { low };
    }
}

/// The point of the first sheet whose image is about the farthest from the boundaries of both,
/// among those the second covers; `None` where none is farther than `r`.
fn middle(
    [a, b]: [&Sheet<'_>; 2],
    from: Point3,
    n: Vec3,
    r: f64,
    budget: &mut Budget,
) -> Result<Option<At>> {
    let segments = a.segments.len() + b.segments.len();
    let room = |at: At, floor: f64| {
        let Some(p) = a.pieces.get(at.piece) else {
            return 0.0;
        };
        let (image, _) = p.cell.image(at.shares[0], at.shares[1], from);
        let first = a.room(image, n, floor);
        if first <= floor {
            return first;
        }
        let both = first.min(b.room(image, n, floor));
        if both > floor && b.covers(image, n) {
            both
        } else {
            0.0
        }
    };
    let mut best: Option<(f64, At)> = None;
    for piece in 0..a.pieces.len() {
        // the points of one piece are one unit for every 16 segments they are held against
        charge(budget, 1 + segments / 16)?;
        for s in [0.25, 0.5, 0.75] {
            for t in [0.25, 0.5, 0.75] {
                let at = At {
                    piece,
                    shares: [s, t],
                };
                let floor = best.map_or(0.0, |b| b.0);
                let d = room(at, floor);
                if d > floor {
                    best = Some((d, at));
                }
            }
        }
    }
    let Some((mut far, mut at)) = best else {
        return Ok(None);
    };
    // the piece's best point, by halving steps inside it
    let mut step = 0.125;
    while far <= 2.0 * r && step > 1e-4 {
        charge(budget, 1 + segments / 16)?;
        let mut moved = false;
        for (ds, dt) in [(step, 0.0), (-step, 0.0), (0.0, step), (0.0, -step)] {
            let c = [at.shares[0] + ds, at.shares[1] + dt];
            if c.iter().all(|&x| 0.0 < x && x < 1.0) {
                let next = At { shares: c, ..at };
                let d = room(next, far);
                if d > far {
                    (far, at, moved) = (d, next, true);
                }
            }
        }
        if !moved {
            step *= 0.5;
        }
    }
    Ok((far > r).then_some(at))
}

/// A point of `b`, on a piece `joined` to `at`'s, whose image is about that of the point `at` of
/// `a`: Newton's method in each of the nearest pieces, kept inside it; the nearest image found. How
/// near a piece is counts in its own size: the one the image lies in may be large, with small
/// ones beside it.
fn lifted(
    a: &Sheet<'_>,
    at: At,
    b: &Sheet<'_>,
    joined: &dyn Fn(usize) -> bool,
    n: Vec3,
    budget: &mut Budget,
) -> Result<Option<At>> {
    let Some(p) = a.pieces.get(at.piece) else {
        return Ok(None);
    };
    let from = p.cell.base;
    let (want, _) = p.cell.image(at.shares[0], at.shares[1], from);
    let off = |q: &Piece, [s, t]: [f64; 2]| flattened(want - q.cell.image(s, t, from).0, n);
    charge(budget, b.pieces.len())?;
    let starts = [0.0, 0.5, 1.0].map(|s| [0.0, 0.5, 1.0].map(|t| [s, t]));
    let mut near: Vec<(f64, usize, [f64; 2])> = b
        .pieces
        .iter()
        .enumerate()
        .filter(|&(k, _)| joined(k))
        .filter_map(|(k, q)| {
            let from_each = starts.iter().flatten().map(|&c| (off(q, c).length(), k, c));
            let (d, k, c) = from_each.min_by(|x, y| x.0.total_cmp(&y.0))?;
            let size = q.cell.extents().map(|(lo, hi)| hi - lo);
            Some((d / size.into_iter().fold(0.0, f64::max), k, c))
        })
        .collect();
    near.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
    let mut found: Option<(f64, At)> = None;
    for (_, piece, mut shares) in near.into_iter().take(LIFTS) {
        charge(budget, 1)?;
        let Some(q) = b.pieces.get(piece) else {
            continue;
        };
        for _ in 0..LIFT_STEPS {
            let d = off(q, shares);
            if found.is_none_or(|f| d.length() < f.0) {
                found = Some((d.length(), At { piece, shares }));
            }
            let Some([ds, dt]) = q.step(shares[0], shares[1], d, n) else {
                break;
            };
            let next = [
                (shares[0] + ds).clamp(0.0, 1.0),
                (shares[1] + dt).clamp(0.0, 1.0),
            ];
            if next == shares {
                break;
            }
            shares = next;
        }
    }
    Ok(found.map(|f| f.1))
}
